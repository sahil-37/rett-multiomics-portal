"""Write pipeline results to PostgreSQL in one transaction."""

import struct
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import psycopg
import scipy.sparse as sp

SCHEMA = Path(__file__).resolve().parents[1] / "sql" / "schema.sql"


def _copy(cur: psycopg.Cursor, table: str, columns: list[str], rows) -> None:
    with cur.copy(f"COPY {table} ({', '.join(columns)}) FROM STDIN") as cp:
        for row in rows:
            cp.write_row([None if _missing(v) else v for v in row])


def _missing(v) -> bool:
    return v is None or (isinstance(v, float | np.floating) and np.isnan(v))


def _binary_array(values: np.ndarray, oid: int, code: str) -> bytes:
    """A one-dimensional array in PostgreSQL's binary COPY form.

    The matrix has hundreds of millions of values. Turning each into text and
    back takes most of the load time, so NumPy lays out the bytes directly.
    """
    cells = np.empty(len(values), dtype=[("size", ">i4"), ("value", code)])
    cells["size"], cells["value"] = 4, values
    body = struct.pack(">iiiii", 1, 0, oid, len(values), 1) + cells.tobytes()
    return struct.pack(">i", len(body)) + body


def _copy_expression(cur: psycopg.Cursor, x: sp.csc_matrix, gene_ids: list[int]) -> None:
    int4, float4 = 23, 700  # PostgreSQL type ids
    with cur.copy(
        "COPY gene_expression (gene_id, cell_ids, lognorm) FROM STDIN (FORMAT binary)"
    ) as cp:
        cp.write(b"PGCOPY\n\xff\r\n\0" + struct.pack(">ii", 0, 0))
        for j, g in enumerate(gene_ids):
            a, b = x.indptr[j], x.indptr[j + 1]
            cp.write(
                struct.pack(">hii", 3, 4, g)
                + _binary_array(x.indices[a:b], int4, ">i4")
                + _binary_array(x.data[a:b], float4, ">f4")
            )
        cp.write(struct.pack(">h", -1))


def load_all(
    dsn: str,
    datasets: pd.DataFrame,
    adata: ad.AnnData,
    qc: pd.DataFrame,
    scores: pd.DataFrame,
    pb_logcpm: pd.DataFrame,
    pb_meta: pd.DataFrame,
    rna_de: pd.DataFrame,
    proteins: pd.DataFrame,
    prot_samples: pd.DataFrame,
    prot_x: pd.DataFrame,
    prot_de: pd.DataFrame,
) -> None:
    """Replace the database contents. A failure leaves the old contents in place.

    ``datasets`` lists the scRNA-seq row first and the proteomics row second.
    ``proteins`` is indexed by UniProt accession with a ``gene`` column.
    """
    rna_id, prot_id = datasets["dataset_id"]
    symbols = sorted(set(adata.var_names) | set(proteins["gene"].dropna()))
    gene_id = {s: i for i, s in enumerate(symbols)}
    protein_id = {a: i for i, a in enumerate(proteins.index)}

    with psycopg.connect(dsn) as conn, conn.cursor() as cur:
        cur.execute(SCHEMA.read_text())
        _copy(cur, "dataset", list(datasets.columns), datasets.itertuples(index=False))

        cols = ["line", "genotype", "timepoint", "batch"]
        rna_samples = (
            adata.obs[["sample", *cols]]
            .astype(str)
            .drop_duplicates("sample")
            .set_index("sample")
            .join(qc)
        )
        for ds, s in ((rna_id, rna_samples), (prot_id, prot_samples)):
            s = s.reindex(columns=[*cols, "cells_raw", "cells_kept"])
            rows = [
                (ds, name, *map(str, r[:4]), *(None if pd.isna(v) else int(v) for v in r[4:]))
                for name, r in zip(s.index, s.to_numpy(dtype=object), strict=True)
            ]
            _copy(cur, "sample", ["dataset_id", "name", *cols, "cells_raw", "cells_kept"], rows)
        cur.execute("SELECT dataset_id, name, sample_id FROM sample")
        sid = {(d, n): i for d, n, i in cur.fetchall()}

        _copy(cur, "gene", ["gene_id", "symbol"], ((i, s) for s, i in gene_id.items()))

        o = adata.obs
        _copy(
            cur,
            "cell",
            [
                "cell_id",
                "sample_id",
                "cluster",
                "cell_type",
                "umap_1",
                "umap_2",
                "n_genes",
                "pct_mt",
            ],
            zip(
                range(adata.n_obs),
                (sid[rna_id, s] for s in o["sample"].astype(str)),
                o["leiden"].astype(str),
                o["cell_type"].astype(str),
                adata.obsm["X_umap"][:, 0].tolist(),
                adata.obsm["X_umap"][:, 1].tolist(),
                o["n_genes_by_counts"].astype(int).tolist(),
                o["pct_counts_mt"].tolist(),
                strict=True,
            ),
        )
        sets = scores.drop(columns=["cell_type", "n_cells"])
        _copy(
            cur,
            "cluster_score",
            ["cluster", "marker_set", "score"],
            ((c, m, float(v)) for c, r in sets.iterrows() for m, v in r.items() if np.isfinite(v)),
        )

        x = sp.csc_matrix(adata.X)
        x.sort_indices()

        _copy_expression(cur, x, [gene_id[g] for g in adata.var_names])

        pb_sid = [sid[rna_id, s] for s in pb_meta["sample"]]
        _copy(
            cur,
            "rna_pseudobulk",
            ["gene_id", "cell_type", "sample_id", "log2_cpm"],
            (
                (gene_id[g], ct, s, v)
                for g, col in pb_logcpm.items()
                for ct, s, v in zip(pb_meta["cell_type"], pb_sid, col.tolist(), strict=True)
            ),
        )
        _copy(
            cur,
            "rna_de",
            [
                "gene_id",
                "cell_type",
                "base_mean",
                "log2fc",
                "se",
                "stat",
                "pvalue",
                "padj",
                "n_ctrl",
                "n_mut",
            ],
            (
                (
                    gene_id[r.gene],
                    r.cell_type,
                    r.base_mean,
                    r.log2fc,
                    r.se,
                    r.stat,
                    r.pvalue,
                    r.padj,
                    r.n_ctrl,
                    r.n_mut,
                )
                for r in rna_de.itertuples()
            ),
        )

        _copy(
            cur,
            "protein",
            ["protein_id", "accession", "gene_id"],
            ((protein_id[a], a, gene_id.get(g)) for a, g in proteins["gene"].items()),
        )
        _copy(
            cur,
            "protein_abundance",
            ["protein_id", "sample_id", "log2_abundance"],
            (
                (protein_id[p], sid[prot_id, s], v)
                for s, col in prot_x.items()
                for p, v in col.dropna().items()
            ),
        )
        _copy(
            cur,
            "protein_de",
            ["protein_id", "timepoint", "log2fc", "stat", "pvalue", "padj"],
            (
                (protein_id[r.protein], r.timepoint, r.log2fc, r.stat, r.pvalue, r.padj)
                for r in prot_de.itertuples()
            ),
        )
        cur.execute("ANALYZE")
