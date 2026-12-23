"""Every SQL statement the app runs. All are parameterised reads."""

import os
from functools import lru_cache

import numpy as np
import pandas as pd
from psycopg.rows import dict_row
from psycopg_pool import ConnectionPool


@lru_cache(maxsize=1)
def _pool() -> ConnectionPool:
    return ConnectionPool(
        os.environ["DATABASE_URL"],
        min_size=1,
        max_size=4,
        open=True,
        kwargs={"row_factory": dict_row, "options": "-c default_transaction_read_only=on"},
    )


def _frame(sql: str, params: tuple = (), columns: list[str] | None = None) -> pd.DataFrame:
    with _pool().connection() as conn:
        rows = conn.execute(sql, params).fetchall()
    return pd.DataFrame(rows, columns=columns if not rows else None)


@lru_cache(maxsize=1)
def datasets() -> pd.DataFrame:
    return _frame("SELECT * FROM dataset ORDER BY modality DESC")


@lru_cache(maxsize=1)
def samples() -> pd.DataFrame:
    return _frame("SELECT * FROM sample ORDER BY dataset_id, genotype, line, name")


@lru_cache(maxsize=1)
def cells() -> pd.DataFrame:
    """All cells in cell_id order, so expression positions index straight into it."""
    return _frame(
        """SELECT c.cell_id, c.cluster, c.cell_type, c.umap_1, c.umap_2, s.name AS sample,
                  s.genotype, s.line
           FROM cell c JOIN sample s USING (sample_id) ORDER BY c.cell_id"""
    )


@lru_cache(maxsize=1)
def cell_types() -> list[str]:
    return sorted(cells()["cell_type"].unique())


@lru_cache(maxsize=1)
def tested_cell_types() -> list[str]:
    return _frame("SELECT DISTINCT cell_type FROM rna_de ORDER BY 1")["cell_type"].tolist()


@lru_cache(maxsize=1)
def timepoints() -> list[str]:
    return _frame("SELECT DISTINCT timepoint FROM protein_de ORDER BY 1")["timepoint"].tolist()


def search_genes(prefix: str, limit: int = 30) -> list[str]:
    """Symbols starting with ``prefix``; LIKE wildcards in the input are escaped."""
    escaped = prefix.upper().replace("\\", r"\\").replace("%", r"\%").replace("_", r"\_")
    return _frame(
        """SELECT symbol FROM gene WHERE upper(symbol) LIKE %s
           ORDER BY length(symbol), symbol LIMIT %s""",
        (escaped + "%", limit),
        ["symbol"],
    )["symbol"].tolist()


@lru_cache(maxsize=64)
def expression(symbol: str) -> np.ndarray | None:
    """Log-normalised value for every cell, or None if the gene was not measured."""
    r = _frame(
        "SELECT cell_ids, lognorm FROM gene_expression JOIN gene USING (gene_id) WHERE symbol = %s",
        (symbol,),
    )
    if r.empty:
        return None
    out = np.zeros(len(cells()), dtype=np.float32)
    out[r["cell_ids"][0]] = r["lognorm"][0]
    return out


def pseudobulk(symbol: str) -> pd.DataFrame:
    return _frame(
        """SELECT p.cell_type, p.log2_cpm AS value, s.name AS sample, s.genotype, s.line
           FROM rna_pseudobulk p JOIN gene g USING (gene_id) JOIN sample s USING (sample_id)
           WHERE g.symbol = %s ORDER BY p.cell_type, s.name""",
        (symbol,),
        ["cell_type", "value", "sample", "genotype", "line"],
    )


def protein_abundance(symbol: str) -> pd.DataFrame:
    """Per-sample protein values with each TMT mixture moved to a common mean.

    The mixtures differ far more from each other than mutants do from controls.
    The test adjusts for this in its model; the plot needs the same adjustment.
    """
    return _frame(
        """SELECT p.accession, s.name AS sample, s.genotype, s.timepoint,
                  a.log2_abundance
                  - avg(a.log2_abundance) OVER (PARTITION BY p.protein_id, s.batch)
                  + avg(a.log2_abundance) OVER (PARTITION BY p.protein_id) AS value
           FROM protein_abundance a JOIN protein p USING (protein_id)
           JOIN gene g USING (gene_id) JOIN sample s USING (sample_id)
           WHERE g.symbol = %s ORDER BY p.accession, s.timepoint, s.name""",
        (symbol,),
        ["accession", "sample", "genotype", "timepoint", "value"],
    )


@lru_cache(maxsize=32)
def rna_de(cell_type: str) -> pd.DataFrame:
    return _frame(
        """SELECT g.symbol AS gene, d.log2fc, d.pvalue, d.padj, d.base_mean, d.n_ctrl, d.n_mut
           FROM rna_de d JOIN gene g USING (gene_id)
           WHERE d.cell_type = %s ORDER BY d.pvalue""",
        (cell_type,),
        ["gene", "log2fc", "pvalue", "padj", "base_mean", "n_ctrl", "n_mut"],
    )


@lru_cache(maxsize=32)
def protein_de(timepoint: str) -> pd.DataFrame:
    return _frame(
        """SELECT g.symbol AS gene, p.accession, d.log2fc, d.pvalue, d.padj
           FROM protein_de d JOIN protein p USING (protein_id) LEFT JOIN gene g USING (gene_id)
           WHERE d.timepoint = %s ORDER BY d.pvalue""",
        (timepoint,),
        ["gene", "accession", "log2fc", "pvalue", "padj"],
    )


def gene_tests(symbol: str) -> pd.DataFrame:
    """Every test of one gene, RNA and protein, for the summary table."""
    return _frame(
        """SELECT 'RNA' AS layer, d.cell_type AS context, d.log2fc, d.pvalue, d.padj
           FROM rna_de d JOIN gene g USING (gene_id) WHERE g.symbol = %s
           UNION ALL
           SELECT 'Protein', d.timepoint || ' (' || p.accession || ')', d.log2fc, d.pvalue, d.padj
           FROM protein_de d JOIN protein p USING (protein_id) JOIN gene g USING (gene_id)
           WHERE g.symbol = %s
           ORDER BY layer DESC, context""",
        (symbol, symbol),
        ["layer", "context", "log2fc", "pvalue", "padj"],
    )
