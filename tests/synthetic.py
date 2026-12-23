"""Small made-up datasets with known answers, used only by the tests."""

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from rettportal.singlecell import MARKERS

TYPES = ["Radial glia", "Upper-layer neurons", "Interneurons"]


def single_cell(cells_per_sample: int = 240, seed: int = 0) -> ad.AnnData:
    """Three cell types, two lines, 8 organoids. MECP2 is down 4x and UPGENE up 4x in MUT."""
    rng = np.random.default_rng(seed)
    marker_genes = [g for t in MARKERS for g in MARKERS[t]]
    genes = [*marker_genes, "MECP2", "UPGENE", "MT-CO1", "RPL3", *(f"G{i}" for i in range(1200))]
    base = np.concatenate(
        [np.full(len(marker_genes), 0.05), [2.0, 2.0, 4.0, 4.0], rng.gamma(1.0, 1.5, 1200)]
    )
    blocks, obs = [], []
    for s in range(8):
        genotype, line = ("MUT" if s % 2 else "CTRL"), f"L{s // 4}"
        organoid = rng.lognormal(0, 0.1, len(genes))
        types = rng.choice(TYPES, cells_per_sample)
        mu = np.tile(base * organoid, (cells_per_sample, 1))
        for i, t in enumerate(types):
            mu[i, [genes.index(g) for g in MARKERS[t]]] = 6.0
        if genotype == "MUT":
            mu[:, genes.index("MECP2")] /= 4
            mu[:, genes.index("UPGENE")] *= 4
        mu *= rng.lognormal(0, 0.2, (cells_per_sample, 1))
        blocks.append(rng.poisson(mu))
        obs.append(
            pd.DataFrame(
                {
                    "sample": f"S{s}",
                    "line": line,
                    "genotype": genotype,
                    "timepoint": "W17",
                    "batch": f"B{s % 2}",
                    "truth": types,
                }
            )
        )
    o = pd.concat(obs, ignore_index=True)
    o.index = [f"c{i}" for i in range(len(o))]
    return ad.AnnData(
        sp.csr_matrix(np.vstack(blocks).astype(np.float32)), o, pd.DataFrame(index=genes)
    )


def proteomics(n: int = 1500, seed: int = 1) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """24 samples, 4 timepoints. P0 (MECP2) is down 2x; P1..P50 are up 2x at D22 only."""
    rng = np.random.default_rng(seed)
    rows = [(f"D{d:02d}", g, c) for d in (3, 9, 15, 22) for g in ("CTRL", "MUT") for c in range(3)]
    samples = pd.DataFrame(rows, columns=["timepoint", "genotype", "clone"])
    samples["batch"] = "TMT" + samples["clone"].astype(str)
    samples["line"] = "P1"
    samples.index = [f"{t}_{g}_{c}" for t, g, c in rows]
    level = rng.normal(20, 2, n)[:, None]
    x = level + rng.normal(0, 0.15, (n, 24)) + rng.normal(0, 0.5, 24)
    x += (rng.normal(0, 0.4, (n, 3)))[:, samples["clone"].to_numpy()]
    mut = (samples["genotype"] == "MUT").to_numpy()
    x[0, mut] -= 1
    x[1:51, mut & (samples["timepoint"] == "D22").to_numpy()] += 1
    x[rng.random((n, 24)) < 0.03] = np.nan
    ids = [f"P{i}" for i in range(n)]
    genes = ["MECP2", *(f"G{i}" for i in range(n - 1))]
    return (
        pd.DataFrame(2**x, ids, samples.index),
        samples,
        pd.DataFrame({"gene": genes}, index=ids),
    )


def load_database(dsn: str, load, proteomics_mod, singlecell_mod) -> None:
    adata, qc = singlecell_mod.filter_cells(single_cell(80), singlecell_mod.QC(min_genes=100))
    singlecell_mod.build_neighbours(singlecell_mod.normalise(adata), n_hvg=300, n_pcs=15)
    singlecell_mod.cluster(adata, resolution=0.7)
    adata.obsm["X_umap"] = adata.obsm["X_pca"][:, :2]
    scores = singlecell_mod.annotate(adata)
    counts, meta = singlecell_mod.pseudobulk(adata, min_cells=5)
    raw, samples, proteins = proteomics(400)
    x = proteomics_mod.normalise(raw)
    datasets = pd.DataFrame(
        [
            ("SYN-RNA", "scRNA-seq", "Synthetic", "Made-up cells", "https://example.com"),
            ("SYN-PROT", "proteomics", "Synthetic", "Made-up proteins", "https://example.com"),
        ],
        columns=["dataset_id", "modality", "title", "model_system", "url"],
    )
    load.load_all(
        dsn,
        datasets,
        adata,
        qc,
        scores,
        singlecell_mod.log_cpm(counts),
        meta,
        singlecell_mod.test_genotype(counts, meta),
        proteins,
        samples,
        x,
        proteomics_mod.test_genotype(x, samples),
    )
