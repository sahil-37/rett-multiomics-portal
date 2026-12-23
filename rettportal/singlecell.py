"""Single-cell RNA-seq: raw counts to annotated clusters and pseudobulk tests.

Input is an AnnData with raw integer counts in ``X`` and these ``obs`` columns:
``sample`` (one organoid), ``line`` (patient background), ``genotype``
(``CTRL`` or ``MUT``), ``timepoint`` and ``batch`` (sequencing channel).
"""

from dataclasses import dataclass

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

MARKERS: dict[str, list[str]] = {
    "Radial glia": ["SOX2", "PAX6", "HES1", "VIM", "GLI3"],
    "Outer radial glia": ["HOPX", "FAM107A", "TNC", "PTPRZ1", "MOXD1"],
    "Cycling progenitors": ["MKI67", "TOP2A", "CENPF", "NUSAP1", "UBE2C"],
    "Intermediate progenitors": ["EOMES", "PPP1R17", "NHLH1", "ELAVL4", "PENK"],
    "Immature neurons": ["SOX4", "SOX11", "NRP1", "NEUROD6", "SEMA3C"],
    "Deep-layer neurons": ["TBR1", "BCL11B", "FEZF2", "TLE4", "FOXP2"],
    "Upper-layer neurons": ["SATB2", "CUX2", "CUX1", "INHBA", "FRMD4B"],
    "Interneurons": ["DLX1", "DLX2", "DLX5", "GAD1", "GAD2"],
    "Oligodendrocyte precursors": ["OLIG1", "OLIG2", "PDGFRA", "SOX10", "PCDH15"],
    "Astrocytes": ["GFAP", "AQP4", "S100B", "ALDH1L1", "SPARCL1"],
}
# Glycolysis and the unfolded-protein response, the two programmes that rise in
# the oxygen-starved cores of organoids.
STRESS = {
    "glycolysis": ["PGK1", "ALDOA", "PGAM1", "ENO1", "LDHA", "TPI1", "PKM", "GPI", "BNIP3", "HK2"],
    "er_stress": ["DDIT3", "ATF4", "HSPA5", "HERPUD1", "XBP1", "DNAJB9", "TRIB3", "SESN2", "ASNS"],
}
NOT_TESTED = {"Unassigned"}


@dataclass(frozen=True)
class QC:
    """Cell filters. Defaults are the thresholds published with GSE297594."""

    min_genes: int = 800
    max_genes: int = 10_000
    max_umis: int = 40_000
    max_pct_mt: float = 15.0
    max_pct_ribo: float = 30.0


def filter_cells(adata: ad.AnnData, qc: QC = QC()) -> tuple[ad.AnnData, pd.DataFrame]:
    """Apply QC and return the kept cells plus a per-sample before/after count."""
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    adata.var["ribo"] = adata.var_names.str.match(r"^RP[SL]\d")
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt", "ribo"], percent_top=None, log1p=False, inplace=True
    )
    o = adata.obs
    keep = (
        o["n_genes_by_counts"].between(qc.min_genes, qc.max_genes)
        & (o["total_counts"] < qc.max_umis)
        & (o["pct_counts_mt"] < qc.max_pct_mt)
        & (o["pct_counts_ribo"] < qc.max_pct_ribo)
    )
    before = o.groupby("sample", observed=True).size()
    after = o[keep].groupby("sample", observed=True).size().reindex(before.index, fill_value=0)
    summary = pd.DataFrame({"cells_raw": before, "cells_kept": after})
    return adata[keep.to_numpy()].copy(), summary


def normalise(adata: ad.AnnData) -> ad.AnnData:
    """Log-normalise ``X``. Raw counts stay in a layer for the pseudobulk test."""
    sc.pp.filter_genes(adata, min_cells=10)
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    return adata


def build_neighbours(
    adata: ad.AnnData, n_hvg: int = 2000, n_pcs: int = 40, seed: int = 0
) -> ad.AnnData:
    """Variable genes, PCA, Harmony across batches, then the nearest-neighbour graph.

    Harmony moves only the embedding, never the expression values.
    """
    sc.pp.highly_variable_genes(adata, n_top_genes=n_hvg, batch_key="batch")
    hvg = ad.AnnData(
        adata[:, adata.var["highly_variable"]].X.toarray(), adata.obs[["batch"]].copy()
    )
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, n_comps=min(n_pcs, min(hvg.shape) - 1), random_state=seed)
    adata.obsm["X_pca"] = hvg.obsm["X_pca"]
    rep = "X_pca"
    if adata.obs["batch"].nunique() > 1:
        import harmonypy

        z = np.asarray(
            harmonypy.run_harmony(
                adata.obsm["X_pca"], adata.obs, "batch", random_state=seed, verbose=False
            ).Z_corr
        )
        adata.obsm["X_harmony"] = z if z.shape[0] == adata.n_obs else z.T
        rep = "X_harmony"
    sc.pp.neighbors(adata, use_rep=rep, n_neighbors=15, random_state=seed)
    return adata


def cluster(adata: ad.AnnData, resolution: float, key: str = "leiden", seed: int = 0) -> None:
    sc.tl.leiden(
        adata,
        resolution=resolution,
        random_state=seed,
        key_added=key,
        flavor="igraph",
        n_iterations=2,
        directed=False,
    )


def drop_stressed(
    adata: ad.AnnData, threshold: float = 0.25, resolution: float = 20.0
) -> tuple[ad.AnnData, int]:
    """Remove groups of cells with a raised stress signature; return the number removed.

    Stress is a state that any cell type can enter, so it is scored apart from
    cell identity. One cell's score is noisy, so scores are averaged over small
    neighbourhoods of about 200 cells, the idea behind the authors' own tool,
    Gruffi. The signatures and the threshold here are simpler than theirs.
    """
    cluster(adata, resolution, key="neighbourhood")
    score = np.zeros(adata.n_obs)
    for genes in STRESS.values():
        x = adata[:, [g for g in genes if g in adata.var_names]].X.toarray()
        score += ((x - x.mean(axis=0)) / np.maximum(x.std(axis=0), 1e-9)).mean(axis=1)
    score /= len(STRESS)
    mean = pd.Series(score).groupby(adata.obs["neighbourhood"].to_numpy()).transform("mean")
    keep = (mean <= threshold).to_numpy()
    return adata[keep].copy(), int((~keep).sum())


def annotate(adata: ad.AnnData, markers: dict[str, list[str]] = MARKERS) -> pd.DataFrame:
    """Name each cluster by its best-scoring marker set; return the score table.

    Marker means are z-scored across clusters, so a set wins by being specific
    to a cluster and not by containing highly expressed genes. A cluster whose
    best score is not positive stays "Unassigned".
    """
    groups = adata.obs["leiden"].astype(str)
    names = sorted(groups.unique(), key=int)
    genes = sorted({g for gs in markers.values() for g in gs} & set(adata.var_names))
    x = adata[:, genes].X
    x = x.toarray() if sp.issparse(x) else np.asarray(x)
    means = pd.DataFrame(x, columns=genes, index=groups.to_numpy()).groupby(level=0).mean()
    z = (means - means.mean()) / means.std().replace(0, 1)
    scores = pd.DataFrame(
        {t: z[[g for g in gs if g in z]].mean(axis=1) for t, gs in markers.items()}
    ).loc[names]
    scores = scores.fillna(-np.inf)
    label = scores.idxmax(axis=1).where(scores.max(axis=1) > 0, "Unassigned")
    adata.obs["cell_type"] = groups.map(label).astype("category")
    out = scores.assign(cell_type=label, n_cells=groups.value_counts())
    out.index.name = "cluster"
    return out


def pseudobulk(adata: ad.AnnData, min_cells: int = 20) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw counts per sample and cell type.

    Returns (counts, meta) indexed by ``sample|cell_type``. Groups with fewer
    than ``min_cells`` cells are dropped as too noisy to stand for a sample.
    """
    obs = adata.obs[["sample", "line", "genotype", "timepoint", "cell_type"]].astype(str)
    key = obs["sample"] + "|" + obs["cell_type"]
    codes, keys = pd.factorize(key, sort=True)
    ind = sp.csr_matrix(
        (np.ones(len(codes)), (codes, np.arange(len(codes)))), shape=(len(keys), len(codes))
    )
    summed = ind @ sp.csr_matrix(adata.layers["counts"])
    counts = pd.DataFrame(summed.toarray().round().astype(int), keys, adata.var_names)
    meta = obs.assign(key=key).drop_duplicates("key").set_index("key").loc[keys]
    meta["n_cells"] = np.bincount(codes)
    keep = (meta["n_cells"] >= min_cells).to_numpy()
    return counts[keep], meta[keep]


def log_cpm(counts: pd.DataFrame) -> pd.DataFrame:
    return np.log2(counts.div(counts.sum(axis=1), axis=0) * 1e6 + 1)


def test_genotype(counts: pd.DataFrame, meta: pd.DataFrame, min_per_group: int = 2) -> pd.DataFrame:
    """DESeq2 on pseudobulk, MUT over CTRL, separately for each cell type.

    The sample is the unit of replication. Patient line enters the model when
    every line has both genotypes, so each mutant is compared with controls
    from the same genetic background.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    out = []
    for cell_type, m in meta[~meta["cell_type"].isin(NOT_TESTED)].groupby("cell_type"):
        n = m["genotype"].value_counts()
        if min(n.get("CTRL", 0), n.get("MUT", 0)) < min_per_group:
            continue
        c = counts.loc[m.index]
        c = c.loc[:, (c >= 10).sum(axis=0) >= n.min()]
        if c.shape[1] < 10:
            continue
        paired = m["line"].nunique() > 1 and (m.groupby("line")["genotype"].nunique() == 2).all()
        dds = DeseqDataSet(
            counts=c,
            metadata=m,
            quiet=True,
            design="~line + genotype" if paired else "~genotype",
        )
        dds.deseq2()
        stat = DeseqStats(dds, contrast=["genotype", "MUT", "CTRL"], quiet=True)
        stat.summary()
        r = stat.results_df.rename(
            columns={"baseMean": "base_mean", "log2FoldChange": "log2fc", "lfcSE": "se"}
        )
        r = r.rename_axis("gene").reset_index()
        r["cell_type"] = cell_type
        r["n_ctrl"], r["n_mut"] = int(n["CTRL"]), int(n["MUT"])
        out.append(r)
    cols = [
        "cell_type",
        "gene",
        "base_mean",
        "log2fc",
        "se",
        "stat",
        "pvalue",
        "padj",
        "n_ctrl",
        "n_mut",
    ]
    return pd.concat(out, ignore_index=True)[cols] if out else pd.DataFrame(columns=cols)


test_genotype.__test__ = False  # a statistical test, not a pytest one
