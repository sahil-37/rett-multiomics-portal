"""Run the whole pipeline: raw public files in, PostgreSQL out.

    python -m rettportal.run --data data

Slow steps are cached under ``data/cache``; delete that folder to redo them.
"""

import argparse
import logging
import os
from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc

from rettportal import ingest, load, proteomics, singlecell

log = logging.getLogger("rettportal")

POOLS = {str(i): f"GSM{8995447 + i}_pool{i}" for i in range(1, 5)}


def cells(raw: Path, cache: Path) -> tuple[ad.AnnData, pd.DataFrame]:
    parts, qc = [], []
    for pool, prefix in POOLS.items():
        f, q = cache / f"pool{pool}.h5ad", cache / f"pool{pool}_qc.csv"
        if not f.exists():
            log.info("pool %s: reading and assigning cells to organoids", pool)
            kept, summary = singlecell.filter_cells(ingest.read_pool(raw / "pools" / prefix, pool))
            summary.to_csv(q)
            kept.write_h5ad(f)
            del kept
        parts.append(ad.read_h5ad(f))
        qc.append(pd.read_csv(q, index_col="sample"))
    return ad.concat(parts), pd.concat(qc)


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=Path("data"))
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    logging.getLogger("rettportal").setLevel(logging.INFO)
    raw, cache = args.data / "raw", args.data / "cache"
    cache.mkdir(exist_ok=True)

    final = cache / "cells.h5ad"
    if not final.exists():
        adata, qc = cells(raw, cache)
        singlecell.build_neighbours(singlecell.normalise(adata))
        adata, dropped = singlecell.drop_stressed(adata)
        log.info("dropped %s stressed cells, clustering %s", f"{dropped:,}", f"{adata.n_obs:,}")
        qc["cells_kept"] = adata.obs["sample"].value_counts()
        singlecell.build_neighbours(adata)
        singlecell.cluster(adata, resolution=1.0)
        sc.tl.umap(adata, random_state=0)
        singlecell.annotate(adata).to_csv(cache / "cluster_scores.csv")
        qc.to_csv(cache / "qc.csv")
        adata.write_h5ad(final)
        del adata
    adata = ad.read_h5ad(final)
    qc = pd.read_csv(cache / "qc.csv", index_col="sample")
    scores = pd.read_csv(cache / "cluster_scores.csv", index_col="cluster")

    counts, meta = singlecell.pseudobulk(adata)
    log.info("testing RNA in %d cell types", meta["cell_type"].nunique())
    rna = singlecell.test_genotype(counts, meta)

    log.info("testing proteins")
    raw_x, samples, proteins = ingest.read_proteins(raw / "combined.sequesthumanswissprot.xlsx")
    x, samples = ingest.merge_middle_days(proteomics.normalise(raw_x), samples)
    prot = proteomics.test_genotype(x, samples)

    log.info("loading PostgreSQL")
    load.load_all(
        os.environ["DATABASE_URL"],
        ingest.DATASETS,
        adata,
        qc,
        scores,
        singlecell.log_cpm(counts),
        meta,
        rna,
        proteins,
        samples,
        x,
        prot,
    )
    log.info("done")


if __name__ == "__main__":
    main()
