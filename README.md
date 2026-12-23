# Rett multi-omics portal

A Dash and PostgreSQL web app for exploring public single-cell RNA and mass-spec protein data on Rett syndrome, which is caused mainly by mutations in one gene, MECP2.

![Filter page: a gene threshold and a drawn region narrow the same cells](docs/filter.png)

## What it does

| Page | Purpose |
|---|---|
| Cell types | UMAP of 59,246 cells, and each cell type's share of every organoid |
| Filter cells | Gene threshold, cell type and a region drawn on the UMAP, all linked to the count and the per-organoid chart |
| Gene explorer | One gene across cells, organoids, protein timepoints and every test |
| Mutant vs control | Volcano plot and sortable table for each cell type and protein timepoint |
| RNA vs protein | Whether changes agree in direction between the two layers |

## Data

- [GSE297594](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297594): week 17 cortical organoids, nine in total, from two patients with matched controls.
- [PXD013327](https://www.ebi.ac.uk/pride/archive/projects/PXD013327): TMT proteomics of neural stem cells from a third patient, three mutant and three control clones over 22 days.

## Run it

Needs Docker, about 16 GB of memory and 15 GB of disk.

```bash
echo "POSTGRES_PASSWORD=$(openssl rand -hex 16)" > .env
./scripts/download.sh
docker compose --profile pipeline run --rm pipeline
docker compose up app        # http://localhost:8050
```

Tests use small made-up datasets with known answers:

```bash
uv sync
TEST_DATABASE_URL=postgresql://postgres@localhost:5432/rett_test uv run pytest
```

`TEST_DATABASE_URL` must point to an empty database, because the tests replace its contents.

## How it works

1. `ingest.py` assigns cells to organoids from their hashtags and reads raw TMT reporter intensities.
2. `singlecell.py` filters cells, corrects for batch with Harmony, clusters with Leiden, names clusters by marker genes, and runs DESeq2 on counts summed per organoid and cell type.
3. `proteomics.py` normalises the proteins and runs a moderated t-test (the limma method) that adjusts for the TMT mixture.
4. `load.py` writes everything to PostgreSQL in one transaction. The app only reads it.

Expression is stored as one row per gene, holding arrays of its non-zero cells and values. The matrix has 274 million non-zero values, and the app always asks for one gene across all cells, so each plot needs one indexed row.

## Checks against published results

| Check | Result |
|---|---|
| Hashtag assignment, against the authors' | 51,948 of 51,949 shared cells match |
| Cell type labels, against the authors' | 77% match across eight types; 97% when grouped into progenitors, intermediate progenitors, excitatory neurons and interneurons |
| 13 genes the RNA paper reports as changed in mutant neurons | All 13 change in the reported direction in upper-layer neurons, 11 with adjusted p < 0.05 |
| MeCP2 protein | About 2-fold lower by day 22 (p = 0.002, adjusted p = 0.27) |
| SOX9 protein, raised in the proteomics paper | Raised 2.4-fold at day 22, adjusted p = 0.04 |

## Limits

- The RNA checks rerun the authors' own data, so they show that the pipeline works. They are not independent evidence.
- Nine organoids from two patients, and clones from one patient, cannot speak for Rett syndrome in general. P-values describe these lines.
- Few proteins pass a 5% false discovery rate (two at day 22). The proteomics paper used p ≤ 0.1 with a 1.3-fold change.
- RNA and protein changes show almost no correlation across genes (rank correlation between -0.06 and 0.06). The studies differ in patients, culture and age.
- In one TMT mixture, the mutant day 9 and day 15 labels look swapped. The control time course favours the swap in all 200 bootstrap resamples for that mixture, and in none for the other two. The two days are averaged, which gives the same answer either way.
- Stressed cells are removed with a simpler score than the authors' tool, Gruffi, so the cell sets differ slightly.
