"""Read the public files into the shapes the analysis modules expect."""

import gzip
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.mixture import GaussianMixture

RNA_ID, PROTEIN_ID = "GSE297594", "PXD013327"

DATASETS = pd.DataFrame(
    [
        (
            RNA_ID,
            "scRNA-seq",
            "MeCP2 regulates telencephalic development in human cerebral organoids",
            "Week 17 cortical organoids from two patients (R133C and R255X mutations), "
            "each with a matched control line from the same patient.",
            "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE297594",
        ),
        (
            PROTEIN_ID,
            "proteomics",
            "Quantitative proteomic analysis of Rett iPSC-derived neuronal progenitors",
            "Neural stem cells from one patient (deletion of MECP2 exons 3 and 4), three mutant "
            "and three matched control clones, over 22 days of differentiation.",
            "https://www.ebi.ac.uk/pride/archive/projects/PXD013327",
        ),
    ],
    columns=["dataset_id", "modality", "title", "model_system", "url"],
)

# GEO lists three organoids for pool 1. The tag for a fourth is in the files,
# but the authors left that organoid out, so it is left out here too.
EXCLUDED_ORGANOIDS = {"R133C-MUT_CO2"}


def positive_hashtags(counts: np.ndarray) -> np.ndarray:
    """Cells by tags, True where a cell carries a tag.

    Each tag's log counts form two humps, background and labelled cells. A
    two-component mixture is fitted per tag, and a cell is positive when the
    upper hump is the likelier source.
    """
    logged = np.log1p(np.asarray(counts, dtype=float))
    out = np.zeros(logged.shape, dtype=bool)
    for j in range(logged.shape[1]):
        v = logged[:, [j]]
        gm = GaussianMixture(2, random_state=0, means_init=np.percentile(v, [25, 95])[:, None])
        gm.fit(v)
        hi, lo = int(gm.means_.argmax()), float(gm.means_.min())
        out[:, j] = (gm.predict(v) == hi) & (v[:, 0] > lo)
    return out


def read_matrix(path: str, chunk: int = 20_000_000) -> sp.csr_matrix:
    """Read a 10x ``matrix.mtx.gz`` as cells by genes, a block at a time.

    A general reader holds every coordinate as 64-bit integers, which runs a
    16 GB machine out of memory on these pools. 10x files are sorted by cell,
    so the compressed form can be filled in directly.
    """
    with gzip.open(path, "rt") as f:
        skip = 0
        for line in f:
            skip += 1
            if not line.startswith("%"):
                break
        n_genes, n_cells, nnz = map(int, line.split())
    genes, values = np.empty(nnz, np.int32), np.empty(nnz, np.float32)
    per_cell = np.zeros(n_cells + 1, np.int64)
    at, last = 0, 0
    for d in pd.read_csv(
        path,
        sep=" ",
        skiprows=skip,
        header=None,
        chunksize=chunk,
        dtype=np.int32,
        names=["gene", "cell", "count"],
    ):
        cell = d["cell"].to_numpy()
        if cell[0] < last or (np.diff(cell) < 0).any():
            raise ValueError(f"{path} is not sorted by cell")
        last = cell[-1]
        genes[at : at + len(d)] = d["gene"].to_numpy() - 1
        values[at : at + len(d)] = d["count"].to_numpy()
        per_cell += np.bincount(cell, minlength=n_cells + 1)
        at += len(d)
    if at != nnz:
        raise ValueError(f"{path} is cut short: {at:,} of {nnz:,} entries")
    return sp.csr_matrix((values, genes, np.cumsum(per_cell)), shape=(n_cells, n_genes))


def read_pool(prefix: Path, pool: str) -> ad.AnnData:
    """One 10x channel: keep cells with exactly one cortical-organoid hashtag.

    Two tags mean two cells shared a droplet; none means the origin is unknown.
    """
    features = pd.read_csv(
        f"{prefix}_features.tsv.gz", sep="\t", header=None, names=["id", "symbol", "type"]
    )
    barcodes = pd.read_csv(f"{prefix}_barcodes.tsv.gz", header=None)[0]
    x = read_matrix(f"{prefix}_matrix.mtx.gz")
    is_tag = (features["type"] == "Antibody Capture").to_numpy()
    tags = features.loc[is_tag, "symbol"].str.replace(r"_d\d+$", "", regex=True).to_numpy()
    positive = positive_hashtags(x[:, is_tag].toarray())
    organoid = tags[positive.argmax(axis=1)]
    keep = (
        (positive.sum(axis=1) == 1)
        & pd.Series(organoid).str.contains("_CO").to_numpy()
        & ~np.isin(organoid, list(EXCLUDED_ORGANOIDS))
    )
    parsed = pd.Series(organoid[keep]).str.extract(r"^(?P<line>\w+)-(?P<g>WT|MUT)_")
    obs = pd.DataFrame(
        {
            "sample": organoid[keep],
            "line": parsed["line"].to_numpy(),
            "genotype": parsed["g"].map({"WT": "CTRL", "MUT": "MUT"}).to_numpy(),
            "timepoint": "Week 17",
            "batch": pool,
        },
        index=[f"{pool}_{b}" for b in barcodes[keep]],
    )
    genes = features.loc[~is_tag]
    # A few symbols map to two Ensembl ids; keep the first of each.
    first = ~genes["symbol"].duplicated().to_numpy()
    symbols = genes["symbol"].to_numpy()[first]
    return ad.AnnData(x[keep][:, np.flatnonzero(~is_tag)[first]], obs, pd.DataFrame(index=symbols))


# Reporter channel to sample, from the PRIDE sample sheet (SDRF). Channels 129C
# in mixture 2, and 130C and 131 in the others, carried no sample.
_CTRL = {"126": ("CTRL", 3), "127N": ("CTRL", 9), "127C": ("CTRL", 15), "128N": ("CTRL", 22)}
_USUAL = {"128C": ("MUT", 3), "129N": ("MUT", 9), "129C": ("MUT", 15), "130N": ("MUT", 22)}
_MIX2 = {"128C": ("MUT", 3), "130N": ("MUT", 9), "130C": ("MUT", 15), "129N": ("MUT", 22)}
CHANNELS = {
    "4p2 E9": ("TMT 1", _CTRL | _USUAL),
    "4p6 E10": ("TMT 2", _CTRL | _MIX2),
    "4p7 E12": ("TMT 3", _CTRL | _USUAL),
}


def read_proteins(path: Path) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Raw reporter intensities from the deposited Proteome Discoverer workbook.

    Returns (abundance, samples, proteins). The workbook's own normalised
    columns are ignored so that every step stays visible in this repository.
    """
    parts, samples, genes = [], [], []
    for sheet, (mix, channels) in CHANNELS.items():
        d = pd.read_excel(path, sheet_name=sheet).set_index("Accession")
        raw = d.filter(regex=r"^Abundance: ")
        raw.columns = [re.search(r": F\d+: (\w+),", c).group(1) for c in raw.columns]
        named = {c: f"{g}_D{day:02d}_{mix.replace(' ', '')}" for c, (g, day) in channels.items()}
        parts.append(raw[list(named)].rename(columns=named))
        genes.append(d["Gene Symbol"])
        samples += [
            {
                "name": named[c],
                "line": "Patient, MECP2 exon 3-4 deletion",
                "genotype": g,
                "timepoint": f"D{day:02d}",
                "batch": mix,
            }
            for c, (g, day) in channels.items()
        ]
    abundance = pd.concat(parts, axis=1)
    gene = pd.concat(genes).groupby(level=0).first().reindex(abundance.index)
    gene = gene.str.split(";").str[0].str.strip()
    return abundance, pd.DataFrame(samples).set_index("name"), pd.DataFrame({"gene": gene})


def merge_middle_days(
    x: pd.DataFrame, samples: pd.DataFrame, days: tuple[str, str] = ("D09", "D15")
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Average each clone's day 9 and day 15 log2 values into one middle stage.

    In mixture 3 the mutant day 9 channel looks like day 15 and the reverse:
    against the control time course, swapping the two labels fits better in
    every bootstrap resample, and in none for the other two mixtures. The
    sample sheet was written by curators and not by the authors, so the true
    order cannot be confirmed. An average is the same whichever way round the
    labels go, and it keeps one value per clone and stage.
    """
    a, b = days
    stage = f"{a}-{b[1:]}"
    label = samples["timepoint"].replace({a: stage, b: stage})
    name = samples["genotype"] + "_" + label + "_" + samples["batch"].str.replace(" ", "")
    # A clone needs both days, or its average would lean toward one of them.
    grouped = x.T.groupby(name)
    merged = grouped.mean().where(grouped.count().eq(grouped.size(), axis=0)).T
    s = samples.assign(timepoint=label, name=name).drop_duplicates("name").set_index("name")
    return merged[s.index], s
