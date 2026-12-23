import gzip

import anndata as ad
import numpy as np
import pandas as pd
import pytest
import scipy.io
import scipy.sparse as sp
from scipy import stats

from rettportal import concordance, ingest, proteomics, singlecell
from tests import synthetic


@pytest.fixture(scope="module")
def cells():
    adata, qc = singlecell.filter_cells(synthetic.single_cell(), singlecell.QC(min_genes=100))
    assert (qc["cells_kept"] > 200).all()
    singlecell.build_neighbours(singlecell.normalise(adata), n_hvg=300, n_pcs=15)
    singlecell.cluster(adata, resolution=0.7)
    singlecell.annotate(adata)
    return adata


def test_clusters_recover_the_planted_cell_types(cells):
    assert (cells.obs["cell_type"].astype(str) == cells.obs["truth"].astype(str)).mean() > 0.95


def test_pseudobulk_sums_raw_counts(cells):
    counts, meta = singlecell.pseudobulk(cells)
    assert counts.to_numpy().sum() == pytest.approx(cells.layers["counts"].sum())
    assert meta["n_cells"].sum() == cells.n_obs


def test_rna_test_finds_planted_changes_and_little_else(cells):
    de = singlecell.test_genotype(*singlecell.pseudobulk(cells))
    planted = de[de["gene"].isin(["MECP2", "UPGENE"])]
    assert len(planted) == 6 and (planted["padj"] < 0.01).all()
    assert planted.set_index("gene")["log2fc"].groupby("gene").mean().round().to_dict() == {
        "MECP2": -2,
        "UPGENE": 2,
    }
    others = de[de["gene"].str.fullmatch(r"G\d+")]
    assert (others["padj"] < 0.05).mean() < 0.05


def test_normalise_aligns_medians():
    x, _, _ = synthetic.proteomics()
    med = proteomics.normalise(x).dropna().median()
    assert np.allclose(med, med.iloc[0])


def test_protein_test_finds_planted_changes():
    x, samples, _ = synthetic.proteomics()
    de = proteomics.test_genotype(proteomics.normalise(x), samples)
    mecp2 = de[de["protein"] == "P0"]
    assert len(mecp2) == 4 and (mecp2["padj"] < 0.05).all()
    assert mecp2["log2fc"].mean() == pytest.approx(-1, abs=0.2)
    hits = de[de["padj"] < 0.05].groupby("timepoint")["protein"].apply(set)
    planted = {f"P{i}" for i in range(1, 51)}
    assert len(hits["D22"] & planted) >= 48
    assert len(hits["D22"] - planted) <= 8
    assert len(hits["D09"] - {"P0"}) <= 5


def test_moderated_t_is_calibrated_when_nothing_changes():
    rng = np.random.default_rng(3)
    _, samples, _ = synthetic.proteomics(10)
    sd = np.sqrt(0.04 * 8 / rng.chisquare(8, 3000))[:, None]
    x = pd.DataFrame(rng.normal(0, sd, (3000, 24)), columns=samples.index)
    de = proteomics.test_genotype(x, samples)
    assert (de["pvalue"] < 0.05).mean() == pytest.approx(0.05, abs=0.01)


def test_squeeze_variance_recovers_the_prior():
    rng = np.random.default_rng(4)
    true = 0.1 * 10 / rng.chisquare(10, 20000)
    s2 = true * rng.chisquare(6, 20000) / 6
    d0, s0, post = proteomics.squeeze_variance(s2, np.full(20000, 6.0))
    assert d0 == pytest.approx(10, rel=0.15) and s0 == pytest.approx(0.1, rel=0.05)
    assert stats.spearmanr(post, true).statistic > 0.5


def test_confounded_batch_is_left_out_of_the_design():
    _, samples, _ = synthetic.proteomics(10)
    samples["batch"] = samples["genotype"]
    assert not [c for c in proteomics.design_matrix(samples) if c.startswith("batch")]


def test_concordance_counts_shared_direction():
    n = 40
    rna = pd.DataFrame(
        {"gene": [f"G{i}" for i in range(n)], "log2fc": np.arange(n) - 19.5, "pvalue": 0.01}
    )
    prot = rna.assign(log2fc=lambda d: d["log2fc"] * 0.5)
    s = concordance.summarise(concordance.join_changes(rna, prot))
    assert (s["n_both"], s["n_same"]) == (n, n) and s["rho"] == pytest.approx(1)
    assert s["sign_p"] < 1e-6


def test_hashtag_calls_separate_background_doublets_and_singlets():
    rng = np.random.default_rng(5)
    truth = np.zeros((900, 3), dtype=bool)
    truth[np.arange(800), np.arange(800) % 3] = True
    truth[:50, :2] = True  # doublets; cells 800 onward stay unlabelled
    counts = np.where(
        truth,
        rng.negative_binomial(5, 0.01, truth.shape),
        rng.negative_binomial(3, 0.2, truth.shape),
    )
    assert (ingest.positive_hashtags(counts) == truth).mean() > 0.97


def test_merging_days_gives_the_same_answer_if_their_labels_are_swapped():
    raw, samples, _ = synthetic.proteomics(50)
    samples["batch"] = "TMT " + samples["clone"].astype(str)
    x = proteomics.normalise(raw)
    merged, s = ingest.merge_middle_days(x, samples)
    assert merged.shape == (50, 18) and set(s["timepoint"]) == {"D03", "D09-15", "D22"}
    a, b = "D09_MUT_2", "D15_MUT_2"
    swapped = x.rename(columns={a: b, b: a})[x.columns]
    pd.testing.assert_frame_equal(ingest.merge_middle_days(swapped, samples)[0], merged)
    x.loc["P7", a] = np.nan
    assert np.isnan(ingest.merge_middle_days(x, samples)[0].loc["P7", "MUT_D09-15_TMT2"])


def test_matrix_reader_matches_scipy(tmp_path):
    m = sp.random(30, 12, 0.3, "csc", random_state=0, data_rvs=lambda n: np.arange(1, n + 1))
    m = sp.csc_matrix((m.data.astype(int), m.indices, m.indptr), m.shape)
    f = tmp_path / "matrix.mtx.gz"
    with gzip.open(f, "wb") as out:
        scipy.io.mmwrite(out, m)
    got = ingest.read_matrix(str(f), chunk=7)
    assert (got.toarray() == m.toarray().T).all()


def test_drop_stressed_removes_the_stressed_neighbourhood():
    adata = synthetic.single_cell(80)
    genes = [g for gs in singlecell.STRESS.values() for g in gs]
    rng = np.random.default_rng(6)
    level = np.full((adata.n_obs, len(genes)), 1.0)
    level[:100] = 12.0
    extra = ad.AnnData(
        sp.csr_matrix(rng.poisson(level).astype(np.float32)), adata.obs, pd.DataFrame(index=genes)
    )
    both = ad.concat([adata, extra], axis=1, merge="same")
    singlecell.build_neighbours(singlecell.normalise(both), n_hvg=300, n_pcs=15)
    kept, dropped = singlecell.drop_stressed(both, resolution=2.0)
    gone = set(both.obs_names) - set(kept.obs_names)
    planted = set(both.obs_names[:100])
    assert dropped == len(gone) and len(gone & planted) >= 95 and len(gone - planted) <= 10
