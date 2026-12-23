"""Mass-spec proteomics: protein intensities to moderated t-tests.

``abundance`` is proteins by samples, linear reporter-ion intensity, NaN where
not quantified. ``samples`` is indexed by the same sample names and has
``genotype`` (CTRL or MUT), ``timepoint`` and ``batch`` (the TMT mixture).
"""

import numpy as np
import pandas as pd
from scipy import optimize, special, stats
from statsmodels.stats.multitest import multipletests


def normalise(abundance: pd.DataFrame) -> pd.DataFrame:
    """Log2-transform, then align sample medians.

    The median shift removes differences in how much peptide was loaded in each
    channel. It assumes most proteins do not change between samples.
    """
    x = np.log2(abundance.where(abundance > 0))
    shared = x.dropna()
    med = (shared if len(shared) >= 100 else x).median()
    return x - med + med.mean()


def design_matrix(samples: pd.DataFrame) -> pd.DataFrame:
    """One mean per timepoint and genotype, plus an offset for each extra TMT mixture.

    A batch offset is added only while it stays estimable. If mixtures and
    groups are fully confounded, no model can separate them.
    """
    group = samples["timepoint"].astype(str) + ":" + samples["genotype"].astype(str)
    x = pd.get_dummies(group, dtype=float)
    for name, col in pd.get_dummies(samples["batch"].astype(str), dtype=float).items():
        trial = x.assign(**{f"batch[{name}]": col})
        if np.linalg.matrix_rank(trial.to_numpy()) == trial.shape[1]:
            x = trial
    return x


def _trigamma_inverse(y: float) -> float:
    return optimize.brentq(lambda v: special.polygamma(1, v) - y, 1e-6, 1e8)


def squeeze_variance(s2: np.ndarray, df: np.ndarray) -> tuple[float, float, np.ndarray]:
    """Empirical Bayes variance shrinkage (Smyth 2004, the method behind limma).

    With three replicates a protein can look very stable by luck, which
    inflates its t-statistic. Every variance is pulled toward the one typical
    of all proteins. Returns the prior df, prior variance and shrunken values.
    """
    ok = (s2 > 0) & (df > 0)
    e = np.log(s2[ok]) - special.digamma(df[ok] / 2) + np.log(df[ok] / 2)
    excess = e.var(ddof=1) - special.polygamma(1, df[ok] / 2).mean()
    if excess > 0:
        d0 = 2 * _trigamma_inverse(excess)
        s0 = float(np.exp(e.mean() + special.digamma(d0 / 2) - np.log(d0 / 2)))
        return d0, s0, (d0 * s0 + df * s2) / (d0 + df)
    s0 = float(np.exp(e.mean()))
    return np.inf, s0, np.full_like(s2, s0)


def test_genotype(x: pd.DataFrame, samples: pd.DataFrame, min_per_group: int = 2) -> pd.DataFrame:
    """Moderated t-test of MUT against CTRL at every timepoint.

    One model is fitted to all timepoints at once, so each protein's noise is
    estimated from the full series and not from a handful of samples.
    """
    samples = samples.loc[x.columns]
    design = design_matrix(samples)
    group = samples["timepoint"].astype(str) + ":" + samples["genotype"].astype(str)
    timepoints = [
        t
        for t in sorted(samples["timepoint"].unique())
        if {f"{t}:MUT", f"{t}:CTRL"} <= set(design.columns)
    ]
    rows = []
    for protein, y in zip(x.index, x.to_numpy(dtype=float), strict=True):
        seen = np.isfinite(y)
        d = design.loc[:, design[seen].any()]
        a = d.to_numpy()[seen]
        df = seen.sum() - np.linalg.matrix_rank(a)
        if df < 1:
            continue
        inv = np.linalg.pinv(a.T @ a)
        beta = inv @ a.T @ y[seen]
        s2 = float(((y[seen] - a @ beta) ** 2).sum() / df)
        n = group[seen].value_counts()
        for t in timepoints:
            mut, ctrl = f"{t}:MUT", f"{t}:CTRL"
            if min(n.get(mut, 0), n.get(ctrl, 0)) < min_per_group:
                continue
            c = (d.columns == mut).astype(float) - (d.columns == ctrl).astype(float)
            rows.append((protein, t, c @ beta, c @ inv @ c, s2, df))
    r = pd.DataFrame(rows, columns=["protein", "timepoint", "log2fc", "v", "s2", "df"])
    per_protein = r.drop_duplicates("protein").set_index("protein")
    d0, _, post = squeeze_variance(per_protein["s2"].to_numpy(), per_protein["df"].to_numpy(float))
    r["s2_post"] = r["protein"].map(pd.Series(post, per_protein.index))
    r["stat"] = r["log2fc"] / np.sqrt(r["s2_post"] * r["v"])
    r["pvalue"] = 2 * stats.t.sf(r["stat"].abs(), r["df"] + d0)
    r["padj"] = r.groupby("timepoint")["pvalue"].transform(
        lambda p: multipletests(p, method="fdr_bh")[1]
    )
    return r[["protein", "timepoint", "log2fc", "stat", "pvalue", "padj"]]


test_genotype.__test__ = False  # a statistical test, not a pytest one
