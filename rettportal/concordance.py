"""How far do the RNA and protein changes agree?

The two datasets come from different patients, culture systems and ages, so
values are never merged. Each gene is compared only by the direction and rank
of its mutant-versus-control change.
"""

import numpy as np
import pandas as pd
from scipy import stats


def join_changes(rna: pd.DataFrame, protein: pd.DataFrame) -> pd.DataFrame:
    """One row per gene seen in both; the protein with the smallest p-value stands for a gene."""
    p = protein.dropna(subset=["gene"]).sort_values("pvalue").drop_duplicates("gene")
    return rna.merge(p, on="gene", suffixes=("_rna", "_protein"))


def summarise(joined: pd.DataFrame, alpha: float = 0.05) -> dict:
    """Rank correlation over all genes, and sign agreement among nominal hits.

    The sign test asks whether genes with p < alpha in both layers move the
    same way more often than the 50% expected by chance.
    """
    j = joined.dropna(subset=["log2fc_rna", "log2fc_protein"])
    out = {"n_genes": len(j), "rho": None, "rho_p": None, "n_both": 0, "n_same": 0, "sign_p": None}
    if len(j) >= 10:
        rho = stats.spearmanr(j["log2fc_rna"], j["log2fc_protein"])
        out["rho"], out["rho_p"] = float(rho.statistic), float(rho.pvalue)
    both = j[(j["pvalue_rna"] < alpha) & (j["pvalue_protein"] < alpha)]
    if len(both):
        same = int((np.sign(both["log2fc_rna"]) == np.sign(both["log2fc_protein"])).sum())
        out.update(
            n_both=len(both), n_same=same, sign_p=float(stats.binomtest(same, len(both)).pvalue)
        )
    return out
