from pathlib import Path
import os

os.environ["OPENBLAS_NUM_THREADS"] = "3"
import numpy as np, pandas as pd, json
from sklearn.decomposition import NMF
from sklearn.preprocessing import normalize
from scipy.optimize import linear_sum_assignment
from scipy.stats import spearmanr

W = Path(__file__).resolve().parent
R = W / "results"
z = np.load(W / "macrophage_lipid_expression.npz")
f = np.load(W / "NMF_fitted_arrays.npz")
alln = z["genes"]
lookup = {g: i for i, g in enumerate(alln)}
X = z["X"][:, [lookup[g] for g in f["genes"]]].astype(float) / f["feature_scale"]
H = f["H"]
score = f["W"]
c = pd.read_csv(R / "macrophage_states_all_cells.tsv.gz", sep="\t")
don = c.patient_id.to_numpy()
rows = []
for p in sorted(set(don)):
    keep = don != p
    w = np.array([keep.sum() / (8 * (don[keep] == q).sum()) for q in don[keep]])
    m = NMF(
        n_components=4, init="nndsvda", random_state=20261114, max_iter=600, tol=0.0002
    )
    m.fit(X[keep] * np.sqrt(w[:, None]))
    HH = normalize(m.components_)
    sim = H @ HH.T
    ri, ci = linear_sum_assignment(-sim)
    s = m.transform(X[~keep])
    s *= np.sqrt((m.components_**2).sum(axis=1))[None, :]
    for a, b in zip(ri, ci):
        rows.append(
            {
                "left_out_donor": p,
                "component": f"MP{a+1}",
                "gene_loading_cosine": sim[a, b],
                "held_out_score_spearman": spearmanr(
                    score[~keep, a], s[:, b]
                ).statistic,
                "held_out_cells": int((~keep).sum()),
            }
        )
pd.DataFrame(rows).to_csv(
    R / "NMF_LODO_gene_and_score_stability.tsv", sep="\t", index=False
)
print(
    pd.DataFrame(rows)
    .groupby("component")[["gene_loading_cosine", "held_out_score_spearman"]]
    .min()
    .to_string()
)
