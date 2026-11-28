from pathlib import Path
import os

os.environ["OMP_NUM_THREADS"] = "3"
os.environ["OPENBLAS_NUM_THREADS"] = "3"
import pandas as pd, numpy as np, json, itertools
from scipy.io import mmread
from scipy import stats
from statsmodels.stats.multitest import multipletests

P = Path(__file__).resolve().parents[3]
W = P / "work/20261114_机制深化审查/02_singlecell_states"
R = W / "results"
D = P / "results/analysis_v8/immune"
# Freeze disjoint, biologically defined functional panels before first calculation.
panels = {
    "Antigen presentation": [
        "HLA-DRA",
        "HLA-DRB1",
        "CD74",
        "HLA-DPA1",
        "HLA-DPB1",
        "HLA-DMA",
        "HLA-DMB",
    ],
    "Phagolysosomal": [
        "CTSB",
        "CTSD",
        "LAMP1",
        "LAMP2",
        "CD68",
        "FCGR1A",
        "MERTK",
        "ATP6V0D1",
        "CTSL",
    ],
    "Inflammatory": ["IL1B", "TNF", "CXCL8", "CXCL2", "CCL3", "CCL4", "NFKBIA"],
    "Interferon response": [
        "ISG15",
        "IFIT1",
        "IFIT2",
        "IFIT3",
        "MX1",
        "OAS1",
        "STAT1",
        "IRF7",
    ],
    "Stress response": [
        "HSPA1A",
        "HSPA1B",
        "DNAJB1",
        "HSP90AA1",
        "HSPB1",
        "ATF3",
        "DDIT3",
    ],
}
mods = json.load(open(P / "inputs/analysis_v8/immune/module_definitions.json"))[
    "modules"
]
lipgenes = set(g for m in mods if m["id"].startswith("R-HSA") for g in m["genes"])
F = (D / "all_features.txt").read_text().splitlines()
usable = {
    k: [g for g in gs if g in F and g not in lipgenes] for k, gs in panels.items()
}
assert all(len(v) >= 3 for v in usable.values())
json.dump(
    {
        "panels_original": panels,
        "panels_used": usable,
        "rule": "Remove every gene in original 92-lipid-program union; require >=3 feature-covered genes; each score=mean log1p(CP10K); all 4x5=20 tests retained; donors are units; raw count and detected-feature adjustment",
        "freeze_before_calculation": True,
        "purpose": "exploratory independent-feature interpretation of NMF states",
    },
    open(W / "nonlipid_function_contract.json", "w"),
    indent=2,
)
c = pd.read_csv(R / "macrophage_states_all_cells.tsv.gz", sep="\t").set_index(
    "cell_id", drop=False
)
genes = sorted(set(g for gs in usable.values() for g in gs))
idx = [F.index(g) for g in genes]
cache = W / "nonlipid_expression.npz"
if cache.exists():
    z = np.load(cache)
    exp = pd.DataFrame(z["X"], index=z["ids"], columns=z["genes"])
else:
    arr = []
    ids = []
    for p in sorted(c.patient_id.unique()):
        meta = pd.read_csv(D / f"{p}_immune_metadata.tsv", sep="\t")
        keep = np.flatnonzero(meta.cell_id.isin(c.index))
        M = mmread(D / f"{p}_immune_counts.mtx").tocsr()
        x = M[idx, :][:, keep].T.toarray()
        x = np.log1p(x * (10000 / meta.iloc[keep].nCount_RNA.to_numpy()[:, None]))
        arr.append(x)
        ids.extend(meta.iloc[keep].cell_id)
        print(p, len(keep), flush=True)
    exp = pd.DataFrame(np.concatenate(arr), index=ids, columns=genes)
    np.savez_compressed(
        cache, X=exp.to_numpy(), ids=np.array(ids), genes=np.array(genes)
    )
exp = exp.loc[c.index]
for name, gs in usable.items():
    c[name] = exp[gs].mean(axis=1)
c.to_csv(R / "macrophage_states_with_nonlipid_scores.tsv.gz", sep="\t", index=False)
rows = []
for p, dd in c.groupby("patient_id"):
    A = np.column_stack(
        [np.ones(len(dd)), np.log1p(dd.nCount_RNA), np.log1p(dd.nFeature_RNA)]
    )
    Q = np.linalg.svd(A, full_matrices=False)[0][:, :3]
    z = dd[["MP1", "MP2", "MP3", "MP4"] + list(usable)].rank().to_numpy()
    z = z - Q @ (Q.T @ z)
    n = np.sqrt((z * z).sum(axis=0))
    cor = (z.T @ z) / (n[:, None] * n[None, :])
    for i in range(4):
        for j, f in enumerate(usable):
            rows.append(
                {
                    "patient_id": p,
                    "component": f"MP{i+1}",
                    "function": f,
                    "cells": len(dd),
                    "rho": cor[i, j + 4],
                }
            )
r = pd.DataFrame(rows)
r.to_csv(R / "NMF_nonlipid_function_donor_correlations.tsv", sep="\t", index=False)
s = []
for (comp, f), dd in r.groupby(["component", "function"]):
    z = np.arctanh(np.clip(dd.rho, -0.99999, 0.99999))
    null = np.array(list(itertools.product([-1, 1], repeat=len(z)))) @ z / len(z)
    p = (np.abs(null) >= abs(z.mean()) - 1e-12).mean()
    s.append(
        {
            "component": comp,
            "function": f,
            "donors": len(dd),
            "mean_fisher_rho": np.tanh(z.mean()),
            "median_rho": dd.rho.median(),
            "positive": int((dd.rho > 0).sum()),
            "negative": int((dd.rho < 0).sum()),
            "p_exact": p,
        }
    )
s = pd.DataFrame(s)
s["FDR_all20"] = multipletests(s.p_exact, method="fdr_bh")[1]
s.to_csv(R / "NMF_nonlipid_function_all20.tsv", sep="\t", index=False)
print(s.to_string(index=False), flush=True)
