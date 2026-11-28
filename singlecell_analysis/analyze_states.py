from pathlib import Path
import os

os.environ["OMP_NUM_THREADS"] = "3"
os.environ["OPENBLAS_NUM_THREADS"] = "3"
os.environ["MKL_NUM_THREADS"] = "3"
import pandas as pd, numpy as np, json, hashlib, time, itertools, warnings
from scipy.io import mmread
from scipy import sparse, stats
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF, PCA
from sklearn.preprocessing import normalize
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

threadpool_limits(3)
P = Path(__file__).resolve().parents[3]
W = P / "work/20261114_机制深化审查/02_singlecell_states"
D = P / "results/analysis_v8/immune"
R = W / "results"
R.mkdir(exist_ok=True)
S = W / "source_data"
S.mkdir(exist_ok=True)
J = json.load(open(P / "inputs/analysis_v8/immune/module_definitions.json"))["modules"]
mods = {a["id"]: a for a in J}
lip = [a["id"] for a in J if a["id"].startswith("R-HSA")]
func = [a["id"] for a in J if a["id"].startswith("IMMUNE")]
F = np.array((D / "all_features.txt").read_text().splitlines())
lipgenes = sorted(set(g for a in J if a["id"] in lip for g in a["genes"]) & set(F))
ix = np.array([np.where(F == g)[0][0] for g in lipgenes])
features = {g: i for i, g in enumerate(F)}
d = pd.read_csv(D / "cell_scores_annotated.tsv.gz", sep="\t").set_index(
    "cell_id", drop=False
)
mac = d[d.compartment_v8.eq("Macrophage")].copy()
cd8 = d[d.compartment_v8.eq("CD8")].copy()
patients = sorted(d.patient_id.unique())
# Freeze analysis definitions before fitting.
contract = {
    "cells": len(mac),
    "donors": len(patients),
    "method": "donor-balanced nonnegative matrix factorization of lipid-gene log1p(CP10K)",
    "gene_universe": "union of all 92 frozen Reactome lipid programs, intersect frozen complete feature axis",
    "feature_filter": "positive UMI in >=10% macrophages of at least 3 donors",
    "normalization": "per-cell total RNA UMI (all features), log1p(CP10K), divide each gene by donor-balanced RMS; row weights sqrt(N/(9*n_donor))",
    "rank_primary": 4,
    "rank_sensitivity": [3, 5],
    "seeds": [20261114, 20261115, 20261116],
    "LODO": "each donor left out in turn, program matching via Hungarian cosine similarity",
    "NMF_init": "nndsvda primary; random secondary seeds",
    "max_iter": 600,
    "tol": 0.0002,
    "inferential_unit": "donor",
    "CD8_partial_correlation": "ranks residualized on intercept, log1p(total UMI), log1p(nFeature), frozen CD8 state; donors >=50 CD8 cells; exact donor sign-flip on Fisher z across all92x5 tests",
    "heatmaps": 0,
    "trajectory": "eligibility before fitting; no joint trajectory when terminal state absent in ALK donors",
    "drug_screen": False,
}
json.dump(
    contract, open(W / "analysis_contract.json", "w"), ensure_ascii=False, indent=2
)
# Recover per-donor all genes matrices without changing original QC or annotation.
cache = W / "macrophage_lipid_expression.npz"
if cache.exists():
    z = np.load(cache, allow_pickle=False)
    X = z["X"]
    ids = z["ids"]
    names = z["genes"]
    mac = mac.loc[ids]
    print("cached expression", X.shape, flush=True)
else:
    arr = []
    ids = []
    for p in patients:
        meta = pd.read_csv(D / f"{p}_immune_metadata.tsv", sep="\t")
        M = mmread(D / f"{p}_immune_counts.mtx").tocsr()
        assert M.shape == (len(F), len(meta))
        keep = np.flatnonzero(meta.cell_id.isin(mac.index))
        sub = M[ix, :][:, keep].T.toarray().astype(np.float32)
        tot = meta.iloc[keep].nCount_RNA.to_numpy(float)
        assert np.allclose(np.asarray(M[:, keep].sum(axis=0)).ravel(), tot)
        sub = np.log1p(sub * (10000 / tot[:, None]))
        arr.append(sub)
        ids.extend(meta.iloc[keep].cell_id)
        del M
        print(p, len(keep), flush=True)
    X = np.concatenate(arr)
    ids = np.array(ids)
    names = np.array(lipgenes)
    mac = mac.loc[ids]
    np.savez_compressed(cache, X=X, ids=ids, genes=names)
assert len(mac) == 11979
# Leave all feature-filtered and eligible genes in coverage table.
pdet = np.vstack(
    [(X[mac.patient_id.to_numpy() == p] > 0).mean(axis=0) for p in patients]
)
qual = (pdet >= 0.10).sum(axis=0) >= 3
cov = pd.DataFrame(
    {
        "gene": names,
        "detected_donors_at10pct": (pdet >= 0.10).sum(axis=0),
        "included": qual,
    }
)
cov.to_csv(R / "lipid_gene_coverage.tsv", sep="\t", index=False)
X = X[:, qual].astype(np.float64)
names = names[qual]
don = mac.patient_id.to_numpy()
weights = np.array([len(mac) / (len(patients) * (don == p).sum()) for p in don])
scale = np.sqrt(np.average(X**2, axis=0, weights=weights))
X /= scale
Xw = X * np.sqrt(weights[:, None])
print("fit input", X.shape, flush=True)
fitlog = []


def fit(mat, k, seed, init="nndsvda"):
    model = NMF(
        n_components=k,
        init=init,
        random_state=seed,
        max_iter=600,
        tol=0.0002,
        solver="cd",
    )
    t = time.time()
    scores = model.fit_transform(mat)
    fitlog.append(
        {
            "rank": k,
            "seed": seed,
            "init": init,
            "n": len(mat),
            "iterations": int(model.n_iter_),
            "seconds": time.time() - t,
            "error": float(model.reconstruction_err_),
        }
    )
    return model, scores


model, WW = fit(Xw, 4, 20261114)
H = model.components_
W0 = WW / np.sqrt(weights[:, None])
norms = np.sqrt((H * H).sum(axis=1))
H = H / norms[:, None]
W0 = W0 * norms[None, :]
primary_H = H.copy()
print("primary done", fitlog[-1], flush=True)
# Latent identifiers are stable, labels based on top genes after fit.
for seed in [20261115, 20261116]:
    mm, ss = fit(Xw, 4, seed, "random")
    HH = normalize(mm.components_)
    sim = H @ HH.T
    r, c = linear_sum_assignment(-sim)
    for a, b in zip(r, c):
        fitlog.append(
            {
                "replication": "seed",
                "seed": seed,
                "component": int(a + 1),
                "cosine": float(sim[a, b]),
            }
        )
    print("seed done", seed, flush=True)
for p in patients:
    keep = don != p
    w = np.array([keep.sum() / (8 * (don[keep] == q).sum()) for q in don[keep]])
    mm, ss = fit(X[keep] * np.sqrt(w[:, None]), 4, 20261114)
    HH = normalize(mm.components_)
    sim = H @ HH.T
    r, c = linear_sum_assignment(-sim)
    for a, b in zip(r, c):
        fitlog.append(
            {
                "replication": "leave_donor_out",
                "left_out_donor": p,
                "component": int(a + 1),
                "cosine": float(sim[a, b]),
            }
        )
    print("LODO done", p, flush=True)
for k in [3, 5]:
    mm, ss = fit(Xw, k, 20261114)
    HH = normalize(mm.components_)
    sim = H @ HH.T
    for a in range(4):
        fitlog.append(
            {
                "replication": "rank",
                "rank": k,
                "component": a + 1,
                "best_cosine": float(sim[a].max()),
            }
        )
    print("rank done", k, flush=True)
json.dump(fitlog, open(R / "NMF_fit_diagnostics.json", "w"), indent=2)
load = pd.DataFrame(H.T, index=names, columns=["MP1", "MP2", "MP3", "MP4"])
load.index.name = "gene"
load.to_csv(R / "NMF_gene_loadings.tsv", sep="\t")
share = W0 / W0.sum(axis=1, keepdims=True)
scores = pd.DataFrame(W0, index=mac.index, columns=load.columns)
scores.index.name = "cell_id"
scores.to_csv(R / "NMF_cell_scores.tsv.gz", sep="\t")
cells = mac[["cell_id", "patient_id", "group", "nCount_RNA", "nFeature_RNA"]].copy()
for k in range(4):
    cells[f"MP{k+1}"] = share[:, k]
cells["metabolic_state"] = np.array(load.columns)[share.argmax(axis=1)]
cells["state_purity"] = share.max(axis=1)
# 2D PCA of compositional scores, all observations
pca = PCA(n_components=2)
emb = pca.fit_transform(share)
cells["axis1"] = emb[:, 0]
cells["axis2"] = emb[:, 1]
cells.to_csv(R / "macrophage_states_all_cells.tsv.gz", sep="\t", index=False)
np.savez_compressed(
    W / "NMF_fitted_arrays.npz",
    H=H,
    W=W0,
    share=share,
    genes=names,
    ids=mac.index.to_numpy(dtype=str),
    feature_scale=scale,
)
# Full module alignment by measured gene-loadings; score using mean loading in module divided by mean across eligible genes.
rows = []
for k in range(4):
    for mid in lip:
        gs = set(mods[mid]["genes"])
        sel = np.array([g in gs for g in names])
        val = float(H[k, sel].mean() / H[k].mean()) if sel.any() else np.nan
        rows.append(
            {
                "component": f"MP{k+1}",
                "module": mid,
                "name": mods[mid]["name"],
                "measured_genes": int(sel.sum()),
                "loading_ratio": val,
            }
        )
pd.DataFrame(rows).to_csv(
    R / "component_all92_pathway_alignment.tsv", sep="\t", index=False
)
# All donor/state summaries preserve cells and equal donor unit.
comp = (
    cells.groupby(["patient_id", "group", "metabolic_state"])
    .size()
    .rename("cells")
    .reset_index()
)
idx = pd.MultiIndex.from_product(
    [patients, list(load.columns)], names=["patient_id", "metabolic_state"]
)
comp = comp.set_index(["patient_id", "metabolic_state"]).reindex(idx).reset_index()
comp["cells"] = comp.cells.fillna(0).astype(int)
comp["fraction"] = comp.cells / comp.groupby("patient_id").cells.transform("sum")
comp["group"] = comp.patient_id.map(mac.groupby("patient_id").group.first())
comp.to_csv(R / "state_donor_composition.tsv", sep="\t", index=False)
program = (
    pd.concat([cells.set_index("cell_id"), mac[lip + func]], axis=1)
    .groupby(["patient_id", "metabolic_state"])[lip + func]
    .agg(["mean", "count"])
)
program.to_csv(R / "donor_state_all_program_scores.tsv", sep="\t")


# Correlation and inference functions (donor sign-flip is complete enumeration).
def exact_mean_p(v):
    v = np.asarray(v)
    v = v[np.isfinite(v)]
    null = (np.array(list(itertools.product([-1, 1], repeat=len(v)))) * v).mean(axis=1)
    return float((np.abs(null) >= abs(v.mean()) - 1e-12).mean())


# CD8 partial Spearman - no new clustering nor marker-driven root.
assoc = []
for p, dd in cd8.groupby("patient_id"):
    if len(dd) < 50:
        continue
    A = np.column_stack(
        [
            np.ones(len(dd)),
            np.log1p(dd.nCount_RNA),
            np.log1p(dd.nFeature_RNA),
            pd.get_dummies(dd.state, drop_first=True).to_numpy(float),
        ]
    )
    Q = np.linalg.svd(A, full_matrices=False)[0][:, : np.linalg.matrix_rank(A)]
    rank = dd[lip + func].rank().to_numpy(float)
    res = rank - Q @ (Q.T @ rank)
    norm = np.sqrt((res * res).sum(axis=0))
    rr = (res.T @ res) / np.maximum(norm[:, None] * norm[None, :], 1e-12)
    for i, mid in enumerate(lip):
        for j, fid in enumerate(func):
            assoc.append(
                {
                    "patient_id": p,
                    "lipid_module": mid,
                    "function": fid,
                    "cells": len(dd),
                    "rho": float(rr[i, len(lip) + j]),
                    "shared_genes": len(
                        set(mods[mid]["genes"]) & set(mods[fid]["genes"])
                    ),
                }
            )
a = pd.DataFrame(assoc)
a.to_csv(R / "CD8_partial_correlations_all_donors.tsv", sep="\t", index=False)
summ = []
for (mid, fid), aa in a.groupby(["lipid_module", "function"]):
    z = np.arctanh(np.clip(aa.rho, -0.999999, 0.999999))
    summ.append(
        {
            "lipid_module": mid,
            "lipid_name": mods[mid]["name"],
            "function": fid,
            "function_name": mods[fid]["name"],
            "donors": len(aa),
            "mean_fisher_rho": float(np.tanh(z.mean())),
            "median_rho": aa.rho.median(),
            "positive_donors": int((aa.rho > 0).sum()),
            "negative_donors": int((aa.rho < 0).sum()),
            "p_exact": exact_mean_p(z),
            "shared_genes": int(aa.shared_genes.iloc[0]),
        }
    )
su = pd.DataFrame(summ)
su["FDR_all460"] = multipletests(su.p_exact, method="fdr_bh")[1]
su.to_csv(R / "CD8_lipid_function_all460.tsv", sep="\t", index=False)
# Paired clonal expansion effects for every lipid program, complete universe92.
tcr = pd.read_csv(D / "CD8_programs_and_clonotypes.tsv.gz", sep="\t")
pair = tcr[tcr.paired_TCR.astype(str).str.lower().eq("true")].copy()
pair["expansion"] = np.where(pair.clone_size_in_CD8 >= 5, "Expanded", "1–4 cells")
pairrows = []
for p, dd in pair.groupby("patient_id"):
    n = dd.expansion.value_counts()
    if n.get("Expanded", 0) < 20 or n.get("1–4 cells", 0) < 20:
        continue
    for mid in lip:
        x = dd.loc[dd.expansion == "Expanded", mid].mean()
        y = dd.loc[dd.expansion == "1–4 cells", mid].mean()
        pairrows.append(
            {
                "patient_id": p,
                "module": mid,
                "expanded_mean": x,
                "nonexpanded_mean": y,
                "difference": x - y,
                "expanded_cells": int(n["Expanded"]),
                "nonexpanded_cells": int(n["1–4 cells"]),
            }
        )
pr = pd.DataFrame(pairrows)
pr.to_csv(R / "CD8_clone_lipid_all_donors.tsv", sep="\t", index=False)
ps = []
for mid, dd in pr.groupby("module"):
    ps.append(
        {
            "module": mid,
            "name": mods[mid]["name"],
            "donors": len(dd),
            "mean_difference": dd.difference.mean(),
            "positive": int((dd.difference > 0).sum()),
            "negative": int((dd.difference < 0).sum()),
            "p_exact": exact_mean_p(dd.difference),
        }
    )
ps = pd.DataFrame(ps)
ps["FDR_all92"] = multipletests(ps.p_exact, method="fdr_bh")[1]
ps.to_csv(R / "CD8_clone_lipid_all92.tsv", sep="\t", index=False)
# Clonotype-sharing across states, donor-contained counts.
nodes = []
edges = []
for p, dd in pair.groupby("patient_id"):
    st = sorted(cd8.state.unique())
    sets = {s: set(dd.loc[dd.state == s, "clone_uid"].dropna()) for s in st}
    for s in st:
        nodes.append(
            {
                "patient_id": p,
                "state": s,
                "paired_cells": int((dd.state == s).sum()),
                "clones": len(sets[s]),
            }
        )
    for s, t in itertools.combinations(st, 2):
        edges.append(
            {
                "patient_id": p,
                "state1": s,
                "state2": t,
                "shared_clones": len(sets[s] & sets[t]),
                "jaccard": (
                    len(sets[s] & sets[t]) / len(sets[s] | sets[t])
                    if len(sets[s] | sets[t])
                    else np.nan
                ),
            }
        )
pd.DataFrame(edges).to_csv(R / "CD8_state_clonotype_edges.tsv", sep="\t", index=False)
pd.DataFrame(nodes).to_csv(R / "CD8_state_clonotype_nodes.tsv", sep="\t", index=False)
# Explicit trajectory eligibility.
elig = pd.crosstab(cd8.state, cd8.patient_id)
elig.to_csv(R / "trajectory_state_donor_counts.tsv", sep="\t")
mk = pd.read_csv(D / "t_scope_annotation_markers.tsv", sep="\t")
mk[
    (
        mk.gene.isin(
            [
                "TCF7",
                "CCR7",
                "IL7R",
                "LEF1",
                "PDCD1",
                "TOX",
                "HAVCR2",
                "LAYN",
                "GZMK",
                "CD8B",
            ]
        )
    )
    & mk.t_cluster.isin([2, 8, 10, 13, 16, 17])
].to_csv(R / "trajectory_root_terminal_marker_coverage.tsv", sep="\t", index=False)
json.dump(
    {
        "decision": "not_fitted",
        "reason": "checkpoint-rich endpoint is concentrated in WT AL04 (648) and WT AL11 (84); four ALK donors together have one endpoint cell; no replicated ALK state continuum",
        "ALK_terminal_cells": 1,
        "WT_terminal_cells": 740,
        "raw_counts_and_existing_states_retained": True,
    },
    open(R / "trajectory_eligibility.json", "w"),
    indent=2,
)
sourcefiles = [
    D / "cell_scores_annotated.tsv.gz",
    D / "CD8_programs_and_clonotypes.tsv.gz",
    D / "all_features.txt",
    P / "inputs/analysis_v8/immune/module_definitions.json",
]
json.dump(
    [
        {
            "path": str(f),
            "bytes": f.stat().st_size,
            "sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
        }
        for f in sourcefiles
    ],
    open(W / "source_manifest.json", "w"),
    indent=2,
)
summary = {
    "macrophages": len(mac),
    "CD8": len(cd8),
    "donors": len(patients),
    "lipid_genes_input": len(lipgenes),
    "lipid_genes_fitted": len(names),
    "primary_rank": 4,
    "pca_display_variance": pca.explained_variance_ratio_.tolist(),
    "NMF_state_counts": cells.metabolic_state.value_counts().to_dict(),
    "partial_tests": len(su),
    "partial_FDR05": int((su.FDR_all460 < 0.05).sum()),
    "clone_tests": len(ps),
    "clone_FDR05": int((ps.FDR_all92 < 0.05).sum()),
    "trajectory": "not_fitted",
    "drug_screen": False,
}
json.dump(summary, open(R / "summary.json", "w"), indent=2)
print(json.dumps(summary), flush=True)
