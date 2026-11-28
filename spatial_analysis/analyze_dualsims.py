"""Same-cell protein/ion and spatial-block analysis; no plotting."""

from pathlib import Path
import os, json, re

os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
import numpy as np, pandas as pd
from scipy import stats, sparse
from sklearn.neighbors import NearestNeighbors
from sklearn.decomposition import PCA
from sklearn.metrics import adjusted_mutual_info_score

ROOT = Path(__file__).resolve().parents[3]
BASE = ROOT / "results/analysis_v8/spatial"
OUT = BASE / "dualsims"
OUT.mkdir(exist_ok=True)
raw = np.load(BASE / "dualsims_complete.npz")
X = raw["X"].astype(float)
names = raw["names"]
xy = raw["xy"]
ids = raw["ids"]
meta = pd.read_csv(BASE / "dualsims_cell_metadata.csv")
rng = np.random.default_rng(20261105)


def bh(p):
    p = np.asarray(p)
    order = np.argsort(p)
    q = np.empty(len(p))
    q[order] = np.minimum(
        1,
        np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[
            ::-1
        ],
    )
    return q


protein = np.flatnonzero(np.char.startswith(names, "C60:"))
ion = np.flatnonzero(np.char.startswith(names, "H2O:"))
qc = []
usable = []
for j in range(len(names)):
    dup = [str(names[k]) for k in range(j) if np.array_equal(X[:, k], X[:, j])]
    qc.append(
        dict(
            feature=names[j],
            modality="protein" if j in protein else "ion",
            nonzero_cells=int((X[:, j] > 0).sum()),
            unique_values=len(np.unique(X[:, j])),
            median=float(np.median(X[:, j])),
            duplicates_previous=";".join(dup),
        )
    )
    # Two differently named channels are identical at every cell: exclude both identities.
    ambiguous = (
        any(np.array_equal(X[:, j], X[:, k]) for k in protein if k != j)
        if j in protein
        else False
    )
    if (
        j in protein
        and not ambiguous
        and np.std(X[:, j]) > 0
        and "nuclei" not in names[j]
    ):
        usable.append(j)
pd.DataFrame(qc).to_csv(OUT / "feature_quality_and_duplicates.csv", index=False)
Praw = X[:, usable]
Iraw = X[:, ion]
P = np.log1p(Praw / np.maximum(Praw.sum(1)[:, None], 1) * 1e4)
I = np.log1p(Iraw / np.maximum(Iraw.sum(1)[:, None], 1) * 1e4)
annotation = []
for j in ion:
    label = names[j].split(": ", 1)[1].strip()
    kind = "unassigned_mz"
    family = "Unassigned"
    chain = None
    double = None
    if re.fullmatch(r"C\d+:\d+", label):
        kind = "author_assigned_lipid"
        family = "Fatty acid"
        chain, double = map(int, re.findall(r"\d+", label))
    elif re.match(r"(GD|Lyso|PG |PA |PE |Pep |PS |PI )", label):
        kind = "author_assigned_lipid"
        family = (
            "LysoPA"
            if label.startswith("LysoPA")
            else ("LysoPS" if label.startswith("Lyso PS") else label.split()[0])
        )
        m = re.search(r"(\d+):(\d+)", label)
        if m:
            chain, double = map(int, m.groups())
    elif label == "Taurodeoxycholic acid":
        kind = "author_assigned_metabolite"
        family = "Bile acid"
    elif not re.fullmatch(r"\d+(\.\d+)?", label):
        kind = "author_assigned_metabolite"
        family = label
    annotation.append(
        dict(
            feature=names[j],
            source_label=label,
            assignment=kind,
            family=family,
            total_carbon=chain,
            double_bonds=double,
            annotation_source="author-deposited feature_name; structure not independently reidentified",
        )
    )
annot = pd.DataFrame(annotation)
annot.to_csv(OUT / "ion_annotation.csv", index=False)
named = annot.assignment != "unassigned_mz"
groups = {}
for fam in annot.loc[named, "family"].unique():
    groups[fam] = np.flatnonzero((annot.family == fam).values)
groups["PUFA"] = np.flatnonzero(
    ((annot.family == "Fatty acid") & (annot.double_bonds >= 2)).values
)
Z = (I - I.mean(0)) / np.maximum(I.std(0), 1e-8)
modules = pd.DataFrame(
    {key: Z[:, sel].mean(1) for key, sel in groups.items() if len(sel) > 0}
)
meta["ion_total_signal"] = Iraw.sum(1)
meta["protein_total_signal_unique"] = Praw.sum(1)
meta["block_x"] = pd.qcut(meta.x, 5, labels=False, duplicates="drop")
meta["block_y"] = pd.qcut(meta.y, 5, labels=False, duplicates="drop")
meta["block"] = meta.block_x.astype(str) + "_" + meta.block_y.astype(str)
df = pd.concat(
    [
        meta,
        pd.DataFrame(P, columns=names[usable]),
        pd.DataFrame(I, columns=names[ion]),
        modules.add_prefix("module_"),
    ],
    axis=1,
)
df.to_csv(OUT / "same_cell_spatial_normalized_features.csv.gz", index=False)
df.groupby("Protein Cluster")[list(names[usable]) + list(names[ion])].median().to_csv(
    OUT / "protein_cluster_feature_median_logTIC.csv"
)
df.groupby("Protein Cluster")[["module_" + x for x in modules]].mean().to_csv(
    OUT / "protein_cluster_lipid_modules.csv"
)
pd.crosstab(meta["Protein Cluster"], meta["Lipmet Cluster"]).to_csv(
    OUT / "protein_ion_cluster_contingency.csv"
)
pd.DataFrame(
    {
        "module": list(groups),
        "features": [";".join(names[ion[v]]) for v in groups.values()],
    }
).to_csv(OUT / "lipid_module_definitions.csv", index=False)
correlation_rows = []
blocks = df.groupby("block")[[*names[usable], *names[ion], "x", "y"]].median()
bn = df.groupby("block").size()
blocks = blocks.loc[bn >= 10]
blocks.to_csv(OUT / "spatial_block_median_features.csv")
# Spearman residual association across 25 spatial blocks, controlling broad X/Y gradients.
pr = blocks[list(names[usable])].rank().to_numpy()
ir = blocks[list(names[ion])].rank().to_numpy()
c = blocks[["x", "y"]].rank().to_numpy()
d = np.column_stack([np.ones(len(c)), c])
pr -= d @ np.linalg.lstsq(d, pr, rcond=None)[0]
ir -= d @ np.linalg.lstsq(d, ir, rcond=None)[0]
pr /= np.maximum(np.linalg.norm(pr, axis=0), 1e-10)
ir /= np.maximum(np.linalg.norm(ir, axis=0), 1e-10)
r = pr.T @ ir
estimable = (blocks[list(names[usable])].nunique().to_numpy() > 1)[:, None] & (
    blocks[list(names[ion])].nunique().to_numpy() > 1
)[None, :]
extreme = np.zeros(r.shape)
B = 9999
for _ in range(B):
    extreme += np.abs(pr[rng.permutation(len(pr))].T @ ir) >= np.abs(r)
p = (extreme + 1) / (B + 1)
p[~estimable] = 1
q = bh(p.ravel()).reshape(p.shape)
r[~estimable] = np.nan
for a, j in enumerate(usable):
    for b, k in enumerate(ion):
        correlation_rows.append(
            dict(
                protein=names[j],
                ion=names[k],
                partial_spearman=r[a, b],
                permutation_p=p[a, b],
                FDR=q[a, b],
                estimable=bool(estimable[a, b]),
                spatial_blocks=len(blocks),
                donors=1,
                assignment=annot.iloc[b].assignment,
                family=annot.iloc[b].family,
            )
        )
C = pd.DataFrame(correlation_rows)
C.to_csv(OUT / "protein_ion_spatial_block_associations.csv", index=False)
kn = NearestNeighbors(n_neighbors=7).fit(xy)
nb = kn.kneighbors(xy, return_distance=False)[:, 1:]
W = sparse.csr_matrix(
    (np.ones(nb.size), (np.repeat(np.arange(len(xy)), 6), nb.ravel())),
    shape=(len(xy), len(xy)),
)
W = W.maximum(W.T)
MI = []
for nm, col in [
    *zip(names[ion], I.T),
    *zip(["module_" + x for x in modules], modules.to_numpy().T),
]:
    v = col - col.mean()
    mi = len(v) / W.sum() * float(v @ (W @ v)) / float(v @ v)
    MI.append(dict(feature=nm, moran_I=mi))
pd.DataFrame(MI).to_csv(OUT / "ion_module_spatial_autocorrelation.csv", index=False)
# PCA is numerical input for downstream R figures; whole-ion matrix drives components.
pc = PCA(n_components=6, random_state=20261105)
pcs = pc.fit_transform(Z)
comp = pd.DataFrame(pcs, columns=["PC" + str(i + 1) for i in range(6)])
comp.insert(0, "cell_id", ids)
comp.to_csv(OUT / "ion_PCA_coordinates.csv", index=False)
pd.DataFrame(
    pc.components_.T, index=names[ion], columns=["PC" + str(i + 1) for i in range(6)]
).to_csv(OUT / "ion_PCA_loadings.csv")
summary = dict(
    donors=1,
    donor="healthy human female age51",
    cells=len(X),
    protein_channels=len(protein),
    unique_variable_proteins_used=len(usable),
    ion_channels=len(ion),
    author_named_lipid_channels=int(
        (annot.assignment == "author_assigned_lipid").sum()
    ),
    author_named_other_channels=int(
        (annot.assignment == "author_assigned_metabolite").sum()
    ),
    unassigned_channels=int((annot.assignment == "unassigned_mz").sum()),
    spatial_blocks=len(blocks),
    protein_ion_edges_tested=len(C),
    edges_FDR05=int((C.FDR < 0.05).sum()),
    named_edges_FDR05=int(((C.FDR < 0.05) & (C.assignment != "unassigned_mz")).sum()),
    protein_ion_cluster_AMI=adjusted_mutual_info_score(
        meta["Protein Cluster"], meta["Lipmet Cluster"]
    ),
    PCA_variance=pc.explained_variance_ratio_.tolist(),
    normalization="per-cell modality-specific total ion/signal scaling to 1e4 then log1p; both Albumin/Arginase1 identical channels excluded because marker identity is ambiguous; nuclei excluded from protein denominator; distinct Alb channel retained",
    block_test="coordinate quantile 5x5 blocks, median features; partial Spearman residualized on X/Y ranks; 9999 block-row permutations; BH over every usable protein x all157 ions",
)
(OUT / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf8")
print(json.dumps(summary, indent=2), flush=True)
print(
    C[(C.FDR < 0.05) & (C.assignment != "unassigned_mz")]
    .sort_values("FDR")
    .head(12)
    .to_string(index=False),
    flush=True,
)
