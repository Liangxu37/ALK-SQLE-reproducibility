"""Patient-replicated immune program and clonotype analysis; all tested outputs retained."""

from pathlib import Path
import itertools, json, hashlib
import numpy as np, pandas as pd
from scipy import stats
from threadpoolctl import threadpool_limits

threadpool_limits(2)
ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results/analysis_v8/immune"
INP = ROOT / "inputs/analysis_v8/immune"
ann = {
    0: ("CD4_memory", "CD3D/IL7R/CCR7; CD4 > CD8B"),
    1: ("Mixed_T_myeloid", "NEAT1/S100A9/SPP1; weak lineage specificity"),
    2: ("CD8_stress", "CD3D/CD8A/CD8B/IFNG/ZNF683 and heat-shock markers"),
    3: ("Mixed_CD4_CD8_memory", "CD3D with CD4 and CD8; unresolved within cluster"),
    4: ("NK_cytotoxic", "GNLY/KLRD1/FGFBP2/FCGR3A; low CD3D/CD8B"),
    5: ("CD4_memory", "CD3D/IL7R; CD4 > CD8B"),
    6: ("Treg", "FOXP3/IL2RA/CTLA4"),
    7: ("Treg", "FOXP3/IL2RA/CTLA4"),
    8: ("CD8_GZMK", "CD3D/CD8A/CD8B/GZMK"),
    9: ("CD4_CXCL13", "CD4/TCF7/CXCL13; low CD8B"),
    10: ("CD8_GZMK", "CD3D/CD8A/CD8B/GZMK"),
    11: ("CD4_CXCL13_stress", "CD4/CXCL13 and HSP; low CD8B"),
    12: ("CD4_memory", "CD3D/IL7R/CD4; low CD8B"),
    13: ("CD8_IG_high", "CD3D/CD8A/CD8B; immunoglobulin-high state retained"),
    14: ("Cycling_T_mixed", "MKI67/TYMS/TOP2A and mixed CD4/CD8"),
    15: ("NK_gamma_delta_like", "TRDC/GNLY/KLRD1; low CD3D/CD8B"),
    16: ("CD8_GZMK_stress", "CD3D/CD8A/CD8B/GZMK and HSP"),
    17: ("CD8_checkpoint_rich", "CD3D/CD8A/CD8B/PDCD1/LAYN/ITGAE"),
    18: ("NK_gamma_delta_like", "TRDC/GNLY/KLRD1; low CD3D/CD8B"),
    19: ("NK_cytotoxic", "KLRD1/GNLY/FCGR3A; low CD3D/CD8B"),
    20: ("Cycling_myeloid_mixed", "CST3/LYZ/HLA-DRA; low T markers"),
    21: ("NK_cytotoxic", "KLRD1/GNLY/FGFBP2; low CD3D/CD8B"),
    22: ("Treg", "FOXP3/IL2RA/CTLA4"),
    23: ("Treg_myeloid_mixed", "FOXP3/IL2RA but myeloid transcripts; 30 cells"),
}
at = pd.DataFrame(
    [
        {
            "t_cluster": k,
            "state": v[0],
            "marker_basis": v[1],
            "primary_CD8": k in [2, 8, 10, 13, 16, 17],
        }
        for k, v in ann.items()
    ]
)
at.to_csv(INP / "tcell_subcluster_annotation_frozen.tsv", sep="\t", index=False)
sc = pd.read_csv(
    OUT / "all_immune_cell_program_scores.tsv.gz", sep="\t", low_memory=False
)
tm = pd.read_csv(
    OUT / "t_scope_cluster_metadata.tsv.gz", sep="\t", usecols=["cell_id", "t_cluster"]
)
sc = sc.merge(tm, on="cell_id", how="left", validate="one_to_one").merge(
    at, on="t_cluster", how="left", validate="many_to_one"
)
sc["compartment_v8"] = sc.compartment
sc.loc[sc.primary_CD8.fillna(False), "compartment_v8"] = "CD8"
sc["group"] = np.where(
    sc.patient_id.isin(["AL05", "AL06", "AL10", "AL12"]), "ALK", "WT"
)
sc.to_csv(
    OUT / "cell_scores_annotated.tsv.gz", sep="\t", index=False, compression="gzip"
)
sc[
    [
        "cell_id",
        "patient_id",
        "group",
        "original_barcode",
        "conservative_lineage",
        "cluster",
        "t_cluster",
        "state",
        "compartment_v8",
        "primary_CD8",
    ]
].to_csv(
    OUT / "cell_analysis_metadata.tsv.gz", sep="\t", index=False, compression="gzip"
)
sc.groupby(["patient_id", "group", "compartment_v8"], dropna=False).size().rename(
    "cells"
).reset_index().to_csv(OUT / "patient_compartment_cells.tsv", sep="\t", index=False)
mods = pd.read_csv(OUT / "module_coverage.tsv", sep="\t")
names = mods.module.tolist()
module_map = mods.set_index("module").to_dict("index")
patient = (
    sc.groupby(["patient_id", "group", "compartment_v8"])[names].mean().reset_index()
)
patient.to_csv(OUT / "patient_compartment_program_scores.tsv", sep="\t", index=False)
sc.groupby(["patient_id", "group", "state"])[names].mean().reset_index().to_csv(
    OUT / "patient_Tstate_program_scores.tsv", sep="\t", index=False
)


def bh(p):
    p = np.array(p, dtype=float)
    order = np.argsort(p)
    q = np.empty_like(p)
    q[order] = np.minimum(
        1,
        np.minimum.accumulate((p[order] * len(p) / np.arange(1, len(p) + 1))[::-1])[
            ::-1
        ],
    )
    return q


def compare(tab, features, category):
    records = []
    tab = tab.sort_values("patient_id")
    isalk = (tab.group == "ALK").to_numpy()
    n = int(isalk.sum())
    N = len(tab)
    if n < 2 or N - n < 2:
        return records
    masks = np.array(
        [np.isin(np.arange(N), x) for x in itertools.combinations(range(N), n)]
    )
    contrasts = masks / n - (1 - masks) / (N - n)
    for m in features:
        vals = tab[m].to_numpy(float)
        if not np.isfinite(vals).all():
            continue
        d = vals[isalk].mean() - vals[~isalk].mean()
        null = contrasts @ vals
        p = float(np.mean(np.abs(null) >= abs(d) - 1e-12))
        records.append(
            dict(
                compartment=category,
                module=m,
                ALK_mean=vals[isalk].mean(),
                WT_mean=vals[~isalk].mean(),
                difference_ALK_minus_WT=d,
                p_exact=p,
                permutations=len(null),
                n_ALK=n,
                n_WT=N - n,
            )
        )
    return records


tests = []
for comp in ["Macrophage", "Monocyte", "CD8"]:
    test_names = (
        names
        if comp == "CD8"
        else mods[mods.family == "Reactome_lipid_metabolism"].module.tolist()
    )
    tests.extend(compare(patient[patient.compartment_v8 == comp], test_names, comp))
res = pd.DataFrame(tests).merge(mods[["module", "name", "family"]], on="module")
res["test_family"] = np.where(
    res.family == "Reactome_lipid_metabolism", "lipid_programs", "CD8_function_programs"
)
res["FDR"] = res.groupby(["compartment", "test_family"]).p_exact.transform(bh)
res.to_csv(OUT / "patient_program_group_tests_all.tsv", sep="\t", index=False)
# Actual paired TCR, donor-private clone identities; CD8 denominator explicitly linked.
tcr = pd.read_csv(
    OUT / "TCR_productive_pairing_all_barcodes.tsv.gz", sep="\t", low_memory=False
)
cd8 = sc[sc.compartment_v8 == "CD8"].copy()
t = cd8.merge(
    tcr[(tcr.paired_ab == True) & tcr.cell_id.notna()][
        ["cell_id", "clone_uid", "paired_clone_key", "publisher_clone_ids"]
    ],
    on="cell_id",
    how="left",
    validate="one_to_one",
)
t["paired_TCR"] = t.clone_uid.notna()
t["clone_size_in_CD8"] = (
    t.groupby(["patient_id", "clone_uid"])
    .cell_id.transform("size")
    .fillna(0)
    .astype(int)
)
t["clone_bin"] = pd.cut(
    t.clone_size_in_CD8,
    bins=[-1, 0, 1, 4, 9, 19, np.inf],
    labels=["no_paired_TCR", "singleton", "2-4", "5-9", "10-19", "20+"],
)
t.to_csv(
    OUT / "CD8_programs_and_clonotypes.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)
clones = (
    t[t.paired_TCR]
    .groupby(["patient_id", "group", "clone_uid", "paired_clone_key"])
    .agg(
        cells=("cell_id", "size"), states=("state", lambda x: ";".join(sorted(set(x))))
    )
    .reset_index()
)
clones.to_csv(OUT / "CD8_clonotype_table.tsv", sep="\t", index=False)
t.groupby(["patient_id", "group", "clone_bin"], observed=True).size().rename(
    "cells"
).reset_index().to_csv(OUT / "CD8_clone_bins_patient.tsv", sep="\t", index=False)


def repertoire(v):
    prob = v / v.sum()
    return dict(
        observed_clones=len(v),
        shannon_entropy=float(-(prob * np.log(prob)).sum()),
        effective_clones=float(np.exp(-(prob * np.log(prob)).sum())),
        simpson_concentration=float((prob**2).sum()),
        expanded_ge2_fraction=float(v[v >= 2].sum() / v.sum()),
        expanded_ge5_fraction=float(v[v >= 5].sum() / v.sum()),
        largest_clone_fraction=float(v.max() / v.sum()),
    )


metrics = []
rng = np.random.default_rng(20261105)
min_depth = int(t[t.paired_TCR].groupby("patient_id").size().min())
rare = []
for p, g in t.groupby("patient_id"):
    linked = g[g.paired_TCR]
    values = linked.clone_uid.value_counts().values
    if len(values) == 0:
        continue
    metrics.append(
        dict(
            patient_id=p,
            group=g.group.iloc[0],
            RNA_CD8=len(g),
            paired_TCR_cells=len(linked),
            paired_fraction=len(linked) / len(g),
            **repertoire(values),
        )
    )
    ids = linked.clone_uid.to_numpy()
    rep = []
    for i in range(500):
        _, vc = np.unique(rng.choice(ids, min_depth, replace=False), return_counts=True)
        rep.append(repertoire(vc))
    for key in rep[0]:
        a = np.array([r[key] for r in rep])
        rare.append(
            dict(
                patient_id=p,
                group=g.group.iloc[0],
                metric=key,
                depth=min_depth,
                repeats=500,
                mean=a.mean(),
                q025=np.quantile(a, 0.025),
                q975=np.quantile(a, 0.975),
            )
        )
met = pd.DataFrame(metrics)
met.to_csv(OUT / "CD8_repertoire_by_patient.tsv", sep="\t", index=False)
rr = pd.DataFrame(rare)
rr.to_csv(OUT / "CD8_repertoire_rarefied.tsv", sep="\t", index=False)
tests = compare(
    met, [x for x in met if x not in ["patient_id", "group"]], "observed_CD8_repertoire"
)
rp = rr.pivot(
    index=["patient_id", "group"], columns="metric", values="mean"
).reset_index()
tests += compare(
    rp,
    [x for x in rp if x not in ["patient_id", "group"]],
    "depth_matched_CD8_repertoire",
)
tr = pd.DataFrame(tests)
tr["FDR"] = tr.groupby("compartment").p_exact.transform(bh)
tr.to_csv(OUT / "CD8_repertoire_group_tests.tsv", sep="\t", index=False)
# Expand/nonexpanded functional comparison within each donor, preserving paired unit.
function_names = mods[mods.family != "Reactome_lipid_metabolism"].module.tolist()
paired = []
for p, g in t[t.paired_TCR].groupby("patient_id"):
    yes = g[g.clone_size_in_CD8 >= 5]
    no = g[g.clone_size_in_CD8 < 5]
    for f in function_names:
        paired.append(
            dict(
                patient_id=p,
                group=g.group.iloc[0],
                module=f,
                expanded_cells=len(yes),
                nonexpanded_cells=len(no),
                expanded_mean=yes[f].mean(),
                nonexpanded_mean=no[f].mean(),
                difference=yes[f].mean() - no[f].mean(),
            )
        )
pd.DataFrame(paired).to_csv(
    OUT / "CD8_expanded_function_within_patient.tsv", sep="\t", index=False
)
# Matched patient macrophage lipid / CD8 functional associations. Shared genes retained in source column.
a = patient[patient.compartment_v8 == "Macrophage"].set_index("patient_id")
b = patient[patient.compartment_v8 == "CD8"].set_index("patient_id")
ids = sorted(set(a.index) & set(b.index))
n = len(ids)
perms = np.array([rng.permutation(n) for _ in range(9999)])
group = np.array([a.loc[p, "group"] == "ALK" for p in ids])
assocs = []
lipids = mods[mods.family == "Reactome_lipid_metabolism"].module
for lm in lipids:
    xx = stats.rankdata(a.loc[ids, lm])
    xc = xx - xx.mean()
    for fm in function_names:
        yy = stats.rankdata(b.loc[ids, fm])
        yc = yy - yy.mean()
        den = np.sqrt((xc @ xc) * (yc @ yc))
        if not den:
            continue
        rho = float((xc @ yc) / den)
        null = (yc[perms] @ xc) / den
        pval = float((1 + np.count_nonzero(np.abs(null) >= abs(rho) - 1e-12)) / 10000)
        xadj = xx.copy()
        yadj = yy.copy()
        for lab in [True, False]:
            xadj[group == lab] -= xx[group == lab].mean()
            yadj[group == lab] -= yy[group == lab].mean()
        denadj = np.sqrt((xadj @ xadj) * (yadj @ yadj))
        rhoa = float((xadj @ yadj) / denadj) if denadj else np.nan
        shared = set(module_map[lm]["genes"].split(";")) & set(
            module_map[fm]["genes"].split(";")
        )
        assocs.append(
            dict(
                lipid_module=lm,
                CD8_module=fm,
                n_patients=n,
                spearman_rho=rho,
                p_permutation=pval,
                group_adjusted_rank_correlation=rhoa,
                shared_genes=";".join(sorted(shared)),
            )
        )
ar = pd.DataFrame(assocs)
ar["FDR_all_pairs"] = bh(ar.p_permutation)
ar.to_csv(OUT / "Macrophage_CD8_patient_associations_all.tsv", sep="\t", index=False)
summary = dict(
    QC_retained_cells=90648,
    immune_scored_cells=len(sc),
    T_scope_cells=len(tm),
    primary_CD8_cells=len(cd8),
    primary_CD8_clusters=[2, 8, 10, 13, 16, 17],
    macrophage_cells=int((sc.compartment_v8 == "Macrophage").sum()),
    monocyte_cells=int((sc.compartment_v8 == "Monocyte").sum()),
    TCR_paired_CD8_cells=int(t.paired_TCR.sum()),
    rarefaction_depth=min_depth,
    patients=9,
    groups={"ALK": 4, "WT": 5},
    lipid_modules=len(lipids),
    immune_modules=len(function_names),
    group_tests=len(res),
    cross_compartment_tests=len(ar),
    significant_programs_FDR05=int((res.FDR < 0.05).sum()),
    significant_associations_FDR05=int((ar.FDR_all_pairs < 0.05).sum()),
)
(OUT / "patient_analysis_summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary))
