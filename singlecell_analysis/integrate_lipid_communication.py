"""Full-background LIANA recurrence and independently anchored NicheNet analysis."""

from pathlib import Path
import os, json, hashlib

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import average_precision_score, roc_auc_score
from statsmodels.stats.multitest import multipletests
from threadpoolctl import threadpool_limits

threadpool_limits(2)
W = Path(__file__).resolve().parents[1]
P = W.parents[2]
O = W / "results"
R = W / "resources"
r = pd.read_csv(O / "all_donor_LIANA_results.tsv.gz", sep="\t")
donors = sorted(r.patient_id.unique())
groups = ["Macrophage", "Monocyte", "CD8"]
expr = {
    p: dict(np.load(O / "donors" / f"{p}_expression.npz", allow_pickle=False))
    for p in donors
}
genes = expr[donors[0]]["genes"].tolist()
gi = {g: i for i, g in enumerate(genes)}
cov = pd.read_csv(O / "donor_group_coverage.tsv", sep="\t")


def component_prop(pid, group, name):
    e = expr[pid]
    k = groups.index(group)
    ix = [gi.get(s, -1) for s in name.split("_")]
    if -1 in ix or e["n_cells"][k] < 20:
        return 0.0
    return float(np.min(e["prop"][k, ix]))


def component_mean(pid, group, name):
    e = expr[pid]
    k = groups.index(group)
    ix = [gi.get(s, -1) for s in name.split("_")]
    return (
        float(np.min(e["mean_log1p"][k, ix]))
        if -1 not in ix and e["n_cells"][k] >= 20
        else np.nan
    )


props = {}
means = {}
for p in donors:
    for g in groups:
        for entity in sorted(set(r.ligand_complex) | set(r.receptor_complex)):
            props[p, g, entity] = component_prop(p, g, entity)
            means[p, g, entity] = component_mean(p, g, entity)
r["ligand_prop"] = [
    props[p, s, l] for p, s, l in zip(r.patient_id, r.source, r.ligand_complex)
]
r["receptor_prop"] = [
    props[p, t, l] for p, t, l in zip(r.patient_id, r.target, r.receptor_complex)
]
r["eligible"] = r.ligand_prop.ge(0.1) & r.receptor_prop.ge(0.1)
r["specificity_percentile"] = 1.0
r["magnitude_percentile"] = 1.0
for p in donors:
    sel = r.patient_id.eq(p) & r.eligible
    r.loc[sel, "specificity_percentile"] = r.loc[sel, "specificity_rank"].rank(
        method="average", pct=True
    )
    r.loc[sel, "magnitude_percentile"] = r.loc[sel, "magnitude_rank"].rank(
        method="average", pct=True
    )
r["top10_specificity"] = r.eligible & r.specificity_percentile.le(0.10)
r["top10_magnitude"] = r.eligible & r.magnitude_percentile.le(0.10)
r["joint_top10"] = r.top10_specificity & r.top10_magnitude
r.to_csv(
    O / "all_donor_LIANA_with_eligibility.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)
keys = ["source", "target", "ligand_complex", "receptor_complex"]
summary = (
    r.groupby(keys)
    .agg(
        donors_with_resource=("patient_id", "nunique"),
        eligible_donors=("eligible", "sum"),
        top10_specificity_donors=("top10_specificity", "sum"),
        top10_magnitude_donors=("top10_magnitude", "sum"),
        joint_top10_donors=("joint_top10", "sum"),
        median_specificity_percentile=("specificity_percentile", "median"),
        median_magnitude_percentile=("magnitude_percentile", "median"),
    )
    .reset_index()
)
summary.to_csv(O / "all_interaction_donor_recurrence.tsv", sep="\t", index=False)

targets = (R / "nichenet_targets.txt").read_text().splitlines()
ligands = (R / "nichenet_ligands.txt").read_text().splitlines()
ti = {g: i for i, g in enumerate(targets)}
lt = np.memmap(
    R / "nichenet_ligand_target_float32.bin",
    mode="r",
    dtype="<f4",
    shape=(len(targets), len(ligands)),
    order="F",
)
modules = json.loads(
    (P / "inputs/analysis_v8/immune/module_definitions.json").read_text()
)["modules"]
program = next(x for x in modules if x["id"] == "R-HSA-191273")
(O / "frozen_cholesterol_program.json").write_text(
    json.dumps(program, indent=2), encoding="utf-8"
)
activity = []
coverage = []
pairweights = []
B = 100000
rng = np.random.default_rng(20261114)
for k, g in enumerate(groups):
    eps = np.array([expr[p]["prop"][k] for p in donors if expr[p]["n_cells"][k] >= 20])
    em = np.array(
        [expr[p]["mean_log1p"][k] for p in donors if expr[p]["n_cells"][k] >= 20]
    )
    min_donors = (len(eps) + 1) // 2
    present = (eps >= 0.1).sum(axis=0) >= min_donors
    bg = [x for x, i in gi.items() if present[i] and x in ti]
    bgidx = np.array([gi[x] for x in bg])
    targetidx = np.array([ti[x] for x in bg])
    y = np.array([x in program["genes"] for x in bg], dtype=float)
    assert y.sum() >= 5, (g, int(y.sum()))
    x = np.asarray(lt[targetidx, :], dtype=np.float64)
    xsum = x.sum(axis=0)
    x2 = (x * x).sum(axis=0)
    n = len(y)
    ny = y.sum()
    denom = np.sqrt(np.maximum(x2 - xsum * xsum / n, 0) * ny * (1 - ny / n))
    numerator = x[y.astype(bool)].sum(axis=0) - xsum * ny / n
    score = np.divide(numerator, denom, out=np.zeros_like(numerator), where=denom > 0)
    # Expression abundance and prior incoming regulatory weight define matched null strata.
    mean = em.mean(axis=0)[bgidx]
    incoming = x.sum(axis=1)
    eb = pd.qcut(pd.Series(mean).rank(method="first"), 5, labels=False).to_numpy()
    db = pd.qcut(pd.Series(incoming).rank(method="first"), 5, labels=False).to_numpy()
    strata = eb * 5 + db
    obsinds = np.where(y > 0)[0]
    bystrata = {s: np.where(strata == s)[0] for s in np.unique(strata)}
    counts = pd.Series(strata[obsinds]).value_counts().to_dict()
    null_ge = np.zeros(len(ligands), dtype=int)
    null_sum = np.zeros(len(ligands))
    null_sum2 = np.zeros(len(ligands))
    for b in range(0, B, 256):
        nb = min(256, B - b)
        pick = []
        for s, c in counts.items():
            pool = bystrata[s]
            # IID uniform ordered draws, rejection of within-row duplicates:
            # exactly uniform sampling without replacement within each stratum.
            z = rng.integers(0, len(pool), size=(nb, c))
            if c > 1:
                dup = np.any(np.diff(np.sort(z, axis=1), axis=1) == 0, axis=1)
                while dup.any():
                    z[dup] = rng.integers(0, len(pool), size=(dup.sum(), c))
                    dup = np.any(np.diff(np.sort(z, axis=1), axis=1) == 0, axis=1)
            pick.append(pool[z])
        pick = np.concatenate(pick, axis=1)
        ns = x[pick].sum(axis=1) - xsum * ny / n
        ns = np.divide(ns, denom, out=np.zeros_like(ns), where=denom > 0)
        null_ge += (ns >= score).sum(axis=0)
        null_sum += ns.sum(axis=0)
        null_sum2 += (ns * ns).sum(axis=0)
    null_mean = null_sum / B
    null_sd = np.sqrt(np.maximum((null_sum2 - B * null_mean**2) / (B - 1), 0))
    pval = (null_ge + 1) / (B + 1)
    for j, l in enumerate(ligands):
        activity.append(
            {
                "receiver": g,
                "ligand": l,
                "pearson": score[j],
                "aupr": average_precision_score(y, x[:, j]),
                "aupr_lift": average_precision_score(y, x[:, j]) / (ny / n),
                "auroc": roc_auc_score(y, x[:, j]),
                "matched_null_p": pval[j],
                "null_mean": null_mean[j],
                "null_sd": null_sd[j],
                "matched_z": (
                    (score[j] - null_mean[j]) / null_sd[j] if null_sd[j] > 0 else np.nan
                ),
                "background_genes": n,
                "target_genes": int(ny),
            }
        )
    for gene, i in zip(bg, targetidx):
        if gene in program["genes"]:
            for j, l in enumerate(ligands):
                pairweights.append((g, l, gene, float(lt[i, j])))
    coverage.append(
        {
            "receiver": g,
            "eligible_donors": len(eps),
            "background_min_expression_proportion": 0.1,
            "background_min_donors": min_donors,
            "background_genes": n,
            "mapped_program_genes": int(ny),
            "program_genes_in_background": [bg[i] for i in obsinds],
            "program_genes_outside_background": sorted(set(program["genes"]) - set(bg)),
        }
    )
    pd.DataFrame(
        {
            "gene": bg,
            "target": y.astype(int),
            "mean_log1p": mean,
            "regulatory_indegree_weight": incoming,
            "expression_bin": eb,
            "prior_degree_bin": db,
            "stratum": strata,
        }
    ).to_csv(O / f"{g}_NicheNet_background.tsv", sep="\t", index=False)
    print("NICHE", g, "bg", n, "target", int(ny), flush=True)
a = pd.DataFrame(activity)
a["FDR_all_receiver_ligands"] = multipletests(a.matched_null_p, method="fdr_bh")[1]
a.to_csv(O / "all_NicheNet_ligand_activities.tsv", sep="\t", index=False)
(O / "NicheNet_gene_coverage.json").write_text(
    json.dumps(coverage, indent=2), encoding="utf-8"
)
pd.DataFrame(
    pairweights, columns=["receiver", "ligand", "gene", "prior_regulatory_potential"]
).to_csv(
    O / "all_program_ligand_target_weights.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)
s = summary.merge(
    a,
    left_on=["target", "ligand_complex"],
    right_on=["receiver", "ligand"],
    how="left",
    validate="many_to_one",
)
s["nichenet_prior_available"] = s.pearson.notna()
s["conserved_available"] = s.eligible_donors.ge(7)
s["rank_recurrent"] = s.top10_specificity_donors.ge(6) & s.top10_magnitude_donors.ge(6)
s["regulatory_enriched"] = s.FDR_all_receiver_ligands.lt(0.05) & s.pearson.gt(0)
s["selected_axis"] = (
    s.source.ne(s.target)
    & s.conserved_available
    & s.rank_recurrent
    & s.regulatory_enriched
)
s = s.sort_values(
    [
        "selected_axis",
        "regulatory_enriched",
        "eligible_donors",
        "top10_specificity_donors",
        "aupr_lift",
    ],
    ascending=[False, False, False, False, False],
)
s.to_csv(O / "complete_LR_regulatory_integration.tsv", sep="\t", index=False)
# Non-selected source-target pairs stay in the full table. Main network selection is pre-defined above.
sel = s[s.selected_axis].copy()
sel.to_csv(O / "selected_lipid_communication_axes.tsv", sep="\t", index=False)
# Donor-level association is descriptive and separately multiplicity-corrected across all available axes.
assoc = []
for row in s[
    s.conserved_available & s.nichenet_prior_available & s.source.ne(s.target)
].itertuples():
    v = r[
        (r.source == row.source)
        & (r.target == row.target)
        & (r.ligand_complex == row.ligand_complex)
        & (r.receptor_complex == row.receptor_complex)
    ].copy()
    v = v.merge(
        cov[cov.cell_type.eq(row.target)][["patient_id", "cholesterol_program_score"]],
        on="patient_id",
    )
    if (
        len(v) >= 7
        and v.lr_means.nunique() > 2
        and v.cholesterol_program_score.nunique() > 2
    ):
        rho, p = stats.spearmanr(v.lr_means, v.cholesterol_program_score)
        assoc.append(
            {
                "source": row.source,
                "target": row.target,
                "ligand": row.ligand_complex,
                "receptor": row.receptor_complex,
                "donors": len(v),
                "rho": rho,
                "p_value": p,
            }
        )
c = pd.DataFrame(assoc)
if len(c):
    c["FDR_all_axes"] = multipletests(c.p_value, method="fdr_bh")[1]
c.to_csv(O / "all_donor_signal_program_associations.tsv", sep="\t", index=False)
report = {
    "status": "completed",
    "LIANA_donor_rows": len(r),
    "all_unique_axes": len(s),
    "donors": len(donors),
    "included_cells": int(cov.n_cells.sum()),
    "excluded_low_count_cells": 8,
    "nichenet_ligands": len(ligands),
    "NicheNet_tests": len(a),
    "matched_permutations": B,
    "NicheNet_FDR_significant": int(a.FDR_all_receiver_ligands.lt(0.05).sum()),
    "selected_axes": len(sel),
    "selected_ligands": sel.ligand_complex.unique().tolist(),
    "selected_receivers": sel.target.unique().tolist(),
    "donor_program_associations_tested": len(c),
    "donor_program_FDR_significant": (
        int(c.FDR_all_axes.lt(0.05).sum()) if len(c) else 0
    ),
    "main_selection": "non-autocrine; ligand/receptor complex all subunits detected in>=10% cells in>=7donors; specificity top10% in>=6 and magnitude top10% in>=6donors; NicheNet positive Pearson and full-family matched gene-set FDR<.05",
}
(O / "communication_summary.json").write_text(
    json.dumps(report, indent=2), encoding="utf-8"
)
print(json.dumps(report, indent=2), flush=True)
