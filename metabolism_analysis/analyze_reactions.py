"""Human-GEM reaction capacities and reporter-metabolite transcriptional neighborhoods.
No flux fitting, new gene DE, target ranking, compound search, or docking.
"""

from pathlib import Path
from collections import defaultdict
from itertools import combinations
import ast, re, json, hashlib, math
import numpy as np
import pandas as pd
from scipy.stats import norm

W = Path(__file__).resolve().parents[1]
P = W.parents[2]
O = W / "results"
O.mkdir(exist_ok=True)
M = json.loads((W / "downloads/model_parsed.json").read_text())
gene_ids = {g["id"]: g["name"] for g in M["genes"]}
metabolites = {m["id"]: m for m in M["metabolites"]}
rxns = {r["id"]: r for r in M["reactions"]}
sourcefiles = []


def read(rel):
    f = P / rel
    sourcefiles.append(f)
    return pd.read_csv(f, sep="\t", low_memory=False)


def save(df, name):
    df.to_csv(O / name, sep="\t", index=False)


def bh(p):
    p = np.asarray(p, float)
    r = np.argsort(p)
    q = np.empty(len(p))
    q[r] = np.minimum.accumulate((p[r] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return q.clip(0, 1)


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


rule_nodes = {}
rule_genes = {}
rule_symbols = {}
rows = []
all_programs = defaultdict(set)
for r in rxns.values():
    rule = r.get("gene_reaction_rule", "").strip()
    ids = set(re.findall(r"ENSG\d+", rule))
    syms = {gene_ids[x] for x in ids}
    if rule and rule not in rule_nodes:
        rule_nodes[rule] = ast.parse(rule, mode="eval").body
        rule_genes[rule] = ids
        rule_symbols[rule] = syms
    symbolrule = re.sub(r"ENSG\d+", lambda x: gene_ids[x[0]], rule)
    for s in r["subsystem"]:
        all_programs[s].update(syms)
    rows.append(
        {
            "reaction": r["id"],
            "name": r["name"],
            "subsystem": "|".join(r["subsystem"]),
            "gpr_ensembl": rule,
            "gpr_symbols": symbolrule,
            "n_gpr_genes": len(ids),
            "lower_bound": r["lower_bound"],
            "upper_bound": r["upper_bound"],
            "metabolites": json.dumps(dict(r["metabolites"])),
        }
    )
reaction_table = pd.DataFrame(rows)
save(reaction_table, "HumanGEM_reaction_catalog.tsv")
sterol = reaction_table[
    reaction_table.subsystem.str.contains("Cholesterol biosynthesis")
].copy()
save(sterol, "sterol_reaction_catalog.tsv")
shared = {s: sorted(gs) for s, gs in all_programs.items()}
(O / "HumanGEM_subsystem_gene_sets.json").write_text(
    json.dumps(shared, indent=2), encoding="utf-8"
)
sterol_genes = set(g for r in sterol.gpr_ensembl for g in rule_symbols.get(r, set()))
(O / "sterol_gene_set.json").write_text(
    json.dumps(
        {
            "source": "Human-GEM v2.1.1",
            "rule": "Union of all reactions in Cholesterol biosynthesis 1/2/3 subsystems",
            "reaction_count": len(sterol),
            "genes": sorted(sterol_genes),
        },
        indent=2,
    )
)


# Strict complete-rule coverage. Missing expression never maps to zero.
def evalrule(node, x, mode):
    if isinstance(node, ast.Name):
        return x[gene_ids[node.id]]
    vv = np.vstack([evalrule(n, x, mode) for n in node.values])
    if isinstance(node.op, ast.And):
        return vv.min(axis=0)
    if isinstance(node.op, ast.Or):
        return vv.max(axis=0) if mode == "max" else np.logaddexp2.reduce(vv, axis=0)
    raise ValueError(ast.dump(node))


mouse = read("results/analysis_v8/hepatic/mouse_gene_DE_human_orthologs.tsv")
# Frozen annotation contains multiple rows for 10 symbols: resolve independently of DE P.
mouse = mouse.sort_values(
    ["human_symbol", "logCPM", "gene_id"],
    ascending=[True, False, True],
    na_position="last",
)
ambig = mouse[mouse.human_symbol.duplicated(False)].copy()
ambig["selected"] = ~ambig.human_symbol.duplicated()
save(ambig, "mouse_ortholog_duplicate_resolution.tsv")
mouse = mouse.drop_duplicates("human_symbol")
mouse = mouse[mouse.tested.eq(True) & mouse.PValue.notna()]
x = read("results/analysis_v8/hepatic/mouse_logCPM.tsv").merge(
    mouse[["gene_id", "human_symbol"]], on="gene_id", validate="one_to_one"
)
mouse_x = x.set_index("human_symbol").drop(columns="gene_id")
mouse_md = read("results/analysis_v8/hepatic/mouse_sample_metadata_frozen.tsv").rename(
    columns={"group": "treatment"}
)
mouse_md["cell_line"] = "ICR liver"
mouse_md["duration_h"] = 168
acute_x = read(
    "results/analysis_v4/lorlatinib_tumor/acute/analysis_normalized_counts.tsv.gz"
).set_index("gene_symbol")
acute_x = np.log2(acute_x + 1)
acute_md = read("results/analysis_v4/lorlatinib_tumor/acute/sample_metadata.tsv")
dt_x = read(
    "inputs/analysis_v4/lorlatinib_tumor/GSE188406_gene_log2_SSTRMA.tsv.gz"
).set_index("gene_symbol")
dt_md = read("results/analysis_v4/lorlatinib_tumor/dt/sample_metadata.tsv")
comparisons = read(
    "work/20261114_跨药物机制与靶点审查/tumor_bridge/contrast_metadata.tsv"
)
comparisons = comparisons[comparisons.primary_exposure_contrast].copy()
mouse_comp = pd.DataFrame(
    [
        dict(
            model="mouse__ICR_liver__168h__Crizotinib_vs_Control",
            cell_line="ICR liver",
            duration_h=168,
            drug="Crizotinib",
            dataset="GSE299455",
            state="mouse",
            compartment="ICR liver",
            reference_drug="Control",
            n_treated=3,
            n_reference=3,
        )
    ]
)
comparisons = pd.concat([mouse_comp, comparisons], ignore_index=True)
save(comparisons, "primary_comparisons.tsv")
blocks = {
    "mouse": (mouse_x, mouse_md),
    "acute": (acute_x, acute_md),
    "dt": (dt_x, dt_md),
}
coverage = []
effects = []
subsystem_effects = []
capacity_sets = {}
unique_specs = {}
for state, (xx, md) in blocks.items():
    assert xx.index.is_unique and set(xx.columns) == set(md.sample_id)
    xx = xx[md.sample_id]
    obs = set(xx.index)
    xdict = {g: xx.loc[g].to_numpy(float) for g in obs & set(gene_ids.values())}
    cap = {}
    cap_alt = {}
    for rule, node in rule_nodes.items():
        present = rule_symbols[rule] & obs
        full = present == rule_symbols[rule]
        coverage.append(
            {
                "state": state,
                "gpr": rule,
                "gpr_symbols": re.sub(r"ENSG\d+", lambda m: gene_ids[m[0]], rule),
                "n_genes": len(rule_symbols[rule]),
                "n_measured": len(present),
                "complete": full,
                "missing_genes": "|".join(sorted(rule_symbols[rule] - obs)),
            }
        )
        if full:
            cap[rule] = evalrule(node, xdict, "max")
            cap_alt[rule] = evalrule(node, xdict, "sum")
    cap = pd.DataFrame(cap, index=xx.columns).T
    cap.index.name = "gpr"
    alt = pd.DataFrame(cap_alt, index=xx.columns).T
    alt.index.name = "gpr"
    cap.to_csv(O / f"{state}_GPR_sample_log2_capacity.tsv.gz", sep="\t")
    alt.to_csv(O / f"{state}_GPR_ORsum_sample_log2_capacity.tsv.gz", sep="\t")
    capacity_sets[state] = (cap, alt, md)
    for c in comparisons[comparisons.state.eq(state)].itertuples():
        a = md[
            (md.cell_line.eq(c.cell_line))
            & (md.duration_h.eq(c.duration_h))
            & md.treatment.eq(c.drug)
        ].sample_id.to_list()
        b = md[
            (md.cell_line.eq(c.cell_line))
            & (md.duration_h.eq(c.duration_h))
            & md.treatment.eq("Control")
        ].sample_id.to_list()
        assert len(a) == len(b) == 3
        matrix = cap[b + a].to_numpy()
        observed = matrix[:, 3:].mean(1) - matrix[:, :3].mean(1)
        vals = []
        for comb in combinations(range(6), 3):
            inds = list(comb)
            other = [i for i in range(6) if i not in inds]
            vals.append(matrix[:, inds].mean(1) - matrix[:, other].mean(1))
        pv = (np.abs(np.array(vals)) >= np.abs(observed)[None, :] - 1e-12).mean(0)
        result = pd.DataFrame(
            {
                "gpr": cap.index,
                "effect": observed,
                "exact_label_p": pv,
                "exact_label_BH": bh(pv),
                "effect_ORsum": alt[a].mean(1) - alt[b].mean(1),
                "control_mean_log2_capacity": cap[b].mean(1),
                "treated_mean_log2_capacity": cap[a].mean(1),
            }
        )
        result["model"] = c.model
        result["state"] = state
        result["drug"] = c.drug
        result["cell_line"] = c.cell_line
        result["duration_h"] = c.duration_h
        effects.append(result.reset_index(drop=True))
        # Equal weight per distinct GPR, so repeated reactions do not inflate a subsystem.
        for subsystem in sorted(all_programs):
            rr = reaction_table[
                reaction_table.subsystem.str.split("|").apply(lambda z: subsystem in z)
            ]
            rules = sorted(set(rr.gpr_ensembl) & set(cap.index))
            if not rules:
                continue
            individual = cap.loc[rules, b + a].mean(axis=0).to_numpy()
            obs_diff = individual[3:].mean() - individual[:3].mean()
            perm = [
                individual[list(ids)].mean()
                - individual[[i for i in range(6) if i not in ids]].mean()
                for ids in combinations(range(6), 3)
            ]
            subsystem_effects.append(
                {
                    "model": c.model,
                    "state": state,
                    "drug": c.drug,
                    "cell_line": c.cell_line,
                    "duration_h": c.duration_h,
                    "subsystem": subsystem,
                    "n_unique_gpr": len(rules),
                    "n_reactions_complete": len(rr[rr.gpr_ensembl.isin(rules)]),
                    "n_reactions_total": len(rr),
                    "mean_log2_capacity_change": obs_diff,
                    "exact_label_p": np.mean(np.abs(perm) >= abs(obs_diff) - 1e-12),
                    "fraction_gpr_up": float(
                        (result.set_index("gpr").loc[rules, "effect"] > 0).mean()
                    ),
                }
            )
    print("capacity", state, len(cap), "unique GPR", flush=True)
save(pd.DataFrame(coverage), "GPR_coverage_all.tsv")
eff = pd.concat(effects, ignore_index=True)
save(eff, "GPR_effects_all_primary.tsv.gz")
ss = pd.DataFrame(subsystem_effects)
ss["exact_label_BH"] = ss.groupby("model").exact_label_p.transform(lambda p: bh(p))
save(ss, "subsystem_capacity_all.tsv")
reaction_effects = eff.merge(
    reaction_table,
    left_on="gpr",
    right_on="gpr_ensembl",
    how="left",
    validate="many_to_many",
)
save(reaction_effects, "reaction_effects_all_primary.tsv.gz")
save(
    reaction_effects[reaction_effects.reaction.isin(sterol.reaction)],
    "sterol_reaction_effects.tsv",
)

# Gene–reaction–metabolite neighborhood: unique genes, explicit compartments.
neighbors = defaultdict(set)
met_rxn = defaultdict(set)
met_subsys = defaultdict(set)
for r in rxns.values():
    syms = rule_symbols.get(r.get("gene_reaction_rule", ""), set())
    for mid, coef in r["metabolites"]:
        neighbors[mid].update(syms)
        met_rxn[mid].add(r["id"])
        met_subsys[mid].update(r["subsystem"])
neigh = pd.DataFrame(
    [
        {
            "metabolite": mid,
            "name": metabolites[mid]["name"],
            "compartment": metabolites[mid]["compartment"],
            "formula": metabolites[mid].get("formula", ""),
            "n_neighbor_genes": len(gs),
            "genes": "|".join(sorted(gs)),
            "reactions": "|".join(sorted(met_rxn[mid])),
            "subsystems": "|".join(sorted(met_subsys[mid])),
        }
        for mid, gs in neighbors.items()
    ]
)
save(neigh, "metabolite_gene_neighborhoods.tsv")
geo = read("work/20261114_跨药物机制与靶点审查/tumor_bridge/gene_effects_all.tsv.gz")
geo = geo[geo.primary_exposure_contrast].rename(
    columns={"gene_key": "symbol", "p_value": "p", "effect": "logFC"}
)
mg = mouse[["human_symbol", "PValue", "logFC"]].rename(
    columns={"human_symbol": "symbol", "PValue": "p"}
)
mg["model"] = mouse_comp.model.iloc[0]
gene_df = pd.concat([mg, geo[["symbol", "p", "logFC", "model"]]], ignore_index=True)
assert not gene_df.duplicated(["model", "symbol"]).any()
report = []
B = 20000
rng = np.random.default_rng(271205120)
all_metabolic = set(gene_ids.values())
for model, gg in gene_df.groupby("model", sort=False):
    gg = gg[gg.symbol.isin(all_metabolic) & gg.p.notna() & gg.logFC.notna()].set_index(
        "symbol"
    )
    # Full measured metabolic-gene background; P=0/1 numeric endpoints clipped.
    z = norm.isf(gg.p.clip(1e-15, 1 - 1e-15).to_numpy())
    glist = list(gg.index)
    gindex = {g: i for i, g in enumerate(glist)}
    avail = set(glist)
    rows = []
    for met in neigh.itertuples():
        allgs = neighbors[met.metabolite]
        gs = sorted(allgs & avail)
        k = len(gs)
        if k < 3 or k / len(allgs) < 0.75:
            continue
        inds = [gindex[g] for g in gs]
        rows.append(
            {
                "metabolite": met.metabolite,
                "name": met.name,
                "compartment": met.compartment,
                "subsystems": met.subsystems,
                "n_measured_genes": k,
                "n_all_neighbor_genes": len(allgs),
                "coverage": k / len(allgs),
                "raw_reporter_score": float(z[inds].sum() / np.sqrt(k)),
                "mean_logFC": float(gg.loc[gs, "logFC"].mean()),
                "median_logFC": float(gg.loc[gs, "logFC"].median()),
                "fraction_up": float((gg.loc[gs, "logFC"] > 0).mean()),
                "genes": "|".join(gs),
            }
        )
    rr = pd.DataFrame(rows)
    ks = rr.n_measured_genes.unique()
    # Size-matched gene-set randomization, each draw without replacement.
    # This is a competitive metabolic-neighborhood null, not a treatment-label null.
    for k in ks:
        null = np.empty(B)
        for j in range(B):
            null[j] = z[rng.choice(len(z), int(k), replace=False)].sum() / np.sqrt(k)
        idx = rr.n_measured_genes.eq(k)
        ob = rr.loc[idx, "raw_reporter_score"].to_numpy()
        nullsort = np.sort(null)
        rr.loc[idx, "competitive_p"] = (
            1 + B - np.searchsorted(nullsort, ob, side="left")
        ) / (B + 1)
        rr.loc[idx, "background_mean"] = null.mean()
        rr.loc[idx, "background_sd"] = null.std(ddof=1)
        rr.loc[idx, "reporter_z"] = (ob - null.mean()) / null.std(ddof=1)
    rr["competitive_BH_all_metabolites"] = bh(rr.competitive_p)
    rr["model"] = model
    rr["background_genes"] = len(z)
    rr["null_draws"] = B
    report.append(rr)
    print(
        "reporters",
        model,
        len(rr),
        "sig",
        int((rr.competitive_BH_all_metabolites < 0.05).sum()),
        flush=True,
    )
rep = pd.concat(report, ignore_index=True)
save(rep, "reporter_metabolites_all_primary.tsv.gz")
save(
    rep[rep.subsystems.str.contains("Cholesterol biosynthesis")],
    "sterol_reporter_metabolites.tsv",
)

# L1000: preserve differential z as z; project each unique GPR's measured genes by mean.
lincs = read(
    "work/20261114_跨药物机制与靶点审查/host_cross_drug/gene_condition_z_all12327.tsv.gz"
)
lr = []
for sid, lg in lincs.groupby("sig_id", sort=False):
    assert lg.gene_symbol.is_unique
    lx = lg.set_index("gene_symbol")
    row = lg.iloc[0]
    for rule in sterol.gpr_ensembl.unique():
        genes = sorted(rule_symbols[rule])
        present = [g for g in genes if g in lx.index]
        if not present:
            continue
        lr.append(
            {
                "sig_id": sid,
                "drug": row.drug,
                "project": row.project,
                "dose_uM": row.dose_uM,
                "gpr": rule,
                "genes": "|".join(genes),
                "n_genes": len(genes),
                "n_measured": len(present),
                "mean_differential_z": lx.loc[present, "z"].mean(),
                "min_z": lx.loc[present, "z"].min(),
                "max_z": lx.loc[present, "z"].max(),
                "n_landmark": int(
                    lx.loc[present, "feature_space"].eq("landmark").sum()
                ),
                "coverage": len(present) / len(genes),
            }
        )
save(pd.DataFrame(lr), "LINCS_sterol_gene_projection.tsv")
sourcefiles = list(dict.fromkeys(sourcefiles))
(O / "source_manifest.json").write_text(
    json.dumps(
        [
            {
                "file": str(f.relative_to(P)),
                "sha256": digest(f),
                "bytes": f.stat().st_size,
            }
            for f in sourcefiles
        ],
        indent=2,
    )
)
summary = {
    "model_version": "Human-GEM v2.1.1",
    "reactions": len(rxns),
    "metabolites": len(metabolites),
    "genes": len(gene_ids),
    "sterol_reactions": len(sterol),
    "sterol_genes": len(sterol_genes),
    "primary_comparisons": len(comparisons),
    "GPR_effect_rows": len(eff),
    "reaction_effect_rows": len(reaction_effects),
    "reporter_rows": len(rep),
    "reporter_background_randomizations": B,
    "seed": 271205120,
    "new_gene_DE": False,
    "flux_fitting": False,
    "drug_screen": False,
    "complete_GPR_by_state": {s: len(capacity_sets[s][0]) for s in blocks},
    "reporter_q05_counts": rep.groupby("model")
    .competitive_BH_all_metabolites.apply(lambda p: int((p < 0.05).sum()))
    .to_dict(),
}
(O / "analysis_summary.json").write_text(
    json.dumps(summary, indent=2), encoding="utf-8"
)
print(json.dumps(summary), flush=True)
