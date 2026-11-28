"""Join full host/function backgrounds; evidence tiers are not joint P values."""

from pathlib import Path
import json, hashlib
from collections import defaultdict
import numpy as np
import pandas as pd

W = Path(__file__).resolve().parents[1]
P = W.parents[1]
O = W / "integration"
O.mkdir(exist_ok=True)
F = W / "functional_ledger"
H = W / "host_programs"
rules = json.loads((W / "candidate_tier_rules.json").read_text(encoding="utf-8"))
f = pd.read_csv(F / "functional_gene_summary.tsv.gz", sep="\t", low_memory=False)
assert f.gene_key.is_unique
hgnc = pd.read_csv(
    P / "inputs/analysis_v1/canonical/hgnc_complete_set.txt",
    sep="\t",
    dtype=str,
    keep_default_na=False,
)
hgnc = hgnc[hgnc.status.eq("Approved")]
approved = set(hgnc.symbol)
aliases = defaultdict(set)
for r in hgnc.itertuples():
    for field in ["alias_symbol", "prev_symbol"]:
        for item in getattr(r, field).split("|"):
            if item:
                aliases[item].add(r.symbol)


def canonical(symbol):
    s = str(symbol)
    if s in approved:
        return s, "approved"
    options = aliases.get(s, set())
    if len(options) == 1:
        return next(iter(options)), "unique_alias"
    return "HOST_UNRESOLVED:" + s, "ambiguous" if options else "unmapped"


gs = pd.read_csv(H / "gene_consensus_summary.tsv", sep="\t", low_memory=False)
gs = gs[gs.stratum.eq("crizotinib_24h_QC")].copy()
gs[["gene_key", "host_mapping_status"]] = pd.DataFrame(
    [canonical(x) for x in gs.gene_symbol], index=gs.index
)
gs["measurement_priority"] = gs.feature_space.map(
    {"landmark": 0, "best inferred": 1, "inferred": 2}
).fillna(3)
gs = gs.sort_values(["gene_key", "measurement_priority", "gene_symbol"])
gs[gs.duplicated("gene_key", keep=False)].to_csv(
    O / "host_canonical_collisions.tsv", sep="\t", index=False
)
selected = gs.drop_duplicates("gene_key")
gcols = [
    "gene_key",
    "gene_symbol",
    "host_mapping_status",
    "feature_space",
    "median_project_z",
    "n_projects",
    "all_projects_same_direction",
    "n_projects_positive",
    "n_projects_negative",
    "n_conditions",
    "n_positive_conditions",
    "n_negative_conditions",
    "same_direction_as_mouse",
]
selected = selected[gcols].rename(
    columns={c: "HEPG2_criz24_" + c for c in gcols if c != "gene_key"}
)

mouse = pd.read_csv(
    P / "results/analysis_v8/hepatic/mouse_gene_DE_human_orthologs.tsv",
    sep="\t",
    low_memory=False,
)
mouse[["gene_key", "mouse_human_mapping_status"]] = pd.DataFrame(
    [canonical(x) for x in mouse.human_symbol], index=mouse.index
)
mouse = mouse.sort_values(
    ["gene_key", "logCPM", "gene_id"], ascending=[True, False, True], na_position="last"
)
mouse[mouse.duplicated("gene_key", keep=False)].to_csv(
    O / "mouse_canonical_collisions.tsv", sep="\t", index=False
)
mouse = mouse.drop_duplicates("gene_key")
mcols = [
    "gene_key",
    "gene_id",
    "gene_name",
    "human_symbol",
    "tested",
    "logFC",
    "PValue",
    "FDR",
    "logCPM",
    "mouse_human_mapping_status",
]
mouse = mouse[mcols].rename(columns={c: "mouse_" + c for c in mcols if c != "gene_key"})

u = sorted(set(f.gene_key) | set(selected.gene_key) | set(mouse.gene_key))
d = pd.DataFrame({"gene_key": u}).merge(
    f, on="gene_key", how="left", validate="one_to_one"
)
d = d.merge(selected, on="gene_key", how="left", validate="one_to_one").merge(
    mouse, on="gene_key", how="left", validate="one_to_one"
)
d["in_functional_input"] = d.gene_key.isin(set(f.gene_key))
d["in_HEPG2_input"] = d.gene_key.isin(set(selected.gene_key))
d["in_mouse_ortholog_input"] = d.gene_key.isin(set(mouse.gene_key))
d["canonical_gene"] = d.gene_key.where(d.gene_key.isin(approved))

program = pd.read_csv(H / "Reactome_all_gene_consensus_and_mouse.tsv", sep="\t")
rp = program[
    program.stratum.eq("crizotinib_24h_QC")
    & program.lipid_label.eq(True)
    & program.n_projects.ge(2)
    & program.all_projects_same_direction.eq(True)
    & program.n_projects_with_direction_consistent_family_FDR05.ge(2)
    & program.mouse_FDR.lt(0.05)
    & program.same_direction_as_mouse.eq(True)
].copy()
rp.to_csv(O / "recurrent_drug_lipid_programs.tsv", sep="\t", index=False)
members = pd.read_csv(H / "Reactome_gene_membership.tsv", sep="\t")
members["gene_key"] = [canonical(x)[0] for x in members.gene_symbol]
members = members[members.pathway.isin(set(rp.pathway))].drop_duplicates(
    ["gene_key", "pathway"]
)
members.to_csv(O / "recurrent_program_gene_membership.tsv", sep="\t", index=False)
program_ids = members.groupby("gene_key").pathway.apply(
    lambda a: "|".join(sorted(set(a)))
)
d["recurrent_lipid_programs"] = d.gene_key.map(program_ids)
d["recurrent_lipid_program_member"] = d.recurrent_lipid_programs.notna()


def flag(col):
    return d[col].eq(True).fillna(False)


primary = ["Emmer_primary_rich", "Emmer_primary_depleted", "Hamilton_522F_SS_b30_t30"]
for col in [
    "independent_KO_positive_recurrence",
    "independent_KO_negative_recurrence",
    "Hamilton_bidirectional_source_FDR05",
]:
    d[col] = flag(col)
epos = pd.Series(False, index=d.index)
eneg = epos.copy()
for name in primary[:2]:
    epos |= flag(name + "_source_FDR05") & d[name + "_effect"].gt(0)
    eneg |= flag(name + "_source_FDR05") & d[name + "_effect"].lt(0)
hpos = flag(primary[2] + "_source_FDR05") & d[primary[2] + "_effect"].gt(0)
hneg = flag(primary[2] + "_source_FDR05") & d[primary[2] + "_effect"].lt(0)
d["n_primary_papers_significant"] = (epos | eneg).astype(int) + (hpos | hneg).astype(
    int
)
d["primary_any_functional_hit"] = d.n_primary_papers_significant.gt(0)
d["independent_primary_recurrence"] = (
    d.independent_KO_positive_recurrence | d.independent_KO_negative_recurrence
)
d["uptake_increasing_intervention"] = "unresolved"
d.loc[(epos | hpos) & ~(eneg | hneg), "uptake_increasing_intervention"] = "inhibit"
d.loc[(eneg | hneg) & ~(epos | hpos), "uptake_increasing_intervention"] = "activate"
d.loc[(epos | hpos) & (eneg | hneg), "uptake_increasing_intervention"] = (
    "context_dependent"
)
d.loc[d.independent_KO_positive_recurrence, "uptake_increasing_intervention"] = (
    "inhibit"
)
d.loc[d.independent_KO_negative_recurrence, "uptake_increasing_intervention"] = (
    "activate"
)

for family in ["pLOF", "VEST4"]:
    expected = np.where(
        d.uptake_increasing_intervention.eq("inhibit"),
        -1,
        np.where(d.uptake_increasing_intervention.eq("activate"), 1, 0),
    )
    q = d[family + "_existing_gene_level_BH"]
    effect = d[family + "_fixed_effect"]
    collision = (
        flag(family + "_mapping_collision_present")
        if family + "_mapping_collision_present" in d
        else False
    )
    d[family + "_LDL_direction_support"] = (
        q.lt(0.05) & (np.sign(effect) == expected) & (expected != 0) & ~collision
    )
d["human_LDL_direction_support"] = (
    d.pLOF_LDL_direction_support | d.VEST4_LDL_direction_support
)

in_program = d.recurrent_lipid_program_member
independent = d.independent_primary_recurrence
bidirectional = d.Hamilton_bidirectional_source_FDR05
d["priority_tier"] = np.select(
    [
        in_program & independent,
        in_program & (d.primary_any_functional_hit | bidirectional),
        independent | bidirectional,
        d.primary_any_functional_hit | in_program,
    ],
    [1, 2, 3, 4],
    default=5,
)
d.loc[d.canonical_gene.isna(), "priority_tier"] = 5
tier_names = {r["rank"]: r["name"] for r in rules["tiers"]}
d["priority_tier_name"] = d.priority_tier.map(tier_names)
d["candidate_role"] = np.where(
    d.priority_tier.le(2),
    "program_linked_functional",
    np.where(
        d.priority_tier.eq(3), "functional_compensation", "background_or_exploratory"
    ),
)
d["functional_source_FDR_for_tie_ordering"] = d[
    [x + "_source_FDR" for x in primary]
].min(axis=1, skipna=True)
d["mouse_FDR_for_ordering"] = d.mouse_FDR.fillna(1)
d["biological_rank"] = 0
ordered = d.sort_values(
    [
        "priority_tier",
        "n_primary_papers_significant",
        "human_LDL_direction_support",
        "Hamilton_bidirectional_source_FDR05",
        "mouse_FDR_for_ordering",
        "functional_source_FDR_for_tie_ordering",
        "gene_key",
    ],
    ascending=[True, False, False, False, True, True, True],
    na_position="last",
)
ordered["biological_rank"] = np.arange(1, len(ordered) + 1)
ordered.drop(columns=["mouse_FDR_for_ordering"]).to_csv(
    O / "all_gene_evidence_ledger.tsv", sep="\t", index=False
)
cols = [
    "biological_rank",
    "gene_key",
    "canonical_gene",
    "priority_tier",
    "priority_tier_name",
    "candidate_role",
    "recurrent_lipid_programs",
    "independent_primary_recurrence",
    "n_primary_papers_significant",
    "Hamilton_bidirectional_source_FDR05",
    "uptake_increasing_intervention",
    "human_LDL_direction_support",
    "mouse_gene_name",
    "mouse_logFC",
    "mouse_FDR",
    "HEPG2_criz24_feature_space",
    "HEPG2_criz24_median_project_z",
    "HEPG2_criz24_all_projects_same_direction",
    "functional_source_FDR_for_tie_ordering",
    "Emmer_primary_rich_effect",
    "Emmer_primary_rich_source_FDR",
    "Emmer_primary_depleted_effect",
    "Emmer_primary_depleted_source_FDR",
    "Hamilton_522F_SS_b30_t30_effect",
    "Hamilton_522F_SS_b30_t30_source_FDR",
]
ordered[cols].to_csv(O / "candidate_priority_tiers.tsv", sep="\t", index=False)
ordered[cols].head(100).to_csv(
    O / "top100_candidate_evidence.tsv", sep="\t", index=False
)
assert set(ordered.gene_key) == set(u) and ordered.gene_key.is_unique
assert set(f.gene_key) <= set(ordered.gene_key)
summary = {
    "date": "2026-11-14",
    "functional_gene_keys": len(f),
    "host_HEPG2_canonical_keys": len(selected),
    "mouse_canonical_keys": len(mouse),
    "complete_union_gene_keys": len(ordered),
    "approved_gene_symbols": int(ordered.canonical_gene.notna().sum()),
    "tier_counts": {
        str(k): int(v)
        for k, v in ordered.priority_tier.value_counts().sort_index().items()
    },
    "recurrent_lipid_programs": rp[
        ["pathway", "name", "mouse_FDR", "n_projects", "n_projects_with_family_FDR05"]
    ].to_dict("records"),
    "top_candidates": ordered[cols].head(10).replace({np.nan: None}).to_dict("records"),
    "biological_priority_gene": (
        None if ordered.iloc[0].priority_tier > 2 else ordered.iloc[0].canonical_gene
    ),
    "no_joint_P_or_FDR_computed": True,
    "target_drug_selection_status": "biological ranking completed; pharmacological evaluation follows",
    "rules_sha256": hashlib.sha256(
        (W / "candidate_tier_rules.json").read_bytes()
    ).hexdigest(),
}
(O / "integration_summary.json").write_text(
    json.dumps(summary, ensure_ascii=False, indent=2, allow_nan=False), encoding="utf-8"
)
print(
    json.dumps(
        {
            k: summary[k]
            for k in [
                "complete_union_gene_keys",
                "tier_counts",
                "biological_priority_gene",
                "recurrent_lipid_programs",
            ]
        },
        ensure_ascii=False,
    )
)
print(ordered[cols].head(12).to_json(orient="records"))
