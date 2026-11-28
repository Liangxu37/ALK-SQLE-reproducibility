"""Complete functional evidence ledger. Preserves source tests; no target rank or new FDR."""

from pathlib import Path
import hashlib, json, re
import numpy as np
import pandas as pd

W = Path(__file__).resolve().parents[1]
P = W.parents[1]
O = W / "functional_ledger"
O.mkdir(parents=True, exist_ok=True)
F = P / "results/analysis_v8/functional"
files = {
    "emmer": F / "all_functional_gene_results.csv.gz",
    "hamilton": F / "independent/Hamilton_KO_long.csv",
    "activation": F / "independent/Hamilton_CRISPRa_all200.csv",
    "plof": F / "human/pLOF_all_genes_full_masks.csv",
    "vest4": F / "human/VEST4_all_genes_all_thresholds.csv",
    "hgnc": P / "inputs/analysis_v1/canonical/hgnc_complete_set.txt",
}
input_hashes = {k: hashlib.sha256(f.read_bytes()).hexdigest() for k, f in files.items()}
h = pd.read_csv(files["hgnc"], sep="\t", dtype=str).fillna("")
approved = set(h.symbol)
previous = {}
aliases = {}
for _, r in h.iterrows():
    for col, lookup in [("prev_symbol", previous), ("alias_symbol", aliases)]:
        for token in r[col].split("|"):
            if token:
                lookup.setdefault(token, set()).add(r.symbol)


def mapping(symbol, study):
    symbol = str(symbol).strip()
    if symbol in approved:
        return symbol, symbol, "approved", ""
    for lookup, label in [(previous, "previous"), (aliases, "alias")]:
        choices = lookup.get(symbol, set())
        if len(choices) == 1:
            gene = next(iter(choices))
            return gene, gene, label, ""
        if len(choices) > 1:
            return (
                None,
                "UNRESOLVED::" + study + "::" + symbol,
                "ambiguous_" + label,
                ";".join(sorted(choices)),
            )
    return None, "UNRESOLVED::" + study + "::" + symbol, "unresolved", ""


def annotate(df, study):
    df = df.copy()
    mapped = [mapping(s, study) for s in df.source_gene]
    df[["gene", "gene_key", "mapping", "mapping_candidates"]] = pd.DataFrame(
        mapped, index=df.index
    )
    return df


em = pd.read_csv(files["emmer"])
e = pd.DataFrame(
    {
        "study": "Emmer2021",
        "source_gene": em["gene"],
        "contrast": em.contrast,
        "model": em.model,
        "condition": em.condition,
        "assay": em.readout,
        "perturbation": "KO",
        "lfc": em.lfc,
        "source_p": np.where(em.lfc >= 0, em["pos|p-value"], em["neg|p-value"]),
        "source_FDR": np.where(em.lfc >= 0, em["pos|fdr"], em["neg|fdr"]),
        "source_positive_p": em["pos|p-value"],
        "source_negative_p": em["neg|p-value"],
        "source_positive_FDR": em["pos|fdr"],
        "source_negative_FDR": em["neg|fdr"],
        "source_file": em.source_file,
        "source_sheet": em.sheet,
    }
)
e = annotate(e, "Emmer2021")
ham = pd.read_csv(files["hamilton"])
k = pd.DataFrame(
    {
        "study": "Hamilton2023",
        "source_gene": ham.gene_original,
        "contrast": ham.contrast,
        "model": "HepG2",
        "condition": ham.serum,
        "assay": "LDL uptake",
        "perturbation": "KO",
        "lfc": ham.lfc,
        "source_p": ham.source_p,
        "source_FDR": ham.source_FDR,
        "source_file": "inputs/analysis_v8/functional/PMC10203276_mmc3.xlsx",
        "source_sheet": "source KO supplement",
    }
)
k = annotate(k, "Hamilton2023")
act = pd.read_csv(files["activation"])
a = pd.DataFrame(
    {
        "study": "Hamilton2023",
        "source_gene": act.gene_original,
        "contrast": "CRISPRa_selected200",
        "model": "HepG2",
        "condition": "source CRISPRa context",
        "assay": "LDL uptake",
        "perturbation": "CRISPRa",
        "lfc": act.lfc,
        "source_p": act.source_p,
        "source_FDR": act.source_FDR,
        "source_positive_p": act["pos|p-value"],
        "source_negative_p": act["neg|p-value"],
        "source_positive_FDR": act["pos|fdr"],
        "source_negative_FDR": act["neg|fdr"],
        "source_file": "inputs/analysis_v8/functional/PMC10203276_mmc5.xlsx",
        "source_sheet": "source CRISPRa supplement",
    }
)
a = annotate(a, "Hamilton2023")
long = pd.concat([e, k, a], ignore_index=True)
long["source_significant_FDR05"] = long.source_FDR.lt(0.05)
long["assay_readout_direction"] = np.select(
    [long.lfc.gt(0), long.lfc.lt(0)], ["increase", "decrease"], default="zero"
)
long["intervention_for_increased_LDL_uptake"] = pd.NA
ldl = long.assay.eq("LDL uptake")
long.loc[ldl, "intervention_for_increased_LDL_uptake"] = np.where(
    (
        (long.loc[ldl, "perturbation"].eq("KO") & long.loc[ldl, "lfc"].gt(0))
        | (long.loc[ldl, "perturbation"].eq("CRISPRa") & long.loc[ldl, "lfc"].lt(0))
    ),
    "inhibit",
    "activate",
)
long.loc[long.lfc.eq(0), "intervention_for_increased_LDL_uptake"] = pd.NA
for col in [
    "source_p",
    "source_FDR",
    "source_positive_p",
    "source_negative_p",
    "source_positive_FDR",
    "source_negative_FDR",
]:
    assert long[col].dropna().between(0, 1).all(), col
long["mapping_priority"] = long.mapping.map(
    {"approved": 0, "previous": 1, "alias": 2}
).fillna(3)
group = ["study", "contrast", "assay", "perturbation", "gene_key"]
ordered = long.sort_values(group + ["mapping_priority", "source_gene"], kind="stable")
selected = ordered.drop_duplicates(group)
selected_indices = set(selected.index)
long["selected_for_gene_summary"] = [i in selected_indices for i in long.index]
collisions = long.loc[long.duplicated(group, keep=False)].copy()
collisions.to_csv(O / "mapping_collisions_all_rows.tsv", sep="\t", index=False)
long.loc[long.mapping.str.startswith(("ambiguous", "unresolved"))].to_csv(
    O / "mapping_unresolved_rows.tsv", sep="\t", index=False
)
long.drop(columns="mapping_priority").to_csv(
    O / "functional_effects_long.tsv.gz", sep="\t", index=False
)
universe = sorted(long.gene_key.unique())
summary = pd.DataFrame({"gene_key": universe})
gene_map = selected[["gene_key", "gene"]].drop_duplicates("gene_key")
summary = summary.merge(gene_map, on="gene_key", validate="1:1")
summary["canonical_mapping_resolved"] = summary.gene.notna()
context_names = {}
for (study, contrast, assay, perturbation), z in selected.groupby(
    ["study", "contrast", "assay", "perturbation"], sort=True
):
    prefix = ("Emmer_" if study == "Emmer2021" else "Hamilton_") + re.sub(
        "[^A-Za-z0-9_]", "_", contrast
    )
    context_names[prefix] = {
        "study": study,
        "contrast": contrast,
        "assay": assay,
        "perturbation": perturbation,
    }
    d = z[["gene_key", "lfc", "source_p", "source_FDR"]].rename(
        columns={
            "lfc": prefix + "_effect",
            "source_p": prefix + "_source_p",
            "source_FDR": prefix + "_source_FDR",
        }
    )
    d[prefix + "_measured"] = True
    summary = summary.merge(d, on="gene_key", how="left", validate="1:1")
    summary[prefix + "_measured"] = summary[prefix + "_measured"].eq(True)
    summary[prefix + "_source_FDR05"] = (
        summary[prefix + "_source_FDR"].lt(0.05) & summary[prefix + "_measured"]
    )

# Independent papers, not individual conditions, are the units of recurrence.
ko_all = selected[
    selected.assay.eq("LDL uptake")
    & selected.perturbation.eq("KO")
    & selected.gene.notna()
].copy()
primary_emmer = ko_all.study.eq("Emmer2021") & ko_all.contrast.isin(
    ["primary_rich", "primary_depleted"]
)
baseline_hamilton = ko_all.study.eq("Hamilton2023") & ko_all.contrast.eq(
    "522F_SS_b30_t30"
)
ko = ko_all.loc[primary_emmer | baseline_hamilton].copy()
for sign, name, intervention in [
    (1, "positive", "inhibit"),
    (-1, "negative", "activate"),
]:
    evidence = ko[ko.source_FDR.lt(0.05) & ko.lfc.mul(sign).gt(0)]
    papers = evidence.groupby("gene_key").study.nunique()
    summary["independent_KO_" + name + "_papers"] = (
        summary.gene_key.map(papers).fillna(0).astype(int)
    )
    summary["independent_KO_" + name + "_recurrence"] = summary[
        "independent_KO_" + name + "_papers"
    ].ge(2)
    summary["functional_support_for_" + intervention] = summary[
        "independent_KO_" + name + "_papers"
    ].ge(1)
    broad = (
        ko_all[ko_all.source_FDR.lt(0.05) & ko_all.lfc.mul(sign).gt(0)]
        .groupby("gene_key")
        .study.nunique()
    )
    summary["any_context_KO_" + name + "_papers"] = (
        summary.gene_key.map(broad).fillna(0).astype(int)
    )
summary["KO_direction_conflict_across_contexts"] = (
    summary.independent_KO_positive_papers.gt(0)
    & summary.independent_KO_negative_papers.gt(0)
)
primary = selected[
    selected.study.eq("Emmer2021")
    & selected.contrast.isin(["primary_rich", "primary_depleted"])
]
summary["Emmer_primary_both_measured"] = (
    summary.Emmer_primary_rich_measured & summary.Emmer_primary_depleted_measured
)
summary["Emmer_primary_same_effect_sign"] = (
    summary.Emmer_primary_rich_effect.mul(summary.Emmer_primary_depleted_effect).gt(0)
    & summary.Emmer_primary_both_measured
)
summary["Emmer_primary_both_source_FDR05"] = (
    summary.Emmer_primary_rich_source_FDR05
    & summary.Emmer_primary_depleted_source_FDR05
)
base = "Hamilton_522F_SS_b30_t30"
ac = "Hamilton_CRISPRa_selected200"
summary["Hamilton_baseline_context"] = "522F_SS_b30_t30"
summary["Hamilton_KO_CRISPRa_both_measured"] = (
    summary[base + "_measured"] & summary[ac + "_measured"]
)
summary["Hamilton_KO_CRISPRa_opposite_effects"] = (
    summary[base + "_effect"].mul(summary[ac + "_effect"]).lt(0)
    & summary.Hamilton_KO_CRISPRa_both_measured
)
summary["Hamilton_bidirectional_source_FDR05"] = (
    summary[base + "_source_FDR05"]
    & summary[ac + "_source_FDR05"]
    & summary.Hamilton_KO_CRISPRa_opposite_effects
)
summary["Hamilton_uptake_increasing_intervention"] = pd.NA
measured = summary[base + "_measured"] & summary[base + "_effect"].ne(0)
summary.loc[measured, "Hamilton_uptake_increasing_intervention"] = np.where(
    summary.loc[measured, base + "_effect"].gt(0), "inhibit", "activate"
)
summary["CRISPRa_uptake_increasing_intervention"] = pd.NA
measured = summary[ac + "_measured"] & summary[ac + "_effect"].ne(0)
summary.loc[measured, "CRISPRa_uptake_increasing_intervention"] = np.where(
    summary.loc[measured, ac + "_effect"].gt(0), "activate", "inhibit"
)

# Complete pre-existing human LDL-C source values. Other lipid endpoints are not present.
ph = pd.read_csv(files["plof"])
plof = []
for pcol in [c for c in ph if c.endswith("p_value")]:
    mask = pcol[: -len(" p_value")]
    z = pd.DataFrame(
        {
            "source_gene": ph.gene,
            "study": "Hamilton2023_UKB",
            "analysis": "pLOF",
            "endpoint": "LDL-C",
            "mask": mask,
            "source_p": ph[pcol],
            "effect": ph[mask + " beta"],
            "effect_unit": "source_beta",
            "source_simes_p": ph["simes p"],
            "existing_gene_level_simes_p": ph.recomputed_simes_p,
            "existing_gene_level_BH": ph.whole_genome_BH,
        }
    )
    z["testable"] = z.source_p.notna() & z.effect.notna()
    plof.append(annotate(z, "human_pLOF"))
plof = pd.concat(plof, ignore_index=True)
vh = pd.read_csv(files["vest4"])
vest_n_genes = vh.gene.nunique()
assert len(vh) == 4 * vest_n_genes
vest_thresholds = [0.0, 25.0, 50.0, 75.0]
reference_gene_order = vh.gene.iloc[:vest_n_genes].reset_index(drop=True)
intended_percentile = np.repeat(vest_thresholds, vest_n_genes)
for block, threshold in enumerate(vest_thresholds):
    z = vh.iloc[block * vest_n_genes : (block + 1) * vest_n_genes]
    assert z.gene.reset_index(drop=True).equals(reference_gene_order)
    assert z.percentile.dropna().eq(threshold).all()
vest = pd.DataFrame(
    {
        "source_gene": vh.gene,
        "study": "Hamilton2023_UKB",
        "analysis": "VEST4",
        "endpoint": "LDL-C",
        "mask": ["percentile_" + str(x) for x in intended_percentile],
        "percentile": intended_percentile,
        "source_percentile": vh.percentile,
        "intended_percentile": intended_percentile,
        "source_row_index": vh.index.to_numpy(),
        "source_p": vh.source_p,
        "effect": vh.adjusted_LDL_difference_mg_dL,
        "effect_unit": "mg/dL",
        "CI_lower": vh.CI_lower,
        "CI_upper": vh.CI_upper,
        "n_carriers": vh.n_carriers,
        "testable": vh.estimable,
        "existing_gene_level_simes_p": vh.simes_p,
        "existing_gene_level_BH": vh.whole_genome_BH,
    }
)
vest = annotate(vest, "human_VEST4")
human = pd.concat([plof, vest], ignore_index=True)
assert not human.duplicated(["analysis", "source_gene", "mask"]).any()
human["effect_direction"] = np.select(
    [human.effect.gt(0), human.effect.lt(0)],
    ["higher_LDL", "lower_LDL"],
    default="zero_or_missing",
)
human.to_csv(O / "human_LDL_genetics_long.tsv.gz", sep="\t", index=False)
human_collisions = human.loc[
    human.duplicated(["analysis", "mask", "gene_key"], keep=False)
].copy()
human_collisions.to_csv(
    O / "human_mapping_collisions_all_rows.tsv", sep="\t", index=False
)
human_summary = []
for analysis, z in human.groupby("analysis"):
    canonical = z[z.gene.notna()].copy()
    collision_genes = set(
        human_collisions.loc[human_collisions.analysis.eq(analysis), "gene_key"]
    )
    original_names = canonical.groupby("gene_key").source_gene.agg(
        lambda x: ";".join(sorted(set(x)))
    )
    # Exact approved/unique names prevail; any collisions remain in the complete long table.
    canonical["map_priority"] = canonical.mapping.map(
        {"approved": 0, "previous": 1, "alias": 2}
    )
    canonical = canonical.sort_values(
        ["gene_key", "mask", "map_priority", "source_gene"], kind="stable"
    ).drop_duplicates(["gene_key", "mask"])
    report = (
        canonical.groupby("gene_key")
        .agg(
            **{
                analysis + "_measured_masks": ("mask", "size"),
                analysis + "_testable_masks": ("testable", "sum"),
                analysis
                + "_existing_gene_level_BH": ("existing_gene_level_BH", "first"),
                analysis
                + "_existing_gene_level_simes_p": (
                    "existing_gene_level_simes_p",
                    "first",
                ),
                analysis + "_summary_source_gene": ("source_gene", "first"),
            }
        )
        .reset_index()
    )
    report[analysis + "_mapping_collision_present"] = report.gene_key.isin(
        collision_genes
    )
    report[analysis + "_mapped_source_names"] = report.gene_key.map(original_names)
    testable = canonical[canonical.testable]
    pos = testable[testable.effect.gt(0)].groupby("gene_key").size()
    neg = testable[testable.effect.lt(0)].groupby("gene_key").size()
    report[analysis + "_positive_effect_masks"] = (
        report.gene_key.map(pos).fillna(0).astype(int)
    )
    report[analysis + "_negative_effect_masks"] = (
        report.gene_key.map(neg).fillna(0).astype(int)
    )
    report[analysis + "_mask_direction_conflict"] = report[
        analysis + "_positive_effect_masks"
    ].gt(0) & report[analysis + "_negative_effect_masks"].gt(0)
    fixed = canonical[
        canonical["mask"].eq("M1.0001" if analysis == "pLOF" else "percentile_0.0")
    ]
    fixed = fixed[
        ["gene_key", "mask", "source_p", "effect", "effect_unit", "testable"]
    ].rename(
        columns={
            c: analysis + "_fixed_" + c
            for c in ["mask", "source_p", "effect", "effect_unit", "testable"]
        }
    )
    report = report.merge(fixed, on="gene_key", how="left", validate="1:1")
    human_summary.append(report)
    summary = summary.merge(report, on="gene_key", how="left", validate="1:1")
    summary[analysis + "_human_measured"] = summary[
        analysis + "_measured_masks"
    ].notna()
    summary[analysis + "_gene_BH05"] = (
        summary[analysis + "_existing_gene_level_BH"].lt(0.05)
        & summary[analysis + "_human_measured"]
    )
    summary[analysis + "_gene_BH10"] = (
        summary[analysis + "_existing_gene_level_BH"].lt(0.1)
        & summary[analysis + "_human_measured"]
    )
summary["human_TC_available"] = False
summary["human_TG_available"] = False
summary.sort_values("gene_key").to_csv(
    O / "functional_gene_summary.tsv.gz", sep="\t", index=False
)
pd.concat(human_summary, ignore_index=True, sort=False).to_csv(
    O / "human_LDL_gene_summary.tsv.gz", sep="\t", index=False
)

# Independent reconstruction checks for coverage and untouched source statistics.
assert len(e) == 59087
assert np.allclose(e.lfc, em["pos|lfc"], equal_nan=True)
assert np.allclose(
    e.source_FDR, np.where(em.lfc >= 0, em["pos|fdr"], em["neg|fdr"]), equal_nan=True
)
assert em.loc[em.contrast.eq("primary_rich"), "gene"].nunique() == 21663
assert len(k) == 19985 and len(a) == 200
assert k.contrast.nunique() == 13
assert len(k[k.contrast.eq("522F_SS_b30_t30")]) == 521
assert len(summary) > 20000 and len(summary) == len(universe)
assert not summary.gene_key.duplicated().any()
assert int(summary.Hamilton_bidirectional_source_FDR05.sum()) == 11
assert len(human[human.analysis.eq("pLOF")]) == len(ph) * 10
assert len(human[human.analysis.eq("VEST4")]) == len(vh)
unmeasured = summary[~summary.Hamilton_CRISPRa_selected200_measured]
assert unmeasured.Hamilton_CRISPRa_selected200_effect.isna().all()
assert unmeasured.Hamilton_CRISPRa_selected200_source_FDR.isna().all()
for key, path in files.items():
    assert hashlib.sha256(path.read_bytes()).hexdigest() == input_hashes[key], path
samples = []
for gene in ["LDLR", "MYLIP", "PCSK9", "APOB", "RAB10"]:
    z = summary[summary.gene.eq(gene)]
    if len(z):
        samples.append(
            z[
                [
                    "gene",
                    "Emmer_primary_rich_effect",
                    "Emmer_primary_rich_source_FDR",
                    base + "_effect",
                    base + "_source_FDR",
                    ac + "_effect",
                    ac + "_source_FDR",
                    "Hamilton_bidirectional_source_FDR05",
                    "independent_KO_positive_papers",
                    "independent_KO_negative_papers",
                ]
            ]
            .iloc[0]
            .to_dict()
        )
count = {
    "functional_gene_keys": len(summary),
    "resolved_canonical_genes": int(summary.gene.notna().sum()),
    "functional_source_rows": len(long),
    "Emmer_source_rows": len(e),
    "Emmer_primary_genes": 21663,
    "Hamilton_KO_source_rows": len(k),
    "Hamilton_KO_measured_genes": k.gene_key.nunique(),
    "Hamilton_KO_contrasts": k.contrast.nunique(),
    "Hamilton_baseline_measured_genes": 521,
    "Hamilton_CRISPRa_measured_genes": len(a),
    "Hamilton_bidirectional_source_FDR05": int(
        summary.Hamilton_bidirectional_source_FDR05.sum()
    ),
    "independent_KO_positive_recurrence_genes": int(
        summary.independent_KO_positive_recurrence.sum()
    ),
    "independent_KO_negative_recurrence_genes": int(
        summary.independent_KO_negative_recurrence.sum()
    ),
    "Emmer_primary_both_FDR05_same_sign": int(
        (
            summary.Emmer_primary_both_source_FDR05
            & summary.Emmer_primary_same_effect_sign
        ).sum()
    ),
    "mapping_collision_rows": len(collisions),
    "unresolved_mapping_rows": int(long.gene.isna().sum()),
    "human_pLOF_source_genes": len(ph),
    "human_pLOF_rows": len(plof),
    "human_VEST4_source_genes": vh.gene.nunique(),
    "human_VEST4_rows": len(vest),
    "VEST4_missing_source_percentile_rows": int(vh.percentile.isna().sum()),
    "VEST4_mask_identity": "original 4 source blocks 0/25/50/75; source_percentile preserved, intended_percentile explicit",
    "human_mapping_collision_rows": len(human_collisions),
    "human_ambiguous_mapping_rows": int(
        human.mapping.str.startswith("ambiguous").sum()
    ),
    "human_endpoints_present": ["LDL-C"],
    "human_TC_available": False,
    "human_TG_available": False,
    "primary_independent_KO_recurrence_rule": "Emmer2021 primary_rich and primary_depleted source FDR05, counted once, versus Hamilton2023 522F_SS_b30_t30 source FDR05; same effect sign",
    "other_conditions_recurrence": "separately reported in any_context_KO_*_papers; not the primary two-paper recurrence",
    "no_final_target_selected": True,
    "no_new_drug_screen": True,
}
(O / "screening_counts.json").write_text(
    json.dumps(count, ensure_ascii=False, indent=2), encoding="utf-8"
)
(O / "context_dictionary.json").write_text(
    json.dumps(context_names, ensure_ascii=False, indent=2), encoding="utf-8"
)
qa = {
    "status": "passed",
    "input_sha256": {
        k: {"file": str(files[k].relative_to(P)), "sha256": v}
        for k, v in input_hashes.items()
    },
    "checks": [
        "complete Emmer primary21663 covered",
        "all HamiltonKO13 and activation200 retained",
        "selected followup missing remains NaN",
        "no source P/FDR refit",
        "independent papers not conditions counted",
        "eleven old bidirectional nodes reproduced as QA only",
        "input hashes unchanged",
    ],
    "source_value_spot_checks": samples,
    "counts": count,
    "final_target_selection_performed": False,
    "drug_screen_performed": False,
}


def json_safe(v):
    if isinstance(v, dict):
        return {k: json_safe(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [json_safe(x) for x in v]
    if isinstance(v, np.generic):
        return json_safe(v.item())
    if isinstance(v, float) and not np.isfinite(v):
        return None
    return v


(O / "QA.json").write_text(
    json.dumps(json_safe(qa), ensure_ascii=False, indent=2, allow_nan=False),
    encoding="utf-8",
)
print(json.dumps(count, ensure_ascii=False))
