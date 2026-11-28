from pathlib import Path
import pandas as pd, numpy as np, json, zipfile, hashlib

W = Path(__file__).resolve().parent
P = W.parents[2]
D = W / "data"
D.mkdir(exist_ok=True)
files = {
    "WT": P
    / "inputs/analysis_v7/data_audit/functional/Emmer2021_secondary_screen.xlsx",
    "LDLR KO": P / "inputs/analysis_v8/functional/Emmer2021_s014_LDLR_KO.xlsx",
}
for key, f in files.items():
    if (W / "inputs" / f.name).exists():
        files[key] = W / "inputs" / f.name
if not (D / "sterol_members.csv").exists():
    with zipfile.ZipFile(
        P / "outputs/投稿整稿_图文审阅版/05_Source_data/Main/Figure_4_Source_Data.zip"
    ) as z:
        (D / "sterol_members.csv").write_bytes(
            z.read("data/all_27_program_members.csv")
        )
sterol = set(pd.read_csv(D / "sterol_members.csv").gene_key)
genes = []
guides = []
manifest = []
for genotype, f in files.items():
    for medium, short in [
        ("Lipoprotein-depleted", "depl"),
        ("Lipoprotein-rich", "rich"),
    ]:
        stem = ("LDLRKO_" if genotype == "LDLR KO" else "") + "LP-" + short
        g = pd.read_excel(f, sheet_name=stem + "_gene")
        assert not g.id.duplicated().any()
        assert np.max(np.abs(g["pos|lfc"] - g["neg|lfc"])) == 0
        out = pd.DataFrame(
            {
                "target": g.id,
                "genotype": genotype,
                "medium": medium,
                "lfc": g["pos|lfc"],
                "directional_FDR": np.where(
                    g["pos|lfc"] >= 0, g["pos|fdr"], g["neg|fdr"]
                ),
                "n_guides": g.num,
            }
        )
        out["sterol_member"] = out.target.isin(sterol)
        genes.append(out)
        gr = pd.read_excel(f, sheet_name=stem + "_gRNA")
        sq = gr[gr.Gene.eq("SQLE")].copy()
        assert len(sq) == 15
        guides.append(
            pd.DataFrame(
                {
                    "guide": sq.sgrna,
                    "genotype": genotype,
                    "medium": medium,
                    "lfc": sq.LFC,
                }
            )
        )
        manifest.append(
            {
                "file": f.name,
                "sha256": hashlib.sha256(f.read_bytes()).hexdigest(),
                "gene_sheet": stem + "_gene",
                "guide_sheet": stem + "_gRNA",
                "gene_rows": len(g),
                "guide_rows": len(gr),
            }
        )
allg = pd.concat(genes, ignore_index=True)
allguide = pd.concat(guides, ignore_index=True)
pairs = allg[allg.genotype.eq("WT")].merge(
    allg[allg.genotype.eq("LDLR KO")],
    on=["target", "medium", "sterol_member"],
    suffixes=("_WT", "_LDLR_KO"),
    validate="1:1",
)
pairs["delta_lfc"] = pairs.lfc_LDLR_KO - pairs.lfc_WT
pairs["same_direction"] = pairs.lfc_WT * pairs.lfc_LDLR_KO > 0
pairs["both_significant"] = (pairs.directional_FDR_WT < 0.05) & (
    pairs.directional_FDR_LDLR_KO < 0.05
)
pairs["mirna"] = pairs.target.str.startswith("hsa-")
pairs["non_targeting_control"] = pairs.target.str.startswith("NonTargeting_")
gp = allguide[allguide.genotype.eq("WT")].merge(
    allguide[allguide.genotype.eq("LDLR KO")],
    on=["guide", "medium"],
    suffixes=("_WT", "_LDLR_KO"),
    validate="1:1",
)
gp["guide_number"] = gp.guide.str.extract(r"_(\d+)$").astype(int)
gp["delta_lfc"] = gp.lfc_LDLR_KO - gp.lfc_WT
gp = gp.sort_values(["medium", "guide_number"])
summary = []
for medium, z in pairs.groupby("medium"):
    q = gp[gp.medium.eq(medium)]
    bio = z[~z.non_targeting_control]
    summary.append(
        {
            "medium": medium,
            "matched_entries": len(z),
            "non_targeting_controls": int(z.non_targeting_control.sum()),
            "biological_targets": len(bio),
            "mirna_targets": int(bio.mirna.sum()),
            "protein_coding_or_other_gene_targets": int((~bio.mirna).sum()),
            "measured_sterol_targets": int(bio.sterol_member.sum()),
            "same_direction": int(bio.same_direction.sum()),
            "concordant_significant": int(
                (bio.same_direction & bio.both_significant).sum()
            ),
            "WT_positive_guides": int((q.lfc_WT > 0).sum()),
            "LDLR_KO_positive_guides": int((q.lfc_LDLR_KO > 0).sum()),
            "guide_delta_median": float(q.delta_lfc.median()),
            "guide_delta_q25": float(q.delta_lfc.quantile(0.25)),
            "guide_delta_q75": float(q.delta_lfc.quantile(0.75)),
        }
    )
old = pd.read_csv(W / "oldF5/SQLE_guides.tsv", sep="\t")
old["genotype"] = old.model.map({"HuH7 WT": "WT", "HuH7 LDLR KO": "LDLR KO"})
check = allguide.merge(
    old, on=["guide", "medium", "genotype"], suffixes=("_new", "_old"), validate="1:1"
)
assert len(check) == 60
assert max(abs(check.lfc_new - check.lfc_old)) == 0
oldg = pd.read_csv(W / "oldF5/SQLE_gene_effects.tsv", sep="\t")
oldg["genotype"] = oldg.model.map({"HuH7 WT": "WT", "HuH7 LDLR KO": "LDLR KO"})
gc = allg[allg.target.eq("SQLE")].merge(oldg, on=["medium", "genotype"], validate="1:1")
assert (
    len(gc) == 4
    and max(abs(gc.lfc - gc.pos_lfc)) == 0
    and max(abs(gc.directional_FDR - gc.pos_fdr)) == 0
)
allg.to_csv(D / "all_gene_effects.csv", index=False)
pairs.to_csv(D / "all_matched_genotype_effects.csv", index=False)
gp.to_csv(D / "SQLE_matched_guides.csv", index=False)
pairs[~pairs.non_targeting_control].to_csv(
    D / "biological_targets_matched.csv", index=False
)
allg[allg.target.eq("SQLE")].to_csv(D / "SQLE_gene_effects.csv", index=False)
pd.DataFrame(summary).to_csv(D / "summary.csv", index=False)
(W / "checks.json").write_text(
    json.dumps(
        {
            "summary": summary,
            "source_manifest": manifest,
            "matched_guide_rows": len(gp),
            "SQLE_guide_values_identical_to_previous_figure": True,
            "SQLE_gene_values_identical_to_previous_figure": True,
            "statistical_tests_added": 0,
        },
        ensure_ascii=False,
        indent=2,
    ),
    encoding="utf8",
)
print(json.dumps(summary, ensure_ascii=False, indent=2))
print(pairs[pairs.sterol_member].to_string(index=False))
