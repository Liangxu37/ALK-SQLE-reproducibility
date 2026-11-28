from pathlib import Path
import csv, math, statistics, json, re, decimal, shutil, hashlib

W = Path(__file__).resolve().parent
P = W.parents[2]
D = W / "data"
D.mkdir(parents=True, exist_ok=True)
for d in ["art", "qa"]:
    (W / d).mkdir(exist_ok=True)
src = W / "source_inputs/Review_A_all124_lipids.csv"
rows = list(csv.DictReader(src.open(encoding="utf8")))
raw = W / "source_inputs/ijms-1877692-supplementary-raw.txt"
saved = {r["lipid"]: r for r in rows}
checks = []
for line in raw.read_text(encoding="utf8").splitlines():
    triples = re.findall(
        r"(\d+(?:\.\d+)?)\s*\((\d+(?:\.\d+)?)\s*[–-]\s*(\d+(?:\.\d+)?)\)", line
    )
    if len(triples) != 4:
        continue
    name = re.sub(r"\s+", " ", line[: line.index(triples[0][0])].strip())
    if name == "LPC 16: e":
        name = "LPC 16:0e"
    row = saved[name]
    for group, triple in zip(
        ["untreated", "silibinin", "lorlatinib", "lorlatinib_silibinin"], triples
    ):
        for stat, value in zip(["median", "q1", "q3"], triple):
            assert decimal.Decimal(value) == decimal.Decimal(row[f"{group}_{stat}"])
    checks.append(name)
assert len(set(checks)) == len(rows) == 124
for r in rows:
    ratio = float(r["lorlatinib_median"]) / float(r["untreated_median"])
    effect = math.log2(ratio)
    assert abs(effect - float(r["L"])) < 1e-12
    r["ratio_recalculated"] = ratio
    r["log2_ratio_recalculated"] = effect
with (D / "all124_lipids.csv").open("w", encoding="utf8", newline="") as f:
    out = csv.DictWriter(f, fieldnames=rows[0])
    out.writeheader()
    out.writerows(rows)
groups = ["DG", "TG", "PC", "LPC", "PE", "SM", "ChoE"]
summary = []
for group in groups:
    r = [x for x in rows if x["lipid_class"] == group]
    values = [x["log2_ratio_recalculated"] for x in r]
    ratios = [x["ratio_recalculated"] for x in r]
    summary.append(
        {
            "lipid_class": group,
            "n_species": len(r),
            "increased_species": sum(x > 0 for x in values),
            "median_log2_ratio": statistics.median(values),
            "median_ratio": statistics.median(ratios),
            "minimum_log2_ratio": min(values),
            "maximum_log2_ratio": max(values),
        }
    )
with (D / "class_summary.csv").open("w", encoding="utf8", newline="") as f:
    out = csv.DictWriter(f, fieldnames=summary[0])
    out.writeheader()
    out.writerows(summary)
old = W / "source_inputs/pathway_inputs"
for fn in [
    "host_all1257.csv",
    "tumour_all1440_rank_context.csv",
    "host_condition_programmes.csv",
    "fixed_programme_selection.csv",
    "HEPG2_all18_condition_metadata.tsv",
]:
    shutil.copy2(old / fn, D / fn)
pdf = W / "source_inputs/ijms-1877692-supplementary.pdf"
source_hash = (
    hashlib.sha256(pdf.read_bytes()).hexdigest()
    if pdf.exists()
    else json.loads(
        (W / "source_inputs/source_manifest.json").read_text(encoding="utf8")
    )["original_pdf_sha256"]
)
q = {
    "lipid_species": 124,
    "original_summary_values_checked": 124 * 12,
    "summary_values_match": True,
    "ratio_max_absolute_error": max(
        abs(r["log2_ratio_recalculated"] - float(r["L"])) for r in rows
    ),
    "increased_species": sum(r["log2_ratio_recalculated"] > 0 for r in rows),
    "class_summaries": summary,
    "time_annotation": "No time label is assigned to the lipid summary table: source table headers say 24 h and the article/figure says 48 h.",
    "lipidomics_concentration": "1 micromolar lorlatinib in Huh7 cells",
    "source_doi": "10.3390/ijms23179986",
    "source_pdf_sha256": source_hash,
}
(W / "qa/numerical_checks.json").write_text(
    json.dumps(q, ensure_ascii=False, indent=2), encoding="utf8"
)
print(json.dumps(q, ensure_ascii=False))
