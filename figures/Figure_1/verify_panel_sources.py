"""Recalculate clinical proportions and pathway rankings against the journal archive."""

from collections import defaultdict
import csv
from hashlib import sha256
from io import BytesIO, StringIO
import json
from math import hypot, isclose, sqrt
from pathlib import Path
import re
from statistics import median, NormalDist
import xml.etree.ElementTree as ET
from zipfile import ZipFile

DIR = Path(__file__).resolve().parent
ROOT = DIR
DIR = ROOT / "validation"
import gzip

PATHWAY = "R-HSA-191273"
PROJECTS = [
    ("crizotinib", "LJP005"),
    ("crizotinib", "PCLB003"),
    ("alectinib", "LJP009"),
]


def write_table(name, rows):
    with (DIR / name).open("w", encoding="utf-8-sig", newline="") as target:
        writer = csv.DictWriter(target, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def wilson(k, n):
    p = k / n
    z = NormalDist().inv_cdf(0.975)
    den = 1 + z * z / n
    centre = (p + z * z / (2 * n)) / den
    margin = z * sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / den
    return centre - margin, centre + margin


def newcombe(a, n, b, m):
    p, q = a / n, b / m
    pl, pu = wilson(a, n)
    ql, qu = wilson(b, m)
    return p - q, p - q - hypot(p - pl, qu - q), p - q + hypot(pu - p, q - ql)


source = DIR / "CROWN5_A1_selected_rows.json"
doc = json.loads(source.read_bytes())[0]["documents"][0]
passages = doc["passages"]
table_passage = next(
    p
    for p in passages
    if p["infons"].get("id") == "tblA1" and p["infons"].get("type") == "table"
)
table = ET.fromstring(table_passage["infons"]["xml"])
header = ["".join(cell.itertext()) for cell in table.findall("./thead/tr")[0]]
n, m = [int(re.search(r"n = (\d+)", name)[1]) for name in header[1:]]
assert (n, m) == (149, 142)
clinical = []
for row in table.findall("./tbody/tr"):
    cells = row.findall("td")
    label = cells[0].text.strip()
    if label not in {"Hypercholesterolemia", "Hypertriglyceridemia"}:
        continue
    a, b = [int(cell.text.split()[0]) for cell in [cells[1], cells[4]]]
    estimate, low, high = newcombe(a, n, b, m)
    clinical.append(
        dict(
            endpoint=label,
            lorlatinib_events=a,
            lorlatinib_n=n,
            lorlatinib_pct=100 * a / n,
            crizotinib_events=b,
            crizotinib_n=m,
            crizotinib_pct=100 * b / m,
            difference_pp=100 * estimate,
            ci95_low_pp=100 * low,
            ci95_high_pp=100 * high,
        )
    )
assert [(r["lorlatinib_events"], r["crizotinib_events"]) for r in clinical] == [
    (108, 5),
    (99, 8),
]
write_table("CROWN5_reported_AE_newcombe.csv", clinical)
duration_source = next(
    p["text"]
    for p in passages
    if p["text"].startswith("The median duration of treatment was ")
)
match = re.search(
    r"was ([\d.]+) months \(IQR, ([\d.]+)-([\d.]+)\) with lorlatinib and ([\d.]+) months \(IQR, ([\d.]+)-([\d.]+)\)",
    duration_source,
)
assert match and list(map(float, match.groups())) == [57.0, 13.9, 63.3, 9.6, 4.7, 17.1]
write_table(
    "CROWN5_treatment_months.csv",
    [
        dict(
            arm=arm,
            median_months=match[group],
            q1_months=match[group + 1],
            q3_months=match[group + 2],
        )
        for arm, group in [("lorlatinib", 1), ("crizotinib", 4)]
    ],
)


def archive_table(name, delimiter=","):
    with (ROOT / "data" / name).open(encoding="utf-8-sig") as table:
        return list(csv.DictReader(table, delimiter=delimiter))


global_rows = archive_table("Figure2_global_pathways.csv")
condition_rows = [
    r for r in archive_table("host_condition_programmes.csv") if r["pathway"] == PATHWAY
]
metadata = {
    r["sig_id"]: r for r in archive_table("HEPG2_all18_condition_metadata.tsv", "\t")
}
scores = defaultdict(list)
whole = ROOT / "source_inputs/condition_scores.tsv.gz"
with gzip.open(whole, "rt", encoding="utf-8-sig") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["stratum"] in {"crizotinib_24h_QC", "alectinib_24h_QC"}:
            scores[(r["project"], r["pathway"])].append(r)

ranks = []
condition_results = []
shared_doses = set.intersection(
    *[
        {float(r["dose_uM"]) for r in condition_rows if r["project"] == project}
        for _, project in PROJECTS
    ]
)
assert shared_doses == {0.12, 0.37, 3.33}
for drug, project in PROJECTS:
    field = f"{drug}_{project}_median_mean_z"
    per_project = {r["pathway"]: float(r[field]) for r in global_rows}
    for pathway, archive_score in per_project.items():
        raw_score = median(float(r["mean_z"]) for r in scores[project, pathway])
        assert isclose(archive_score, raw_score, abs_tol=1e-12)
    target = per_project[PATHWAY]
    selected = sorted(
        (r for r in condition_rows if r["project"] == project),
        key=lambda r: float(r["dose_uM"]),
    )
    for r in selected:
        assert r["qc_pass"] == metadata[r["sig_id"]]["qc_pass"] == "1"
        original = next(
            x for x in scores[project, PATHWAY] if x["sig_id"] == r["sig_id"]
        )
        for field2 in ["mean_z", "FDR_family", "condition_rank_all_programs"]:
            assert isclose(
                float(r[field2]), float(original[field2]), rel_tol=1e-12, abs_tol=1e-15
            )
        condition_results.append(
            {
                k: r[k]
                for k in [
                    "project",
                    "drug",
                    "sig_id",
                    "dose_uM",
                    "time_h",
                    "native_2020_nsample",
                    "native_2020_is_hiq",
                    "NGenes",
                    "defined",
                    "landmark_measured",
                    "mean_z",
                    "PValue",
                    "FDR_family",
                    "condition_rank_all_programs",
                    "test_family_n",
                ]
            }
        )
    zs = [float(r["mean_z"]) for r in selected]
    qs = [float(r["FDR_family"]) for r in selected]
    common = [r for r in selected if float(r["dose_uM"]) in shared_doses]
    ranks.append(
        dict(
            project=project,
            drug=drug,
            eligible_pathways=len(per_project),
            rank_by_descending_median_z=1
            + sum(s > target for s in per_project.values()),
            median_z=target,
            n_24h_conditions=len(zs),
            n_positive=sum(z > 0 for z in zs),
            n_positive_q_lt_0_05=sum(z > 0 and q < 0.05 for z, q in zip(zs, qs)),
            min_z=min(zs),
            max_z=max(zs),
            minimum_family_q=min(qs),
            shared_doses_median_z=median(float(r["mean_z"]) for r in common),
            shared_doses_positive_q_lt_0_05=sum(
                float(r["mean_z"]) > 0 and float(r["FDR_family"]) < 0.05 for r in common
            ),
        )
    )
write_table("HepG2_all_project_pathway_ranks.csv", ranks)
write_table("HepG2_cholesterol_all_15_conditions.csv", condition_results)
mouse_rows = []


def mouse_rank(label, other, pathway_field, target, field):
    all_valid = [r for r in other if r[field] not in {"NA", ""}]
    row = next(r for r in all_valid if r[pathway_field] == target)
    q = float(row[field])
    mouse_rows.append(
        dict(
            universe=label,
            pathway=target,
            direction=row.get("mouse_Direction", row.get("Direction")),
            n_genes=row.get("mouse_NGenes", row.get("NGenes")),
            q=q,
            rank_by_ascending_q=1 + sum(float(r[field]) < q for r in all_valid),
            n_pathways=len(all_valid),
        )
    )


mouse_rank(
    "HepG2-overlap ortholog-mapped mouse", global_rows, "pathway", PATHWAY, "mouse_FDR"
)
for filename, label, pfield, pid in [
    (
        "mouse_human_harmonized_Reactome_CAMERA.tsv",
        "Full human-ortholog mouse CAMERA",
        "pathway",
        PATHWAY,
    ),
    (
        "mouse_Reactome_CAMERA_full.tsv",
        "Mouse-native Reactome CAMERA",
        "pathway_id",
        "R-MMU-191273",
    ),
]:
    with gzip.open(
        ROOT / "source_inputs" / (filename + ".gz"), "rt", encoding="utf-8-sig"
    ) as f:
        mouse_rank(label, list(csv.DictReader(f, delimiter="\t")), pfield, pid, "FDR")
write_table("Mouse_pathway_rank_denominators.csv", mouse_rows)
print(
    "Verified source counts, durations, 3,771 project-level pathway scores, 15 conditions, and three mouse denominators."
)
