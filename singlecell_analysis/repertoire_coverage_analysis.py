"""Coverage gate explicitly defined from productive paired sequencing depth."""

from pathlib import Path
import json, itertools
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results/analysis_v8/immune"
INP = ROOT / "inputs/analysis_v8/immune"
met = pd.read_csv(OUT / "CD8_repertoire_by_patient.tsv", sep="\t")
met["eligible_depth50"] = met.paired_TCR_cells >= 50
met.to_csv(OUT / "TCR_repertoire_coverage_gate.tsv", sep="\t", index=False)
(INP / "TCR_depth_gate.json").write_text(
    json.dumps(
        {
            "minimum_paired_CD8_cells": 50,
            "rarefaction_depth": 50,
            "seed": 20261105,
            "repeats": 1000,
            "trigger": "AL08=8 and AL12=16 paired CD8, identified from sequence/QC depth before primary repertoire inference",
            "RNA_patients_retained": 9,
            "low_depth_TCR_descriptive_retained": ["AL08", "AL12"],
            "eligible_patients": met.loc[met.eligible_depth50, "patient_id"].tolist(),
            "comparison": "3 ALK vs 4 WT; exactly35 patient-label permutations; primary depth-controlled estimates, all9 raw metrics separate",
        },
        indent=2,
    )
)
t = pd.read_csv(
    OUT / "CD8_programs_and_clonotypes.tsv.gz",
    sep="\t",
    usecols=["patient_id", "group", "clone_uid", "paired_TCR"],
)
rng = np.random.default_rng(20261105)
rows = []
for p in met.loc[met.eligible_depth50, "patient_id"]:
    g = t[(t.patient_id == p) & t.paired_TCR]
    ids = g.clone_uid.to_numpy()
    records = []
    for _ in range(1000):
        _, v = np.unique(rng.choice(ids, 50, replace=False), return_counts=True)
        q = v / 50
        records.append(
            dict(
                richness=len(v),
                effective_clones=np.exp(-(q * np.log(q)).sum()),
                simpson=(q * q).sum(),
                expanded_ge2_fraction=v[v >= 2].sum() / 50,
                expanded_ge5_fraction=v[v >= 5].sum() / 50,
                largest_clone_fraction=q.max(),
            )
        )
    for name in records[0]:
        x = np.array([a[name] for a in records])
        rows.append(
            dict(
                patient_id=p,
                group=g.group.iloc[0],
                metric=name,
                depth=50,
                repeats=1000,
                mean=x.mean(),
                sampling_q025=np.quantile(x, 0.025),
                sampling_q975=np.quantile(x, 0.975),
            )
        )
rs = pd.DataFrame(rows)
rs.to_csv(OUT / "CD8_repertoire_primary_depth50.tsv", sep="\t", index=False)
tests = []
for name, g in rs.groupby("metric"):
    g = g.sort_values("patient_id")
    y = g["mean"].values
    a = (g.group == "ALK").values
    d = y[a].mean() - y[~a].mean()
    null = []
    for comb in itertools.combinations(range(len(g)), int(a.sum())):
        mask = np.isin(np.arange(len(g)), comb)
        null.append(y[mask].mean() - y[~mask].mean())
    tests.append(
        dict(
            metric=name,
            ALK_mean=y[a].mean(),
            WT_mean=y[~a].mean(),
            difference_ALK_minus_WT=d,
            n_ALK=int(a.sum()),
            n_WT=int((~a).sum()),
            p_exact=np.mean(np.abs(null) >= abs(d) - 1e-12),
            permutations=len(null),
        )
    )
r = pd.DataFrame(tests)
order = np.argsort(r.p_exact.values)
q = np.empty(len(r))
q[order] = np.minimum(
    1,
    np.minimum.accumulate(
        (r.p_exact.values[order] * len(r) / np.arange(1, len(r) + 1))[::-1]
    )[::-1],
)
r["FDR"] = q
r.to_csv(OUT / "CD8_repertoire_primary_depth50_tests.tsv", sep="\t", index=False)
print(r.to_string(index=False))
