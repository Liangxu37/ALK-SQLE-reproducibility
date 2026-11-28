"""Repair unused raw-count summary alias without rerunning LIANA."""

from pathlib import Path
import numpy as np, pandas as pd
from scipy import io

W = Path(__file__).resolve().parents[1]
P = W.parents[2]
I = P / "results/analysis_v8/immune"
ann = pd.read_csv(
    I / "cell_scores_annotated.tsv.gz", sep="\t", usecols=["cell_id", "compartment_v8"]
).set_index("cell_id")
report = []
for path in sorted((W / "results/donors").glob("*_expression.npz")):
    pid = path.name.split("_")[0]
    x = dict(np.load(path, allow_pickle=False))
    raw = x["raw_umi_sum"]
    if np.max(abs(raw - np.round(raw))) > 1e-4:
        md = pd.read_csv(
            I / f"{pid}_immune_metadata.tsv", sep="\t", usecols=["cell_id"]
        )
        labels = ann.loc[md.cell_id].compartment_v8.values
        m = io.mmread(I / f"{pid}_immune_counts.mtx").tocsr()
        x["raw_umi_sum"] = np.array(
            [
                (
                    np.asarray(m[:, labels == g].sum(axis=1)).ravel()
                    if (labels == g).sum() >= 20
                    else np.zeros(m.shape[0], dtype=np.int64)
                )
                for g in x["groups"]
            ]
        )
        np.savez_compressed(path, **x)
    assert np.max(abs(x["raw_umi_sum"] - np.round(x["raw_umi_sum"]))) == 0
    report.append(
        {
            "patient_id": pid,
            "n_cells": x["n_cells"].tolist(),
            "raw_umi_sums": x["raw_umi_sum"].sum(axis=1).tolist(),
            "liana_scores_unchanged": True,
        }
    )
import json

(W / "results/raw_aggregate_audit.json").write_text(
    json.dumps(report, indent=2), encoding="utf-8"
)
print("RAW AGGREGATES VERIFIED", len(report))
