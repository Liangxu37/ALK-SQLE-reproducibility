"""Donor-wise LIANA consensus; no plotting and no changes to frozen inputs."""

from pathlib import Path
import os, json, hashlib, time, sys

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("MKL_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")
import numpy as np, pandas as pd
from scipy import io, sparse
from threadpoolctl import threadpool_limits

threadpool_limits(2)
import anndata as ad, scanpy as sc, liana as li
from importlib.metadata import version

W = Path(__file__).resolve().parents[1]
P = W.parents[2]
I = P / "results/analysis_v8/immune"
O = W / "results"
O.mkdir(exist_ok=True)
(O / "donors").mkdir(exist_ok=True)
genes = (I / "all_features.txt").read_text().splitlines()
assert len(genes) == len(set(genes))
ann = pd.read_csv(
    I / "cell_scores_annotated.tsv.gz",
    sep="\t",
    usecols=["cell_id", "patient_id", "compartment_v8", "group", "R-HSA-191273"],
)
ann = ann.set_index("cell_id")
groups = ["Macrophage", "Monocyte", "CD8"]
counts_by_pair = ann.groupby(["patient_id", "compartment_v8"]).size()
eligible_pairs = set(counts_by_pair[counts_by_pair >= 20].index)
incl = ann.compartment_v8.isin(groups) & pd.Series(
    [(r.patient_id, r.compartment_v8) in eligible_pairs for r in ann.itertuples()],
    index=ann.index,
)
ann.loc[incl].to_csv(
    O / "included_cell_annotations.tsv.gz", sep="\t", compression="gzip"
)
ann.loc[~incl, ["patient_id", "compartment_v8"]].value_counts().to_csv(
    O / "excluded_unresolved_or_other_lineages.tsv", sep="\t"
)
resource = pd.read_csv(W / "resources/liana_consensus.tsv", sep="\t")
resource.to_csv(W / "resources/liana_consensus.tsv", sep="\t", index=False)
contract = {
    "dataset": "GSE274934",
    "groups": groups,
    "all_immune_cells": len(ann),
    "included_cells": int(incl.sum()),
    "excluded_cells": int((~incl).sum()),
    "exclusion": "Other T/NK and unresolved/cycling/mixed lineages are not assigned directional sender-receiver identities in this analysis.",
    "normalization": "All source genes; per-cell 10000 UMI then natural log1p",
    "expression_prop": 0.1,
    "min_cells_per_donor_group": 20,
    "n_perms": 1000,
    "seed": 20261114,
    "resource": "LIANA consensus",
    "methods": "LIANA rank_aggregate default five published methods",
    "primary_program": "Frozen independently drug-associated Reactome cholesterol biosynthesis R-HSA-191273, 27 source genes",
    "donor_summary": "Ranks summarize within-donor interactions; donor is the independent unit. No patient group differential claim is assumed.",
    "versions": {
        p: version(p)
        for p in ["liana", "scanpy", "anndata", "numpy", "pandas", "scipy"]
    },
}
(W / "analysis_contract.json").write_text(
    json.dumps(contract, indent=2), encoding="utf-8"
)
summary = []
allres = []
for pid in sorted(ann.patient_id.unique()):
    t = time.time()
    out = O / "donors" / f"{pid}_liana.tsv.gz"
    ep = O / "donors" / f"{pid}_expression.npz"
    cp = O / "donors" / f"{pid}_group_counts.tsv"
    if out.exists() and ep.exists() and cp.exists():
        print("REUSE NEW BRANCH FINISHED", pid, flush=True)
        allres.append(pd.read_csv(out, sep="\t"))
        summary.append(pd.read_csv(cp, sep="\t"))
        continue
    meta = pd.read_csv(I / f"{pid}_immune_metadata.tsv", sep="\t", usecols=["cell_id"])
    obs = ann.loc[meta.cell_id].copy()
    obs.index = meta.cell_id
    raw = io.mmread(I / f"{pid}_immune_counts.mtx").tocsr().astype(np.float32)
    assert raw.shape == (len(genes), len(obs))
    keep = obs.compartment_v8.isin(groups).values
    obs = obs.loc[keep].copy()
    raw = raw[:, keep].T.tocsr()
    obs["cell_type"] = obs.compartment_v8.astype("category")
    gct = obs.cell_type.value_counts()
    eligible = gct[gct >= 20].index.tolist()
    ok = obs.cell_type.isin(eligible).values
    raw = raw[ok]
    obs = obs.loc[ok].copy()
    a = ad.AnnData(
        X=raw.copy(), obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene"))
    )
    sc.pp.normalize_total(a, target_sum=10000)
    sc.pp.log1p(a)
    means = []
    props = []
    ncells = []
    sums = []
    progs = []
    for g in groups:
        m = a.obs.cell_type.eq(g).values
        ncells.append(int(m.sum()))
        if m.sum():
            means.append(np.asarray(a.X[m].mean(axis=0)).ravel())
            props.append(np.asarray((a.X[m] > 0).mean(axis=0)).ravel())
            sums.append(np.asarray(raw[m].sum(axis=0)).ravel())
            progs.append(float(a.obs.loc[m, "R-HSA-191273"].mean()))
        else:
            means.append(np.zeros(len(genes)))
            props.append(np.zeros(len(genes)))
            sums.append(np.zeros(len(genes)))
            progs.append(np.nan)
    np.savez_compressed(
        ep,
        genes=np.array(genes),
        groups=np.array(groups),
        mean_log1p=np.array(means),
        prop=np.array(props),
        raw_umi_sum=np.array(sums),
        n_cells=np.array(ncells),
    )
    ct = pd.DataFrame(
        {
            "patient_id": pid,
            "group": ann.loc[ann.patient_id.eq(pid), "group"].iloc[0],
            "cell_type": groups,
            "n_cells": ncells,
            "cholesterol_program_score": progs,
        }
    )
    ct.to_csv(cp, sep="\t", index=False)
    summary.append(ct)
    print("RUN", pid, a.shape, "cells", ncells, flush=True)
    result = li.mt.rank_aggregate(
        a,
        groupby="cell_type",
        resource=resource,
        expr_prop=0.1,
        min_cells=20,
        n_perms=1000,
        seed=20261114,
        use_raw=False,
        verbose=False,
        inplace=False,
        return_all_lrs=True,
        n_jobs=1,
    )
    result["patient_id"] = pid
    result.to_csv(out, sep="\t", index=False, compression="gzip")
    allres.append(result)
    print("DONE", pid, len(result), round(time.time() - t, 1), flush=True)
pd.concat(summary, ignore_index=True).to_csv(
    O / "donor_group_coverage.tsv", sep="\t", index=False
)
r = pd.concat(allres, ignore_index=True)
r.to_csv(
    O / "all_donor_LIANA_results.tsv.gz", sep="\t", index=False, compression="gzip"
)
(O / "liana_run_summary.json").write_text(
    json.dumps(
        {
            "donors": len(summary),
            "rows": len(r),
            "columns": list(r.columns),
            "cells": int(incl.sum()),
            "resource_pairs": len(resource),
            "status": "completed",
        },
        indent=2,
    ),
    encoding="utf-8",
)
print("ALL COMPLETE", r.shape, flush=True)
