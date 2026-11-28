from pathlib import Path
import json, shutil
import numpy as np, pandas as pd
from scipy.stats import norm

W = Path(__file__).resolve().parents[1]
P = W.parents[2]
O = W / "results"
f = O / "reporter_metabolites_all_primary.tsv.gz"
original = O / "reporter_metabolites_initial_20000.tsv.gz"
if not original.exists():
    shutil.copy2(f, original)
d = pd.read_csv(original, sep="\t")
target = d[d.competitive_p.le(1 / 20001 + 1e-12)][
    ["model", "n_measured_genes"]
].drop_duplicates()
gene = pd.read_csv(
    P / "work/20261114_跨药物机制与靶点审查/tumor_bridge/gene_effects_all.tsv.gz",
    sep="\t",
)
gene = gene[gene.primary_exposure_contrast].rename(
    columns={"gene_key": "symbol", "p_value": "p", "effect": "logFC"}
)
M = json.loads((W / "downloads/model_parsed.json").read_text())
universe = {g["name"] for g in M["genes"]}
rng = np.random.default_rng(271205121)
B = 1000000
records = []
for row in target.itertuples():
    gg = gene[
        gene.model.eq(row.model)
        & gene.symbol.isin(universe)
        & gene.p.notna()
        & gene.logFC.notna()
    ]
    z = norm.isf(gg.p.clip(1e-15, 1 - 1e-15).to_numpy())
    k = int(row.n_measured_genes)
    null = np.empty(B)
    j = 0
    while j < B:
        size = min(20000, B - j)
        if k < 50:
            draws = rng.integers(0, len(z), size=(size, k))
            valid = np.all(np.diff(np.sort(draws, axis=1), axis=1) > 0, axis=1)
            vals = z[draws[valid]].sum(1) / np.sqrt(k)
        else:
            vals = np.array(
                [
                    z[rng.choice(len(z), k, replace=False)].sum() / np.sqrt(k)
                    for _ in range(size)
                ]
            )
        null[j : j + len(vals)] = vals
        j += len(vals)
    idx = d.model.eq(row.model) & d.n_measured_genes.eq(k)
    obs = d.loc[idx, "raw_reporter_score"].to_numpy()
    ns = np.sort(null)
    count = B - np.searchsorted(ns, obs, side="left")
    d.loc[idx, "competitive_p"] = (1 + count) / (B + 1)
    d.loc[idx, "background_mean"] = null.mean()
    d.loc[idx, "background_sd"] = null.std(ddof=1)
    d.loc[idx, "reporter_z"] = (obs - null.mean()) / null.std(ddof=1)
    d.loc[idx, "null_draws"] = B
    records.append(
        {
            "model": row.model,
            "n_measured_genes": k,
            "metabolites_recomputed": int(idx.sum()),
            "null_draws": B,
            "min_tail_count": int(count.min()),
        }
    )
    print(records[-1], flush=True)


def bh(x):
    p = x.to_numpy()
    r = np.argsort(p)
    q = np.empty(len(p))
    q[r] = np.minimum.accumulate((p[r] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    return q.clip(0, 1)


d["competitive_BH_all_metabolites"] = d.groupby("model").competitive_p.transform(bh)
d.to_csv(f, sep="\t", index=False)
d[d.subsystems.str.contains("Cholesterol biosynthesis")].to_csv(
    O / "sterol_reporter_metabolites.tsv", sep="\t", index=False
)
pd.DataFrame(records).to_csv(
    O / "reporter_tail_precision_extensions.tsv", sep="\t", index=False
)
dg = d.groupby("model").agg(
    n=("competitive_p", "size"),
    min_p=("competitive_p", "min"),
    min_q=("competitive_BH_all_metabolites", "min"),
    q05=("competitive_BH_all_metabolites", lambda x: sum(x < 0.05)),
    max_draws=("null_draws", "max"),
)
dg.to_csv(O / "reporter_MC_resolution_final.tsv", sep="\t")
s = json.loads((O / "analysis_summary.json").read_text())
s["reporter_q05_counts"] = dg.q05.to_dict()
s["reporter_tail_refinement"] = {
    "seed": 271205121,
    "initial_draws": 20000,
    "extended_draws": 1000000,
    "selection_rule": "Every model-by-neighbor-size block with any zero-tail initial Monte Carlo hit; all metabolites in each selected block recomputed",
    "blocks": len(records),
}
(O / "analysis_summary.json").write_text(json.dumps(s, indent=2))
print(dg.to_string(), flush=True)
