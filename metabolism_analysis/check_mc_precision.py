from pathlib import Path
import numpy as np, pandas as pd, json, hashlib
from scipy.stats import beta

W = Path(__file__).resolve().parents[1]
O = W / "results"
(W / "qa").mkdir(exist_ok=True)
d = pd.read_csv(O / "reporter_metabolites_all_primary.tsv.gz", sep="\t")
n = d.null_draws.to_numpy(int)
k = np.rint(d.competitive_p.to_numpy() * (n + 1) - 1).astype(int)
d["mc_tail_count"] = k
d["mc_tail_lower95"] = np.where(k > 0, beta.ppf(0.025, np.maximum(k, 1), n - k + 1), 0)
d["mc_tail_upper95"] = np.where(k < n, beta.ppf(0.975, k + 1, np.maximum(n - k, 1)), 1)


def bh(v):
    p = np.asarray(v)
    idx = np.argsort(p)
    q = np.empty(len(p))
    q[idx] = np.minimum.accumulate((p[idx] * len(p) / np.arange(1, len(p) + 1))[::-1])[
        ::-1
    ]
    return q.clip(0, 1)


d["mc_BH_lower95"] = d.groupby("model").mc_tail_lower95.transform(bh)
d["mc_BH_upper95"] = d.groupby("model").mc_tail_upper95.transform(bh)
d.to_csv(O / "reporter_MC_tail_precision.tsv.gz", sep="\t", index=False)
t = d[(d.competitive_BH_all_metabolites < 0.1) | (d.mc_tail_count == 0)]
t.to_csv(O / "reporter_MC_near_threshold.tsv", sep="\t", index=False)
print(
    t.groupby("model")
    .agg(
        n=("model", "size"),
        minq=("competitive_BH_all_metabolites", "min"),
        q95_upper=("mc_BH_upper95", "min"),
        q95_lower=("mc_BH_lower95", "min"),
    )
    .to_string()
)
print(
    "near .05 interval crossings",
    sum((d.mc_BH_lower95 < 0.05) & (d.mc_BH_upper95 >= 0.05)),
)
qa = {
    "scope": "Numerical Monte Carlo tail-probability uncertainty only; intervals are not biological confidence intervals",
    "confidence_method": "two-sided Clopper-Pearson for tail probability; BH endpoint projections are sensitivity diagnostics, not simultaneous intervals",
    "initial_sha256": hashlib.sha256(
        (O / "reporter_metabolites_initial_20000.tsv.gz").read_bytes()
    ).hexdigest(),
    "full_final_sha256": hashlib.sha256(
        (O / "reporter_metabolites_all_primary.tsv.gz").read_bytes()
    ).hexdigest(),
    "near_threshold_rows": len(t),
    "mc_BH_interval_crossing_005": int(
        sum((d.mc_BH_lower95 < 0.05) & (d.mc_BH_upper95 >= 0.05))
    ),
}
(W / "qa/MonteCarlo_precision.json").write_text(json.dumps(qa, indent=2))
