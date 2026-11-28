from pathlib import Path
import sys, json, itertools, math

sys.path.insert(0, str(Path(__file__).parent / "deps"))
import numpy as np, pandas as pd, numcodecs

ROOT = Path(__file__).resolve().parents[3]
INP = ROOT / "inputs/analysis_v8/spatial/dual_sims"
OUT = ROOT / "results/analysis_v8/spatial"
OUT.mkdir(parents=True, exist_ok=True)


def readarr(key):
    p = INP / key
    z = json.loads((p / ".zarray").read_text())
    shape = z["shape"]
    cs = z["chunks"]
    out = np.empty(shape, dtype=z["dtype"])
    for ix in itertools.product(*[range(math.ceil(n / c)) for n, c in zip(shape, cs)]):
        b = (p / ".".join(map(str, ix))).read_bytes()
        if z["compressor"]:
            b = numcodecs.get_codec(z["compressor"]).decode(b)
        for f in reversed(z.get("filters") or []):
            b = numcodecs.get_codec(f).decode(b)
        ar = (
            np.asarray(b)
            if isinstance(b, np.ndarray)
            else np.frombuffer(b, dtype=z["dtype"])
        )
        ar = ar.reshape(cs, order=z["order"])
        target = tuple(
            slice(i * c, min((i + 1) * c, n)) for i, c, n in zip(ix, cs, shape)
        )
        source = tuple(slice(0, s.stop - s.start) for s in target)
        out[target] = ar[source]
    return out


X = readarr("X")
names = readarr("var/feature_name")
ids = readarr("obs/_index")
xy = readarr("obsm/X_spatial")
meta = pd.DataFrame(dict(cell_id=ids, x=xy[:, 0], y=xy[:, 1]))
for name in ["Protein Cluster", "Lipmet Cluster"]:
    code = readarr("obs/" + name)
    cats = readarr("obs/__categories/" + name)
    meta[name] = cats[code]
    print(name, np.unique(meta[name], return_counts=True), flush=True)
meta.to_csv(OUT / "dualsims_cell_metadata.csv", index=False)
pd.DataFrame(X, index=ids, columns=names).rename_axis("cell_id").to_csv(
    OUT / "dualsims_complete_raw_intensity.csv.gz"
)
np.savez_compressed(
    OUT / "dualsims_complete.npz",
    X=X,
    names=names.astype(str),
    ids=ids.astype(str),
    xy=xy,
)
print("features", names, flush=True)
pr = pd.DataFrame(X[:, :19], columns=names[:19])
pr["cluster"] = meta["Protein Cluster"]
pr.groupby("cluster").median().to_csv(OUT / "dualsims_protein_cluster_median_raw.csv")
print(pr.groupby("cluster").median().to_string(), flush=True)
assert (
    X.shape == (1953, 176)
    and len(np.unique(ids)) == 1953
    and np.isfinite(X).all()
    and (X >= 0).all()
)
