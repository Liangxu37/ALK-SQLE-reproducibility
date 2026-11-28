"""Donor-aware human liver spatial program localization. No figures."""

from pathlib import Path
import os, json, re, hashlib

os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["OMP_NUM_THREADS"] = "2"
import numpy as np, pandas as pd, h5py
from scipy import sparse, stats
from sklearn.neighbors import NearestNeighbors

ROOT = Path(__file__).resolve().parents[3]
INP = ROOT / "inputs/analysis_v8/spatial"
OUT = ROOT / "results/analysis_v8/spatial/visium"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261105)


def bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    v = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    q = np.empty_like(v)
    q[o] = np.minimum(v, 1)
    return q


markers = {
    "Hepatocyte": ["ALB", "APOA1", "APOA2", "TTR", "ASGR1", "HNF4A"],
    "Kupffer": ["MARCO", "VSIG4", "TIMD4", "CD163", "C1QA", "C1QB", "C1QC"],
    "LAM": ["TREM2", "SPP1", "GPNMB", "CD9", "LPL", "APOE"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "EMCN", "CLEC4G", "STAB2"],
    "Stromal": ["COL1A1", "COL1A2", "DCN", "LUM", "ACTA2"],
    "Cholangiocyte": ["KRT19", "KRT7", "EPCAM", "SOX9"],
    "Tcell": ["CD3D", "CD3E", "TRAC", "CD247"],
    "Periportal": ["CPS1", "ASS1", "ASL", "OTC", "PCK1"],
    "Pericentral": ["GLUL", "CYP2E1", "CYP1A2", "CYP3A4"],
}
(INP / "spatial_marker_definition.json").write_text(
    json.dumps(
        {
            "source": "Guilliams et al Cell2022 10.1016/j.cell.2021.12.018; Tian et al DevCell2024 10.1016/j.devcel.2024.01.025; curated identity/program anchors",
            "usage": "spot-level marker programs; not discrete cell type assignments or inferred abundance",
            "markers": markers,
        },
        indent=2,
    ),
    encoding="utf8",
)
gmt = ROOT / "inputs/analysis_v3/pathway_regulation/ReactomePathways.gmt"
terms = []
for line in gmt.read_text().splitlines():
    a = line.split("\t")
    nm = a[0]
    if re.search(
        "cholesterol|fatty.acid|triglycer|triacyl|lipoprotein|phospholipid|sphingo|bile.acid|lipid.metabolism|metabolism.of.lipids",
        nm,
        re.I,
    ) and not re.search("insulin secretion|receptors|GPR40|phagocytosis", nm, re.I):
        terms.append((nm, a[1], list(dict.fromkeys(a[2:]))))
identity = set(sum(markers.values(), []))
(INP / "spatial_lipid_pathways.json").write_text(
    json.dumps(
        {
            "gmt_sha256": hashlib.sha256(gmt.read_bytes()).hexdigest(),
            "selection": "prespecified pathway-name regex in code; insulin/receptor and phagocytosis terms excluded",
            "score": "mean gene z(log1p(CP10k)) across spots within section; marker-anchor genes removed from lipid pathways to avoid overlap-driven marker correlations",
            "terms": terms,
        },
        indent=2,
    ),
    encoding="utf8",
)
allqc = []
assoc = []
morans = []
coverage = []
spatialrows = []
for soft in sorted((INP / "visium").glob("*.soft")):
    text = soft.read_text()
    gsm = soft.stem
    donor = re.search(r"Human (H\d+)", text)[1]
    condition = re.search(r"condition: ([^\n\r]+)", text)[1]
    h5 = next((INP / "visium").glob(gsm + "*matrix*.h5"))
    pos = next((INP / "visium").glob(gsm + "*positions*.gz"))
    with h5py.File(h5, "r") as f:
        m = f["matrix"]
        X = (
            sparse.csc_matrix(
                (m["data"][:], m["indices"][:], m["indptr"][:]),
                shape=tuple(m["shape"][:]),
            )
            .T.tocsr()
            .astype(float)
        )
        genes = np.array([x.decode() for x in m["features/name"][:]])
        bar = np.array([x.decode() for x in m["barcodes"][:]])
    p = (
        pd.read_csv(
            pos,
            header=None,
            names=[
                "barcode",
                "in_tissue",
                "array_row",
                "array_col",
                "image_y",
                "image_x",
            ],
        )
        .set_index("barcode")
        .loc[bar]
        .reset_index()
    )
    umi = np.asarray(X.sum(1)).ravel()
    ng = np.asarray((X > 0).sum(1)).ravel()
    mt = (
        np.asarray(X[:, np.char.startswith(genes, "MT-")].sum(1)).ravel()
        / np.maximum(umi, 1)
        * 100
    )
    keep = (p.in_tissue.values == 1) & (umi >= 500) & (ng >= 200) & (mt < 30)
    qc = p.copy()
    qc["total_umi"] = umi
    qc["n_genes"] = ng
    qc["pct_mt"] = mt
    qc["pass_qc"] = keep
    qc.to_csv(OUT / (gsm + "_spot_QC.csv"), index=False)
    X = X[keep]
    p = p.loc[keep].copy().reset_index(drop=True)
    umi = umi[keep]
    ng = ng[keep]
    mt = mt[keep]
    # Sum duplicated HGNC symbols before program scoring.
    un, inv = np.unique(genes, return_inverse=True)
    mapping = sparse.csr_matrix(
        (np.ones(len(inv)), (np.arange(len(inv)), inv)), shape=(len(inv), len(un))
    )
    X = (X @ mapping).tocsr()
    genes = un
    norm = X.multiply((1e4 / umi)[:, None]).tocsr()
    norm.data = np.log1p(norm.data)
    eligible = np.asarray((X > 0).sum(0)).ravel() >= 10
    idx = {g: i for i, g in enumerate(genes) if eligible[i]}
    used = set(sum(markers.values(), [])) | set(g for _, _, gs in terms for g in gs)
    used = sorted(used & set(idx))
    mat = norm[:, [idx[g] for g in used]].toarray()
    z = (mat - mat.mean(0)) / np.maximum(mat.std(0), 1e-8)
    zi = {g: i for i, g in enumerate(used)}
    scores = {}
    for name, gs in markers.items():
        sel = [g for g in gs if g in zi]
        scores["marker_" + name] = (
            z[:, [zi[g] for g in sel]].mean(1)
            if len(sel) >= 2
            else np.full(len(p), np.nan)
        )
    for nm, acc, gs in terms:
        sel = [g for g in gs if g in zi and g not in identity]
        coverage.append(
            dict(
                gsm=gsm,
                donor=donor,
                pathway=nm,
                reactome=acc,
                total=len(gs),
                measured=len(sel),
                excluded_marker_genes=";".join(sorted(set(gs) & identity)),
                genes=";".join(sel),
            )
        )
        if len(sel) >= 5 and len(sel) / len(gs) >= 0.2:
            scores[acc] = z[:, [zi[g] for g in sel]].mean(1)
    S = pd.DataFrame(scores)
    S["zonation"] = S.marker_Pericentral - S.marker_Periportal
    p["gsm"] = gsm
    p["donor"] = donor
    p["condition"] = condition
    p["total_umi"] = umi
    p["n_genes"] = ng
    p["pct_mt"] = mt
    # Four by four balanced coordinate blocks; aggregate gives within-section spatial units.
    p["block_x"] = pd.qcut(p.image_x, 4, labels=False, duplicates="drop")
    p["block_y"] = pd.qcut(p.image_y, 4, labels=False, duplicates="drop")
    p["block"] = p.block_x.astype(str) + "_" + p.block_y.astype(str)
    p = pd.concat([p, S], axis=1)
    p.to_csv(OUT / (gsm + "_spatial_program_scores.csv.gz"), index=False)
    spatialrows.append(p)
    allqc.append(
        dict(
            gsm=gsm,
            donor=donor,
            condition=condition,
            input_spots=len(keep),
            retained_spots=int(keep.sum()),
            median_umi=float(np.median(umi)),
            median_genes=float(np.median(ng)),
            measured_pathways=sum(k.startswith("R-HSA") for k in S),
            source_matrix=str(h5.relative_to(ROOT)),
        )
    )
    cols = [c for c in S if c.startswith("R-HSA")]
    byblock = p.groupby("block")[
        [
            *cols,
            "zonation",
            "marker_Kupffer",
            "marker_LAM",
            "marker_Hepatocyte",
            "total_umi",
        ]
    ].median()
    blockn = p.groupby("block").size()
    byblock = byblock.loc[blockn >= 10]
    for c in cols:
        for target in ["zonation", "marker_Kupffer", "marker_LAM"]:
            # Partial rank correlation controlling sequencing depth and broad hepatocyte signal.
            rank = (
                byblock[[c, target, "total_umi", "marker_Hepatocyte"]].rank().to_numpy()
            )
            design = np.column_stack([np.ones(len(rank)), rank[:, 2:]])
            resid = (
                rank[:, :2]
                - design @ np.linalg.lstsq(design, rank[:, :2], rcond=None)[0]
            )
            rho = float(np.corrcoef(resid.T)[0, 1])
            r0 = resid[:, 0]
            r1 = resid[:, 1]
            null = np.array(
                [np.corrcoef(r0, rng.permutation(r1))[0, 1] for _ in range(999)]
            )
            pv = float((1 + np.sum(np.abs(null) >= abs(rho))) / 1000)
            assoc.append(
                dict(
                    gsm=gsm,
                    donor=donor,
                    condition=condition,
                    reactome=c,
                    target=target,
                    partial_spearman=rho,
                    spatial_blocks=len(byblock),
                    permutation_p=pv,
                )
            )
    # Descriptive spatial autocorrelation on symmetric kNN graph. Individual spots are not patient replicates.
    xy = p[["image_x", "image_y"]].to_numpy()
    kn = NearestNeighbors(n_neighbors=7).fit(xy)
    nbr = kn.kneighbors(xy, return_distance=False)[:, 1:]
    W = sparse.csr_matrix(
        (np.ones(nbr.size), (np.repeat(np.arange(len(xy)), 6), nbr.ravel())),
        shape=(len(xy), len(xy)),
    )
    W = W.maximum(W.T)
    w0 = W.sum()
    for c in cols:
        v = S[c].to_numpy()
        v = v - v.mean()
        mi = len(v) / w0 * float(v @ (W @ v)) / float(v @ v)
        morans.append(dict(gsm=gsm, donor=donor, reactome=c, moran_I=mi))
    print(gsm, donor, len(keep), "->", len(p), "pathways", len(cols), flush=True)
pd.DataFrame(allqc).to_csv(OUT / "sample_manifest_QC.csv", index=False)
pd.DataFrame(coverage).to_csv(OUT / "pathway_coverage.csv", index=False)
A = pd.DataFrame(assoc)
A["FDR_all_section_tests"] = bh(A.permutation_p)
A.to_csv(OUT / "all_spatial_block_associations.csv", index=False)
M = pd.DataFrame(morans)
M.to_csv(OUT / "pathway_spatial_autocorrelation.csv", index=False)
don = A.groupby(["donor", "reactome", "target"], as_index=False).agg(
    partial_spearman=("partial_spearman", "mean"), sections=("gsm", "nunique")
)
don.to_csv(OUT / "donor_level_associations.csv", index=False)
summary = (
    don.groupby(["reactome", "target"])
    .agg(
        donors=("donor", "nunique"),
        median_partial_spearman=("partial_spearman", "median"),
        min_partial_spearman=("partial_spearman", "min"),
        max_partial_spearman=("partial_spearman", "max"),
        positive_donors=("partial_spearman", lambda x: int((x > 0).sum())),
        negative_donors=("partial_spearman", lambda x: int((x < 0).sum())),
    )
    .reset_index()
)
namemap = {acc: nm for nm, acc, _ in terms}
summary["pathway"] = summary.reactome.map(namemap)
summary["direction_consistency"] = (
    summary[["positive_donors", "negative_donors"]].max(axis=1) / summary.donors
)
summary.to_csv(OUT / "cross_donor_pathway_localization.csv", index=False)
pd.concat(spatialrows, ignore_index=True).to_csv(
    OUT / "all_sections_spatial_scores.csv.gz", index=False
)
print(
    summary.sort_values(
        ["direction_consistency", "median_partial_spearman"], ascending=False
    )
    .head(12)
    .to_string(index=False),
    flush=True,
)
