"""Exact RNA/TCR join and sparse per-cell rank scores. No graphics."""

from pathlib import Path
import json, hashlib, sys
import numpy as np, pandas as pd
from scipy import sparse, io, stats
from threadpoolctl import threadpool_limits

threadpool_limits(2)
ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results/analysis_v8/immune"
INP = ROOT / "inputs/analysis_v8/immune"
genes = (OUT / "all_features.txt").read_text().splitlines()
gi = {g: i for i, g in enumerate(genes)}
modules = json.loads((INP / "module_definitions.json").read_text())["modules"]
coverage = []
ri = []
ci = []
vv = []
for k, m in enumerate(modules):
    present = sorted(set(m["genes"]) & set(genes))
    coverage.append(
        dict(
            module=m["id"],
            name=m["name"],
            family=m["family"],
            source=m["source"],
            source_genes=len(set(m["genes"])),
            mapped_genes=len(present),
            coverage=len(present) / len(set(m["genes"])),
            missing=";".join(sorted(set(m["genes"]) - set(genes))),
            genes=";".join(present),
        )
    )
    for g in present:
        ri.append(gi[g])
        ci.append(k)
        vv.append(1 / len(present))
membership = sparse.csr_matrix((vv, (ri, ci)), shape=(len(genes), len(modules)))
pd.DataFrame(coverage).to_csv(OUT / "module_coverage.tsv", sep="\t", index=False)
score_outputs = []
tcr_outputs = []
quality = []
for meta_path in sorted(OUT.glob("AL*_immune_metadata.tsv")):
    p = meta_path.name.split("_")[0]
    print(p, flush=True)
    md = pd.read_csv(meta_path, sep="\t", low_memory=False)
    X = io.mmread(OUT / f"{p}_immune_counts.mtx").tocsc().astype(np.float32)
    assert X.shape == (len(genes), len(md))
    W = X.copy()
    for j in range(W.shape[1]):
        a, b = W.indptr[j : j + 2]
        r = stats.rankdata(-X.data[a:b], method="average")
        W.data[a:b] = np.maximum(1501 - r, 0) / 1500
    scores = (membership.T @ W).T.toarray()
    sc = md[
        [
            "cell_id",
            "patient_id",
            "original_barcode",
            "conservative_lineage",
            "compartment",
            "cluster",
            "nCount_RNA",
            "nFeature_RNA",
        ]
    ].copy()
    for j, m in enumerate(modules):
        sc[m["id"]] = scores[:, j]
    score_outputs.append(sc)
    # RNA-detection fields provide lineage review independently of TCR results.
    required = ["CD3D", "CD3E", "TRAC", "CD4", "CD8A", "CD8B", "TRDC", "TRGC1", "TRGC2"]
    for g in required:
        sc[g + "_UMI"] = np.asarray(X[gi[g], :].toarray()).ravel() if g in gi else 0
    paths = list(
        (ROOT / "inputs/analysis_v7/immune_extension").glob(
            f"*_{p}_TCR_filtered_contig_annotations.csv.gz"
        )
    )
    assert len(paths) == 1
    tc = pd.read_csv(paths[0])
    mask = np.ones(len(tc), bool)
    for field in ["is_cell", "high_confidence", "productive"]:
        mask &= tc[field].astype(str).str.lower().eq("true")
    filtered = tc[mask & tc.chain.isin(["TRA", "TRB"])].copy()
    audit = dict(
        patient=p,
        contigs_all=len(tc),
        contigs_productive_highconfidence_ab=len(filtered),
        barcodes_all=tc.barcode.nunique(),
        RNA_retained_immune=len(md),
    )
    cell_tcr = []
    for barcode, t in filtered.groupby("barcode", sort=True):
        chains = {}
        for chain in ["TRA", "TRB"]:
            u = (
                t[t.chain == chain]
                .dropna(subset=["cdr3_nt", "v_gene", "j_gene"])
                .copy()
            )
            chains[chain] = sorted(
                set(
                    "|".join(str(x) for x in r)
                    for r in u[["v_gene", "j_gene", "cdr3_nt"]].itertuples(
                        index=False, name=None
                    )
                )
            )
        na, nb = len(chains["TRA"]), len(chains["TRB"])
        pair = 1 <= na <= 2 and nb == 1
        key = ";".join(chains["TRA"]) + "::" + ";".join(chains["TRB"]) if pair else ""
        cell_tcr.append(
            dict(
                patient_id=p,
                original_barcode=barcode,
                n_TRA=na,
                n_TRB=nb,
                paired_ab=pair,
                paired_clone_key=key,
                clone_uid=(
                    (p + ":" + hashlib.sha256(key.encode()).hexdigest()[:20])
                    if pair
                    else ""
                ),
                publisher_clone_ids=";".join(
                    sorted(set(t.raw_clonotype_id.dropna().astype(str)))
                ),
            )
        )
    t = pd.DataFrame(cell_tcr)
    t = t.merge(
        md[["cell_id", "original_barcode", "conservative_lineage", "cluster"]],
        on="original_barcode",
        how="left",
        validate="one_to_one",
    )
    audit.update(
        productive_barcodes=len(t),
        paired_ab_barcodes=int(t.paired_ab.sum()),
        paired_ab_QC_immune=int((t.paired_ab & t.cell_id.notna()).sum()),
        ambiguous_multibeta=int((t.n_TRB > 1).sum()),
        no_beta=int((t.n_TRB == 0).sum()),
    )
    quality.append(audit)
    tcr_outputs.append(t)
pd.concat(score_outputs, ignore_index=True).to_csv(
    OUT / "all_immune_cell_program_scores.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)
pd.concat(tcr_outputs, ignore_index=True).to_csv(
    OUT / "TCR_productive_pairing_all_barcodes.tsv.gz",
    sep="\t",
    index=False,
    compression="gzip",
)
pd.DataFrame(quality).to_csv(OUT / "TCR_quality_by_patient.tsv", sep="\t", index=False)
(OUT / "scoring_summary.json").write_text(
    json.dumps(
        {
            "cells": sum(len(x) for x in score_outputs),
            "modules": len(modules),
            "score_definition": "mean over mapped gene-set members of max(1501-within-cell descending nonzero count rank,0)/1500; average ties; zero-count genes score zero",
            "TCR_primary": "productive high_confidence is_cell, 1-2 unique TRA and exactly1 uniqueTRB; V/J/CDR3nt set; donor-specific",
            "versions": {
                "python": sys.version,
                "numpy": np.__version__,
                "pandas": pd.__version__,
            },
        },
        indent=2,
    )
)
print("COMPLETE", flush=True)
