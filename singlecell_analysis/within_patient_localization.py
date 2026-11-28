"""Cell-context contrasts matched by donor; all prespecified lipid sets retained."""

from pathlib import Path
import json, itertools
import numpy as np, pandas as pd

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "results/analysis_v8/immune"
INP = ROOT / "inputs/analysis_v8/immune"


def bh(v):
    a = np.asarray(v, float)
    o = np.argsort(a)
    q = np.empty(len(a))
    q[o] = np.minimum(
        1, np.minimum.accumulate((a[o] * len(a) / np.arange(1, len(a) + 1))[::-1])[::-1]
    )
    return q


def paired(x):
    x = np.asarray(x, float)
    s = np.array(list(itertools.product([-1, 1], repeat=len(x))))
    null = (s @ x) / len(x)
    d = x.mean()
    return (
        d,
        float(np.mean(np.abs(null) >= abs(d) - 1e-12)),
        int((x > 0).sum()),
        int((x < 0).sum()),
    )


p = pd.read_csv(OUT / "patient_compartment_program_scores.tsv", sep="\t")
m = pd.read_csv(OUT / "module_coverage.tsv", sep="\t")
lipids = m[m.family == "Reactome_lipid_metabolism"].module.tolist()
contract = {
    "date": "2026-11-05",
    "role": "candidate cellular context, independent of ALK/WT group differences",
    "contrasts": ["Macrophage-CD8", "Macrophage-Monocyte"],
    "modules": "all92 frozen Reactome lipid descendants",
    "unit": "paired donor",
    "test": "two-sided exact sign-flip of within-donor mean score differences,512 assignments for9donors",
    "multiplicity": "BH across184 lipid-module contrasts",
    "expanded_CD8_function": ">=5 cells per clone versus <5; include donors with >=20 pairedTCR cells in each category; fiveCD8 functions, exact paired sign-flip, BH5",
}
(INP / "within_patient_localization_contract.json").write_text(
    json.dumps(contract, indent=2)
)
rows = []
paired_values = []
for other in ["CD8", "Monocyte"]:
    a = p[p.compartment_v8 == "Macrophage"].set_index("patient_id")
    b = p[p.compartment_v8 == other].set_index("patient_id")
    ids = sorted(set(a.index) & set(b.index))
    for module in lipids:
        d = a.loc[ids, module].values - b.loc[ids, module].values
        effect, pval, np_, nn = paired(d)
        rows.append(
            dict(
                contrast="Macrophage-" + other,
                module=module,
                n_patients=len(ids),
                macrophage_mean=a.loc[ids, module].mean(),
                comparator_mean=b.loc[ids, module].mean(),
                paired_difference=effect,
                positive_donors=np_,
                negative_donors=nn,
                p_exact=pval,
            )
        )
        for donor, val in zip(ids, d):
            paired_values.append(
                dict(
                    patient_id=donor,
                    contrast="Macrophage-" + other,
                    module=module,
                    difference=val,
                )
            )
r = pd.DataFrame(rows).merge(m[["module", "name"]], on="module")
r["FDR_all184"] = bh(r.p_exact)
r.to_csv(OUT / "within_patient_lipid_localization_tests.tsv", sep="\t", index=False)
pd.DataFrame(paired_values).to_csv(
    OUT / "within_patient_lipid_localization_values.tsv", sep="\t", index=False
)
c = pd.read_csv(OUT / "immune_pseudobulk_CAMERA_all_modules.tsv", sep="\t").merge(
    m[["module", "family", "name"]], on="module"
)
c = c[(c.family == "Reactome_lipid_metabolism") | (c.compartment == "CD8")].copy()
c["test_family"] = np.where(
    c.family == "Reactome_lipid_metabolism", "lipid_programs", "CD8_function_programs"
)
c["FDR_within_family"] = c.groupby(["compartment", "test_family"]).PValue.transform(bh)
c.to_csv(OUT / "immune_pseudobulk_CAMERA_lipid_and_CD8.tsv", sep="\t", index=False)
x = pd.read_csv(OUT / "CD8_expanded_function_within_patient.tsv", sep="\t")
x["eligible_paired_state_comparison"] = (x.expanded_cells >= 20) & (
    x.nonexpanded_cells >= 20
)
x.to_csv(OUT / "CD8_expanded_function_eligibility.tsv", sep="\t", index=False)
fr = []
for module, g in x[x.eligible_paired_state_comparison].groupby("module"):
    d, pv, np_, nn = paired(g.difference)
    fr.append(
        dict(
            module=module,
            n_patients=len(g),
            mean_expanded_minus_nonexpanded=d,
            positive_donors=np_,
            negative_donors=nn,
            p_exact=pv,
            patients=";".join(g.patient_id),
        )
    )
f = pd.DataFrame(fr).merge(m[["module", "name"]], on="module")
f["FDR"] = bh(f.p_exact)
f.to_csv(OUT / "CD8_expanded_function_paired_tests.tsv", sep="\t", index=False)
print("Localization FDR<0.05:", int((r.FDR_all184 < 0.05).sum()))
print(r.sort_values("FDR_all184").head(10).to_string(index=False))
print(f.to_string(index=False))
