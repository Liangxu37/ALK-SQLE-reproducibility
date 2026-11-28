"""Verify numerical results against figure-specific reference tables from the submission."""

from pathlib import Path
import argparse, json
import numpy as np
import pandas as pd


def table(path):
    return pd.read_csv(path, sep="," if ".csv" in path.name else "\t", low_memory=False)


def main(root):
    project = root / "project"
    figures = root / "figures"
    hepatic = project / "results/analysis_v8/hepatic"
    target = project / "work/20261114_药物模型机制重分析"
    spatial = project / "results/analysis_v8/spatial"
    immune = project / "results/analysis_v8/immune"
    deep = project / "work/20261114_机制深化审查"
    rows = []

    def check(name, x, ref, keys, cols, tol=1e-7, whole=True):
        a = (table(x) if isinstance(x, Path) else x)[keys + cols].set_index(keys)
        b = table(figures / ref)[keys + cols].set_index(keys)
        if a.index.has_duplicates or b.index.has_duplicates:
            raise ValueError(name + " nonunique identifiers")
        if len(b.index.difference(a.index)) or (
            whole and len(a.index.difference(b.index))
        ):
            raise ValueError(name + " unmatched rows")
        a = a.loc[b.index]
        err = 0
        passed = True
        for k in cols:
            v = a[k].to_numpy(float)
            w = b[k].to_numpy(float)
            passed = passed and bool(
                np.allclose(v, w, equal_nan=True, rtol=tol, atol=tol)
            )
            err = (
                max(err, float(np.nanmax(np.abs(v - w))))
                if np.isfinite(v - w).any()
                else err
            )
        rows.append(
            dict(
                test=name,
                rows=len(b),
                values=len(b) * len(cols),
                columns=cols,
                absolute_and_relative_tolerance=tol,
                maximum_absolute_difference=err,
                passed=passed,
            )
        )

    fac = table(target / "integration/all_gene_evidence_ledger.tsv")
    check(
        "F2 ranked host and functional union",
        fac,
        "F2/data/eligible_genes.csv",
        ["gene_key"],
        [
            "biological_rank",
            "priority_tier",
            "n_primary_papers_significant",
            "recurrent_lipid_program_member",
            "independent_primary_recurrence",
        ],
        0,
    )
    cond = table(
        target / "host_programs/Reactome_all_gene_condition_tests_QC_strata.tsv"
    )
    cond = cond[cond.stratum.isin(["crizotinib_24h_QC", "alectinib_24h_QC"])]
    check(
        "F1d displayed drug and pathway conditions",
        cond,
        "F1/data/host_condition_programmes.csv",
        ["sig_id", "pathway"],
        ["mean_z", "PValue", "FDR_family"],
        whole=False,
    )
    mouse = table(hepatic / "mouse_human_harmonized_Reactome_CAMERA.tsv").rename(
        columns={"PValue": "mouse_P", "FDR": "mouse_FDR", "NGenes": "mouse_NGenes"}
    )
    mm = table(figures / "F1/data/host_all1257.csv").set_index("pathway")
    common = mm[mm.mouse_P.notna()].reset_index()
    offsets = common.merge(
        mouse, on="pathway", suffixes=("_ref", "_run"), validate="one_to_one"
    )
    assert len(offsets) == len(common)
    assert np.allclose(offsets.mouse_P_ref, offsets.mouse_P_run) and np.allclose(
        offsets.mouse_FDR_ref, offsets.mouse_FDR_run
    )
    rows.append(
        dict(
            test="F1e mouse CAMERA, mapped pathways",
            rows=len(common),
            values=len(common) * 2,
            maximum_absolute_difference=max(
                abs(offsets.mouse_P_ref - offsets.mouse_P_run).max(),
                abs(offsets.mouse_FDR_ref - offsets.mouse_FDR_run).max(),
            ),
            passed=True,
        )
    )
    check(
        "F4/S8/S9 dualSIMS",
        spatial / "dualsims/protein_ion_spatial_block_associations.csv",
        "S9/S5-S6_shared/complete_2512_protein_ion_test_family.csv",
        ["protein", "ion"],
        ["partial_spearman", "permutation_p", "FDR"],
    )
    check(
        "F5/S10 Visium",
        spatial / "visium/all_spatial_block_associations.csv",
        "S10/S4/complete_section_pathway_context_tests.csv",
        ["gsm", "reactome", "target"],
        ["partial_spearman", "permutation_p", "FDR_all_section_tests"],
    )
    check(
        "F5/S10 tissue sections",
        spatial / "visium/sample_manifest_QC.csv",
        "S10/S4/donor_section_manifest.csv",
        ["gsm"],
        ["input_spots", "retained_spots", "median_umi", "median_genes"],
    )
    check(
        "S4 complete GPR reaction effects",
        deep / "01_drug_metabolism/results/sterol_reaction_effects.tsv",
        "S4/tables/sterol_reaction_effects.tsv",
        ["model", "reaction"],
        ["effect", "exact_label_p", "exact_label_BH", "effect_ORsum"],
    )
    check(
        "S5 metabolite neighborhoods",
        deep / "01_drug_metabolism/results/reporter_metabolites_all_primary.tsv.gz",
        "S5/S16/reporter_metabolites_all_primary.tsv.gz",
        ["model", "metabolite"],
        [
            "n_measured_genes",
            "reporter_z",
            "competitive_p",
            "competitive_BH_all_metabolites",
        ],
    )
    check(
        "S13–18 patient-level full gene-set tests",
        immune / "patient_program_group_tests_all.tsv",
        "S16/S10-S12_shared/a_all92_patient_ALK_WT_tests.tsv",
        ["module", "compartment"],
        ["difference_ALK_minus_WT", "p_exact", "FDR"],
        whole=False,
    )
    check(
        "S16–18 pseudobulk CAMERA",
        immune / "immune_pseudobulk_CAMERA_lipid_and_CD8.tsv",
        "S16/S10-S12_shared/b_all_tested_CAMERA_results.tsv",
        ["module", "compartment"],
        ["PValue", "FDR_within_family"],
        whole=False,
    )
    check(
        "S16–18 within-patient permutations",
        immune / "within_patient_lipid_localization_tests.tsv",
        "S16/S10-S12_shared/c_all184_within_donor_localization.tsv",
        ["module", "contrast"],
        ["paired_difference", "p_exact", "FDR_all184"],
    )
    for file, keys, cols in [
        ("NMF_gene_loadings.tsv", ["gene"], ["MP1", "MP2", "MP3", "MP4"]),
        (
            "NMF_LODO_gene_and_score_stability.tsv",
            ["component", "left_out_donor"],
            ["gene_loading_cosine", "held_out_score_spearman"],
        ),
        (
            "NMF_nonlipid_function_all20.tsv",
            ["component", "function"],
            ["mean_fisher_rho", "p_exact", "FDR_all20"],
        ),
    ]:
        check(
            "S19 " + file,
            deep / "02_singlecell_states/results" / file,
            "S19/S17/" + file,
            keys,
            cols,
            tol=1e-5,
        )
    check(
        "S20/S21 depth-50 tests",
        immune / "CD8_repertoire_primary_depth50_tests.tsv",
        "S20/S13/all6_depth_standardized_patient_tests.tsv",
        ["metric"],
        ["difference_ALK_minus_WT", "p_exact", "FDR"],
    )
    check(
        "S20/S21 rarefaction",
        immune / "CD8_repertoire_primary_depth50.tsv",
        "S20/S13/d_all7_depth50_additional_metrics.tsv",
        ["patient_id", "metric"],
        ["mean", "sampling_q025", "sampling_q975"],
        whole=False,
    )
    check(
        "S22 intercellular recurrence",
        deep / "03_cell_communication/results/all_interaction_donor_recurrence.tsv",
        "S22/S18/all_interaction_donor_recurrence.tsv",
        ["source", "target", "ligand_complex", "receptor_complex"],
        [
            "eligible_donors",
            "joint_top10_donors",
            "median_specificity_percentile",
            "median_magnitude_percentile",
        ],
    )
    check(
        "S22 NicheNet",
        deep / "03_cell_communication/results/all_NicheNet_ligand_activities.tsv",
        "S22/S18/b_all_3678_prior_tests.tsv",
        ["receiver", "ligand"],
        ["pearson", "matched_null_p", "FDR_all_receiver_ligands"],
    )
    (root / "numerical_validation.json").write_text(
        json.dumps(rows, indent=2, ensure_ascii=False)
    )
    for item in rows:
        print(
            item["test"],
            item["rows"],
            item["maximum_absolute_difference"],
            item["passed"],
        )
    if not all(r["passed"] for r in rows):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    main(parser.parse_args().out.resolve())
