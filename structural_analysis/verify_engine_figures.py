"""Check independent GNINA and Amber outputs against the Figure 6–7 source tables."""

import argparse
import json
from pathlib import Path
import re

import numpy as np
import pandas as pd

from recalculate import DRUGS, SEEDS, near, read_amber_csv

SDF_TERMS = ("CNNaffinity", "CNNscore", "minimizedAffinity")
ENERGY_TERMS = (
    "BOND", "ANGLE", "DIHED", "UB", "IMP", "CMAP", "VDWAALS", "EEL",
    "1-4 VDW", "1-4 EEL", "EGB", "ESURF", "DELTA G gas", "DELTA G solv", "DELTA TOTAL",
)
RANK_TOLERANCE = 1.01e-5
ENERGY_TOLERANCE = 0.002


def sdf_properties(path):
    sdf = path.read_text()
    properties = {}
    for term in SDF_TERMS:
        values = re.findall(r">\s*<" + term + r">\s*\n\s*([-.+eE0-9]+)", sdf)
        if len(values) != 1:
            raise ValueError(f"Expected one {term} value in {path}")
        properties[term] = float(values[0])
    return properties


def verify_gnina(inputs, figures, fresh, results, out):
    reference = inputs / "screen/scored"
    samples = pd.read_csv(inputs / "screen/fixed_pose_manifest.csv").sample_id
    assert len(samples) == samples.nunique() == 316
    assert {path.stem for path in fresh.glob("*.sdf")} == set(samples)
    observed = pd.DataFrame([sdf_properties(fresh / (s + ".sdf")) for s in samples])
    archived = pd.DataFrame([sdf_properties(reference / (s + ".sdf")) for s in samples])
    score_errors = {
        term: near(observed[term], archived[term], term, 1.01e-5)
        for term in SDF_TERMS
    }

    parent = "parent_drugcentral_id"
    ranked = pd.read_csv(results / "candidate_ranking.csv").set_index(parent).sort_index()
    source = pd.read_csv(figures / "b_ranked_affinity.csv").set_index(parent).sort_index()
    assert len(ranked) == 45 and ranked.index.is_unique and ranked.index.equals(source.index)
    rank_pairs = [("cnn_affinity_pK_rank", "cnn_affinity_rank"),
                  ("vina_rank", "vina_rank"), ("vinardo_rank", "vinardo_rank")]
    rank_errors = {}
    for actual, expected in rank_pairs:
        rank_errors[expected] = near(ranked[actual], source[expected], expected, 0)
    affinity_errors = {
        "combined": near(ranked.cnn_affinity_pK, source.cnn_affinity_pK_hierarchical,
                         "Figure 6b combined CNNaffinity", RANK_TOLERANCE),
    }
    by_receptor = pd.read_csv(results / "per_receptor_affinity.csv")
    for receptor in ("6C6N", "6C6P"):
        actual = by_receptor[by_receptor.receptor.eq(receptor)].set_index(parent).sort_index()
        assert actual.index.is_unique and actual.index.equals(source.index)
        expected = source[receptor + "_cnn_affinity_pK_hierarchical"]
        affinity_errors[receptor] = near(actual.cnn_affinity_pK, expected, receptor, RANK_TOLERANCE)
        receptor_rank = receptor + "_affinity_rank"
        rank_errors[receptor_rank] = near(
            actual.cnn_affinity_pK.rank(ascending=False, method="min"),
            source[receptor_rank], receptor_rank, 0,
        )
        ranked[receptor + "_cnn_affinity_pK"] = actual.cnn_affinity_pK
        ranked[receptor_rank] = actual.cnn_affinity_pK.rank(ascending=False, method="min").astype(int)
    ranked.sort_values("cnn_affinity_pK_rank").to_csv(out / "figure_6b_candidate_ranking.tsv", sep="\t")

    match_keys = ["receptor", "state", "active", "comparator"]
    controls = (pd.read_csv(figures / "S14b_matched_controls.csv")
                .set_index(match_keys).sort_index())
    benchmark = (
        pd.read_csv(results / "benchmark_orderings.csv")
        .rename(columns={"comparison": "comparator"}).set_index(match_keys).sort_index()
    )
    assert len(benchmark) == 8 and benchmark.index.equals(controls.index)
    directions = benchmark.delta_CNNaffinity > 0
    assert directions.equals(controls.order_recovered)
    control_error = near(benchmark.delta_CNNaffinity, controls.delta_pK, "matched controls", 2e-5)
    return {
        "poses": len(samples),
        "max_abs_pose_property_errors": score_errors,
        "figure_6b_parent_compounds": len(ranked),
        "max_abs_figure_6b_pK_errors": affinity_errors,
        "max_abs_figure_6b_rank_errors": rank_errors,
        "active_first_control_orderings": int(directions.sum()),
        "total_control_orderings": len(benchmark),
        "max_abs_control_delta_pK_error": control_error,
        "belumosudil_combined_pK": float(ranked.loc[5467, "cnn_affinity_pK"]),
        "belumosudil_6C6N_pK": float(ranked.loc[5467, "6C6N_cnn_affinity_pK"]),
        "belumosudil_6C6P_pK": float(ranked.loc[5467, "6C6P_cnn_affinity_pK"]),
    }


def verify_amber(inputs, figures, fresh, out):
    frame_file = figures / "endpoint_energy_frames.csv"
    keys = ["compound_key", "seed", "production_frame"]
    archived = pd.read_csv(frame_file).set_index(keys, verify_integrity=True).sort_index()
    reps = pd.read_csv(figures / "replicate_metrics.csv").set_index(keys[:2], verify_integrity=True)
    frames, summaries = [], []
    for key, drug in DRUGS.items():
        for seed in SEEDS:
            replicate = f"replicate_{seed}"
            frame_indices = json.loads(
                (inputs / "amber" / key / replicate / "sampled_frames.json").read_text()
            )
            energy = read_amber_csv(fresh / key / replicate / "per_frame_energy.csv")
            expected_frames = np.arange(100)
            assert len(energy) == len(set(frame_indices)) == 100
            assert np.array_equal(energy["Frame #"], expected_frames + energy["Frame #"].iloc[0])
            assert energy["Frame #"].iloc[0] in {0, 1}
            energy = energy.assign(compound_key=key, seed=seed, production_frame=frame_indices)
            frames.append(energy.set_index(keys))
            new = energy["DELTA TOTAL"]
            ref = archived.loc[(key, seed), "DELTA TOTAL"]
            ref_mean = reps.loc[(key, seed), "MMGBSA_mean_kcal_mol"]
            near(ref.mean(), ref_mean, f"{drug} {seed} archived mean", 1e-7)
            assert reps.loc[(key, seed), "MMGBSA_frames"] == 100
            rec = {"compound_key": key, "drug": drug, "seed": seed, "frames": len(new)}
            for label, a, b in (
                ("mean", new.mean(), ref_mean),
                ("q1", new.quantile(0.25), ref.quantile(0.25)),
                ("q3", new.quantile(0.75), ref.quantile(0.75)),
            ):
                rec[label + "_fresh"] = a
                rec[label + "_figure"] = b
                rec[label + "_abs_error"] = near(a, b, f"{drug} {seed} {label}", ENERGY_TOLERANCE)
            summaries.append(rec)

    combined = pd.concat(frames, verify_integrity=True).sort_index()
    assert len(combined) == 600 and combined.index.equals(archived.index)
    energy_errors = {}
    for term in ENERGY_TERMS:
        # Amber omits terms such as Urey–Bradley if they are absent in the topology.
        reference = archived[term]
        observed = combined.get(term)
        if observed is None:
            assert reference.eq(0).all(), term
            observed = np.zeros(len(combined))
        energy_errors[term] = near(observed, reference, term, ENERGY_TOLERANCE)
    summary = pd.DataFrame(summaries)
    summary.to_csv(out / "figure_7e_replicate_energy.tsv", sep="\t", index=False)
    return {
        "frames": len(combined),
        "replicates": len(summary),
        "max_abs_frame_errors_kcal_mol": energy_errors,
        "max_abs_replicate_mean_error_kcal_mol": float(summary.mean_abs_error.max()),
        "max_abs_replicate_quartile_error_kcal_mol": float(
            summary[["q1_abs_error", "q3_abs_error"]].max().max()
        ),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for argument in ("inputs", "figure-6-data", "figure-7-data", "gnina-dir",
                     "amber-dir", "recalculated", "out"):
        parser.add_argument("--" + argument, type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    checks = {
        "GNINA": verify_gnina(args.inputs, args.figure_6_data, args.gnina_dir,
                              args.recalculated, args.out),
        "Amber": verify_amber(args.inputs, args.figure_7_data, args.amber_dir, args.out),
    }
    (args.out / "engine_figure_checks.json").write_text(json.dumps(checks, indent=2) + "\n")


if __name__ == "__main__":
    main()
