"""Recalculate primary nomination, fixed-pose ranking, trajectory geometry and MM/GBSA."""

import argparse
import gzip
import io
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem.Scaffolds import MurckoScaffold

HERE = Path(__file__).resolve().parent
DRUGS = {"DC5467": "belumosudil", "DC2597_S01": "terbinafine"}
SEEDS = (17117, 27117, 37117)


def near(observed, expected, label, atol):
    obs = np.asarray(observed, dtype=float)
    exp = np.asarray(expected, dtype=float)
    np.testing.assert_allclose(obs, exp, atol=atol, rtol=0, err_msg=label)
    return float(np.max(np.abs(obs - exp)))


def primary(inputs, out, primary_states=None):
    src = pd.read_csv(primary_states or inputs / "screen/primary_states.csv")
    qualified = (
        src[src.status.eq("qualified")]
        .sort_values(["vina_fixed_pose_score", "conformer_id"])
        .drop_duplicates("state_id")
    )
    qualified = qualified.assign(
        efficiency=-qualified.vina_fixed_pose_score / qualified.heavy_atoms
    )
    group = (
        qualified.groupby("parent_drugcentral_id")
        .agg(
            best_qualified_score=("vina_fixed_pose_score", "min"),
            median_score=("vina_fixed_pose_score", "median"),
            best_ligand_efficiency=("efficiency", "max"),
        )
        .reset_index()
    )
    registry = pd.read_csv(inputs / "screen/parent_structures.csv").rename(
        columns={"drugcentral_id": "parent_drugcentral_id"}
    )
    group = group.merge(registry, on="parent_drugcentral_id", validate="one_to_one")
    group["scaffold"] = [
        MurckoScaffold.MurckoScaffoldSmiles(
            mol=Chem.MolFromSmiles(s), includeChirality=True
        )
        or "[ACYCLIC]"
        for s in group.parent_isomeric_smiles
    ]
    selected = set()
    for col, n, asc in [
        ("median_score", 20, True),
        ("best_qualified_score", 15, True),
        ("best_ligand_efficiency", 10, False),
    ]:
        chosen = group.sort_values(
            [col, "parent_drugcentral_id"], ascending=[asc, True]
        ).head(n)
        selected.update(chosen.parent_drugcentral_id)
    known = set(group.loc[group.parent_drugcentral_id.isin(selected), "scaffold"])
    added = 0
    for row in (
        group.sort_values(["median_score", "parent_drugcentral_id"])
        .head(math.ceil(0.2 * len(group)))
        .itertuples()
    ):
        if row.scaffold not in known:
            known.add(row.scaffold)
            selected.add(row.parent_drugcentral_id)
            added += 1
            if added == 10:
                break
    selected.add(2597)
    structural_count = len(selected)
    selected.update([1212, 2186, 2740])
    group["selected_secondary"] = group.parent_drugcentral_id.isin(selected)
    arch = pd.read_csv(inputs / "reference_results/primary_parent_ranked.csv").dropna(
        subset=["best_qualified_score"]
    )
    check = group.merge(
        arch, on="parent_drugcentral_id", suffixes=("", "_arch"), validate="one_to_one"
    )
    assert len(group) == len(check) == len(arch) == 943 and len(src) == 2389
    assert np.array_equal(check.selected_secondary, check.selected_secondary_arch)
    near(
        check.best_qualified_score,
        check.best_qualified_score_arch,
        "943 primary scores",
        1e-9,
    )
    near(
        check.best_ligand_efficiency,
        check.best_ligand_efficiency_arch,
        "943 ligand efficiencies",
        1e-9,
    )
    group.sort_values(["median_score", "parent_drugcentral_id"]).to_csv(
        out / "primary_parent_scores.csv", index=False
    )
    return {
        "primary_parents": len(group),
        "states": len(src),
        "structural_nominations_including_reference": structural_count,
        "literature_additions": len(selected) - structural_count,
        "rescored_parents": len(selected),
    }, selected


def affinities(inputs, out, scored_dir):
    manifest = pd.read_csv(inputs / "screen/fixed_pose_manifest.csv")
    props = {
        "cnn_affinity_pK": "CNNaffinity",
        "cnn_score": "CNNscore",
        "empirical_kcal_mol": "minimizedAffinity",
    }
    for field, prop in props.items():
        values = []
        for sample in manifest.sample_id:
            sdf = (scored_dir / (sample + ".sdf")).read_text()
            value = re.search(r">\s*<" + prop + r">\s*\n\s*([-.+eE0-9]+)", sdf).group(1)
            # Archived GNINA 1.3.3 stdout reports five digits after the decimal point.
            values.append(round(float(value), 5))
        manifest[field] = values
    cand = manifest[manifest.kind.eq("candidate")]
    metrics = ["cnn_affinity_pK", "cnn_score", "vina", "vinardo"]
    per_state = cand.groupby(["parent_drugcentral_id", "name", "receptor", "state_id"])[
        metrics
    ].median()
    per_rec = per_state.groupby(["parent_drugcentral_id", "name", "receptor"])[
        metrics
    ].mean()
    rank = (
        per_rec.groupby(["parent_drugcentral_id", "name"])[metrics].mean().reset_index()
    )
    for metric, ascending in [
        ("cnn_affinity_pK", False),
        ("cnn_score", False),
        ("vina", True),
        ("vinardo", True),
    ]:
        rank[metric + "_rank"] = (
            rank[metric].rank(method="min", ascending=ascending).astype(int)
        )
    rank.sort_values(["cnn_affinity_pK_rank", "parent_drugcentral_id"], inplace=True)
    original = (
        pd.read_csv(inputs / "reference_results/ranking.csv")
        .set_index("parent_drugcentral_id")
        .loc[rank.parent_drugcentral_id]
    )
    error = near(
        rank.cnn_affinity_pK,
        original.cnn_affinity_pK_hierarchical,
        "CNN affinities",
        1.01e-5,
    )
    for left, right in [
        ("cnn_affinity_pK_rank", "cnn_affinity_rank"),
        ("vina_rank", "vina_rank"),
        ("vinardo_rank", "vinardo_rank"),
    ]:
        near(rank[left], original[right], left, 0)
    for label in ("6C6N", "6C6P"):
        per_target = (
            per_rec.xs(label, level="receptor")
            .reset_index()
            .set_index("parent_drugcentral_id")
            .loc[rank.parent_drugcentral_id]
        )
        near(
            per_target.cnn_affinity_pK,
            original[label + "_cnn_affinity_pK_hierarchical"],
            label + " affinities",
            1.01e-5,
        )
        near(
            per_target.cnn_affinity_pK.rank(ascending=False, method="min"),
            original[label + "_affinity_rank"],
            label + " ranks",
            0,
        )
    manifest.to_csv(out / "all_fixed_pose_scores.csv", index=False)
    per_rec.to_csv(out / "per_receptor_affinity.csv")
    rank.to_csv(out / "candidate_ranking.csv", index=False)
    subset = manifest[manifest.kind.eq("benchmark")]
    orders = []
    for receptor, active, inactive in (
        ("6C6P", "EMV", "NB598_ia"),
        ("6C6N", "EKV", "Cmpd4_ia"),
    ):
        for state in ("neutral", "protonated"):
            collection = (
                subset[subset.receptor.eq(receptor) & subset.state_id.eq(state)]
                .groupby("name")
                .cnn_affinity_pK.median()
            )
            for comparison in (inactive, "terbinafine"):
                orders.append(
                    (
                        receptor,
                        state,
                        active,
                        comparison,
                        collection[active] - collection[comparison],
                    )
                )
    bench = pd.DataFrame(
        orders,
        columns=["receptor", "state", "active", "comparison", "delta_CNNaffinity"],
    )
    bench.to_csv(out / "benchmark_orderings.csv", index=False)
    assert len(manifest) == 316 and len(cand) == 288 and len(rank) == 45
    return rank, {
        "fixed_pose_jobs": len(manifest),
        "candidate_poses": len(cand),
        "benchmark_and_native_poses": len(manifest) - len(cand),
        "rankings_checked": len(rank),
        "max_abs_CNNaffinity_error": error,
        "supported_benchmark_orderings": int((bench.delta_CNNaffinity > 0).sum()),
    }


def geometry(inputs, key, seed):
    folder = inputs / "trajectories"
    atom = json.loads((folder / f"{key}_atoms.json").read_text())
    coords = np.load(folder / f"{key}_{seed}.npz")["xyz_nm"].astype(float)
    reference = np.load(folder / f"{key}_reference_nm.npy").astype(float)
    ca = atom["ca"]
    mobile_center = coords[:, ca].mean(axis=1, keepdims=True)
    reference_center = reference[ca].mean(axis=0)
    mob = coords[:, ca] - mobile_center
    fit = reference[ca] - reference_center
    u, _, vt = np.linalg.svd(mob.transpose(0, 2, 1) @ fit)
    det = np.linalg.det(u @ vt)
    u[:, :, -1] *= np.sign(det)[:, None]
    xyz = (coords - mobile_center) @ (u @ vt) + reference_center

    def rmsd(indices):
        return 10 * np.sqrt(
            np.sum((xyz[:, indices] - reference[indices]) ** 2, axis=2).mean(axis=1)
        )

    lig = atom["ligand_heavy"]
    nearest = 10 * np.linalg.norm(
        xyz[:, atom["ligand_polar"]] - xyz[:, atom["tyr_oh"]], axis=2
    ).min(axis=1)
    d, h, a = np.array(atom["hbond_triplets"]).T
    v1, v2 = xyz[:, d] - xyz[:, h], xyz[:, a] - xyz[:, h]
    ha = 10 * np.linalg.norm(v2, axis=2)
    da = 10 * np.linalg.norm(xyz[:, d] - xyz[:, a], axis=2)
    cosine = np.sum(v1 * v2, axis=2) / (
        np.linalg.norm(v1, axis=2) * np.linalg.norm(v2, axis=2)
    )
    occupied = (ha <= 2.5) & (da <= 3.5) & (cosine <= np.cos(np.deg2rad(135)))
    residue = np.array(atom["pocket_residues"])
    residues = np.unique(residue)
    contact = np.zeros((len(xyz), len(residues)), dtype=bool)
    for i in range(len(xyz)):
        nearest_lig = cdist(xyz[i, atom["pocket_heavy"]], xyz[i, lig]).min(axis=1)
        contact[i] = np.isin(residues, residue[nearest_lig <= 0.4])
    frame = pd.DataFrame(
        dict(
            drug=DRUGS[key],
            seed=seed,
            frame=np.arange(len(xyz)),
            production_time_ns=(np.arange(len(xyz)) + 1) * 0.01,
            ligand_heavy_RMSD_A=rmsd(lig),
            protein_CA_RMSD_A=rmsd(ca),
            FAD_heavy_RMSD_A=rmsd(atom["fad_heavy"]),
            ligand_centroid_shift_A=10
            * np.linalg.norm(
                xyz[:, lig].mean(axis=1) - reference[lig].mean(axis=0), axis=1
            ),
            Y195_ligand_N_O_nearest_A=nearest,
            Y195_ligand_Hbond=occupied.any(axis=1),
            pocket_contact_count=contact.sum(axis=1),
        )
    )
    by_res = pd.DataFrame(
        dict(
            drug=DRUGS[key],
            seed=seed,
            residue_id=residues,
            contact_fraction_4A=contact.mean(axis=0),
        )
    )
    return frame, by_res


def amber_components(inputs, key, seed):
    folder = inputs / "amber" / key / f"replicate_{seed}"
    tables = {}
    terms = ["BOND", "ANGLE", "DIHED", "VDWAALS", "EEL", "1-4 VDW", "1-4 EEL", "EGB"]
    for component in ("complex", "receptor", "ligand"):
        with gzip.open(folder / f"{component}_gb.mdout.0.gz", "rt") as f:
            blocks = re.split(r"Processing frame\s+\d+", f.read())[1:]
        vals = {term: [] for term in terms}
        for block in blocks:
            for term in vals:
                pattern = re.search(r"(?<![\w-])" + term + r"\s*=\s*([-+.\d]+)", block)
                vals[term].append(float(pattern.group(1)))
        with gzip.open(folder / f"{component}_gb_surf.dat.0.gz", "rt") as surf:
            vals["ESURF"] = np.loadtxt(surf, comments="#")[:, 1] * 0.0072
        tables[component] = pd.DataFrame(vals)
    result = tables["complex"] - tables["receptor"] - tables["ligand"]
    result["DELTA TOTAL"] = result.sum(axis=1)
    result["production_frame"] = json.loads(
        (folder / "sampled_frames.json").read_text()
    )
    result["drug"], result["seed"] = DRUGS[key], seed
    assert len(result) == 100
    return result


def read_amber_csv(path):
    text = path.read_text().split("DELTA Energy Terms\n", 1)[1].split("\n\n", 1)[0]
    return pd.read_csv(io.StringIO(text))


def trajectories(inputs, out, amber_dir):
    all_frames, pockets, energies, reps = [], [], [], []
    amber_error = []
    for key in DRUGS:
        for seed in SEEDS:
            frames, pocket = geometry(inputs, key, seed)
            energy = amber_components(inputs, key, seed)
            if amber_dir:
                rebuilt = read_amber_csv(
                    amber_dir / key / f"replicate_{seed}/per_frame_energy.csv"
                )
                amber_error.append(
                    near(
                        rebuilt["DELTA TOTAL"],
                        energy["DELTA TOTAL"],
                        "independently rerun Amber per-frame energy",
                        0.002,
                    )
                )
            reps.append(
                dict(
                    drug=DRUGS[key],
                    seed=seed,
                    n_frames=len(frames),
                    median_ligand_RMSD_A=frames.ligand_heavy_RMSD_A.median(),
                    median_protein_CA_RMSD_A=frames.protein_CA_RMSD_A.median(),
                    median_ligand_centroid_shift_A=frames.ligand_centroid_shift_A.median(),
                    mean_crystal_pocket_contact_count_4A=frames.pocket_contact_count.mean(),
                    median_Y195_nearest_polar_A=frames.Y195_ligand_N_O_nearest_A.median(),
                    Y195_polar_3p5A_occupancy=frames.Y195_ligand_N_O_nearest_A.le(
                        3.5
                    ).mean(),
                    Y195_hbond_occupancy=frames.Y195_ligand_Hbond.mean(),
                    MMGBSA_mean_kcal_mol=energy["DELTA TOTAL"].mean(),
                    MMGBSA_frames=len(energy),
                )
            )
            all_frames.append(frames)
            pockets.append(pocket)
            energies.append(energy)
    results = {}

    def compare(table, archived, keys, columns, tolerance):
        reference = (
            pd.read_csv(inputs / "reference_results" / archived)
            .set_index(keys)
            .sort_index()
        )
        recalculated = table.set_index(keys).sort_index()
        assert (
            recalculated.index.is_unique
            and reference.index.is_unique
            and recalculated.index.equals(reference.index)
        )
        for col in columns:
            results[col] = near(recalculated[col], reference[col], col, tolerance)

    frames, pocket, energy, rep = (
        pd.concat(all_frames),
        pd.concat(pockets),
        pd.concat(energies),
        pd.DataFrame(reps),
    )
    compare(
        frames,
        "production_frames.csv",
        ["drug", "seed", "frame"],
        [
            "ligand_heavy_RMSD_A",
            "protein_CA_RMSD_A",
            "FAD_heavy_RMSD_A",
            "ligand_centroid_shift_A",
            "Y195_ligand_N_O_nearest_A",
        ],
        0.0005,
    )
    compare(
        frames,
        "production_frames.csv",
        ["drug", "seed", "frame"],
        ["Y195_ligand_Hbond"],
        0,
    )
    compare(
        pocket,
        "pocket_contacts.csv",
        ["drug", "seed", "residue_id"],
        ["contact_fraction_4A"],
        0.0011,
    )
    compare(
        energy,
        "endpoint_energy_frames.csv",
        ["drug", "seed", "production_frame"],
        ["VDWAALS", "EEL", "EGB", "ESURF", "DELTA TOTAL"],
        0.002,
    )
    compare(
        rep,
        "replicate_metrics.csv",
        ["drug", "seed"],
        [c for c in rep if c not in ("drug", "seed")],
        0.0011,
    )
    for table, name in [
        (frames, "production_frames"),
        (pocket, "pocket_contacts"),
        (energy, "endpoint_energy_frames"),
        (rep, "replicate_metrics"),
    ]:
        table.to_csv(out / f"{name}.csv", index=False)
    if amber_error:
        results["fresh_engine_max_abs_frame_energy_error_kcal_mol"] = max(amber_error)
    return results


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs", type=Path, default=HERE / "inputs")
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument(
        "--gnina-dir",
        type=Path,
        help="Optional directory of independently rescored SDFs.",
    )
    ap.add_argument(
        "--amber-dir",
        type=Path,
        help="Optional directory of independently rerun Amber energies.",
    )
    ap.add_argument(
        "--primary-states",
        type=Path,
        help="Optional independently recomputed Vina scores for all qualified primary poses.",
    )
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stats, selected = primary(args.inputs, args.out, args.primary_states)
    ranks, count = affinities(
        args.inputs, args.out, args.gnina_dir or args.inputs / "screen/scored"
    )
    assert selected == set(ranks.parent_drugcentral_id)
    errors = trajectories(args.inputs, args.out, args.amber_dir)
    summary = {
        **stats,
        **count,
        "total_trajectory_frames": 6000,
        "endpoint_frames": 600,
        "geometry_and_energy_max_absolute_errors": errors,
        "independent_engine_results_compared": {
            "primary_Vina": bool(args.primary_states),
            "GNINA": bool(args.gnina_dir),
            "Amber": bool(args.amber_dir),
        },
    }
    (args.out / "verification.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
