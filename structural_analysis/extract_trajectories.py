"""Extract imaged solute coordinates from six explicit-solvent SQLE production trajectories."""

import argparse
import hashlib
import json
import os
from pathlib import Path

import mdtraj as md
import numpy as np
from rdkit import Chem
from rdkit.Chem import Lipinski
from scipy.spatial.distance import cdist

KEYS = ("DC5467", "DC2597_S01")
SEEDS = (17117, 27117, 37117)


def crystal_pocket(pdb):
    protein = {}
    ligand = {}
    for line in pdb.read_text().splitlines():
        if line[:6].strip() not in ("ATOM", "HETATM") or line[21] != "A":
            continue
        if line[16] not in (" ", "A") or line[76:78].strip() in ("H", "D"):
            continue
        if line.startswith("ATOM"):
            store = protein
        elif line[17:20].strip() == "EMV":
            store = ligand
        else:
            continue
        key = (int(line[22:26]), line[12:16].strip())
        occ = float(line[54:60])
        if key not in store or occ > store[key][0]:
            store[key] = (
                occ,
                [float(line[start : start + 8]) for start in (30, 38, 46)],
            )
    nearest = cdist(
        [x[1] for x in protein.values()], [x[1] for x in ligand.values()]
    ).min(axis=1)
    return sorted(
        {key[0] for key, distance in zip(protein, nearest) if distance <= 4.0}
    )


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def indices(top, meta, mol, pocket):
    atoms = list(top.atoms)
    y = next(
        a
        for a in atoms
        if (a.residue.resSeq, a.residue.name, a.name) == (195, "TYR", "OH")
    )
    bonds = {a.index: [] for a in atoms}
    for left, right in top.bonds:
        bonds[left.index].append(right.index)
        bonds[right.index].append(left.index)

    def attached_h(index):
        return [n for n in bonds[index] if atoms[n].element.symbol == "H"]

    offset = min(meta["ligand_indices"])
    assert list(range(offset, offset + mol.GetNumAtoms())) == meta["ligand_indices"]
    triplets = [
        [y.index, h, offset + a[0]]
        for h in attached_h(y.index)
        for a in Lipinski._HAcceptors(mol)
    ]
    triplets.extend(
        [offset + d[0], h, y.index]
        for d in Lipinski._HDonors(mol)
        for h in attached_h(offset + d[0])
    )
    sets = {
        "ca": top.select("protein and name CA").tolist(),
        "ligand_heavy": [
            i for i in meta["ligand_indices"] if atoms[i].element.symbol != "H"
        ],
        "ligand_polar": [
            i for i in meta["ligand_indices"] if atoms[i].element.symbol in ("N", "O")
        ],
        "fad_heavy": [i for i in meta["FAD_indices"] if atoms[i].element.symbol != "H"],
        "pocket_heavy": [
            a.index
            for a in atoms
            if a.residue.is_protein
            and a.residue.resSeq in pocket
            and a.element.symbol != "H"
        ],
        "tyr_oh": [y.index],
    }
    selected = sorted(
        set(i for v in sets.values() for i in v) | set(i for t in triplets for i in t)
    )
    index = {orig: i for i, orig in enumerate(selected)}
    result = {k: [index[i] for i in v] for k, v in sets.items()}
    result["pocket_residues"] = [atoms[i].residue.resSeq for i in sets["pocket_heavy"]]
    result["hbond_triplets"] = [[index[i] for i in t] for t in triplets]
    result["hbond_labels"] = [[str(atoms[i]) for i in t] for t in triplets]
    result["original_zero_based_atom_indices"] = selected
    return selected, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("md_root", type=Path)
    parser.add_argument(
        "--out",
        type=Path,
        default=Path(__file__).resolve().parent / "inputs/trajectories",
    )
    parser.add_argument(
        "--amber-samples",
        type=Path,
        help="Compare all solute atoms at 100 sampled frames to each archived Amber NetCDF.",
    )
    args = parser.parse_args()
    out = args.out.resolve()
    amber_root = args.amber_samples.resolve() if args.amber_samples else None
    out.mkdir(parents=True, exist_ok=True)
    os.chdir(args.md_root.resolve())
    pocket = crystal_pocket(Path("sources/6C6P.pdb"))
    for key in KEYS:
        src = Path("prepared") / key
        ref = md.load(str(src / "solvated.pdb"))
        meta = json.loads((src / "system_metadata.json").read_text())
        n_solute = meta["n_solute_atoms"]
        solute = ref.atom_slice(np.arange(n_solute))
        mol = Chem.AddHs(
            Chem.SDMolSupplier(f"sources/{key}_ligand.sdf", removeHs=False)[0],
            addCoords=True,
        )
        sel, mapping = indices(solute.top, meta, mol, pocket)
        np.save(out / f"{key}_reference_nm.npy", solute.xyz[0, sel])
        (out / f"{key}_atoms.json").write_text(json.dumps(mapping, indent=1))
        anchor = [max(solute.top.find_molecules(), key=len)]
        for seed in SEEDS:
            run = Path("runs_hmr4") / key / f"replicate_{seed}"
            dcd = run / "production.dcd"
            record = json.loads((run / "completed.json").read_text())
            assert (
                record["status"] == "production_complete"
                and record["production_ns"] == 10
                and record["seed"] == seed
            )
            chunks = []
            offset = 0
            amber_differences = []
            if amber_root:
                from scipy.io import netcdf_file

                with netcdf_file(
                    amber_root / key / f"replicate_{seed}/sampled.nc", mmap=False
                ) as nc:
                    sampled_nm = nc.variables["coordinates"].data.copy() * 0.1
                sampled_frames = np.unique(np.linspace(500, 999, 100, dtype=int))
            for tr in md.iterload(
                str(dcd), top=ref.top, atom_indices=np.arange(n_solute), chunk=100
            ):
                tr.image_molecules(inplace=True, anchor_molecules=anchor)
                if amber_root:
                    take = (sampled_frames >= offset) & (
                        sampled_frames < offset + tr.n_frames
                    )
                    if take.any():
                        diff = np.abs(
                            tr.xyz[sampled_frames[take] - offset] - sampled_nm[take]
                        )
                        amber_differences.append(float(diff.max()))
                offset += tr.n_frames
                chunks.append(tr.xyz[:, sel, :].copy())
            xyz = np.concatenate(chunks)
            assert xyz.shape == (1000, len(sel), 3)
            np.savez_compressed(out / f"{key}_{seed}.npz", xyz_nm=xyz)
            info = {
                "file": dcd.as_posix(),
                "size_bytes": dcd.stat().st_size,
                "sha256": sha256(dcd),
                "selected_atoms": len(sel),
                "frames": len(xyz),
                "frame_interval_ps": 10,
            }
            if amber_root:
                info["max_absolute_Amber_sampled_coordinate_error_nm"] = max(
                    amber_differences
                )
                assert info["max_absolute_Amber_sampled_coordinate_error_nm"] <= 0.00001
            (out / f"{key}_{seed}_source.json").write_text(json.dumps(info, indent=2))
            print(key, seed, xyz.shape, flush=True)


if __name__ == "__main__":
    main()
