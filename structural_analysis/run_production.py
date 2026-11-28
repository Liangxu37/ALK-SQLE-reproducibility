"""Run one of the six SQLE explicit-solvent production simulations from the prepared system."""

import argparse
import gzip
import io
import json
from pathlib import Path

import numpy as np
import openmm as mm
from openmm import app, unit

HERE = Path(__file__).resolve().parent


def decompress(source, destination):
    import shutil

    destination.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(source, "rb") as inp, destination.open("wb") as out:
        shutil.copyfileobj(inp, out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compound", choices=("DC5467", "DC2597_S01"), required=True)
    p.add_argument("--seed", choices=(17117, 27117, 37117), type=int, required=True)
    p.add_argument("--inputs", type=Path, default=HERE / "inputs/simulation")
    p.add_argument("--out", type=Path, required=True)
    p.add_argument(
        "--prepare-only",
        action="store_true",
        help="Read and validate the system without launching dynamics.",
    )
    args = p.parse_args()
    key = args.compound
    src = args.inputs / "prepared" / key
    working = args.out / "prepared" / key
    for file in (
        "solvated.pdb",
        "positions_nm.npy",
        "system_hmr4.xml",
        "system_metadata.json",
    ):
        decompress(src / (file + ".gz"), working / file)
    import shutil

    for filename in ["6C6P.pdb", key + "_ligand.sdf"]:
        destination = args.out / "sources" / filename
        destination.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(args.inputs / "sources" / filename, destination)
    topo = app.PDBFile(str(working / "solvated.pdb")).topology
    system = mm.XmlSerializer.deserialize((working / "system_hmr4.xml").read_text())
    coordinates = np.load(working / "positions_nm.npy")
    meta = json.loads((working / "system_metadata.json").read_text())
    assert (
        len(coordinates)
        == topo.getNumAtoms()
        == system.getNumParticles()
        == meta["n_atoms"]
    )
    barostat = next(
        f for f in system.getForces() if isinstance(f, mm.MonteCarloBarostat)
    )
    if args.prepare_only:
        print(
            key,
            meta["n_atoms"],
            "particles,",
            system.getNumConstraints(),
            "constraints",
        )
        return
    out = args.out / "runs_hmr4" / key / f"replicate_{args.seed}"
    out.mkdir(parents=True, exist_ok=True)
    if (out / "production.dcd").exists():
        raise FileExistsError(out / "production.dcd")
    barostat.setRandomNumberSeed(args.seed + 100)
    barostat.setFrequency(0)
    restraint = mm.CustomExternalForce(
        "0.5*k_restraint*periodicdistance(x,y,z,x0,y0,z0)^2"
    )
    restraint.addGlobalParameter("k_restraint", 1000)
    for k in ["x0", "y0", "z0"]:
        restraint.addPerParticleParameter(k)
    for atom in topo.atoms():
        if atom.index < meta["n_solute_atoms"] and atom.element != app.element.hydrogen:
            restraint.addParticle(atom.index, coordinates[atom.index])
    system.addForce(restraint)
    step_ps = 0.004
    integ = mm.LangevinMiddleIntegrator(
        300 * unit.kelvin, 1 / unit.picosecond, step_ps * unit.picoseconds
    )
    integ.setRandomNumberSeed(args.seed)
    platform = mm.Platform.getPlatformByName("CUDA")
    sim = app.Simulation(
        topo, system, integ, platform, {"Precision": "mixed", "DeviceIndex": "0"}
    )
    sim.context.setPositions(coordinates * unit.nanometer)
    sim.minimizeEnergy(
        tolerance=10 * unit.kilojoule_per_mole / unit.nanometer, maxIterations=2000
    )
    sim.context.setVelocitiesToTemperature(300 * unit.kelvin, args.seed)
    output_interval = int(10 / step_ps)
    sim.reporters.append(
        app.StateDataReporter(
            str(out / "state.csv"),
            output_interval,
            step=True,
            time=True,
            potentialEnergy=True,
            kineticEnergy=True,
            temperature=True,
            volume=True,
            density=True,
            separator=",",
        )
    )
    sim.step(int(100 / step_ps))
    barostat.setFrequency(25)
    sim.context.reinitialize(preserveState=True)
    sim.step(int(200 / step_ps))
    for force_constant in (100.0, 0.0):
        sim.context.setParameter("k_restraint", force_constant)
        sim.step(int(100 / step_ps))
    sim.reporters.append(
        app.DCDReporter(
            str(out / "production.dcd"), output_interval, enforcePeriodicBox=True
        )
    )
    sim.reporters.append(
        app.CheckpointReporter(str(out / "restart.chk"), int(100 / step_ps))
    )
    sim.step(int(10000 / step_ps))
    (out / "completed.json").write_text(
        json.dumps(
            {
                "status": "production_complete",
                "production_ns": 10,
                "equilibration_ns": 0.5,
                "seed": args.seed,
                "dt_fs": 4,
                "n_atoms": meta["n_atoms"],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
