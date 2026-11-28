"""Repeat fixed-pose GNINA scoring or single-trajectory Amber endpoint calculations."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def run_amber(task):
    executable, inputs, out, key, seed = task
    base = inputs / "amber" / key
    source = base / f"replicate_{seed}"
    target = out / key / f"replicate_{seed}"
    target.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    install = executable.parent.parent
    env["AMBERHOME"] = str(install)
    env["PATH"] = str(executable.parent) + os.pathsep + env["PATH"]
    env["OMP_NUM_THREADS"] = "1"
    with tempfile.TemporaryDirectory(dir=target) as path:
        work = Path(path)
        for label in ("complex", "receptor", "ligand"):
            with (
                gzip.open(base / f"{label}.prmtop.gz", "rb") as inp,
                (work / f"{label}.prmtop").open("wb") as dest,
            ):
                shutil.copyfileobj(inp, dest)
        shutil.copyfile(source / "sampled.nc", work / "sampled.nc")
        shutil.copyfile(source / "mmpbsa.in", work / "mmpbsa.in")
        command = [
            str(executable),
            "-O",
            "-i",
            "mmpbsa.in",
            "-cp",
            "complex.prmtop",
            "-rp",
            "receptor.prmtop",
            "-lp",
            "ligand.prmtop",
            "-y",
            "sampled.nc",
            "-eo",
            "per_frame_energy.csv",
            "-o",
            "results.dat",
        ]
        with (target / "run.log").open("w") as log:
            subprocess.run(
                command,
                cwd=work,
                env=env,
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
        for name in ("per_frame_energy.csv", "results.dat"):
            shutil.copyfile(work / name, target / name)
    print("Amber", key, seed, flush=True)
    return 1


def verified_pose(screen, row):
    sample = row["sample_id"]
    pose = screen / "poses" / (sample + ".sdf")
    if hashlib.sha256(pose.read_bytes()).hexdigest() != row["ligand_input_sha256"]:
        raise ValueError(f"Pose hash mismatch: {sample}")
    return pose


def score_gnina(executable, receptor, ligand, scored, log_path):
    command = [
        str(executable),
        "-r",
        str(receptor),
        "-l",
        str(ligand),
        "--score_only",
        "--no_gpu",
        "--addH",
        "false",
        "--cpu",
        "2",
        "--seed",
        "20261117",
        "-o",
        str(scored),
    ]
    with log_path.open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)


def run_gnina(task):
    executable, inputs, out, row = task
    screen = inputs / "screen"
    sample = row["sample_id"]
    receptor = screen / "receptors" / (row["receptor"] + ".pdbqt")
    score_gnina(executable, receptor, verified_pose(screen, row),
                out / (sample + ".sdf"), out / (sample + ".log"))
    return 1


def run_gnina_batch(task):
    executable, inputs, out, receptor_name, batch, rows = task
    screen = inputs / "screen"
    receptor = screen / "receptors" / (receptor_name + ".pdbqt")
    log = out / f"{receptor_name}_{batch:03d}.log"
    with tempfile.TemporaryDirectory(dir=out) as temp:
        ligand = Path(temp) / "batch.sdf"
        scored = Path(temp) / "scored.sdf"
        with ligand.open("wb") as handle:
            for row in rows:
                pose = verified_pose(screen, row).read_bytes()
                body, separator, remainder = pose.partition(b"$$$$")
                if not separator or remainder.strip():
                    raise ValueError(f"Expected one pose in {row['sample_id']}")
                sample = row["sample_id"].encode("ascii")
                handle.write(body + b"> <ALK_SQLE_sample_id>\n" + sample + b"\n\n$$$$\n")
        score_gnina(executable, receptor, ligand, scored, log)
        records = re.split(rb"^\$\$\$\$\r?\n", scored.read_bytes(), flags=re.MULTILINE)
        if records[-1].strip() or len(records) != len(rows) + 1:
            raise ValueError(f"Incomplete GNINA output in {log.name}")
        verified = {}
        for sdf in records[:-1]:
            match = re.search(rb"^>\s*<ALK_SQLE_sample_id>\s*\r?\n([^\r\n]+)", sdf,
                              flags=re.MULTILINE)
            if not match:
                raise ValueError(f"Missing pose identifier in {log.name}")
            sample = match.group(1).decode("ascii")
            if sample in verified:
                raise ValueError(f"Duplicate scored pose {sample}")
            verified[sample] = sdf
        if set(verified) != {row["sample_id"] for row in rows}:
            raise ValueError(f"Wrong pose identifiers in {log.name}")
        for sample, sdf in verified.items():
            (out / (sample + ".sdf")).write_bytes(sdf + b"$$$$\n")
    return len(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("engine", choices=["amber", "gnina"])
    parser.add_argument("--executable", type=Path, required=True)
    parser.add_argument("--inputs", type=Path, default=HERE / "inputs")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--sample", help="GNINA sample_id for a single-pose run")
    parser.add_argument("--batch-size", type=int, default=1,
                        help="Maximum GNINA poses per process, grouped by receptor")
    args = parser.parse_args()
    if args.jobs < 1 or args.batch_size < 1:
        parser.error("--jobs and --batch-size must be positive")
    exe = args.executable.resolve()
    inp = args.inputs.resolve()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if args.engine == "amber":
        tasks = [
            (exe, inp, out, key, seed)
            for key in ("DC5467", "DC2597_S01")
            for seed in (17117, 27117, 37117)
        ]
        fn = run_amber
    else:
        with (inp / "screen/fixed_pose_manifest.csv").open() as f:
            records = list(csv.DictReader(f))
        if args.sample:
            records = [r for r in records if r["sample_id"] == args.sample]
        if not records:
            parser.error("No selected GNINA pose.")
        if args.batch_size == 1 or args.sample:
            tasks = [(exe, inp, out, row) for row in records]
            fn = run_gnina
        else:
            tasks = []
            for receptor in sorted({row["receptor"] for row in records}):
                group = [row for row in records if row["receptor"] == receptor]
                for start in range(0, len(group), args.batch_size):
                    batch = start // args.batch_size + 1
                    tasks.append((exe, inp, out, receptor, batch,
                                  group[start:start + args.batch_size]))
            fn = run_gnina_batch
    total = len(tasks) if args.engine == "amber" else len(records)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        completed = 0
        for count in pool.map(fn, tasks):
            completed += count
            if count > 1 or completed % 25 == 0 or completed == total:
                print(f"Completed {completed}/{total}", flush=True)


if __name__ == "__main__":
    main()
