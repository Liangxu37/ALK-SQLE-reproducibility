"""Reconstruct the primary SQLE Vina score from each selected binding pose."""

import argparse
import csv
import gzip
import hashlib
import json
import re
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

HERE = Path(__file__).resolve().parent


def collect(project, inputs):
    prod = project / "work/20261116_SQLE药筛与特比萘芬比较/gpu_calibration/production"
    protocol = json.loads((prod / "protocol.json").read_text())["receptor"]
    params = {
        k: protocol[k]
        for k in [
            "center",
            "box_size",
            "spacing_A",
            "seed",
            "exhaustiveness",
            "n_poses",
            "receptor_sha256",
        ]
    }
    (inputs / "primary_grid.json").write_text(json.dumps(params, indent=2))
    with (
        (prod / "pose_QC.csv").open("rb") as f,
        gzip.open(inputs / "primary_pose_qc.csv.gz", "wb", compresslevel=4) as to,
    ):
        import shutil

        shutil.copyfileobj(f, to)
    import pandas as pd

    qc = pd.read_csv(prod / "pose_QC.csv")
    qc = qc[qc.geometry_pass].sort_values(["vina_score", "pose_rank"])
    chosen = (
        qc.groupby(["conformer_id", "sampling_engine"])
        .head(1)
        .set_index(["conformer_id", "sampling_engine"])
    )
    rows = list(
        csv.DictReader((prod / "all_conformer_results.csv").open(encoding="utf-8-sig"))
    )
    n = 0
    with ZipFile(
        inputs / "primary_qualified_poses.zip",
        "w",
        compression=ZIP_DEFLATED,
        compresslevel=4,
    ) as poses:
        for row in rows:
            if row["status"] != "qualified":
                continue
            engine = "GPU" if row["engine"] == "GPU" else "CPU"
            pose = chosen.loc[(row["conformer_id"], engine)]
            assert pose.pose_rank == int(float(row["selected_pose_rank"]))
            filename = row["poses_path"].split("/work/", 1)[1]
            data = (project / "work" / filename).read_bytes()
            if hashlib.sha256(data).hexdigest() != row["poses_sha256"]:
                raise ValueError(
                    f"Archived docking output differs for {row['conformer_id']}"
                )
            blocks = dict(
                re.findall(
                    r"^MODEL\s+(\d+)\s*\n(.*?)^ENDMDL\s*$", data.decode(), re.M | re.S
                )
            )
            poses.writestr(
                row["conformer_id"] + ".pdbqt",
                blocks[str(pose.pose_rank)].rstrip() + "\n",
            )
            n += 1
    print(f"Archived {n} selected poses.")


def rescore(inputs, out):
    from vina import Vina

    settings = json.loads((inputs / "primary_grid.json").read_text())
    receptor = inputs / "receptors/6C6P.pdbqt"
    assert (
        hashlib.sha256(receptor.read_bytes()).hexdigest() == settings["receptor_sha256"]
    )
    engine = Vina(sf_name="vina", cpu=1, verbosity=0)
    engine.set_receptor(str(receptor.resolve()))
    engine.compute_vina_maps(
        center=settings["center"],
        box_size=settings["box_size"],
        spacing=settings["spacing_A"],
    )
    rows = list(csv.DictReader((inputs / "primary_states.csv").open()))
    out.mkdir(parents=True, exist_ok=True)
    error = 0
    n = 0
    with (
        ZipFile(inputs / "primary_qualified_poses.zip") as poses,
        (out / "primary_states.csv").open("w", newline="") as f,
    ):
        writer = csv.DictWriter(f, fieldnames=rows[0].keys())
        writer.writeheader()
        for row in rows:
            if row["status"] == "qualified":
                engine.set_ligand_from_string(
                    poses.read(row["conformer_id"] + ".pdbqt").decode()
                )
                score = float(engine.score()[0])
                error = max(error, abs(score - float(row["vina_fixed_pose_score"])))
                row["vina_fixed_pose_score"] = score
                n += 1
            writer.writerow(row)
    if error > 0.00101:
        raise ValueError(
            f"Maximum primary fixed-pose score difference {error} kcal/mol."
        )
    report = {
        "qualified_conformers_rescored": n,
        "all_conformers": len(rows),
        "maximum_absolute_error_kcal_mol": error,
    }
    (out / "primary_vina_verification.json").write_text(json.dumps(report, indent=2))
    print(report)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=HERE / "inputs/screen")
    p.add_argument("--collect-from-project", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if a.collect_from_project:
        collect(a.collect_from_project, a.inputs)
    rescore(a.inputs, a.out)
