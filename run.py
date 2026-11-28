#!/usr/bin/env python3
"""Prepare the analysis workspace, run a module, or render a manuscript figure."""

import argparse
from contextlib import ExitStack
import csv
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import zipfile
from xml.sax.saxutils import escape

REPO = Path(__file__).resolve().parent
ANALYSES = (
    "functional",
    "hepatic",
    "ledger",
    "target",
    "tumor",
    "dualsims",
    "visium",
    "immune",
    "states",
    "communication",
    "metabolism",
    "drug",
)
OPTIONAL_ANALYSES = ("tumor-full", "liana-refit")


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_data(archive, destination=None):
    remaining = {row["path"]: row for row in read_tsv(REPO / "data_manifest.tsv")}
    with ExitStack() as stack:
        if zipfile.is_zipfile(archive):
            # The Zenodo deposit also contains historical scripts and results.
            inputs = stack.enter_context(zipfile.ZipFile(archive))
            members = (
                (entry.filename, entry.file_size, entry)
                for entry in inputs.infolist()
                if not entry.is_dir()
            )
            open_member = inputs.open
            allow_extras = True
        else:
            inputs = stack.enter_context(tarfile.open(archive, "r|gz"))
            members = (
                (entry.name, entry.size if entry.isfile() else None, entry)
                for entry in inputs
            )
            open_member = inputs.extractfile
            allow_extras = False
        seen = set()
        for name, size, entry in members:
            if size is None:
                raise ValueError(f"Unexpected archive entry: {name}")
            if name not in remaining:
                if not allow_extras or name in seen:
                    raise ValueError(f"Unexpected archive entry: {name}")
                continue
            seen.add(name)
            expected = remaining.pop(name)
            if size != int(expected["bytes"]):
                raise ValueError(f"Input size differs: {name}")
            digest = hashlib.sha256()
            with open_member(entry) as source:
                if destination is None:
                    digest = hashlib.file_digest(source, "sha256")
                else:
                    target = destination / name
                    target.parent.mkdir(parents=True, exist_ok=True)
                    with target.open("wb") as handle:
                        while chunk := source.read(1024 * 1024):
                            handle.write(chunk)
                            digest.update(chunk)
            if digest.hexdigest() != expected["sha256"]:
                raise ValueError(f"Input checksum differs: {name}")
    if remaining:
        raise ValueError(f'Missing archive entries: {", ".join(sorted(remaining))}')


def prepare(archive, work):
    if work.exists():
        raise FileExistsError(f"Choose a fresh work directory: {work}")
    work.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="alk-sqle-", dir=work.parent) as tmp:
        stage = Path(tmp) / "analysis"
        stage.mkdir()
        check_data(archive, stage)
        for row in read_tsv(REPO / "workflow" / "script_map.tsv"):
            target = stage / row["staged_path"]
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(REPO / row["source"], target)
        (stage / ".alk-sqle-workspace").write_text("1\n", encoding="utf-8")
        stage.rename(work)
    print(f"Inputs verified and scripts staged in {work}")


def load_driver(work, filename):
    spec = importlib.util.spec_from_file_location(Path(filename).stem, work / filename)
    driver = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(driver)
    return driver


def record(work, name, operation):
    start = time.monotonic()
    completed = work / "completed"
    completed.mkdir(exist_ok=True)
    receipt = completed / f"{name}.json"
    receipt.unlink(missing_ok=True)
    print(f"Running {name}", flush=True)
    operation()
    receipt.write_text(
        json.dumps(
            {
                "step": name,
                "status": "passed",
                "elapsed_seconds": round(time.monotonic() - start, 3),
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )


def figure_env(work):
    configured = os.environ.get("FIGURE_FONT_DIR")
    required = ("times.ttf", "timesbd.ttf", "timesi.ttf", "timesbi.ttf")
    if not configured or any(
        not (Path(configured) / file).is_file() for file in required
    ):
        raise ValueError(
            "Set FIGURE_FONT_DIR to an absolute directory containing "
            + ", ".join(required)
        )
    fonts = Path(configured).resolve()
    config = work / "figures" / "fontconfig.xml"
    system_fonts = Path("/etc/fonts/fonts.conf")
    include = f"<include>{system_fonts}</include>" if system_fonts.is_file() else ""
    cache = escape(str(work / "figures" / ".font-cache"))
    config.write_text(
        '<?xml version="1.0"?>\n<!DOCTYPE fontconfig SYSTEM "urn:fontconfig:fonts.dtd">\n'
        f"<fontconfig>{include}<dir>{escape(str(fonts))}</dir><cachedir>{cache}</cachedir></fontconfig>\n",
        encoding="utf-8",
    )
    return dict(
        os.environ,
        FIGURE_FONT_DIR=str(fonts),
        FIG3_FONT_DIR=str(fonts),
        FONTCONFIG_FILE=str(config),
    )


def render_figures(work, selection, figure_map):
    chosen = list(figure_map) if selection == "all" else [selection]
    env = figure_env(work)
    regular = [
        ident
        for ident in chosen
        if not figure_map[ident]["staged_output"].startswith("supp_immune/")
    ]
    shared = [ident for ident in chosen if ident not in regular]
    if regular:
        subprocess.run(
            [sys.executable, str(work / "figures.py"), str(work), *regular],
            cwd=work,
            env=env,
            check=True,
        )
    if shared:
        folder = work / "supp_immune"
        if any(ident != "S21" for ident in shared):
            subprocess.run(
                ["Rscript", "render.R", "."], cwd=folder, env=env, check=True
            )
        if "S21" in shared:
            subprocess.run(
                ["Rscript", "render_S21.R", "."], cwd=folder, env=env, check=True
            )
            subprocess.run(
                [sys.executable, "compose_S21.py"], cwd=folder, env=env, check=True
            )
        subprocess.run(
            [sys.executable, "finish_plates.py", *shared],
            cwd=folder,
            env=env,
            check=True,
        )
    for ident in chosen:
        row = figure_map[ident]
        published = work / row["output"]
        published.parent.mkdir(exist_ok=True)
        staged = work / row["staged_output"]
        with staged.open("rb") as handle:
            if handle.read(5) != b"%PDF-":
                raise ValueError(f"Invalid figure PDF: {staged}")
        shutil.copyfile(staged, published)
        print(f"{ident}: {published}")


def main():
    figure_map = {row["id"]: row for row in read_tsv(REPO / "figure_map.tsv")}
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("prepare", "check-data"):
        sub.add_parser(name).add_argument("--archive", type=Path, required=True)
    sub.choices["prepare"].add_argument("--work", type=Path, default=REPO / ".work")
    for name in ("analyse", "figure", "verify"):
        sub.add_parser(name).add_argument("--work", type=Path, default=REPO / ".work")
    sub.choices["analyse"].add_argument(
        "module", choices=(*ANALYSES, *OPTIONAL_ANALYSES, "all")
    )
    sub.choices["figure"].add_argument("id", choices=(*figure_map, "all"))
    sub.add_parser("list-figures")
    args = parser.parse_args()

    if args.command == "list-figures":
        for ident, row in figure_map.items():
            print(f"{ident}\t{row['description']}\t{row['render_command']}")
        return
    if args.command == "check-data":
        check_data(args.archive)
        print("All archived inputs match data_manifest.tsv")
        return
    work = args.work.resolve()
    if args.command == "prepare":
        prepare(args.archive, work)
        return
    if not (work / ".alk-sqle-workspace").is_file():
        parser.error("Run prepare with the selected work directory first.")
    os.environ.update(
        REPRO_PROJECT=str(work / "project"),
        PYTHONDONTWRITEBYTECODE="1",
        OPENBLAS_NUM_THREADS="2",
        MKL_NUM_THREADS="2",
        OMP_NUM_THREADS="2",
    )
    sys.dont_write_bytecode = True
    if args.command == "figure":
        record(
            work, f"figure-{args.id}", lambda: render_figures(work, args.id, figure_map)
        )
        return
    if args.command == "verify":
        record(
            work,
            "verify",
            lambda: subprocess.run(
                [sys.executable, str(work / "verify.py"), str(work)], check=True
            ),
        )
        return
    driver = load_driver(work, "run.py")
    modules = ANALYSES if args.module == "all" else (args.module,)
    for module in modules:
        record(work, module, lambda name=module: driver.run_project(work, name))


if __name__ == "__main__":
    main()
