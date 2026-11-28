"""Map named analysis modules to scripts in the prepared workspace."""

import os
from pathlib import Path
import subprocess
import sys


def run_project(work: Path, module: str) -> None:
    project = work / "project"
    core = project / "scripts" / "analysis_v8"
    host = project / "work" / "20261114_药物模型机制重分析" / "scripts"
    deep = project / "work" / "20261114_机制深化审查"
    communication = deep / "03_cell_communication" / "scripts"
    metabolism = deep / "01_drug_metabolism" / "scripts"
    states = deep / "02_singlecell_states"
    steps = {
        "hepatic": (
            core / "hepatic" / "run_mouse_liver.R",
            core / "hepatic" / "mouse_regulatory_analysis.R",
            core / "hepatic" / "analyze_lincs_hepg2.R",
            host / "reanalyse_host_programs.R",
        ),
        "ledger": (host / "build_functional_ledger.py",),
        "target": (host / "integrate_full_candidates.py",),
        "dualsims": (
            core / "spatial" / "decode_dualsims.py",
            core / "spatial" / "analyze_dualsims.py",
        ),
        "visium": (core / "spatial" / "analyze_visium.py",),
        "immune": tuple(
            core / "immune" / name
            for name in (
                "score_programs_and_tcr.py",
                "analyze_patient_immune.py",
                "pseudobulk_immune.R",
                "repertoire_coverage_analysis.py",
                "within_patient_localization.py",
            )
        ),
        "states": (
            states / "analyze_states.py",
            states / "nonlipid_function_projection.py",
            states / "validate_LoDo_projection.py",
        ),
        "communication": (communication / "integrate_lipid_communication.py",),
        "metabolism": (
            metabolism / "analyze_reactions.py",
            metabolism / "refine_reporter_tail.py",
            metabolism / "check_mc_precision.py",
        ),
        "liana-refit": (
            communication / "run_liana.py",
            communication / "repair_raw_aggregate.py",
        ),
    }

    if module == "functional":
        command = [
            sys.executable,
            work / "functional_clinical" / "run.py",
            "--out",
            work / "functional",
        ]
        subprocess.run(command, cwd=work, check=True)
    elif module == "drug":
        python = os.environ.get("SQLE_PYTHON", sys.executable)
        command = [python, work / "drug_md" / "recalculate.py", "--out", work / "drug"]
        subprocess.run(command, cwd=work, check=True)
    elif module == "tumor":
        subprocess.run(["Rscript", work / "tumor.R", work], cwd=project, check=True)
    elif module == "tumor-full":
        script = project / "scripts" / "analysis_v4" / "analyze_tumor.R"
        for dataset in ("acute", "dt"):
            subprocess.run(["Rscript", script, dataset], cwd=project, check=True)
    else:
        python = (
            os.environ.get("LIANA_PYTHON", sys.executable)
            if module == "liana-refit"
            else sys.executable
        )
        for script in steps[module]:
            executable = "Rscript" if script.suffix == ".R" else python
            subprocess.run([executable, script], cwd=project, check=True)
