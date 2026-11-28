from pathlib import Path
import argparse, os, sys, subprocess, time


def run(figures, ids):
    py = sys.executable
    commands = {
        "F1": [
            [py, "prepare_lipids.py"],
            [py, "verify_panel_sources.py"],
            ["Rscript", "draw.R", "."],
            [py, "isolate_pdf_labels.py"],
        ],
        "F2": [
            [py, "make_inputs.py"],
            ["Rscript", "screen_layers.R"],
            [py, "pathway/render_figure3.py", "intermediate"],
            [py, "compose.py"],
        ],
        "F3": [[py, "prepare.py"], ["Rscript", "draw.R", "."]],
        "F4": [
            ["Rscript", "draw.R", "5", "."],
            [py, "set_page_box.py", "5", "art/Figure_5.pdf"],
        ],
        "F5": [
            ["Rscript", "draw.R", "6", "."],
            [py, "set_page_box.py", "6", "art/Figure_6.pdf"],
        ],
        "F6": [["Rscript", "render.R", ".", "output", "7"]],
        "F7": [["Rscript", "render.R", ".", "output", "8"]],
        "S1": [
            [py, "workflow.py"],
            [
                py,
                "render_svg.py",
                "rendered/Figure_1.svg",
                "183",
                "111.69",
                "rendered/preview",
            ],
        ],
        "S3": [[py, "assemble_s3.py"]],
        "S4": [[py, "render_figure3.py", "output"]],
        "S7": [["Rscript", "draw.R"]],
        "S8": [["Rscript", "draw.R"]],
    }
    for code in ["S2", "S5", "S6", "S9", "S10", "S11", "S12", "S19", "S22"]:
        commands[code] = [["Rscript", "redraw.R"]]
    env = dict(os.environ)
    results = {}
    for k in ids or commands:
        here = figures / k
        t = time.monotonic()
        try:
            for cmd in commands[k]:
                subprocess.run(cmd, cwd=here, env=env, check=True)
            results[k] = "PASS"
        except Exception as exc:
            results[k] = str(exc)
        print(k, results[k], round(time.monotonic() - t, 2), flush=True)
    if any(s != "PASS" for s in results.values()):
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("ids", nargs="*")
    a = parser.parse_args()
    run(a.out.resolve() / "figures", a.ids)
