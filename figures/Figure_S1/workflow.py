"""Render the study design with editable SVG type, sourced geometry and observed coordinates."""

from pathlib import Path
from html import escape
import re
import csv
from vector_primitives import (
    DRAW,
    add,
    icon,
    line,
    pocket,
    read_zip,
    rect,
    scatter,
    tag_text,
)

ROOT = Path(__file__).resolve().parent
INK = "#203c48"
MUTED = "#49646d"
TEAL = "#007e83"
LINK = "#307d82"
VIOLET = "#7662a0"
DARK_VIOLET = "#65538c"
BLUE = "#56899a"


def text(x, y, label, size=21, color=INK, bold=False, anchor="middle"):
    tag_text(x, y, label, size, color, bold, anchor)


def route(path, color=LINK, marker="main", width=2.6):
    add(
        f'<path d="{path}" stroke="{color}" stroke-width="{width}" fill="none" stroke-linecap="round" stroke-linejoin="round" marker-end="url(#{marker})"/>'
    )


def group(name):
    add(f'<g id="{name}">')


def end():
    add("</g>")


def draw_molecule(key, x, y, width, height):
    raw = (ROOT / "assets" / (key + ".svg")).read_text()
    view = re.search(r"viewBox=['\"]([^'\"]+)", raw)[1]
    start = re.search(r"<(?:rect|path)\b", raw)
    body = raw[start.start() : raw.rindex("</svg>")]
    body = re.sub(r"<rect[^>]*/>", "", body)
    add(
        f'<svg id="{key}" x="{x}" y="{y}" width="{width}" height="{height}" viewBox="{view}" preserveAspectRatio="xMidYMid meet">{body}</svg>'
    )


def clinical_inputs():
    group("clinical_specimens")
    icon("lung-cancer", 16, 20, 175, 112)
    icon("blood_sample_tube", 185, 38, 43, 77)
    icon("lipoprotein", 233, 32, 95, 87)
    text(170, 155, "Treated ALK-positive NSCLC", 24, INK, True)
    text(170, 183, "Clinical lipid measurements", 18.5, MUTED)
    end()
    route("M341 87 H383")
    group("exposure_experiments")
    icon("mouse-gray", 400, 25, 111, 101)
    icon("liver-3d", 503, 36, 101, 80)
    icon("culture-flask-filled-lid", 623, 36, 137, 82)
    text(584, 155, "ALK inhibitor exposure", 25, INK, True)
    text(584, 183, "Hepatic lipidomics and exposure transcriptomes", 18.5, MUTED)
    end()
    group("ldl_functional_screens")
    icon("flow-cytometer-cell-sorter", 900, 20, 87, 113)
    text(950, 155, "LDL-uptake screens", 25, INK, True)
    text(950, 183, "WT and LDLR-null HuH7 · HepG2", 18.5, MUTED)
    end()


def sterol_layer():
    # Separate upstream evidence: exposures locate the pathway; cell sorting supplies functional direction.
    route("M581 193 V224")
    route("M950 193 V224")
    rect(18, 234, 1124, 174, "#f0f8f7", 19)
    group("sterol_reaction")
    text(313, 268, "Cholesterol biosynthesis", 26, TEAL, True)
    draw_molecule("squalene", 68, 279, 168, 51)
    draw_molecule("oxidosqualene", 397, 279, 170, 51)
    text(313, 295, "SQLE", 19, TEAL, True)
    route("M250 308 H378")
    text(152, 351, "Squalene", 20)
    text(482, 351, "2,3-Oxidosqualene", 20)
    text(313, 386, "Reaction mapping across 27 exposure contrasts", 19, MUTED)
    end()
    route("M611 319 H692")
    group("genetic_prioritisation")
    text(900, 275, "Squalene epoxidase", 27, TEAL, True)
    text(900, 328, "SQLE", 40, TEAL, True)
    text(900, 361, "Cross-study functional prioritization", 22, INK)
    text(900, 387, "27 pathway genes · two uptake studies", 19, MUTED)
    end()


def tissue_branch():
    # The branch starts from lipid programmes, not from drug treatment in the human reference cohorts.
    route("M313 409 V452", VIOLET, "context")
    rect(18, 465, 555, 225, "#f6f4fb", 18)
    group("human_tissue_localisation")
    text(297, 501, "Independent human liver atlases", 25, DARK_VIOLET, True)

    def measured_map(filename, xcol, ycol, valuecol):
        rows = list(
            csv.DictReader((ROOT / "inputs" / filename).open(encoding="utf-8-sig"))
        )
        values = sorted(float(r[valuecol]) for r in rows)
        lo, hi = (
            values[int(0.02 * (len(values) - 1))],
            values[int(0.98 * (len(values) - 1))],
        )
        raw = [
            (
                r[xcol],
                r[ycol],
                max(0, min(4, int(5 * (float(r[valuecol]) - lo) / (hi - lo)))),
            )
            for r in rows
        ]
        return rows, raw

    spatial, raw = measured_map("a_Tian_cells.csv", "x", "y", "H2O: PA 40:6")
    assert len(spatial) == 1953
    scatter(
        92,
        518,
        142,
        95,
        raw,
        dict(enumerate(("#d8f3ec", "#93dad5", "#44b6c0", "#438fae", "#6861ac"))),
        "measured_PA_40_6",
        ysign=-1,
    )
    data, raw = measured_map(
        "c_Guilliams_H37_spots.csv", "x_um", "y_um", "R-HSA-9029569"
    )
    assert len(data) == 1180
    scatter(
        345,
        518,
        171,
        95,
        raw,
        dict(enumerate(("#9475bf", "#c4afd6", "#e9e3dc", "#f7c691", "#f5a64b"))),
        "H37_cholesterol_efflux",
        ysign=-1,
    )
    text(164, 641, "Protein–lipid spatial maps", 21)
    text(164, 669, "1,953 cells · one donor", 18.5, MUTED)
    text(430, 641, "Cholesterol handling in situ", 21)
    text(430, 669, "6,804 spots · four donors", 18.5, MUTED)
    end()


def structure_branch():
    route("M900 409 V452")
    rect(590, 465, 552, 225, "#edf7f6", 18)
    group("sqle_structural_screen")
    text(866, 501, "Human SQLE inhibitor pocket", 25, TEAL, True)
    text(683, 553, "943", 31, TEAL, True)
    text(683, 576, "drug parents", 18, MUTED)
    route("M739 551 H783")
    text(834, 553, "45", 31, TEAL, True)
    text(834, 576, "refined", 18, MUTED)
    route("M881 551 H919")
    pocket(947, 509, 148, 91)
    text(867, 636, "Belumosudil", 28, TEAL, True)
    text(867, 667, "Terbinafine comparator · 3 × 10 ns per ligand", 18.5, MUTED)
    end()


def main():
    add(
        '<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="183mm" height="111.69mm" viewBox="0 0 1160 708">'
    )
    add(
        "<title>ALK inhibitor exposure, sterol synthesis and SQLE target selection</title>"
    )
    add("<defs>")
    for key, color in (("main", LINK), ("context", VIOLET)):
        add(
            f'<marker id="{key}" viewBox="0 0 9 9" refX="8" refY="4.5" markerWidth="5" markerHeight="5" orient="auto"><path d="M0 0 L8 4.5 L0 9 Z" fill="{color}"/></marker>'
        )
    add("</defs>")
    rect(0, 0, 1160, 708, "white")
    clinical_inputs()
    sterol_layer()
    tissue_branch()
    structure_branch()
    add("</svg>")
    dest = ROOT / "rendered"
    dest.mkdir(exist_ok=True)
    (dest / "Figure_1.svg").write_text("\n".join(DRAW), encoding="utf-8")


if __name__ == "__main__":
    main()
