"""Redraw Figure 3 from its released tables. Run: python source/render_figure3.py [output_dir]."""

from pathlib import Path
import csv, json, math, os, sys, zipfile, re
from collections import defaultdict
import numpy as np
import pypdfium2
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas
from xml.sax.saxutils import escape

src = Path(__file__).resolve().parent
out = Path(sys.argv[1]) if len(sys.argv) > 1 else src.parent
out.mkdir(parents=True, exist_ok=True)
font_dir = Path(os.environ.get("FIG3_FONT_DIR", r"C:\Windows\Fonts"))
for fn, prefix in [("times.ttf", "TNR"), ("timesbd.ttf", "TNRB")]:
    pdfmetrics.registerFont(TTFont(prefix, str(font_dir / fn)))
fallback_name = "SubscriptSerif"
if any(
    not pdfmetrics.getFont(face).face.charToGlyph.get(ord("₂"))
    for face in ("TNR", "TNRB")
):
    symbol_font = Path(
        os.environ.get(
            "FIGURE_SYMBOL_FONT",
            "/usr/share/fonts/truetype/dejavu/DejaVuSerif.ttf",
        )
    )
    pdfmetrics.registerFont(TTFont(fallback_name, str(symbol_font)))
W, H = 525, 600
c = canvas.Canvas(str(out / "Figure_3.pdf"), pagesize=(W, H), pageCompression=1)
c.setTitle("Sterol synthesis across ALK-inhibitor exposure models")
svg = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}pt" height="{H}pt" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="white"/>',
]
ink = "#27383F"
mid = "#536870"
gray = "#A7B5BB"
light = "#DBE3E6"
teal = "#21A9B4"
purple = "#9774CC"
orange = "#F3A247"
blue = "#69AFD0"
drugcol = {
    "Crizotinib": orange,
    "Alectinib": teal,
    "Lorlatinib": purple,
    "Brigatinib": blue,
}
palette_route = ["#259DA8", "#9773C8"]


def text(x, y, txt, size=8, color=ink, bold=False, align="left"):
    txt = str(txt)
    f = "TNRB" if bold else "TNR"
    c.setFillColor(color)
    adj = {"left": 0, "center": 0.5, "right": 1}[align]
    spans = [(txt, f)]
    if "₂" in txt and not pdfmetrics.getFont(f).face.charToGlyph.get(ord("₂")):
        spans = [
            (part, fallback_name if part == "₂" else f)
            for part in re.split("(₂)", txt)
            if part
        ]
    width = sum(pdfmetrics.stringWidth(part, face, size) for part, face in spans)
    label = c.beginText(x - adj * width, H - y)
    for part, face in spans:
        label.setFont(face, size)
        label.textOut(part)
    c.drawText(label)
    anchor = {"left": "start", "center": "middle", "right": "end"}[align]
    svg.append(
        f'<text x="{x:.3f}" y="{y:.3f}" fill="{color}" text-anchor="{anchor}" font-family="Times New Roman" font-size="{size}" font-weight="{700 if bold else 400}">{escape(txt)}</text>'
    )


def line(x1, y1, x2, y2, col=ink, w=0.7, dash=None):
    c.setStrokeColor(col)
    c.setLineWidth(w)
    c.setLineCap(1)
    c.setDash(dash or [])
    c.line(x1, H - y1, x2, H - y2)
    c.setDash([])
    d = f' stroke-dasharray="{",".join(map(str,dash))}"' if dash else ""
    svg.append(
        f'<line x1="{x1:.3f}" y1="{y1:.3f}" x2="{x2:.3f}" y2="{y2:.3f}" stroke="{col}" stroke-linecap="round" stroke-width="{w}"{d}/>'
    )


def poly(pts, col):
    p = c.beginPath()
    p.moveTo(pts[0][0], H - pts[0][1])
    for x, y in pts[1:]:
        p.lineTo(x, H - y)
    p.close()
    c.setFillColor(col)
    c.drawPath(p, fill=1, stroke=0)
    svg.append(
        '<polygon points="'
        + " ".join(f"{x:.3f},{y:.3f}" for x, y in pts)
        + f'" fill="{col}"/>'
    )


def circle(x, y, r, col="white", edge=None, w=0.7):
    c.setFillColor(col)
    c.setStrokeColor(edge or col)
    c.setLineWidth(w)
    c.circle(x, H - y, r, stroke=int(edge is not None), fill=1)
    svg.append(
        f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r:.3f}" fill="{col}" stroke="{edge or "none"}" stroke-width="{w}"/>'
    )


def arrow(x1, y1, x2, y2, col=mid, w=0.85):
    dx = x2 - x1
    dy = y2 - y1
    n = math.hypot(dx, dy)
    ux, uy = dx / n, dy / n
    line(x1, y1, x2 - 3 * ux, y2 - 3 * uy, col, w)
    poly(
        [
            (x2, y2),
            (x2 - 4.2 * ux - 1.65 * uy, y2 - 4.2 * uy + 1.65 * ux),
            (x2 - 4.2 * ux + 1.65 * uy, y2 - 4.2 * uy - 1.65 * ux),
        ],
        col,
    )


def title_id(p, x, y):
    text(x, y, p, 14, bold=True)


def data(name):
    with (src / "tables" / name).open(encoding="utf-8-sig", newline="") as fp:
        return list(csv.DictReader(fp, delimiter="\t"))


def mol(name, cx, cy, w, h):
    lines = (src / "chemistry" / (name + ".sdf")).read_text().splitlines()
    na, nb = int(lines[3][:3]), int(lines[3][3:6])
    atoms = [
        (float(l[:10]), float(l[10:20]), l[31:34].strip()) for l in lines[4 : 4 + na]
    ]
    bonds = [
        (int(l[0:3]) - 1, int(l[3:6]) - 1, int(l[6:9]), int(l[9:12]))
        for l in lines[4 + na : 4 + na + nb]
    ]
    heavy = [(x, y) for x, y, e in atoms if e != "H"]
    xa, ya = np.min(heavy, axis=0)
    xb, yb = np.max(heavy, axis=0)
    scale = min(w / (xb - xa), h / (yb - ya))
    xs = lambda v: cx + (v - (xa + xb) / 2) * scale
    ys = lambda v: cy - (v - (ya + yb) / 2) * scale
    for i, j, b, st in bonds:
        ai, aj = atoms[i], atoms[j]
        if "H" in (ai[2], aj[2]) and st not in (1, 6):
            continue
        x0, y0, x1, y1 = xs(ai[0]), ys(ai[1]), xs(aj[0]), ys(aj[1])
        dx, dy = x1 - x0, y1 - y0
        L = math.hypot(dx, dy)
        if L < 0.01:
            continue
        ox, oy = -dy / L, dx / L
        if st in (1, 6):
            if st == 1:
                poly(
                    [
                        (x0, y0),
                        (x1 + ox * 1.0, y1 + oy * 1.0),
                        (x1 - ox * 1.0, y1 - oy * 1.0),
                    ],
                    ink,
                )
            else:
                for t in (0.16, 0.32, 0.48, 0.64, 0.80, 0.96):
                    mx, my = x0 + t * dx, y0 + t * dy
                    line(mx - t * ox, my - t * oy, mx + t * ox, my + t * oy, ink, 0.45)
            if aj[2] == "H":
                text(x1, y1 + 1.5, "H", 3.8, ink, False, "center")
        else:
            if b == 1:
                line(x0, y0, x1, y1, ink, 0.8)
            elif b == 2:
                for d in (-0.65, 0.65):
                    line(x0 + ox * d, y0 + oy * d, x1 + ox * d, y1 + oy * d, ink, 0.63)
    for x, y, e in atoms:
        if e == "O":
            tx, ty = xs(x), ys(y)
            circle(tx, ty, 2.2, "white")
            text(
                tx,
                ty + 1.65,
                "HO" if name in ("lanosterol", "cholesterol") else "O",
                5.5,
                "#C66C38",
                True,
                "center",
            )


def centered_pair(x, y, l1, l2, col=ink):
    text(x, y, l1, 7.5, col, True, "center")
    text(x, y + 9, l2, 7.5, col, False, "center")


rules = data("sterol_GPR_effects_unique.tsv")
samples = data("sterol_sample_relative_capacities.tsv")
reactions = data("sterol_reaction_effects.tsv")
edges = data("network_backbone_edges.tsv")
manifest = json.loads((src / "tables" / "network_drawing_manifest.json").read_text())
group = defaultdict(list)
for row in rules:
    group[row["model"]].append(row)
longorder = [
    ("ICR liver", "Crizotinib"),
    ("H2228", "Alectinib"),
    ("H2228", "Lorlatinib"),
    ("A925L", "Alectinib"),
    ("A925L", "Lorlatinib"),
]
model_for = {
    (rs[0]["cell_line"], rs[0]["drug"]): m
    for m, rs in group.items()
    if rs[0]["state"] != "acute"
}
short = {
    "Alectinib": "Ale",
    "Brigatinib": "Bri",
    "Lorlatinib": "Lor",
    "Crizotinib": "Cri",
}
# a. Molecule depictions and the pre-lanosterol pathway.
title_id("a", 4, 16)
prec = [
    (46, "Acetyl-CoA +", "acetoacetyl-CoA"),
    (140, "HMG-CoA", ""),
    (240, "Mevalonate", ""),
    (342, "IPP / DMAPP", ""),
    (458, "Farnesyl-PP", ""),
]
for x, lab, s in prec:
    text(x, 33, lab, 8.5, ink, True, "center")
    if s:
        text(x, 43, s, 8, ink, False, "center")
for x1, x2, lab in [
    (81, 114, "HMGCS1"),
    (166, 207, "HMGCR"),
    (270, 308, "MVK · PMVK · MVD"),
    (379, 421, "GGPS1 / FDPS"),
]:
    arrow(x1, 30, x2, 30, gray)
    text((x1 + x2) / 2, 20, lab, 6.8, mid, False, "center")
text(343, 45, "IDI1 / IDI2", 6.7, mid, False, "center")
line(467, 39, 467, 47, gray, 0.7)
line(467, 47, 505, 47, gray, 0.7)
line(505, 47, 505, 54, gray, 0.7)
line(505, 54, 82, 54, gray, 0.7)
arrow(82, 54, 82, 65, gray, 0.7)
text(271, 64, "FDFT1", 7.3, mid, True, "center")
for name, x, bw, hh in [
    ("squalene", 85, 121, 32),
    ("oxidosqualene", 262, 116, 32),
    ("lanosterol", 437, 104, 43),
]:
    mol(name, x, 90, bw, hh)
text(85, 123, "Squalene", 10, ink, True, "center")
text(262, 123, "(S)-2,3-Oxidosqualene", 10, ink, True, "center")
text(437, 123, "Lanosterol", 10, ink, True, "center")
arrow(151, 89, 197, 89, teal, 1.6)
text(174, 82, "SQLE", 9, "#087F86", True, "center")
arrow(327, 89, 376, 89, purple, 1.35)
text(351, 82, "LSS", 8.5, "#775AA8", True, "center")
line(4, 135, 521, 135, light, 0.6)
# b. Terminal branch topology and independently deduplicated rule-level branch means.
title_id("b", 4, 154)
text(30, 184, "Lanosterol", 8.5, ink, True)
line(70, 181, 80, 181, gray)
line(80, 162, 80, 204, gray)
for yy, col in [(162, palette_route[0]), (204, palette_route[1])]:
    line(80, yy, 403, yy, col, 1.15)
    positions = (
        (105, 116, 128, 139, 150, 161, 171, 230)
        if yy == 162
        else (129, 144, 159, 172, 184, 195, 210)
    )
    for pos in positions:
        circle(pos, yy, 1.3, "white", col, 0.64)
    arrow(403, yy, 417, 181, col, 1.05)
text(83, 154, "Bloch pathway", 8.6, palette_route[0], True)
text(83, 221, "Kandutsch–Russell pathway", 8.6, palette_route[1], True)
for xx, yy, lab, dy in [
    (182, 162, "Zymosterol", -7),
    (275, 162, "7-Dehydrodesmosterol", -7),
    (364, 162, "Desmosterol", -7),
    (106, 204, "Dihydrolanosterol", -6),
    (226, 204, "Zymostenol", 12),
    (293, 204, "Lathosterol", 12),
    (368, 204, "7-Dehydrocholesterol", 12),
]:
    circle(xx, yy, 2.7, "white", palette_route[int(yy == 204)], 0.95)
    text(xx, yy + dy, lab, 7.1, ink, False, "center")
line(230, 165, 290, 201, gray, 0.75, [2, 2])
arrow(286, 198.6, 291, 201.8, gray, 0.8)
text(271, 185, "DHCR24", 7.1, mid, True)
mol("cholesterol", 466, 176, 60, 26)
text(466, 203, "Cholesterol", 8.8, ink, True, "center")
branches = [
    "Cholesterol biosynthesis 1 (Bloch pathway)",
    "Cholesterol biosynthesis 3 (Kandustch-Russell pathway)",
]
branch_values = {}
text(13, 244, "Mean rule change (log₂)", 8.4, ink, True)
for k, (cell, drug) in enumerate(longorder):
    mx = 156 + k * 78
    text(mx, 239, cell, 7.8, ink, True, "center")
    text(mx, 249, drug, 7.4, drugcol[drug], False, "center")
pos = lambda mx, v: mx + v * 13
for rid, (branch, label, col) in enumerate(
    zip(branches, ["Bloch", "Kandutsch–Russell"], palette_route)
):
    y = 267 + rid * 19
    text(13, y + 2, label, 8.0, col, True)
    for k, (cell, drug) in enumerate(longorder):
        mx = 156 + k * 78
        model = model_for[cell, drug]
        unique = {
            r["gpr"]: float(r["effect"])
            for r in reactions
            if r["model"] == model and r["subsystem"] == branch
        }
        v = float(np.mean(list(unique.values())))
        branch_values[(model, branch)] = (len(unique), v)
        line(mx - 20, y, mx + 21, y, "#D8E1E5", 0.7)
        line(mx, y - 3, mx, y + 3, gray, 0.6)
        line(mx, y, pos(mx, v), y, col, 2.2)
        circle(pos(mx, v), y, 2.25, col)
        text(mx + 26, y + 2.25, f"{v:+.2f}".replace("-", "−"), 6.8, ink, False)
line(4, 300, 521, 300, light, 0.6)
# c. All contrasts. Interval marks show observed rule values without a fitted density.
title_id("c", 4, 319)
for dx, time in [(0, "6 h"), (169, "24 h"), (344, "7–9 d")]:
    text(15 + dx, 329, time, 10, ink, True)
for x, lab, col in [
    (52, "Alectinib", teal),
    (107, "Brigatinib", blue),
    (166, "Lorlatinib", purple),
    (223, "Crizotinib", orange),
]:
    circle(x, 315, 2.35, col)
    text(x + 6, 317.5, lab, 7.6, ink)
axis_left = [69, 238, 413]
axis_right = [164, 333, 512]


def cv(x, v, lim):
    l, r = x
    return l + (v - lim[0]) / (lim[1] - lim[0]) * (r - l)


def c_row(xx, y, arr, col, limits):
    a = np.quantile(arr, [0, 0.25, 0.5, 0.75, 1])
    p = [cv(xx, v, limits) for v in a]
    line(p[0], y, p[4], y, col, 0.67)
    line(p[1], y, p[3], y, col, 3.2)
    circle(p[2], y, 1.4, "white", ink, 0.5)


def xaxis(l, r, y, limits, ticks, y1):
    line(l, y, r, y, gray, 0.48)
    xx = cv((l, r), 0, limits)
    line(xx, y1, xx, y, gray, 0.5, [1.9, 2.1])
    for n in ticks:
        x = cv((l, r), n, limits)
        line(x, y, x, y + 2, gray, 0.55)
        text(x, y + 10, str(n).replace("-", "−"), 7, mid, False, "center")


labs = ["CUTO8", "CUTO9", "CUTO29", "YU1077"]
for j, duration in enumerate((6, 24)):
    l, r = axis_left[j], axis_right[j]
    limits = (-1.55, 1.05)
    xaxis(l, r, 448, limits, [-1, 0, 1], 335)
    n = 0
    for cell in labs:
        for drug in ["Alectinib", "Brigatinib", "Lorlatinib"]:
            arr = [
                float(q["effect"])
                for q in rules
                if q["state"] == "acute"
                and int(q["duration_h"]) == duration
                and q["drug"] == drug
                and q["cell_line"] == cell
            ]
            if not arr:
                continue
            y = 339 + n * 10
            if drug == ("Brigatinib" if cell == "YU1077" else "Alectinib"):
                text(l - 24, y + 2.4, cell, 7.5, ink, True, "right")
            text(l - 7, y + 2.4, short[drug], 7, mid, False, "right")
            c_row((l, r), y, arr, drugcol[drug], limits)
            n += 1
l, r = axis_left[2], axis_right[2]
limits = (-2, 3)
xaxis(l, r, 448, limits, [-2, 0, 2, 3], 335)
for j, (cell, drug) in enumerate(longorder):
    arr = [float(q["effect"]) for q in group[model_for[cell, drug]]]
    yy = 340 + j * 23
    text(l - 7, yy + 1, cell, 7.6, ink, True, "right")
    text(l - 7, yy + 9, short[drug], 7, mid, False, "right")
    c_row((l, r), yy, arr, drugcol[drug], limits)
text(
    262,
    473,
    "Expression-derived sterol capacity change (log₂)",
    9,
    ink,
    False,
    "center",
)
line(4, 483, 521, 483, light, 0.6)
# d. Raw samples, group mean and raw-scale change against the control mean.
title_id("d", 4, 502)
text(18, 504, "Relative sterol capacity (log₂)", 9, ink, True)
circle(354, 501, 2.6, "white", mid, 0.8)
text(361, 504, "Control", 7.7, ink)
circle(404, 501, 2.55, mid)
text(411, 504, "Drug-exposed", 7.7, ink)
xl, xr = 180, 472
lim = (-1.6, 2)
fx = lambda v: cv((xl, xr), v, lim)
xaxis(xl, xr, 581, lim, [-1, 0, 1, 2], 513)
sample_values = {}
for i, (cell, drug) in enumerate(longorder):
    y = 518 + i * 13
    model = model_for[cell, drug]
    text(22, y + 2.8, cell, 8.2, ink, True)
    text(81, y + 2.8, drug, 8, ink)
    text(147, y + 2.8, "7 d" if i == 0 else "9 d", 7.5, mid)
    rows = [a for a in samples if a["model"] == model]
    aa = [
        [
            float(t["relative_mean_sterol_capacity"])
            for t in rows
            if (t["arm"] == "Control") == isc
        ]
        for isc in [True, False]
    ]
    ctrl, exp = map(np.mean, aa)
    sample_values[model] = (len(aa[0]), len(aa[1]), float(exp - ctrl))
    col = drugcol[drug]
    line(fx(ctrl), y, fx(exp), y, col, 2.05)
    for g, vals in enumerate(aa):
        for k, v in enumerate(sorted(vals)):
            circle(
                fx(v),
                y + [-2.1, 0, 2.1][k],
                2.35,
                col if g else "white",
                ink if g else mid,
                0.57,
            )
    text(511, y + 2.8, f"{exp-ctrl:+.2f}".replace("-", "−"), 8.4, ink, True, "right")
text(511, 506, "Δ mean", 7.3, mid, True, "right")
c.showPage()
c.save()
svg.append("</svg>")
(out / "Figure_3.svg").write_text("\n".join(svg), encoding="utf-8")
pdf = pypdfium2.PdfDocument(str(out / "Figure_3.pdf"))
img = pdf[0].render(scale=4).to_pil()
img.save(out / "preview.png", dpi=(288, 288))
assert (
    len(group) == 27
    and len(rules) == 418
    and len(set(z for e in edges for z in e["reaction_ids"].split("|"))) == 51
)
assert sorted({len(rs) for rs in group.values()}) == [13, 14, 16]
assert sum(i[0] + i[1] for i in sample_values.values()) == 30
counts = {
    m: {"n_rules": len(rs), "up": sum(float(q["effect"]) > 0 for q in rs)}
    for m, rs in group.items()
}
check = {
    "reaction_blocks": len(edges),
    "mapped_reactions": len(manifest["displayed_reaction_ids"]),
    "primary_comparisons": len(group),
    "rule_estimates": len(rules),
    "rule_counts_by_model": counts,
    "branch_means_and_distinct_rule_counts": {
        f"{m} | {b}": {"n": n, "mean": v} for (m, b), (n, v) in branch_values.items()
    },
    "sample_counts_and_mean_differences": {
        m: {"n_control": n, "n_treated": k, "delta": v}
        for m, (n, k, v) in sample_values.items()
    },
}
(out / "verification.json").write_text(json.dumps(check, indent=2), encoding="utf-8")
