"""Original editable study workflow. Clinical/anatomical illustrations and measured coordinates are retained as vectors."""

from csv import DictReader
from pathlib import Path
from zipfile import ZipFile
from io import TextIOWrapper
from html import escape
import json
import re
import sys
from xml.etree import ElementTree as ET

W = Path(__file__).resolve().parent
PROJECT = W.parents[2]
OUT = PROJECT / "outputs" / "投稿整稿_20261119" / "02_Main_figures"
SRC = PROJECT / "outputs" / "论文投稿包_20261111" / "03_源数据"
S8 = PROJECT / "outputs" / "贝舒地尔与特比萘芬_审查" / "01_Figure8" / "Source_data"
if (W / "inputs").is_dir():
    S8 = W / "inputs"
    OUT = W / "rendered"
INK, TEAL, AMBER, PURPLE, STEEL = "#203643", "#087e83", "#b85f12", "#7053a1", "#476570"
ELEMENT = {
    "C": "#13a5ac",
    "N": "#487ac5",
    "O": "#ee7f6e",
    "P": "#d59f45",
    "S": "#d5a43a",
}
DRAW = []
add = DRAW.append


def tag_text(x, y, s, size=17, fill=INK, bold=False, anchor="start"):
    add(
        f'<text x="{x}" y="{y}" text-anchor="{anchor}" fill="{fill}" font-family="Times New Roman" font-weight="{700 if bold else 400}" font-size="{size}">{escape(s)}</text>'
    )


def line(x1, y1, x2, y2, color="#58737d", w=1.6, dash=None):
    add(
        f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" stroke="{color}" stroke-width="{w}"'
        + (f' stroke-dasharray="{dash}"' if dash else "")
        + "/>"
    )


def path(d, **attr):
    add(
        '<path d="'
        + d
        + '" '
        + " ".join(f'{k.replace("_","-")}="{v}"' for k, v in attr.items())
        + "/>"
    )


def dot(x, y, r, color, stroke="none", w=0):
    add(
        f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{color}" stroke="{stroke}" stroke-width="{w}"/>'
    )


def rect(x, y, w, h, color, r=0, stroke="none", sw=1):
    add(
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{color}" stroke="{stroke}" stroke-width="{sw}"/>'
    )


def icon(name, x, y, w, h):
    raw = (W / "assets" / (name + ".svg")).read_text()
    view = re.search(r'viewBox="([^"]+)"', raw)[1]
    body = raw[raw.index(">") + 1 : raw.rindex("</svg>")]
    if name in {"lung-cancer", "lipoprotein"}:
        body = re.sub(r"<text\b[^>]*>.*?</text>", "", body, flags=re.S)
        body = re.sub(r'<path\b(?=[^>]*stroke="#0070c0")[^>]*/>', "", body)
    for id_ in set(re.findall(r'\bid="([^"]+)"', body)):
        replacement = name + "_" + id_
        body = (
            body.replace('id="' + id_ + '"', 'id="' + replacement + '"')
            .replace("url(#" + id_ + ")", "url(#" + replacement + ")")
            .replace('href="#' + id_ + '"', 'href="#' + replacement + '"')
        )
    add(
        f'<svg id="illustration_{name}_{int(x)}" x="{x}" y="{y}" width="{w}" height="{h}" viewBox="{view}" preserveAspectRatio="xMidYMid meet">{body}</svg>'
    )


def read_zip(fig, member, delim):
    standalone = W / "inputs" / member
    if standalone.is_file():
        with standalone.open(encoding="utf-8-sig", newline="") as data:
            return list(DictReader(data, delimiter=delim))
    with ZipFile(SRC / f"Figure{fig}_Source_Data.zip") as z, z.open(member) as f:
        return list(DictReader(TextIOWrapper(f, encoding="utf-8-sig"), delimiter=delim))


def scatter(x, y, w, h, raw, palette, key, ysign=1):
    xx = [float(r[0]) for r in raw]
    yy = [ysign * float(r[1]) for r in raw]
    s = min(w / (max(xx) - min(xx)), h / (max(yy) - min(yy)))
    cx, cy = (max(xx) + min(xx)) / 2, (max(yy) + min(yy)) / 2
    add('<g id="' + key + '">')
    for (u, v, g), vx, vy in zip(raw, xx, yy):
        dot(x + w / 2 + (vx - cx) * s, y + h / 2 + (vy - cy) * s, 1.24, palette[g])
    add("</g>")


def pocket(x, y, w, h):
    with (S8 / "c_pocket_atoms.csv").open(encoding="utf-8-sig") as f:
        atoms = {(r["group"], int(r["atom_id"])): r for r in DictReader(f)}
    with (S8 / "c_pocket_bonds.csv").open(encoding="utf-8-sig") as f:
        bonds = list(DictReader(f))
    groups = {g for g, i in atoms}
    wanted = {g for g in groups if g == "Belumosudil" or "195" in g or "FAD" in g}
    aa = {k: (float(a["u"]), float(a["v"])) for k, a in atoms.items() if k[0] in wanted}
    if len(aa) < 35:
        raise ValueError(groups)
    uu, vv = zip(*aa.values())
    sx = min(w / (max(uu) - min(uu)), h / (max(vv) - min(vv)))

    def xy(k):
        u, v = aa[k]
        return x + w / 2 + sx * (u - (max(uu) + min(uu)) / 2), y + h / 2 - sx * (
            v - (max(vv) + min(vv)) / 2
        )

    def color(k):
        if k[0] == "Belumosudil":
            return ELEMENT.get(atoms[k]["element"], "#5998a0")
        return "#a18cc6" if "FAD" in k[0] else "#8a9daa"

    add('<g id="measured_SQLE_pocket">')
    for b in bonds:
        g = b["group"]
        a = (g, int(b["atom1"]))
        c = (g, int(b["atom2"]))
        if a not in aa or c not in aa:
            continue
        p, q = xy(a), xy(c)
        m = ((p[0] + q[0]) / 2, (p[1] + q[1]) / 2)
        width = 3.1 if g == "Belumosudil" else 1.9
        line(*p, *m, color(a), width)
        line(*m, *q, color(c), width)
    for k in aa:
        dot(*xy(k), 2.4 if k[0] == "Belumosudil" else 1.3, color(k))
    add("</g>")
