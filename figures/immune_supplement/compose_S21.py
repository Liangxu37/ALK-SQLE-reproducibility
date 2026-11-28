"""Reassemble deposited vector panels into independent supplementary figures."""

from pathlib import Path
from copy import deepcopy
from lxml import etree as ET
from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import RectangleObject, DecodedStreamObject, NameObject, ArrayObject
from reportlab.lib.pagesizes import A4
import re, os, sys, subprocess, time, json
import pypdfium2 as pdfium

ns = "http://www.w3.org/2000/svg"


def tag(s):
    return "{" + ns + "}" + s


def el(name, attrs=None, **kw):
    return ET.Element(tag(name), {**(attrs or {}), **kw})


pattern = re.compile(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?")


def xy(item):
    name = ET.QName(item).localname
    a = item.attrib
    if name == "text" and "transform" in a:
        return [float(v) for v in pattern.findall(a["transform"])[:2]]
    if name in ("text", "rect"):
        x = float(a["x"])
        y = float(a["y"])
        if name == "rect":
            w, h = float(a["width"]), float(a["height"])
            if (w > 55 or h > 55) and "fill: #FFFFFF" in a.get("style", ""):
                return None
            x += w / 2
            y += h / 2
        return (x, y)
    if name == "circle":
        return float(a["cx"]), float(a["cy"])
    if name == "line":
        return (float(a["x1"]) + float(a["x2"])) / 2, (
            float(a["y1"]) + float(a["y2"])
        ) / 2
    points = [float(v) for v in pattern.findall(a["points"])]
    return (min(points[::2]) + max(points[::2])) / 2, (
        min(points[1::2]) + max(points[1::2])
    ) / 2


def build(n, input_svg, dest):
    dest.mkdir(exist_ok=True, parents=True)
    original = ET.parse(input_svg).getroot()
    width = 565
    height = {21: 640, 22: 515, 23: 570}[n]
    root = ET.Element(
        tag("svg"),
        nsmap={None: ns},
        attrib={
            "width": "210mm",
            "height": "297mm",
            "class": "svglite",
            "viewBox": f"0 0 {A4[0]:.6f} {A4[1]:.6f}",
        },
    )
    for node in list(original.iter(tag("text"))):
        if (node.text or "").strip() in removed_titles:
            node.getparent().remove(node)
    for d in original.findall(tag("defs")):
        root.append(deepcopy(d))
    dx = (A4[0] - width) / 2
    dy = (A4[1] - height) / 2
    root.append(
        el(
            "rect",
            x="0",
            y="0",
            width=str(A4[0]),
            height=str(A4[1]),
            style="fill: #FFFFFF; stroke: none;",
        )
    )
    main = el("g", transform=f"translate({dx:.4f} {dy:.4f})")
    root.append(main)
    entries = []
    for g in original.findall(tag("g")):
        group = []
        for e in g:
            if e.tag == tag("text") and (e.text or "").strip() in list("abcdefgh"):
                continue
            pt = xy(e)
            if pt:
                group.append((float(pt[0]), float(pt[1]), e))
        if group:
            entries.append((g.attrib, group))

    def place(bounds, x, y, scale):
        left, top, right, bottom = bounds
        display = el(
            "g",
            transform=f"translate({x:.4f} {y:.4f}) scale({scale:.6f}) translate({-left:.4f} {-top:.4f})",
        )
        tot = 0
        for att, items in entries:
            copied = el("g", dict(att))
            for xc, yc, e in items:
                if left <= xc < right and top <= yc < bottom:
                    copied.append(deepcopy(e))
                    tot += 1
            if len(copied):
                display.append(copied)
        assert tot > 0, (n, bounds)
        main.append(display)

    def letter(ch, x, y):
        text = el(
            "text",
            x=str(x),
            y=str(y),
            style='font-family: "Times New Roman"; font-size: 12px; font-weight: bold; fill: #203842;',
        )
        text.text = ch
        main.append(text)

    if n == 23:
        letter("a", 3, 14)
        letter("b", 287, 14)
        place((39, 17, 171, 153), 22, 25, 1.47)
        place((182, 17, 344, 151), 294, 25, 1.60)
        letter("c", 3, 246)
        letter("d", 281, 246)
        place((344, 17, 518.8, 145), 5, 252, 1.51)
        place((268, 462, 519, 583), 284, 267, 1.095)
        letter("e", 3, 456)
        place((0, 604, 519, 694.6), 1, 469, 1.083)
    svg = dest / "S21.svg"
    ET.ElementTree(root).write(svg, encoding="UTF-8", xml_declaration=True)
    native_view = [dx, dy, width, height]
    # Browser uses the installed Times New Roman and exports editable native PDF text/curves.
    scratch = dest / "render"
    scratch.mkdir(exist_ok=True)
    html = scratch / "art.html"
    serialized = ET.tostring(root, encoding="unicode")
    html.write_text(
        '<!doctype html><meta charset="utf-8"><style>@page{size:A4;margin:0}html,body{margin:0;padding:0}svg{display:block;-webkit-print-color-adjust:exact;print-color-adjust:exact}</style>'
        + serialized,
        encoding="utf8",
    )
    edge = (
        Path(os.environ.get("PROGRAMFILES(X86)", "C:/Program Files (x86)"))
        / "Microsoft/Edge/Application/msedge.exe"
    )
    if not edge.exists():
        import cairosvg

        cairosvg.svg2pdf(url=str(svg), write_to=str(dest / "S21.pdf"))
        return
    raw = scratch / "browser.pdf"
    raw.unlink(missing_ok=True)
    subprocess.run(
        [
            str(edge),
            "--headless=new",
            "--disable-gpu",
            "--no-pdf-header-footer",
            "--no-first-run",
            "--disable-extensions",
            "--disable-background-networking",
            "--user-data-dir=" + str(scratch / "browser_profile"),
            "--print-to-pdf=" + str(raw),
            html.as_uri(),
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        timeout=60,
        check=True,
    )
    err = None
    for k in range(150):
        try:
            rr = PdfReader(raw)
            if len(rr.pages) == 1:
                break
            raise ValueError(str(len(rr.pages)) + " pages")
        except Exception as e:
            err = e
            time.sleep(0.2)
    else:
        raise RuntimeError((n, err))
    p = rr.pages[0]
    assert len(rr.pages) == 1
    writer = PdfWriter()
    pg = writer.add_page(p)
    old = pg.raw_get("/Contents")
    xscale, yscale = A4[0] / float(pg.mediabox.width), A4[1] / float(pg.mediabox.height)
    prefix = DecodedStreamObject()
    prefix.set_data(f"q {xscale:.9f} 0 0 {yscale:.9f} 0 0 cm\n".encode())
    suffix = DecodedStreamObject()
    suffix.set_data(b"\nQ\n")
    middle = old.get_object()
    chunks = list(middle) if isinstance(middle, ArrayObject) else [old]
    pg[NameObject("/Contents")] = ArrayObject(
        [writer._add_object(prefix), *chunks, writer._add_object(suffix)]
    )
    pg.mediabox = RectangleObject([0, 0, *A4])
    pg.cropbox = RectangleObject([0, 0, *A4])
    final = dest / "S21.pdf"
    writer.add_metadata({"/Title": f"Supplementary Figure S{n}"})
    with final.open("wb") as f:
        writer.write(f)


removed_titles = [
    "49,879 cells · 9 donors",
    "50 paired cells / donor · 1,000 resamples · 7 donors",
    "7 paired donors · diamonds, donor mean",
    "8,181 RNA cells · 4,921 paired TCR",
    "9 matched donors · q = 0.011 for each program",
    "CD8 clonal architecture",
    "Depth-standardized CD8 repertoire",
    "Donor-resolved composition",
    "Expanded-clone functional programs",
    "Lipid-program localization",
    "T/NK–myeloid atlas",
]
if __name__ == "__main__":
    home = Path(__file__).resolve().parent
    dest = home / "output"
    build(23, dest / "S21_source/atlas_source.svg", dest)
