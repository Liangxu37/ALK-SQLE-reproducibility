"""Combine audited project vector art. Each source rectangle is in top-left PDF points."""

from pathlib import Path
import csv
import re
import pymupdf as pdf

HERE = Path(__file__).resolve().parent
import os
import subprocess


def font_file(bold):
    name = "timesbd.ttf" if bold else "times.ttf"
    candidates = [
        Path(os.environ.get("FIGURE_FONT_DIR", ".")) / name,
        Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts" / name,
    ]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    style = "Bold" if bold else "Regular"
    face, filename = subprocess.check_output(
        ["fc-match", "-f", "%{family}|%{file}", "Times New Roman:style=" + style],
        text=True,
    ).split("|", 1)
    if "Times New Roman" in face and Path(filename).is_file():
        return Path(filename)
    raise FileNotFoundError(
        "Set FIGURE_FONT_DIR to the directory containing times.ttf and timesbd.ttf."
    )


def text(page, x, y, value, size, bold=False, color=(0.13, 0.18, 0.20), alias=None):
    name = alias or ("TimesNewRomanB" if bold else "TimesNewRoman")
    file = font_file(bold)
    page.insert_text(
        (x, y), value, fontname=name, fontfile=str(file), fontsize=size, color=color
    )


def erase_letters(doc, names, first_two=False):
    page = doc[0]
    for b in page.get_text("dict")["blocks"]:
        for line in b.get("lines", []):
            for item in line["spans"]:
                if item["text"] in names and item["size"] >= 10:
                    box = pdf.Rect(item["bbox"])
                    if not first_two or box.y1 < 200:
                        page.add_redact_annot(box, fill=False, cross_out=False)
    page.apply_redactions(images=0, graphics=0, text=0)


def place(page, source, clip, x, y, scale=1):
    c = pdf.Rect(clip)
    r = pdf.Rect(x, y, x + c.width * scale, y + c.height * scale)
    # Remove off-panel objects so text extraction and accessibility follow the art.
    with pdf.open() as section:
        section.insert_pdf(source)
        section[0].clip_to_rect(c)
        page.show_pdf_page(r, section, 0, clip=c)


def rows(path):
    with (HERE / path).open(encoding="utf-8-sig") as table:
        return list(csv.DictReader(table))


sterol = {r["gene_key"] for r in rows("data/all_27_program_members.csv")}
overlap = rows("data/paired_487_gene_effects.csv")
assert {r["gene_key"] for r in overlap if r["gene_key"] in sterol} == {
    "ACAT2",
    "EBP",
    "LSS",
    "SQLE",
    "SREBF2",
}
assert len(sterol) == 27 and len(overlap) == 487

pathway = pdf.open(HERE / "intermediate/Figure_3.pdf")
screen = pdf.open(HERE / "Figure_4.pdf")
erase_letters(pathway, {"a", "b"}, True)
erase_letters(screen, {"a", "b", "c", "d", "e"})
# Reuse the project arrow geometry and apply the SQLE colour from the screen.
orange = (0.91, 0.47, 0.08)
pp = pathway[0]
pp.add_redact_annot(pdf.Rect(161, 74, 187, 85), fill=(1, 1, 1))
pp.apply_redactions(images=0, graphics=0, text=0)
text(pp, 161.99, 82, "SQLE", 9, True, orange)
pp.draw_line((151, 89), (194, 89), color=orange, width=1.6)
pp.draw_polyline(
    [(197, 89), (192.8, 90.65), (192.8, 87.35), (197, 89)],
    color=orange,
    fill=orange,
    width=0.1,
)

out = pdf.open()
p = out.new_page(width=542, height=610)
# Retain the endpoint word; the terminal cholesterol structure is dispensable here.
place(p, pathway, (17, 143, 422, 227), 25, 4)
place(p, pathway, (442, 195, 491, 207), 439, 36)
place(p, pathway, (0, 228, 525, 294), 8, 89)

# The two columns are labeled directly by gene set and screen count.
# Begin below the old group headings and align the ribbons with the scatter.
place(p, screen, (0, 38, 204, 196), 9, 179)
place(p, screen, (216, 12, 518, 196), 226, 169)

place(p, screen, (0, 217, 518, 374), 10, 355)

place(p, pathway, (0, 67, 398, 114), 8, 521)
place(p, pathway, (400, 67, 470, 114), 397, 517, 1.35)
place(p, pathway, (0, 114, 525, 129), 8, 584)
for letter, x, y in [
    ("a", 9, 16),
    ("b", 9, 175),
    ("c", 229, 175),
    ("d", 9, 360),
    ("e", 9, 532),
]:
    text(p, x, y, letter, 12.5, True, alias="TimesPanelLetter")

out.set_metadata(
    {
        "title": "SQLE links the drug-responsive sterol pathway to LDL uptake in hepatic cells"
    }
)
out.subset_fonts()
out.save(HERE / "revised.pdf", garbage=4, deflate=True)
out.close()
doc = pdf.open(HERE / "revised.pdf")
page = doc[0]
spans = [
    s
    for block in page.get_text("dict")["blocks"]
    for line in block.get("lines", [])
    for s in line["spans"]
]
assert [s["text"] for s in spans if s["size"] >= 12] == list("abcde")
assert not any(
    name in page.get_text()
    for name in ["Primary KO support", "Gene set", "5/27", "+2.84", "+0.62"]
)
svg = page.get_svg_image(text_as_path=False)
svg = re.sub(
    r'font-family="(?:[A-Z]{6}\+)?TimesNewRoman[^"]*"',
    'font-family="Times New Roman"',
    svg,
)
(HERE / "revised.svg").write_text(svg, encoding="utf-8")
page.get_pixmap(dpi=360, alpha=False).save(HERE / "revised.png")
page.get_pixmap(matrix=pdf.Matrix(1.6, 1.6), alpha=False).save(HERE / "preview.png")
