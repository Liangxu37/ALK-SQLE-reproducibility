"""Assemble the four vector panels of CRM Supplementary Figure S3."""

from pathlib import Path
import pymupdf as pdf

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


folder = Path(__file__).resolve().parent
with (
    pdf.open(folder / "sources/S3ab.pdf") as pathway,
    pdf.open(folder / "sources/SQLE_exposure.pdf") as expression,
    pdf.open() as result,
):
    width = expression[0].rect.width
    upper_height = width * pathway[0].rect.height / pathway[0].rect.width
    lower_top = upper_height + 11
    page = result.new_page(width=width, height=lower_top + expression[0].rect.height)
    page.show_pdf_page(pdf.Rect(0, 0, width, upper_height), pathway, 0)
    page.show_pdf_page(pdf.Rect(0, lower_top, width, page.rect.height), expression, 0)
    for label, x in [("c", 3.4023), ("d", 218.2695)]:
        page.insert_text(
            (x, lower_top + 13.7168),
            label,
            fontsize=8 * width / 502,
            fontfile=str(font_file(True)),
            fontname="TimesNewRomanBold",
            color=(36 / 255, 56 / 255, 60 / 255),
        )
    result.set_metadata(
        {
            "title": "Supplementary Figure S3. Exposure duration and condition-specific pathway responses in hepatic and tumor-cell models"
        }
    )
    result.subset_fonts()
    result.save(folder / "S3_art.pdf", garbage=4, deflate=True)
