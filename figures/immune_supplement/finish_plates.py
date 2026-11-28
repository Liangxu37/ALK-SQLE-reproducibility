"""Apply the submitted panel lettering, A4 placement and trim coordinates to the regenerated immune plates."""

import json
import re
import sys
from pathlib import Path
import pymupdf as pdf

root = Path(__file__).resolve().parent
out = root / "output"
layout = json.loads((root / "layout.json").read_text())
dest = out / "plates"
dest.mkdir(exist_ok=True)
for name in sys.argv[1:] or layout:
    g = layout[name]
    with pdf.open(out / (name + ".pdf")) as raw, pdf.open() as a4, pdf.open() as final:
        p = raw[0]
        if name in ("S13", "S14", "S15"):
            # These three published single-panel figures omit the d from the original multipanel layout.
            for xref in p.get_contents():
                source = raw.xref_stream(xref)
                new, count = re.subn(
                    rb"(11 0 0 -11 [0-9.]+ [0-9.]+ Tm\n/f-1-0 1 Tf\n)\(d\)Tj",
                    rb"\g<1>()Tj",
                    source,
                )
                if count:
                    raw.update_stream(xref, new)
            assert "d" not in (s.strip() for s in p.get_text().splitlines())
        a = a4.new_page(width=595.2755905511812, height=841.8897637795277)
        if name == "S21":
            a.show_pdf_page(a.rect, raw, 0, keep_proportion=False)
        else:
            scale = min(
                (a.rect.width - 24) / p.rect.width, (a.rect.height - 24) / p.rect.height
            )
            dx = (a.rect.width - p.rect.width * scale) / 2
            dy = (a.rect.height - p.rect.height * scale) / 2
            a.show_pdf_page(
                pdf.Rect(dx, dy, a.rect.width - dx, a.rect.height - dy), raw, 0
            )
        f = final.new_page(width=g["size"][0], height=g["size"][1])
        f.show_pdf_page(f.rect, a4, 0, clip=pdf.Rect(g["clip"]), keep_proportion=False)
        final.save(dest / (name + ".pdf"), deflate=True, garbage=4)
