"""Keep independently positioned Cairo labels in separate editable PDF text objects."""

from pathlib import Path
import re
import pymupdf as f

here = Path(__file__).resolve().parent
path = here / "opening.pdf"
doc = f.open(path)
page = doc[0]
source = page.read_contents()
(here / "raw_cairo.pdf").write_bytes(path.read_bytes())
number = rb"[-+.0-9]+"
command = re.compile(rb"^((?:" + number + rb" ){1,5}" + number + rb") (Tm|Td)$", re.M)


def rewrite(match):
    matrix = None

    def isolate(op):
        nonlocal matrix
        values = [float(v) for v in op[1].split()]
        active = matrix is not None
        if op[2] == b"Tm":
            matrix = values
        else:
            a, b, c, d, e, g = matrix
            x, y = values
            matrix = [a, b, c, d, e + a * x + c * y, g + b * x + d * y]
        pos = " ".join(f"{v:.10f}" for v in matrix).encode() + b" Tm"
        return (b"ET\nBT\n" if active else b"") + pos

    return b"BT\n" + command.sub(isolate, match[1]) + b"\nET"


dest = re.sub(rb"(?<!\S)BT\s(.*?)\sET(?=\s)", rewrite, source, flags=re.S)
assert len(page.get_contents()) == 1
doc.update_stream(page.get_contents()[0], dest)
out = here / "isolated.pdf"
doc.save(out, garbage=3, deflate=True)
doc.close()
from PIL import ImageChops, ImageStat

with f.open(out) as different, f.open(path) as original:
    for zoom in (1, 2):
        mat = f.Matrix(zoom, zoom)
        diff = ImageChops.difference(
            original[0].get_pixmap(matrix=mat).pil_image(),
            different[0].get_pixmap(matrix=mat).pil_image(),
        )
        assert max(ImageStat.Stat(diff).mean) < 0.015, ImageStat.Stat(diff).mean
    assert "".join(different[0].get_text().split()) == "".join(
        original[0].get_text().split()
    )
out.replace(path)
