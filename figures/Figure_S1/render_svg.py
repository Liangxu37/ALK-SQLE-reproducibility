"""Export editable SVG artwork through librsvg and Cairo to a vector PDF."""

import ctypes as c
from pathlib import Path
import subprocess
import sys


def render(svg, width_mm, height_mm, preview, dpi=155):
    svg = Path(svg)
    output = svg.with_suffix(".pdf")
    width, height = width_mm / 25.4 * 72, height_mm / 25.4 * 72
    svg_lib, cairo = c.CDLL("librsvg-2.so.2"), c.CDLL("libcairo.so.2")

    def declare(lib, name, ret, *signature):
        func = getattr(lib, name)
        func.restype, func.argtypes = ret, list(signature)
        return func

    class Rectangle(c.Structure):
        _fields_ = [(k, c.c_double) for k in ("x", "y", "width", "height")]

    svg_init = declare(
        svg_lib, "rsvg_handle_new_from_file", c.c_void_p, c.c_char_p, c.c_void_p
    )
    paint = declare(
        svg_lib,
        "rsvg_handle_render_document",
        c.c_int,
        c.c_void_p,
        c.c_void_p,
        c.POINTER(Rectangle),
        c.c_void_p,
    )
    surface_init = declare(
        cairo,
        "cairo_pdf_surface_create",
        c.c_void_p,
        c.c_char_p,
        c.c_double,
        c.c_double,
    )
    cr_init = declare(cairo, "cairo_create", c.c_void_p, c.c_void_p)
    done = declare(cairo, "cairo_surface_finish", None, c.c_void_p)
    svg_handle, surface = svg_init(bytes(svg), None), surface_init(
        bytes(output), width, height
    )
    if not svg_handle or not paint(
        svg_handle, cr_init(surface), c.byref(Rectangle(0, 0, width, height)), None
    ):
        raise RuntimeError("SVG export failed")
    done(surface)
    subprocess.run(
        ["pdftoppm", "-r", str(dpi), "-singlefile", "-png", str(output), str(preview)],
        check=True,
    )


if __name__ == "__main__":
    render(sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4])
