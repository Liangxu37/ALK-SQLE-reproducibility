"""Set the exact PDF media box; R/Cairo floors it to whole points. No drawing commands change."""

import sys
from pathlib import Path
import pymupdf

n = int(sys.argv[1])
pdf = Path(sys.argv[2])
with pymupdf.open(pdf) as d:
    width, height = 183 * 72 / 25.4, (181 if n == 5 else 180) * 72 / 25.4
    if abs(d[0].rect.width - width) > 0.001:
        before = d[0].read_contents()
        assert 0 <= width - d[0].rect.width < 1 and 0 <= height - d[0].rect.height < 1
        d[0].set_mediabox(pymupdf.Rect(0, 0, width, height))
        assert d[0].read_contents() == before
        d.saveIncr()
