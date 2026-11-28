# Supplementary Figures S13–S18, S20 and S21

The input tables contain lipid program scores, knockout-independent immune contrasts, donor-level T-cell receptor summaries and cell coordinates. All eight plates are regenerated from numerical data. R 4.1.2, ggplot2 3.3.5, data.table 1.14.2, ComplexHeatmap 2.10.0 and patchwork 1.1.1 were used for verification.

Run the following commands from this directory with Times New Roman available to fontconfig and Cairo.

```sh
Rscript render.R .
Rscript render_S21.R .
python compose_S21.py
python finish_plates.py
```

Python dependencies for assembly are lxml, pypdf, reportlab, Pillow, pypdfium2 and PyMuPDF. The Windows build uses Edge for the S21 PDF. Other platforms use CairoSVG for that conversion. The submitted-size single-page PDFs are written to `output/plates/`. Source R graphics, including SVG where generated, are in `output/`.
