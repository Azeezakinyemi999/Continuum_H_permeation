"""Poster 5 (continuum hub), figure H3: the defective-oxide flux sweep cropped to its plot, without its legend.

Source (unchanged): figures/continuum-model/Defective-oxide-on-perfect-metal/incoloy802/L3L6_temperature_3P_J.pdf
(Type 2, Incoloy 802, flux against 1000/T at 1e7, 1 and 1e-7 Pa, each point coloured by its limiting step).
On the poster the regime map beside it names the colours, so the legend under the plot is cut (user,
2026-12-01). The cut is the widest white band below the plot's bottom frame line: the gap between the x-axis
title and the legend. Found on a 600 dpi rendering, applied to the PDF with pdfcrop, so the crop stays vector.

    python poster/figures/scripts/crop_hub_flux.py
Writes poster/figures/hub/H3_flux_vs_T_defective_cropped.pdf and .png (600 dpi).
"""
import pathlib
import re
import subprocess
import tempfile

import numpy as np
from PIL import Image

HERE = pathlib.Path(__file__).resolve()
REPORT = HERE.parents[3]
SRC = REPORT / "figures/continuum-model/Defective-oxide-on-perfect-metal/incoloy802/L3L6_temperature_3P_J.pdf"
OUT = HERE.parents[1] / "hub" / "H3_flux_vs_T_defective_cropped"
DPI = 600

info = subprocess.run(["pdfinfo", str(SRC)], capture_output=True, text=True, check=True).stdout
W_bp, H_bp = map(float, re.search(r"Page size:\s+([\d.]+) x ([\d.]+)", info).groups())
with tempfile.TemporaryDirectory() as tmp:
    stem = pathlib.Path(tmp) / "page"
    subprocess.run(["pdftoppm", "-r", str(DPI), "-png", "-singlefile", str(SRC), str(stem)], check=True)
    im = np.asarray(Image.open(f"{stem}.png").convert("L"))
h, w = im.shape
ink = (im < 200).sum(axis=1)                             # dark pixels per row
frame_rows = np.flatnonzero(ink > 0.5 * w)               # rows of the long horizontal frame lines
bottom_frame = frame_rows.max()                          # the lowest is the bottom of the plot frame
white = ink == 0
best, run, start, cut = 0, 0, None, None                 # widest white band below the frame
for r in range(bottom_frame + 1, h):
    if white[r]:
        if run == 0:
            start = r
        run += 1
        if run > best:
            best, cut = run, start + run // 2
    else:
        run = 0
assert cut is not None and best > 0.003 * h, "no white band found below the plot"
lly = (h - cut) / DPI * 72                               # PDF points from the bottom
subprocess.run(["pdfcrop", "--bbox", f"0 {lly:.2f} {W_bp:.2f} {H_bp:.2f}", str(SRC), f"{OUT}.pdf"],
               check=True, capture_output=True)
subprocess.run(["pdftoppm", "-r", str(DPI), "-png", "-singlefile", f"{OUT}.pdf", str(OUT)], check=True)
print(f"cut at {cut / DPI * 25.4:.1f} mm from the top (white band {best / DPI * 25.4:.1f} mm); "
      f"cropped to {W_bp * 25.4 / 72:.1f} x {(H_bp - lly) * 25.4 / 72:.1f} mm -> {OUT}.pdf")
