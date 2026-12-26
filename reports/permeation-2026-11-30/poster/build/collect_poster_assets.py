"""Collect every data figure the five posters use into poster/build/assets/<ID>.png, at print resolution,
with its paper size, for build_posters.js.

Each figure is placed on the poster at a set scale of its paper size (1.4x, or 1.6x for the coverage pair),
so the PNG must hold at least 300 dpi at that printed size. A figure whose own 600 dpi PNG exists is copied;
any other is rendered from its PDF with pdftoppm at 600 dpi (375 dpi at 1.6x). The paper size (mm) comes
from the PDF page, and the PNG's aspect ratio is checked against it.

Writes poster/build/assets/<ID>.png and poster/build/assets/assets.json {ID: {png, w_mm, h_mm, dpi}}.

    python poster/build/collect_poster_assets.py
"""
import json
import pathlib
import re
import shutil
import subprocess

from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
REPORT = HERE.parents[1]
RF = REPORT / "figures"                       # the report's figures
PF = REPORT / "poster" / "figures"            # the posters' new figures
OUT = HERE / "assets"
CM = RF / "continuum-model"

SOURCES = {
    # poster 4, microkinetic
    "M3": RF / "microkinetic-model" / "arrhenius_per_area_A.pdf",
    "M5_H2only": RF / "microkinetic-model" / "sweep_coverages_H2_only.pdf",
    "M5_Case2": RF / "microkinetic-model" / "sweep_coverages_Case_2.pdf",
    "M7": PF / "microkinetic" / "M7_Ea-app_bars.pdf",
    "M8": PF / "microkinetic" / "M8_slowdown_bars.pdf",
    # posters 1 and 2, continuum
    "C3_T1": CM / "regime-maps" / "incoloy802" / "L2b_regime_map.pdf",
    "C3_T2": CM / "regime-maps" / "incoloy802" / "L2bL6_regime_map.pdf",
    "C4_T1": CM / "regime-maps" / "incoloy802" / "L3_regime_map.pdf",
    "C4_T2": CM / "regime-maps" / "incoloy802" / "L3L6_regime_map.pdf",
    "C5_T1": CM / "perfect-oxide-on-perfect-metal" / "incoloy802" / "L2b_pressure_3T_J.pdf",
    "C5_T2": CM / "perfect-oxide-on-perfect-metal" / "incoloy802" / "L2bL6_pressure_3T_J.pdf",
    "C7": CM / "pinhole-literature" / "model" / "incoloy802_L3_pinholes_pressure_type1.pdf",
    "C8": CM / "rohrig-check" / "rohrig_exponent_masui.pdf",
    "C9": CM / "rohrig-check" / "rohrig_flux_masui.pdf",
    "C10a": PF / "continuum" / "C10a_SA-oxide.pdf",
    "C11": CM / "Defective-oxide-on-perfect-metal" / "incoloy802" / "L3_pinholes_3P_J.pdf",
    "C12_perfect": CM / "perfect-oxide-on-perfect-metal" / "incoloy802" / "L2b_oxide-thickness_3P_J.pdf",
    "C12_defect": CM / "Defective-oxide-on-perfect-metal" / "incoloy802" / "L3_oxide-thickness_3P_J.pdf",
    "C13": PF / "continuum" / "C13_sketch_slopes.pdf",
    # poster 3, atomistic
    "T6": RF / "Atomistics-model" / "Ni" / "Ni_diffusivity_vs_literature_600-1200K.pdf",
    # poster 5, continuum hub (2026-12-01); its regime map is C4_T2 and its Rohrig figure C8, as above
    "H1": RF / "schematics" / "Fig1a-Wall-cross-section.pdf",
    "H2": PF / "hub" / "H2_type2_strip.pdf",
    "H3": PF / "hub" / "H3_flux_vs_T_defective_cropped.pdf",
    "H7": PF / "hub" / "H7_SA_type2_1073K.pdf",
    "H8": RF / "Atomistics-model" / "Incoloy800" / "Incoloy800_bestsqs_diffusivity_vs_literature.pdf",
    "H9": PF / "hub" / "H9_slowdown_CO_CH4_H2O.pdf",
}
RENDER_DPI = 600
MIN_DPI = 590          # a sibling PNG at or above this is used as it is


def page_mm(pdf):
    out = subprocess.run(["pdfinfo", str(pdf)], capture_output=True, text=True, check=True).stdout
    w, h = map(float, re.search(r"Page size:\s+([\d.]+) x ([\d.]+)", out).groups())
    return w * 25.4 / 72, h * 25.4 / 72


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    manifest = {}
    for fid, pdf in SOURCES.items():
        assert pdf.exists(), pdf
        w_mm, h_mm = page_mm(pdf)
        dest = OUT / f"{fid}.png"
        sibling = pdf.with_suffix(".png")
        if sibling.exists() and Image.open(sibling).width / (w_mm / 25.4) >= MIN_DPI:
            shutil.copyfile(sibling, dest)
        else:
            subprocess.run(["pdftoppm", "-r", str(RENDER_DPI), "-png", "-singlefile", str(pdf), str(dest.with_suffix(""))],
                           check=True, capture_output=True)
        im = Image.open(dest)
        dpi = im.width / (w_mm / 25.4)
        assert abs(im.width / im.height - w_mm / h_mm) < 0.01 * w_mm / h_mm, (fid, im.size, w_mm, h_mm)
        manifest[fid] = dict(png=dest.name, w_mm=round(w_mm, 2), h_mm=round(h_mm, 2), dpi=round(dpi))
        print(f"{fid:12s} {w_mm:5.0f} x {h_mm:4.0f} mm  {im.width} x {im.height} px  {dpi:.0f} dpi  <- {pdf.relative_to(REPORT)}")
    (OUT / "assets.json").write_text(json.dumps(manifest, indent=1))


if __name__ == "__main__":
    main()
