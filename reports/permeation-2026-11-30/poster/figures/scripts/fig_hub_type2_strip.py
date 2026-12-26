"""Poster 5 (continuum hub), figure H2: the Type 2 model on its own, for the Method panel.

The "(b) Type 2 model" strip of the report schematic Fig. 2 (figures/schematics/Fig2-Types-of-continuum-model),
without its title and subtitle (the panel heading and text carry them): upstream gas | oxide | metal |
downstream, H2 splitting on the oxide surface at a finite rate (red line), H atoms in the oxide and the metal,
and the three laws under the wall; key below.

The drawing code is not copied: this script runs figures/schematics/scripts/draw_schematics.py without its
last line (the call that writes the four report figures) and uses its strip(), canvas(), centred_legend() and
check(), so the strip stays identical to the report figure. That script is read, not changed.

    python poster/figures/scripts/fig_hub_type2_strip.py <model repo>
Writes poster/figures/hub/H2_type2_strip.pdf and .png (600 dpi), 180 mm wide.
"""
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve()
REPORT = HERE.parents[3]
SCHEMATICS = REPORT / "figures" / "schematics" / "scripts" / "draw_schematics.py"
if len(sys.argv) != 2:
    sys.exit(__doc__)
REPO = pathlib.Path(sys.argv[1]).resolve()               # the model repository (Continuum_H_permeation)
OUT = HERE.parents[1] / "hub"
NAME = "H2_type2_strip"

source = SCHEMATICS.read_text().rstrip().splitlines()
assert source[-1].strip() == "fig1a(); fig1b(); fig2(); fig3()", "draw_schematics.py ends differently than expected"
sys.argv = [str(SCHEMATICS), str(REPO), str(OUT)]            # the repository and output folder it reads at import
ns = {"__name__": "draw_schematics", "__file__": str(SCHEMATICS)}
exec(compile("\n".join(source[:-1]) + "\n", str(SCHEMATICS), "exec"), ns)

H = 70                                       # column labels near the top, laws and key below the wall
top = H + 13.5                               # strip() puts the column labels at top - 17.5
fig, ax = ns["canvas"](H)
ns["strip"](ax, top, "", "", False)          # Type 2; no title or subtitle on the poster
ns["centred_legend"](ax, 6, [("h2", r"H$_2$ molecule"), ("atom", "H atom"), ("red", r"Where H$_2$ dissociates")])
ns["check"](fig, NAME)
ns["rs"].save(fig, str(OUT / NAME))
print("wrote", OUT / f"{NAME}.pdf")
