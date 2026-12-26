"""Slide 19 ("The weakest inputs are the surface kinetics: most are borrowed from 316 steel").

Arrhenius plot of the H2 dissociation rate constant k_diss (mol m^-2 s^-1 Pa^-1):
  - the inputs of the continuum model, computed by its own code (get_surface_kinetics_from_config for the metal
    surface, get_all_properties for the oxide surface) for each study, over the model's range (573-1273 K):
      metal surface of Incoloy 802 and Hastelloy N (the same law, borrowed from Grant et al. 1988, 316 steel),
      metal surface of 316L (its own, Guo et al. 2025), oxide surface (borrowed, the same for all three);
    an input is solid over the range its source measured and dashed where the model extrapolates it;
  - the measurements on Incoloy 800 itself, clean and oxidised (Esteban et al. 2002), from the curated
    Ni_hydrogen/models/plots/literature_dissociation.json, over their own range.
Drawn at slide size (260 x 140 mm, 16:9 slide), text 17-20 pt. Writes <out>.pdf/.png/_notes.txt (speaker notes
with every number, computed here).

Usage: python slide19_surface_kinetics.py <repo> <literature_dissociation.json> <out stem>
"""
import json, os, subprocess, sys
import numpy as np

R = 8.314
if sys.argv[1] == "--inputs":                         # one study's surface kinetics, as JSON (subprocess)
    import contextlib, io
    sys.path.insert(0, sys.argv[2])
    with contextlib.redirect_stdout(io.StringIO()):
        from calculations.config.model_config import METALS, CONDITIONS, build_simulation_config, get_surface_kinetics_from_config
        from calculations.surface_kinetics import get_all_properties
        SIM = build_simulation_config()
        T = np.linspace(*CONDITIONS["T_range"], 81)
        km = [get_surface_kinetics_from_config(SIM["metal_name"], float(t), METALS)["k_diss"] for t in T]
        ko = [get_all_properties(SIM["oxide_name"], SIM["metal_name"], float(t))["k_diss"] for t in T]
    sk = METALS[SIM["metal_name"]]["surface_kinetics"]
    print(json.dumps(dict(T=T.tolist(), k_metal=km, k_oxide=ko, ref=str(sk.get("reference", ""))[:60])))
    sys.exit(0)

repo, lit_json, out = sys.argv[1:4]
sys.path.insert(0, repo)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from calculations.research_style import use_research_style, save, check_figure, MM, COLOURS, OUTLINE_PT, CURVE_PT, ANNOT_PT
from calculations import house_style as hs

STUDIES = {"incoloy802": "incoloy802_cr2o3", "hastelloyN": "Fuerst_et_al_2024", "ss316L": "Guo_etal_2025"}
inp = {}
for key, folder in STUDIES.items():
    env = {**os.environ, "PERMEATION_STUDY": os.path.join(repo, folder, "study_config.py")}
    run = subprocess.run([sys.executable, __file__, "--inputs", repo], env=env, capture_output=True, text=True, check=True)
    inp[key] = json.loads([l for l in run.stdout.splitlines() if l.startswith("{")][-1])
T = np.array(inp["incoloy802"]["T"])
assert np.allclose(inp["incoloy802"]["k_metal"], inp["hastelloyN"]["k_metal"]), "Incoloy 802 and Hastelloy N should share the borrowed law"
assert np.allclose(inp["incoloy802"]["k_oxide"], inp["ss316L"]["k_oxide"]), "the oxide surface should be the same for all three"
k_borrowed, k_316L, k_oxide = (np.array(inp["incoloy802"]["k_metal"]), np.array(inp["ss316L"]["k_metal"]),
                               np.array(inp["incoloy802"]["k_oxide"]))

lit = json.load(open(lit_json))
def law(e):
    return lambda TK: e["kd0"] * np.exp(-e["Ed"] * 1e3 / (R * np.asarray(TK, float)))
grant = [e for e in lit["316 SS"] if e["label"].startswith("Grant")][0]          # the borrowed law's source
guo = [e for e in lit["316L SS"] if e["label"].startswith("Guo")][0]
est_c = [e for e in lit["Incoloy 800"] if "clean" in e["label"]][0]
est_o = [e for e in lit["Incoloy 800"] if "oxidized" in e["label"]][0]
for e, k in ((grant, k_borrowed), (guo, k_316L)):                               # the inputs are these laws
    assert np.allclose(law(e)(T), k, rtol=0.03), e["label"]
rng = lambda e: (e["T_C"][0] + 273.15, e["T_C"][1] + 273.15)

# ---------------------------------------------------------------- figure
use_research_style()
fig, ax = plt.subplots(figsize=(260 * MM, 140 * MM), layout="constrained")
P_, G_, GR = COLOURS["purple"], COLOURS["green"], hs.GREY
x = 1000 / T


def split(ax, x, y, lo, hi, **kw):
    """Solid inside the source's measured range [lo, hi] (K), dashed outside."""
    Tk = 1000 / x
    ins = (Tk >= lo - 1e-9) & (Tk <= hi + 1e-9)
    ax.plot(x[~ins], y[~ins], ls=(0, (5, 3)), **kw)
    for seg in np.split(np.arange(len(x)), np.nonzero(np.diff(ins.astype(int)))[0] + 1):
        if ins[seg[0]]:
            ax.plot(x[seg], y[seg], ls="-", **kw)


split(ax, x, k_borrowed, *rng(grant), color=P_, lw=OUTLINE_PT, zorder=5)
split(ax, x, k_316L, *rng(guo), color=P_, lw=CURVE_PT, marker="s", ms=9, mfc="white", mew=2, markevery=10, zorder=5)
ax.plot(x, k_oxide, color=G_, lw=CURVE_PT, ls=(0, (5, 3)), zorder=4)        # its source range is not in the file
for e, mk, ls in ((est_c, "o", "-"), (est_o, "^", "-")):
    Tk = np.linspace(*rng(e), 40)
    ax.plot(1000 / Tk, law(e)(Tk), color=GR, lw=CURVE_PT, ls=ls, marker=mk, ms=9, mfc="white", mew=2, markevery=13, zorder=3)
ax.set_yscale("log")
xs = np.r_[x, 1000 / np.array(rng(est_c))]
ax.set_xlim(xs.min() - 0.05, xs.max() + 0.05)
ys = np.r_[k_borrowed, k_316L, k_oxide, law(est_c)(np.array(rng(est_c))), law(est_o)(np.array(rng(est_o)))]
ax.set_ylim(10 ** np.floor(np.log10(ys.min())), 10 ** np.ceil(np.log10(ys.max())))
hs.log_ticks(ax.yaxis, *ax.get_ylim())
ax.set_xlabel(r"1000/$T$ (K$^{-1}$)")
ax.set_ylabel(r"$k_\mathrm{diss}$ (mol m$^{-2}$ s$^{-1}$ Pa$^{-1}$)")
top = hs.celsius_top_axis(ax); hs.set_celsius_ticks(ax, top); top.tick_params(axis="x", direction="in", which="both")

# the gap at 873 K between the borrowed law and 316L's own
T0 = 873.0
kb0, k30 = float(np.interp(T0, T, k_borrowed)), float(np.interp(T0, T, k_316L))
ax.annotate("", xy=(1000 / T0, k30), xytext=(1000 / T0, kb0),
            arrowprops=dict(arrowstyle="<->", color="black", lw=2.2, shrinkA=2, shrinkB=2), zorder=6)
ax.text(1000 / T0 - 0.025, np.sqrt(kb0 * k30) * 6, f"×{kb0 / k30:,.0f}\nat {T0:.0f} K", fontsize=ANNOT_PT,
        fontweight="bold", va="center", ha="right", color="black", zorder=7)

# key to the right of the plot (a wide slide has room there; six series do not fit as direct labels)
from matplotlib.lines import Line2D
H = [Line2D([], [], color=P_, lw=OUTLINE_PT),
     Line2D([], [], color=P_, lw=CURVE_PT, marker="s", ms=9, mfc="white", mew=2),
     Line2D([], [], color=G_, lw=CURVE_PT, ls=(0, (5, 3))),
     Line2D([], [], color=GR, lw=CURVE_PT, marker="o", ms=9, mfc="white", mew=2),
     Line2D([], [], color=GR, lw=CURVE_PT, marker="^", ms=9, mfc="white", mew=2),
     Line2D([], [], color="black", lw=CURVE_PT, ls=(0, (5, 3)))]
L = ["Borrowed from 316 steel:\nmetal surface", "316L's own:\nmetal surface", "Borrowed from 316 steel:\noxide surface",
     "Incoloy 800 measured,\nclean", "Incoloy 800 measured,\noxidised", "Dashed: extrapolated beyond\nthe source's range"]
leg = fig.legend(H, L, loc="outside right center", frameon=False, fontsize=ANNOT_PT, handlelength=2.4, labelspacing=0.9)
for t, c in zip(leg.get_texts(), [P_, P_, G_, "black", "black", "black"]):
    t.set_color(c); t.set_fontweight("bold")
for line in ax.get_lines():
    xd, yd = np.asarray(line.get_xdata(), float), np.asarray(line.get_ydata(), float)
    if xd.size:
        assert hs.points_outside(ax, xd, yd) == 0
for p in check_figure(fig):
    print("check_figure:", p)
save(fig, out)

# ---------------------------------------------------------------- speaker notes (numbers from the code)
r = k_borrowed / k_316L
T7 = 700.0
E_of = lambda k: -R * np.polyfit(1 / T, np.log(k), 1)[0] / 1e3          # the model's own activation energy
notes = [
    f"k_diss of the continuum inputs over {T[0]:.0f}-{T[-1]:.0f} K (the model's range).",
    f"Borrowed metal-surface law (Grant et al. 1988, ion-beam-cleaned 316 steel, measured {grant['T_C'][0]}-{grant['T_C'][1]} C): "
    f"used for Incoloy 802 and Hastelloy N; {E_of(k_borrowed):.1f} kJ/mol in the model.",
    f"316L's own (Guo et al. 2025, measured {guo['T_C'][0]}-{guo['T_C'][1]} C): {E_of(k_316L):.1f} kJ/mol in the model. "
    f"Borrowed / 316L = {r.min():,.0f}-{r.max():,.0f} over {T[0]:.0f}-{T[-1]:.0f} K; {kb0 / k30:,.0f} at {T0:.0f} K.",
    f"At {T7:.0f} K the borrowed law is {float(np.interp(T7, T, k_borrowed)) / law(est_c)(T7):.0f} times the clean Incoloy 800 "
    f"measurement and {float(np.interp(T7, T, k_borrowed)) / law(est_o)(T7):.2g} times the oxidised one (Esteban et al. 2002, "
    f"{est_c['T_C'][0]}-{est_c['T_C'][1]} C).",
    f"Oxide-surface law: the same for all three metals (borrowed, Grant et al. 1988); drawn dashed: its measured range is not "
    f"recorded with it. Equilibrium constants K_eq of the borrowed laws are placeholders.",
]
open(out + "_notes.txt", "w").write("\n".join(notes) + "\n")
print("\n".join(notes))
