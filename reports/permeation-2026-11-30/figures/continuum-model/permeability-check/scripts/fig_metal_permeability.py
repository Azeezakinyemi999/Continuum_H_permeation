"""The metal permeabilities the continuum model uses (Phi = D K_s, the Level 1 input), against published
permeability laws, one figure per metal; and a table of input / published at the middle of each law's
own temperature range.

Input laws: computed by the continuum code itself (calculations.oxide_permeation.get_metal_properties_at_T)
for each study's study_config.py, over the model's temperature range (CONDITIONS['T_range']); drawn solid
over the range of the source the input comes from (the metal's 'temperature_range') and dashed where the
model extrapolates it.
Published laws: Ni_hydrogen/models/plots/literature_permeability.json (curated by the user) and
literature_extra.json beside this script (laws read from JAERI-Tech 2002-090 Table 2.1 and Schmidt et al.
1985 Table 2). Each is drawn only over its own measured range, not corrected for isotope; an INL 2020
copy of a study that is also listed from Fuerst et al. 2024 Table 3 is not drawn twice.

Writes <outdir>/<metal>_permeability.pdf/.png/_caption.tex and <outdir>/permeability_check_table.tex.

Usage: python fig_metal_permeability.py <repo> <literature_permeability.json> <literature_extra.json> <outdir>
       python fig_metal_permeability.py --law <repo>      (internal: one study's input law, as JSON;
                                                           the study comes from PERMEATION_STUDY)
"""
import json
import os
import subprocess
import sys

import numpy as np

R = 8.314

# ---------------------------------------------------------------- one study's input law (subprocess)
if sys.argv[1] == "--law":
    import contextlib, io
    sys.path.insert(0, sys.argv[2])
    with contextlib.redirect_stdout(io.StringIO()):            # the config prints which study it loads
        from calculations.config.model_config import CONDITIONS, METALS, build_simulation_config
        from calculations.oxide_permeation import get_metal_properties_at_T
        name = build_simulation_config()["metal_name"]
        T = np.linspace(*CONDITIONS["T_range"], 141)
        phi = []
        for t in T:
            p = get_metal_properties_at_T(name, float(t))           # prints a warning when it extrapolates
            phi.append(p["D_metal"] * p["K_s_metal"])
    md = METALS[name]
    print(json.dumps(dict(metal=name, T=T.tolist(), phi=phi, T_range=list(CONDITIONS["T_range"]),
                          source_range=md.get("temperature_range"),
                          params={k: md[k] for k in ("T_ref", "D_ref", "E_D", "K_s_ref", "H_s")})))
    sys.exit(0)

repo, curated_json, extra_json, outdir = sys.argv[1:5]
sys.path.insert(0, repo)
import matplotlib
matplotlib.use("Agg")
from matplotlib.lines import Line2D
from calculations.research_style import save, check_figure, CURVE_PT, OUTLINE_PT
from calculations import house_style as hs

STUDIES = [  # (file stem, study folder, alloy in the report, keys in the literature files)
    ("hastelloyN", "Fuerst_et_al_2024", "Hastelloy N", ["Hastelloy N"]),
    ("ss316L", "Guo_etal_2025", "316L", ["316L SS"]),
    ("incoloy802", "incoloy802_cr2o3", "Incoloy 802", ["Incoloy 802", "Incoloy 800"]),
]
SOURCE = {"hastelloyN": "Fuerst et al. (2024), hydrogen", "ss316L": "Guo et al. (2025), deuterium",
          "incoloy802": "Schmidt et al. (1985), tritium, times $\\sqrt{3}$"}
#: the published law each input is built from (key, label): its measured range is where the input is not
#: extrapolated. Taken from the law, not from the metal's 'temperature_range' in study_config.py, because
#: Fuerst_et_al_2024/study_config.py carries Incoloy 802's [1023, 1223] K there (Fuerst measured 500-700 C).
SOURCE_LAW = {"hastelloyN": ("Hastelloy N", "Fuerst et al., 2024"), "ss316L": ("316L SS", "Guo et al., 2025\u2020"),
              "incoloy802": ("Incoloy 802", "Schmidt et al., 1985*")}
ISO_LS = {"H2": "-", "D2": (0, (5, 3)), "T2": (0, (1.2, 2.2))}
MARKERS = ["o", "s", "^", "D", "v", "P", "X"]
GREY = hs.GREY
INL = " (INL 2020)"

curated, extra = json.load(open(curated_json)), json.load(open(extra_json))


def base(label):
    return label.replace(INL, "").rstrip("\u2020*").strip()


def laws_for(keys):
    """The laws to draw for one metal, with the alloy each was measured on and why any is left out."""
    out, skipped = [], []
    for key in keys:
        entries = [(e, "curated") for e in curated.get(key, [])] + [(e, "extra") for e in extra.get(key, [])]
        for e, src in entries:
            if e.get("exclude"):
                skipped.append((e["label"], key, e["exclude"])); continue
            rng = e.get("T_C") or ([t - 273.15 for t in e["T_K"]] if e.get("T_K") else None)
            if not rng:
                skipped.append((e["label"], key, "no temperature range recorded")); continue
            twin = [o for o, s in entries if o is not e and INL not in o["label"] and base(o["label"]) == base(e["label"])
                    and (o.get("T_C") or o.get("T_K"))]
            if INL in e["label"] and twin:
                skipped.append((e["label"], key, f"the same study as {twin[0]['label']} (Fuerst et al. 2024, Table 3)")); continue
            assert e.get("Phi0_units", "mol/(m s Pa^0.5)") == "mol/(m s Pa^0.5)", e["label"]
            out.append(dict(label=e["label"], alloy=key, iso=e.get("isotope", "H2"), Phi0=float(e["Phi0"]),
                            Ep=float(e["Ep"]), T_C=[float(rng[0]), float(rng[1])], src=src))
    return out, skipped


def law(Phi0, Ep, T):
    return Phi0 * np.exp(-Ep * 1e3 / (R * np.asarray(T, float)))


# ---------------------------------------------------------------- the data
data = {}
for stem, study, alloy, keys in STUDIES:
    env = {**os.environ, "PERMEATION_STUDY": os.path.join(repo, study, "study_config.py")}
    run = subprocess.run([sys.executable, __file__, "--law", repo], env=env, capture_output=True, text=True, check=True)
    inp = json.loads([ln for ln in run.stdout.splitlines() if ln.startswith("{")][-1])
    T, phi = np.array(inp["T"]), np.array(inp["phi"])
    slope, icpt = np.polyfit(1 / T, np.log(phi), 1)               # the input is exactly Arrhenius
    inp.update(Qp=-slope * R / 1e3, Phi0=float(np.exp(icpt)))
    assert np.allclose(law(inp["Phi0"], inp["Qp"], T), phi, rtol=1e-9), "input law is not Arrhenius"
    lits, skipped = laws_for(keys)
    key, lab = SOURCE_LAW[stem]
    src = [L for L in lits if L["alloy"] == key and L["label"] == lab]
    assert len(src) == 1, (stem, "source law not found")
    inp["config_range"] = inp["source_range"]
    inp["source_range"] = [t + 273.15 for t in src[0]["T_C"]]
    if inp["config_range"] and not np.allclose(inp["config_range"], inp["source_range"], atol=6):
        print(f"{stem}: study_config temperature_range {inp['config_range']} K differs from the source law's "
              f"{[round(t, 1) for t in inp['source_range']]} K")
    data[stem] = dict(alloy=alloy, input=inp, laws=lits, skipped=skipped)

# shared axes: every drawn point of every metal
allx, ally = [], []
for d in data.values():
    allx += list(1000 / np.array(d["input"]["T"])); ally += list(d["input"]["phi"])
    for L in d["laws"]:
        Tk = np.array(L["T_C"]) + 273.15
        allx += list(1000 / Tk); ally += list(law(L["Phi0"], L["Ep"], Tk))
XLIM = (min(allx) - 0.06, max(allx) + 0.06)
YLIM = (10 ** np.floor(np.log10(min(ally)) - 0.2), 10 ** np.ceil(np.log10(max(ally)) + 0.2))

# ---------------------------------------------------------------- the figures
rows = []
for stem, d in data.items():
    inp = d["input"]
    T = np.array(inp["T"]); x = 1000 / T; phi = np.array(inp["phi"])
    lo, hi = inp["source_range"]
    inside = (T >= lo - 1e-9) & (T <= hi + 1e-9)
    fig, ax = hs.new_figure()
    handles, labels = [], []
    for k, L in enumerate(d["laws"]):
        Tk = np.linspace(L["T_C"][0], L["T_C"][1], 40) + 273.15
        kw = dict(color=GREY, ls=ISO_LS[L["iso"]], lw=CURVE_PT, marker=MARKERS[k % len(MARKERS)], ms=10,
                  mfc="white", mec=GREY, mew=2.0)
        if L["T_C"][0] == L["T_C"][1]:                              # one temperature: a point
            ax.plot(1000 / Tk[:1], law(L["Phi0"], L["Ep"], Tk[:1]), ls="none", zorder=3,
                    **{k_: v for k_, v in kw.items() if k_ not in ("ls", "lw")})
        else:
            ax.plot(1000 / Tk, law(L["Phi0"], L["Ep"], Tk), zorder=3, markevery=[0, 19, 39], **kw)
        name = L["label"].replace(INL, "") + ({"Incoloy 800": " (800)", "Incoloy 802": " (802)"}.get(L["alloy"], "")
                                              if stem == "incoloy802" else "")
        handles.append(Line2D([], [], **kw)); labels.append(name)
        # input / published at the middle (in 1/T) of the law's own range
        Tm = 2 / (1 / (L["T_C"][0] + 273.15) + 1 / (L["T_C"][1] + 273.15))
        rows.append(dict(metal=d["alloy"], label=name, iso=L["iso"], T_C=L["T_C"], Ep=L["Ep"], Tm=Tm,
                         ratio=float(law(inp["Phi0"], inp["Qp"], Tm) / law(L["Phi0"], L["Ep"], Tm)),
                         extrapolated=not (lo - 1e-6 <= Tm <= hi + 1e-6)))
    ax.plot(x[~inside], phi[~inside], color="black", lw=OUTLINE_PT, ls=(0, (4, 2)), zorder=5)
    ax.plot(x[inside], phi[inside], color="black", lw=OUTLINE_PT, ls="-", zorder=6)
    handles = [Line2D([], [], color="black", lw=OUTLINE_PT), Line2D([], [], color="black", lw=OUTLINE_PT, ls=(0, (4, 2)))] + handles
    labels = ["Model input", "Input, extrapolated"] + labels
    ax.set_yscale("log")
    ax.set_xlim(*XLIM); ax.set_ylim(*YLIM)
    hs.log_ticks(ax.yaxis, *YLIM)
    ax.set_xlabel(r"1000/$T$ (K$^{-1}$)")
    ax.set_ylabel(r"Permeability $\Phi$ (mol m$^{-1}$ s$^{-1}$ Pa$^{-1/2}$)")
    top = hs.celsius_top_axis(ax)
    hs.set_celsius_ticks(ax, top)
    top.tick_params(axis="x", direction="in", which="both")
    for line in ax.get_lines():
        assert hs.points_outside(ax, line.get_xdata(), line.get_ydata()) == 0, "a point falls outside the axes"
    hs.key_below(fig, handles, labels, ncol=2, colours=["black"] * len(labels))
    for problem in check_figure(fig):
        print(f"{stem}: check_figure: {problem}")
    save(fig, os.path.join(outdir, f"{stem}_permeability"))

    # caption
    q = inp["Qp"]
    src_lo, src_hi = np.array(inp["source_range"]) - 273.15
    mine = [r for r in rows if r["metal"] == d["alloy"]]
    rng = f"{min(r['ratio'] for r in mine):.2g}--{max(r['ratio'] for r in mine):.2g}"
    cap = (f"% Written by fig_metal_permeability.py. Do not edit the numbers by hand.\n"
           f"Hydrogen permeability of {d['alloy'].replace(' ', '~')}: the continuum model's input "
           f"$\\Phi = D K_s$ ($Q_p$ = {q:.1f}~kJ\\,mol$^{{-1}}$, from {SOURCE[stem]}), solid over the "
           f"{src_lo:.0f}--{src_hi:.0f}~\\textdegree C of its source and dashed where the model extrapolates it "
           f"({inp['T_range'][0]:.0f}--{inp['T_range'][1]:.0f}~K), with {len(d['laws'])} published laws, each over its "
           f"own range. The input is {rng} times the published laws at the middle of their ranges.")
    open(os.path.join(outdir, f"{stem}_permeability_caption.tex"), "w").write(cap + "\n")
    print(cap)
    for s in d["skipped"]:
        print(f"   not drawn: {s[0]} ({s[1]}): {s[2]}")

# ---------------------------------------------------------------- the table
ISO = {"H2": "H$_2$", "D2": "D$_2$", "T2": "T$_2$"}


def tex(s):
    return s.replace("\u2020", "$^\\dagger$").replace("*", "$^{*}$").replace("&", "\\&").replace("\u00f6", "\\\"o")


lines = ["% Written by fig_metal_permeability.py. Do not edit the numbers by hand.",
         "\\begin{tabular}{@{}llccccc@{}}", "  \\toprule",
         "  Published law & Isotope & Range (\\textdegree C) & $Q_p$ (kJ\\,mol$^{-1}$) & $T_m$ (\\textdegree C) "
         "& Ratio & Extrapolated \\\\",
         "  \\midrule"]
for stem, d in data.items():
    inp = d["input"]
    lines.append(f"  \\multicolumn{{7}}{{@{{}}l}}{{\\textit{{{d['alloy'].replace(' ', '~')}: model input "
                 f"$Q_p$ = {inp['Qp']:.1f}~kJ\\,mol$^{{-1}}$}}}} \\\\")
    for r in [r for r in rows if r["metal"] == d["alloy"]]:
        rngC = f"{r['T_C'][0]:.0f}" if r["T_C"][0] == r["T_C"][1] else f"{r['T_C'][0]:.0f}--{r['T_C'][1]:.0f}"
        lines.append(f"  \\quad {tex(r['label'])} & {ISO[r['iso']]} & {rngC} & {r['Ep']:.1f} & {r['Tm'] - 273.15:.0f} "
                     f"& {r['ratio']:.2f} & {'yes' if r['extrapolated'] else 'no'} \\\\")
    lines.append("  \\addlinespace")
lines[-1] = "  \\bottomrule"
lines.append("\\end{tabular}")
open(os.path.join(outdir, "permeability_check_table.tex"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
