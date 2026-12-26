"""Report Figs 1a, 1b, 2 and 3 (the schematics), drawn in the house style of the continuum-model and
microkinetic-model figures (calculations/research_style.py from the Continuum_H_permeation repository):
TeX Gyre Heros, black text, thick black outlines, Okabe-Ito colours, 180 mm wide, PDF + 600 dpi PNG.
Schematics: no data and no numbers. Each region of the wall is outlined in black; atoms and molecules
have a black rim, as the host atoms do in Figs 4 to 9. They replace the PowerPoint versions drawn in
a local schematics_editable.pptx (slides 1, 2, 5 and 6, not published), which are kept.

Usage: python draw_schematics.py <Continuum_H_permeation repo> <out folder>
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Ellipse, FancyBboxPatch, Polygon, Rectangle

sys.path.insert(0, sys.argv[1])
from calculations import research_style as rs   # noqa: E402  (the repository's own style module)

rs.use_research_style()
OUT = pathlib.Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------- colours (one meaning each)
C = rs.COLOURS
H_BLUE = C["blue"]                 # hydrogen, as in every schematic of the project
IMPURITY = C["orange"]             # other gases
GAS = "#D5ECFA"                    # sky blue at 25 %
OXIDE = "#EEBF99"                  # vermilion at 40 %: oxide is vermilion in the regime maps
METAL = "#C4C4C4"                  # mid grey
RED = "#C00000"                    # where H2 dissociates (the caption's "red line")
MODEL = {"mk": "#1D9E75", "atom": "#7F77DD", "cont": "#C00000"}   # the model colours of the PowerPoint Fig 1b
EDGE = 2.2                         # outlines: the frame weight of the data figures
RIM = 0.9                          # black rim of atoms and molecules
LBL, SMALL, TITLE = 17, 15, 20     # text sizes, pt, at the final 180 mm width


def canvas(h_mm):
    fig = plt.figure(figsize=(180 * rs.MM, h_mm * rs.MM))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 180); ax.set_ylim(0, h_mm); ax.set_aspect("equal"); ax.axis("off")
    return fig, ax


def text(ax, x, y, s, size=LBL, bold=False, colour="black", ha="center", va="center", italic=False, z=6):
    ax.text(x, y, s, fontsize=size, fontweight="bold" if bold else "normal", color=colour, ha=ha, va=va,
            style="italic" if italic else "normal", zorder=z)


def rect(ax, x0, y0, x1, y1, fill, edge=None, lw=EDGE, z=1):
    ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, facecolor=fill,
                           edgecolor=edge or "none", linewidth=lw if edge else 0, zorder=z))


def line(ax, xs, ys, lw=EDGE, colour="black", z=3, ls="-"):
    ax.plot(xs, ys, color=colour, lw=lw, solid_capstyle="butt", zorder=z, ls=ls)


def atom(ax, x, y, r=0.95, colour=H_BLUE):
    ax.add_patch(Circle((x, y), r, facecolor=colour, edgecolor="black", linewidth=RIM, zorder=5))


def h2(ax, x, y, r=1.45):
    for dx in (-0.85 * r, 0.85 * r):
        ax.add_patch(Circle((x + dx, y), r, facecolor=H_BLUE, edgecolor="black", linewidth=RIM, zorder=5))


def impurity(ax, x, y, r=2.0):
    ax.add_patch(Circle((x, y), r, facecolor=IMPURITY, edgecolor="black", linewidth=RIM, zorder=5))


def legend(ax, y, items, x0, gap=6.0, size=SMALL):
    """items: (kind, label); kind in h2, atom, impurity, red, gb, gas, oxide, metal. Returns the end x."""
    x = x0
    for kind, label in items:
        if kind == "h2":
            h2(ax, x + 2.5, y); x += 6.5
        elif kind == "atom":
            atom(ax, x + 1, y); x += 3.5
        elif kind == "impurity":
            impurity(ax, x + 2, y); x += 5.5
        elif kind in ("red", "gb"):
            line(ax, [x + 1, x + 1], [y - 2.6, y + 2.6], lw=4 if kind == "red" else EDGE,
                 colour=RED if kind == "red" else "black"); x += 3.5
        else:
            rect(ax, x, y - 2, x + 4, y + 2, {"gas": GAS, "oxide": OXIDE, "metal": METAL}[kind], "black", 1.2)
            x += 6
        t = ax.text(x, y, label, fontsize=size, va="center", ha="left", zorder=6)
        ax.figure.canvas.draw()
        bb = t.get_window_extent().transformed(ax.transData.inverted())
        x = bb.x1 + gap
    return x


def centred_legend(ax, y, items, gap=6.0, size=SMALL):
    """Measure the legend on a throwaway canvas of the same size, then draw it centred."""
    h = ax.get_ylim()[1]
    tmp_fig, tmp_ax = canvas(h)
    width = legend(tmp_ax, h / 2, items, 0, gap, size) - gap
    plt.close(tmp_fig)
    print(f"  legend width {width:.0f} mm")
    legend(ax, y, items, (180 - width) / 2, gap, size)


def check(fig, name):
    problems = rs.check_figure(fig)
    print(f"{name}: " + ("check_figure clean" if not problems else "; ".join(problems)))


# ================================================================ Fig 1a: the wall and the three models
def fig1a():
    H = 143
    fig, ax = canvas(H)
    y0, y1 = 73, 131                                  # wall bottom and top
    xg, xo, xm, xd, xe = 4, 47, 67.1, 144, 176        # gas | oxide | metal | downstream, from the deck
    p0, p1 = 95.5, 103                                # the pinhole
    rect(ax, xg, y0, xo, y1, GAS); rect(ax, xd, y0, xe, y1, GAS)
    rect(ax, xo, y0, xm, p0, OXIDE); rect(ax, xo, p1, xm, y1, OXIDE); rect(ax, xo, p0, xm + 0.01, p1, GAS)
    rect(ax, xm, y0, xd, y1, METAL)
    # outlines: the wall's frame and every interface; the pinhole's mouth stays open to the gas
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    line(ax, [xo, xo], [y0, p0], z=4); line(ax, [xo, xo], [p1, y1], z=4)
    line(ax, [xo, xm], [p0, p0], z=4); line(ax, [xo, xm], [p1, p1], z=4)
    line(ax, [xm, xm], [y0, y1], z=4); line(ax, [xd, xd], [y0, y1], z=4)
    # grain boundaries in the metal
    line(ax, [113.7, 110.3, 107.4], [y1, 101.6, y0]); line(ax, [110.3, xd], [101.6, 91.8])
    line(ax, [128.6, 126.9, xd], [y1, 110.4, 107.9])
    for x, y in [(12, 118), (31, 109.3), (14.9, 90), (30.6, 80.4), (37.2, 120.3)]:
        h2(ax, x, y)
    for x, y in [(8.1, 103.8), (22.9, 97.1), (37.2, 87.8), (40.8, 105.2)]:
        impurity(ax, x, y)
    for y in (125.5, 114.5, 91.3, 78.6):
        atom(ax, 45.8, y)                              # adsorbed on the oxide surface
    impurity(ax, 65.3, 99.25, r=1.7)                   # on the metal exposed in the pinhole
    for x, y in [(55.2, 120.4), (62.1, 87.4), (79.9, 121.8), (97.7, 87.4), (123.5, 111.2), (128.7, 83.4),
                 (90, 108), (136, 95)]:
        atom(ax, x, y)
    for x, y in [(155.2, 117.3), (166.7, 99.4), (157, 83.2)]:
        h2(ax, x, y)
    text(ax, 69, 99.25, "Pinhole", SMALL, bold=True, ha="left")
    for x, s in [((xg + xo) / 2, "Upstream gas"), ((xo + xm) / 2, "Oxide"), ((xm + xd) / 2, "Metal wall"),
                 ((xd + xe) / 2, "Downstream")]:
        text(ax, x, 137, s, LBL, bold=True)
    ax.annotate("", xy=(170, 67), xytext=(10, 67),
                arrowprops=dict(arrowstyle="-|>", lw=EDGE, color="black", mutation_scale=22), zorder=4)
    text(ax, 90, 61.5, "Hydrogen permeates from left to right", LBL)
    for (a, b, ly), key, title, sub in [((xg, xm + 0.5, 55), "mk", "Microkinetic model", "RMG + Cantera: gas and surface"),
                                        ((xo, xd, 38), "atom", "Atomistic model", "MACE: surface, oxide and metal"),
                                        ((xg, xe, 21), "cont", "Continuum model", "The whole wall, at operating conditions")]:
        line(ax, [a, a, b, b], [ly + 3, ly, ly, ly + 3], lw=3.0, colour=MODEL[key], z=4)
        cx, ha = ((a + b) / 2, "center") if key != "mk" else (a, "left")
        text(ax, cx, ly - 4.2, title, LBL, bold=True, colour=MODEL[key], ha=ha)
        text(ax, cx, ly - 9.2, sub, SMALL, ha=ha)
    centred_legend(ax, 4.5, [("h2", r"H$_2$ molecule"), ("atom", "H atom"), ("impurity", r"Impurity (CO, H$_2$O, …)"),
                             ("gb", "Grain boundary")], gap=4.5)
    check(fig, "Fig1a")
    rs.save(fig, str(OUT / "Fig1a-Wall-cross-section"))
    plt.close(fig)


# ================================================================ Fig 1b: what each model passes to the continuum model
TINT = {"mk": "#DDF1EA", "atom": "#ECEBFA", "cont": "#F7E0E0"}   # each model colour at about 15 %
MODEL_LW = 3.0                                                    # as the model brackets in Fig 1a


def width_mm(ax, s, size, bold=False, italic=False):
    t = ax.text(0, 0, s, fontsize=size, fontweight="bold" if bold else "normal", style="italic" if italic else "normal")
    ax.figure.canvas.draw()
    bb = t.get_window_extent().transformed(ax.transData.inverted())
    t.remove()
    return bb.x1 - bb.x0


def model_box(ax, x0, y0, x1, y1, key, title, sub):
    ax.add_patch(FancyBboxPatch((x0, y0), x1 - x0, y1 - y0, boxstyle="round,pad=0,rounding_size=3",
                                facecolor=TINT[key], edgecolor=MODEL[key], linewidth=MODEL_LW, zorder=2))
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    text(ax, cx, cy + 4, title, TITLE, bold=True, colour=MODEL[key])
    text(ax, cx, cy - 4.5, sub, SMALL)


def arrow(ax, x, ya, yb, colour="black", lw=EDGE, scale=22):
    ax.annotate("", xy=(x, yb), xytext=(x, ya), zorder=4,
                arrowprops=dict(arrowstyle="-|>", lw=lw, color=colour, mutation_scale=scale, shrinkA=0, shrinkB=0))


def fig1b():
    H = 108                                            # Fig 1a and 1b must fit on one page with the caption
    fig, ax = canvas(H)
    xa, xk = 46, 134                                   # column centres: atomistic, microkinetic
    for x, s in [(xa, "DFT training data"), (xk, "Gas mixture, T and P")]:
        text(ax, x, 103.5, s, LBL, bold=True)
        arrow(ax, x, 99, 91.5)
    box_top, box_bot = 91, 72
    model_box(ax, 4, box_bot, 88, box_top, "atom", "Atomistic model", "MACE machine-learned potential")
    model_box(ax, 92, box_bot, 176, box_top, "mk", "Microkinetic model", "RMG and Cantera")
    cont_top, cont_bot = 40, 21
    # the parameters each model passes on: a model-coloured arrow with the list beside it
    xa_arrow, xk_arrow = 13, 167
    arrow(ax, xa_arrow, box_bot - 0.5, cont_top + 0.5, MODEL["atom"], MODEL_LW, 26)
    arrow(ax, xk_arrow, box_bot - 0.5, cont_top + 0.5, MODEL["mk"], MODEL_LW, 26)
    atom_list = ["Diffusivity", "Solubility", "Dissociation rate", "Subsurface entry rate"]
    mk_list = ["Surface coverages", "Effective dissociation rate", "Effective recombination rate", "Blocked-site fraction"]
    mk_x = xk_arrow - 4.5 - max(width_mm(ax, s, SMALL, italic=True) for s in mk_list)
    print(f"  Fig1b: microkinetic list starts at x = {mk_x:.1f} mm")
    for i, (a, b) in enumerate(zip(atom_list, mk_list)):
        y = 66.2 - 6.8 * i
        text(ax, xa_arrow + 4.5, y, a, SMALL, ha="left", italic=True)
        text(ax, mk_x, y, b, SMALL, ha="left", italic=True)
    model_box(ax, 4, cont_bot, 176, cont_top, "cont", "Continuum model", "Oxide on metal wall, at operating T and P")
    arrow(ax, 90, cont_bot - 0.5, 14.5)
    text(ax, 90, 10.3, "Hydrogen permeation", LBL, bold=True)
    text(ax, 90, 3.6, "Flux, permeability, impurity effect", SMALL)
    check(fig, "Fig1b")
    rs.save(fig, str(OUT / "Fig1b-Model-data-flow"))
    plt.close(fig)


# ================================================================ Fig 2: the Type 1 and Type 2 models
def strip(ax, top, label, subtitle, type1):
    """One model: title, subtitle, column labels, the wall, the dissociation line and the laws."""
    xg, xo, xm, xd, xe = 4, 41.3, 87.2, 150.3, 176
    y1, y0 = top - 22, top - 54
    text(ax, 4, top, label, TITLE, bold=True, ha="left")
    text(ax, 4, top - 7.5, subtitle, SMALL, ha="left", italic=True)
    for x, s in [((xg + xo) / 2, "Upstream gas"), ((xo + xm) / 2, "Oxide"), ((xm + xd) / 2, "Metal"),
                 ((xd + xe) / 2, "Downstream")]:
        text(ax, x, y1 + 4.5, s, LBL)
    rect(ax, xg, y0, xo, y1, GAS); rect(ax, xo, y0, xm, y1, OXIDE)
    rect(ax, xm, y0, xd, y1, METAL); rect(ax, xd, y0, xe, y1, GAS)
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    for x in (xo, xm, xd):
        line(ax, [x, x], [y0, y1], z=4)
    rel = lambda a, b, fx, fy: (a + fx * (b - a), y0 + fy * (y1 - y0))
    for fx, fy in [(0.18, 0.78), (0.55, 0.62), (0.85, 0.8), (0.22, 0.3), (0.62, 0.18)]:
        h2(ax, *rel(xg, xo - 4, fx, fy))
    for fx, fy in [(0.35, 0.78), (0.62, 0.5), (0.35, 0.22)]:
        h2(ax, *rel(xd, xe, fx, fy))
    for fx, fy in [(0.08, 0.55), (0.12, 0.35), (0.3, 0.78), (0.45, 0.4), (0.62, 0.15), (0.7, 0.68),
                   (0.88, 0.82), (0.9, 0.3)]:
        atom(ax, *rel(xm, xd, fx, fy))
    if type1:
        for fx, fy in [(0.15, 0.68), (0.45, 0.5), (0.68, 0.58), (0.2, 0.22), (0.8, 0.25)]:
            h2(ax, *rel(xo, xm, fx, fy), r=1.15)
        xs, laws = xm, [("Equilibrium", "at the surface"), ("Henry's law", r"$C = K_\mathrm{ox}^\mathrm{H}\,P$"),
                        ("Sieverts' law", r"$C = K_\mathrm{s}\sqrt{P}$")]
    else:
        for fy in (0.6, 0.4, 0.2):
            atom(ax, xo - 1.3, y0 + fy * (y1 - y0))                     # adsorbed on the oxide surface
        for fx, fy in [(0.32, 0.6), (0.55, 0.8), (0.15, 0.4), (0.72, 0.3), (0.4, 0.15), (0.85, 0.62)]:
            atom(ax, *rel(xo, xm, fx, fy))
        xs, laws = xo, [("Finite-rate", "dissociation"), ("Sieverts-like law", r"$C = K_\mathrm{ox}^\mathrm{S}\sqrt{P}$"),
                        ("Sieverts' law", r"$C = K_\mathrm{s}\sqrt{P}$")]
    # where H2 dissociates: a red line, with its label on top
    line(ax, [xs, xs], [y0, y1], lw=4, colour=RED, z=4.5)
    ax.text(xs, y1 - 4.5, r"H$_2\,\rightarrow\,$2H", fontsize=SMALL, fontweight="bold", color=RED, ha="center", va="center",
            zorder=7, bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor="black", linewidth=1.2))
    for x, (a, b) in zip(((xg + xo) / 2, (xo + xm) / 2, (xm + xd) / 2), laws):
        text(ax, x, y0 - 5, a, SMALL); text(ax, x, y0 - 11, b, SMALL)


def fig2():
    H = 164
    fig, ax = canvas(H)
    strip(ax, 158, "(a) Type 1 model", r"H$_2$ crosses the oxide as molecules and splits at the oxide–metal interface", True)
    strip(ax, 84, "(b) Type 2 model", r"H$_2$ splits on the oxide surface at a finite rate; atomic H crosses both layers", False)
    centred_legend(ax, 5, [("h2", r"H$_2$ molecule"), ("atom", "H atom"), ("red", r"Where H$_2$ dissociates")])
    check(fig, "Fig2")
    rs.save(fig, str(OUT / "Fig2-Types-of-continuum-model"))
    plt.close(fig)


# ================================================================ Fig 3: the defective oxide and metal
def oxide_panel(ax, x0, top, kind, title, sub):
    w, h = 40, 26
    xg, xo, xm, xe = x0, x0 + 0.296 * w, x0 + 0.63 * w, x0 + w
    y0, y1 = top - h, top
    ym = (y0 + y1) / 2
    rect(ax, xg, y0, xo, y1, GAS); rect(ax, xm, y0, xe, y1, METAL)
    if kind == "pinhole":
        rect(ax, xo, y0, xm, ym - 2.6, OXIDE); rect(ax, xo, ym + 2.6, xm, y1, OXIDE); rect(ax, xo, ym - 2.6, xm + 0.01, ym + 2.6, GAS)
        line(ax, [xo, xo], [y0, ym - 2.6], z=4); line(ax, [xo, xo], [ym + 2.6, y1], z=4)
        line(ax, [xo, xm], [ym - 2.6, ym - 2.6], z=4); line(ax, [xo, xm], [ym + 2.6, ym + 2.6], z=4)
        h2(ax, (xo + xm) / 2, ym, r=1.15)
    else:
        rect(ax, xo, y0, xm, y1, OXIDE)
        if kind == "crack":
            tip = xo + 0.78 * (xm - xo)
            ax.add_patch(Polygon([(xo, ym + 4.5), (tip, ym), (xo, ym - 4.5)], closed=True, facecolor=GAS,
                                 edgecolor="none", zorder=2))
            line(ax, [xo, tip, xo], [ym + 4.5, ym, ym - 4.5], z=4)
            line(ax, [xo, xo], [y0, ym - 4.5], z=4); line(ax, [xo, xo], [ym + 4.5, y1], z=4)
            h2(ax, xo + 0.3 * (xm - xo), ym, r=1.15)
        else:
            line(ax, [xo, xo], [y0, y1], z=4)
        if kind == "gb":
            line(ax, [xo, xo + 0.3 * (xm - xo), xo + 0.62 * (xm - xo), xm], [ym + 3, ym - 1, ym + 1.5, ym - 3], z=4)
    line(ax, [xm, xm], [y0, y1], z=4)
    rect(ax, xg, y0, xe, y1, "none", "black", z=4)
    h2(ax, xg + 0.13 * w, y0 + 0.72 * h); h2(ax, xg + 0.13 * w, y0 + 0.25 * h)
    atom(ax, xm + 0.55 * (xe - xm), y0 + 0.66 * h); atom(ax, xm + 0.4 * (xe - xm), y0 + 0.28 * h)
    text(ax, x0 + w / 2, y0 - 5, title, SMALL, bold=True)
    text(ax, x0 + w / 2, y0 - 10.5, sub, SMALL - 1)


def metal_panel(ax, x0, top, kind, title, sub):
    w, h = 54, 26
    y0, y1 = top - h, top
    rect(ax, x0, y0, x0 + w, y1, METAL, "black", z=1)
    P = lambda fx, fy: (x0 + fx * w, y0 + fy * h)
    if kind == "lattice":
        for fx, fy in [(0.15, 0.7), (0.35, 0.35), (0.55, 0.75), (0.7, 0.25), (0.88, 0.6), (0.1, 0.2)]:
            atom(ax, *P(fx, fy))
    elif kind == "gb":
        j = P(0.42, 0.55)
        for end in (P(0.3, 1.0), P(0.38, 0.0), P(1.0, 0.36)):
            line(ax, [j[0], end[0]], [j[1], end[1]], z=3)
        for fx, fy in [(0.355, 0.82), (0.395, 0.25), (0.62, 0.48), (0.84, 0.41)]:
            atom(ax, *P(fx, fy))                                           # on the boundaries
        for fx, fy in [(0.12, 0.3), (0.75, 0.82)]:
            atom(ax, *P(fx, fy))
    else:   # traps
        vx, vy = P(0.12, 0.78)
        ax.add_patch(Circle((vx, vy), 2.2, facecolor="white", edgecolor="black", linewidth=1.2, ls="--", zorder=4))
        atom(ax, vx, vy)
        px, py = P(0.12, 0.47)
        ax.add_patch(Ellipse((px, py), 7, 4.2, facecolor="#7A7A7A", edgecolor="black", linewidth=1.2, zorder=4))
        atom(ax, px + 4.6, py + 1.6)
        dx, dy = P(0.12, 0.13)
        line(ax, [dx, dx], [dy, dy + 4], lw=2.2, z=4); line(ax, [dx - 2.4, dx + 2.4], [dy, dy], lw=2.2, z=4)
        atom(ax, dx + 2.8, dy + 2.8)
        for (x, y), s in [((vx, vy), "Vacancy"), ((px, py), "Precipitate"), ((dx, dy + 2), "Dislocation")]:
            text(ax, x0 + 0.27 * w, y, s, SMALL - 1, ha="left")
        atom(ax, *P(0.9, 0.72)); atom(ax, *P(0.84, 0.22))
    text(ax, x0 + w / 2, y0 - 5, title, SMALL, bold=True)
    text(ax, x0 + w / 2, y0 - 10.5, sub, SMALL - 1)


def fig3():
    H = 128
    fig, ax = canvas(H)
    text(ax, 4, 123, "(a) Defective oxide", TITLE, bold=True, ha="left")
    text(ax, 4, 116, "Each part is a separate path; the total flux adds them up, weighted by area", SMALL, ha="left")
    for k, (kind, title, sub) in enumerate([("intact", "(i) Intact oxide", "Full thickness"),
                                            ("crack", "(ii) Crack", "Thinner oxide"),
                                            ("gb", "(iii) Grain boundary", "Faster path"),
                                            ("pinhole", "(iv) Pinhole", "No oxide at all")]):
        oxide_panel(ax, 4 + k * 44, 110, kind, title, sub)
    text(ax, 4, 62, "(b) Defective metal", TITLE, bold=True, ha="left")
    text(ax, 4, 55, "Grain boundaries speed diffusion up and traps slow it down", SMALL, ha="left")
    for k, (kind, title, sub) in enumerate([("lattice", "(i) Lattice", "No defects"),
                                            ("gb", "(ii) Grain boundaries", "Fast paths for hydrogen"),
                                            ("traps", "(iii) Traps", "Hold hydrogen")]):
        metal_panel(ax, 4 + k * 59, 49, kind, title, sub)
    centred_legend(ax, 3.5, [("gas", "Gas"), ("oxide", "Oxide"), ("metal", "Metal"), ("h2", r"H$_2$ molecule"),
                           ("atom", "H atom")])
    check(fig, "Fig3")
    rs.save(fig, str(OUT / "Fig3-Defective-oxide-and-metal"))
    plt.close(fig)


fig1a(); fig1b(); fig2(); fig3()
