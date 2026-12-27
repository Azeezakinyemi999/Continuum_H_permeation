"""The figures of ``effect-of-downstream-oxide.ipynb``: the two-sided wall, in the house style.

The notebook computes every flux with ``sensitivity.two_sided_model_wrapper`` and passes the
results here; each function returns a list of ``calculations.plotting.output.Panel`` for
``save_panels``, with a LaTeX caption whose numbers come from those results. Nothing here computes
a flux.

The curves of one figure are conditions (upstream pressures, which faces carry oxide, how the
pinholes on the two faces line up), so they are black, told apart by line style and marker, and
named at whichever end the curves are further apart (as in ``sweep_figures``). Limits are grey:
dashed lines for the bare Sieverts metal and "no change" at 1, a dashed line or a shaded band up to it
for the mixed limit. The pinhole maps shade from white to blue (``plotting.colours.HEATMAP``).
"""
import re

import numpy as np
from matplotlib.colors import LogNorm, Normalize

from calculations.plotting.axes import (bbox_frac, cell_edges, end_labels, key_below, log_ticks,
                                        room_for_end_labels, set_linear_y, set_log_x, set_log_y, to_axes)
from calculations.plotting.captions import sci, tex_num
from calculations.plotting.colours import GREY, HEATMAP, REF_LINE
from calculations.plotting.output import Panel
from calculations.plotting.style import COLOURS, CURVE_PT, new_figure

MODULE = "calculations/two_sided_figures.py"

#: One per curve, in order: line style and marker, both black.
CURVE_LOOKS = [("-", "o"), ((0, (6, 3)), "s"), ((0, (1.5, 1.5)), "^"), ((0, (6, 2, 1.5, 2)), "D")]
#: Closest the curve ends may come (axes fraction) and still be named beside them; closer, and a
#: name would sit level with another curve, so the curves get a key below the plot instead.
MIN_END_GAP = 0.04


def _curve_kw(i, n):
    """Black, with the i-th line style and marker. The markers of each curve start a little further
    along than the last curve's, so curves that coincide still show all their markers."""
    ls, marker = CURVE_LOOKS[i % len(CURVE_LOOKS)]
    step = max(1, n // 8)
    return dict(color=COLOURS["black"], ls=ls, lw=CURVE_PT, marker=marker, ms=8,
                markevery=((i % len(CURVE_LOOKS)) * step // len(CURVE_LOOKS), step), mfc="white", mew=2.0)


def _name_ends(fig, ax, x, ys, names, handles):
    """Name each curve beyond its end, on the side where the curves are further apart, widening the
    x-axis on that side until the names fit. Where the ends crowd on both sides, a key below the
    plot instead. Returns whether the figure got a key (Panel's ``keyed``)."""
    x = np.asarray(x, float)
    xlog = ax.get_xscale() == "log"
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    def spread(i):
        yf = np.sort(to_axes(ax, [x[i]] * len(ys), [y[i] for y in ys])[:, 1])
        return np.min(np.diff(yf)) if len(yf) > 1 else 1.0

    if max(spread(0), spread(-1)) < MIN_END_GAP:
        plain = [re.sub(r"\$\\mathbf\{(.+?)\}\$", r"$\1$", n) for n in names]  # a key is not bold
        key_below(fig, handles, plain, ncol=len(names) if len(names) <= 3 else 2)
        return True
    side = "left" if spread(0) > spread(-1) else "right"
    if not xlog:                     # the axis grows past the data; tick only the data's range
        lo, hi = x.min(), x.max()
        span = hi - lo
        ax.set_xticks([t for t in ax.get_xticks() if lo - 1e-9 * span <= t <= hi + 1e-9 * span])
    i = 0 if side == "left" else -1
    ends = [(x[i], y[i], n) for y, n in zip(ys, names)]
    room_for_end_labels(ax, names, renderer, log=xlog, side=side)
    for _ in range(4):
        fig.canvas.draw()
        texts = end_labels(ax, ends, side=side)
        fig.canvas.draw()
        boxes = [bbox_frac(ax, t, renderer) for t in texts]
        over = max(b.x1 for b in boxes) - 0.985 if side == "right" else 0.015 - min(b.x0 for b in boxes)
        if over <= 0:
            return False
        for t in texts:
            t.remove()
        (x0, x1), grow = ax.get_xlim(), (over + 0.02) * 1.15
        if xlog:
            u0, u1 = np.log10(x0), np.log10(x1)
            lim = (x0, 10 ** (u1 + grow * (u1 - u0))) if side == "right" else (10 ** (u0 - grow * (u1 - u0)), x1)
        else:
            lim = (x0, x1 + grow * (x1 - x0)) if side == "right" else (x0 - grow * (x1 - x0), x1)
        ax.set_xlim(*lim)
    return False


def _range_of(values):
    v = np.asarray(values, float)
    return tex_num(np.nanmin(v)), tex_num(np.nanmax(v))


def split_panels(model_name, phi, ratios, L_total):
    """Flux against the fraction ``phi`` of a fixed total oxide on the upstream face.

    ratios: {curve name (an upstream pressure): flux / flux with all the oxide upstream, per phi}.
    """
    phi = np.asarray(phi, float)
    fig, ax = new_figure()
    handles, labels, ys = [], [], []
    for i, (name, r) in enumerate(ratios.items()):
        kw = _curve_kw(i, len(phi))
        handles += ax.plot(phi, r, **kw)
        labels.append(name)
        ys.append(np.asarray(r, float))
    ax.axhline(1.0, zorder=1, **REF_LINE)
    ax.set_xlim(0, 1)
    set_log_y(ax, np.concatenate(ys + [np.ones(1)]))
    ax.set_xlabel(r"Fraction of the oxide on the upstream face, $\phi$")
    ax.set_ylabel("Flux / flux with all oxide upstream")
    keyed = _name_ends(fig, ax, phi, ys, labels, handles)
    lo, hi = _range_of([float(np.interp(0.5, phi, y)) for y in ys])     # exactly half, between grid points
    lo0, hi0 = _range_of([y[0] for y in ys])
    caption = (rf"{model_name}: a total of {sci(L_total)}~m of oxide split between the two faces, a "
               rf"fraction $\phi$ upstream, without defects. The flux is relative to the flux with all of "
               rf"it upstream ($\phi = 1$, grey dashed line). With half on each face it is {lo}--{hi} of that "
               rf"flux, and with all of it downstream {lo0}--{hi0}, over the upstream pressures shown.")
    return [Panel("split", fig, ax, caption, np.tile(phi, len(ys)), np.concatenate(ys), keyed)]


def add_downstream_panels(model_name, L_dn, columns, mixed, L_up):
    """Flux against the thickness of an oxide added on the downstream face.

    columns, mixed: {curve name: flux / flux with a bare back face, per L_dn}, the columns and the
    mixed limit of the two-sided wall; the band between them is shaded.
    """
    L_dn = np.asarray(L_dn, float)
    fig, ax = new_figure()
    handles, labels, ys = [], [], []
    for i, name in enumerate(columns):
        kw = _curve_kw(i, len(L_dn))
        J, Jm = np.asarray(columns[name], float), np.asarray(mixed[name], float)
        ax.fill_between(L_dn, J, Jm, color=GREY, alpha=0.18, lw=0, zorder=1)
        handles += ax.plot(L_dn, J, **kw)
        labels.append(name)
        ys += [J, Jm]
    ax.axhline(1.0, zorder=1, **REF_LINE)
    set_log_x(ax, L_dn)
    set_log_y(ax, np.concatenate(ys + [np.ones(1)]))
    ax.set_xlabel("Downstream oxide thickness (m)")
    ax.set_ylabel("Flux / flux, bare back face")
    keyed = _name_ends(fig, ax, L_dn, ys[::2], labels, handles)
    lo, hi = _range_of([np.asarray(columns[n], float)[-1] for n in columns])
    caption = (rf"{model_name}: the upstream oxide ({sci(L_up)}~m, with the study's defects) stays, and an "
               rf"oxide of thickness {sci(L_dn[0])}--{sci(L_dn[-1])}~m is added on the downstream face. "
               rf"Lines: the columns flux; grey band: up to the mixed limit; both relative to the flux with a "
               rf"bare back face (grey dashed line). At the thickest downstream oxide the columns flux is "
               rf"{lo}--{hi} of it, over the upstream pressures shown.")
    return [Panel("add", fig, ax, caption, np.tile(L_dn, len(ys)), np.concatenate(ys), keyed)]


def pinhole_map_panels(model_name, f, columns_map, spread_map, L_ox):
    """Two maps over (upstream, downstream) pinhole fraction: the columns flux relative to the
    pinhole-free wall, and the mixed / columns ratio. Rows of the maps are the downstream fraction."""
    f = np.asarray(f, float)
    panels = []
    for name, Z, label, what in (
            ("columns", np.asarray(columns_map, float), "Flux / pinhole-free flux",
             "the columns flux relative to the pinhole-free wall"),
            ("spread", np.asarray(spread_map, float), "Mixed / columns flux",
             "the mixed limit over the columns flux")):
        fig, ax = new_figure()
        vmax = max(Z.max(), Z.min() * (1 + 1e-9))
        wide = vmax / Z.min() >= 10           # a decade or more: a log colour scale
        norm = (LogNorm if wide else Normalize)(vmin=Z.min(), vmax=vmax)
        edges = cell_edges(f, log=True)          # cells centred on their fractions on the log axes
        m = ax.pcolormesh(edges, edges, Z, norm=norm, shading="flat", cmap=HEATMAP)
        set_log_x(ax, edges, pad_decades=0, frac=0)    # the frame is the outer cells' edge
        ax.set_yscale("log")
        ax.set_ylim(*ax.get_xlim())
        log_ticks(ax.yaxis, *ax.get_xlim())
        ax.set_aspect("equal")
        ax.set_xlabel("Upstream pinhole fraction")
        ax.set_ylabel("Downstream pinhole fraction")
        bar = fig.colorbar(m, ax=ax, label=label)
        if wide:
            log_ticks(bar.ax.yaxis, Z.min(), vmax)
        caption = (rf"{model_name}: {sci(L_ox)}~m of oxide on each face, with pinholes only, the upstream "
                   rf"and downstream pinhole fractions each {sci(f[0])}--{sci(f[-1])}. Colour: {what}, from "
                   rf"{tex_num(Z.min())} to {tex_num(Z.max())}.")
        panels.append(Panel(name, fig, ax, caption))
    return panels


def overlap_panels(model_name, f, columns, mixed):
    """Flux against the pinhole fraction on each face (the same on both), for how the pinholes of
    the two faces line up (columns: {name: flux / pinhole-free flux}); ``mixed`` is the mixed limit."""
    f = np.asarray(f, float)
    fig, ax = new_figure()
    handles, labels, ys = [], [], []
    for i, (name, J) in enumerate(columns.items()):
        kw = _curve_kw(i, len(f))
        handles += ax.plot(f, J, **kw)
        labels.append(f"Columns, {name}")
        ys.append(np.asarray(J, float))
    ref = dict(REF_LINE, lw=CURVE_PT)
    handles += ax.plot(f, mixed, **ref)
    labels.append("Mixed limit")
    ys.append(np.asarray(mixed, float))
    set_log_x(ax, f)
    set_log_y(ax, np.concatenate(ys))
    ax.set_xlabel("Pinhole fraction on each face")
    ax.set_ylabel("Flux / pinhole-free flux")
    keyed = _name_ends(fig, ax, f, ys, labels, handles)
    ends = {n: tex_num(np.asarray(J, float)[-1]) for n, J in columns.items()}
    caption = (rf"{model_name}: the same pinhole fraction on both faces, {sci(f[0])}--{sci(f[-1])}, relative "
               rf"to the pinhole-free wall. Black: the columns flux when the pinholes never line up, line up "
               rf"independently or always line up; grey dashed: the mixed limit. At the largest fraction: "
               + ", ".join(f"{n} {v}" for n, v in ends.items())
               + rf", mixed {tex_num(np.asarray(mixed, float)[-1])}.")
    return [Panel("overlap", fig, ax, caption, np.tile(f, len(ys)), np.concatenate(ys), keyed)]


def downstream_pressure_panels(model_name, ratio, curves, P_up):
    """Flux against P_dn / P_up, relative to the flux at P_dn = 0, for each wall in ``curves``
    ({name: values}); with the bare Sieverts metal, 1 - sqrt(P_dn/P_up), as a grey reference."""
    ratio = np.asarray(ratio, float)
    fig, ax = new_figure()
    handles, labels, ys = [], [], []
    for i, (name, J) in enumerate(curves.items()):
        kw = _curve_kw(i, len(ratio))
        handles += ax.plot(ratio, J, **kw)
        labels.append(name)
        ys.append(np.asarray(J, float))
    sieverts = 1 - np.sqrt(ratio)
    ref = dict(REF_LINE, lw=CURVE_PT)
    handles += ax.plot(ratio, sieverts, **ref)
    labels.append("Bare Sieverts metal")
    ys.append(sieverts)
    set_log_x(ax, ratio)
    set_linear_y(ax, np.concatenate(ys), floor=0.0)
    ax.set_xlabel(r"$P_\mathrm{dn}/P_\mathrm{up}$")
    ax.set_ylabel(r"Flux / flux at $P_\mathrm{dn}$ = 0")
    keyed = _name_ends(fig, ax, ratio, ys, labels, handles)
    last = ", ".join(f"{n} {tex_num(np.asarray(J, float)[-1])}" for n, J in curves.items())
    caption = (rf"{model_name}: the downstream pressure raised from {sci(ratio[0])} to {tex_num(ratio[-1])} of "
               rf"$P_\mathrm{{up}}$ = {sci(P_up)}~Pa, flux relative to the flux into vacuum. Grey dashed: a bare "
               rf"metal obeying Sieverts' law, $1 - \sqrt{{P_\mathrm{{dn}}/P_\mathrm{{up}}}}$. At the highest "
               rf"ratio: {last}.")
    return [Panel("pressure", fig, ax, caption, np.tile(ratio, len(ys)), np.concatenate(ys), keyed)]
