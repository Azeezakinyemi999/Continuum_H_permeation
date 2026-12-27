"""The report's figure types as package functions (calculations/report_figures.py).

Two things are checked. The physics of the one computation the module owns, the regime grid: at each
(T, P) its flux is the level's own solver's and its label is what calculations.wall_labels gives that
same solve, a failed solve is an undefined point with no flux, and temperatures outside a material's
measured window are reported. And the drawing: every public figure function, drawn on small data, passes
the house-style check (plotting.output.figure_problems, what save_panels reports)
with every data point inside the axes, and its caption carries numbers computed from what was passed.
"""
import pathlib
import re

import matplotlib
matplotlib.use("Agg")                                   # no window server in a test run
import matplotlib.pyplot as plt                         # noqa: E402
import numpy as np                                      # noqa: E402
import pandas as pd                                     # noqa: E402
import pytest                                           # noqa: E402

from calculations import report_figures as RF           # noqa: E402
from calculations.config.model_config import (          # noqa: E402
    METALS, OXIDE_DEFECTS, build_simulation_config, get_surface_kinetics_from_config)
from calculations.oxide_permeation import get_metal_properties_at_T, get_oxide_properties_at_T  # noqa: E402
from calculations.parallel_oxide_defect_paths import calculate_parallel_path_flux  # noqa: E402
from calculations.plotting.output import figure_problems  # noqa: E402
from calculations.surface_kinetics import calculate_mixed_defect_flux_L6, get_all_properties  # noqa: E402
from calculations.wall_labels import label_model1, label_model2  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
SIM = build_simulation_config()


@pytest.fixture(autouse=True)
def _close_figures():
    yield
    plt.close("all")


def problems(panel):
    """What save_panels would report for a panel (plotting.output.figure_problems)."""
    return figure_problems(panel.fig, panel.ax, panel.x, panel.y, panel.keyed)


def test_the_module_is_this_checkout():
    """An editable install of another checkout must not stand in for this file."""
    assert ROOT.resolve() in pathlib.Path(RF.__file__).resolve().parents


# --------------------------------------------------------------------------------------------------
# The regime grid: the physics
# --------------------------------------------------------------------------------------------------

T_PTS = [673.0, 1073.0]
P_PTS = [1e-4, 1.0, 1e5]


def test_grid_L3_is_the_solver_and_wall_labels_at_each_point():
    grid = RF.regime_grid(SIM, "L3", T_PTS, P_PTS)
    assert grid["J"].shape == grid["label"].shape == (len(P_PTS), len(T_PTS))
    for i, T in enumerate(T_PTS):
        ox = get_oxide_properties_at_T(SIM["oxide_name"], T)
        me = get_metal_properties_at_T(SIM["metal_name"], T)
        ox["thickness"], me["thickness"] = SIM["L_oxide"], SIM["L_metal"]
        for j, P in enumerate(P_PTS):
            r = calculate_parallel_path_flux(P, SIM["P_downstream"], ox, me, OXIDE_DEFECTS)
            assert grid["J"][j, i] == pytest.approx(r["flux_total"], rel=1e-12)
            assert grid["label"][j, i] == label_model1("L3", r, P, SIM["P_downstream"], ox, me, OXIDE_DEFECTS)


def test_grid_L3L6_is_the_solver_and_wall_labels_at_each_point():
    """Solved as the effect-of notebooks' solve_m2 does, from the active study's registries; the grid
    reads the materials from the simulation config, and must agree."""
    grid = RF.regime_grid(SIM, "L3L6", T_PTS, P_PTS)
    for i, T in enumerate(T_PTS):
        p = get_all_properties(SIM["oxide_name"], SIM["metal_name"], T)
        sm = get_surface_kinetics_from_config(SIM["metal_name"], T, METALS)
        pin = ({} if SIM["oxide_defects"].get("use_sieverts_pinhole", False)
               else dict(k_diss_metal=sm["k_diss"], K_eq_metal=sm["K_eq"]))
        for j, P in enumerate(P_PTS):
            r = calculate_mixed_defect_flux_L6(P, SIM["P_downstream"], SIM["L_metal"], p["k_diss"], p["K_eq"],
                                               p["D_ox"], p["K_ox"], SIM["L_oxide"], p["D_m"], p["K_s_m"],
                                               SIM["defect_config"], **pin)
            assert grid["J"][j, i] == pytest.approx(r["J_total"], rel=1e-12)
            assert grid["label"][j, i] == label_model2("L3L6", r, SIM["defect_config"])


@pytest.mark.parametrize("level", RF.MODEL_1_LEVELS + RF.MODEL_2_LEVELS)
def test_every_level_gives_a_flux_and_a_label(level):
    grid = RF.regime_grid(SIM, level, [873.0], [1e3])
    assert np.isfinite(grid["J"]).all() and (grid["J"] > 0).all()
    assert grid["label"][0, 0] != "undefined"


def test_single_layer_levels_take_their_one_process():
    assert RF.regime_grid(SIM, "L1", [873.0], [1e3])["label"][0, 0] == "metal diffusion"
    assert RF.regime_grid(SIM, "L2a", [873.0], [1e3])["label"][0, 0] == "oxide diffusion"


def test_a_failed_solve_is_an_undefined_point_with_no_flux(monkeypatch):
    real = RF.calculate_parallel_path_flux

    def flaky(P_up, *args, **kw):
        if P_up == 1.0:
            raise RuntimeError("no root")
        return real(P_up, *args, **kw)
    monkeypatch.setattr(RF, "calculate_parallel_path_flux", flaky)
    grid = RF.regime_grid(SIM, "L3", [873.0], P_PTS)
    assert grid["label"][1, 0] == "undefined" and np.isnan(grid["J"][1, 0])
    assert np.isfinite(grid["J"][[0, 2], 0]).all()


def test_the_grid_reports_temperatures_outside_the_measured_window():
    lo, hi = SIM["metal_props"]["temperature_range"]
    grid = RF.regime_grid(SIM, "L1", [lo + 1, hi + 50], [1e3])
    out = grid["conditions"]["outside_window"]["metal"]
    assert out["window"] == (lo, hi) and out["T"] == [hi + 50]


def test_the_grid_uses_the_config_it_is_given():
    """A thicker metal in the config is a smaller L1 flux, by exactly the thickness ratio."""
    thick = build_simulation_config(L_metal=2 * SIM["L_metal"])
    J1 = RF.regime_grid(SIM, "L1", [873.0], [1e3])["J"][0, 0]
    J2 = RF.regime_grid(thick, "L1", [873.0], [1e3])["J"][0, 0]
    assert J1 / J2 == pytest.approx(2.0, rel=1e-12)


# --------------------------------------------------------------------------------------------------
# The figures, on small data
# --------------------------------------------------------------------------------------------------

def test_regime_map_of_a_real_grid_is_in_the_house_style_and_its_caption_counts_the_grid():
    """A small L3+L6 grid over the config's whole T and P ranges, with one point made a failed solve."""
    T = np.linspace(*SIM["T_range"], 12)
    P = np.logspace(*np.log10(SIM["P_range"]), 12)
    grid = RF.regime_grid(SIM, "L3L6", T, P)
    assert (grid["label"] != "undefined").all()
    grid["label"][3, 5], grid["J"][3, 5] = "undefined", np.nan
    (panel,) = RF.regime_map_panels(grid)
    assert panel.name == "map"
    assert problems(panel) == []
    assert "1 of 144 points" in panel.caption                          # the one failed solve
    labels = set(grid["label"].ravel()) - {"undefined"}
    for path, words in (("pinholes", "pinholes (//)"), ("mixed paths", "dots: no path")):
        assert (words in panel.caption) == any(lab.startswith(path + "/") for lab in labels), path
    def one_line(s):                                                    # a name may wrap where it is tight
        return " ".join(s.split())
    names = {one_line(t.get_text()) for t in panel.ax.texts if not t.get_text().startswith("$10^")}
    assert names and names <= {one_line(RF.map_name(lab)) for lab in labels}   # each one a process on the grid
    common = max(labels, key=lambda lab: (grid["label"] == lab).sum())
    assert f"{100 * np.mean(grid['label'] == common):.0f}~\\%" in panel.caption


def test_map_names_say_the_process_and_a_defect_path():
    assert RF.map_name("intact/oxide surface") == "Oxide surface"
    assert RF.map_name("oxide diffusion") == "Oxide diffusion"
    assert RF.map_name("pinholes/metal surface") == "Pinholes:\nmetal surface"
    assert RF.map_name("pinholes/mixed control") == "Mixed control"


def sa_tables(regimes=None):
    """Two compare_delta-shaped tables (parameters x regimes, NaN where a regime's top list left the
    parameter out); a regime only one model has gets a figure with that model's bars alone."""
    l3 = pd.DataFrame({"defect": [0.41, 0.15, 0.12, np.nan], "oxide": [0.49, 0.05, 0.12, 0.10]},
                      index=["P_upstream", "D_ref", "K_s_ref", "H_sol_ox_henry"])
    l3l6 = pd.DataFrame({"oxide": [0.10, 0.42, 0.06], "surface": [0.52, 0.06, 0.06]},
                        index=["P_upstream", "H_sol_ox", "D_ref"])
    tables = {"L3": l3, "L3L6": l3l6}
    return tables if regimes is None else {k: t[[r for r in regimes if r in t]] for k, t in tables.items()}


def test_sa_ranking_draws_one_figure_per_regime_largest_on_top():
    panels = RF.sa_ranking_panels(sa_tables(), temperature=1073.0, top=4)
    assert [p.name for p in panels] == ["defect", "oxide", "surface"]
    for p in panels:
        assert problems(p) == [], p.name
    oxide = panels[1]
    ticks = [t.get_text() for t in oxide.ax.get_yticklabels()]
    assert ticks[0] == "Upstream pressure"                              # 0.49 in L3: the largest
    assert "at 1073~K" in oxide.caption and "Upstream pressure (L3 0.49, L3+L6 0.10)" in oxide.caption
    hatched = {bool(b.get_hatch()) for b in oxide.ax.patches}
    assert hatched == {True, False}                                     # L3 solid, L3+L6 hatched
    assert {bool(b.get_hatch()) for b in panels[0].ax.patches} == {False}   # defect: L3 alone


def test_sa_ranking_counts_the_bars_a_table_does_not_hold():
    (oxide,) = RF.sa_ranking_panels(sa_tables(["oxide"]), top=6, labels={})
    assert "3 of the 10 bars are missing" in oxide.caption             # 5 parameters x 2 models, 7 held
    assert [t.get_text() for t in oxide.ax.get_yticklabels()][0] == "P upstream"   # labels={}: the key itself


def test_select_laws_keeps_the_drawable_laws_and_says_why_the_others_are_left_out():
    tables = {"316L SS": [
        dict(label="A et al., 2000", isotope="H2", Phi0=1e-7, Ep=60.0, T_C=[300, 500]),
        dict(label="B et al., 1990 (INL 2020)", Phi0=2e-7, Ep=62.0, T_C=[400, 600]),
        dict(label="B et al., 1990", Phi0=2e-7, Ep=62.0, T_C=[400, 600]),
        dict(label="C et al., 1980", Phi0=1e-7, Ep=60.0, T_C=None),
        dict(label="D et al., 1970", Phi0=1e-7, Ep=60.0, T_K=[600, 800], exclude="oxide film"),
        dict(label="E et al., 1960", Phi0=1e-1, Phi0_units="cm3(STP)/(cm s atm^0.5)", Ep=60.0, T_C=[300, 500]),
        dict(label="F et al., 1950\u2020", isotope="D2", Phi0=3e-7, Ep=65.0, T_K=[573.15, 773.15]),
    ]}
    laws, skipped = RF.select_laws(tables, ["316L SS"])
    assert [L["label"] for L in laws] == ["A et al., 2000", "B et al., 1990", "F et al., 1950\u2020"]
    assert laws[2]["T_C"] == pytest.approx([300.0, 500.0])
    reasons = {s[0]: s[2] for s in skipped}
    assert reasons["C et al., 1980"] == "no temperature range recorded"
    assert reasons["D et al., 1970"] == "oxide film"
    assert "not converted" in reasons["E et al., 1960"]
    assert "the same study as B et al., 1990" == reasons["B et al., 1990 (INL 2020)"]


def test_permeability_figure_and_its_ratios():
    T = np.linspace(573.0, 1273.0, 30)
    phi = RF.law(6.8e-8, 61.75, T)
    laws = [dict(label="A et al., 2000", alloy="316L SS", isotope="H2", Phi0=8e-8, Ep=57.8, T_C=[311, 556]),
            dict(label="B et al., 2016\u2020", alloy="316L SS", isotope="D2", Phi0=3.9e-7, Ep=64.3, T_C=[440, 529])]
    ratios = RF.law_ratios(T, phi, laws, source_range=(468.0, 823.0))
    Tm = 2 / (1 / (311 + 273.15) + 1 / (556 + 273.15))
    assert ratios.ratio[0] == pytest.approx(RF.law(6.8e-8, 61.75, Tm) / RF.law(8e-8, 57.8, Tm), rel=1e-6)
    assert not ratios.extrapolated.any()
    (panel,) = RF.permeability_panels(T, phi, laws, "316L_Guo_2025", source_range=(468.0, 823.0))
    assert problems(panel) == []
    assert "$Q_p$ = 61.8~kJ" in panel.caption and "2 published laws" in panel.caption
    lo, hi = ratios.ratio.min(), ratios.ratio.max()
    assert re.search(r"input is [^ ]+--[^ ]+ times", panel.caption)
    assert f"{lo:.2g}" in panel.caption and f"{hi:.2g}" in panel.caption


def pressure_curves():
    P = np.logspace(-6, 6, 41)
    a, b = 1e-9, 1e-12
    curves = {0.0: b * P}
    labels = {0.0: ["oxide diffusion"] * len(P)}
    for f in (0.001, 0.1):
        defect, intact = f * a * np.sqrt(P), (1 - f) * b * P
        curves[f] = defect + intact
        labels[f] = ["pinholes/metal diffusion" if d > i else "intact/oxide diffusion" for d, i in zip(defect, intact)]
    return P, curves, labels, a * np.sqrt(P)


def test_regime_marks_take_the_longest_run_of_each_process_and_path():
    P, curves, labels, _ = pressure_curves()
    marks = RF.regime_marks(curves, labels)
    assert {lab for _, _, lab in marks} == {"pinholes/metal diffusion", "oxide diffusion"}
    assert RF.local_slope(P, curves[0.0]) == pytest.approx(np.ones(len(P)))


def test_defect_pressure_figure_is_in_the_house_style():
    P, curves, labels, bare = pressure_curves()
    cond = dict(T=873.0, L_oxide=1e-6, L_metal=1e-3, P_down=0.0, metal="316L_Guo_2025", oxide="Cr2O3_sample4")
    (panel,) = RF.defect_pressure_panels(P, curves, labels, bare, cond, model="L3")
    assert problems(panel) == []
    assert "$f$ = 0.1 and 10~\\%" in panel.caption and "bare metal's is 0.50" in panel.caption
    assert "$n$ = 1.00" in panel.caption                                 # the perfect oxide: J ∝ P


def experiment():
    T = np.repeat([1223.15, 1123.15, 1073.15, 873.15], 6)
    P = np.tile(np.logspace(1.5, 4.5, 6), 4)
    n = {1223.15: 0.60, 1123.15: 0.57, 1073.15: 0.55, 873.15: 0.53}
    J = np.array([1e-8 * np.exp(-8000.0 * (1 / t - 1 / 1073.15)) * p ** n[t] for t, p in zip(T, P)])
    return T, P, J, n


def test_power_law_fits_recover_each_isotherm():
    T, P, J, n = experiment()
    fits = RF.isotherm_fits(T, P, J)
    assert list(fits["T"]) == sorted(n, reverse=True)
    assert fits["n"].to_numpy() == pytest.approx([n[t] for t in fits["T"]], abs=1e-9)
    assert RF.power_law_fit([1.0, 10.0, 100.0], [2.0, 20.0, 200.0])[:1] == pytest.approx((1.0,))


def test_experiment_check_figures_are_in_the_house_style():
    T, P, J, _ = experiment()
    model = {"L3": J / 2.0, "L3L6": J / 4.0}
    panels = RF.experiment_check_panels(T, P, J, model=model, source="Test et al. (2000)",
                                        conditions=dict(metal="316L_Guo_2025", oxide="Cr2O3_sample4",
                                                        L_oxide=1e-6, L_metal=3.3e-3, specimen="a tube"))
    assert [p.name for p in panels] == ["flux", "exponent"]
    for p in panels:
        assert problems(p) == [], p.name
    flux, expo = panels
    assert "950, 800 and 600~$^\\circ$C" in flux.caption                # the hottest, middle and coldest of four
    assert "Measured over L3 flux: 2.00" in flux.caption and "Measured over L3+L6 flux: 4.00" in flux.caption
    assert "$n$ = 0.53--0.60" in expo.caption
    keyed = bool(flux.fig.findobj(matplotlib.legend.Legend))           # the caption says where n is written
    assert ("$n$ in the key" in flux.caption) == keyed
    assert ("$n$ beside each isotherm's temperature" in flux.caption) == (not keyed)


# --------------------------------------------------------------------------------------------------
# The module sets no style of its own
# --------------------------------------------------------------------------------------------------

def test_the_module_sets_no_style_of_its_own():
    src = (ROOT / "calculations" / "report_figures.py").read_text()
    for pattern in (r"rcParams", r"plt\.style", r"set_title", r"suptitle", r"fontsize\s*=\s*[\d.]",
                    r"""["']C\d["']"""):
        assert not re.search(pattern, src), pattern
