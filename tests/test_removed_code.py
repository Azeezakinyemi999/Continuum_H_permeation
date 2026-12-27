"""Code that was removed from the model stays out of it.

* **Trapping.** It cannot change a steady-state flux: with the traps in equilibrium and no
  net exchange, only lattice hydrogen moves and J = D·ΔC_L/L whatever the trap density
  (see STEADY_STATE.md). If it is ever wanted again, for inventory or time lag, which are
  transient quantities, it belongs in a separate post-processing step, not in the flux path.
* **Levels 4 and 5** (the metal's grain-boundary fast paths, and the defective oxide on that
  metal). The metal has its lattice diffusivity at every level; the highest level is a
  defective oxide on a perfect metal (Level 3, with or without Level 6). Grain boundaries in
  the OXIDE are a Level 3 defect path and stay (``f_gb_defect``, ``grain_boundary``).

Each guard scans the package, every study config and the code cells of every notebook.
"""
import importlib.util
import json
import pathlib
import re

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]

TRAPPING_NAMES = re.compile(
    r"trap_list|trap_\w+_(?:N_T|E_b)|lattice_density|theta_total|D_eff_method"
    r"|enable_trapping|enable_gb_as_trap|combined_microstructure_model"
    r"|calculate_effective_diffusivity_trapping|trap_occupancy")

LEVEL_4_5_NAMES = re.compile(
    r"defective_metal|metal_diffusivity|calculate_gb_enhanced_diffusivity|gb_enhancement"
    r"|MICROSTRUCTURE|microstructure_params|\bgrain_size\b|\bgb_thickness\b|\bgb_type\b"
    r"|\blevel[45](?:_L6)?\b|level5L6|level5_model|_L346|L346_v2|\bL[45]L6\b"
    r"|DEFAULT_PARAMS_LEVEL5|SUGGESTED_RANGES_LEVEL5|REGIME_PRESETS_L5|two_sided_L5"
    r"|\w_L5(?:L6)?\b|sa_results_L5")

SOURCES = sorted([*ROOT.glob("calculations/**/*.py"), *ROOT.glob("*/study_config.py"),
                  *ROOT.glob("*/*.ipynb")])


def code_lines(path):
    """(line number, text) of the code in a .py file, or of the code cells of a notebook."""
    if path.suffix != ".ipynb":
        return list(enumerate(path.read_text().splitlines(), 1))
    lines = []
    for c, cell in enumerate(json.loads(path.read_text())["cells"]):
        if cell["cell_type"] == "code":
            src = "".join(cell["source"]) if isinstance(cell["source"], list) else cell["source"]
            lines += [(f"cell {c} line {i}", t) for i, t in enumerate(src.splitlines(), 1)]
    return lines


@pytest.mark.parametrize("path", SOURCES, ids=lambda p: str(p.relative_to(ROOT)))
def test_no_trapping_code_remains(path):
    hits = [f"{i}: {t.strip()}" for i, t in code_lines(path) if TRAPPING_NAMES.search(t)]
    assert not hits, "\n".join(hits)


@pytest.mark.parametrize("path", SOURCES, ids=lambda p: str(p.relative_to(ROOT)))
def test_no_level_4_or_5_code_remains(path):
    hits = [f"{i}: {t.strip()}" for i, t in code_lines(path) if LEVEL_4_5_NAMES.search(t)]
    assert not hits, "\n".join(hits)


def test_the_removed_module_is_gone():
    """No file, and the name does not resolve inside this checkout.

    An editable install of another checkout can still map ``calculations.*`` to that
    checkout's files, so the import is checked by where it would come from.
    """
    assert not (ROOT / "calculations" / "defective_metal.py").exists()
    spec = importlib.util.find_spec("calculations.defective_metal")
    assert spec is None or ROOT.resolve() not in pathlib.Path(spec.origin).resolve().parents
