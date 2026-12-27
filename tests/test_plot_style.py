"""The house style lives in one place: calculations/plotting/. No other code may restyle a figure.

Every .py file and notebook outside calculations/plotting/ and tests/ (and reports/, which is
pinned to its tag) is read as text, and the code cells of the notebooks, and these are refused:

- rcParams, ``rc(...)``, ``rc_context(...)`` or ``rcdefaults()``: the style module sets them, once;
- a style sheet (``plt.style``) or a seaborn theme (``set_theme``, ``set_style``, ``sns.set``);
- a title in the plot (``set_title``, ``suptitle``, ``plt.title``, ``ax.set(title=...)``,
  ``ax.title.set_text``): the caption carries the title;
- a hard-coded text size: ``fontsize=14`` or ``="small"``, ``size=14`` in a text or legend call,
  ``{'fontsize': 14}`` or ``{'size': 9}``, ``set_fontsize(9)``, a plotly ``font_size=12`` or
  ``font=dict(size=12)`` (also across lines). Sizes are the style's TICK_PT, LABEL_PT, ANNOT_PT
  and MIN_TEXT_PT;
- matplotlib's default colours ('C0', tab10, 'tab:blue');
- a colour of its own: a hex code in a string, a named colour other than black, white or none given
  to a colour argument or key, a colour in a format string (``"r--"``), or one of matplotlib's
  colour maps by name (``"viridis"``, ``"Blues"``; plotly's names are the same). Colours come from
  plotting.style.COLOURS, the meanings in plotting.colours and its HEATMAP ramp.

A rule reads one line at a time, except the plotly font rule, which reads a ``dict(...)`` across
lines. What the rules cannot see (a colour held in a variable the code builds itself) is left to
the review of the figure; tests/test_figure_functions.py checks every figure the package draws.

The walk does not use git, so the test runs the same in the container image, where the
repository is mounted without git. What a figure looks like once drawn is checked by
tests/test_figure_functions.py.
"""
import io
import json
import os
import pathlib
import re
import tokenize

import matplotlib
import pytest

from conftest import ROOT

#: Top-level folders the scan does not enter: the tests and the pinned report (and release
#: archives). calculations/plotting/, the style itself, is left out too.
SKIP_TOP = {"tests", "reports", "release"}
#: Folders anywhere that runs and builds leave behind (and every hidden folder).
SKIP_ANYWHERE = {"build", "dist", "_build", "__pycache__", "node_modules"}

#: Arguments and keys that take a colour, in matplotlib and plotly.
_COLOUR_ARGS = (r"color|colour|colors|c|fc|ec|facecolor|edgecolor|mfc|mec|markerfacecolor|markeredgecolor"
                r"|labelcolor|textcolor|bgcolor|bordercolor|plot_bgcolor|paper_bgcolor|linecolor|gridcolor")
#: The only colours code may name: they are not a palette.
_PLAIN = r"(?!(?:black|white|none|k|w)[\"'])"
#: matplotlib's colour maps by name, any case (plotly's colour scales share the names), reversed too.
_CMAPS = "|".join(re.escape(n) for n in sorted({n.lower() for n in matplotlib.colormaps}, key=len, reverse=True))
#: The characters of a format string other than its colour: line styles and markers.
_FMT = r"[-.:o^vs*+x|_dDhHp<>,1-4]"

RULES = {
    "rcParams": re.compile(r"\brcParams\b|\b(?:plt|mpl|matplotlib|pyplot)\.rc(?:_context|defaults|_file)?\("),
    "a style sheet": re.compile(r"\b(?:plt|matplotlib|mpl)\.style\b|\bstyle\.use\("),
    "a seaborn theme": re.compile(r"\bset_theme\(|\bsns\.set\(|\bset_style\("),
    "a title in the plot": re.compile(
        r"\.(?:set_title|suptitle)\(|\bplt\.title\(|\.title\.set_text\(|\.set\([^)]*\btitle\s*="),
    "a hard-coded text size": re.compile(
        r"""\b(?:fontsize|labelsize|titlesize)\s*=\s*(?:\d|['"])"""
        r"""|\b(?:text|annotate|figtext|set_xlabel|set_ylabel|legend|set_xticklabels|set_yticklabels)\(.*\bsize\s*=\s*(?:\d|['"])"""
        r"""|["'](?:font)?size["']\s*:\s*(?:\d|['"])"""
        r"""|\bset_fontsize\(\s*(?:\d|['"])|\bset_size\(\s*\d"""
        r"""|\b\w*font_size\s*=\s*\d|\bplotly_font\(\s*\d"""),
    "matplotlib's default colours": re.compile(r"""["']C\d["']|\btab(?:10|20[bc]?)\b|["']tab:[a-z]+["']"""),
    "a colour of its own": re.compile(
        r"""["'][^"'\n]*#[0-9A-Fa-f]{6}(?:[0-9A-Fa-f]{2})?\b"""
        rf"""|\b(?:{_COLOUR_ARGS})\s*=\s*["']{_PLAIN}[^"'{{]+["']"""
        rf"""|["'](?:{_COLOUR_ARGS})["']\s*:\s*["']{_PLAIN}"""
        rf"""|\.plot\(.*["'](?=[^"']*[-.:o^vs*+x]){_FMT}*[bgrcmy]{_FMT}*["']"""
        rf"""|["'](?:{_CMAPS})(?:_r)?["']""", re.I),
}
#: Rules that read a cell or file whole, because what they look for spans lines.
SPANNING_RULES = {
    "a hard-coded text size": re.compile(r"\b(?:\w*font\w*|prop)\s*=\s*dict\([^)]*?\bsize\s*=\s*\d"),
}


def _skipped(rel_dir):
    parts = pathlib.PurePath(rel_dir).parts
    if parts[:2] == ("calculations", "plotting") or parts[0] in SKIP_TOP:
        return True
    return any(p.startswith(".") or p in SKIP_ANYWHERE or p.endswith(("-results", ".egg-info"))
               or p.startswith("sa_results") for p in parts)


def scanned_files(root=ROOT):
    """Every .py file and notebook the rules apply to, relative to ``root``, sorted."""
    found = []
    for dirpath, dirnames, filenames in os.walk(root):
        rel = os.path.relpath(dirpath, root)
        if rel != "." and _skipped(rel):
            dirnames[:] = []
            continue
        dirnames[:] = sorted(d for d in dirnames if not _skipped(os.path.normpath(os.path.join(rel, d))))
        found += [os.path.normpath(os.path.join(rel, f)) for f in filenames if f.endswith((".py", ".ipynb"))]
    return sorted(found)


def _without_comments(source):
    """``source`` with its comments blanked (strings kept), line for line. Code that does not
    tokenize (a notebook cell with IPython magics) is returned as it is."""
    try:
        tokens = list(tokenize.generate_tokens(io.StringIO(source).readline))
    except (tokenize.TokenError, IndentationError, SyntaxError):
        return source
    lines = source.splitlines()
    for tok in tokens:
        if tok.type == tokenize.COMMENT:
            row, col = tok.start
            lines[row - 1] = lines[row - 1][:col]
    return "\n".join(lines)


def code_units(path):
    """(prefix, code without comments) of each unit of ``path``: the whole of a .py file, or each
    code cell of a notebook ('code cell 3, ')."""
    text = pathlib.Path(path).read_text(encoding="utf-8")
    if path.endswith(".ipynb"):
        cells = [c for c in json.loads(text)["cells"] if c["cell_type"] == "code"]
        for k, cell in enumerate(cells):
            yield f"code cell {k + 1}, ", _without_comments("".join(cell["source"]))
    else:
        yield "", _without_comments(text)


def code_lines(path):
    """(where, text) of each line of code without comments: 'line 12' or 'code cell 3, line 2'."""
    for prefix, code in code_units(path):
        for i, line in enumerate(code.splitlines(), 1):
            yield f"{prefix}line {i}", line


def violations(path):
    """Each place in ``path`` that breaks a rule: 'line 12: a title in the plot: ax.set_title(...)'."""
    found = [f"{where}: {name}: {line.strip()[:100]}"
             for where, line in code_lines(path) for name, rule in RULES.items() if rule.search(line)]
    for prefix, code in code_units(path):
        for name, rule in SPANNING_RULES.items():
            for m in rule.finditer(code):
                line = code.count("\n", 0, m.start()) + 1
                found.append(f"{prefix}line {line}: {name}: {' '.join(m.group(0).split())[:100]}")
    return found


FILES = scanned_files()


def test_the_scan_reaches_the_code():
    """A wrong exclusion would silently scan nothing: the package, the docs' figure scripts and
    the study notebooks must all be in the scan, and the style module must not."""
    assert any(f.startswith(os.path.join("calculations", "sensitivity.py")) for f in FILES)
    assert any(f.startswith(os.path.join("docs", "figures")) and f.endswith(".py") for f in FILES)
    assert sum(f.endswith(".ipynb") for f in FILES) >= 10
    assert not any(f.startswith(os.path.join("calculations", "plotting")) for f in FILES)
    assert not any(f.split(os.sep)[0] in ("tests", "reports") for f in FILES)


@pytest.mark.parametrize("rel", FILES)
def test_no_code_outside_the_style_module_restyles_a_figure(rel):
    found = violations(str(ROOT / rel))
    assert not found, (f"{rel} styles figures itself; use calculations/plotting/ instead "
                       "(docs/figures-and-style.md):\n  " + "\n  ".join(found))


@pytest.mark.parametrize("line, rule", [
    ("ax.set_title('Flux')", "a title in the plot"),
    ("fig.suptitle('x')", "a title in the plot"),
    ("plt.rcParams['font.size'] = 9", "rcParams"),
    ("matplotlib.rc('font', family='serif')", "rcParams"),
    ("plt.style.use('ggplot')", "a style sheet"),
    ("sns.set_theme()", "a seaborn theme"),
    ("ax.text(0, 0, 's', fontsize=14)", "a hard-coded text size"),
    ("ax.legend(fontsize='small')", "a hard-coded text size"),
    ("ax.tick_params(labelsize=9)", "a hard-coded text size"),
    ("go.Parcoords(labelfont=dict(size=11))", "a hard-coded text size"),
    ("go.Parcoords(labelfont=dict(\n    family='Arial', size=11))", "a hard-coded text size"),
    ("ax.legend(prop=dict(size=9))", "a hard-coded text size"),
    ("ax.text(0, 0, 's', size=14)", "a hard-coded text size"),
    ("ax.text(0, 0, 's', fontdict={'fontsize': 14})", "a hard-coded text size"),
    ("ax.legend(prop={'size': 9})", "a hard-coded text size"),
    ("t.set_fontsize(9)", "a hard-coded text size"),
    ("fig.update_layout(font_size=12)", "a hard-coded text size"),
    ("fig.update_layout(title_font_size=12)", "a hard-coded text size"),
    ("plt.rc('font', size=14)", "rcParams"),
    ("with plt.rc_context({'lines.linewidth': 1}):", "rcParams"),
    ("matplotlib.rcdefaults()", "rcParams"),
    ("sns.set_style('whitegrid')", "a seaborn theme"),
    ("ax.set(xlabel='P', title='Flux')", "a title in the plot"),
    ("ax.title.set_text('Flux')", "a title in the plot"),
    ("ax.plot(x, y, color='C1')", "matplotlib's default colours"),
    ("cmap = plt.get_cmap('tab10')", "matplotlib's default colours"),
    ("ax.plot(x, y, color='tab:blue')", "matplotlib's default colours"),
    ("COLORS = ['#1f77b4', '#ff7f0e']", "a colour of its own"),
    ("ax.plot(x, y, color='#9467bd')", "a colour of its own"),
    ("ax.plot(x, y, color='red')", "a colour of its own"),
    ("ax.bar(x, y, edgecolor='grey')", "a colour of its own"),
    ("style = {'color': 'red', 'lw': 3}", "a colour of its own"),
    ("ax.plot(x, y, 'r--')", "a colour of its own"),
    ("ax.imshow(Z, cmap='viridis')", "a colour of its own"),
    ("HEATMAP = 'Blues'", "a colour of its own"),
    ("go.Parcoords(line=dict(colorscale='YlOrRd'))", "a colour of its own"),
])
def test_each_rule_catches_what_it_names(tmp_path, line, rule):
    """The rules are not vacuous: each catches its own example, in a .py file and in a notebook."""
    py = tmp_path / "bad.py"
    py.write_text(line + "\n")
    assert any(f": {rule}: " in v for v in violations(str(py))), line
    nb = tmp_path / "bad.ipynb"
    nb.write_text(json.dumps({"cells": [{"cell_type": "code", "source": [line]}]}))
    assert any(f": {rule}: " in v for v in violations(str(nb))), line


@pytest.mark.parametrize("line", [
    "ax.text(0, 0, 's', fontsize=ANNOT_PT, fontweight='bold')",
    "rng.uniform(0, 1, size=100)",
    "fig, ax = plt.subplots(figsize=(180 * MM, 128 * MM))",
    "ax.plot(x, y, markersize=8)",
    "names = ['set_xlabel', 'set_title']",
    "x = 1  # not ax.set_title('x', fontsize=14)",
    "labelfont=plotly_font(LABEL_PT)",
    "ax.plot(x, y, color=COLOURS['blue'], lw=CURVE_PT)",
    "ax.bar(x, y, color='white', edgecolor='black')",
    "ax.plot(x, y, 'o-', color=BLACK)",
    "ax.imshow(Z, cmap=HEATMAP)",
    "df.sample(n=5, random_state=0)",
    "ax.plot(x, y, label='b')",
])
def test_the_rules_leave_house_style_code_alone(tmp_path, line):
    py = tmp_path / "ok.py"
    py.write_text(line + "\n")
    assert violations(str(py)) == [], line
