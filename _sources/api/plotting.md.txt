# `plotting` — the one plotting style

Every figure the package draws takes its look from `calculations/plotting/`, and nothing
outside it sets rcParams, a font size or a colour (`tests/test_plot_style.py` refuses each of
these where the code writes it out).
The rules, and what each colour means, are on {doc}`../figures-and-style`.

| Module | Holds |
| --- | --- |
| `style` | the matplotlib settings, sizes and typeface, `new_figure()`, `save()` and `check_figure()` |
| `colours` | the colour, line and marker of each model level, limiting step and SA regime |
| `axes` | ticks, limits, labels next to the data, and the key below the plot |
| `captions` | numbers and words for figure captions |
| `output` | where a notebook's figures go: `results_dir`, `Panel`, `save_panels`, `save_figure` |

Each notebook writes into one folder beside it, named after it, created relative to
the working directory — the same rule the study lookup and `RESULTS_DIR` follow:

```python
from calculations.plotting.output import results_dir, save_panels

FIGS = results_dir("Proposal")            # -> Proposal-results/
save_panels(level1_panels(...), "Level1_Perfect_Metal", FIGS)
```

A plot function returns its panels, one `Panel` per figure; `save_panels` writes each as
`<figure>-<panel>.pdf`, a 600 dpi `.png` and `<figure>-<panel>_caption.tex`, and returns
an empty list for a plot that drew nothing rather than raising.

```{eval-rst}
.. automodule:: calculations.plotting.style
   :members:
   :member-order: bysource

.. automodule:: calculations.plotting.colours
   :members:
   :member-order: bysource

.. automodule:: calculations.plotting.axes
   :members:
   :member-order: bysource

.. automodule:: calculations.plotting.captions
   :members:
   :member-order: bysource

.. automodule:: calculations.plotting.output
   :members:
   :member-order: bysource
```
