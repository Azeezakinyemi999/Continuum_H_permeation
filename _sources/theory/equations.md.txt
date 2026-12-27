# Equation catalogue

The theory chapters derive each level's equations in the context that motivates
them. This page is the complement: a single consolidated list of every equation
in the model, each tagged with the file and function that implements it.

## The compiled catalogue

[**Model_Equations.pdf**](../_static/Model_Equations.pdf) — the full typeset
catalogue, organised as:

| Section | Contents |
|---|---|
| 2 (Model A) | Bulk transport, Levels 1–3 |
| 3 (Model B) | Surface kinetics, Level 6 and its combinations with Levels 1–3 |
| 4–6 | Parameter values and sources, the cross-model equation map, the resistance derivation |

Every equation carries its `file → function` location, so it can be traced
directly to the implementation.

The LaTeX source is
[`latex/Model_Equations.tex`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/latex/Model_Equations.tex)
and remains the single source of truth for the typeset form; the PDF here is a
build of it. Regenerate the PDF from that source rather than editing it.

```{note}
The catalogue and the theory chapters are generated from different processes —
the chapters are re-verified against the running code by
`docs/_tools/worked_values.py`, while the PDF is compiled from LaTeX by hand.
Where the two disagree about an implementation detail, the chapters are the more
current, because their numbers fail a check when the code moves and the PDF's do
not.
```

## Quick index of the central results

| Level | Result |
|---|---|
| 1 | $J = \dfrac{D K_s}{L}\left(\sqrt{P_{\text{up}}} - \sqrt{P_{\text{down}}}\right)$ |
| 2a | $J = \dfrac{D_{ox}K_{ox}}{L_{ox}}\left(P_{\text{up}} - P_{\text{down}}\right)$ |
| 2b | $\alpha(P_{\text{up}} - P_{\text{int}}) = \beta(\sqrt{P_{\text{int}}} - \sqrt{P_{\text{down}}})$ |
| 3 | $J_{\text{total}} = \sum_i j^{(i)} f^{(i)}$ |
| 6 | $J_{\text{surf}} = k_{\text{diss}}P(1-\theta)^2 - k_{\text{recomb}}\theta^2$, with $\sqrt{P_{\text{int}}}(\theta)$ closed-form |

The metal is a perfect lattice at every level: each path's metal uses the lattice $D$
and $K_s$, with no grain-boundary fast path and no trapping ({doc}`../STEADY_STATE`).

Symbols and units are tabulated in {doc}`../PARAMETERS`; the physical reasoning
behind each is in the corresponding theory chapter.
