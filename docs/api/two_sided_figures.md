# `two_sided_figures` — the figures of the two-sided wall

The figures of `effect-of-downstream-oxide.ipynb`, as package functions in the house style
({doc}`plotting`). The notebook computes every flux with `sensitivity.two_sided_model_wrapper`
({doc}`two_sided`) and passes the results in; each function returns a list of `Panel`s for
`plotting.output.save_panels`, with a caption whose numbers come from those results. Nothing here
computes a flux.

| Figure | Function |
| --- | --- |
| A fixed total of oxide split between the two faces | `split_panels` |
| An oxide added on the downstream face, columns flux and mixed limit | `add_downstream_panels` |
| Maps over the upstream and downstream pinhole fractions | `pinhole_map_panels` |
| How the pinholes of the two faces line up | `overlap_panels` |
| A downstream pressure that is not vacuum | `downstream_pressure_panels` |

The curves of one figure are conditions (upstream pressures, which faces carry oxide), so they are
black, told apart by line style and marker, and named at whichever end they are further apart;
where they crowd at both ends they get a key below the plot. Limits are grey: dashed lines for a
bare metal obeying Sieverts' law and for "no change", and for the mixed limit a dashed line or, where
it is drawn against the columns flux, a shaded band up to it. The maps shade from white to blue
(`plotting.colours.HEATMAP`), with each cell centred on its value on the log axes.

```{eval-rst}
.. automodule:: calculations.two_sided_figures
   :members:
   :member-order: bysource
```
