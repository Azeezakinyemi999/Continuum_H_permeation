# The continuum model against Röhrig et al. (1975), Incoloy 800

Source: H.D. Röhrig, R. Hecker, J. Blumensaat, J. Schaefer, Nucl. Eng. Des. 34 (1975) 157–167,
doi:10.1016/0029-5493(75)90164-8.
- **Fig. 1:** hydrogen permeation through an Incoloy 800 tube (o.d. 33.3 mm, wall 3.3 mm) in dry Ar/H2,
  at 950, 900, 850, 800, 750, 700 and 600 °C and 0.5–500 mbar H2.
- **The crop:** `../../pinhole-literature/Rohrig-pressure-across-alloy.pdf` is the same figure, annotated.

## 1. Reading the figure: `digitise_rohrig1975.py`

```bash
python digitise_rohrig1975.py \
  "/path/to/Röhrig et al. 1975.pdf" ..        # the paper itself (not included here)
```

**Input.** The 300 dpi scan embedded in the PDF (page 5, journal p. 161).

**Axes.** Fitted to every tick mark, with the minor ticks included:
- x axis: 28 of 35 ticks, rms 1.9 px;
- y axis: 22 of 28 ticks, rms 1.8 px.

Hand-drawn ticks more than 3.5 px off were dropped.

**Markers.** For each marker:
1. A seed was placed by eye.
2. The script moves it to the best match of that isotherm's own legend symbol within 12 px. No seed moved more than 4.1 px; match scores are 0.49–0.94.
3. One candidate was rejected: a guide-line crossing.

**Outputs** in `..`:
- `rohrig1975_fig1_digitised.csv`: 84 points.
- `rohrig1975_fig1_digitised.json`: the same points, with the calibration and provenance.
- `rohrig1975_fig1_digitised_overlay.png`: every point drawn on the figure, for checking.

**Reading uncertainty.** About 0.02 decades in P and J.

**Units.** J is taken as cm³(STP)/(m² h): J [mol m⁻² s⁻¹] = J / 22414 / 3600.

## 2. Comparison with the model: `fig_rohrig_check.py`

```bash
REPO=/path/to/Continuum_H_permeation-report-2026-11-30   # tag report-2026-11-30 (see the top README)
PERMEATION_STUDY=$REPO/incoloy802_cr2o3/study_config.py python \
  fig_rohrig_check.py $REPO ../rohrig1975_fig1_digitised.csv ..
```

The script does four things:
- **One power law per isotherm:** fits n and its standard error.
- **Three global fits:**
  - Sieverts' law;
  - one power law;
  - the Type 1 defective-oxide model with pinholes. Its closed form is asserted to equal `calculate_parallel_path_flux`.
- **The model as configured:** runs the Incoloy 802 study (1 µm Cr2O3 with 2 % defects), Type 1 and Type 2, with a 3.3 mm wall, at the measured temperatures and pressures.
- **The model with Incoloy 800 permeability:** the same runs with the metal permeability of Incoloy 800 from Masui et al. 1979. The law is read from `../../permeability-check/scripts/literature_extra.json`. Both types depend on D and K_s only through D·K_s, so D is scaled; the oxide, the defects and the surface kinetics stay as configured.
- **Outputs:**
  - Figure 17 (a, b), the 802 input: `rohrig_flux.pdf/.png` and `rohrig_exponent.pdf/.png`, each with a `_caption.tex`;
  - Figure 17 (c, d), the Incoloy 800 permeability: `rohrig_flux_masui.*` and `rohrig_exponent_masui.*`;
  - `rohrig_table.tex`, the rows of Table 3 (one block for each metal). The report has these rows written out in the table itself, so after rerunning the script copy any new numbers into Table 3 by hand.

  (a) and (c) share the flux axis; (b) and (d) share the exponent axis.

What it found (2026-11-27):
- **Exponents.** n = 0.52–0.60 per isotherm, rising with temperature. The bend therefore has a lower activation energy than metal permeation, not the 234 kJ/mol of the model's Cr2O3.
- **Defective-oxide fit.**
  - Metal permeability: 2.5×10⁻¹⁰ mol m⁻¹ s⁻¹ Pa⁻½ at 800 °C, with 74.1 kJ/mol. This is Röhrig's own value (2.6×10⁻¹⁰ and 17.7 kcal/mol), which supports the reading.
  - Oxide: the fitted conductance does not change with temperature (activation energy at the bound of 0), with 49 % pinholes.
  - Fit quality: rms 0.031 decades, against 0.040 for one power law. The oxide is not determined by these data.
- **Model as configured.**
  - The code labels every point intact oxide / metal diffusion, in both types.
  - Exponents: Type 1 gives n = 0.50; Type 2 gives n = 0.50–0.53.
  - Flux: the model predicts 2.3–3.9 (Type 1) and 2.6–6.6 (Type 2) times less than measured, mostly because the Incoloy 802 metal input is 3.4 times below the fitted Incoloy 800 value at 800 °C.
- **With the Incoloy 800 permeability of Masui** (4.1×10⁻¹⁰ at 800 °C: 5.6× the 802 input, 1.7× the fitted value).
  - Type 2 at 700–950 °C: measured/model 0.66–0.92. n goes from 0.535 to 0.607, against 0.520–0.600 measured.
  - Type 2 at 600 °C: measured/model 3.1, with n = 0.503. The code names intact oxide / oxide diffusion as limiting at all 9 points there; elsewhere it names metal diffusion.
  - Type 1: measured/model 0.47–0.54. n = 0.50 at 700–950 °C, and 0.514 at 600 °C.
  - The scratch scan behind the choice of Masui and of keeping 2 % defects was not kept.
- **Not yet read.** Röhrig's Fig. 2: 600 °C after an accidental oxidation, with J ∝ p from about 10⁻³ to 0.5 bar.
