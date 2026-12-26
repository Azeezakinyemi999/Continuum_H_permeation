# References

## Foundational theory

| Source | Used for |
|---|---|
| Sieverts (1929) | Square-root pressure dependence of dissolved hydrogen |
| Richardson & Antill (1955) | Permeation through metals |
| Langmuir (1918) | Surface adsorption isotherm |
| Oriani (1970) | Local-equilibrium trapping; why trapping leaves steady flux unchanged — {doc}`STEADY_STATE` |
| McNabb & Foster (1963) | Kinetic trapping; the same steady-state result — {doc}`STEADY_STATE` |
| Strehlow & Savage (1974) | Parallel-path transport through defective coatings — {doc}`theory/level3-defective-oxide` |
| Hart (1957), Underwood (1970) | Grain-boundary diffusion and stereology |
| Palumbo & Aust (1990) | Grain-boundary structure dependence |

## Material property sources

Rows that name Hastelloy N or Incoloy 802 describe the studies archived at tag
`studies-2026-final`.

| Source | Supplies |
|---|---|
| Guo et al. (2025) | 316L diffusivity, solubility, permeability — the active study |
| Fuerst et al. (2024) | Hastelloy N permeation data |
| Schmidt et al. (1985) | Incoloy 802 (X40 NiCrAlTi 31/19) diffusivity and solubility |
| Nemanič et al. (2023), *IJHE* 48, 9723, doi:10.1016/j.ijhydene.2022.11.267 | Cr₂O₃ transport properties (Sieverts form) |
| Stöver et al. (1986) | Cr₂O₃ activation energies |
| Grant, Cummings & Blackburn (1988), *J. Nucl. Mater.* 152, 139, doi:10.1016/0022-3115(88)90319-4 | Surface dissociation rate constants, 316 steel, 502–863 K: Eq. 14 (ion-beam cleaned) for the Hastelloy N metal surface. Eq. 16 (oxidised in air) was the oxide surface until 2026-11-29 |
| Grant, Cummings & Blackburn (1987), *J. Nucl. Mater.* 149, 180, doi:10.1016/0022-3115(87)90476-4 | the 304 companion: k₁ spans 100× with surface preparation; oxidised (1 µm) k₁ = 1.43e-5 exp(−7660/T) |
| Grant (1984), PhD thesis, The Open University, doi:10.21954/ou.ro.0000de4c | oxide thicknesses (0.4 µm on 316, 1 µm on 304, SIMS) and the reading of the oxidised k₁ as molecular flow through the oxide: k₁ = P_m,ox/L_ox, P_m,ox(316) = 5.36e-11 exp(−6967/T) mol m⁻¹ s⁻¹ Pa⁻¹ |
| Serra & Perujo (1997), *J. Nucl. Mater.* 240, 215, doi:10.1016/S0022-3115(96)00679-4 | **oxide surface default (316L, Hastelloy N)**: D₂ on 25–30 nm Cr₂O₃ (XPS) on MANET, 574–746 K, 3 Pa–1 bar, surface-limited and thickness-independent: σk₁ = 4.9e-7 exp(−58383/RT) (Eq. 4); bare MANET 5.56e-7 exp(−19093/RT) |
| Esteban et al. (2002), *J. Nucl. Mater.* 300, 1, doi:10.1016/S0022-3115(01)00715-2 | **oxide and metal surface defaults (Incoloy 802)**: D₂, Incoloy 800, 427–780 K. Oxidised face (~100 nm Mn–Cr oxide) σk₁ = 2.67e-10 exp(−40.1 kJ/RT) (Eq. 4); bare face 4.14e-6 exp(−44.3 kJ/RT) (Eq. 6). The abstract swaps the two labels; the body is consistent |
| Perujo et al. (2000), *J. Nucl. Mater.* 283–287, 1292, doi:10.1016/S0022-3115(00)00180-X | Incoloy 800 oxidised by moisture: PRF ~100 (electropolished, Fe oxides) to ~1000 (chemically cleaned, Cr–Mn spinel ~100 nm), up to 1e4 at 485 °C. Printed σk₁ law contradicts its Fig. 4, which shows ~2–5e-12, flat over 525–770 K |
| Chikada et al. (2019), *Fusion Eng. Des.* 146, 450, doi:10.1016/j.fusengdes.2018.12.089 | 100 nm Cr₂O₃ on F82H: n = 0.87–0.99 and PRF ~10 at first, n = 0.58–0.73 and PRF up to 150 after growing to 150 nm; degrades to Fe₂O₃/spinel in breeder-like gas |
| Chen, Yu & Zheng (2011), *Sci. China Tech. Sci.* 54, 88 (online 2010), doi:10.1007/s11431-010-4112-3 | DFT: interstitial atomic H in Cr₂O₃; $E_D$ = 0.73 eV (70.3 kJ/mol) |

## Species of hydrogen in Cr₂O₃ (the `K_ox` calibration, {doc}`caveats`)

| Source | Finding |
|---|---|
| Stöver, Buchkremer & Hecker (1986), *Surf. Coat. Technol.* 28, 281, doi:10.1016/0257-8972(86)90085-X | permeation through chromia-scaled Cr; "the transport mechanism seems to be of an atomic nature" |
| Tanaka, Ueda, Kawamura & Maruyama (2011), *ISIJ Int.* 51, 638, doi:10.2355/isijinternational.51.638 | flux through dense Cr₂O₃ ∝ $\sqrt{p_{H_2}}$, i.e. Sieverts |
| Connétable, Young & Zhang (2025), *J. Phys. Chem. C*, doi:10.1021/acs.jpcc.5c02977 | DFT: H as H⁰/H⁺/H⁻; molecular H₂ negligible |
| Strehlow & Savage (1974), *Nucl. Technol.* 22, 127, doi:10.13182/NT74-A16282 | oxidised metals: exponent above ½, attributed to defects |
| Humrickhouse et al. (2012), INL/EXT-11-23265 | Incoloy 800H: exponent 0.85–1.05, read as surface-limited |

## Temperature dependence of Cr₂O₃ permeability (the oxide's $Q_p$)

| Source | Finding |
|---|---|
| Nemanič et al. (2023), Table 3 | Sample 4: $\Phi_{ox}$ = 3.4e-19 mol H₂ m⁻¹ s⁻¹ Pa⁻⁰·⁵, $D_{ox}$ = 9.6e-19 m²/s at 673 K — the anchor |
| Tanaka et al. (2011) | dense Cr₂O₃ scale, 1273 K: 2.1–3.5e-13 mol H₂ m⁻¹ s⁻¹ Pa⁻⁰·⁵; with Nemanič gives $Q_p$ ≈ 160 kJ/mol |
| He et al. (2014), *Fusion Eng. Des.* 89, 35, doi:10.1016/j.fusengdes.2013.11.005 | 366 nm MOCVD Cr₂O₃ on 316L: PRF 117/58/42/24 at 823–973 K; n ≈ 1 → 0.6–0.8 — the 873 K check |
| Stöver et al. (1986) | oxidised Cr, 973–1173 K: apparent $Q_p$ 100–234 kJ/mol depending on oxide damage |
| Kurokawa et al. (2004), *J. Electrochem. Soc.* 151, A1264, doi:10.1149/1.1767349 | ~100 nm Cr₂O₃/MnCr₂O₄ scale growing on 20 µm Fe-16Cr at 1073 K: 1.3e-13 mol **H** m⁻¹ s⁻¹ Pa⁻⁰·⁵ (their Eq. 12 has J_H₂ = KΔ√p/2l), i.e. 6.5e-14 per mol H₂, 4.5× above the 160 kJ/mol fit. Read off curves a decade apart (K_scale/K_Fe = 1e-4), so good to ~3× |
| Buchkremer et al. (1984), *Nucl. Technol.* 66, 550, doi:10.13182/NT84-A33477 | in-situ scales on IN-519, Incoloy 800/802, 923–1223 K: "good" scales (impeding factor > a few hundred) have apparent Q 130–180 kJ/mol and n ≈ 1; "less good" ones (< 100) keep the bare-metal Q and n = 0.6–0.7. No clear thickness effect, and a Pd film on the oxide destroys the barrier: they read the barrier as dissociation on the oxide surface, not diffusion |
| Schaefer, Stöver & Hecker (1984), *Nucl. Technol.* 66, 537, doi:10.13182/NT84-A33476 | 12 alloys, in-situ scales in reformer gas, 923–1173 K, 1 cm wall basis. Incoloy 802 impeding factors 500 / 1600 / 2500 at 650 / 800 / 900 °C (H₂-annealed first), with 2–4 µm of dense Cr₂O₃ next to the metal. n = 0.5 below ~5 bar, n = 1 above (800–900 °C) |
| T. Tanaka et al. (2017), *Fusion Eng. Des.* 124, 1046, doi:10.1016/j.fusengdes.2017.04.021 | Cr₂O₃ from oxidised Cr plating on 316 and Inconel 600, D₂, 25–4000 Pa: n ≈ 1 ("surface limited"); PRF 60–85 at 823 K, 125–200 at 923 K (316); 10–110 on Inconel 600 |
| Hollenberg, Simonen, Kalinin & Terlain (1995), *Fusion Eng. Des.* 28, 190, doi:10.1016/0920-3796(95)90039-X | barrier review, mostly aluminides. Cr₂O₃ coatings on 316 give PRF ~10 (Terai); in-pile TREXMAN ~100 with the chromia away from the Pb-17Li, ~10 against it. Separates composite-diffusion, area-defect and surface-limited (n = 1) mechanisms; barriers whose apparent Q equals the base metal's point to area defects. Warns that surface-limited lab PRFs may not survive in service, where H-covered or liquid-wetted surfaces remove the recombination limit |
| Luo, Liu & Li (2022), *J. Phys. Chem. C* 126, 9059, doi:10.1021/acs.jpcc.2c02607 | DFT, pristine Cr₂O₃(001), heterolytic path (Fig. 7): TS1 0.79 eV → H⁺+H⁻ pair at +0.42 eV/H₂ (endothermic) → H⁻ hop to O, TS2 at 1.38 eV → 2 OH at −0.49 eV/H₂. Back-recombination from the pair costs only 0.37 eV, so the effective barrier to the stable state is ~1.38 eV (133 kJ/mol), not 0.79 eV |
| Zhu et al. (2021) | Grain size from EBSD |

## Sensitivity analysis methodology

| Source | Used for |
|---|---|
| Pianosi & Wagener (2018) | PAWN index, and the dummy-parameter significance test |
| Borgonovo (2007) | The δ moment-independent importance measure |
| Puy, Lo Piano & Saltelli (2020) | Documented failure modes of PAWN — see {doc}`caveats` |

## Where the numbers actually live

Material values are not stored in this documentation. They live in each study's
own `study_config.py`, every entry carrying a `reference` field naming its source:

- [`Guo_etal_2025/study_config.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/Guo_etal_2025/study_config.py)
- [`Fuerst_et_al_2024/study_config.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/studies-2026-final/Fuerst_et_al_2024/study_config.py) and
  [`incoloy802_cr2o3/study_config.py`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/studies-2026-final/incoloy802_cr2o3/study_config.py),
  at tag `studies-2026-final`, where those two studies were archived

The full bibliography in BibTeX form, 32 entries, is
[`latex/references.bib`](https://github.com/Azeezakinyemi999/Continuum_H_permeation/blob/main/latex/references.bib).
