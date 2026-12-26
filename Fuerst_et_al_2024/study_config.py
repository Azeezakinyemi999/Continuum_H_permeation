"""
================================================================================
HASTELLOY N / Cr2O3 — Fuerst et al. 2024
================================================================================
THE INPUT FILE for the notebooks in this folder. Every material property,
operating condition and sensitivity-study parameter they run on is here.

calculations.config.model_config picks this file up when a notebook runs with this
folder as its working directory — nothing else selects it, and editing it changes
this study alone. To read it from elsewhere:

    PERMEATION_STUDY=Fuerst_et_al_2024/study_config.py python your_script.py
"""



# ==============================================================================
# 1. IDENTITY AND CONSTANTS
#
# Who this study is, and the two physical constants the rest of the file uses.
# ==============================================================================

STUDY_NAME = 'fuerst_etal_2024_model_config'

# =============================================================================
# PHYSICAL CONSTANTS
# =============================================================================
R = 8.314      # J/mol/K — Universal gas constant

F = 96485      # C/mol  — Faraday constant (for eV conversions)


# ==============================================================================
# 2. WHAT IS BEING STUDIED
#   OPERATING CONDITIONS
# ==============================================================================

CONDITIONS = {
    # ---- the operating point ----
    'T_operating':    873,              # K
    'P_upstream':     1e5,              # Pa
    'P_downstream':   0,                # Pa
    'L_metal':        1e-3,             # m
    'L_oxide':        1e-6,             # m

    # ---- the range of conditions being studied ----
    'T_range':        (573, 1273),      # K
    'P_range':        (1e-7, 1e7),      # Pa   1e-7 = UHV, 1e7 = 100 bar
    'L_metal_range':  (1e-4, 5e-3),     # m    0.1 - 5 mm
    'L_oxide_range':  (1e-9, 1e-5),     # m    1 nm - 10 um

    # ---- what a defect study varies ----
    # Defect area fraction: the fraction of the oxide area carrying a bypass path.
    'defect_fractions_compare': [0.0, 0.001, 0.01, 0.1],   # the curves a comparison draws
    'defect_fraction_range':    (1e-5, 0.5),               # swept axis, dimensionless
    'defect_limit_check':       1e-100,                    # f -> 0: L3 must collapse onto L2b
    'f_gb_max':                 0.5,                       # cap on GB volume fraction 3*d_gb/d

    # ---- sweep resolution: a plotting choice, not a condition ----
    'n_points':       40,
}

# -----------------------------------------------------------------------------
# HOW THE MODEL IS RUN — not data, and not a property of anything.
# -----------------------------------------------------------------------------
MODEL_OPTIONS = {
    # Level 3: treat a pinhole as fast metal kinetics (Sieverts) rather than using the
    # metal's own surface kinetics.
    'use_sieverts_pinhole':   False,
    # Level 4, read by the model wrappers: grain-boundary fast paths in the metal.
    'enable_gb_enhancement': True,
}

# =============================================================================
# OXIDE DEFECT PARAMETERS (Level 3, 5)
# =============================================================================
OXIDE_DEFECTS = {
    'area_fraction':    0.02,
    'type':             'mixed',
    'components': {
        'pinholes':         0.01,
        'cracks':           0.005,
        'grain_boundaries': 0.005,
    },
    'thickness_factor':   0.1,    # crack: L_crack = 0.1 × L_oxide
    'diffusivity_factor': 10,     # GB: D_gb = 10 × D_oxide
    'use_sieverts_pinhole': MODEL_OPTIONS['use_sieverts_pinhole'],
    # False = use metal surface kinetics from METALS['surface_kinetics']
    # True  = assume fast metal kinetics (Sieverts limit, no k_diss_metal needed)
}

# =============================================================================
# TWO-SIDED WALL (calculations/two_sided.py)
#
# Levels 1-6 put an oxide on the upstream face only. These keys describe the
# downstream face. All are optional: without them model_config gives a bare
# downstream face, which is the Levels 1-6 wall. Each gas is its H2 partial pressure
# only (P_upstream, P_downstream).
# =============================================================================
# Downstream oxide thickness, m. 0 = bare downstream face; e.g. 1e-6 for oxide on both faces.
CONDITIONS['L_oxide_downstream'] = 0.0

# The OXIDES entry that forms on the downstream face. None = the upstream oxide.
OXIDE_DOWNSTREAM = None

# Defects in the downstream oxide; a copy of the upstream values by default.
OXIDE_DEFECTS_DOWNSTREAM = {
    'components':         dict(OXIDE_DEFECTS['components']),
    'thickness_factor':   OXIDE_DEFECTS['thickness_factor'],
    'diffusivity_factor': OXIDE_DEFECTS['diffusivity_factor'],
}

# Model 2 downstream surface. 'finite': H recombines and leaves at the rate set by the
# downstream surface's own kinetics (metal, or downstream oxide). 'instant': the
# Levels 1-6 boundary, C = K_s sqrt(P_downstream), i.e. infinitely fast recombination.
MODEL_OPTIONS['downstream_recombination'] = 'finite'


# -----------------------------------------------------------------------------
# SUGGESTED PARAMETER RANGES — Level 5 (19 parameters)   ** TUNE ME **
# -----------------------------------------------------------------------------
SUGGESTED_RANGES_LEVEL5 = {
    # Metal transport (Incoloy 802, Schmidt 1985)
    'D_ref':        [4.285e-11, 4.285e-7],
    'E_D':          [50000, 80000],
    'K_s_ref':      [1e-4, 0.1],
    'H_s':          [1000, 50000],
  

    # Oxide transport (Cr2O3_sample4)
    # 1e-4..1e2 x default. The floor reaches the dense 2-4 um scales grown in situ at
    # 923-1173 K (Schaefer 1984: ~1000x less permeable than the thin-film data the
    # default rests on); see CHECKLIST.
    'D_ox_ref':     [9.600e-23, 9.600e-17],
    'E_D_ox':       [69000, 71000],
    # Model 1 oxide solubility is the equivalent Henry constant: the Sieverts range
    # divided by sqrt(P_cal), for a calibration pressure anywhere in 1e3-1e5 Pa.
    'K_ox_henry_ref': [0.08 / 1e5**0.5, 0.4 / 1e3**0.5],
    'H_sol_ox_henry': [20000, 170000],
   

    # Geometry and operating point — from CONDITIONS
    'metal_thickness': list(CONDITIONS['L_metal_range']),
    'oxide_thickness': list(CONDITIONS['L_oxide_range']),
    'P_upstream':      list(CONDITIONS['P_range']),

    # Oxide defects
    'f_pinhole':              [1e-5, 0.1],
    'f_crack':                [1e-5, 0.1],
    'f_gb_defect':            [1e-5, 0.1],
    'crack_thickness_factor': [0.01, 0.5],
    'gb_diffusivity_factor':  [1.0, 100.0],

    # Grain structure
    'grain_size':      [1e-5, 5e-4],
    'gb_thickness':    [3e-10, 1e-9],

    # Operating conditions
    'temperature': list(CONDITIONS['T_range']),
}

# -----------------------------------------------------------------------------
# SUGGESTED PARAMETER RANGES — Level 5L6 (27 parameters)   ** TUNE ME **
# Inherits all 19 Level 5 ranges and adds the surface-kinetics parameters.
# -----------------------------------------------------------------------------
SUGGESTED_RANGES_LEVEL5L6 = {
    # The Level 5 ranges, with the oxide solubility in Sieverts form (Model 2)
    # in place of the Henry form (Model 1).
    **{k: v for k, v in SUGGESTED_RANGES_LEVEL5.items()
       if k not in ('K_ox_henry_ref', 'H_sol_ox_henry')},
    'K_ox_ref':            [0.08, 0.4],
    'H_sol_ox':            [20000, 170000],
    # Oxide surface kinetics (Cr2O3). The default is Serra & Perujo 1997 Eq. 4 (D2 on 25-30 nm Cr2O3),
    # referred to 965 K. The top of the range, 9.487e-6, is 100x Grant 1988's oxidised-316
    # value, the default before December 2026.
    # Cr2O3 films whose flux goes as p imply a far slower surface: J/p ~ 2e-14 at 673 K
    # (Nemanic 2023), ~1e-11 to 3e-11 at 823-923 K (T. Tanaka 2017), so the floor is
    # 1e-14 at 965 K. E_diss reaches 150 kJ/mol: DFT puts the step to the stable 2 OH
    # state at 133 kJ/mol (Luo 2022), and good scales show apparent Q of 130-180
    # kJ/mol (Buchkremer 1984).
    'k_diss_ref':          [1e-14, 9.487e-6],
    'E_diss':              [40000, 150000],
    'K_eq_ref':            [1e-6, 1e-2],
    'H_eq':                [5000, 50000],
    # Metal surface kinetics (Grant 1988)
    'k_diss_metal_ref':    [1.346e-8, 1.346e-4],
    'E_diss_metal':        [70000, 100000],
    'K_eq_metal_ref':      [1e-5, 1e-1],
    'H_eq_metal':          [5000, 40000],
}
# The sweep spans the sensitivity range. Its floor (1e-14) is already surface-limited, so
# it needs no extension (the old floor, 9.5e-10, was extended x1e-5 to reach that).
CONDITIONS['k_diss_sweep_range'] = (SUGGESTED_RANGES_LEVEL5L6['k_diss_ref'][0],
                                    SUGGESTED_RANGES_LEVEL5L6['k_diss_ref'][1])


# -----------------------------------------------------------------------------
# REGIME-TARGETED SAMPLING PRESETS   ** TUNE ME **
#
# These presets were tuned when the default ranges gave a single regime (L5 ~98%
# metal-limited). Since the oxide solubility was split into Henry and Sieverts
# values (December 2026) that is no longer so: an untargeted N=300 LHS (seed 7)
# over the default ranges gives L5 defect 60%, oxide 23%, metal 17% and
# L5L6 metal 50%, surface 33%, oxide 16%. The presets' yields have fallen;
# re-tune them before the next study (CHECKLIST.md).
#
# Each preset = the base ranges with ONLY the regime-controlling parameters
# overridden, left as broad as possible so the per-regime sensitivity reflects
# genuine physics rather than the targeting itself.
# -----------------------------------------------------------------------------

def _sa_ranges_with(base, overrides):
    """``base`` ranges with ``overrides`` applied — the single preset constructor.

    Takes the base explicitly so L5 and L5L6 share one implementation instead of
    two identical helpers differing only in which ranges dict they close over.
    """
    R = {k: list(v) for k, v in base.items()}
    R.update({k: list(v) for k, v in overrides.items()})
    return R

# thick, slow oxide -> the oxide is the bottleneck
_SA_SLOW_OXIDE    = {'oxide_thickness': [1e-7, 1e-5],
                     'D_ox_ref':        [9.6e-21, 9.6e-20]}

# thin, fast metal -> the metal is NOT limiting
_SA_FAST_METAL    = {'metal_thickness': [5e-5, 5e-4],
                     'D_ref':           [4.3e-8, 4.3e-7]}

# suppress the defect bypass so flux must cross the intact oxide
_SA_DEFECTS_OFF   = {'f_pinhole':   [1e-7, 1e-5],
                     'f_crack':     [1e-7, 1e-5],
                     'f_gb_defect': [1e-7, 1e-5]}

# large defect area -> the bypass can carry the majority of the flux.
_SA_DEFECTS_LARGE = {'f_pinhole':   [0.05, 0.30],
                     'f_crack':     [0.05, 0.30],
                     'f_gb_defect': [0.05, 0.30]}

# L5L6 only — fast surface (high pressure + fast dissociation)
_SA_FAST_SURFACE  = {'P_upstream':  [1e4, 1e7],
                     'k_diss_ref':  [9.5e-8, 9.5e-6]}

# L5L6 only — slow surface (low pressure + slow dissociation on oxide and metal)
_SA_SLOW_SURFACE  = {'P_upstream':       [1e-7, 1e1],
                     'k_diss_ref':       [1e-14, 1e-10],   # the Cr2O3-like low end
                     'k_diss_metal_ref': [1.3e-10, 1.3e-7]}

REGIME_PRESETS = {
    'metal':   _sa_ranges_with(SUGGESTED_RANGES_LEVEL5L6, {}),
    'surface': _sa_ranges_with(SUGGESTED_RANGES_LEVEL5L6, _SA_SLOW_SURFACE),
    'oxide':   _sa_ranges_with(SUGGESTED_RANGES_LEVEL5L6,
                               {**_SA_DEFECTS_OFF, **_SA_SLOW_OXIDE,
                                **_SA_FAST_METAL, **_SA_FAST_SURFACE}),
}

# Level 5 presets (no surface kinetics). The L5 regimes are oxide / metal / defect
REGIME_PRESETS_L5 = {
    'metal':  _sa_ranges_with(SUGGESTED_RANGES_LEVEL5, {}),
    # same oxide-limiting intent as the L5L6 oxide preset, minus the surface block
    'oxide':  _sa_ranges_with(SUGGESTED_RANGES_LEVEL5,
                              {**_SA_DEFECTS_OFF, **_SA_SLOW_OXIDE, **_SA_FAST_METAL}),
    # large defect area AND a slow intact oxide, so the bypass actually wins
    'defect': _sa_ranges_with(SUGGESTED_RANGES_LEVEL5,
                              {**_SA_DEFECTS_LARGE, **_SA_SLOW_OXIDE}),
}

# -----------------------------------------------------------------------------
# TWO-SIDED WALL — SA ranges and regime presets   ** TUNE ME **
#
# The Level 5L6 ranges for everything the faces share and for the upstream face, plus
# the downstream oxide (suffix _dn).
# The rest of the downstream oxide (E_D_ox_dn, K_ox_ref_dn, ...) stays at its default.
# P_downstream stays at CONDITIONS['P_downstream']: log sampling cannot reach 0.
# Regimes are the five series steps: surface_up, oxide_up, metal, oxide_dn, surface_dn.
# -----------------------------------------------------------------------------
SUGGESTED_RANGES_TWO_SIDED = {
    **SUGGESTED_RANGES_LEVEL5L6,
    'oxide_thickness_dn': list(CONDITIONS['L_oxide_range']),
    'D_ox_ref_dn':        list(SUGGESTED_RANGES_LEVEL5L6['D_ox_ref']),
    'f_pinhole_dn':       list(SUGGESTED_RANGES_LEVEL5L6['f_pinhole']),
    'f_crack_dn':         list(SUGGESTED_RANGES_LEVEL5L6['f_crack']),
    'f_gb_defect_dn':     list(SUGGESTED_RANGES_LEVEL5L6['f_gb_defect']),
    'k_diss_ref_dn':      list(SUGGESTED_RANGES_LEVEL5L6['k_diss_ref']),
}

def _mirror_dn(block):
    """A preset block with every parameter that has a downstream twin moved to it."""
    return {(k + '_dn' if k + '_dn' in SUGGESTED_RANGES_TWO_SIDED else k): v
            for k, v in block.items()}

_SA_THIN_OXIDE    = {'oxide_thickness': [1e-9, 1e-8]}

REGIME_PRESETS_TWO_SIDED = {
    'metal':      _sa_ranges_with(SUGGESTED_RANGES_TWO_SIDED, {}),
    'oxide_up':   _sa_ranges_with(SUGGESTED_RANGES_TWO_SIDED,
                                  {**_SA_DEFECTS_OFF, **_SA_SLOW_OXIDE, **_SA_FAST_METAL,
                                   **_SA_FAST_SURFACE, **_mirror_dn(_SA_THIN_OXIDE)}),
    'oxide_dn':   _sa_ranges_with(SUGGESTED_RANGES_TWO_SIDED,
                                  {**_mirror_dn(_SA_DEFECTS_OFF), **_mirror_dn(_SA_SLOW_OXIDE),
                                   **_SA_FAST_METAL, **_SA_FAST_SURFACE, **_SA_THIN_OXIDE}),
    'surface_up': _sa_ranges_with(SUGGESTED_RANGES_TWO_SIDED, _SA_SLOW_SURFACE),
    # slow recombination on a thin, fast downstream oxide that covers the face
    'surface_dn': _sa_ranges_with(SUGGESTED_RANGES_TWO_SIDED,
                                  {**_mirror_dn(_SA_DEFECTS_OFF), **_SA_FAST_METAL,
                                   'P_upstream': [1e3, 1e7],
                                   'oxide_thickness_dn': [1e-9, 1e-8],
                                   'D_ox_ref_dn': [9.6e-18, 9.6e-17],
                                   'k_diss_ref_dn': [9.487e-14, 9.487e-11]}),
}


# -----------------------------------------------------------------------------
# SWEEP POINTS
# What remains here is study design, which no probe can infer.
# -----------------------------------------------------------------------------
# Temperatures for the isothermal L5 sweep. 
DEFAULT_SWEEP_TEMPERATURES = (773.0, 1073.0, 1273.0)




# ==============================================================================
# 3. WHAT THE MATERIALS ARE
#
# Measured properties, with the provenance of each measurement. Nothing here describes the
# wall being simulated — no thickness, no operating point. A material entry states what the
# substance does at a temperature; CONDITIONS above states what is being built from it.
# ==============================================================================

# =============================================================================
# METAL PROPERTIES (Level 1, 4)
# =============================================================================
METALS = {
        'Hastelloy_N_fuerst_2024': {
        'T_ref':   973,           # K
        'D_ref':   2.893e-09,     # m²/s at T_ref
        'E_D':     55900,         # J/mol
        'D_0':     2.9e-06,      # m²/s
        'K_s_ref': 0.0567,      # mol/m³/Pa^0.5 at T_ref
        'K_s0':    0.200,      # mol/m³/Pa^0.5
        'H_s':     10200,         # J/mol
        'Phi_ref': 1.5917e-10,     # mol/m/s/Pa^0.5 at T_ref
        'Q_p':     66200,         # J/mol
        'Phi_0':   5.7e-07,      # mol/m/s/Pa^0.5
        # These data were gotten from 
        # @article{fuerstHydrogenDeuteriumPermeation2024,
        # title = {Hydrogen and Deuterium Permeation in {{Hastelloy N}}},
        #   author = {Fuerst, Thomas F. and Shimada, Masashi and Gietl, Hanns and Humrickhouse, Paul W.},
        #   date = {2024-02},
        #   journaltitle = {Journal of Nuclear Materials},
        #   shortjournal = {J. Nucl. Mater.},
        #   volume = {589},
        #   pages = {154851},
        #   issn = {00223115},
        #   doi = {10.1016/j.jnucmat.2023.154851},
        #   url = {https://linkinghub.elsevier.com/retrieve/pii/S0022311523006189},
        #   urldate = {2026-07-19},
        #   abstract = {Hastelloy N was chosen as the fluoride salt-contacting structural material for the Molten Salt Reactor Experiment due to its excellent compatibility with the fuel salt FLiBe. FLiBe is currently investigated for several advanced fusion and fission reactor concepts where tritium generation in the FLiBe is anticipated. Knowledge of hydrogen transport properties through Hastelloy N is important to understand how tritium would permeate through this material and result in an unintentional release. In this study, the hydrogen and deuterium permeability, diffusivity, and solubility were measured from 500 to 700 ◦C at a primary-side pressure of 10 kPa in a wellcharacterized sample of Hastelloy N. The prepared polycrystalline Hastelloy N had C and O impurities present on the surface. These impurities were investigated using Auger Emission Spectroscopy and Ar depth profiling. The adventitious C was removed upon the first Ar sputter cycle whereas O persisted deeper into the sample. For permeation experiments, applied deuterium pressures ranged from 13 Pa to 100 kPa and deuterium transport remained in the diffusion-limited regime (J ∝ P0.5) throughout the pressure range examined. Two methods are employed to measure the effective hydrogen and deuterium diffusivity: rise and decline. The decline method produced improved statistical model fits for calculating the effective diffusion coefficient compared to the rise method. The resultant transport properties compared well to published values for other nickel alloys.},
        #   langid = {english},
        #   file = {/Users/akinyemi.az/Zotero/storage/9NYFPMTG/Fuerst et al. - 2024 - Hydrogen and deuterium permeation in Hastelloy N.pdf;/Users/akinyemi.az/Zotero/storage/PMQW9EFQ/1-s2.0-S0022311523006189-mmc1.xlsx}
        
        # ---------------------------------------------------------------
        # SURFACE KINETICS — metal surface (for pinhole paths, L1+L6)
        # ---------------------------------------------------------------
        'surface_kinetics': {
            'T_ref':            965,        # K
            'k_diss_metal_ref': 1.346e-06,      # mol/m²/s/Pa at T_ref
            'E_diss_metal':     81560,      # J/mol
            'K_eq_metal_ref':   1e-03,       # Pa⁻¹ at T_ref PLACEHOLDER
            'H_eq_metal':       15000,      # J/mol PLACEHOLDER
            'reference':        'clean metal surface condition(metal_316_steel_Grant1988): Grant 1988: Grant DM, Cummings DL, Blackburn DA	J. Nuclear Materials 152	1988	DOI: 10.1016/0022-3115(88)90319-4	316 steel H₂ transport. ONLY source with full surface kinetics k1 (3 conditions).	Metals + Surface Kinetics',
        },

        'pressure':       [],
        'reference':      'Schmidt 1985	Schmidt H, Batfalsky P	J. Nuclear Materials 131	1985		H₂ and T₂ permeation in 30+ heat-resistant alloys. Full D+Ks+Phi for many Ni-Cr alloys.	Metals: X40 NiCrAlTi (Incoloy 802) — use as primary reference for Incoloy 800.',
        'temperature_range': [1023, 1223],
        'data_pressure_range': [1.33e2, 1e5],
        'sample_thickness': [5e-3],
        'gas':            'H₂',
        'Notes':          'Phi_ref = D_ref * Ks_ref.',
    }
}

# =============================================================================
# OXIDE PROPERTIES (Level 2a, 2b, 3)
# =============================================================================
OXIDES = {

        'Cr2O3_sample4': {
        # ---- Reference conditions ----
        'T_ref':       673,        # K (400 °C)
        'D_ox_ref':    9.600e-19,  # m²/s  Nemanič 2023 Table 3, Sample 4 (48 nm), as Phi_ox_ref and K_ox_ref
        'K_ox_ref':    0.35417,      # mol/m³/Pa^0.5 
        # ---- Activation energies ----
        'E_D_ox':      70434,      # J/mol (0.73 eV; DFT, Chen et al. 2011) 
        # Q_p = E_D_ox + H_sol_ox = 160 kJ/mol: a two-point Arrhenius fit of the oxide
        # permeability through Nemanic 2023 Sample 4 (3.4e-19 at 673 K) and Tanaka 2011
        # (dense Cr2O3 scale, Phi_H 1.3-2.2e-10 mol H/m/s at a_H2 = 1, i.e. 2.1-3.5e-13
        # mol H2/m/s/Pa^0.5 at 1273 K), giving 158-164 kJ/mol. With it, a 366 nm film on
        # 0.5 mm 316L at 873 K has PRF ~43, against 58 measured by He 2014; the earlier
        # 234 kJ/mol (Stover 1986's highest apparent value, the "almost undamaged" limit
        # of a 100-234 kJ/mol spread) gave ~3 there and overshoots Tanaka 500x.
        'H_sol_ox':    89566,      # J/mol — Q_p − E_D = 160000 − 70434
        # K_ox_ref / H_sol_ox above are the SIEVERTS constants (atomic H), read by Model 2
        # (the L6 family, and the two-sided wall with model=2).

        # ---- Henry form, for Model 1 (L2-L5, two-sided model=1) ----
        # Model 1 dissolves molecular H2 in the oxide, C = K P. No molecular solubility
        # of H2 in Cr2O3 has been measured: the data are Sieverts-form, and Stover 1986
        # and Tanaka 2011 find atomic transport. So this is an EQUIVALENT Henry constant,
        # matched to the Sieverts permeability at P_cal_henry, where the two oxide fluxes
        # agree (D_ox is shared, so the match is made on K). P_cal is the pressure of the
        # source data: Nemanic 2023 derived the oxide permeability from the flux at ~1 bar
        # (their Eq. 1, Table 3); oxidised Cr there shows j linear in p, attributed to
        # surface reactions.
        'P_cal_henry':    1e5,                       # Pa
        'K_ox_henry_ref': 0.35417 / 1e5**0.5,        # mol/m³/Pa  (= 1.12e-3)
        'H_sol_ox_henry': 89566,                     # J/mol, as the Sieverts fit

        # ---- Pre-exponential factors (Sieverts, Pa^0.5) ----
        'D_ox_0':      2.813e-13,   # m²/s
        'K_ox_0':      3.17e+06,    # mol/m³/Pa^0.5  = K_ox_ref exp(H_sol_ox / R T_ref)

        # ---- Permeability at T_ref (Sieverts, Pa^0.5) ----
        'Phi_ox_ref':  3.4e-19,  # mol/m/s/Pa^0.5  = D_ox_ref * K_ox_ref
        'Q_p_ox_J_per_mol': 160000,   # Nemanic 2023 (673 K) + Tanaka 2011 (1273 K)


        # ---- Provenance, NOT geometry ----
        'sample_thickness': 4.8e-08,

        # ---------------------------------------------------------------
        # SURFACE KINETICS — oxide surface (gas–oxide interface, L6)
        # Used by: get_all_properties → solve_steady_state_flux,
        #          solve_steady_state_flux_L2aL6, calculate_path_flux_L6,
        #          calculate_path_flux_L346_v2
        # Arrhenius form:
        #   k_diss(T) = k_diss_ref × exp(-E_diss/R  × (1/T - 1/T_ref))
        #   K_eq(T)   = K_eq_ref   × exp(-H_eq/R    × (1/T - 1/T_ref))
        #   k_recomb  = k_diss / K_eq  (derived)
        # ---------------------------------------------------------------
        'surface_kinetics': {
            # k_diss is Serra & Perujo 1997, J. Nucl. Mater. 240:215, doi:10.1016/S0022-3115(96)00679-4, Eq. 4:
            # sigma_k1 = 4.9e-7 exp(-58383/RT)
            # mol/m²/s/Pa, D2 on 25-30 nm Cr2O3 (XPS) grown on MANET steel in wet H2, 574-746 K,
            # 3 Pa-1 bar, surface-limited (flux ~ p, independent of membrane thickness).
            # The law is evaluated at 965 K so the SA ranges keep their reference temperature.
            # It replaces Grant 1988 Eq. 16 (316 oxidised in air), which Grant's thesis reads
            # as molecular flow through a 0.4 um oxide, 1e2-1e4x faster than measured Cr-oxide
            # surfaces. See CHECKLIST.
            'T_ref':       965,         # K (reference only; see above)
            'k_diss_ref':  3.3873e-10,    # mol/m²/s/Pa at T_ref
            'E_diss':      58383,       # J/mol
            # PLACEHOLDER. 3.64e-5 at 965 K keeps K_eq(T) as it was (1e-4 at 1623 K).
            'K_eq_ref':    3.64e-5,     # Pa⁻¹ at T_ref
            'H_eq':        20000,       # J/mol PLACEHOLDER
            'reference':   'Serra & Perujo 1997, J. Nucl. Mater. 240:215, doi:10.1016/S0022-3115(96)00679-4, Eq. 4',
        },

        # ---- Metadata ----
        'reference': (
            "Nemanic et al. 2023 Table 3 Sample 4 (Phi, D at 673 K), Tanaka et al. 2011 (Phi at 1273 K, with Nemanic giving Q_p) and Chen et al. 2011 (E_D, DFT)"
        ),
        # Validity range of the Nemanic/Stover data
        'temperature_range':  [473, 773],
    },
    
}

MICROSTRUCTURE = {
    'grain_size':          100e-6,      # m  (midpoint 50-150 um, Zhu 2021)
    'gb_thickness':        0.5e-9,      # m  (unchanged -- no Has-N measurement)
    'grain_shape':         'equiaxed',  # confirmed Zhu 2021
    'gb_type':             'LAGB',     # ~50% Sigma3 (0 eV) + ~50% HAGB (0.27 eV)
}

