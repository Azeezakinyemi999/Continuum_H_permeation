import numpy as np
# Material data comes straight from model_config, the authoritative source. This
# used to route through data/oxide_properties.py and data/material_data.py, which
# were three-line aliasing shims that each imported the same name twice —
# from model_config and then from fuerst_etal_2024_model_config — so the second
# silently shadowed the first and MATERIALS held only the Fuerst alloy. That made
# model_config's own active metal unreachable by name.
from calculations.config.model_config import CONDITIONS, METALS, OXIDES, _henry_solubility
from calculations.utils import arrhenius

def molecular_diffusion_flux(D_ox, K_ox, oxide_thickness, P_up, P_down):
    """
    Calculate flux through oxide layer via molecular diffusion.
    
    This is fundamentally different from metal permeation:
    - H2 molecules diffuse intact (don't dissociate)
    - Concentration is linear in pressure (Henry's law)
    - Results in flux linear in pressure difference
    
    Parameters
    ----------
    D_ox : float
        Molecular diffusion coefficient in oxide (m²/s)
    K_ox : float
        Henry's law constant for H2 in oxide (mol/m³/Pa)
    oxide_thickness : float
        Oxide layer oxide_thickness (m)
    P_up : float
        Upstream pressure (Pa)
    P_down : float
        Downstream pressure (Pa)
    
    Returns
    -------
    float
        Flux through oxide (mol/m²/s)
    
    Physics Note
    ------------
    C = K_ox * P (Henry's law, NOT Sieverts' law)
    J = -D * dC/dx = D * (C_up - C_down) / oxide_thickness
    """

    if oxide_thickness <= 0:
        raise ValueError("Oxide oxide_thickness must be positive")
    if P_up < P_down:
        raise ValueError("Upstream pressure must be >= downstream pressure")


    # Henry's law: concentration linear in pressure
    C_up = K_ox * P_up      # mol/m³
    C_down = K_ox * P_down  # mol/m³
    
    # Fick's first law with linear concentration gradient
    flux = D_ox * (C_up - C_down) / oxide_thickness  # mol/m²/s
    
    return flux


def calculate_oxide_resistance(D_ox, K_ox, oxide_thickness):
    r"""
    Calculate permeation resistance of oxide layer.
    
    Resistance is defined such that:
    Flux = ΔP / Resistance
    
    For molecular (Henry's-law) transport the resistance is independent of
    pressure:

    .. math::

        R_{ox} = \frac{L_{ox}}{D_{ox} K_{ox}}
    
    Parameters
    ----------
    D_ox : float
        Molecular diffusion coefficient in oxide (m²/s)
    K_ox : float
        Henry's law constant (mol/m³/Pa)
    oxide_thickness : float
        Oxide oxide_thickness (m)
    
    Returns
    -------
    float
        Oxide resistance (Pa·s·m²/mol)
    
    Note
    ----
    This resistance is pressure-independent (linear transport)
    """
    if D_ox <= 0 or K_ox <= 0:
        raise ValueError("D_ox and K_ox must be positive")
    if oxide_thickness <= 0:
        raise ValueError("Thickness must be positive")
    resistance = oxide_thickness / (D_ox * K_ox)  # Pa·s·m²/mol
    
    return resistance


def calculate_metal_resistance(D_metal, K_s_metal, metal_thickness, P_interface):
    r"""
    Calculate permeation resistance of metal layer.
    
    The metal resistance depends on the interface pressure, because Sieverts'
    law makes the flux law nonlinear in :math:`P`.
    This is a KEY DIFFERENCE from oxide resistance.
    
    Parameters
    ----------
    D_metal : float
        Atomic diffusion coefficient in metal (m²/s)
    K_s_metal : float
        Sieverts' constant (mol/m³/Pa^0.5)
    metal_thickness : float
        Metal metal_thickness (m)
    P_interface : float
        Pressure at oxide/metal interface (Pa)
    
    Returns
    -------
    float
        Metal resistance at given interface pressure (Pa·s·m²/mol)
    
    Physics Note
    ------------
    For metal with Sieverts' law:
    J = (D * K_s / metal_thickness) * (√P_up - √P_down)
    
    Linearizing around P_interface:
    .. math::

        R_{metal} \approx \frac{2 L \sqrt{P_{int}}}{D K_s}
    
    This is an approximation valid for small ΔP across metal.
    """
    if P_interface <= 0:
        raise ValueError("Interface pressure must be positive")
    if D_metal <= 0 or K_s_metal <= 0:
        raise ValueError("D_metal and K_s_metal must be positive")
    if metal_thickness <= 0:
        raise ValueError("Thickness must be positive")

    # Effective permeability at interface pressure
    # Factor of 2 comes from derivative of √P: i used taylor expansion for this calculation
    effective_permeability = (D_metal * K_s_metal) / (2* np.sqrt(P_interface))
    
    resistance = metal_thickness / effective_permeability  # Pa·s·m²/mol
    
    return resistance



def _warn_if_extrapolating(material_data, temperature_K):
    """Print a warning when T falls outside the window the data were measured over.

    Both materials carry a 'temperature_range'; the metal's was called 'temp_range' and
    was read by nothing, so a metal extrapolation was silent while an oxide one warned.
    The 316L study operates 50 K above its metal's measured ceiling; the Hastelloy N and
    Incoloy 802 studies, archived at tag studies-2026-final, ran 150 K below their metals'
    floor, the least forgiving direction for an Arrhenius extrapolation.

    print(), not warnings.warn: the model is usually called with warnings silenced, and
    an extrapolation is exactly what should still get through. A material with no window
    recorded is not second-guessed.
    """
    window = material_data.get('temperature_range')
    if not window:
        return
    T_min, T_max = window
    if not (T_min <= temperature_K <= T_max):
        print(f"Warning: Temperature {temperature_K}K outside validated range "
              f"[{T_min}, {T_max}]K")


def get_oxide_properties_at_T(oxide_name, temperature_K, oxides=None):
    """
    Calculate temperature-dependent oxide properties for MODEL 1 (Levels 2-3).

    ``K_ox`` is the Henry-form solubility of molecular H2, mol/m³/Pa, from
    ``K_ox_henry_ref``/``H_sol_ox_henry``. It is not the Sieverts ``K_ox_ref`` that
    Model 2 reads (``surface_kinetics.get_all_properties``): the two constants have
    different units and are calibrated separately (see docs/caveats.md).

    Uses reference-temperature Arrhenius format:
        k(T) = k_ref × exp((-E/R) × (1/T - 1/T_ref))

    Parameters
    ----------
    oxide_name : str
        Name of oxide material (e.g., 'Cr2O3')
    temperature_K : float
        Temperature in Kelvin
    oxides : dict, optional
        Registry to look ``oxide_name`` up in. Defaults to model_config.OXIDES;
        pass another study's OXIDES dict to resolve names it defines instead.

    Returns
    -------
    dict
        D_ox [m²/s] and K_ox [mol/m³/Pa, Henry] at the specified temperature
    """
    oxides = OXIDES if oxides is None else oxides
    if oxide_name not in oxides:
        raise ValueError(f"Unknown oxide material: {oxide_name}. "
                         f"Known: {sorted(oxides)}. Pass oxides=<dict> to use a "
                         f"different registry.")

    oxide_data = oxides[oxide_name]
    R = 8.314  # J/mol/K
    T_ref = oxide_data['T_ref']

    # Check temperature range
    _warn_if_extrapolating(oxide_data, temperature_K)
    
    # Calculate temperature-dependent properties
    K_henry_ref, H_henry = _henry_solubility(oxide_data, oxide_name)
    D_ox = arrhenius(oxide_data['D_ox_ref'], oxide_data['E_D_ox'], temperature_K, T_ref)
    K_ox = arrhenius(K_henry_ref, H_henry, temperature_K, T_ref)

    return {
        'D_ox': D_ox,
        'K_ox': K_ox,
        # Carried through for the solvers, which take geometry in this dict — but it is
        # the OPERATING geometry from CONDITIONS, not a property of the oxide at T. The
        # oxide's own 'sample_thickness' records the sample the data came from and is
        # deliberately not read here.
        'thickness': CONDITIONS['L_oxide'],
    }


def get_metal_properties_at_T(metal_name, temperature_K, metals=None):
    """
    Calculate temperature-dependent metal properties.
    Using your Level 1 material data.

    Parameters
    ----------
    metal_name : str
        Name of metal (e.g., '316L_Guo_2025')
    temperature_K : float
        Temperature in Kelvin
    metals : dict, optional
        Registry to look ``metal_name`` up in. Defaults to model_config.METALS;
        pass another study's METALS dict to resolve names it defines instead.

    Returns
    -------
    dict
        Contains D_metal, K_s_metal at specified temperature
    """
    metals = METALS if metals is None else metals
    if metal_name not in metals:
        raise ValueError(f"Unknown metal material: {metal_name}. "
                         f"Known: {sorted(metals)}. Pass metals=<dict> to use a "
                         f"different registry.")

    metal_data = metals[metal_name]
    _warn_if_extrapolating(metal_data, temperature_K)
    R = 8.314  # J/mol/K
    T_ref = metal_data['T_ref']
    
    # From your Level 1 implementation
    # D_metal = metal_data['D_0'] * np.exp(-metal_data['E_D'] / (R * temperature_K))
    # K_s_metal = metal_data['K_s0'] * np.exp(-metal_data['H_s'] / (R * temperature_K))

    # Reference-temperature Arrhenius form
   
    # D_metal = metal_data['D_ref'] * np.exp((-metal_data['E_D'] / R) * (1/temperature_K - 1/T_ref))
    # K_s_metal = metal_data['K_s_ref'] * np.exp((-metal_data['H_s'] / R) * (1/temperature_K - 1/T_ref))

    D_metal = arrhenius( metal_data['D_ref'], metal_data['E_D'], temperature_K, T_ref)
    K_s_metal = arrhenius( metal_data['K_s_ref'], metal_data['H_s'], temperature_K, T_ref)
    return {
        'D_metal': D_metal,
        'K_s_metal': K_s_metal
    }

def compare_resistances(oxide_props, metal_props, P_interface):
    """
    Compare oxide and metal resistances to identify limiting mechanism.
    
    Parameters
    ----------
    oxide_props : dict
        Contains D_ox, K_ox, thickness
    metal_props : dict
        Contains D_metal, K_s_metal, thickness  
    P_interface : float
        Interface pressure (Pa)
    
    Returns
    -------
    dict
        Contains R_oxide, R_metal, ratio, limiting_mechanism
    """
    R_oxide = calculate_oxide_resistance(
        oxide_props['D_ox'],
        oxide_props['K_ox'],
        oxide_props['thickness']
    )
    
    R_metal = calculate_metal_resistance(
        metal_props['D_metal'],
        metal_props['K_s_metal'],
        metal_props['thickness'],
        P_interface
    )
    
    ratio = R_oxide / R_metal
    
    # Classify regime based on resistance ratio
    if ratio > 10:
        limiting = "oxide_limited"
    elif ratio < 0.5:
        limiting = "metal_limited"
    else:
        limiting = "transition_regime"
    
    return {
        'R_oxide': R_oxide,
        'R_metal': R_metal,
        'ratio': ratio,
        'limiting_mechanism': limiting,
        'P_interface': P_interface
    }

def calculate_transition_pressure(oxide_props, metal_props):
    """
    Estimate the pressure where oxide and metal resistances are equal. This is approximately where the transition occurs.
    
    Parameters
    ----------
    oxide_props : dict
        Contains D_ox, K_ox, thickness
    metal_props : dict
        Contains D_metal, K_s_metal, thickness
    
    Returns
    -------
    float
        Approximate transition pressure (Pa)
    """
    # At transition: R_oxide = R_metal
    # X_ox/(D_ox*K_ox) = (X_metal*2*√P_trans)/(D_metal*K_s_metal)
    # Solving for P_trans:
    
    numerator = (oxide_props['thickness'] * metal_props['D_metal'] * metal_props['K_s_metal'])**2
    denominator = (2 * oxide_props['D_ox'] * oxide_props['K_ox'] * metal_props['thickness'])**2
    
    P_transition = numerator / denominator
    
    return P_transition

def pressure_dependence_analysis(P_range, oxide_props, metal_props, T_K, P_down=0):
    """
    Analyze how system behavior changes with pressure.
    Useful for understanding regime transitions.
    
    Parameters
    ----------
    P_range : array-like
        Range of upstream pressures to analyze (Pa)
    oxide_props : dict or str
        Oxide properties dict or material name
    metal_props : dict or str
        Metal properties dict or material name
    T_K : float
        Temperature in Kelvin
    
    Returns
    -------
    dict
        Arrays of fluxes, resistances, and regime classifications
    """
    # Handle material names or property dicts
    if isinstance(oxide_props, str):
        oxide_props = get_oxide_properties_at_T(oxide_props, T_K)
    if isinstance(metal_props, str):
        metal_data = get_metal_properties_at_T(metal_props, T_K)
        metal_props = {
            'D_metal': metal_data['D_metal'],
            'K_s_metal': metal_data['K_s_metal'],
            'thickness': 1e-3  # Default 1mm metal thickness
        }
    
    results = {
        'pressures': P_range,
        'oxide_fluxes': [],
        'regimes': [],
        'R_oxide_values': [],
        'R_metal_values': []
    }
    
    for P in P_range:
        # Calculate oxide-only flux for comparison
        flux_oxide = molecular_diffusion_flux(
            oxide_props['D_ox'],
            oxide_props['K_ox'],
            oxide_props['thickness'],
            P, P_down
        )
        results['oxide_fluxes'].append(flux_oxide)
        
        # Compare resistances
        comparison = compare_resistances(oxide_props, metal_props, P)
        results['regimes'].append(comparison['limiting_mechanism'])
        results['R_oxide_values'].append(comparison['R_oxide'])
        results['R_metal_values'].append(comparison['R_metal'])
    
    return results