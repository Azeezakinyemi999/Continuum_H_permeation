"""
surface_kinetics.py
===================
Importable module for hydrogen permeation surface kinetics models.

Hierarchy
---------
L1+L6  : Perfect metal + surface kinetics (no oxide)
L2a+L6 : Perfect oxide + surface kinetics (no metal block)
L2+L6  : Perfect oxide + perfect metal + surface kinetics
L3+L6  : Defective oxide + perfect metal + surface kinetics (the full model)

The metal is always a perfect lattice: hydrogen diffuses through it with its lattice
diffusivity, with no grain-boundary fast paths.

Usage
-----
    from calculations.surface_kinetics import solve_steady_state_flux_L1L6
    from calculations.surface_kinetics import calculate_mixed_defect_flux_L6
"""

# =============================================================================
# Imports
# =============================================================================
import numpy as np
from scipy.optimize import brentq
from calculations.config.model_config import get_surface_kinetics_from_config
from calculations.config.model_config import CONDITIONS, METALS, OXIDES

R = 8.314  # J/(mol·K)


# =============================================================================
# SECTION 1: Shared Helpers
# Used by all model levels
# =============================================================================

#: Floor of the coverage bracket. When dissociation cannot keep up with transport
#: (ultra-low P_up, high T, weak adsorption) the steady coverage sits far below the
#: old 1e-10 floor -- 9e-11 at 923 K and 1e-7 Pa on the Hastelloy N wall (a study archived at tag
#: studies-2026-final), 2e-13 at 1273 K
#: -- and the bracket then held no root at all.
THETA_FLOOR = 1e-300


def solve_coverage(residual, args=(), theta_max=1.0 - 1e-10):
    r"""Steady-state surface coverage :math:`\theta`: the root of ``residual``.

    The bracket runs from :data:`THETA_FLOOR` to ``theta_max``. Every residual here is
    net dissociation minus the flux drained into the solid, which is positive as
    :math:`\theta \to 0` (the surface fills) and negative as :math:`\theta \to 1`, so
    the bracket always holds the root. The tolerance is relative, because brentq's
    default absolute ``xtol`` of 2e-12 exceeds a coverage of 1e-13 and would return it
    with no correct digits.
    """
    return brentq(residual, THETA_FLOOR, theta_max, args=args, xtol=THETA_FLOOR)


def get_all_properties(oxide_name, metal_name, temperature_K,
                       oxides=None, metals=None):
    """
    Look up and compute all transport properties from model_config.

    Returns surface kinetics, oxide transport, and metal transport
    at the given temperature via Arrhenius correction.

    oxides, metals : dict, optional
        Registries to resolve the names in. Default to model_config.OXIDES /
        METALS; pass another study's dicts to resolve names it defines instead.
    """
    oxides = OXIDES if oxides is None else oxides
    metals = METALS if metals is None else metals
    surfraction_kin = get_surface_kinetics_from_config(oxide_name, temperature_K, oxides)

    oxide_data = oxides[oxide_name]
    T_ref_ox = oxide_data['T_ref']
    D_ox = oxide_data['D_ox_ref'] * np.exp((-oxide_data['E_D_ox'] / R) * (1/temperature_K - 1/T_ref_ox))
    K_ox = oxide_data['K_ox_ref'] * np.exp((-oxide_data['H_sol_ox'] / R) * (1/temperature_K - 1/T_ref_ox))
    L_ox = CONDITIONS['L_oxide']

    metal_data = metals[metal_name]
    T_ref_m = metal_data['T_ref']
    D_m   = metal_data['D_ref']  * np.exp((-metal_data['E_D'] / R) * (1/temperature_K - 1/T_ref_m))
    K_s_m = metal_data['K_s_ref'] * np.exp((-metal_data['H_s']  / R) * (1/temperature_K - 1/T_ref_m))

    return {
        'k_diss':   surfraction_kin['k_diss'],
        'k_recomb': surfraction_kin['k_recomb'],
        'K_eq':     surfraction_kin['K_eq'],
        'D_ox': D_ox, 'K_ox': K_ox, 'L_ox': L_ox,
        'D_m':  D_m,  'K_s_m': K_s_m,
    }


def compute_permeances(props, L_m):
    """Return oxide permeance α and metal permeance β from a props dict."""
    alpha = props['D_ox'] * props['K_ox'] / props['L_ox']
    beta  = props['D_m']  * props['K_s_m'] / L_m
    return alpha, beta


def g_theta(theta, K_eq):
    r"""
    Surface isotherm: converts coverage θ to effective √P at the surface.

    .. math::

        g(\theta) = \frac{\theta}{(1-\theta)\sqrt{K_{eq}}}
              = \sqrt{P_{virtual}(\theta)}

    """
    if theta >= 1.0:
        return np.inf
    return theta / ((1.0 - theta) * np.sqrt(K_eq))


def sqrt_P_int_from_theta(theta, alpha, beta, K_eq, P_down):
    r"""
    Analytical oxide-metal interface pressure from flux balance (L2+L6).

    .. math::

        \sqrt{P_{int}} = \frac{\alpha\,g(\theta)
                       + \beta\sqrt{P_{down}}}{\alpha + \beta}

    """
    g = g_theta(theta, K_eq)
    return (alpha * g + beta * np.sqrt(P_down)) / (alpha + beta)


def surface_resistance(k_diss, K_eq, P_up, theta, eps_theta=1e-12, eps_rate=1e-300):
    r"""
    Differential resistance of the dissociation step, in the units of 1/α and 1/β.

    The oxide and the metal are linear in :math:`\sqrt{P}`,
    :math:`J = \alpha\,(g - \sqrt{P_{int}}) = \beta\,(\sqrt{P_{int}} - \sqrt{P_{down}})`,
    so :math:`1/\alpha` and :math:`1/\beta` are resistances per unit of
    :math:`\sqrt{P}` [m² s Pa^½ / mol]. The surface delivers the virtual pressure
    :math:`g(\theta) = \theta/((1-\theta)\sqrt{K_{eq}})` to the layers behind it,
    and its resistance on the same scale is :math:`-dg/dJ_{surf}`:

    .. math::

        r_{surf} = \frac{dg/d\theta}{-dJ_{surf}/d\theta}
                 = \frac{1}{2\,k_{diss}\sqrt{K_{eq}}\,(1-\theta)^2
                          \left[P_{up}(1-\theta) + \theta/K_{eq}\right]}

    With all three resistances in one unit, :math:`r_i/\sum r` is step *i*'s
    degree of rate control, :math:`\partial\ln J/\partial\ln k_i` (Campbell):
    scaling :math:`k_{diss}` (at fixed :math:`K_{eq}`), α and β together scales J
    at fixed θ, so the three fractions sum to exactly 1, and the step with the
    largest one is the one whose speed-up would raise the flux most.

    The reciprocal of the forward rate, :math:`1/(k_{diss}P_{up}(1-\theta)^2)`,
    is not a substitute: its units are m² s/mol, not m² s Pa^½/mol, so it cannot
    be added to 1/α and 1/β. Near equilibrium it is smaller than
    :math:`r_{surf}` by :math:`\sqrt{P_{up}}/2` (158× at 1 bar).
    """
    theta_c = min(max(theta, 0.0), 1.0 - eps_theta)
    vacant  = max(1.0 - theta_c, eps_theta)
    rate    = 2.0 * k_diss * np.sqrt(K_eq) * vacant**2 * (max(P_up, 0.0) * vacant
                                                          + theta_c / K_eq)
    return 1.0 / max(rate, eps_rate)


def surface_flux(theta, P_up, k_diss, K_eq):
    """Langmuir-Hinshelwood net dissociation flux at the gas-surface interface."""
    k_recomb = k_diss / K_eq
    return k_diss * P_up * (1 - theta)**2 - k_recomb * theta**2


def oxide_flux(theta, alpha, beta, K_eq, P_down):
    """Oxide diffusion flux using the oxide-metal interface pressure (L2+L6 form)."""
    g        = g_theta(theta, K_eq)
    sqrt_P_int = sqrt_P_int_from_theta(theta, alpha, beta, K_eq, P_down)
    return alpha * (g - sqrt_P_int)


def metal_flux(theta, alpha, beta, K_eq, P_down):
    """Metal diffusion flux using the oxide-metal interface pressure (L2+L6 form)."""
    sqrt_P_int  = sqrt_P_int_from_theta(theta, alpha, beta, K_eq, P_down)
    sqrt_P_down = np.sqrt(P_down)
    return beta * (sqrt_P_int - sqrt_P_down)


def surface_flux_residual(theta, P_up, alpha, beta, P_down, k_diss, K_eq):
    """Root-finding residual for L2+L6: J_surface - J_oxide = 0."""
    return surface_flux(theta, P_up, k_diss, K_eq) - oxide_flux(theta, alpha, beta, K_eq, P_down)


# =============================================================================
# SECTION 2: L1+L6 — Perfect Metal + Surface Kinetics (No Oxide)
# =============================================================================

def metal_flux_L1(theta, beta, K_eq, P_down):
    """Metal flux for L1+L6: √P_int = g(θ) directly, no oxide layer."""
    return beta * (g_theta(theta, K_eq) - np.sqrt(P_down))


def surface_flux_residual_L1(theta, P_up, beta, P_down, k_diss, K_eq):
    """Residual for L1+L6: f(θ) = J_surface - J_metal = 0."""
    return surface_flux(theta, P_up, k_diss, K_eq) - metal_flux_L1(theta, beta, K_eq, P_down)


def solve_steady_state_flux_L1L6(P_up, P_down, L_m, k_diss, K_eq, D_m, K_s_m):
    """
    Solve L1+L6 steady-state flux: perfect metal + surface kinetics, no oxide.

    Parameters
    ----------
    P_up : float
        Upstream H2 pressure [Pa].
    P_down : float
        Downstream H2 pressure [Pa].
    L_m : float
        Metal thickness [m].
    k_diss : float
        Dissociation rate constant [mol/m²/s/Pa].
    K_eq : float
        Surface equilibrium constant [Pa⁻¹].
    D_m : float
        Metal diffusivity [m²/s].
    K_s_m : float
        Metal Sieverts constant [mol/m³/Pa^0.5].

    Returns
    -------
    dict
        Keys: ``theta``, ``P_int``, ``J_ss``, ``beta``, ``rate_limiting``,
        ``resistances``.
    """
    beta = D_m * K_s_m / L_m

    theta_ss = solve_coverage(surface_flux_residual_L1, args=(P_up, beta, P_down, k_diss, K_eq))

    sqrt_P_int = g_theta(theta_ss, K_eq)
    J_ss       = metal_flux_L1(theta_ss, beta, K_eq, P_down)

    R_surface = surface_resistance(k_diss, K_eq, P_up, theta_ss)
    R_metal   = 1.0 / beta
    R_total   = R_surface + R_metal

    fraction_surface = R_surface / R_total
    fraction_metal   = R_metal   / R_total

    if fraction_surface > 0.5:
        rate_limiting = 'surface'
    elif fraction_metal > 0.5:
        rate_limiting = 'metal'
    else:
        rate_limiting = 'mixed'

    return {
        'theta':         theta_ss,
        'P_int':         sqrt_P_int**2,
        'J_ss':          J_ss,
        'beta':          beta,
        'rate_limiting': rate_limiting,
        'resistances': {
            'R_surface':        R_surface,
            'R_metal':          R_metal,
            'R_total':          R_total,
            'fraction_surface': fraction_surface,
            'fraction_metal':   fraction_metal,
        },
    }


# =============================================================================
# SECTION 3: L2a+L6 — Perfect Oxide + Surface Kinetics (No Metal Block)
# =============================================================================

def oxide_flux_L2a(theta, alpha, K_eq, P_down):
    """Oxide flux for L2a+L6: √P_surf = g(θ) directly, no metal block."""
    return alpha * (g_theta(theta, K_eq) - np.sqrt(P_down))


def surface_flux_residual_L2a(theta, P_up, alpha, P_down, k_diss, K_eq):
    """Residual for L2a+L6: f(θ) = J_surface - J_oxide = 0."""
    return surface_flux(theta, P_up, k_diss, K_eq) - oxide_flux_L2a(theta, alpha, K_eq, P_down)


def solve_steady_state_flux_L2aL6(P_up, P_down, k_diss, K_eq, D_ox, K_ox, L_ox):
    """
    Solve L2a+L6 steady-state flux: perfect oxide + surface kinetics, no metal block.

    Parameters
    ----------
    P_up : float
        Upstream H2 pressure [Pa].
    P_down : float
        Downstream H2 pressure [Pa].
    k_diss : float
        Dissociation rate constant [mol/m²/s/Pa].
    K_eq : float
        Surface equilibrium constant [Pa⁻¹].
    D_ox : float
        Oxide diffusivity [m²/s].
    K_ox : float
        Oxide Sieverts constant [mol/m³/Pa^0.5].
    L_ox : float
        Oxide thickness [m].

    Returns
    -------
    dict
        Keys: ``theta``, ``P_surf``, ``J_ss``, ``alpha``, ``rate_limiting``,
        ``resistances``.
    """
    alpha = D_ox * K_ox / L_ox

    theta_ss = solve_coverage(surface_flux_residual_L2a, args=(P_up, alpha, P_down, k_diss, K_eq))

    sqrt_P_surf = g_theta(theta_ss, K_eq)
    J_ss        = oxide_flux_L2a(theta_ss, alpha, K_eq, P_down)

    R_surface = surface_resistance(k_diss, K_eq, P_up, theta_ss)
    R_oxide   = 1.0 / alpha
    R_total   = R_surface + R_oxide

    fraction_surface = R_surface / R_total
    fraction_oxide   = R_oxide   / R_total

    if fraction_surface > 0.5:
        rate_limiting = 'surface'
    elif fraction_oxide > 0.5:
        rate_limiting = 'oxide'
    else:
        rate_limiting = 'mixed'

    return {
        'theta':         theta_ss,
        'P_surf':        sqrt_P_surf**2,
        'J_ss':          J_ss,
        'alpha':         alpha,
        'rate_limiting': rate_limiting,
        'resistances': {
            'R_surface':        R_surface,
            'R_oxide':          R_oxide,
            'R_total':          R_total,
            'fraction_surface': fraction_surface,
            'fraction_oxide':   fraction_oxide,
        },
    }


# =============================================================================
# SECTION 4: L2+L6 — Perfect Oxide + Perfect Metal + Surface Kinetics
# =============================================================================

def solve_steady_state_flux(P_up, P_down, L_m, oxide_name, metal_name, temperature_K):
    """
    Solve L2+L6 using data module lookup (Arrhenius-corrected properties).

    Parameters
    ----------
    P_up : float
        Upstream H2 pressure [Pa].
    P_down : float
        Downstream H2 pressure [Pa].
    L_m : float
        Metal thickness [m].
    oxide_name : str
        Key in model_config.OXIDES.
    metal_name : str
        Key in model_config.METALS.
    temperature_K : float
        Temperature [K].

    Returns
    -------
    dict
        Keys: ``theta``, ``P_int``, ``J_ss``, ``J_surface``, ``J_oxide``,
        ``J_metal``, ``alpha``, ``beta``, ``rate_limiting``, ``resistances``.
    """
    props = get_all_properties(oxide_name, metal_name, temperature_K)
    alpha   = props['D_ox'] * props['K_ox'] / props['L_ox']
    beta    = props['D_m']  * props['K_s_m'] / L_m
    k_diss  = props['k_diss']
    K_eq    = props['K_eq']

    theta_ss = solve_coverage(surface_flux_residual, args=(P_up, alpha, beta, P_down, k_diss, K_eq))

    sqrt_P_int = sqrt_P_int_from_theta(theta_ss, alpha, beta, K_eq, P_down)
    P_int      = sqrt_P_int**2
    J_ss       = metal_flux(theta_ss, alpha, beta, K_eq, P_down)
    J_surf     = surface_flux(theta_ss, P_up, k_diss, K_eq)
    J_ox       = oxide_flux(theta_ss, alpha, beta, K_eq, P_down)

    R_surface = surface_resistance(k_diss, K_eq, P_up, theta_ss)
    R_oxide   = 1.0 / alpha
    R_metal   = 1.0 / beta
    R_total   = R_surface + R_oxide + R_metal

    fraction_surface = R_surface / R_total if R_total > 0 else 0
    fraction_oxide   = R_oxide   / R_total if R_total > 0 else 0
    fraction_metal   = R_metal   / R_total if R_total > 0 else 0

    if fraction_surface > 0.5:
        rate_limiting = 'surface (dissociation)'
    elif fraction_oxide > 0.5:
        rate_limiting = 'oxide (diffusion)'
    else:
        rate_limiting = 'metal (diffusion)'

    return {
        'theta':     theta_ss,
        'P_int':     P_int,
        'J_ss':      J_ss,
        'J_surface': J_surf,
        'J_oxide':   J_ox,
        'J_metal':   J_ss,
        'alpha':     alpha,
        'beta':      beta,
        'rate_limiting': rate_limiting,
        'resistances': {
            'R_surface':        R_surface,
            'R_oxide':          R_oxide,
            'R_metal':          R_metal,
            'R_total':          R_total,
            'fraction_surface': fraction_surface,
            'fraction_oxide':   fraction_oxide,
            'fraction_metal':   fraction_metal,
        },
    }


def solve_steady_state_flux_direct(P_up, P_down, L_m, k_diss, K_eq,
                                    D_ox, K_ox, L_ox, D_m, K_s_m):
    """
    Solve L2+L6 with direct parameter input (no data module lookup).

    Parameters
    ----------
    P_up : float
        Upstream H2 pressure [Pa].
    P_down : float
        Downstream H2 pressure [Pa].
    L_m : float
        Metal thickness [m].
    k_diss : float
        Dissociation rate constant [mol/m²/s/Pa].
    K_eq : float
        Surface equilibrium constant [Pa⁻¹].
    D_ox : float
        Oxide diffusivity [m²/s].
    K_ox : float
        Oxide Sieverts constant [mol/m³/Pa^0.5].
    L_ox : float
        Oxide thickness [m].
    D_m : float
        Metal diffusivity [m²/s].
    K_s_m : float
        Metal Sieverts constant [mol/m³/Pa^0.5].

    Returns
    -------
    dict
        Keys: ``theta``, ``P_int``, ``J_ss``, ``J_surface``, ``J_oxide``,
        ``J_metal``, ``alpha``, ``beta``, ``rate_limiting``, ``resistances``.
    """
    alpha = D_ox * K_ox / L_ox
    beta  = D_m  * K_s_m / L_m

    theta_ss = solve_coverage(surface_flux_residual, args=(P_up, alpha, beta, P_down, k_diss, K_eq))

    sqrt_P_int = sqrt_P_int_from_theta(theta_ss, alpha, beta, K_eq, P_down)
    P_int      = sqrt_P_int**2
    J_ss       = metal_flux(theta_ss, alpha, beta, K_eq, P_down)
    J_surf     = surface_flux(theta_ss, P_up, k_diss, K_eq)
    J_ox       = oxide_flux(theta_ss, alpha, beta, K_eq, P_down)

    R_surface = surface_resistance(k_diss, K_eq, P_up, theta_ss)
    R_oxide   = 1.0 / alpha
    R_metal   = 1.0 / beta
    R_total   = R_surface + R_oxide + R_metal

    fraction_surface = R_surface / R_total if R_total > 0 else 0
    fraction_oxide   = R_oxide   / R_total if R_total > 0 else 0
    fraction_metal   = R_metal   / R_total if R_total > 0 else 0

    if fraction_surface > 0.5:
        rate_limiting = 'surface'
    elif fraction_oxide > 0.5:
        rate_limiting = 'oxide'
    elif fraction_metal > 0.5:
        rate_limiting = 'metal'
    else:
        rate_limiting = 'mixed'

    return {
        'theta':     theta_ss,
        'P_int':     P_int,
        'J_ss':      J_ss,
        'J_surface': J_surf,
        'J_oxide':   J_ox,
        'J_metal':   J_ss,
        'alpha':     alpha,
        'beta':      beta,
        'rate_limiting': rate_limiting,
        'resistances': {
            'R_surface':        R_surface,
            'R_oxide':          R_oxide,
            'R_metal':          R_metal,
            'R_total':          R_total,
            'fraction_surface': fraction_surface,
            'fraction_oxide':   fraction_oxide,
            'fraction_metal':   fraction_metal,
        },
    }


# =============================================================================
# SECTION 5: L3+L6 — Defective Oxide + Perfect Metal + Surface Kinetics
# =============================================================================

def calculate_path_flux_L6(
    P_up, P_down, L_m,
    k_diss, K_eq,
    alpha,
    D_m, K_s_m,
    path_type='intact',
    k_diss_metal=None,
    K_eq_metal=None,
):
    """
    Calculate steady-state flux through a single oxide path (L3+L6).

    Supports intact, pinhole, crack, and grain boundary paths.
    For pinhole: uses metal surface kinetics if k_diss_metal/K_eq_metal
    are provided, otherwise falls back to Sieverts' law limit.

    Parameters
    ----------
    P_up : float
        Upstream H2 pressure [Pa].
    P_down : float
        Downstream H2 pressure [Pa].
    L_m : float
        Metal thickness [m].
    k_diss, K_eq : float
        Oxide surface kinetics parameters.
    alpha : float
        Oxide permeance (np.inf for pinhole).
    D_m, K_s_m : float
        Metal transport properties.
    path_type : str
        'intact', 'pinhole', 'crack', 'grain_boundary'
    k_diss_metal : float|None
        Metal surface dissociation rate [mol/m²/s/Pa].
    K_eq_metal : float|None
        Metal surface equilibrium constant [Pa⁻¹].

    Returns
    -------
    dict
        Keys: ``flux``, ``theta``, ``P_int``, ``path_type``, ``alpha``,
        ``beta``, ``kinetics_used``, ``flux_balance``, ``resistances``,
        ``rate_limiting``.
    """
    beta        = D_m * K_s_m / L_m
    sqrt_P_down = np.sqrt(max(P_down, 0))
    sqrt_P_up   = np.sqrt(max(P_up,   0))
    is_pinhole  = (path_type == 'pinhole' or alpha == np.inf or alpha > 1e10)

    # -------------------------------------------------------------------------
    # Pinhole path
    # -------------------------------------------------------------------------
    if is_pinhole:
        if k_diss_metal is not None and K_eq_metal is not None:
            k_diss_eff      = k_diss_metal
            K_eq_eff        = K_eq_metal
            use_sieverts_limit = False
        else:
            use_sieverts_limit = True

        if use_sieverts_limit:
            sqrt_P_int = sqrt_P_up
            P_int      = P_up
            J_ss       = beta * (sqrt_P_int - sqrt_P_down)
            theta_ss   = 0.0
            J_surf     = J_ss
            J_ox       = np.nan
            R_surface  = 0.0
            R_oxide    = 0.0
            R_metal    = 1.0 / beta
            R_total    = R_metal
            fraction_surface = 0.0
            fraction_oxide   = 0.0
            fraction_metal   = 1.0
            rate_limiting    = 'metal'
        else:
            def residual(theta):
                if theta <= 0 or theta >= 1:
                    return np.inf
                J_surf_loc = surface_flux(theta, P_up, k_diss_eff, K_eq_eff)
                sqrt_P_int_loc = g_theta(theta, K_eq_eff)
                J_metal_loc    = beta * (sqrt_P_int_loc - sqrt_P_down)
                return J_surf_loc - J_metal_loc

            try:
                theta_ss = solve_coverage(residual)
            except ValueError as e:
                return {
                    'flux': np.nan, 'theta': np.nan, 'P_int': np.nan,
                    'path_type': path_type, 'alpha': np.inf, 'beta': beta,
                    'error': str(e),
                }

            sqrt_P_int = g_theta(theta_ss, K_eq_eff)
            P_int      = sqrt_P_int**2
            J_ss       = beta * (sqrt_P_int - sqrt_P_down)
            J_surf     = surface_flux(theta_ss, P_up, k_diss_eff, K_eq_eff)
            J_ox       = np.nan
            R_surface  = surface_resistance(k_diss_eff, K_eq_eff, P_up, theta_ss)
            R_oxide    = 0.0
            R_metal    = 1.0 / beta
            R_total    = R_surface + R_metal
            fraction_surface = R_surface / R_total if R_total > 0 else 0
            fraction_oxide   = 0.0
            fraction_metal   = R_metal / R_total if R_total > 0 else 0
            if fraction_surface > 0.5:
                rate_limiting = 'surface'
            elif fraction_metal > 0.5:
                rate_limiting = 'metal'
            else:
                rate_limiting = 'mixed'

        return {
            'flux': J_ss, 'theta': theta_ss, 'P_int': P_int,
            'path_type': path_type, 'alpha': np.inf, 'beta': beta,
            'kinetics_used': 'sieverts' if use_sieverts_limit else 'metal',
            'flux_balance': {'J_surface': J_surf, 'J_oxide': J_ox, 'J_metal': J_ss, 'balanced': True},
            'resistances': {
                'R_surface': R_surface, 'R_oxide': R_oxide, 'R_metal': R_metal,
                'R_total': R_total, 'fraction_surface': fraction_surface,
                'fraction_oxide': fraction_oxide, 'fraction_metal': fraction_metal,
            },
            'rate_limiting': rate_limiting,
        }

    # -------------------------------------------------------------------------
    # Non-pinhole paths (intact, crack, GB)
    # -------------------------------------------------------------------------
    def residual(theta):
        if theta <= 0 or theta >= 1:
            return np.inf
        J_surf_loc     = surface_flux(theta, P_up, k_diss, K_eq)
        sqrt_P_int_loc = sqrt_P_int_from_theta(theta, alpha, beta, K_eq, P_down)
        J_metal_loc    = beta * (sqrt_P_int_loc - sqrt_P_down)
        return J_surf_loc - J_metal_loc

    try:
        theta_ss = solve_coverage(residual)
    except ValueError as e:
        return {
            'flux': np.nan, 'theta': np.nan, 'P_int': np.nan,
            'path_type': path_type, 'alpha': alpha, 'beta': beta,
            'error': str(e),
        }

    sqrt_P_int = sqrt_P_int_from_theta(theta_ss, alpha, beta, K_eq, P_down)
    P_int      = sqrt_P_int**2
    J_ss       = beta * (sqrt_P_int - sqrt_P_down)
    J_surf     = surface_flux(theta_ss, P_up, k_diss, K_eq)
    J_ox       = oxide_flux(theta_ss, alpha, beta, K_eq, P_down)

    R_surface = surface_resistance(k_diss, K_eq, P_up, theta_ss)
    R_oxide   = 1.0 / alpha
    R_metal   = 1.0 / beta
    R_total   = R_surface + R_oxide + R_metal

    fraction_surface = R_surface / R_total if R_total > 0 else 0
    fraction_oxide   = R_oxide   / R_total if R_total > 0 else 0
    fraction_metal   = R_metal   / R_total if R_total > 0 else 0

    if fraction_surface > 0.5:
        rate_limiting = 'surface'
    elif fraction_oxide > 0.5:
        rate_limiting = 'oxide'
    elif fraction_metal > 0.5:
        rate_limiting = 'metal'
    else:
        rate_limiting = 'mixed'

    return {
        'flux': J_ss, 'theta': theta_ss, 'P_int': P_int,
        'path_type': path_type, 'alpha': alpha, 'beta': beta,
        'kinetics_used': 'oxide',
        'flux_balance': {
            'J_surface': J_surf, 'J_oxide': J_ox, 'J_metal': J_ss,
            'balanced': np.allclose(J_surf, J_ox, rtol=1e-6) and
                        np.allclose(J_ox, J_ss, rtol=1e-6),
        },
        'resistances': {
            'R_surface': R_surface, 'R_oxide': R_oxide, 'R_metal': R_metal,
            'R_total': R_total, 'fraction_surface': fraction_surface,
            'fraction_oxide': fraction_oxide, 'fraction_metal': fraction_metal,
        },
        'rate_limiting': rate_limiting,
    }


def calculate_parallel_path_flux_L6(
    P_up, P_down, L_m,
    k_diss, K_eq,
    D_ox, K_ox, L_ox,
    D_m, K_s_m,
    defect_area_fraction,
    defect_type='crack',
    thickness_factor=0.1,
    diffusivity_factor=100.0,
    k_diss_metal=None,
    K_eq_metal=None,
):
    """
    Area-weighted flux for one intact + one defect path (L3+L6).

    .. math::

        J_{total} = (1 - f_{defect})J_{intact} + f_{defect}J_{defect}

    Parameters
    ----------
    defect_area_fraction : float
        Area fraction with defects (0 to 1).
    defect_type : str
        'pinhole', 'crack', or 'grain_boundary'
    thickness_factor : float
        Γ for crack (L_crack = γ × L_ox).
    diffusivity_factor : float
        Δ for GB (D_gb = δ × D_ox).
    k_diss_metal, K_eq_metal : float|None
        Metal kinetics for pinhole.

    Returns
    -------
    dict
        Keys: ``J_total``, ``enhancement_factor``, ``dominant_path``,
        ``intact_path``, ``defect_path``, ``alpha_intact``, ``alpha_defect``.
    """
    if not 0 <= defect_area_fraction <= 1:
        raise ValueError(f"defect_area_fraction must be in [0, 1], got {defect_area_fraction}")

    alpha_intact = D_ox * K_ox / L_ox

    if defect_type == 'pinhole':
        alpha_defect = np.inf
    elif defect_type == 'crack':
        alpha_defect = alpha_intact / thickness_factor
    elif defect_type == 'grain_boundary':
        alpha_defect = diffusivity_factor * alpha_intact
    else:
        raise ValueError(f"Unknown defect_type: {defect_type}")

    intact_result = calculate_path_flux_L6(
        P_up, P_down, L_m, k_diss, K_eq, alpha_intact, D_m, K_s_m, path_type='intact'
    )
    defect_result = calculate_path_flux_L6(
        P_up, P_down, L_m, k_diss, K_eq, alpha_defect, D_m, K_s_m,
        path_type=defect_type, k_diss_metal=k_diss_metal, K_eq_metal=K_eq_metal,
    )

    fraction_intact = 1.0 - defect_area_fraction
    J_intact        = intact_result['flux']
    J_defect        = defect_result['flux']
    J_total         = fraction_intact * J_intact + defect_area_fraction * J_defect

    enhancement_factor = J_total / J_intact if J_intact > 0 else np.inf
    flux_from_intact   = fraction_intact * J_intact
    flux_from_defect   = defect_area_fraction * J_defect

    if flux_from_defect > 0.5 * J_total:
        dominant_path = 'defect'
    elif flux_from_intact > 0.5 * J_total:
        dominant_path = 'intact'
    else:
        dominant_path = 'mixed'

    return {
        'J_total':            J_total,
        'enhancement_factor': enhancement_factor,
        'dominant_path':      dominant_path,
        'fraction_intact':    fraction_intact,
        'fraction_defect':    defect_area_fraction,
        'flux_from_intact':   flux_from_intact,
        'flux_from_defect':   flux_from_defect,
        'fraction_from_defect': flux_from_defect / J_total if J_total > 0 else 0,
        'intact_path':  intact_result,
        'defect_path':  defect_result,
        'alpha_intact': alpha_intact,
        'alpha_defect': alpha_defect,
        'alpha_ratio':  alpha_defect / alpha_intact if alpha_defect != np.inf else np.inf,
        'defect_type':        defect_type,
        'thickness_factor':   thickness_factor if defect_type == 'crack' else None,
        'diffusivity_factor': diffusivity_factor if defect_type == 'grain_boundary' else None,
    }


def calculate_mixed_defect_flux_L6(
    P_up, P_down, L_m,
    k_diss, K_eq,
    D_ox, K_ox, L_ox,
    D_m, K_s_m,
    defect_config,
    k_diss_metal=None,
    K_eq_metal=None,
):
    r"""
    Flux through oxide with multiple simultaneous defect types (L3+L6).

    .. math::

        J_{total} = f_{intact}J_{intact} + \sum_i f_i J_i

    Parameters
    ----------
    defect_config : dict
        Per-defect configuration, e.g.::

            {
                'pinhole':        {'area_fraction': 0.001},
                'crack':          {'area_fraction': 0.005, 'thickness_factor': 0.1},
                'grain_boundary': {'area_fraction': 0.02,  'diffusivity_factor': 100},
            }

    k_diss_metal, K_eq_metal : float or None
        Metal kinetics for the pinhole path.

    Returns
    -------
    dict
        Keys: ``J_total``, ``enhancement_factor``, ``dominant_path``,
        ``flux_breakdown``, ``intact_path``, ``defect_paths``,
        ``system_rate_limiting``, ``flux_weighted_resistances`` and
        ``failed_paths``.

        ``flux_weighted_resistances`` holds ``fraction_surface``,
        ``fraction_oxide`` and ``fraction_metal``: each path's own resistance
        fractions, weighted by that path's share of the wall's flux. They sum to 1
        and are what the L3+L6 sensitivity analysis labels its regimes with.

        ``failed_paths`` lists the defect paths whose coverage solve failed. Such a
        path is left out of ``J_total`` and ``defect_paths``, so a caller that
        needs every requested path (the SA wrapper does) must check this list.
    """
    valid_defect_types  = ['pinhole', 'crack', 'grain_boundary']
    total_defect_fraction = 0.0

    for defect_type, config in defect_config.items():
        if defect_type not in valid_defect_types:
            raise ValueError(f"Unknown defect type: {defect_type}")
        total_defect_fraction += config.get('area_fraction', 0.0)

    if total_defect_fraction > 1.0:
        raise ValueError(f"Total defect fraction ({total_defect_fraction:.3f}) exceeds 1.0")

    fraction_intact = 1.0 - total_defect_fraction
    alpha_intact    = D_ox * K_ox / L_ox

    try:
        intact_result = calculate_path_flux_L6(
            P_up, P_down, L_m, k_diss, K_eq, alpha_intact, D_m, K_s_m, path_type='intact'
        )
        if 'error' in intact_result:
            return {'J_total': np.nan, 'error': f"Intact path failed: {intact_result['error']}"}
    except Exception as e:
        return {'J_total': np.nan, 'error': f"Intact path calculation failed: {e}"}

    defect_results = {}
    failed_paths = []

    for defect_type, config in defect_config.items():
        fraction_defect = config.get('area_fraction', 0.0)
        if fraction_defect <= 0:
            continue

        if defect_type == 'pinhole':
            alpha_defect = np.inf
        elif defect_type == 'crack':
            alpha_defect = alpha_intact / config.get('thickness_factor', 0.1)
        elif defect_type == 'grain_boundary':
            alpha_defect = config.get('diffusivity_factor', 100.0) * alpha_intact

        try:
            path_result = calculate_path_flux_L6(
                P_up, P_down, L_m, k_diss, K_eq, alpha_defect, D_m, K_s_m,
                path_type=defect_type,
                k_diss_metal=k_diss_metal if defect_type == 'pinhole' else None,
                K_eq_metal=K_eq_metal   if defect_type == 'pinhole' else None,
            )
            if 'error' in path_result:
                failed_paths.append(defect_type)
                continue
        except Exception:
            failed_paths.append(defect_type)
            continue

        defect_results[defect_type] = {
            'area_fraction':     fraction_defect,
            'alpha':             alpha_defect,
            'alpha_ratio':       alpha_defect / alpha_intact if alpha_defect != np.inf else np.inf,
            'path_result':       path_result,
            'flux_contribution': fraction_defect * path_result['flux'],
        }

    J_intact_contribution = fraction_intact * intact_result['flux']
    J_total = J_intact_contribution + sum(d['flux_contribution'] for d in defect_results.values())

    flux_breakdown = {
        'intact': {
            'area_fraction':    fraction_intact,
            'flux':             intact_result['flux'],
            'contribution':     J_intact_contribution,
            'fraction_of_total': J_intact_contribution / J_total if J_total > 0 else 0,
        }
    }
    for defect_type, data in defect_results.items():
        flux_breakdown[defect_type] = {
            'area_fraction':    data['area_fraction'],
            'flux':             data['path_result']['flux'],
            'contribution':     data['flux_contribution'],
            'fraction_of_total': data['flux_contribution'] / J_total if J_total > 0 else 0,
        }

    max_contribution = J_intact_contribution
    dominant_path    = 'intact'
    for defect_type, data in defect_results.items():
        if data['flux_contribution'] > max_contribution:
            max_contribution = data['flux_contribution']
            dominant_path    = defect_type

    dominant_fraction = max_contribution / J_total if J_total > 0 else 0
    if dominant_fraction < 0.7:
        dominant_path = 'mixed'

    if dominant_path == 'intact':
        system_rate_limiting = intact_result['rate_limiting']
        dominant_resistances = intact_result['resistances']
    elif dominant_path in defect_results:
        system_rate_limiting = defect_results[dominant_path]['path_result']['rate_limiting']
        dominant_resistances = defect_results[dominant_path]['path_result']['resistances']
    else:
        system_rate_limiting = 'mixed'     # no path carries 70% of the flux
        dominant_resistances = None

    enhancement_factor = J_total / intact_result['flux'] if intact_result['flux'] > 0 else np.inf

    # Flux-weighted layer fractions: the wall-level view the SA labels regimes with.
    # Each path's own fractions, weighted by its share of the wall's flux.
    path_weights = [(J_intact_contribution / J_total if J_total > 0 else 0,
                     intact_result['resistances'])]
    for data in defect_results.values():
        path_weights.append((data['flux_contribution'] / J_total if J_total > 0 else 0,
                             data['path_result']['resistances']))
    flux_weighted_resistances = {
        'fraction_surface': sum(w * rs.get('fraction_surface', 0) for w, rs in path_weights),
        'fraction_oxide':   sum(w * rs.get('fraction_oxide',   0) for w, rs in path_weights),
        'fraction_metal':   sum(w * rs.get('fraction_metal',   0) for w, rs in path_weights),
    }

    return {
        'J_total':              J_total,
        'enhancement_factor':   enhancement_factor,
        'dominant_path':        dominant_path,
        'dominant_fraction':    dominant_fraction,
        'flux_breakdown':       flux_breakdown,
        'fraction_intact':      fraction_intact,
        'total_defect_fraction': total_defect_fraction,
        'intact_path':          intact_result,
        'defect_paths':         defect_results,
        'system_rate_limiting': system_rate_limiting,
        'dominant_resistances': dominant_resistances,
        'alpha_intact':         alpha_intact,
        'defect_config':        defect_config,
        'flux_weighted_resistances': flux_weighted_resistances,
        'failed_paths':         failed_paths,
    }
