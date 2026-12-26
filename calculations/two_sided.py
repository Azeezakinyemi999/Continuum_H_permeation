r"""Two-sided wall: an oxide (or none) on each face, its own gas on each side.

The rest of the package puts one oxide on the upstream face and fixes the downstream
metal concentration at :math:`K_s\sqrt{P_{down}}`. Here the wall is

.. code-block:: text

    gas_up | face_up | metal | face_dn | gas_dn

and each face is described in full and independently: oxide or none, its thickness,
its defects (pinholes, cracks, oxide grain boundaries), and its surface kinetics.
Each gas is described by its H₂ partial pressure only. Both physics variants are supported:

- **Model 1** (``model=1``, the Level 1-5 family): a Henry's-law oxide carrying H₂
  molecules, :math:`j = A(P - s^2)`, with dissociation at the oxide/metal interface.
  There is no surface step, so surface kinetics are ignored.
- **Model 2** (``model=2``, the L6 family): finite-rate dissociation and recombination
  on the gas-side surface, then atomic H in a Sieverts-like oxide,
  :math:`j = \alpha(g(\theta) - s)`.

The variable throughout is :math:`s`, the :math:`\sqrt{P}`-equivalent of the H
concentration in the metal at a face (:math:`C = K_s s`), the same variable as
:func:`calculations.surface_kinetics.sqrt_P_int_from_theta`.

Sign convention
---------------
Every path function returns the flux **into the metal** from its own gas. The wall
flux J runs upstream to downstream, so the upstream face carries :math:`+J` and the
downstream face :math:`-J`. One set of functions therefore serves both faces, and
reciprocity (swap the sides and J changes sign) holds by construction.

Two ways of combining defects
-----------------------------
Defects on the two faces need not line up, so the wall is no longer a set of
independent one-dimensional paths. Two limits stand in for the unknown sideways
diffusion in the metal:

``combine='columns'`` (no sideways diffusion; the primary result)
    No sideways diffusion in the metal. The wall is divided into columns, one for each
    pairing of an upstream path type with a downstream one, and each column is a 1-D
    series stack. With the defects on the two faces placed independently, the column
    (u, d) covers area :math:`f_{u,up} f_{d,dn}`. When there is no downstream oxide
    this is exactly the Level 3/5 parallel-path model.

``combine='mixed'`` (infinitely fast sideways diffusion)
    Sideways diffusion in the metal is infinitely fast, so each face presents one
    concentration :math:`s` and its paths act in parallel at that :math:`s`. There is
    no constriction (spreading) resistance, so in Model 1 any pinhole short-circuits
    its face: the face sits at :math:`\sqrt{P_{gas}}`, whatever the oxide.

They are limits, not guaranteed bounds. Adding a conductance can only raise the flux
of a *linear* network (Rayleigh's monotonicity law), but the face steps here are not
linear in :math:`s`. In Model 1 no wall has yet been found with
:math:`J_{mixed} < J_{columns}` (tests/test_two_sided.py samples random ones). In
Model 2 such walls exist: :math:`J_{mixed}` can fall a few per cent below
:math:`J_{columns}`, and the test suite keeps one as a regression case.

Units: SI throughout (Pa, m, mol/m²/s). In Model 1 the oxide permeance
:math:`A = D_{ox}K_{ox}/L_{ox}` is in mol/m²/s/Pa (Henry). In Model 2,
:math:`\alpha = D_{ox}K_{ox}/L_{ox}` is in mol/m²/s/Pa^½ (Sieverts). The same
``K_ox`` value cannot be right in both, so the configuration carries two:
``K_ox_henry_ref`` (Model 1) and ``K_ox_ref`` (Model 2). See ``docs/theory/two-models.md``.
"""

import math

import numpy as np
from scipy.optimize import brentq

R_GAS = 8.314  # J/mol/K

PATH_TYPES = ('intact', 'crack', 'grain_boundary', 'pinhole')
DEFECT_TYPES = ('crack', 'grain_boundary', 'pinhole')

# The five series steps, in wall order. Their degrees of rate control sum to 1.
LAYERS = ('surface_up', 'oxide_up', 'metal', 'oxide_dn', 'surface_dn')

_RTOL = 1e-14
_XTOL = 1e-300   # relative convergence only: fluxes span ~20 decades
_MAXITER = 500


# =============================================================================
# Small helpers
# =============================================================================

def arrhenius(ref, E, T, T_ref):
    r"""Reference-point Arrhenius form, :math:`X = X_{ref}\exp[-E/R\,(1/T - 1/T_{ref})]`."""
    return ref * math.exp(-E / R_GAS * (1.0 / T - 1.0 / T_ref))


# =============================================================================
# One transport path through one face
# =============================================================================

class FacePath:
    r"""One path through one face, from the gas to the metal surface beneath it.

    Parameters
    ----------
    kind : {'oxide', 'bare'}
        Whether H crosses an oxide on this path or meets bare metal (a pinhole, or a
        face with no oxide).
    P : float
        H₂ partial pressure in this face's gas [Pa].
    model : {1, 2}
    conductance : float or None
        Oxide permeance on this path: A [mol/m²/s/Pa] in Model 1 or α
        [mol/m²/s/Pa^½] in Model 2. None for a bare path.
    kinetics : dict or None
        ``{'k_diss': mol/m²/s/Pa, 'K_eq': 1/Pa}`` for the gas-side surface of this
        path (the oxide surface, or the metal surface for a bare path). Model 2 only.
        None means that surface is in equilibrium with the gas (infinitely fast).

    Notes
    -----
    The surface coverage is carried as :math:`t = \theta/(1-\theta) \in [0, \infty)`
    rather than θ, which keeps full precision near θ → 1, where slow recombination puts
    the downstream face. With :math:`a = k_{diss}P` and :math:`c = k_{diss}/K_{eq}`,
    the net dissociation flux and the virtual pressure handed to the solid are

    .. math::

        J_{surf} = \frac{a - c\,t^2}{(1+t)^2},\qquad g = \frac{t}{\sqrt{K_{eq}}}

    At J = 0, :math:`g = \sqrt{P}`.
    """

    def __init__(self, kind, P, model, conductance=None, kinetics=None):
        if kind not in ('oxide', 'bare'):
            raise ValueError(f"kind must be 'oxide' or 'bare', got {kind!r}")
        if model not in (1, 2):
            raise ValueError(f"model must be 1 or 2, got {model!r}")
        if P < 0:
            raise ValueError(f"pressure must be >= 0, got {P}")
        if kind == 'oxide' and not (conductance is not None and conductance > 0):
            raise ValueError(f"an oxide path needs a positive conductance, got {conductance}")
        self.kind = kind
        self.P = float(P)
        self.sqrtP = math.sqrt(self.P)
        self.model = model
        self.G = None if conductance is None else float(conductance)
        # Model 1 has no surface step, so kinetics have nothing to act on.
        self.kin = kinetics if model == 2 else None
        if self.kin is not None:
            k, K = float(self.kin['k_diss']), float(self.kin['K_eq'])
            if not (k > 0 and K > 0):
                raise ValueError(f"k_diss and K_eq must be > 0, got {k}, {K}")
            self._a = k * self.P
            self._c = k / K
            self._sqrtK = math.sqrt(K)

    # -- classification ------------------------------------------------------
    @property
    def pinned(self):
        """True when nothing resists this path: the metal beneath sits at √P."""
        return self.kind == 'bare' and self.kin is None

    @property
    def j_max(self):
        """Largest flux into the metal this path can carry (the surface's limit)."""
        return self._a if self.kin is not None else math.inf

    @property
    def j_min(self):
        """Most negative flux (out of the metal) this path can carry, exclusive."""
        return -self._c if self.kin is not None else -math.inf

    # -- surface algebra (Model 2 with kinetics) --------------------------------
    def _t_of_J(self, J):
        """Coverage variable t from the surface flux, J_surf(t) = J (closed form)."""
        a, c = self._a, self._c
        if J >= a:
            return 0.0
        if J <= -c:
            return math.inf
        D = c * a + J * (a - c)        # > 0 on (-c, a)
        sD = math.sqrt(max(D, 0.0))
        if J >= 0:
            return (a - J) / (J + sD)
        return (sD - J) / (c + J)

    def _J_of_t(self, t):
        return (self._a - self._c * t * t) / (1.0 + t) ** 2

    def _g(self, t):
        return t / self._sqrtK

    def _r_surface(self, t):
        """Differential surface resistance -dg/dJ_surf, in the units of 1/α."""
        if math.isinf(t):
            return math.inf
        return (1.0 / self._sqrtK) * (1.0 + t) ** 3 / (2.0 * (self._a + self._c * t))

    # -- the two directions ---------------------------------------------------
    def s_of_J(self, J):
        """Metal-side s that carries flux J into the metal (closed form)."""
        if self.pinned:
            return self.sqrtP
        if self.model == 1:
            # Henry oxide: J = A (P - s|s|). Sign-extended past s = 0 so the function
            # stays monotone; a solved state never sits there.
            x = self.P - J / self.G
            return math.copysign(math.sqrt(abs(x)), x)
        if self.kind == 'bare':                      # Model 2, kinetic bare metal
            return self._g(self._t_of_J(J))
        g = self.sqrtP if self.kin is None else self._g(self._t_of_J(J))
        return g - J / self.G

    def resistances(self, J):
        r"""``(r_surface, r_oxide)`` at flux J: this path's share of :math:`-ds/dJ`."""
        if self.pinned:
            return 0.0, 0.0
        if self.model == 1:
            s = abs(self.s_of_J(J))
            return 0.0, (1.0 / (2.0 * self.G * s) if s > 0 else math.inf)
        r_s = 0.0 if self.kin is None else self._r_surface(self._t_of_J(J))
        r_o = 0.0 if self.kind == 'bare' else 1.0 / self.G
        return r_s, r_o

    def J_of_s(self, s):
        """Flux into the metal when the metal beneath sits at s (forward direction)."""
        if self.pinned:
            raise ValueError("a pinned path has no finite J(s): it fixes s = sqrt(P)")
        if self.model == 1:
            return self.G * (self.P - s * abs(s))
        if self.kind == 'bare':                      # Model 2 kinetic bare: g = s
            return self._J_of_t(max(s, 0.0) * self._sqrtK)
        if self.kin is None:                         # Sieverts oxide, equilibrated surface
            return self.G * (self.sqrtP - s)
        # Surface in series with oxide: J_surf(t) = α (g(t) - s), decreasing in t.
        G = self.G
        s = max(s, 0.0)

        def f(t):
            return self._J_of_t(t) - G * (self._g(t) - s)

        t_hi = max(math.sqrt(self._a / self._c), s * self._sqrtK)
        if f(0.0) <= 0.0:
            return self._J_of_t(0.0)
        if t_hi == 0.0 or f(t_hi) >= 0.0:
            t_hi = max(t_hi, 1.0) * 2.0
            while f(t_hi) > 0.0:
                t_hi *= 4.0
        t = brentq(f, 0.0, t_hi, xtol=_XTOL, rtol=_RTOL, maxiter=_MAXITER)
        return self._J_of_t(t)


# =============================================================================
# Face specification → paths
# =============================================================================

def face_has_oxide(face):
    ox = (face or {}).get('oxide')
    return bool(ox) and ox.get('thickness', 0.0) > 0.0


def face_paths(face, gas, model):
    """The paths through one face, as ``[(path_type, area_fraction, FacePath), ...]``.

    Parameters
    ----------
    face : dict
        ``oxide``: ``{'D_ox', 'K_ox', 'thickness'}`` or None (None or thickness 0
        means a bare face).
        ``defects``: ``{'pinhole', 'crack', 'grain_boundary'}`` area fractions, plus
        ``thickness_factor`` (crack oxide = γ·L_ox, default 0.1) and
        ``diffusivity_factor`` (oxide-GB D = ψ·D_ox, default 10).
        ``kinetics``: gas/oxide surface ``{'k_diss', 'K_eq'}`` or None (Model 2).
        ``metal_kinetics``: gas/metal surface, used by pinholes and by a bare face,
        or None for an equilibrated metal surface (Model 2).
    gas : dict
        ``P_H2``: the H₂ partial pressure [Pa].
    model : {1, 2}

    Returns
    -------
    list of tuple
        A bare face gives one path, ``('bare', 1.0, ...)``. A face with oxide gives
        the intact path plus each defect type with a non-zero fraction.
    """
    face = face or {}
    P = float(gas['P_H2'])
    metal_kin = face.get('metal_kinetics')

    if not face_has_oxide(face):
        return [('bare', 1.0, FacePath('bare', P, model, kinetics=metal_kin))]

    ox = face['oxide']
    G0 = ox['D_ox'] * ox['K_ox'] / ox['thickness']
    defects = face.get('defects') or {}
    unknown = set(defects) - set(DEFECT_TYPES) - {'thickness_factor', 'diffusivity_factor'}
    if unknown:
        raise ValueError(f"unknown defect key(s): {sorted(unknown)}")
    fr = {k: float(defects.get(k, 0.0)) for k in DEFECT_TYPES}
    if any(v < 0 for v in fr.values()):
        raise ValueError(f"defect fractions must be >= 0, got {fr}")
    total = sum(fr.values())
    if total > 1.0 + 1e-12:
        raise ValueError(f"defect fractions sum to {total:.6g} > 1")
    gamma = float(defects.get('thickness_factor', 0.1))
    psi = float(defects.get('diffusivity_factor', 10.0))

    ox_kin = face.get('kinetics')
    paths = [('intact', max(1.0 - total, 0.0),
              FacePath('oxide', P, model, G0, ox_kin))]
    if fr['crack'] > 0:
        paths.append(('crack', fr['crack'],
                      FacePath('oxide', P, model, G0 / gamma, ox_kin)))
    if fr['grain_boundary'] > 0:
        paths.append(('grain_boundary', fr['grain_boundary'],
                      FacePath('oxide', P, model, G0 * psi, ox_kin)))
    if fr['pinhole'] > 0:
        paths.append(('pinhole', fr['pinhole'],
                      FacePath('bare', P, model, kinetics=metal_kin)))
    return [p for p in paths if p[1] > 0]


def _metal_permeance(metal):
    b = metal['D_metal'] * metal['K_s_metal'] / metal['thickness']
    if not (b > 0 and math.isfinite(b)):
        raise ValueError(f"metal permeance must be positive and finite, got {b}")
    return b


# =============================================================================
# One 1-D series stack:  path_up | metal | path_dn
# =============================================================================

def solve_stack(path_up, path_dn, b):
    r"""Steady flux through one column: one upstream path, the metal, one downstream path.

    Solves :math:`b\,(s_1(J) - s_2(J)) = J` with :math:`s_1 = ` ``path_up.s_of_J(J)`` and
    :math:`s_2 = ` ``path_dn.s_of_J(-J)``. Both inverses are closed form and the
    residual decreases strictly in J, so one bracketed ``brentq`` on J suffices.

    Returns
    -------
    dict
        ``flux``, ``s_up``, ``s_dn`` (metal-face √P-equivalents) and ``X``, the
        degree of rate control of each step in :data:`LAYERS` (sums to 1).
    """
    if path_up.P < path_dn.P:                      # reciprocity: solve the mirror image
        r = solve_stack(path_dn, path_up, b)
        X = r['X']
        return {'flux': -r['flux'], 's_up': r['s_dn'], 's_dn': r['s_up'],
                'X': {'surface_up': X['surface_dn'], 'oxide_up': X['oxide_dn'],
                      'metal': X['metal'],
                      'oxide_dn': X['oxide_up'], 'surface_dn': X['surface_up']}}

    def resid(J):
        return b * (path_up.s_of_J(J) - path_dn.s_of_J(-J)) - J

    J_hi = b * (path_up.sqrtP - path_dn.sqrtP)        # metal alone: no flux can exceed it
    J_hi = min(J_hi, path_up.j_max)
    if math.isfinite(path_dn.j_min):                   # downstream can desorb < c
        J_hi = min(J_hi, -path_dn.j_min * (1.0 - 1e-15))
    if J_hi <= 0.0:
        J = 0.0
    else:
        r_hi = resid(J_hi)
        J = J_hi if r_hi >= 0.0 else brentq(resid, 0.0, J_hi, xtol=_XTOL, rtol=_RTOL,
                                            maxiter=_MAXITER)

    rs_u, ro_u = path_up.resistances(J)
    rs_d, ro_d = path_dn.resistances(-J)
    r = {'surface_up': rs_u, 'oxide_up': ro_u, 'metal': 1.0 / b,
         'oxide_dn': ro_d, 'surface_dn': rs_d}
    tot = sum(r.values())
    if math.isfinite(tot) and tot > 0:
        X = {k: v / tot for k, v in r.items()}
    else:                                            # an infinite resistance takes it all
        inf = [k for k, v in r.items() if math.isinf(v)]
        X = {k: (1.0 / len(inf) if k in inf else 0.0) for k in r}
    return {'flux': J, 's_up': path_up.s_of_J(J), 's_dn': path_dn.s_of_J(-J), 'X': X}


# =============================================================================
# Combining the paths: the columns limit and the mixed limit
# =============================================================================

def column_weights(fr_up, fr_dn, overlap='independent'):
    r"""Area of each (upstream path, downstream path) column.

    Parameters
    ----------
    fr_up, fr_dn : dict[str, float]
        Area fraction of each path type on each face; each sums to 1.
    overlap : {'independent', 'never', 'aligned'}
        How the pinholes on the two faces line up. ``'independent'`` places them at
        random, so the pinhole/pinhole column covers :math:`f_{pin,up}f_{pin,dn}`.
        ``'never'`` keeps them apart (area :math:`\max(0, f_{up}+f_{dn}-1)`), and
        ``'aligned'`` stacks them (area :math:`\min(f_{up}, f_{dn})`). Every other
        pairing is filled independently, subject to the two faces' marginals.

    Returns
    -------
    dict[(str, str), float]
    """
    if overlap not in ('independent', 'never', 'aligned'):
        raise ValueError(f"overlap must be 'independent', 'never' or 'aligned', got {overlap!r}")
    pu = fr_up.get('pinhole', 0.0)
    pd = fr_dn.get('pinhole', 0.0)
    if overlap == 'independent' or pu == 0.0 or pd == 0.0 or pu >= 1.0 or pd >= 1.0:
        return {(u, d): fu * fd for u, fu in fr_up.items() for d, fd in fr_dn.items()}
    x = max(0.0, pu + pd - 1.0) if overlap == 'never' else min(pu, pd)
    K = (1.0 - pu - pd + x) / ((1.0 - pu) * (1.0 - pd))
    w = {}
    for u, fu in fr_up.items():
        for d, fd in fr_dn.items():
            if u == 'pinhole' and d == 'pinhole':
                w[(u, d)] = x
            elif u == 'pinhole':
                w[(u, d)] = (pu - x) * fd / (1.0 - pd)
            elif d == 'pinhole':
                w[(u, d)] = (pd - x) * fu / (1.0 - pu)
            else:
                w[(u, d)] = fu * fd * K
    return w


def solve_columns(gas_up, gas_dn, face_up, face_dn, metal, model=1, overlap='independent'):
    r"""Two-sided wall with no sideways diffusion in the metal (the primary result).

    :math:`J = \sum_u\sum_d w_{ud}\,J_{stack}(u, d)`, with the column areas
    :math:`w_{ud}` from :func:`column_weights`. The degree of rate control of each
    step on the whole wall is the flux-weighted mean of its value in each column,
    :math:`X_i = \sum_c (w_c J_c/J)\,X_{i,c}`, because scaling a step's rate scales
    it in every column at once; these still sum to 1.

    Returns
    -------
    dict
        ``flux``; ``X`` (per step in :data:`LAYERS`); ``frac_defect_up`` and
        ``frac_defect_dn`` (share of the flux through columns with a defect on that
        face); ``regime`` (argmax of X); ``columns`` (per-column detail); and
        ``s_up``/``s_dn`` of the intact/intact column (or of the dominant column).
    """
    b = _metal_permeance(metal)
    pu = face_paths(face_up, gas_up, model)
    pd = face_paths(face_dn, gas_dn, model)
    fr_up = {k: f for k, f, _ in pu}
    fr_dn = {k: f for k, f, _ in pd}
    by_up = {k: p for k, _, p in pu}
    by_dn = {k: p for k, _, p in pd}
    weights = column_weights(fr_up, fr_dn, overlap)

    cols = []
    for (u, d), w in weights.items():
        if w <= 0.0:
            continue
        r = solve_stack(by_up[u], by_dn[d], b)
        cols.append({'up': u, 'dn': d, 'weight': w, 'flux_per_area': r['flux'],
                     'contribution': w * r['flux'], 's_up': r['s_up'], 's_dn': r['s_dn'],
                     'X': r['X']})

    J = sum(c['contribution'] for c in cols)
    if J != 0.0 and math.isfinite(J):
        X = {k: sum(c['contribution'] * c['X'][k] for c in cols) / J for k in LAYERS}
        f_def_up = sum(c['contribution'] for c in cols if c['up'] in DEFECT_TYPES) / J
        f_def_dn = sum(c['contribution'] for c in cols if c['dn'] in DEFECT_TYPES) / J
    else:
        X = {k: math.nan for k in LAYERS}
        f_def_up = f_def_dn = math.nan

    ref = next((c for c in cols if c['up'] in ('intact', 'bare')
                and c['dn'] in ('intact', 'bare')), None)
    if ref is None:
        ref = max(cols, key=lambda c: abs(c['contribution']))
    return {'flux': J, 'X': X, 'regime': regime_label(X),
            'frac_defect_up': f_def_up, 'frac_defect_dn': f_def_dn,
            's_up': ref['s_up'], 's_dn': ref['s_dn'], 'columns': cols,
            'combine': 'columns', 'model': model}


def solve_mixed(gas_up, gas_dn, face_up, face_dn, metal, model=1):
    r"""Two-sided wall with infinitely fast sideways diffusion in the metal (the mixed limit).

    Each face presents one metal concentration s and its paths act in parallel:
    :math:`J_{face}(s) = \sum_k f_k\,j_k(s)`. A pinned path (a Model 1 pinhole or bare
    face, or an equilibrated bare surface in Model 2) fixes that face at
    :math:`\sqrt{P_{gas}}`. No constriction resistance is included; this is the limit,
    not a best estimate.

    Solved as one bracketed root on :math:`s_{up}`: the metal then gives
    :math:`s_{dn} = s_{up} - J_{up}/b`, and the downstream face must carry it out.

    Precision: the flux is read back from the root (``J_up(s_up)``, or
    ``b*(s_up - s_dn)`` when a face is pinned), so its relative error is the root's
    error times the steepness of :math:`J_{up}(s)`. That is enough for
    ``spread_ratio``, but it is looser than :func:`solve_stack`, which solves on J
    directly. Solving on J here as well (bracketing between the per-path inverses
    :math:`s(J)`) is listed in CHECKLIST.md.

    Returns
    -------
    dict
        ``flux``, ``s_up``, ``s_dn``, ``pinned_up``, ``pinned_dn``.
    """
    b = _metal_permeance(metal)
    pu = face_paths(face_up, gas_up, model)
    pd = face_paths(face_dn, gas_dn, model)
    P_up, P_dn = float(gas_up['P_H2']), float(gas_dn['P_H2'])
    if P_up < P_dn:
        r = solve_mixed(gas_dn, gas_up, face_dn, face_up, metal, model)
        return {**r, 'flux': -r['flux'], 's_up': r['s_dn'], 's_dn': r['s_up'],
                'pinned_up': r['pinned_dn'], 'pinned_dn': r['pinned_up']}

    su_eq, sd_eq = math.sqrt(P_up), math.sqrt(P_dn)
    pin_up = any(p.pinned for _, _, p in pu)
    pin_dn = any(p.pinned for _, _, p in pd)
    if P_up == P_dn:                              # equilibrium: exactly no flux
        return {'flux': 0.0, 's_up': su_eq, 's_dn': sd_eq, 'pinned_up': pin_up,
                'pinned_dn': pin_dn, 'combine': 'mixed', 'model': model}

    def J_up(s):
        return sum(f * p.J_of_s(s) for _, f, p in pu)

    def J_dn_in(s):
        return sum(f * p.J_of_s(s) for _, f, p in pd)

    def root(fn, lo, hi):
        f_lo, f_hi = fn(lo), fn(hi)
        if f_lo == 0.0 or lo == hi:
            return lo
        if f_hi == 0.0:
            return hi
        if f_lo * f_hi > 0:                       # rounding at a degenerate bracket
            return lo if abs(f_lo) < abs(f_hi) else hi
        return brentq(fn, lo, hi, xtol=_XTOL, rtol=_RTOL, maxiter=_MAXITER)

    if pin_up and pin_dn:
        s1, s2 = su_eq, sd_eq
        J = b * (s1 - s2)
    elif pin_up:
        s1 = su_eq
        s2 = root(lambda s: b * (s1 - s) + J_dn_in(s), sd_eq, su_eq)
        J = b * (s1 - s2)
    elif pin_dn:
        s2 = sd_eq
        s1 = root(lambda s: J_up(s) - b * (s - s2), sd_eq, su_eq)
        J = b * (s1 - s2)
    else:
        # lowest s_up that keeps s_dn >= sqrt(P_dn), so every face stays physical
        s_lo = root(lambda s: s - J_up(s) / b - sd_eq, sd_eq, su_eq)
        s1 = root(lambda s: J_up(s) + J_dn_in(s - J_up(s) / b), s_lo, su_eq)
        J = J_up(s1)
        s2 = s1 - J / b
    return {'flux': J, 's_up': s1, 's_dn': s2, 'pinned_up': pin_up, 'pinned_dn': pin_dn,
            'combine': 'mixed', 'model': model}


def solve_two_sided_wall(gas_up, gas_dn, face_up, face_dn, metal, model=1,
                         combine='columns', overlap='independent'):
    """Dispatch to :func:`solve_columns` or :func:`solve_mixed`.

    ``combine='both'`` returns the columns result with ``flux_mixed`` and
    ``spread_ratio = flux_mixed / flux`` added: how far apart the two limits of
    sideways diffusion in the metal are. Near 1, the defect geometry does not matter.
    It is not a bound and can fall below 1 in Model 2 (see the module docstring).
    """
    if combine == 'columns':
        return solve_columns(gas_up, gas_dn, face_up, face_dn, metal, model, overlap)
    if combine == 'mixed':
        return solve_mixed(gas_up, gas_dn, face_up, face_dn, metal, model)
    if combine == 'both':
        r = solve_columns(gas_up, gas_dn, face_up, face_dn, metal, model, overlap)
        m = solve_mixed(gas_up, gas_dn, face_up, face_dn, metal, model)
        r['flux_mixed'] = m['flux']
        r['spread_ratio'] = m['flux'] / r['flux'] if r['flux'] != 0 else math.nan
        return r
    raise ValueError(f"combine must be 'columns', 'mixed' or 'both', got {combine!r}")


def bare_faces(face):
    """The same face with its oxide removed (for a bare-metal reference / PRF)."""
    f = dict(face or {})
    f['oxide'] = None
    return f


def regime_label(X):
    """Argmax of the degrees of rate control; 'undefined' if any is NaN."""
    vals = [X.get(k, math.nan) for k in LAYERS]
    if any(v is None or (isinstance(v, float) and math.isnan(v)) for v in vals):
        return 'undefined'
    return LAYERS[int(np.argmax(vals))]
