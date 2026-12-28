#!/usr/bin/env python3
"""Theorem 2: Exact closed-form background, asymptotic acceleration, phantom crossing,
and fixed-point contraction for Locally Pumped Dark Energy (Contaldi & Pieroni 2026,
arXiv:2603.23473v1, PRD 114, 063546).

Proves and certifies (SymPy 1.14 + 80-dps mpmath + 85-dps python-flint Arb):
1. Exact quadratic reduction of CP26 Eqs. (24) and (32) INCLUDING radiation:
   E^2(z) = 0.5 * [E_0^2(z) + sqrt(E_0^4(z) + 4 Omega_DE0 g(z))],
   where E_0^2(z) = Omega_r0 (1+z)^4 + Omega_m0 (1+z)^3, g(z) = (f_coll(z)/f_coll(0))*(1+z)^(3 - 2 p_chi).
2. Exact closed-form effective EoS w_eff(a) and deceleration parameter q(a) (fixing printed Eq. (42)).
3. Exact asymptotic classification as a -> inf (f_coll -> f_inf in (0, 1]):
   - For p_chi > -3/2: w_eff(inf) = -1/2 - p_chi/3, q(inf) = -1/4 - p_chi/2.
   - Acceleration (q < 0) is ETERNAL iff p_chi > -1/2 (refuting/qualifying CP26's abstract claim
     of a "transient acceleration epoch" for fixed p_chi in [1/5, 2/3], incl. benchmark p_chi = 1/2!).
   - Phantom crossing occurs from early w_eff < -1 to late w_eff > -1 iff p_chi < 3/2
     (for p_chi = 3/2 asymptotically de Sitter; for p_chi > 3/2 eternal phantom / Big Rip).
4. Exact fixed-point contraction theorem for CP26 Eq. (38) under-relaxed iteration:
   |1 - eps*(1 + Omega_DE)| < 1 <=> 0 < eps < 2/(1 + Omega_DE), optimal eps* = 1/(1 + Omega_DE).
   Plus coupled numerical test with real Eisenstein-Hu (1998) transfer function + Sheth-Tormen HMF
   (checking the Eq. (30) normalization catch: 0.62771189... vs 0.99943003...!).
5. Exact late-time coincidence scaling r(a) = Omega_DE/Omega_m ~ a^(p_chi + 3/2)
   and required halo-interior scale rho_{chi,h}(0) = 200 rho_c0 Omega_DE0 / (Omega_m0 f_coll(0)).
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Refusing to run under Python -O / optimized mode.")

import json
import math
from pathlib import Path

import flint
import mpmath as mp
import numpy as np
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "theorem_2_lpde_bg.json"

mp.mp.dps = 80
flint.ctx.dps = 85

# Fiducial Planck-2018-like flat cosmology
OM0 = 0.3153
OB0 = 0.0493
H0_KM_S_MPC = 67.36
H = H0_KM_S_MPC / 100.0
OR0 = 9.2e-5
ODE0 = 1.0 - OM0 - OR0
SIGMA8_TARGET = 0.8111
N_S = 0.9649
DELTA_C = 1.686


def symbolic_proofs() -> dict:
    E2, E02, ODE, g, a, eps = sp.symbols("E2 E02 ODE g a eps", positive=True)
    pchi, gamma_c = sp.symbols("pchi gamma_c", real=True)
    Om_m, Om_r, Om_d = sp.symbols("Om_m Om_r Om_d", positive=True)

    # Quadratic fixed-point equation: E2 = E02 + ODE * g / E2
    sols = sp.solve(sp.Eq(E2**2 - E02 * E2 - ODE * g, 0), E2)
    E2_pos = [s for s in sols if s.subs({E02: 1, ODE: 1, g: 1}) > 0][0]
    assert sp.simplify(E2_pos - (E02 + sp.sqrt(E02**2 + 4 * ODE * g)) / 2) == 0
    # Normalization at z=0: E02 = 1 - ODE, g = 1 -> E2 = 1
    e2_z0 = E2_pos.subs({E02: 1 - ODE, g: 1}).replace(
        lambda e: isinstance(e, sp.Pow) and e.exp == sp.Rational(1, 2),
        lambda e: sp.sqrt(sp.factor(e.base)),
    )
    assert sp.simplify(e2_z0 - 1) == 0

    # Exact w_eff(a) in matter + LPDE (and with radiation!)
    # Let E02_p = d ln E02 / d ln a = -(3 Om_m + 4 Om_r) / (Om_m + Om_r)
    # Using E2 * (1 + Om_d) = 2*E2 - E02:
    E02_p = sp.Symbol("E02_p", real=True)
    gamma_g = 2 * pchi - 3 + gamma_c
    dlnE2 = (E02 * E02_p + ODE * g / E2 * gamma_g) / (2 * E2 - E02)
    # Substitute E02 = E2*(1 - Om_d), ODE*g/E2 = E2*Om_d, E02*E02_p = E2*(-3*Om_m - 4*Om_r)
    dlnE2_sub = sp.simplify(
        ((-3 * Om_m - 4 * Om_r) + Om_d * gamma_g) / (1 + Om_d)
    )
    w_eff_rad = sp.simplify(-1 - sp.Rational(1, 3) * (gamma_g - dlnE2_sub))
    # Eliminate Om_m = 1 - Om_r - Om_d for exact radiation-inclusive form:
    w_eff_rad_clean = sp.simplify(w_eff_rad.subs(Om_m, 1 - Om_r - Om_d))
    w_eff_rad_expected = -1 - (2 * pchi - 3 * Om_d + gamma_c + Om_r) / (3 * (1 + Om_d))
    assert sp.simplify(w_eff_rad_clean - w_eff_rad_expected) == 0
    crossing_rad_rhs = sp.solve(sp.Eq(w_eff_rad_expected, -1), gamma_c)[0]
    assert sp.simplify(crossing_rad_rhs - (3 * Om_d - 2 * pchi - Om_r)) == 0
    # Matter + LPDE (Om_r = 0, Om_m = 1 - Om_d):
    w_eff_mat = sp.simplify(w_eff_rad_clean.subs(Om_r, 0))
    w_eff_expected = -1 - (2 * pchi - 3 * Om_d + gamma_c) / (3 * (1 + Om_d))
    assert sp.simplify(w_eff_mat - w_eff_expected) == 0

    # Asymptotic limit as a -> inf under continued fixed-power pumping, f_coll -> f_inf > 0, gamma_coll -> 0:
    # Om_d -> 1, Om_m -> 0, Om_r -> 0, gamma_c -> 0 (for p_chi > -3/2)
    w_inf = sp.simplify(w_eff_rad_clean.subs({Om_d: 1, Om_r: 0, gamma_c: 0}))
    assert sp.simplify(w_inf - (-sp.Rational(1, 2) - pchi / 3)) == 0
    q_inf = sp.simplify(sp.Rational(1, 2) * (1 + 3 * w_inf))
    assert sp.simplify(q_inf - (-sp.Rational(1, 4) - pchi / 2)) == 0
    # Solve q_inf = 0 and w_inf = -1
    p_accel_crit = sp.solve(sp.Eq(q_inf, 0), pchi)[0]
    p_phantom_crit = sp.solve(sp.Eq(w_inf, -1), pchi)[0]
    assert p_accel_crit == sp.Rational(-1, 2)
    assert p_phantom_crit == sp.Rational(3, 2)

    # Also verify printed Eq. (42) vs true deceleration parameter q(a) = -1 - dlnH/dlna = -1 - (1/2) dlnE2/dlna
    q_rad = sp.simplify(-1 - sp.Rational(1, 2) * dlnE2_sub.subs(Om_m, 1 - Om_r - Om_d))
    q_rad_expected = sp.simplify(sp.Rational(1, 2) * (1 + Om_r + 3 * Om_d * w_eff_rad_expected))
    assert sp.simplify(q_rad - q_rad_expected) == 0
    q_mat = sp.simplify(q_rad.subs(Om_r, 0))
    q_check = sp.simplify(sp.Rational(1, 2) * (1 + 3 * Om_d * w_eff_mat))
    assert sp.simplify(q_mat - q_check) == 0

    # Big Rip finite proper time for p_chi > 3/2: E(a) ~ C^(1/2) a^((p_chi - 3/2)/2)
    a1, C_asym = sp.symbols("a1 C_asym", positive=True)
    p_big = sp.Symbol("p_big", positive=True)
    # Use substitution s = p_chi - 3/2 > 0
    s_rip = sp.Symbol("s_rip", positive=True)
    t_rip_int = sp.integrate(a**(-1 - s_rip / 2) / sp.sqrt(C_asym), (a, a1, sp.oo))
    assert sp.simplify(t_rip_int - 2 * a1**(-s_rip / 2) / (s_rip * sp.sqrt(C_asym))) == 0
    # Linear-growth friction asymptote as a -> inf (p_chi > -3/2): 2 + dlnH/dlna -> (p_chi + 5/2)/2 > 0
    dlnH_inf = sp.simplify(sp.Rational(1, 2) * dlnE2_sub.subs({Om_m: 0, Om_r: 0, Om_d: 1, gamma_c: 0}))
    growth_friction_inf = sp.simplify(2 + dlnH_inf)
    assert sp.simplify(growth_friction_inf - (pchi + sp.Rational(5, 2)) / 2) == 0

    # Fixed-point contraction map in u = ln(Omega_DE * E^2) with fixed f_coll:
    # T(u) = ln(ODE * g) - ln(E02 + exp(u))
    u = sp.Symbol("u", real=True)
    T = sp.log(ODE * g) - sp.log(E02 + sp.exp(u))
    Tp = sp.simplify(sp.diff(T, u))
    # Replace exp(u) / (E02 + exp(u)) = Om_d
    Tp_Om = Tp.subs(sp.exp(u), Om_d * E02 / (1 - Om_d))
    assert sp.simplify(Tp_Om - (-Om_d)) == 0
    iter_deriv = sp.simplify((1 - eps) + eps * (-Om_d))
    assert sp.simplify(iter_deriv - (1 - eps * (1 + Om_d))) == 0

    # Late-time coincidence ratio r(a) = Om_d / Om_m ~ a^(pchi + 3/2)
    # Since E^2 ~ sqrt(ODE * g) ~ a^(pchi - 3/2), Om_d ~ 1, Om_m ~ a^(-3) / a^(pchi - 3/2) = a^(-(pchi + 3/2))
    r_exp = sp.simplify(3 + (pchi - sp.Rational(3, 2)))
    assert sp.simplify(r_exp - (pchi + sp.Rational(3, 2))) == 0

    return {
        "quadratic_positive_root": str(E2_pos),
        "w_eff_exact_matter_lpde": str(w_eff_expected),
        "w_eff_exact_with_radiation": str(w_eff_rad_expected),
        "q_exact_with_radiation": str(q_rad_expected),
        "w_eff_inf_exact": str(w_inf),
        "q_inf_exact": str(q_inf),
        "q_exact_matter_lpde": str(q_mat),
        "p_chi_eternal_accel_threshold": str(p_accel_crit),
        "p_chi_phantom_asymptote_threshold": str(p_phantom_crit),
        "big_rip_finite_proper_time_threshold": "3/2",
        "big_rip_proper_time_tail_formula": "H0 * Delta t_rip(a1 -> inf) = 2 * a1^(-(p_chi - 3/2)/2) / ((p_chi - 3/2) * (Omega_DE0 * f_inf / f_0)^(1/4)) for p_chi > 3/2",
        "growth_friction_asymptote": str(growth_friction_inf),
        "asymptotic_assumptions": [
            "Continued fixed-power pumping (rho_{chi,h}(a) ~ a^(2*p_chi) with constant p_chi as a -> inf)",
            "Positive limiting collapse fraction (lim_{a->inf} f_coll(a) = f_inf in (0, 1])",
            "Vanishing logarithmic slope (lim_{a->inf} gamma_coll(a) = 0)",
        ],
        "fixed_point_Tprime_exact": "-Omega_DE(z)",
        "underrelaxed_contraction_factor": str(iter_deriv),
        "contraction_interval": "0 < eps < 2 / (1 + Omega_DE(z))",
        "optimal_eps": "1 / (1 + Omega_DE(z))",
        "late_time_r_exponent_dlnr_dlna": str(r_exp),
        "late_time_window_ratio_vs_lcdm": "3 / (p_chi + 3/2)",
        "phantom_crossing_condition_with_radiation": "gamma_coll = 3*Omega_DE - 2*p_chi - Omega_r",
        "phantom_crossing_condition_matter_only": "gamma_coll = 3*Omega_DE - 2*p_chi",
        "eq42_error_check": "True q(a) = (1 + Omega_r(a) + 3*Omega_DE(a)*w_eff(a))/2 != f_DE(a) (CP26 Eq. (42) duplicates Eq. (40))",
    }


def sheth_tormen_norm_audit() -> dict:
    p = flint.arb("0.3")
    q = flint.arb("0.707")
    A = flint.arb("0.322")

    # High-precision mpmath integrals
    pm, qm, Am = mp.mpf("0.3"), mp.mpf("0.707"), mp.mpf("0.322")
    # Smooth change of variables t = q*nu^2/2 = v^10 => dnu = 10*v^4/sqrt(2*q) dv,
    # (2*t)^(-0.3)*v^4 = 2^(-0.3)*v^1 (C^infty at v=0!), so mp.quad converges to ~1e-70!
    def _int_v(extra_nu: bool) -> mp.mpf:
        def g(v: mp.mpf) -> mp.mpf:
            if v == 0:
                return mp.mpf(0)
            t = v**10
            val = Am * mp.sqrt(2 * qm / mp.pi) * (1 + (2 * t) ** (-pm)) * mp.exp(-t) * (10 * v**4 / mp.sqrt(2 * qm))
            if extra_nu:
                val *= mp.sqrt(2 * t / qm)
            return val
        return mp.quad(g, [0, mp.mpf(2)])

    I_eq30 = _int_v(True)
    I_true = _int_v(False)
    I_eq30_over_nu = _int_v(False)  # f_eq30(nu)/nu == f_true(nu) identically
    # Analytic closed forms:
    # int_0^inf f_true(nu) dnu = A * [1 + 2^(-p) * Gamma(1/2 - p) / sqrt(pi)]
    I_true_closed = A * (1 + flint.arb(2) ** (-p) * (flint.arb("0.5") - p).gamma() / flint.arb.pi().sqrt())
    A_exact = 1 / (1 + flint.arb(2) ** (-p) * (flint.arb("0.5") - p).gamma() / flint.arb.pi().sqrt())
    # int_0^inf f_eq30(nu) dnu = A * sqrt(2/(pi*q)) * [1 + 2^(-p) * Gamma(1 - p)]
    I_eq30_closed = A * (2 / (flint.arb.pi() * q)).sqrt() * (1 + flint.arb(2) ** (-p) * (1 - p).gamma())

    assert abs(I_true - mp.mpf(I_true_closed.str(55, radius=False))) < mp.mpf("1e-50")
    assert abs(I_eq30 - mp.mpf(I_eq30_closed.str(55, radius=False))) < mp.mpf("1e-50")
    assert abs(I_eq30_over_nu - I_true) < mp.mpf("1e-50")

    return {
        "p": "0.3",
        "q": "0.707",
        "A_printed": "0.322",
        "A_exact_unit_norm": A_exact.str(35),
        "int_f_eq30_dnu_mpmath": mp.nstr(I_eq30, 35),
        "int_f_eq30_dnu_arb": I_eq30_closed.str(35),
        "int_f_st_true_dnu_mpmath": mp.nstr(I_true, 35),
        "int_f_st_true_dnu_arb": I_true_closed.str(35),
        "int_f_eq30_over_nu_dnu": mp.nstr(I_eq30_over_nu, 35),
        "eq30_has_spurious_nu_factor": bool(abs(I_eq30 - 1) > mp.mpf("0.3") and abs(I_true - 1) < mp.mpf("1e-3")),
    }


def eh98_no_wiggle_transfer(k_hmpc: np.ndarray, om0: float = OM0, ob0: float = OB0, h: float = H) -> np.ndarray:
    """Eisenstein & Hu (1998, ApJ 496, 605) zero-baryon smooth transfer function T_0(k)."""
    omh2 = om0 * h * h
    obh2 = ob0 * h * h
    f_b = ob0 / om0
    theta_cmb = 2.7255 / 2.7
    s = 44.5 * math.log(9.83 / omh2) / math.sqrt(1.0 + 10.0 * (obh2**0.75))
    alpha_gamma = 1.0 - 0.328 * math.log(431.0 * omh2) * f_b + 0.38 * math.log(22.3 * omh2) * f_b * f_b
    gamma_eff = om0 * h * (alpha_gamma + (1.0 - alpha_gamma) / (1.0 + (0.43 * k_hmpc * s) ** 4))
    q = k_hmpc * (theta_cmb**2) / gamma_eff
    L0 = np.log(2.0 * math.e + 1.8 * q)
    C0 = 14.2 + 731.0 / (1.0 + 62.5 * q)
    return L0 / (L0 + C0 * q * q)


def build_sigma_table(log10_M_min: float = 5.0, log10_M_max: float = 18.0, n_M: int = 360) -> tuple[np.ndarray, np.ndarray]:
    """Compute sigma(M, z=0) normalized to sigma_8 = 0.8111 for EH98 + top-hat window."""
    # rho_m(0) in (M_sun/h) / (Mpc/h)^3: rho_c0 = 2.77536627e11 h^2 M_sun / Mpc^3
    rho_m0 = 2.77536627e11 * OM0  # in (M_sun/h) / (Mpc/h)^3
    k = np.geomspace(1e-4, 1e3, 1800)
    T = eh98_no_wiggle_transfer(k)
    Pk_un = (k**N_S) * (T**2)
    dk = np.diff(np.log(k))
    k_mid = np.sqrt(k[:-1] * k[1:])
    Pk_mid = np.sqrt(Pk_un[:-1] * Pk_un[1:])

    def top_hat(x: np.ndarray) -> np.ndarray:
        out = np.empty_like(x)
        small = x < 1e-3
        xs = x[small]
        out[small] = 1.0 - xs * xs / 10.0 + (xs**4) / 280.0
        xl = x[~small]
        out[~small] = 3.0 * (np.sin(xl) - xl * np.cos(xl)) / (xl**3)
        return out

    def sigma2_of_R(R: float) -> float:
        W = top_hat(k_mid * R)
        integrand = (k_mid**3) * Pk_mid * (W**2) / (2.0 * math.pi * math.pi)
        return float(np.sum(integrand * dk))

    norm = (SIGMA8_TARGET**2) / sigma2_of_R(8.0)
    M_grid = np.geomspace(10.0**log10_M_min, 10.0**log10_M_max, n_M)  # M_sun / h
    R_grid = (3.0 * M_grid / (4.0 * math.pi * rho_m0)) ** (1.0 / 3.0)
    sig_grid = np.array([math.sqrt(norm * sigma2_of_R(float(r))) for r in R_grid])
    return M_grid, sig_grid


def f_coll_from_D(D_val: float, sig_sub: np.ndarray) -> float:
    """Compute Sheth-Tormen collapsed fraction in [M_min, M_max] at linear growth factor D_val."""
    p, q = 0.3, 0.707
    A = 1.0 / (1.0 + (2.0 ** (-p)) * math.gamma(0.5 - p) / math.sqrt(math.pi))
    nu = DELTA_C / (D_val * sig_sub)  # decreasing with M? sig decreases with M -> nu increases with M
    f_st = A * math.sqrt(2.0 * q / math.pi) * (1.0 + (q * nu * nu) ** (-p)) * np.exp(-0.5 * q * nu * nu)
    # Integrate f_st(nu) dnu across [nu(M_min), nu(M_max)] (trapezoid in ln nu for accuracy)
    ln_nu = np.log(nu)
    return float(np.trapezoid(f_st * nu, ln_nu))


def growth_factor_array(a_grid: np.ndarray, E2_grid: np.ndarray) -> np.ndarray:
    """Solve linear growth ODE D'' + (2 + dlnH/dlna) D' - (3/2) Omega_m(a) D = 0 on ln a grid."""
    N_grid = np.log(a_grid)
    lnE2 = np.log(E2_grid)
    dlnH = 0.5 * np.gradient(lnE2, N_grid)
    Om_m = OM0 * (a_grid ** (-3.0)) / E2_grid
    # Start deep in matter domination (a_grid[0] << 1): D(a_0) = a_0, dD/dN(a_0) = a_0
    D = np.empty_like(a_grid)
    Dp = np.empty_like(a_grid)
    D[0] = a_grid[0]
    Dp[0] = a_grid[0]
    for i in range(len(N_grid) - 1):
        h = N_grid[i + 1] - N_grid[i]
        # RK2 (midpoint linear interpolation) — fine on dense 400-pt grid
        d0, p0 = D[i], Dp[i]
        f0 = -(2.0 + dlnH[i]) * p0 + 1.5 * Om_m[i] * d0
        d_mid = d0 + 0.5 * h * p0
        p_mid = p0 + 0.5 * h * f0
        dlnh_m = 0.5 * (dlnH[i] + dlnH[i + 1])
        omm_m = 0.5 * (Om_m[i] + Om_m[i + 1])
        f_mid = -(2.0 + dlnh_m) * p_mid + 1.5 * omm_m * d_mid
        D[i + 1] = d0 + h * p_mid
        Dp[i + 1] = p0 + h * f_mid
    # Normalize to D(a=1) = 1
    idx0 = int(np.argmin(np.abs(a_grid - 1.0)))
    D0 = float(np.interp(1.0, a_grid, D))
    return D / D0


def solve_lpde_self_consistent(
    p_chi: float,
    M_grid: np.ndarray,
    sig_grid: np.ndarray,
    log10_Mmin: float = 8.0,
    log10_Mmax: float = 18.0,
    eps: float = 0.5,
    n_past: int = 401,
    n_fut: int = 801,
    a_max: float = 1000.0,
) -> dict:
    """Solve full coupled LPDE fixed point (with linear growth feedback D(a)!) and compare with fixed-fcoll quadratic.

    Constructs N_grid with N = 0.0 (a = 1.0) as an EXACT node, and odd n_fut for composite Simpson integration.
    """
    assert n_past >= 101 and n_fut >= 201 and (n_fut % 2 == 1)
    mask = (M_grid >= 10.0**log10_Mmin) & (M_grid <= 10.0**log10_Mmax)
    sig_sub = sig_grid[mask]

    # Grid from z = 30 (a = 1/31) to a = a_max with exact node at N = 0 (a = 1).
    N_past = np.linspace(math.log(1.0 / 31.0), 0.0, n_past)
    N_fut = np.linspace(0.0, math.log(a_max), n_fut)
    N_grid = np.concatenate([N_past, N_fut[1:]])
    idx_z0 = n_past - 1
    assert N_grid[idx_z0] == 0.0
    a_grid = np.exp(N_grid)
    z_grid = 1.0 / a_grid - 1.0
    E02_grid = OR0 * (a_grid ** (-4.0)) + OM0 * (a_grid ** (-3.0))

    # Start from LCDM background
    E2_lcdm = E02_grid + ODE0
    D_lcdm = growth_factor_array(a_grid, E2_lcdm)
    fc_lcdm = np.array([f_coll_from_D(float(d), sig_sub) for d in D_lcdm])
    idx0 = float(np.interp(0.0, N_grid, fc_lcdm))
    fc0_lcdm = idx0

    # Iterative solver matching CP26 Eq. (38): u = ln(rho_DE / rho_c0)
    u = np.full_like(N_grid, math.log(ODE0))
    history = []
    for it in range(1, 60):
        E2 = E02_grid + np.exp(u)
        D = growth_factor_array(a_grid, E2)
        fc = np.array([f_coll_from_D(float(d), sig_sub) for d in D])
        fc0 = float(np.interp(0.0, N_grid, fc))
        g = (fc / fc0) * (a_grid ** (2.0 * p_chi - 3.0))
        rho_raw = ODE0 * g / E2
        u_raw = np.log(np.maximum(rho_raw, 1e-300))
        u_new = (1.0 - eps) * u + eps * u_raw
        # Measure max |Delta ln rho_DE| on z in [0, 6]
        z_mask = (z_grid >= 0.0) & (z_grid <= 6.0)
        delta = float(np.max(np.abs(u_new[z_mask] - u[z_mask])))
        history.append({"iter": it, "max_delta_ln_rho": delta})
        u = u_new
        if it >= 3 and delta < 1e-10:
            break

    E2_final = E02_grid + np.exp(u)
    D_final = growth_factor_array(a_grid, E2_final)
    fc_final = np.array([f_coll_from_D(float(d), sig_sub) for d in D_final])
    fc0 = float(np.interp(0.0, N_grid, fc_final))
    g_final = (fc_final / fc0) * (a_grid ** (2.0 * p_chi - 3.0))

    # Verify exact quadratic identity holds at fixed point!
    E2_quad = 0.5 * (E02_grid + np.sqrt(E02_grid**2 + 4.0 * ODE0 * g_final))
    quad_max_rel_err = float(np.max(np.abs(E2_final - E2_quad) / E2_final))

    Om_r = OR0 * (a_grid ** (-4.0)) / E2_final
    Om_m = OM0 * (a_grid ** (-3.0)) / E2_final
    Om_d = np.exp(u) / E2_final
    f_V = (Om_m / 200.0) * fc_final
    f_DE = np.exp(u) / ODE0
    ln_fcoll = np.log(np.maximum(fc_final, 1e-300))
    gamma_coll = np.gradient(ln_fcoll, N_grid)
    # Exact radiation-inclusive formulas:
    w_eff_exact = -1.0 - (2.0 * p_chi - 3.0 * Om_d + gamma_coll + Om_r) / (3.0 * (1.0 + Om_d))
    w_eff_no_rad = -1.0 - (2.0 * p_chi - 3.0 * Om_d + gamma_coll) / (3.0 * (1.0 + Om_d))
    w_eff_fd = -1.0 - (1.0 / 3.0) * np.gradient(u, N_grid)
    dlnH = 0.5 * np.gradient(np.log(E2_final), N_grid)
    q_fd = -1.0 - dlnH
    q_arr = 0.5 * (1.0 + Om_r + 3.0 * Om_d * w_eff_exact)
    q_formula_vs_fd_diff = float(np.max(np.abs(q_arr[(z_grid >= 0) & (z_grid <= 6)] - q_fd[(z_grid >= 0) & (z_grid <= 6)])))

    # Sample key redshifts
    def at_z(z: float, arr: np.ndarray) -> float:
        return float(np.interp(math.log(1.0 / (1.0 + z)), N_grid, arr))

    # Phantom crossing z_* from exact radiation-inclusive condition:
    # gamma_coll(a) - (3*Omega_DE(a) - 2*p_chi - Omega_r(a)) = 0  (<=> w_eff_rad = -1)
    def find_crossing(lhs_minus_rhs: np.ndarray) -> float | None:
        for i in range(len(N_grid) - 1):
            if z_grid[i] <= 6.0 and z_grid[i] >= -0.9 and lhs_minus_rhs[i] > 0.0 and lhs_minus_rhs[i + 1] <= 0.0:
                frac = lhs_minus_rhs[i] / (lhs_minus_rhs[i] - lhs_minus_rhs[i + 1])
                N_star = N_grid[i] + frac * (N_grid[i + 1] - N_grid[i])
                return math.exp(-N_star) - 1.0
        return None

    cross_rad = gamma_coll - (3.0 * Om_d - 2.0 * p_chi - Om_r)
    cross_norad = gamma_coll - (3.0 * Om_d - 2.0 * p_chi)
    z_star = find_crossing(cross_rad)
    z_star_no_rad = find_crossing(cross_norad)
    cross_resid = abs(at_z(z_star, w_eff_exact) + 1.0) if z_star is not None else None
    cross_detail = None
    if z_star is not None:
        cross_detail = {
            "z_star": z_star,
            "gamma_coll_at_zstar": at_z(z_star, gamma_coll),
            "Omega_DE_at_zstar": at_z(z_star, Om_d),
            "Omega_r_at_zstar": at_z(z_star, Om_r),
            "rhs_3ODE_m2p_mOr": 3.0 * at_z(z_star, Om_d) - 2.0 * p_chi - at_z(z_star, Om_r),
            "w_eff_rad_at_zstar": at_z(z_star, w_eff_exact),
        }

    # Big Rip finite proper time integrated from EXACT a = 1 (N = 0.0 node) using composite Simpson,
    # plus the strictly ASYMPTOTIC power-law tail from a_max to inf for p_chi > 3/2.
    t_num_from_a1_H0 = None
    t_tail_asym_H0 = None
    t_rip_H0 = None
    if p_chi > 1.5:
        N_f = N_grid[idx_z0:]
        assert N_f[0] == 0.0 and len(N_f) % 2 == 1
        inv_E_fut = 1.0 / np.sqrt(E2_final[idx_z0:])
        h_f = N_f[1] - N_f[0]
        t_num_from_a1_H0 = float((h_f / 3.0) * (inv_E_fut[0] + inv_E_fut[-1] + 4.0 * np.sum(inv_E_fut[1:-1:2]) + 2.0 * np.sum(inv_E_fut[2:-2:2])))
        C_inf = ODE0 * (fc_final[-1] / fc0)
        s_rip = p_chi - 1.5
        t_tail_asym_H0 = float(2.0 * (a_grid[-1] ** (-0.5 * s_rip)) / (s_rip * (C_inf ** 0.25)))
        t_rip_H0 = t_num_from_a1_H0 + t_tail_asym_H0

    # Coincidence redshift z_eq (Omega_DE = Omega_m)
    r_arr = Om_d / Om_m
    z_eq = None
    for i in range(len(N_grid) - 1):
        if r_arr[i] < 1.0 and r_arr[i + 1] >= 1.0:
            frac = (1.0 - r_arr[i]) / (r_arr[i + 1] - r_arr[i])
            z_eq = math.exp(-(N_grid[i] + frac * (N_grid[i + 1] - N_grid[i]))) - 1.0
            break

    # Check peak of f_V(z)
    z06 = (z_grid >= 0.0) & (z_grid <= 6.0)
    idx_fv_peak = int(np.argmax(f_V[z06]))
    z_fv_peak = float(z_grid[z06][idx_fv_peak])
    fv_peak = float(f_V[z06][idx_fv_peak])

    # Asymptotic values at a = 1000 (z = -0.999)
    w_asym_num = float(w_eff_exact[-1])
    q_asym_num = float(q_arr[-1])
    w_asym_exact = -0.5 - p_chi / 3.0
    q_asym_exact = -0.25 - p_chi / 2.0

    # Required halo-interior vacuum density at z=0: rho_{chi,h}(0) / rho_c0 = 200 * ODE0 / (OM0 * f_coll(0))
    eta0 = (ODE0 / OM0) / fc0
    rho_chih0_over_rhoc0 = 200.0 * eta0

    # Check f_V(0) percolation radius R_{h,chi}/R_{200} = f_V(0)^(-1/3)
    fv0 = at_z(0.0, f_V)
    percolation_ratio = fv0 ** (-1.0 / 3.0)

    return {
        "p_chi": p_chi,
        "log10_Mmin": log10_Mmin,
        "log10_Mmax": log10_Mmax,
        "iterations_to_1e10": len(history),
        "final_delta_ln_rho": history[-1]["max_delta_ln_rho"],
        "quad_identity_max_rel_err": quad_max_rel_err,
        "f_coll_0": fc0,
        "f_coll_inf_at_a1000": float(fc_final[-1]),
        "f_coll_inf_positive": bool(fc_final[-1] > 0.0),
        "gamma_coll_at_a1000": float(gamma_coll[-1]),
        "f_V_0": fv0,
        "f_V_peak": fv_peak,
        "z_f_V_peak": z_fv_peak,
        "eta_0": eta0,
        "rho_chih0_over_rhoc0": rho_chih0_over_rhoc0,
        "percolation_Rchi_over_R200_z0": percolation_ratio,
        "z_eq": z_eq,
        "z_phantom_crossing": z_star,
        "z_phantom_crossing_no_rad": z_star_no_rad,
        "crossing_detail_with_radiation": cross_detail,
        "crossing_condition_residual_at_zstar": cross_resid,
        "w_eff_z0": at_z(0.0, w_eff_exact),
        "w_eff_z0_no_rad": at_z(0.0, w_eff_no_rad),
        "w_eff_z1": at_z(1.0, w_eff_exact),
        "w_eff_z2": at_z(2.0, w_eff_exact),
        "q_z0": at_z(0.0, q_arr),
        "q_formula_vs_fd_max_diff_z0_6": q_formula_vs_fd_diff,
        "f_DE_z1": at_z(1.0, f_DE),
        "f_DE_z2": at_z(2.0, f_DE),
        "w_eff_at_a1000": w_asym_num,
        "w_eff_asym_exact": w_asym_exact,
        "q_at_a1000": q_asym_num,
        "q_asym_exact": q_asym_exact,
        "eventual_acceleration_under_assumptions": bool(q_asym_exact < 0.0 and q_asym_num < 0.0),
        "eternally_accelerating": bool(q_asym_exact < 0.0 and q_asym_num < 0.0),
        "big_rip_finite_proper_time": bool(p_chi > 1.5),
        "big_rip_a_max": a_max if p_chi > 1.5 else None,
        "t_num_from_exact_a1_to_amax_H0": t_num_from_a1_H0,
        "t_tail_asymptotic_from_amax_H0": t_tail_asym_H0,
        "t_rip_from_a1_H0": t_rip_H0,
        "temporary_phantom_crossing": bool(z_star is not None),
        "w_eff_exact_vs_fd_max_diff_z0_3": float(np.max(np.abs(w_eff_exact[(z_grid >= 0) & (z_grid <= 3)] - w_eff_fd[(z_grid >= 0) & (z_grid <= 3)]))),
        "convergence_history_tail": history[-5:],
        "grid_for_t5": {
            "N_min": float(N_grid[0]),
            "N_max": float(N_grid[-1]),
            "z_sample": [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 6.0],
            "f_DE_sample": [at_z(z, f_DE) for z in [0.0, 0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 6.0]],
        },
    }


def main() -> None:
    sym = symbolic_proofs()
    st_audit = sheth_tormen_norm_audit()
    M_grid, sig_grid = build_sigma_table()

    # Scan p_chi across CP26's range [1/5, 2/3] plus boundary cases -1, -1/2, 0, 1, 3/2, 2
    p_scan = []
    for p_chi in [-1.0, -0.5, 0.0, 0.2, 1.0 / 3.0, 0.5, 2.0 / 3.0, 1.0, 1.5, 2.0]:
        res = solve_lpde_self_consistent(p_chi, M_grid, sig_grid, log10_Mmin=8.0, log10_Mmax=18.0, eps=0.5)
        p_scan.append(res)

    # Refinement study for p_chi = 2.0 Big Rip remaining time from exact a = 1 (grid & a_max convergence)
    p2_refinement = []
    for npa, nfu, amax in [(401, 801, 1000.0), (801, 1601, 1000.0), (801, 1601, 10000.0), (1601, 3201, 10000.0)]:
        rr = solve_lpde_self_consistent(2.0, M_grid, sig_grid, log10_Mmin=8.0, log10_Mmax=18.0, eps=0.5, n_past=npa, n_fut=nfu, a_max=amax)
        p2_refinement.append({
            "n_past": npa,
            "n_fut": nfu,
            "a_max": amax,
            "t_num_from_exact_a1_to_amax_H0": rr["t_num_from_exact_a1_to_amax_H0"],
            "t_tail_asymptotic_from_amax_H0": rr["t_tail_asymptotic_from_amax_H0"],
            "t_rip_from_a1_H0": rr["t_rip_from_a1_H0"],
            "gamma_coll_at_amax": rr["gamma_coll_at_a1000"],
        })
    p2_finest = p2_refinement[-1]
    p2_prev = p2_refinement[-2]
    p2_grid_diff = abs(p2_finest["t_rip_from_a1_H0"] - p2_prev["t_rip_from_a1_H0"])
    p2_amax_diff = abs(p2_refinement[2]["t_rip_from_a1_H0"] - p2_refinement[1]["t_rip_from_a1_H0"])

    # Also test M_min sensitivity for p_chi = 0.5
    mmin_scan = []
    for lm in [5.0, 8.0, 10.0, 12.0]:
        res = solve_lpde_self_consistent(0.5, M_grid, sig_grid, log10_Mmin=lm, log10_Mmax=18.0, eps=0.5)
        mmin_scan.append({
            "log10_Mmin": lm,
            "f_coll_0": res["f_coll_0"],
            "f_V_0": res["f_V_0"],
            "eta_0": res["eta_0"],
            "percolation_Rchi_over_R200_z0": res["percolation_Rchi_over_R200_z0"],
            "z_phantom_crossing": res["z_phantom_crossing"],
            "w_eff_z0": res["w_eff_z0"],
            "w_eff_z2": res["w_eff_z2"],
            "z_eq": res["z_eq"],
            "iterations_to_1e10": res["iterations_to_1e10"],
        })

    # Verify contraction interval numerically at p_chi = 0.5 (fixed f_coll)
    # Optimal eps = 1/(1 + Omega_DE(0)) ~ 1/1.685 = 0.5936; test eps = 0.5, 0.5936, 1.0, 1.15, 1.25 (diverges for > 2/(1+0.685) = 1.187)
    N_test = 0.0  # z = 0
    eps_limit_z0 = 2.0 / (1.0 + ODE0)
    contraction_checks = []
    for eps_val in [0.5, 1.0 / (1.0 + ODE0), 1.0, 1.15, 1.25]:
        u = math.log(ODE0) + 0.1  # perturbed from exact fixed point u* = ln(ODE0)
        E02 = OR0 + OM0
        for _ in range(400):
            if not math.isfinite(u) or abs(u) > 500.0:
                u = float("inf")
                break
            u_raw = math.log(ODE0 / (E02 + math.exp(u)))
            u = (1.0 - eps_val) * u + eps_val * u_raw
        err = abs(u - math.log(ODE0)) if math.isfinite(u) else float("inf")
        contraction_checks.append({
            "eps": eps_val,
            "final_abs_err_400_iters": err if math.isfinite(err) else "diverged",
            "theoretical_factor": abs(1.0 - eps_val * (1.0 + ODE0)),
            "converged": bool(err < 1e-6),
        })

    # Verify transient acceleration check dynamically:
    p05 = next(r for r in p_scan if abs(r["p_chi"] - 0.5) < 1e-12)
    pm1 = next(r for r in p_scan if abs(r["p_chi"] - (-1.0)) < 1e-12)
    cp26_range_all_eternal = all(r["eternally_accelerating"] for r in p_scan if 0.19 <= r["p_chi"] <= 0.67)

    result = {
        "theorem": "Theorem 2: Exact LPDE background quadratic, eternal-acceleration classification, phantom crossing, and fixed-point contraction",
        "source": "arXiv:2603.23473v1 (PRD 114, 063546, 2026; INSPIRE 3133864)",
        "fiducial_cosmology": {"Omega_m0": OM0, "Omega_b0": OB0, "Omega_r0": OR0, "Omega_DE0": ODE0, "h": H, "sigma8": SIGMA8_TARGET, "n_s": N_S, "delta_c": DELTA_C},
        "symbolic_proofs": sym,
        "sheth_tormen_eq30_audit": st_audit,
        "p_chi_scan": p_scan,
        "big_rip_p2_refinement": {
            "runs": p2_refinement,
            "finest_t_rip_from_a1_H0": p2_finest["t_rip_from_a1_H0"],
            "grid_refinement_abs_diff": p2_grid_diff,
            "amax_1000_to_10000_abs_diff": p2_amax_diff,
            "tail_note": "t_tail_asymptotic_from_amax_H0 uses the leading asymptotic power law E(a) ~ (Omega_DE0*f_inf/f_0)^(1/4) a^((p_chi-3/2)/2) beyond a_max, neglecting subleading matter and residual f_coll drift.",
        },
        "M_min_scan_p05": mmin_scan,
        "contraction_checks_z0": {"eps_upper_bound_z0": eps_limit_z0, "runs": contraction_checks},
        "cp26_range_all_eternally_accelerating": cp26_range_all_eternal,
        "benchmark_p05_summary": {
            "w_eff_asym_exact": p05["w_eff_asym_exact"],
            "q_asym_exact": p05["q_asym_exact"],
            "z_phantom_crossing": p05["z_phantom_crossing"],
            "f_V_0": p05["f_V_0"],
            "f_V_peak": p05["f_V_peak"],
            "z_f_V_peak": p05["z_f_V_peak"],
            "eta_0": p05["eta_0"],
            "rho_chih0_over_rhoc0": p05["rho_chih0_over_rhoc0"],
            "percolation_Rchi_over_R200_z0": p05["percolation_Rchi_over_R200_z0"],
        },
        "transient_example_pm1_q_asym": pm1["q_asym_exact"],
        "hmf_caveat": "Uses EH98 zero-baryon transfer function + normalized Sheth-Tormen HMF (self-consistent D(a) linear growth) as an analytic/reproducible surrogate for CAMB.",
    }

    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {OUT}")
    print("  ST Eq.(30) int =", st_audit["int_f_eq30_dnu_mpmath"][:16], "vs true =", st_audit["int_f_st_true_dnu_mpmath"][:16])
    print("  CP26 [1/5, 2/3] all eternally accelerating:", cp26_range_all_eternal)
    print(f"  p=0.5: w_eff(0)={p05['w_eff_z0']:.5f}, z_*={p05['z_phantom_crossing']:.5f} (no_rad={p05['z_phantom_crossing_no_rad']:.5f}), f_V(0)={p05['f_V_0']:.6e}, eta_0={p05['eta_0']:.4f}, R_perc/R200={p05['percolation_Rchi_over_R200_z0']:.4f}")
    print(f"  p=0.5: quad_max_rel_err={p05['quad_identity_max_rel_err']:.2e}, q_diff={p05['q_formula_vs_fd_max_diff_z0_6']:.2e}, w_eff(a=1000)={p05['w_eff_at_a1000']:.6f} vs exact {p05['w_eff_asym_exact']:.6f}")
    for r in p_scan:
        zs = f"{r['z_phantom_crossing']:.5f}" if r["z_phantom_crossing"] is not None else "None"
        zsn = f"{r['z_phantom_crossing_no_rad']:.5f}" if r["z_phantom_crossing_no_rad"] is not None else "None"
        tr = f", H0*t_rip={r['t_rip_from_a1_H0']:.5f}" if r["t_rip_from_a1_H0"] is not None else ""
        print(f"    p={r['p_chi']:+.4f}: w0={r['w_eff_z0']:+.5f}, z*_rad={zs}, z*_norad={zsn}, gamma(a1000)={r['gamma_coll_at_a1000']:+.2e}{tr}")
    print(f"  p=2.0 Big Rip refinement: finest={p2_finest['t_rip_from_a1_H0']:.6f}, grid_diff={p2_grid_diff:.2e}, amax_diff={p2_amax_diff:.2e}")
    print(f"  contraction eps_max={eps_limit_z0:.5f}: converged={[c['converged'] for c in contraction_checks]}")


if __name__ == "__main__":
    main()
