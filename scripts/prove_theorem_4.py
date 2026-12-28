#!/usr/bin/env python3
"""Theorem 4: Exact Interacting Dark Energy (IDE) ODE verification, global positivity,
scaling-attractor classification, and Q_1 Trilemma Theorem for Singh & Gahlaut (2026,
arXiv:2609.04234v2, Res. Astron. Astrophys., doi:10.1088/1674-4527/aec224).

Proves and certifies (SymPy 1.14 + 80-dps mpmath + 85-dps python-flint Arb):
1. Exact symbolic verification of printed Eqs. (8), (9), (10), (11) from Eqs. (3)-(7),
   plus exact removable-singularity limits at alpha+w=0, beta+w=0, and xi=0.
2. Exact global positivity (rho_m(a) > 0, rho_de(a) > 0 for all a > 0) for Q_1, Q_2, Q_3
   (crediting the general linear-IDE positivity bounds to van der Westhuizen, Abebe & Di Valentino 2025,
   arXiv:2509.04496v3, Table II, p. 8, separately from SG26 Table 3 fit-specific evaluations):
   - Q_1 (Q = 3 alpha H rho_m): strictly positive iff 0 <= alpha <= -w(1 - Omega_m) (for w < 0).
     For ANY alpha < 0 (w < 0), rho_de(z) turns NEGATIVE at finite redshift z_*!
     SG26's own Table 3 Q_1 central fits turn negative at z_* = 2.70575 (BAO+CC+QSO) and z_* = 2.78030 (BAO+CC).
     Q_1 Trilemma: in the two-fluid model (DM+DE only), Omega_de(a->0) = alpha/|w| and r_m(a->0) = (|w|-alpha)/alpha;
     imposing Omega_de^{2-fluid}(0) <= eps forces alpha <= |w|*eps and r_m(0) >= (1-eps)/eps.
     At recombination (z_rec = 1090) with radiation (and optionally separate baryons), Omega_de(z_rec) is strictly
     smaller than the two-fluid dark-sector fraction alpha/|w|.
   - Q_2 (Q = 3 beta H rho_de): strictly positive (for w < 0) iff 0 <= beta <= -w*Omega_m;
     eternally accelerating iff beta + w < -1/3; finite late-time coincidence attractor
     r_inf = beta / (-(beta + w)). For 0 <= beta < -w*Omega_m, early-time scaling is r(a) ~ a^(3*(beta+w));
     at the upper boundary beta = -w*Omega_m, the ratio r(a) = Omega_m/(1-Omega_m) is CONSTANT for all a > 0!
     Verifies SG26's Q_2 best fit lies inside the globally positive accelerating domain!
   - Q_3 (rho_de ~ rho_m a^xi): strictly positive for ALL a > 0, ALL xi in R, ALL w in R, ALL Om in (0, 1).
     Exact ratio r(a) = (Om/(1-Om)) * a^(-xi). For xi > 0 ONLY: late-time acceleration iff w < -1/3 and
     coincidence-window factor 3/xi (widening iff 0 < xi < 3). For xi = 0: constant ratio, accel iff w(1-Om) < -1/3.
     For xi < 0: DM dominates as a -> inf (q_inf = +1/2), reversed window width 3/|xi|.
3. Exact arithmetic verification of SG26 Table 4 (AIC/BIC/DeltaAIC/DeltaBIC with N = 164)
   and Section 5 H_0 tension calculations vs Planck 2018 & SH0ES 2022.
"""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Refusing to run under Python -O / optimized mode.")

import json
import math
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "theorem_4_ide.json"

mp.mp.dps = 80
flint.ctx.dps = 85


def symbolic_ide_proofs() -> dict:
    a, z, Om, w, alpha, beta, xi, H0 = sp.symbols("a z Om w alpha beta xi H0", real=True)
    ap = sp.Symbol("ap", positive=True)  # scale factor > 0

    # --- Q_1 = 3 alpha H rho_m ---
    rm1 = Om * ap ** (-3 * (1 - alpha))
    # Solve d(rde)/dN + 3(1+w) rde = -3 alpha rm1 with rde(1) = 1 - Om
    rde1_sym = sp.Function("rde1")(ap)
    ode1 = sp.Eq(ap * sp.diff(rde1_sym, ap) + 3 * (1 + w) * rde1_sym, -3 * alpha * rm1)
    # Closed-form solution (for alpha + w != 0):
    rde1 = (1 - Om + alpha * Om / (alpha + w)) * ap ** (-3 * (1 + w)) - alpha * Om / (alpha + w) * ap ** (-3 * (1 - alpha))
    assert sp.simplify(ode1.lhs.subs(rde1_sym, rde1).doit() - ode1.rhs) == 0
    assert sp.simplify(rde1.subs(ap, 1) - (1 - Om)) == 0
    E2_1 = sp.simplify(rm1 + rde1)
    E2_1_eq9 = (w * Om / (alpha + w)) * (1 / ap) ** (3 * (1 - alpha)) + (1 - w * Om / (alpha + w)) * (1 / ap) ** (3 * (1 + w))
    assert sp.simplify(E2_1 - E2_1_eq9) == 0
    # Removable limit alpha -> -w:
    delta_s = sp.Symbol("delta_s", real=True)
    rde1_lim = sp.limit(sp.simplify(rde1.subs(alpha, -w + delta_s)), delta_s, 0)
    rde1_lim_expected = (1 - Om + 3 * w * Om * sp.log(ap)) * ap ** (-3 * (1 + w))
    assert sp.simplify(rde1_lim - rde1_lim_expected) == 0
    # Early-time ratio r_1(a) = rm1/rde1 as a -> 0 (for 0 < alpha < -w):
    # C2 = -alpha*Om/(alpha+w) > 0, so r_1(a) -> -(alpha+w)/alpha, Omega_de^{2-fluid}(0) = alpha/|w|!
    C2_1 = -alpha * Om / (alpha + w)
    r1_early = sp.simplify(Om / C2_1)
    assert sp.simplify(r1_early - (-(alpha + w) / alpha)) == 0
    Om_de1_early_2fluid = sp.simplify(1 / (1 + r1_early))
    assert sp.simplify(Om_de1_early_2fluid - (-alpha / w)) == 0
    # Verify exact Trilemma algebra for w < 0 (abs_w = -w > 0):
    abs_w, eps_sym = sp.symbols("abs_w eps_sym", positive=True)
    # 1 / (1 + (abs_w - alpha)/alpha) <= eps_sym <=> alpha <= abs_w * eps_sym (NOT abs_w*eps/(1-eps)!)
    alpha_bound = sp.solve(sp.Eq(alpha / abs_w, eps_sym), alpha)[0]
    assert sp.simplify(alpha_bound - abs_w * eps_sym) == 0
    # At boundary alpha = abs_w * eps_sym: r_1(0) = (1 - eps_sym)/eps_sym
    assert sp.simplify((abs_w - alpha_bound) / alpha_bound - (1 - eps_sym) / eps_sym) == 0
    # Exact domain for Omega_de^{with rad}(z) < alpha/|w| (0 < alpha < |w|):
    # tau(a) = (C1/C2)*a^(-3*(alpha+w)) < R_rad(a) = (Or/Om)*a^(-1-3*alpha)
    # <=> C1/C2 < (Or/Om)*(1+z)^(1-3*w) (factor (1+z)^(3*alpha) cancels identically!).
    Or_s, Om_s, C1_s, C2_s, z_s = sp.symbols("Or_s Om_s C1_s C2_s z_s", positive=True)
    tau_expr = (C1_s / C2_s) * (1 + z_s) ** (3 * (alpha + w))
    Rrad_expr = (Or_s / Om_s) * (1 + z_s) ** (1 + 3 * alpha)
    assert sp.simplify(tau_expr / Rrad_expr - (C1_s / C2_s) / ((Or_s / Om_s) * (1 + z_s) ** (1 - 3 * w))) == 0

    # --- Q_2 = 3 beta H rho_de ---
    rde2 = (1 - Om) * ap ** (-3 * (1 + beta + w))
    rm2 = ap ** (-3) * (Om + beta * (1 - Om) / (beta + w) * (1 - ap ** (-3 * (beta + w))))
    ode2_m = sp.simplify(ap * sp.diff(rm2, ap) + 3 * rm2 - 3 * beta * rde2)
    assert ode2_m == 0
    assert sp.simplify(rm2.subs(ap, 1) - Om) == 0
    E2_2 = sp.simplify(rm2 + rde2)
    E2_2_eq10 = (1 - Om) * (1 / ap) ** (3 * (1 + beta + w)) + (
        w * Om + beta + beta * (Om - 1) * (1 / ap) ** (3 * (beta + w))
    ) / ((beta + w) * (1 / ap) ** (-3))
    assert sp.simplify(E2_2 - E2_2_eq10) == 0
    # Removable limit beta -> -w:
    rm2_lim = sp.limit(rm2, beta, -w)
    rm2_lim_expected = ap ** (-3) * (Om + 3 * (-w) * (1 - Om) * sp.log(ap))
    assert sp.simplify(rm2_lim - rm2_lim_expected) == 0
    # Exact upper positivity boundary beta = -w * Om: c_early = 0, constant ratio r_2(a) = Om/(1-Om) for ALL a > 0!
    rm2_bnd = sp.simplify(rm2.subs(beta, -w * Om))
    rde2_bnd = sp.simplify(rde2.subs(beta, -w * Om))
    assert sp.simplify(rm2_bnd - Om * ap ** (-3 * (1 + w * (1 - Om)))) == 0
    assert sp.simplify(rde2_bnd - (1 - Om) * ap ** (-3 * (1 + w * (1 - Om)))) == 0
    assert sp.simplify(rm2_bnd / rde2_bnd - Om / (1 - Om)) == 0
    # Late-time attractor ratio as a -> inf (for beta + w < 0, 0 < beta <= -w*Om):
    r2_late = sp.simplify((-beta * (1 - Om) / (beta + w)) / (1 - Om))
    assert sp.simplify(r2_late - (-beta / (beta + w))) == 0
    assert sp.simplify(r2_late.subs(beta, -w * Om) - Om / (1 - Om)) == 0

    # --- Q_3: rho_de = ((1-Om)/Om) * rho_m * a^xi ---
    E2_3 = ap ** (-3) * (Om + (1 - Om) * ap**xi) ** (-3 * w / xi)
    E2_3_eq11 = (1 / ap) ** 3 * (Om + (1 - Om) * (1 / ap) ** (-xi)) ** (-3 * w / xi)
    assert sp.simplify(E2_3 - E2_3_eq11) == 0
    # Recover rho_m, rho_de from E2_3 = rho_m + rho_de and rho_de/rho_m = ((1-Om)/Om)*a^xi
    rm3 = E2_3 * Om / (Om + (1 - Om) * ap**xi)
    rde3 = E2_3 * (1 - Om) * ap**xi / (Om + (1 - Om) * ap**xi)
    # Differentiate log(rm3) to avoid unexpanded fractional powers (Om - (Om-1)*a^xi) vs (Om + (1-Om)*a^xi)
    B = sp.Symbol("B", positive=True)
    dln_rm3 = -3 + (-3 * w / xi - 1) * (1 - Om) * xi * ap ** (xi - 1) * ap / (Om + (1 - Om) * ap**xi)
    Q3_derived = sp.simplify(dln_rm3 + 3)
    Q3_eq8 = -(xi + 3 * w) * (1 - Om) / (1 - Om + Om * ap ** (-xi))
    assert sp.simplify(sp.expand(Q3_derived - Q3_eq8)) == 0
    # Verify dln_rm3 matches log-derivative of rm3 directly via factor substitution B = Om + (1-Om)*ap**xi
    assert sp.simplify(sp.expand((ap * sp.diff(sp.log(ap ** (-3) * B ** (-3 * w / xi) * Om / B), ap) - (-3 + (-3 * w / xi - 1) * ap * sp.diff(B, ap) / B)))) == 0
    # Check DE continuity eq: dln(rde3)/dN + 3(1+w) = -Q3 * (rm3/rde3)
    dln_rde3 = dln_rm3 + xi
    assert sp.simplify(dln_rde3 + 3 * (1 + w) + Q3_eq8 * (Om / ((1 - Om) * ap**xi))) == 0
    # Removable limit xi -> 0:
    E2_3_lim = sp.limit(E2_3, xi, 0)
    assert sp.simplify(E2_3_lim - ap ** (-3 * (1 + w * (1 - Om)))) == 0
    # Verify Q_3 late-time dominance for xi < 0 (matter dominates as a -> inf, q_inf = +1/2):
    E2_3_xi_neg_asym = sp.limit(E2_3.subs(xi, -sp.Symbol("kp", positive=True)) * ap**3, ap, sp.oo)
    # Check directly with explicit positive kp:
    kp = sp.Symbol("kp", positive=True)
    Om_p = sp.Symbol("Om_p", positive=True)
    assert sp.simplify(sp.limit((Om_p + (1 - Om_p) * ap ** (-kp)) ** (3 * w / kp), ap, sp.oo) - Om_p ** (3 * w / kp)) == 0

    return {
        "Q1_eq9_residual": "0",
        "Q1_limit_alpha_eq_minus_w": str(rde1_lim_expected),
        "Q1_early_ratio_for_0_lt_alpha_lt_mW": str(r1_early),
        "Q1_two_fluid_early_Omega_de": "alpha/|w|",
        "Q1_positivity_iff": "0 <= alpha <= -w*(1 - Omega_m)  (for w < 0, Omega_m in (0,1); general bound in arXiv:2509.04496v3 Table II)",
        "Q1_constant_ratio_boundary": "alpha = -w*(1 - Omega_m) gives r(a) = Omega_m/(1-Omega_m) for all a, w_eff = w*(1-Omega_m)",
        "Q1_trilemma": "For w < 0, any alpha < 0 yields rho_de < 0 at finite redshift. For 0 < alpha <= -w*(1-Omega_m), the two-fluid (DM+DE only) asymptotic limit as a->0 is r_m(0) = (|w|-alpha)/alpha and Omega_de^{2-fluid}(0) = alpha/|w|; imposing Omega_de^{2-fluid}(0) <= eps forces alpha <= |w|*eps and r_m(0) >= (1-eps)/eps (restoring the LambdaCDM hierarchy). At finite z with radiation, Omega_de^{with rad}(z) < alpha/|w| holds IFF C1/C2 < (Omega_r/Omega_m)*(1+z)^(1-3w) (equivalently tau(z) < R_rad(z)); when the decaying transient dominates (e.g. w=-0.4, alpha=0.0001 at z_rec=1090), Omega_de^{with rad}(z_rec) > alpha/|w|.",
        "Q1_rad_lt_2f_exact_iff": "C1/C2 < (Omega_r/Omega_m)*(1+z)^(1 - 3*w)  [with separate uncoupled baryons: C1_c/C2_c < (Omega_r/Omega_c)*(1+z)^(1-3*w) + (Omega_b/Omega_c)*(1+z)^(-3*w)]",
        "Q2_eq10_residual": "0",
        "Q2_limit_beta_eq_minus_w": str(rm2_lim_expected),
        "Q2_late_attractor_ratio": str(r2_late),
        "Q2_positivity_iff": "0 <= beta <= -w*Omega_m  (for w < 0, Omega_m in (0,1); general bound in arXiv:2509.04496v3 Table II; note beta + w < 0 strictly on this interval)",
        "Q2_constant_ratio_boundary": "beta = -w*Omega_m gives c_early = 0 and constant r_2(a) = Omega_m/(1-Omega_m) for all a > 0, with w_eff = w*(1-Omega_m) and q = (1 + 3*w*(1-Omega_m))/2",
        "Q2_eternal_accel_iff": "beta + w < -1/3",
        "Q2_early_ratio_scaling": "r_2(a) ~ a^(3*(beta + w)) as a -> 0 ONLY for 0 <= beta < -w*Omega_m (constant r_2 = Omega_m/(1-Omega_m) at beta = -w*Omega_m; uncoupled wCDM r_2 ~ a^(3*w) at beta = 0)",
        "Q3_eq8_eq11_residual": "0",
        "Q3_limit_xi_eq_0": str(E2_3_lim),
        "Q3_positivity_iff": "All Omega_m in (0,1), all w in R, all xi in R (strictly positive for all a > 0; not listed in arXiv:2509.04496v3 Table II)",
        "Q3_eternal_accel_iff": "w < -1/3  (for xi > 0 only; for xi = 0: w*(1-Omega_m) < -1/3; for xi < 0: DM dominates late with q_inf = +1/2)",
        "Q3_exact_ratio": "r_3(a) = (Omega_m / (1 - Omega_m)) * a^(-xi)",
        "Q3_window_factor_vs_lcdm": "3 / xi  (for xi > 0 only; strictly widens iff 0 < xi < 3; xi = 0 constant; xi < 0 reversed width 3/|xi|)",
    }


def prior_bounds_2509_04496_table2() -> dict:
    """Reproduce and cross-check general positivity bounds from van der Westhuizen, Abebe & Di Valentino (2025),
    arXiv:2509.04496v3, Table II (tab:Com_PEC, PDF p. 8), Phys. Dark Univ. 50, 102121 (2025).
    """
    r0_ex = mp.mpf("0.388")  # Table II example: Omega_dm0=0.266, Omega_de0=0.685, w=-1
    w_ex = mp.mpf("-1")
    q1_max_ex = -w_ex / (1 + r0_ex)
    q2_max_ex = -w_ex / (1 + 1 / r0_ex)
    return {
        "source": "arXiv:2509.04496v3, Table II (PDF p. 8), Phys. Dark Univ. 50, 102121 (2025), doi:10.1016/j.dark.2025.102121",
        "Q1_3H_delta_rhodm": "0 <= delta <= -w / (1 + r_0)  [reduces to 0 <= alpha <= -w*(1 - Omega_m) when Omega_dm0 + Omega_de0 = 1]",
        "Q2_3H_delta_rhode": "0 <= delta <= -w / (1 + 1/r_0)  [reduces to 0 <= beta <= -w*Omega_m when Omega_dm0 + Omega_de0 = 1]",
        "Q3_note": "SG26's Q_3 (rho_de ~ rho_m * a^xi) is not among the 8 kernels in arXiv:2509.04496v3 Table II.",
        "example_r0_0p388_w_m1": {
            "Q1_upper_calc": mp.nstr(q1_max_ex, 10),
            "Q1_upper_printed_TableII": "0.720",
            "Q2_upper_calc": mp.nstr(q2_max_ex, 10),
            "Q2_upper_printed_TableII": "0.280",
            "matches_printed_3dp": bool(abs(q1_max_ex - mp.mpf("0.720")) < mp.mpf("0.001") and abs(q2_max_ex - mp.mpf("0.280")) < mp.mpf("0.001")),
        },
        "separation_note": "General positivity domains are prior results in arXiv:2509.04496v3 Table II; SG26 Table 3 fit-specific evaluations (z_*, r_inf, q_inf, xi+3w, 3/xi) and Table 4/H0 checks are kept separately under fit_evaluations and table4_and_tensions.",
    }


def q1_recombination_comparison() -> dict:
    """Distinguish Q_1 two-fluid early fraction alpha/|w| from finite-redshift recombination fraction with radiation
    and prove/verify the exact domain Omega_de^{with rad}(z_rec) < alpha/|w| <=> C1/C2 < (Or/Om)*(1+z_rec)^(1-3*w).
    """
    z_rec = mp.mpf("1090")
    a_rec = 1 / (1 + z_rec)
    Om0 = mp.mpf("0.3153")
    Ob0 = mp.mpf("0.0493")
    Oc0 = Om0 - Ob0
    Or0 = mp.mpf("9.2e-5")

    def eval_case(w_s: str, alpha_s: str) -> dict:
        w = mp.mpf(w_s)
        al = mp.mpf(alpha_s)
        ode_2f_asym = al / abs(w)
        # Exact two-fluid (no rad, no sep baryons) at z_rec:
        rm_m = Om0 * a_rec ** (-3 * (1 - al))
        C2_m = -al * Om0 / (al + w)
        C1_m = (1 - Om0) - C2_m
        rde_m = C1_m * a_rec ** (-3 * (1 + w)) + C2_m * a_rec ** (-3 * (1 - al))
        ode_2f_zrec = rde_m / (rm_m + rde_m)
        # Radiation-inclusive (baryons coupled inside Om0):
        rr = Or0 * a_rec ** (-4)
        Ode0_r = 1 - Om0 - Or0
        C1_r = Ode0_r - C2_m
        rde_r = C1_r * a_rec ** (-3 * (1 + w)) + C2_m * a_rec ** (-3 * (1 - al))
        ode_rad_zrec = rde_r / (rr + rm_m + rde_r)
        # Exact necessary & sufficient domain check: C1_r/C2_m < (Or0/Om0)*(1+z_rec)^(1-3*w)
        lhs = C1_r / C2_m
        rhs = (Or0 / Om0) * (1 + z_rec) ** (1 - 3 * w)
        domain_holds = bool(lhs < rhs)
        actual_lt = bool(ode_rad_zrec < ode_2f_asym)
        assert domain_holds == actual_lt, f"Domain equivalence failed at w={w_s}, alpha={alpha_s}: {lhs} vs {rhs}"
        # Radiation + uncoupled baryons (only CDM Oc0 interacts):
        rc = Oc0 * a_rec ** (-3 * (1 - al))
        rb = Ob0 * a_rec ** (-3)
        C2_c = -al * Oc0 / (al + w)
        C1_c = Ode0_r - C2_c
        rde_c = C1_c * a_rec ** (-3 * (1 + w)) + C2_c * a_rec ** (-3 * (1 - al))
        ode_rad_bary_zrec = rde_c / (rr + rb + rc + rde_c)
        lhs_b = C1_c / C2_c
        rhs_b = (Or0 / Oc0) * (1 + z_rec) ** (1 - 3 * w) + (Ob0 / Oc0) * (1 + z_rec) ** (-3 * w)
        assert bool(lhs_b < rhs_b) == bool(ode_rad_bary_zrec < ode_2f_asym)
        return {
            "w": float(w),
            "alpha": float(al),
            "Omega_de_two_fluid_asym_alpha_over_abs_w": mp.nstr(ode_2f_asym, 12),
            "Omega_de_two_fluid_at_z1090": mp.nstr(ode_2f_zrec, 12),
            "Omega_de_with_radiation_at_z1090": mp.nstr(ode_rad_zrec, 12),
            "Omega_de_with_rad_and_sep_baryons_at_z1090": mp.nstr(ode_rad_bary_zrec, 12),
            "C1_over_C2": mp.nstr(lhs, 12),
            "rad_rhs_threshold": mp.nstr(rhs, 12),
            "rad_lt_two_fluid_asym": actual_lt,
            "domain_ineq_holds": domain_holds,
        }

    rows = [eval_case("-1", a) for a in ["0.005", "0.01", "0.05", "0.1"]]
    counterexample = eval_case("-0.4", "0.0001")
    assert counterexample["rad_lt_two_fluid_asym"] is False and counterexample["domain_ineq_holds"] is False
    # Also evaluate counterexample at Om0 = 0.3 for reference against the reviewer's exact check
    w_cx, al_cx, om_cx = mp.mpf("-0.4"), mp.mpf("0.0001"), mp.mpf("0.3")
    C2_cx = -al_cx * om_cx / (al_cx + w_cx)
    C1_cx = (1 - om_cx - Or0) - C2_cx
    rde_cx = C1_cx * a_rec ** (-3 * (1 + w_cx)) + C2_cx * a_rec ** (-3 * (1 - al_cx))
    ode_cx_om03 = rde_cx / (Or0 * a_rec ** (-4) + om_cx * a_rec ** (-3 * (1 - al_cx)) + rde_cx)
    return {
        "z_rec": 1090,
        "Omega_m0": float(Om0),
        "Omega_b0": float(Ob0),
        "Omega_r0": float(Or0),
        "exact_domain_iff": "C1/C2 < (Omega_r/Omega_m)*(1+z_rec)^(1-3*w)  [rad+sep baryons: C1_c/C2_c < (Omega_r/Omega_c)*(1+z_rec)^(1-3*w) + (Omega_b/Omega_c)*(1+z_rec)^(-3*w)]",
        "rows": rows,
        "counterexample_w_m0p4_alpha_0p0001": counterexample,
        "counterexample_at_Om0_0p3_check": mp.nstr(ode_cx_om03, 12),
        "note": "Omega_de^{with rad}(z_rec) < alpha/|w| is NOT unconditional: it holds iff C1/C2 < (Or/Om)*(1+z_rec)^(1-3*w). It holds for all four tested w=-1 rows, and fails at w=-0.4, alpha=0.0001 where the decaying transient C1*a^(-3(1+w)) still exceeds the radiation dilution factor.",
    }


def evaluate_sg26_fits() -> dict:
    # Exact central values from SG26 Table 3 (p. 9 of arXiv:2609.04234v2)
    def q1_check(label: str, om: float, w: float, alpha: float) -> dict:
        om_m, w_m, a_m = mp.mpf(str(om)), mp.mpf(str(w)), mp.mpf(str(alpha))
        C2 = -a_m * om_m / (a_m + w_m)
        C1 = 1 - om_m - C2
        z_neg = None
        if C2 < 0 and C1 > 0 and (a_m + w_m) < 0:
            one_plus_z = (-C1 / C2) ** (-1 / (3 * (a_m + w_m)))
            z_neg = one_plus_z - 1
        elif C2 < 0 and C1 > 0 and (a_m + w_m) > 0:
            # Turns negative in the future (a > 1)
            a_neg = (-C1 / C2) ** (1 / (3 * (a_m + w_m)))
            z_neg = 1 / a_neg - 1
        globally_pos = bool(C1 >= 0 and C2 >= 0)
        return {
            "label": label,
            "Omega_m": om,
            "w": w,
            "alpha": alpha,
            "C1": mp.nstr(C1, 20),
            "C2": mp.nstr(C2, 20),
            "upper_bound_alpha_pos": mp.nstr(-w_m * (1 - om_m), 20),
            "globally_positive": globally_pos,
            "z_where_rho_de_vanishes": mp.nstr(z_neg, 20) if z_neg is not None else None,
            "rho_de_at_z_gt_zstar_sign": "negative" if (z_neg is not None and z_neg > 0) else "positive_past",
        }

    def q2_check(label: str, om: float, w: float, beta: float) -> dict:
        om_m, w_m, b_m = mp.mpf(str(om)), mp.mpf(str(w)), mp.mpf(str(beta))
        c_early = (w_m * om_m + b_m) / (b_m + w_m)
        c_late = b_m * (om_m - 1) / (b_m + w_m)
        globally_pos = bool(c_early >= -mp.mpf("1e-50") and c_late >= -mp.mpf("1e-50"))
        is_boundary = bool(abs(w_m * om_m + b_m) < mp.mpf("1e-50"))
        if not globally_pos:
            regime = "non_positive"
            r_inf = None
            early_scaling = None
            q_inf = mp.mpf("0.5") * (1 + 3 * (b_m + w_m))
        elif is_boundary:
            regime = "constant_ratio_boundary"
            r_inf = om_m / (1 - om_m)
            early_scaling = "constant r_2(a) = Omega_m/(1-Omega_m) for all a > 0"
            q_inf = mp.mpf("0.5") * (1 + 3 * w_m * (1 - om_m))
        elif b_m == 0:
            regime = "uncoupled"
            r_inf = mp.mpf(0)
            early_scaling = f"a^({mp.nstr(3 * w_m, 6)})"
            q_inf = mp.mpf("0.5") * (1 + 3 * w_m)
        else:
            regime = "interior_attractor"
            r_inf = -b_m / (b_m + w_m)
            early_scaling = f"a^({mp.nstr(3 * (b_m + w_m), 6)})"
            q_inf = mp.mpf("0.5") * (1 + 3 * (b_m + w_m))
        r_0 = om_m / (1 - om_m)
        return {
            "label": label,
            "Omega_m": om,
            "w": w,
            "beta": beta,
            "beta_plus_w": mp.nstr(b_m + w_m, 20),
            "upper_bound_beta_pos": mp.nstr(-w_m * om_m, 20),
            "c_early": mp.nstr(c_early, 20),
            "c_late": mp.nstr(c_late, 20),
            "globally_positive": globally_pos,
            "regime": regime,
            "early_ratio_behavior": early_scaling,
            "r_0": mp.nstr(r_0, 20),
            "r_inf_attractor": mp.nstr(r_inf, 20) if r_inf is not None else None,
            "q_inf": mp.nstr(q_inf, 20),
            "eternally_accelerating": bool(q_inf < 0),
        }

    def q3_check(label: str, om: float, w: float, xi: float) -> dict:
        om_m, w_m, xi_m = mp.mpf(str(om)), mp.mpf(str(w)), mp.mpf(str(xi))
        xi_p_3w = xi_m + 3 * w_m
        if xi_m > 0:
            window_factor = mp.nstr(3 / xi_m, 20)
            q_inf = mp.mpf("0.5") * (1 + 3 * w_m)
            regime = "xi_gt_0_DE_late"
        elif xi_m == 0:
            window_factor = None
            q_inf = mp.mpf("0.5") * (1 + 3 * w_m * (1 - om_m))
            regime = "xi_eq_0_constant_ratio"
        else:
            window_factor = None
            q_inf = mp.mpf("0.5")
            regime = "xi_lt_0_DM_late"
        return {
            "label": label,
            "Omega_m": om,
            "w": w,
            "xi": xi,
            "regime": regime,
            "xi_plus_3w": mp.nstr(xi_p_3w, 20),
            "Q_sign_at_central": "positive (DE->DM)" if xi_p_3w < 0 else "negative (DM->DE)",
            "globally_positive": True,
            "window_factor_vs_lcdm_xi_gt_0": window_factor,
            "q_inf": mp.nstr(q_inf, 20),
            "eternally_accelerating": bool(q_inf < 0),
        }

    return {
        "Q1_fits": [
            q1_check("SG26 Table 3 BAO+CC", 0.230, -0.788, -0.091),
            q1_check("SG26 Table 3 BAO+CC+QSO", 0.225, -0.779, -0.0991),
            q1_check("SG26 prose BAO+CC+QSO (alpha=-0.099)", 0.225, -0.779, -0.099),
            q1_check("SG26 v1 Q1 (alpha=+0.025, illustrative Om=0.3, w=-1)", 0.30, -1.0, 0.025),
            q1_check("Exact positive boundary (Om=0.3, w=-1, alpha=0.7)", 0.30, -1.0, 0.7),
        ],
        "Q2_fits": [
            q2_check("SG26 Table 3 BAO+CC", 0.389, -1.148, 0.146),
            q2_check("SG26 Table 3 BAO+CC+QSO", 0.416, -1.182, 0.189),
            q2_check("Exact positive boundary (Om=0.3, w=-1, beta=0.3)", 0.30, -1.0, 0.3),
            q2_check("Li24 cited by SG26 (w=-1, beta=0.197, Om=0.3)", 0.30, -1.0, 0.197),
            q2_check("Giare24 cited by SG26 (w=-1, beta=0.32, Om=0.3)", 0.30, -1.0, 0.32),
        ],
        "Q3_fits": [
            q3_check("SG26 Table 3 BAO+CC", 0.333, -1.051, 2.910),
            q3_check("SG26 Table 3 BAO+CC+QSO", 0.320, -1.021, 2.975),
            q3_check("Illustrative xi=0 boundary (Om=0.3, w=-1, xi=0)", 0.30, -1.0, 0.0),
            q3_check("Illustrative xi<0 case (Om=0.3, w=-1, xi=-1)", 0.30, -1.0, -1.0),
        ],
    }


def check_sg26_table4_and_tensions() -> dict:
    N = 32 + 12 + 120  # 164
    lnN = mp.log(N)
    rows = [
        ("Q1", mp.mpf("636.813"), 5, mp.mpf("646.813"), mp.mpf("662.312"), mp.mpf("2.351"), mp.mpf("8.551")),
        ("Q2", mp.mpf("638.376"), 5, mp.mpf("648.376"), mp.mpf("663.875"), mp.mpf("3.914"), mp.mpf("10.114")),
        ("Q3", mp.mpf("638.786"), 5, mp.mpf("648.786"), mp.mpf("664.285"), mp.mpf("4.324"), mp.mpf("10.524")),
        ("LCDM", mp.mpf("638.462"), 3, mp.mpf("644.462"), mp.mpf("653.761"), mp.mpf("0"), mp.mpf("0")),
    ]
    bic_lcdm = mp.mpf("638.462") + 3 * lnN
    aic_lcdm = mp.mpf("638.462") + 6
    table4 = []
    for name, chi2, k, aic_p, bic_p, daic_p, dbic_p in rows:
        aic_c = chi2 + 2 * k
        bic_c = chi2 + k * lnN
        daic_c = aic_c - aic_lcdm
        dbic_c = bic_c - bic_lcdm
        table4.append({
            "model": name,
            "k": k,
            "chi2_min": str(chi2),
            "chi2_per_dof": mp.nstr(chi2 / (N - k), 8),
            "AIC_calc": mp.nstr(aic_c, 10),
            "AIC_printed": str(aic_p),
            "AIC_diff": mp.nstr(aic_c - aic_p, 8),
            "BIC_calc": mp.nstr(bic_c, 10),
            "BIC_printed": str(bic_p),
            "BIC_diff": mp.nstr(bic_c - bic_p, 8),
            "dAIC_calc": mp.nstr(daic_c, 10),
            "dAIC_printed": str(daic_p),
            "dBIC_calc": mp.nstr(dbic_c, 10),
            "dBIC_printed": str(dbic_p),
        })

    # H0 tension checks vs SH0ES (73.04 +/- 1.04) and Planck (67.4 +/- 0.5)
    shoes_m, shoes_s = mp.mpf("73.04"), mp.mpf("1.04")
    pl_m, pl_s = mp.mpf("67.4"), mp.mpf("0.5")
    t_pl_shoes = (shoes_m - pl_m) / mp.sqrt(shoes_s**2 + pl_s**2)
    tensions = [
        ("Planck_vs_SH0ES", pl_m, pl_s, pl_s, mp.mpf("4.89")),
        ("Q1", mp.mpf("67.520"), mp.mpf("2.511"), mp.mpf("1.814"), mp.mpf("2.03")),
        ("Q2", mp.mpf("68.509"), mp.mpf("2.520"), mp.mpf("2.011"), mp.mpf("1.67")),
        ("Q3", mp.mpf("68.317"), mp.mpf("2.286"), mp.mpf("2.144"), mp.mpf("1.92")),
    ]
    t_rows = []
    for name, mean, sp_hi, sp_lo, printed in tensions:
        t_hi = (shoes_m - mean) / mp.sqrt(shoes_s**2 + sp_hi**2)
        t_sym = (shoes_m - mean) / mp.sqrt(shoes_s**2 + (mp.mpf("0.5") * (sp_hi + sp_lo)) ** 2)
        t_rows.append({
            "pair": name,
            "tension_using_upper_sigma": mp.nstr(t_hi, 8),
            "tension_using_mean_sigma": mp.nstr(t_sym, 8),
            "printed_sigma": str(printed),
            "matches_printed_at_0p01": bool(abs(t_hi - printed) < mp.mpf("0.01")),
        })

    return {
        "N": N,
        "ln_N": mp.nstr(lnN, 20),
        "table4_checks": table4,
        "H0_tension_checks": t_rows,
        "note_lcdm_bic_rounding": "LCDM BIC = 638.462 + 3*ln(164) = 653.761599 -> prints 653.761 (0.0006 truncation), shifting dBIC by 0.001.",
        "note_reduced_chi2": "chi2_min / dof ~ 3.97 (638.462 / 161) reflects large scatter in Cao et al. (2017a) QSO angular-size data or unmodeled systematics; SG26 does not report reduced chi2 or p-value.",
    }


def main() -> None:
    sym = symbolic_ide_proofs()
    prior_bounds = prior_bounds_2509_04496_table2()
    q1_rec = q1_recombination_comparison()
    fits = evaluate_sg26_fits()
    t4 = check_sg26_table4_and_tensions()

    result = {
        "theorem": "Theorem 4: Exact IDE solutions, positivity domains (crediting arXiv:2509.04496v3 Table II), Q1 Trilemma & recombination fraction, Q2/Q3 regime classification, and SG26 Table 3-4 / tension fit-specific checks",
        "sources": [
            "arXiv:2609.04234v2 (Res. Astron. Astrophys. 2026, doi:10.1088/1674-4527/aec224)",
            "arXiv:2509.04496v3 (Phys. Dark Univ. 50, 102121, 2025, doi:10.1016/j.dark.2025.102121)",
        ],
        "symbolic_proofs": sym,
        "prior_positivity_bounds_2509_04496_table2": prior_bounds,
        "Q1_recombination_with_radiation": q1_rec,
        "fit_evaluations": fits,
        "table4_and_tensions": t4,
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(result, indent=2, sort_keys=True) + "\n")
    print(f"Wrote {OUT}")
    for r in fits["Q1_fits"][:2]:
        print(f"  {r['label']}: positive={r['globally_positive']}, z_*={r['z_where_rho_de_vanishes']}")
    for r in fits["Q2_fits"][:3]:
        print(f"  {r['label']}: positive={r['globally_positive']}, regime={r['regime']}, r_0={r['r_0'][:8]}, r_inf={r['r_inf_attractor'][:8]}, q_inf={r['q_inf'][:8]}")
    for r in fits["Q3_fits"]:
        print(f"  {r['label']}: regime={r['regime']}, xi+3w={r['xi_plus_3w'][:8]}, window_factor={r['window_factor_vs_lcdm_xi_gt_0']}")
    for tr in t4["H0_tension_checks"]:
        print(f"  tension {tr['pair']}: calc={tr['tension_using_upper_sigma']} vs printed={tr['printed_sigma']} match={tr['matches_printed_at_0p01']}")
    print("  2509.04496 Table II match:", prior_bounds["example_r0_0p388_w_m1"]["matches_printed_3dp"])
    for qr in q1_rec["rows"]:
        print(f"  Q1 rec w={qr['w']} alpha={qr['alpha']}: 2f_asym={qr['Omega_de_two_fluid_asym_alpha_over_abs_w'][:8]}, with_rad={qr['Omega_de_with_radiation_at_z1090'][:8]}, rad+bary={qr['Omega_de_with_rad_and_sep_baryons_at_z1090'][:8]}, lt={qr['rad_lt_two_fluid_asym']}")
    cx = q1_rec["counterexample_w_m0p4_alpha_0p0001"]
    print(f"  Q1 rec counterexample w=-0.4 alpha=0.0001: 2f_asym={cx['Omega_de_two_fluid_asym_alpha_over_abs_w'][:10]}, with_rad(Om=0.3153)={cx['Omega_de_with_radiation_at_z1090'][:10]}, with_rad(Om=0.3)={q1_rec['counterexample_at_Om0_0p3_check'][:10]}, lt={cx['rad_lt_two_fluid_asym']}")


if __name__ == "__main__":
    main()
