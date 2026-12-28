#!/usr/bin/env python3
"""Master deterministic verifier and 30-case adversarial tamper suite for PC-110."""
from __future__ import annotations

if not __debug__:
    raise RuntimeError("Refusing to run under Python -O / optimized mode (asserts must stay active).")

import copy
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import flint
import mpmath as mp
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"

mp.mp.dps = 80
flint.ctx.dps = 85

LEAK_PATTERNS = [
    "/" + "pscratch",
    "/" + "global/homes",
    "/" + "global/cfs",
    "m54" + "46",
    "xhu" + "ang6",
    r"login0\d",
    r"nid\d{5,6}",
    "perl" + "mutter",
    r"slurm-\d",
    r"\.sba" + "tch",
    r"pack-\d+",
    r"\.co" + "dex",
    r"\.gem" + "ini",
    "physics-commons/" + "jobs",
    "physics-commons/" + "repairs",
    "physics-commons/" + "gradeA",
]
LEAK_RE = re.compile("|".join(LEAK_PATTERNS), re.IGNORECASE)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_bundle(root: Path) -> dict:
    return {
        "t1": json.loads((root / "data" / "theorem_1_zws99.json").read_text()),
        "t2": json.loads((root / "data" / "theorem_2_lpde_bg.json").read_text()),
        "t3": json.loads((root / "data" / "theorem_3_lpde_halo.json").read_text()),
        "t4": json.loads((root / "data" / "theorem_4_ide.json").read_text()),
        "t5": json.loads((root / "data" / "theorem_5_measures.json").read_text()),
        "t6": json.loads((root / "data" / "theorem_6_audit.json").read_text()),
        "cpp": json.loads((root / "data" / "cross_check_cpp.json").read_text()),
    }


def check_manifest_and_hygiene(root: Path, check_manifest: bool = True) -> None:
    pyc_files = [
        p for p in root.rglob("*")
        if p.is_file() and (p.suffix in {".pyc", ".pyo"} or "__pycache__" in p.parts)
    ]
    assert not pyc_files, f"Bytecode cache found: {pyc_files}"

    leak_hits = []
    for p in sorted(root.rglob("*")):
        if not p.is_file() or ".git" in p.parts or p.name == "check_output.txt":
            continue
        if p.suffix in {".png", ".pdf", ".jpg", ".gz"}:
            continue
        txt = p.read_text(encoding="utf-8", errors="replace")
        # Skip self-definition lines inside check_all.py only (patterns constructed by concat)
        hits = LEAK_RE.findall(txt)
        if hits:
            leak_hits.append((p.relative_to(root).as_posix(), hits[:5]))
    assert not leak_hits, f"Leak hits detected: {leak_hits}"

    if check_manifest:
        mf_path = root / "manifest.json"
        assert mf_path.exists(), "Missing manifest.json"
        mf = json.loads(mf_path.read_text())
        assert mf.get("problem") == "PC-000110"
        assert mf.get("claim_type") == "partial_result"
        for rel, meta in mf["files"].items():
            fp = root / rel
            assert fp.exists(), f"Missing manifest file: {rel}"
            assert fp.stat().st_size == meta["bytes"], f"Byte mismatch: {rel}"
            assert sha256_file(fp) == meta["sha256"], f"SHA256 mismatch: {rel}"


def arb_to_mpf(s: str) -> mp.mpf:
    """Parse either a decimal string or a python-flint Arb ball '[mid +/- rad]'."""
    m = re.search(r"[-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?", s)
    assert m is not None, f"Cannot parse Arb string: {s}"
    return mp.mpf(m.group(0))


def verify_bundle(b: dict) -> None:
    t1, t2, t3, t4, t5, t6, cpp = b["t1"], b["t2"], b["t3"], b["t4"], b["t5"], b["t6"], b["cpp"]

    # --- Theorem 1 checks ---
    sym1 = t1["symbolic_identities"]
    assert sym1["eq2_exact_residual"] == "0", "T1 Eq. (2) residual nonzero"
    assert sym1["eq3_exact_residual"] == "0", "T1 Eq. (3) residual nonzero"
    assert sym1["autonomous_wQ_residual"] == "0", "T1 autonomous wQ residual nonzero"
    assert sym1["jacobian_trace_minus_expected"] == "0", "T1 Jacobian trace identity mismatch"
    assert sym1["jacobian_det_minus_expected"] == "0", "T1 Jacobian det identity mismatch"
    assert sym1["dln_zeq1_dln_M_exact"] == "alpha/3 + 4/3", f"T1 sensitivity mismatch: {sym1['dln_zeq1_dln_M_exact']}"
    assert "does NOT constitute a global nonlinear bound" in sym1["local_const_wB_attractor_scope"]
    assert "dln_zeq1_dln_rhoQi_asymptotic_limit" not in sym1
    c_rad_arb = (flint.arb(3) / (4 * flint.arb.pi())).sqrt()
    assert abs(arb_to_mpf(t1["overshoot_coefficients"]["rad_coeff_Mp_arb"]) - mp.mpf(c_rad_arb.str(40, radius=False))) < mp.mpf("1e-30")
    assert t1["tested_ipl_ge_0p99_all_ge_m08"] is True
    assert t1["tested_ipl_le_0p5_all_lt_m08"] is True
    assert t1["tested_zws_exp_all_ge_m08"] is True
    assert t1["w_m08_crossover_alpha_by_Om0"]["0.2"]["alpha_c"] < 1.0
    assert t1["all_basin_in_window_converged"] is True
    assert t1["basin_below_rhoQ0_stays_frozen"] is True
    assert t1["basin_lower_floor_condition_type"] == "necessary_not_sufficient"
    assert t1["just_above_floor_has_unconverged_states"] is True
    # Recompute w_Q0 < -0.8 check strictly over the tested grid
    for row in t1["w_bound_ipl_scan"]:
        if row["alpha"] >= 0.99 and row["Omega_m0"] >= 0.2:
            assert row["w_Q0"] >= -0.8, f"T1 tested alpha>=0.99 violated -0.8: {row}"
        if row["alpha"] <= 0.5 and row["Omega_m0"] >= 0.2:
            assert row["w_Q0"] < -0.8, f"T1 tested alpha<=0.5 expected < -0.8: {row}"
    ft1 = t1["basin_and_sensitivity"]["finite_time_basin_sensitivity"]
    assert ft1["edge_lower_1pct_OmegaQ0"]["z_eq"] is not None and ft1["edge_upper_1pct_OmegaQ0"]["z_eq"] is not None
    assert ft1["max_abs_dln1pzeq_among_1pct_frozen_starts"] > 0.0
    for sc in t1["basin_and_sensitivity"]["parameter_sensitivity_checks"]:
        assert sc["rel_err"] < 1e-3, f"T1 FD sensitivity error too large: {sc}"
    for oc in t1["basin_and_sensitivity"]["overshoot_rk4_checks"]:
        assert oc["rk4_vs_exact_rel_err"] < 1e-6, f"T1 overshoot RK4 error: {oc}"

    # --- Theorem 2 checks ---
    sym2 = t2["symbolic_proofs"]
    assert sym2["p_chi_eternal_accel_threshold"] == "-1/2"
    assert sym2["p_chi_phantom_asymptote_threshold"] == "3/2"
    assert sym2["big_rip_finite_proper_time_threshold"] == "3/2"
    assert sym2["phantom_crossing_condition_with_radiation"] == "gamma_coll = 3*Omega_DE - 2*p_chi - Omega_r"
    assert "Om_r" in sym2["q_exact_with_radiation"] and "Om_r" in sym2["w_eff_exact_with_radiation"]
    assert len(sym2["asymptotic_assumptions"]) == 3
    st = t2["sheth_tormen_eq30_audit"]
    assert abs(mp.mpf(st["int_f_eq30_dnu_mpmath"]) - mp.mpf("0.62771189297089485")) < mp.mpf("1e-15")
    assert abs(mp.mpf(st["int_f_st_true_dnu_mpmath"]) - mp.mpf("0.99943003014553348")) < mp.mpf("1e-15")
    assert st["eq30_has_spurious_nu_factor"] is True
    for r in t2["p_chi_scan"]:
        assert r["quad_identity_max_rel_err"] < 1e-9, f"T2 quadratic err: {r}"
        assert r["f_coll_inf_positive"] is True
        assert abs(r["w_eff_asym_exact"] - (-0.5 - r["p_chi"] / 3.0)) < 1e-12
        assert abs(r["q_asym_exact"] - (-0.25 - r["p_chi"] / 2.0)) < 1e-12
        tol_asym = 0.05 if r["p_chi"] < 0.0 else 0.01
        assert abs(r["w_eff_at_a1000"] - r["w_eff_asym_exact"]) < tol_asym, f"T2 asym mismatch: {r}"
        if r["p_chi"] > -0.5:
            assert r["eternally_accelerating"] is True
        if r["p_chi"] > 1.5:
            assert r["big_rip_finite_proper_time"] is True and r["t_rip_from_a1_H0"] is not None and r["t_rip_from_a1_H0"] > 0
            assert r["t_num_from_exact_a1_to_amax_H0"] is not None and r["t_tail_asymptotic_from_amax_H0"] is not None
        if r["crossing_condition_residual_at_zstar"] is not None:
            assert r["crossing_condition_residual_at_zstar"] < 1e-4, f"T2 crossing resid: {r}"
        assert r["q_formula_vs_fd_max_diff_z0_6"] < 1e-3, f"T2 q formula diff: {r}"
    br_ref = t2["big_rip_p2_refinement"]
    assert br_ref["grid_refinement_abs_diff"] < 1e-4 and br_ref["amax_1000_to_10000_abs_diff"] < 1e-2
    assert t2["cp26_range_all_eternally_accelerating"] is True
    p05 = next(r for r in t2["p_chi_scan"] if abs(r["p_chi"] - 0.5) < 1e-12)
    assert p05["q_asym_exact"] == -0.5
    assert p05["z_phantom_crossing"] is not None and 0.0 < p05["z_phantom_crossing"] < 2.0
    eps_runs = t2["contraction_checks_z0"]["runs"]
    assert all(r["converged"] for r in eps_runs if r["theoretical_factor"] < 1.0)
    assert all(not r["converged"] for r in eps_runs if r["theoretical_factor"] > 1.0)

    # --- Theorem 3 checks ---
    y = t3["yukawa_exact"]
    assert y["pde_in_residual"] == "0" and y["pde_out_residual"] == "0"
    assert y["boundary_val_residual"] == "0" and y["boundary_der_residual"] == "0"
    assert y["E_grad_asym_coeff"] == "3/4" and y["E_tot_asym_coeff"] == "3/2"
    for row in y["table_by_X"]:
        assert abs(mp.mpf(row["E_grad_over_E_ref"]) + mp.mpf(row["E_pot_over_E_ref"]) - mp.mpf(row["E_tot_over_E_ref"])) < mp.mpf("1e-20")
    eg = t3["einasto_gauss_percolation"]
    assert eg["eq_B20_integrability_critical_alpha"] == "1/4"
    assert eg["eq_B20_alpha_0p15_diverges_at_origin"] is True
    assert "Conditional on matched R_200" in eg["G_R200_2eta_condition"]
    assert "NOT a proved continuum percolation threshold" in eg["unit_summed_volume_note"]
    assert float(eg["R_unit_summed_volume_over_R200"]) > 10.0
    for c in eg["gauss_law_cases"]:
        assert abs(float(c["G_R200_consistent_R200_norm"]) - 10.0) < 1e-12
        assert float(c["G_R200_extended_rchi_fixed_eta"]) >= 10.0 - 1e-12
        assert float(c["G_R200_extended_uniform_20R200"]) < 0.01
    last_ov = eg["overlap_table"][-1]
    assert last_ov["R_chi_over_R200"] == 20 and float(last_ov["f_V_chi_unclipped"]) > 1.0 and not last_ov["summed_volume_le_unity"]

    # --- Theorem 4 checks ---
    s4 = t4["symbolic_proofs"]
    assert s4["Q1_eq9_residual"] == "0" and s4["Q2_eq10_residual"] == "0" and s4["Q3_eq8_eq11_residual"] == "0"
    assert s4["Q1_two_fluid_early_Omega_de"] == "alpha/|w|"
    assert "|w|*eps/(1-eps)" not in s4["Q1_trilemma"] and "|w|*eps" in s4["Q1_trilemma"]
    assert "constant r_2(a)" in s4["Q2_constant_ratio_boundary"]
    assert "xi > 0" in s4["Q3_window_factor_vs_lcdm"] and "xi > 0" in s4["Q3_eternal_accel_iff"]
    assert t4["prior_positivity_bounds_2509_04496_table2"]["example_r0_0p388_w_m1"]["matches_printed_3dp"] is True
    for qr in t4["Q1_recombination_with_radiation"]["rows"]:
        assert qr["domain_ineq_holds"] == qr["rad_lt_two_fluid_asym"]
        assert qr["rad_lt_two_fluid_asym"] is True
        assert float(qr["Omega_de_with_radiation_at_z1090"]) < float(qr["Omega_de_two_fluid_asym_alpha_over_abs_w"])
    q1_cx = t4["Q1_recombination_with_radiation"]["counterexample_w_m0p4_alpha_0p0001"]
    assert q1_cx["domain_ineq_holds"] is False and q1_cx["rad_lt_two_fluid_asym"] is False
    assert float(q1_cx["Omega_de_with_radiation_at_z1090"]) > float(q1_cx["Omega_de_two_fluid_asym_alpha_over_abs_w"])
    q1_bf = next(r for r in t4["fit_evaluations"]["Q1_fits"] if r["label"] == "SG26 Table 3 BAO+CC+QSO")
    assert q1_bf["globally_positive"] is False
    z_q1 = float(q1_bf["z_where_rho_de_vanishes"])
    # Independently check rho_de(z_q1) == 0
    C2 = -(-0.0991) * 0.225 / (-0.0991 - 0.779)
    C1 = 1.0 - 0.225 - C2
    rde_at_z = C1 * (1.0 + z_q1) ** (3.0 * (1.0 - 0.779)) + C2 * (1.0 + z_q1) ** (3.0 * (1.0 + 0.0991))
    assert abs(rde_at_z) < 1e-10, f"T4 Q1 zero check failed: {rde_at_z}"
    q2_bf = next(r for r in t4["fit_evaluations"]["Q2_fits"] if r["label"] == "SG26 Table 3 BAO+CC+QSO")
    assert q2_bf["globally_positive"] is True and q2_bf["eternally_accelerating"] is True and q2_bf["regime"] == "interior_attractor"
    assert abs(float(q2_bf["r_inf_attractor"]) - (0.189 / (1.182 - 0.189))) < 1e-12
    q2_bnd = next(r for r in t4["fit_evaluations"]["Q2_fits"] if r["regime"] == "constant_ratio_boundary")
    assert q2_bnd["globally_positive"] is True and abs(float(q2_bnd["r_inf_attractor"]) - float(q2_bnd["r_0"])) < 1e-15
    q3_neg = next(r for r in t4["fit_evaluations"]["Q3_fits"] if r["xi"] < 0)
    assert q3_neg["window_factor_vs_lcdm_xi_gt_0"] is None and q3_neg["eternally_accelerating"] is False
    q3_zero = next(r for r in t4["fit_evaluations"]["Q3_fits"] if r["xi"] == 0.0)
    assert q3_zero["window_factor_vs_lcdm_xi_gt_0"] is None and q3_zero["eternally_accelerating"] is True
    for tr in t4["table4_and_tensions"]["H0_tension_checks"]:
        if tr["pair"] in ("Planck_vs_SH0ES", "Q1", "Q2"):
            assert tr["matches_printed_at_0p01"] is True, f"T4 H0 tension mismatch: {tr}"
        elif tr["pair"] == "Q3":
            assert tr["matches_printed_at_0p01"] is False and abs(float(tr["tension_using_upper_sigma"]) - 1.8805847) < 1e-4

    # --- Theorem 5 checks ---
    wb = t5["weinberg_1987"]
    assert wb["exact_ratio_sympy"] == "500/729"
    assert abs(arb_to_mpf(wb["exact_ratio_arb"]) - mp.mpf(500) / 729) < mp.mpf("1e-30")
    assert abs(mp.mpf(wb["nonlinear_ode_convergence"][-1]["diff_from_500_729"])) < mp.mpf("1e-5")
    assert abs(arb_to_mpf(wb["rho_L_max_over_rho_m0_at_zc0_arb"]) - mp.pi**2 / 3) < mp.mpf("1e-30")
    lcdm_dN_exact = mp.mpf(2) / 3 * mp.log(10)
    assert abs(arb_to_mpf(t5["lcdm_exact_80dps"]["delta_ln_a_0p1_10_arb"]) - lcdm_dN_exact) < mp.mpf("1e-30")
    assert t5["lcdm_dN_num_vs_exact_err"] < 1e-5
    assert t5["lcdm_dt_rad_num_vs_mpmath_err"] < 1e-5
    assert t5["lcdm_psfr_rad_num_vs_mpmath_err"] < 1e-5
    assert t5["refinement_check"]["max_d_P_SFR_z0_10"] < 1e-3
    assert t5["refinement_check"]["max_d_delta_t_over_t0"] < 1e-3
    q3_sc = next(m for m in t5["model_windows"] if "xi=1.5" in m["model"])
    assert abs(q3_sc["wide_0p1_10"]["delta_ln_a"] / float(lcdm_dN_exact) - 2.0) < 1e-3

    # --- Theorem 6 audit checks ---
    assert t6["all_calculated_checks_passed"] is True
    assert t6["counts"]["sources_audited"] == 8
    assert t6["counts"]["checked_by_calculation"] == 10
    assert t6["counts"]["checked_by_calculation_passed"] == 10
    assert t6["counts"]["manual_reading_only"] == 8
    assert t6["counts"]["desi_table1_field_diffs"] == 3
    for item in t6["checked_by_calculation"]:
        assert item["check_passed"] is True, f"T6 audit item failed: {item['id']}"

    # --- Independent C++17 cross-checks ---
    def rel(a: float, b: float) -> float:
        return abs(a - b) / max(abs(b), 1e-30)

    assert rel(cpp["t1_overshoot_f0p01_rk4_Mpl"], cpp["t1_overshoot_f0p01_exact_Mpl"]) < 1e-10
    assert rel(cpp["t1_rad_coeff_Mp"], float(arb_to_mpf(t1["overshoot_coefficients"]["rad_coeff_Mp_arb"]))) < 1e-14
    t1_a2 = next(r for r in t1["w_bound_ipl_scan"] if r["alpha"] == 2.0 and r["Omega_m0"] == 0.3)
    t1_a4 = next(r for r in t1["w_bound_ipl_scan"] if r["alpha"] == 4.0 and r["Omega_m0"] == 0.3)
    t1_a05 = next(r for r in t1["w_bound_ipl_scan"] if r["alpha"] == 0.5 and r["Omega_m0"] == 0.2)
    t1_a099 = next(r for r in t1["w_bound_ipl_scan"] if abs(r["alpha"] - 0.99) < 1e-12 and r["Omega_m0"] == 0.2)
    assert rel(cpp["t1_ipl_a2_om03_wQ0"], t1_a2["w_Q0"]) < 1e-6
    assert rel(cpp["t1_ipl_a4_om03_wQ0"], t1_a4["w_Q0"]) < 1e-6
    assert rel(cpp["t1_ipl_a05_om02_wQ0"], t1_a05["w_Q0"]) < 1e-6
    assert rel(cpp["t1_ipl_a099_om02_wQ0"], t1_a099["w_Q0"]) < 1e-6
    assert rel(cpp["t2_st_eq30_integral"], float(mp.mpf(st["int_f_eq30_dnu_mpmath"]))) < 1e-8
    assert rel(cpp["t2_st_true_integral"], float(mp.mpf(st["int_f_st_true_dnu_mpmath"]))) < 1e-8
    y10 = next(r for r in y["table_by_X"] if r["X_mR"] == 10.0)
    y40 = next(r for r in y["table_by_X"] if r["X_mR"] == 40.0)
    assert rel(cpp["t3_yukawa_Egrad_ratio_X10"], float(mp.mpf(y10["E_grad_over_E_ref"]))) < 1e-10
    assert rel(cpp["t3_yukawa_Egrad_ratio_X40"], float(mp.mpf(y40["E_grad_over_E_ref"]))) < 1e-10
    assert rel(cpp["t4_q1_bf_z_zero"], float(q1_bf["z_where_rho_de_vanishes"])) < 1e-14
    assert rel(cpp["t4_q2_bf_r_inf"], float(q2_bf["r_inf_attractor"])) < 1e-14
    assert cpp["t4_q2_boundary_max_ratio_diff"] < 1e-10  # 80-bit long double cancellation at a=1e-4 gives 3.37e-12
    q1_rec_005 = next(r for r in t4["Q1_recombination_with_radiation"]["rows"] if abs(r["alpha"] - 0.05) < 1e-12)
    assert rel(cpp["t4_q1_rec_rad_frac_a005"], float(q1_rec_005["Omega_de_with_radiation_at_z1090"])) < 1e-10
    assert rel(cpp["t4_q1_rec_rad_cx_wm04_a0001"], float(q1_cx["Omega_de_with_radiation_at_z1090"])) < 1e-10
    lcdm_w = t5["model_windows"][0]
    assert rel(cpp["t5_lcdm_H0_t0"], lcdm_w["H0_t0"]) < 5e-5
    assert rel(cpp["t5_lcdm_dt_over_t0_0p1_10"], lcdm_w["wide_0p1_10"]["delta_t_over_t0"]) < 5e-5
    assert cpp["t5_weinberg_nl_rel_err"] < 1e-3


def verify_cpp_replay(b: dict) -> str:
    gpp = shutil.which("g++")
    if not gpp:
        return "SKIPPED (no g++ in PATH)"
    with tempfile.TemporaryDirectory() as td:
        bin_path = Path(td) / "cross_check"
        (Path(td) / "data").mkdir()
        subprocess.run(
            [gpp, "-O2", "-std=c++17", "-Wall", "-Wextra", "-Werror", str(ROOT / "scripts" / "cross_check.cpp"), "-o", str(bin_path)],
            check=True,
        )
        subprocess.run([str(bin_path)], cwd=td, check=True, stdout=subprocess.DEVNULL)
        fresh = (Path(td) / "data" / "cross_check_cpp.json").read_text()
        stored = (DATA / "cross_check_cpp.json").read_text()
        assert fresh == stored, "C++17 live replay differs from stored data/cross_check_cpp.json!"
    return "PASS (byte-identical C++17 replay)"


def run_tamper_suite(base: dict) -> int:
    def must_fail(name: str, mutator) -> None:
        cand = copy.deepcopy(base)
        mutator(cand)
        try:
            verify_bundle(cand)
        except AssertionError:
            return
        raise RuntimeError(f"TAMPER TEST FAILED (not caught): {name}")

    tests = [
        ("01_t1_eq2_residual", lambda d: d["t1"]["symbolic_identities"].__setitem__("eq2_exact_residual", "1")),
        ("02_t1_eq3_residual", lambda d: d["t1"]["symbolic_identities"].__setitem__("eq3_exact_residual", "alpha")),
        ("03_t1_sensitivity_exp", lambda d: d["t1"]["symbolic_identities"].__setitem__("dln_zeq1_dln_M_exact", "alpha/2 + 4/3")),
        ("04_t1_rad_coeff_perturb", lambda d: d["t1"]["overshoot_coefficients"].__setitem__("rad_coeff_Mp_arb", "0.5")),
        ("05_t1_flip_lt1_violation", lambda d: d["t1"].__setitem__("tested_ipl_le_0p5_all_lt_m08", False)),
        ("06_t2_eternal_threshold", lambda d: d["t2"]["symbolic_proofs"].__setitem__("p_chi_eternal_accel_threshold", "0")),
        ("07_t2_st_eq30_integral", lambda d: d["t2"]["sheth_tormen_eq30_audit"].__setitem__("int_f_eq30_dnu_mpmath", "1.0")),
        ("08_t2_p05_q_asym", lambda d: next(r for r in d["t2"]["p_chi_scan"] if abs(r["p_chi"] - 0.5) < 1e-12).__setitem__("q_asym_exact", 0.5)),
        ("09_t2_contraction_flip", lambda d: d["t2"]["contraction_checks_z0"]["runs"][0].__setitem__("converged", False)),
        ("10_t3_yukawa_coeff", lambda d: d["t3"]["yukawa_exact"].__setitem__("E_grad_asym_coeff", "1")),
        ("11_t3_b20_crit_alpha", lambda d: d["t3"]["einasto_gauss_percolation"].__setitem__("eq_B20_integrability_critical_alpha", "0")),
        ("12_t3_gauss_G_R200", lambda d: d["t3"]["einasto_gauss_percolation"]["gauss_law_cases"][0].__setitem__("G_R200_consistent_R200_norm", "0.00125")),
        ("13_t4_q1_positive_lie", lambda d: next(r for r in d["t4"]["fit_evaluations"]["Q1_fits"] if r["label"] == "SG26 Table 3 BAO+CC+QSO").__setitem__("globally_positive", True)),
        ("14_t4_q1_zstar_perturb", lambda d: next(r for r in d["t4"]["fit_evaluations"]["Q1_fits"] if r["label"] == "SG26 Table 3 BAO+CC+QSO").__setitem__("z_where_rho_de_vanishes", "9.9")),
        ("15_t4_q2_rinf_perturb", lambda d: next(r for r in d["t4"]["fit_evaluations"]["Q2_fits"] if r["label"] == "SG26 Table 3 BAO+CC+QSO").__setitem__("r_inf_attractor", "0.5")),
        ("16_t5_weinberg_ratio", lambda d: d["t5"]["weinberg_1987"].__setitem__("exact_ratio_sympy", "400/729")),
        ("17_t5_lcdm_dN_perturb", lambda d: d["t5"]["lcdm_exact_80dps"].__setitem__("delta_ln_a_0p1_10_arb", "2.0")),
        ("18_t6_audit_count_drop", lambda d: d["t6"]["counts"].__setitem__("desi_table1_field_diffs", 0)),
        ("19_cpp_yukawa_perturb", lambda d: d["cpp"].__setitem__("t3_yukawa_Egrad_ratio_X10", 0.123)),
        ("20_cpp_q1_zero_perturb", lambda d: d["cpp"].__setitem__("t4_q1_bf_z_zero", 5.0)),
        ("21_t1_floor_type_lie", lambda d: d["t1"].__setitem__("basin_lower_floor_condition_type", "necessary_and_sufficient")),
        ("22_t2_crossing_drop_rad", lambda d: d["t2"]["symbolic_proofs"].__setitem__("phantom_crossing_condition_with_radiation", "gamma_coll = 3*Omega_DE - 2*p_chi")),
        ("23_t4_q1_2f_frac_typo", lambda d: d["t4"]["symbolic_proofs"].__setitem__("Q1_trilemma", "alpha <= |w|*eps/(1-eps)")),
        ("24_t4_q3_unrestricted_xi", lambda d: d["t4"]["symbolic_proofs"].__setitem__("Q3_window_factor_vs_lcdm", "3 / xi")),
        ("25_t4_q2_boundary_regime", lambda d: next(r for r in d["t4"]["fit_evaluations"]["Q2_fits"] if r["regime"] == "constant_ratio_boundary").__setitem__("r_inf_attractor", "0.9")),
        ("26_cpp_t1_a099_perturb", lambda d: d["cpp"].__setitem__("t1_ipl_a099_om02_wQ0", -0.85)),
        ("27_t1_reinsert_unqual_lim", lambda d: d["t1"]["symbolic_identities"].__setitem__("dln_zeq1_dln_rhoQi_asymptotic_limit", "0")),
        ("28_t3_ext_rchi_drop", lambda d: d["t3"]["einasto_gauss_percolation"]["gauss_law_cases"][0].__setitem__("G_R200_extended_rchi_fixed_eta", "0.001")),
        ("29_t4_cx_flip", lambda d: d["t4"]["Q1_recombination_with_radiation"]["counterexample_w_m0p4_alpha_0p0001"].__setitem__("rad_lt_two_fluid_asym", True)),
        ("30_t5_psfr_rad_err_spike", lambda d: d["t5"].__setitem__("lcdm_psfr_rad_num_vs_mpmath_err", 0.01)),
    ]
    for name, fn in tests:
        must_fail(name, fn)
    return len(tests)


def main() -> None:
    check_manifest = "--skip-manifest" not in sys.argv
    check_manifest_and_hygiene(ROOT, check_manifest=check_manifest)
    bundle = load_bundle(ROOT)
    verify_bundle(bundle)
    cpp_status = verify_cpp_replay(bundle)
    n_tamper = run_tamper_suite(bundle)

    # Check Markdown math delimiter balance across README.md, proof.md, log.md if present
    md_checked = 0
    for md_name in ["README.md", "proof.md", "log.md"]:
        mp_file = ROOT / md_name
        if not mp_file.exists():
            continue
        txt = mp_file.read_text(encoding="utf-8")
        stripped = re.sub(r"```.*?```", "", txt, flags=re.S)
        stripped = re.sub(r"`[^`]*`", "", stripped)
        assert len(re.findall(r"\$\$", stripped)) % 2 == 0, f"Unbalanced $$ in {md_name}"
        assert len(re.findall(r"(?<!\\)\$", stripped.replace("$$", ""))) % 2 == 0, f"Unbalanced $ in {md_name}"
        md_checked += 1

    print("PC-110 VERIFICATION OK")
    print(f"MANIFEST_CHECK={'PASS' if check_manifest else 'SKIPPED'}")
    print("PYC_COUNT=0")
    print("LEAK_HITS=0")
    print("THEOREM_1_ZWS99=PASS")
    print("THEOREM_2_LPDE_BG=PASS")
    print("THEOREM_3_LPDE_HALO=PASS")
    print("THEOREM_4_IDE=PASS")
    print("THEOREM_5_MEASURES_WEINBERG=PASS")
    print("THEOREM_6_AUDIT=PASS (sources=8, calc=10/10, manual=8, desi_diffs=3)")
    print(f"CPP17_REPLAY={cpp_status}")
    print(f"TAMPER_SUITE={n_tamper}/{n_tamper} CAUGHT")
    print(f"MD_MATH_BALANCED={md_checked}")


if __name__ == "__main__":
    main()
