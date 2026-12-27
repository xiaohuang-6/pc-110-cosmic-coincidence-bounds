# Research & Verification Log — PC-110

Chronological, redacted record of discovery, source verification, failed runs, fixes, and final checks for **PC-110** (`PC-000110`). Full tool-call history is archived in [`trace/events.jsonl`](trace/events.jsonl).

## 1. Live Problem Card & Prior-Submission Check

- Verified `PC-110` live entry from the Physics Commons `problems/index.json` (`generated: 2026-12-27T04:24:48Z`, `count: 11272`):
  - Title: *"Why are matter and dark-energy densities comparable today?"*
  - Card sources: `astro-ph/9807002`, `2609.04234` (listed twice: pdf + abs), `inspirehep.net/api/literature/3133864` (`2603.23473`), `2105.05208`.
- Searched `OpenRSI-Foundation/physics-commons` issues (`"PC-110"`, `PC-110 in:title`, `coincidence in:title`): **zero** prior submissions exist on `PC-110` / `PC-000110` (`accepted_count=0`). Unrelated hits were distinct cards (e.g., `PC-377` issue `#110`, `PC-14142`, `PC-90026`, `PC-9564`).

## 2. Direct Primary-Source Download & PDF Printed Equation Audit

- Downloaded and inspected PDFs + arXiv e-print TeX sources for:
  - `astro-ph/9807002` `v1` (4 pp.) and `v2` (4 pp.), plus published *PRL* 82, 896–899 (1999) DOI HTTP 200 redirect and INSPIRE metadata. Caught `v1`→`v2` removal of `v1` Friedmann `Eq. (2)` (renumbering `v1` `Eqs. (3)–(4)` to `v2` `Eqs. (2)–(3)`), rewrite of Ferreira–Joyce comparison, and `-4/5` → `-0.8` change.
  - `arXiv:2603.23473v1` (18 pp.), plus published *PRD* 114, 063546 (2026) DOI HTTP 200 redirect and INSPIRE `3133864` JSON metadata. Verified printed `Eq. (1)–(42)`, `Eq. (A1)–(A5)`, `Eq. (B1)–(B20)` directly on rendered PDF pages; spotted `Eq. (42)` duplicating `Eq. (40)`, `Eq. (30)` extra $\nu$ factor, `Eq. (B13)` $r_s^3$ vs. $r_\chi^3$ mismatch, `Eq. (B19)` power-`2` typo, `Fig. 3` duplicate `M_Min`, `Fig. 4` `r_s = 5 kpc` vs. `4 kpc`, and `transient acceleration` claim.
  - `arXiv:2609.04234v2` (17 pp.) and `v1` TeX diff, plus *RAA* 2026 DOI HTTP 200 redirect. Verified printed `Eq. (1)–(26)` and `Tables 1–4`; caught Table 1 `0.903` vs. `0.930` and `26.7` vs. `26.07` against `arXiv:2404.03002` Table 1 (persisting from `v1`), Table 3 vs. prose typos (`-0.141126`, `-0.36`, `-0.94`, `-0.099`), `v1` overlapping BAO removal leaving `5` unused SDSS/BOSS/eBOSS refs (plus `Riess19`), `6M` vs. `18M` DESI DR1 text claim, and `Eq. (20)`/`Table 2`/unit typos.
  - `arXiv:2105.05208` `v1` and `v3` TeX coincidence/IDE/EDE sections + 106-page PDF metadata + *New Astron. Rev.* 95, 101659 (2022) DOI HTTP 200 redirect.
  - Cross-check sources: `arXiv:2404.03002` (DESI DR1 Table 1), `astro-ph/9901122` (Sheth & Tormen 1999 `Eq. giffit` defining $\nu_{\mathrm{ST}} = (\delta_c/\sigma)^2$), and INSPIRE metadata for Weinberg (1987, *PRL* 59, 2607).

## 3. Caught Bugs, Failed Attempts & Scientific Refinements

1. **`prove_theorem_2.py` pre-run review:** Caught linear growth ODE friction term `3 + dlnH` → corrected to `2 + dlnH` before execution (verified in EdS: $D = a$ satisfies $1 + (2 - 3/2) - 3/2 = 0$).
2. **`prove_theorem_1.py` run 1:** SymPy `diff(V, Q)` rejected composite expression `Q = Q0*t**s` → fixed using dummy symbol `Qs` and substituting `Q`.
3. **`prove_theorem_1.py` run 2:** Autonomous Jacobian trace check included spurious `-sqrt(3/2)*u_star` term (actually `d(dv)/dv = 0` at `v* != 0`) → fixed.
4. **`prove_theorem_1.py` run 3:** `python-flint 0.9.0` `arb` uses `abs(x)`, not `x.abs()` → fixed.
5. **`prove_theorem_1.py` run 4:** At $\alpha = 0.1, N_i = -18$, $q_0 = 1.61\times 10^{-14}$ triggered guard `q <= 1e-12` → lowered guard to `1e-150`.
6. **`prove_theorem_1.py` basin-scan discovery & fix:** First full run revealed that $\log_{10}(\rho_{Qi}/\rho_{Bi}) = -40, -60$ start at $Q_i \gg M_{\mathrm{Pl}}$ (below $\rho_{Q0}$) and stay frozen ($\Omega_{Q0} \le 5.6\times 10^{-13}$), identifying the exact lower basin floor $\log_{10}(\rho_{Q0}/\rho_{Bi}) = -27.378$ at $N_i = -18$. Added adaptive RK4 sub-stepping so stiff overshoot runs $\log_{10} = -1, 0, +1$ integrate cleanly (`-1` converges; `+1` overshoots to $\Omega_{Q0} = 0.2000$).
7. **`prove_theorem_1.py` FD sensitivity refinement:** With `eps = 1e-4`, linear interpolation on $z_{\mathrm{eq}}$ gave `1.06e-3` relative error at $\alpha = 2$; raising `eps = 1e-2` reduced error to `1.71e-6` (`alpha=2`) and `2.32e-6` (`alpha=4`).
8. **`prove_theorem_2.py` SymPy & Arb fixes:** Factored `sqrt((ODE+1)^2)` explicitly at $z=0$; changed `pchi` from `positive=True` to `real=True` so `sp.solve(q_inf == 0, pchi)` returned `-1/2`; used `str(55, radius=False)` for Arb→`mpmath` conversion; replaced singular `mp.quad` in $\nu$ with smooth substitution $t = q\nu^2/2 = v^{10}$ so `mp.quad` matched `85`-dps Arb to `< 1e-50`; increased contraction test from `25` to `400` iterations so $\epsilon = 1.0, 1.15 < \epsilon_{\max} = 1.1872$ converge and $\epsilon = 1.25$ diverges.
9. **`prove_theorem_4.py` SymPy fixes & `Q_3` tension discovery:** Added `.doit()` to ODE substitution; fixed `rde1_lim` sign and used `delta_s = alpha + w` shift to avoid `oo - oo`; differentiated `ln(rm3)` to verify `Eq. (8)` identically (`0`). Checking SG26's footnote-1 upper-$\sigma$ rule discovered `Q_3` tension is `1.881\sigma` (printed `1.92\sigma`, `0.039\sigma` mismatch) and `Q_2` is `1.662\sigma` (printed `1.67\sigma`); added catch `C10` to `audit_literature.py`.
10. **`prove_theorem_5.py` radiation-era crossing fix:** Initial run caught a spurious radiation-era crossing of $r_{\mathrm{DE}} = 0.1$ for `ZWS99 exp(M_p/Q)-1` (`dlnA = 18.619`); restricted `crossing_N` to the late-time matter→DE epoch ($N \ge -6, z \le 402$), yielding the true window `dlnA = 2.5928`. Replaced illustrative `beta = 0.32, Om = 0.30` example (which violates positivity at `Om = 0.30`) with strictly positive `beta = 0.25, Om = 0.35`, and carefully scoped the `Om = 0.30` note in `proof.md` without misattributing it to Giaré et al. (2024).
11. **`cross_check.cpp` & `check_all.py`:** Removed unused `c_out` variable failing `-Werror=unused-variable`; upgraded `simpson_st` substitution to $t = v^{12}$ (`C^1` at origin); added `arb_to_mpf` parser; calibrated honest discretization tolerances (`1e-10` for `C++17` Yukawa Simpson vs. exact closed form, `5e-5` for trapezoid vs. Simpson cosmic-time integral); verified `20/20` adversarial tamper tests caught and byte-identical `C++17` replay.

## 4. Verification Status at Commit

- All proof scripts (`prove_theorem_1.py`–`prove_theorem_5.py`, `audit_literature.py`) and independent `C++17` cross-check (`cross_check.cpp`) completed on CPU compute node, passing `check_all.py --skip-manifest` (`THEOREM_1..6=PASS`, `CPP17_REPLAY=PASS`, `TAMPER_SUITE=20/20 CAUGHT`, `PYC_COUNT=0`, `LEAK_HITS=0`).
- Double-run `verify.sh` output (with `manifest.json` check and `MD_MATH_BALANCED=3`) is committed in `check_output.txt`; `python3 -O` refusal verified.
- Post-push remote clean-clone replay, pinned URL HTTP 200 verification, and live GitHub Solution Issue read-back are recorded in the submitted Solution Issue Notes (not pre-claimed inside this committed file).
