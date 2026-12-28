# PC-110: Quantitative Coincidence-Problem Bounds Across Tracker Quintessence, Locally Pumped Dark Energy, Interacting Dark Energy, and Observer Selection

**Problem:** [PC-110 · Why are matter and dark-energy densities comparable today?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-000110) (`PC-000110`, Cosmology / Dark energy & expansion)
**Claim type:** Partial result (rigorous analytical theorems, high-precision `SymPy 1.14.0` + `python-flint 0.9.0` Arb (`85` dps) + `mpmath 1.4.1` (`80` dps) certificates, independent `C++17` (`long double`) cross-check, and direct primary-source audit of all four PC-110 card references plus supporting sources).
**Author:** Xiao Huang (Duke University, ORCID `0000-0002-8680-7029`, `xiaohuang-6`)
**License:** Text, proofs, and JSON certificates under CC BY 4.0; code and verification scripts under Apache-2.0.

---

## Executive Summary & Scope

The cosmic coincidence problem asks why $\rho_m(z_0)$ and $\rho_{\mathrm{DE}}(z_0)$ are of the same order today ($\Omega_{m0} \approx 0.315$, $\Omega_{\mathrm{DE},0} \approx 0.685$) despite scaling differently with expansion. This work **does not** claim a final physical resolution of PC-110 (which awaits both a UV-complete mechanism for the observed energy scale and decisive observational discrimination among $\Lambda$CDM, dynamical dark energy, dark-sector interactions, and selection effects). Instead, it establishes **six certified, reproducible results** directly analyzing every paradigm listed on the PC-110 card:

1. **Theorem 1 (`scripts/prove_theorem_1.py`, `data/theorem_1_zws99.json`)**: Exact dynamical-systems, overshoot, finite-time vs. asymptotic sensitivity, necessary density floor, and tested $w_Q$ lower-bound analysis of Zlatev, Wang, and Steinhardt (1999, `astro-ph/9807002v2`, *Phys. Rev. Lett.* 82, 896–899).
2. **Theorem 2 (`scripts/prove_theorem_2.py`, `data/theorem_2_lpde_bg.json`)**: Exact closed-form quadratic reduction, radiation-inclusive $w_{\mathrm{eff}}$/crossing/$q$, conditional eventual-acceleration (distinct from temporary phantom behavior) & exact-$a=1$ Big-Rip classification, fixed-point contraction domain, and Sheth–Tormen normalization audit for Locally Pumped Dark Energy (Contaldi & Pieroni 2026, `arXiv:2603.23473v1`, *Phys. Rev. D* 114, 063546).
3. **Theorem 3 (`scripts/prove_theorem_3.py`, `data/theorem_3_lpde_halo.json`)**: Exact Yukawa step-halo solution, gradient-to-vacuum energy scaling, conditional Gauss-law / extended-average analysis, unit summed-volume radius, and `Eqs. (B19)–(B20)` integrability audit for `arXiv:2603.23473v1` Appendices A and B.
4. **Theorem 4 (`scripts/prove_theorem_4.py`, `data/theorem_4_ide.json`)**: Exact ODE verification, global positivity domains (crediting `arXiv:2509.04496v3` Table II), $Q_1$ Trilemma and recombination-fraction comparison, $Q_2$/$Q_3$ regime classification, and Table 3–4 / $H_0$-tension fit-specific audit for Singh & Gahlaut (2026, `arXiv:2609.04234v2`, *Res. Astron. Astrophys.* 2026).
5. **Theorem 5 (`scripts/prove_theorem_5.py`, `data/theorem_5_measures.json`)**: First-principles derivation of the Weinberg (1987) spherical-collapse ceiling ($\frac{500}{729}$) and unified coincidence-window comparison across all four paradigms under $\Delta \ln a$, $\Delta t / t_0$, and an empirical Madau–Dickinson (2014) SFR proxy.
6. **Theorem 6 (`scripts/audit_literature.py`, `data/theorem_6_audit.json`)**: Complete primary-source audit of `8` references (`astro-ph/9807002` v1/v2, `arXiv:2603.23473v1`, `arXiv:2609.04234` v1/v2, `arXiv:2105.05208` v1/v3, `arXiv:2404.03002`, `astro-ph/9901122`, INSPIRE metadata for *Phys. Rev. Lett.* 59, 2607, and `arXiv:2509.04496v3` / *Phys. Dark Univ.* 50, 102121 (2025)), with all equation and table numbers verified against **actual printed PDF pages** and errata strictly split into `10` `checked_by_calculation` items and `8` `manual_reading_only` items.

Independent `C++17` (`g++ -O2 -std=c++17 -Wall -Wextra -Werror`, 80-bit `long double`) replay matches Python `80`-dps / `85`-dps certificates across all five numerical theorems (`data/cross_check_cpp.json`).

---

## Theorem 1 — ZWS99 Tracker Quintessence (`astro-ph/9807002v2`)

**Source verified:** Rendered PDF of `astro-ph/9807002v2` (4 pages; published *Phys. Rev. Lett.* 82, 896–899 (1999), `doi:10.1103/PhysRevLett.82.896`), plus `v1` PDF comparison (note: `v1` included a Friedmann `Eq. (2)`, removed in `v2`, so `v1` `Eqs. (3)–(4)` correspond to `v2` `Eqs. (2)–(3)`).

### 1.1 Exact Algebraic Identities and Linearized Stability

For $V(Q) = M^{4+\alpha} Q^{-\alpha}$ ($\alpha > 0$) in a spatially flat background with constant equation of state $w_B \in (-1, 1)$ ($a \propto t^p$, $p = \frac{2}{3(1+w_B)}$), the scaling ansatz $Q(t) = Q_0 t^{2/(\alpha+2)}$ solves `Eq. (1)` ($\ddot{Q} + 3H\dot{Q} + V'(Q) = 0$, p. 2) identically and satisfies both printed equations with exact SymPy residual `0`:

- Printed `Eq. (3)` (p. 3): $w_Q = \frac{\frac{\alpha}{2} w_B - 1}{1 + \frac{\alpha}{2}}$ (radiation: $w_Q = \frac{\alpha - 6}{3(\alpha+2)}$; matter: $w_Q = -\frac{2}{\alpha+2}$).
- Printed `Eq. (2)` (p. 2): $V'' = \frac{9}{2}(1 - w_Q^2)\frac{\alpha+1}{\alpha} H^2$.

In closed autonomous tracker variables $u = \lambda x$, $v = \lambda y$ (with $x = \dot{Q}/(\sqrt{6} M_{\mathrm{Pl}} H)$, $y = \sqrt{V}/(\sqrt{3} M_{\mathrm{Pl}} H)$, $\lambda = -M_{\mathrm{Pl}} V'/V = \alpha M_{\mathrm{Pl}}/Q$, and $\Gamma = VV''/(V')^2 = (\alpha+1)/\alpha$), the fixed point $(u_*, v_*)$ reproduces $w_Q$ identically (`residual = 0`) and has Jacobian trace and determinant:

$$\mathrm{tr}\,J = \frac{3\bigl(\alpha w_B - \alpha - 2w_B - 6\bigr)}{2(\alpha + 2)} < 0, \qquad \det J = -\frac{9(w_B + 1)\bigl(\alpha w_B - \alpha - 4\bigr)}{2(\alpha + 2)} > 0$$

for all $\alpha > 0$ and $w_B \in (-1, 1)$ (since $\alpha(w_B - 1) < 0$ makes both $\mathrm{tr}\,J < 0$ and $\det J > 0$), proving asymptotic stability of the tracker solution.

### 1.2 Exact Kinetic-Overshoot Displacement and Basin Floor

For a kinetically dominated scalar ($\dot{Q} \propto a^{-3}$) in a background with $w_B < 1$, integrating $\Delta Q = \int_{a_i}^\infty \dot{Q}/(aH)\,da$ gives:

$$\Delta Q_{\mathrm{test}} = \frac{2}{3(1 - w_B)}\sqrt{6}\left(\frac{\rho_Q(z_i)}{\rho_B(z_i)}\right)^{1/2} M_{\mathrm{Pl}} = \begin{cases} \sqrt{\dfrac{3}{4\pi}}\left(\dfrac{\rho_Q(z_i)}{\rho_B(z_i)}\right)^{1/2} M_p, & w_B = \tfrac{1}{3}, \\[10pt] \sqrt{\dfrac{1}{3\pi}}\left(\dfrac{\rho_Q(z_i)}{\rho_B(z_i)}\right)^{1/2} M_p, & w_B = 0, \end{cases}$$

where $M_p = G^{-1/2} = \sqrt{8\pi} M_{\mathrm{Pl}}$. To 85-dps Arb precision, $\sqrt{3/(4\pi)} = 0.4886025119029199\ldots$ (`2.28%` below ZWS99 p. 2's rounded `0.5` coefficient, which assumes unreduced $M_p$), and $\sqrt{1/(3\pi)} = 0.3257350079352799\ldots$. Including full kinetic backreaction in radiation domination yields the exact closed form $\Delta Q_{\mathrm{exact}} = \sqrt{6}\,\operatorname{arsinh}\!\bigl(\sqrt{\rho_{k,i}/\rho_{r,i}}\bigr)\,M_{\mathrm{Pl}}$, verified by adaptive RK4 at $\rho_{k,i}/\rho_{r,i} = 0.01$ to relative error `2.06e-9` (Python) and `3.78e-11` (`C++17`).

**Qualified tracker-basin lower bound (necessary, not sufficient):** For $\alpha = 4$, $\Omega_{m0} = 0.3$, $\Omega_{r0} = 9\times 10^{-5}$ integrated from $N_i = -18$ ($z_i = e^{18} - 1$) at fixed potential scale $\log c = 4.623917$, frozen initial states stay within `1%` of the tracker $\Omega_{Q0} = 0.69991$ ($w_{Q0} = -0.4870$, $z_{\mathrm{eq}} = 0.86141$) across the bisected window $-25.859 \le \log_{10}(\rho_{Qi}/\rho_{Bi}) \le -0.665$, while $\log_{10}(\rho_{Qi}/\rho_{Bi}) = +1$ overshoots ($\Omega_{Q0} = 0.2000$). Crucially, ZWS99 p. 2's phrasing that *"any initial $\rho_Q$ less than the initial background radiation density"* joins the tracker requires the **lower floor** $\rho_Q(z_i) \ge \rho_{Q0}$ ($\log_{10}(\rho_{Q0}/\rho_{Bi}) = -27.378$ at $N_i = -18$, matching the `~100` orders of magnitude quoted on p. 1 for GUT/reheating $z_i$). This floor is strictly a **necessary, not sufficient** condition: for any canonical scalar field, $w_Q \ge -1$ implies $\dot{\rho}_Q = -3H(1+w_Q)\rho_Q \le 0$ and thus $\rho_Q(z_0) \le \rho_Q(z_i)$, so states below $\rho_{Q0}$ ($\log_{10} = -40, -60$) remain frozen with $\Omega_{Q0} \le 5.6\times 10^{-13}$ and $w_{Q0} = -1.000$; yet states *just above* the floor can still lag off the tracker ($\log_{10} = -27$ gives $\Omega_{Q0} = 0.69223$, $w_{Q0} = -0.6034$, $z_{\mathrm{eq}} = 0.51609$; $\log_{10} = -26$ gives $\Omega_{Q0} = 0.71145$, $z_{\mathrm{eq}} = 1.06397$), and kinetically dominated starts can overshoot below $\rho_{Q0}$.

### 1.3 Residual Parameter Tuning vs. Sampled Fixed-Scale Residuals

The local linearized stability proof in §1.1 (for $\alpha > 0$, $w_B \in (-1, 1)$, $\Omega_Q \ll 1$; at $\alpha = 4$: spiral modes with $\mathrm{tr}\,J = -7/3$, $\operatorname{Re}\lambda = -7/6$ in radiation and $\mathrm{tr}\,J = -5/2$, $\operatorname{Re}\lambda = -5/4$ in matter) guarantees exponential decay of small perturbations **near the tracker fixed point within a constant-$w_B$ epoch**. It does **not** by itself prove a global nonlinear bound on $\partial\ln(1+z_{\mathrm{eq}})/\partial\ln\rho_Q(z_i)$ through equality. Accordingly, we report strictly the **sampled fixed-scale residuals** at fixed $\log c = 4.623917$ ($\alpha = 4$, $N_i = -18$, tracker baseline $z_{\mathrm{eq}} = 0.86141$):

- Deep sampled interior $\log_{10}(\rho_{Qi}/\rho_{Bi}) \in \{-20, -15, -10, -4\}$: $z_{\mathrm{eq}} = 0.86142, 0.86141, 0.86141, 0.86137$ ($|\Delta\ln(1+z_{\mathrm{eq}})| \le 1.67\times 10^{-5}$; secant slopes $-3.68\times 10^{-7}$ on $[-20,-10]$ and $-1.21\times 10^{-6}$ on $[-10,-4]$).
- At $\log_{10} = -1$ ($\Omega_{Q0} = 0.69655$, within `0.48%` of target): $z_{\mathrm{eq}} = 0.85749$.
- At the bisected `1%` $\Omega_{Q0}$ frozen-start edges ($\log_{10} = -25.859$ and $-0.665$): $z_{\mathrm{eq}} = 1.03544$ ($\max|\Delta\ln(1+z_{\mathrm{eq}})| = 0.0894$ across the `1%` frozen-start window).

By contrast, along the matter-dominated tracker $\rho_Q(a) \propto M^{2(\alpha+4)/(\alpha+2)} a^{-3\alpha/(\alpha+2)}$, giving the exact $\mathcal{O}(1)$ parameter sensitivity:

$$\frac{\partial \ln(1 + z_{\mathrm{eq}})}{\partial \ln M} = \frac{\alpha + 4}{3}.$$

Direct finite-difference ODE checks (`eps = 1e-2`, $\Omega_{r0} = 10^{-12}$) confirm `1.9999966` vs. `2.0000000` (`alpha = 2`, rel. err. `1.71e-6`) and `2.6666729` vs. `2.6666667` (`alpha = 4`, rel. err. `2.32e-6`). Thus tracking suppresses sensitivity across the sampled interior of the basin while **retaining** $\mathcal{O}(1)$ sensitivity of $z_{\mathrm{eq}}$ to the potential scale $M$ (matching the $\Lambda$CDM case $\alpha = 0$, where $\frac{\partial\ln(1+z_{\mathrm{eq}})}{\partial\ln M} = 4/3$).

### 1.4 Test of the $w_Q \ge -0.8$ Bound on Tested Cases (`astro-ph/9807002v2`, p. 4)

Direct RK4 shooting ($\Omega_{r0} = 9\times 10^{-5}$, $N_i = -18$) tests ZWS99's p. 4 claim (*"Given that $\Omega_m \ge 0.2$, we have found that it is not possible to obtain $w_Q < -0.8$"*; written $-4/5$ in `v1`). **Strictly for the tested grid** below, the bound holds for $\alpha \in \{0.99, 1, 2, 4, 6\}$ and $V(Q) = M^4[\exp(M_p/Q) - 1]$, and fails for $\alpha \in \{0.1, 0.25, 0.5\}$:

| Potential | $\Omega_{m0} = 0.2$ | $\Omega_{m0} = 0.3$ | $\Omega_{m0} = 0.4$ | Violates $-0.8$? |
| --- | :---: | :---: | :---: | :---: |
| $Q^{-0.1}$ | $-0.9711$ | $-0.9665$ | $-0.9628$ | Yes |
| $Q^{-0.25}$ | $-0.9320$ | $-0.9216$ | $-0.9134$ | Yes |
| $Q^{-0.5}$ | $-0.8761$ | $-0.8584$ | $-0.8443$ | Yes |
| $Q^{-0.99}$ | $-0.7903$ | $-0.7642$ | $-0.7438$ | No |
| $Q^{-1}$ | $-0.7888$ | $-0.7625$ | $-0.7420$ | No |
| $Q^{-2}$ | $-0.6698$ | $-0.6331$ | $-0.6045$ | No |
| $Q^{-4}$ | $-0.5311$ | $-0.4870$ | $-0.4533$ | No |
| $Q^{-6}$ | $-0.4484$ | $-0.4028$ | $-0.3684$ | No |
| $M^4[\exp(M_p/Q) - 1]$ | $-0.7192$ | $-0.6772$ | $-0.6413$ | No |

Note that the violation does **not** extend to all $0 < \alpha < 1$: independent `C++17` shooting confirms $w_{Q0}(\alpha = 0.99, \Omega_{m0} = 0.2) = -0.790274 > -0.8$, and bisection locates the $w_{Q0} = -0.8$ crossover at $\alpha_c = 0.9267$ ($\Omega_{m0} = 0.2$), $0.7880$ ($\Omega_{m0} = 0.3$), and $0.7034$ ($\Omega_{m0} = 0.4$) under $\Omega_{r0} = 9\times 10^{-5}$. (For ZWS99 Fig. 1 at $\Omega_m = 0.4$, our computation gives $w_{Q0} = -0.6413$ vs. the printed caption value $-0.65$, consistent up to minor $h$/$\Omega_{r0}$ differences; ZWS99 used $h = 0.65$.)

---

## Theorem 2 — Exact LPDE Background, Eternal Acceleration, and Contraction (`arXiv:2603.23473v1`)

**Source verified:** Rendered PDF of `arXiv:2603.23473v1` (18 pages; published *Phys. Rev. D* 114, 063546 (2026), `doi:10.1103/r31l-ck9x`, INSPIRE `3133864`; APS journal PDF paywalled, so all printed equation checks are strictly against `arXiv:2603.23473v1`).

### 2.1 Exact Quadratic Reduction and Effective Equation of State

Combining printed `Eq. (24)` (p. 6, $f_V(z) = \frac{\Omega_m(z)}{200} f_{\mathrm{coll}}(z)$), `Eq. (32)` (p. 7, $\bar{\rho}_\chi(z)/\bar{\rho}_{\chi,h}(0) = f_V(z)/(1+z)^{2p_\chi}$), and `Eq. (33)` (p. 8, flat Friedmann equation with $E^2 = H^2/H_0^2$, $E_0^2(z) = \Omega_{r0}(1+z)^4 + \Omega_{m0}(1+z)^3$), define $g(z) \equiv \frac{f_{\mathrm{coll}}(z)}{f_{\mathrm{coll}}(0)}(1+z)^{3 - 2p_\chi}$. Since $\Omega_m(z) = \Omega_{m0}(1+z)^3/E^2(z)$ still carries a single factor of $E^{-2}(z)$ even **with radiation included**, the self-consistent background obeys an exact quadratic equation:

$$\bigl[E^2(z)\bigr]^2 - E_0^2(z)\,E^2(z) - \Omega_{\mathrm{DE},0}\,g(z) = 0 \implies E^2(z) = \frac{1}{2}\left[E_0^2(z) + \sqrt{E_0^4(z) + 4\Omega_{\mathrm{DE},0}\,g(z)}\right],$$

satisfying $E^2(0) = 1$ identically (`SymPy` residual `0`). Setting $\gamma_{\mathrm{coll}}(a) \equiv d\ln f_{\mathrm{coll}}/d\ln a$, differentiating yields the exact **radiation-inclusive** effective EoS and deceleration parameter (correcting printed `Eq. (42)`, p. 9, which accidentally duplicates `Eq. (40)` $f_{\mathrm{DE}}(z)$):

$$w_{\mathrm{eff}}(a) = -1 - \frac{2p_\chi - 3\Omega_{\mathrm{DE}}(a) + \gamma_{\mathrm{coll}}(a) + \Omega_r(a)}{3\bigl(1 + \Omega_{\mathrm{DE}}(a)\bigr)}, \qquad q(a) = \frac{1}{2}\bigl(1 + \Omega_r(a) + 3\Omega_{\mathrm{DE}}(a)\,w_{\mathrm{eff}}(a)\bigr).$$

(In the matter+LPDE limit $\Omega_r = 0$, the extra $\Omega_r$ terms drop out.)

### 2.2 Eternal-Acceleration, Phantom-Crossing, and Big-Rip Classification

Assume the following three future asymptotic hypotheses hold for $a \to \infty$ (with $p_\chi > -3/2$, so $\Omega_{\mathrm{DE}}(a) \to 1$, $\Omega_m, \Omega_r \to 0$): (i) **continued fixed-power pumping** ($\bar{\rho}_{\chi,h}(a) \propto a^{2p_\chi}$ with constant $p_\chi$), (ii) a **positive limiting collapse fraction** ($\lim_{a\to\infty} f_{\mathrm{coll}}(a) = f_\infty \in (0, 1]$), and (iii) a **vanishing logarithmic slope** ($\lim_{a\to\infty} \gamma_{\mathrm{coll}}(a) = 0$). (For our finite-mass-window linear-growth ODE, the friction asymptote $2 + d\ln H/d\ln a \to (p_\chi + 5/2)/2 > 0$ and $\Omega_m(a) \propto a^{-(p_\chi + 3/2)} \to 0$ imply $D(a) \to D_\infty < \infty$, so $f_{\mathrm{coll}} \to f_\infty > 0$ and $\gamma_{\mathrm{coll}} \to 0$ exponentially.) Under these three assumptions:

$$w_{\mathrm{eff}}(\infty) = -\frac{1}{2} - \frac{p_\chi}{3}, \qquad q(\infty) = -\frac{1}{4} - \frac{p_\chi}{2}.$$

A negative limiting $q(\infty) < 0$ implies **eventual** (and, under assumptions (i)–(iii), persistent) acceleration, qualifying CP26's **Abstract (p. 1)** claim of a *"transient acceleration epoch"*. This is distinct from **temporary phantom behavior** ($w_{\mathrm{eff}} < -1$ crossing to $w_{\mathrm{eff}} > -1$ at $z_*$), which **is** genuinely transient for $p_\chi < 3/2$ and matches CP26 Sec. V (p. 10)'s phrasing *"transient deviation of $w_{\mathrm{eff}}(z)$ from $-1$"*:
- **Non-accelerating late limit ($q(\infty) \ge 0$)** requires $p_\chi \le -1/2$.
- **Eventual non-phantom acceleration ($-1 < w_{\mathrm{eff}}(\infty) < -1/3$, $q(\infty) < 0$)** holds for ALL $-1/2 < p_\chi < 3/2$ — including the entire scan $p_\chi \in [1/5, 2/3]$ and benchmark $p_\chi = 1/2$ ($w_{\mathrm{eff}}(\infty) = -2/3$, $q(\infty) = -1/2$, $a(t) \propto t^2$ forever!), even though $f_V(z)$ peaks and declines as $a^{p_\chi - 3/2}$.
- **Temporary phantom crossing** from early $w_{\mathrm{eff}} < -1$ to late $w_{\mathrm{eff}} > -1$ occurs where $\gamma_{\mathrm{coll}}(a) = 3\Omega_{\mathrm{DE}}(a) - 2p_\chi - \Omega_r(a)$ (radiation-inclusive) for $p_\chi < 3/2$.
- **Finite-time Big Rip ($p_\chi > 3/2$):** $w_{\mathrm{eff}}(\infty) < -1$ and asymptotically $H(a) \sim (\Omega_{\mathrm{DE},0} f_\infty/f_0)^{1/4} H_0 a^{(p_\chi - 3/2)/2}$, so the remaining proper time from $a = 1$ splits into a numerical integral over $[1, a_{\max}]$ plus the leading **asymptotic** power-law tail $\frac{2}{(p_\chi - 3/2)(\Omega_{\mathrm{DE},0} f_\infty/f_0)^{1/4}} a_{\max}^{-(p_\chi - 3/2)/2}/H_0 < \infty$. Integrating from exact $a = 1$ ($N = 0$ node) with composite Simpson at $p_\chi = 2.0$ gives $H_0 t_{\mathrm{rip}} = 4.2834$ (`3.5187` on $[1, 10^3]$ + asymptotic tail `0.7646`; `3.8534` on $[1, 10^4]$ + `0.4300`; grid diff `3.52e-7`, $a_{\max}$ diff `3.01e-7`). For $p_\chi = 3/2$, $H(a) \to \text{const}$ (asymptotically de Sitter, infinite future proper time).

### 2.3 Fixed-Point Contraction and Self-Consistent HMF Surrogate

With $f_{\mathrm{coll}}(z)$ fixed, CP26's `Eq. (38)` (p. 8) under-relaxed map $u^{(n+1)} = (1 - \epsilon)u^{(n)} + \epsilon \ln\bigl(\Omega_{\mathrm{DE},0} g / (E_0^2 + e^{u^{(n)}})\bigr)$ in $u = \ln(\rho_{\mathrm{DE}}/\rho_{c0})$ has exact derivative $1 - \epsilon(1 + \Omega_{\mathrm{DE}}(z))$, contracting locally iff:

$$0 < \epsilon < \frac{2}{1 + \Omega_{\mathrm{DE}}(z)}, \qquad \epsilon^* = \frac{1}{1 + \Omega_{\mathrm{DE}}(z)}.$$

At $z = 0$ ($\Omega_{\mathrm{DE},0} = 0.68461$), $\epsilon_{\max} = 1.18722$; 400-iteration checks confirm convergence for $\epsilon \in \{0.5, \epsilon^*, 1.0, 1.15\}$ and divergence at $\epsilon = 1.25$.

Using a reproducible Eisenstein–Hu (1998) zero-baryon transfer function ($\sigma_8 = 0.8111$, $\Omega_{m0} = 0.3153$, $\Omega_{r0} = 9.2\times 10^{-5}$, $h = 0.6736$) with the self-consistent linear growth ODE $D'' + (2 + d\ln H/d\ln a)D' - \frac{3}{2}\Omega_m(a)D = 0$ and normalized Sheth–Tormen HMF ($M \in [10^8, 10^{18}]\,M_\odot/h$, with exact node at $N = 0$), the coupled fixed point matches the exact quadratic identity to relative error `2.73e-13` (and $q_{\mathrm{rad}}$ matches finite-difference $-1 - d\ln H/d\ln a$ to `1.78e-5` on $z \in [0, 6]$ at $p_\chi = 0.5$). Below, $z_*$ solves the exact radiation-inclusive condition $\gamma_{\mathrm{coll}} = 3\Omega_{\mathrm{DE}} - 2p_\chi - \Omega_r$ (shifting e.g. $p_\chi = -0.5$ from `4.1006` without $\Omega_r$ to `4.0978` with $\Omega_r$):

| $p_\chi$ | $w_{\mathrm{eff}}(0)$ | $z_*$ (rad-incl.) | $w_{\mathrm{eff}}(\infty)$ | $q(\infty)$ | Eventual accel.? |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $-1.0$ | $-0.2337$ | None | $-0.1667$ | $+0.2500$ | No |
| $-0.5$ | $-0.4323$ | $4.0978$ | $-0.3333$ | $0.0000$ | No |
| $0.0$ | $-0.6307$ | $1.5080$ | $-0.5000$ | $-0.2500$ | Yes |
| $0.2$ | $-0.7100$ | $0.9630$ | $-0.5667$ | $-0.3500$ | Yes |
| $1/3$ | $-0.7629$ | $0.7022$ | $-0.6111$ | $-0.4167$ | Yes |
| **$0.5$** | **$-0.8290$** | **$0.4510$** | **$-0.6667$** | **$-0.5000$** | **Yes** |
| $2/3$ | $-0.8950$ | $0.2539$ | $-0.7222$ | $-0.5833$ | Yes |
| $1.0$ | $-1.0271$ | $-0.0605$ | $-0.8333$ | $-0.7500$ | Yes |
| $1.5$ | $-1.2252$ | None | $-1.0000$ | $-1.0000$ | Yes (de Sitter) |
| $2.0$ | $-1.4233$ | None | $-1.1667$ | $-1.2500$ | Yes (Big Rip, $H_0 t_{\mathrm{rip}} = 4.2834$) |

For $p_\chi = 0.5$: $f_V(0) = 8.9843\times 10^{-4}$, peak $f_V = 1.8209\times 10^{-3}$ at $z = 1.2411$, $\eta_0 = 3.8100$ (requiring $\bar{\rho}_{\chi,h}(0) = 762.01\,\rho_{c0}$), and unit summed-volume radius $R_{V_{\mathrm{sum}}=1}/R_{200} = f_V(0)^{-1/3} = 10.3635$. Late-time coincidence scales as $r_{\mathrm{DE}}(a) = \Omega_{\mathrm{DE}}/\Omega_m \sim a^{p_\chi + 3/2}$ (slower than $\Lambda$CDM's $a^3$ for $p_\chi < 3/2$, factor $\frac{3}{p_\chi + 3/2}$).

*Note on Sheth–Tormen `Eq. (30)` (p. 7):* In Sheth & Tormen (1999, `astro-ph/9901122`, Eq. `giffit`), $\nu_{\mathrm{ST}} = (\delta_c/\sigma)^2$, whereas CP26 defines $\nu = \delta_c/\sigma$ (`Eq. (28)`) and uses `Eq. (29)` $\frac{\rho_m}{M} f(\nu) |d\nu/dM|$. With $p = 0.3, q = 0.707, A = 0.322$, CP26's printed `Eq. (30)` carries a spurious extra factor of $\nu$: $\int_0^\infty f_{\mathrm{Eq.(30)}}(\nu)\,d\nu = 0.62771189297\ldots$ (`C++17` agrees to `0.0` at 17 digits), whereas removing that factor gives $0.99943003015\ldots$ (exact unit-norm $A = 0.32218363496\ldots$).

---

## Theorem 3 — Exact Yukawa Step-Halo, Conditional Gauss-Law Check, and Unit Summed-Volume Radius (`arXiv:2603.23473v1` Apps. A–B)

### 3.1 Exact Closed-Form Solution and Boundary-Layer Energy Ratio

For `Eqs. (A3)–(A4)` (p. 11) with $\chi_{\mathrm{eq}}(r) = \chi_h \Theta(R - r)$ and $X = m_\chi R = R / \lambda_\chi$, the unique regular, decaying $C^1$ solution is:

$$\chi_{\mathrm{in}}(r) = \chi_h\left[1 - \frac{(1 + X) e^{-X}}{m_\chi r}\sinh(m_\chi r)\right], \qquad \chi_{\mathrm{out}}(r) = \chi_h \frac{X\cosh X - \sinh X}{m_\chi r} e^{-m_\chi r}.$$

SymPy verifies both PDE residuals and $C^1$ matching at $r = R$ are identically `0`. Measuring against the interior reference vacuum energy $E_{\mathrm{ref}} = \frac{2\pi}{3} m_\chi^2 R^3 \chi_h^2$, exact radial integration gives:

$$\lim_{X \to \infty} X \frac{E_{\mathrm{grad}}}{E_{\mathrm{ref}}} = \frac{3}{4}, \qquad \lim_{X \to \infty} X \frac{E_{\mathrm{pot}}}{E_{\mathrm{ref}}} = \frac{3}{4}, \qquad \lim_{X \to \infty} X \frac{E_{\mathrm{grad}} + E_{\mathrm{pot}}}{E_{\mathrm{ref}}} = \frac{3}{2},$$

sharpening CP26 p. 14's $\mathcal{O}(\lambda_\chi / R_h^\chi)$ estimate into exact coefficients (equipartition between gradient and mismatch potential across the shell!). At $X = 10$, $E_{\mathrm{grad}}/E_{\mathrm{ref}} = 0.072750003962$ (`C++17`: `0.072750003965`, rel. err. `4.64e-11`); at $X = 40$, $0.01871484375$ (`C++17` rel. err. `7.25e-11`); at $X = 100$, $0.00749775$.

### 3.2 Conditional Gauss-Law Check of `Eqs. (B10)–(B16)`, Extended Average, and Unit Summed-Volume Radius

In Appendix B (p. 12), `Eq. (B10)` writes $\bar{\rho}_{\chi,h} = \frac{3\mathcal{N}}{c_\chi^3} F_\chi(c_\chi)$ (with $c_\chi = R_{200}/r_\chi$), whereas the sentence immediately after `Eq. (B11)` states that *"$\bar\rho_{\chi,h}$ represents the mean LPDE density inside and outside the halo up to $r_\chi > R_{200}$"*, and `Eq. (B13)` writes $M_\chi(<x) = 4\pi r_s^3 \mathcal{N} F_\chi(x)$ with $r_s^3$ instead of $r_\chi^3$ (and argument $x = r/r_s$ instead of $r/r_\chi$). Separating the distinct averaging conventions gives:

1. **Matched $R_{200}$ averages + `Eq. (B12)`:** **Conditionally** assuming both $\bar{\rho}_{\chi,h}$ and $\bar{\rho}_{m,h}$ are averaged inside $R_{200}$ (repairing `Eq. (B13)`'s $r_s^3 \to r_\chi^3$) **and** applying the vacuum-like acceleration-ratio formula `Eq. (B12)` ($\mathcal{G}(r) = 2|M_\chi(<r)/M_{\mathrm{DM}}(<r)|$), Gauss's law fixes $M_\chi(<R_{200}) = \eta M_{\mathrm{DM}}(<R_{200})$ and hence $\mathcal{G}(R_{200}) = 2\eta = 10$ (at $\eta = 5$), **not** `Eq. (B16)`'s $2\eta(c_\chi/c_{200})^3 = 1.25\times 10^{-3}$ (or literal `Eq. (B15)` values `1.86e-3` for $c_{200} = 5$ and `1.35e-3` for $c_{200} = 20$).
2. **Extended average up to $r_\chi > R_{200}$ (prose after `Eq. (B11)`):** Averaging $\rho_\chi = \mathcal{N}\psi(r/r_\chi)$ inside $r_\chi$ gives $\mathcal{N} = \bar{\rho}_{\chi}(<r_\chi)/[3F_\chi(1)]$. If the mean $\bar{\rho}_{\chi}(<r_\chi) = \eta\bar{\rho}_{m,h}$ is held fixed, then $\mathcal{G}(R_{200}) = 2\eta\,[F_\chi(c_\chi)/c_\chi^3]/F_\chi(1)$ (amplitude Einasto: **`463.58`** for $c_{200}=5, c_\chi=0.25, r_\chi=4R_{200}$; **`10.0`** for $c_{200}=20, c_\chi=1, r_\chi=R_{200}$ — not suppressed, while increasing the cosmological budget by $(r_\chi/R_{200})^3$ unless $f_V$ uses $r_\chi$). If instead a fixed halo budget $E_{\chi,h} = V_{200}\eta\bar{\rho}_{m,h}$ is diluted over $r_\chi$, this multiplies by $(R_{200}/r_\chi)^3 = c_\chi^3$, giving **`7.2434`** ($c_{200}=5$) and **`10.0`** ($c_{200}=20$).
3. **Extended uniform $20 R_{200}$ halo and unit summed-volume radius:** Spreading a fixed halo budget uniformly over $R_{h,\chi} = 20 R_{200}$ yields $\mathcal{G}(R_{200}) = 2\eta(R_{200}/R_{h,\chi})^3 = 1.25\times 10^{-3}$, but gives unclipped summed volume $f_{V,\chi}(0) = 20^3 f_V(0) = 7.1874$ (Poisson-covered fraction $1 - e^{-f_{V,\chi}} = 0.99924$). Using Theorem 2's $f_V(0) = 8.9843\times 10^{-4}$, the **unit summed-volume radius** where $f_{V,\chi}(0) = 1$ (Poisson-covered fraction $1 - e^{-1} = 0.6321$) is $R_{V_{\mathrm{sum}}=1}/R_{200} = f_V(0)^{-1/3} = 10.3635$. We strictly refrain from labeling $10.3635$ a continuum percolation threshold, which depends on spatial clustering, connectivity, and profile smoothness.

### 3.3 `Eq. (B19)` Power Typo and `Eq. (B20)` Core Divergence

For $\phi_S^2 \propto \rho_{\mathrm{DM}}$, $(\nabla\phi_S)^4 \propto [\nabla\rho]^4 / (16\rho^2)$, so printed `Eq. (B19)` (p. 13, $[\nabla\rho]^2/\rho^2$) has a power typo (`2` instead of `4` in the numerator), whereas `Eq. (B20)` ($\psi(x) \propto \rho_E^2(x)\,x^{4(\alpha-1)}$) uses the correct exponent `4`. Furthermore, the radial integrand $u^2 \psi(u) \sim u^{4\alpha - 2}$ as $u \to 0$ converges **iff** $\alpha > 1/4$: at CP26 Fig. 4's $\alpha = 0.15$, the exponent is $-1.4 < -1$, so $F_\chi(x)$ diverges at $r = 0$ unless regulated by a core/cutoff scale (e.g., $\lambda_\chi$).

---

## Theorem 4 — IDE Exact Classification & $Q_1$ Trilemma (`arXiv:2609.04234v2`)

**Source verified:** Rendered PDF of `arXiv:2609.04234v2` (17 pages; published *Res. Astron. Astrophys.* 2026, `doi:10.1088/1674-4527/aec224`), plus `v1` TeX diff (note: `v1` combined overlapping SDSS/BOSS/eBOSS/6dF/MGS with DESI DR1 BAO; `v2` removed the older table but left those 5 bibliography entries unused, plus `Riess19`, and retained both Table 1 typos).

### 4.1 Exact Verification and Removable Limits

All three printed background equations (`Eq. (9)`, `Eq. (10)`, `Eqs. (8)` & `(11)`, p. 4) pass exact SymPy verification (`residual = 0`) away from their removable singularities, whose exact limits are:
- $Q_1$ ($\alpha \to -w$): $\rho_{de}/\rho_{c0} = (1 - \Omega_m + 3w\Omega_m \ln a)\,a^{-3(1+w)}$.
- $Q_2$ ($\beta \to -w$): $\rho_m/\rho_{c0} = a^{-3}\bigl(\Omega_m - 3w(1 - \Omega_m)\ln a\bigr)$.
- $Q_3$ ($\xi \to 0$): $E^2(a) = a^{-3(1 + w(1-\Omega_m))}$.

### 4.2 General Positivity Bounds (Prior Work), Regime Classification, and Fit-Specific SG26 Checks

**Prior general positivity bounds (`arXiv:2509.04496v3`, Table II, PDF p. 8):** General conditions ensuring $\rho_{\mathrm{dm}}(a), \rho_{\mathrm{de}}(a) > 0$ for linear IDE models were established by van der Westhuizen, Abebe, & Di Valentino (2025, *Phys. Dark Univ.* 50, 102121): for $Q = 3H\delta\rho_{\mathrm{dm}}$, $0 \le \delta \le -w/(1+r_0)$ (example at $r_0 = 0.388, w = -1$: `0.72046`, printed `0.720`); for $Q = 3H\delta\rho_{\mathrm{de}}$, $0 \le \delta \le -w/(1+1/r_0)$ (example: `0.27954`, printed `0.280`). In the two-fluid limit ($\Omega_{\mathrm{dm},0} + \Omega_{\mathrm{de},0} = 1$, $r_0 = \Omega_m/(1-\Omega_m)$) with $w < 0$, these reduce to $0 \le \alpha \le -w(1-\Omega_m)$ and $0 \le \beta \le -w\Omega_m$, respectively. (`Q_3` is not among the eight kernels in `arXiv:2509.04496v3` Table II.) All SG26 Table 3 results below are **fit-specific evaluations** kept separate from these general bounds.

Let $r_m(a) \equiv \rho_m(a)/\rho_{de}(a)$ and assume $\Omega_m \in (0, 1)$, $w < 0$:

- **$Q_1 = 3\alpha H \rho_m$**: Globally positive iff $0 \le \alpha \le -w(1 - \Omega_m)$ (`arXiv:2509.04496v3`, Table II).
  - **Fit-specific SG26 Table 3 checks:** For any $\alpha < 0$, $\rho_{de}(z)$ crosses zero and becomes negative at finite redshift: `BAO+CC+QSO` ($\Omega_m = 0.225, w = -0.779, \alpha = -0.0991$) crosses at $z_* = 2.70575$ (`C++17` matches to `0.0` relative error), and `BAO+CC` ($\Omega_m = 0.230, w = -0.788, \alpha = -0.091$) crosses at $z_* = 2.78030$.
  - **Trilemma for $0 < \alpha \le -w(1-\Omega_m)$ (two-fluid vs. recombination with radiation and exact domain):** In the **two-fluid (DM + DE only)** model, $r_m(a) \to \frac{-(\alpha+w)}{\alpha} = \frac{|w|-\alpha}{\alpha}$ and $\Omega_{\mathrm{de}}^{\text{2-fluid}}(a \to 0) = \frac{1}{1+r_m(0)} = \frac{\alpha}{|w|}$ as $a \to 0$. Enforcing $\Omega_{\mathrm{de}}^{\text{2-fluid}}(0) \le \varepsilon$ forces $\alpha \le |w|\varepsilon$ and hence $r_m(0) \ge (1-\varepsilon)/\varepsilon \gg 1$, restoring the $\Lambda$CDM hierarchy. At finite redshift $z$ with radiation ($\Omega_{r0} > 0$, baryons coupled in $\Omega_m$), the factor $(1+z)^{3\alpha}$ cancels identically to give the **exact necessary-and-sufficient condition**:

    $$\Omega_{\mathrm{de}}^{\text{with rad}}(z) < \frac{\alpha}{|w|} \iff \frac{C_1}{C_2} < \frac{\Omega_r}{\Omega_m}(1+z)^{1 - 3w}$$

    (and with separate uncoupled baryons $\Omega_b$ + interacting CDM $\Omega_c$: $C_{1,c}/C_{2,c} < (\Omega_r/\Omega_c)(1+z)^{1-3w} + (\Omega_b/\Omega_c)(1+z)^{-3w}$). At $z_{\mathrm{rec}} = 1090$, $\Omega_{m0} = 0.3153$, $\Omega_{r0} = 9.2\times 10^{-5}$, this inequality holds for all four tested $w = -1$ cases ($\alpha = 0.005, 0.01, 0.05, 0.1 \implies C_1/C_2 \le 431.1 \ll 4.13\times 10^8$, giving `0.00370, 0.00720, 0.02683, 0.02998` with radiation and `0.00308, 0.00593, 0.01979, 0.01950` with separate baryons $\Omega_{b0} = 0.0493$, all below $\alpha/|w|$), **but fails when the decaying transient dominates**: at $w = -0.4, \alpha = 0.0001$, $C_1/C_2 = 8681.99 > 1406.95$, giving $\Omega_{\mathrm{de}}^{\text{with rad}}(1090) = 0.00056247 > \alpha/|w| = 0.00025$ (`C++17` verified; at $\Omega_{m0}=0.3$: `0.00058305`). (The boundary $\alpha = -w(1-\Omega_m)$ keeps $r_m$ constant for all $a$ with $w_{\mathrm{eff}} = w(1-\Omega_m)$.)
- **$Q_2 = 3\beta H \rho_{de}$**: Globally positive iff $0 \le \beta \le -w\Omega_m$ (`arXiv:2509.04496v3`, Table II; note $\beta + w < 0$ strictly throughout this domain) and eternally accelerating iff $\beta + w < -1/3$:
  - **Interior regime ($0 \le \beta < -w\Omega_m$):** Early-time scaling is $r_m(a) \sim a^{3(\beta+w)}$ (reducing at $\beta = 0$ to uncoupled $w$CDM $r_m \sim a^{3w}$ with $r_m(\infty) = 0$); for $0 < \beta < -w\Omega_m$, the late-time attractor is $r_m(\infty) = \frac{\beta}{-(\beta+w)}$.
  - **Upper boundary ($\beta = -w\Omega_m$):** Here $c_{\mathrm{early}} = 0$ identically, so $r_m(a) = \frac{\Omega_m}{1-\Omega_m}$ is **constant for all $a > 0$**, with $w_{\mathrm{eff}} = w(1-\Omega_m)$ and $q = \frac{1}{2}(1 + 3w(1-\Omega_m))$ (verified symbolically and in `C++17`).
  - **Fit-specific SG26 Table 3 check:** `BAO+CC+QSO` ($\Omega_m = 0.416, w = -1.182, \beta = 0.189$) lies in the interior globally positive, eternally accelerating regime ($q_\infty = -0.9895$, $r_m(\infty) = 0.19033$, $r_m(0) = 0.71233$, early $r_m \sim a^{-2.979}$). (Note: at an illustrative $\Omega_m = 0.30, w = -1$, the literature value $\beta = 0.32$ cited by SG26 from Giaré et al. (2024) would lie outside $[0, 0.30]$; we do **not** claim Giaré et al. failed positivity at their own fitted $\Omega_m$.)
- **$Q_3$ ($\rho_{de} \propto \rho_m a^\xi$)**: Globally positive for **all** $\Omega_m \in (0, 1)$, $w \in \mathbb{R}$, $\xi \in \mathbb{R}$, with exact ratio $r_m(a) = \frac{\Omega_m}{1-\Omega_m} a^{-\xi}$:
  - **$\xi > 0$ only:** Late-time acceleration holds iff $w < -1/3$, and the coincidence-window ratio vs. $\Lambda$CDM is exact factor **$3/\xi$** (strictly widening iff $0 < \xi < 3$).
  - **$\xi = 0$:** Constant ratio $r_m(a) = \Omega_m/(1-\Omega_m)$, $E^2 = a^{-3(1+w(1-\Omega_m))}$, acceleration iff $w(1-\Omega_m) < -1/3$ ($3/\xi$ undefined).
  - **$\xi < 0$:** Matter dominates as $a \to \infty$ ($q_\infty = +1/2$, no late acceleration for any $w$), and $r_{\mathrm{DE}}$ decreases with $a$ with reversed traversal width $3/|\xi|$.
  - **Fit-specific SG26 Table 3 check:** `BAO+CC+QSO` ($\xi = 2.975 > 0, w = -1.021$) has $\xi + 3w = -0.088$ ($Q_3 > 0$, DE $\to$ DM) and window factor $3/2.975 = 1.0084$.

### 4.3 Arithmetic Check of SG26 Table 4 and $H_0$ Tensions

With $N = 32 + 12 + 120 = 164$ ($\ln N = 5.0998664$):
- Table 4 (p. 9): `Q_1`/`Q_2`/`Q_3` BIC values match rounding (`662.312`, `663.875`, `664.285`), while flat $\Lambda$CDM gives $638.462 + 3\ln(164) = 653.76160$ (printed `653.761`, a `0.0006` truncation). Notice the unreported reduced chi-squares $\chi^2_{\min}/\mathrm{dof} \approx 3.97\text{–}4.02$ (likely dominated by intrinsic scatter/systematics in Cao et al. 2017a QSO data; unverified without reproducing SG26's QSO table).
- $H_0$ tension vs. SH0ES ($73.04 \pm 1.04$, using SG26 p. 10 footnote 1 upper uncertainty): Planck $= 4.888\sigma$ (printed `4.89`), $Q_1 = 2.031\sigma$ (printed `2.03`), $Q_2 = 1.662\sigma$ (printed `1.67`), **$Q_3 = 1.881\sigma$ (printed `1.92`, a `0.039\sigma` discrepancy; symmetric mean uncertainty gives `1.930`, lower uncertainty gives `1.982`)**.

---

## Theorem 5 — Exact Weinberg (1987) Bound & Unified Coincidence Windows

### 5.1 Exact Spherical-Collapse Ceiling

For a single linear growing-mode spherical top-hat perturbation ($\delta_i \ll 1$, zero decaying mode, $K = \frac{5}{3} H_i^2 R_i^2 \delta_i$, $M = \frac{H_i^2 R_i^3}{2G}$) in a flat matter + $\Lambda > 0$ universe, the effective potential $V(R) = -\frac{GM}{R} - \frac{\Lambda}{6} R^2$ peaks at $R_*^3 = \frac{3GM}{\Lambda}$. Turnaround fails iff $-\frac{K}{2} \ge V(R_*)$, yielding (exact SymPy & Arb certificate):

$$\rho_\Lambda \le \frac{500}{729}\,\rho_b\,\delta_{\mathrm{lin}}^3 = 0.6858710562414266\ldots\,\rho_b\,\delta_{\mathrm{lin}}^3.$$

Nonlinear cubic turnaround root-finding confirms convergence of $\lambda_{\mathrm{crit}}/\delta_i^3 \to 500/729$ as $\delta_i \to 0^+$ (at $\delta_i = 10^{-4}$, rel. err. `2.20e-4` in `C++17`). Combining with the exact EdS spherical-collapse threshold $\delta_c = \frac{3}{5}(3\pi/2)^{2/3} = 1.6864702\ldots$ gives $\rho_{\Lambda,\max}/\rho_{m0} = \frac{\pi^2}{3}(1 + z_c)^3$: `3.290` at $z_c = 0$ (`1.52×` observed $\rho_{\Lambda,0}$), `26.32` at $z_c = 1$ (`12.1×`), and `88.83` at $z_c = 2$ (`40.9×`).

### 5.2 Unified Coincidence-Window Comparison ($r_{\mathrm{DE}} = \rho_{\mathrm{DE}}/\rho_m \in [0.1, 10]$)

All models use $\Omega_{m0} = 0.3153, \Omega_{r0} = 9.2\times 10^{-5}$ unless noted as SG26 Table 3 fits. Note that $P_{\mathrm{SFR}}$ integrates the empirical Madau & Dickinson (2014) SFRD over exact $z \in [0, 10]$ ($N \in [-\ln 11, 0]$) with exact endpoint insertion at both the redshift bounds and the window crossings $r_{\mathrm{DE}} \in [0.1, 10]$, strictly as a **phenomenological stellar-assembly proxy**, not a fundamental multiverse measure. Refinement between half- and full-resolution grids (`3601+1200` → `7201+2400`; LPDE `601+600` → `1201+1200`, exact node at $N = 0$) bounds all errors below `6.5e-6` ($\Delta\ln a$), `1.9e-5` ($\Delta t/t_0$), and `1.1e-5` ($P_{\mathrm{SFR}}$), matching 80-dps `mpmath` $\Lambda$CDM (with radiation) to `2.3e-6` ($\Delta t/t_0$) and `1.3e-6` ($P_{\mathrm{SFR}}$); entries below are rounded to 4 decimals supported by refinement:

| Model | $\Delta \ln a$ | $\Delta t / t_0$ | $P_{\mathrm{SFR}}$ ($z\in[0,10]$) | Note |
| --- | :---: | :---: | :---: | --- |
| $\Lambda$CDM (no-rad Arb: `1.5351`, `1.3198`; rad `mpmath`: `1.3202`, `0.6901`) | `1.5351` | `1.3202` | `0.6901` | $z_{\mathrm{enter}} = 1.790$, $z_{\mathrm{exit}} = -0.399$ |
| ZWS99 IPL $\alpha = 1$ | `2.0954` | `1.7127` | `0.9323` | $1.37\times$ $\Lambda$CDM $\Delta\ln a$ |
| ZWS99 IPL $\alpha = 2$ | `2.6080` | `2.0569` | `0.9885` | $1.70\times$ $\Lambda$CDM $\Delta\ln a$ |
| ZWS99 IPL $\alpha = 4$ | `3.5626` | `2.7296` | `1.0000` | $2.32\times$ $\Lambda$CDM $\Delta\ln a$ |
| ZWS99 $\exp(M_p/Q) - 1$ | `2.5928` | `1.9361` | `0.9904` | $1.69\times$ $\Lambda$CDM $\Delta\ln a$ |
| SG26 IDE $Q_2$ (best fit) | unbounded | unbounded | `0.6517` | $r_{\mathrm{DE}}(\infty) = 5.254 \in [0.1, 10]$ |
| IDE $Q_2$ ($\Omega_m=0.35, w=-1, \beta=0.25$) | unbounded | unbounded | `0.9735` | $r_{\mathrm{DE}}(\infty) = 3.000 \in [0.1, 10]$ |
| SG26 IDE $Q_3$ (best fit, $\xi = 2.975$) | `1.5480` | `1.3273` | `0.6906` | $1.008\times$ $\Lambda$CDM |
| IDE $Q_3$ (scaling $\xi = 1.5, w = -1$) | `3.0701` | `1.9949` | `0.9946` | Exact $2.000\times$ $\Lambda$CDM |
| CP26 LPDE $p_\chi = 0$ | `2.0911` | `2.2425` | `0.8159` | Late $r_{\mathrm{DE}} \sim a^{1.5}$ |
| CP26 LPDE $p_\chi = 0.2$ | `1.8704` | `1.9141` | `0.7309` | Late $r_{\mathrm{DE}} \sim a^{1.7}$ |
| CP26 LPDE $p_\chi = 0.5$ (benchmark) | `1.6133` | `1.5829` | `0.6087` | Only `1.05×` $\Lambda$CDM $\Delta\ln a$ |
| CP26 LPDE $p_\chi = 2/3$ | `1.4983` | `1.4487` | `0.5497` | Narrower than $\Lambda$CDM $\Delta\ln a$ |

### 5.3 Honest Three-Axis Synthesis: What Solves PC-110?

None of the cited mechanisms eliminates the dimensionful energy-scale tuning ($\sim 10^{-47}\,\mathrm{GeV}^4$ or $\bar{\rho}_{\chi,h}(0) \sim 762\,\rho_{c0}$) from first principles:
- **Initial-condition insensitivity at $z_i$:** Sampled fixed-scale residuals are small in the deep interior of the ZWS99 basin ($\alpha = 4, N_i = -18$; local linear stability only, $\rho_Q(z_i) \ge \rho_{Q0}$ necessary, not sufficient); early DE vanishes automatically in CP26 LPDE ($f_{\mathrm{coll}} \to 0$). Not achieved by $\Lambda$CDM, $Q_2$ for $0 \le \beta < -w\Omega_m$ (early $r_m \sim a^{3(\beta+w)}$; constant ratio only at $\beta = -w\Omega_m$), $Q_3$, or $Q_1$ (Trilemma forces $r_m(0) \gg 1$ for small two-fluid $\Omega_{\mathrm{de}}^{\text{2-fluid}}(0) = \alpha/|w|$, with $\Omega_{\mathrm{de}}^{\text{with rad}}(z_{\mathrm{rec}}) < \alpha/|w|$ iff $C_1/C_2 < (\Omega_r/\Omega_m)(1+z_{\mathrm{rec}})^{1-3w}$).
- **Scale / parameter tuning:** Retained by all four dynamical models (ZWS99 $\partial\ln(1+z_{\mathrm{eq}})/\partial\ln M = (\alpha+4)/3$; CP26 requires $\Lambda_0 = 0$ and $\bar{\rho}_{\chi,h}(0) \approx 762\,\rho_{c0}$; IDE retains phenomenological couplings). Weinberg (1987) provides an upper bound $\rho_\Lambda \le \frac{500}{729}\rho_b \delta_{\mathrm{lin}}^3$ conditional on a multiverse prior and fixed fluctuation amplitude.
- **Coincidence-window duration:** Significantly widened in tested ZWS99 models ($\alpha \ge 1$), $Q_3$ for $0 < \xi < 3$ (exact factor $3/\xi$ restricted to $\xi > 0$), and globally positive $Q_2$ (infinite future stay when $r_m(\infty) \in [0.1, 10]$); modestly widened in CP26 (under continued fixed-power pumping) only for $p_\chi \lesssim 0.5$.

---

## Theorem 6 — Primary-Source Audit & Partitioned Errata Catalog

All equation numbers below are **actual printed PDF equation numbers**. Full structured evidence is in `data/theorem_6_audit.json`.

### 6.1 `checked_by_calculation` (`10/10` Passed)

- **C1 (`2603.23473v1`, Abstract p. 1; cf. Sec. V p. 10):** Abstract p. 1 claims a *"transient acceleration epoch"*. Conditioned on three future assumptions — (i) continued fixed-power pumping ($\bar{\rho}_{\chi,h} \propto a^{2p_\chi}$ with constant $p_\chi$), (ii) positive limiting collapse fraction $f_\infty \in (0, 1]$, and (iii) vanishing slope $\gamma_{\mathrm{coll}} \to 0$ — Theorem 2 gives $q(\infty) = -1/4 - p_\chi/2 < 0$ (eventual, persistent acceleration) for all fixed $p_\chi > -1/2$ (incl. $p_\chi = 1/2$, $q(\infty) = -0.5$; finite-time Big Rip for $p_\chi > 3/2$). This is distinct from **temporary phantom behavior** ($w_{\mathrm{eff}} < -1$ crossing to $>-1$ for $p_\chi < 3/2$), which *is* transient and matches Sec. V p. 10's *"transient deviation of $w_{\mathrm{eff}}(z)$ from $-1$"*.
- **C2 (`2603.23473v1`, `Eqs. (29)–(30)` p. 7):** `Eq. (30)` carries a spurious $\nu$ factor ($\int f_{\mathrm{Eq.(30)}}\,d\nu = 0.62771$ vs. $0.99943$ without $\nu$; exact $A = 0.32218$).
- **C3 (`2603.23473v1`, `Eq. (42)` p. 9):** Deceleration parameter $q(z)$ duplicates `Eq. (40)` $f_{\mathrm{DE}}(z)$.
- **C4 (`2603.23473v1`, `Eqs. (B10)–(B16)` pp. 12–13):** `Eq. (B13)` mixes $r_s^3$ with $F_\chi(x)$ after `Eq. (B10)` writes the mean using $c_\chi = R_{200}/r_\chi$, while prose after `Eq. (B11)` describes averaging $\bar{\rho}_{\chi,h}$ up to $r_\chi > R_{200}$. Conditionally on matched $R_{200}$ averages ($r_s^3 \to r_\chi^3$) **and** `Eq. (B12)` ($\mathcal{G} = 2|M_\chi/M_{\mathrm{DM}}|$), $\mathcal{G}(R_{200}) = 2\eta = 10$ (not $\sim 1.25\times 10^{-3}$). Under the extended $r_\chi$ average after `Eq. (B11)` with fixed mean $\eta\bar{\rho}_{m,h}$, $\mathcal{G}(R_{200}) = 2\eta[F_\chi(c_\chi)/c_\chi^3]/F_\chi(1)$ (`463.58` at $c_{200}=5$, `10.0` at $c_{200}=20$); diluting a fixed halo budget to $20 R_{200}$ yields $f_{V,\chi}(0) = 7.1874$ (unit summed-volume radius $R_{V_{\mathrm{sum}}=1}/R_{200} = 10.3635$, not a proved continuum percolation threshold).
- **C5 (`2603.23473v1`, `Eqs. (B19)–(B20)` p. 13):** `Eq. (B19)` prints $[\nabla\rho]^2/\rho^2$ instead of $[\nabla\rho]^4/(16\rho^2)$; `Eq. (B20)` uses exponent `4` and diverges at $r = 0$ for $\alpha = 0.15$ (integrable iff $\alpha > 1/4$).
- **C6 (`2609.04234v2`, Table 1 p. 6 vs. DESI DR1 `2404.03002` Table 1):** `LRG3+ELG1` prints $z_{\mathrm{eff}} = 0.903$ (DESI DR1: `0.930`, 2 rows) and `QSO` prints $D_V/r_d = 26.7$ (DESI DR1: `26.07`) in both `v1` and `v2`.
- **C7 (`2609.04234v2`, `Eq. (9)` p. 4 & Table 3 p. 9 [fit-specific check using `2509.04496v3` Table II general bound]):** SG26's Table 3 $Q_1$ central fits turn $\rho_{de}(z) < 0$ for $z > 2.70575$ (`BAO+CC+QSO`) and $z > 2.78030$ (`BAO+CC`).
- **C8 (`2609.04234v2`, Table 4 p. 9):** $\Lambda$CDM BIC $= 638.462 + 3\ln(164) = 653.76160$ truncates to printed `653.761`; unreported $\chi^2_{\min}/\mathrm{dof} \approx 3.97$.
- **C9 (`9807002v2`, p. 4):** Strictly for the tested grid ($\Omega_{m0}\in\{0.2,0.3,0.4\}$, $\Omega_{r0}=9\times 10^{-5}$, $N_i=-18$): $w_Q \ge -0.8$ holds for $\alpha \in \{0.99, 1, 2, 4, 6\}$ and $\exp(M_p/Q)-1$, and fails for $\alpha \in \{0.1, 0.25, 0.5\}$ (crossover $\alpha_c(\Omega_{m0}=0.2) = 0.9267 < 1$).
- **C10 (`2609.04234v2`, Sec. 5 p. 10 & Sec. 6 p. 11):** Under footnote 1's upper-$\sigma$ rule, `Q_3` $H_0$ tension vs. SH0ES is `1.881\sigma` (printed `1.92\sigma`); `Q_2` is `1.662\sigma` (printed `1.67\sigma`).

### 6.2 `manual_reading_only` (`8` Items)

- **M1 (`9807002v2`):** Minor typos (`infinitessimal` p. 1; `troublescome`, `case case` p. 3).
- **M2 (`2603.23473v1`, Fig. 3 caption p. 9):** Duplicate label `M_Min = 10^8 M_sun, M_Min = 10^18 M_sun`.
- **M3 (`2603.23473v1`, Fig. 4 p. 14):** Bottom-row vertical line legend reads `r_s = 5 kpc` while caption/text (p. 13) state `r_s = 4 kpc`.
- **M4 (`2603.23473v1`, Sec. IV step 4 p. 8 & Sec. V p. 11):** Writes $(1+z)^{2p}$ instead of $(1+z)^{2p_\chi}$; duplicates `on halo on halo`.
- **M5 (`2603.23473v1`, `Eq. (8)` text p. 4):** Exact positivity condition is $c_2 > c_1^2 \mu^2 / m_\chi^2$ (requires $c_2 > 0$ and $\mu < (\sqrt{c_2}/|c_1|) m_\chi$).
- **M6 (`2609.04234v2`, Table 3 p. 9 vs. Sec. 5 pp. 9–10):** Prose typos `Q_1` $\Omega_m$ lower err `-0.141126` (Table 3: `-0.126`), `Q_2` `-0.36` (`-0.236`), `Q_3` `-0.94` (`-0.194`), `Q_1` $\alpha = -0.099$ (`-0.0991`).
- **M7 (`2609.04234v2`, Sec. 3.2 p. 6):** States DESI DR1 has `more than 18 million unique objects` vs. `2404.03002` abstract/Sec. 7 `over 6 million unique extragalactic spectroscopic redshifts`.
- **M8 (`2609.04234v2`, pp. 6–8, 12–13):** `milliseconds` instead of milliarcseconds; missing `)` in `Eq. (20)`; extra `)` in Table 2 rows; `Reiss`/`Morseco`/`arXive` spellings; 6 unused printed bib entries (`Alam`, `Ata`, `Beutler`, `Bour`, `Ross` from `v1`, plus `Riess19`); noisy `Fig. 1` QSO contour islands.

---

## Honest Limits & Unresolved Open Parts

1. **No UV-complete scale explanation:** None of the theorems explains why $\rho_{\mathrm{DE},0} \approx 10^{-47}\,\mathrm{GeV}^4$ (or $\Lambda_0 = 0$ in LPDE).
2. **HMF surrogate in Theorems 2–3:** Our self-consistent LPDE calculations use the Eisenstein–Hu (1998) zero-baryon transfer function and normalized Sheth–Tormen HMF rather than `CAMB` / $N$-body simulations; qualitative asymptotics and exact quadratic/Yukawa/Gauss-law theorems are exact and independent of $P(k)$.
3. **No raw SG26 QSO MCMC replay:** We audited SG26's published equations, DESI Table 1 transcription, Table 3–4 arithmetic, and $H_0$ tensions directly, without re-running MCMC over Cao et al. (2017a) Table 1.
4. **Paywalled publisher PDFs:** APS (`PRL` 82, 896; `PRD` 114, 063546; `PRL` 59, 2607), Elsevier (`New Astron. Rev.` 95, 101659; `Phys. Dark Univ.` 50, 102121), and IOP (`RAA` 2026) DOI HTTP 200 redirects and INSPIRE metadata were verified; full page-level equation/table checks were performed on the open arXiv PDFs (`astro-ph/9807002` v1/v2, `arXiv:2603.23473v1`, `arXiv:2609.04234v2`, `arXiv:2509.04496v3` p. 8 Table II) and arXiv TeX sources (`arXiv:2105.05208` v1/v3, `arXiv:2609.04234v1`, `arXiv:2404.03002`, `astro-ph/9901122`, `arXiv:2509.04496v3`).
5. **Empirical observer proxy:** `P_SFR` in Theorem 5 is an empirical Madau–Dickinson (2014) stellar-formation proxy over $z \in [0, 10]$, not a solution to the cosmological measure problem.
