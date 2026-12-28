// Independent C++17 (long double, 80-bit extended precision on x86_64)
// numerical cross-check for PC-110 Theorems 1-5.
// Writes deterministic JSON to data/cross_check_cpp.json.
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>

using ld = long double;

static const ld PI = acosl(-1.0L);

// Theorem 1: exact radiation-dom kinetic overshoot integral (backreacted)
// Delta Q / M_Pl = sqrt(6) * asinh(sqrt(f))
static ld rk4_kinetic_overshoot(ld f, int steps = 20000) {
    ld q = 0.0L;
    ld p = sqrtl(6.0L * f / (1.0L + f));
    ld N = 0.0L, h = 24.0L / steps;
    auto rhs = [](ld Nn, ld pp) -> ld {
        ld rr = expl(-4.0L * Nn);
        ld E2 = rr / (1.0L - pp * pp / 6.0L);
        ld dlnH = -(4.0L * rr + E2 * pp * pp) / (2.0L * E2);
        return -(3.0L + dlnH) * pp;
    };
    for (int i = 0; i < steps; ++i) {
        ld k1p = rhs(N, p);
        ld k1q = p;
        ld p2 = p + 0.5L * h * k1p;
        ld k2p = rhs(N + 0.5L * h, p2);
        ld k2q = p2;
        ld p3 = p + 0.5L * h * k2p;
        ld k3p = rhs(N + 0.5L * h, p3);
        ld k3q = p3;
        ld p4 = p + h * k3p;
        ld k4p = rhs(N + h, p4);
        ld k4q = p4;
        q += (h / 6.0L) * (k1q + 2.0L * k2q + 2.0L * k3q + k4q);
        p += (h / 6.0L) * (k1p + 2.0L * k2p + 2.0L * k3p + k4p);
        N += h;
    }
    return q;
}

// Theorem 1: IPL tracker RK4 ODE (shooting check for alpha = 2, 4 at Omega_m0 = 0.3)
static std::pair<ld, ld> rk4_ipl_tracker(ld alpha, ld log_c, ld om0, ld or0, int steps = 14400) {
    ld c = expl(log_c);
    ld Ni = -18.0L, Nf = 0.0L;
    ld h = (Nf - Ni) / steps;
    ld E2_bg = or0 * expl(-4.0L * Ni) + om0 * expl(-3.0L * Ni);
    ld wQ_rad = (alpha / 6.0L - 1.0L) / (1.0L + alpha / 2.0L);
    ld rhs_val = 4.5L * (1.0L - wQ_rad * wQ_rad) * ((alpha + 1.0L) / alpha) * E2_bg;
    ld q = powl(alpha * (alpha + 1.0L) * c / rhs_val, 1.0L / (alpha + 2.0L));
    ld p = 3.0L * (1.0L + wQ_rad) / alpha * q;

    auto eval_E2 = [&](ld Nn, ld qq, ld pp, ld &dlnH, ld &u, ld &du) -> ld {
        ld rr = or0 * expl(-4.0L * Nn);
        ld rm = om0 * expl(-3.0L * Nn);
        u = c * powl(qq, -alpha);
        du = -alpha * u / qq;
        ld E2 = (rr + rm + u / 3.0L) / (1.0L - pp * pp / 6.0L);
        dlnH = -(4.0L * rr + 3.0L * rm + E2 * pp * pp) / (2.0L * E2);
        return E2;
    };

    ld N = Ni;
    for (int i = 0; i < steps; ++i) {
        ld dlnH, u, du;
        ld E2_1 = eval_E2(N, q, p, dlnH, u, du);
        ld k1q = p, k1p = -(3.0L + dlnH) * p - du / E2_1;

        ld E2_2 = eval_E2(N + 0.5L * h, q + 0.5L * h * k1q, p + 0.5L * h * k1p, dlnH, u, du);
        ld k2q = p + 0.5L * h * k1p, k2p = -(3.0L + dlnH) * k2q - du / E2_2;

        ld E2_3 = eval_E2(N + 0.5L * h, q + 0.5L * h * k2q, p + 0.5L * h * k2p, dlnH, u, du);
        ld k3q = p + 0.5L * h * k2p, k3p = -(3.0L + dlnH) * k3q - du / E2_3;

        ld E2_4 = eval_E2(N + h, q + h * k3q, p + h * k3p, dlnH, u, du);
        ld k4q = p + h * k3p, k4p = -(3.0L + dlnH) * k4q - du / E2_4;

        q += (h / 6.0L) * (k1q + 2.0L * k2q + 2.0L * k3q + k4q);
        p += (h / 6.0L) * (k1p + 2.0L * k2p + 2.0L * k3p + k4p);
        N += h;
    }
    ld dlnH, u, du;
    ld E2 = eval_E2(Nf, q, p, dlnH, u, du);
    ld K0 = E2 * p * p / 6.0L;
    ld V0 = u / 3.0L;
    ld OQ0 = (K0 + V0) / E2;
    ld wQ0 = (K0 - V0) / (K0 + V0);
    return {OQ0, wQ0};
}

// Theorem 2: Sheth-Tormen Eq. (30) vs true integral via composite Simpson on transformed t in (0, 1)
static ld simpson_st(bool include_extra_nu, int n = 4000) {
    ld p = 0.3L, q = 0.707L, A = 0.322L;
    ld pref = A * sqrtl(2.0L * q / PI);
    // Substitution nu = t / (1 - t), dnu = dt / (1 - t)^2; use u = nu^2? Better: nu = s^2 so nu^(-2p) = s^(-4p) with ds = 2*s*dnu?
    // Even cleaner: t = q * nu^2 / 2 => nu = sqrt(2t/q), dnu = dt / sqrt(2qt)
    // Integrate t = x^2 from 0 to 16 (exp(-256) < 1e-111!)
    // dt = 2*x dx; singular factor (2t)^(-p) * 2x / sqrt(2q*x^2) = (2/sqrt(2q)) * (2*x^2)^(-p)
    // Using x = v^2 to smooth x^(-2p) = v^(-4p) (for p=0.3, -4p = -1.2; use v^3 => 3*v^2 * v^(-6p) = 3*v^(0.2) -> continuous!)
    // Set t = v^12 => dt = 12*v^11 dv, sqrt(2qt) = sqrt(2q)*v^6, (2t)^(-p) = 2^(-p)*v^(-3.6)
    // Total exponent at v=0 is 11 - 6 - 3.6 = +1.4 (C^1 at v=0 -> high-order Simpson!).
    // With b = 1.6, b^12 = 281.47, exp(-281) < 1e-122.
    auto f = [&](ld v) -> ld {
        if (v <= 0.0L) return 0.0L;
        ld t = powl(v, 12.0L);
        ld nu = sqrtl(2.0L * t / q);
        ld jac = 12.0L * powl(v, 11.0L);
        ld val = pref * (1.0L + powl(2.0L * t, -p)) * expl(-t) * jac / sqrtl(2.0L * q * t);
        if (include_extra_nu) val *= nu;
        return val;
    };
    ld a = 0.0L, b = 1.6L;
    int m = n * 4;
    ld h = (b - a) / m;
    ld s = f(a) + f(b);
    for (int i = 1; i < m; ++i) {
        ld x = a + i * h;
        s += (i % 2 == 0 ? 2.0L : 4.0L) * f(x);
    }
    return s * h / 3.0L;
}

// Theorem 3: Yukawa step-halo E_grad / E_ref via composite Simpson
static ld simpson_yukawa_grad(ld X, int n = 8000) {
    ld emX = expl(-X);
    ld c_in = (1.0L + X) * emX;
    // Interior u in [0, X]: ci'(u) = -c_in * (u*cosh(u) - sinh(u))/u^2
    auto fin = [&](ld u) -> ld {
        if (u < 1e-4L) {
            ld d = -c_in * (u / 3.0L + u * u * u / 30.0L);
            return u * u * d * d;
        }
        ld d = -c_in * (u * coshl(u) - sinhl(u)) / (u * u);
        return u * u * d * d;
    };
    // Exterior u in [X, X + 50]: co'(u) = -c_out * (1 + u) * exp(-u) / u^2
    // Watch overflow of c_out * exp(-u): write as 0.5*((X-1) + (X+1)*exp(-2X)) * (1+u)*exp(-(u-X))/u^2
    ld c_out_emX = 0.5L * ((X - 1.0L) + (X + 1.0L) * expl(-2.0L * X));
    auto fout = [&](ld s) -> ld {
        ld u = X + s;
        ld d = -c_out_emX * (1.0L + u) * expl(-s) / (u * u);
        return u * u * d * d;
    };
    auto simp = [&](auto &&fn, ld a, ld b, int m) -> ld {
        ld h = (b - a) / m;
        ld acc = fn(a) + fn(b);
        for (int i = 1; i < m; ++i) acc += (i % 2 == 0 ? 2.0L : 4.0L) * fn(a + i * h);
        return acc * h / 3.0L;
    };
    ld Ig_in = simp(fin, 0.0L, X, n);
    ld Ig_out = simp(fout, 0.0L, 45.0L, n);
    return 3.0L * (Ig_in + Ig_out) / (X * X * X);
}

// Theorem 4: Q_1 zero crossing and Q_2 late-time ratio
static ld q1_z_zero(ld om, ld w, ld alpha) {
    ld C2 = -alpha * om / (alpha + w);
    ld C1 = 1.0L - om - C2;
    return powl(-C1 / C2, -1.0L / (3.0L * (alpha + w))) - 1.0L;
}

// Theorem 5: LCDM exact cosmic time integral via Simpson + exact Weinberg nonlinear bisection
static ld simpson_lcdm_time(ld om0, ld or0, ld N_lo, ld N_hi, int n = 8000) {
    ld od0 = 1.0L - om0 - or0;
    auto f = [&](ld N) -> ld {
        ld a = expl(N);
        ld E2 = or0 / (a * a * a * a) + om0 / (a * a * a) + od0;
        return 1.0L / sqrtl(E2);
    };
    ld h = (N_hi - N_lo) / n;
    ld s = f(N_lo) + f(N_hi);
    for (int i = 1; i < n; ++i) s += (i % 2 == 0 ? 2.0L : 4.0L) * f(N_lo + i * h);
    return s * h / 3.0L;
}

static ld weinberg_nl_bisect(ld d) {
    auto f = [&](ld lam) -> ld {
        ld Keff = (1.0L + d) + lam - (1.0L - d / 3.0L) * (1.0L - d / 3.0L);
        return 6.75L * (1.0L + d) * (1.0L + d) * lam - Keff * Keff * Keff;
    };
    ld lo = 0.0L, hi = 2.0L * d * d * d;
    for (int i = 0; i < 120; ++i) {
        ld mid = 0.5L * (lo + hi);
        if (f(mid) < 0.0L) lo = mid;
        else hi = mid;
    }
    return 0.5L * (lo + hi) / (d * d * d);
}

int main() {
    ld ov_1e2 = rk4_kinetic_overshoot(0.01L);
    ld ov_1e2_exact = sqrtl(6.0L) * asinhl(0.1L);
    ld rad_coeff_Mp = sqrtl(3.0L / (4.0L * PI));

    // Shoot exact log_c in C++ for alpha = 2.0, 4.0 (Om=0.3) and 0.5 (Om=0.2)
    auto shoot_ipl = [](ld alpha, ld om0, ld or0) -> std::pair<ld, ld> {
        ld target = 1.0L - om0 - or0;
        ld lo = -2.0L, hi = 12.0L;
        for (int i = 0; i < 65; ++i) {
            ld mid = 0.5L * (lo + hi);
            auto [oq, wq] = rk4_ipl_tracker(alpha, mid, om0, or0, 7200);
            if (oq < target) lo = mid;
            else hi = mid;
        }
        return rk4_ipl_tracker(alpha, 0.5L * (lo + hi), om0, or0, 14400);
    };
    auto [oq2, wq2] = shoot_ipl(2.0L, 0.3L, 9.0e-5L);
    auto [oq4, wq4] = shoot_ipl(4.0L, 0.3L, 9.0e-5L);
    auto [oq05_02, wq05_02] = shoot_ipl(0.5L, 0.2L, 9.0e-5L);
    auto [oq099_02, wq099_02] = shoot_ipl(0.99L, 0.2L, 9.0e-5L);
    (void)oq2; (void)oq4; (void)oq05_02; (void)oq099_02;

    ld st_eq30 = simpson_st(true);
    ld st_true = simpson_st(false);

    ld yuk_X10 = simpson_yukawa_grad(10.0L);
    ld yuk_X40 = simpson_yukawa_grad(40.0L);

    ld q1_z_bf = q1_z_zero(0.225L, -0.779L, -0.0991L);
    ld q1_z_bc = q1_z_zero(0.230L, -0.788L, -0.091L);
    ld q2_rinf = 0.189L / (1.182L - 0.189L);

    // Theorem 4 Rev-1: Q_2 constant ratio at beta = -w*Om (Om=0.3, w=-1, beta=0.3)
    ld q2_bnd_max_diff = 0.0L;
    for (ld a_t : {1e-4L, 1.0L, 1e4L}) {
        ld om_b = 0.3L, w_b = -1.0L, be_b = 0.3L;
        ld rde_b = (1.0L - om_b) * powl(a_t, -3.0L * (1.0L + be_b + w_b));
        ld rm_b = powl(a_t, -3.0L) * (om_b + be_b * (1.0L - om_b) / (be_b + w_b) * (1.0L - powl(a_t, -3.0L * (be_b + w_b))));
        ld d = fabsl(rm_b / rde_b - om_b / (1.0L - om_b));
        if (d > q2_bnd_max_diff) q2_bnd_max_diff = d;
    }

    // Theorem 4 Rev-1: Q_1 recombination fraction with radiation (Om=0.3153, Or=9.2e-5, w=-1, alpha=0.05, z=1090)
    ld a_rec = 1.0L / 1091.0L, om_r1 = 0.3153L, or_r1 = 9.2e-5L, al_r1 = 0.05L, w_r1 = -1.0L;
    ld C2_r1 = -al_r1 * om_r1 / (al_r1 + w_r1);
    ld C1_r1 = (1.0L - om_r1 - or_r1) - C2_r1;
    ld rde_rec = C1_r1 * powl(a_rec, -3.0L * (1.0L + w_r1)) + C2_r1 * powl(a_rec, -3.0L * (1.0L - al_r1));
    ld rm_rec = om_r1 * powl(a_rec, -3.0L * (1.0L - al_r1));
    ld rr_rec = or_r1 * powl(a_rec, -4.0L);
    ld q1_rec_rad_frac = rde_rec / (rr_rec + rm_rec + rde_rec);

    // Theorem 4 Rev-2: Q_1 counterexample (w=-0.4, alpha=0.0001, Om=0.3153, Or=9.2e-5, z=1090)
    ld al_cx = 0.0001L, w_cx = -0.4L;
    ld C2_cx = -al_cx * om_r1 / (al_cx + w_cx);
    ld C1_cx = (1.0L - om_r1 - or_r1) - C2_cx;
    ld rde_cx = C1_cx * powl(a_rec, -3.0L * (1.0L + w_cx)) + C2_cx * powl(a_rec, -3.0L * (1.0L - al_cx));
    ld rm_cx = om_r1 * powl(a_rec, -3.0L * (1.0L - al_cx));
    ld q1_rec_rad_cx = rde_cx / (rr_rec + rm_cx + rde_cx);

    ld om0 = 0.3153L, or0 = 9.2e-5L, od0 = 1.0L - om0 - or0;
    ld t0 = simpson_lcdm_time(om0, or0, -25.0L, 0.0L);
    ld N_01 = logl(od0 / (om0 * 0.1L)) / (-3.0L);
    ld N_10 = logl(od0 / (om0 * 10.0L)) / (-3.0L);
    ld dt_wide = simpson_lcdm_time(om0, or0, N_01, N_10) / t0;
    ld wb_1e4 = weinberg_nl_bisect(1e-4L);
    ld wb_exact = 500.0L / 729.0L;

    std::ofstream out("data/cross_check_cpp.json");
    if (!out) {
        std::cerr << "Failed to open data/cross_check_cpp.json\n";
        return 1;
    }
    out << std::setprecision(18);
    out << "{\n";
    out << "  \"compiler\": \"g++ -O2 -std=c++17 (80-bit long double)\",\n";
    out << "  \"t1_overshoot_f0p01_rk4_Mpl\": " << ov_1e2 << ",\n";
    out << "  \"t1_overshoot_f0p01_exact_Mpl\": " << ov_1e2_exact << ",\n";
    out << "  \"t1_rad_coeff_Mp\": " << rad_coeff_Mp << ",\n";
    out << "  \"t1_ipl_a2_om03_wQ0\": " << wq2 << ",\n";
    out << "  \"t1_ipl_a4_om03_wQ0\": " << wq4 << ",\n";
    out << "  \"t1_ipl_a05_om02_wQ0\": " << wq05_02 << ",\n";
    out << "  \"t1_ipl_a099_om02_wQ0\": " << wq099_02 << ",\n";
    out << "  \"t2_st_eq30_integral\": " << st_eq30 << ",\n";
    out << "  \"t2_st_true_integral\": " << st_true << ",\n";
    out << "  \"t3_yukawa_Egrad_ratio_X10\": " << yuk_X10 << ",\n";
    out << "  \"t3_yukawa_Egrad_ratio_X40\": " << yuk_X40 << ",\n";
    out << "  \"t4_q1_bf_z_zero\": " << q1_z_bf << ",\n";
    out << "  \"t4_q1_bc_z_zero\": " << q1_z_bc << ",\n";
    out << "  \"t4_q2_bf_r_inf\": " << q2_rinf << ",\n";
    out << "  \"t4_q2_boundary_max_ratio_diff\": " << q2_bnd_max_diff << ",\n";
    out << "  \"t4_q1_rec_rad_frac_a005\": " << q1_rec_rad_frac << ",\n";
    out << "  \"t4_q1_rec_rad_cx_wm04_a0001\": " << q1_rec_rad_cx << ",\n";
    out << "  \"t5_lcdm_H0_t0\": " << t0 << ",\n";
    out << "  \"t5_lcdm_dt_over_t0_0p1_10\": " << dt_wide << ",\n";
    out << "  \"t5_weinberg_nl_d1e4\": " << wb_1e4 << ",\n";
    out << "  \"t5_weinberg_exact_500_729\": " << wb_exact << ",\n";
    out << "  \"t5_weinberg_nl_rel_err\": " << fabsl(wb_1e4 - wb_exact) / wb_exact << "\n";
    out << "}\n";
    out.close();
    std::cout << "Wrote data/cross_check_cpp.json\n";
    return 0;
}
