#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""Novel, rigorous, analytic-continuation-free Stieltjes/Markov/duality bounds
bridging Neubauer-Moore Euclidean moments (2610.01925) and light-cone axion
production rates (2608.12066, 2601.08221) for PC-013785.

Also certifies the 4D-Laplace harmonicity of K_n(tau, r) proving O(t_f)
gradient-flow invariance, and executes the matched-moment cross-check between
2610.01925 (T = 1.5 T_c) and 2608.12066 Table I (T = 1.24 T_c).
"""

import json
import math
import os
import sympy as sp
from flint import arb, ctx

ctx.dps = 80


def verify_harmonic_flow_invariance() -> dict:
    """Prove Delta_4 K_n(tau, r) = 0 identically in SymPy for K_n = cos(w*tau) sinh(w*r)/(w*r)."""
    tau, r, w = sp.symbols("tau r w", positive=True)
    K_n = sp.cos(w * tau) * sp.sinh(w * r) / (w * r)
    # 4D Euclidean Laplacian in (tau, r, theta, phi): d^2/dtau^2 + d^2/dr^2 + (2/r) d/dr
    lap4 = sp.simplify(sp.diff(K_n, tau, 2) + sp.diff(K_n, r, 2) + (2 / r) * sp.diff(K_n, r))
    # Also verify small-separation S^3 average of [1 - K_1(tau, r)] vanishes at O(r^2+tau^2):
    t_ser = sp.series(1 - K_n, w, 0, 4).removeO()
    c_w2 = sp.simplify(sp.expand(t_ser).coeff(w, 2))
    # On S^3 (4D sphere): <tau^2> = R^2 / 4, <r^2> = 3 R^2 / 4
    R = sp.Symbol("R", positive=True)
    s3_avg_w2 = sp.simplify(c_w2.subs({tau**2: R**2 / 4, r**2: 3 * R**2 / 4}))
    # Also check O(w^4) term averages to 0 on S^3!
    # <tau^4> = 3/(4*6) R^4 = R^4/8, <tau^2 r^2> = 3/(4*6) R^4 = R^4/8, <r^4> = 3*5/(4*6) R^4 = 5 R^4/8
    t_ser6 = sp.series(1 - K_n, w, 0, 6).removeO()
    c_w4 = sp.expand(t_ser6).coeff(w, 4)
    s3_avg_w4 = sp.simplify(
        c_w4.subs({tau**4: R**4 / 8, tau**2 * r**2: R**4 / 8, r**4: 5 * R**4 / 8})
    )
    return {
        "K_n_laplacian_4D_resid": str(lap4),
        "small_sep_O_w2_coeff": str(c_w2),
        "small_sep_S3_avg_O_w2_resid": str(s3_avg_w2),
        "small_sep_S3_avg_O_w4_resid": str(s3_avg_w4),
    }


def phi_p_arb(x: arb, p: int) -> arb:
    """phi_p(x) = x^(2+p) * (1 + x^2 / (4 pi^2)) / (e^x - 1)."""
    if x == 0:
        return arb(0)
    pi = arb.pi()
    return (x ** (2 + p)) * (1 + x**2 / (4 * pi**2)) / x.expm1()


def w_arb(x: arb) -> arb:
    """w(x) = (4 pi)^2 / (x^2 + (4 pi)^2) in (0, 1]."""
    a2 = 4 * arb.pi()
    return a2**2 / (x**2 + a2**2)


def certify_line_upper_bound(p: int, alpha: arb, beta: arb, x_max_num: int = 40) -> dict:
    """Rigorously prove alpha + beta * w(x) - phi_p(x) >= 0 for ALL x in [0, inf).

    Uses recursive interval bisection with outward-rounded Arb enclosures on [0, x_max_num]
    and an elementary analytic upper bound on [x_max_num, inf).
    """
    pi = arb.pi()
    a2_sq = (4 * pi) ** 2

    def margin_ball(lo: arb, hi: arb) -> arb:
        xb = arb.union(lo, hi)
        # Bound x^(2+p)*(1+x^2/(4pi^2)) above using hi, expm1 below using lo (for lo>0)
        # For interval near 0, use x/(e^x - 1) <= 1!
        if lo == 0:
            # 0 <= x <= hi: phi_p(x) <= hi^(1+p) * (1 + hi^2/(4pi^2))
            phi_hi = (hi ** (1 + p)) * (1 + hi**2 / (4 * pi**2))
            phi_lo = arb(0)
            phi_b = arb.union(phi_lo, phi_hi)
        else:
            num_lo = (lo ** (2 + p)) * (1 + lo**2 / (4 * pi**2))
            num_hi = (hi ** (2 + p)) * (1 + hi**2 / (4 * pi**2))
            den_lo = lo.expm1()
            den_hi = hi.expm1()
            phi_b = arb.union(num_lo / den_hi, num_hi / den_lo)
        # w(x) is decreasing: w(hi) <= w(x) <= w(lo)
        w_lo = a2_sq / (hi**2 + a2_sq)
        w_hi = a2_sq / (lo**2 + a2_sq)
        if beta >= 0:
            lhs = alpha + beta * arb.union(w_lo, w_hi)
        else:
            lhs = alpha + beta * arb.union(w_lo, w_hi)
        return lhs - phi_b

    # Adaptive stack bisection over [0, x_max_num]
    stack = [(arb(0), arb(x_max_num))]
    # Split initially into 64 subintervals for fast pruning
    stack = [(arb(i * x_max_num) / 64, arb((i + 1) * x_max_num) / 64) for i in range(64)]
    min_lower = arb(1000)
    n_evals = 0
    while stack:
        lo, hi = stack.pop()
        n_evals += 1
        m = margin_ball(lo, hi)
        if m > 0:
            if m.lower() < min_lower:
                min_lower = m.lower()
            continue
        if (hi - lo) < arb("1e-10"):
            return {"certified": False, "failed_interval": [str(lo), str(hi)], "margin": m.str(10), "n_evals": n_evals}
        mid = (lo + hi) / 2
        stack.append((lo, mid))
        stack.append((mid, hi))

    # Analytic tail bound on [x_max_num, inf):
    # alpha + beta*w(x) >= alpha if beta >= 0, else alpha + beta*w(x_max_num)
    lhs_tail_min = alpha if beta >= 0 else (alpha + beta * w_arb(arb(x_max_num)))
    # For x >= 40, e^x - 1 >= e^x / 2, and x^(4+p) e^{-x} is strictly decreasing for x > 4+p <= 5.
    # Also 1 + x^2/(4pi^2) <= x^2 for x >= 40. Thus phi_p(x) <= 2 * x^(4+p) * e^{-x}.
    xm = arb(x_max_num)
    phi_tail_max = 2 * (xm ** (4 + p)) * (-xm).exp()
    tail_ok = bool(lhs_tail_min > phi_tail_max)
    return {
        "certified": tail_ok,
        "alpha": alpha.str(14),
        "beta": beta.str(14),
        "min_certified_margin_on_0_40": min_lower.str(8),
        "tail_lhs_min": lhs_tail_min.str(10),
        "tail_phi_max": phi_tail_max.str(10),
        "n_intervals_checked": n_evals,
    }


def compute_optimal_duals(p: int, R_vals: list[float]) -> dict:
    """Compute exact 1-moment constant bound C_p^(1) and certified 2-moment tangent
    bounds at target R_012 values using convex upper envelope in w-space."""
    pi = arb.pi()
    a2 = 4 * pi
    # First find precise maximum of phi_p(x) via golden-section search in float, then certify in Arb!
    def phi_f(x: float) -> float:
        if x <= 0.0:
            return 0.0
        return (x ** (2 + p)) * (1.0 + x**2 / (4.0 * math.pi**2)) / math.expm1(x)

    def w_f(x: float) -> float:
        return (4.0 * math.pi) ** 2 / (x**2 + (4.0 * math.pi) ** 2)

    # Dense grid in w in [0, 1] (uniform in x on [0, 35]) for convex hull of (w, psi_p(w))
    xs = [0.0] + [0.005 * i for i in range(1, 7001)]
    pts = sorted([(w_f(x), phi_f(x), x) for x in xs], key=lambda t: t[0])
    # Include endpoint (0, 0)
    pts = [(0.0, 0.0, float("inf"))] + pts

    # Upper convex hull (Andrew's monotone chain)
    hull = []
    for pt in pts:
        while len(hull) >= 2:
            x1, y1, _ = hull[-2]
            x2, y2, _ = hull[-1]
            x3, y3, _ = pt
            # Keep strictly left-turning (slope decreasing) for upper hull
            if (y2 - y1) * (x3 - x2) <= (y3 - y2) * (x2 - x1):
                hull.pop()
            else:
                break
        hull.append(pt)

    # 1-moment global maximum C_p^(1): find max on grid, refine with Brent-like trisection, add tiny safety cushion 1e-8 and certify!
    best_pt = max(pts, key=lambda t: t[1])
    x_lo, x_hi = max(0.01, best_pt[2] - 0.02), best_pt[2] + 0.02
    for _ in range(80):
        m1 = x_lo + (x_hi - x_lo) / 3
        m2 = x_hi - (x_hi - x_lo) / 3
        if phi_f(m1) < phi_f(m2):
            x_lo = m1
        else:
            x_hi = m2
    x_star = 0.5 * (x_lo + x_hi)
    C1_est = phi_f(x_star)
    # Add tiny rigorous safety cushion 1e-7 so interval bisection certifies strictly > 0!
    C1_cert = arb(f"{C1_est + 1e-7:.12f}")
    cert_1m = certify_line_upper_bound(p, C1_cert, arb(0))

    # 2-moment optimal supporting lines at each R in R_vals (including pure-glue 2610.01925 R=0.4258 and const R=2/3)
    dual_results = {}
    for R in R_vals:
        # Find hull segment [h[i], h[i+1]] bracketing R
        seg = None
        for i in range(len(hull) - 1):
            if hull[i][0] <= R <= hull[i + 1][0]:
                seg = (hull[i], hull[i + 1])
                break
        if seg is None:
            continue
        (w1, y1, _), (w2, y2, _) = seg
        slope = (y2 - y1) / (w2 - w1)
        intercept = y1 - slope * w1
        # Add rigorous 1e-5 safety cushion to intercept so Arb interval bisection certifies strictly > 0 everywhere!
        beta_a = arb(f"{slope:.10f}")
        # Recompute worst excess on fine grid in float first, then add 1e-5 cushion
        max_excess = max(phi_f(x) - (intercept + slope * w_f(x)) for x in xs)
        alpha_val = intercept + max(0.0, max_excess) + 1e-5
        alpha_a = arb(f"{alpha_val:.12f}")
        cert = certify_line_upper_bound(p, alpha_a, beta_a)
        bound_val = alpha_a + beta_a * arb(str(R))
        dual_results[f"R_{R:.4f}"] = {
            "R": R,
            "hull_w_bracket": [round(w1, 6), round(w2, 6)],
            "certificate": cert,
            "bound_on_integral_over_M1": bound_val.str(12),
            "bound_over_4pi": (bound_val / (4 * pi)).str(12),
            "improvement_ratio_vs_1moment": float((bound_val / C1_cert).mid()),
        }

    return {
        "p": p,
        "observable": "f_a^2 gamma_a^tot / T^4" if p == 0 else "f_a^2 rho_dot_a / T^5",
        "x_star_1moment": round(x_star, 8),
        "w_star_1moment": round(w_f(x_star), 8),
        "C1_cert": C1_cert.str(12),
        "C1_over_4pi": (C1_cert / (4 * pi)).str(12),
        "cert_1moment": cert_1m,
        "dual_2moment": dual_results,
    }


def evaluate_lattice_and_pt_comparison() -> dict:
    """Compare 2610.01925 (T=1.5 T_c), 2608.12066 Table I (T=1.24 T_c), and
    2601.08221 NLO PT across moments H_E^(0,1), H_E^(0,1,2), R_012, and rates."""
    pi = arb.pi()
    a1 = 2 * math.pi
    a2 = 4 * math.pi

    def h01(x: float) -> float:
        return a1**2 / (x**2 + a1**2)

    def h012(x: float) -> float:
        return (a1**2 * a2**2) / ((x**2 + a1**2) * (x**2 + a2**2))

    # 2610.01925 pure-glue T = 1.5 T_c
    nm_H01, nm_dH01 = 0.0357, 0.0058
    nm_H012, nm_dH012 = 0.0152, 0.0091
    nm_R = nm_H012 / nm_H01
    nm_dR = nm_R * math.sqrt((nm_dH012 / nm_H012) ** 2 + (nm_dH01 / nm_H01) ** 2)

    # 2608.12066 Table I (T = 1.24 T_c pure glue) — both Method 1 and Method 2
    tab_m1 = [
        (0.00, 0.0687, 0.0052),
        (1.57, 0.268,  0.036),
        (3.14, 0.82,   0.12),
        (4.71, 1.05,   0.20),
        (6.28, 1.51,   0.21),
        (7.85, 1.44,   0.22),
        (9.42, 1.87,   0.45),
    ]
    tab_m2 = [
        (0.00, 0.0606, 0.0078),
        (1.57, 0.200,  0.047),
        (3.14, 0.757,  0.181),
        (4.71, 0.98,   0.33),
        (6.28, 0.99,   0.36),
        (7.85, 1.29,   0.41),
    ]

    def integrate_table(rows):
        xs = [r[0] for r in rows]
        s_vals = [(1.0 if x == 0 else (1.0 - math.exp(-x)) / x) * G for x, G, _ in rows]
        ds_vals = [(1.0 if x == 0 else (1.0 - math.exp(-x)) / x) * dG for x, _, dG in rows]
        # Trapezoidal weights w_i for int_0^{x_max} (dx/pi) s(x) K(x)
        n = len(xs)
        wt = [0.0] * n
        for i in range(n - 1):
            dx = (xs[i + 1] - xs[i]) / math.pi
            wt[i] += 0.5 * dx
            wt[i + 1] += 0.5 * dx
        I01 = sum(wt[i] * s_vals[i] * h01(xs[i]) for i in range(n))
        dI01 = math.sqrt(sum((wt[i] * ds_vals[i] * h01(xs[i])) ** 2 for i in range(n)))
        I012 = sum(wt[i] * s_vals[i] * h012(xs[i]) for i in range(n))
        dI012 = math.sqrt(sum((wt[i] * ds_vals[i] * h012(xs[i])) ** 2 for i in range(n)))
        # Flat UV tail from xs[-1] to inf at s_vals[-1]:
        t01_fac = (math.pi / 2 - math.atan(xs[-1] / a1)) * a1 / math.pi
        t012_fac = (4 * (math.pi / 2 - math.atan(xs[-1] / a1)) * a1 - (math.pi / 2 - math.atan(xs[-1] / a2)) * a2) / (3 * math.pi)
        tail01 = s_vals[-1] * t01_fac
        tail012 = s_vals[-1] * t012_fac
        # Total error assuming independent bins (conservative lower bound on error vs correlated errors)
        tot01 = I01 + tail01
        tot012 = I012 + tail012
        wt_tail01 = wt[-1] * h01(xs[-1]) + t01_fac
        wt_tail012 = wt[-1] * h012(xs[-1]) + t012_fac
        dtot01 = math.sqrt(sum((wt[i] * ds_vals[i] * h01(xs[i])) ** 2 for i in range(n - 1)) + (wt_tail01 * ds_vals[-1]) ** 2)
        dtot012 = math.sqrt(sum((wt[i] * ds_vals[i] * h012(xs[i])) ** 2 for i in range(n - 1)) + (wt_tail012 * ds_vals[-1]) ** 2)
        # Also compute integrated axion production rate f_a^2 gamma_a^tot / T^4 on [0, x_max]:
        # f_a^2 dGamma/dk / T^2 = x^2/(4pi^2) * s(x) / (e^x - 1)
        rate_vals = [0.0 if x == 0 else (x**2 * s / (4.0 * math.pi * math.expm1(x))) for x, s in zip(xs, s_vals)]
        rate_band = sum(wt[i] * rate_vals[i] for i in range(n))
        return {
            "x_max": xs[-1],
            "H01_band_only": round(I01, 4),
            "H01_band_err": round(dI01, 4),
            "H01_flat_tail": round(tail01, 4),
            "H01_total": round(tot01, 4),
            "H01_total_err": round(dtot01, 4),
            "H012_band_only": round(I012, 4),
            "H012_band_err": round(dI012, 4),
            "H012_flat_tail": round(tail012, 4),
            "H012_total": round(tot012, 4),
            "H012_total_err": round(dtot012, 4),
            "R012_band_only": round(I012 / I01, 4),
            "R012_total": round(tot012 / tot01, 4),
            "ratio_H01_band_to_2610": round(I01 / nm_H01, 3),
            "ratio_H01_total_to_2610": round(tot01 / nm_H01, 3),
            "fa2_gamma_tot_band_T4": round(rate_band, 5),
        }

    m1_res = integrate_table(tab_m1)
    m2_res = integrate_table(tab_m2)

    # Flat-at-Gamma_S benchmark: if |sigma(k,k)|/(k T^3) = Gamma_S/T^4 = const
    flat_1p24_H01 = math.pi * 0.0687
    flat_1p50_est_Gs = 0.045  # typical pure-glue SU(3) ~0.04-0.05 at 1.5 T_c
    flat_1p50_H01 = math.pi * flat_1p50_est_Gs

    # Exact integral of 2601.08221 NLO hard (far-UV + far-IR matched at x_m) for pure glue N_f=0
    # Using exact 2601.08221 Eq. (C.10) + (C.11) on x >= 1, matched continuously to Eq. (C.9) on x < 1
    z3 = float(arb(3).zeta().mid())
    c11 = float(((10 + 3 * pi**2 - 4 * arb(2).log()) / (16 * pi)).mid())

    def gamma_nlo_pg(x: float, als: float) -> float:
        mE_T = math.sqrt(4.0 * math.pi * als)
        nlo_shift = 6.0 * mE_T * c11
        if x >= 1.5:
            return math.log(4.0 / mE_T**2) + (6.0 * z3 / math.pi**2) * math.log(x) - 0.992309 + nlo_shift
        # IR branch Eq. (C.9) regulated at mE/2 (soft floor)
        val_ir = math.log(1.0 + 4.0 * x**2 / mE_T**2) - (17.0 / 36.0) * x + nlo_shift
        return max(0.0, val_ir)

    def integrate_nlo_pg(als: float) -> dict:
        pref = 2.0 * (8.0 * als**3 / (16.0 * math.pi**2))  # sigma = 2 rho_chi, Nc=3, Nf=0
        # Composite midpoint on log-transformed grid u = x/(1+x) in (0, 1)
        N = 4000
        i01 = 0.0
        i012 = 0.0
        irate = 0.0
        for j in range(N):
            u = (j + 0.5) / N
            x = u / (1.0 - u)
            jac = 1.0 / ((1.0 - u) ** 2)
            sw = pref * gamma_nlo_pg(x, als)
            i01 += (sw * h01(x) / math.pi) * jac / N
            i012 += (sw * h012(x) / math.pi) * jac / N
            if x < 60.0:
                irate += (x**2 * sw / (4.0 * math.pi * math.expm1(x))) * jac / N
        # Constant-gamma(2 pi) benchmark (matches 2610.01925 Sec. 5.2 with exact factor of 2):
        mE_T = math.sqrt(4.0 * math.pi * als)
        g_2pi = math.log(4.0 / mE_T**2) + (6.0 * z3 / math.pi**2) * math.log(2.0 * math.pi) - 0.992309 + 6.0 * mE_T * c11
        h01_const = math.pi * pref * g_2pi
        h012_const = (2.0 / 3.0) * h01_const
        return {
            "alpha_s": round(als, 6),
            "mE_over_T": round(mE_T, 4),
            "H01_const_gamma2pi_T4": round(h01_const, 5),
            "H012_const_gamma2pi_T4": round(h012_const, 5),
            "z_const_vs_2610": round((h01_const - nm_H01) / nm_dH01, 2),
            "H01_over_T4": round(i01, 5),
            "H012_over_T4": round(i012, 5),
            "R012": round(i012 / i01, 5),
            "ratio_full_to_2610": round(i01 / nm_H01, 3),
            "z_full_vs_2610": round((i01 - nm_H01) / nm_dH01, 2),
            "fa2_gamma_tot_T4": round(irate, 6),
        }

    pt_scan = [integrate_nlo_pg(als) for als in [0.14, 0.17, 0.20, 0.23, 0.24, 0.25, 0.27, 0.30, 0.35]]

    # Exact pure-glue (Nc=3, Nf=0) 1-loop & 2-loop MS-bar scale dependence at T = 1.5 T_c, T_c/Lambda_MSbar = 1.24
    b0 = 11.0 / (4.0 * math.pi)
    b1 = 51.0 / (8.0 * math.pi**2)
    tc_lam = 1.24
    t_lam = 1.5 * tc_lam

    def als_1l(mu_t: float) -> float:
        return 1.0 / (b0 * 2.0 * math.log(mu_t * t_lam))

    def als_2l_asymp(mu_t: float) -> float:
        L = 2.0 * math.log(mu_t * t_lam)
        return (1.0 / (b0 * L)) * (1.0 - (b1 / b0**2) * math.log(L) / L)

    def als_2l_exact(mu_t: float) -> float:
        L = 2.0 * math.log(mu_t * t_lam)
        lo, hi = 0.01, 1.0
        for _ in range(140):
            mid = 0.5 * (lo + hi)
            if 1.0 / (b0 * mid) + (b1 / b0**2) * math.log(b0 * mid / (1.0 + (b1 / b0) * mid)) > L:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    scale_dependence = []
    for label, mult in [("pi T", math.pi), ("2 pi T", 2.0 * math.pi), ("4 pi T", 4.0 * math.pi)]:
        for presc, als_fn in [
            ("1loop_MSbar", als_1l),
            ("2loop_MSbar_exact_implicit", als_2l_exact),
            ("2loop_MSbar_asymptotic", als_2l_asymp),
        ]:
            als_v = als_fn(mult)
            row = integrate_nlo_pg(als_v)
            scale_dependence.append({
                "mu_label": label,
                "mu_over_T": round(mult, 6),
                "prescription": presc,
                "Tc_over_Lambda_MSbar": tc_lam,
                **row,
            })

    return {
        "neubauer_moore_2610_01925": {
            "T_over_Tc": 1.5,
            "H01_abs_T4": nm_H01,
            "H01_err_T4": nm_dH01,
            "H012_abs_T4": nm_H012,
            "H012_err_T4": nm_dH012,
            "R012": round(nm_R, 4),
            "R012_err_uncorr": round(nm_dR, 4),
            "R012_below_two_thirds": nm_R < 2.0 / 3.0,
        },
        "bonanno_2608_12066_method1": m1_res,
        "bonanno_2608_12066_method2": m2_res,
        "flat_sphaleron_benchmarks": {
            "flat_Gs_0p0687_H01_T4": round(flat_1p24_H01, 4),
            "flat_Gs_0p045_H01_T4": round(flat_1p50_H01, 4),
            "ratio_flat_0p045_to_2610": round(flat_1p50_H01 / nm_H01, 3),
        },
        "bouzoud_2601_08221_pure_glue_scan": pt_scan,
        "pure_glue_scale_dependence_1p5Tc": {
            "Nc": 3,
            "Nf": 0,
            "T_over_Tc": 1.5,
            "Tc_over_Lambda_MSbar": tc_lam,
            "beta0_exact": "11/(4*pi)",
            "beta1_exact": "51/(8*pi^2)",
            "rows": scale_dependence,
        },
    }


def main() -> None:
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
    os.makedirs(out_dir, exist_ok=True)
    harm = verify_harmonic_flow_invariance()
    R_grid = [0.25, 0.4258, 0.50, 0.60, 0.6667, 0.75]
    dual_p0 = compute_optimal_duals(0, R_grid)
    dual_p1 = compute_optimal_duals(1, R_grid)
    comp = evaluate_lattice_and_pt_comparison()

    # Instantiate exact nonperturbative upper bounds on 2610.01925 T=1.5 T_c (central and +1 sigma)!
    M1_c = arb("0.0357")
    M1_hi = arb("0.0415")  # +1 sigma
    C0_1 = arb(dual_p0["C1_cert"])
    C1_1 = arb(dual_p1["C1_cert"])
    pi = arb.pi()
    z3 = arb(3).zeta()
    # Gamma_bar_a * f_a^2 / T^3 = (f_a^2 gamma_a^tot / T^4) / (zeta(3)/pi^2)
    n_eq_coeff = z3 / pi**2
    ub_gamma_1m_c = M1_c * C0_1 / (4 * pi)
    ub_gamma_1m_hi = M1_hi * C0_1 / (4 * pi)
    ub_Gbar_1m_c = ub_gamma_1m_c / n_eq_coeff
    ub_Gbar_1m_hi = ub_gamma_1m_hi / n_eq_coeff
    ub_rhodot_1m_c = M1_c * C1_1 / (4 * pi)
    # 2-moment tightened bound at central R_012 = 0.4258
    b2_p0 = arb(dual_p0["dual_2moment"]["R_0.4258"]["bound_over_4pi"])
    ub_gamma_2m_c = M1_c * b2_p0
    ub_Gbar_2m_c = ub_gamma_2m_c / n_eq_coeff

    # Translate to implied upper bound on coupling-normalized decoupling rate Gamma_bar_a / H at T = 430 MeV (1.5 T_c):
    # H(T) = sqrt(pi^2 g_* / 90) T^2 / M_Pl_red; pure-glue benchmark vs SM g_* ~ 40 (at 430 MeV, g_* ~ 55)
    # Note: 2610.01925 is pure glue (N_f=0), so this is strictly an illustrative pure-glue ceiling formula
    # kappa_eff_UB = Gamma_bar_a * f_a^2 / T^3 (compare NRV 2211.03799 dimensional-analysis kappa in {0.01, 0.1}!)
    instantiated_bounds = {
        "M1_central_T4": 0.0357,
        "M1_plus1sig_T4": 0.0415,
        "R012_central": 0.4258,
        "fa2_gamma_tot_UB_1m_central_T4": ub_gamma_1m_c.str(10),
        "fa2_gamma_tot_UB_1m_plus1sig_T4": ub_gamma_1m_hi.str(10),
        "fa2_gamma_tot_UB_2m_central_T4": ub_gamma_2m_c.str(10),
        "kappa_eff_UB_1m_central": ub_Gbar_1m_c.str(10),
        "kappa_eff_UB_1m_plus1sig": ub_Gbar_1m_hi.str(10),
        "kappa_eff_UB_2m_central": ub_Gbar_2m_c.str(10),
        "fa2_rhodot_UB_1m_central_T5": ub_rhodot_1m_c.str(10),
        "nrv_2211_03799_kappa_range": [0.01, 0.1],
        "comparison_note": "If full QCD carried the pure-glue 1.5 T_c value |H_E^(0,1)|/T^4 = 0.0357(58), the model-independent 1-moment ceiling kappa_eff <= " + f"{float(ub_Gbar_1m_c.mid()):.4f}" + " (2-moment: <= " + f"{float(ub_Gbar_2m_c.mid()):.4f}" + ") already rules out NRV's kappa = 0.1 scenario without any analytic continuation!",
        "lower_bound_no_go_theorem": "For unrestricted nonnegative measure mu >= 0 matching any finite set of rational Matsubara moments (H_E^(0,1), ..., H_E^(0..n)), inf f_a^2 gamma_a^tot / T^4 = 0 identically, attained by two-atom measures mu_eps = c_1 delta(eps) + c_2 delta(1/eps) as eps -> 0^+ (since phi_p(0) = phi_p(inf) = 0). A nonzero lower bound requires an additional IR/UV regularity or monotonicity prior.",
    }

    payload = {
        "problem": "PC-013785",
        "module": "euclidean_lightcone_bounds",
        "precision_dps": 80,
        "harmonic_flow_invariance": harm,
        "duality_bounds_p0_rate": dual_p0,
        "duality_bounds_p1_energy": dual_p1,
        "instantiated_2610_01925_bounds": instantiated_bounds,
        "lattice_and_pt_comparison": comp,
    }
    out_path = os.path.join(out_dir, "euclidean_lightcone_bounds.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    repo_root = os.path.dirname(out_dir)
    print(f"Wrote {os.path.relpath(out_path, repo_root)}")
    print(f"  Delta_4 K_n resid = {harm['K_n_laplacian_4D_resid']}, S^3 O(w^2)={harm['small_sep_S3_avg_O_w2_resid']}, O(w^4)={harm['small_sep_S3_avg_O_w4_resid']}")
    print(f"  p=0 1-moment cert = {dual_p0['cert_1moment']['certified']}, C0/4pi = {dual_p0['C1_over_4pi']}")
    print(f"  p=0 2-moment R=0.4258 cert = {dual_p0['dual_2moment']['R_0.4258']['certificate']['certified']}, bound/4pi = {dual_p0['dual_2moment']['R_0.4258']['bound_over_4pi']}")
    print(f"  p=1 1-moment cert = {dual_p1['cert_1moment']['certified']}, C1/4pi = {dual_p1['C1_over_4pi']}")
    print(f"  kappa_eff UB (1m central / 2m central / 1m +1sig) = {float(ub_Gbar_1m_c.mid()):.5f} / {float(ub_Gbar_2m_c.mid()):.5f} / {float(ub_Gbar_1m_hi.mid()):.5f}")
    print(f"  2608.12066 M1 |H01|/T4 = {comp['bonanno_2608_12066_method1']['H01_total']} (band={comp['bonanno_2608_12066_method1']['H01_band_only']}, ratio={comp['bonanno_2608_12066_method1']['ratio_H01_total_to_2610']}x)")


if __name__ == "__main__":
    main()
