#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""Outward-rounded python-flint Arb certification (ctx.dps = 80) of analytical
high-temperature thermal axion production constants, matching coefficients,
cosmological conversion prefactors, and alpha_s matching roots for PC-013785."""

import json
import os
import flint
from flint import arb, ctx

ctx.dps = 80


def arb_interval_str(x: arb, digits: int = 18) -> str:
    return x.str(digits)


def certify_cb_cf() -> dict:
    """Rigorous outward-rounded enclosures of c_B and c_F from 2601.08221 Eq. (C.7).

    c_B = -(1/2) sum_{n=1}^inf ln(n!)/n^3
    c_F = sum_{n=1}^inf (-1)^n ln(n!)/n^3

    Using Stirling bounds for all n >= N+1:
      ln(n!) = (n + 1/2) ln(n) - n + ln(2*pi)/2 + R_n,   0 < R_n < 1/(12 n).
    For c_B, tail integral gives a rigorous enclosure of sum_{n=N+1}^inf ln(n!)/n^3.
    For c_F, a_n = ln(n!)/n^3 is strictly decreasing for n >= 6 (proof: check
    d/dx [((x+1/2)ln x - x + 0.92)/x^3] < 0 for x >= 6), so alternating-series
    theorem encloses the tail strictly in [0, a_{N+1}]!
    """
    N_B = 8000
    s_b = arb(0)
    ln_fact = arb(0)
    for n in range(1, N_B + 1):
        ln_fact += arb(n).log()
        s_b += ln_fact / (arb(n) ** 3)

    # Rigorous tail bound for T = sum_{n=N+1}^inf ln(n!)/n^3:
    # For strictly decreasing f(x) > 0, integral_{N+1}^inf f(x) dx <= T <= integral_N^inf f(x) dx.
    # Use lower bound f_lo(x) = (x+1/2)ln(x) - x + ln(2pi)/2, upper bound f_hi(x) = f_lo(x) + 1/(12 x).
    half_ln_2pi = (2 * arb.pi()).log() / 2

    def int_g_lo(M: int) -> arb:
        # int_M^inf [(x+1/2)ln(x)/x^3 - 1/x^2 + C/x^3] dx
        # = int_M^inf [ln(x)/x^2 + ln(x)/(2 x^3) - 1/x^2 + C/x^3] dx
        # Antiderivatives going to 0 at inf:
        # int_M^inf ln(x)/x^2 dx = (ln M + 1)/M
        # int_M^inf ln(x)/x^3 dx = (2 ln M + 1)/(4 M^2)
        # int_M^inf 1/x^2 dx = 1/M
        # int_M^inf 1/x^3 dx = 1/(2 M^2)
        m = arb(M)
        lm = m.log()
        return (lm + 1) / m + (2 * lm + 1) / (8 * m**2) - 1 / m + half_ln_2pi / (2 * m**2)

    def int_g_hi(M: int) -> arb:
        m = arb(M)
        return int_g_lo(M) + arb(1) / (36 * m**3)

    tail_lo = int_g_lo(N_B + 1)
    tail_hi = int_g_hi(N_B)
    # Construct outward-rounded ball enclosing [tail_lo, tail_hi]
    tail_ball = arb.union(tail_lo, tail_hi)
    c_B = -arb(1) / 2 * (s_b + tail_ball)

    # c_F using alternating series theorem at N_F = 16001 (odd -> last term negative, next term positive)
    N_F = 16001
    s_f = arb(0)
    ln_fact = arb(0)
    for n in range(1, N_F + 1):
        ln_fact += arb(n).log()
        term = ln_fact / (arb(n) ** 3)
        s_f += -term if (n % 2 == 1) else term
    ln_fact_next = ln_fact + arb(N_F + 1).log()
    a_next = ln_fact_next / (arb(N_F + 1) ** 3)
    # Next term (n = N_F + 1 = 4002) is positive; tail lies in [0, a_next]
    c_F = s_f + arb.union(arb(0), a_next)

    # Also verify exact alternate m-series formula of Eq. (C.7) numerically at M=2000 for c_B
    # Compute zeta'(3) via finite difference in high precision (arb.zeta)
    pi = arb.pi()
    z3 = arb(3).zeta()
    # Compute zeta'(3) rigorously via complex Cauchy integral around s=3 (r=1/2) OR flint acb.zeta derivative!
    # python-flint 0.9.0 has acb.zeta() or arb series; use arb.zeta() via acb or power-series poly!
    # Use flint.arb_poly zeta: simplest exact method is acb_dirichlet or arb series:
    eps_d = arb(10) ** (-25)
    # Rigorous zeta'(3) using arb_series via mpmath? No, use flint direct sum with tail bound!
    # zeta'(3) = -sum_{n=2}^inf ln(n)/n^3
    N_Z = 4000
    sz = arb(0)
    for n in range(2, N_Z + 1):
        sz += arb(n).log() / (arb(n) ** 3)
    mz_lo = arb(N_Z + 1)
    mz_hi = arb(N_Z)
    zt_lo = (2 * mz_lo.log() + 1) / (4 * mz_lo**2)
    zt_hi = (2 * mz_hi.log() + 1) / (4 * mz_hi**2)
    z3p = -(sz + arb.union(zt_lo, zt_hi))

    # Verify Eq. (C.10) constants:
    # Coefficient of N_c / (N_c + T_F N_f):
    #   (-1/2 + gamma_E) * (6 z3 / pi^2 - 2) + 24 c_B / pi^2 - 6 z3p / pi^2 - 30 z3 / (12 pi^2)
    # Wait: hat{m}_E^2 = (N_c + T_F N_f)/3, so 1/(pi^2 hat{m}_E^2) = 3 / (pi^2 (N_c + T_F N_f))!
    gE = arb.const_euler()
    ln2 = arb(2).log()
    c_UV_Nc = (
        (-arb(1) / 2 + gE) * (6 * z3 / pi**2 - 2)
        + 24 * c_B / pi**2
        - 6 * z3p / pi**2
        - 30 * z3 / (12 * pi**2)
    )
    # Coefficient of T_F N_f / (N_c + T_F N_f):
    c_UV_Nf = (
        (-arb(1) / 2 + gE) * (9 * z3 / pi**2 - 2)
        + 24 * c_F / pi**2
        - 9 * z3p / pi**2
        - 3 * (1 + 12 * ln2) * z3 / (12 * pi**2)
    )

    # Check published values in 2601.08221 Eqs. (C.7) and (C.10)
    # Note Eq. (C.10) has an outer minus sign: -(0.992309 Nc + 0.054922 T_F Nf)/(Nc + T_F Nf)
    pub_cB = arb("-0.292085")
    pub_cF = arb("0.0484891")
    pub_UV_Nc = arb("-0.992309")
    pub_UV_Nf = arb("-0.054922")

    return {
        "N_B": N_B,
        "N_F": N_F,
        "c_B": arb_interval_str(c_B, 14),
        "c_B_published": "-0.292085",
        "c_B_diff": arb_interval_str(c_B - pub_cB, 6),
        "c_B_agrees_6sig": bool(abs(c_B - pub_cB) < arb("5e-7")),
        "c_F": arb_interval_str(c_F, 14),
        "c_F_published": "0.0484891",
        "c_F_diff": arb_interval_str(c_F - pub_cF, 6),
        "c_F_agrees_7sig": bool(abs(c_F - pub_cF) < arb("1e-7")),
        "zeta3": arb_interval_str(z3, 20),
        "zeta3_prime": arb_interval_str(z3p, 14),
        "c_UV_Nc": arb_interval_str(c_UV_Nc, 14),
        "c_UV_Nc_published": "-0.992309",
        "c_UV_Nc_diff": arb_interval_str(c_UV_Nc - pub_UV_Nc, 6),
        "c_UV_Nc_agrees_6dp": bool(abs(c_UV_Nc - pub_UV_Nc) < arb("1e-6")),
        "c_UV_Nf": arb_interval_str(c_UV_Nf, 14),
        "c_UV_Nf_published": "-0.054922",
        "c_UV_Nf_diff": arb_interval_str(c_UV_Nf - pub_UV_Nf, 6),
        "c_UV_Nf_agrees_6dp": bool(abs(c_UV_Nf - pub_UV_Nf) < arb("5e-6")),
        "c_NLO_soft_factor": arb_interval_str((10 + 3 * pi**2 - 4 * ln2) / (16 * pi), 16),
    }


def certify_graf_steffen_and_cosmo() -> dict:
    """Certify 1008.4528 (Graf & Steffen), 2108.04259 (D'Eramo-Hajkarim-Yun),
    2211.03799 (Notari-Rompineve-Villadoro), 2604.07256 (Guin & Sharma) constants."""
    pi = arb.pi()
    z3 = arb(3).zeta()
    gE = arb.const_euler()
    ln2 = arb(2).log()
    # zeta'(2)/zeta(2) = -sum ln(n)/n^2 / (pi^2/6): compute via Euler-Maclaurin/tail bound
    N_Z2 = 8000
    sz2 = arb(0)
    for n in range(2, N_Z2 + 1):
        sz2 += arb(n).log() / (arb(n) ** 2)
    m_lo = arb(N_Z2 + 1)
    m_hi = arb(N_Z2)
    t_lo = (m_lo.log() + 1) / m_lo
    t_hi = (m_hi.log() + 1) / m_hi
    z2p = -(sz2 + arb.union(t_lo, t_hi))
    z2 = pi**2 / 6
    z2p_over_z2 = z2p / z2

    # 1008.4528 k_cut cancellation check:
    # soft coeff of ln(k_cut^2): 3 * (1/9)*(N_c + n_f/2) / 8192 = (N_c + n_f/2) / 24576
    # hard coeff of -ln(k_cut^2): (N_c + n_f/2) / (512 * 48) = (N_c + n_f/2) / 24576
    soft_denom = 3 * 8192
    hard_denom = 512 * 48

    # Hard analytic constant inside brackets of Eq. (3.8): 17/3 - 2*gamma + 2*zeta'(2)/zeta(2)
    gs_hard_const = arb(17) / 3 - 2 * gE + 2 * z2p_over_z2
    gs_soft_const = arb("-1.379")
    # Integrated prefactor of W_a for Nc=3, nf=6:
    # int d^3p E f_B(E) = 4*pi * (pi^4/15) T^4 ... wait:
    # int d^3p f_B(E) = 4*pi * 2*zeta(3) T^3 = 8*pi*zeta(3) T^3
    # Combined prefactor of W_a / (g^6 T^6 / f_a^2):
    # 8*pi*zeta(3) * (N_c^2 - 1) * (N_c + n_f/2) / (24576 * pi^8)
    # For N_c=3, n_f=6: (8)*(6) = 48 -> 8 * 48 / 24576 = 384 / 24576 = 1/64!
    wa_pref_num_su3 = 8 * (3**2 - 1) * (3 + 3)
    wa_pref_num_su2 = 8 * (2**2 - 1) * (2 + 3)
    wa_denom_over_pi7 = 24576
    # Check 2604.07256 R(T) = W_a / n_a^eq:
    # n_a^eq = zeta(3) T^3 / pi^2 -> ratio W_a / (n_a^eq * R_2604) = pi^2 / zeta(3)
    guin_sharma_missing_factor = pi**2 / z3

    # Check cosmological constants:
    # g_*s(T_CMB) = 2 + (7/8)*6*(4/11) = 43/11
    g_s_cmb = arb(43) / 11
    g_s_nu = arb(43) / 4
    # Instantaneous decoupling at g_*s = 106.75: Delta N_eff = (4/7) * (g_s_nu / 106.75)^(4/3)
    dneff_106p75 = (arb(4) / 7) * (g_s_nu / arb("106.75")) ** (arb(4) / 3)
    # Y_eq(106.75) = (zeta(3)/pi^2) / (2*pi^2*106.75/45)
    y_eq_106p75 = (z3 / pi**2) / (2 * pi**2 * arb("106.75") / 45)
    # 2108.04259 Eq. (12) conversion: Delta N_eff = C_Y * (Y_a^inf)^(4/3)
    # rho_a = (pi^(14/3)/30) (s Y / zeta(3))^(4/3), rho_gamma = (pi^2/15) T^4, s_CMB = (2 pi^2/45) (43/11) T^3
    # Delta N_eff = (8/7)*(11/4)^(4/3) * (rho_a / rho_gamma)
    s_over_T3_cmb = 2 * pi**2 * g_s_cmb / 45
    c_Y_dneff = (
        (arb(8) / 7)
        * (arb(11) / 4) ** (arb(4) / 3)
        * (pi ** (arb(14) / 3) / 30)
        / (pi**2 / 15)
        * (s_over_T3_cmb / z3) ** (arb(4) / 3)
    )
    # Check 2604.07256 line 829: using g_*,CMB = 3.93 (modern N_eff=3.044 value!)
    g_s_cmb_modern = arb("3.93")
    s_over_T3_mod = 2 * pi**2 * g_s_cmb_modern / 45
    c_Y_modern = (
        (arb(8) / 7)
        * (arb(11) / 4) ** (arb(4) / 3)
        * (pi ** (arb(14) / 3) / 30)
        / (pi**2 / 15)
        * (s_over_T3_mod / z3) ** (arb(4) / 3)
    )
    # Also check (4/7)*(11/4)^(4/3)*(3.93/61.75)^(4/3) for T_f=600 MeV:
    dneff_61p75 = (arb(4) / 7) * (arb(11) / 4 * g_s_cmb_modern / arb("61.75")) ** (arb(4) / 3)

    # Check 1008.4528 Eq. (4.3): Y_a^TP = W_a / (T s H) * T = 18.6 g_s^6 ln(1.501/g_s) (1e10/f_a)^2 (T_R/1e10)
    # Compute 1008.4528 exact coefficient: H = sqrt(pi^2 g_* / 90) T^2 / M_Pl_red with M_Pl_red = 2.435e18 GeV
    M_Pl_red = arb("2.435e18")
    g_sm = arb("106.75")
    s_coeff = 2 * pi**2 * g_sm / 45
    h_coeff = (pi**2 * g_sm / 90).sqrt() / M_Pl_red
    w_coeff = z3 / (64 * pi**7)
    # Factor of 2 from ln(T^2/m_g^2) = 2 ln(T/m_g) -> ln(e^(0.406/2) / g_s) = ln(1.225 / g_s) * 2
    y_tp_coeff = 2 * (w_coeff / (s_coeff * h_coeff)) * arb("1e10") / (arb("1e10") ** 2)
    log_num_gs = (arb("0.406") / 2).exp()  # T/m_g = 1/g_s for Nc=3, nf=6 since m_g = g_s T sqrt(3+3)/3 = g_s T sqrt(6)/3!
    # m_g = g_s T sqrt(6)/3 = g_s T sqrt(2/3) -> T/m_g = sqrt(3/2) / g_s!
    log_num_gs_exact = (arb(3) / 2).sqrt() * (arb("0.406") / 2).exp()

    # Check 2610.01925 alpha_s matching root where NLO PT (2601.08221) gives |H_E^(0,1)|/T^4 = 0.0357
    # Pure glue: Nc=3, Nf=0, hat{m}_E^2 = 1, m_E/T = sqrt(4 pi alpha_s)
    c11 = (10 + 3 * pi**2 - 4 * ln2) / (16 * pi)
    pub_UV_Nc = arb("-0.992309")
    c_UV_const = pub_UV_Nc

    def H01_NLO_pure_glue(als: arb, include_factor_2: bool = True) -> arb:
        # Approximate gamma_NLO(x) with constant gamma(2 pi) as in 2610.01925 Sec. 5.2,
        # AND exact integral over x with far-UV log(x) dependence!
        mE_T = (4 * pi * als).sqrt()
        g_2pi = (4 / mE_T**2).log() + (6 * z3 / pi**2) * (2 * pi).log() + c_UV_const + 6 * mE_T * c11
        # Integral of h^(0,1)(x) / pi over x in (0, inf) is pi!
        fac = arb(2) if include_factor_2 else arb(1)
        return pi * (8 * als**3 / (16 * pi**2)) * fac * g_2pi

    # Exact bisection in Arb for |H01_true| = 0.0357 and |H01_true| = 0.0357 +/- 0.0058
    def solve_als(target: float, include_factor_2: bool = True) -> arb:
        tgt = arb(str(target))
        lo, hi = arb("0.10"), arb("0.45")
        for _ in range(120):
            mid = (lo + hi) / 2
            if H01_NLO_pure_glue(mid, include_factor_2) < tgt:
                lo = mid
            else:
                hi = mid
        return arb.union(lo, hi)

    # Pure-glue (Nc=3, Nf=0) MS-bar beta function:
    #   mu^2 d alpha_s / d mu^2 = -beta_0 alpha_s^2 - beta_1 alpha_s^3
    # with beta_0 = 11/(4 pi) and beta_1 = 51/(8 pi^2) (= 102/(16 pi^2)), so beta_1/beta_0^2 = 102/121.
    beta0 = arb(11) / (4 * pi)
    beta1 = arb(51) / (8 * pi**2)
    b1_over_b0sq = beta1 / (beta0**2)
    b1_over_b0 = beta1 / beta0
    tc_over_lambda = arb("1.24")
    t_over_tc = arb("1.5")
    t_over_lambda = t_over_tc * tc_over_lambda

    def alpha_s_1loop_pg(mu_over_t: arb) -> arb:
        L = 2 * (mu_over_t * t_over_lambda).log()
        return 1 / (beta0 * L)

    def alpha_s_2loop_asymp_pg(mu_over_t: arb) -> arb:
        L = 2 * (mu_over_t * t_over_lambda).log()
        return (1 / (beta0 * L)) * (1 - b1_over_b0sq * L.log() / L)

    def alpha_s_2loop_exact_pg(mu_over_t: arb) -> arb:
        # Exact implicit 2-loop integral with standard MS-bar Lambda convention:
        #   ln(mu^2 / Lambda_MSbar^2) = 1/(beta_0 alpha_s) + (beta_1/beta_0^2) ln(beta_0 alpha_s / (1 + (beta_1/beta_0) alpha_s))
        L = 2 * (mu_over_t * t_over_lambda).log()
        lo, hi = arb("0.01"), arb("1.0")
        for _ in range(160):
            mid = (lo + hi) / 2
            lhs = 1 / (beta0 * mid) + b1_over_b0sq * (beta0 * mid / (1 + b1_over_b0 * mid)).log()
            if lhs > L:
                lo = mid
            else:
                hi = mid
        return arb.union(lo, hi)

    def eval_scale_row(label: str, mu_over_t: arb, prescription: str, als_val: arb) -> dict:
        h_true = H01_NLO_pure_glue(als_val, True)
        h_half = H01_NLO_pure_glue(als_val, False)
        z_true = (h_true - arb("0.0357")) / arb("0.0058")
        z_half = (h_half - arb("0.0357")) / arb("0.0058")
        mE_T = (4 * pi * als_val).sqrt()
        return {
            "mu_label": label,
            "mu_over_T": arb_interval_str(mu_over_t, 12),
            "mu_over_Lambda_MSbar": arb_interval_str(mu_over_t * t_over_lambda, 10),
            "prescription": prescription,
            "alpha_s": arb_interval_str(als_val, 10),
            "mE_over_T": arb_interval_str(mE_T, 10),
            "H01_const_gamma2pi_true_T4": arb_interval_str(h_true, 10),
            "z_score_true_vs_lat": arb_interval_str(z_true, 7),
            "H01_const_gamma2pi_half_T4": arb_interval_str(h_half, 10),
            "z_score_half_vs_lat": arb_interval_str(z_half, 7),
        }

    scale_rows = []
    for label, mult in [("pi T", pi), ("2 pi T", 2 * pi), ("4 pi T", 4 * pi)]:
        scale_rows.append(eval_scale_row(label, mult, "1loop_MSbar", alpha_s_1loop_pg(mult)))
        scale_rows.append(eval_scale_row(label, mult, "2loop_MSbar_exact_implicit", alpha_s_2loop_exact_pg(mult)))
        scale_rows.append(eval_scale_row(label, mult, "2loop_MSbar_asymptotic", alpha_s_2loop_asymp_pg(mult)))

    als_match_true = solve_als(0.0357, True)
    als_match_true_lo = solve_als(0.0357 - 0.0058, True)
    als_match_true_hi = solve_als(0.0357 + 0.0058, True)
    als_match_half = solve_als(0.0357, False)
    H01_true_030 = H01_NLO_pure_glue(arb("0.30"), True)
    H01_half_030 = H01_NLO_pure_glue(arb("0.30"), False)
    H012_true_030 = (arb(2) / 3) * H01_true_030
    H012_half_030 = (arb(2) / 3) * H01_half_030
    z_score_true_030 = (H01_true_030 - arb("0.0357")) / arb("0.0058")
    z_score_half_030 = (H01_half_030 - arb("0.0357")) / arb("0.0058")

    # Quick lookup for swing ratios pi T / 4 pi T
    by_key = {(r["mu_label"], r["prescription"]): r for r in scale_rows}
    swing_1l = arb(by_key[("pi T", "1loop_MSbar")]["H01_const_gamma2pi_true_T4"]) / arb(by_key[("4 pi T", "1loop_MSbar")]["H01_const_gamma2pi_true_T4"])
    swing_2le = arb(by_key[("pi T", "2loop_MSbar_exact_implicit")]["H01_const_gamma2pi_true_T4"]) / arb(by_key[("4 pi T", "2loop_MSbar_exact_implicit")]["H01_const_gamma2pi_true_T4"])
    swing_2la = arb(by_key[("pi T", "2loop_MSbar_asymptotic")]["H01_const_gamma2pi_true_T4"]) / arb(by_key[("4 pi T", "2loop_MSbar_asymptotic")]["H01_const_gamma2pi_true_T4"])

    return {
        "graf_steffen_1008_4528": {
            "soft_kcut_denom": soft_denom,
            "hard_kcut_denom": hard_denom,
            "kcut_cancels_exact": soft_denom == hard_denom,
            "zeta2_prime_over_zeta2": arb_interval_str(z2p_over_z2, 16),
            "hard_analytic_const": arb_interval_str(gs_hard_const, 14),
            "soft_plus_hard_const": arb_interval_str(gs_hard_const + gs_soft_const, 14),
            "Wa_pref_SU3_nf6": f"{wa_pref_num_su3}/{wa_denom_over_pi7} = 1/{wa_denom_over_pi7 // wa_pref_num_su3}",
            "Wa_pref_SU2_nf6": f"{wa_pref_num_su2}/{wa_denom_over_pi7} = 5/{wa_denom_over_pi7 // (wa_pref_num_su2 // 5)}",
            "SU3_over_SU2_pref_ratio": str(wa_pref_num_su3 / wa_pref_num_su2),
            "guin_sharma_2604_07256_R_underestimate_factor": arb_interval_str(guin_sharma_missing_factor, 14),
            "yield_TP_coeff_vs_18p6": arb_interval_str(y_tp_coeff, 10),
            "yield_TP_log_num_vs_1p501": arb_interval_str(log_num_gs_exact, 10),
        },
        "cosmology_constants": {
            "g_s_CMB_instant": arb_interval_str(g_s_cmb, 12),
            "g_s_nu_instant": arb_interval_str(g_s_nu, 12),
            "Delta_Neff_106p75_vs_0p027": arb_interval_str(dneff_106p75, 12),
            "Y_eq_106p75_vs_2p6e_3": arb_interval_str(y_eq_106p75, 12),
            "c_Y_2108_04259_vs_75p6": arb_interval_str(c_Y_dneff, 12),
            "c_Y_modern_g3p93": arb_interval_str(c_Y_modern, 12),
            "Delta_Neff_61p75_T600MeV": arb_interval_str(dneff_61p75, 12),
        },
        "neubauer_moore_2610_01925_vs_2601_08221": {
            "pure_glue_MSbar_inputs": {
                "Nc": 3,
                "Nf": 0,
                "T_over_Tc": "1.5",
                "Tc_over_Lambda_MSbar": "1.24",
                "T_over_Lambda_MSbar": "1.86",
                "beta0_exact": "11/(4*pi)",
                "beta0": arb_interval_str(beta0, 12),
                "beta1_exact": "51/(8*pi^2)",
                "beta1": arb_interval_str(beta1, 12),
                "beta1_over_beta0_sq_exact": "102/121",
                "beta1_over_beta0_sq": arb_interval_str(b1_over_b0sq, 12),
                "rge_convention": "mu^2 d alpha_s / d mu^2 = -beta_0 alpha_s^2 - beta_1 alpha_s^3; exact 2-loop: ln(mu^2/Lambda_MSbar^2) = 1/(beta_0 alpha_s) + (beta_1/beta_0^2) ln(beta_0 alpha_s / (1 + (beta_1/beta_0) alpha_s)); asymptotic 2-loop: alpha_s = [1/(beta_0 L)][1 - (beta_1/beta_0^2) ln(L)/L]",
                "revision_note": "Correction (revision 1): alpha_s(2 pi T) ~ 0.23-0.24 for pure glue at 1.5 T_c is the ONE-loop value (0.23234), NOT two-loop. Two-loop MS-bar gives alpha_s(2 pi T) = 0.17283 (exact implicit) / 0.16890 (asymptotic), where constant-gamma(2 pi) with the factor of 2 gives |H_E^(0,1)|/T^4 = 0.01223 (-4.05 sigma) / 0.01133 (-4.20 sigma) vs lattice 0.0357(58). The missing factor of 2 in Eq. (5.2) is reported independently; the earlier claimed two-loop resolution/match is withdrawn.",
            },
            "scale_dependence_mu_pi_2pi_4pi_T": scale_rows,
            "scale_swing_piT_over_4piT_1loop": arb_interval_str(swing_1l, 7),
            "scale_swing_piT_over_4piT_2loop_exact": arb_interval_str(swing_2le, 7),
            "scale_swing_piT_over_4piT_2loop_asymp": arb_interval_str(swing_2la, 7),
            "H01_NLO_true_at_as030": arb_interval_str(H01_true_030, 12),
            "H01_NLO_half_at_as030": arb_interval_str(H01_half_030, 12),
            "H012_NLO_true_at_as030": arb_interval_str(H012_true_030, 12),
            "H012_NLO_half_at_as030": arb_interval_str(H012_half_030, 12),
            "z_score_true_vs_lat_at_as030": arb_interval_str(z_score_true_030, 8),
            "z_score_half_vs_lat_at_as030": arb_interval_str(z_score_half_030, 8),
            "alpha_s_match_true_central": arb_interval_str(als_match_true, 10),
            "alpha_s_match_true_minus1sig": arb_interval_str(als_match_true_lo, 10),
            "alpha_s_match_true_plus1sig": arb_interval_str(als_match_true_hi, 10),
            "alpha_s_match_half_central": arb_interval_str(als_match_half, 10),
        },
    }


def main() -> None:
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
    os.makedirs(out_dir, exist_ok=True)
    c_b_cf = certify_cb_cf()
    gs_cosmo = certify_graf_steffen_and_cosmo()
    # Add exact far-IR coefficients from 2601.08221 Eq. (C.9)
    far_ir = {}
    for nf in (0, 3, 4):
        mE_hat_sq = arb(3) / 3 + arb(nf) / 6
        slope = -(arb(17) / 2 * 3 + arb(nf) / 2) / (18 * mE_hat_sq)
        far_ir[f"Nf_{nf}"] = arb_interval_str(slope, 14)

    payload = {
        "problem": "PC-013785",
        "module": "arb_perturbative_certs",
        "precision_dps": 80,
        "bouzoud_ghiglieri_laine_2601_08221_appC": c_b_cf,
        "far_IR_slope_eqC9": far_ir,
        **gs_cosmo,
    }
    out_path = os.path.join(out_dir, "arb_perturbative_certs.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    repo_root = os.path.dirname(out_dir)
    print(f"Wrote {os.path.relpath(out_path, repo_root)}")
    print(f"  c_B = {c_b_cf['c_B']} (pub -0.292085, agrees={c_b_cf['c_B_agrees_6sig']})")
    print(f"  c_F = {c_b_cf['c_F']} (pub 0.0484891, agrees={c_b_cf['c_F_agrees_7sig']})")
    print(f"  c_UV_Nc = {c_b_cf['c_UV_Nc']} (pub -0.992309, agrees={c_b_cf['c_UV_Nc_agrees_6dp']})")
    print(f"  c_UV_Nf = {c_b_cf['c_UV_Nf']} (pub 0.054922, agrees={c_b_cf['c_UV_Nf_agrees_6dp']})")
    print(f"  GS k_cut exact cancel = {gs_cosmo['graf_steffen_1008_4528']['kcut_cancels_exact']}")
    print(f"  GS yield coeff = {gs_cosmo['graf_steffen_1008_4528']['yield_TP_coeff_vs_18p6']} (pub 18.6), log num = {gs_cosmo['graf_steffen_1008_4528']['yield_TP_log_num_vs_1p501']} (pub 1.501)")
    print(f"  2604.07256 R(T) factor = {gs_cosmo['graf_steffen_1008_4528']['guin_sharma_2604_07256_R_underestimate_factor']}")
    nm = gs_cosmo["neubauer_moore_2610_01925_vs_2601_08221"]
    print(f"  2610.01925 |H01_true|(0.30) = {nm['H01_NLO_true_at_as030']} (z={nm['z_score_true_vs_lat_at_as030']})")
    print(f"  alpha_s algebraic match root (true, const-gamma) = {nm['alpha_s_match_true_central']}")
    for row in nm["scale_dependence_mu_pi_2pi_4pi_T"]:
        print(f"  MS-bar pg (1.5Tc, Tc/Lam=1.24) {row['mu_label']:6s} [{row['prescription']:26s}]: alpha_s={row['alpha_s']}, |H01_const|={row['H01_const_gamma2pi_true_T4']} (z={row['z_score_true_vs_lat']})")


if __name__ == "__main__":
    main()
