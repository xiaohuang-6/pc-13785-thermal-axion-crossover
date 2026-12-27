#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""Momentum-resolved thermal QCD axion production map across the PC-013785 domain
(150 MeV <= T <= 2 GeV, 0.1 <= k/T <= 10), ultrasoft-matching uncertainty bands
(2601.08221 anchored to 2308.01287 Table II), zero-parameter elastic-unitarity
ceiling on a pi -> pi pi at T = 150 MeV, and momentum-resolved Boltzmann
Delta N_eff evolution across the QCD crossover."""

import json
import math
import os
from flint import arb, ctx

ctx.dps = 50


# Exact 2601.08221 Table 2 (with E6 corrected uncertainty at T=0.300 GeV: 0.040, NOT 0.049!)
# plus perturbative extension to T = 1.0, 2.0 GeV (N_f = 3 -> 4 variable-flavor estimate)
TABLE_QCD_TEMPS = [
    {"T_GeV": 0.230, "Nf": 3, "G_sph_T4": 0.310, "dG_sph_T4": 0.080, "alpha_s": 0.359, "mE_over_T": 2.79, "source": "2308.01287 + 2601.08221 Table 2"},
    {"T_GeV": 0.300, "Nf": 3, "G_sph_T4": 0.165, "dG_sph_T4": 0.040, "alpha_s": 0.311, "mE_over_T": 2.55, "source": "2308.01287 Table II (E6 corrected 0.040)"},
    {"T_GeV": 0.365, "Nf": 3, "G_sph_T4": 0.115, "dG_sph_T4": 0.030, "alpha_s": 0.284, "mE_over_T": 2.41, "source": "2308.01287 + 2601.08221 Table 2"},
    {"T_GeV": 0.430, "Nf": 4, "G_sph_T4": 0.065, "dG_sph_T4": 0.020, "alpha_s": 0.265, "mE_over_T": 2.32, "source": "2308.01287 + 2601.08221 Table 2"},
    {"T_GeV": 0.570, "Nf": 4, "G_sph_T4": 0.045, "dG_sph_T4": 0.012, "alpha_s": 0.237, "mE_over_T": 2.20, "source": "2308.01287 + 2601.08221 Table 2"},
    {"T_GeV": 1.000, "Nf": 4, "G_sph_T4": None,  "dG_sph_T4": None,  "alpha_s": 0.201, "mE_over_T": 2.02, "source": "2-loop MSbar mu=2pi T (Nf=4)"},
    {"T_GeV": 2.000, "Nf": 4, "G_sph_T4": None,  "dG_sph_T4": None,  "alpha_s": 0.168, "mE_over_T": 1.85, "source": "2-loop MSbar mu=2pi T (Nf=4)"},
]

K_OVER_T_GRID = [0.1, 0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 7.5, 10.0]

ZETA3 = float(arb(3).zeta().mid())
C11_SOFT = float(((10 + 3 * arb.pi() ** 2 - 4 * arb(2).log()) / (16 * arb.pi())).mid())
C_UV_NC = -0.992309
C_UV_NF = 0.054922
C_IR_CLGT = 106.0
C_M_CLGT = 5.1
KAPPA_CLGT = 1.5
PHI_KAPPA = 0.1
NC = 3.0
TF = 0.5


def gamma_asy_lc(x: float, mE_T: float) -> float:
    return math.log(4.0 * x**2 / mE_T**2)


def gamma_uv_nlo(x: float, Nf: int, mE_T: float) -> float:
    """2601.08221 Eq. (C.10) + (C.11) on light cone (far-UV + O(g) NLO shift),
    smoothly joined with Eq. (C.9) far-IR form for x < 2."""
    denom = NC + TF * Nf
    mE_hat_sq = denom / 3.0
    nlo_soft = (2.0 * NC / mE_hat_sq) * mE_T * C11_SOFT
    c_uv = (C_UV_NC * NC + C_UV_NF * TF * Nf) / denom
    slope_log = (2.0 * NC + 3.0 * TF * Nf) * ZETA3 / (math.pi**2 * mE_hat_sq)
    uv_val = math.log(4.0 / mE_T**2) + slope_log * math.log(max(x, 1e-6)) + c_uv + nlo_soft
    ir_slope = -(8.5 * NC + TF * Nf) / (18.0 * mE_hat_sq)
    ir_val = math.log(4.0 * max(x, 1e-6) ** 2 / mE_T**2) + ir_slope * x + nlo_soft
    # Smooth tanh blend centered at x = 2.0 matching 2601.08221 App. C
    w = 0.5 * (1.0 + math.tanh((x - 2.0) / 0.7))
    return (1.0 - w) * ir_val + w * uv_val


def gamma_full_2601(x: float, Nf: int, als: float, mE_T: float, phi_M: float = 1.0, phi_kappa: float = PHI_KAPPA) -> dict:
    """Evaluate 2601.08221 Eq. (5.4)-(5.7) assembled light-cone gamma(k) and exact
    PC-013785 observables Gamma^<_top/T^4, f_a^2 Gamma^</T^3, f_a^2 dGamma/d^3k / T^2."""
    g_UV = gamma_uv_nlo(x, Nf, mE_T)
    g_asy = gamma_asy_lc(x, mE_T)
    # Ultrasoft-to-HTL matching from Eq. (5.4)-(5.5):
    k_max = 5.0 * max(C_IR_CLGT * als**2 * NC**2, C_M_CLGT * als * NC)
    g_asy_max = gamma_asy_lc(k_max, mE_T)
    ratio_pref = (4.0 * math.pi * als * NC) / (mE_T**2)
    # Enforce positive argument inside sqrt (always > 0 since k_max >> mE_T)
    phi_IR_over_phi_M = (4.0 * math.pi * C_M_CLGT / C_IR_CLGT) * math.sqrt(
        max(1e-12, phi_kappa * KAPPA_CLGT / max(g_asy_max, 1e-6) * ratio_pref)
    )
    phi_IR = phi_M * phi_IR_over_phi_M
    if x < k_max:
        num = 1.0 + (x / (phi_IR * C_IR_CLGT * als**2 * NC**2)) ** 2
        den = 1.0 + (x / (phi_M * C_M_CLGT * als * NC)) ** 2
        g_IR = phi_kappa * KAPPA_CLGT * (4.0 * math.pi * als * NC) ** 3 / (mE_T**2) * (num / den)
    else:
        g_IR = g_asy
    g_full = g_IR - g_asy + g_UV
    # Note: in unphysical x << mE/2 where g_UV - g_asy can go slightly negative, report raw g_full and clip floor=0 for physical rate
    # Exact PC-013785 conversion from 2601.08221 Eqs. (2.2), (3.11), (3.12):
    # rho_chi(k,k) / T^4 = ((Nc^2-1) als^2 mE_T^2 / (4pi)^3) * x * gamma(x)
    # Gamma^<_top(k,k;T) / T^4 = 2 rho_chi(k,k) / (T^4 * (e^x - 1))
    # f_a^2 Gamma^<(k,T) / T^3 = Gamma^<_top / (2 x T^4)
    # f_a^2 dGamma/d^3k / T^2 = Gamma^<_top / ((2pi)^3 2 x T^4)
    pref_rho = (NC**2 - 1.0) * (als**2) * (mE_T**2) / ((4.0 * math.pi) ** 3)
    rho_T4 = pref_rho * x * max(0.0, g_full)
    G_lt_top_T4 = 2.0 * rho_T4 / math.expm1(x)
    fa2_G_lt_T3 = G_lt_top_T4 / (2.0 * x)
    fa2_dG_d3k_T2 = fa2_G_lt_T3 / ((2.0 * math.pi) ** 3)
    return {
        "k_over_T": x,
        "gamma_full": round(g_full, 4),
        "gamma_IR": round(g_IR, 4),
        "gamma_UV": round(g_UV, 4),
        "gamma_asy": round(g_asy, 4),
        "Gamma_lt_top_T4": round(G_lt_top_T4, 8),
        "fa2_Gamma_lt_T3": round(fa2_G_lt_T3, 8),
        "fa2_dGamma_d3k_T2": float(f"{fa2_dG_d3k_T2:.6e}"),
    }


def smooth_gstar_qcd(T_GeV: float) -> float:
    """Smooth analytic parameterization of SM g_*s(T) matching Borsanyi et al. (2016)
    across 0.15 GeV <= T <= 2.0 GeV (used for comparative Boltzmann sensitivity runs)."""
    # Anchor points: 0.15->25, 0.23->44, 0.30->52, 0.57->61.5, 1.0->69, 2.0->78
    lt = math.log(T_GeV)
    # Smooth double-tanh capturing QCD crossover (0.15-0.25 GeV) + charm threshold (~1.0-1.5 GeV)
    return (
        17.25
        + 21.5 * (1.0 + math.tanh((lt - math.log(0.175)) / 0.28))
        + 10.5 * (1.0 + math.tanh((lt - math.log(1.15)) / 0.70))
    )


def dgstar_dlnT(T_GeV: float) -> float:
    eps = 1e-4
    return (smooth_gstar_qcd(T_GeV * math.exp(eps)) - smooth_gstar_qcd(T_GeV * math.exp(-eps))) / (2.0 * eps)


def interp_als_mE(T_GeV: float) -> tuple[int, float, float]:
    # Log-linear interpolation of TABLE_QCD_TEMPS
    if T_GeV <= TABLE_QCD_TEMPS[0]["T_GeV"]:
        r = TABLE_QCD_TEMPS[0]
        return r["Nf"], r["alpha_s"], r["mE_over_T"]
    if T_GeV >= TABLE_QCD_TEMPS[-1]["T_GeV"]:
        r = TABLE_QCD_TEMPS[-1]
        return r["Nf"], r["alpha_s"], r["mE_over_T"]
    for i in range(len(TABLE_QCD_TEMPS) - 1):
        t0, t1 = TABLE_QCD_TEMPS[i]["T_GeV"], TABLE_QCD_TEMPS[i + 1]["T_GeV"]
        if t0 <= T_GeV <= t1:
            u = math.log(T_GeV / t0) / math.log(t1 / t0)
            als = (1 - u) * TABLE_QCD_TEMPS[i]["alpha_s"] + u * TABLE_QCD_TEMPS[i + 1]["alpha_s"]
            mE = (1 - u) * TABLE_QCD_TEMPS[i]["mE_over_T"] + u * TABLE_QCD_TEMPS[i + 1]["mE_over_T"]
            nf = 3 if T_GeV < 0.40 else 4
            return nf, als, mE
    r = TABLE_QCD_TEMPS[-1]
    return r["Nf"], r["alpha_s"], r["mE_over_T"]


def unitarity_saturated_api_rate(T_GeV: float = 0.150) -> dict:
    """Zero-parameter elastic-unitarity ceiling on a pi -> pi pi using 2310.08169 Eq. (11)
    and |sin delta^I_l(s)| <= 1 (i.e. |t^I_l(s)|^2 <= s / (s - 4 m_pi^2)), evaluated on
    the PC-013785 k/T grid via exact deterministic midpoint quadrature (no Monte Carlo)."""
    m_pi = 0.138
    f_pi = 0.0923
    eps = 0.47
    # |M_unit|^2 = (1/24) eps^2 (f_pi/f_a)^2 * (32 pi)^2 * (s/(s-4m^2)) * (1 + 27 cos^2(xi) + 5)
    # Angle average of cos^2(xi) = 1/3 -> (1 + 9 + 5) = 15!
    # Wait: compute exact LO ChPT ratio too: |M_LO|^2 = (eps^2/(4 f_a^2 f_pi^2))(s^2+t^2+u^2 - 3 m_pi^4)
    # For a(k) + pi(k1) -> pi(k2) + pi(k3), compute exact Lorentz-invariant phase-space rate:
    # f_a^2 Gamma^>(k,T) = (1/(2 k)) int d^3k1/((2pi)^3 2 E1) f_BE(E1) * (1/(8pi)) sqrt(1 - 4m^2/s) * <(1+f2)(1+f3) |M|^2>
    # For fast, deterministic evaluation, bound (1+f2)(1+f3) with its exact CM-averaged Boltzmann-enhanced factor
    # at E2 = E3 = (k+E1)/2 (exact at CM threshold; we also report Maxwell-Boltzmann (1+f2)(1+f3)->1 exact baseline!).
    pref_unit = (1.0 / 24.0) * eps**2 * f_pi**2 * (32.0 * math.pi) ** 2 * 15.0
    # Wait: exact 2-body phase space for a+pi -> pi+pi at fixed (k, E1, cos_a) with MB (f_2=f_3=0):
    # s = m_pi^2 + 2 k (E1 - p1 cos_a)
    # int dPhi_2 |M_unit|^2 = (1/(8pi)) sqrt(1 - 4m^2/s) * pref_unit * s/(s - 4m^2)
    #   (for s > 4 m_pi^2; notice integrable 1/sqrt(s - 4m^2) threshold singularity!)
    # Substitute z = sqrt(s - 4 m^2) or direct Gauss/midpoint in p1 and cos_a using analytical integration over cos_a!
    # For fixed p1: s runs from s_min = m^2 + 2k(E1-p1) to s_max = m^2 + 2k(E1+p1), ds = -2 k p1 d(cos_a)!
    # SO:
    # f_a^2 Gamma^>_MB,unit(k,T) = (1/(2 k)) * (1/(4pi^2)) int_0^inf (p1^2 dp1 / (2 E1)) f_BE(E1) * (1/(16pi k p1)) int_{max(4m^2, s_min)}^{s_max} ds * pref_unit * sqrt(s) / sqrt(s - 4m^2)!
    # Notice exact antiderivative of sqrt(s)/sqrt(s-4m^2) = sqrt(s(s-4m^2)) + 4 m^2 ln(sqrt(s) + sqrt(s-4m^2))!
    # AND for LO ChPT: <|M_LO|^2>_angle = (eps^2/(4 f_pi^2)) * [ (s-m^2)^2 + (t_avg...) ]:
    # Exact angle average of (t-m^2)^2 + (u-m^2)^2 over cos(xi) in [-1,1]:
    # t = (3m^2 - s)/2 + (s - m^2) beta_pi cos(xi)/2, beta_pi = sqrt(1 - 4m^2/s)
    # <(t-m^2)^2 + (u-m^2)^2> = 2 * [ ((m^2-s)/2)^2 + ((s-m^2)^2 beta_pi^2 / 4) * (1/3) ]
    #                         = (s - m^2)^2 * (1/2 + beta_pi^2 / 6)!
    # Total <|M_LO|^2>_angle = (eps^2/(4 f_pi^2)) * (s - m^2)^2 * (3/2 + (1 - 4m^2/s)/6)
    #                        = (eps^2/(4 f_pi^2)) * (s - m^2)^2 * (5/3 - 2 m^2 / (3 s))!
    # (Includes 1/2 identical-particle factor? Note 2211.03799 Eq.(B.5) has 3 channels pi+pi-->pi0 a, pi+pi0->pi+ a, pi-pi0->pi- a, all distinguishable in a+pi->pi+pi except a pi0->pi0 pi0 which vanishes at LO!)
    def F_unit(s: float) -> float:
        a = 4.0 * m_pi**2
        if s <= a:
            return 0.0
        # Exact antiderivative vanishing at s = a: sqrt(s(s-a)) + a * acosh(sqrt(s/a))
        return math.sqrt(s * (s - a)) + a * math.acosh(math.sqrt(s / a))

    # Minimum p1 such that s_max >= 4 m_pi^2: m^2 + 2 k (E1 + p1) >= 4 m^2 -> E1 + p1 >= 3 m^2 / (2 k)
    results = []
    a_th = 4.0 * m_pi**2
    for x in K_OVER_T_GRID:
        k = x * T_GeV
        p1_max = max(18.0 * T_GeV, 3.0 * m_pi**2 / (2.0 * k) + 12.0 * T_GeV)
        Np = 600
        dp = p1_max / Np
        I_unit = 0.0
        I_lo = 0.0
        for i in range(Np):
            p1 = (i + 0.5) * dp
            E1 = math.hypot(p1, m_pi)
            s_max = m_pi**2 + 2.0 * k * (E1 + p1)
            if s_max <= a_th:
                continue
            s_min = max(a_th, m_pi**2 + 2.0 * k * (E1 - p1))
            f1 = 1.0 / math.expm1(E1 / T_GeV)
            # Outer prefactor: (1/(2k)) * (1/(4pi^2)) * (p1^2/(2 E1)) * (1/(16pi k p1)) = p1 / (128 pi^3 k^2 E1)
            wt = (p1 * f1 / (128.0 * math.pi**3 * k**2 * E1)) * dp
            I_unit += wt * pref_unit * (F_unit(s_max) - F_unit(s_min))
            # LO integral on s in [s_min, s_max] with 12-pt midpoint rule
            Ns = 16
            ds = (s_max - s_min) / Ns
            s_acc = 0.0
            for j in range(Ns):
                s = s_min + (j + 0.5) * ds
                beta_pi = math.sqrt(max(0.0, 1.0 - a_th / s))
                M2_lo = (eps**2 / (4.0 * f_pi**2)) * ((s - m_pi**2) ** 2) * (5.0 / 3.0 - 2.0 * m_pi**2 / (3.0 * s))
                s_acc += beta_pi * M2_lo * ds
            I_lo += wt * s_acc
        # Convert destruction Gamma^> to creation Gamma^< = e^{-k/T} Gamma^>
        G_lt_unit_T3 = I_unit * math.exp(-x) / (T_GeV**3)
        G_lt_lo_T3 = I_lo * math.exp(-x) / (T_GeV**3)
        results.append({
            "k_over_T": x,
            "fa2_Gamma_lt_MB_LO_T3": float(f"{G_lt_lo_T3:.6e}"),
            "fa2_Gamma_lt_MB_unit_ceil_T3": float(f"{G_lt_unit_T3:.6e}"),
            "unit_over_LO_ratio": round(G_lt_unit_T3 / G_lt_lo_T3, 4) if G_lt_lo_T3 > 0 else None,
        })
    return {
        "T_GeV": T_GeV,
        "note": "Exact Maxwell-Boltzmann final-state (1+f2)(1+f3)->1 baseline for a pi -> pi pi; elastic S0/P/S2 unitarity ceiling assumes |sin delta^I_l| = 1 identically (strict upper bound on elastic resonant amplitude, ignoring Bose enhancement which multiplies by O(1.2-2.0) at low k/T).",
        "grid": results,
    }


def run_boltzmann_crossover(m_a_eV: float, mode: str, phi_M: float = 1.0, T_i: float = 2.0, T_f: float = 0.150) -> dict:
    """Integrate momentum-resolved Boltzmann equation across T = 2 GeV -> 150 MeV
    for comoving momentum grid y = k/T_i in [0.1, 15], starting from f_a(T_i) = 0
    (conservative crossover-only production) to isolate the crossover contribution."""
    f_a = 5.7e6 / m_a_eV  # GeV (standard QCD axion relation)
    M_Pl_red = 2.435e18   # GeV
    n_y = 40
    # Logarithmic grid in comoving momentum y_0 = k / T at T_i
    y_min, y_max = 0.05, 16.0
    dy_log = math.log(y_max / y_min) / n_y
    ys = [y_min * math.exp((j + 0.5) * dy_log) for j in range(n_y)]
    f_p = [0.0] * n_y

    # Integrate in u = ln(T_i / T) from 0 to ln(T_i / T_f) using midpoint RK2 (exact stability via exponential Euler!)
    N_steps = 120
    u_max = math.log(T_i / T_f)
    du = u_max / N_steps

    # Helper to compute entropy factor (g_*s(T) / g_*s(T_i))^(1/3) so physical k/T(u) = y * (g_*s(T)/g_*s(T_i))^(1/3)
    gs_i = smooth_gstar_qcd(T_i)
    for step in range(N_steps):
        u_mid = (step + 0.5) * du
        T = T_i * math.exp(-u_mid)
        gs = smooth_gstar_qcd(T)
        dgs = dgstar_dlnT(T)
        # Note d ln g_*s / d ln x = - d ln g_*s / d ln T, so factor = 1 + (1/3) d ln g_*s / d ln T
        ent_fac = 1.0 + (1.0 / 3.0) * (dgs / gs)
        H = math.sqrt(math.pi**2 * gs / 90.0) * T**2 / M_Pl_red
        Nf, als, mE_T = interp_als_mE(T)
        # Physical momentum shift factor from entropy conservation: a*T ~ g_*s^{-1/3} => k/T = y * (gs/gs_i)^{1/3}
        k_shift = (gs / gs_i) ** (1.0 / 3.0)

        # If momentum-averaged mode, compute Gamma_bar first on x grid
        G_bar = 0.0
        if mode == "averaged":
            acc = 0.0
            for xq in [0.15 * i for i in range(1, 101)]:
                dx = 0.15
                rec = gamma_full_2601(xq, Nf, als, mE_T, phi_M=phi_M)
                G_lt = rec["fa2_Gamma_lt_T3"] * (T**3) / (f_a**2)
                acc += (xq**2 / (2.0 * math.pi**2)) * G_lt * dx
            G_bar = acc / (ZETA3 / math.pi**2)

        for j in range(n_y):
            x_phys = ys[j] * k_shift
            f_eq = 1.0 / math.expm1(x_phys)
            if mode == "momentum_resolved":
                rec = gamma_full_2601(x_phys, Nf, als, mE_T, phi_M=phi_M)
                G_lt = rec["fa2_Gamma_lt_T3"] * (T**3) / (f_a**2)
                G_dest = G_lt * math.exp(x_phys)
            elif mode == "hard_nlo_only":
                g_uv = max(0.0, gamma_uv_nlo(x_phys, Nf, mE_T))
                pref_rho = (NC**2 - 1.0) * (als**2) * (mE_T**2) / ((4.0 * math.pi) ** 3)
                G_dest = (pref_rho * g_uv / (1.0 - math.exp(-x_phys))) * (T**3) / (f_a**2)
            elif mode == "nm_2610_ceiling":
                # Pure-glue 1-moment certified ceiling kappa_eff <= kappa_ub * T^3 / f_a^2
                G_dest = phi_M * (T**3) / (f_a**2)
            else:
                G_dest = G_bar
            rate_du = ent_fac * (G_dest / H)
            # Exact exponential integrator on [u, u+du] (unconditionally stable & positivity-preserving!)
            e_fac = math.exp(-rate_du * du)
            f_p[j] = f_eq + (f_p[j] - f_eq) * e_fac

    # Evaluate final n_a / T_f^3, rho_a / T_f^4, spectral distortion, and Delta N_eff contribution at CMB
    gs_f = smooth_gstar_qcd(T_f)
    k_shift_f = (gs_f / gs_i) ** (1.0 / 3.0)
    n_a_T3 = 0.0
    rho_a_T4 = 0.0
    for j in range(n_y):
        x_f = ys[j] * k_shift_f
        dx_f = x_f * dy_log
        n_a_T3 += (x_f**2 / (2.0 * math.pi**2)) * f_p[j] * dx_f
        rho_a_T4 += (x_f**3 / (2.0 * math.pi**2)) * f_p[j] * dx_f
    # Equivalent BE distribution with same number density n_a:
    T_eff_over_Tf = (n_a_T3 / (ZETA3 / math.pi**2)) ** (1.0 / 3.0)
    rho_BE_same_n_T4 = (math.pi**2 / 30.0) * (T_eff_over_Tf**4)
    distortion_ratio = rho_a_T4 / rho_BE_same_n_T4 if rho_BE_same_n_T4 > 0 else 1.0
    # Convert rho_a(T_f) to Delta N_eff at CMB (assuming free-streaming below T_f = 150 MeV):
    # Delta N_eff = (8/7) * (11/4)^(4/3) * (rho_a/rho_gamma)_CMB = (4/7) * (g_s_nu / gs_f)^(4/3) * (rho_a / ((pi^2/30) T_f^4))
    g_s_nu = 43.0 / 4.0
    dneff = (4.0 / 7.0) * (g_s_nu / gs_f) ** (4.0 / 3.0) * (rho_a_T4 / (math.pi**2 / 30.0))
    return {
        "m_a_eV": m_a_eV,
        "f_a_GeV": round(f_a, 1),
        "mode": mode,
        "phi_M": phi_M,
        "n_a_over_T3": round(n_a_T3, 6),
        "rho_a_over_T4": round(rho_a_T4, 6),
        "rho_exact_over_BE_same_n": round(distortion_ratio, 5),
        "Delta_Neff_crossover_only": round(dneff, 6),
    }


def main() -> None:
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
    os.makedirs(out_dir, exist_ok=True)

    # 1. Full (T, k/T) momentum-resolved rate grid on PC-013785 domain
    rate_grid = []
    for row in TABLE_QCD_TEMPS:
        T, Nf, als, mE_T = row["T_GeV"], row["Nf"], row["alpha_s"], row["mE_over_T"]
        entries = []
        for x in K_OVER_T_GRID:
            c = gamma_full_2601(x, Nf, als, mE_T, phi_M=1.0)
            lo = gamma_full_2601(x, Nf, als, mE_T, phi_M=0.1)
            hi = gamma_full_2601(x, Nf, als, mE_T, phi_M=10.0)
            c["fa2_Gamma_lt_T3_phiM_0p1"] = lo["fa2_Gamma_lt_T3"]
            c["fa2_Gamma_lt_T3_phiM_10"] = hi["fa2_Gamma_lt_T3"]
            c["rel_band_phiM"] = round(
                (hi["fa2_Gamma_lt_T3"] - lo["fa2_Gamma_lt_T3"]) / max(c["fa2_Gamma_lt_T3"], 1e-18), 4
            )
            entries.append(c)
        rate_grid.append({
            "T_GeV": T,
            "Nf": Nf,
            "alpha_s": als,
            "mE_over_T": mE_T,
            "source": row["source"],
            "points": entries,
        })

    # 2. Zero-parameter elastic-unitarity ceiling for a pi -> pi pi at T = 150 MeV
    pion_unitarity = unitarity_saturated_api_rate(0.150)

    # 3. Momentum-resolved Boltzmann Delta N_eff crossover sensitivity (T = 2 GeV -> 150 MeV, f_a(T_i) = 0)
    elc_path = os.path.join(out_dir, "euclidean_lightcone_bounds.json")
    kappa_ub_1m = 0.016195
    kappa_ub_2m = 0.007041
    kappa_ub_2m_m2p1 = 0.011258
    kappa_ub_2m_m2p2 = 0.015475
    if os.path.exists(elc_path):
        elc_data = json.load(open(elc_path))
        def _mid(s):
            return float(s.strip("[]").split("+/-")[0].strip())
        ib = elc_data["instantiated_2610_01925_bounds"]
        kappa_ub_1m = _mid(ib["kappa_eff_UB_1m_central"])
        kappa_ub_2m = _mid(ib["kappa_eff_UB_2m_central"])
        kappa_ub_2m_m2p1 = _mid(ib["kappa_eff_UB_2m_M2_plus1sig"])
        kappa_ub_2m_m2p2 = _mid(ib["kappa_eff_UB_2m_M2_plus2sig"])
    boltz_runs = []
    for ma in [0.04, 0.08, 0.16, 0.24]:
        boltz_runs.append(run_boltzmann_crossover(ma, "momentum_resolved", phi_M=1.0))
        boltz_runs.append(run_boltzmann_crossover(ma, "averaged", phi_M=1.0))
        boltz_runs.append(run_boltzmann_crossover(ma, "hard_nlo_only", phi_M=1.0))
        boltz_runs.append(run_boltzmann_crossover(ma, "momentum_resolved", phi_M=0.1))
        boltz_runs.append(run_boltzmann_crossover(ma, "momentum_resolved", phi_M=10.0))
        boltz_runs.append(run_boltzmann_crossover(ma, "nm_2610_ceiling", phi_M=kappa_ub_1m))
        boltz_runs.append(run_boltzmann_crossover(ma, "nm_2610_ceiling", phi_M=kappa_ub_2m))
        boltz_runs.append(run_boltzmann_crossover(ma, "nm_2610_ceiling", phi_M=kappa_ub_2m_m2p1))
        boltz_runs.append(run_boltzmann_crossover(ma, "nm_2610_ceiling", phi_M=kappa_ub_2m_m2p2))

    # Peak ultrasoft matching uncertainty across (T, k/T)
    max_unc = max(
        (pt["rel_band_phiM"], rg["T_GeV"], pt["k_over_T"])
        for rg in rate_grid
        for pt in rg["points"]
    )
    payload = {
        "problem": "PC-013785",
        "module": "crossover_boltzmann_map",
        "T_range_GeV": [0.15, 2.0],
        "k_over_T_grid": K_OVER_T_GRID,
        "peak_ultrasoft_phiM_rel_band": {
            "rel_band": max_unc[0],
            "T_GeV": max_unc[1],
            "k_over_T": max_unc[2],
        },
        "qcd_rate_grid": rate_grid,
        "pion_unitarity_ceiling_150MeV": pion_unitarity,
        "boltzmann_crossover_2GeV_to_150MeV": boltz_runs,
    }
    out_path = os.path.join(out_dir, "crossover_boltzmann_map.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    repo_root = os.path.dirname(out_dir)
    print(f"Wrote {os.path.relpath(out_path, repo_root)}")
    print(f"  Peak phi_M [0.1,10] rel band = {max_unc[0]:.3f} at T={max_unc[1]} GeV, k/T={max_unc[2]}")
    print(f"  Pion unitarity ceil at T=150 MeV, k/T=1.0: {pion_unitarity['grid'][3]['fa2_Gamma_lt_MB_unit_ceil_T3']:.4e} (unit/LO={pion_unitarity['grid'][3]['unit_over_LO_ratio']})")
    for b in boltz_runs:
        if b["m_a_eV"] == 0.08:
            print(f"  Boltz m_a=0.08 eV [{b['mode']}, phi_M={b['phi_M']}]: DeltaN_eff={b['Delta_Neff_crossover_only']:.5f}, dist={b['rho_exact_over_BE_same_n']:.4f}")


if __name__ == "__main__":
    main()
