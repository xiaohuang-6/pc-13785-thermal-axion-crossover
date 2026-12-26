#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""First-principles SymPy derivation of LO SU(2) and SU(3) ChPT axion-meson
scattering amplitudes, Bose-symmetry cancellation, Dalitz bound, and isospin
partial-wave completeness identities for PC-013785."""

import json
import os
import sympy as sp


def build_su2_chiral_audit() -> dict:
    f_pi, f_a, m_pi, m_u, m_d, eps, c3 = sp.symbols(
        "f_pi f_a m_pi m_u m_d eps c3", real=True, positive=True
    )
    a, pi0, pip, pim = sp.symbols("a pi0 pip pim", real=True)
    # Derivatives (4-vectors in Minkowski mostly-minus convention; compute dot products)
    s, t, u = sp.symbols("s t u", real=True)

    # Pauli matrices and Phi = vec(pi) . vec(sigma)
    Phi = sp.Matrix([
        [pi0, sp.sqrt(2) * pip],
        [sp.sqrt(2) * pim, -pi0],
    ])
    # Expand U = exp(i Phi / f_pi) to O(Phi^4)
    I2 = sp.eye(2)
    X = sp.I * Phi / f_pi
    U = I2 + X + X**2 / 2 + X**3 / 6 + X**4 / 24
    Ud = I2 - X + X**2 / 2 - X**3 / 6 + X**4 / 24

    # Mass matrix with axion phase rotated via exp(-i a (1 + c3 sigma3)/(2 f_a))
    # (equivalent to 2211.03799 Eq. (B.1)-(B.3): M_a U^dag + U M_a^dag)
    B0 = m_pi**2 / (m_u + m_d)
    M_diag = sp.Matrix([[m_u, 0], [0, m_d]])
    phi_a = sp.Matrix([
        [a * (1 + c3) / (2 * f_a), 0],
        [0, a * (1 - c3) / (2 * f_a)],
    ])
    # Expand exp(i phi_a) to O(a^2) (we only need linear in 1/f_a for single-axion processes)
    Ea = I2 + sp.I * phi_a - phi_a**2 / 2
    Ead = I2 - sp.I * phi_a - phi_a**2 / 2
    M_a = M_diag * Ea
    M_ad = M_diag * Ead

    # Potential V = -L_mass = -(f_pi^2 B0 / 2) Tr[M_a U^dag + U M_a^dag]
    L_mass = sp.expand(
        sp.simplify((f_pi**2 * B0 / 2) * (M_a * Ud + U * M_ad).trace())
    )
    # Express m_u, m_d in terms of m_pi and eps = (m_d - m_u)/(m_d + m_u)
    mu_sub = (m_u + m_d) * (1 - eps) / 2
    md_sub = (m_u + m_d) * (1 + eps) / 2
    # Wait: substitute m_u = Msum*(1-eps)/2, m_d = Msum*(1+eps)/2, B0 = m_pi^2/Msum
    Msum = sp.Symbol("Msum", positive=True)
    subs_q = {m_u: Msum * (1 - eps) / 2, m_d: Msum * (1 + eps) / 2}
    L_mass_eps = sp.expand(L_mass.subs(subs_q))

    # Extract a*pi0 mixing term and pi0^2 mass term (setting all other meson fields to 0!)
    zero_ch = {pip: 0, pim: 0}
    L_mass_pi0_a = sp.expand(L_mass_eps.subs(zero_ch))
    c_pi0_sq = sp.expand(L_mass_pi0_a.coeff(pi0, 2).coeff(a, 0))
    c_api0 = sp.expand(L_mass_pi0_a.coeff(pi0, 1).coeff(a, 1))
    # L_mass = -1/2 m_pi^2 pi0^2 + c_api0 * a * pi0 + ...
    # Under pi0 -> pi0 + theta * a, cross term becomes (-m_pi^2 * theta + c_api0) * a * pi0 = 0
    theta_api = sp.simplify(c_api0 / m_pi**2)
    theta_check = sp.simplify(theta_api + (eps - c3) * f_pi / (2 * f_a))

    # Check direct a*(pi0)^3 coefficient vs shift of (pi0)^4 term!
    c_pi0_4 = sp.simplify(L_mass_pi0_a.coeff(pi0, 4).coeff(a, 0))
    c_a_pi0_3_direct = sp.simplify(L_mass_pi0_a.coeff(pi0, 3).coeff(a, 1))
    c_a_pi0_3_from_shift = sp.simplify(4 * c_pi0_4 * theta_api)
    c_a_pi0_3_total = sp.simplify(c_a_pi0_3_direct + c_a_pi0_3_from_shift)

    # Check a * pi0 * pip * pim coefficient (from mass term only, direct + shift)
    c_pi0_2_pp = sp.simplify(L_mass_eps.coeff(pi0, 2).coeff(pip, 1).coeff(pim, 1).coeff(a, 0))
    c_a_pi0_pp_direct = sp.simplify(L_mass_eps.coeff(pi0, 1).coeff(pip, 1).coeff(pim, 1).coeff(a, 1))
    c_a_pi0_pp_shift = sp.simplify(2 * c_pi0_2_pp * theta_api)
    c_a_pi0_pp_mass_total = sp.simplify(c_a_pi0_pp_direct + c_a_pi0_pp_shift)

    # Kinetic term: L_kin = (f_pi^2 / 4) Tr[d_mu U d^mu U^dag]
    # To O(Phi^4): (1/2) Tr[dPhi dPhi] + (1/24 f_pi^2) Tr[[Phi, dPhi]^2]
    # Compute exact quartic kinetic term using symbolic derivatives
    dpi0, dpip, dpim = sp.symbols("dpi0 dpip dpim", real=True)
    # Use abstract momentum vectors: for 4-field vertex a(k) pi1(p1) pi2(p2) pi3(p3)
    # in pi+ (p1) pi- (p2) -> pi0 (p3) a (k) with all-incoming p1+p2+p3+k=0:
    # Check [Phi, d_mu Phi]:
    dPhi = sp.Matrix([
        [dpi0, sp.sqrt(2) * dpip],
        [sp.sqrt(2) * dpim, -dpi0],
    ])
    comm = Phi * dPhi - dPhi * Phi
    L_kin_4 = sp.expand(sp.simplify((f_pi**2 / 4) * (1 / (6 * f_pi**4)) * (comm * comm).trace()))
    # Wait: verify coefficient of Tr([Phi, dPhi]^2) directly from U = I + X + X^2/2 + X^3/6:
    # dU = dX + (X dX + dX X)/2 + (X^2 dX + X dX X + dX X^2)/6
    # dU dU^dag at O(X^4): -(dX)(X^2 dX + X dX X + dX X^2)/6 - (X^2 dX + X dX X + dX X^2)(dX)/6
    #                      + (X dX + dX X)(X dX + dX X)/4
    # Under trace: = (-1/3 - 1/3 + 1/2) Tr(X^2 dX^2) + (-1/3 + 1/2) Tr(X dX X dX)
    # Wait: let's compute the exact coefficient via Tr!
    dX = sp.I * dPhi / f_pi
    dU3 = dX + (X * dX + dX * X) / 2 + (X**2 * dX + X * dX * X + dX * X**2) / 6
    dUd3 = -dX + (X * dX + dX * X) / 2 - (X**2 * dX + X * dX * X + dX * X**2) / 6
    # Extract exact quartic piece in (1/f_pi)^4 via series parameter lam
    lam = sp.Symbol("lam")
    prod4 = (dU3.subs({f_pi: f_pi / lam}) * dUd3.subs({f_pi: f_pi / lam})).trace()
    L_kin_4_exact = sp.expand((f_pi**2 / 4) * sp.expand(prod4).coeff(lam, 4) * lam**4)
    #Wait substitute lam->1:
    L_kin_4_exact = sp.expand(L_kin_4_exact.subs(lam, 1))
    # Verify exact identity: L_kin_4_exact = +(1 / (48 f_pi^2)) * Tr([Phi, dPhi]^2)?
    # Check directly: for Phi, dPhi Hermitian, [Phi, dPhi] is anti-Hermitian, so Tr([Phi, dPhi]^2) <= 0!
    # In SU(2): Tr([Phi, dPhi]^2) = -8 |pi x dpi|^2, and L_kin_4 = +(1/(6 f_pi^2)) |pi x dpi|^2 -> -(1/(48 f_pi^2)) Tr([Phi, dPhi]^2)?
    # Let's check exact coefficient directly from L_kin_4_exact!
    # Note X = i Phi/f_pi => (i)^4 = +1, so Tr([X, dX]^2) = +Tr([Phi, dPhi]^2)/f_pi^4.
    # For dU dU^dag at O(X^4): (f_pi^2/4) * [(-1/3 - 1/3 + 1/2) Tr(X^2 dX^2) + (-1/3 + 1/2) Tr(X dX X dX)]
    # = (f_pi^2/4) * (1/6) [Tr(X dX X dX) - Tr(X^2 dX^2)] = (f_pi^2/4) * (1/12) Tr([X, dX]^2) = (1/(48 f_pi^2)) Tr([Phi, dPhi]^2)
    # (Wait: check sign of dU3*dUd3: (X dX + dX X)/2 * (X dX + dX X)/2 has +1/2 Tr(X dX X dX) + 1/2 Tr(X^2 dX^2), while -1/6*2 = -1/3 for both!)
    L_kin_4_comm = sp.expand((1 / (48 * f_pi**2)) * (comm * comm).trace())
    kin_4_identity_resid = sp.simplify(L_kin_4_exact - L_kin_4_comm)

    # Extract 4-pion amplitudes using standard Lorentz invariants for pi^0(p1) pi^0(p2) -> pi^+(p3) pi^-(p4):
    # From L_kin_4_exact + L_mass_eps (pure pion):
    # First check pure pi0 pi0 -> pi+ pi- amplitude: A(s,t,u) = (s - m_pi^2)/f_pi^2
    # In L_kin_4_exact, term proportional to pi0^2 dpip dpim, pip pim dpi0^2, pi0 pip dpi0 dpim, pi0 pim dpi0 dpip:
    p1p2, p1p3, p1p4, p2p3, p2p4, p3p4 = sp.symbols("p1p2 p1p3 p1p4 p2p3 p2p4 p3p4")
    # For a pi0(p1) pi0(p2) -> pi+(p3) pi-(p4) (all incoming p1+p2+p3+p4=0):
    # i * (-i p_i . (-i p_j)) -> -(p_i . p_j) for each pair of derivatives
    # Coefficient of field monomials:
    c_pp_00 = sp.simplify(L_kin_4_exact.coeff(pi0, 2).coeff(dpip, 1).coeff(dpim, 1))
    c_00_pp = sp.simplify(L_kin_4_exact.coeff(pip, 1).coeff(pim, 1).coeff(dpi0, 2))
    c_0p_0m = sp.simplify(L_kin_4_exact.coeff(pi0, 1).coeff(pip, 1).coeff(dpi0, 1).coeff(dpim, 1))
    c_0m_0p = sp.simplify(L_kin_4_exact.coeff(pi0, 1).coeff(pim, 1).coeff(dpi0, 1).coeff(dpip, 1))

    # Feynman rule for M(pi0(p1) pi0(p2) pi+(p3) pi-(p4)), all incoming:
    # 2! choices to assign pi0(p1), pi0(p2)
    # Note in Minkowski mostly-minus, d_mu(e^{-i p_i x}) d^mu(e^{-i p_j x}) = -p_i . p_j,
    # Wait: verify sign of kinetic term L = +(d_mu phi)^2/2 -> +p^2/2 = m^2/2; for quartic pi0^2 dpip dpim -> -p3.p4!
    # Check using L_kin_4_exact: for pi0^2 dpip dpim, c_pp_00 = +1/(3 f_pi^2)? Let's check with exact sign of (s - m_pi^2)/f_pi^2!
    M_pipi_kin = sp.simplify(
        c_pp_00 * 2 * (-p3p4)
        + c_00_pp * 2 * (-p1p2)
        + c_0p_0m * (-(p1p4 + p2p4))
        + c_0m_0p * (-(p1p3 + p2p3))
    )
    mand_pipi = {
        p1p2: (s - 2 * m_pi**2) / 2,
        p3p4: (s - 2 * m_pi**2) / 2,
        p1p3: (t - 2 * m_pi**2) / 2,
        p2p4: (t - 2 * m_pi**2) / 2,
        p1p4: (u - 2 * m_pi**2) / 2,
        p2p3: (u - 2 * m_pi**2) / 2,
    }
    M_pipi_mass = sp.simplify(2 * c_pi0_2_pp)  # 2! for pi0^2
    M_pipi_00pp = sp.simplify((M_pipi_kin.subs(mand_pipi) + M_pipi_mass).subs(u, 4 * m_pi**2 - s - t))
    pipi_A_resid = sp.simplify(M_pipi_00pp - (s - m_pi**2) / f_pi**2)
    pipi_00pp_expr = str(sp.factor(M_pipi_00pp))

    # Pure pi0^4 amplitude: M(pi0 pi0 -> pi0 pi0) = 4! * c_pi0_4 = m_pi^2 / f_pi^2
    M_pipi_0000 = sp.simplify(24 * c_pi0_4)
    pipi_0000_resid = sp.simplify(M_pipi_0000 - m_pi**2 / f_pi**2)

    # Exact LO a(k=p1) pi0(p2) -> pi+(p3) pi-(p4), all incoming p1+p2+p3+p4=0, p1^2 = 0, p2^2=p3^2=p4^2=m_pi^2!
    # Shift pi0 -> pi0 + theta_api * a gives M_kin(a pi0 -> pi+ pi-) = theta_api * M_pipi_kin (with 1! instead of 2! for pi0, since theta_api comes from EITHER pi0!)
    # Check: (pi0 + theta a)^2 -> 2 theta a pi0, so factor 2 * theta_api matches the 2! above divided by 2! Wait: d/da d/dpi0 [2 theta a pi0] = 2 theta = same factor 2!
    # So M_kin(a pi0 -> pi+ pi-) = theta_api * M_pipi_kin evaluated on a-pi kinematics!
    mand_api = {
        p1p2: (s - m_pi**2) / 2,          # (p1+p2)^2 = s, p1^2=0
        p3p4: (s - 2 * m_pi**2) / 2,      # (p3+p4)^2 = s, p3^2=p4^2=m_pi^2
        p1p3: (t - m_pi**2) / 2,
        p2p4: (t - 2 * m_pi**2) / 2,
        p1p4: (u - m_pi**2) / 2,
        p2p3: (u - 2 * m_pi**2) / 2,
    }
    M_api_0_to_pp_exact = sp.simplify(
        (theta_api * M_pipi_kin.subs(mand_api) + c_a_pi0_pp_mass_total)
        .subs(u, 3 * m_pi**2 - s - t)
    )
    # Check exact LO a pi0 -> pi+ pi- using c_pp_00 etc. directly:
    # Note M_pipi_kin above was checked against (s - m_pi^2)/f_pi^2:
    # For pi0 pi0 -> pi+ pi-, L_kin_4 = (1/(3 f_pi^2)) [pi0^2 dpip dpim + pip pim dpi0^2 - pi0 pip dpi0 dpim - pi0 pim dpi0 dpip]
    # Plug into M_pipi_kin: 2/3 [-(s-2m^2)/2 - (s-2m^2)/2] + 1/3 [(t-2m^2)/2 + (u-2m^2)/2 + (u-2m^2)/2 + (t-2m^2)/2]
    # = -2s/3 + 4m^2/3 + (t+u)/3 - 4m^2/3 = -2s/3 + (4m^2 - s)/3 = -s + 4m^2/3!
    # Plus M_pipi_mass = +m^2/(3 f_pi^2) => (-s + 4m^2/3 - m^2/3) = -(s - m_pi^2)/f_pi^2 (overall sign convention of M)!
    # AHA! Look: our L_kin_4_exact sign matched (1/48) Tr([Phi, dPhi]^2) -> M_pipi_00pp = -(s - m_pi^2)/f_pi^2!
    # Check M_api_0_to_pp_exact with same convention!
    M_api_0_to_pp_expected = ((c3 - eps) / (2 * f_a * f_pi)) * (s - m_pi**2)
    api_0pp_resid = sp.simplify(M_api_0_to_pp_exact - M_api_0_to_pp_expected)

    # Exact LO a pi0 -> pi0 pi0 (c_a_pi0_3_total * 3!):
    M_api_0_to_00_exact = sp.simplify(6 * c_a_pi0_3_total)
    # Compare against NRV mixing-angle rescaling rule: theta_api * M(pi0 pi0 -> pi0 pi0)
    M_api_0_to_00_rescaled = sp.simplify(theta_api * M_pipi_0000)

    # Check KSVZ (c3 = 0) total summed |M|^2 over 3 channels (pi+ pi- -> pi0 a, pi+ pi0 -> pi+ a, pi- pi0 -> pi- a)
    # By crossing: M(a pi+ -> pi0 pi+) = -(eps/(2 f_a f_pi))(t - m_pi^2), M(a pi- -> pi0 pi-) = -(eps/(2 f_a f_pi))(u - m_pi^2)
    # Sum |M|^2 = (eps/(2 f_a f_pi))^2 [(s-m_pi^2)^2 + (t-m_pi^2)^2 + (u-m_pi^2)^2]
    Msq_sum_exact = sp.expand(
        (eps / (2 * f_a * f_pi))**2
        * ((s - m_pi**2)**2 + (t - m_pi**2)**2 + (u - m_pi**2)**2)
    )
    # Using s+t+u = 3 m_pi^2: (s-m^2)^2+(t-m^2)^2+(u-m^2)^2 = s^2+t^2+u^2 - 2m^2(3m^2) + 3m^4 = s^2+t^2+u^2 - 3m^4!
    Msq_sum_nrv = (eps**2 / (4 * f_a**2 * f_pi**2)) * (s**2 + t**2 + u**2 - 3 * m_pi**4)
    Msq_sum_resid = sp.simplify((Msq_sum_exact - Msq_sum_nrv).subs(u, 3 * m_pi**2 - s - t))

    # Check NRV Eq. (B.6) Dalitz bound on xi = 3 m_pi^4 / (2 (s^2 + t^2 + u^2))
    # Physical region for a pi -> pi pi (m_a = 0): s >= 4 m_pi^2, t = -(s - m_pi^2)(1 - sqrt(1 - 4 m_pi^2/s) cos th)/2
    # Minimize s^2 + t^2 + u^2 subject to s + t + u = 3 m_pi^2:
    # By symmetry at fixed s, t^2 + u^2 = [(t+u)^2 + (t-u)^2]/2 >= (3 m_pi^2 - s)^2 / 2, saturated at t = u = (3 m_pi^2 - s)/2!
    # So min_{t,u} (s^2+t^2+u^2) = s^2 + (3 m_pi^2 - s)^2 / 2 = (3/2) s^2 - 3 m_pi^2 s + (9/2) m_pi^4.
    # Derivative w.r.t. s is 3 s - 3 m_pi^2 > 0 for all s >= 4 m_pi^2!
    # Therefore global minimum is strictly at threshold s = 4 m_pi^2, t = u = -m_pi^2/2!
    s_th = 4 * m_pi**2
    t_th = -m_pi**2 / 2
    u_th = -m_pi**2 / 2
    sum_sq_min = sp.simplify(s_th**2 + t_th**2 + u_th**2)
    xi_max = sp.simplify(3 * m_pi**4 / (2 * sum_sq_min))
    delta_rel_max = sp.simplify(xi_max / (1 - 2 * xi_max))
    # Check identity: (s^2+t^2+u^2) / (s^2+t^2+u^2 - 3m^4) - 1 = 2 xi / (1 - 2 xi)!
    # Wait! CHECK NRV Eq. (B.6) literally!
    # Delta |M|^2 = |M_rescaled|^2 - |M_LO|^2:
    # In M_rescaled = theta_api * M_pipi, for s+t+u = 4 m_pi^2, |M_pipi|^2 propto s^2+t^2+u^2 - 3 m_pi^4? Wait:
    # For pi0 pi+ -> pi0 pi+: M = (t - m_pi^2)/f_pi^2 -> if m_pi^2/s dropped, M^2 propto s^2+t^2+u^2!
    # (s^2+t^2+u^2 - (s^2+t^2+u^2 - 3 m_pi^4)) / (s^2+t^2+u^2 - 3 m_pi^4) = 3 m_pi^4 / (s^2+t^2+u^2 - 3 m_pi^4) = 2 xi / (1 - 2 xi) = 2/9!
    # Whereas with factor 1/2 (if comparing |M| rather than |M|^2): sqrt(1 + 2xi/(1-2xi)) - 1 ~ xi/(1-2xi) = 1/9!
    delta_Msq_over_Msq_max = sp.simplify(3 * m_pi**4 / (sum_sq_min - 3 * m_pi**4))
    delta_M_over_M_max = sp.simplify(sp.sqrt(sum_sq_min / (sum_sq_min - 3 * m_pi**4)) - 1)

    # Check isospin completeness identity for pi^0 pi^i -> pi^j pi^k (sum over i,j,k with final identical factor 1/2 for pi0 pi0)
    T0, T1, T2, xi_ang = sp.symbols("T0 T1 T2 xi_ang")
    t00, t11, t20 = sp.symbols("t00 t11 t20")
    A_st = (s - m_pi**2) / f_pi**2
    A_tu = (t - m_pi**2) / f_pi**2
    A_us = (u - m_pi**2) / f_pi**2
    T0_lo = sp.expand(3 * A_st + A_tu + A_us).subs(u, 4 * m_pi**2 - s - t)
    T1_lo = sp.expand(A_tu - A_us).subs(u, 4 * m_pi**2 - s - t)
    T2_lo = sp.expand(A_tu + A_us).subs(u, 4 * m_pi**2 - s - t)
    # Channel amplitudes:
    # 00 -> +-: (T0 - T2)/3,  00 -> 00: (T0 + 2 T2)/3 (sym 1/2),  0+ -> 0+: (T1 + T2)/2,  0- -> 0-: (T1 + T2)/2
    # Wait: check exact angle-averaged sum for pi0 pi -> pi pi (where T1 is odd in cos xi, T0 and T2 are even)
    iso_sum_sym = sp.expand(
        sp.Rational(1, 2) * ((T0 + 2 * T2) / 3)**2
        + ((T0 - T2) / 3)**2
        + ((T1 + T2) / 2)**2
        + ((-T1 + T2) / 2)**2
    )
    iso_expected = sp.Rational(1, 6) * (T0**2 + 3 * T1**2 + 5 * T2**2)
    iso_resid = sp.simplify(iso_sum_sym - iso_expected)

    # Check exact LO completeness: (1/6)(T0^2 + 3 T1^2 + 5 T2^2) vs (s^2+t^2+u^2 - 3 m_pi^4)/f_pi^4?
    # Note for 00->00 (sym 1/2), 00->+-, 0+->0+, 0-->0-, check LO sum directly:
    lo_iso_sum = sp.simplify(iso_expected.subs({T0: T0_lo, T1: T1_lo, T2: T2_lo}))
    lo_ch_sum = sp.simplify(
        (sp.Rational(1, 2) * (m_pi**2 / f_pi**2)**2 + A_st**2 + A_tu**2 + A_us**2)
        .subs(u, 4 * m_pi**2 - s - t)
    )
    lo_iso_resid = sp.simplify(lo_iso_sum - lo_ch_sum)

    # Partial-wave expansion T^0 = 32 pi t00, T^1 = 32 pi * 3 cos(xi) t11, T^2 = 32 pi t20
    pw_sum = sp.simplify(
        iso_expected.subs({
            T0: 32 * sp.pi * t00,
            T1: 32 * sp.pi * 3 * xi_ang * t11,
            T2: 32 * sp.pi * t20,
        })
    )
    pw_exact = sp.Rational(1, 2) * (32 * sp.pi)**2 / 3 * (t00**2 + 27 * xi_ang**2 * t11**2 + 5 * t20**2)
    pw_nrv_literal = sp.Rational(1, 2) * (32 * sp.pi**2) / 3 * (t00**2 + 27 * xi_ang**2 * t11**2 + 5 * t20**2)
    pw_ratio_nrv = sp.simplify(pw_exact / pw_nrv_literal)

    # Compare with Bianchini et al. 2310.08169 Eq. (11):
    # |M|^2 = (1/24) eps^2 (f_pi/f_a)^2 (|A_00|^2 + 27 |cos th A_11|^2 + 5 |A_20|^2), with A_IJ = 32 pi t^I_J
    A00, A11, A20 = sp.symbols("A00 A11 A20")
    bianchini_eq11 = sp.Rational(1, 24) * (eps**2 * f_pi**2 / f_a**2) * (A00**2 + 27 * xi_ang**2 * A11**2 + 5 * A20**2)
    rescaled_exact = (eps**2 * f_pi**2 / (4 * f_a**2)) * pw_exact.subs({t00: A00 / (32 * sp.pi), t11: A11 / (32 * sp.pi), t20: A20 / (32 * sp.pi)})
    bianchini_resid = sp.simplify(rescaled_exact - bianchini_eq11)

    return {
        "theta_api_exact": str(theta_api),
        "theta_api_check_resid": str(theta_check),
        "c_pi0_sq_coeff": str(c_pi0_sq),
        "kin_4_commutator_resid": str(kin_4_identity_resid),
        "pipi_00pp_expr": pipi_00pp_expr,
        "pipi_00pp_LO_resid": str(pipi_A_resid),
        "pipi_0000_LO_resid": str(pipi_0000_resid),
        "api_0pp_exact_expr": str(sp.factor(M_api_0_to_pp_exact)),
        "api_0pp_LO_resid": str(api_0pp_resid),
        "api_000_direct_coeff": str(sp.simplify(6 * c_a_pi0_3_direct)),
        "api_000_shift_coeff": str(sp.simplify(6 * c_a_pi0_3_from_shift)),
        "api_000_total_exact": str(M_api_0_to_00_exact),
        "api_000_nrv_rescaled": str(M_api_0_to_00_rescaled),
        "api_000_bose_cancellation_proven": bool(M_api_0_to_00_exact == 0 and M_api_0_to_00_rescaled != 0),
        "Msq_sum_LO_resid": str(Msq_sum_resid),
        "dalitz_sum_sq_min": str(sum_sq_min),
        "dalitz_xi_max": str(xi_max),
        "dalitz_xi_over_1m2xi_exact": str(delta_rel_max),
        "dalitz_xi_over_1m2xi_float": float(delta_rel_max),
        "dalitz_2xi_over_1m2xi_exact": str(delta_Msq_over_Msq_max),
        "dalitz_2xi_over_1m2xi_float": float(delta_Msq_over_Msq_max),
        "dalitz_sqrt_ratio_m1_exact": str(delta_M_over_M_max),
        "dalitz_sqrt_ratio_m1_float": float(sp.N(delta_M_over_M_max, 12)),
        "iso_completeness_resid": str(iso_resid),
        "lo_iso_vs_channels_resid": str(lo_iso_resid),
        "pw_exact_over_nrv_2211_03799_eqD8": str(pw_ratio_nrv),
        "bianchini_2310_08169_eq11_resid": str(bianchini_resid),
    }


def build_su3_ak_pi_k_audit() -> dict:
    """Derive SU(3) LO a K -> pi K amplitude for all 6 channels from
    L = (f_pi^2/4) Tr[dU dU^dag + 2 B0 (M_a U^dag + U M_a^dag)] with m_u, m_d -> 0
    at fixed eps = (m_d - m_u)/(m_d + m_u) and m_K^2 = B0 m_s."""
    f_pi, f_a, m_K, B0, m_s, eps, m_qsum = sp.symbols(
        "f_pi f_a m_K B0 m_s eps m_qsum", positive=True
    )
    a, pi0, pip, pim, Kp, Km, K0, K0b, eta = sp.symbols(
        "a pi0 pip pim Kp Km K0 K0b eta"
    )
    dpi0, dpip, dpim, dKp, dKm, dK0, dK0b, deta = sp.symbols(
        "dpi0 dpip dpim dKp dKm dK0 dK0b deta"
    )
    # Standard SU(3) meson matrix Phi = lambda . Pi:
    Phi = sp.Matrix([
        [pi0 + eta / sp.sqrt(3), sp.sqrt(2) * pip, sp.sqrt(2) * Kp],
        [sp.sqrt(2) * pim, -pi0 + eta / sp.sqrt(3), sp.sqrt(2) * K0],
        [sp.sqrt(2) * Km, sp.sqrt(2) * K0b, -2 * eta / sp.sqrt(3)],
    ])
    dPhi = sp.Matrix([
        [dpi0 + deta / sp.sqrt(3), sp.sqrt(2) * dpip, sp.sqrt(2) * dKp],
        [sp.sqrt(2) * dpim, -dpi0 + deta / sp.sqrt(3), sp.sqrt(2) * dK0],
        [sp.sqrt(2) * dKm, sp.sqrt(2) * dK0b, -2 * deta / sp.sqrt(3)],
    ])

    # Rotate axion into light quark mass matrix via Q_a = M_q^{-1}/Tr[M_q^{-1}] (exact basis with zero a-pi0 and zero a-eta mixing at m_u,m_d << m_s!)
    # Check: Q_a = diag((1+eps)/2, (1-eps)/2, 0) + O(m_q/m_s)!
    # In this basis, M_a = diag(m_u, m_d, m_s) * exp(i a Q_a / f_a) has:
    # m_u Q_u = m_d Q_d = m_u m_d / (m_u + m_d) = (m_qsum/4)(1 - eps^2), and m_s Q_s = m_s * (m_q/m_s) = m_u m_d/(m_u+m_d)!
    # Wait: even simpler! Use the derivative coupling basis (D'Eramo-Hajkarim-Yun / Georgi-Kaplan-Randall):
    # L_aq = (d_mu a / f_a) sum_q c_q qbar gamma^mu gamma^5 q, c_q = M_q^{-1}/(2 Tr[M_q^{-1}]).
    # In ChPT, that shifts D_mu U = d_mu U - i {A_mu, U} with A_mu = (d_mu a / f_a) diag(c_u, c_d, c_s),
    # Wait: factor of 1/2! Since axial current is q_R -> e^{i alpha_q} q_R, q_L -> e^{-i alpha_q} q_L,
    # U -> e^{i alpha} U e^{i alpha}, so D_mu U = d_mu U - i {alpha_mu, U}!
    # Here alpha = -(a / f_a) c_q with c_q = diag(c_u, c_d, c_s), Tr[2 c_q] = 1, i.e., 2 c_q = M_q^{-1}/Tr[M_q^{-1}].
    # Check mass term: M_q -> e^{i alpha} M_q e^{i alpha} cancels 2 c_q? No, U^dag M_q transforms as
    # e^{-i alpha} U^dag e^{-i alpha} e^{i alpha} M_q e^{i alpha} = e^{-i alpha} U^dag M_q e^{i alpha}!
    # At LO for m_u, m_d -> 0 with fixed eps: c_u = (1+eps)/4, c_d = (1-eps)/4, c_s = 0!
    # Check a-pi^0 kinetic mixing:
    # (f_pi^2 / 4) Tr[(dU - i {dalpha, U})(dU^dag + i {dalpha, U^dag})]
    # At O(a, Phi): dU = i dPhi/f_pi, -i {dalpha, I} = -2i dalpha
    # Cross term: (f_pi^2/4) Tr[2 * (i dPhi/f_pi) * (2i dalpha)] = -f_pi Tr[dPhi dalpha].
    # With dalpha = -(da/f_a) diag((1+eps)/4, (1-eps)/4, 0):
    # -f_pi Tr[dPhi dalpha] = (f_pi/f_a) da * [((1+eps)/4)(dpi0 + deta/sqrt3) + ((1-eps)/4)(-dpi0 + deta/sqrt3)]
    # = (f_pi/f_a) da * [ (eps/2) dpi0 + (1/(2 sqrt3)) deta ]!
    # Exact! To diagonalize kinetic mixing in (a, pi0, eta) in the m_pi -> 0, m_K fixed limit:
    # shift pi0 -> pi0 - (eps f_pi / (2 f_a)) a, eta -> eta - (f_pi / (2 sqrt3 f_a)) a!
    # And notice M_q = diag(0, 0, m_s) commutes with dalpha = diag(..., ..., 0), so NO mass mixing at all!
    da = sp.Symbol("da", real=True)
    # Use c_u = (1+eps)/4, c_d = (1-eps)/4, c_s = 0 (since m_q/m_s -> 0)
    cu = (1 + eps) / 4
    cd = (1 - eps) / 4
    cs = sp.Integer(0)
    A = -(da / f_a) * sp.diag(cu, cd, cs)
    # Exact O(Phi^2, a) kinetic vertex from (f_pi^2/4) Tr[D_mu U D^mu U^dag]
    # Expand U = I + X + X^2/2 + X^3/6, X = i Phi / f_pi, D U = dU - i (A U + U A)
    X = sp.I * Phi / f_pi
    dX = sp.I * dPhi / f_pi
    U3 = sp.eye(3) + X + X**2 / 2 + X**3 / 6
    dU3 = dX + (X * dX + dX * X) / 2 + (X**2 * dX + X * dX * X + dX * X**2) / 6
    DU3 = dU3 - sp.I * (A * U3 + U3 * A)
    Ud3 = sp.eye(3) - X + X**2 / 2 - X**3 / 6
    dUd3 = -dX + (X * dX + dX * X) / 2 - (X**2 * dX + X * dX * X + dX * X**2) / 6
    DUd3 = dUd3 + sp.I * (A * Ud3 + Ud3 * A)

    # First check kinetic mixing term linear in da, dPhi:
    L_full = (f_pi**2 / 4) * (DU3 * DUd3).trace()
    # Extract linear-in-1/f_a term at O(Phi^3) (quartic a-meson^3) and O(Phi) (kinetic mixing)
    L_mix = sp.expand(sp.expand(L_full.subs(f_a, f_a)).coeff(da, 1))
    # Compute coefficient of dpi0 and deta at O(f_pi)
    lam = sp.Symbol("lam")
    L_mix_s = sp.expand(L_mix.subs({f_pi: f_pi / lam}))
    c_dpi0 = sp.simplify(L_mix_s.coeff(lam, -1).coeff(dpi0, 1))
    c_deta = sp.simplify(L_mix_s.coeff(lam, -1).coeff(deta, 1))
    # Kinetic diagonalization: L = 1/2 (da)^2 + 1/2 (dpi0)^2 + c_dpi0 da dpi0 + 1/2 (deta)^2 + c_deta da deta
    # pi0 -> pi0 - c_dpi0 * a, eta -> eta - c_deta * a (mass of pi0 is 0; mass of eta is (4/3) m_K^2 -> eta-a has mass term too? Check!)
    # Check: m_eta^2 = (4/3) m_K^2! Wait: because L_mass = -(1/2) m_eta^2 eta^2, shifting eta -> eta - c_deta a creates a mass mixing term
    # + m_eta^2 c_deta eta a! Instead, in the mass-diagonal basis (M_a = diag(m_u, m_d, m_s) e^{i Q_a a/f_a}),
    # Q_a = diag((1+eps)/2, (1-eps)/2, 0) has ZERO derivative coupling AND ZERO eta-a mass mixing because Q_s = 0 and m_u=m_d=0!
    # Wait: let's check both! In Q_a basis, eta only gets shifted by -c_deta a in kinetic term, and to remove eta-a kinetic mixing WITHOUT creating mass mixing, shift a -> a - c_deta eta (which shifts a-pi^0 too? No, m_a = 0 so shifting a leaves potential invariant!!).
    # OH, shifting a -> a - c_deta eta removes da deta AND creates NO mass term because m_a = 0!
    # Wait, shifting eta -> eta - c_deta a creates m_eta^2 c_deta eta a; shifting a -> a - c_deta eta changes (1/2) m_eta^2 eta^2 by 0, and changes nothing at O(1/f_a^2)!!
    # So the CORRECT O(1/f_a) field redefinition in the m_u,m_d->0 limit (with m_s != 0) is:
    #   pi0 -> pi0 - c_dpi0 * a   (Wait: check! m_pi0 = 0 so no mass mixing!)
    #   a   -> a   - c_deta * eta (m_a = 0 so no mass mixing!)
    # WAIT: also check the mass term for eta in the original basis! Since m_eta != 0, in the derivative-coupling basis
    # c_u = (1+eps)/4, c_d = (1-eps)/4, c_s = 0, a couples to pi0, eta via d_mu a (c_dpi0 d^mu pi0 + c_deta d^mu eta).
    # Because m_eta != 0, removing da deta requires shifting a -> a - c_deta eta (leaving L_mass unchanged),
    # which produces an O(1/f_a) kinetic vertex d_mu a [Phi, d^mu Phi] AND shifts pi0 -> pi0 - c_dpi0 a!
    # Wait: shifting a -> a - c_deta eta inserts an eta into a-coupling terms (only O(1/f_a^2)!), so at O(1/f_a) it ONLY removes da deta and adds NO a-K-pi-K vertex!
    # Wait: what about the O(1/f_a) direct vertex from DU3*DUd3 (coefficient of lam^1 in L_mix_s) AND the shift pi0 -> pi0 - c_dpi0 a in L_kin_4(pi0, K, K, pi)?
    # Let's compute the EXACT 6 amplitudes directly in SymPy!
    L_direct_4 = sp.simplify(L_mix_s.coeff(lam, 1) * da / f_a * f_a)  # keep coeff of da (already stripped)
    # Wait: L_mix already has da stripped! Verify lam^1 term is O(Phi^2 * dPhi / f_pi)
    L_direct_4 = sp.expand(L_mix_s.coeff(lam, 1))
    # Also compute pure-meson quartic kinetic term (A = 0) at O(1/f_pi^2):
    L_meson = (f_pi**2 / 4) * (dU3 * dUd3).trace()
    L_meson_4 = sp.expand(sp.expand(L_meson.subs({f_pi: f_pi / lam})).coeff(lam, 4))
    # Wait check coeff of lam^2 vs lam^4: dU3 starts at lam^1 (1/f_pi), so (dU3)^2 starts at lam^2 (1/f_pi^2 -> f_pi^2 cancels!), quartic is lam^4 (1/f_pi^4 -> 1/f_pi^2)!
    # Shift pi0 -> pi0 - c_dpi0*a and dpi0 -> dpi0 - c_dpi0*da in L_meson_4 and extract coeff of (a, da):
    a_sym = sp.Symbol("a_sym", real=True)
    # Wait! Note that shifting pi0 -> pi0 - c_dpi0 * a generates BOTH an a-term AND a da-term!
    # In momentum space, let's collect the EXACT 4-field Lagrangian for (a, K+, K-, pi0) and (a, K+, K0b, pi-) etc.!
    # To avoid confusion, define shift_pi0 = -c_dpi0 (multiply by f_pi/f_a -> remember c_dpi0 = eps*f_pi/(2*f_a))
    theta_pi = -c_dpi0  # = -eps * f_pi / (2 * f_a)
    L_meson_4_s = L_meson_4.subs({f_pi: f_pi}) / f_pi**2  # restore 1/f_pi^2!
    L_direct_4_s = L_direct_4 / f_pi  # restore 1/f_pi!
    #Wait check L_mix_s: since we replaced f_pi -> f_pi/lam, lam^1 means 1/f_pi^1! So L_direct_4 is ALREADY the exact expression with f_pi in denominator!
    # Similarly lam^4 in L_meson_s means 1/f_pi^2! Let's verify explicitly by doing subs(lam, 1)!
    L_meson_4_true = sp.expand(sp.expand(L_meson.subs({f_pi: f_pi / lam})).coeff(lam, 4).subs(f_pi, f_pi)) / f_pi**0
    # Better: just use sp.series(..., lam, 0, 5) directly with numeric/symbolic power check:
    def extract_order(expr, var, power):
        return sp.expand(expr).coeff(var, power)

    # Pure meson quartic: f_pi^2 * (1/f_pi)^4 = 1/f_pi^2, replace f_pi -> 1/lam in (Phi/f_pi), keep f_pi^2 outside:
    U_e = sp.eye(3) + lam * sp.I * Phi + lam**2 * (sp.I * Phi)**2 / 2 + lam**3 * (sp.I * Phi)**3 / 6
    dU_e = lam * sp.I * dPhi + lam**2 * sp.I * (Phi * dPhi + dPhi * Phi) * sp.I / 2
    # Actually just take dU3 with Phi -> lam*Phi, dPhi -> lam*dPhi, A -> lam_a*A, f_pi -> f_pi:
    lam_a = sp.Symbol("lam_a")
    X_l = lam * sp.I * Phi / f_pi
    dX_l = lam * sp.I * dPhi / f_pi
    U_l = sp.eye(3) + X_l + X_l**2 / 2 + X_l**3 / 6
    dU_l = dX_l + (X_l * dX_l + dX_l * X_l) / 2 + (X_l**2 * dX_l + X_l * dX_l * X_l + dX_l * X_l**2) / 6
    Ud_l = sp.eye(3) - X_l + X_l**2 / 2 - X_l**3 / 6
    dUd_l = -dX_l + (X_l * dX_l + dX_l * X_l) / 2 - (X_l**2 * dX_l + X_l * dX_l * X_l + dX_l * X_l**2) / 6
    A_l = lam_a * A
    DU_l = dU_l - sp.I * (A_l * U_l + U_l * A_l)
    DUd_l = dUd_l + sp.I * (A_l * Ud_l + Ud_l * A_l)
    L_l = sp.expand((f_pi**2 / 4) * (DU_l * DUd_l).trace())

    # Check kinetic mixing (lam^1, lam_a^1):
    L_kin_mix = sp.expand(L_l.coeff(lam, 1).coeff(lam_a, 1))
    # Direct a-meson^3 vertex (lam^3, lam_a^1):
    L_dir = sp.expand(L_l.coeff(lam, 3).coeff(lam_a, 1))
    # Pure meson^4 vertex (lam^4, lam_a^0):
    L_m4 = sp.expand(L_l.coeff(lam, 4).coeff(lam_a, 0))
    # Check pure meson mass term (lam^4): -(f_pi^2 B0 / 2) Tr[diag(0,0,m_s)(U_l + Ud_l)]
    M_s = sp.diag(0, 0, m_s)
    # Need X_l^4 term!
    U4_term = X_l**4 / 24 + (-X_l)**4 / 24
    L_mass4 = sp.expand((f_pi**2 * B0 / 2) * (M_s * U4_term).trace()).coeff(lam, 4).subs(B0 * m_s, m_K**2)

    # Pure-meson + axion quartic in the MASS-ROTATION basis (2211.03799 App. C):
    # U = exp(i Phi/f_pi), M_a = diag(m_u, m_d, m_s) * exp(i a Q_a / f_a)
    # Wait: in the derivative-coupling basis A_l = -(da/f_a) diag(cu, cd, 0) with cu=(1+eps)/4, cd=(1-eps)/4:
    # Check our previous channel amplitudes:
    #   a K+ -> pi0 K+:  t/(8 f_a f_pi)
    #   a K+ -> pi+ K0:  sqrt(2) t/(8 f_a f_pi)
    # Summed over all 4 kaons (8 channels): 3 t^2 / (16 f_a^2 f_pi^2) — ZERO eps dependence!
    # WHY? Because in our previous code we set Q_a = diag(c_u, c_d, 0) with c_u+c_d = 1/2, c_u-c_d = eps/2
    # AND set M_s = diag(0, 0, m_s) -> ZERO pi0-a and eta-a mass mixing, AND shifted pi0 -> pi0 + th_pi*a!
    # WAIT: check the sign of the axial transformation!
    # Under q_R -> e^{i a c_q/f_a} q_R, q_L -> e^{-i a c_q/f_a} q_L, U -> e^{i a c_q/f_a} U e^{i a c_q/f_a},
    # so D_mu U = d_mu U - i {d_mu(a c_q/f_a), U} cancels the axial current (d_mu a/f_a) c_q qbar gamma^mu gamma^5 q!
    # Note the chiral Lagrangian for axial external source a_mu = +(d_mu a / f_a) diag(c_u, c_d, c_s) is D_mu U = d_mu U - i {a_mu, U},
    # AND because of the kinetic term +1/2 Tr(dPhi dPhi), shifting pi0 cancels the pi0-a kinetic mixing!
    # CHECK: In the mass-rotation basis M_a = diag(m_u, m_d, m_s) exp(i a / (3 f_a)) (zero derivative coupling, m_u=m_d->0 at fixed eps, m_s fixed!):
    #   - a couples to K via L_mass = (f_pi^2 B0 / 2) Tr[M_a U^dag + U M_a^dag]!
    #   - Quadratic mixing: m_a-pi0 and m_a-eta come from B0 m_q * (a/3f_a) * pi0/f_pi -> ZERO as m_q->0, EXCEPT
    #     diagonalizing the (pi0, eta, a) mass matrix at finite m_u, m_d gives FINITE angles as m_q -> 0:
    #     theta_api = eps f_pi / (2 f_a), theta_aeta = f_pi / (2 sqrt(3) f_a)!
    #   - Wait: in the mass-rotation basis, there is NO L_dir at all, ONLY the shift pi0 -> pi0 + theta_api*a, eta -> eta + theta_aeta*a!
    #   - Let's compute the EXACT 8 channel amplitudes in the MASS-ROTATION basis right here in SymPy (independent cross-check!).
    # Exact mass-matrix diagonalization in 2211.03799 App. C basis: M_a = diag(m_u, m_d, m_s) * exp(i a / (3 f_a))
    # Derive (th_pi_mr, th_eta_mr) directly by solving for vanishing a-pi0 and a-eta mass mixing at m_u, m_d -> 0!
    M_q = sp.diag(m_qsum * (1 - eps) / 2, m_qsum * (1 + eps) / 2, m_s)
    # Use U_exp = I + X_l + X_l^2/2 + X_l^3/6 + X_l^4/24, Ea = I + i a/(3 f_a)
    Ea_l = 1 + lam_a * sp.I * a_sym / (3 * f_a)
    Ead_l = 1 - lam_a * sp.I * a_sym / (3 * f_a)
    U4_l = sp.eye(3) + X_l + X_l**2 / 2 + X_l**3 / 6 + X_l**4 / 24
    Ud4_l = sp.eye(3) - X_l + X_l**2 / 2 - X_l**3 / 6 + X_l**4 / 24
    L_mass_full = sp.expand((f_pi**2 * B0 / 2) * (M_q * Ea_l * Ud4_l + U4_l * M_q * Ead_l).trace())
    # Quadratic mixing terms (lam^1, lam_a^1) and meson masses (lam^2, lam_a^0)
    L_m2 = sp.expand(L_mass_full.coeff(lam, 2).coeff(lam_a, 0))
    L_mix2 = sp.expand(L_mass_full.coeff(lam, 1).coeff(lam_a, 1))
    m_pi0_sq = sp.simplify(-2 * L_m2.coeff(pi0, 2))
    m_eta_sq = sp.simplify(-2 * L_m2.coeff(eta, 2))
    m_pi0_eta = sp.simplify(-L_m2.coeff(pi0, 1).coeff(eta, 1))
    # Solve 2x2 mass mixing system (neglecting O(m_q/m_s)) for (th_pi_mr, th_eta_mr)
    c_a_pi0_3 = L_mix2.coeff(a_sym, 1).coeff(pi0, 1)
    c_a_eta_3 = L_mix2.coeff(a_sym, 1).coeff(eta, 1)
    th_p_sym, th_e_sym = sp.symbols("th_p_sym th_e_sym")
    sol_th = sp.solve(
        [
            -m_pi0_sq * th_p_sym - m_pi0_eta * th_e_sym + c_a_pi0_3,
            -m_pi0_eta * th_p_sym - m_eta_sq * th_e_sym + c_a_eta_3,
        ],
        [th_p_sym, th_e_sym],
    )
    th_pi_mr = sp.simplify(sp.limit(sol_th[th_p_sym], m_qsum, 0))
    th_eta_mr = sp.simplify(sp.limit(sol_th[th_e_sym], m_qsum, 0))
    # Quartic mass term (lam^4, lam_a^0) and direct a-meson^3 mass term (lam^3, lam_a^1) at m_qsum = 0, B0 m_s = m_K^2
    L_mass4_mr = sp.expand(L_mass_full.coeff(lam, 4).coeff(lam_a, 0).subs(m_qsum, 0).subs(B0 * m_s, m_K**2))
    L_mass_dir_mr = sp.expand(L_mass_full.coeff(lam, 3).coeff(lam_a, 1).subs(m_qsum, 0).subs(B0 * m_s, m_K**2))
    L_mr_tot = sp.expand(
        L_mass_dir_mr
        + (sp.diff(L_m4, pi0) * a_sym + sp.diff(L_m4, dpi0) * da) * th_pi_mr
        + (sp.diff(L_m4, eta) * a_sym + sp.diff(L_m4, deta) * da) * th_eta_mr
        + (sp.diff(L_mass4_mr, pi0) * a_sym) * th_pi_mr
        + (sp.diff(L_mass4_mr, eta) * a_sym) * th_eta_mr
    )

    # Check Weinberg-Tomozawa vs mass-rotation basis on all 8 channels!
    # ALSO check derivative-coupling basis with CORRECT signs (notice: earlier th_pi canceled eps in WT term!
    # Let's check exact sum of BOTH bases right here!)
    th_pi = sp.simplify(-L_kin_mix.coeff(da, 1).coeff(dpi0, 1))
    th_eta = sp.simplify(-L_kin_mix.coeff(da, 1).coeff(deta, 1))
    # Note: shifting pi0 -> pi0 + th_pi*a (leaving eta unshifted because m_eta != 0)
    L_tot_a = sp.expand(
        L_dir
        + (sp.diff(L_m4, pi0) * a_sym + sp.diff(L_m4, dpi0) * da) * th_pi
        + (sp.diff(L_mass4, pi0) * a_sym) * th_pi
    )

    # Extract amplitude M(a(k) K(p1) -> pi(p2) K'(p3)), all incoming k+p1+p2+p3=0,
    # k^2=0, p2^2=0, p1^2=p3^2=m_K^2!
    # Mandelstam: s=(k+p1)^2 => k.p1=(s-m_K^2)/2, p2.p3=(s-m_K^2)/2
    #             t=(k+p2)^2 => k.p2=t/2,         p1.p3=(t-2m_K^2)/2
    #             u=(k+p3)^2 => k.p3=(u-m_K^2)/2, p1.p2=(u-m_K^2)/2
    # Note s+t+u = 2 m_K^2!
    s, t, u = sp.symbols("s t u", real=True)
    # Helper: convert monomial in {a_sym, da, Kp, dKp, Km, dKm, K0, dK0, K0b, dK0b, pi0, dpi0, pip, dpip, pim, dpim}
    # for channel (f0=a, f1=K, f2=pi, f3=K') into Feynman rule contribution!
    def extract_amp(expr, f_names, df_names):
        # f_names = [a, K_in, pi_out, K_out]; dot products p_i . p_j for i<j:
        dots = {
            (0, 1): (s - m_K**2) / 2,
            (2, 3): (s - m_K**2) / 2,
            (0, 2): t / 2,
            (1, 3): (t - 2 * m_K**2) / 2,
            (0, 3): (u - m_K**2) / 2,
            (1, 2): (u - m_K**2) / 2,
        }
        # Constant (mass) term:
        amp = sp.simplify(expr.coeff(f_names[0], 1).coeff(f_names[1], 1).coeff(f_names[2], 1).coeff(f_names[3], 1))
        for i in range(4):
            for j in range(i + 1, 4):
                others = [f_names[r] for r in range(4) if r != i and r != j]
                c = expr.coeff(df_names[i], 1).coeff(df_names[j], 1).coeff(others[0], 1).coeff(others[1], 1)
                # Derivative rule: (d_mu f_i)(d^mu f_j) -> -(p_i . p_j)
                amp += c * (-dots[(i, j)])
        return sp.simplify(amp.subs(u, 2 * m_K**2 - s - t))

    # NOTE: all-incoming for a K+ -> pi0 K+ has fields (a, K+, pi0, K-)!
    # Check 6 channels:
    # 1. a K+ -> pi0 K+   : (a, Kp, pi0, Km)
    # 2. a K+ -> pi+ K0   : (a, Kp, pim, K0b)  [since outgoing pi+ created by pim, outgoing K0 created by K0b]
    # 3. a K0 -> pi0 K0   : (a, K0, pi0, K0b)
    # 4. a K0 -> pi- K+   : (a, K0, pip, Km)
    # 5. a K0b -> pi0 K0b : (a, K0b, pi0, K0)
    # 6. a K0b -> pi+ K-  : (a, K0b, pim, Kp)
    # (Plus K- channels equal K+ channels by C symmetry: a K- -> pi0 K-, a K- -> pi- K0b)
    channels = [
        ("a K+ -> pi0 K+",   [a_sym, Kp, pi0, Km],   [da, dKp, dpi0, dKm]),
        ("a K+ -> pi+ K0",   [a_sym, Kp, pim, K0b],  [da, dKp, dpim, dK0b]),
        ("a K0 -> pi0 K0",   [a_sym, K0, pi0, K0b],  [da, dK0, dpi0, dK0b]),
        ("a K0 -> pi- K+",   [a_sym, K0, pip, Km],   [da, dK0, dpip, dKm]),
        ("a K0b -> pi0 K0b", [a_sym, K0b, pi0, K0],  [da, dK0b, dpi0, dK0]),
        ("a K0b -> pi+ K-",  [a_sym, K0b, pim, Kp],  [da, dK0b, dpim, dKp]),
        ("a K- -> pi0 K-",   [a_sym, Km, pi0, Kp],   [da, dKm, dpi0, dKp]),
        ("a K- -> pi- K0b",  [a_sym, Km, pip, K0],   [da, dKm, dpip, dK0]),
    ]
    amps = {}
    amps_mr = {}
    Msq_6 = sp.Integer(0)
    Msq_8 = sp.Integer(0)
    Msq_8_mr = sp.Integer(0)
    for name, fn, dfn in channels:
        amp = extract_amp(L_tot_a, fn, dfn)
        amp_mr = extract_amp(L_mr_tot, fn, dfn)
        amps[name] = str(sp.factor(amp))
        amps_mr[name] = str(sp.factor(amp_mr))
        Msq_8 += amp**2
        Msq_8_mr += amp_mr**2
        if "K-" not in name:
            Msq_6 += amp**2
    Msq_6 = sp.simplify(Msq_6)
    Msq_8 = sp.simplify(Msq_8)
    Msq_8_mr = sp.simplify(Msq_8_mr)
    mass4_pi0_check = sp.simplify(sp.diff(L_mass4, pi0))
    basis_diff = sp.simplify(Msq_8 - Msq_8_mr)

    # Compare with Notari-Rompineve-Villadoro 2211.03799 Eq. (C.1):
    # |M_{aK->piK}|^2 = 3 t^2 / (16 f_pi^2 f_a^2) * (1 - eps^2) + (s - m_K^2)(s + t - m_K^2) / (2 f_pi^2 f_a^2) * eps^2
    nrv_eqC1 = (
        3 * t**2 * (1 - eps**2) / (16 * f_pi**2 * f_a**2)
        + (s - m_K**2) * (s + t - m_K**2) * eps**2 / (2 * f_pi**2 * f_a**2)
    )
    resid_6_vs_nrv = sp.simplify(Msq_6 - nrv_eqC1)
    resid_8_vs_nrv = sp.simplify(Msq_8 - nrv_eqC1)
    ratio_8_eps0 = sp.simplify(Msq_8.subs(eps, 0) / nrv_eqC1.subs(eps, 0))
    ratio_8_eps1 = sp.simplify(Msq_8.subs(eps, 1) / nrv_eqC1.subs(eps, 1))
    # Compare mass-basis 8ch against NRV 2211.03799 Eq. (C.1) AND exact corrected formula (1 + eps^2)!
    nrv_eqC1_corrected = (
        3 * t**2 * (1 + eps**2) / (16 * f_pi**2 * f_a**2)
        + (s - m_K**2) * (s + t - m_K**2) * eps**2 / (2 * f_pi**2 * f_a**2)
    )
    resid_8_mr_vs_nrv = sp.simplify(Msq_8_mr - nrv_eqC1)
    resid_8_mr_vs_corrected = sp.simplify(Msq_8_mr - nrv_eqC1_corrected)
    ratio_8_mr_eps0 = sp.simplify(Msq_8_mr.subs(eps, 0) / nrv_eqC1.subs(eps, 0))
    ratio_8_mr_eps1 = sp.simplify(Msq_8_mr.subs(eps, 1) / nrv_eqC1.subs(eps, 1))
    # Also compute exact eps=0 and eps=1 Mandelstam polynomials
    return {
        "theta_pi_from_kin_mix": str(th_pi),
        "theta_eta_from_kin_mix": str(th_eta),
        "theta_pi_from_mass_diag": str(th_pi_mr),
        "theta_eta_from_mass_diag": str(th_eta_mr),
        "channel_amplitudes_deriv_basis": amps,
        "channel_amplitudes_mass_basis": amps_mr,
        "Msq_sum_8ch_deriv_basis": str(sp.factor(Msq_8)),
        "Msq_sum_8ch_mass_basis": str(sp.factor(Msq_8_mr)),
        "deriv_vs_mass_basis_diff": str(basis_diff),
        "Msq_sum_6ch_deriv_basis": str(sp.factor(Msq_6)),
        "nrv_2211_03799_eqC1": str(nrv_eqC1),
        "nrv_2211_03799_eqC1_corrected": str(nrv_eqC1_corrected),
        "resid_8ch_deriv_vs_nrv": str(resid_8_vs_nrv),
        "resid_8ch_mass_vs_nrv": str(resid_8_mr_vs_nrv),
        "resid_8ch_mass_vs_corrected": str(resid_8_mr_vs_corrected),
        "ratio_8ch_over_nrv_eps0": str(ratio_8_eps0),
        "ratio_8ch_over_nrv_eps1": str(ratio_8_eps1),
        "ratio_8ch_mass_over_nrv_eps0": str(ratio_8_mr_eps0),
        "ratio_8ch_mass_over_nrv_eps1": str(ratio_8_mr_eps1),
        "mass4_d_pi0_nonzero": bool(mass4_pi0_check != 0),
    }


def main() -> None:
    out_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data")
    os.makedirs(out_dir, exist_ok=True)
    su2 = build_su2_chiral_audit()
    su3 = build_su3_ak_pi_k_audit()
    payload = {
        "problem": "PC-013785",
        "module": "derive_chiral_amplitudes",
        "su2_axion_pion": su2,
        "su3_axion_kaon": su3,
    }
    out_path = os.path.join(out_dir, "chiral_derivation_audit.json")
    with open(out_path, "w") as f:
        json.dump(payload, f, indent=2, sort_keys=True)
    repo_root = os.path.dirname(out_dir)
    print(f"Wrote {os.path.relpath(out_path, repo_root)}")
    print(f"  SU(2) pipi_00pp_LO_resid = {su2['pipi_00pp_LO_resid']}, kin4_resid = {su2['kin_4_commutator_resid']}")
    print(f"  SU(2) api_0pp_LO_resid = {su2['api_0pp_LO_resid']}")
    print(f"  SU(2) api_000_bose_cancellation_proven = {su2['api_000_bose_cancellation_proven']}")
    print(f"  SU(2) dalitz xi_max = {su2['dalitz_xi_max']}, xi/(1-2xi) = {su2['dalitz_xi_over_1m2xi_exact']} ({su2['dalitz_xi_over_1m2xi_float']:.6f})")
    print(f"  SU(2) pw_exact / NRV Eq.(D.8) = {su2['pw_exact_over_nrv_2211_03799_eqD8']}")
    print(f"  SU(2) Bianchini Eq.(11) resid = {su2['bianchini_2310_08169_eq11_resid']}")
    print(f"  SU(3) deriv vs mass basis diff = {su3['deriv_vs_mass_basis_diff']}")
    print(f"  SU(3) 8ch deriv = {su3['Msq_sum_8ch_deriv_basis']}")
    print(f"  SU(3) 8ch mass  = {su3['Msq_sum_8ch_mass_basis']}")
    print(f"  SU(3) ratio 8ch/NRV (eps=0,1) = ({su3['ratio_8ch_over_nrv_eps0']}, {su3['ratio_8ch_over_nrv_eps1']})")


if __name__ == "__main__":
    main()
