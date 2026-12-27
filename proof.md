# PC-013785 — Momentum-Resolved Thermal QCD Axion Production Through the Crossover

**Classification:** `partial result` (direct-physics track; zero toy-script audit)  
**Domain:** $N_f = 2+1+1$ thermal QCD at $\mu_B = 0$, $150\,\mathrm{MeV} \le T \le 2\,\mathrm{GeV}$, ultrarelativistic light cone $\omega = k = |\mathbf{k}|$, $0.1 \le k/T \le 10$  
**Operator:** $q(x) = \frac{\alpha_s}{8\pi} G^a_{\mu\nu}(x)\tilde{G}^{a\mu\nu}(x)$, $\mathcal{L}_{\mathrm{int}} = (a/f_a) q(x)$

## 1. Executive Summary and Honest Scope

This work directly advances the open physics core of **Physics Commons problem `PC-013785`** without auditing any synthetic benchmark script. A full continuum-extrapolated, physical-mass $N_f = 2+1+1$ lattice QCD reconstruction of $\Gamma^<_{\mathrm{top}}(k,k;T)$ across $150\,\mathrm{MeV} \le T \le 2\,\mathrm{GeV}$ and $0.1 \le k/T \le 10$ remains an open research-frontier problem and is **not** claimed here. Instead, we establish six mutually verified direct-physics advances built directly on primary open-access literature (2010–2026):

1. **Cross-literature convention unification and 13 verified primary-source findings (`E1`–`E13`)** covering arXiv `1008.4528`, `1310.6982`, `2108.04259`, `2211.03799`, `2211.05073`, `2308.01287`, `2310.08169`, `2404.06113`, `2601.08221`, `2604.07256`, `2608.12066`, and `2610.01925`, alongside 8 `VERIFIED_EXACT` control checks.
2. **Missing factor of 2 in `2610.01925` Eq. (5.2) and exact 1-loop/2-loop $\overline{\mathrm{MS}}$ scale-dependence study (revision-1 correction):** Eq. (5.2) omits the factor of 2 in $|\sigma(k,k)| = 2\rho_\chi(k,k)$ (and writes $T$ instead of $T^3$). Reported on its own at `2610.01925`'s quoted $\alpha_s = 0.30$, restoring this factor doubles the constant-$\gamma(2\pi)$ benchmark from $0.03845\,T^4$ ($+0.47\sigma$) to **$0.07690\,T^4$ ($+7.10\sigma$ above $H_E^{(0,1)} = -0.0357(58)\,T^4$)**, while the algebraic matching root is $\alpha_s^{\mathrm{match}} = 0.23863 \in [0.22629, 0.24963]$ ($1\sigma$). *(Revision 1 withdraws the earlier claim that $\alpha_s(2\pi T) \approx 0.24$ is the two-loop value providing a compensating two-loop match:)* for pure glue ($N_c = 3$, $N_f = 0$, $\beta_0 = 11/(4\pi)$, $\beta_1 = 51/(8\pi^2)$, $T_c/\Lambda_{\overline{\mathrm{MS}}} = 1.24$, $T = 1.5\,T_c$), $\alpha_s(2\pi T) = 0.23234$ is the **one-loop** value; **two-loop** $\overline{\mathrm{MS}}$ yields $\alpha_s(2\pi T) = 0.17283$ (exact implicit) / $0.16890$ (asymptotic), where constant-$\gamma(2\pi)$ with the factor of 2 gives $|H_E^{(0,1)}|/T^4 = \mathbf{0.01223}$ (**$-4.05\sigma$**) / $\mathbf{0.01133}$ (**$-4.20\sigma$**), roughly $4\sigma$ below the lattice. Across $\mu \in [\pi T, 4\pi T]$ at two loops, $|H_E^{(0,1)}|/T^4$ spans $0.03043$ to $0.00613$ (exact implicit, $4.96\times$ swing) and $0.02982$ to $0.00565$ (asymptotic, $5.28\times$ swing), demonstrating severe renormalization-scale sensitivity rather than a parameter-free two-loop match.
3. **First direct execution of the `2610.01925` Sec. 5.2 Euclidean-moment cross-check against `2608.12066` Table I (Bonanno et al., Aug 2026):** Integrating the published Backus–Gilbert HLT pure-glue data at $T = 1.24\,T_c$ through the Neubauer–Moore subtraction kernels gives $|H_E^{(0,1)}|/T^4 = 0.5959 \pm 0.0644$ (**$0.3624 \pm 0.0241$ on $p/T \in [0, 9.42]$ alone**, even dropping the UV tail), exceeding `2610.01925` ($T = 1.5\,T_c$) by **$16.69\times$** (**$10.15\times$** without tail) — and exceeding even a flat-at-$\Gamma_S(1.5\,T_c) \approx 0.045\,T^4$ benchmark ($0.1414\,T^4$) by $4.2\times$. Because the temperatures differ ($1.24\,T_c$ vs $1.5\,T_c$), a matched-temperature lattice benchmark is required to separate critical-vicinity enhancement from HLT high-frequency smearing bias.
4. **New model-independent, analytic-continuation-free Stieltjes/Markov/duality bounds** answering the open phenomenological question in `2610.01925` Sec. 6, certified in 80-digit outward-rounded `python-flint` Arb interval arithmetic (plus a **1- and 2-moment** lower-bound no-go theorem restricted to $H_E^{(0,1)}$ and $H_E^{(0,1,2)}$, accompanied by an explicit 3-moment counterexample showing uniqueness and positive infimum, and an exact 4D-Laplace harmonicity proof of $\mathcal{O}(t_f)$ flow-time invariance).
5. **First-principles SymPy SU(2) and SU(3) $\chi$PT derivations** proving exact zero residuals for LO $\pi^0\pi^0\to\pi^+\pi^-$ and $a\pi^0\to\pi^+\pi^-$, the exact $a\pi^0 \to \pi^0\pi^0$ Bose-symmetry cancellation theorem (`2211.05073` App. D vs `2211.03799`), the exact Dalitz extremum $\xi_{\max}/(1-2\xi_{\max}) = 1/9$ (refuting `1/11` in `2211.03799` Eq. (B.6)), exact SU(2) isospin partial-wave completeness (catching the $32\times$ missing square in `2211.03799` Eq. (D.8) and confirming `2310.08169` Eq. (11)), and exact 2×2 SU(3) mass-matrix diagonalization for $aK \to \pi K$ catching the $(1-\epsilon^2) \to (1+\epsilon^2)$ sign error in `2211.03799` Eq. (C.1) (`1.567\times` on the $t^2$ term at $\epsilon = 0.47$).
6. **Outward-rounded 80-digit Arb certifications** of `2601.08221` App. C (`c_B`, `c_F`, far-UV constants, $\mathcal{O}(g)$ soft shift), `1008.4528` $k_{\mathrm{cut}}$ cancellation and yield prefactors, cosmological conversion constants, a zero-parameter elastic-unitarity ceiling on $a\pi \to \pi\pi$ at $T = 150\,\mathrm{MeV}$, and momentum-resolved Boltzmann $\Delta N_{\mathrm{eff}}$ sensitivity across $T = 2\,\mathrm{GeV} \to 150\,\mathrm{MeV}$.

---

## 2. Canonical Problem Definition and Cross-Literature Convention Dictionary

The target `PC-013785` observables at $\omega = k = |\mathbf{k}|$ are:

$$
\Gamma^<_{\mathrm{top}}(k, k; T) = \int d^4x\, e^{i k(t - \hat{\mathbf{k}}\cdot\mathbf{x})} \langle q(0) q(t,\mathbf{x}) \rangle_T = 2 n_B(k/T)\,\mathrm{Im}\,G_R^{\mathrm{top}}(k, k; T),
$$

$$
f_a^2 \Gamma^<(k, T) = \frac{\Gamma^<_{\mathrm{top}}(k, k; T)}{2k}, \qquad f_a^2 \frac{d\Gamma_a}{d^3\mathbf{k}} = \frac{\Gamma^<_{\mathrm{top}}(k, k; T)}{(2\pi)^3 2k},
$$

with $n_B(x) = (e^x - 1)^{-1}$. Note the exact KMS relation between creation ($\Gamma^<$) and destruction ($\Gamma^>$) rates:

$$
\Gamma^>_{\mathrm{top}}(\omega, k; T) = e^{\omega/T}\Gamma^<_{\mathrm{top}}(\omega, k; T) = \frac{2\,\mathrm{Im}\,G_R^{\mathrm{top}}(\omega, k; T)}{1 - e^{-\omega/T}}.
$$

At $\omega = k = 10T$, the KMS factor is $e^{10} = 22{,}026.47$. Table 1 unifies every primary source onto $\Gamma^<_{\mathrm{top}}(k,k;T)$.

| Source | Reported symbol | $q$ Hermiticity / normalization | Exact map to $\Gamma^<_{\mathrm{top}}(k,k;T)$ |
| :--- | :--- | :--- | :--- |
| `PC-013785` | $\Gamma^<_{\mathrm{top}}(k,k;T)$ | $(\alpha_s/8\pi) G\tilde{G}$, Hermitian | $1$ |
| `2610.01925` | $\sigma(k,k)$ | $(1/32\pi^2)\varepsilon\mathrm{Tr} GG$, anti-Hermitian | $-\sigma(k,k)/(e^{k/T}-1)$ |
| `2608.12066` | $\Gamma_{\mathrm{top}}(p,p) = 2\rho/(1-e^{-p/T})$ | $(1/32\pi^2)\varepsilon\mathrm{Tr} GG$, Hermitian | $e^{-k/T}\Gamma_{\mathrm{top}}(k,k)$ |
| `2601.08221` | $\rho_\chi(k,k)$, $\gamma(k)$ | $(\alpha_s/16\pi)\varepsilon FF$, Hermitian | $2\rho_\chi(k,k)/(e^{k/T}-1)$ |
| `2211.03799` | $\Gamma^>_{\mathrm{top}}(k,k)$ | $(\alpha_s/8\pi) G\tilde{G}$, Hermitian | $e^{-k/T}\Gamma^>_{\mathrm{top}}(k,k)$ |
| `2310.08169` | $\Gamma_a = \mathrm{Im}\,\Pi_a^R/(E f_a^2)$ | $(\alpha_s/8\pi) G\tilde{G}$, Hermitian | $2 k f_a^2 n_B(k/T)\Gamma_a$ |
| `2604.07256` | $\Gamma^>_{\mathrm{top}}(k,T)$ | $(g^2/32\pi^2) G\tilde{G}$, Hermitian | $e^{-k/T}\Gamma^>_{\mathrm{top}}(k,T)$ |
| `2108.04259` | $\gamma_a = dN/(dV\,dt)$ | $(\alpha_s/8\pi) G\tilde{G}$, Hermitian | $\int \frac{d^3k}{(2\pi)^3 2k f_a^2}\Gamma^<_{\mathrm{top}}$ |

In particular, comparing `2601.08221` Eqs. (2.2), (2.3), (3.11), (3.12), (4.1) with `2610.01925` Eq. (1.3) and `2608.12066` Eq. (5) fixes unambiguously:

$$
|\sigma(\omega, k)| = 2\rho_\chi(\omega, k) = 2\rho(\omega, k),
$$

where for `2601.08221` with $m_E^2 = \frac{N_c + N_f/2}{3}(4\pi\alpha_s)T^2$:

$$
\frac{\rho_\chi(k,k)}{k} = \frac{(N_c^2-1)\alpha_s^3(N_c + N_f/2)T^3}{3(4\pi)^2}\,\gamma(k/T).
$$

---

## 3. Analytic-Continuation-Free Euclidean-to-Lightcone Theorems

Define the non-negative dimensionless spectral measure for $x = \omega'/T \in (0,\infty)$:

$$
d\mu(x) \equiv \frac{1}{\pi T^4}\frac{|\sigma(xT, xT)|}{x}\,dx \ge 0.
$$

The subtracted Euclidean light-cone Matsubara correlators of `2610.01925` Eqs. (2.14)–(2.15) are then exact positive integrals:

$$
M_1 \equiv \frac{|H_E^{(0,1)}|}{T^4} = \int_0^\infty h^{(0,1)}(x)\,d\mu(x), \qquad M_2 \equiv \frac{|H_E^{(0,1,2)}|}{T^4} = \int_0^\infty w(x)\,h^{(0,1)}(x)\,d\mu(x),
$$

with $a_1 = 2\pi$, $a_2 = 4\pi$, $h^{(0,1)}(x) = \frac{a_1^2}{x^2+a_1^2}$, and $w(x) = \frac{a_2^2}{x^2+a_2^2} \in (0,1]$.

### Theorem 1 (Strict Ordering and Monotonicity Dichotomy of $R_{012}$)

For any nontrivial $d\mu \ge 0$, $0 < M_2 < M_1$, so $R_{012} \equiv M_2/M_1 \in (0,1)$. Moreover, letting $s(x) \equiv |\sigma(xT,xT)|/(x T^3)$:

- If $s(x) \equiv \mathrm{const}$, then $R_{012} = \frac{a_2}{a_1 + a_2} = \frac{2}{3}$ exactly.
- If $s(x)$ is monotonically non-decreasing (hard/perturbative UV growth), then $R_{012} \le \frac{2}{3}$ (strict if non-constant).
- If $s(x)$ is monotonically non-increasing (pion/IR-dominated UV suppression), then $R_{012} \ge \frac{2}{3}$ (strict if non-constant).

*Proof.* Write $R_{012} - \frac{2}{3} = \frac{1}{M_1}\int_0^\infty h^{(0,1)}(x)\big[w(x) - \frac{2}{3}\big] s(x)\,\frac{dx}{\pi}$. Note $\int_0^\infty h^{(0,1)}(x)\big[w(x) - \frac{2}{3}\big]\,dx = 0$, and $w(x) - \frac{2}{3}$ changes sign exactly once, from $+$ to $-$, at $x_c = a_2/\sqrt{2} = 2\sqrt{2}\pi$. Replacing $s(x)$ by $s(x) - s(x_c)$ gives $\big[w(x)-\frac{2}{3}\big]\big[s(x)-s(x_c)\big] \le 0$ for non-decreasing $s$ and $\ge 0$ for non-increasing $s$. $\square$

### Theorem 2 (Model-Independent Variational Upper Bounds from Euclidean Moments)

Let $d\nu(x) \equiv h^{(0,1)}(x)\,d\mu(x)/M_1$ be a probability measure on $(0,\infty)$ with $\int w(x)\,d\nu(x) = R_{012}$. The total axion number-production ($p=0$) and energy-injection ($p=1$) rates satisfy:

$$
\frac{f_a^2 \gamma_a^{\mathrm{tot}}}{T^4} = \frac{M_1}{4\pi}\int_0^\infty \phi_0(x)\,d\nu(x), \qquad \frac{f_a^2 \dot{\rho}_a}{T^5} = \frac{M_1}{4\pi}\int_0^\infty \phi_1(x)\,d\nu(x),
$$

where $\phi_p(x) \equiv \frac{x^{2+p}}{e^x - 1}\big(1 + \frac{x^2}{4\pi^2}\big)$. For **any** $(\alpha,\beta) \in \mathbb{R}^2$ such that $\alpha + \beta w(x) \ge \phi_p(x)$ for all $x \in [0,\infty)$:

$$
\frac{f_a^2 \mathcal{O}_p}{T^{4+p}} \le \frac{\alpha + \beta R_{012}}{4\pi}\,M_1, \qquad \kappa_{\mathrm{eff}} \equiv \frac{f_a^2 \overline{\Gamma}_a}{T^3} \le \frac{\pi}{\zeta(3)}\frac{\alpha + \beta R_{012}}{4}\,M_1.
$$

We certify these global inequalities with **no ansatz and no analytic continuation** using outward-rounded 80-digit `python-flint` Arb adaptive interval bisection over $x \in [0, 40]$ plus the analytic tail bound $\phi_p(x) \le 2 x^{4+p} e^{-x}$ for $x \ge 40$:

- **1-moment certified bounds ($\beta = 0$):**
  - $p = 0$: $C_0^{(1)} = 0.694294782907$ ($x^* = 1.79224444$), $C_0^{(1)}/(4\pi) = 0.0552502233313$ (`certified = True`, 71,658 Arb intervals).
  - $p = 1$: $C_1^{(1)} = 1.75587286265$ ($x^* = 3.30860264$), $C_1^{(1)}/(4\pi) = 0.139727922766$ (`certified = True`, 124,174 Arb intervals).
  - 2-moment optimal supporting lines (`12/12` `certified = True` across $R_{012} \in \{0.25, 0.4258, 0.50, 0.60, 0.6667, 0.75\}$ for both $p=0$ and $p=1$): at fixed noiseless $R_{012} = 0.4258$, the kernel factor tightens to $0.0240232405233\,M_1$ ($2.30\times$ below $C_0^{(1)}/(4\pi)$ for $p=0$) and $0.0638726650225\,M_1$ ($2.19\times$ below $C_1^{(1)}/(4\pi)$ for $p=1$); see below for full uncertainty propagation of $H_E^{(0,1,2)} = -0.0152(91)\,T^4$.
- **Instantiated on `2610.01925` pure-glue $T = 1.5\,T_c$ ($M_1 = 0.0357(58)$, $M_2 = 0.0152(91)$, $R_{012} = 0.4258(264)$):**
  - 1-moment: $f_a^2\gamma_a^{\mathrm{tot}}/T^4 \le 0.001972 \pm 0.000320$ ($+1\sigma$: $0.002293$, $+2\sigma$: $0.002613$), $\kappa_{\mathrm{eff}} \le \mathbf{0.01619 \pm 0.00263}$ ($+1\sigma$: $\mathbf{0.01883}$, $+2\sigma$: $\mathbf{0.02146}$); $f_a^2\dot{\rho}_a/T^5 \le 0.004988 \pm 0.000810$.
  - 2-moment (globally valid certified line $\alpha = 10^{-5}$, $\beta = 0.708959473400$ for $p=0$; $\alpha M_1$ is only $0.0033\%$ of $\alpha M_1 + \beta M_2$ at central values, so the ceiling is essentially proportional to $M_2$):
    - Central ($M_2 = 0.0152$): $f_a^2\gamma_a^{\mathrm{tot}}/T^4 \le 0.000858 \pm 0.000513$, $\kappa_{\mathrm{eff}} \le \mathbf{0.00704 \pm 0.00422}$ ($2.30\times$ below central 1-moment `0.01619` **only at fixed central $M_2$**).
    - $+1\sigma$ ($M_2 = 0.0243$): $f_a^2\gamma_a^{\mathrm{tot}}/T^4 \le 0.001371$, $\kappa_{\mathrm{eff}} \le \mathbf{0.01126}$ (**$1.44\times$** vs central 1-moment `0.01619`; $1.67\times$ vs joint $+1\sigma$ 1-moment `0.01883`).
    - $+2\sigma$ ($M_2 = 0.0334$): $f_a^2\gamma_a^{\mathrm{tot}}/T^4 \le 0.001884$, $\kappa_{\mathrm{eff}} \le \mathbf{0.01547}$ (**$1.05\times$** vs central 1-moment `0.01619`; $1.39\times$ vs joint $+2\sigma$ 1-moment `0.02146`).
    - *(For $p=1$, $\alpha = 10^{-5}$, $\beta = 1.88501075810$: $f_a^2\dot{\rho}_a/T^5 \le 0.002280 \pm 0.001365$; $M_2 + 1\sigma$: `0.003645` [`1.37×` vs central 1-moment], $M_2 + 2\sigma$: `0.005010` [`1.00×` vs central 1-moment].)*
    - *(Revision 2 withdraws the unqualified "`2.30x sharper`" phrasing for `2610.01925`: once the $\pm 0.0091$ uncertainty on $H_E^{(0,1,2)}$ is propagated, the 2-moment gain over the central 1-moment bound `0.0162` shrinks to `1.44x` at $+1\sigma$ and `1.05x` at $+2\sigma$.)*
  - *Phenomenological answer to `2610.01925` Sec. 6:* If physical $N_f = 2+1+1$ QCD carried the pure-glue $1.5\,T_c$ value of $|H_E^{(0,1)}|/T^4$, this single Euclidean lattice moment would already exclude the $\kappa = 0.1$ benchmark of `2211.03799` by $>5.3\times$ at $+1\sigma$ ($6.17\times$ central, $4.66\times$ at $+2\sigma$) without any analytic continuation.

### Theorem 3 (1- and 2-Moment Lower-Bound No-Go Theorem; Failure for $\ge 3$ Moments)

For an unrestricted non-negative measure $d\mu \ge 0$ constrained by **at most the first two** rational Matsubara moments — either $H_E^{(0,1)}$ alone, or the pair $(H_E^{(0,1)}, H_E^{(0,1,2)})$ with $0 < R_{012} < 1$ — $\inf f_a^2\gamma_a^{\mathrm{tot}}/T^4 = 0$ (and $\inf f_a^2\dot{\rho}_a/T^5 = 0$) identically.

*Proof.* Because $\phi_p(0) = 0$ and $\lim_{x\to\infty}\phi_p(x) = 0$, for $M_1$ alone the single-atom measure $d\nu_\varepsilon = \delta(x - \varepsilon)$ satisfies $\int \phi_p\,d\nu_\varepsilon = \phi_p(\varepsilon) \to 0$. For the pair $(M_1, M_2)$ with $0 < R_{012} < 1$, choose $\varepsilon > 0$ small enough that $w_2(\varepsilon^{-1}) < R_{012} < w_2(\varepsilon)$ (where $w_k(x) = \frac{(2\pi k)^2}{x^2+(2\pi k)^2}$); the two-atom probability measure $d\nu_\varepsilon = p_\varepsilon\delta(x - \varepsilon) + (1 - p_\varepsilon)\delta(x - \varepsilon^{-1})$ with $p_\varepsilon = \frac{R_{012} - w_2(\varepsilon^{-1})}{w_2(\varepsilon) - w_2(\varepsilon^{-1})} \in (0, 1)$ matches both $(M_1, M_2)$ identically while sending $\int \phi_p\,d\nu_\varepsilon = p_\varepsilon\phi_p(\varepsilon) + (1 - p_\varepsilon)\phi_p(\varepsilon^{-1}) \to 0$ as $\varepsilon \to 0^+$. A nonzero lower bound from one or two moments therefore requires an additional IR/UV regularity or monotonicity prior. $\square$

*Remark (Failure for $\ge 3$ moments — Revision 2 correction):* The earlier statement extending this theorem to any finite set of $n$ moments is **false** for $n \ge 3$ because the two-atom measure matches only two moments. Explicitly, let $(H_E^{(0,1)}, H_E^{(0,1,2)}, H_E^{(0,1,2,3)})$ be generated by $d\nu = h^{(0,1)}d\mu/M_1 = \delta(x - 2)$. SymPy confirms identically (`sympy_resid = 0` in `data/euclidean_lightcone_bounds.json`) that
$$
P(x) = \frac{(x^2 - 4)^2}{(x^2 + 16\pi^2)(x^2 + 36\pi^2)} = 1 - \left(\frac{13}{4} + \frac{1}{2\pi^2}\right) w_2(x) + \frac{81\pi^4 + 18\pi^2 + 1}{36\pi^4}\, w_2(x) w_3(x).
$$
Since $P(x) \ge 0$ on $[0, \infty)$ and vanishes solely at $x = 2$, any probability measure matching those three moments satisfies $\int P(x)\,d\nu(x) = 0$ and must equal $d\nu = \delta(x - 2)$ uniquely. Hence the infimum is strictly positive: $f_a^2\gamma_a^{\mathrm{tot}}/T^4 = \frac{\phi_0(2)}{4\pi}\,M_1 = 0.054869047193945\,M_1 \approx 0.055\,M_1 > 0$ ($\kappa_{\mathrm{eff}} = 0.45051\,M_1$).

### Theorem 4 (Exact 4D-Laplace Harmonicity and $\mathcal{O}(t_f)$ Flow-Time Invariance)

For $K_n(\tau, r) = \cos(\omega_n\tau)\frac{\sinh(\omega_n r)}{\omega_n r}$, SymPy confirms identically $\Delta_4 K_n = (\partial_\tau^2 + \partial_r^2 + \frac{2}{r}\partial_r) K_n = 0$. Consequently, the mean-value property of 4D harmonic functions implies $\int_{S^3} d\Omega_4\,K_n(x-y) = K_n(x)$ for any $\mathrm{O}(4)$-invariant gradient-flow smearing kernel $S(y)$, so leading flow artifacts cancel identically at $\mathcal{O}(t_f)$ and emerge only at $\mathcal{O}(t_f^2 T^2)$. Furthermore, the small-separation subtraction $1 - K_1(\tau, r)$ vanishes upon $S^3$ angular averaging at both $\mathcal{O}(\omega_1^2)$ (exact residual `0`) and $\mathcal{O}(\omega_1^4)$ (exact residual `0`).

---

## 4. Quantitative Cross-Check: `2610.01925` vs `2608.12066` vs `2601.08221`

| Determination / Model | $T/T_c$ ($N_f$) | $|H_E^{(0,1)}|/T^4$ | $|H_E^{(0,1,2)}|/T^4$ | $R_{012}$ | Ratio to `2610.01925` |
| :--- | :---: | :---: | :---: | :---: | :---: |
| `2610.01925` lattice (Neubauer & Moore) | $1.50$ ($0$) | $0.0357(58)$ | $0.0152(91)$ | $0.426(264)$ | $1.00\times$ |
| `2608.12066` Method 1, $[0, 9.42]$ only | $1.24$ ($0$) | $0.3624(241)$ | $0.3193(216)$ | $0.881$ | **$10.15\times$** |
| `2608.12066` Method 1, + flat UV tail | $1.24$ ($0$) | $0.5959(644)$ | $0.3852(282)$ | $0.646$ | **$16.69\times$** |
| `2608.12066` Method 2, $[0, 7.85]$ only | $1.24$ ($0$) | $0.2762(366)$ | $0.2495(328)$ | $0.904$ | **$7.74\times$** |
| `2608.12066` Method 2, + flat UV tail | $1.24$ ($0$) | $0.4979(838)$ | $0.3235(425)$ | $0.650$ | **$13.95\times$** |
| Flat $\Gamma_S/T^4 = 0.0687$ (`2608` $p=0$) | $1.24$ ($0$) | $0.2158$ | $0.1439$ | $0.667$ | $6.04\times$ |
| Flat $\Gamma_S/T^4 = 0.045$ (est. $1.5\,T_c$) | $1.50$ ($0$) | $0.1414$ | $0.0942$ | $0.667$ | $3.96\times$ |
| `2601.08221` NLO PT, fixed $\alpha_s = 0.30$ (`2610` choice) | $1.50$ ($0$) | $0.0789$ | $0.0503$ | $0.638$ | $2.21\times$ ($+7.10\sigma$ const-$\gamma$ vs $+0.47\sigma$ w/o $2\times$) |
| `2601.08221` NLO PT, 1-loop $\overline{\mathrm{MS}}$, $\mu = \pi T$ ($\alpha_s = 0.3236$) | $1.50$ ($0$) | $0.1018$ (`0.0992` const) | $0.0650$ | $0.639$ | $2.85\times$ ($+10.95\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 1-loop $\overline{\mathrm{MS}}$, $\mu = 2\pi T$ ($\alpha_s = 0.2323$) | $1.50$ ($0$) | $0.0335$ (`0.0327` const) | $0.0212$ | $0.634$ | $0.94\times$ ($-0.53\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 1-loop $\overline{\mathrm{MS}}$, $\mu = 4\pi T$ ($\alpha_s = 0.1812$) | $1.50$ ($0$) | $0.0147$ (`0.0143` const) | $0.0092$ | $0.631$ | $0.41\times$ ($-3.69\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop exact $\overline{\mathrm{MS}}$, $\mu = \pi T$ ($\alpha_s = 0.2275$) | $1.50$ ($0$) | $0.0312$ (`0.0304` const) | $0.0198$ | $0.634$ | $0.87\times$ ($-0.91\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop exact $\overline{\mathrm{MS}}$, $\mu = 2\pi T$ ($\alpha_s = 0.1728$) | $1.50$ ($0$) | $0.0125$ (`0.0122` const) | $0.0079$ | $0.630$ | $0.35\times$ ($-4.05\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop exact $\overline{\mathrm{MS}}$, $\mu = 4\pi T$ ($\alpha_s = 0.1401$) | $1.50$ ($0$) | $0.0063$ (`0.0061` const) | $0.0039$ | $0.627$ | $0.18\times$ ($-5.10\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop asymp $\overline{\mathrm{MS}}$, $\mu = \pi T$ ($\alpha_s = 0.2261$) | $1.50$ ($0$) | $0.0306$ (`0.0298` const) | $0.0194$ | $0.634$ | $0.86\times$ ($-1.01\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop asymp $\overline{\mathrm{MS}}$, $\mu = 2\pi T$ ($\alpha_s = 0.1689$) | $1.50$ ($0$) | $0.0116$ (`0.0113` const) | $0.0073$ | $0.630$ | $0.33\times$ ($-4.20\sigma$ const-$\gamma$) |
| `2601.08221` NLO PT, 2-loop asymp $\overline{\mathrm{MS}}$, $\mu = 4\pi T$ ($\alpha_s = 0.1366$) | $1.50$ ($0$) | $0.0058$ (`0.0056` const) | $0.0036$ | $0.627$ | $0.16\times$ ($-5.18\sigma$ const-$\gamma$) |

*(Pure-glue $\overline{\mathrm{MS}}$ running inputs certified in `data/arb_perturbative_certs.json` and `data/euclidean_lightcone_bounds.json`: $N_c = 3$, $N_f = 0$, $T = 1.5\,T_c$, $T_c/\Lambda_{\overline{\mathrm{MS}}} = 1.24$ ($T/\Lambda_{\overline{\mathrm{MS}}} = 1.86$), $\mu^2\,d\alpha_s/d\mu^2 = -\beta_0\alpha_s^2 - \beta_1\alpha_s^3$ with $\beta_0 = 11/(4\pi) = 0.875352$, $\beta_1 = 51/(8\pi^2) = 0.645923$ ($\beta_1/\beta_0^2 = 102/121$), and $L = \ln(\mu^2/\Lambda_{\overline{\mathrm{MS}}}^2)$. Prescriptions: 1-loop $\alpha_s^{(1)} = 1/(\beta_0 L)$; 2-loop exact implicit $\frac{1}{\beta_0\alpha_s} + \frac{\beta_1}{\beta_0^2}\ln\!\frac{\beta_0\alpha_s}{1+(\beta_1/\beta_0)\alpha_s} = L$; 2-loop asymptotic $\alpha_s^{(2)} = \frac{1}{\beta_0 L}\big(1 - \frac{\beta_1}{\beta_0^2}\frac{\ln L}{L}\big)$. Constant-$\gamma(2\pi)$ values with exact factor of 2 at fixed $\alpha_s = 0.30$: $|H_E^{(0,1)}|/T^4 = 0.07690$ ($+7.10\sigma$) vs $0.03845$ ($+0.47\sigma$) without the factor of 2; algebraic matching root $\alpha_s^{\mathrm{match}} = 0.23863 \in [0.22629, 0.24963]$ ($1\sigma$). Revision 1 withdraws the previous mislabeling of $\alpha_s(2\pi T) \approx 0.24$ as two-loop: at $\mu = 2\pi T$, `0.2323` is one-loop, while two-loop gives `0.1728`/`0.1689` ($\sim 4\sigma$ below lattice).)*

---

## 5. Primary-Source Findings (`E1`–`E13`) and `VERIFIED_EXACT` Controls

See `data/primary_source_audit.json` for machine-checked JSON records.

- **E1 (`2610.01925`, Sec. 2.2 line 253):** States $\mathrm{Im}\,H_R(\omega) = 2\sigma(\omega,\omega)$ instead of exact $\frac{1}{2}\sigma(\omega,\omega)$ ($4\times$ error, contradicting Eq. (2.6) Kramers–Kronig).
- **E2 (`2610.01925`, Eq. (2.11) line 298):** Second equality writes $-2\pi f_a^2$ instead of $-4\pi f_a^2$ ($2\times$ error relative to Eq. (2.3)). First equality is exact.
- **E3 (`2610.01925`, Sec. 5.2, Eq. (5.2) line 836 & line 844):** Omits the factor of 2 in $|\sigma(k,k)| = 2\rho_\chi(k,k)$ and writes $T$ instead of $T^3$. Reported on its own at `2610.01925`'s quoted $\alpha_s = 0.30$, restoring the factor of 2 shifts the constant-$\gamma(2\pi)$ estimate from $0.03845\,T^4$ ($+0.47\sigma$) to $0.07690\,T^4$ ($+7.10\sigma$ above lattice $0.0357(58)\,T^4$), with algebraic matching root $\alpha_s^{\mathrm{match}} = 0.23863 \in [0.22629, 0.24963]$ ($1\sigma$). *(Revision 1 withdraws the earlier claim of a two-loop resolution at $\alpha_s(2\pi T) \approx 0.24$.)* For pure glue ($N_f = 0$, $T = 1.5\,T_c$, $T_c/\Lambda_{\overline{\mathrm{MS}}} = 1.24$, $\beta_0 = 11/(4\pi)$, $\beta_1 = 51/(8\pi^2)$), $\alpha_s(2\pi T) = 0.23234$ is the **one-loop** value; **two-loop** $\overline{\mathrm{MS}}$ gives $\alpha_s(2\pi T) = 0.17283$ (exact implicit; $|H_E^{(0,1)}|/T^4 = 0.01223$, $-4.05\sigma$) or $0.16890$ (asymptotic; $0.01133$, $-4.20\sigma$), with $\mu = (\pi, 2\pi, 4\pi)T$ spanning $0.03043 / 0.01223 / 0.00613$ (exact implicit) and $0.02982 / 0.01133 / 0.00565$ (asymptotic); see Section 4 table.
- **E4 (`2608.12066`, Table I lines 194–196):** $L/r_0 = 1.141, 1.139, 1.140$ and $r_0 T = 3.507, 3.513, 3.508$ are inconsistent with $N_s(a/r_0) = 4.676, 4.684, 4.678$ and $1/(N_\tau a/r_0) = 0.8554, 0.8540, 0.8551$ by $4.10\times$ (while preserving $LT = 4.000$); the bottom sub-table $a, L, T$ is self-consistent with $r_0 = 0.4720\,\mathrm{fm}$.
- **E5 (`2608.12066`, Eq. (5) line 140 & Eq. (12) line 221):** Spurious $\sum_x$ on RHS of local $q_L(x)$; KMS convention reports $\Gamma^>_{\mathrm{top}}$ rather than `PC-013785`'s $\Gamma^<_{\mathrm{top}}$ (factor $e^{10} = 22{,}026.47$ at $k = 10T$).
- **E6 (`2601.08221`, Table 2 line 2676):** Transcribes `2308.01287` Table II at $T = 0.300\,\mathrm{GeV}$ as $0.165 \pm 0.049$ instead of $0.165(40)$ ($22.5\%$ inflated uncertainty).
- **E7 (`2604.07256`, Sec. 4.2 lines 781–782):** Spurious $\zeta(3)/\pi^2 = 0.12179$ in $R(T) = W_a/n_a^{\mathrm{eq}}$ ($8.211\times$ underestimate of the SU(3) HTL formula) and reuse of the $(N_c=3, n_f=6)$ prefactor for SU(2) ($48/15 = 3.20\times$ overestimate of the SU(2) prefactor).
- **E8 (`2310.08169`, Eq. (5) line 224 & App. A.3 lines 325, 327):** Writes $dY_a/dt = (\overline{\Gamma}_a/H)(Y_a^{\mathrm{eq}} - Y_a)$ (dimensional mismatch and missing entropy-dilution factor) and states $|\mathbf{k}_s| = \mathcal{O}(1/(\alpha_s T))$ in text (inverted size vs momentum) while integrating up to $3\alpha_s T$ in Eq. (13).
- **E9 (`2211.03799`, Eq. (D.8) line 502):** Drops the square on `32` in $\frac{1}{2}\frac{32\pi^2}{3}(\dots)$ vs exact $\frac{1}{2}\frac{(32\pi)^2}{3}(\dots)$ ($32\times$ error).
- **E10 (`2211.03799`, Eq. (B.6) line 421):** States $\xi/(1-2\xi) \le 1/11$; exact SymPy Dalitz minimization proves $\xi_{\max} = 1/11$ at $(s,t,u) = (4, -\frac{1}{2}, -\frac{1}{2})m_\pi^2$, so $\xi_{\max}/(1-2\xi_{\max}) = 1/9 = 11.11\% > 10\%$.
- **E11 (`2610.01925` vs `2608.12066`):** Quantitative $16.69\times$ ($10.15\times$ tail-truncated) pure-glue moment tension (Table above).
- **E12 (`2211.03799` vs `2211.05073`):** Symbolic proof of exact LO $a\pi^0 \to \pi^0\pi^0$ Bose-symmetry cancellation (`2211.05073` App. D footnote).
- **E13 (`2211.03799`, App. C Eq. (C.1) line 446):** Writes $\frac{3t^2}{16 f_\pi^2 f_a^2}(1 - \epsilon^2) + \frac{(s-m_K^2)(s+t-m_K^2)}{2 f_\pi^2 f_a^2}\epsilon^2$ instead of exact $\frac{3t^2}{16 f_\pi^2 f_a^2}(1 + \epsilon^2) + \frac{(s-m_K^2)(s+t-m_K^2)}{2 f_\pi^2 f_a^2}\epsilon^2$ summed over all 4 kaon species (8 channels). Verified by exact SymPy 2×2 SU(3) mass-matrix diagonalization in the $m_u, m_d \to 0$ fixed-$\epsilon$ limit (`resid_8ch_mass_vs_corrected = 0`); at $\epsilon = 1$ ($m_u = 0$), $a K^+ \to \pi^0 K^+$ gives $t/(4 f_a f_\pi) \neq 0$, confirming the $t^2$ term cannot vanish. At $\epsilon = 0.47$, $(1+\epsilon^2)/(1-\epsilon^2) = 1.5671\times$.

**`VERIFIED_EXACT` controls:** `1008.4528` $k_{\mathrm{cut}}$ cancellation (`denom = 24576`), `2108.04259` `75.6` (exact `74.845` at $g_{*s}=43/11$, `75.379` at $3.93$), `2211.03799` `0.027` (`0.026772`), `2310.08169` Eq. (11) (`resid = 0`) and $(11/4)g_{*s}(T_{\mathrm{CMB}}) = 10.75$, `2601.08221` Eqs. (C.7) & (C.10) (`c_B, c_F, -0.992309, -0.054922`), `2604.07256` $Y_{\mathrm{eq}} = 2.601\times 10^{-3}$.

---

## 6. Certified Perturbative, Chiral, and Crossover Boltzmann Results

Exact certified outputs from `run_v2` are recorded in `data/chiral_derivation_audit.json`, `data/arb_perturbative_certs.json`, `data/euclidean_lightcone_bounds.json`, and `data/crossover_boltzmann_map.json`. Key highlights (updated post-`run_v2`):

- **Outward-rounded Arb (`ctx.dps = 80`) constants for `2601.08221` App. C:**
  - $c_B = [-0.2920850 \pm 6.14\times 10^{-8}]$ (published `-0.292085`, `agrees = True`), $c_F = [0.0484891 \pm 5.86\times 10^{-8}]$ (published `0.0484891`, `agrees = True`),
  - $c_{\mathrm{UV}, N_c} = [-0.992309 \pm 2.14\times 10^{-7}]$ (published `-0.992309`, `agrees = True`), $c_{\mathrm{UV}, N_f} = [-0.0549225 \pm 5.36\times 10^{-8}]$ (published `-0.054922` via outer minus sign, `agrees = True`),
  - $\mathcal{O}(g)$ soft factor $(10 + 3\pi^2 - 4\ln 2)/(16\pi) = [0.7328334013747925 \pm 3.58\times 10^{-18}]$.
- **Momentum-resolved Boltzmann $\Delta N_{\mathrm{eff}}$ sensitivity ($T = 2\,\mathrm{GeV} \to 150\,\mathrm{MeV}$, $f_a(T_i) = 0$):**
  - At $m_a = 0.04\,\mathrm{eV}$ ($f_a = 1.425\times 10^8\,\mathrm{GeV}$): assembled momentum-resolved gives $\Delta N_{\mathrm{eff}} = 0.08891$ (distortion $0.9635$), hard-NLO-only gives $0.03730$ ($2.38\times$ smaller, distortion $1.2061$), varying $\phi_M \in [0.1, 10]$ spans $[0.06654, 0.09823]$ ($\Delta(\Delta N_{\mathrm{eff}}) = 0.03169$, comparable to CMB-S4 sensitivity), and the pure-glue `2610.01925` 1-moment / 2-moment ceiling gives $0.04344$ / $0.02507$ (central $M_2$; $M_2+1\sigma$: $0.03496$, $M_2+2\sigma$: $0.04237$).
  - At $m_a = 0.08\,\mathrm{eV}$ ($f_a = 7.125\times 10^7\,\mathrm{GeV}$): assembled momentum-resolved gives $\Delta N_{\mathrm{eff}} = 0.12784$ vs hard-NLO-only $0.08305$, $\phi_M \in [0.1, 10]$ spans $[0.10938, 0.13458]$, and `2610.01925` 1-moment / 2-moment ceiling gives $0.07172$ / $0.05599$ (central $M_2$; $M_2+1\sigma$: $0.06515$, $M_2+2\sigma$: $0.07089$).
- **Zero-parameter elastic-unitarity ceiling on $a\pi \to \pi\pi$ at $T = 150\,\mathrm{MeV}$:**
  Using `2310.08169` Eq. (11) with $|\sin\delta^I_l| \le 1$ (Maxwell–Boltzmann final-state baseline, exact `acosh(sqrt(s/a))` phase-space integral), $f_a^2 \Gamma^<_{\mathrm{unit}}/T^3$ peaks at $k/T = 0.3$ ($0.4876$), equals $0.1967$ at $k/T = 1.0$, and falls below LO $\chi$PT at $k/T = 10.0$ (`1.922e-6` vs `3.309e-6`, `unit/LO = 0.5810`), proving rigorously without external phase-shift fits that un-unitarized LO $\chi$PT violates elastic $S+P$-wave unitarity in the momentum-resolved Boltzmann tail.
- **SU(3) $aK \to \pi K$ exact result (`E13`):** First-principles SymPy 2×2 mass-matrix diagonalization in `2211.03799` App. C's basis ($m_u, m_d \to 0$, fixed $\epsilon$) yields exact zero residual against $\frac{3t^2(1+\epsilon^2)}{16 f_a^2 f_\pi^2} + \frac{\epsilon^2(s-m_K^2)(s+t-m_K^2)}{2 f_a^2 f_\pi^2}$ across all 4 kaon species (8 channels), catching the $(1-\epsilon^2) \to (1+\epsilon^2)$ sign error in `2211.03799` Eq. (C.1) (`1.5671\times` on the $t^2$ term at $\epsilon = 0.47$). Note that the $Q_a = \mathrm{diag}((1+\epsilon)/2, (1-\epsilon)/2, 0)$ derivative-coupling check reproduces the $\epsilon = 0$ limit identically (`ratio = 1` across 8 channels; `7/12` for the 6-channel subset).

---

## 7. Open Frontier Roadmap

Resolving `PC-013785` in full requires: (1) matched-temperature quenched benchmarks comparing `2608.12066` (HLT Backus–Gilbert) directly against `2610.01925` (Euclidean light-cone moments $H_E^{(0,1)}, H_E^{(0,1,2)}$) at both $1.24\,T_c$ and $1.5\,T_c$; (2) continuum-extrapolated $N_f = 2+1+1$ lattice ensembles ($N_\tau \ge 16$, dynamical charm above $\sim 1\,\mathrm{GeV}$) computing both $H_E^{(0,1)}, H_E^{(0,1,2)}$ and momentum-resolved $G_E(\tau, p)$ over $150\,\mathrm{MeV} \le T \le 2\,\mathrm{GeV}$; and (3) joint constrained spectral inversion enforcing exact positivity, KMS, UV asymptotics (`2601.08221`), low-$T$ chiral/unitarity bounds (`2211.03799`, `2211.05073`), and exact `2610.01925` moment constraints simultaneously.
