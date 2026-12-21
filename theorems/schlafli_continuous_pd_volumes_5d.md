# Continuous-$p$ Schläfli / Bloch–Wigner Volume Curves & Continuous-$d$ Dimensional Derivatives for Catalan's $G$, Gieseking's $L(2, \chi_{-3})$, Euler–Mascheroni $\gamma$, and $\zeta(3)$ in Ethan Louderback's 5D Master Space $\mathcal{M}_5$

> *Direct foundations:* [`sophomores_dream_gieseking_pipi_pade_5d.md`](file:///D:/Math/operator_theory/theorems/sophomores_dream_gieseking_pipi_pade_5d.md) (flagship third-integer $W(D_5)$ ${}_7F_6(1)$ benchmark $\Theta_{\mathrm{can}}^{\mathrm{sharp}}(L(2, \chi_{-3})) = \mathbf{0.745961}$ vs. Catalan $\Theta_{\mathrm{can}}(G) = \mathbf{0.677400}$, and Paper 18's scale-invariant $\Theta_{\mathrm{can}}$ guard), [`hyperbolic_tilings_simplex_arithmetics_5d.md`](file:///D:/Math/operator_theory/theorems/hyperbolic_tilings_simplex_arithmetics_5d.md) (universal regular-simplex Gram determinant, 3D ideal $\{3, 3, 6\}$ / $\operatorname{PSL}_2(\mathbb{Z}[\omega])$ Eisenstein honeycomb, 4D compact $\{3, 3, 3, 5\}$ on $\mathbb{H}^4$, and Baker independence of tiling geodesic lengths), and [`fractal_continuous_dimension_arithmetics_5d.md`](file:///D:/Math/operator_theory/theorems/fractal_continuous_dimension_arithmetics_5d.md) (continuous-$d$ unit-ball/sphere volumes, exact $+2$ peak shift $n_{\mathrm{sph}}^* \equiv n_{\mathrm{ball}}^* + 2$, and the universal $(d - 1)(d - 2)$ Einstein–Finsler phase boundary).  
> *Verification script:* [`verify_schlafli_continuous_pd_volumes_5d.py`](file:///D:/Math/operator_theory/scratch/verify_schlafli_continuous_pd_volumes_5d.py) (**13/13 checks PASSED, 0 FAILED in $17.34\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` symbolic Gram-inverse, Lobachevsky-stationarity, Salem minimal-polynomial, discriminant-ramification, and Kubert relation-matrix proofs; 150–160 dps `mpmath` certifications with residuals down to `7.11e-161` and `1.42e-160`; and exact `Fraction` Type-II simultaneous Hermite–Padé & 1-fold shared-$D_{8n-1}^2$ Legendre-kernel audits).

**Date:** 2026-12-21  
**Scope:** Unifies our discrete hyperbolic tiling and continuous-dimension programs across the **two-parameter continuous $(p, d)$ geometric moduli plane** — polygon/dihedral side-order $p \in \mathbb{R} \cup i\mathbb{R}$ and ambient space dimension $d \in \mathbb{C}$ — to isolate every **unconditional transcendence theorem**, **exact analytic volume bridge**, **quantitative simultaneous Padé exponent**, and sharp **`[NULL]` / `[OPEN]` obstruction** governing Catalan's constant $G = L(2, \chi_{-4})$, Gieseking's Eisenstein constant $L(2, \chi_{-3})$, Euler–Mascheroni $\gamma$, and $\zeta(3)$:

1. **Part I (Front 1 — Continuous Polygon-Side Curve $p \in \mathbb{R} \cup i\mathbb{R}$, Exact Flat-Threshold Laws, Analytic Continuation Across $p = \infty$, & Galois Star-Polygon Duality):**
   - Proves the universal 2D $\{p, q\}$ flat curve $p_{\mathrm{crit}}(q) = \frac{2q}{q - 2}$ (identifying $q = 5 \implies p_{\mathrm{crit}}(5) = \frac{10}{3}$ as the **exact flat star decagram $\{10/3, 5\}$** with $\det G_{\{10/3, 5\}} = 0$!) and the universal $d$D regular-simplex flat law $\det G_{\{3^{d-1}, p\}} = \frac{1 - d\cos(2\pi/p)}{2^d} = 0 \iff p_{\mathrm{crit}}(d) = \frac{2\pi}{\arccos(1/d)} \iff d_{\mathrm{crit}}(p) = \sec(2\pi/p)$ — proving **unconditional irrationality** (via a 4-line self-contained mod-$q$/mod-$2$ Chebyshev proof for EVERY integer $d \ge 3$) AND **unconditional transcendence** $p_{\mathrm{crit}}(d) \in \mathbb{T}$ (via **Gelfond–Schneider 1934** for EVERY rational $d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\}$, certified to 150 dps at $d = 3, 4$ with `err = 7.11e-161`!), together with the exact asymptotic series $p_{\mathrm{crit}}(d) = 4 + \frac{8}{\pi d} + \frac{16}{\pi^2 d^2} + (\frac{32}{\pi^3} + \frac{4}{3\pi})d^{-3} + \dots$.
   - Analytically continues both 2D $\{p, q\}$ and $d$D $\{3^{d-1}, p\}$ smoothly across the Farey/apeirogon cusp $p = \infty$ ($w = 1/p^2 = 0$) onto the imaginary axis $p = i\tau$ ($\tau > 0$), where $\cos(\frac{\pi}{i\tau}) = \cosh(\frac{\pi}{\tau}) > 1$: derives exact truncated orthogonal geodesic lengths $\ell_{2\mathrm{D}}(\tau) = 2\operatorname{arcosh}(\frac{\cosh(\pi/\tau)}{\sin(\pi/q)})$, $d_\perp(H_0, H_1) = \frac{\pi}{\tau}$, $\sinh d(H_{\mathrm{trunc}}, H_2) = \frac{\cos(\pi/q)}{\sinh(\pi/\tau)}$ (with exact complex continuation $r_{\mathrm{in}}(i\tau) = d(H_{\mathrm{trunc}}, H_2) + i\frac{\pi}{2}$!), and the unified $d$D simplex edge length $\cosh\ell_d(\alpha) = \frac{\cos\alpha}{|1 - (d - 1)\cos\alpha|}$ (`err = 1.56e-159` at $\{3, 3, 3, 5\} \implies \cosh\ell_4 = \phi^3$!).
   - Certifies **exact Galois star-polygon duality** $p = m/k$ across $\operatorname{Gal}(\mathbb{Q}(\cos\frac{2\pi}{m})/\mathbb{Q})$ for $m \in \{5, 7, 8, 10, 12\}$: exact minimal polynomials $\Psi_m(x)$ of $2\cos(2\pi/m)$ pair every convex hyperbolic tiling with positive-definite spherical star conjugates (and exact flat $\{10/3, 5\}$ at $m = 10, q = 5$!).
2. **Part II (Front 2 — Continuous-$p$ 3D Hyperbolic Volume Curves, Exact Schläfli ODE, Unconditional Baker Independence of Derivatives, Kubert Identities, & Simultaneous $p = 12$ Padé Wall):**
   - Certifies to 150 dps (`max_err = 1.42e-160`) the exact 3D hyperbolic volume constants: $V_{\mathrm{tet}} = 3\Lambda(\frac{\pi}{3}) = \operatorname{Cl}_2(\frac{\pi}{3}) = \frac{3}{2}\operatorname{Cl}_2(\frac{2\pi}{3}) = \mathbf{\frac{3\sqrt{3}}{4} L(2, \chi_{-3})}$, $V_{\mathrm{fig8}} = 6\Lambda(\frac{\pi}{3}) = 2 V_{\mathrm{tet}}$, $V_{\mathrm{oct}} = 8\Lambda(\frac{\pi}{4}) = \mathbf{4 G}$ (regular ideal octahedron), and $V_{\mathrm{pyr}} = 4\Lambda(\frac{\pi}{4}) = 2 G$ (regular ideal square pyramid = half-octahedron).
   - Unifies $G$ and $L(2, \chi_{-3})$ on **TWO complementary exact real-analytic curves**:
     - **Curve A (Regular Ideal $p$-gonal Bipyramid $V_{\mathrm{bipyr}}(p) = 2p\Lambda(\frac{\pi}{p})$ for $p \in [3, \infty)$):** Hits $p = 3 \mapsto V_{\mathrm{fig8}} = 2 V_{\mathrm{tet}}$, $p = 4 \mapsto V_{\mathrm{oct}} = 4 G$, $p = 6 \mapsto 6 V_{\mathrm{tet}}$, and $p = 12 \mapsto 2 V_{\mathrm{oct}} + 3 V_{\mathrm{tet}} = 8 G + \frac{9\sqrt{3}}{4} L(2, \chi_{-3})$!
     - **Curve B (Unified Regular Compact / Truncated Hyperideal Tetrahedron $V_3(p)$ for $p \in [p_{\mathrm{crit}}(3), \infty]$):** Interpolates continuously and monotonically from **$V_3(p_{\mathrm{crit}}(3)) = 0$** through the ideal cusp **$V_3(6) = V_{\mathrm{tet}} = \frac{3\sqrt{3}}{4} L(2, \chi_{-3})$** all the way to **$V_3(\infty) = V_{\mathrm{oct}} = 4 G$**! Proves in 10 self-contained lines the exact closed-form Lobachevsky formula AND the unified Schläfli ODE $\frac{dV_3}{dp} = \frac{6\pi}{p^2}\operatorname{arcosh}\!\left(\frac{\cos(2\pi/p)}{|1 - 2\cos(2\pi/p)|}\right)$ (certified to `1.58e-148` at endpoints, `7.36e-91` on the ODE, and `1.38e-74` via definite Schläfli quadrature!).
   - Certifies the exact irreducible minimal polynomials $P_p(x)$ of $y_p := e^{\ell_{\mathrm{edge}}(p)}$ at $p \in \{\frac{11}{2}, 7, 8, 10, 12\}$, certifies **$y_7, y_8, y_{10}$ as Salem numbers**, and proves via an airtight **Galois-inertia + Salem-modulus certificate** ($\mathrm{LC}(P_{12}) = 2$, $43 \parallel \operatorname{disc}(P_7)$, $11 \parallel \operatorname{disc}(P_{10})$) that $\{y_7, y_8, y_{10}, y_{12}\}$ are **unconditionally multiplicatively independent** — proving unconditionally via **Hermite–Lindemann (1882) & Baker (1966)** that $\frac{dV_3}{d\alpha}(p) = -3\ln y_p \in \mathbb{T}$, $\frac{1}{\pi}\frac{dV_3}{dp}(p) \in \mathbb{T}$, all pairwise ratios $\frac{V_3'(p_1)}{V_3'(p_2)} \in \mathbb{T}$, and $\{\pi, V_3'(7), V_3'(8), V_3'(10), V_3'(12)\}$ is **$\overline{\mathbb{Q}}$-linearly independent**, while honestly tagging the raw product $V_3'(p) = \frac{6\pi}{p^2}\ln y_p \in \mathbb{T}$ as **`[PROVED (conditional)]` on Schanuel** / **`[OPEN]` unconditionally**!
   - Certifies the Kubert distribution law to `1.72e-154`, exact Kubert relation-matrix upper bounds $\dim_{\mathbb{Q}} V_m \le \frac{1}{2}\varphi(m)$ for $m \in \{3, 4, 5, 6, 7, 8, 10, 12, 15\}$ (exact $m = 12$ mixing $\Lambda(\frac{\pi}{12}) = \frac{1}{3} G + \frac{3\sqrt{3}}{32} L(2, \chi_{-3})$, $\Lambda(\frac{5\pi}{12}) = \frac{1}{3} G - \frac{3\sqrt{3}}{32} L(2, \chi_{-3})$, `err = 8.74e-157`), and audits **simultaneous multi-point Padé & Legendre-kernel approximation at $p = 12$**: Type-II simultaneous Hermite–Padé collapses to $\Theta_{\mathrm{sim}}(6) = \mathbf{0.01715}$ (Cramer determinant wall), 1-fold shared-$D_{8n-1}^2$ Legendre kernel hits $\Theta_{\mathrm{sim}}^\infty = \mathbf{0.353944} < 0.398674 < 0.425472$, and matched-scale $W(D_5)$ joint LCM hits $\Theta_{\mathrm{sim}} = \mathbf{0.40006} < 0.677400 < \mathbf{0.745961}$ — establishing a sharp **`[NULL]` LCM/Cramer denominator-growth wall**!
3. **Part III (Front 3 — Continuous-$d$ Dimensional Continuation of Ball/Sphere/Simplex Volumes & Epstein–Kronecker–Chowla–Selberg Extraction of $\gamma$, $\ln\pi$, and $\zeta(3)$):**
   - Certifies to 150 dps (`max_err = 4.27e-160`) all first derivatives of $\ln V_{\mathrm{sph}}(d)$ and $\ln V_{\mathrm{ball}}(d)$ at $d = 0, 1, 2, 3, 4$, proving $(\ln V_{\mathrm{sph}})'(2) = \frac{1}{2}(\ln\pi + \gamma)$ and $(\ln V_{\mathrm{sph}})'(1) = \frac{1}{2}(\ln\pi + \gamma + 2\ln 2)$ directly on the $(d - 1)(d - 2) = 0$ phase boundary (with exact transcendental jump $\ln 2 \in \mathbb{T}$!), AND higher derivatives $\frac{d^k}{dd^k}\ln V_{\mathrm{sph}}(d)$ ($k = 2 \dots 6$, `max_err = 3.54e-153`) pulling out $\zeta(2), \zeta(3)$ (**unconditionally irrational** via Apéry 1978!), $\zeta(4), \zeta(5), \zeta(6)$!
   - Certifies the continuous-$d$ **Schläfli–Ruben spherical simplex integral** $F_d(\rho) = \frac{1}{\sqrt{2\pi}}\int_{-\infty}^\infty e^{-t^2/2}\Phi(t\sqrt{\frac{\rho}{1-\rho}})^d\,dt$ across integer and fractional dimensions $d \in \{1, \frac{3}{2}, 2, \frac{5}{2}, 3, 4\}$ (`err = 5.10e-57`).
   - Certifies to 150 dps (`max_err = 3.73e-155`) the Epstein / Dedekind zeta bridge on $\mathbb{Z}[i]$ and $\mathbb{Z}[\omega]$ uniting $s = 2$ Bianchi volumes ($\zeta_{\mathbb{Z}[i]}(2) = \frac{2\pi^2}{3} G$, $\zeta_{\mathbb{Z}[\omega]}(2) = \pi^2 L(2, \chi_{-3})$) with $s = 1$ Kronecker / Chowla–Selberg limits ($\Omega_{\mathbb{Z}[i]} = \frac{4\pi^3}{\Gamma(1/4)^4}$, $\Omega_{\mathbb{Z}[\omega]} = \frac{16\pi^4}{3\sqrt{3}\Gamma(1/3)^6}$): proves **unconditional transcendence** of $\operatorname{Res}_{s=1}\zeta_K(s)$, $|\eta(i)|, |\eta(\omega)|$, and $\Omega_{\mathbb{Z}[i]}, \Omega_{\mathbb{Z}[\omega]}$ via **Chudnovsky (1976)** / **Nesterenko (1996)** while cleanly isolating the **`[OPEN]` logarithm-of-period wall** separating $\gamma$ and $\ln\pi$!
4. **Part IV (Front 4 — Quantitative Transcendence Audit, Consolidated `[NULL]` Wall Atlas, & `[OPEN]` Frontier Scorecard).**

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on first principles and explicitly `[CITED]` proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Proof explicitly contingent on a named open conjecture (notably Schanuel's Conjecture for $\pi \cdot \ln y_p \in \mathbb{T}$ and $\ln\pi \in \mathbb{T}$). |
| **`[PROVED (computer-assisted)]`** | Proof certified by exact `SymPy` symbolic matrix/polynomial/discriminant/rank proofs or exact `Fraction` Padé/integral computations in [`verify_schlafli_continuous_pd_volumes_5d.py`](file:///D:/Math/operator_theory/scratch/verify_schlafli_continuous_pd_volumes_5d.py). |
| **`[CITED]`** | Named proved theorem from the published literature (§0.2) or verified repository monograph. |
| **`[NUMERICAL]`** | High-precision 55–160 dps `mpmath` certification; never substituted for an irrationality or transcendence proof. |
| **`[NULL]`** | Proved impossibility, denominator-growth barrier ($\Theta < 1$ or $\to 0$), non-implication wall (e.g., $V_3'(\alpha) \in \mathbb{T} \not\Rightarrow V_3(\alpha) \in \mathbb{T}$), or honest refutation of a naive attack. |
| **`[OPEN]`** | Open mathematical problem strictly preserved here — notably $G \notin \mathbb{Q}$, $L(2, \chi_{-3}) \notin \mathbb{Q}$, $\gamma \notin \mathbb{Q}$, $\ln\pi \notin \mathbb{Q}$, Milnor's conjecture $\dim_{\mathbb{Q}} V_m = \frac{1}{2}\varphi(m)$ ($m \ge 5$), and unconditional transcendence of $\pi \ln y_p$. |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Exact Statement & Scope Used Here | Provenance |
|---|---|---|
| **Hermite–Lindemann (1882)** | For every $\alpha \in \overline{\mathbb{Q}}^\times$, $e^\alpha \notin \overline{\mathbb{Q}}$ (equivalently $\ln\beta \notin \overline{\mathbb{Q}}$ for every $\beta \in \overline{\mathbb{Q}} \setminus \{0, 1\}$, and $\pi \notin \overline{\mathbb{Q}}$). | `[CITED]` |
| **Gelfond–Schneider (1934)** | For $\alpha \in \overline{\mathbb{Q}} \setminus \{0, 1\}$ and $\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$, $\alpha^\beta \notin \overline{\mathbb{Q}}$ (equivalently $\ln\alpha_1 / \ln\alpha_2 \notin \overline{\mathbb{Q}} \setminus \mathbb{Q}$ for $\alpha_1, \alpha_2 \in \overline{\mathbb{Q}}^\times \setminus \{1\}$). | `[CITED]` |
| **Baker (1966)** | *Linear forms in the logarithms of algebraic numbers*, *Mathematika* **13**, 204–216: If $\alpha_1, \dots, \alpha_m \in \overline{\mathbb{Q}}^\times$ are multiplicatively independent, then $1, \ln\alpha_1, \dots, \ln\alpha_m$ are linearly independent over $\overline{\mathbb{Q}}$. | `[CITED]` |
| **Niven (1956)** | *Irrational Numbers*, Cor. 3.12: $\arccos(r)/\pi \in \mathbb{Q}$ for $r \in \mathbb{Q}$ iff $r \in \{0, \pm\frac{1}{2}, \pm 1\}$. | `[CITED]` |
| **Schläfli (1858) / Milnor (1982, 1994)** | Differential volume law $dV = -\frac{1}{2}\sum_e \ell_e\,d\alpha_e$ for compact (and orthogonally truncated hyperideal) 3D hyperbolic polyhedra; Lobachevsky ideal tetrahedron volume $\operatorname{Vol}(\Delta(\alpha, \beta, \gamma)) = \Lambda(\alpha) + \Lambda(\beta) + \Lambda(\gamma)$. | `[CITED]` |
| **Apéry (1978)** | $\zeta(3) = \sum_{n=1}^\infty n^{-3} \notin \mathbb{Q}$. | `[CITED]` |
| **Chudnovsky (1976) / Nesterenko (1996)** | $\operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \Gamma(1/4)) = 2$ and $\operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \Gamma(1/3)) = 2$ (Chudnovsky 1976); $\pi, e^\pi, \Gamma(1/4)$ and $\pi, e^{\pi\sqrt{3}}, \Gamma(1/3)$ are algebraically independent over $\mathbb{Q}$ (Nesterenko 1996). | `[CITED]` |
| **Kronecker (1863) / Chowla–Selberg (1967)** | First limit formula $E(\tau, s) = \frac{\pi}{s - 1} + 2\pi\bigl(\gamma - \ln 2 - \ln(\sqrt{y}|\eta(\tau)|^2)\bigr) + O(s - 1)$ and CM Dedekind eta evaluations $|\eta(i)| = \frac{\Gamma(1/4)}{2\pi^{3/4}}$, $|\eta(\frac{1+i\sqrt{3}}{2})| = \frac{3^{1/8}\Gamma(1/3)^{3/2}}{2\pi}$. | `[CITED]` |

### 0.3 Master Theorem Index (`13/13` Checks Passed, `0` Failed)

| Part & Theorem | Headline Result | Check (`13/13 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Universal 2D & $d$D Flat-Threshold Curves:** $p_{\mathrm{crit}}(q) = \frac{2q}{q-2}$ ($\{10/3, 5\}$ exact star flat); $\det G_{\{3^{d-1}, p\}} = \frac{1 - d\cos(2\pi/p)}{2^d} \implies p_{\mathrm{crit}}(d) = \frac{2\pi}{\arccos(1/d)} \in \mathbb{T}$ unconditionally for all $d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\}$, with exact asymptotic $4 + \frac{8}{\pi d} + \frac{16}{\pi^2 d^2} + \dots$ | Check `1.1` (`sec err = 7.11e-161`, `SymPy` exact) | `[PROVED (unconditional)]` + `[CITED]` GS 1934 + `[NUMERICAL]` |
| **I · Thm. 1.2** | **Analytic Continuation Across $p = \infty$ to $p = i\tau$:** Smooth bridge in $w = 1/p^2$ across cusp $w = 0$; exact 2D truncated lengths $\ell(\tau) = 2\operatorname{arcosh}(\frac{\cosh(\pi/\tau)}{\sin(\pi/q)})$, $d_\perp = \frac{\pi}{\tau}$, $r_{\mathrm{in}}(i\tau) = d(H_{\mathrm{trunc}}, H_2) + i\frac{\pi}{2}$; unified $d$D simplex edge law $\cosh\ell_d(\alpha) = \frac{\cos\alpha}{|1 - (d-1)\cos\alpha|}$ | Check `1.2` (`SymPy` + `1.56e-159`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **I · Thm. 1.3** | **Exact Galois Star-Polygon Duality ($p = m/k$, $m \in \{5, 7, 8, 10, 12\}$):** Exact $\Psi_m(x)$ minimal polynomials pair convex hyperbolic $\{m, q\}, \{3^{d-1}, m\}$ with spherical star conjugates $(d, 1) \leftrightarrow (d+1, 0)$ (and exact flat $(2, 0, 1)$ at $\{10/3, 5\}$) | Check `1.3` (`SymPy` + 80 dps exact) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **II · Thm. 2.1** | **Unified Volume Constants & Dual Continuous-$p$ Curves (Curve A & Curve B):** $V_{\mathrm{tet}} = 3\Lambda(\frac{\pi}{3}) = \frac{3\sqrt{3}}{4} L(2, \chi_{-3})$, $V_{\mathrm{oct}} = 8\Lambda(\frac{\pi}{4}) = 4 G$; Curve A $V_{\mathrm{bipyr}}(p) = 2p\Lambda(\frac{\pi}{p})$ ($3 \mapsto V_{\mathrm{fig8}}, 4 \mapsto V_{\mathrm{oct}}, 12 \mapsto 2 V_{\mathrm{oct}} + 3 V_{\mathrm{tet}}$); Curve B $V_3(p)$ ($p_{\mathrm{crit}}(3) \mapsto 0$, $6 \mapsto V_{\mathrm{tet}}$, $\infty \mapsto V_{\mathrm{oct}} = 4 G$) with 10-line proof of exact closed form & unified Schläfli ODE | Checks `2.1–2.2` (`1.42e-160`, `1.58e-148`, `7.36e-91`) | `[PROVED (unconditional)]` + `[CITED]` Schläfli / Milnor + `[NUMERICAL]` |
| **II · Thm. 2.2** | **Unconditional Hermite–Lindemann & Baker Independence of Schläfli Derivatives:** Exact irreducible minimal polynomials $P_p(x)$ of $y_p = e^{\ell_{\mathrm{edge}}(p)}$ ($p = \frac{11}{2}, 7, 8, 10, 12$); $y_7, y_8, y_{10}$ certified Salem; Galois-inertia proof of multiplicative independence $\implies \{1, V_3'(7)/\pi, V_3'(8)/\pi, V_3'(10)/\pi, V_3'(12)/\pi\}$ unconditionally $\overline{\mathbb{Q}}$-independent; $V_3'(p) \in \mathbb{T}$ conditional on Schanuel (`[OPEN]` unconditionally) | Check `2.3` (`SymPy` + 80 dps Salem check) | `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` HL / Baker + `[OPEN]` |
| **II · Thm. 2.3** | **Kubert Distribution Identities, $m = 12$ Mixing, & Simultaneous Multi-Point Padé `[NULL]` Wall:** Exact Kubert law (`1.72e-154`), $\dim_{\mathbb{Q}} V_m \le \frac{1}{2}\varphi(m)$ (`SymPy` exact), $\Lambda(\frac{\pi}{12}) = \frac{1}{3} G + \frac{3\sqrt{3}}{32} L(2, \chi_{-3})$; Type-II Hermite–Padé $\Theta_{\mathrm{sim}}(6) = \mathbf{0.01715}$, 1-fold shared-$D_{8n-1}^2$ $\Theta_{\mathrm{sim}}^\infty = \mathbf{0.353944}$, $W(D_5)$ joint LCM $\mathbf{0.40006} < 0.677400 < \mathbf{0.745961}$ (`[NULL]`) | Checks `2.4–2.5` (`8.74e-157`, exact `Fraction`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[OPEN]` |
| **III · Thm. 3.1** | **Continuous-$d$ Ball, Sphere, & Schläfli–Ruben Simplex Dimensional Derivatives:** $(\ln V_{\mathrm{sph}})'(2) = \frac{1}{2}(\ln\pi + \gamma)$, $(\ln V_{\mathrm{sph}})'(1) = \frac{1}{2}(\ln\pi + \gamma + 2\ln 2)$ (transcendental jump $\ln 2 \in \mathbb{T}$); higher $k \ge 2$ derivatives pull out $\zeta(2), \zeta(3)$ (**irrational** via Apéry 1978!), $\zeta(4), \zeta(5), \zeta(6)$; Schläfli–Ruben $F_d(\rho)$ certified on $d \in \{1, \frac{3}{2}, 2, \frac{5}{2}, 3, 4\}$ | Checks `3.1–3.3` (`4.27e-160`, `3.54e-153`, `5.10e-57`) | `[PROVED (unconditional)]` + `[CITED]` Apéry 1978 + `[NUMERICAL]` + `[OPEN]` |
| **III · Thm. 3.2** | **Epstein / Dedekind Zeta Bridge & Chudnovsky Transcendence of Kronecker Limits on $\mathbb{Z}[i], \mathbb{Z}[\omega]$:** Exact $s = 2$ Bianchi volumes & $s = 1$ Kronecker / Chowla–Selberg constants $\Omega_{\mathbb{Z}[i]} = \frac{4\pi^3}{\Gamma(1/4)^4}$, $\Omega_{\mathbb{Z}[\omega]} = \frac{16\pi^4}{3\sqrt{3}\Gamma(1/3)^6} \in \mathbb{T}$ unconditionally via Chudnovsky (1976); honest `[OPEN]` log-of-period wall for $\gamma, \ln\pi$ | Check `3.4` (`3.73e-155`) | `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` Chudnovsky / Nesterenko + `[OPEN]` |

---

## Part I — Front 1: Continuous Polygon-Side Curve $p \in \mathbb{R} \cup i\mathbb{R}$, Exact Flat-Threshold Laws, Analytic Continuation Across $p = \infty$, & Galois Star-Polygon Duality

### 1.1 Theorem 1.1 — Universal 2D & $d$D Flat-Threshold Curves, Unconditional Transcendence of $p_{\mathrm{crit}}(d)$, & Exact Asymptotics

For continuous real parameters $p, q > 2$ and integer dimension $d \ge 2$, consider the 2D regular tiling Coxeter Gram matrix $G_{\{p, q\}}$ of the Schwarz triangle $\Delta(2, p, q)$ and the $(d + 1) \times (d + 1)$ Coxeter Gram matrix $G_{\{3^{d-1}, p\}}$ of the $d$-dimensional regular simplex honeycomb $\{3, \dots, 3, p\}$:
$$G_{\{p, q\}} := \begin{pmatrix} 1 & -\cos\frac{\pi}{p} & 0 \\ -\cos\frac{\pi}{p} & 1 & -\cos\frac{\pi}{q} \\ 0 & -\cos\frac{\pi}{q} & 1 \end{pmatrix}, \qquad
G_{\{3^{d-1}, p\}} := \begin{pmatrix} 1 & -\frac{1}{2} & & & \\ -\frac{1}{2} & 1 & \ddots & & \\ & \ddots & \ddots & -\frac{1}{2} & \\ & & -\frac{1}{2} & 1 & -\cos\frac{\pi}{p} \\ & & & -\cos\frac{\pi}{p} & 1 \end{pmatrix}. \tag{1.1}$$

**Theorem 1.1 (Universal 2D & $d$D Flat-Threshold Laws, Self-Contained Irrationality & Gelfond–Schneider Transcendence of $p_{\mathrm{crit}}(d)$, & Exact Asymptotics; `[PROVED (unconditional)]` + `[CITED]` Gelfond–Schneider 1934 / Niven 1956 + `[NUMERICAL]`, Check `1.1`).**

1. **Universal 2D $\{p, q\}$ Flat Curve & Star-Decagram Threshold (`[PROVED (unconditional)]`):**
   *$\det G_{\{p, q\}} = 1 - \cos^2(\frac{\pi}{p}) - \cos^2(\frac{\pi}{q}) = -\cos(\frac{\pi}{p} + \frac{\pi}{q})\cos(\frac{\pi}{p} - \frac{\pi}{q})$ vanishes along the universal flat curve:*
   $$\boxed{\;p_{\mathrm{crit}}(q) \;=\; \frac{2q}{q - 2} \qquad \Longleftrightarrow \qquad (p - 2)(q - 2) = 4,\;} \tag{1.2}$$
   *with spherical signature $(3, 0)$ for $p < p_{\mathrm{crit}}(q)$, flat Euclidean signature $(2, 0, 1)$ for $p = p_{\mathrm{crit}}(q)$, and hyperbolic signature $(2, 1)$ for $p > p_{\mathrm{crit}}(q)$. In particular, **$q = 5$ forces the exact fractional star-decagram threshold $p_{\mathrm{crit}}(5) = \frac{10}{3}$** ($\det G_{\{10/3, 5\}} \equiv 0$, verified symbolically in Check `1.1`), lying strictly between the spherical icosahedron $\{3, 5\}$ and hyperbolic $\{4, 5\}$!*

2. **Universal $d$D Regular-Simplex Flat Curve (`[PROVED (unconditional)]`):**
   *Using $2\cos^2(\frac{\pi}{p}) = 1 + \cos(\frac{2\pi}{p})$, the exact determinant of $G_{\{3^{d-1}, p\}}$ for EVERY $d \ge 2$ simplifies to the universal cosine law (verified symbolically for $d = 2 \dots 8$ in Check `1.1`):*
   $$\boxed{\;\det G_{\{3^{d-1}, p\}} \;=\; \frac{(d + 1) - 2d\cos^2(\pi/p)}{2^d} \;=\; \frac{1 - d\cos(2\pi/p)}{2^d},\;} \tag{1.3}$$
   *whose zero locus analytically continues to ALL continuous $d > 1$ as the exact flat-threshold curve:*
   $$\boxed{\;p_{\mathrm{crit}}(d) \;=\; \frac{2\pi}{\arccos(1/d)} \qquad \Longleftrightarrow \qquad d_{\mathrm{crit}}(p) \;=\; \sec\!\left(\frac{2\pi}{p}\right).\;} \tag{1.4}$$
   *150-dps certifications (`sec err = 7.11e-161`, Check `1.1`):*
   - $d = 2$: $p_{\mathrm{crit}}(2) = 6$ (Euclidean triangular tiling $\{3, 6\}$);
   - $d = 3$: $p_{\mathrm{crit}}(3) = \texttt{5.1042993121195404131801793791836475}\ldots$ (straddling spherical 600-cell $\{3, 3, 5\}$ and ideal hyperbolic $\{3, 3, 6\}$);
   - $d = 4$: $p_{\mathrm{crit}}(4) = \texttt{4.7667921227156777001633123108360229}\ldots$ (strictly below $p = 5$, opening the compact 4D hyperbolic window for $\{3, 3, 3, 5\}$!).

3. **Unconditional Irrationality & Gelfond–Schneider Transcendence of $p_{\mathrm{crit}}(d)$ (`[PROVED (unconditional)]` + `[CITED]` GS 1934 / Niven 1956):**
   - *Elementary Irrationality for ALL Integers $d \ge 3$:* *Set $\theta_d := \arccos(1/d)$ and $u_n := d^n \cdot 2\cos(n\theta_d) \in \mathbb{Z}$, obeying $u_0 = 2, u_1 = 2, u_{n+1} = 2 u_n - d^2 u_{n-1}$. If an odd prime $q \mid d$, then $u_n \equiv 2^n \not\equiv 0 \pmod q$ for all $n \ge 1$; if $d = 2^k$ ($k \ge 2$), then $w_n := 2^{-n} u_n$ obeys $w_0 = 2, w_1 = 1, w_{n+1} = w_n - (d/2)^2 w_{n-1} \equiv 1 \pmod 2$ for all $n \ge 1$. In BOTH cases $2\cos(n\theta_d) \notin \mathbb{Z}$ for every $n \ge 1$, proving unconditionally $\theta_d / \pi \notin \mathbb{Q}$, hence **$p_{\mathrm{crit}}(d) \notin \mathbb{Q}$ for EVERY integer $d \ge 3$** (verified explicitly through $d = 20$ in Check `1.1`)!*
   - *Unconditional Transcendence for ALL Rational $d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\}$:* *By Niven (1956) (`[CITED]`), $\beta := \arccos(1/d)/\pi \notin \mathbb{Q}$ for every $d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\}$. Meanwhile $(-1)^\beta = e^{i\theta_d} = \frac{1 + i\sqrt{d^2 - 1}}{d} \in \overline{\mathbb{Q}}$. If $\beta$ were algebraic irrational, $(-1)^\beta$ would be transcendental by **Gelfond–Schneider (1934)** (`[CITED]`), a contradiction! Therefore $\beta \in \mathbb{T}$ and hence*
     $$\boxed{\;p_{\mathrm{crit}}(d) \;=\; \frac{2\pi}{\arccos(1/d)} \;\in\; \mathbb{T} \qquad \bigl(\forall\, d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\},\;\; \text{in particular } \forall\, d \in \mathbb{Z}_{\ge 3}\bigr)!\;} \tag{1.5}$$

4. **Exact High-Dimension Asymptotic Expansion (`[PROVED (unconditional)]` + `[NUMERICAL]`):**
   *Expanding $\arccos(1/d) = \frac{\pi}{2} - \frac{1}{d} - \frac{1}{6d^3} - \frac{3}{40 d^5} - \dots$ yields the exact convergent Laurent series for $d > 1$ (certified symbolically in `SymPy` and at $d = 10^4$ to `err = 9.93e-25`, Check `1.1`):*
   $$\boxed{\;p_{\mathrm{crit}}(d) \;=\; 4 + \frac{8}{\pi d} + \frac{16}{\pi^2 d^2} + \left(\frac{32}{\pi^3} + \frac{4}{3\pi}\right)\frac{1}{d^3} + \left(\frac{64}{\pi^4} + \frac{16}{3\pi^2}\right)\frac{1}{d^4} + \left(\frac{128}{\pi^5} + \frac{16}{\pi^3} + \frac{3}{5\pi}\right)\frac{1}{d^5} + O(d^{-6}).\;} \tag{1.6}$$
   *Thus as $d \to \infty$, $p_{\mathrm{crit}}(d) \downarrow 4^+$ monotonically, reflecting the geometric fact that the dihedral angle of a Euclidean $d$-simplex approaches $\frac{\pi}{2}$ (so $4$ simplices asymptotically approach a full $2\pi$ hinge).* $\blacksquare$

---

### 1.2 Theorem 1.2 — Exact Analytic Continuation Across $p = \infty$ to Imaginary $p = i\tau$

What lies **beyond** the ideal apeirogon / Farey cusp $p = \infty$? Introducing the uniformizing coordinate $w := 1/p^2$ ($w > 0$ for real $p$, $w = 0$ for $p = \infty$, $w = -1/\tau^2 < 0$ for purely imaginary $p = i\tau$, $\tau > 0$), we obtain a **real-analytic continuation** across $p = \infty$ into **ultraparallel / orthogonally truncated hyperideal geometry**:
$$\cos\!\left(\frac{\pi}{i\tau}\right) \;=\; \cosh\!\left(\frac{\pi}{\tau}\right) \;>\; 1, \qquad \cos\!\left(\frac{2\pi}{i\tau}\right) \;=\; \cosh\!\left(\frac{2\pi}{\tau}\right) \;>\; 1 \qquad (\tau > 0). \tag{1.7}$$

**Theorem 1.2 (Exact Smooth Analytic Continuation Across $p = \infty$ to $p = i\tau$ in 2D $\{p, q\}$ and $d$D $\{3^{d-1}, p\}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `1.2`).**

1. **2D $\{p, q\}$ Smooth Bridge Across the Farey Cusp $p = \infty$ (`[PROVED (unconditional)]`):**
   *From the exact symbolic inverse $G_{\{p, q\}}^{-1}$ (Check `1.2`), the edge length $\ell_{2\mathrm{D}}$ of the regular polygon $\{p, q\}$ satisfies $\cosh^2(\ell_{2\mathrm{D}}/2) = 1 - 1/G^{00} = \frac{\cos^2(\pi/p)}{\sin^2(\pi/q)}$ identically. In $w = 1/p^2$, $\cos(\pi\sqrt{w}) = \sum_{k=0}^\infty \frac{(-\pi^2 w)^k}{(2k)!}$ is **entire in $w$**, so the edge length*
   $$\boxed{\;\ell_{2\mathrm{D}}(w; q) \;=\; 2\operatorname{arcosh}\!\left(\frac{\cos(\pi\sqrt{w})}{\sin(\pi/q)}\right) \;\xrightarrow{\;p = i\tau\;}\; \ell_{2\mathrm{D}}(i\tau; q) \;=\; 2\operatorname{arcosh}\!\left(\frac{\cosh(\pi/\tau)}{\sin(\pi/q)}\right)\;} \tag{1.8}$$
   *bridges smoothly across the apeirogon cusp $w = 0$ ($\ell_{2\mathrm{D}}(\infty; 3) = 2\operatorname{arcosh}(2/\sqrt{3})$, exact derivative $\left.\frac{d\ell_{2\mathrm{D}}}{dw}\right|_{w=0,\, q=3} = -2\pi^2$ certified from both $w \to 0^+$ and $w \to 0^-$ to `1.79e-38`, Check `1.2`)!*
   *Geometrically, at $p = i\tau$: the polygon-center mirrors $H_0, H_1$ have Gram inner product $-\cosh(\pi/\tau) < -1$, hence are **ultraparallel** at exact orthogonal geodesic distance $d_\perp(H_0, H_1) = \frac{\pi}{\tau}$; simultaneously, the polygon center $v_2 = H_0 \cap H_1$ crosses from timelike ($G^{22} < 0$) through lightlike ($p = \infty$) to **spacelike** ($G^{22} > 0$), spawning a polar truncation geodesic $H_{\mathrm{trunc}} = v_2^\perp$ orthogonal to $H_0, H_1$ at exact distance from $H_2$ given by*
   $$\boxed{\;\sinh d(H_{\mathrm{trunc}}, H_2) \;=\; \frac{\cos(\pi/q)}{\sinh(\pi/\tau)}, \qquad r_{\mathrm{in}}(i\tau) \;=\; d(H_{\mathrm{trunc}}, H_2) + i\frac{\pi}{2}\;} \tag{1.9}$$
   *(exact analytic continuation of the real inradius $\cosh r_{\mathrm{in}}(p) = \frac{\cos(\pi/q)}{\sin(\pi/p)}$ certified to `4.89e-162` at $q = 3, \tau = 2$, Check `1.2`)!*

2. **Universal $d$D Regular-Simplex Facet Gram Inverse & Unified Edge Length Law (`[PROVED (unconditional)]`):**
   *A regular hyperbolic $d$-simplex $T_d(\alpha)$ with all dihedral angles equal to $\alpha = 2\pi/p$ has $(d + 1) \times (d + 1)$ facet Gram matrix $\Gamma_d(\alpha) = (1 + \cos\alpha) I_{d+1} - \cos\alpha\, J_{d+1}$ (eigenvalues $1 + \cos\alpha$ of mult. $d$, and $1 - d\cos\alpha < 0$ of mult. $1$). By Sherman–Morrison (certified symbolically for $d = 2 \dots 5$ in Check `1.2`),*
   $$\bigl(\Gamma_d(\alpha)^{-1}\bigr)_{ii} \;=\; \frac{1 - (d - 1)\cos\alpha}{(1 + \cos\alpha)(1 - d\cos\alpha)}, \qquad \bigl(\Gamma_d(\alpha)^{-1}\bigr)_{ij} \;=\; \frac{\cos\alpha}{(1 + \cos\alpha)(1 - d\cos\alpha)} \quad (i \neq j). \tag{1.10}$$
   *Consequently, $T_d(\alpha)$ traverses **FOUR exact geometric phases** as $\cos\alpha = \cos(2\pi/p)$ increases from $\frac{1}{d}$ past $1$ onto $\cosh(2\pi/\tau) > 1$:*
   - **Compact hyperbolic** ($\frac{1}{d} < \cos\alpha < \frac{1}{d - 1}$, i.e. $p_{\mathrm{crit}}(d) < p < p_{\mathrm{crit}}(d - 1)$): timelike vertices ($\Gamma^{ii} < 0$), exact edge length $\cosh\ell_d^{\mathrm{comp}}(\alpha) = \frac{\cos\alpha}{1 - (d - 1)\cos\alpha}$ (at $d = 4, p = 5$, $\{3, 3, 3, 5\}$ gives $\cosh\ell_4 = \phi^3 = 2 + \sqrt{5}$, certified to `1.56e-159`!);
   - **Ideal hyperbolic** ($\cos\alpha = \frac{1}{d - 1}$, i.e. $p = p_{\mathrm{crit}}(d - 1)$, notably $p = 6$ in $d = 3$!): lightlike vertices ($\Gamma^{ii} = 0$), $\ell_d \to +\infty$;
   - **Orthogonally truncated hyperideal** ($\frac{1}{d - 1} < \cos\alpha < 1$, i.e. $p > p_{\mathrm{crit}}(d - 1)$): spacelike vertices ($\Gamma^{ii} > 0$) truncated orthogonally by polar hyperplanes $H_i = v_i^\perp$, whose connecting truncated edge has exact length $\cosh\ell_d^{\mathrm{trunc}}(\alpha) = \frac{\cos\alpha}{(d - 1)\cos\alpha - 1}$ — **unifying BOTH compact and truncated regimes into ONE single formula**:
     $$\boxed{\;\cosh\ell_d(\alpha) \;=\; \frac{\cos\alpha}{\bigl|1 - (d - 1)\cos\alpha\bigr|} \qquad \left(\frac{1}{d} < \cos\alpha \le 1,\;\; \cos\alpha \neq \frac{1}{d - 1}\right);\;} \tag{1.11}$$
   - **Doubly-truncated ultraparallel ($p = i\tau$, $\cos\alpha = \cosh(2\pi/\tau) > 1$):** Now the $d + 1$ facets themselves become pairwise ultraparallel at exact common perpendicular distance $d_{\mathrm{face}}(\tau) = \operatorname{arcosh}(\cosh(2\pi/\tau)) = \frac{2\pi}{\tau}$, smoothly replacing every ideal/zero-length edge of the $p = \infty$ limit with an orthogonal face-strip of width $2\pi/\tau$! $\blacksquare$

---

### 1.3 Theorem 1.3 — Exact Galois Star-Polygon Duality ($p = m/k$) & Gram Signature Switching

For $m \in \{5, 7, 8, 10, 12\}$, let $\eta_m := 2\cos(2\pi/m)$ with irreducible minimal polynomial $\Psi_m(x) \in \mathbb{Z}[x]$ of degree $\frac{1}{2}\varphi(m)$. The Galois group $\operatorname{Gal}(\mathbb{Q}(\cos\frac{2\pi}{m})/\mathbb{Q}) \cong (\mathbb{Z}/m\mathbb{Z})^\times / \{\pm 1\}$ acts by $\sigma_k(\eta_m) = 2\cos(2\pi k/m)$ ($1 \le k < m/2$, $\gcd(k, m) = 1$), geometrically transforming the convex polygon $\{m, q\}$ (and $d$-simplex $\{3^{d-1}, m\}$) into the **star polygon $\{m/k, q\}$** (and star simplex $\{3^{d-1}, m/k\}$).

**Theorem 1.3 (Exact Galois Star-Polygon Duality & Gram Signature Switching; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `1.3`).**
*Because $\det G_{\{p, q\}} = -\frac{1}{2}\cos(\frac{2\pi}{q}) - \frac{1}{4}\eta_p$ and $\det G_{\{3^{d-1}, p\}} = \frac{1 - \frac{d}{2}\eta_p}{2^d}$ are **exact affine-linear functions of $\eta_p = 2\cos(2\pi/p)$**, applying $\sigma_k \in \operatorname{Gal}(\mathbb{Q}(\eta_m)/\mathbb{Q})$ switches every hyperbolic Lorentzian signature $(d, 1)$ at the convex root $k = 1$ cleanly to a positive-definite spherical signature $(d + 1, 0)$ (or exact flat $(2, 0, 1)$ at the star decagram $\{10/3, 5\}$!) across ALL non-trivial star conjugates $k > 1$ (certified symbolically in `SymPy` and to 80 dps in Check `1.3`):*

| $m$ | Minimal Poly $\Psi_m(x)$ of $2\cos\frac{2\pi}{m}$ | Galois Orbit $\{m/k\}$ | 2D Family $\{m/k, q\}$ Signatures | $d$D Simplex Family Signatures | Geometric / Arithmetic Meaning |
|---:|---|---|---|---|---|
| **$5$** | $x^2 + x - 1$ | $\{5,\; 5/2\}$ | $\{5, 4\}: (2,1) \leftrightarrow \{5/2, 4\}: (3,0)$ | $\{3^3, 5\}: (4,1) \leftrightarrow \{3^3, 5/2\}: (5,0)$ | Vinberg arithmeticity of $\mathbb{H}^4$ 4-simplex $\{3,3,3,5\}$ |
| **$7$** | $x^3 + x^2 - 2x - 1$ | $\{7,\; 7/2,\; 7/3\}$ | $\{7, 3\}: (2,1) \leftrightarrow (3,0), (3,0)$ | $\{3^2, 7\}: (3,1) \leftrightarrow (4,0), (4,0)$ | Hurwitz / Klein Quartic $K_7$ arithmeticity |
| **$8$** | $x^2 - 2$ | $\{8,\; 8/3\}$ | $\{8, 3\}: (2,1) \leftrightarrow \{8/3, 3\}: (3,0)$ | $\{3^2, 8\}: (3,1) \leftrightarrow \{3^2, 8/3\}: (4,0)$ | Pell–NSW octagonal arithmeticity over $\mathbb{Q}(\sqrt{2})$ |
| **$10$** | $x^2 - x - 1$ | $\{10,\; 10/3\}$ | $\{10, 5\}: (2,1) \leftrightarrow \mathbf{\{10/3, 5\}: \text{FLAT }(2,0,1)}$ | $\{3^2, 10\}: (3,1) \leftrightarrow \{3^2, 10/3\}: (4,0)$ | **Exact flat star threshold** $p_{\mathrm{crit}}(5) = \frac{10}{3}$! |
| **$12$** | $x^2 - 3$ | $\{12,\; 12/5\}$ | $\{12, 3\}: (2,1) \leftrightarrow \{12/5, 3\}: (3,0)$ | $\{3^2, 12\}: (3,1) \leftrightarrow \{3^2, 12/5\}: (4,0)$ | Eisenstein/Gaussian $p = 12$ joint level over $\mathbb{Q}(\sqrt{3})$ |

*Proof.* Immediate from the exact identities $\det G_{\{p, q\}} = -\frac{1}{2}\cos(\frac{2\pi}{q}) - \frac{1}{4}\eta_p$ and (1.3), together with root evaluations of $\Psi_m(x)$ certified to `1e-70` in Check `1.3`. $\blacksquare$

---

## Part II — Front 2: Continuous-$p$ 3D Hyperbolic Volume Curves, Exact Schläfli ODE, Baker Independence of Derivatives, Kubert Identities, & Simultaneous $p = 12$ Padé Wall

Define the **Lobachevsky function** $\Lambda(\theta) := -\int_0^\theta \ln|2\sin t|\,dt = \frac{1}{2}\operatorname{Cl}_2(2\theta) = \frac{1}{2}\sum_{n=1}^\infty \frac{\sin(2n\theta)}{n^2}$, which is $\pi$-periodic, odd ($\Lambda(-\theta) = -\Lambda(\theta)$), and vanishes on $\frac{\pi}{2}\mathbb{Z}$.

### 2.1 Theorem 2.1 — Dual Unified Continuous-$p$ 3D Hyperbolic Volume Curves Embedding $G$ and $L(2, \chi_{-3})$

**Theorem 2.1 (Exact 140-dps Volume Constants, Curve A $V_{\mathrm{bipyr}}(p)$, & Curve B $V_3(p)$ With 10-Line Unconditional Proof of Its Unified Schläfli ODE; `[PROVED (unconditional)]` + `[CITED]` Schläfli 1858 / Milnor 1982 + `[NUMERICAL]`, Checks `2.1–2.2`).**

1. **Exact 150-dps Hyperbolic Volume Constants (`max_err = 1.42e-160`, Check `2.1`):**
   *With $G := L(2, \chi_{-4}) = \sum_{n=0}^\infty \frac{(-1)^n}{(2n+1)^2}$ and $L(2, \chi_{-3}) := \sum_{n=0}^\infty \bigl(\frac{1}{(3n+1)^2} - \frac{1}{(3n+2)^2}\bigr)$, the canonical 3D ideal polyhedra satisfy (noting carefully the exact $\frac{3\sqrt{3}}{4}$ Eisenstein factor and the $8\Lambda(\frac{\pi}{4}) = 4 G$ octahedron vs. $4\Lambda(\frac{\pi}{4}) = 2 G$ square-pyramid distinction!):*
   $$\boxed{\;V_{\mathrm{tet}} = 3\Lambda\!\left(\frac{\pi}{3}\right) = \operatorname{Cl}_2\!\left(\frac{\pi}{3}\right) = \frac{3}{2}\operatorname{Cl}_2\!\left(\frac{2\pi}{3}\right) = \frac{3\sqrt{3}}{4}\,L(2, \chi_{-3}) = \texttt{1.014941606409653625021203}\ldots,\;}$$
   $$V_{\mathrm{fig8}} = 6\Lambda\!\left(\frac{\pi}{3}\right) = 2 V_{\mathrm{tet}} = \frac{3\sqrt{3}}{2}\,L(2, \chi_{-3}), \qquad V_{\mathrm{pyr}} = 4\Lambda\!\left(\frac{\pi}{4}\right) = 2 G = \frac{1}{2} V_{\mathrm{oct}},$$
   $$\boxed{\;V_{\mathrm{oct}} = 8\Lambda\!\left(\frac{\pi}{4}\right) = 4 G = \texttt{3.663862376708876060218414}\ldots \qquad \Bigl(\operatorname{Vol}(\mathbb{H}^3/\operatorname{PSL}_2(\mathbb{Z}[i])) = \tfrac{1}{12} V_{\mathrm{oct}} = \tfrac{1}{3} G\Bigr).\;} \tag{2.1}$$

2. **Curve A — Regular Ideal $p$-gonal Bipyramid Curve $V_{\mathrm{bipyr}}(p)$ on $p \in [3, \infty)$ (`[PROVED (unconditional)]`, Check `2.1`):**
   *Gluing $p$ congruent ideal tetrahedra of dihedral angles $(\frac{2\pi}{p}, \frac{\pi}{2} - \frac{\pi}{p}, \frac{\pi}{2} - \frac{\pi}{p})$ around a central ideal axis and applying Kubert duplication $\Lambda(\frac{2\pi}{p}) = 2\Lambda(\frac{\pi}{p}) - 2\Lambda(\frac{\pi}{2} - \frac{\pi}{p})$ yields the smooth single-term volume curve (with single ideal orthoscheme slice $V_{\mathrm{ortho}}(\theta) = \Lambda(\theta)$, $\theta = \frac{\pi}{p}$):*
   $$\boxed{\;V_{\mathrm{bipyr}}(p) \;=\; p\left[\Lambda\!\left(\frac{2\pi}{p}\right) + 2\Lambda\!\left(\frac{\pi}{2} - \frac{\pi}{p}\right)\right] \;\equiv\; 2p\,\Lambda\!\left(\frac{\pi}{p}\right) \qquad (p > 2),\;} \tag{2.2}$$
   *which interpolates smoothly through $p = 3, 4, 5, 6, 7, 8, 10, 12, \infty$ and hits **ALL FOUR** arithmetic landmarks on ONE analytic curve (`err <= 1.42e-160`):*
   - $p = 3$: $V_{\mathrm{bipyr}}(3) = 6\Lambda(\frac{\pi}{3}) = \mathbf{V_{\mathrm{fig8}} = 2 V_{\mathrm{tet}} = \frac{3\sqrt{3}}{2} L(2, \chi_{-3})} = \texttt{2.029883212819307250042}\ldots$;
   - $p = 4$: $V_{\mathrm{bipyr}}(4) = 8\Lambda(\frac{\pi}{4}) = \mathbf{V_{\mathrm{oct}} = 4 G} = \texttt{3.663862376708876060218}\ldots$;
   - $p = 6$: $V_{\mathrm{bipyr}}(6) = 12\Lambda(\frac{\pi}{6}) = \mathbf{6 V_{\mathrm{tet}} = \frac{9\sqrt{3}}{2} L(2, \chi_{-3})} = \texttt{6.089649638457921750127}\ldots$;
   - $p = 12$: $V_{\mathrm{bipyr}}(12) = 24\Lambda(\frac{\pi}{12}) = \mathbf{2 V_{\mathrm{oct}} + 3 V_{\mathrm{tet}} = 8 G + \frac{9\sqrt{3}}{4} L(2, \chi_{-3})} = \texttt{10.372549572646712995500}\ldots$!

3. **Curve B — Unified Regular Compact / Truncated Hyperideal Tetrahedron $V_3(p)$ on $p \in [p_{\mathrm{crit}}(3), \infty]$ & Exact Schläfli ODE (`[PROVED (unconditional)]` + `[NUMERICAL]`, Check `2.2`):**
   *For $p \in [p_{\mathrm{crit}}(3), \infty]$ ($\alpha := 2\pi/p \in [0, \arccos\frac{1}{3}]$), let $T_3(p)$ be the regular hyperbolic tetrahedron (compact for $p < 6$, ideal at $p = 6$, orthogonally truncated hyperideal for $p > 6$, degenerating at $p = \infty$ to the regular ideal octahedron!). Define the Lobachevsky auxiliary angle $\delta(p) := \arctan\!\left(\frac{\sqrt{3\cos\alpha - 1}}{\sqrt{2}\cos(\alpha/2)}\right) \in [0, \frac{\pi}{4}]$. Then its exact 3D hyperbolic volume is given **UNIFORMLY ACROSS BOTH COMPACT AND TRUNCATED REGIMES** by:*
   $$\boxed{\;V_3(p) \;=\; 6\left[\Lambda\!\left(\frac{\pi}{3} + \delta\right) - \Lambda\!\left(\frac{\pi}{3} - \delta\right) + \Lambda\!\left(\frac{5\pi}{6} - \delta\right) + \Lambda\!\left(\frac{\pi}{6} - \delta\right) + \Lambda\!\left(\frac{\pi}{p} + \delta\right) - \Lambda\!\left(\frac{\pi}{p} - \delta\right) + 2\Lambda\!\left(\frac{\pi}{2} - \delta\right)\right],\;} \tag{2.3}$$
   *and satisfies the **EXACT UNIFIED SCHLÄFLI DIFFERENTIAL LAW** (for ALL $p \in (p_{\mathrm{crit}}(3), \infty) \setminus \{6\}$):*
   $$\boxed{\;\frac{dV_3}{d\alpha} \;=\; -3\,\ell_{\mathrm{edge}}(\alpha) \;=\; -3\operatorname{arcosh}\!\left(\frac{\cos\alpha}{\bigl|1 - 2\cos\alpha\bigr|}\right) \quad\Longleftrightarrow\quad \frac{dV_3(p)}{dp} \;=\; \frac{6\pi}{p^2}\,\operatorname{arcosh}\!\left(\frac{\cos(2\pi/p)}{\bigl|1 - 2\cos(2\pi/p)\bigr|}\right),\;} \tag{2.4}$$
   *connecting **ZERO ($p_{\mathrm{crit}}(3)$)** $\longrightarrow$ **Gieseking's $L(2, \chi_{-3})$ ($p = 6$)** $\longrightarrow$ **Catalan's $G$ ($p = \infty$)** on ONE single monotone curve (certified to `1.58e-148` at endpoints, `7.36e-91` on the ODE, and `1.38e-74` via definite Schläfli quadrature, Check `2.2`):*
   $$V_3\bigl(p_{\mathrm{crit}}(3)\bigr) \;=\; 0, \qquad V_3(6) \;=\; V_{\mathrm{tet}} \;=\; \frac{3\sqrt{3}}{4}\,L(2, \chi_{-3}), \qquad V_3(\infty) \;=\; V_{\mathrm{oct}} \;=\; 4 G! \tag{2.5}$$

*Self-Contained 10-Line Proof of (2.3)–(2.5).*
Let $B(\alpha, \delta)$ denote the bracket in (2.3) and $t := \tan\delta$, so $t^2 = \frac{1 - 3\sin^2(\alpha/2)}{\cos^2(\alpha/2)}$. Differentiating $B$ via $\Lambda'(\theta) = -\ln|2\sin\theta|$ and dividing numerator and denominator by $16\cos^4\delta$ gives
$$\frac{\partial B}{\partial\delta} \;=\; \ln\left|\frac{(\frac{1}{4} - \frac{3}{4}t^2)}{(\frac{3}{4} - \frac{1}{4}t^2)(\sin^2\frac{\alpha}{2} - t^2\cos^2\frac{\alpha}{2})}\right|.$$
Direct substitution yields $\sin^2\frac{\alpha}{2} - t^2\cos^2\frac{\alpha}{2} = 4\sin^2\frac{\alpha}{2} - 1 = 1 - 2\cos\alpha$, $1 - 3t^2 = \frac{2(4\sin^2\frac{\alpha}{2} - 1)}{\cos^2\frac{\alpha}{2}}$, and $3 - t^2 = \frac{2}{\cos^2\frac{\alpha}{2}}$, so the fraction is identically $\mathbf{1}$ (`SymPy` Check `2.2`), proving **$\frac{\partial B}{\partial\delta} \equiv 0$**! Therefore, by the chain rule,
$$\frac{dV_3}{d\alpha} \;=\; 6\,\frac{\partial B}{\partial\alpha} \;=\; -3\ln\left|\frac{\sin(\frac{\alpha}{2} + \delta)}{\sin(\frac{\alpha}{2} - \delta)}\right| \;=\; -3\ln\left|\frac{\tan(\frac{\alpha}{2}) + t}{\tan(\frac{\alpha}{2}) - t}\right|.$$
Setting $r := \left|\frac{\tan(\alpha/2) + t}{\tan(\alpha/2) - t}\right|$ gives $\cosh(\ln r) = \frac{\tan^2(\alpha/2) + t^2}{|\tan^2(\alpha/2) - t^2|} = \frac{\sin^2(\alpha/2) + (1 - 3\sin^2(\alpha/2))}{|\sin^2(\alpha/2) - (1 - 3\sin^2(\alpha/2))|} = \frac{\cos\alpha}{|1 - 2\cos\alpha|}$, proving (2.4) identically! Finally: at $p = p_{\mathrm{crit}}(3)$ ($\cos\alpha = 1/3$), $\delta = 0 \implies V_3 = 0$; at $p = 6$ ($\alpha = \pi/3$), $\delta = \pi/6 \implies V_3(6) = 6\cdot\frac{1}{2}\Lambda(\frac{\pi}{3}) = 3\Lambda(\frac{\pi}{3}) = V_{\mathrm{tet}}$; and at $p = \infty$ ($\alpha = 0$), $\delta = \pi/4 \implies V_3(\infty) = 6\bigl[4\Lambda(\frac{\pi}{4}) - 2(\Lambda(\frac{\pi}{12}) + \Lambda(\frac{5\pi}{12}))\bigr] = 6\bigl[4 - \frac{8}{3}\bigr]\Lambda(\frac{\pi}{4}) = 8\Lambda(\frac{\pi}{4}) = 4 G = V_{\mathrm{oct}}$ (using the exact Kubert $m = 12$ law $\Lambda(\frac{\pi}{12}) + \Lambda(\frac{5\pi}{12}) = \frac{4}{3}\Lambda(\frac{\pi}{4})$ proved in Theorem 2.3!). Since $V_3(p)$ matches the unique Schläfli ODE solution with $V_3(p_{\mathrm{crit}}(3)) = 0$ (and all 12 truncation-face dihedral angles remain identically fixed at $\frac{\pi}{2}$ for $p > 6$, contributing $0$ to $dV$), (2.3)–(2.5) are unconditionally proved. $\blacksquare$

| $p$ | Curve A: $\Lambda(\pi/p)$ | Curve A: $V_{\mathrm{bipyr}}(p) = 2p\Lambda(\pi/p)$ | Curve B: $V_3(p)$ *(Regular / Truncated Tet)* | Curve B: Edge Length $\ell_{\mathrm{edge}}(p)$ |
|---:|---:|---:|---:|---:|
| $3$ | `0.3383138688032179...` | `2.0298832128193073...` ($= V_{\mathrm{fig8}}$) | *(spherical)* | — |
| $4$ | `0.4579827970886095...` | `3.6638623767088761...` ($= V_{\mathrm{oct}} = 4G$) | *(spherical)* | — |
| $5$ | `0.4986773456992074...` | `4.9867734569920739...` | *(spherical 600-cell)* | — |
| $11/2$ | `0.5060646670089872...` | `5.5667113370988592...` | `0.2474153728809167...` *(compact)* | `1.5472166898039955...` |
| **$6$** | `0.5074708032048268...` | `6.0896496384579218...` ($= 6 V_{\mathrm{tet}}$) | **`1.0149416064096536...`** ($= V_{\mathrm{tet}}$) | $+\infty$ *(ideal cusp)* |
| $7$ | `0.5023265752699744...` | `7.0325720537796410...` | `2.1254776437161560...` *(truncated)* | `1.5774122280413638...` |
| $8$ | `0.4909360755251017...` | `7.8549772084016269...` | `2.5731054602412917...` *(truncated)* | `1.1283839649663011...` |
| $10$ | `0.4618775840502677...` | `9.2375516810053531...` | `3.0127853429858420...` *(truncated)* | `0.7671972182513194...` |
| **$12$** | `0.4321895655269464...` | **`10.372549572646713...`** ($= 2 V_{\mathrm{oct}} + 3 V_{\mathrm{tet}}$) | `3.2259951354175164...` *(truncated)* | `0.5961338948908373...` |
| **$\infty$** | $0$ | $+\infty$ ($\sim 2\pi\ln\frac{ep}{2\pi}$) | **`3.6638623767088761...`** ($= V_{\mathrm{oct}} = 4 G$) | $0$ *(ideal octahedron)* |

---

### 2.2 Theorem 2.2 — Unconditional Hermite–Lindemann & Baker $\overline{\mathbb{Q}}$-Linear Independence of Schläfli Derivatives

For every rational $p \in \mathbb{Q} \cap (p_{\mathrm{crit}}(3), \infty) \setminus \{6\}$, $\cos(2\pi/p)$ is algebraic, so $y_p := e^{\ell_{\mathrm{edge}}(p)} = c_p + \sqrt{c_p^2 - 1} > 1$ (where $c_p := \frac{\cos(2\pi/p)}{|1 - 2\cos(2\pi/p)|} > 1$) is an **explicit real algebraic number**! This yields dramatic unconditional transcendence and Baker independence for the **Schläfli derivatives** of $V_3(p)$ — while also requiring a razor-sharp epistemic distinction between $\frac{dV_3}{d\alpha}$ (pure $\ln y_p$) and $\frac{dV_3}{dp} = \frac{6\pi}{p^2}\ln y_p$ (a product $\pi \cdot \ln y_p$!).

**Theorem 2.2 (Exact Minimal Polynomials, Salem Moduli, Unconditional Baker $\overline{\mathbb{Q}}$-Independence, & Conditional Schanuel Wall for $V_3'(p)$; `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` HL 1882 / GS 1934 / Baker 1966 + `[OPEN]`, Check `2.3`).**

1. **Exact Irreducible Minimal Polynomials & Certified Salem Structure (`[PROVED (computer-assisted)]`, Check `2.3`):**
   *For $p \in \{\frac{11}{2}, 7, 8, 10, 12\}$, $y_p = e^{\ell_{\mathrm{edge}}(p)} > 1$ has the exact irreducible minimal polynomial $P_p(x) \in \mathbb{Z}[x]$ and discriminant factorization below; moreover, **$y_7, y_8, y_{10}$ are ALL THREE SALEM NUMBERS** (algebraic units with a unique conjugate $y_p > 1$, its reciprocal $y_p^{-1} < 1$, and all remaining $\deg P_p - 2$ conjugates strictly on the unit circle $|z| = 1$, certified to 80 dps in Check `2.3`!):*

   | $p$ | $\cosh\ell_{\mathrm{edge}}(p)$ | Exact Irreducible Minimal Polynomial $P_p(x)$ of $y_p = e^{\ell_{\mathrm{edge}}(p)}$ | $\mathrm{LC}$ | $\operatorname{disc}(P_p)$ | Salem? |
   |---:|---|---|---:|---|:---:|
   | $\frac{11}{2}$ | $\frac{\cos(4\pi/11)}{1 - 2\cos(4\pi/11)}$ | $x^{10} - x^9 - 10x^8 - 23x^7 - 43x^6 - 45x^5 - 43x^4 - 23x^3 - 10x^2 - x + 1$ | $1$ | $11^9 \cdot 197 \cdot \dots$ *(excl. prime $197$)* | — |
   | **$7$** | $\frac{\cos(2\pi/7)}{2\cos(2\pi/7) - 1}$ | $x^6 - 6x^5 + 8x^4 - 13x^3 + 8x^2 - 6x + 1$ | $1$ | $+7^5 \cdot \mathbf{43}$ | **YES** |
   | **$8$** | $1 + \frac{\sqrt{2}}{2}$ | $x^4 - 4x^3 + 4x^2 - 4x + 1$ | $1$ | $-2^8 \cdot 7$ | **YES** |
   | **$10$** | $\frac{3 + \sqrt{5}}{4}$ | $x^4 - 3x^3 + 3x^2 - 3x + 1$ | $1$ | $-5^2 \cdot \mathbf{11}$ | **YES** |
   | **$12$** | $\frac{3 + \sqrt{3}}{4}$ | $\mathbf{2}x^4 - 6x^3 + 7x^2 - 6x + \mathbf{2}$ | **$\mathbf{2}$** | $-2^4 \cdot 3^2 \cdot 23$ | non-unit |

2. **Unconditional Transcendence & Baker $\overline{\mathbb{Q}}$-Linear Independence (`[PROVED (unconditional)]` + `[CITED]` HL / GS / Baker):**
   - *For **EVERY** rational $p \in \mathbb{Q} \cap (p_{\mathrm{crit}}(3), \infty) \setminus \{6\}$, $y_p \in \overline{\mathbb{Q}} \setminus \{0, 1\}$, so by **Hermite–Lindemann (1882)** BOTH the Schläfli dihedral derivative AND the $\pi$-normalized $p$-derivative are **UNCONDITIONALLY TRANSCENDENTAL**:*
     $$\boxed{\;\frac{dV_3}{d\alpha}(p) \;=\; -3\ln y_p \;\in\; \mathbb{T}, \qquad \frac{1}{\pi}\,\frac{dV_3}{dp}(p) \;=\; \frac{6}{p^2}\ln y_p \;\in\; \mathbb{T}.\;} \tag{2.6}$$
   - *The four algebraic numbers $\{y_7, y_8, y_{10}, y_{12}\}$ are **UNCONDITIONALLY MULTIPLICATIVELY INDEPENDENT**. Consequently, by **Baker's Theorem (1966)** (`[CITED]`):*
     $$\boxed{\;\left\{1,\;\; \frac{dV_3}{d\alpha}(7),\;\; \frac{dV_3}{d\alpha}(8),\;\; \frac{dV_3}{d\alpha}(10),\;\; \frac{dV_3}{d\alpha}(12)\right\} \quad\text{AND}\quad \left\{\pi,\;\; \frac{dV_3}{dp}(7),\;\; \frac{dV_3}{dp}(8),\;\; \frac{dV_3}{dp}(10),\;\; \frac{dV_3}{dp}(12)\right\}\;} \tag{2.7}$$
     *are **UNCONDITIONALLY $\overline{\mathbb{Q}}$-LINEARLY INDEPENDENT**, and every pairwise derivative ratio $\frac{V_3'(p_1)}{V_3'(p_2)} = \frac{p_2^2\ln y_{p_1}}{p_1^2\ln y_{p_2}}$ ($p_1 \neq p_2 \in \{7, 8, 10, 12\}$) is **UNCONDITIONALLY TRANSCENDENTAL** (via **Gelfond–Schneider 1934**)!*

3. **Sharp Epistemic Distinction for Raw $\frac{dV_3}{dp}(p) = \frac{6\pi}{p^2}\ln y_p$ (`[PROVED (conditional)]` on Schanuel / `[OPEN]` Unconditionally):**
   *Because $\frac{dV_3}{dp}(p) = \frac{6\pi}{p^2}\ln y_p = -\frac{6i}{p^2}(i\pi)\ln y_p$ is a **PRODUCT of two logarithms** of algebraic numbers ($\ln(-1)$ and $\ln y_p$), Hermite–Lindemann and Baker do NOT unconditionally rule out $\pi \cdot \ln y_p \in \overline{\mathbb{Q}}$ (the exact same open product-of-logs wall as $\pi\ln 2 \notin \overline{\mathbb{Q}}$!). Conditionally on **Schanuel's Conjecture**, $\operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(i\pi, \ln y_p, -1, y_p) = \operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \ln y_p) \ge 2$ implies $\pi$ and $\ln y_p$ are algebraically independent, hence **$\frac{dV_3}{dp}(p) \in \mathbb{T}$ (`[PROVED (conditional)]`)**; unconditionally, it is strictly the dihedral derivative $\frac{dV_3}{d\alpha}(p)$, the normalized derivative $\frac{1}{\pi}\frac{dV_3}{dp}(p)$, all ratios $V_3'(p_1)/V_3'(p_2)$, and the $\overline{\mathbb{Q}}$-independence of $\{\pi, V_3'(7), V_3'(8), V_3'(10), V_3'(12)\}$ that are proved!*

*Proof of Multiplicative Independence of $\{y_7, y_8, y_{10}, y_{12}\}$ (Galois-Inertia + Salem-Modulus Killer).*
Suppose $y_7^{a_7} y_8^{a_8} y_{10}^{a_{10}} y_{12}^{a_{12}} = 1$ with $(a_7, a_8, a_{10}, a_{12}) \in \mathbb{Z}^4$.
1. *$a_{12} = 0$:* $y_7, y_8, y_{10}$ are algebraic units ($\mathrm{LC} = 1$, const $= 1$), so $v_{\mathfrak{p}}(y_7) = v_{\mathfrak{p}}(y_8) = v_{\mathfrak{p}}(y_{10}) = 0$ at every finite prime $\mathfrak{p}$ of the compositum $L$. Because $P_{12}(x) = 2x^4 - 6x^3 + 7x^2 - 6x + 2$ has $2$-adic Newton-polygon slopes $\pm\frac{1}{2}$, $v_{\mathfrak{p}}(y_{12}) \neq 0$ at a prime $\mathfrak{p} \mid 2$, forcing $a_{12} = 0$.
2. *$a_7 = 0$:* Let $M_{8, 10}$ be the Galois closure of $\mathbb{Q}(y_8, y_{10})$ and $\widehat{K_7}$ the Galois closure of $\mathbb{Q}(y_7)$. Because $43 \parallel \operatorname{disc}(P_7) = 7^5 \cdot 43$ while $43 \nmid \operatorname{disc}(P_8) = -2^8 \cdot 7$ and $43 \nmid \operatorname{disc}(P_{10}) = -5^2 \cdot 11$, the prime $43$ ramifies in $\widehat{K_7}$ and is **unramified in $M_{8, 10}$**. Hence the inertia group $I(\mathfrak{P} \mid 43) \subset \operatorname{Gal}(\widehat{K_7} M_{8, 10} / M_{8, 10})$ is non-trivial, so after conjugating in $\operatorname{Gal}(\widehat{K_7} M_{8, 10}/\mathbb{Q})$ (which preserves the normal subgroup fixing $M_{8, 10}$) there exists $\tau \in \operatorname{Gal}(\widehat{K_7} M_{8, 10}/M_{8, 10})$ fixing $y_8, y_{10}$ while moving $y_7 \mapsto \tau(y_7) \neq y_7$. Dividing the relation by its $\tau$-image gives $(y_7 / \tau(y_7))^{a_7} = 1$. Since $y_7 > 1$ is a **Salem number**, every conjugate $\tau(y_7) \neq y_7$ satisfies $|\tau(y_7)| \le 1 < y_7$, whence $|y_7 / \tau(y_7)| \ge y_7 > 1$, forcing $a_7 = 0$!
3. *$a_{10} = 0$:* Identical argument at the prime **$11$**: $11 \parallel \operatorname{disc}(P_{10}) = -5^2 \cdot 11$ while $11 \nmid \operatorname{disc}(P_8) = -2^8 \cdot 7$, producing $\tau' \in \operatorname{Gal}(\widehat{K_8}\widehat{K_{10}}/\widehat{K_8})$ fixing $y_8$ and moving the Salem number $y_{10} > 1$ to $|\tau'(y_{10})| \le 1 < y_{10}$, forcing $a_{10} = 0$!
4. *$a_8 = 0$:* Now $y_8^{a_8} = 1$ with $y_8 > 1 \implies a_8 = 0$.
Applying Baker (1966) to $\{y_7, y_8, y_{10}, y_{12}\}$ gives the $\overline{\mathbb{Q}}$-linear independence of $\{1, \ln y_7, \ln y_8, \ln y_{10}, \ln y_{12}\}$, and multiplying by $\pi \neq 0$ yields both halves of (2.7). $\blacksquare$

---

### 2.3 Theorem 2.3 — Kubert Distribution Laws, $m = 12$ Mixing, & Simultaneous Multi-Point Padé `[NULL]` Wall

**Theorem 2.3 (Exact Kubert Distribution Laws, $m = 12$ Catalan–Gieseking Mixing, & Sharp `[NULL]` LCM/Cramer Wall in Simultaneous Multi-Point Padé; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[OPEN]`, Checks `2.4–2.5`).**

1. **Exact Kubert Distribution Law & $\mathbb{Q}$-Dimension Upper Bound (`[PROVED (unconditional)]` + `[OPEN]`, Check `2.4`):**
   *For EVERY integer $m \ge 1$ and $\theta \in \mathbb{R}$ (proved directly via $\sum_{j=0}^{m-1} e^{2\pi i n j/m} = m\,\mathbf{1}_{m \mid n}$ in $\Lambda(\theta) = \frac{1}{2}\sum_{n=1}^\infty \frac{\sin(2n\theta)}{n^2}$, certified to `1.72e-154` for $m \in \{2, 3, 4, 5, 6, 7, 12\}$):*
   $$\boxed{\;\Lambda(m\theta) \;=\; m\sum_{j=0}^{m-1} \Lambda\!\left(\theta + \frac{j\pi}{m}\right).\;} \tag{2.8}$$
   *For the rational-angle subspace $V_m := \operatorname{span}_{\mathbb{Q}}\bigl\{\Lambda(k\pi/m) : 1 \le k < m\bigr\}$, exact `SymPy` rank computation of the Kubert relation matrix (Check `2.4`) proves unconditionally that*
   $$\dim_{\mathbb{Q}} V_m \;\le\; \frac{1}{2}\varphi(m) \qquad \bigl(\text{exact Kubert nullity certified for } m \in \{3, 4, 5, 6, 7, 8, 10, 12, 15\}:\; 1, 1, 2, 1, 3, 2, 2, 2, 4\bigr), \tag{2.9}$$
   *matching the exact count $\frac{1}{2}\varphi(m)$ of odd Dirichlet characters modulo $m$. (Epistemic honesty: for $m \in \{3, 4, 6\}$, $\dim_{\mathbb{Q}} V_m = 1$ unconditionally since $\Lambda(\frac{\pi}{3}), \Lambda(\frac{\pi}{4}) > 0$; for $\varphi(m) \ge 4$, proving exact equality $\dim_{\mathbb{Q}} V_m = \frac{1}{2}\varphi(m)$ is **Milnor's `[OPEN]` conjecture**!)*

2. **Exact $m = 12$ Mixing of Catalan's $G$ and Gieseking's $L(2, \chi_{-3})$ (`[PROVED (unconditional)]`, Check `2.4`):**
   *At $m = 12$ ($\frac{1}{2}\varphi(12) = 2$, odd characters $\chi_{-4}$ and $\chi_{-3}$), combining Kubert $m = 2$ ($\Lambda(\frac{\pi}{6}) = 2\Lambda(\frac{\pi}{12}) - 2\Lambda(\frac{5\pi}{12})$) and $m = 3$ ($\Lambda(\frac{\pi}{4}) = 3[\Lambda(\frac{\pi}{12}) + \Lambda(\frac{5\pi}{12}) - \Lambda(\frac{\pi}{4})]$) solves the $2 \times 2$ system identically (certified to `8.74e-157`):*
   $$\boxed{\;\Lambda\!\left(\frac{\pi}{12}\right) \;=\; \frac{1}{3}\,G + \frac{3\sqrt{3}}{32}\,L(2, \chi_{-3}), \qquad \Lambda\!\left(\frac{5\pi}{12}\right) \;=\; \frac{1}{3}\,G - \frac{3\sqrt{3}}{32}\,L(2, \chi_{-3}).\;} \tag{2.10}$$
   *Thus the star-conjugate $p = 12$ points $\{12/1, 12/5\}$ span the exact same 2D $\mathbb{Q}$-vector space as $\{G,\; \sqrt{3}\,L(2, \chi_{-3})\}$!*

3. **Simultaneous Multi-Point Padé & Legendre-Kernel Audit at $p = 12$ — Sharp `[NULL]` LCM / Cramer Wall (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Check `2.5`):**
   *We test THREE simultaneous rational-approximation engines for the $p = 12$ pair $(G, L(2, \chi_{-3}))$ under Paper 18's scale-invariant simultaneous exponent $\Theta_{\mathrm{sim}} := -\frac{\ln\max(|G - P_G/Q|, |L(2, \chi_{-3}) - P_L/Q|)}{\ln Q}$:*
   - **(a) Exact `Fraction` Type-II Simultaneous Hermite–Padé** $(P_G(1)/Q(1), P_L(1)/Q(1))$ to the power series $f_G(z) = \sum_{k \ge 0} \frac{(-1)^k z^k}{(2k+1)^2}$ and $f_L(z) = \sum_{k \ge 0}(\frac{1}{(3k+1)^2} - \frac{1}{(3k+2)^2})z^k$ at $z = 1$ ($n = 1 \dots 6$): *solving the $2n \times 2n$ Hermite–Padé system induces super-linear Cramer denominator explosion ($\ln Q = 27.4 \to 655.3$) against slow branch-point convergence at $z = 1$, crashing $\Theta_{\mathrm{sim}}$ monotonically from **`0.22945` ($n = 1$) down to `0.01715` ($n = 6$)** (`[NULL]`)!*
   - **(b) Exact 1-Fold Shared-$D_{8n-1}^2$ Cyclotomic Legendre Kernel** $P_n(x) = (x(1 - x))^{4n}$: *Because $(x(1-x))^{4n} \equiv (-4)^n \pmod{1 + x^2}$ AND $(x(1-x))^{4n} \equiv 9^n \pmod{1 + x + x^2}$, BOTH integrals $I_1^{(G)}(n) = (-4)^n G + B_n^{(G)}$ and $I_1^{(3)}(2n) = 9^n L(2, \chi_{-3}) + B_{2n}^{(3)}$ are cleared by the **EXACT SAME** LCM square $D_{8n-1}^2$! **HOWEVER**, because $\gcd(4^n, 9^n) = 1$, forcing a SINGLE common denominator $Q = \operatorname{lcm}(4^n, 9^n) D_{8n-1}^2 = 36^n D_{8n-1}^2$ multiplies the coprime conductor growths ($2\ln 2 + 2\ln 3 = 2\ln 6$), strictly **worsening** the asymptotic exponent below BOTH single-point limits:*
     $$\boxed{\;\Theta_{\mathrm{sim}}^{\mathrm{1-fold}} \;=\; \frac{10\ln 2}{16 + 2\ln 6} \;=\; \mathbf{0.353944} \;<\; \mathbf{0.398674} \;=\; \Theta_{\mathrm{can}}(I_1^{(G)}) \;<\; \mathbf{0.425472} \;=\; \Theta_{\mathrm{can}}(I_1^{(3)})\;} \tag{2.11}$$
     *(exact finite-$n$ `Fraction` check for $n = 1 \dots 4$: $\Theta_{\mathrm{sim}} = 0.65548, 0.51997, 0.47847, 0.42721 \downarrow 0.353944$, Check `2.5`)!*
   - **(c) Matched-Scale Flagship $W(D_5)$ Joint LCM** (citing [`sophomores_dream_gieseking_pipi_pade_5d.md`](file:///D:/Math/operator_theory/theorems/sophomores_dream_gieseking_pipi_pade_5d.md) Check `2.5`): *Even pairing our conductor-3 $W(D_5)$ engine with $K_{3,\mathrm{half}}^{(G)}$ at matched prime scale ($m = 13, n = 6$, saving $19.2\%$ of $\ln(q_G q_L)$ via shared odd primes), coprime $2$-adic vs. $3$-adic drag and unshared residue denominators cap $\Theta_{\mathrm{sim}} = \mathbf{0.40006} \ll \mathbf{0.677400} \text{ (single } G) < \mathbf{0.745961} \text{ (single } L(2, \chi_{-3})) < 1$ (`[NULL]`)!* $\blacksquare$

---

## Part III — Front 3: Continuous-$d$ Dimensional Continuation of Ball/Sphere/Simplex Volumes & Epstein–Kronecker–Chowla–Selberg Extraction of $\gamma$, $\ln\pi$, and $\zeta(3)$

### 3.1 Theorem 3.1 — Continuous-$d$ Dimensional Derivatives of $V_{\mathrm{ball}}(d), V_{\mathrm{sph}}(d)$, & Schläfli–Ruben Simplex $F_d(\rho)$

Recall from [`fractal_continuous_dimension_arithmetics_5d.md`](file:///D:/Math/operator_theory/theorems/fractal_continuous_dimension_arithmetics_5d.md) §3.1–3.2 the continuous-$d$ Euclidean unit-ball volume $V_{\mathrm{ball}}(d) = \frac{\pi^{d/2}}{\Gamma(d/2 + 1)}$, unit-sphere volume $V_{\mathrm{sph}}(d) = \operatorname{Vol}(S^{d-1}) = \frac{2\pi^{d/2}}{\Gamma(d/2)} \equiv 2\pi V_{\mathrm{ball}}(d - 2)$, and the universal Einstein–Finsler phase-boundary factor $(d - 1)(d - 2) = 0$ vanishing at $d = 1$ and $d = 2$.

**Theorem 3.1 (Exact 140-dps Dimensional Derivatives Extracting $\gamma + \ln\pi$, $\ln 2$, & $\zeta(k)$, Plus Continuous-$d$ Schläfli–Ruben Simplex Integral; `[PROVED (unconditional)]` + `[CITED]` Apéry 1978 / Lindemann 1882 + `[NUMERICAL]` + `[OPEN]`, Checks `3.1–3.3`).**

1. **First Derivatives at $d = 0, 1, 2, 3, 4$ — Euler–Mascheroni $\gamma$ at the $(d - 1)(d - 2) = 0$ Phase Boundary (`max_err = 4.27e-160`, Check `3.1`):**
   *Differentiating $\ln V_{\mathrm{sph}}(d) = \ln 2 + \frac{d}{2}\ln\pi - \ln\Gamma(\frac{d}{2})$ and $\ln V_{\mathrm{ball}}(d) = \frac{d}{2}\ln\pi - \ln\Gamma(\frac{d}{2} + 1)$ yields $\frac{d}{dd}\ln V_{\mathrm{sph}}(d) = \frac{1}{2}(\ln\pi - \psi(\frac{d}{2}))$ and $\frac{d}{dd}\ln V_{\mathrm{ball}}(d) = \frac{1}{2}(\ln\pi - \psi(\frac{d}{2} + 1))$. Evaluating at the exact roots $d = 2$ and $d = 1$ of $(d - 1)(d - 2) = 0$ (plus $d = 0, 3, 4$, independently certified via 170-point Cauchy contour integrals at 160 dps!):*
   $$\boxed{\;\left.\frac{d}{dd}\ln V_{\mathrm{sph}}(d)\right|_{d=2} \;=\; \left.\frac{d}{dd}\ln V_{\mathrm{ball}}(d)\right|_{d=0} \;=\; \frac{1}{2}\bigl(\ln\pi + \gamma\bigr) \;=\; \texttt{0.8609727753754665173749697}\ldots,\;}$$
   $$\boxed{\;\left.\frac{d}{dd}\ln V_{\mathrm{sph}}(d)\right|_{d=1} \;=\; \frac{1}{2}\bigl(\ln\pi + \gamma + 2\ln 2\bigr), \qquad \left.\frac{d^2 V_{\mathrm{sph}}}{dd^2}\right|_{d=0} \;=\; \ln\pi + \gamma,\;} \tag{3.1}$$
   *with $\left.\frac{d}{dd}\ln V_{\mathrm{sph}}\right|_{d=3} = \frac{1}{2}(\ln\pi + \gamma + 2\ln 2 - 2)$, $\left.\frac{d}{dd}\ln V_{\mathrm{sph}}\right|_{d=4} = \frac{1}{2}(\ln\pi + \gamma - 1)$, $\left.\frac{d}{dd}\ln V_{\mathrm{ball}}\right|_{d=3} = \frac{1}{2}(\ln\pi + \gamma + 2\ln 2 - \frac{8}{3})$, and $\left.\frac{d}{dd}\ln V_{\mathrm{ball}}\right|_{d=4} = \frac{1}{2}(\ln\pi + \gamma - \frac{3}{2})$. Consequently, the jump across the two roots of $(d - 1)(d - 2) = 0$ is **unconditionally transcendental** ($\ln 2 \in \mathbb{T}$, Hermite–Lindemann):*
   $$\left.\frac{d}{dd}\ln V_{\mathrm{sph}}(d)\right|_{d=1} \;-\; \left.\frac{d}{dd}\ln V_{\mathrm{sph}}(d)\right|_{d=2} \;=\; \ln 2 \;\in\; \mathbb{T}, \tag{3.2}$$
   *whereas $\gamma$, $\ln\pi$, and $\gamma + \ln\pi$ individually remain **`[OPEN]`** for irrationality!*

2. **Higher Dimensional Derivatives ($k \ge 2$) Pulling Out $\zeta(2), \zeta(3), \zeta(4), \zeta(5), \zeta(6)$ (`max_err = 3.54e-153`, Check `3.2`):**
   *Using $\psi^{(k-1)}(1) = (-1)^k (k - 1)!\,\zeta(k)$ and $\psi^{(k-1)}(\frac{1}{2}) = (-1)^k (k - 1)!\,(2^k - 1)\,\zeta(k)$, every higher dimensional derivative at $d = 2$ and $d = 1$ isolates the Riemann zeta value $\zeta(k)$ **PURELY (ZERO $\gamma$ OR $\ln\pi$!)**:*
   $$\boxed{\;\left.\frac{d^k}{dd^k}\ln V_{\mathrm{sph}}(d)\right|_{d=2} \;=\; \frac{(-1)^{k-1}(k - 1)!}{2^k}\,\zeta(k), \qquad \left.\frac{d^k}{dd^k}\ln V_{\mathrm{sph}}(d)\right|_{d=1} \;=\; \frac{(-1)^{k-1}(k - 1)!(2^k - 1)}{2^k}\,\zeta(k) \qquad (\forall\, k \ge 2)!\;} \tag{3.3}$$

   | Order $k$ | Value at $d = 2$ | Value at $d = 1$ | Exact Arithmetic Status |
   |---:|---|---|---|
   | $k = 2$ | $-\frac{1}{4}\zeta(2) = -\frac{\pi^2}{24}$ | $-\frac{3}{4}\zeta(2) = -\frac{\pi^2}{8}$ | **`[PROVED (unconditional)]` Transcendental** (Lindemann 1882) |
   | **$k = 3$** | $+\frac{1}{4}\zeta(3) = \texttt{0.30051422578989857}\ldots$ | $+\frac{7}{4}\zeta(3) = \texttt{2.10359958052929000}\ldots$ | **`[PROVED (unconditional)]` Irrational** (**Apéry 1978** `[CITED]`; transcendence `[OPEN]`) |
   | $k = 4$ | $-\frac{3}{8}\zeta(4) = -\frac{\pi^4}{240}$ | $-\frac{45}{8}\zeta(4) = -\frac{\pi^4}{16}$ | **`[PROVED (unconditional)]` Transcendental** (Lindemann 1882) |
   | $k = 5$ | $+\frac{3}{4}\zeta(5)$ | $+\frac{93}{4}\zeta(5)$ | **`[OPEN]`** (irrationality of $\zeta(5)$ open) |
   | $k = 6$ | $-\frac{15}{8}\zeta(6) = -\frac{\pi^6}{504}$ | $-\frac{945}{8}\zeta(6) = -\frac{\pi^6}{8}$ | **`[PROVED (unconditional)]` Transcendental** (Lindemann 1882) |

3. **Continuous-$d$ Schläfli–Ruben Spherical Simplex Volume Integral (`max_err = 5.10e-57`, Check `3.3`):**
   *For a regular spherical $(d - 1)$-simplex in $S^{d-1}$ with normalized dual correlation $\rho \in [0, 1)$, its normalized spherical content $\Omega_d(\rho) / V_{\mathrm{sph}}(d)$ continues holomorphically to ALL $\operatorname{Re}(d) > -1$ via the 1D Schläfli–Ruben Gaussian integral ($\Phi(z) := \frac{1}{2}\operatorname{erfc}(-z/\sqrt{2})$):*
   $$\boxed{\;F_d(\rho) \;:=\; \frac{\Omega_d(\rho)}{V_{\mathrm{sph}}(d)} \;=\; \frac{1}{\sqrt{2\pi}}\int_{-\infty}^{\infty} e^{-t^2/2}\,\Phi\!\left(t\sqrt{\frac{\rho}{1 - \rho}}\right)^d\,dt \qquad \bigl(\operatorname{Re}(d) > -1,\;\; 0 \le \rho < 1\bigr).\;} \tag{3.4}$$
   *Certified in Check `3.3`: $F_d(0) = 2^{-d}$ (all-right-angled orthant), $F_d(\frac{1}{2}) = \frac{1}{d + 1}$ for EVERY integer and fractional $d \in \{1, \frac{3}{2}, 2, \frac{5}{2}, 3, 4\}$, $F_2(\frac{1}{3}) = \frac{\arccos(-1/3)}{2\pi}$, $F_3(\frac{1}{3}) = \frac{1}{8} + \frac{3}{4\pi}\arcsin(\frac{1}{3})$ (`max_err = 5.10e-57`), and exact dimensional derivative $\left.\frac{\partial}{\partial d}\ln\Omega_d(\frac{1}{2})\right|_{d=2} = \frac{1}{2}(\ln\pi + \gamma) - \frac{1}{3}$ (`err = 2.24e-37`)!* $\blacksquare$

---

### 3.2 Theorem 3.2 — Epstein / Dedekind Zeta Bridge & Chudnovsky Transcendence of Kronecker Limits on $\mathbb{Z}[i]$ and $\mathbb{Z}[\omega]$

Consider the two native 2D lattice Epstein zeta functions of our Gaussian and Eisenstein Bianchi slices:
$$\zeta_{\mathbb{Z}[i]}(s) := \sum_{(m, n) \neq (0, 0)} \frac{1}{(m^2 + n^2)^s} = 4\,\zeta(s)\,L(s, \chi_{-4}), \qquad \zeta_{\mathbb{Z}[\omega]}(s) := \sum_{(m, n) \neq (0, 0)} \frac{1}{(m^2 + mn + n^2)^s} = 6\,\zeta(s)\,L(s, \chi_{-3}). \tag{3.5}$$

**Theorem 3.2 (Unified $s = 2$ Bianchi Volumes & $s = 1$ Kronecker / Chowla–Selberg Limits With Unconditional Chudnovsky Transcendence; `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` Kronecker / Chowla–Selberg / Chudnovsky 1976 / Nesterenko 1996 + `[NUMERICAL]` + `[OPEN]`, Check `3.4`).**

1. **Exact $s = 2$ Bianchi Volume Evaluations (`max_err = 3.73e-155`, Check `3.4`):**
   $$\boxed{\;\zeta_{\mathbb{Z}[i]}(2) \;=\; \frac{2\pi^2}{3}\,G \;=\; \frac{\pi^2}{6}\,V_{\mathrm{oct}}, \qquad \zeta_{\mathbb{Z}[\omega]}(2) \;=\; \pi^2\,L(2, \chi_{-3}) \;=\; \frac{4\pi^2}{3\sqrt{3}}\,V_{\mathrm{tet}}.\;} \tag{3.6}$$

2. **Exact $s = 1$ Laurent Expansions via Kronecker First Limit Formula & Chowla–Selberg (`max_err = 3.73e-155`, Check `3.4`):**
   *Expanding $\zeta_K(s) = \frac{\operatorname{Res}_K}{s - 1} + C_K + O(s - 1)$ at $s = 1$ yields:*
   $$\boxed{\;\zeta_{\mathbb{Z}[i]}(s) \;=\; \frac{\pi}{s - 1} + \pi\Bigl(2\gamma + \ln\Omega_{\mathbb{Z}[i]}\Bigr) + O(s - 1), \qquad \Omega_{\mathbb{Z}[i]} \;:=\; \frac{4\pi^3}{\Gamma(1/4)^4} \;=\; \texttt{0.7177700110461300}\ldots,\;}$$
   $$\boxed{\;\zeta_{\mathbb{Z}[\omega]}(s) \;=\; \frac{2\pi/\sqrt{3}}{s - 1} + \frac{2\pi}{\sqrt{3}}\Bigl(2\gamma + \ln\Omega_{\mathbb{Z}[\omega]}\Bigr) + O(s - 1), \qquad \Omega_{\mathbb{Z}[\omega]} \;:=\; \frac{16\pi^4}{3\sqrt{3}\,\Gamma(1/3)^6} \;=\; \texttt{0.8114487497909094}\ldots,\;} \tag{3.7}$$
   *with exact logarithmic derivatives $\frac{L'(1, \chi_{-4})}{L(1, \chi_{-4})} = \gamma + \ln\Omega_{\mathbb{Z}[i]}$ ($L'(1, \chi_{-4}) = \texttt{0.19290131679691243}\ldots$, $C_{\mathbb{Z}[i]} = \texttt{2.58498175957925322}\ldots$) and $\frac{L'(1, \chi_{-3})}{L(1, \chi_{-3})} = \gamma + \ln\Omega_{\mathbb{Z}[\omega]}$ ($L'(1, \chi_{-3}) = \texttt{0.22266298696860151}\ldots$, $C_{\mathbb{Z}[\omega]} = \texttt{3.42988473386047233}\ldots$), certified identically against $|\eta(i)| = \frac{\Gamma(1/4)}{2\pi^{3/4}}$ and $|\eta(\frac{1+i\sqrt{3}}{2})| = \frac{3^{1/8}\Gamma(1/3)^{3/2}}{2\pi}$ to `3.73e-155`!*

3. **Unconditional Chudnovsky Transcendence vs. the Honest `[OPEN]` Log-of-Period Wall (`[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[OPEN]`):**
   - **Unconditionally Transcendental (`[PROVED (unconditional)]` + `[CITED]` Lindemann 1882 / Chudnovsky 1976 / Nesterenko 1996):**
     1. The Kronecker simple-pole residues $\operatorname{Res}_{s=1}\zeta_{\mathbb{Z}[i]}(s) = \pi \in \mathbb{T}$ and $\operatorname{Res}_{s=1}\zeta_{\mathbb{Z}[\omega]}(s) = \frac{2\pi}{\sqrt{3}} \in \mathbb{T}$ (Lindemann);
     2. The CM Dedekind eta moduli $|\eta(i)| = \frac{\Gamma(1/4)}{2\pi^{3/4}} \in \mathbb{T}$ and $|\eta(\frac{1+i\sqrt{3}}{2})| = \frac{3^{1/8}\Gamma(1/3)^{3/2}}{2\pi} \in \mathbb{T}$, AND the **exponentiated Kronecker–Selberg constant-term defects**
        $$\exp\!\left(\frac{C_{\mathbb{Z}[i]}}{\pi} - 2\gamma\right) = \Omega_{\mathbb{Z}[i]} = \frac{4\pi^3}{\Gamma(1/4)^4} \in \mathbb{T}, \qquad \exp\!\left(\frac{\sqrt{3}\,C_{\mathbb{Z}[\omega]}}{2\pi} - 2\gamma\right) = \Omega_{\mathbb{Z}[\omega]} = \frac{16\pi^4}{3\sqrt{3}\,\Gamma(1/3)^6} \in \mathbb{T}$$
        (since any algebraic relation $\pi^a \Gamma(1/4)^b \in \overline{\mathbb{Q}}$ or $\pi^a \Gamma(1/3)^b \in \overline{\mathbb{Q}}$ with $(a, b) \neq (0, 0)$ contradicts **Chudnovsky's Theorem 1976** `[CITED]`: $\operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \Gamma(1/4)) = \operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \Gamma(1/3)) = 2$!);
     3. By **Nesterenko (1996)** (`[CITED]`), $\Omega_{\mathbb{Z}[i]}$ is even **algebraically independent of $e^\pi$**, and $\Omega_{\mathbb{Z}[\omega]}$ is **algebraically independent of $e^{\pi\sqrt{3}}$**!
   - **Honest `[OPEN]` Logarithm-of-Period Wall Separating $\gamma$ from $\ln\pi$:**
     *While $\Omega_{\mathbb{Z}[i]}, \Omega_{\mathbb{Z}[\omega]} \in \mathbb{T}$ are unconditionally transcendental periods, taking their logarithm $\ln\Omega_K$ crosses from periods to **logarithms of periods**: $e^x \in \mathbb{T}$ does NOT imply $x \notin \overline{\mathbb{Q}}$ (indeed $e^1 = e \in \mathbb{T}$ while $1 \in \mathbb{Q}$!). Consequently, proving $\ln\pi \notin \mathbb{Q}$, $\ln\Omega_K \notin \mathbb{Q}$, $\gamma \notin \mathbb{Q}$, or $\gamma + \ln\pi \notin \mathbb{Q}$ remains strictly **`[OPEN]`** unconditionally — though **Schanuel's Conjecture** immediately proves $\operatorname{tr.deg}_{\mathbb{Q}}\mathbb{Q}(\pi, \ln\pi) = 2$ (hence $\ln\pi \in \mathbb{T}$, **`[PROVED (conditional)]`**) by applying Schanuel to $\{i\pi, \ln\pi\}$!* $\blacksquare$

---

## Part IV — Front 4: Quantitative Transcendence Audit, Consolidated `[NULL]` Wall Atlas, & Honest `[OPEN]` Scorecard

### 4.1 Complete 13-Check Verification Ledger (`verify_schlafli_continuous_pd_volumes_5d.py`)

Executed under the strict 4-thread CPU cap (`OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4`): **13/13 checks PASSED, 0 FAILED in `17.34s`, exit code `0`**.

| Check | Target Mathematical Certification | Key Quantitative Result | Status |
|---|---|---|---|
| **Check `1.1`** | 2D & $d$D flat-threshold curves, mod-$q$/mod-$2$ irrat., & $O(d^{-6})$ series | `sec err = 7.11e-161`, $d = 2..8$ Gram exact, $d = 3..20$ irrat., $d = 10^4$ err `9.93e-25` | **PASS** |
| **Check `1.2`** | Analytic continuation across $p = \infty$ to $p = i\tau$ (2D & $d$D) | `SymPy` $G^{-1}, \Gamma_d^{-1}$ exact; $w = 1/p^2$ bridge `1.79e-38`; $r_{\mathrm{in}}(i\tau)$ `4.89e-162`; $\phi^3$ `1.56e-159` | **PASS** |
| **Check `1.3`** | Galois star-polygon duality & signature switching ($m = 5, 7, 8, 10, 12$) | All 5 $\Psi_m(x)$ exact; $(2,1) \leftrightarrow (3,0)$, $(d,1) \leftrightarrow (d+1,0)$, exact flat `{10/3, 5}` | **PASS** |
| **Check `2.1`** | 150-dps volume constants & Curve A $V_{\mathrm{bipyr}}(p) = 2p\Lambda(\frac{\pi}{p})$ | $V_{\mathrm{tet}} = \frac{3\sqrt{3}}{4}L_3$, $V_{\mathrm{oct}} = 4G$, $V_{\mathrm{bipyr}}(12) = 2 V_{\mathrm{oct}} + 3 V_{\mathrm{tet}}$, `max_err = 1.42e-160` | **PASS** |
| **Check `2.2`** | Curve B $V_3(p)$ ($p_{\mathrm{crit}} \to V_{\mathrm{tet}} \to V_{\mathrm{oct}} = 4G$) & Schläfli ODE | `SymPy` $\partial B/\partial\delta \equiv 0$ exact; endpoints `1.58e-148`; ODE `7.36e-91`; quad `1.38e-74` | **PASS** |
| **Check `2.3`** | Minimal polynomials $P_p(x)$, Salem moduli, & Baker independence ($7, 8, 10, 12$) | All 5 $P_p$ exact & irred.; $y_7, y_8, y_{10}$ Salem; $\mathrm{LC}(P_{12}) = 2$, $43 \parallel \Delta_7$, $11 \parallel \Delta_{10}$ | **PASS** |
| **Check `2.4`** | Kubert distribution law, $m = 12$ mixing, & exact Kubert rank | Kubert err `1.72e-154`; $m = 12$ err `8.74e-157`; exact nullity $= \frac{1}{2}\varphi(m)$ ($m = 3..15$) | **PASS** |
| **Check `2.5`** | Simultaneous multi-point Padé & 1-fold shared-$D_{8n-1}^2$ audit at $p = 12$ | Type-II `0.22945 -> 0.01715`; 1-fold `0.353944 < 0.398674 < 0.425472 < 0.745961` (`[NULL]`) | **PASS** |
| **Check `3.1`** | 150-dps first derivatives of $\ln V_{\mathrm{sph}}, \ln V_{\mathrm{ball}}$ at $d = 0..4$ | Cauchy + digamma `max_err = 4.27e-160`; $(\ln V_{\mathrm{sph}})'(2) = \frac{1}{2}(\ln\pi + \gamma)$ | **PASS** |
| **Check `3.2`** | 150-dps higher derivatives $k = 2..6$ at $d = 1, 2$ extracting $\zeta(2..6)$ | Cauchy + polygamma `max_err = 3.54e-153`; $(\ln V_{\mathrm{sph}})'''(2) = \frac{1}{4}\zeta(3)$ | **PASS** |
| **Check `3.3`** | Continuous-$d$ Schläfli–Ruben spherical simplex integral $F_d(\rho)$ | $F_d(\frac{1}{2}) = \frac{1}{d+1}$ for $d \in \{1, 1.5, 2, 2.5, 3, 4\}$ (`5.10e-57`); derivative err `2.24e-37` | **PASS** |
| **Check `3.4`** | 150-dps Epstein zeta $s = 2$ & Kronecker / Chowla–Selberg $s = 1$ on $\mathbb{Z}[i], \mathbb{Z}[\omega]$ | $\Omega_{\mathbb{Z}[i]}, \Omega_{\mathbb{Z}[\omega]}$, $|\eta(i)|, |\eta(\omega)|$, $L'(1, \chi)$ `max_err = 3.73e-155` | **PASS** |
| **Check `4.1`** | Master quantitative scorecard & benchmark ordering consistency | `0.01715 < 0.353944 < 0.398674 < 0.40006 < 0.425472 < 0.677400 < 0.745961 < 1` verified | **PASS** |

---

### 4.2 Master Quantitative Transcendence & Diophantine Scorecard

#### A. Unconditional Wins Along the Continuous $(p, d)$ Curves (`[PROVED (unconditional)]`)

| Object on $(p, d)$ Plane | Exact Unconditional Arithmetic Theorem | Proof Engine |
|---|---|---|
| Flat threshold $p_{\mathrm{crit}}(d) = \frac{2\pi}{\arccos(1/d)}$ ($d \in \mathbb{Q} \cap (1, \infty) \setminus \{2\}$) | **Transcendental** ($p_{\mathrm{crit}}(d) \in \mathbb{T}$) | Elementary Chebyshev + Niven + Gelfond–Schneider |
| Schläfli derivatives $\frac{dV_3}{d\alpha}(p) = -3\ln y_p$, $\frac{1}{\pi}\frac{dV_3}{dp}(p) = \frac{6}{p^2}\ln y_p$ ($p \in \mathbb{Q} \cap (p_{\mathrm{crit}}(3), \infty) \setminus \{6\}$) | **Transcendental** ($\in \mathbb{T}$) | Facet Gram inverse + Hermite–Lindemann |
| Joint set $\{\pi,\; V_3'(7),\; V_3'(8),\; V_3'(10),\; V_3'(12)\}$ & all pairwise ratios $V_3'(p_1)/V_3'(p_2)$ | **$\overline{\mathbb{Q}}$-linearly independent**; every ratio $\in \mathbb{T}$ | Salem moduli + Galois inertia ($43, 11, \mathrm{LC} = 2$) + Baker |
| Phase-boundary jump $(\ln V_{\mathrm{sph}})'(1) - (\ln V_{\mathrm{sph}})'(2) = \ln 2$ | **Transcendental** ($\in \mathbb{T}$) | Digamma reflection + Hermite–Lindemann |
| Even derivatives $\left.\frac{d^{2m}}{dd^{2m}}\ln V_{\mathrm{sph}}\right|_{d=1,2} \in \mathbb{Q}^\times \pi^{2m}$ ($m \ge 1$) | **Transcendental** ($\in \mathbb{T}$) | Polygamma + Lindemann |
| Third derivatives $\left.\frac{d^3}{dd^3}\ln V_{\mathrm{sph}}\right|_{d=2} = \frac{1}{4}\zeta(3)$, $\left.\right|_{d=1} = \frac{7}{4}\zeta(3)$ | **Irrational** ($\notin \mathbb{Q}$) | Polygamma + Apéry (1978) |
| Kronecker residues $\pi, \frac{2\pi}{\sqrt{3}}$ & Chowla–Selberg periods $\Omega_{\mathbb{Z}[i]} = \frac{4\pi^3}{\Gamma(1/4)^4}$, $\Omega_{\mathbb{Z}[\omega]} = \frac{16\pi^4}{3\sqrt{3}\Gamma(1/3)^6}$ | **Transcendental** ($\in \mathbb{T}$); alg. indep. of $e^\pi, e^{\pi\sqrt{3}}$ | Kronecker limit + Chudnovsky (1976) / Nesterenko (1996) |

#### B. Quantitative Single-Point vs. Simultaneous $p = 12$ Padé / Hypergeometric Leaderboard ($\Theta > 1$ Required for Irrationality)

| Engine & Target | $\Theta$ (Canonical / Simultaneous) | Gap to $1$ | Status |
|---|---:|---:|---|
| Type-II Simultaneous Hermite–Padé $(G, L(2, \chi_{-3}))$ ($n = 6$, Check `2.5`) | **`0.01715`** ($\to 0$) | $-0.983$ | **`[NULL]`** (Cramer explosion) |
| 1-Fold Shared-$D_{8n-1}^2$ Simultaneous Legendre Kernel $(G, L(2, \chi_{-3}))$ (Check `2.5`) | **`0.353944`** | $-0.646$ | **`[NULL]`** (coprime $4^n, 9^n$ LCM wall) |
| 1-Fold Pure $I_1^{(G)}$ (Catalan $G$, single-point) | `0.398674` | $-0.601$ | `[PROVED (unconditional)]` / `[OPEN]` |
| Joint $W(D_5) + K_{3,\mathrm{half}}^{(G)}$ Shared-LCM $(13, 6)$ ([`sophomores_dream_gieseking_pipi_pade_5d.md`](file:///D:/Math/operator_theory/theorems/sophomores_dream_gieseking_pipi_pade_5d.md)) | **`0.40006`** | $-0.600$ | **`[NULL]`** (conductor-$3$ vs. $4$ LCM wall) |
| 1-Fold Pure $I_1^{(3)}$ ($L(2, \chi_{-3})$, single-point) | `0.425472` | $-0.575$ | `[PROVED (unconditional)]` / `[OPEN]` |
| Paper 18 $S_5 + \text{SNF}$ $v = (3, 4, 5, 9, 6)$ (Catalan $G$, #1 Catalan) | **`0.677400`** | $-0.323$ | `[CITED]` / `[OPEN]` |
| **Flagship $W(D_5)$ `sym (4; 1^5)` ($L(2, \chi_{-3})$, bare sharp, #1 Overall!)** | **`0.745961`** | **$-0.254$** | `[CITED]` / **`[OPEN]`** |

---

### 4.3 Consolidated Honest `[NULL]` Obstruction Atlas & `[OPEN]` Frontier

| Obstruction / Open Problem | Exact Mathematical Diagnosis | Provenance |
|---|---|---|
| **Schläfli Derivative-to-Integral Wall ($V_3'(\alpha) \in \mathbb{T} \not\Rightarrow V_3(\alpha) \in \mathbb{T}$)** | Although $\frac{dV_3}{d\alpha}(p) = -3\ln y_p \in \mathbb{T}$ at EVERY rational $p > p_{\mathrm{crit}}(3)$ ($p \neq 6$), integrating a transcendental function over an interval of transcendental/algebraic endpoints ($V_3(6) = 3\int_{\pi/3}^{\arccos(1/3)} \ell(\alpha)\,d\alpha$) does NOT preserve transcendence unconditionally — a function with transcendental derivative at every rational point can easily take rational values at isolated points (e.g. $f(x) = \int_0^x \ln(2+t)\,dt$ has $f(0) = 0 \in \mathbb{Q}$ and $f'(x) \in \mathbb{T}$ at all $x \in \mathbb{Q} \setminus \{-1\}$!). Bridging $\ell(\alpha) \in \mathbb{T}$ to $V_{\mathrm{tet}}, V_{\mathrm{oct}} \notin \mathbb{Q}$ requires a genuine **Padé / linear-form-in-dilogarithms** engine ($\Theta > 1$) or **Grothendieck's Period Conjecture**! | **`[PROVED (unconditional)]` + `[NULL]`** |
| **Simultaneous Multi-Point $p = 12$ LCM / Cramer Wall** | Combining $G$ (conductor $4$, $2$-adic drag) and $L(2, \chi_{-3})$ (conductor $3$, $3$-adic structure) into a single simultaneous rational denominator $Q$ ALWAYS pays a coprime-conductor penalty (1-fold $36^n$ vs. $4^n$ or $9^n$: `0.353944 < 0.398674 < 0.425472`) or $n^2$-order Cramer explosion (Type-II Hermite–Padé: `0.01715`), strictly underperforming single-point $W(D_5)$ (`0.745961`)! | **`[PROVED (unconditional)]` + `[NULL]`** |
| **Product-of-Logs Wall for Raw $V_3'(p) = \frac{6\pi}{p^2}\ln y_p$** | Unlike $\frac{dV_3}{d\alpha} = -3\ln y_p \in \mathbb{T}$ and $\frac{1}{\pi}\frac{dV_3}{dp} \in \mathbb{T}$, the raw $p$-derivative is a product of two algebraic-number logarithms $(-i\ln(-1))\cdot\ln y_p$: transcendental conditionally on **Schanuel's Conjecture**, strictly **`[OPEN]`** unconditionally. | **`[PROVED (conditional)]` + `[OPEN]`** |
| **Logarithm-of-Period Wall for $\gamma$ and $\ln\pi$** | Chudnovsky (1976) proves $\Omega_{\mathbb{Z}[i]} = \frac{4\pi^3}{\Gamma(1/4)^4} \in \mathbb{T}$ and $\Omega_{\mathbb{Z}[\omega]} = \frac{16\pi^4}{3\sqrt{3}\Gamma(1/3)^6} \in \mathbb{T}$ unconditionally, yet taking logarithms $\ln\Omega_K$ breaks period transcendence (since $e^{\overline{\mathbb{Q}}^\times} \subset \mathbb{T}$). Thus $\gamma \notin \mathbb{Q}$, $\ln\pi \notin \mathbb{Q}$, and $\gamma + \ln\pi \notin \mathbb{Q}$ remain **`[OPEN]`** unconditionally (with $\ln\pi \in \mathbb{T}$ conditional on Schanuel). | **`[NULL]` + `[OPEN]`** |
| **Irrationality of $G$, $L(2, \chi_{-3})$, $\zeta(5)$, & Milnor's Conjecture** | $G \notin \mathbb{Q}$, $L(2, \chi_{-3}) \notin \mathbb{Q}$, $G / (\sqrt{3} L(2, \chi_{-3})) \notin \mathbb{Q}$ (equivalently $\dim_{\mathbb{Q}} V_{12} = 2$), $\zeta(5) \notin \mathbb{Q}$, and transcendence of $\zeta(3)$ remain flagship **`[OPEN]`** problems cleanly isolated by our theorems. | **`[OPEN]`** |
