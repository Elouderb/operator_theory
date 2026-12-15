# The 6D Master Space $(s, u, q, r, a, b)$ and Elliptic Higher-Rung Dynamics

**Date:** 2026-12-12  
**Status:** Complete, self-contained mathematical theory and high-precision verification of the 6-dimensional master space $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$ (and its 7D modular lift $\mathcal{M}_7 \to \mathcal{M}_{1,1}$), unifying the elliptic $(s, u, q)$ surface ([`elliptic_suq_surface.md`](./elliptic_suq_surface.md)), Strip $3 \to 4$ deformed tetration ([`strip34.tex`](../paper/sections/strip34.tex)), negative-rank descent ([`rank_minus_one.md`](./rank_minus_one.md)), and Paper 4's elliptic pencil ([`elliptic.tex`](../paper4/sections/elliptic.tex)).  
**Verification Script:** [`scratch/verify_suqrab_master.py`](../scratch/verify_suqrab_master.py) (55/55 checks passing in $< 30\text{ s}$ at $\le 4$ CPU threads: 17–31 digit `mpmath` verification + exact `SymPy` symbolic proofs).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic identity verified in `SymPy`.
- **`[NUMERICAL]`** — numerically verified in `mpmath` (precision stated explicitly).
- **`[NULL]`** — conjectured/expected property fails rigorously (obstruction proved), or reduces to pure gauge/relabelling.
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §0 | Unified conventions and the 1-parameter gauge family $\Phi_C(u) = \Phi_{s,q;\tau}^{\mathrm{ctr}}(u) + C$ | Def. | Unifies center-gauge ($C = 0$), $s = 1$ origin-gauge ($C = (1-q)\omega_1 - q\eta_1$), and compact-phase $0^+$-gauge ($C = L_{s,q;\tau}$). |
| Thm. I.1 | 7D modular bundle $\mathcal{M}_7 \to \mathcal{M}_{1,1}$, 5D incidence hypersurface $\mathcal{H}$, modular-weight jump of $b$, and Strip-3 homothety breaking | `[PROVED]` + `[NULL]` | $\mathcal{H}^{(1)}$ ($b$ weight $-1$) and $\mathcal{H}^{(2)}$ ($b$ weight $0$) are $\mathrm{SL}_2(\mathbb{Z})$-equivariant; Strip 3 ($r = 3$) breaks lattice homothety unless $\omega_1$ is normalized or $x/\omega_1$ is used. |
| §I.2–I.3 | Complete real/complex stratification & exact projection/degeneration tower $\mathcal{M}_7 \to (s,q,r,a,b) \to (q,r,a,b) \to \text{Goodstein}$ | `[PROVED]` | Exact feature-survival accounting: 2-torsion walls survive hyperbolic nodal degeneration onto Paper 4's nodal law; all finite Lie closures vanish on the elliptic lift except the 6 extended-$s=0$ CM islands. |
| **Thm. II.1** | **Elliptic Shell–Thron Whitney Cusp Catastrophe & Bistable Hysteresis Window** (Flagship) | `[PROVED]` + `[NUMERICAL]` (26–30 digits) | Because $\Phi''$ flips sign at $u = \omega_1$, $g(x) = \Phi_C(x) - x\Phi'(x)$ peaks uniquely at $x = \omega_1$ with $g(\omega_1) = C - \omega_1 F_{s,q}(e_1)$. For $C < C_{\mathrm{cusp}}$ (including center-gauge), NO Shell–Thron fold exists; at $C = C_{\mathrm{cusp}}$, a codimension-2 supercritical pitchfork/cusp forms at $\omega_1$; for $C > C_{\mathrm{cusp}}$, **two saddle-node folds** $x_*^- < \omega_1 < x_*^+$ create a **bistable window** $(a_{\mathrm{low}}, a_{\mathrm{high}})$ with 3 fixed points ($x_1 < x_2 < x_3$), replacing Construction A's Kneser divergence by a second globally attracting elliptic branch $x_3(a)$. |
| **Thm. II.2** | **Exact $q_\tau$-Series for $\eta_1 + \omega_1 e_1$ & Rhombic Critical Cusp Modulus $T_{\mathrm{cusp}}$** | `[PROVED]` + `[NUMERICAL]` (28–31 digits) | Proves $\eta_1 + \omega_1 e_1 = \frac{\pi^2}{4\omega_1}\bigl[1 + 8\sum_{n\ge 1}\frac{(-1)^{n-1} n q_\tau^n}{1 - q_\tau^n}\bigr] > \frac{\pi^2}{4\omega_1} > 0$ on ALL rectangular lattices (no origin-gauge fold at $s=1$), while on rhombic lattices $\tau = \frac{1}{2} + iT$ it vanishes uniquely at $T_{\mathrm{cusp}} = 0.354729892522431290272862\ldots < \frac{1}{2}$, yielding an unshifted origin-gauge bistable double-fold for $0 < T < T_{\mathrm{cusp}}$. |
| Thm. II.3 | Elliptic Period-Doubling Dichotomy across $s = \frac{1}{2}$ | `[PROVED]` + `[NUMERICAL]` (23 digits) | Period-doubling ($\lambda = -1$) ALWAYS occurs for $0 < s \le \frac{1}{2}$ and $(s = 0, q \in [\frac{1}{2}, 1))$ ($h(0^+) = -\infty$), whereas for $s > \frac{1}{2}$, $h(0^+) = K_C$ is finite (and in origin-gauge at $s = 1$ on $\tau = i$, no period-doubling occurs: $\lambda \to -1^+$ as $a \to 0^+$). |
| Thm. II.4 | Continuous-Height Elliptic Tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$, KBM Uniqueness & Dual Concavity/Convexity Flip | `[PROVED]` + `[NUMERICAL]` (29–31 digits) | Koenigs linearization builds real-analytic $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ on every attracting branch with exact KBM uniqueness; lower-branch tetration ($x_0 < x_1 < \omega_1$) is **strictly concave** ($\partial_y^2 T < 0$), whereas upper-branch tetration ($x_0 > x_3 > \omega_1$) is **strictly convex** ($\partial_y^2 T > 0$). |
| Thm. II.5 | Compact $\mathbb{S}^1$-Phase Dynamics, Wrapping Threshold $a_{\mathrm{wrap}}$, Quantized Circle Endomorphisms & Arnold Tongues | `[PROVED]` + `[NUMERICAL]` (22–31 digits) | Universal saddle-node $x_*^+ \in (\omega_1, 2\omega_1)$ with $a_{\mathrm{crit}}^+ < a_{\mathrm{wrap}} = \widetilde{\Phi}^{-1}(L/\omega_1)$ ($a_{\mathrm{wrap}} = 1$ when $\omega_1 = 1$). Beyond $a_{\mathrm{wrap}}$, wrapping produces quantized smooth degree-$d$ circle endomorphisms at $a_d = \widetilde{\Phi}^{-1}(d L/\omega_1)$ ($1 \le d < 2\omega_1$) and phase-locked Arnold-tongue rotation under phase shifts. |
| Thm. III.1 | Non-Compact Elliptic Downward Ladder ($r \le 0$), Global Lipschitz Tropical Bound & Bottom-Limit Trichotomy | `[PROVED]` + `[NUMERICAL]` (29 digits) + `[NULL]` | Global uniform bound $0 < a[0]_{s,q;h}^{\mathrm{ell}} b - \max(a,b) \le \frac{h\ln 2}{F_{s,q}(e_1)}$ (valid even at $q = 1$). Exact bottom limit $\max(a,b)$ ($c > e^{1/e}$), $\max(a,b,\Phi^{-1}(e))$ ($c = e^{1/e}$), $\max(a,b,\Phi^{-1}(p_2(c)))$ ($1 < c < e^{1/e}$, resonant rate $2^{-n}$ at $c = \sqrt{2}$). Naive $\Phi^{-1}$-self-conjugation fails globally (`[NULL]`). |
| **Thm. III.2** | **Compact $\mathbb{S}^1$-Phase Rigidity & No-Go Theorem Below Rank 1** | `[PROVED]` | Every continuous injective $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ is a degree-$\pm 1$ homeomorphism, forcing $(\mathbb{S}^1, \star_\varphi) \cong (\mathbb{S}^1, +)$: no non-group rank-$0$/negative semigroup, no multiplicative conjugate, and every continuous branch of $[m]$-endomorphism descent ($|m| \ge 2$) collapses to $a \oplus b \oplus t_0$. |
| Thm. IV.1 | Exact 6D Tangent 1-Form $du$ & Kullback–Leibler $s$-Sensitivity Law | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (17 digits) | Closed formulas for all four partials $(\partial_a u, \partial_b u, \partial_q u, \partial_s u)$ on $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$, and exact information-theoretic identity $\partial_s F_{s,q}(w) = \frac{F_{s,q}(w)}{s^2} D_{\mathrm{KL}}(\mathrm{Bern}(p_{s,q}(w)) \| \mathrm{Bern}(q)) \ge 0$. |
| Thm. IV.2 | Frobenius Integrability of Parameter Flows vs. Vertical Lie Non-Integrability & $s$-Independent Holonomy Ratio | `[PROVED]` + `[PROVED (computer-assisted)]` | $[\widehat{\partial}_s, \widehat{\partial}_q] = 0$ (integrable parameter foliation on $\mathcal{H}^{(k)}$), whereas translation fields $V_{s,q}^{\mathrm{ell}}$ have $\dim\operatorname{Lie} = \infty$ everywhere on $\mathbb{R} \times [0,1]$, with exact $s$-independent infinitesimal holonomy ratio $[V_{s,q}, \partial_s V_{s,q}] / [V_{s,q}, \partial_q V_{s,q}] = q(1-q)\ln\wp(u)$. |
| Thm. IV.3 | Canonical Symplectic Structure & Exact Geometric Measure of the $r = 2$ and $r = 3$ Seams | `[PROVED]` + `[NUMERICAL]` (29 digits) | Strip 1 (and all $r \le 1$) is a unit-Jacobian symplectomorphism of $\omega_2^{(1)} = d\Phi(a) \wedge d\Phi(b)$; Strip 2 switches to degenerate $\omega_2^{(2)} = \Phi(a)\,d\Phi(a) \wedge db$, vanishing and reversing orientation across the identity wall $a = e_\Phi$; Strip 3 contracts exponentially via $V_a(u)\,da \wedge dy$. |
| §IV.4 | Dimensional Architecture Synthesis Table (3D / 4D / 5D / 6D / 7D) | Synthesis | Unified structural map of all coordinate projections of the operator-theory program. |

---

## 0. Standing Conventions and Canonical Gauges

We retain the unified notation of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) §0:
- $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z} \subset \mathbb{C}$ is a real-conjugation-invariant lattice ($\bar\Lambda = \Lambda$, $\omega_1 > 0$, $\tau := \omega_3/\omega_1 \in \mathbb{H}$, $\omega_2 := \omega_1 + \omega_3$, modular nome $q_\tau := e^{2\pi i\tau}$, Jacobi nome $q_{\mathrm{jac}} := e^{i\pi\tau}$), defining the smooth real elliptic curve $E_\tau = \mathbb{C}/\Lambda$ with Weierstrass invariants $g_2, g_3 \in \mathbb{R}$, discriminant $\Delta = g_2^3 - 27g_3^2 \neq 0$, roots $e_k = \wp(\omega_k)$, quasi-periods $\eta_k = \zeta(\omega_k)$, real identity branch $I := (0, 2\omega_1)$, and identity oval $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$.
- On the positivity chamber $e_1 = \wp(\omega_1) > 0$ (all rectangular lattices $\tau = iT$, $T > 0$, and all rhombic lattices $\tau = \frac{1}{2} + iT$, $T > \frac{1}{2}$; Theorem 2.1 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md)), the elliptic $(s, u, q)$ generator derivative is
  $$\Phi'_{s,q;\,\tau}(u) := F_{s,q}\bigl(\wp(u;\tau)\bigr) = \begin{cases} \bigl((1-q) + q\,\wp(u;\tau)^s\bigr)^{1/s}, & s \neq 0, \\ \wp(u;\tau)^q, & s = 0, \end{cases} \qquad (s \in \mathbb{R},\; q \in [0, 1]). \tag{0.1}$$
  At $s = 1$, $\Phi'_{1,q;\tau}(u) = (1-q) + q\wp(u)$ remains strictly positive on $I$ even when $e_1 \le 0$, provided $\frac{1-q}{q} > -e_1$, i.e. $0 \le q < q_{\max}(\tau) := \frac{1}{1 - e_1}$ (`elliptic.tex` Prop. `prop:ell-bijection`).
- **Universal inflection property:** For every $(s, q) \in \mathbb{R} \times (0, 1]$ on $e_1 > 0$ (and for $s = 1$, $0 < q < q_{\max}(\tau)$ on any real lattice), $\Phi''_{s,q;\tau}(u) = F'_{s,q}(\wp(u))\,\wp'(u)$ satisfies:
  $$\Phi''_{s,q;\,\tau}(u) < 0 \text{ on } (0, \omega_1), \qquad \Phi''_{s,q;\,\tau}(\omega_1) = 0, \qquad \Phi''_{s,q;\,\tau}(u) > 0 \text{ on } (\omega_1, 2\omega_1). \tag{0.2}$$
- **Unified 1-parameter gauge family:** Define the **center-gauge** antiderivative
  $$\Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u) := \int_{\omega_1}^u \Phi'_{s,q;\,\tau}(t)\,dt, \qquad \Phi^{\mathrm{ctr}}(\omega_1) = 0, \qquad \Phi^{\mathrm{ctr}}(2\omega_1 - u) = -\Phi^{\mathrm{ctr}}(u),$$
  with half-period integral $L_{s,q;\tau} := \int_0^{\omega_1} \Phi'_{s,q;\tau}(t)\,dt \in (0, \infty]$. Every smooth antiderivative of $\Phi'_{s,q;\tau}$ belongs to the **1-parameter additive gauge family**
  $$\Phi_C(u) := \Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u) + C \qquad (C \in \mathbb{R}). \tag{0.3}$$
  Three canonical gauges appear as distinguished slices of (0.3):
  1. **Center-gauge ($C = 0$):** $\Phi^{\mathrm{ctr}}(\omega_1) = 0$, valid across the entire $(s, q)$-plane; neutral element $e_0 = \omega_1$.
  2. **Origin-gauge at $s = 1$ ($C = C_{1,q}^{\mathrm{orig}} := (1-q)\omega_1 - q\eta_1$):** $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u;\tau)$, recovering Paper 4's elliptic pencil (`elliptic.tex` eq. (28)) and satisfying $f_{1,0;a}(x) = xa$ at $q = 0$. More generally, for any $s > \frac{1}{2}$, subtracting the finite constant term $C_{s,q;\tau}^{\mathrm{reg}}$ in the Laurent asymptotic $\Phi_{s,q}^{\mathrm{ctr}}(u) = -q^{1/s}/u + C_{s,q;\tau}^{\mathrm{reg}} + O(u^{\min(1, 2s-1)})$ defines the **Hadamard origin-gauge** $\Phi_{s,q;\tau}^{\mathrm{orig}}(u) = \Phi^{\mathrm{ctr}}(u) - C_{s,q;\tau}^{\mathrm{reg}}$ (so $K_C := C - C_{s,q;\tau}^{\mathrm{reg}} = 0$).
  3. **Compact-phase $0^+$-gauge ($C = L_{s,q;\tau} < \infty$):** Valid for $s < 0$ or $(s = 0, q < \frac{1}{2})$,
     $$\widetilde{\Phi}_{s,q;\,\tau}(u) := \int_0^u \Phi'_{s,q;\,\tau}(t)\,dt = \Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u) + L_{s,q;\,\tau}, \qquad \widetilde{\Phi}(0^+) = 0,\; \widetilde{\Phi}(\omega_1) = L,\; \widetilde{\Phi}(2\omega_1) = 2L = \Pi_A.$$
  *Gauge invariance note:* Positive scaling $\Phi \mapsto \kappa\Phi$ ($\kappa > 0$) leaves BOTH Strip 1 ($A_\Phi(a,b) = \Phi^{-1}(\Phi(a)+\Phi(b))$) and Strip 2 ($M_\Phi(a,b) = \Phi^{-1}(b\,\Phi(a))$) invariant, whereas additive shifting $\Phi \mapsto \Phi + C$ genuinely changes both the Strip-1 identity $e_C = \Phi_C^{-1}(0)$ and the Strip-2 / Strip-3 dynamics!

---

## Part I — Bundle, Stratification & Degeneration Tower of $(s, u, q, r, a, b)$

### I.1 The 7D Modular Bundle, 6D Master Fiber & Incidence Hypersurface

**Definition I.1 (The 7D modular bundle $\mathcal{M}_7$, 6D fiber $\mathcal{M}_6(\tau)$, and incidence hypersurface $\mathcal{H}$).**
Let $\mathcal{M}_{1,1} = \mathbb{H}/\mathrm{SL}_2(\mathbb{Z})$ be the moduli stack of smooth elliptic curves (with real locus $\mathcal{M}_{1,1}(\mathbb{R})$ consisting of rectangular $\tau = iT$ and rhombic $\tau = \frac{1}{2} + iT$ components).
1. Over each $\tau \in \mathcal{M}_{1,1}(\mathbb{R})$, the **6D master space** is the fiber
   $$\mathcal{M}_6(\tau) := \bigl\{(s, u, q, r, a, b) \in \mathbb{R}_s \times I_u \times [0, 1]_q \times \mathbb{R}_r \times I_a \times \mathcal{B}_r\bigr\},$$
   where the second-argument carrier $\mathcal{B}_r$ equals $I = (0, 2\omega_1)$ (or $E_\tau(\mathbb{R})^\circ$ in the compact phase) on the associative transport stratum $r \le 1$, $\mathbb{R}$ on the scalar-action seam $r = 2$, and the height domain $(h_{\min}, \infty)$ on the dynamical tetration stratum $r = 3$. The total space $\mathcal{M}_7 \to \mathcal{M}_{1,1}$ is the **7D modular master bundle**.
2. The **codimension-$1$ incidence hypersurface** $\mathcal{H}(\tau) := \{u = H_{s,q;\tau}(r; a, b)\} \subset \mathcal{M}_6(\tau)$ (dimension $5$ in $\mathcal{M}_6(\tau)$) is assembled across operational strata as:
   - **Associative negative & rank-$1$ stratum ($r \le 1$, non-compact $\mathbb{R}$-phase):** For any smooth 1-parameter exponential flow $E_c^{\circ t}$ on $\mathbb{R}$ ($c > 1$, e.g. Kneser's global real-analytic Abel flow $E_e^{\circ t}$ for $c = e > e^{1/e}$, or Koenigs flow for $c = \sqrt{2}$),
     $$H_{s,q;\,\tau}(r; a, b) := \Phi_{s,q;\,\tau}^{-1}\!\Bigl(E_c^{\circ(r-1)}\bigl(E_c^{\circ(1-r)}(\Phi_{s,q;\,\tau}(a)) + E_c^{\circ(1-r)}(\Phi_{s,q;\,\tau}(b))\bigr)\Bigr), \tag{I.1}$$
     which is real-analytic in all five independent coordinates $(s, q, r, a, b)$, restricting at $r = 1$ to the Strip-1 transport law $A_{s,q;\tau}^{\mathrm{ell}}(a, b) = \Phi^{-1}(\Phi(a)+\Phi(b))$, at $r = 0$ to elliptic log-sum-exp $a[0]_{s,q;h}^{\mathrm{ell}} b$, and at $r = -n$ to elliptic rank $-n$. (In the compact $\mathbb{S}^1$-phase, $r = 1$ defines the circle group law on $E_\tau(\mathbb{R})^\circ$, while $r < 1$ is obstructed by Theorem III.2.)
   - **Strip-2 scalar-action seam ($r = 2$):**
     $$H_{s,q;\,\tau}(2; a, b) := M_{s,q;\,\tau}^{\mathrm{ell}}(a, b) = \Phi_{s,q;\,\tau}^{-1}\bigl(b\,\Phi_{s,q;\,\tau}(a)\bigr). \tag{I.2}$$
   - **Strip-3 elliptic tetration stratum ($r = 3$):** On every attracting regime of $f_{s,q;a}(x) := M_{s,q;\tau}^{\mathrm{ell}}(a, x)$ (Part II),
     $$H_{s,q;\,\tau}(3; a, b) := T_{s,q;\,\tau}^{\mathrm{ell}}(a, b) = \psi_{s,q;a}^{-1}\bigl(\lambda(s,q;a)^b\,\psi_{s,q;a}(x_0)\bigr). \tag{I.3}$$
   - **Diagonal Goodstein-strip submanifold $\mathcal{D} := \{r = \lfloor r \rfloor + q\} \subset \mathcal{M}_6(\tau)$:** Locking the fractional part of $r$ to the weight $q \in [0, 1]$ cuts out the piecewise-smooth 4D hypersurface $\mathcal{H} \cap \mathcal{D}$, in which $q$ drives the continuous rank interpolation across each integer strip ($r = 1+q$ on Strip $1 \to 2$, $r = 2+q$ on Strip $2 \to 3$, $r = 3+q$ on Strip $3 \to 4$, $r = -n+q$ on Strip $-n \to -(n-1)$), directly lifting Construction A's strip-by-strip hyperoperation ladder.

**Theorem I.1 (Modular covariance, modular-weight jump of $b$, and Strip-3 homothety obstruction; `[PROVED]` + `[NULL]`).**
*Let $\lambda \in \mathbb{R}_{>0}$ be a real lattice homothety $\Lambda \mapsto \Lambda/\lambda$ (or $\gamma = \begin{pmatrix} a' & b' \\ c' & d' \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ with $j(\gamma, \tau) = c'\tau + d'$, $\lambda = c'\tau + d'$ acting analytically), inducing the Möbius rank flow $q \mapsto q'$ with $c_{q'} = \lambda^{2s} c_q$ and differential scaling $\omega_{s,q;\Lambda/\lambda}(u/\lambda) = \kappa\,\omega_{s,q';\Lambda}(u)$, where $\kappa := \lambda^{-1}((1-q) + q\lambda^{2s})^{1/s}$ (Theorem 6.1 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md)). Work in either center-gauge ($C = 0$) or compact $0^+$-gauge ($C = L$).*
1. **Strip 1 ($r = 1$, $b$ of modular weight $-1$):** *The scalar $\kappa$ cancels identically in $\Phi(u) = \Phi(a) + \Phi(b)$, so $\mathcal{H}^{(1)}$ is **strictly equivariant**:*
   $$A_{s,q;\,\Lambda/\lambda}^{\mathrm{ell}}\!\left(\frac{a}{\lambda},\, \frac{b}{\lambda}\right) = \frac{1}{\lambda}\,A_{s,q';\,\Lambda}^{\mathrm{ell}}(a, b). \tag{I.4}$$
2. **Strip 2 ($r = 2$, $b$ of modular weight $0$):** *The scalar $\kappa$ cancels identically in $\Phi(u) = b\,\Phi(a)$, so $\mathcal{H}^{(2)}$ is **strictly equivariant** with $b$ invariant (weight $0$ instead of $-1$):*
   $$M_{s,q;\,\Lambda/\lambda}^{\mathrm{ell}}\!\left(\frac{a}{\lambda},\, b\right) = \frac{1}{\lambda}\,M_{s,q';\,\Lambda}^{\mathrm{ell}}(a, b). \tag{I.5}$$
3. **Negative rungs ($r \le 0$, temperature-weight coupling):** *Under $\Lambda \mapsto \Lambda/\lambda$, $\Phi_{s,q;\Lambda/\lambda}(u/\lambda) = \kappa\,\Phi_{s,q';\Lambda}(u)$ rescales the temperature parameter by $h \mapsto h/\kappa$ (equivalently base $c \mapsto c^{\kappa}$):*
   $$H_{s,q;\,\Lambda/\lambda;\,h}\!\left(r;\, \frac{a}{\lambda},\, \frac{b}{\lambda}\right) = \frac{1}{\lambda}\,H_{s,q';\,\Lambda;\,h/\kappa}(r; a, b) \qquad (r \le 0).$$
4. **Strip-3 homothety breaking (`[NULL]` for raw $f_{s,q;a}$):** *The raw Strip-2 self-map $f_{s,q;\Lambda;a}(x) = M_{s,q;\Lambda}^{\mathrm{ell}}(a, x)$ identifies the output point $x \in I$ (weight $-1$) with the Strip-2 scalar multiplier (weight $0$). Consequently, under $\Lambda \mapsto \Lambda/\lambda$ ($\lambda \neq 1$),*
   $$\lambda\,f_{s,q;\,\Lambda/\lambda;\,a/\lambda}\!\left(\frac{x}{\lambda}\right) = \Phi_{s,q';\,\Lambda}^{-1}\!\left(\frac{x}{\lambda}\,\Phi_{s,q';\,\Lambda}(a)\right) \neq f_{s,q';\,\Lambda;\,a}(x),$$
   *so raw elliptic tetration is **NOT** homothety-invariant across lattice scalings! Strict homothety equivariance is restored if and only if either (a) the lattice is normalized to $\omega_1 = 1$, or (b) the dimensionless normalized multiplier $\tilde{x} := x/\omega_1$ is used in $f_{s,q;\Lambda;a}^{\mathrm{norm}}(x) := \Phi^{-1}\bigl(\frac{x}{\omega_1}\Phi(a)\bigr)$.*

*Proof.* Integrate $\omega_{s,q;\Lambda/\lambda}(t/\lambda) = \kappa\,\omega_{s,q';\Lambda}(t)$ from $\omega_1$ (resp. $0$) to $u$ to obtain $\Phi_{s,q;\Lambda/\lambda}(u/\lambda) = \kappa\,\Phi_{s,q';\Lambda}(u)$ (zero integration constant in both center-gauge and $0^+$-gauge). Applying $\Phi_{s,q;\Lambda/\lambda}^{-1}(\kappa\,\cdot) = \lambda^{-1}\Phi_{s,q';\Lambda}^{-1}(\cdot)$ immediately proves (1)–(3), while replacing $b$ by $x/\lambda$ in (I.5) yields (4). Replacing $x$ by $x/\omega_1$ cancels the $1/\lambda$ factor since $\omega_1(\Lambda/\lambda) = \omega_1(\Lambda)/\lambda$. $\blacksquare$

---

### I.2 Complete Stratification of $\mathcal{M}_6(\tau)$ (Real & Complex)

The 6D master space $\mathcal{M}_6(\tau)$ (and its modular bundle $\mathcal{M}_7$) decomposes into four orthogonal, interacting stratifications:

1. **Base Modular Stratification ($\tau \in \mathcal{M}_{1,1}(\mathbb{R})$):**
   - **Rectangular stratum ($\Delta > 0$, $\tau = iT$, $T > 0$):** Always satisfies $e_1 > 0$ (full positivity on $I$). Split at the lemniscatic CM point $T = 1$ ($j = 1728$, $e_2 = 0$) into:
     - $0 < T \le 1$ ($e_2 \ge 0$): **1** real 2-torsion wall $q_3 = \frac{-e_3}{1-e_3}$ on $s = -1$;
     - $T > 1$ ($e_2 < 0$): **2** real 2-torsion walls $0 < q_2 < q_3 < 1$ on $s = -1$.
   - **Rhombic stratum ($\Delta < 0$, $\tau = \frac{1}{2} + iT$, $T > 0$):** Zero 2-torsion walls on $s = -1$ ($e_2, e_3 \notin \mathbb{R}$), split by four sharp critical moduli:
     - $T > \frac{1}{2}$ ($g_3 > 0$, $e_1 > 0$): **positivity chamber** (all $(s, q)$ positive on $I$);
     - $T = \frac{1}{2}$ ($\tau = \frac{1+i}{2}$, $j = 1728$, $g_3 = 0, g_2 < 0$, $e_1 = 0$): **rotated-square CM boundary** ($\wp$ has double zero at $\omega_1$);
     - $T_{\mathrm{cusp}} < T < \frac{1}{2}$ ($e_1 < 0$, $\eta_1 + \omega_1 e_1 > 0$, where $T_{\mathrm{cusp}} \approx 0.354730$): $s = 1$ origin-gauge bijective for $q < \frac{1}{1-e_1}$ with no fold bifurcation;
     - $T = T_{\mathrm{cusp}} \approx 0.3547298925$: **origin-gauge cusp locus** ($\eta_1 + \omega_1 e_1 = 0$, Theorem II.2);
     - $0 < T < T_{\mathrm{cusp}}$: **origin-gauge bistable double-fold chamber** at $s = 1$ (nested inside Paper 4's elliptic $2[r]2=4$ locus chamber $T < 1/\sqrt{3} \approx 0.577350$, where $T = \frac{1}{2\sqrt{3}}$? Note: $g_2(\frac{1}{2}+iT) = 0$ at $T = \frac{1}{2\sqrt{3}} \approx 0.288675$ and $T = \frac{\sqrt{3}}{2} \approx 0.866025$ — Eisenstein CM $j = 0$ fibers!).
2. **$(s, q)$-Plane Topological & Algebraic-Group Stratification:**
   - **Open Non-Compact $\mathbb{R}$-Phase:** $\{s > 0,\, q \in (0, 1]\} \cup \{s = 0,\, q \in [\frac{1}{2}, 1]\}$, where $L_{s,q;\tau} = \infty$ and $\Phi_{s,q;\tau} : I \xrightarrow{\sim} \mathbb{R}$.
   - **Open Compact $\mathbb{S}^1$-Phase:** $\{s < 0,\, q \in (0, 1)\} \cup \{s = 0,\, q \in [0, \frac{1}{2})\}$, where $L_{s,q;\tau} < \infty$ and $\overline{\Phi}_{s,q;\tau} : E_\tau(\mathbb{R})^\circ \xrightarrow{\sim} \mathbb{R}/2L\mathbb{Z}$.
   - **Codimension-1 Algebraic-Group Strata** (Theorem 1.3 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md)):
     - $s = +1$: single-valued 2nd-kind meromorphic differential $\omega_{1,q;\tau}$ on $E_\tau$, realizing the **$\mathbb{G}_a$-extension** $E^\natural$;
     - $s = -1$: single-valued 3rd-kind meromorphic differential $\omega_{-1,q;\tau}$ on $E_\tau$, realizing Rosenlicht's **$\mathbb{G}_m$-extension** $J_{\tau,[p]+[-p]}$, subdivided by the 2-torsion walls $q = q_k(\tau) = \frac{-e_k}{1-e_k}$ (parabolic $\mathbb{G}_a$-extensions $E^\natural_{\omega_k}$) into compact $\mathrm{SO}(2)$ phases (Phases A, C) and split $\mathbb{G}_m(\mathbb{R})$ phase (Phase B);
     - $(s = 0, q = \frac{1}{2})$: **sharp phase boundary** & **bielliptic genus-2 cover** $C_{0,1/2} : y^2 = 4z^6 - g_2 z^2 - g_3$, descending to $E'_\tau$ with $j(E'_\tau) = \frac{j^2}{4(j-1728)}$ (and elementary at $j \in \{0, 1728\}$).
   - **Analytic & Dynamical Sub-Strata:**
     - **Complete Bernstein / Picard-Mixture Strip $|s| \le 1$** vs. **$\mathbb{H}_+$-Branched Exterior $|s| > 1$** (Theorem 4.1 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md));
     - **Period-Doubling Critical Line $s = \frac{1}{2}$:** Separates universal period-doubling ($0 < s \le \frac{1}{2}$, $h(0^+) = -\infty$) from gauge-controlled asymptotic period-doubling ($s > \frac{1}{2}$, $h(0^+) = K_C$; Theorem II.3).
   - **Complex Monodromy Stratification:** For $s = m/n \in \mathbb{Q} \setminus \{0\}$, $\omega_{s,q;\tau}$ lifts to a finite Galois branched cover $C_{s,q;\tau} \to E_\tau$ (genus $1 + |s|(|s|-1)$ for integer $s \neq 0$, generic $q$); for $s \in \mathbb{R} \setminus \mathbb{Q}$, infinite-order monodromy.
3. **Operational-Rank Seams ($r \in \mathbb{Z}$):**
   - $r < 0$: Non-compact phase supports smooth associative semigroups without identity; compact phase is **rigid / obstructed** (Theorem III.2);
   - $r = 0$: Semigroup-to-group junction (surjective onto $I$ without identity; chordal kink in strip-wise diagonal $\mathcal{D}$);
   - $r = 1$: Commutative topological group law ($\mathbb{R}$-group vs. $\mathbb{S}^1$-group);
   - $r = 2$: **Operational-slot seam** (commutative group $\to$ scalar action; modular weight of $b$ jumps $-1 \to 0$; symplectic form $\omega_2^{(1)}$ degenerates to $\omega_2^{(2)}$ with zero wall $a = e_\Phi$, Theorem IV.3);
   - $r = 3$: **Dynamical iteration seam** (closed-form algebra $\to$ Koenigs elliptic tetration; Whitney cusp / bistable hysteresis in $\mathbb{R}$-phase vs. degree-$d$ circle wrapping in $\mathbb{S}^1$-phase).

---

### I.3 Exact Projection & Degeneration Tower

The 7D modular bundle projects down to Paper 4's rational surface, Construction A, and the classical Goodstein ladder via three canonical morphisms:
$$(s, u, q, r, a, b;\, \tau) \;\xrightarrow{\;\pi_{\mathrm{deg}}\; (\text{nodal / cuspidal})}\; (s, q, r, a, b) \;\xrightarrow{\;\pi_{s=1}\;}\; (q, r, a, b) \;\xrightarrow{\;\pi_{\mathbb{Z}}\; (r \in \mathbb{Z})}\; \text{Goodstein ladder}. \tag{I.6}$$

**Proposition I.2 (Exact feature survival and vanishing across the degeneration tower; `[PROVED]`).**
*Under the tower (I.6), the geometric, algebraic, and dynamical structures transform as summarized in the exact accounting table below:*

| Structure / Feature | 7D/6D Elliptic Master $\mathcal{M}_6(\tau)$ | After $\pi_{\mathrm{deg}}$: Rational $(s, q, r, a, b)$ | After $\pi_{s=1}$: Construction A $(q, r, a, b)$ | After $\pi_{\mathbb{Z}}$: Classical Goodstein ($r \in \mathbb{Z}$) |
|---|---|---|---|---|
| **Topological phase split** ($\mathbb{R}$ vs. $\mathbb{S}^1$) | **Present:** $\mathbb{R}$-phase ($s > 0$ or $s=0, q \ge \frac{1}{2}$) vs. compact $\mathbb{S}^1$-phase ($s < 0$ or $s=0, q < \frac{1}{2}$) | **Collapses to $\mathbb{R}$ vs. ray:** $\mathbb{S}^1$ opens into semi-infinite semigroup $(A, \infty)$ (cuspidal $\tilde{s}\beta = -1$ hyperbola at $q \leftrightarrow 2q$ on $s=0$) | **Single phase:** global $\mathbb{R}$-group $\Phi_q(\mathbb{R}_{>0}) = \mathbb{R}$ for $q \in (0, 1]$ | Discrete $\mathbb{N}$ / $\mathbb{R}_{>0}$ operations $+, \times, \uparrow, \uparrow\uparrow$ |
| **2-torsion walls $q_k(\tau)$ & $\mathrm{SO}(2) \leftrightarrow \mathbb{G}_m$** | **Present on $s = -1$** (1 wall for $T \le 1$, 2 walls for $T > 1$, 0 on rhombic) | **SURVIVES hyperbolic nodal limit** at $c_q = \frac{\pi^2}{6\omega_3'^2}$, landing identically on Paper 4's `eq:nodal-law` $\ln z + \frac{cz}{1+z}$; vanishes in cuspidal limit ($\mathrm{SO}(2)$ $\arctan$ only) | **Vanishes** (pinned at corner $\varepsilon \to 0$ of nodal law: $\ln x + \alpha x$) | **Vanishes** |
| **Pairwise finite Lie closures** | **ZERO on $\mathbb{R} \times [0,1]$**; **6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands** exclusively on extended $s = 0$ ($j \in \{0, 1728\}$) | **Re-emerges:** 3 $\mathfrak{aff}(1)$ families ($\{V_0, V_1\}$, full $s = -1$ slice, $\{V_{0,q}, V_1\}$ on $s=0$) | **Unique pair:** $\operatorname{Lie}(V_0, V_1) = \mathfrak{aff}(1)$ | Adjacent rungs $r \le 1$ generate $\mathfrak{aff}(1)$; 3 consecutive rungs infinite-dimensional |
| **Complete Bernstein / Picard mixture** | **Exact on $|s| \le 1$** (positive mixture of 1st-, 2nd-, 3rd-kind Picard integrals) | **Survives on $|s| \le 1$** (Stieltjes mixture of $s = -1$ rational kernels) | **Trivialized** to 2-atom sum $(1-q) + q/x$ | Endpoints only |
| **Strip-3 Shell–Thron bifurcation** | **Whitney cusp catastrophe:** 0 folds ($C < C_{\mathrm{cusp}}$), pitchfork ($C = C_{\mathrm{cusp}}$), or **2 folds + bistable hysteresis window** ($C > C_{\mathrm{cusp}}$); NO Kneser escape | **Upper fold pushed to $\infty$:** single Shell–Thron fold $a_+(s, q)$ + Kneser escape to $+\infty$ | **Single closed-form fold** $a_+(q) = \alpha_q^{-1} W(\alpha_q e^{\alpha_q + 1/e}) \to e^{1/e}$ + Kneser regime | Classical Euler–Shell–Thron interval $[e^{-e}, e^{1/e}]$ |
| **Negative rungs $r \le 0$** | **Full ladder** in $\mathbb{R}$-phase; **topologically rigid (No-Go)** in $\mathbb{S}^1$-phase | **Full ladder** for $s > 0$; semigroups for $s \le 0$ | **Full ladder** with $\max(a,b,4)$ floor ($c = \sqrt{2}$) or $\max(a,b)$ ($c > e^{1/e}$) | Classical Goodstein collapses ($H_{-1} = H_0$); Bennett gives $[-n]_c$ |
| **$r = 2$ symplectic seam** | **Present:** $\omega_2^{(1)}$ non-degenerate $\to \omega_2^{(2)}$ vanishing on $a = e_\Phi$ | **Survives** (vanishing on moving identity $a = e_{s,q}$) | **Survives** (vanishing on $a = e_q = W(\alpha_q)/\alpha_q$) | $a = 1$ (since $1^b \equiv 1$ collapses $b$) |

*Proof.* Each cell collects the proved results of Theorems 1.1, 2.2, 3.1, 3.2, 4.1, 5.3 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md), Theorems 2.2–2.3 and 3.2 of [`rank_minus_one.md`](./rank_minus_one.md), Theorems `thm:aplus`–`thm:aminus` of [`strip34.tex`](../paper/sections/strip34.tex), and Theorems II.1–II.5, III.1–III.2, IV.3 proved below. In particular, under $\omega_1 \to +\infty$ (hyperbolic nodal or cuspidal limit), the inflection point $u = \omega_1 \to +\infty$ and the upper boundary $2\omega_1 \to +\infty$ escape to infinity, pushing the lower fold $x_*^+ \in (\omega_1, 2\omega_1)$ and the second attracting branch $x_3(a) > \omega_1$ off to $+\infty$ while preserving the concave interval $(0, \omega_1) \to (0, \infty)$ and its unique Shell–Thron fold $x_*^-$. $\blacksquare$

---

## Part II — Elliptic Strip 3 ($T_{s,q;\tau}^{\mathrm{ell}}(a, b)$) & the Elliptic Shell–Thron Bifurcation

Fix a real lattice $\Lambda$ with real identity branch $I = (0, 2\omega_1)$ and parameters $(s, q)$ such that $\Phi'_{s,q;\tau}(u) > 0$ on $I$ with $q \in (0, 1]$ (either $e_1 > 0$ with any $s \in \mathbb{R}, q \in (0, 1]$, or $s = 1$ on any real lattice with $0 < q < \frac{1}{1 - e_1}$). For any gauge $C \in \mathbb{R}$, set $\Phi_C(u) := \Phi_{s,q;\tau}^{\mathrm{ctr}}(u) + C$, and consider the Strip-2 scalar-action self-map
$$f_{s,q;a}(x) := M_{s,q;\,\tau}^{\mathrm{ell}}(a, x) = \Phi_C^{-1}\bigl(x\,\Phi_C(a)\bigr), \tag{II.1}$$
whose iterates $f_{s,q;a}^{\circ n}(x_0)$ generate **elliptic tetration** $T_{s,q;\tau}^{\mathrm{ell}}(a, n; x_0)$.

### II.1 The Elliptic Shell–Thron Whitney Cusp Catastrophe (Non-Compact $\mathbb{R}$-Phase)

In Construction A ($\Phi_q(x) = (1-q)x + q\ln x$ on $(0, \infty)$), $\Phi_q''(x) = -q/x^2 < 0$ is strictly concave everywhere, forcing at most one tangent bifurcation $a_+(q)$ (the deformed Shell–Thron threshold $e^{1/e}$), beyond which orbits diverge to $+\infty$ (the Kneser regime). On the elliptic curve $E_\tau$, **the concavity flip (0.2) at the half-period $u = \omega_1$ fundamentally alters the global bifurcation topology**:

**Theorem II.1 (Elliptic Shell–Thron Whitney Cusp Catastrophe & Bistable Hysteresis Window; `[PROVED]`, `[NUMERICAL]` to 26–30 digits).**
*Assume $(s, q)$ lies in the non-compact $\mathbb{R}$-phase ($s > 0$, or $s = 0$ with $q \in [\frac{1}{2}, 1]$) with $\Phi'_{s,q;\tau} > 0$ on $I = (0, 2\omega_1)$ and $q > 0$. Define the fixed-point quotient $Q_C(x) := \Phi_C(x)/x$ and the fold defect $g_C(x) := \Phi_C(x) - x\,\Phi'_{s,q;\tau}(x)$ on $I$, and let the **critical cusp gauge** be*
$$C_{\mathrm{cusp}}(s, q;\, \tau) := \omega_1\,\Phi'_{s,q;\,\tau}(\omega_1) = \omega_1\,F_{s,q}(e_1) > 0. \tag{II.2}$$
*(When $s = 1$ and $e_1 \le 0$, read $F_{1,q}(e_1) := (1-q) + q e_1 > 0$.) Then:*
1. **Fixed-point & multiplier laws:** *$x \in I$ is a fixed point of $f_{s,q;a}$ iff $Q_C(x) = \Phi_C(a)$. Its multiplier is*
   $$\lambda = f'_{s,q;a}(x) = \frac{\Phi_C(a)}{\Phi'_{s,q;\tau}(x)} = \frac{\Phi_C(x)}{x\,\Phi'_{s,q;\tau}(x)} = 1 + \frac{g_C(x)}{x\,\Phi'_{s,q;\tau}(x)}, \qquad Q'_C(x) = -\frac{g_C(x)}{x^2}. \tag{II.3}$$
2. **Global unimodality of $g_C$:** *$g_C'(x) = -x\,\Phi''_{s,q;\tau}(x)$ is strictly positive on $(0, \omega_1)$ and strictly negative on $(\omega_1, 2\omega_1)$, with $\lim_{x\to 0^+} g_C(x) = -\infty$ and $\lim_{x\to 2\omega_1^-} g_C(x) = -\infty$. Hence $g_C$ attains a **unique strict global maximum on $I$ at the half-period $x = \omega_1$**:*
   $$\max_{x \in I} g_C(x) = g_C(\omega_1) = C - C_{\mathrm{cusp}}(s, q;\, \tau). \tag{II.4}$$
3. **Exact Whitney Cusp Trichotomy (for orientation-preserving bases $a > e_C := \Phi_C^{-1}(0)$):**
   - **Subcritical Regime ($C < C_{\mathrm{cusp}}$, including center-gauge $C = 0$ for ALL $(s, q, \tau)$):**
     $g_C(x) < 0$ everywhere on $I$, so $Q_C : I \xrightarrow{\sim} \mathbb{R}$ is a strictly increasing bijection. Every base $a \in (e_C, 2\omega_1)$ possesses a **unique globally attracting fixed point** $x_*(a) \in (e_C, 2\omega_1)$ with $0 < \lambda(a) < 1$. There is **NO Shell–Thron upper threshold and NO Kneser regime**.
   - **Critical Cusp Manifold ($C = C_{\mathrm{cusp}}$):**
     $g_C(\omega_1) = 0$ and $g_C(x) < 0$ for $x \neq \omega_1$, with $g_C''(\omega_1) = -\omega_1\Phi'''(\omega_1) < 0$. At the cusp base $a_{\mathrm{cusp}} := \Phi_C^{-1}(C_{\mathrm{cusp}}/\omega_1) = \omega_1$, the half-period $x = \omega_1$ is a **codimension-$2$ supercritical pitchfork/cusp fixed point**:
     $$f'_{a_{\mathrm{cusp}}}(\omega_1) = 1, \qquad f''_{a_{\mathrm{cusp}}}(\omega_1) = 0, \qquad f'''_{a_{\mathrm{cusp}}}(\omega_1) = -\frac{\Phi'''_{s,q;\tau}(\omega_1)}{\Phi'_{s,q;\tau}(\omega_1)} < 0,$$
     which remains weakly globally attracting on $I$.
   - **Supercritical Bistable Regime ($C > C_{\mathrm{cusp}}$):**
     $g_C(x) = 0$ has **EXACTLY TWO ROOTS** $x_*^- \in (0, \omega_1)$ and $x_*^+ \in (\omega_1, 2\omega_1)$, satisfying $Q_C(x_*^+) = \Phi'(x_*^+) < Q_C(x_*^-) = \Phi'(x_*^-)$, defining **two distinct critical saddle-node bases**:
     $$e_C < a_{\mathrm{low}} := \Phi_C^{-1}\!\bigl(\Phi'(x_*^+)\bigr) \;<\; a_{\mathrm{high}} := \Phi_C^{-1}\!\bigl(\Phi'(x_*^-)\bigr) < 2\omega_1. \tag{II.5}$$
     As $a$ traverses $(e_C, 2\omega_1)$:
     - *$a \in (e_C, a_{\mathrm{low}})$:* **1 fixed point** $x_1(a) \in (e_C, x_*^-)$, globally attracting ($0 < \lambda_1 < 1$).
     - *$a = a_{\mathrm{low}}$:* **lower saddle-node fold** at $x_*^+ \in (\omega_1, 2\omega_1)$ ($\lambda = 1$).
     - *$a \in (a_{\mathrm{low}}, a_{\mathrm{high}})$ (**Bistable Elliptic Hysteresis Window**):* **THREE fixed points** $x_1(a) < x_2(a) < x_3(a)$ on $I$, with:
       - $x_1(a) \in (e_C, x_*^-)$ **attracting** ($0 < \lambda_1 < 1$, basin $(0, x_2(a))$),
       - $x_2(a) \in (x_*^-, x_*^+)$ **repelling** ($\lambda_2 > 1$, separatrix),
       - $x_3(a) \in (x_*^+, 2\omega_1)$ **second attracting fixed point** ($0 < \lambda_3 < 1$, basin $(x_2(a), 2\omega_1)$).
     - *$a = a_{\mathrm{high}}$:* **upper saddle-node (elliptic Shell–Thron) fold** at $x_*^- \in (0, \omega_1)$ ($\lambda = 1$), where $x_1$ and $x_2$ annihilate.
     - *$a \in (a_{\mathrm{high}}, 2\omega_1)$:* **NO Kneser escape!** The upper branch $x_3(a) \in (x_*^+, 2\omega_1)$ survives as a **unique globally attracting fixed point** ($0 < \lambda_3 < 1$) on all of $I$.

*Proof.*
(1) Applying $\Phi_C$ to $f_{s,q;a}(x) = x$ gives $\Phi_C(x) = x\,\Phi_C(a) \iff Q_C(x) = \Phi_C(a)$. Differentiating $\Phi_C(f_{s,q;a}(y)) = y\,\Phi_C(a)$ gives $f'_{s,q;a}(y) = \Phi_C(a)/\Phi'(f_{s,q;a}(y))$, which at a fixed point equals $\Phi_C(x)/(x\Phi'(x)) = 1 + g_C(x)/(x\Phi'(x))$. Direct differentiation gives $Q'_C(x) = (x\Phi'(x) - \Phi_C(x))/x^2 = -g_C(x)/x^2$.

(2) Differentiating $g_C(x) = \Phi_C(x) - x\Phi'(x)$ gives $g_C'(x) = -x\Phi''(x)$, which by (0.2) is strictly positive on $(0, \omega_1)$ and strictly negative on $(\omega_1, 2\omega_1)$. At the endpoints (using Theorem 2.2 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md)):
- As $x \to 0^+$: for $s > 0$, $\Phi_C(x) \sim -q^{1/s}x^{-1}$ and $-x\Phi'(x) \sim -q^{1/s}x^{-1}$, so $g_C(x) \sim -2q^{1/s}x^{-1} \to -\infty$; for $s = 0, q > \frac{1}{2}$, $g_C(x) \sim -\frac{2q}{2q-1}x^{1-2q} \to -\infty$; for $s = 0, q = \frac{1}{2}$, $g_C(x) = \ln x + O(1) \to -\infty$.
- As $\delta := 2\omega_1 - x \to 0^+$: $\Phi_C(2\omega_1 - \delta)$ diverges slower by one full power of $\delta^{-1}$ than $x\Phi'(2\omega_1 - \delta)$! Specifically: for $s > 0$, $\Phi_C \sim q^{1/s}\delta^{-1}$ while $-x\Phi' \sim -2\omega_1 q^{1/s}\delta^{-2} \to -\infty$; for $s = 0, q > \frac{1}{2}$, $\Phi_C \sim \frac{\delta^{1-2q}}{2q-1}$ while $-x\Phi' \sim -2\omega_1\delta^{-2q} \to -\infty$; for $s = 0, q = \frac{1}{2}$, $\Phi_C \sim -\ln\delta$ while $-x\Phi' \sim -2\omega_1\delta^{-1} \to -\infty$.

Thus $g_C$ increases strictly from $-\infty$ to $g_C(\omega_1) = \Phi_C(\omega_1) - \omega_1\Phi'(\omega_1) = C - C_{\mathrm{cusp}}$ on $(0, \omega_1]$, then decreases strictly back to $-\infty$ on $[\omega_1, 2\omega_1)$. Note also $Q_C(0^+) = -\infty$ and $Q_C(2\omega_1^-) = +\infty$.

(3) The three regimes follow immediately from the sign of $g_C(\omega_1) = C - C_{\mathrm{cusp}}$:
- If $C < C_{\mathrm{cusp}}$, $g_C < 0$ everywhere on $I$, so $Q'_C = -g_C/x^2 > 0$ and $\lambda < 1$ everywhere (and $\lambda > 0$ for $a > e_C$, where $\Phi_C(a) > 0$).
- If $C = C_{\mathrm{cusp}}$, $\Phi_C(\omega_1) = C_{\mathrm{cusp}} = \omega_1\Phi'(\omega_1)$, so $Q_C(\omega_1) = \Phi'(\omega_1)$ and $\Phi_C(a_{\mathrm{cusp}}) = \Phi'(\omega_1) = C_{\mathrm{cusp}}/\omega_1 = \Phi_C(\omega_1)/\omega_1$ (giving $a_{\mathrm{cusp}} = \omega_1$ when $\omega_1 = 1$, and more generally $a_{\mathrm{cusp}} = \Phi_C^{-1}(\Phi'(\omega_1))$). Differentiating $\Phi_C(f(y)) = y\Phi_C(a_{\mathrm{cusp}})$ three times at $y = \omega_1$ (where $f(\omega_1) = \omega_1$, $f'(\omega_1) = 1$, $\Phi''(\omega_1) = 0$) yields $f''(\omega_1) = 0$ and $\Phi'''(\omega_1) + \Phi'(\omega_1)f'''(\omega_1) = 0$, hence $f'''(\omega_1) = -\Phi'''(\omega_1)/\Phi'(\omega_1) < 0$ because $\Phi'''(\omega_1) = F'_{s,q}(e_1)\wp''(\omega_1) = \frac{1}{2}F'_{s,q}(e_1)f'(e_1) > 0$.
- If $C > C_{\mathrm{cusp}}$, $g_C(\omega_1) > 0$ forces unique zeros $x_*^- \in (0, \omega_1)$ and $x_*^+ \in (\omega_1, 2\omega_1)$. On $(x_*^-, x_*^+)$, $g_C > 0 \implies Q'_C < 0$, so $Q_C$ decreases strictly from its local maximum $Q_C(x_*^-) = \Phi'(x_*^-)$ to its local minimum $Q_C(x_*^+) = \Phi'(x_*^+)$, proving $\Phi'(x_*^+) < \Phi'(x_*^-)$ and hence $a_{\mathrm{low}} < a_{\mathrm{high}}$. Counting intersections of $y = Q_C(x)$ with the horizontal line $y = \Phi_C(a)$ yields 1, 2, 3, 2, 1 fixed points across the five intervals; the multiplier signs follow directly from $\lambda - 1 = g_C(x)/(x\Phi'(x))$, and the basins $(0, x_2)$ and $(x_2, 2\omega_1)$ follow from $f_{s,q;a}(y) > y \iff Q_C(y) < \Phi_C(a)$. $\blacksquare$

*(Note: in the $C = C_{\mathrm{cusp}}$ bullet above, $a_{\mathrm{cusp}} := \Phi_C^{-1}(\Phi'(\omega_1))$ equals $\omega_1$ when $\omega_1 = 1$, and in general solves $\Phi_C(a_{\mathrm{cusp}}) = \Phi'(\omega_1) = C_{\mathrm{cusp}}/\omega_1$.)*

---

### II.2 Exact Origin-Gauge Sign Law for $\eta_1 + \omega_1 e_1$ and the Rhombic Cusp Modulus $T_{\mathrm{cusp}}$

In Paper 4's canonical **origin-gauge** at $s = 1$, $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u;\tau)$, we have $C = (1-q)\omega_1 - q\eta_1$ and $C_{\mathrm{cusp}} = \omega_1((1-q) + qe_1)$, so the cusp defect (II.4) collapses to a pure modular invariant multiplied by $-q$:
$$g^{\mathrm{orig}}_{1,q;\,\tau}(\omega_1) = -q\bigl(\eta_1 + \omega_1 e_1\bigr). \tag{II.6}$$
Does an **unshifted** origin-gauge bistable double-fold ($g^{\mathrm{orig}}(\omega_1) > 0$) actually occur on smooth real elliptic curves? The answer reveals a sharp dichotomy between rectangular and rhombic lattices!

**Theorem II.2 (Exact $q_\tau$-series for $\eta_1 + \omega_1 e_1$ and the Rhombic Cusp Modulus $T_{\mathrm{cusp}}$; `[PROVED]`, `[NUMERICAL]` to 28–31 digits).**
*For every smooth lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ with $\tau = \omega_3/\omega_1 \in \mathbb{H}$ and modular nome $q_\tau = e^{2\pi i\tau}$:*
1. **Exact $q_\tau$-series identity:**
   $$\eta_1 + \omega_1 e_1 = \frac{\pi^2}{4\omega_1}\left[1 + 8\sum_{n=1}^{\infty} \frac{(-1)^{n-1}\, n\, q_\tau^n}{1 - q_\tau^n}\right]. \tag{II.7}$$
2. **Rectangular no-fold theorem ($\Delta > 0$, $\tau = iT$, $T > 0$):** *For EVERY rectangular lattice, $\eta_1 + \omega_1 e_1 > \frac{\pi^2}{4\omega_1} > 0$. Consequently, in origin-gauge at $s = 1$, $g^{\mathrm{orig}}_{1,q;iT}(\omega_1) < 0$ for ALL $T > 0$ and ALL $q \in (0, 1]$: there is **NEVER** a Shell–Thron fold bifurcation on any rectangular lattice in origin-gauge.*
3. **Rhombic critical cusp modulus ($\Delta < 0$, $\tau = \frac{1}{2} + iT$, $T > 0$):** *Setting $p := e^{-2\pi T} = -q_\tau \in (0, 1)$,*
   $$\eta_1 + \omega_1 e_1 = \frac{\pi^2}{4\omega_1}\left[1 - 8\sum_{n=1}^{\infty} \frac{n\, p^n}{1 - (-1)^n p^n}\right], \tag{II.8}$$
   *which increases strictly from $-\infty$ (as $T \to 0^+$) to $+\frac{\pi^2}{4\omega_1}$ (as $T \to +\infty$), vanishing at a **unique critical rhombic cusp modulus***
   $$T_{\mathrm{cusp}} = 0.354729892522431290272862\ldots \;<\; \frac{1}{2}.$$
   *For every $0 < T < T_{\mathrm{cusp}}$ and every $q$ in the bijective interval $0 < q < q_{\max}(\tau) = \frac{1}{1 - e_1}$ (e.g. $q_{\max} \approx 0.137261$ at $T = 0.25$), the unshifted $s = 1$ origin-gauge generator $\Phi_{1,q;\tau}^{\mathrm{orig}}$ satisfies $g^{\mathrm{orig}}(\omega_1) > 0$ and exhibits the **full double-fold bistable hysteresis window** $(a_{\mathrm{low}}, a_{\mathrm{high}})$ of Theorem II.1(3)!*

*Proof.*
(1) Recall the classical Fourier expansion of Weierstrass $\zeta$ on $|\operatorname{Im}(\pi u/\omega_1)| < 2\pi\operatorname{Im}\tau$:
$$\zeta(u) = \frac{\eta_1}{\omega_1} u + \frac{\pi}{2\omega_1}\cot\frac{\pi u}{2\omega_1} + \frac{2\pi}{\omega_1}\sum_{n=1}^{\infty} \frac{q_\tau^n}{1 - q_\tau^n}\sin\frac{n\pi u}{\omega_1}.$$
Differentiating with respect to $u$ and using $\zeta'(u) = -\wp(u)$ yields
$$\wp(u) + \frac{\eta_1}{\omega_1} = \frac{\pi^2}{4\omega_1^2}\csc^2\frac{\pi u}{2\omega_1} - \frac{2\pi^2}{\omega_1^2}\sum_{n=1}^{\infty} \frac{n\, q_\tau^n}{1 - q_\tau^n}\cos\frac{n\pi u}{\omega_1}.$$
Evaluating at $u = \omega_1$ (where $\wp(\omega_1) = e_1$, $\csc^2(\pi/2) = 1$, $\cos(n\pi) = (-1)^n$) and multiplying by $\omega_1$ proves (II.7) identically.

(2) For $\tau = iT$, $q_\tau = e^{-2\pi T} \in (0, 1)$. Setting $a_n := \frac{n q_\tau^n}{1 - q_\tau^n} = \frac{1}{2\pi T}\frac{u_n}{e^{u_n} - 1}$ with $u_n = 2\pi T n > 0$, the strict decrease of $u \mapsto u/(e^u - 1)$ on $(0, \infty)$ implies $a_1 > a_2 > a_3 > \cdots > 0$ and $a_n \to 0$. Grouping adjacent terms $(a_{2k-1} - a_{2k}) > 0$ shows $\sum_{n=1}^\infty (-1)^{n-1} a_n > 0$, hence $\eta_1 + \omega_1 e_1 > \frac{\pi^2}{4\omega_1} > 0$.

(3) For $\tau = \frac{1}{2} + iT$, $q_\tau = e^{i\pi - 2\pi T} = -p$ with $p = e^{-2\pi T} \in (0, 1)$, so $(-1)^{n-1} q_\tau^n = -p^n$ and $1 - q_\tau^n = 1 - (-1)^n p^n > 0$, giving (II.8). Every term $b_n(p) := \frac{n p^n}{1 - (-1)^n p^n}$ is strictly positive and strictly increasing in $p \in (0, 1)$ (for even $n$, $n p^n/(1-p^n)$ increases to $+\infty$; for odd $n$, $n p^n/(1+p^n)$ increases to $n/2$). Hence the series increases strictly from $0$ (at $p = 0$, $T = \infty$) to $+\infty$ (as $p \to 1^-$, $T \to 0^+$), yielding a unique root $T_{\mathrm{cusp}} > 0$. At $T = \frac{1}{2}$ ($p = e^{-\pi} \approx 0.04321$), $8\sum_{n\ge 1} b_n(p) < 0.36 < 1$, forcing $T_{\mathrm{cusp}} < \frac{1}{2}$. For $0 < T < T_{\mathrm{cusp}}$, $e_1 < 0$ (Theorem 2.1 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md)), and for $0 < q < \frac{1}{1 - e_1}$, $\Phi'_{1,q;\tau}(u) = (1-q) + q\wp(u) \ge (1-q) + q e_1 > 0$ on $I$, so Theorem II.1(3) applies verbatim with $g^{\mathrm{orig}}(\omega_1) = -q(\eta_1 + \omega_1 e_1) > 0$. $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Group 1):* Formula (II.7) matches direct Jacobi-theta evaluations to $0.0$–$2.0 \times 10^{-28}$ across $\tau \in \{i, 2i, 0.5i, \frac{1}{2}+0.8i, \frac{1}{2}+0.3i\}$. At $T_{\mathrm{cusp}} = 0.354729892522431290272862$ ($\omega_1 = 1$), $e_1 = -2.3424918696109$, $\eta_1 = +2.3424918696109$, $q_{\max} = 0.299177990257$. At $T = 0.25$, $q = 0.0823566 < q_{\max} = 0.137261$, unshifted origin-gauge gives $g^{\mathrm{orig}}(\omega_1) = +0.28319927 > 0$, folds $x_*^- = 0.767590456642$, $x_*^+ = 1.19459634485$, and bistable window $(a_{\mathrm{low}}, a_{\mathrm{high}}) = (0.924773400503,\, 1.11140923356)$ (residual $\le 2.5 \times 10^{-29}$).

---

### II.3 Elliptic Period-Doubling Dichotomy Across $s = \frac{1}{2}$

For orientation-reversing bases $a \in (0, e_C)$ (where $\Phi_C(a) < 0$), $f_{s,q;a}(y) = \Phi_C^{-1}(y\Phi_C(a))$ maps $I$ strictly decreasingly into $(0, e_C)$, so it has a unique fixed point $x_*(a) \in (0, e_C)$ with negative multiplier $\lambda(a) = \frac{\Phi_C(x_*)}{x_*\Phi'(x_*)} < 0$. By Remark `prop:period-doubling` of [`strip34.tex`](../paper/sections/strip34.tex), period-doubling ($\lambda = -1$) occurs iff
$$h_C(x) := \frac{d}{dx}\bigl(x\,\Phi_C(x)\bigr) = \Phi_C(x) + x\,\Phi'_{s,q;\,\tau}(x) = 0, \qquad \lambda(a) = -1 + \frac{h_C(x_*)}{x_*\,\Phi'_{s,q;\,\tau}(x_*)}. \tag{II.9}$$

**Theorem II.3 (Elliptic period-doubling dichotomy across $s = \frac{1}{2}$; `[PROVED]`, `[NUMERICAL]` to 23 digits).**
*In the non-compact $\mathbb{R}$-phase ($q \in (0, 1)$, $e_1 > 0$), $h_C(e_C) = e_C \Phi'(e_C) > 0$, while the $x \to 0^+$ boundary behavior splits sharply along the line $s = \frac{1}{2}$:*
1. **Universal period-doubling regime ($0 < s \le \frac{1}{2}$, OR $s = 0$ with $q \in [\frac{1}{2}, 1)$):** *For EVERY gauge $C \in \mathbb{R}$, $\lim_{x \to 0^+} h_C(x) = -\infty$:*
   $$h_C(x) \sim \begin{cases} \dfrac{2(1-q)}{2s - 1}\,q^{\frac{1}{s}-1}\,x^{2s-1}, & 0 < s < \frac{1}{2}, \\[8pt] 2q(1-q)\ln x, & s = \frac{1}{2}, \\[4pt] \ln x, & s = 0,\; q = \frac{1}{2}, \\[4pt] \dfrac{2(q-1)}{2q-1}\,x^{1-2q}, & s = 0,\; q \in (\frac{1}{2}, 1). \end{cases}$$
   *Hence $h_C(x) = 0$ ALWAYS has at least one root $x_{\mathrm{PD}} \in (0, e_C)$, yielding a genuine elliptic period-doubling bifurcation ($\lambda = -1$) at $a_{\mathrm{PD}} = \Phi_C^{-1}(\Phi_C(x_{\mathrm{PD}})/x_{\mathrm{PD}})$.*
2. **Pole-cancellation regime ($s > \frac{1}{2}$):** *The leading $\mp q^{1/s}/x$ poles of $\Phi_C(x)$ and $x\Phi'(x)$ **cancel identically**, leaving the finite Hadamard limit*
   $$\lim_{x \to 0^+} h_C(x) = K_C := C - C_{s,q;\,\tau}^{\mathrm{reg}} \in \mathbb{R}, \qquad \lim_{a \to 0^+} \lambda(a) = -1.$$
   - *If $K_C < 0$: $h_C(0^+) < 0 < h_C(e_C)$ guarantees a period-doubling bifurcation $a_{\mathrm{PD}} \in (0, e_C)$.*
   - *At $s = 1$ in origin-gauge ($K_C = 0$): $h^{\mathrm{orig}}_{1,q;\tau}(x) = 2(1-q)x + q\bigl(\frac{g_2}{15}x^3 + \frac{g_3}{35}x^5 + O(x^7)\bigr) > 0$ near $0^+$, so $\lambda(a) \to -1^+$ from above as $a \to 0^+$. In particular, on $\tau = i$ ($q = 0.5$), $h^{\mathrm{orig}} > 0$ on all of $(0, e^{\mathrm{orig}})$, so **no period-doubling bifurcation occurs at all** (every $a \in (0, e^{\mathrm{orig}})$ is orientation-reversing attracting).*

*Proof.* Immediate from adding the origin expansions of $\Phi_C(x)$ and $x\Phi'(x)$ in Theorem 2.2(2) of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md): for $s > 0$, $\Phi'(x) = q^{1/s}x^{-2}(1 + \frac{1-q}{sq}x^{2s} + O(x^{\min(4,4s)}))$ integrates to $-q^{1/s}x^{-1} + \frac{1-q}{s(2s-1)}q^{1/s-1}x^{2s-1}$ (for $s \neq \frac{1}{2}$) or $-q^2 x^{-1} + 2q(1-q)\ln x$ (for $s = \frac{1}{2}$), so adding $x\Phi'(x)$ cancels $\pm q^{1/s}x^{-1}$ identically and leaves coefficient $\frac{1}{2s-1} + 1 = \frac{2s}{2s-1}$ times $\frac{1-q}{s}q^{1/s-1}x^{2s-1}$, i.e. $\frac{2(1-q)}{2s-1}q^{1/s-1}x^{2s-1}$ (negative for $0 < s < \frac{1}{2}$, vanishing as $x \to 0^+$ for $s > \frac{1}{2}$). At $s = 1$, $\wp(x) = x^{-2} + \frac{g_2}{20}x^2 + \frac{g_3}{28}x^4 + \cdots$ and $\zeta(x) = x^{-1} - \frac{g_2}{60}x^3 - \frac{g_3}{140}x^5 - \cdots$ give $x\wp(x) - \zeta(x) = \frac{g_2}{15}x^3 + \frac{g_3}{35}x^5 + O(x^7)$. $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Group 2):* At $\tau = i, s = 0.5, q = 0.5$ (center-gauge), $x_{\mathrm{PD}} = 0.316679802332$, $a_{\mathrm{PD}} = 0.0826716027973$, with $|\lambda + 1| = 5.54 \times 10^{-23}$; at $\tau = i, s = 1, q = 0.5$ (origin-gauge), $h^{\mathrm{orig}}(x) > 0$ everywhere on $(0, e^{\mathrm{orig}})$.

---

### II.4 Continuous-Height Elliptic Tetration, KBM Uniqueness & Dual Concavity/Convexity Flip

**Theorem II.4 (Continuous-height elliptic tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$, Koenigs–Bohr–Mollerup selection & dual concavity/convexity flip; `[PROVED]`, `[NUMERICAL]` to 29–31 digits).**
*Let $a \in (e_C, 2\omega_1)$ lie in an attracting regime of Theorem II.1 (or the attracting compact-phase window of Theorem II.5), and let $L \in I$ be a hyperbolic attracting fixed point of $f := f_{s,q;a}$ with multiplier $0 < \lambda = f'(L) < 1$ and immediate attracting basin $J \subseteq I$.*
1. **Koenigs linearization & continuous-height elliptic tetration:** *Because $f$ is real-analytic on $I$ with $f' > 0$ on $J$, Koenigs' theorem produces a unique strictly increasing real-analytic bijection $\psi : J \to \psi(J)$ solving the Schröder equation $\psi(f(x)) = \lambda\,\psi(x)$, $\psi(L) = 0$, $\psi'(L) = 1$. For any seed $x_0 \in J$ (taking $x_0 = 1$ whenever $1 \in J$, so $T(a, 0) = 1, T(a, 1) = a$),*
   $$T_{s,q;\,\tau}^{\mathrm{ell}}(a, y;\, x_0) := \psi^{-1}\bigl(\lambda^y\,\psi(x_0)\bigr) \tag{II.10}$$
   *is real-analytic on its maximal domain $D = \{y \in \mathbb{R} : \lambda^y\psi(x_0) \in \psi(J)\}$ and satisfies the exact Abel/Goodstein recursion*
   $$T_{s,q;\,\tau}^{\mathrm{ell}}(a, y+1;\, x_0) = M_{s,q;\,\tau}^{\mathrm{ell}}\bigl(a,\, T_{s,q;\,\tau}^{\mathrm{ell}}(a, y;\, x_0)\bigr), \qquad T_{s,q;\,\tau}^{\mathrm{ell}}(a, 0;\, x_0) = x_0. \tag{II.11}$$
2. **Koenigs–Bohr–Mollerup uniqueness:** *If $x_0 \neq L$ and $T : I_h \to J \setminus \{L\}$ is any continuous solution of (II.11) on an interval $I_h + 1 \subseteq I_h$ ($0 \in I_h$) such that $y \mapsto \ln|\psi(T(y))|$ is convex or concave on some interval of length $> 1$, then $T \equiv T_{s,q;\tau}^{\mathrm{ell}}(a, \cdot; x_0)$ identically.*
3. **Dual Concavity / Convexity Flip Across the Half-Period $u = \omega_1$:** *In the bistable regime $C > C_{\mathrm{cusp}}$ (Theorem II.1(3)) with $a \in (a_{\mathrm{low}}, a_{\mathrm{high}})$, the two coexisting attracting branches $x_1(a) \in (e_C, \omega_1)$ and $x_3(a) \in (\omega_1, 2\omega_1)$ have **opposite global height curvatures**:*
   - ***Lower branch ($L = x_1(a) < \omega_1$, seed $x_0 \in (e_C, x_1)$):*** *Every forward iterate stays in $(0, x_1) \subset (0, \omega_1)$ where $f'' > 0$ (strictly convex $f$), so $\eta := \psi/\psi'$ satisfies $\eta < 0$ and $\eta' > 1$, forcing **strict concavity** $\partial_y^2 T_{s,q;\tau}^{\mathrm{ell}}(a, y; x_0) < 0$ on its entire domain (generalizing [`strip34.tex`](../paper/sections/strip34.tex) Thm. `thm:strip34-concave`).*
   - ***Upper branch ($L = x_3(a) > \omega_1$, seed $x_0 \in (x_3, 2\omega_1)$):*** *Every forward iterate stays in $(x_3, 2\omega_1) \subset (\omega_1, 2\omega_1)$ where $f'' < 0$ (**strictly concave $f$**!), so $\eta > 0$ and $\eta' > 1$, forcing **strict convexity** $\partial_y^2 T_{s,q;\tau}^{\mathrm{ell}}(a, y; x_0) > 0$ on its entire domain!*

*Proof.*
(1)–(2) Identical verbatim to [`strip34.tex`](../paper/sections/strip34.tex) Def. `def:strip34` and Thm. `thm:kbm34`, using only $0 < \lambda < 1$, real-analyticity and strict monotonicity of $f$ on $J$, and the periodic-convexity lemma on $u(y) = \ln|\psi(T(y))|$.

(3) Differentiating $\Phi_C(f(x)) = x\Phi_C(a)$ twice gives $f''(x) = -\frac{\Phi_C(a)^2\,\Phi''(f(x))}{\Phi'(f(x))^3}$, so by (0.2), $\operatorname{sgn}(f''(x)) = -\operatorname{sgn}(\Phi''(f(x)))$: $f''(x) > 0$ whenever $f(x) \in (0, \omega_1)$, and $f''(x) < 0$ whenever $f(x) \in (\omega_1, 2\omega_1)$. By the Julia telescoping identity (`strip34.tex` eq. (460)),
$$\eta'(x) = 1 - \sum_{n=0}^{\infty} \frac{f''(x_n)}{f'(x_n)}\,\eta(x_n), \qquad \partial_y^2 T(a, y; x_0) = (\ln\lambda)^2\,\bigl(\eta\,\eta'\bigr)\bigl(T(a, y; x_0)\bigr),$$
where $x_n = f^{\circ n}(x) \to L$.
- On $(e_C, x_1) \subset (0, \omega_1)$: $x_n \in (e_C, x_1)$ gives $f(x_n) \in (e_C, x_1) \subset (0, \omega_1) \implies f''(x_n) > 0$, while $\psi(x_n) < 0 \implies \eta(x_n) < 0$. Every summand is strictly negative, so $\eta'(x) > 1$ and $\partial_y^2 T = (\ln\lambda)^2 \eta\eta' < 0$ (**strictly concave**).
- On $(x_3, 2\omega_1) \subset (\omega_1, 2\omega_1)$: $x_n \in (x_3, 2\omega_1)$ gives $f(x_n) \in (x_3, 2\omega_1) \subset (\omega_1, 2\omega_1) \implies f''(x_n) < 0$, while $\psi(x_n) > 0 \implies \eta(x_n) > 0$. Again every summand $\frac{f''(x_n)}{f'(x_n)}\eta(x_n)$ is **strictly negative**, so $\eta'(x) > 1$, and now $\eta > 0$ gives $\partial_y^2 T = (\ln\lambda)^2 \eta\eta' > 0$ (**strictly convex**)! $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Group 3):* Abel functional equation $T(a, y+1) = M_{s,q}(a, T(a, y))$ verified to **$2.5 \times 10^{-29}$** (non-compact center-gauge $s=1$), **$6.3 \times 10^{-30}$** (bistable lower branch, $T''(1) = -0.016976 < 0$), **$0.0$** (bistable upper branch, $T''(1) = +0.050875 > 0$), and **$2.5 \times 10^{-29}$** (compact $s = -1$ attracting branch).

---

### II.5 Compact $\mathbb{S}^1$-Phase Dynamics, Circle Wrapping & Arnold Tongues

Now let $(s, q)$ lie in the **compact $\mathbb{S}^1$-phase** ($s < 0$ with $q \in (0, 1)$, or $s = 0$ with $q \in (0, \frac{1}{2})$) on a real lattice with $e_1 > 0$, in the canonical $0^+$-gauge $\widetilde{\Phi}_{s,q;\tau}(u) = \int_0^u \Phi'_{s,q;\tau}(t)\,dt$ ($\widetilde{\Phi}(0^+) = 0$, $\widetilde{\Phi}(\omega_1) = L < \infty$, $\widetilde{\Phi}(2\omega_1) = 2L = \Pi_A$).

**Theorem II.5 (Compact-phase saddle-node, wrapping threshold, quantized circle endomorphisms & Arnold tongues; `[PROVED]`, `[NUMERICAL]` to 22–31 digits).**
*Consider $f_{s,q;a}(x) = \widetilde{\Phi}^{-1}(x\,\widetilde{\Phi}(a))$ for $a \in (0, 2\omega_1)$, and let $g(x) := \widetilde{\Phi}(x) - x\,\Phi'(x)$.*
1. **Universal unique saddle-node on $(\omega_1, 2\omega_1)$:** *For EVERY $(s, q)$ in the compact $\mathbb{S}^1$-phase and EVERY lattice with $e_1 > 0$,*
   $$g(0^+) = 0, \qquad g(\omega_1) = L - \omega_1 F_{s,q}(e_1) > 0, \qquad g(2\omega_1^-) = \begin{cases} 2\bigl(L - \omega_1(1-q)^{1/s}\bigr) < 0, & s < 0, \\ -\infty, & s = 0,\; q \in (0, \frac{1}{2}). \end{cases}$$
   *Hence $g(x) = 0$ has a **unique root** $x_*^+ \in (\omega_1, 2\omega_1)$, which is the unique strict global minimum of $Q(x) = \widetilde{\Phi}(x)/x$ on $I$, satisfying $\Phi'(x_*^+) = Q(x_*^+) < Q(2\omega_1^-) = L/\omega_1$.*
2. **Non-wrapping dynamics & bifurcation thresholds:** *Define the **saddle-node base** $a_{\mathrm{crit}}^+ := \widetilde{\Phi}^{-1}(\Phi'(x_*^+))$ and the **wrapping threshold** $a_{\mathrm{wrap}} := \widetilde{\Phi}^{-1}(L/\omega_1)$ (provided $L/\omega_1 < 2L$, i.e. $\omega_1 > \frac{1}{2}$; in particular, when $\omega_1 = 1$, $a_{\mathrm{wrap}} = \omega_1 = 1$ identically for all $(s, q, \tau)$!). For $a \le a_{\mathrm{wrap}}$, $f_{s,q;a}$ maps $[0, 2\omega_1]$ into $[0, 2\omega_1]$ without wrapping, with $x = 0$ always an attracting trivial fixed point ($0 \le f'_a(0) < 1$):*
   - *$0 < a < a_{\mathrm{crit}}^+$:* **No non-trivial fixed points** in $(0, 2\omega_1)$; every orbit converges monotonically to $0$.
   - *$a = a_{\mathrm{crit}}^+$:* **Tangent (saddle-node) bifurcation** at $x = x_*^+ \in (\omega_1, 2\omega_1)$ ($\lambda = 1$).
   - *$a_{\mathrm{crit}}^+ < a < a_{\mathrm{wrap}}$:* **Two non-trivial fixed points**: $x_1(a) \in (0, x_*^+)$ **repelling** ($\lambda_1 > 1$, separatrix) and $x_2(a) \in (x_*^+, 2\omega_1)$ **attracting** ($0 < \lambda_2 < 1$, basin $(x_1(a), 2\omega_1]$), supporting real-analytic Koenigs elliptic tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ by Theorem II.4.
3. **Circle wrapping, quantized degree-$d$ endomorphisms, and Arnold tongues ($a \ge a_{\mathrm{wrap}}$):** *Extend $\widetilde{\Phi}$ quasi-periodically to $\mathbb{R}$ via $\widetilde{\Phi}(u + 2\omega_1) = \widetilde{\Phi}(u) + 2L$, and define the lifted map $\bar{f}_{s,q;a}(x) := \widetilde{\Phi}^{-1}(x\,\widetilde{\Phi}(a)) \pmod{2\omega_1}$ on $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$.*
   - *$\bar{f}_{s,q;a}$ descends to a **continuous circle self-map** $E_\tau(\mathbb{R})^\circ \to E_\tau(\mathbb{R})^\circ$ of exact topological degree $d \in \mathbb{Z}_{\ge 1}$ **if and only if***
     $$\widetilde{\Phi}(a) = d\,\frac{L}{\omega_1} \iff a = a_d := \widetilde{\Phi}^{-1}\!\left(d\,\frac{L}{\omega_1}\right), \qquad d \in \{1, 2, \dots, \lceil 2\omega_1 \rceil - 1\}. \tag{II.12}$$
     *(For $d = 1$, $a_1 = a_{\mathrm{wrap}}$ gives a strictly increasing degree-$1$ circle diffeomorphism for $s < 0$; for $d \ge 2$, realized whenever $\omega_1 > d/2$, $a_d$ gives a smooth degree-$d$ expanding circle endomorphism!)*
   - *For non-integer $\beta := \frac{\omega_1}{L}\widetilde{\Phi}(a) > 1$, $\bar{f}_{s,q;a}$ has a jump discontinuity at $x = 0 \equiv 2\omega_1$ (an elliptic $\beta$-transformation).*
   - *Adding a phase shift $\alpha \in E_\tau(\mathbb{R})^\circ$ at $d = 1$ yields the 2-parameter **elliptic Arnold-tongue circle diffeomorphism family** $F_{s,q;\alpha}(x) := \widetilde{\Phi}^{-1}(\frac{L}{\omega_1}x) + \alpha \pmod{2\omega_1}$: at $\alpha = 0$ it locks in the $0/1$ tongue (rotation number $\rho = 0$ due to fixed point $0$), while increasing $\alpha$ drives $\rho(\alpha)$ continuously across rational phase-locked Arnold tongues and irrational Denjoy-free quasiperiodic orbits.*

*Proof.*
(1) Since $\Phi'(t)$ decreases strictly on $(0, \omega_1]$ and is even about $\omega_1$, $\Phi'(t) > \Phi'(\omega_1) = F_{s,q}(e_1)$ strictly on $(0, \omega_1)$, giving $L = \int_0^{\omega_1}\Phi'(t)\,dt > \omega_1 F_{s,q}(e_1)$, i.e. $g(\omega_1) > 0$. For $s < 0$, $\wp(t) > 0$ implies $q\wp(t)^s > 0$, so $(1-q) + q\wp(t)^s > 1 - q$, and raising to the negative power $1/s < 0$ gives $\Phi'(t) < (1-q)^{1/s} = \Phi'(2\omega_1^-)$ strictly on all of $(0, 2\omega_1)$; integrating over $(0, \omega_1)$ gives $L < \omega_1(1-q)^{1/s}$, so $g(2\omega_1^-) = 2L - 2\omega_1(1-q)^{1/s} < 0$. For $s = 0, q \in (0, \frac{1}{2})$, $\widetilde{\Phi}(x) \sim \frac{x^{1-2q}}{1-2q}$ gives $g(0^+) = 0$ while $\Phi'(2\omega_1 - \delta) \sim \delta^{-2q} \to +\infty$ gives $g(2\omega_1^-) = -\infty$. Because $g'(x) = -x\Phi''(x)$ is $> 0$ on $(0, \omega_1)$ and $< 0$ on $(\omega_1, 2\omega_1)$, $g$ stays $> 0$ on $(0, \omega_1]$ and has a unique root $x_*^+ \in (\omega_1, 2\omega_1)$. Then $Q'(x) = -g(x)/x^2$ is $< 0$ on $(0, x_*^+)$ and $> 0$ on $(x_*^+, 2\omega_1)$, making $x_*^+$ the unique global minimum of $Q$ on $I$, with $Q(x_*^+) < Q(2\omega_1^-) = L/\omega_1 < Q(0^+)$.

(2) Non-wrapping on $[0, 2\omega_1]$ holds iff $f_{s,q;a}(2\omega_1) \le 2\omega_1 \iff 2\omega_1\widetilde{\Phi}(a) \le 2L \iff \widetilde{\Phi}(a) \le L/\omega_1$. For $s < 0$, $f'_a(0) = \widetilde{\Phi}(a)/(1-q)^{1/s} \le \frac{L}{\omega_1(1-q)^{1/s}} < 1$; for $s = 0, q \in (0, \frac{1}{2})$, $f'_a(0) = 0$. Intersection counting of $Q(x) = \widetilde{\Phi}(a)$ and $\lambda - 1 = g(x)/(x\Phi'(x))$ yield the repeller $x_1 \in (0, x_*^+)$ ($g > 0 \implies \lambda_1 > 1$) and attractor $x_2 \in (x_*^+, 2\omega_1)$ ($g < 0 \implies 0 < \lambda_2 < 1$).

(3) Under $x \mapsto x + 2\omega_1$, the lift satisfies $\widetilde{\Phi}^{-1}((x + 2\omega_1)\widetilde{\Phi}(a)) = \widetilde{\Phi}^{-1}(x\widetilde{\Phi}(a) + 2\omega_1\widetilde{\Phi}(a))$, which equals $\widetilde{\Phi}^{-1}(x\widetilde{\Phi}(a)) + 2d\omega_1$ identically in $x$ iff $2\omega_1\widetilde{\Phi}(a) = 2dL$, proving (II.12). Since $\widetilde{\Phi}(a) \in (0, 2L)$ for $a \in (0, 2\omega_1)$, the integer $d = \frac{\omega_1}{L}\widetilde{\Phi}(a)$ lies in $\{1, \dots, \lceil 2\omega_1 \rceil - 1\}$. For $s < 0$, $\widetilde{\Phi}$ is a $C^\infty$ circle diffeomorphism, so $F_{s,q;\alpha}$ is a smooth orientation-preserving circle diffeomorphism family (Poincaré–Denjoy theory applies). $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Groups 2–3):* Verified across $s \in \{-0.5, -1, 0\}$ on $\tau = i, 2i$ (errors $\le 8.1 \times 10^{-24}$); at $\tau = i, s = -1, q = 0.5$ ($\omega_1 = 1$): $L = 1.62193341978$, $x_*^+ = 1.43931846759$, $a_{\mathrm{crit}}^+ = 0.937183815221$, $a_{\mathrm{wrap}} = 1.0$. At $\omega_1 = 1.5$, degree-1 and degree-2 quantized circle endomorphisms verified to $1.8 \times 10^{-22}$; shifted circle diffeomorphism rotation numbers $\rho(\alpha = 0) = 0$ vs. $\rho(\alpha = 0.5) \approx 0.2479$.

---

## Part III — Elliptic Rank $0$ & Negative Rungs ($r \le 0$) in $(s, u, q, r, a, b)$

Descending below rank $1$ splits **dramatically** between the non-compact $\mathbb{R}$-phase (which supports the entire negative Bennett ladder $r \to -\infty$) and the compact $\mathbb{S}^1$-phase (which is **topologically rigid**).

### III.1 Non-Compact $\mathbb{R}$-Phase: Transported $\operatorname{lse}_h$, Global Lipschitz Bound & Bottom-Limit Trichotomy

In the non-compact $\mathbb{R}$-phase ($s > 0$, or $s = 0, q \ge \frac{1}{2}$), $\Phi := \Phi_{s,q;\tau} : I \xrightarrow{\sim} \mathbb{R}$ is a real-analytic increasing bijection. For any temperature $h > 0$ (base $c := e^{1/h} > 1$, $E_c(t) = c^t = e^{t/h}$), define the **elliptic rank-$0$** and **elliptic rank-$-n$** ($n \ge 0$) operations on $I \times I$ by
$$a\,[0]_{s,q;h}^{\mathrm{ell}}\,b := \Phi^{-1}\!\Bigl(\operatorname{lse}_h\bigl(\Phi(a), \Phi(b)\bigr)\Bigr), \qquad a\,[-n]_{s,q;c}^{\mathrm{ell}}\,b := \Phi^{-1}\!\Bigl(E_c^{\circ(-n-1)}\bigl(E_c^{\circ(n+1)}(\Phi(a)) + E_c^{\circ(n+1)}(\Phi(b))\bigr)\Bigr), \tag{III.1}$$
and continuously for $r = -n + p$ ($p \in [0, 1]$) by $a\,[r]_{s,q;c}^{\mathrm{ell}}\,b := \Phi^{-1}(\Phi(a)\,[r]_c\,\Phi(b))$ (or via a smooth flow $E_c^{\circ(1-r)}$ as in (I.1)).

**Theorem III.1 (Non-compact elliptic downward ladder, global Lipschitz tropical bound, bottom-limit trichotomy & naive self-conjugation obstruction; `[PROVED]` + `[NUMERICAL]` + `[NULL]`).**
*Let $(s, q)$ lie in the non-compact $\mathbb{R}$-phase with $\Phi'_{s,q;\tau}(u) \ge \Phi'_{s,q;\tau}(\omega_1) = F_{s,q}(e_1) > 0$ on $I = (0, 2\omega_1)$.*
1. **Algebraic structure:** *For every $n \ge 0$ and $c > 1$, $[-n]_{s,q;c}^{\mathrm{ell}}$ is globally defined and real-analytic on $I^2$, commutative, associative, strictly increasing in both arguments, cancellative, without neutral element, with exact image $(\Phi^{-1}(m_n(c)),\, 2\omega_1)$ (where $m_0 = -\infty$, $m_n(c) = E_c^{\circ(-n-1)}(2t_n(c))$).*
2. **Global uniform Lipschitz tropical bound at Rank $0$:** *Because $\Phi' \ge F_{s,q}(e_1) > 0$ globally on $I$, $\Phi^{-1}$ is globally Lipschitz on $\mathbb{R}$ with constant $1/F_{s,q}(e_1)$. Consequently, for **EVERY** $(a, b) \in I^2$ and **EVERY** $h > 0$ (including the endpoint $q = 1$, where Construction A's global Lipschitz constant fails!):*
   $$0 \;<\; a\,[0]_{s,q;h}^{\mathrm{ell}}\,b - \max(a, b) \;\le\; \frac{h\,\ln 2}{F_{s,q}(e_1)}, \qquad \lim_{h \to 0^+} a\,[0]_{s,q;h}^{\mathrm{ell}}\,b = \max(a, b) \quad \text{uniformly on } I^2. \tag{III.2}$$
3. **Exact Elliptic Bottom-Limit Trichotomy ($r \to -\infty$):** *For every $(a, b) \in I^2$,*
   $$\lim_{r \to -\infty} a\,[r]_{s,q;c}^{\mathrm{ell}}\,b = \begin{cases} \max(a, b), & c > e^{1/e}, \\ \max\bigl(a,\, b,\, \Phi^{-1}(e)\bigr), & c = e^{1/e} \quad \bigl(\text{parabolic rate } \tfrac{2e}{\Phi'(\Phi^{-1}(e))\,n}\text{ below floor}\bigr), \\ \max\bigl(a,\, b,\, \Phi^{-1}(p_2(c))\bigr), & 1 < c < e^{1/e} \quad \bigl(\text{resonant rate } 2^{-n}\text{ at } c = \sqrt{2},\text{ floor } \Phi^{-1}(4)\bigr), \end{cases} \tag{III.3}$$
   *where $p_2(c) = -W_{-1}(-\ln c)/\ln c > e$.*
4. **Obstruction to naive $\Phi^{-1}$-self-conjugation & gauge tautology (`[NULL]`):**
   - *Unlike $E_c : \mathbb{R} \xrightarrow{\sim} (0, \infty)$ (whose image $(0, \infty)$ is closed under addition), $\Phi^{-1}(\mathbb{R}) = I = (0, 2\omega_1)$ is bounded and **NOT closed under addition** ($I + I = (0, 4\omega_1) \not\subset I$). Hence naive direct self-conjugation $x \star y := \Phi(\Phi^{-1}(x) + \Phi^{-1}(y))$ fails to be globally defined on $\mathbb{R}^2$ (and $\Phi$ is not a self-map $I \to I$).*
   - *Pinning $a_0 [r]_{s,q;\sqrt{2}}^{\mathrm{ell}} a_0 = 2a_0$ for all $r \le 1$ at a single chosen point $a_0 \in (0, \omega_1)$ is achieved tautologically by the unique affine gauge $\widetilde{\Phi}(u) := 2 + 2\frac{\Phi(u) - \Phi(a_0)}{\Phi(2a_0) - \Phi(a_0)}$ (which sets $\widetilde{\Phi}(a_0) = 2$ and $\widetilde{\Phi}(2a_0) = 4$), carrying no intrinsic elliptic rigidity (`[NULL]`).*

*Proof.* (1) and (3) follow by transporting Theorems 2.1, 2.3, and 3.2 of [`rank_minus_one.md`](./rank_minus_one.md) through the real-analytic order-isomorphism $\Phi : I \xrightarrow{\sim} \mathbb{R}$ (with the derivative factor $1/\Phi'(\Phi^{-1}(e))$ from the Mean Value Theorem at the parabolic floor). For (2), let $M := \max(\Phi(a), \Phi(b)) = \Phi(\max(a, b))$. Since $M < \operatorname{lse}_h(\Phi(a), \Phi(b)) \le M + h\ln 2$ and $(\Phi^{-1})'(y) = 1/\Phi'(\Phi^{-1}(y)) \le 1/F_{s,q}(e_1)$ globally on $\mathbb{R}$, the Mean Value Theorem gives $0 < \Phi^{-1}(\operatorname{lse}_h(\Phi(a), \Phi(b))) - \Phi^{-1}(M) \le \frac{h\ln 2}{F_{s,q}(e_1)}$. (4) is immediate from $I + I = (0, 4\omega_1) \not\subset I$ and the linear system $\widetilde{\Phi}(a_0) = 2, \widetilde{\Phi}(2a_0) = 4$. $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Group 4):* At $\tau = i, s = 1, q = 0.5$, $(a, b) = (0.7, 1.3)$: Rank 0 ($h = 0.25$) gap $0.004447 \le$ bound $0.127473$; $c = 2$ at $n = 5$ converges to $\max(a, b)$ to $5.05 \times 10^{-29}$; $c = \sqrt{2}$ converges to floor $\Phi^{-1}(4) = 1.87361263259$ with consecutive error ratio $0.499808 \to 0.5$.

---

### III.2 Compact $\mathbb{S}^1$-Phase: Rigidity & No-Go Theorem Below Rank $1$

In the compact $\mathbb{S}^1$-phase ($s < 0$, or $s = 0, q < \frac{1}{2}$), Strip 1 induces a compact topological group $(E_\tau(\mathbb{R})^\circ, \oplus_{s,q;\tau}) \cong (\mathbb{S}^1, +)$. Can one descend to a rank-$0$ or rank-$-1$ operation on $E_\tau(\mathbb{R})^\circ$? **NO — compact circle topology creates an absolute obstruction!**

**Theorem III.2 (Compact $\mathbb{S}^1$-Phase Rigidity & No-Go Theorem below Rank 1; `[PROVED]`).**
*Let $(G, \oplus) = (E_\tau(\mathbb{R})^\circ, \oplus_{s,q;\tau}) \cong (\mathbb{S}^1, +)$ be any compact-phase Strip-1 circle group.*
1. **Continuous-injective rigidity:** *Every continuous injective map $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ is automatically a **homeomorphism** of topological degree $\pm 1$. Consequently, for EVERY continuous injective $\varphi : G \to G$, the conjugated operation $a \star_\varphi b := \varphi^{-1}(\varphi(a) \oplus \varphi(b))$ makes $(G, \star_\varphi)$ a topological group **isomorphic to $(\mathbb{S}^1, +)$**. In particular, continuous injective conjugation on $E_\tau(\mathbb{R})^\circ$ can NEVER produce a non-group semigroup without identity (such as $\operatorname{lse}_h$ or $[-1]$), a bounded proper image, or a tropical $\max$ limit.*
2. **Impossibility of a multiplicative / exponential conjugate on $\mathbb{S}^1$:** *There exists **NO** continuous injective map $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ satisfying $\varphi(a \oplus b) = \varphi(a) \odot \varphi(b)$ for any associative operation $\odot$ on $\mathbb{S}^1$ that possesses an absorbing zero element (or distributes over any group law on $\mathbb{S}^1$). Likewise, there exists **NO** continuous injective map $\varphi : \mathbb{S}^1 \to \mathbb{R}_{>0}$ (hence no real exponential conjugation of $\mathbb{S}^1$ into $(\mathbb{R}_{>0}, \times)$).*
3. **Collapse of non-injective $[m]$-endomorphism descent ($|m| \ge 2$):** *Conjugating $\oplus$ by the degree-$m$ covering endomorphism $[m] : G \to G$ ($[m](u) := u \oplus \cdots \oplus u$, $m$ times) produces the $m$-valued correspondence $[m]^{-1}([m](a) \oplus [m](b)) = (a \oplus b) \oplus G[m]$ (a coset of the finite $m$-torsion subgroup $G[m] \cong \mathbb{Z}/|m|\mathbb{Z}$). Every continuous single-valued branch selection $F : G \times G \to G$ of this correspondence collapses to a constant $m$-torsion shift of $\oplus$:*
   $$F(a, b) = a \oplus b \oplus t_0 \qquad (\text{for a unique } t_0 \in G[m]),$$
   *which remains isomorphic to $(\mathbb{S}^1, +)$ via the translation $u \mapsto u \oplus t_0$.*
4. **Puncturing requirement:** *Descending to a genuine rank-$0$ / negative ladder in the compact phase is possible **if and only if** one punctures $E_\tau(\mathbb{R})^\circ \setminus \{O\} = I \cong \mathbb{R}$ (destroying periodicity at $u = 0 \equiv 2\omega_1$) and conjugates via a non-periodic homeomorphism $\chi : I \xrightarrow{\sim} \mathbb{R}$ (e.g. $\chi(u) = \ln\frac{\widetilde{\Phi}(u)}{2L - \widetilde{\Phi}(u)}$).*

*Proof.*
(1) Since $\mathbb{S}^1$ is compact and Hausdorff, a continuous injection $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ is a homeomorphism onto its compact connected image $K := \varphi(\mathbb{S}^1) \subseteq \mathbb{S}^1$. If $K \neq \mathbb{S}^1$, then $K$ is a compact connected subset of $\mathbb{S}^1 \setminus \{p\} \cong \mathbb{R}$, hence a closed interval $[c, d]$ (or a singleton). Since $|\mathbb{S}^1| > 1$, $c < d$, and removing any interior point $m \in (c, d)$ disconnects $[c, d]$ whereas removing $\varphi^{-1}(m)$ from $\mathbb{S}^1$ leaves a connected space ($\cong \mathbb{R}$), contradiction! Thus $K = \mathbb{S}^1$, so $\varphi$ is a homeomorphism (hence $\deg\varphi = \pm 1$) and an isomorphism $(G, \star_\varphi) \xrightarrow{\sim} (G, \oplus) \cong (\mathbb{S}^1, +)$.

(2) By (1), any continuous injective $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ is a bijection, so $\varphi(a \oplus b) = \varphi(a) \odot \varphi(b)$ makes $(\mathbb{S}^1, \odot)$ a group of cardinality $|\mathbb{R}| > 1$; no group of size $> 1$ can have an absorbing element $0 \odot x = 0$ (which would violate cancellation). If $\varphi : \mathbb{S}^1 \to \mathbb{R}_{>0}$ were continuous, compactness yields global extrema $x_{\min}, x_{\max} \in \mathbb{S}^1$; the two open arcs between $x_{\min}$ and $x_{\max}$ each map onto $(\varphi(x_{\min}), \varphi(x_{\max}))$ by the Intermediate Value Theorem, violating injectivity.

(3) Since $[m]$ is a homomorphism, $[m](a) \oplus [m](b) = [m](a \oplus b)$, so $[m]^{-1}([m](a \oplus b)) = (a \oplus b) \oplus \ker([m]) = (a \oplus b) \oplus G[m]$. For any continuous selection $F : G \times G \to G$, the difference $\delta(a, b) := F(a, b) \ominus (a \oplus b)$ is a continuous map from the connected torus $G \times G$ into the discrete finite subgroup $G[m]$, hence constant: $\delta(a, b) \equiv t_0 \in G[m]$. The translation $\tau(u) := u \oplus t_0$ satisfies $\tau(F(a, b)) = \tau(a) \oplus \tau(b)$, so $(G, F) \cong (G, \oplus) \cong (\mathbb{S}^1, +)$.

(4) Immediate from (1)–(3): $\chi : (0, 2\omega_1) \xrightarrow{\sim} \mathbb{R}$ necessarily satisfies $\chi(0^+) = -\infty \neq +\infty = \chi(2\omega_1^-)$, breaking continuity across $O \in E_\tau(\mathbb{R})^\circ$. $\blacksquare$

---

## Part IV — Differential Geometry, Curvature & Master Architecture of $\mathcal{H} \subset \mathcal{M}_6(\tau)$

### IV.1 Exact 6D Tangent 1-Form $du$ and the Kullback–Leibler $s$-Sensitivity Law

Work on the smooth 4-dimensional Strip-1 and Strip-2 slices $\mathcal{H}^{(1)} = \{u = A_{s,q;\tau}^{\mathrm{ell}}(a, b)\}$ and $\mathcal{H}^{(2)} = \{u = M_{s,q;\tau}^{\mathrm{ell}}(a, b)\}$ inside the 5D fiber $(s, u, q, a, b)$ at fixed $\tau$ (using center-gauge $\int_{\omega_1}^u$ in the non-compact phase or $0^+$-gauge $\int_0^u$ in the compact phase; denote the lower integration limit by $u_0 \in \{\omega_1, 0\}$).

**Theorem IV.1 (Exact tangent 1-form $du$ on $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$ and Kullback–Leibler $s$-sensitivity; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 17 digits).**
1. **Exact generator variations:** *For all $w > 0$, $q \in (0, 1)$, and $s \in \mathbb{R}$, set $p_{s,q}(w) := \frac{q w^s}{(1-q) + q w^s} \in (0, 1)$. Then*
   $$\partial_q F_{s,q}(w) = \begin{cases} \dfrac{w^s - 1}{s}\,\dfrac{F_{s,q}(w)}{(1-q) + q w^s}, & s \neq 0, \\[8pt] w^q \ln w, & s = 0, \end{cases} \tag{IV.1}$$
   *and the $s$-derivative is governed point-by-point by the **Kullback–Leibler divergence** between the tilted Bernoulli distribution $\mathrm{Bern}(p_{s,q}(w))$ and the prior $\mathrm{Bern}(q)$:*
   $$\partial_s F_{s,q}(w) = \begin{cases} \dfrac{F_{s,q}(w)}{s^2}\,D_{\mathrm{KL}}\!\Bigl(\mathrm{Bern}\bigl(p_{s,q}(w)\bigr)\,\Big\|\,\mathrm{Bern}(q)\Bigr), & s \neq 0, \\[8pt] \dfrac{1}{2}\,q(1-q)\,w^q\,(\ln w)^2, & s = 0, \end{cases} \tag{IV.2}$$
   *which is strictly positive for all $w \neq 1$ and vanishes solely at $w = 1$. Integrating along $t \in [u_0, u]$ gives $(\partial_q\Phi_{s,q})(u) = \int_{u_0}^u \partial_q F_{s,q}(\wp(t))\,dt$ and $(\partial_s\Phi_{s,q})(u) = \int_{u_0}^u \partial_s F_{s,q}(\wp(t))\,dt$.*
2. **Exact tangent 1-form on $\mathcal{H}^{(1)}$ (Strip 1: $\Phi_{s,q}(u) = \Phi_{s,q}(a) + \Phi_{s,q}(b)$):**
   $$du = \frac{\Phi'_{s,q}(a)}{\Phi'_{s,q}(u)}\,da + \frac{\Phi'_{s,q}(b)}{\Phi'_{s,q}(u)}\,db + \frac{\Delta_q^{(1)}\Phi}{\Phi'_{s,q}(u)}\,dq + \frac{\Delta_s^{(1)}\Phi}{\Phi'_{s,q}(u)}\,ds, \tag{IV.3}$$
   *where $\Delta_\alpha^{(1)}\Phi := (\partial_\alpha\Phi_{s,q})(a) + (\partial_\alpha\Phi_{s,q})(b) - (\partial_\alpha\Phi_{s,q})(u)$ for $\alpha \in \{q, s\}$.*
3. **Exact tangent 1-form on $\mathcal{H}^{(2)}$ (Strip 2: $\Phi_{s,q}(u) = b\,\Phi_{s,q}(a)$):**
   $$du = \frac{b\,\Phi'_{s,q}(a)}{\Phi'_{s,q}(u)}\,da + \frac{\Phi_{s,q}(a)}{\Phi'_{s,q}(u)}\,db + \frac{\Delta_q^{(2)}\Phi}{\Phi'_{s,q}(u)}\,dq + \frac{\Delta_s^{(2)}\Phi}{\Phi'_{s,q}(u)}\,ds, \tag{IV.4}$$
   *where $\Delta_\alpha^{(2)}\Phi := b\,(\partial_\alpha\Phi_{s,q})(a) - (\partial_\alpha\Phi_{s,q})(u)$ for $\alpha \in \{q, s\}$.*

*Proof.*
(1) Write $Z := (1-q) + q w^s$, $p_1 := (1-q)/Z$, $p_2 := q w^s/Z = p_{s,q}(w)$, so $p_1 + p_2 = 1$ and $F_{s,q}(w) = \exp(\frac{1}{s}\ln Z)$. Differentiating in $q$ gives $\partial_q F = F \cdot \frac{w^s - 1}{s Z}$, proving (IV.1) (and its $s \to 0$ limit $w^q\ln w$). Differentiating in $s$ gives
$$\partial_s F = \frac{F}{s^2}\left(\frac{q s w^s \ln w}{Z} - \ln Z\right) = \frac{F}{s^2}\Bigl(p_2 \ln(w^s) - (p_1 + p_2)\ln Z\Bigr) = \frac{F}{s^2}\left(p_1\ln\frac{1}{Z} + p_2\ln\frac{w^s}{Z}\right) = \frac{F}{s^2}\left(p_1\ln\frac{p_1}{1-q} + p_2\ln\frac{p_2}{q}\right),$$
which is identically (IV.2) (verified symbolically in `SymPy` in `verify_suqrab_master.py`). Expanding $\frac{1}{s}\ln((1-q) + q e^{s\ln w}) = q\ln w + \frac{1}{2}q(1-q)s(\ln w)^2 + O(s^2)$ yields the $s = 0$ limit. By Gibbs' inequality, $D_{\mathrm{KL}} \ge 0$ with equality iff $p_2 = q \iff w = 1$.

(2)–(3) Take the total exterior derivative of $\Phi_{s,q}(u) = \Phi_{s,q}(a) + \Phi_{s,q}(b)$ (resp. $\Phi_{s,q}(u) = b\,\Phi_{s,q}(a)$) and divide by $\Phi'_{s,q}(u) > 0$. $\blacksquare$

*Numerical check (`verify_suqrab_master.py`, Group 5):* All four analytical partials $(\partial_a u, \partial_b u, \partial_q u, \partial_s u)$ on BOTH $\mathcal{H}^{(1)}$ and $\mathcal{H}^{(2)}$ match central finite differences to **$1.7 \times 10^{-17}$–$6.5 \times 10^{-17}$** at both $(s, q) = (0.5, 0.4)$ (non-compact center-gauge) and $(-0.5, 0.4)$ (compact $0^+$-gauge).

---

### IV.2 Frobenius Integrability vs. Vertical Lie Non-Integrability & the $s$-Independent Holonomy Ratio

A subtle geometric contrast separates the **horizontal parameter flows** on $\mathcal{H}^{(k)}$ from the **vertical group-translation vector fields** $V_{s,q;\tau}^{\mathrm{ell}} = \Phi'_{s,q;\tau}(u)^{-1}\partial_u$:

**Theorem IV.2 (Frobenius integrability of $(s, q)$-flows vs. infinite-dimensional vertical holonomy; `[PROVED]` + `[PROVED (computer-assisted)]`).**
1. **Horizontal $(s, q)$-parameter foliation is completely integrable:** *On $\mathcal{H}^{(k)}$ ($k = 1, 2$), the lifted parameter vector fields $\widehat{\partial}_s := \partial_s + (\partial_s u)\,\partial_u$ and $\widehat{\partial}_q := \partial_q + (\partial_q u)\,\partial_u$ commute identically:*
   $$\bigl[\widehat{\partial}_s,\, \widehat{\partial}_q\bigr] = 0,$$
   *so the 2D distribution $\mathcal{D}_{s,q} := \operatorname{span}\{\widehat{\partial}_s, \widehat{\partial}_q\}$ is Frobenius-integrable (with integral leaves $(s, q) \mapsto (s, H^{(k)}(s, q, a_0, b_0), q, a_0, b_0)$ at fixed $(a_0, b_0)$), and its mixed-partial compatibility condition is*
   $$\Phi'(u)\,\partial_s\partial_q u + \Phi''(u)(\partial_s u)(\partial_q u) + (\partial_s\Phi')(u)\,\partial_q u + (\partial_q\Phi')(u)\,\partial_s u = \Delta_{sq}^{(k)}\Phi.$$
2. **Vertical group-translation distribution is maximally non-integrable, with an exact $s$-independent holonomy ratio:** *By Theorem 5.3(1) of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md), any two distinct translation fields $V_{s,q}^{\mathrm{ell}}, V_{s',q'}^{\mathrm{ell}}$ with $(s, q), (s', q') \in \mathbb{R} \times [0, 1]$ generate an **infinite-dimensional** Lie algebra. At the infinitesimal (1-jet) level along the $q$- and $s$-directions, their commutators are given explicitly by*
   $$\bigl[V_{s,q}^{\mathrm{ell}},\, \partial_q V_{s,q}^{\mathrm{ell}}\bigr] = -\frac{\wp(u)^{s-1}\,\wp'(u)}{\bigl((1-q) + q\wp(u)^s\bigr)^{2 + 2/s}}\,\partial_u, \qquad \bigl[V_{s,q}^{\mathrm{ell}},\, \partial_s V_{s,q}^{\mathrm{ell}}\bigr] = -\frac{q(1-q)\,\wp(u)^{s-1}\ln\wp(u)\,\wp'(u)}{\bigl((1-q) + q\wp(u)^s\bigr)^{2 + 2/s}}\,\partial_u \tag{IV.5}$$
   *(with limit $-\wp'(u)\wp(u)^{-2q-1}\partial_u$ and $-q(1-q)\wp'(u)\wp(u)^{-2q-1}\ln\wp(u)\,\partial_u$ at $s = 0$). In particular, their ratio is **strictly independent of $s$**:*
   $$\frac{\bigl[V_{s,q}^{\mathrm{ell}},\, \partial_s V_{s,q}^{\mathrm{ell}}\bigr]}{\bigl[V_{s,q}^{\mathrm{ell}},\, \partial_q V_{s,q}^{\mathrm{ell}}\bigr]} = q(1 - q)\,\ln\wp(u;\tau) \qquad (\forall s \in \mathbb{R},\; q \in (0, 1),\; u \in I \setminus \{\omega_1\}). \tag{IV.6}$$

*Proof.*
(1) Immediate from Schwarz's equality of mixed partials $\partial_s\partial_q u = \partial_q\partial_s u$ on the smooth graph $u = H^{(k)}(s, q, a, b)$, and differentiating $\Phi_{s,q}(u) = \text{RHS}$ once in $s$ and once in $q$.

(2) For $V = f\partial_u$ with $f = 1/\Phi'$, $[f\partial_u, (\partial_\alpha f)\partial_u] = (f\partial_u\partial_\alpha f - (\partial_\alpha f)\partial_u f)\partial_u = f^2 \partial_u(\partial_\alpha\ln f)\partial_u = -(\Phi')^{-2}\partial_u(\partial_\alpha\ln\Phi')\partial_u$ for $\alpha \in \{q, s\}$. Using $Z = (1-q) + q w^s$:
- $\partial_q \ln F = \frac{w^s - 1}{s Z} \implies \partial_w(\partial_q \ln F) = \frac{w^{s-1}}{Z^2}\bigl(Z - q(w^s - 1)\bigr) = \frac{w^{s-1}}{Z^2}$.
- $\partial_s \ln F = \frac{q w^s \ln w}{s Z} - \frac{\ln Z}{s^2}$. Differentiating in $w$:
  $$\partial_w(\partial_s\ln F) = \frac{q w^{s-1}}{s Z^2}\Bigl((s\ln w + 1)Z - q s w^s \ln w\Bigr) - \frac{q w^{s-1}}{s Z} = \frac{q w^{s-1}}{s Z^2}\bigl(s(1-q)\ln w\bigr) = \frac{q(1-q)\,w^{s-1}\ln w}{Z^2}.$$
Multiplying by $-\wp'(u)/F^2 = -\wp'(u) Z^{-2/s}$ proves (IV.5) and (IV.6) (verified symbolically in `SymPy` in `verify_suqrab_master.py`). $\blacksquare$

---

### IV.3 Canonical Symplectic Structure & Exact Geometric Measure of the $r = 2$ and $r = 3$ Seams

**Theorem IV.3 (Canonical symplectic 2-forms and geometric discontinuity at the $r = 2$ and $r = 3$ seams; `[PROVED]`, `[NUMERICAL]` to 29 digits).**
*Fix $(s, q, \tau)$ and consider the operational shear map $\sigma_r : (a, b) \mapsto (a, u) = (a, H_{s,q;\tau}(r; a, b))$ on a fixed $(a, b)$-fiber of $\mathcal{H}(\tau)$.*
1. **Strip 1 ($r = 1$) — Exact Symplectomorphism:** *The canonical area 2-form*
   $$\omega_2^{(1)} := d\Phi_{s,q}(a) \wedge d\Phi_{s,q}(b) = \Phi'_{s,q}(a)\,\Phi'_{s,q}(b)\,da \wedge db$$
   *is everywhere non-degenerate (symplectic) on $I^2$, and $\sigma_1$ is an **exact symplectomorphism** of $\omega_2^{(1)}$:*
   $$\sigma_1^*\omega_2^{(1)} = d\Phi_{s,q}(a) \wedge d\Phi_{s,q}(u) = d\Phi_{s,q}(a) \wedge \bigl(d\Phi_{s,q}(a) + d\Phi_{s,q}(b)\bigr) = \omega_2^{(1)} \qquad \bigl(J_\Phi^{(1)} \equiv 1\bigr). \tag{IV.7}$$
   *In the compact $\mathbb{S}^1$-phase, $E_\tau(\mathbb{R})^\circ \times E_\tau(\mathbb{R})^\circ$ carries the finite total symplectic volume $\iint \omega_2^{(1)} = \Pi_A(s, q; \tau)^2 = 4 L_{s,q;\tau}^2 < \infty$.*
2. **Negative rungs ($r \le 0$, non-compact phase) — Non-Degenerate Conjugated Symplectic Forms:** *For every $r \le 1$, $\sigma_r$ preserves the globally non-degenerate conjugated symplectic form $\omega_2^{(r)} := d\Psi_r(a) \wedge d\Psi_r(b) = (E_c^{\circ(1-r)})'(\Phi(a))(E_c^{\circ(1-r)})'(\Phi(b))\,\omega_2^{(1)}$, confirming that **no symplectic degeneracy occurs at $r = 0$ or $r = -n$**.*
3. **Strip 2 ($r = 2$) — Degenerate Exact 2-Form & Identity-Wall Orientation Flip:** *Pulling back $d\Phi_{s,q}(a) \wedge d\Phi_{s,q}(u)$ along $\sigma_2(a, b) = (a, M_{s,q}(a, b))$ produces the exact 2-form*
   $$\omega_2^{(2)} := \sigma_2^*\bigl(d\Phi_{s,q}(a) \wedge d\Phi_{s,q}(u)\bigr) = \Phi_{s,q}(a)\,d\Phi_{s,q}(a) \wedge db = d\!\left(\frac{1}{2}\Phi_{s,q}(a)^2\,db\right), \tag{IV.8}$$
   *with exact Jacobian ratio relative to Strip 1:*
   $$\frac{\omega_2^{(2)}}{\omega_2^{(1)}} = \frac{\Phi_{s,q}(a)}{\Phi'_{s,q}(b)}. \tag{IV.9}$$
   *Consequently, at the **$r = 2$ seam**, the symplectic form **degenerates to zero of exact order $1$ along the codimension-1 identity wall $\{a = e_\Phi = \Phi^{-1}(0)\}$** (where $M_{s,q}(e_\Phi, b) \equiv e_\Phi$ collapses the entire $b$-line to a point) and **reverses orientation** across $a = e_\Phi$.*
4. **Strip 3 ($r = 3$) — Exponentially Contracting Koenigs Volume Form:** *On any attracting regime of Theorem II.4, pulling back $da \wedge du$ along $\sigma_3(a, y) = (a, T_{s,q;\tau}^{\mathrm{ell}}(a, y; x_0))$ yields*
   $$\sigma_3^*(da \wedge du) = V_a(u)\,da \wedge dy = \frac{\ln\lambda(a)}{\psi'_a(u)}\,\psi_a(u)\,da \wedge dy, \qquad \bigl|V_a(T(a, y))\bigr| \sim \bigl|\psi_a(x_0)\ln\lambda(a)\bigr|\,\lambda(a)^y \xrightarrow{y \to +\infty} 0,$$
   *which contracts exponentially in height $y$ onto the attracting fixed-point curve $u = L(a)$.*

*Proof.* Immediate from exterior differentiation of $\Phi(u) = \Phi(a)+\Phi(b)$, $\Psi_r(u) = \Psi_r(a)+\Psi_r(b)$, $\Phi(u) = b\Phi(a)$ (using $d\Phi(a) \wedge d\Phi(a) = 0$), and $\partial_y T(a, y) = V_a(T(a, y))$ from Theorem II.4. $\blacksquare$

---

### IV.4 Dimensional Architecture Synthesis Table

| Space | Dim | Coordinates | Core Geometric Object | Defining Phenomena | Source Document |
|---|---|---|---|---|---|
| **3D Generator Surface** | 3D | $(s, u, q)$ | $\Phi'_{s,q;\tau}(u)\,du$ on $E_\tau$ | 3 kinds of elliptic integrals ($E^\natural$ at $s=1$, $J_{\tau,p}$ at $s=-1$, $C_{0,1/2}$ at $(0,\frac{1}{2})$), 2-torsion walls, Complete Bernstein/Picard mixture on $|s| \le 1$, global Lie-infiniteness + 6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands | [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) |
| **4D Rank-Generator Bundle** | 4D | $(s, u, q, r)$ | Rank-indexed generator family $\Psi_{s,q,r;\tau}(u)$ | Operational-slot seams at $r \in \mathbb{Z}$, Bennett downward flow $r \le 1$, chordal kinks on diagonal $r = \lfloor r\rfloor + q$, Strip-3 Koenigs coordinate $\psi_{s,q;a}$ | Sibling study `suqr_geometry.md` & Parts I–III |
| **5D Fixed-Strip Fiber** | 5D | $(s, u, q, a, b)$ | Fixed-rung incidence 4-manifolds $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$ | Exact 1-form $du$ with KL-divergence $\partial_s F$, integrable $(s,q)$-foliation vs. $s$-independent holonomy ratio $q(1-q)\ln\wp$, symplectic $\omega_2^{(1)}$ vs. degenerate $\omega_2^{(2)}$ | Sibling study `suqab_geometry.md` & Part IV |
| **6D Master Space** | **6D** | **$(s, u, q, r, a, b)$** | **5D incidence hypersurface $\mathcal{H} = \{u = H_{s,q;\tau}(r;a,b)\}$** | **Full unification:** Elliptic Shell–Thron Whitney cusp & bistable hysteresis window ($C \gtrless C_{\mathrm{cusp}}$), dual concavity/convexity flip, compact-phase degree-$d$ circle maps & Arnold tongues, compact-phase No-Go below $r = 1$, non-compact $\max(a,b,\Phi^{-1}(p_2))$ bottom limit | **This document (`suqrab_master_space.md`)** |
| **7D Modular Master Bundle** | **7D** | **$(s, u, q, r, a, b;\,\tau)$** | **$\mathcal{M}_7 \to \mathcal{M}_{1,1}$** | $\mathrm{SL}_2(\mathbb{Z})$ Möbius rank covariance $c_{\gamma\cdot_s q} = (c\tau+d)^{2s} c_q$, modular-weight jump of $b$ ($-1 \to 0$) at $r = 2$, Strip-3 homothety breaking, rectangular vs. rhombic cusp threshold $T_{\mathrm{cusp}} \approx 0.354730$, nodal/cuspidal tower to Construction A | **This document (Parts I–II)** |

---

## Part V — Open Problems `[OPEN]`

1. **Global base-monotonicity & $q$-monotonicity of elliptic tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ (`[OPEN]`):** On Construction A's Strip $3 \to 4$, global real-height base-monotonicity $\partial_a T_q(a, y) > 0$ and $q$-sign law remain open outside integer heights (`strip34.tex` Remark `rem:strip34-open`(d)). On the elliptic curve, does $\partial_a T_{s,q;\tau}^{\mathrm{ell}}(a, y) > 0$ hold across the ENTIRE subcritical regime $C < C_{\mathrm{cusp}}$ (and separately on each smooth sheet $x_1(a), x_3(a)$ of the bistable regime $C > C_{\mathrm{cusp}}$), and how does the separatrix-crossing discontinuity at $a_{\mathrm{sep}} = \Phi_C^{-1}(C/\omega_1)$ behave under complex-base analytic continuation around the cusp point $(a_{\mathrm{cusp}}, C_{\mathrm{cusp}})$?
2. **Modular arithmetic meaning of the Rhombic Cusp Modulus $T_{\mathrm{cusp}} \approx 0.354729892522431290272862$ (`[OPEN]`):** Theorem II.2 proves that $\eta_1 + \omega_1 e_1 = 0$ on the rhombic line $\tau = \frac{1}{2} + iT$ uniquely at $T_{\mathrm{cusp}} \approx 0.354730$ (equivalently $\frac{\pi^2}{12\omega_1^2} E_2(\tau) + e_1(\tau) = 0$). Is $j(\frac{1}{2} + i T_{\mathrm{cusp}})$ transcendental, and does the locus $\eta_1(\tau) + \omega_1 e_1(\tau) = 0$ in $\mathbb{H}$ have a canonical modular interpretation via the quasi-modular weight-$2$ form $E_2(\tau) + \frac{12\omega_1^2}{\pi^2} e_1(\tau)$?
3. **Ergodic & kneading theory of the compact-phase elliptic $\beta$-map (`[OPEN]`):** For $s < 0$ and non-integer $\beta = \frac{\omega_1}{L}\widetilde{\Phi}(a) > 1$ (Theorem II.5(3)), $\bar{f}_{s,q;a}(x) = \widetilde{\Phi}^{-1}(x\,\widetilde{\Phi}(a)) \pmod{2\omega_1}$ is a piecewise-smooth circle map with strictly positive derivative on $(0, 2\omega_1)$ and a single jump discontinuity at $0$. For which $(s, q, \tau, a)$ does $\bar{f}_{s,q;a}$ admit a unique absolutely continuous invariant probability measure (ACIM), and how does its topological entropy vary across the 2-torsion walls $q_2, q_3$ at $s = -1$?
4. **Holomorphic continuation of the 6D hypersurface $\mathcal{H}$ across the $r = 2$ seam (`[OPEN]`):** Theorem IV.3 shows that $\omega_2^{(1)}$ switches discontinuously to the degenerate 2-form $\omega_2^{(2)}$ at $r = 2$ (and $b$'s modular weight jumps from $-1$ to $0$). Does there exist a canonical complex-analytic smoothing of the $r \in (1, 2)$ interpolation in $(s, u, q, r, a, b)$ that lifts the diagonal Goodstein-strip construction without breaking the $r = 1$ and $r = 2$ modular equivariance?

---

## Appendix: Verification Summary (`scratch/verify_suqrab_master.py`)

All 55 quantitative and symbolic checks were executed in a single deterministic run of [`scratch/verify_suqrab_master.py`](../scratch/verify_suqrab_master.py) (`mpmath` at 28 dps + exact `SymPy`, capped at 4 CPU threads, wall-clock time **29.75 s**, **55/55 PASS**):
- **Group 1 (9 checks):** Exact $q_\tau$-series (II.7) for $\eta_1 + \omega_1 e_1$ across 5 rectangular/rhombic lattices to **$0.0$–$2.0 \times 10^{-28}$**; $T_{\mathrm{cusp}} = 0.354729892522431290272862$ to **$5.6 \times 10^{-28}$**; unshifted rhombic origin-gauge $s = 1$ double-fold at $T = 0.25$ to **$2.5 \times 10^{-29}$**.
- **Group 2 (26 checks):** Elliptic Shell–Thron double-fold & 3-fixed-point bistable window across $s \in \{1, \frac{1}{2}, 0\}$ ($C = 1.5\,C_{\mathrm{cusp}}$) and compact-phase saddle-node + repeller/attractor pair across $s \in \{-\frac{1}{2}, -1, 0\}$ on both $\tau = i$ and $\tau = 2i$ to **$0.0$–$8.1 \times 10^{-24}$**; period-doubling $\lambda = -1$ at $s = \frac{1}{2}$ to **$5.5 \times 10^{-23}$** vs. absence of period-doubling in origin-gauge at $s = 1$.
- **Group 3 (9 checks):** Continuous-height Koenigs elliptic tetration Abel equation $T(a, y+1) = M_{s,q}(a, T(a, y))$ verified to **$0.0$–$2.5 \times 10^{-29}$** (non-compact center-gauge, both bistable branches, and compact $s = -1$ attracting branch); dual concavity/convexity flip ($T''_{\mathrm{lo}} = -0.01698 < 0$ vs. $T''_{\mathrm{up}} = +0.05088 > 0$); quantized degree-1 & degree-2 circle endomorphisms ($\omega_1 = 1.5$) to **$1.8 \times 10^{-22}$**; Arnold-tongue rotation numbers $\rho(0) = 0$ vs. $\rho(0.5) \approx 0.2479$.
- **Group 4 (3 checks):** Rank-0 uniform global Lipschitz bound $0 < a[0]b - \max \le h\ln 2 / F(e_1)$; bottom limit $c = 2 \to \max(a, b)$ to **$5.0 \times 10^{-29}$**; $c = \sqrt{2}$ resonant rate $0.4998 \to 0.5$ to floor $\Phi^{-1}(4) = 1.87361263259$.
- **Group 5 (8 checks):** Exact `SymPy` proofs of the Kullback–Leibler identity (IV.2) and the $s$-independent holonomy ratio (IV.6); all 4 analytical partials $(\partial_a u, \partial_b u, \partial_q u, \partial_s u)$ on $\mathcal{H}^{(1)}$ and $\mathcal{H}^{(2)}$ verified against finite differences to **$1.7 \times 10^{-17}$–$6.5 \times 10^{-17}$** in both non-compact ($s = 0.5$) and compact ($s = -0.5$) phases; symplectic Jacobians $J_\Phi^{(1)} = 1$ and $J_\Phi^{(2)} = \Phi(a)/\Phi'(b)$ to **$2.5 \times 10^{-29}$**.
