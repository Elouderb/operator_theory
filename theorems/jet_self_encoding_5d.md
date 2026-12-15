# Higher-Order Jet Extensions $J^n\mathcal{M}_5$, $n$-Osculating Lifts $\mathcal{M}_5(\mathbb{D}_{(n)})$, Continuous Self-Encoding Maps Back to $\mathcal{M}_5$, and Fractional-$D^\nu$ Interpolation

> *Direct foundations & non-duplication map:* [`dual_numbers_5d.md`](file:///D:/Math/operator_theory/theorems/dual_numbers_5d.md) (the $n = 1$ Weil tangent lift $\mathcal{M}_5(\mathbb{D}) \cong T\mathcal{M}_5$, 5-channel transport law, and $\mathcal{L}_1(\mathbb{D}) = T\mathcal{L}_1$), [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) (5D global rank-profile encoding $r_f^{(1)}$, $s = -1$ Box–Cox isometry, Lambert-$W$ poles $f_\pm(a, b)$, and logarithm-free derivative transport law Thm. IV.1), [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) (global $C^\omega$ $(s, \gamma)$-homotopy and $\mathbb{J}_d$ jet bijection), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) ($\mathbb{J}_\infty = \mathbb{R}[[x]]$ formal inverse limit and Lambert-$W$ pinch radius), and [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) (Thm. IV.2: intrinsic 5D vertical contact form $\alpha_5^{(1)}$, Atiyah–Cartan determinant $\mathcal{J}$, and Martinet degeneracy locus).  
> *Verification script:* [`verify_jet_self_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_self_encoding_5d.py) (**21/21 checks PASS in $57.15\,\mathrm{s}$** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 60-digit `mpmath` numerical verifications achieving 55–61 digits of accuracy on smooth identities).

**Date:** 2026-12-13  
**Scope:** Complete algebraic, differential-geometric, topological, dynamical, contact-geometric, and fractional-calculus theory of giving every coordinate of the collapsed 5D master space $\mathcal{M}_5 = (s, u, r, a, b)$ an extra $n$-th derivative degree of freedom — comparing the **$5(n+1)$-dimensional full $n$-jet bundle $J^n\mathcal{M}_5^{\mathrm{amb}} = \mathcal{M}_5^{\mathrm{amb}}(\mathbb{J}_n)$** (hypersurface dim $4(n+1)$) against the **10-dimensional pure $n$-th derivative / $n$-osculating lift $\mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)})$** (hypersurface dim $8$) — and constructing, analyzing, and interpolating the exact continuous self-encoding maps projecting these higher-order jet spaces back into $\mathcal{M}_5$ itself.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained algebraic/analytic/geometric proof in this document. |
| **`[PROVED (computer-assisted)]`** | Proof incorporates an exact symbolic `SymPy` identity certified in [`verify_jet_self_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_self_encoding_5d.py). |
| **`[CITED]`** | Classical theorem or previously verified repository theorem cited explicitly. |
| **`[NUMERICAL]`** | High-precision 60-digit `mpmath` verification in [`verify_jet_self_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_self_encoding_5d.py) (residuals $0$–$10^{-55}$ on exact identities; asymptotic scaling ratios matching theoretical constants). |
| **`[NULL]`** | Proved obstruction, affine-torsor coupling barrier, Brouwer dimension impossibility, contact rank drop, or Caputo integer-crossing discontinuity. |
| **`[OPEN]`** | Open mathematical problem identified by this investigation. |

---

## Executive Summary & Master Theorem Index

In [`dual_numbers_5d.md`](file:///D:/Math/operator_theory/theorems/dual_numbers_5d.md), extending every coordinate of $\mathcal{M}_5 = (s, u, r, a, b)$ by its first derivative ($n = 1$) realized the tangent bundle $\mathcal{M}_5(\mathbb{D}) \cong T\mathcal{M}_5$ ($\dim_{\mathrm{amb}} = 10$, $\dim_{\mathcal{H}_4} = 8$). Moving to **arbitrary derivative order $n \ge 2$** — and then encoding the resulting higher-dimensional jet spaces **back inside $\mathcal{M}_5$ itself** — reveals a sharp structural dichotomy between $n$-osculating curves and generic curves, a topological impossibility paired with three canonical self-encoding maps, an exact curvature-driven composition cocycle, a contact-geometry rank-drop vs. ambient-lift theorem, and a smooth continuous-$n$ fractional extension $D^\nu$ ($\nu \in \mathbb{R}_{>0}$):

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Full $n$-Jet Bundle $J^n\mathcal{H}_4$ ($\dim 4(n+1)$) vs. Pure $n$-th Derivative 10D/8D Lift $\mathcal{H}_4(\mathbb{D}_{(n)})$ & Faà di Bruno Obstruction $\mathcal{B}_n$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (57–59 dps) | Proves lower-triangular prolongation Jacobian $\det = (\Phi'_{s,r-1}(u))^{n+1}$ $\implies \dim J^n\mathcal{M}_5^{\mathrm{amb}} = 5(n+1)$, $\dim J^n\mathcal{H}_4 = 4(n+1)$. Along **$n$-osculating curves** ($\mathbb{D}_{(n)} = \mathbb{R}[\eta]/(\eta^2)$, $\deg\eta = n$), $\mathcal{B}_n \equiv 0$, so **$\mathcal{H}_4(\mathbb{D}_{(n)}) \cong T\mathcal{H}_4$ canonically for EVERY $n \ge 1$**. For **generic curves ($n \ge 2$)**, $\mathcal{B}_n(z; z', \dots, z^{(n-1)}) \neq 0$ produces an intrinsic gauge-invariant **affine-torsor shift** $\Delta u^{(n)} = -\mathcal{B}_n / \Phi'_{s,r-1}(u)$ (`[NULL]` obstruction against decoupling $z^{(n)}$ from lower derivatives); explicit closed forms for $\mathcal{B}_2, \mathcal{B}_3$ certified at $s = -1$ Box–Cox and $s = +1$ Construction A. |
| **II · Thm. II.1** | **Brouwer Dimension Rigidity (`[NULL]`) vs. Map 3 Lossless Curve Embedding $\mathcal{E}$ & $(n+1)$-Scale Multipoint Self-Encoding $\mathcal{E}_{\mathbf{h}}$** | `[PROVED]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` (55 dps) | By Brouwer Invariance of Domain, **NO** continuous map $\Pi: J^n\mathcal{H}_4 \to \mathcal{H}_4$ ($4(n+1) \to 4$) or $\mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)}) \to \mathcal{M}_5^{\mathrm{amb}}$ ($10 \to 5$) can be injective; every smooth submersion has fibers of exact dimension $4n$ / $5n$ ($4$ / $5$ for $\mathbb{D}_{(n)}$). Conversely, the 1-parameter curve functor $\mathcal{E}: J^n\mathcal{H}_4 \hookrightarrow C^\omega((-\delta, \delta), \mathcal{H}_4)$ AND $(n+1)$-scale Vandermonde sampling $\mathcal{E}_{\mathbf{h}}: J^n\mathcal{H}_4 \hookrightarrow \mathcal{H}_4^{n+1}$ are **strictly injective (100% lossless)** (verified to $1.24 \times 10^{-55}$ on $J^3\mathcal{H}_4$). |
| **II · Thm. II.2** | **Map 1 — Rank-Absorption Self-Encoding Map $\mathcal{R}_n^{(h)}: J^n\mathcal{H}_4 \to \mathcal{H}_4$, Exact Horizon $h_{\mathrm{crit}}$ & Logarithm-Free $h$-Expansion** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (59–61 dps) | Absorbs all derivative DOFs into $r_{\mathrm{eff}}(h) = R_{s; a,b}(u_n(h))$ at fixed $(s, a, b)$. Proves: (1) exact retraction $\mathcal{R}_n^{(h)} \circ \iota = \mathrm{id}_{\mathcal{H}_4}$; (2) exact $4n$-dim affine-hyperplane fiber $\{u + \sum_{k=1}^n \frac{h^k}{k!}u^{(k)} = u_*\}$; (3) global smoothness at $s = -1$ Box–Cox vs. exact Lambert-$W$ blowup horizon $h_{\mathrm{crit}}(\tilde{z})$ at $s = +1$ (with sharp **odd vs. even $n$-osculating parity dichotomy**!); (4) **completely logarithm-free** rational $h$-expansion $R^{(m)}_{a,b}(u) = D_u^{m-1}(\lambda) \in \mathbb{Q}(u, r, a, b)$, with exact closed form $R''_{a,b}(u) = \frac{(r-1)^2[(a+b-u) - 2u(u-1)\Phi'_{1,r-1}(u)]}{u^2(a+b-u)^2}$! |
| **II · Thm. II.3** | **Map 2 — Taylor-Resummation Retraction $\mathcal{E}_h$ & Exact $O(h^{n+1})$ Jet-Commutation Defect $\delta_n(h)$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (56–60 dps) | Proves that $\delta_n(h) := A_{\tilde{s}(h), \tilde{r}(h)-1}(\tilde{a}(h), \tilde{b}(h)) - u_n(h)$ is governed directly by Theorem I.1's $(n+1)$-th Faà di Bruno obstruction: $\delta_n(h) = -\frac{\mathcal{B}_{n+1}(z; z', \dots, z^{(n)})}{(n+1)!\,\Phi'_{s,r-1}(u)} h^{n+1} + O(h^{n+2})$ (certified for $n = 1, 2, 3, 4$ to 56–60 dps!). Proves exact vanishing criteria ($\deg\tilde{r} + \deg\tilde{a} + \deg\tilde{b} \le n$ at $s = -1$ Box–Cox; $\mathcal{L}_1$ / constant jets on interior Strip 1 at $s = +1$) and exact analytic projective limit $\delta_\infty(h) \equiv 0$ as $n \to \infty$ (geometric decay verified to $1.38 \times 10^{-35}$ at $n = 32$). |
| **III · Thm. III.1** | **Exact Composition Cocycle, Non-Abelian Commutator, Lie–Trotter Renormalization Law & Zero-Cocycle Inflection Locus** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (60 dps) | Lifts $\mathcal{R}_n^{(h)}$ to the rank-transport flow $\Phi_n^{(h)}: J^n\mathcal{H}_4 \to J^n\mathcal{H}_4$: proves **exact abelian semigroup closure** $\Phi_n^{(h_1)} \circ \Phi_n^{(h_2)} = \Phi_n^{(h_1+h_2)}$ at $s = -1$ Box–Cox vs. exact $O(h_1 h_2)$ cocycle $+\frac{F''(r)}{F'(r)}(r')^2 h_1 h_2$ AND $O(h_1 h_2(h_1 - h_2))$ **non-abelian commutator** $-\frac{1}{2}(\frac{F''}{F'})'(r)(r')^3 h_1 h_2(h_1 - h_2)$ at $s = +1$! Derives the exact closed-form Lie–Trotter $N$-step renormalization defect $-\frac{h r'}{2N}\ln\frac{F'(r+hr')}{F'(r)}$ and exact zero-cocycle inflection wall $a + b - u = 2u(u-1)\Phi'_{1, r-1}(u)$ ($r_* = 1.686044566\dots$ at $(4, \frac{1}{6})$). |
| **III · Thm. III.2** | **Pullback of the Intrinsic 5D Contact Form $\alpha_5^{(1)}$: On-Shell Rank-Drop (`[NULL]`) vs. Off-Shell Ambient Lift & Shifted Martinet Wall** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (60 dps) | Certifies rational 5D contact volume $\alpha_5^{(1)} \wedge (d\alpha_5^{(1)})^2 = -2\mathcal{J}\Phi'(u)\Phi'(a)\Phi'(b)\,vol_5$. Proves sharp **`[NULL]` on-shell rank-drop**: because $\operatorname{im}(\mathcal{R}_n^{(h)}) \subset \mathcal{H}_4$ ($\dim 4$), $(\mathcal{R}_n^{(h)})^*(\alpha_5^{(1)} \wedge (d\alpha_5^{(1)})^2) \equiv 0$ identically, leaving the exact class-3 Pfaffian form $\Delta_q\Phi\,dR + \Delta_s\Phi\,ds$ (Legendrian on fixed-$(s, R)$ slices and $\widetilde{\mathcal{L}}_1$). On the **off-shell ambient lift** $\widehat{\mathcal{R}}_n^{(h)}$ along any 5D jet section $\sigma$, exact cancellation of $R'(U)\partial_u U\partial_r U$ yields Jacobian $1 + \sum \frac{h^k}{k!} X_{\mathcal{H}}(\phi_k)$, identifying the **two exact degeneration walls**: the **shifted Martinet wall** $\{u_n(h) = a\} \cup \{u_n(h) = b\} \cup \{a = b\}$ (verified to `0.0` at $h_M = a - u$) and the **fold wall** $\{1 + \sum \frac{h^k}{k!} X_{\mathcal{H}}(\phi_k) = 0\}$. |
| **III · Thm. III.3** | **Continuous-$n$ Fractional-Derivative Extension $D^\nu$ ($\nu \in \mathbb{R}_{>0}$), Smooth RL Crossing & Mittag-Leffler Self-Similarity** *(Flagship)* | `[PROVED]` + `[NULL]` + `[NUMERICAL]` (60–61 dps) | Extends $\mathcal{R}_n^{(h)}$ continuously to all $\nu \in (0, \infty)$ via $u_\nu(h) = u + \frac{h^\nu}{\Gamma(\nu+1)} D^\nu u$. Proves: (1) **globally $C^\omega$ interpolation** across all integer orders $\nu = 1, 2, 3, \dots$ for Riemann–Liouville ${}^{\mathrm{RL}} D_0^\nu u(t_0)$ ($t_0 > 0$, analytic $u$) and Weyl $D_{-\infty}^\nu(e^{\lambda t}) = \lambda^\nu e^{\lambda t}$; (2) sharp **`[NULL]` integer-crossing jump** of Caputo ${}^C D_0^\nu u(t_0)$ when $u^{(n)}(0) \neq 0$ (exact bridge formula to $7.8 \times 10^{-62}$); (3) **exact Mittag-Leffler eigenfunction self-similarity** ${}^C D_0^\nu E_\nu(\lambda t^\nu) = \lambda E_\nu(\lambda t^\nu)$ for **ALL $\nu > 0$** (recovering $n$-osculating curves $E_n(\lambda t^n)$ at every integer $\nu = n$, with exact $O(h^{2\nu})$ error and closed-form fractional horizon $h_{\mathrm{crit}}(\nu)$, verified to **60–61 digits** across 9 orders $\nu \in [0.5, 3.0]$!). |

---

## Standing Conventions: Ambient 5D $\mathcal{M}_5^{\mathrm{amb}}$ vs. 4D Hypersurface $\mathcal{H}_4$

To keep all dimension counts completely sharp, we distinguish explicitly between the **5-dimensional ambient master space** and the **4-dimensional Strip-1 operational hypersurface**:
- **Ambient 5D Master Space ($\dim = 5$):** $\mathcal{M}_5^{\mathrm{amb}} := \Omega \subset \mathbb{R}_s \times (0, \infty)_u \times (1, 2)_r \times (0, \infty)_a \times (0, \infty)_b$ with collapsed coordinates $z = (s, u, r, a, b)$ and Strip-1 fraction $q := r - 1 \in (0, 1)$.
- **Generator Family:** On rational $\mathcal{M}_5^{\mathrm{amb}}$, $\Phi'_{s, q}(x) := ((1 - q) + q x^{-s})^{1/s}$ ($s \neq 0$), $\Phi'_{0, q}(x) := x^{-q}$, and $\Phi_{s, q}^{(\gamma)}(x) := \int_1^x \Phi'_{s, q}(t)\,dt + \gamma(1 - q)$ ($\gamma = 1$ canonical $+ \to \times$ gauge; $\gamma = 0$ Box–Cox gauge).
- **4D Strip-1 Operational Hypersurface ($\dim = 4$):**
  $$\mathcal{H}_4 := \Bigl\{z = (s, u, r, a, b) \in \mathcal{M}_5^{\mathrm{amb}} : G_1(z) := \Phi_{s, r - 1}(u) - \Phi_{s, r - 1}(a) - \Phi_{s, r - 1}(b) = 0\Bigr\}, \tag{0.1}$$
  equivalently $u = A_{s, r - 1}(a, b)$, which is globally regular everywhere on $\mathcal{M}_5^{\mathrm{amb}}$ since $\partial_u G_1(z) = \Phi'_{s, r - 1}(u) > 0$.
- **Two Benchmark Slices:**
  - *Construction A ($s = +1$, canonical $\gamma = 1$):* $\Phi_{1, q}(x) = (1 - q)x + q\ln x$, $G_1^{(+1)}(u, r, a, b) = (2 - r)(u - a - b) + (r - 1)\ln\frac{u}{ab}$, stationary locus $\mathcal{L}_1 = \{a + b = ab\}$, Lambert-$W$ poles $0 < f_-(a, b) := -W_0(-ab\,e^{-(a+b)}) < 1 < f_+(a, b) := -W_{-1}(-ab\,e^{-(a+b)}) < \infty$, denominator $D_{a, b}(y) := (a + b - y) + \ln(y/(ab))$, and rank map $R_{a, b}(y) := 1 + \frac{a + b - y}{D_{a, b}(y)}$ with inverse $F_{a, b}(r) := A_{1, r - 1}(a, b)$.
  - *Box–Cox Picard ($s = -1$, Box–Cox $\gamma = 0$):* $\Phi_{-1, q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln(1 + q(x - 1))$, polynomialized constraint $G_1^{(-1, \mathrm{BC})}(u, r, a, b) := u - (a + b - 1) - (r - 1)(a - 1)(b - 1) = 0$, stationary locus $\mathcal{L}_1^{\mathrm{BC}} = \{(a - 1)(b - 1) = 0\}$, and pole-free affine rank map $R_{a, b}^{(-1, \mathrm{BC})}(y) = 1 + \frac{y - (a + b - 1)}{(a - 1)(b - 1)}$.

---

## Part I — Exact Architecture of the $n$-th Derivative Extensions of 5D $\mathcal{M}_5$

### I.1 Full $n$-Jet Bundle $J^n\mathcal{M}_5^{\mathrm{amb}} = \mathcal{M}_5^{\mathrm{amb}}(\mathbb{J}_n)$ vs. Pure $n$-th Derivative Lift $\mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)})$

Fix an integer derivative order $n \ge 1$. There are **two** fundamentally distinct ways to endow every coordinate of $\mathcal{M}_5 = (s, u, r, a, b)$ with $n$-th derivative data:
1. **The Full $n$-Jet Prolongation** via the truncated polynomial Weil algebra $\mathbb{J}_n := \mathbb{R}[\varepsilon]/(\varepsilon^{n+1})$ ($\dim_{\mathbb{R}}\mathbb{J}_n = n + 1$), storing the complete tower $(z, z', z'', \dots, z^{(n)})$ of derivatives of orders $0, 1, \dots, n$:
   $$\tilde{z} = (\tilde{s}, \tilde{u}, \tilde{r}, \tilde{a}, \tilde{b}) = \sum_{k=0}^n \frac{\varepsilon^k}{k!}\,z^{(k)} \in J^n\mathcal{M}_5^{\mathrm{amb}} = \mathcal{M}_5^{\mathrm{amb}}(\mathbb{J}_n) \subset \mathbb{J}_n^5 \cong \mathbb{R}^{5(n+1)}. \tag{1.1}$$
2. **The Pure $n$-th Derivative / 1-Extra-DOF Lift** storing **only** the pair $(z, z^{(n)}) \in \mathbb{R}^5 \times \mathbb{R}^5 \cong \mathbb{R}^{10}$, algebraically modeled on the degree-$n$ dual subalgebra
   $$\mathbb{D}_{(n)} := \mathbb{R}[\eta]/(\eta^2) \;\hookrightarrow\; \mathbb{J}_n, \qquad \eta := \frac{\varepsilon^n}{n!}, \qquad \deg(\eta) = n, \qquad \eta^2 = 0. \tag{1.2}$$

The relationship between these two spaces is governed completely by the **multivariate Faà di Bruno prolongation** of $G_1(z(t)) = 0$.

**Theorem I.1 (Full $n$-jet prolongation $J^n\mathcal{H}_4$, canonical $n$-osculating collapse $\mathcal{H}_4(\mathbb{D}_{(n)}) \cong T\mathcal{H}_4$, and generic-curve Faà di Bruno affine-torsor obstruction $\mathcal{B}_n$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 57–59 dps, Checks `I.01–I.05`).**
*Let $n \ge 1$ and let $G_1(z) = \Phi_{s, r-1}(u) - \Phi_{s, r-1}(a) - \Phi_{s, r-1}(b)$ cut out $\mathcal{H}_4 \subset \mathcal{M}_5^{\mathrm{amb}}$ with $\partial_u G_1(z) = \Phi'_{s, r-1}(u) > 0$.*

1. **(Full $n$-Jet Bundle Dimensions & Global Triangular Submersion; `[PROVED]` + Check `I.01`):**
   *The algebraic Weil constraint $G_1(\tilde{z}) = 0 \bmod \varepsilon^{n+1}$ expands into $n + 1$ real scalar equations $G_1^{(k)}(z, z', \dots, z^{(k)}) := \left.\frac{d^k}{dt^k} G_1(z(t))\right|_{t=0} = 0$ ($0 \le k \le n$). Its $(n+1)\times(n+1)$ Jacobian with respect to $(u^{(0)}, u^{(1)}, \dots, u^{(n)})$ is **strictly lower-triangular with identical nonzero diagonal entries $\Phi'_{s, r-1}(u) > 0$**:*
   $$\det\!\left(\frac{\partial(G_1^{(0)}, G_1^{(1)}, \dots, G_1^{(n)})}{\partial(u^{(0)}, u^{(1)}, \dots, u^{(n)})}\right) = \bigl(\Phi'_{s, r - 1}(u)\bigr)^{n+1} > 0. \tag{1.3}$$
   *Consequently, $J^n\mathcal{H}_4 := \mathcal{H}_4(\mathbb{J}_n) \subset J^n\mathcal{M}_5^{\mathrm{amb}}$ is a globally smooth embedded submanifold of exact codimension $n + 1$:*
   $$\boxed{\;\dim_{\mathbb{R}} J^n\mathcal{M}_5^{\mathrm{amb}} = 5(n + 1), \qquad \operatorname{codim} J^n\mathcal{H}_4 = n + 1, \qquad \dim_{\mathbb{R}} J^n\mathcal{H}_4 = 4(n + 1),\;} \tag{1.4}$$
   *(recovering $\dim \mathcal{H}_4 = 4$ at $n = 0$ and $\dim T\mathcal{H}_4 = 8$ at $n = 1$), globally diffeomorphic to $J^n(\Omega_{\mathrm{in}})$ via the independent $n$-jet coordinates $(\tilde{s}, \tilde{r}, \tilde{a}, \tilde{b}) \in \mathbb{J}_n^4$.*

2. **(Multivariate Faà di Bruno Prolongation & Canonical $n$-Osculating Collapse $\mathcal{H}_4(\mathbb{D}_{(n)}) \cong T\mathcal{H}_4$; `[PROVED]` + Check `I.02`):**
   *Along any smooth curve $z(t) \in \mathcal{H}_4$, the $n$-th total derivative decomposes uniquely into a linear top-derivative pairing plus a nonlinear lower-jet curvature polynomial $\mathcal{B}_n$:*
   $$\frac{d^n}{dt^n}\,G_1\bigl(z(t)\bigr) = \sum_{j=1}^5 \partial_j G_1(z)\,z_j^{(n)} + \mathcal{B}_n\bigl(z;\, z', \dots, z^{(n-1)}\bigr) = 0, \tag{1.5}$$
   *where $\mathcal{B}_1 \equiv 0$ and for $n \ge 2$, $\mathcal{B}_n$ sums over all set partitions $\pi \in \Pi(\{1, \dots, n\})$ with $m := |\pi| \ge 2$ blocks:*
   $$\mathcal{B}_n\bigl(z;\, z', \dots, z^{(n-1)}\bigr) = \sum_{m=2}^n \sum_{j_1, \dots, j_m = 1}^5 \partial_{j_1 \cdots j_m}^m G_1(z) \sum_{\substack{\pi \in \Pi(n)\\ |\pi| = m}} \prod_{\ell=1}^m z_{j_\ell}^{(|B_\ell|)}. \tag{1.6}$$
   *Restricting to **$n$-osculating curves** ($z'(0) = \dots = z^{(n-1)}(0) = 0$, algebraically $\tilde{z} = z + \eta z^{(n)} \in \mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)})$) annihilates every $m \ge 2$ block product identically ($\mathcal{B}_n(z; 0, \dots, 0) \equiv 0$). Therefore, **for EVERY integer $n \ge 1$**, the pure $n$-th derivative $n$-osculating hypersurface is **canonically isomorphic as a vector bundle to the tangent bundle $T\mathcal{H}_4$**:*
   $$\boxed{\;\mathcal{H}_4(\mathbb{D}_{(n)}) = \bigl\{(z, z^{(n)}) \in \mathbb{R}^{10} : G_1(z) = 0,\; \nabla G_1(z)\cdot z^{(n)} = 0\bigr\} \;\cong\; T\mathcal{H}_4 \qquad (\dim_{\mathrm{amb}} = 10,\; \dim_{\mathcal{H}_4} = 8).\;} \tag{1.7}$$

3. **(Generic-Curve Affine-Torsor Obstruction & Intrinsic Gauge Invariance; `[PROVED]` + `[NULL]` + Checks `I.03–I.05`):**
   - ***Decoupling Obstruction (`[NULL]` for $n \ge 2$):*** *For every $n \ge 2$ and generic curves ($z' \neq 0$), $\mathcal{B}_n(z; z', \dots, z^{(n-1)}) \neq 0$ identically. Hence **NO** well-defined 8-dimensional submanifold of pure pairs $(z, z^{(n)}) \in \mathbb{R}^{10}$ captures the $n$-th derivatives of generic curves in $\mathcal{H}_4$ independently of $(z', \dots, z^{(n-1)})$! Instead, the jet projection $\pi^n_{n-1} : J^n\mathcal{H}_4 \to J^{n-1}\mathcal{H}_4$ is an **affine bundle (torsor)** modeled on $\pi_{n-1, 0}^* T\mathcal{H}_4$: fixing the lower jet $(z, z', \dots, z^{(n-1)}) \in J^{n-1}\mathcal{H}_4$ shifts the allowed hyperplane $\nabla G_1(z)\cdot z^{(n)} = -\mathcal{B}_n$ away from $T_z\mathcal{H}_4$ by the exact vertical offset*
     $$\Delta u^{(n)}\bigl(z; z', \dots, z^{(n-1)}\bigr) := -\frac{\mathcal{B}_n\bigl(z;\, z', \dots, z^{(n-1)}\bigr)}{\Phi'_{s, r - 1}(u)}. \tag{1.8}$$
   - ***Intrinsic Gauge Invariance (`[PROVED]` + Check `I.03b`):*** *If $\widetilde{G}_1(z) = \mu(z)\,G_1(z)$ for any smooth nonvanishing factor $\mu(z) \neq 0$ (or more generally $\widetilde{G}_1 = F(z, G_1)$ with $F(z, 0) \equiv 0$, $\partial_2 F(z, 0) \neq 0$), then along $G_1 = G_1' = \dots = G_1^{(n-1)} = 0$, $\frac{d^n}{dt^n}\widetilde{G}_1 = \mu(z)\,\frac{d^n}{dt^n} G_1$ identically; hence the affine-torsor shift $\Delta u^{(n)} = -\widetilde{\mathcal{B}}_n / \partial_u\widetilde{G}_1 = -\mathcal{B}_n / \partial_u G_1$ is **100% intrinsic to $\mathcal{H}_4$** (independent of whether one uses the polynomial constraint $G_1^{(-1,\mathrm{BC})}$ or the logarithmic generator $\Phi_{-1, q}^{\mathrm{BC}}$!).*
   - ***Explicit Closed-Form $\mathcal{B}_2, \mathcal{B}_3$ at $s = -1$ Box–Cox and $s = +1$ Construction A (Checks `I.03a, I.04`):***
     - **Box–Cox Picard slice ($s = -1$, fixed $s$, $G_1^{(-1,\mathrm{BC})} = u - (a+b-1) - (r-1)(a-1)(b-1)$):** *Because $G_1^{(-1,\mathrm{BC})}$ is trilinear in $(r, a, b)$ and linear in $u$, ALL $m \ge 4$ partial derivatives vanish identically, leaving purely cross-coupled terms:*
       $$\begin{aligned}
       \mathcal{B}_2^{(-1,\mathrm{BC})} &= -2\Bigl[(b - 1)\,r' a' + (a - 1)\,r' b' + (r - 1)\,a' b'\Bigr], \\
       \mathcal{B}_3^{(-1,\mathrm{BC})} &= -3\Bigl[(b - 1)(r' a'' + r'' a') + (a - 1)(r' b'' + r'' b') + (r - 1)(a' b'' + a'' b')\Bigr] - 6\,r' a' b'.
       \end{aligned} \tag{1.9}$$
       *(In particular, whenever $(a, b)$ are constant, $\mathcal{B}_n^{(-1, \mathrm{BC})} \equiv 0$ for **ALL** $n \ge 2$!)*
     - **Construction A slice ($s = +1$, fixed $s$, $G_1^{(+1)} = (2 - r)(u - a - b) + (r - 1)\ln\frac{u}{ab}$):** *Because all mixed $(u, a, b)$ and $\partial_r^2$ derivatives vanish, $\mathcal{B}_2^{(+1)}, \mathcal{B}_3^{(+1)}$ take the exact closed forms:*
       $$\begin{aligned}
       \mathcal{B}_2^{(+1)} &= 2 r'\!\left[\left(\frac{1}{u} - 1\right)u' - \left(\frac{1}{a} - 1\right)a' - \left(\frac{1}{b} - 1\right)b'\right] - (r - 1)\!\left[\frac{(u')^2}{u^2} - \frac{(a')^2}{a^2} - \frac{(b')^2}{b^2}\right], \\
       \mathcal{B}_3^{(+1)} &= 3 r''\!\left[\left(\frac{1}{u} - 1\right)u' - \left(\frac{1}{a} - 1\right)a' - \left(\frac{1}{b} - 1\right)b'\right] + 3 r'\!\left[\left(\frac{1}{u} - 1\right)u'' - \left(\frac{1}{a} - 1\right)a'' - \left(\frac{1}{b} - 1\right)b''\right] \\
       &\quad - 3 r'\!\left[\frac{(u')^2}{u^2} - \frac{(a')^2}{a^2} - \frac{(b')^2}{b^2}\right] - 3(r - 1)\!\left[\frac{u' u''}{u^2} - \frac{a' a''}{a^2} - \frac{b' b''}{b^2}\right] + 2(r - 1)\!\left[\frac{(u')^3}{u^3} - \frac{(a')^3}{a^3} - \frac{(b')^3}{b^3}\right].
       \end{aligned} \tag{1.10}$$
       *(Unlike $s = -1$ Box–Cox, even at constant $(a, b)$, $\mathcal{B}_2^{(+1)} = 2r'(\frac{1}{u} - 1)u' - (r - 1)(u'/u)^2 \neq 0$!)*

*Proof.*
(1) By induction on $k$, $G_1^{(k)}$ depends linearly on $u^{(k)}$ with coefficient $\partial_u G_1(z) = \Phi'_{s, r-1}(u) > 0$ and is completely independent of $u^{(m)}$ for $m > k$. Hence the Jacobian matrix $\bigl(\partial G_1^{(i)}/\partial u^{(j)}\bigr)_{0 \le i, j \le n}$ is lower-triangular with every diagonal entry equal to $\Phi'_{s, r-1}(u) > 0$, proving (1.3)–(1.4) (certified symbolically for $n = 1, 2, 3, 4$ in Check `I.01`).
(2) Repeated application of the chain and product rules to $G_1(z(t))$ produces (1.5)–(1.6). Every term in $\mathcal{B}_n$ has $m \ge 2$ blocks, so every block has cardinality $|B_\ell| \le n - 1$; setting $z' = \dots = z^{(n-1)} = 0$ therefore annihilates $\mathcal{B}_n$ identically, yielding $\nabla G_1(z)\cdot z^{(n)} = 0$ (certified symbolically for $n = 2, 3, 4$ in Check `I.02`) and the canonical isomorphism (1.7).
(3) By Leibniz's rule, $\frac{d^n}{dt^n}(\mu G) = \sum_{k=0}^n \binom{n}{k}\mu^{(n-k)} G^{(k)}$ reduces to $\mu(0) G^{(n)}(0)$ whenever $G = G' = \dots = G^{(n-1)} = 0$ (Check `I.03b`), proving intrinsic gauge invariance of $\Delta u^{(n)}$. Direct differentiation of $G_1^{(-1, \mathrm{BC})}$ and $G_1^{(+1)}$ yields (1.9)–(1.10) (Checks `I.03a, I.04`). $\blacksquare$

*(60-dps numerical witness in Check `I.05`: along the generic $s = +1$ curve $r(t) = 1.35 + 0.4t - \frac{0.25}{2}t^2 + \frac{0.15}{6}t^3$, $a(t) = 2.5 + 0.3t + \frac{0.1}{2}t^2 - \frac{0.08}{6}t^3$, $b(t) = 0.7 - 0.12t + \frac{0.09}{2}t^2 + \frac{0.05}{6}t^3$, the Faà di Bruno obstructions $\mathcal{B}_2 = 0.345496\dots$ and $\mathcal{B}_3 = -0.295609\dots$ predict the exact hypersurface derivatives $u''(0)$ and $u'''(0)$ against complex Cauchy contour extraction to **$5.98 \times 10^{-59}$** and **$1.14 \times 10^{-57}$**!)*

---

## Part II — Topological Obstruction & Three Canonical Self-Encoding Maps Back to $\mathcal{M}_5$

Can the higher-order jet spaces $J^n\mathcal{H}_4$ ($\dim 4(n+1)$) or $\mathcal{H}_4(\mathbb{D}_{(n)})$ ($\dim 8$) be continuously self-encoded back into $\mathcal{H}_4$ ($\dim 4$) itself? We establish the sharp **Brouwer dimension wall** together with **three canonical self-encoding maps** covering every mode of projection and lossless recovery:
- **Map 1 (Theorem II.2):** The **Rank-Absorption Self-Encoding Map** $\mathcal{R}_n^{(h)} : J^n\mathcal{H}_4 \to \mathcal{H}_4$ (absorbing all derivatives into $r_{\mathrm{eff}}(h)$ at fixed $(s, a, b)$);
- **Map 2 (Theorem II.3):** The **Taylor-Resummation Retraction** $\mathcal{E}_h : J^n\mathcal{H}_4 \to \mathcal{H}_4$ (evaluating $(\tilde{s}(h), \tilde{r}(h), \tilde{a}(h), \tilde{b}(h))$ and re-projecting onto $\mathcal{H}_4$ via $\hat{u}(h) = A_{\tilde{s}(h), \tilde{r}(h)-1}(\tilde{a}(h), \tilde{b}(h))$);
- **Map 3 (Theorem II.1(2)):** The **Lossless Curve Embedding** $\mathcal{E} : J^n\mathcal{H}_4 \hookrightarrow C^\omega((-\delta, \delta), \mathcal{H}_4)$ and its finite **$(n+1)$-Scale Multipoint Self-Encoding** $\mathcal{E}_{\mathbf{h}} : J^n\mathcal{H}_4 \hookrightarrow \mathcal{H}_4^{n+1}$.

### II.1 Brouwer Dimension Rigidity vs. Lossless Curve & Multipoint Self-Encoding (Map 3)

**Theorem II.1 (Brouwer dimension rigidity vs. lossless 1-parameter curve & $(n+1)$-scale multipoint self-encoding; `[PROVED]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` to 55 dps, Check `II.06`).**
*Let $n \ge 1$.*

1. **(Topological Obstruction — Brouwer Dimension Rigidity; `[PROVED]` + `[CITED]` + `[NULL]`):**
   *Because $\dim J^n\mathcal{H}_4 = 4(n + 1) > 4 = \dim \mathcal{H}_4$, $\dim J^n\mathcal{M}_5^{\mathrm{amb}} = 5(n + 1) > 5 = \dim \mathcal{M}_5^{\mathrm{amb}}$, and $\dim \mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)}) = 10 > 5$ ($\dim \mathcal{H}_4(\mathbb{D}_{(n)}) = 8 > 4$), by Brouwer's Invariance of Domain (`[CITED]`: Brouwer 1911), **NO** continuous map*
   $$\Pi : J^n\mathcal{H}_4 \longrightarrow \mathcal{H}_4, \qquad \Pi : J^n\mathcal{M}_5^{\mathrm{amb}} \longrightarrow \mathcal{M}_5^{\mathrm{amb}}, \qquad \text{or} \qquad \Pi : \mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)}) \longrightarrow \mathcal{M}_5^{\mathrm{amb}}$$
   *can be injective on any nonempty open set! Furthermore, by the Constant Rank / Preimage Theorem, every smooth submersion $\Pi$ onto its target has smooth fibers of exact dimension:*
   $$\dim \Pi^{-1}(z_*) = \begin{cases} 4n & \text{for } J^n\mathcal{H}_4 \to \mathcal{H}_4, \\ 5n & \text{for } J^n\mathcal{M}_5^{\mathrm{amb}} \to \mathcal{M}_5^{\mathrm{amb}}, \\ 4\;\text{(resp. }5\text{)} & \text{for } \mathcal{H}_4(\mathbb{D}_{(n)}) \to \mathcal{H}_4\;\text{(resp. }\mathcal{M}_5^{\mathrm{amb}}(\mathbb{D}_{(n)}) \to \mathcal{M}_5^{\mathrm{amb}}\text{)}. \end{cases} \tag{2.1}$$

2. **(Map 3 — 100% Lossless Curve Embedding $\mathcal{E}$ & Finite $(n+1)$-Scale Multipoint Self-Encoding $\mathcal{E}_{\mathbf{h}}$; `[PROVED]` + Check `II.06`):**
   *Passing from a single point in $\mathcal{H}_4$ to a **1-parameter analytic curve** (or **$n+1$ distinct step-size evaluations** in $\mathcal{H}_4$) completely circumvents Brouwer's barrier:*
   - **(a) Lossless Curve Functor:** *The Taylor evaluation map*
     $$\mathcal{E} : J^n\mathcal{H}_4 \;\hookrightarrow\; C^\omega\bigl((-\delta, \delta),\, \mathcal{H}_4\bigr), \qquad \mathcal{E}(\tilde{z})(t) := \Bigl(\tilde{s}(t),\; A_{\tilde{s}(t),\, \tilde{r}(t)-1}\bigl(\tilde{a}(t), \tilde{b}(t)\bigr),\; \tilde{r}(t),\; \tilde{a}(t),\; \tilde{b}(t)\Bigr) \tag{2.2}$$
     *(where $\tilde{x}(t) := \sum_{k=0}^n \frac{t^k}{k!} x^{(k)}$ for $x \in \{s, r, a, b\}$) is **strictly injective (100% lossless)**, serving as an exact right inverse to $n$-jet extraction: $j^n_0\bigl(\mathcal{E}(\tilde{z})\bigr) = \tilde{z}$ identically for every $\tilde{z} \in J^n\mathcal{H}_4$! Likewise, for fixed $(s, a, b) \notin \mathcal{L}_1$, the rank-profile curve $t \mapsto \mathcal{R}_n^{(t)}(\tilde{z})$ encodes the entire output jet $\tilde{u} \in \mathbb{J}_n$ injectively into a single scalar analytic curve $t \mapsto r_{\mathrm{eff}}(t)$.*
   - **(b) Finite $(n+1)$-Scale Multipoint Self-Encoding $\mathcal{E}_{\mathbf{h}} : J^n\mathcal{H}_4 \hookrightarrow \mathcal{H}_4^{n+1}$:** *For ANY $n + 1$ distinct sufficiently small evaluation scales $\mathbf{h} = (h_0, h_1, \dots, h_n) \in (-\delta, \delta)^{n+1}$, the multipoint self-encoding map*
     $$\boxed{\;\mathcal{E}_{\mathbf{h}}(\tilde{z}) := \Bigl(\mathcal{E}_{h_0}(\tilde{z}),\; \mathcal{E}_{h_1}(\tilde{z}),\; \dots,\; \mathcal{E}_{h_n}(\tilde{z})\Bigr) \in \bigl(\mathcal{H}_4\bigr)^{n+1}\;} \tag{2.3}$$
     *is **strictly injective** ($\dim J^n\mathcal{H}_4 = 4(n+1) = \dim \mathcal{H}_4^{n+1}$!), with **exact algebraic inverse** given by $(n+1)\times(n+1)$ Vandermonde inversion $V(\mathbf{h})^{-1}$ on $(\tilde{s}, \tilde{r}, \tilde{a}, \tilde{b})$ followed by the lower-triangular jet equation $G_1(\tilde{z}) = 0 \bmod \varepsilon^{n+1}$ for $\tilde{u}$!*

*Proof.*
(1) If $\Pi : M \to N$ ($\dim M = m > k = \dim N$) were continuous and injective on an open neighborhood $U \subset M$, choose a closed $m$-ball $\overline{B}^m \subset U$ and an embedded open $k$-ball $B^k \subset B^m$. Since $\overline{B}^m$ is compact and $N$ is Hausdorff, $\Pi|_{\overline{B}^m}$ is a homeomorphism onto its image; by Brouwer Invariance of Domain (`[CITED]`), $\Pi(B^k)$ is open in $N$, so points of $B^m \setminus B^k$ arbitrarily close to $B^k$ must map into $\Pi(B^k)$, contradicting injectivity. The fiber dimensions (2.1) follow directly from the Preimage Theorem for smooth submersions.
(2) Because $\tilde{z} \in J^n\mathcal{H}_4$ solves $G_1(\tilde{z}) = 0 \bmod \varepsilon^{n+1}$ and $\hat{u}(t) := A_{\tilde{s}(t), \tilde{r}(t)-1}(\tilde{a}(t), \tilde{b}(t))$ solves $G_1(\tilde{s}(t), \hat{u}(t), \tilde{r}(t), \tilde{a}(t), \tilde{b}(t)) \equiv 0$, uniqueness of the lower-triangular system (1.3) forces $\hat{u}^{(k)}(0) = u^{(k)}$ for all $0 \le k \le n$, i.e. $j^n_0(\mathcal{E}(\tilde{z})) = \tilde{z}$, proving injectivity of $\mathcal{E}$. Since $\tilde{s}, \tilde{r}, \tilde{a}, \tilde{b}$ are polynomials of degree $\le n$, evaluating at $n+1$ distinct nodes $h_0, \dots, h_n$ has invertible Vandermonde matrix $V_{j,k} = h_j^k / k!$ ($\det V = \bigl(\prod_{k=0}^n k!\bigr)^{-1}\prod_{i < j}(h_j - h_i) \neq 0$), recovering $(s^{(k)}, r^{(k)}, a^{(k)}, b^{(k)})_{k=0}^n$ and hence $\tilde{u}$ uniquely! $\blacksquare$

*(60-dps verification in Check `II.06`: sampling a generic 3-jet $\tilde{z} \in J^3\mathcal{H}_4$ at $\mathbf{h} = (-0.03, -0.01, 0.01, 0.03)$ recovers all 12 independent jet coefficients of $(\tilde{r}, \tilde{a}, \tilde{b})$ to maximum error **$1.238 \times 10^{-55}$**!)*

---

### II.2 Map 1 — The Rank-Absorption Self-Encoding Map $\mathcal{R}_n^{(h)} : J^n\mathcal{H}_4 \to \mathcal{H}_4$

Using our 5D rank-profile bijection ([`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) Thms. I.1–I.2), we define **Map 1**, which absorbs **every derivative degree of freedom** into a single effective rank $r_{\mathrm{eff}}(h)$ while freezing the base slice and operands $(s, a, b)$!

Given $\tilde{z} = (\tilde{s}, \tilde{u}, \tilde{r}, \tilde{a}, \tilde{b}) \in J^n\mathcal{H}_4$ and evaluation scale $h \in \mathbb{R}$, form the resummed output target
$$u_n(h) := \sum_{k=0}^n \frac{h^k}{k!}\,u^{(k)} \qquad \left(\text{$n$-osculating specialization on }\mathcal{H}_4(\mathbb{D}_{(n)}):\; u_{(n)}(h) := u + \frac{h^n}{n!}\,u^{(n)}\right), \tag{2.4}$$
and define the **Rank-Absorption Self-Encoding Map**:
$$\boxed{\;\mathcal{R}_n^{(h)}(\tilde{z}) := \Bigl(s,\;\; u_n(h),\;\; r_{\mathrm{eff}}(h),\;\; a,\;\; b\Bigr) \in \mathcal{H}_4,\;} \tag{2.5}$$
where $r_{\mathrm{eff}}(h)$ solves $G_1(s, u_n(h), r_{\mathrm{eff}}(h), a, b) = 0$ — explicitly:
- **At $s = +1$ (Construction A):**
  $$r_{\mathrm{eff}}^{(+1)}(h) := R_{a, b}\bigl(u_n(h)\bigr) = 1 + \frac{a + b - u_n(h)}{\bigl(a + b - u_n(h)\bigr) + \ln\!\bigl(u_n(h)/(ab)\bigr)}; \tag{2.6}$$
- **At $s = -1$ (Box–Cox Picard):**
  $$r_{\mathrm{eff}}^{(-1, \mathrm{BC})}(h) := 1 + \frac{u_n(h) - (a + b - 1)}{(a - 1)(b - 1)} = r + \frac{1}{(a - 1)(b - 1)}\sum_{k=1}^n \frac{h^k}{k!}\,u^{(k)}. \tag{2.7}$$

**Theorem II.2 (Exact retraction, $4n$-dimensional fiber geometry, Lambert-$W$ critical step-size horizon $h_{\mathrm{crit}}$ & logarithm-free rational $h$-expansion of $\mathcal{R}_n^{(h)}$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 59–61 dps, Checks `II.01–II.03`).**
*Let $\tilde{z} \in J^n\mathcal{H}_4$ lie off the stationary locus ($\mathcal{L}_1$ at $s = +1$, $\mathcal{L}_1^{\mathrm{BC}}$ at $s = -1$ Box–Cox) and let $h \in \mathbb{R}$.*

1. **(Exact Retraction onto $\mathcal{H}_4$; `[PROVED]` + Check `II.01`):**
   *On the zero-jet section $\iota : \mathcal{H}_4 \hookrightarrow J^n\mathcal{H}_4$ ($z^{(1)} = \dots = z^{(n)} = 0$), $u_n(h) \equiv u$ and $r_{\mathrm{eff}}(h) \equiv r$ identically for every $h \in \mathbb{R}$, so*
   $$\mathcal{R}_n^{(h)} \circ \iota = \mathrm{id}_{\mathcal{H}_4} \quad (\forall h \in \mathbb{R}), \qquad \mathcal{R}_n^{(0)} = \pi_0 : J^n\mathcal{H}_4 \longrightarrow \mathcal{H}_4. \tag{2.8}$$

2. **(Exact $4n$-Dimensional Affine-Hyperplane Fiber Geometry; `[PROVED]`):**
   *Fix a regular target $z_* = (s_*, u_*, r_*, a_*, b_*) \in \mathcal{H}_4$ and $h \neq 0$. In the local chart $(s, u, a, b;\, s^{(k)}, u^{(k)}, a^{(k)}, b^{(k)})_{k=1}^n$ on $J^n\mathcal{H}_4$ (valid everywhere off $\mathcal{L}_1$, where $\partial_r G_1 \neq 0$), the fiber $(\mathcal{R}_n^{(h)})^{-1}(z_*)$ is an exact **$4n$-dimensional smooth submanifold** — literally the product of the single $n$-dimensional affine hyperplane*
   $$\left\{(u, u', \dots, u^{(n)}) \in \mathbb{R}^{n+1} : u + \sum_{k=1}^n \frac{h^k}{k!}\,u^{(k)} = u_*\right\} \tag{2.9}$$
   *with the unconstrained $3n$-dimensional jet fiber $\mathbb{R}^{3n}$ of $(s^{(k)}, a^{(k)}, b^{(k)})_{k=1}^n$ at fixed $(s, a, b) = (s_*, a_*, b_*)$! Intersecting further with a fixed base point $z = (s_*, u, r, a_*, b_*) \in \mathcal{H}_4$ cuts out the $(4n - 1)$-dimensional linear hyperplane $\sum_{k=1}^n \frac{h^k}{k!} u^{(k)} = u_* - u$ inside $J^n_z\mathcal{H}_4$. (On the 8D $n$-osculating space $\mathcal{H}_4(\mathbb{D}_{(n)})$, the fiber over $z_*$ has exact dimension $4$, cut out by $u + \frac{h^n}{n!} u^{(n)} = u_*$.)*

3. **(Singular / Blowup Walls & Exact Critical Step-Size Horizon $h_{\mathrm{crit}}(\tilde{z})$; `[PROVED]` + Check `II.03b`):**
   - **Box–Cox slice ($s = -1$):** *Away from $(a - 1)(b - 1) = 0$, $\mathcal{R}_n^{(h)}$ is **globally smooth for ALL $h \in \mathbb{R}$** ($h_{\mathrm{crit}} = +\infty$, ZERO poles!).*
   - **Construction A slice ($s = +1$):** *For $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ with $u \in (f_-(a, b), f_+(a, b))$, $\mathcal{R}_n^{(h)}(\tilde{z})$ remains smooth until $u_n(h)$ hits one of the two Lambert-$W$ pole walls $f_\pm(a, b)$ (strictly before hitting the zero wall $u_n(h) = 0$, since $0 < f_- < u < f_+$). The exact real **critical step-size horizon** is*
     $$h_{\mathrm{crit}}(\tilde{z}) := \min\!\Bigl\{|h| : h \in \mathbb{R},\; u_n(h) \in \{f_-(a, b),\; f_+(a, b)\}\Bigr\}. \tag{2.10}$$
     *On the pure $n$-th derivative ($n$-osculating) lift $u_{(n)}(h) = u + \frac{h^n}{n!} u^{(n)}$ ($u^{(n)} \neq 0$), $h_{\mathrm{crit}}$ exhibits an exact **odd vs. even $n$ parity dichotomy**:*
     $$\boxed{\;h_{\mathrm{crit}}^{\mathrm{osc}}(\tilde{z}) = \begin{cases} \left(\dfrac{n!}{|u^{(n)}|}\,\min\!\bigl(f_+(a, b) - u,\; u - f_-(a, b)\bigr)\right)^{\!1/n}, & n \text{ odd (two-sided hit)}, \\[12pt] \left(\dfrac{n!\,(f_+(a, b) - u)}{u^{(n)}}\right)^{\!1/n}, & n \text{ even},\; u^{(n)} > 0, \\[12pt] \left(\dfrac{n!\,(u - f_-(a, b))}{|u^{(n)}|}\right)^{\!1/n}, & n \text{ even},\; u^{(n)} < 0.\end{cases}\;} \tag{2.11}$$
     *(On $\mathcal{L}_1 = \{a + b = ab\}$, both numerator and denominator of (2.6) degenerate simultaneously at $u = a + b$, forming the stationary degeneracy wall.)*

4. **(Exact Logarithm-Free Rational $h$-Expansion via Derivative Transport; `[PROVED]` + `[PROVED (computer-assisted)]` + Checks `II.02, II.03a`):**
   *At $s = +1$, define the logarithm-free rational transport factor (inverting [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) Thm. IV.1 eq. (4.4)) and its rational derivation $D_u$:*
   $$\lambda(u, r, a, b) := R'_{a, b}(u) = -\frac{(r - 1)\bigl((2 - r)u + (r - 1)\bigr)}{u(a + b - u)} = -\frac{(r - 1)\,\Phi'_{1, r - 1}(u)}{a + b - u}, \qquad D_u := \partial_u + \lambda\,\partial_r. \tag{2.12}$$
   *Then **EVERY** higher derivative $R_{a, b}^{(m)}(u) = D_u^{m-1}(\lambda) \in \mathbb{Q}(u, r, a, b)$ ($m \ge 1$) is **PURELY RATIONAL (100% logarithm-free!)** in $(u, r, a, b)$; in particular, the second derivative admits the exact compact closed form (Check `II.02`):*
   $$\boxed{\;R''_{a, b}(u) = D_u(\lambda) = \frac{(r - 1)^2\Bigl[(a + b - u) - 2(u - 1)\bigl((2 - r)u + (r - 1)\bigr)\Bigr]}{u^2\,(a + b - u)^2} = \frac{(r - 1)^2\bigl[(a + b - u) - 2u(u - 1)\Phi'_{1, r - 1}(u)\bigr]}{u^2\,(a + b - u)^2}.\;} \tag{2.13}$$
   *Consequently, the exact Taylor expansion $r_{\mathrm{eff}}^{(+1)}(h) = r + \sum_{k=1}^n c_k(\tilde{z}) h^k + O(h^{n+1})$ has purely rational coefficients in $(u, r, a, b; u', \dots, u^{(k)})$:*
   $$c_1 = \lambda\,u', \qquad c_2 = \frac{1}{2}\Bigl(\lambda\,u'' + D_u(\lambda)\,(u')^2\Bigr), \qquad c_3 = \frac{1}{6}\Bigl(\lambda\,u''' + 3 D_u(\lambda)\,u' u'' + D_u^2(\lambda)\,(u')^3\Bigr), \tag{2.14}$$
   *and on an $n$-osculating curve ($u' = \dots = u^{(n-1)} = 0$), all intermediate nonlinear terms collapse identically:*
   $$r_{\mathrm{eff}}^{\mathrm{osc}}(h) = r + \frac{\lambda(u, r, a, b)}{n!}\,u^{(n)}\,h^n + \frac{D_u(\lambda)}{2\,(n!)^2}\,\bigl(u^{(n)}\bigr)^2\,h^{2n} + O(h^{3n}). \tag{2.15}$$

*Proof.*
(1)–(2) On $\iota(\mathcal{H}_4)$, $u_n(h) = u$ and $G_1(s, u, r, a, b) = 0$ uniquely forces $r_{\mathrm{eff}}(h) = r$ off $\mathcal{L}_1$ (Check `II.01`). Off $\mathcal{L}_1$, $\partial_r G_1 \neq 0$ allows solving $G_1(\tilde{z}) = 0 \bmod \varepsilon^{n+1}$ uniquely for $\tilde{r}$ in terms of $(\tilde{s}, \tilde{u}, \tilde{a}, \tilde{b})$, providing the local $4(n+1)$-dimensional chart in which $\mathcal{R}_n^{(h)}(\tilde{z}) = z_* \iff s = s_*, a = a_*, b = b_*, u_n(h) = u_*$, giving (2.9) directly.
(3) By [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.1, the real zeros of $D_{a,b}(y)$ are precisely $0 < f_-(a, b) < 1 < f_+(a, b) < \infty$. For $u_{(n)}(h) = u + \frac{h^n}{n!} u^{(n)}$, when $n$ is odd $\frac{h^n}{n!} u^{(n)}$ sweeps all of $\mathbb{R}$ symmetrically as $h \in \mathbb{R}$, hitting whichever of $f_\pm$ is closer to $u$; when $n$ is even, $h^n \ge 0$ restricts $u_{(n)}(h)$ to $[u, \infty)$ if $u^{(n)} > 0$ (hitting only $f_+$) or $(-\infty, u]$ if $u^{(n)} < 0$ (hitting only $f_-$), proving (2.11).
(4) Differentiating $r = R_{a, b}(u)$ along $\mathcal{H}_4$ gives $\frac{dr}{du} = R'_{a,b}(u) = \lambda(u, r, a, b)$ by [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) eq. (4.4). By the chain rule, $\frac{d}{du} Q(u, R_{a,b}(u)) = (\partial_u + \lambda\,\partial_r) Q = D_u Q$; since $\lambda \in \mathbb{Q}(u, r, a, b)$, induction yields $R_{a,b}^{(m)}(u) = D_u^{m-1}(\lambda) \in \mathbb{Q}(u, r, a, b)$ for every $m \ge 1$. Explicit rational simplification gives (2.13) (certified symbolically against direct differentiation of $R_{a,b}(u)$ modulo $G_1^{(+1)} = 0$ through $m = 3$ in Check `II.02`), and Faà di Bruno composition with $u_n(h)$ yields (2.14)–(2.15). $\blacksquare$

*(60-dps numerical witness in Checks `II.03a–b`, base $(a, b) = (4, \frac{1}{6})$, $f_- = 0.01044442\dots$, $f_+ = 6.43367818\dots$, $r = 1.45$, $u = 2.94985060\dots$):*
- Logarithm-free coefficients $c_1, c_2, c_3$ for $\tilde{u} = u + 0.7h - \frac{0.3}{2}h^2 + \frac{0.5}{6}h^3$ match complex Cauchy derivatives to **$6.42 \times 10^{-61}$**, **$1.28 \times 10^{-59}$**, and **$6.53 \times 10^{-59}$**!
- Exact odd/even $n$-osculating horizons at $|u^{(n)}| = 2$ (where $u - f_- = 2.9394 < 3.4838 = f_+ - u$):
  - $n = 1$: $h_{\mathrm{crit}} = 1.46970309094$ (hits $f_-$ on negative $h$);
  - $n = 2$, $u'' = +2$: $h_{\mathrm{crit}} = 1.86650142830$ (forced to hit $f_+$ even though $f_-$ is closer!);
  - $n = 2$, $u'' = -2$: $h_{\mathrm{crit}} = 1.71446965032$ (hits $f_-$);
  - $n = 3$, $u''' = +2$: $h_{\mathrm{crit}} = 2.06598399447$ (hits $f_-$ on negative $h$);
  with $\max |D_{a,b}(u_{(n)}(h_{\mathrm{crit}}))| = \mathbf{3.92 \times 10^{-59}}$ and pole blowup $|r_{\mathrm{eff}}(h_{\mathrm{crit}} - 10^{-12})| = \mathbf{7.191 \times 10^{11}}$!

---

### II.3 Map 2 — The Taylor-Resummation Retraction $\mathcal{E}_h$ & Exact Jet-Commutation Defect $\delta_n(h)$

Instead of freezing $(s, a, b)$ and absorbing derivatives into $r_{\mathrm{eff}}$, **Map 2** evaluates all four independent coordinate jets polynomially at step $h$ and re-projects onto $\mathcal{H}_4$:
$$\mathcal{E}_h(\tilde{z}) := \Bigl(\tilde{s}(h),\;\; \hat{u}(h),\;\; \tilde{r}(h),\;\; \tilde{a}(h),\;\; \tilde{b}(h)\Bigr) \in \mathcal{H}_4, \qquad \hat{u}(h) := A_{\tilde{s}(h),\, \tilde{r}(h) - 1}\bigl(\tilde{a}(h),\, \tilde{b}(h)\bigr), \tag{2.16}$$
where $\tilde{x}(h) = \sum_{k=0}^n \frac{h^k}{k!} x^{(k)}$ for $x \in \{s, r, a, b\}$. Comparing the exact hypersurface output $\hat{u}(h)$ with the naive polynomial resummation $u_n(h) = \sum_{k=0}^n \frac{h^k}{k!} u^{(k)}$ defines the **jet-commutation defect**:
$$\delta_n(h) := \hat{u}(h) - u_n(h). \tag{2.17}$$
Remarkably, the leading defect of $\mathcal{E}_h$ is controlled **identically** by Theorem I.1's $(n + 1)$-th order Faà di Bruno obstruction $\mathcal{B}_{n+1}$!

**Theorem II.3 (Exact $O(h^{n+1})$ jet-commutation defect theorem, exact vanishing criteria & analytic projective limit $n \to \infty$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 56–60 dps, Checks `II.04–II.05`).**
*Let $\tilde{z} = (\tilde{s}, \tilde{u}, \tilde{r}, \tilde{a}, \tilde{b}) \in J^n\mathcal{H}_4$ ($n \ge 1$).*

1. **(Exact Leading $O(h^{n+1})$ Jet-Commutation Defect Law; `[PROVED]` + Check `II.04`):**
   *For all sufficiently small $h$, $\hat{u}(h)$ agrees with $u_n(h)$ through order $h^n$, and the leading defect coefficient is given in exact closed form by the $(n + 1)$-th order Faà di Bruno curvature obstruction $\mathcal{B}_{n+1}$ of Theorem I.1:*
   $$\boxed{\;\delta_n(h) = \hat{u}(h) - u_n(h) = -\frac{\mathcal{B}_{n+1}\bigl(z;\, z', \dots, z^{(n)}\bigr)}{(n + 1)!\,\Phi'_{s, r - 1}(u)}\,h^{n+1} + O\bigl(h^{n+2}\bigr).\;} \tag{2.18}$$
   *In particular, for $n = 1$ and $n = 2$, the explicit leading coefficients are $-\frac{\mathcal{B}_2}{2\,\Phi'_{s, r-1}(u)}$ and $-\frac{\mathcal{B}_3}{6\,\Phi'_{s, r-1}(u)}$ using (1.9)–(1.10) directly!*

2. **(Exact Vanishing Criteria $\delta_n(h) \equiv 0$; `[PROVED]` + Checks `II.04–II.05`):**
   - **Box–Cox Picard slice ($s = -1$, fixed $s$):** *Since $\hat{u}(h) = (\tilde{a}(h) + \tilde{b}(h) - 1) + (\tilde{r}(h) - 1)(\tilde{a}(h) - 1)(\tilde{b}(h) - 1)$ is a polynomial in $h$,*
     $$\deg(\tilde{r}) + \deg(\tilde{a}) + \deg(\tilde{b}) \le n \quad\Longrightarrow\quad \delta_n(h) \equiv 0 \;\; (\forall h \in \mathbb{R}). \tag{2.19}$$
     *In particular, whenever $(\tilde{a}, \tilde{b})$ are constant ($\tilde{a}' = \tilde{b}' = 0$) and $\tilde{r}$ is **ANY** polynomial jet of degree $\le n$, $\delta_n(h) \equiv 0$ identically!*
   - **Construction A slice ($s = +1$, fixed $s$, interior Strip 1 $r_0 \in (1, 2)$):**
     - *If $(\tilde{a}(h), \tilde{b}(h)) \equiv (a_0, b_0) \in \mathcal{L}_1$ is constant on the stationary locus ($a_0 + b_0 = a_0 b_0$), then $\hat{u}(h) \equiv a_0 + b_0 \equiv u_n(h)$ for **every** polynomial $\tilde{r}(h)$, so $\delta_n(h) \equiv 0$ identically.*
     - *Off $\mathcal{L}_1$, at constant $(a_0, b_0) \notin \mathcal{L}_1$ and $r_0 \in (1, 2)$, because $r \mapsto A_{1, r-1}(a_0, b_0)$ is **transcendental** ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. I.1(1)), $\delta_n(h) \equiv 0$ **if and only if** $\tilde{r}$ is constant! (On the integer boundary rungs, $\delta_n \equiv 0$ holds identically on $r \equiv 1$ ($u = a + b$) and whenever $\deg\tilde{a} + \deg\tilde{b} \le n$ on $r \equiv 2$ ($u = ab$).)*

3. **(Projective Limit $n \to \infty$ on $J^\infty\mathcal{H}_4$; `[PROVED]` + Check `II.05`):**
   *If $\tilde{z} \in J^\infty\mathcal{H}_4$ is a **convergent analytic jet** whose coordinate series $\tilde{s}(h), \tilde{r}(h), \tilde{a}(h), \tilde{b}(h)$ converge on $|h| < R_0$ and stay inside the analyticity domain of $A_{s, r-1}(a, b)$ (strictly inside the Lambert-$W$ pinch radius $R_{\mathrm{pinch}}$ of [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. IV.1), then $\hat{u}(h)$ is real-analytic on $|h| < R_{\mathrm{conv}} := \min(R_0, R_{\mathrm{pinch}})$ and equals its own convergent Taylor series $u_\infty(h)$, giving exact projective-limit commutation:*
   $$\delta_\infty(h) := \lim_{n \to \infty} \delta_n(h) \equiv 0 \qquad \bigl(\forall\,|h| < R_{\mathrm{conv}}\bigr). \tag{2.20}$$
   *(Conversely, for a merely formal non-analytic $C^\infty$ jet in $J^\infty\mathcal{H}_4$, $u_n(h)$ need not converge as $n \to \infty$ by Borel's lemma.)*

*Proof.*
(1) Since $G_1(\tilde{s}(t), \hat{u}(t), \tilde{r}(t), \tilde{a}(t), \tilde{b}(t)) \equiv 0$ identically near $t = 0$ and $\tilde{z} \in J^n\mathcal{H}_4$, uniqueness of the lower-triangular system (1.3) forces $\hat{u}^{(k)}(0) = u^{(k)}$ for $0 \le k \le n$, whence $\delta_n(h) = \frac{\hat{u}^{(n+1)}(0)}{(n+1)!} h^{n+1} + O(h^{n+2})$. Differentiating $G_1 = 0$ $(n + 1)$ times at $t = 0$ via (1.5) and observing that the degree-$\le n$ polynomials $\tilde{s}(t), \tilde{r}(t), \tilde{a}(t), \tilde{b}(t)$ satisfy $\tilde{s}^{(n+1)}(0) = \tilde{r}^{(n+1)}(0) = \tilde{a}^{(n+1)}(0) = \tilde{b}^{(n+1)}(0) = 0$ yields
$$\Phi'_{s, r - 1}(u)\,\hat{u}^{(n+1)}(0) + \mathcal{B}_{n+1}\bigl(z;\, z', \dots, z^{(n)}\bigr) = 0,$$
proving (2.18) (certified symbolically for $n = 1, 2, 3, 4$ in Check `II.04`).
(2)–(3) Follow immediately from polynomial degree counting in $A_{-1, \tilde{r}-1}^{\mathrm{BC}}(\tilde{a}, \tilde{b})$, transcendence of $A_{1, q}$ off $\mathcal{L}_1$, and analytic Taylor convergence inside $R_{\mathrm{conv}}$. $\blacksquare$

#### 60-Digit Verification of $\delta_n(h)$ for $n = 1, 2, 3, 4$ and Projective Limit $n \to \infty$ (`[NUMERICAL]`, Check `II.05`)

On the generic 3-channel $s = +1$ jet $\tilde{r} = 1.35 + 0.4h - \frac{0.25}{2}h^2 + \frac{0.15}{6}h^3 + \frac{0.08}{24}h^4$, $\tilde{a} = 2.5 + 0.3h + \frac{0.1}{2}h^2 - \frac{0.08}{6}h^3 + \frac{0.04}{24}h^4$, $\tilde{b} = 0.7 - 0.12h + \frac{0.09}{2}h^2 + \frac{0.05}{6}h^3 - \frac{0.03}{24}h^4$:

| Jet Order $n$ | Exact Leading Defect Coeff $c_{n+1} = -\frac{\mathcal{B}_{n+1}}{(n+1)!\Phi'(u)}$ | 60-dps Match to $\frac{\hat{u}^{(n+1)}(0)}{(n+1)!}$ | Probe Ratio $\frac{\delta_n(10^{-8})}{c_{n+1} \cdot 10^{-8(n+1)}}$ |
|---|---|---|---|
| **$n = 1$** ($O(h^2)$) | $-0.224431828052$ | **$9.548 \times 10^{-60}$** | $1 + O(10^{-8})$ |
| **$n = 2$** ($O(h^3)$) | $+0.064008531036$ | **$2.622 \times 10^{-58}$** | $1 + O(10^{-8})$ |
| **$n = 3$** ($O(h^4)$) | $+0.011496424881$ | **$2.074 \times 10^{-57}$** | $1 + O(10^{-8})$ |
| **$n = 4$** ($O(h^5)$) | $-0.007419393974$ | **$1.113 \times 10^{-56}$** | $1 + O(10^{-8})$ |

*(Also certified in Check `II.05`: exact vanishing $|\delta_4(0.1)| < 10^{-58}$ on $\mathcal{L}_1$ $(2, 2)$ and on $s = -1$ Box–Cox at constant $(a, b)$; full 4-channel varying $(s, r, a, b)$ at $s = 0.3$ confirms exact $O(h^2)$ scaling ratio `4.000000000`; and projective limit on $r(t) = 1.4 + 0.15\sin t$ at $h = 0.25$ decays geometrically across $n = 2 \to 4 \to 8 \to 16 \to 32$: $3.471 \times 10^{-5} \to 9.469 \times 10^{-7} \to 1.248 \times 10^{-10} \to 4.312 \times 10^{-19} \to \mathbf{1.380 \times 10^{-35}}$!)*

---

## Part III — Dynamical Structure, Composition Cocycle, Contact Pullback & Continuous Fractional-$n$ ($D^\nu$) Interpolation

### III.1 Exact Composition Cocycle, Non-Abelian Commutator & Renormalization Fixed Points of $\mathcal{R}_n^{(h)}$

To compose $\mathcal{R}_n^{(h)}$ dynamically as a self-map on jet space, hold the base parameters $(s, a, b)$ fixed and lift $\mathcal{R}_n^{(h)}$ to the **rank-transport flow** $\Phi_n^{(h)} : J^n\mathcal{H}_4\big|_{s, a, b} \to J^n\mathcal{H}_4\big|_{s, a, b}$, which advances the base rank via $\mathcal{R}_n^{(h)}$ while transporting the rank jet $(r', \dots, r^{(n)})$:
- At $n = 1$ (and on the $n$-osculating fiber $\mathcal{H}_4(\mathbb{D}_{(n)})$ with $(r, r^{(n)})$):
  $$\Phi_1^{(h)}(r, r') := \Bigl(R_{a, b}\bigl(F_{a, b}(r) + h\,F'_{a, b}(r)\,r'\bigr),\;\; r'\Bigr), \qquad \Phi_{(n)}^{(h)}(r, r^{(n)}) := \Bigl(R_{a, b}\bigl(F_{a, b}(r) + \tfrac{h^n}{n!}\,F'_{a, b}(r)\,r^{(n)}\bigr),\;\; r^{(n)}\Bigr). \tag{3.1}$$
- At general $n \ge 1$ with jet-shifted rank transport $\widetilde{\Phi}_n^{(h)}$: advance $r \mapsto R_{a, b}(u_n(h))$ and translate the rank-jet $r^{(j)} \mapsto \sum_{k=j}^n \frac{h^{k-j}}{(k-j)!} r^{(k)}$.

Comparing $\Phi_1^{(h_1)} \circ \Phi_1^{(h_2)}$ against $\Phi_1^{(h_1 + h_2)}$ and $\Phi_1^{(h_2)} \circ \Phi_1^{(h_1)}$ reveals a striking curvature-driven dichotomy between $s = -1$ Box–Cox and $s = +1$ Construction A!

**Theorem III.1 (Exact semigroup closure at $s = -1$, $O(h_1 h_2)$ curvature cocycle & $O(h_1 h_2(h_1 - h_2))$ non-abelian commutator at $s = +1$, Lie–Trotter renormalization law & zero-cocycle inflection wall; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 60 dps, Check `III.01`).**
*Fix a regular base $(a, b)$ off the stationary locus and let $F(r) := A_{s, r-1}(a, b)$ with inverse $R = F^{-1}$ and rank-space Arrow–Pratt curvature $\kappa_F(r) := \frac{F''(r)}{F'(r)} = -R''(F(r))\,(F'(r))^2$.*

1. **(Exact Abelian Semigroup Closure at $s = -1$ Box–Cox; `[PROVED]`):**
   *At $s = -1$ Box–Cox, $F(r) = (a + b - 1) + (r - 1)(a - 1)(b - 1)$ has constant slope $F'(r) \equiv (a - 1)(b - 1)$ and $\kappa_F(r) \equiv 0$. Consequently, $\Phi_1^{(h)}(r, r') = (r + h r', r')$ and $\widetilde{\Phi}_n^{(h)}$ satisfy **EXACT ABELIAN SEMIGROUP CLOSURE** for ALL $n \ge 1$ and ALL $h_1, h_2 \in \mathbb{R}$:*
   $$\Phi_1^{(h_1)} \circ \Phi_1^{(h_2)} = \Phi_1^{(h_1 + h_2)}, \qquad \widetilde{\Phi}_n^{(h_1)} \circ \widetilde{\Phi}_n^{(h_2)} = \widetilde{\Phi}_n^{(h_1 + h_2)}. \tag{3.2}$$
   *(Likewise, on $J^n\mathcal{H}_4\big|_{s, a, b}$, pure $u$-jet polynomial translation $\tilde{u}(\varepsilon) \mapsto u_n(h + \varepsilon)$ followed by $R_{a, b}$ is abelian for all $s$, because polynomial shift on degree $\le n$ suffers zero truncation loss!)*

2. **(Exact $O(h_1 h_2)$ Semigroup Cocycle & $O(h_1 h_2(h_1 - h_2))$ Non-Abelian Commutator at $s = +1$; `[PROVED]` + Check `III.01a`):**
   *At $s = +1$ Construction A (or any nonlinear slice with $F'' \neq 0$), the rank-transport flow $\Phi_1^{(h)}$ fails semigroup closure at exact order $O(h_1 h_2)$ AND fails commutativity at exact order $O(h_1 h_2(h_1 - h_2))$:*
   $$\boxed{\;\Bigl(\Phi_1^{(h_1)} \circ \Phi_1^{(h_2)} - \Phi_1^{(h_1 + h_2)}\Bigr)_r = +\frac{F''(r)}{F'(r)}\,(r')^2\,h_1 h_2 + O\bigl(|h|^3\bigr),\;} \tag{3.3}$$
   $$\boxed{\;\Bigl(\Phi_1^{(h_1)} \circ \Phi_1^{(h_2)} - \Phi_1^{(h_2)} \circ \Phi_1^{(h_1)}\Bigr)_r = -\frac{1}{2}\,\frac{d}{dr}\!\left(\frac{F''(r)}{F'(r)}\right)\,(r')^3\,h_1 h_2(h_1 - h_2) + O\bigl(|h|^4\bigr).\;} \tag{3.4}$$
   *Identically, on the pure $n$-th derivative ($n$-osculating) lift $\Phi_{(n)}^{(h)}$, the additive-$h^n$ semigroup cocycle has the exact universal coefficient $+\frac{F''(r)}{F'(r)}(r^{(n)})^2 \frac{h_1^n h_2^n}{(n!)^2} + O(|h|^{3n})$.*

3. **(Exact Lie–Trotter $N$-Step Renormalization Law & Fixed / Zero-Cocycle Loci; `[PROVED]` + Check `III.01b`):**
   - **Lie–Trotter Renormalization Limit:** *Iterating $N$ infinitesimal steps of size $h/N$ eliminates the cocycle defect at exact $O(1/N)$ rate, converging to the exact linear rank translation $r + h r'$ with **exact closed-form $O(1/N)$ leading coefficient**:*
     $$\boxed{\;\Bigl(\bigl(\Phi_1^{(h/N)}\bigr)^{\circ N}(r, r')\Bigr)_r = (r + h r') - \frac{h\,r'}{2N}\,\ln\!\left(\frac{F'_{a, b}(r + h r')}{F'_{a, b}(r)}\right) + O\bigl(N^{-2}\bigr).\;} \tag{3.5}$$
   - **Fixed Manifolds & Exact Zero-Cocycle Inflection Wall:** *The fixed loci of $\Phi_n^{(h)}$ are the 4D zero-jet section $\iota(\mathcal{H}_4) = \{r' = \dots = r^{(n)} = 0\}$ and the stationary degeneracy wall $\mathcal{L}_1$. Off $\mathcal{L}_1$, the leading $O(h_1 h_2)$ cocycle (3.3) vanishes identically along the **exact algebraic zero-cocycle inflection wall** $F''(r) = 0 \iff R''_{a, b}(u) = 0$ (from (2.13)):*
     $$\boxed{\;a + b - u = 2\,u(u - 1)\,\Phi'_{1, r - 1}(u) = 2(u - 1)\bigl((2 - r)u + (r - 1)\bigr),\;} \tag{3.6}$$
     *where $\Phi_1^{(h)}$ is locally $O(|h|^3)$-abelian!*

*Proof.*
(1) Immediate from $R^{(-1,\mathrm{BC})}(F^{(-1,\mathrm{BC})}(r) + h (a-1)(b-1) r') = r + h r'$.
(2) Differentiating $R(F(r)) = r$ twice and thrice gives $R'(F) = 1/F'$, $R''(F) = -F''/(F')^3$, and $R'''(F) = (3(F'')^2 - F'F''')/(F')^5$. Expanding one step gives
$$r_1(r, h) := R\bigl(F(r) + h F'(r) r'\bigr) = r + h r' - \frac{1}{2}\kappa_F(r)(r')^2 h^2 + \frac{1}{6}\mu(r)(r')^3 h^3 + O(h^4)$$
(with $\kappa_F = F''/F'$ and $\mu = R'''(F)(F')^3$). Composing $r_1(r_1(r, h_2), h_1)$ and expanding to degree $3$ in $(h_1, h_2)$ yields:
- $h_1 h_2$-coefficient of $r_{\mathrm{comp}} - r_{\mathrm{dir}}$: $0 - (-\kappa_F (r')^2) = +\kappa_F(r)(r')^2$, proving (3.3);
- $h_1^2 h_2$-coefficient of $r_{\mathrm{comp}}(h_1, h_2)$: $-\frac{1}{2}\kappa'_F(r)(r')^3$; subtracting $(h_1 \leftrightarrow h_2)$ cancels all symmetric terms and proves (3.4) (both certified symbolically in Check `III.01a`).
(3) Each step of size $\Delta h = h/N$ incurs local error $-\frac{1}{2}\kappa_F(r_k)(r')^2 \Delta h^2 + O(\Delta h^3)$ along $r_k = r + \frac{k}{N} h r' + O(N^{-1})$. Summing $k = 0, \dots, N - 1$ gives the Riemann sum
$$-\frac{h^2 (r')^2}{2N}\int_0^1 \frac{F''(r + \theta h r')}{F'(r + \theta h r')}\,d\theta + O(N^{-2}) = -\frac{h r'}{2N}\ln\frac{F'(r + h r')}{F'(r)} + O(N^{-2}),$$
proving (3.5). Finally, $F''(r) = 0 \iff R''_{a,b}(u) = 0$ immediately yields (3.6) from (2.13). $\blacksquare$

*(60-dps verification in Check `III.01b`, base $(a, b) = (4, \frac{1}{6})$, $r = 1.45, r' = 0.6$):*
- At $h_1 = 10^{-7}, h_2 = 2\times 10^{-7}$: cocycle ratio $= \mathbf{0.99999964}$ and non-abelian commutator ratio $= \mathbf{1.0000003}$!
- Lie–Trotter $N$-step renormalization ratio at $h = 0.2$ across $N = 100 \to 400 \to 1600$: **$0.9995984 \to 0.9998998 \to 0.9999750$** (matching exact $-\frac{h r'}{2}\ln\frac{F'(r+hr')}{F'(r)} = -0.0101208043658$ at exact $O(1/N)$ rate)!
- Exact zero-cocycle inflection point solving (3.6): **$r_* = 1.68604456590528$**, $u_* = 1.88982962492866$ ($|F''(r_*)| < 10^{-50}$), where the $O(h_1 h_2)$ cocycle drops from $O(10^{-14})$ straight to **$5.75 \times 10^{-21}$** ($O(|h|^3)$)!

---

### III.2 Pullback of the Intrinsic 5D Contact Form $\alpha_5^{(1)}$ Under $\mathcal{R}_n^{(h)}$ & Exact Contact-Preserving Sublocus

On the rational 5D ambient space $\mathcal{M}_5^{\mathrm{amb}} = \{(s, u, r, a, b)\}$ ($q = r - 1 \in (0, 1)$, $u, a, b > 0$), recall from [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Thm. IV.2(2) the **intrinsic 5D vertical Strip-1 contact 1-form**:
$$\alpha_5^{(1)} := \Phi'_{s, r - 1}(u)\,du - \Phi'_{s, r - 1}(a)\,da - \Phi'_{s, r - 1}(b)\,db, \tag{3.7}$$
with Atiyah–Cartan connection components $\mathcal{A}_s(s, q, x) = \partial_s\ln\Phi'_{s, q}(x) = \frac{D_{\mathrm{KL}}(\mathrm{Bern}(p_{s,q}(x^{-1}))\,\|\,\mathrm{Bern}(q))}{s^2}$ and $\mathcal{A}_q(s, q, x) = \partial_q\ln\Phi'_{s, q}(x) = \frac{x^{-s} - 1}{s((1-q) + q x^{-s})}$.

Pulling back $\alpha_5^{(1)}$ along rank-absorption reveals an essential geometric dichotomy between the **on-shell map** $\mathcal{R}_n^{(h)} : J^n\mathcal{M}_5^{\mathrm{amb}} \to \mathcal{H}_4 \subset \mathcal{M}_5^{\mathrm{amb}}$ (whose image lies strictly inside 4D $\mathcal{H}_4$) and its **off-shell ambient rank-5 lift** $\widehat{\mathcal{R}}_n^{(h)} : J^n\mathcal{M}_5^{\mathrm{amb}} \to \mathcal{M}_5^{\mathrm{amb}}$!

**Theorem III.2 (Rational 5D contact volume, on-shell `[NULL]` rank-drop theorem, off-shell ambient lift Jacobian & exact shifted Martinet / fold degeneration walls; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 60 dps, Check `III.02`).**

1. **(Rational 5D Contact Volume & Martinet Locus; `[PROVED]` + Check `III.02a`):**
   *On rational $\mathcal{M}_5^{\mathrm{amb}}$,*
   $$\alpha_5^{(1)} \wedge \bigl(d\alpha_5^{(1)}\bigr)^2 = -2\,\mathcal{J}(s, r - 1;\, u, a, b)\,\Phi'_{s, r-1}(u)\Phi'_{s, r-1}(a)\Phi'_{s, r-1}(b)\,ds \wedge dr \wedge du \wedge da \wedge db, \tag{3.8}$$
   *where $\mathcal{J}(s, q; u, a, b) := \det\begin{pmatrix} 1 & 1 & 1 \\ \mathcal{A}_s(u) & \mathcal{A}_s(a) & \mathcal{A}_s(b) \\ \mathcal{A}_q(u) & \mathcal{A}_q(a) & \mathcal{A}_q(b) \end{pmatrix}$. By strict convexity $\frac{d^2\mathcal{A}_s}{d\mathcal{A}_q^2} > 0$ on $w = x^{-1} > 0$ ([`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Thm. IV.2(2)), the exact rational Martinet degeneracy wall is*
   $$\Sigma_{\mathrm{Martinet}}^{(1)} = \{\mathcal{J} = 0\} = \{u = a\} \cup \{u = b\} \cup \{a = b\}. \tag{3.9}$$

2. **(Sharp On-Shell Rank-Drop Obstruction & Exact Class-3 / Legendrian Pullback; `[PROVED]` + `[NULL]` + Check `III.02b`):**
   *Consider the on-shell rank-absorption map $\mathcal{R}_n^{(h)} : J^n\mathcal{M}_5^{\mathrm{amb}} \to \mathcal{H}_4 \subset \mathcal{M}_5^{\mathrm{amb}}$, $\tilde{z} \mapsto \bigl(s,\, U,\, R,\, a,\, b\bigr)$ with $U := u_n(h)$ and $R := r_{\mathrm{eff}}(s, U, a, b)$ solving $G_1(s, U, R, a, b) = 0$.*
   - **Exact closed-form pullback:** *Because $dG_1 = \alpha_5^{(1)} - \Delta_q^{(1)}\Phi\,dR - \Delta_s^{(1)}\Phi\,ds$ vanishes identically on $\mathcal{H}_4$ (where $\Delta_\alpha^{(1)}\Phi := \partial_\alpha\Phi(a) + \partial_\alpha\Phi(b) - \partial_\alpha\Phi(U)$),*
     $$\boxed{\;\beta := \bigl(\mathcal{R}_n^{(h)}\bigr)^*\alpha_5^{(1)} = \Delta_q^{(1)}\Phi\bigl(s, R, U, a, b\bigr)\,dR + \Delta_s^{(1)}\Phi\bigl(s, R, U, a, b\bigr)\,ds.\;} \tag{3.10}$$
   - **Sharp `[NULL]` 5-form vanishing (contact rank drop):** *Because $\mathcal{R}_n^{(h)}$ factors through the 4D hypersurface $\mathcal{H}_4$ (and algebraically $\beta$ lies inside $\operatorname{span}\{ds, dR\}$),*
     $$\beta \wedge (d\beta)^2 \equiv 0 \qquad \text{identically everywhere on } J^n\mathcal{M}_5^{\mathrm{amb}}! \tag{3.11}$$
   - **Exact Class-3 Pfaffian & Legendrian Subloci:** *On $\mathcal{H}_4$ (coordinates $(s, R, a, b)$), the 3-form $\beta \wedge d\beta = \bigl(\Delta_q^{(1)}\Phi\,d(\Delta_s^{(1)}\Phi) - \Delta_s^{(1)}\Phi\,d(\Delta_q^{(1)}\Phi)\bigr)\wedge ds \wedge dR$ is generically nonzero (giving a maximal **class-3** even-contact Pfaffian structure on 4D $\mathcal{H}_4$); $\beta$ vanishes identically (Legendrian subloci) on every fixed-$(s, R)$ slice (including the $4n$-dimensional fibers of $\mathcal{R}_n^{(h)}$!) AND on every lifted fixed-$s$ stationary degeneracy locus $\widetilde{\mathcal{L}}_1$ (where $\Delta_q^{(1)}\Phi = 0$, $ds = 0$).*

3. **(Off-Shell Ambient Contact Lift $\widehat{\mathcal{R}}_n^{(h)}$, Exact Cancellation Jacobian & Shifted Martinet / Fold Walls; `[PROVED]` + `[PROVED (computer-assisted)]` + Checks `III.02c–d`):**
   *To preserve the 5th off-shell dimension of $\mathcal{M}_5^{\mathrm{amb}}$ while coinciding identically with $\mathcal{R}_n^{(h)}$ on $J^n\mathcal{H}_4$, define the **ambient off-shell rank-absorption lift** $\widehat{\mathcal{R}}_n^{(h)} : J^n\mathcal{M}_5^{\mathrm{amb}} \to \mathcal{M}_5^{\mathrm{amb}}$ by*
   $$\widehat{\mathcal{R}}_n^{(h)}(\tilde{z}) := \Bigl(s,\;\; u_n(h),\;\; r + r_{\mathrm{eff}}\bigl(s, u_n(h), a, b\bigr) - r_{\mathrm{eff}}\bigl(s, u, a, b\bigr),\;\; a,\;\; b\Bigr). \tag{3.12}$$
   *Restricting $\widehat{\mathcal{R}}_n^{(h)}$ to ANY smooth 5D jet section $\sigma : \mathcal{M}_5^{\mathrm{amb}} \to J^n\mathcal{M}_5^{\mathrm{amb}}$, $u^{(k)} = \phi_k(s, u, r, a, b)$ ($1 \le k \le n$), puts $F_\sigma := \widehat{\mathcal{R}}_n^{(h)} \circ \sigma : \mathcal{M}_5^{\mathrm{amb}} \to \mathcal{M}_5^{\mathrm{amb}}$ with $U = u + \sum_{k=1}^n \frac{h^k}{k!}\phi_k$ and $R = r + r_{\mathrm{eff}}(s, U, a, b) - r_{\mathrm{eff}}(s, u, a, b)$. Remarkably, the $R'(U)\,\partial_u U\,\partial_r U$ terms **cancel identically** in the $5\times 5$ Jacobian:*
   $$\boxed{\;\det\bigl(DF_\sigma\bigr) = \partial_u U + R'_{s; a, b}(u)\,\partial_r U = 1 + \sum_{k=1}^n \frac{h^k}{k!}\,X_{\mathcal{H}}(\phi_k), \qquad X_{\mathcal{H}} := \partial_u + R'_{s; a, b}(u)\,\partial_r,\;} \tag{3.13}$$
   *where $X_{\mathcal{H}}$ is the canonical tangent field along $\mathcal{H}_4$ at fixed $(s, a, b)$! Therefore the pulled-back 5D contact volume is*
   $$\boxed{\;F_\sigma^*\!\Bigl(\alpha_5^{(1)} \wedge (d\alpha_5^{(1)})^2\Bigr) = -2\,\Bigl(1 + \sum_{k=1}^n \frac{h^k}{k!}\,X_{\mathcal{H}}(\phi_k)\Bigr)\,\mathcal{J}\bigl(s, R - 1;\, U, a, b\bigr)\,\Phi'_{s, R-1}(U)\Phi'_{s, R-1}(a)\Phi'_{s, R-1}(b)\,vol_5.\;} \tag{3.14}$$
   *Consequently, $F_\sigma^*\alpha_5^{(1)}$ stays a **non-degenerate 5D contact form** if and only if the jet section avoids **precisely two codimension-1 walls**:*
   1. ***The Shifted Martinet Wall:*** $\mathcal{J}(s, R - 1; u_n(h), a, b) = 0 \iff u_n(h) = a$ OR $u_n(h) = b$ OR $a = b$ *(the resummed jet collides with an operand $a$ or $b$!)*;
   2. ***The Hypersurface Fold Wall:*** $1 + \sum_{k=1}^n \frac{h^k}{k!} X_{\mathcal{H}}(\phi_k) = 0$ *(which is **automatically avoided identically** for every constant-jet section $\phi_k \equiv \text{const}$, where $\det(DF_\sigma) \equiv 1$!).*

*Proof.*
(1) Full 120-permutation exterior evaluation of $\alpha_5^{(1)} \wedge (d\alpha_5^{(1)})^2$ using $d\omega(x) = (\mathcal{A}_s(x)ds + \mathcal{A}_q(x)dr)\wedge\omega(x)$ yields (3.8) identically (certified symbolically in Check `III.02a`).
(2) On $\mathcal{H}_4$, $dG_1 = 0$ yields (3.10); because every term of $d\beta$ contains $ds$ or $dR$, $(d\beta)^2$ is proportional to $ds \wedge dR$, so $\beta \wedge (d\beta)^2 \equiv 0$ identically (certified by 120-permutation exterior check in `III.02b`), while direct 3-form expansion gives $(\beta \wedge d\beta)_{s, r, a} = \Delta_q^{(1)}\Phi\,\partial_a(\Delta_s^{(1)}\Phi) - \Delta_s^{(1)}\Phi\,\partial_a(\Delta_q^{(1)}\Phi) \neq 0$ generically (`III.02b`).
(3) Since $S = s, A = a, B = b$, $\det(DF_\sigma)$ reduces to the $2 \times 2$ block
$$\frac{\partial(R, U)}{\partial(r, u)} = \det\!\begin{pmatrix} 1 + R'(U)\,\partial_r U & R'(U)\,\partial_u U - R'(u) \\ \partial_r U & \partial_u U \end{pmatrix} = \partial_u U + R'(u)\,\partial_r U = 1 + \sum_{k=1}^n \frac{h^k}{k!}\,X_{\mathcal{H}}(\phi_k)$$
(certified symbolically on the full $5 \times 5$ Jacobian in Check `III.02c`), and pulling back (3.8) by $F_\sigma$ multiplies by $\det(DF_\sigma)$ to yield (3.14). $\blacksquare$

*(60-dps witness in Check `III.02d`: at $s = 1$, $(a, b) = (4, \frac{1}{6})$, $r = 1.45$, $u = 2.94985060\dots$, constant-velocity section $u' \equiv 1$: at $h = 0$, $\mathcal{J}(0) = 0.180903 \neq 0$ (non-degenerate 5D contact); at the exact shifted Martinet collision $h_M = a - u = 1.05014940\dots$ where $u_1(h_M) = a = 4$, $|\mathcal{J}(h_M)| = \mathbf{0.0}$ identically!)*

---

### III.3 Continuous-$n$ Fractional-Derivative Extension $D^\nu$ ($\nu \in \mathbb{R}_{>0}$)

Can we replace the discrete integer derivative order $n \in \mathbb{Z}_{\ge 1}$ in the pure $n$-th derivative self-encoding map $\mathcal{R}_n^{(h)}$ by a **continuous real order $\nu \in (0, \infty)$**? Replacing $u^{(n)}$ and $n! = \Gamma(n + 1)$ with a fractional derivative $D^\nu u$ and $\Gamma(\nu + 1)$ defines the **continuous-order self-encoding map** $\mathcal{R}_\nu^{(h)}$:
$$\boxed{\;u_\nu(h) := u + \frac{h^\nu}{\Gamma(\nu + 1)}\,D^\nu u, \qquad r_{\mathrm{eff}}(\nu, h) := 1 + \frac{a + b - u_\nu(h)}{\bigl(a + b - u_\nu(h)\bigr) + \ln\!\bigl(u_\nu(h)/(ab)\bigr)}\;} \tag{3.15}$$
(and linearly $r_{\mathrm{eff}}^{(-1,\mathrm{BC})}(\nu, h) = r + \frac{h^\nu}{\Gamma(\nu + 1)(a - 1)(b - 1)} D^\nu u$ at $s = -1$ Box–Cox).

To make the $\nu$-regularity across integer orders $\nu = 1, 2, 3, \dots$ completely airtight, we separate the **Riemann–Liouville** operator ${}^{\mathrm{RL}} D_0^\nu$, the **Weyl** operator $D_{-\infty}^\nu$, and the **Caputo** operator ${}^C D_0^\nu$ (with $m := \lceil \nu \rceil \in \mathbb{Z}_{\ge 1}$):
$${}^{\mathrm{RL}} D_0^\nu f(t) := \frac{1}{\Gamma(m - \nu)}\frac{d^m}{dt^m}\int_0^t (t - \tau)^{m - \nu - 1} f(\tau)\,d\tau, \qquad {}^C D_0^\nu f(t) := \frac{1}{\Gamma(m - \nu)}\int_0^t (t - \tau)^{m - \nu - 1} f^{(m)}(\tau)\,d\tau, \tag{3.16}$$
linked by the exact bridge identity
$${}^{\mathrm{RL}} D_0^\nu f(t) = {}^C D_0^\nu f(t) + \sum_{k=0}^{m - 1} \frac{f^{(k)}(0)}{\Gamma(k + 1 - \nu)}\,t^{k - \nu} \qquad (\forall\, t > 0). \tag{3.17}$$

**Theorem III.3 (Continuous-$n$ fractional-order $C^\omega$ interpolation across $\nu \in (0, \infty)$, Caputo integer-crossing `[NULL]` jump & Mittag-Leffler eigenfunction self-similarity; `[PROVED]` + `[NULL]` + `[NUMERICAL]` to 60–61 dps, Check `III.03`).**

1. **(Globally $C^\omega$ Interpolation Across ALL Integer Orders $\nu = 1, 2, 3, \dots$ via Riemann–Liouville & Weyl $D^\nu$; `[PROVED]` + Check `III.03a`):**
   - *Let $u(t) = \sum_{k=0}^\infty \frac{u^{(k)}(0)}{k!} t^k$ be real-analytic on $[0, R)$ and fix any interior basepoint $t_0 \in (0, R)$. Because $\frac{1}{\Gamma(k + 1 - \nu)}$ is an **entire** function of $\nu \in \mathbb{C}$ vanishing at every integer $\nu \ge k + 1$,*
     $${}^{\mathrm{RL}} D_0^\nu u(t_0) = \sum_{k=0}^\infty \frac{u^{(k)}(0)}{\Gamma(k + 1 - \nu)}\,t_0^{k - \nu} \tag{3.18}$$
     *is **entire in $\nu \in \mathbb{C}$** (hence globally $C^\omega$ on $\nu \in (0, \infty)$!), recovering the exact integer derivative ${}^{\mathrm{RL}} D_0^n u(t_0) = u^{(n)}(t_0)$ at every $\nu = n \in \mathbb{Z}_{\ge 1}$. Consequently, for every $h > 0$ inside the pole-free window $u_\nu(h) \in (f_-(a, b), f_+(a, b))$, $\nu \mapsto \mathcal{R}_\nu^{(h)}(u; t_0)$ is **$C^\omega$ real-analytic across all $\nu \in (0, \infty)$**, smoothly interpolating the dual-number lift $\mathcal{M}_5(\mathbb{D})$ ($\nu = 1$) through every pure $n$-th derivative lift $\mathcal{M}_5(\mathbb{D}_{(n)})$ ($\nu = 2, 3, \dots$)!*
   - *Similarly, for the Weyl derivative $D_{-\infty}^\nu(e^{\lambda t}) = \lambda^\nu e^{\lambda t}$ ($\lambda > 0$), $\nu \mapsto u_\nu(h) = e^{\lambda t}(1 + \frac{(\lambda h)^\nu}{\Gamma(\nu + 1)})$ is globally $C^\omega$ for all $\nu \in (0, \infty)$.*

2. **(Sharp `[NULL]` Integer-Crossing Jump of Caputo ${}^C D_0^\nu u(t_0)$ for Generic Analytic Curves; `[PROVED]` + `[NULL]` + Check `III.03a`):**
   *By the bridge identity (3.17), as $\nu$ crosses an integer $n \in \mathbb{Z}_{\ge 1}$ from below vs. above ($m = n$ on $(n-1, n]$ vs. $m = n + 1$ on $(n, n+1]$), the Caputo derivative of an ordinary analytic curve $u(t)$ at $t_0 > 0$ suffers the exact jump*
   $$\lim_{\nu \to n^-} {}^C D_0^\nu u(t_0) - \lim_{\nu \to n^+} {}^C D_0^\nu u(t_0) = u^{(n)}(0)! \tag{3.19}$$
   *Hence ${}^C D_0^\nu u(t_0)$ crosses $\nu = n$ continuously **if and only if** $u^{(n)}(0) = 0$ (and continuously across ALL $1 \le k \le n$ iff $u$ is $(n+1)$-osculating at $0$!).*

3. **(Exact Mittag-Leffler Eigenfunction Law, Multiplicative Self-Similarity & Closed-Form Fractional Horizon for ALL $\nu > 0$; `[PROVED]` + Check `III.03b`):**
   *For EVERY real order $\nu \in (0, \infty)$ and $\lambda \in \mathbb{R}$, consider the Mittag-Leffler function $E_\nu(\lambda t^\nu) := \sum_{j=0}^\infty \frac{(\lambda t^\nu)^j}{\Gamma(j\nu + 1)}$. Because every $j \ge 1$ satisfies $j\nu \ge \nu > \lceil \nu \rceil - 1 = m - 1$, ALL lower derivatives of order $0, 1, \dots, m - 1$ at $t = 0$ vanish identically, yielding the **universal eigenfunction law for EVERY $\nu \in (0, \infty)$** (not merely $\nu \in (0, 1]$!):*
   $$\boxed{\;{}^C D_0^\nu\,E_\nu(\lambda t^\nu) = \lambda\,E_\nu(\lambda t^\nu) \qquad (\forall\,\nu \in (0, \infty),\; \forall\,\lambda \in \mathbb{C},\; \forall\,t > 0).\;} \tag{3.20}$$
   *Feeding $u(t) = E_\nu(\lambda t^\nu)$ into the continuous-order self-encoding map $\mathcal{R}_\nu^{(h)}$ produces **exact $t$-independent multiplicative self-similarity**:*
   $$\boxed{\;u_\nu(h; t) = \Lambda_\nu(\lambda, h)\,E_\nu(\lambda t^\nu), \qquad \Lambda_\nu(\lambda, h) := 1 + \frac{\lambda\,h^\nu}{\Gamma(\nu + 1)},\;} \tag{3.21}$$
   $$r_{\mathrm{eff}}^{(+1)}(\nu, h; t) = 1 + \frac{a + b - \Lambda_\nu\,u(t)}{\bigl(a + b - \Lambda_\nu\,u(t)\bigr) + \ln\!\bigl(u(t)/(ab)\bigr) + \ln\Lambda_\nu}, \qquad r_{\mathrm{eff}}^{(-1,\mathrm{BC})}(\nu, h; t) + 2 = \Lambda_\nu\,\bigl(r(t) + 2\bigr)\;\; \text{at }(2, 2), \tag{3.22}$$
   *with three exact structural consequences:*
   - **(a) Exact $n$-osculating reduction at every integer $\nu = n \ge 1$:** *At $\nu = n$, $E_n(\lambda t^n) = 1 + \frac{\lambda}{n!}t^n + \frac{\lambda^2}{(2n)!}t^{2n} + \cdots$ is an exact $n$-osculating curve at $t = 0$ ($E_1 = e^{\lambda t}$, $E_2 = \cosh(\sqrt{\lambda}t)$, $E_3$ solves $y''' = \lambda y$ with $y(0) = 1, y'(0) = y''(0) = 0$), recovering $\mathcal{M}_5(\mathbb{D})$ at $\nu = 1$ and $\mathcal{M}_5(\mathbb{D}_{(n)})$ at every integer $\nu = n$!*
   - **(b) Exact $O(h^{2\nu})$ fractional-Taylor accuracy at $t = 0$:** *$E_\nu(\lambda h^\nu) - u_\nu(h; 0) = \frac{\lambda^2 h^{2\nu}}{\Gamma(2\nu + 1)} + O(h^{3\nu})$.*
   - **(c) Closed-form fractional Lambert-$W$ horizon ($\lambda > 0$):**
     $$\boxed{\;h_{\mathrm{crit}}(\nu; t) = \left(\frac{\Gamma(\nu + 1)}{\lambda}\left(\frac{f_+(a, b)}{E_\nu(\lambda t^\nu)} - 1\right)\right)^{\!1/\nu},\;} \tag{3.23}$$
     *interpolating smoothly ($C^\omega$ in $\nu \in (0, \infty)$) across every integer $n$-osculating horizon!*

*Proof.*
(1) Since $u$ is analytic on $[0, R)$, $|u^{(k)}(0)| \le C k! r^{-k}$ for any $r \in (t_0, R)$. By Stirling's formula, $\frac{k!}{|\Gamma(k + 1 - \nu)|} \sim k^{\operatorname{Re}\nu}$, so the series (3.18) converges uniformly on compact subsets of $\mathbb{C}_\nu$, proving entirety in $\nu$; at $\nu = n \in \mathbb{Z}_{\ge 1}$, $1/\Gamma(k + 1 - n) = 0$ for $k < n$ and $1/(k - n)!$ for $k \ge n$, recovering $u^{(n)}(t_0)$.
(2) Taking $\nu \to n^-$ in (3.17) (where $m = n$) sends every term $k \le n - 1$ to $0$ (since $k + 1 - n \le 0$ is a pole of $\Gamma$); taking $\nu \to n^+$ (where $m = n + 1$) sends $k \le n - 1$ to $0$ while the new $k = n$ term has $\lim_{\nu \to n^+} \frac{u^{(n)}(0)}{\Gamma(1 + n - \nu)} t_0^{n - \nu} = u^{(n)}(0)$. Subtracting yields (3.19).
(3) For any $\nu > 0$ with $m = \lceil \nu \rceil$, ${}^C D_0^\nu(1) = 0$, and for every $j \ge 1$, $j\nu \ge \nu > m - 1$, so $\frac{d^m}{d\tau^m}\frac{\tau^{j\nu}}{\Gamma(j\nu+1)} = \frac{\tau^{j\nu - m}}{\Gamma(j\nu + 1 - m)}$. Applying the Euler Beta integral $\int_0^t (t - \tau)^{m - \nu - 1} \tau^{j\nu - m}\,d\tau = t^{(j-1)\nu}\frac{\Gamma(m - \nu)\Gamma(j\nu + 1 - m)}{\Gamma((j-1)\nu + 1)}$ termwise yields ${}^C D_0^\nu\bigl(\frac{t^{j\nu}}{\Gamma(j\nu+1)}\bigr) = \frac{t^{(j-1)\nu}}{\Gamma((j-1)\nu+1)}$, proving (3.20). Substituting (3.20) into (3.15) yields (3.21)–(3.23) immediately. $\blacksquare$

#### 60–61-Digit Verification of Fractional-$D^\nu$ Interpolation & Mittag-Leffler Self-Similarity (`[NUMERICAL]`, Check `III.03`)

- **Check `III.03a` (Riemann–Liouville $C^\omega$ crossing & Caputo `[NULL]` jump on $u(t) = 2 + e^{0.4 t}$ at $t_0 = 0.7$):**
  - Exact integer derivative match at $\nu = 1, 2, 3$: $\max| {}^{\mathrm{RL}} D_0^n u(t_0) - u^{(n)}(t_0)| = \mathbf{1.56 \times 10^{-61}}$!
  - Smooth left/right $\nu$-derivative agreement across $\nu = 1, 2, 3$ ($\Delta\nu = 10^{-12}$): $\max|\partial_\nu^+ - \partial_\nu^-| = \mathbf{4.35 \times 10^{-11}}$!
  - Bridge identity (3.17) at $\nu = 1.35$: error $= \mathbf{7.78 \times 10^{-62}}$; Caputo jump across $\nu = 1$ matches $u'(0) = 0.4$ to **$1.32 \times 10^{-21}$**!

- **Check `III.03b` (Mittag-Leffler $E_\nu(0.35\,t^\nu)$ at $t = 0.8$, $h = 0.25$, Strip-1 base $(a, b) = (6, \frac{1}{12})$, $f_+ = 8.97041\dots$; direct singularity-removed Caputo integral vs. $\lambda E_\nu(\lambda t^\nu)$):**

| Fractional Order $\nu$ | $E_\nu(0.35 \cdot 0.8^\nu)$ | Base Rank $r_0(\nu)$ | Absorbed Rank $r_{\mathrm{eff}}(\nu, 0.25)$ | Exact Horizon $h_{\mathrm{crit}}(\nu)$ | Eigenfunction / Recon / Horizon Errors (60 dps) |
|---|---|---|---|---|---|
| **$0.5$** | $1.480210150$ | $1.809204545$ | $1.773053250$ | $164.1701123$ | $\le 2.7 \times 10^{-61}$ / $\le 9.3 \times 10^{-61}$ / $\le 2.8 \times 10^{-60}$ |
| **$0.7$** | $1.415798973$ | $1.817664205$ | $1.791221913$ | $42.73292567$ | *(same across all 9 orders!)* |
| **$1.0$** *(dual $\mathbb{D}$)* | $1.323129812$ | $1.830265541$ | $1.814603808$ | $16.51340470$ | Exact $e^{0.35 t}$ recovery |
| **$1.3$** | $1.243797333$ | $1.841533705$ | $1.832750625$ | $10.28991321$ | Smooth $\nu > 1$ ($m = 2$) |
| **$1.5$** | $1.199152853$ | $1.848103631$ | $1.842286874$ | $8.461681471$ | Smooth $\nu > 1$ ($m = 2$) |
| **$2.0$** *($\mathbb{D}_{(2)}$)* | $1.114106340$ | $1.861154156$ | $1.859237113$ | $6.347852730$ | Exact $\cosh(\sqrt{0.35}\,t)$ ($2$-osculating!) |
| **$2.2$** | $1.089410381$ | $1.865092091$ | $1.863896399$ | $5.924590239$ | Smooth $\nu > 2$ ($m = 3$) |
| **$2.5$** | $1.060621127$ | $1.869776776$ | $1.869203154$ | $5.495980203$ | Smooth $\nu > 2$ ($m = 3$) |
| **$3.0$** *($\mathbb{D}_{(3)}$)* | $1.029911283$ | $1.874893593$ | $1.874735265$ | $5.093821969$ | Exact $3$-osculating $E_3$! |

*(Across all 9 orders $\nu \in [0.5, 3.0]$, max direct Caputo eigenfunction error $= \mathbf{2.72 \times 10^{-61}}$, max $\mathcal{R}_\nu^{(h)}$ forward reconstruction error $= \mathbf{9.33 \times 10^{-61}}$, max horizon pole error $|D(u_\nu(h_{\mathrm{crit}}))| = \mathbf{2.80 \times 10^{-60}}$, and max $O(h^{2\nu})$ leading ratio deviation at $h = 10^{-5}$ $= 8.33 \times 10^{-4}$!)*

---

## Part IV — Open Problems (`[OPEN]`)

1. **Higher-Order Elliptic Jet Self-Encoding & Lattice-Hit Horizons on $E_\tau$ (`[OPEN]`):** Theorems II.2–II.3 established the exact Lambert-$W$ horizon $h_{\mathrm{crit}}(\tilde{z})$ and logarithm-free rational derivative transport $R_{a,b}^{(m)}(u) \in \mathbb{Q}(u, r, a, b)$ on the rational $s = +1$ slice. Lifting $\mathcal{R}_n^{(h)}$ to the elliptic 5D space $\mathcal{M}_5(\tau)$ via [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) eq. (1.5) replaces $\ln(u/(ab))$ by $\zeta(u;\tau) - \zeta(a;\tau) - \zeta(b;\tau)$ and replaces the rational derivative transport (2.12) by an elliptic Weierstrass ODE in $\wp(u;\tau)$! Characterize the exact elliptic zero-cocycle inflection locus $F''_{\mathrm{ell}}(r) = 0$ and the competition between elliptic $D^{\mathrm{ell}} = 0$ poles and lattice hits $u_n(h) \in 2\omega_1\mathbb{Z}$ as $\tau$ varies over $\mathcal{M}_{1,1}$.
2. **Global Contact-Topology Invariants of the Ambient Lift $\widehat{\mathcal{R}}_n^{(h)}$ Across the Shifted Martinet Wall (`[OPEN]`):** Theorem III.2(3) proved that on any 5D jet section $\sigma$, $F_\sigma^*\alpha_5^{(1)}$ degenerates along the shifted Martinet wall $\{u_n(h) = a\} \cup \{u_n(h) = b\} \cup \{a = b\}$ and the fold wall $\{1 + \sum \frac{h^k}{k!} X_{\mathcal{H}}(\phi_k) = 0\}$. Does crossing the shifted Martinet wall induce a Martinet-type folded-contact / Lutz-twist transition in the contact structure $\ker(F_\sigma^*\alpha_5^{(1)})$ on the compact $\mathbb{S}^1$-phase ($s < 0$)?
3. **Fractional-Order Jet Algebras & Non-Local Composition Semigroups (`[OPEN]`):** Theorem III.3 established smooth $D^\nu$ interpolation of the 1-extra-DOF rank-absorption map $\mathcal{R}_\nu^{(h)}$ and exact multiplicative self-similarity on Mittag-Leffler eigenfunctions $E_\nu(\lambda t^\nu)$. Because the fractional derivative $D^\nu$ fails the classical Leibniz product rule ($D^\nu(fg) \neq (D^\nu f)g + f(D^\nu g)$ for $\nu \notin \mathbb{Z}$), there is NO local finite-dimensional commutative Weil algebra $\mathbb{D}_{(\nu)}$ realizing fractional chain/product rules identically; determine the exact non-local Volterra/Mittag-Leffler deformation of the Faà di Bruno obstruction $\mathcal{B}_\nu$ and the fractional analogue of Theorem II.3's jet-commutation defect $\delta_\nu(h)$!

---

## Verification Certificate ([`verify_jet_self_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_self_encoding_5d.py))

Single deterministic execution (`OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`, `RAYON_NUM_THREADS=4`, `python -u`, **21/21 checks PASS in $57.15\,\mathrm{s}$**, exit code `0`):
- **Part I (Checks `I.01–I.05`):** Exact `SymPy` certification of lower-triangular $n$-jet prolongation Jacobian $\det = (\partial_u G_1)^{n+1}$ ($n = 1..4$), $n$-osculating collapse $\mathcal{B}_n(z; 0, \dots, 0) \equiv 0$ ($n = 2..4$), closed-form $\mathcal{B}_2, \mathcal{B}_3$ at $s = -1$ Box–Cox and $s = +1$ Construction A, general intrinsic gauge invariance ($\mu G$) and concrete Box–Cox poly/log shift invariance, and 60-dps numerical match of $\mathcal{B}_2, \mathcal{B}_3$ affine-torsor shifts to $5.98 \times 10^{-59}$ and $1.14 \times 10^{-57}$.
- **Part II (Checks `II.01–II.06`):** Exact `SymPy` proofs of retraction $\mathcal{R}_n^{(h)} \circ \iota = \mathrm{id}_{\mathcal{H}_4}$, logarithm-free rational derivatives $R', R'', R''' \in \mathbb{Q}(u, r, a, b)$ (including exact closed-form $R''_{a,b}(u)$ eq. (2.13)), exact leading jet-commutation defect $-\frac{\mathcal{B}_{n+1}}{(n+1)!\Phi'(u)}$ for $n = 1..4$ at $s = +1$ and degree-sum vanishing at $s = -1$ Box–Cox; 60-dps verification of $c_1, c_2, c_3$ ($6.4\times 10^{-61}$–$6.5\times 10^{-59}$), odd/even $n$-osculating Lambert-$W$ horizons $h_{\mathrm{crit}}$ ($\max|D| = 3.92 \times 10^{-59}$, blowup $7.19 \times 10^{11}$), $\delta_n(h)$ for $n = 1..4$ ($9.5\times 10^{-60}$–$1.1\times 10^{-56}$), $\mathcal{L}_1$/Box–Cox vanishing ($< 10^{-58}$), 4-channel $s = 0.3$ $O(h^2)$ scaling (`4.0`), projective limit $n = 2 \to 32$ ($1.38 \times 10^{-35}$), and lossless $(n+1)$-scale multipoint recovery on $J^3\mathcal{H}_4$ ($1.24 \times 10^{-55}$).
- **Part III (Checks `III.01–III.03`):** Exact `SymPy` proofs of $O(h_1 h_2)$ semigroup cocycle $+\frac{F''}{F'}(r')^2 h_1 h_2$, $O(h_1 h_2(h_1 - h_2))$ non-abelian commutator $-\frac{1}{2}(\frac{F''}{F'})'(r')^3 h_1 h_2(h_1 - h_2)$, 120-permutation rational 5D contact volume $-2\mathcal{J}\Phi'(u)\Phi'(a)\Phi'(b)\,vol_5$, on-shell `[NULL]` 5-form vanishing $\beta \wedge (d\beta)^2 \equiv 0$ with class-3 3-form, and ambient off-shell lift Jacobian $\partial_u U + R'(u)\partial_r U$; 60-dps verification of cocycle (`0.99999964`), commutator (`1.0000003`), Lie–Trotter $N$-step renormalization (`0.999975` at $N = 1600$), zero-cocycle inflection point ($r_* = 1.686044566$, cocycle drop to $5.75 \times 10^{-21}$), shifted Martinet collision ($|\mathcal{J}(h_M)| = 0.0$), Riemann–Liouville $C^\omega$ crossing at $\nu = 1, 2, 3$ ($1.56 \times 10^{-61}$), Caputo bridge/jump ($7.78 \times 10^{-62}$ / $1.32 \times 10^{-21}$), and Mittag-Leffler eigenfunction / self-similarity / fractional horizon across all 9 orders $\nu \in [0.5, 3.0]$ ($\le 2.72 \times 10^{-61}$ / $9.33 \times 10^{-61}$ / $2.80 \times 10^{-60}$).
