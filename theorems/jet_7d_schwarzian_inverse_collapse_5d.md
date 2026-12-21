# 7D Complex-Inverse Collapses, $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Geometry, Hopf/CR Reduction, and the Functional-Inversion $\mathbb{Z}/2\mathbb{Z}$ Jet Orbifold in Ethan Louderback's 5D/7D Master Space Program

> *Direct foundations:* [`master_orbifold_monodromy_5d.md`](file:///D:/Math/operator_theory/theorems/master_orbifold_monodromy_5d.md) (3D/4D Master Orbifolds $\mathcal{M}_5/\mathbb{G}_m$, $\mathcal{M}_{1,1} = \mathcal{P}(4,6)$, Bianchi 3-orbifolds, stratified $(s,q)$ walls, and unified monodromy representations $\rho_{\bmod}, \rho_{\mathrm{spin}}, \rho_{W_1}, \rho_{\mathrm{ell}}$), [`lawvere_borel_lagrange_duality_5d.md`](file:///D:/Math/operator_theory/theorems/lawvere_borel_lagrange_duality_5d.md) (universal $e^{-1}$ saddle point $\Lambda(1) = e^{-1}$, Shell–Thron region $\mathcal{R}_{\mathrm{ST}} = \exp(\Lambda(\overline{\mathbb{D}}))$, and Lagrange–Bürmann inversion), [`higher_depth_wn_spectral_lax_rigidity_5d.md`](file:///D:/Math/operator_theory/theorems/higher_depth_wn_spectral_lax_rigidity_5d.md) (Galidakis shape moduli $\mathcal{P}_m$ and depth-2 $W_2$ primary conjugate branch points $\{z_{2,1}, \overline{z_{2,1}}\}$ solving $R_2(t_*^{(2)}) = 0$), [`schanuel_step4_exponential_motives_roy_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step4_exponential_motives_roy_5d.md) (Paper 20's Airy ODE $y'' - z y = 0$ and irregular exponential periods), [`spacetime_ds_ads_spinor_s2_5d.md`](file:///D:/Math/operator_theory/theorems/spacetime_ds_ads_spinor_s2_5d.md) ($s = -2$ curvature $K_q = -\frac{q}{1-q}$), and [`lie_algebra_structure.md`](file:///D:/Math/operator_theory/theorems/lie_algebra_structure.md) (Lie's 1D $\mathfrak{sl}_2$ classification and Schwarzian criterion for finite-dimensional pairwise Lie algebras).  
> *Verification script:* [`verify_jet_7d_schwarzian_inverse_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_7d_schwarzian_inverse_collapse_5d.py) (**13/13 checks PASSED, 0 FAILED in $16.26\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` symbolic proofs of all three 7D operand collapses, Wirtinger/Bishop/Levi CR invariants, Hopf fibration, $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian invariance/uniqueness/cocycle/duality, exact closed-form Schwarzians across $s \in \{-1, 0, +1, -2\}$ and $W_1/N_1, W_2/N_2$, universal $+\frac{3}{8}$ branch-point law, order-7 Faà di Bruno/Lagrange–Bürmann $\iota^2 = \mathrm{id}$, exact Babbage odd polynomials $a_3, a_5, a_7, a_9$ and symmetric implicit bijection $z + f(z) = H(zf(z))$, and order-7 $N_m \leftrightarrow W_m$ mirror jet pairings; plus **135–152 dps `mpmath` certifications** with residuals `2.00e-146`–`6.69e-137` for Shell–Thron duality, $\Phi_{1,q}^{-1}, \Phi_{-2,q}, W_2$, the $+\frac{3}{8}$ pole law at $z_{2,1}$, Airy $\operatorname{Bi}/\operatorname{Ai}$, Legendre $\tau(\lambda)$, and a non-Möbius algebraic Babbage involution).

**Date:** 2026-12-21  
**Scope:** Develops the complex-analytic, projective-differential, CR-geometric, and jet-orbifold architecture of Ethan Louderback's complexified 7D Master Space $\mathcal{M}_7 = \mathbb{R}^3_{(s, u, r)} \times \mathbb{C}^2_{(a, b)}$ across four coupled fronts:

1. **Part I (Front 1 — The Three Canonical Operand Collapses of Complex 7D $\mathcal{M}_7$: $b = a$ vs. $b = a^{-1}$ vs. $b = \bar{a}$):**
   - Formalizes and contrasts all three real-codimension-2 operand collapses dropping $\mathcal{M}_7$ back to 5 real dimensions across Ranks $r = 1, 2, 3$: (i) **Holomorphic Diagonal** ($b = a$: $2a, a^2, a^a$ with unique critical point $e^{-1}$, value $e^{-1/e}$, and reciprocal $a^{-a}$ peaking at $e^{1/e}$); (ii) **Complex-Inverse Collapse** ($b = a^{-1}$: Rank 1 = exact **Joukowsky 2-to-1 branched cover** $J(a) = a + a^{-1}$ branched at $a = \pm 1$ with Bernstein–Szegő–Joukowsky ellipses and exact Schwarzians $\{J, a\} = -\frac{6}{(a^2-1)^2}$, $\{J^{-1}, w\} = +\frac{6}{(w^2-4)^2}$; Rank 2 = trivial constant collapse $1$; Rank 3 = **Steiner function** $S(a) = a^{1/a}$ peaking at $a = e$, value $e^{1/e}$), proving the exact **Shell–Thron Endpoint Duality** unifying $b = a$ and $b = a^{-1}$ via $w \mapsto w^{-1}$ ($S(w^{-1}) = w^{-w} = (w^w)^{-1}$, $S(e^u) = \exp(\Lambda(u))$, $\mathcal{R}_{\mathrm{ST}} = S(\exp(\overline{\mathbb{D}}))$, endpoints $S(e^{-1}) = e^{-e}$ and $S(e) = e^{1/e}$); and (iii) **Conjugate / Hermitian Collapse** ($b = \bar{a}$: $2\operatorname{Re} a$, Euclidean/Lorentzian norm $|a|^2$, and $a^{\bar{a}}$), proving $\bar{\partial}(a^{\bar{a}}) = a^{\bar{a}}\ln a \neq 0$ (`[NULL]` for holomorphicity on every open set!), proving the graph $\Gamma = \{w = a^{\bar{a}}\} \subset \mathbb{C}^2$ is **everywhere totally real off $(1, 1)$** with a unique **isolated circular strictly elliptic Bishop complex tangent ($\gamma_B = 0$)** at $(1, 1)$ ($h(1+\zeta) = 1 + \zeta + |\zeta|^2 + \frac{1}{2}\zeta^2\bar{\zeta} + O(|\zeta|^4)$), and proving the exact **Levi form** $\mathcal{L}_{\tilde{\rho}}(\xi, \xi) = -\frac{\operatorname{Re} a}{|a|^2}|\xi_1|^2$ of $\Sigma_{\mathrm{mod}} = \{|w|^2 = |a^{\bar{a}}|^2\}$ with an exact **Levi-flat wall** along $\operatorname{Re} a = 0$!
2. **Part II (Front 2 — $\mathbb{C}^\times$ Hopf Reduction $\mathcal{M}_7/\mathbb{C}^\times \to \mathbb{CP}^1$ & $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse $J^3\mathcal{M}_7 / \operatorname{PSL}_2(\mathbb{C})$):**
   - Establishes the $\mathbb{C}^\times$ projective reduction $\mathcal{M}_7/\mathbb{C}^\times \to \mathbb{CP}^1$, its $S^1$ Hopf fibration $S^3 \to S^2 \cong \mathbb{CP}^1$ with Fubini–Study area $c_1(\mathcal{O}(1)) = 1$, and the sharp Rank-3 scale-invariance `[NULL]` obstruction.
   - Proves symbolically and algebraically for all regular 3-jets: $\operatorname{PSL}_2(\mathbb{C})$ Möbius invariance, exact 2-jet normalization uniqueness $M(f(z+\varepsilon)) = \varepsilon + \frac{1}{6}\{f, z\}\varepsilon^3 + O(\varepsilon^4)$ (dropping $J^3_{\mathrm{reg}}/\operatorname{PSL}_2(\mathbb{C}) \cong \mathbb{C}_z \times \mathbb{C}_S$ by $\dim_{\mathbb{R}} = 6$), Cayley cocycle, and **Exact Inversion Duality** $\{f^{-1}, w\} = -(f'(z))^{-2}\{f, z\}$.
   - Derives and certifies (in `SymPy` + 135–152 dps `mpmath`) exact closed-form Schwarzians across **ALL** flagship 5D/7D families: $s = -1$ Möbius charts ($\equiv 0$, alongside the honest nonzero Box–Cox Picard generator $\{\Phi_{-1,q}^{\mathrm{BC}}, x\} = \frac{q^2}{2((1-q)+qx)^2}$), $s = 0$ Strip-3/Box–Cox ($-\frac{1}{2}$, $\frac{1}{2z^2}$, $\frac{q(2-q)}{2z^2}$), $s = +1$ Construction A ($\frac{q(4(1-q)x+q)}{2x^2((1-q)x+q)^2}$ & inverse), $s = -2$ Relativistic/Conic ($\frac{K_q(2+K_q x^2)}{2(1-K_q x^2)^2}$ with **$\{\Phi_{-2,q}, 0\} = K_q = -\frac{q}{1-q}$**!), the Super-Root tower $\{N_1, t\}, \{W_1, x\}, \{N_2, t\}, \{W_2, x\}$, the unconditional **Exact Fuchsian Square-Root Branch-Point Law** $\{W_m, x\} = \frac{3/8}{(x - x_*)^2} + O((x - x_*)^{-1})$ (proving identical cancellation of $(x - x_*)^{-3/2}$ and certifying symbolic $W_1$ Puiseux expansion + 136-dps $W_2$ at $z_{2,1}$!), and **ODE–Schwarzian Unification** for Paper 20's Airy ratio ($\{\operatorname{Bi}/\operatorname{Ai}, z\} = -2z$, `err = 9.41e-153`) and Agent 5's Legendre elliptic ratio ($\{\tau(\lambda), \lambda\} = \frac{1-\lambda+\lambda^2}{2\lambda^2(1-\lambda)^2}$, `err = 1.29e-151`).
3. **Part III (Front 3 — The Functional-Inversion $\mathbb{Z}/2\mathbb{Z}$ Jet Orbifold $J^k\mathcal{M}_7/\iota$ & Exact Babbage Fixed-Point Manifold):**
   - Certifies the exact order-$7$ Faà di Bruno / Lagrange–Bürmann jet-inversion map $\iota : (a_1, \dots, a_7) \mapsto (b_1, \dots, b_7)$ with $\iota^2 = \mathrm{id}$ identically.
   - Proves **unconditionally** the **Complete Babbage Fixed-Point Dichotomy** on $J^k_{\mathrm{reg}}$: Branch $+1$ ($a_1 = +1$) collapses to the unique isolated 0-dimensional fixed point $\mathrm{Fix}_{+1}(\iota) = \{\mathrm{id}\}$ (codimension $k$), whereas Branch $-1$ ($a_1 = -1$) forms a **smooth half-dimensional algebraic fixed-point manifold** $\mathrm{Fix}_{-1}(\iota) \subset J^k_{\mathrm{reg}}$ of exact complex dimension $\lfloor k/2 \rfloor$ and codimension $\lceil k/2 \rceil$, where $(a_2, a_4, \dots, a_{2\lfloor k/2\rfloor})$ are completely free (3-line associativity proof of $C_{2m} \equiv 0$!) and **EVERY odd coefficient $a_{2m+1}$ ($m \ge 1$) is a unique universal integer polynomial in $\mathbb{Z}[a_2, a_4, \dots, a_{2m}]$** (proved unconditionally for ALL $m \ge 1$ via the exact symmetric implicit bijection $z + f(z) = \sum_{r=1}^\infty c_r (z f(z))^r$, certifying exact $a_3 = -a_2^2$, **$a_5 = 2 a_2^4 - 3 a_2 a_4$**, $a_7 = -13 a_2^6 + 18 a_2^3 a_4 - 4 a_2 a_6 - 2 a_4^2$, and $a_9$, with the involutive Möbius family $M(z) = \frac{-z}{1 + a_2 z}$ cut out by $c_2 = c_3 = \dots = 0$!).
   - Tabulates the exact order-$7$ mirror jet pairings $N_m \leftrightarrow W_m$ ($m = 1, 2, 3, \infty$) with $\sigma$-conjugacy $W_\infty = \sigma \circ N_1 \circ \sigma$ ($\|N_1 - W_1\|_7 = \|N_\infty - W_\infty\|_7 = 26.4834985311\ldots$), and proves the exact **Schwarzian Anti-Symmetry Law** $\{f, f(z)\}(f'(z))^2 + \{f, z\} \equiv 0$ on $\mathrm{Fix}_{-1}(\iota)$, revealing that the first Babbage law $a_3 = -a_2^2$ is literally $\{f, 0\} = 0$ and the leading Schwarzian slope $\{f, z\}'|_{z=0} = -24(a_4 - a_2^3) = -24 c_2$ measures exact departure from the Möbius Babbage slice!
4. **Part IV (Front 4 — Complete 13/13 Verification Ledger, Consolidated `[NULL]` Atlas, & Honest `[OPEN]` Frontier).**

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph using exact algebra, complex analysis, differential/CR geometry, formal power series, and explicitly named proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Proof contingent on an explicitly named open conjecture (none required for any headline theorem here). |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact `SymPy` symbolic derivations (all 13 checks in [`verify_jet_7d_schwarzian_inverse_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_7d_schwarzian_inverse_collapse_5d.py)). |
| **`[CITED]`** | Named proved theorem from the published literature (§0.2) or verified repository monographs. |
| **`[NUMERICAL]`** | High-precision 135–152 dps `mpmath` certification (Cauchy-circle differentiation, Newton continuation, or 280-dps asymptotic limit); never substituted for an analytic proof. |
| **`[NULL]`** | Proved impossibility, non-holomorphicity obstruction, scale-breaking wall, or smooth-meromorphicity failure. |
| **`[OPEN]`** | Open mathematical problem cleanly isolated by our theorems (§4.2). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Exact Statement & Scope Used Here | Provenance |
|---|---|---|
| **Shell (1962) / Thron (1957)** | The infinite power tower $c^{c^{c^{\cdots}}}$ converges for $c \in \mathcal{R}_{\mathrm{ST}} = \{\exp(u e^{-u}) : |u| \le 1\}$, with real interval $[e^{-e}, e^{1/e}]$. | `[CITED]` |
| **Bishop (1965)** | *Differentiable manifolds in complex Euclidean space*, *Duke Math. J.* **32**, 1–21: A real 2-surface $z_2 = |z_1|^2 + \gamma_B(z_1^2 + \bar{z}_1^2) + O(|z_1|^3)$ in $\mathbb{C}^2$ with isolated complex tangent at $0$ and Bishop invariant $0 \le \gamma_B < \frac{1}{2}$ (elliptic) bounds a canonical local 1-parameter family of analytic disks shrinking to $0$. | `[CITED]` |
| **Cayley (1880) / Schwarz (1873)** | Möbius invariance $\{M \circ f, z\} = \{f, z\}$, cocycle law $\{g \circ f, z\} = \{g, f(z)\}(f'(z))^2 + \{f, z\}$, and ODE ratio law $\{y_2/y_1, z\} = 2q - p' - \frac{1}{2}p^2$ for $y'' + p y' + q y = 0$. | `[CITED]` |
| **Lagrange (1770) / Bürmann (1799) / Faà di Bruno (1855)** | Formal series reversion $b_n = \frac{1}{n}[z^{n-1}](z/f(z))^n$ for $f(z) = \sum_{n \ge 1} a_n z^n$ ($a_1 \neq 0$). | `[CITED]` |
| **Repository Monographs** | [`master_orbifold_monodromy_5d.md`](file:///D:/Math/operator_theory/theorems/master_orbifold_monodromy_5d.md), [`lawvere_borel_lagrange_duality_5d.md`](file:///D:/Math/operator_theory/theorems/lawvere_borel_lagrange_duality_5d.md), [`higher_depth_wn_spectral_lax_rigidity_5d.md`](file:///D:/Math/operator_theory/theorems/higher_depth_wn_spectral_lax_rigidity_5d.md), [`schanuel_step4_exponential_motives_roy_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step4_exponential_motives_roy_5d.md), [`spacetime_ds_ads_spinor_s2_5d.md`](file:///D:/Math/operator_theory/theorems/spacetime_ds_ads_spinor_s2_5d.md), [`lie_algebra_structure.md`](file:///D:/Math/operator_theory/theorems/lie_algebra_structure.md). | `[CITED]` |

### 0.3 Master Theorem Index (`13/13` Checks Passed, `0` Failed)

| Part & Theorem | Headline Result | Verification (`13/13 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Three Canonical Operand Collapses of $\mathcal{M}_7$ & Shell–Thron Endpoint Duality:** Diagonal ($b=a$: $e^{-1} \mapsto e^{\mp 1/e}$), Complex-Inverse ($b=a^{-1}$: Joukowsky $J(a) = a + a^{-1}$ with $\{J, a\} = -\frac{6}{(a^2-1)^2}$, $\{J^{-1}, w\} = +\frac{6}{(w^2-4)^2}$, Steiner $S(a) = a^{1/a}$ peaking at $e \mapsto e^{1/e}$), & exact unification $S(w^{-1}) = w^{-w} = (w^w)^{-1}$, $S(e^u) = \exp(\Lambda(u))$, $\mathcal{R}_{\mathrm{ST}} = S(\exp(\overline{\mathbb{D}}))$ | Checks `1.1–1.3` (`SymPy 0` + 145-dps `2.00e-146`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` |
| **I · Thm. 1.2** | **Hermitian Collapse ($b = \bar{a}$), `[NULL]` Holomorphicity, & Exact CR / Bishop / Levi Geometry:** $\bar{\partial}(a^{\bar{a}}) = a^{\bar{a}}\ln a \neq 0$; $\Gamma = \{w = a^{\bar{a}}\}$ totally real off $(1,1)$ with unique circular elliptic Bishop complex tangent ($\gamma_B = 0$); exact Levi form $\mathcal{L}_{\tilde{\rho}} = -\frac{\operatorname{Re} a}{|a|^2}|\xi_1|^2$ with Levi-flat wall $\operatorname{Re} a = 0$ | Check `1.4` (`SymPy 0` + `4.6e-68` num) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NULL]` |
| **II · Thm. 2.1** | **$\mathbb{C}^\times$ Hopf Reduction ($\mathcal{M}_7/\mathbb{C}^\times \to \mathbb{CP}^1$) & $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse ($J^3_{\mathrm{reg}}/\operatorname{PSL}_2(\mathbb{C}) \cong \mathbb{C}^2$):** $S^3 \to S^2$ Hopf fibration, Fubini–Study $c_1 = 1$, Rank-3 `[NULL]` scale breaking; Möbius invariance, 2-jet normalization uniqueness, Cayley cocycle, & exact Inversion Duality $\{f^{-1}, w\} = -(f'(z))^{-2}\{f, z\}$ | Checks `2.1–2.2` (`SymPy 0`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. 2.2** | **Exact Flagship 5D/7D Schwarzian Atlas ($s = -1, 0, +1, -2$), Super-Root Tower ($W_1/N_1, W_2/N_2$), Universal $+\frac{3}{8}$ Fuchsian Branch-Point Law, & ODE–Schwarzian Unification (Airy & Legendre):** Exact rational/exponential Schwarzians (incl. $\{\Phi_{-2,q}, 0\} = K_q$!), unconditional $+\frac{3}{8}$ law with vanishing $(x-x_*)^{-3/2}$ (symbolic $W_1$ + 136-dps $W_2$ at $z_{2,1}$), & 151-dps Airy/Legendre certifications | Checks `2.3–2.5` (`SymPy 0` + `9.41e-153`–`6.69e-137`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` |
| **III · Thm. 3.1** | **Functional-Inversion $\mathbb{Z}/2\mathbb{Z}$ Jet Orbifold ($J^k_{\mathrm{reg}}/\iota$) & Complete Babbage Fixed-Point Dichotomy:** Order-7 Faà di Bruno $\iota^2 = \mathrm{id}$; Branch $+1$ isolated $\{\mathrm{id}\}$ (codim $k$); Branch $-1$ smooth manifold $\mathrm{Fix}_{-1}(\iota)$ of dim $\lfloor k/2\rfloor$ / codim $\lceil k/2\rceil$ with **unconditional all-$m$ integrality** $a_{2m+1} \in \mathbb{Z}[a_2, \dots, a_{2m}]$ via symmetric implicit bijection $z + f(z) = H(zf(z))$ (exact $a_3, a_5 = 2a_2^4 - 3a_2 a_4, a_7, a_9$ & Möbius slice $c_{\ge 2} = 0$) | Checks `3.1–3.2` (`SymPy 0` through $k=7, 9$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **III · Thm. 3.2** | **Mirror Jet Pairing ($N_m \leftrightarrow W_m$, $m = 1, 2, 3, \infty$) & Exact Schwarzian Anti-Symmetry Law on $\mathrm{Fix}_{-1}(\iota)$:** Exact order-7 pairings & $\sigma$-conjugacy $W_\infty = \sigma \circ N_1 \circ \sigma$; unconditional $f^*(\{f, z\} dz^2) = -\{f, z\} dz^2$ yielding $\{f, 0\} = -6(a_3 + a_2^2) = 0$ and $\{f, z\}'|_{z=0} = -24(a_4 - a_2^3) = -24 c_2$ | Checks `3.3–3.4` (`SymPy 0` + 142-dps `7.85e-143`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |

---

## Part I — Front 1: The Three Canonical Operand Collapses of Complex 7D $\mathcal{M}_7$ ($b = a$ vs. $b = a^{-1}$ vs. $b = \bar{a}$)

Complexifying the binary operand plane $(a, b) \in \mathbb{R}^2$ of Ethan Louderback's 5D Master Space $\mathcal{M}_5 = (s, u, r, a, b)$ lifts the ambient space to the **7-dimensional real manifold**
$$\mathcal{M}_7 \;:=\; \mathbb{R}^3_{(s, u, r)} \times \mathbb{C}^2_{(a, b)} \qquad \bigl(\dim_{\mathbb{R}} \mathcal{M}_7 = 3 + 4 = 7\bigr). \tag{1.1}$$
Imposing a canonical real-codimension-$2$ operand relation $b = \sigma(a)$ collapses $\mathcal{M}_7$ back to a 5D real slice $\mathbb{R}^3_{(s, u, r)} \times \mathbb{C}_a$. Precisely **three** canonical algebraic/conjugate involutions on $\mathbb{C}$ (or $\mathbb{C}^\times$) govern the geometry of $\mathcal{M}_7$ across Ranks $r = 1$ ($a + b$), $r = 2$ ($ab$), and $r = 3$ ($a^b = e^{b\log a}$):

| Collapse Slice | Relation | Rank $r = 1$ ($a + b$) | Rank $r = 2$ ($ab$) | Rank $r = 3$ ($a^b$) | Holomorphic? | Primary Geometric / Analytic Role |
|---|---|---|---|---|---|---|
| **1. Holomorphic Diagonal $\mathcal{C}_{\mathrm{diag}}$** | $b = a$ | $2a$ *(biholomorphic)* | $a^2$ *(2-to-1 at $0$)* | $f_+(a) = a^a$ *(min $e^{-1/e}$ at $e^{-1}$)*; rec. $f_-(a) = a^{-a}$ *(max $e^{1/e}$ at $e^{-1}$)* | **YES** *(on $\mathbb{C}\setminus(-\infty,0]$)* | Sophomore's Dream $\int_0^1 x^{\mp x} dx$, universal $\Lambda(1) = e^{-1}$ saddle |
| **2. Complex-Inverse $\mathcal{C}_{\mathrm{inv}}$** | $b = a^{-1}$ | **Joukowsky** $J(a) = a + a^{-1}$ *(2-to-1 branched at $\pm 1$)* | $a \cdot a^{-1} \equiv 1$ *(trivial collapse!)* | **Steiner** $S(a) = a^{1/a}$ *(max $e^{1/e}$ at $e$)* | **YES** *(on $\mathbb{C}^\times$, slit at $r=3$)* | Padé Szegő–Joukowsky ellipses, Shell–Thron boundary $S(\exp(\overline{\mathbb{D}}))$ |
| **3. Hermitian / Conjugate $\mathcal{C}_{\mathrm{Herm}}$** | $b = \bar{a}$ | $2\operatorname{Re} a$ *(real proj.)* | $|a|^2$ *(Euclidean / $s=-2$ Lorentz norm)* | $h(a) = a^{\bar{a}}$ *($\bar{\partial} h = h\ln a \neq 0$)* | **NO (`[NULL]`)** | Totally real off $(1,1)$, elliptic Bishop point $\gamma_B=0$, Levi-flat wall $\operatorname{Re} a = 0$ |

---

### 1.1 Theorem 1.1: Diagonal vs. Complex-Inverse Collapses, Joukowsky Branched Cover, & Exact Shell–Thron Endpoint Duality

**Theorem 1.1 (Holomorphic Diagonal, Complex-Inverse Joukowsky/Steiner Collapse, & Exact Shell–Thron Endpoint Duality; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Shell/Thron + `[NUMERICAL]`, Checks `1.1–1.3`).**

1. **Holomorphic Diagonal Collapse ($b = a$, Check `1.1`):**
   *On the slit plane $\mathbb{C} \setminus (-\infty, 0]$ (principal logarithm), the Rank-3 diagonal $f_+(a) := a^a = e^{a\ln a}$ and its reciprocal $f_-(a) := a^{-a} = e^{-a\ln a}$ share the **unique** critical point $a_* = e^{-1} = \Lambda(1)$ (solving $1 + \ln a = 0$):*
   $$\boxed{\;f_+'(a) = a^a(1 + \ln a) = 0 \;\Longleftrightarrow\; a = e^{-1}, \qquad f_+(e^{-1}) = e^{-1/e} = \texttt{0.692200627555346354\ldots},\qquad f_-(e^{-1}) = e^{1/e} = \texttt{1.44466786100976613\ldots},\;}$$
   *with strict real extremality $f_+''(e^{-1}) = e^{1 - 1/e} > 0$ (global minimum on $(0, \infty)$) and $f_-''(e^{-1}) = -e^{1 + 1/e} < 0$ (global maximum on $(0, \infty)$).*

2. **Complex-Inverse Collapse ($b = a^{-1}$, Check `1.2`):**
   - *Rank 1 — Exact Joukowsky 2-to-1 Branched Cover:* $J(a) := a + a^{-1}$ defines a degree-$2$ holomorphic branched cover $J : \mathbb{CP}^1 \to \mathbb{CP}^1$ with deck involution $\iota_{\mathrm{inv}}(a) = a^{-1}$, branched **exactly** at $a = \pm 1$ ($J'(\pm 1) = 0, J''(\pm 1) = \pm 2 \neq 0$, branch values $w = \pm 2$). It maps $S^1 = \{|a| = 1\}$ two-to-one onto $[-2, 2]$ ($J(e^{i\theta}) = 2\cos\theta$), maps $\{|a| > 1\}$ and $\{|a| < 1\}$ each biholomorphically onto $\mathbb{CP}^1 \setminus [-2, 2]$, and maps every circle $|a| = \rho \neq 1$ onto the exact **Bernstein–Szegő–Joukowsky ellipse**
     $$J(\rho e^{i\theta}) \;=\; \bigl(\rho + \rho^{-1}\bigr)\cos\theta \;+\; i\bigl(\rho - \rho^{-1}\bigr)\sin\theta \qquad (\text{foci } \pm 2,\; \text{Padé decay rate } \rho^{-2n}). \tag{1.2}$$
     *Moreover, $J$ and its inverse $J^{-1}(w) = \frac{w + \sqrt{w^2 - 4}}{2}$ possess the exact rational Schwarzians (Check `1.2`):*
     $$\boxed{\;\{J, a\} \;=\; -\frac{6}{(a^2 - 1)^2} \;=\; -\frac{3/2}{(a \mp 1)^2} \pm \frac{3/2}{a \mp 1} + O(1), \qquad \{J^{-1}, w\} \;=\; +\frac{6}{(w^2 - 4)^2} \;=\; +\frac{3/8}{(w \mp 2)^2} \mp \frac{3/16}{w \mp 2} + O(1),\;} \tag{1.3}$$
     *realizing the exact simple-critical-point residue $-\frac{3}{2}$ and exact inverse square-root branch-point residue $+\frac{3}{8}$ of Theorem 2.2(3)!*
   - *Rank 2 — Trivial Constant Collapse:* $a \cdot a^{-1} \equiv 1$ collapses the entire 2D operand fiber $\mathbb{C}^\times$ to the single point $\{1\}$.
   - *Rank 3 — Steiner's Function:* $S(a) := a^{1/a} = e^{(\ln a)/a}$ on $\mathbb{C} \setminus (-\infty, 0]$ has derivative $S'(a) = a^{1/a}\frac{1 - \ln a}{a^2}$ and **unique** critical point $a_* = e = \Lambda(1)^{-1}$, attaining its strict global maximum $S(e) = e^{1/e} = \exp(\Lambda(1))$ with $S''(e) = -e^{1/e - 3} < 0$.

3. **Exact Shell–Thron Endpoint Duality Unifying $b = a$ and $b = a^{-1}$ (`[PROVED (unconditional)]` + `[CITED]` Shell/Thron + `[NUMERICAL]`, Check `1.3`, `max_err = 2.002e-146`):**
   *Under the single coordinate inversion $\iota_{\mathrm{inv}}(w) := w^{-1}$ on $\mathbb{C} \setminus (-\infty, 0]$ (where $\ln(w^{-1}) = -\ln w$), the Rank-3 Diagonal and Complex-Inverse collapses are **EXACT RECIPROCAL DUALS**, and under $a = e^u$ ($u \in \mathbb{C}$), Steiner's function is **LITERALLY** the exponential of Paper 23's universal saddle-point function $\Lambda(u) := u e^{-u}$:*
   $$\boxed{\;S(w^{-1}) \;=\; (w^{-1})^w \;=\; w^{-w} \;=\; f_-(w) \;=\; \bigl(f_+(w)\bigr)^{-1}, \qquad S(e^u) \;=\; \exp\!\bigl(u e^{-u}\bigr) \;=\; \exp\!\bigl(\Lambda(u)\bigr).\;} \tag{1.4}$$
   *Consequently:*
   - *Inversion $w \mapsto w^{-1}$ swaps the unique critical points $e^{-1} = \Lambda(1) \longleftrightarrow e = \Lambda(1)^{-1}$ and maps the diagonal minimum $f_+(e^{-1}) = e^{-1/e}$ to the Steiner / reciprocal-diagonal maximum $S(e) = f_-(e^{-1}) = e^{1/e} = \exp(\Lambda(+1))$.*
   - *The ENTIRE complex **Shell–Thron tetration convergence region** $\mathcal{R}_{\mathrm{ST}} = \exp(\Lambda(\overline{\mathbb{D}}))$ ([`lawvere_borel_lagrange_duality_5d.md`](file:///D:/Math/operator_theory/theorems/lawvere_borel_lagrange_duality_5d.md) Thm. II.1(4)) is **IDENTICALLY** the image of the unit logarithmic disk $\{a = e^u : |u| \le 1\}$ under Steiner's Complex-Inverse collapse $S(a) = a^{1/a}$, with the dual critical-point pair $\{e^{-1}, e\}$ mapping directly to **BOTH** real Shell–Thron endpoints:*
     $$\boxed{\;\mathcal{R}_{\mathrm{ST}} \;=\; S\!\bigl(\exp(\overline{\mathbb{D}})\bigr) \;=\; \bigl\{a^{1/a} : |\ln a| \le 1\bigr\}, \qquad S(e^{-1}) = e^{-e} = \exp\!\bigl(\Lambda(-1)\bigr), \qquad S(e) = e^{1/e} = \exp\!\bigl(\Lambda(+1)\bigr).\;} \tag{1.5}$$

*Proof.*
(1)–(2) Direct differentiation of $e^{\pm a\ln a}$, $a + a^{-1}$, and $e^{(\ln a)/a}$ (`SymPy` Checks `1.1–1.2`); for (1.3), $J'(a) = (a^2 - 1)/a^2$, $J''(a)/J'(a) = \frac{2}{a(a^2 - 1)}$, whence $\{J, a\} = \left(\frac{2}{a(a^2-1)}\right)' - \frac{2}{a^2(a^2-1)^2} = -\frac{6}{(a^2-1)^2}$, and Exact Inversion Duality (Theorem 2.1(2)) gives $\{J^{-1}, w\} = \frac{6}{(a^2-1)^2} \cdot \frac{a^4}{(a^2-1)^2} = \frac{6}{(a - a^{-1})^4} = \frac{6}{(w^2 - 4)^2}$ since $w^2 - 4 = (a - a^{-1})^2$.
(3) On $\mathbb{C} \setminus (-\infty, 0]$, $\ln(w^{-1}) = -\ln w$, so $S(w^{-1}) = \exp(w\ln(w^{-1})) = \exp(-w\ln w) = f_-(w) = f_+(w)^{-1}$. Setting $a = e^u$ gives $S(e^u) = \exp(u e^{-u}) = \exp(\Lambda(u))$; evaluating at $u = \pm 1$ yields $S(e) = e^{1/e}$ and $S(e^{-1}) = e^{-e}$, while for any $|u| \le 1$, $c := S(e^u)$ satisfies $c^{e^u} = \exp(e^u \cdot u e^{-u}) = e^u$ with multiplier $|e^u \ln c| = |u| \le 1$ (certified at $u = e^{0.7 i}$ to `2.002e-146`, Check `1.3`). $\blacksquare$

---

### 1.2 Theorem 1.2: Conjugate / Hermitian Collapse ($b = \bar{a}$), `[NULL]` Holomorphicity Wall, & Exact CR / Bishop / Levi Geometry

**Theorem 1.2 (Conjugate / Hermitian Collapse $b = \bar{a}$, Unconditional `[NULL]` Non-Holomorphicity, Isolated Elliptic Bishop Complex Tangent $\gamma_B = 0$, & Exact Levi Form of $w = a^{\bar{a}}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Bishop 1965 + `[NULL]`, Check `1.4`).**
*On the Hermitian collapse $b = \bar{a}$ ($a = x + i y \in \mathbb{C} \setminus (-\infty, 0]$), Rank 1 gives $2\operatorname{Re} a$, Rank 2 gives the Euclidean norm-squared $a\bar{a} = |a|^2 = x^2 + y^2$ (Wick-rotating to the $s = -2$ Lorentzian form $\eta(X, X)$), and Rank 3 gives $h(a) := a^{\bar{a}} = \exp(\bar{a}\ln a)$.*

1. **Exact Wirtinger Derivatives & Unconditional `[NULL]` Holomorphicity Obstruction (Check `1.4`):**
   $$\boxed{\;\frac{\partial}{\partial a}\bigl(a^{\bar{a}}\bigr) \;=\; a^{\bar{a}}\,\frac{\bar{a}}{a}, \qquad \frac{\partial}{\partial\bar{a}}\bigl(a^{\bar{a}}\bigr) \;=\; a^{\bar{a}}\,\ln a, \qquad \frac{\partial^2}{\partial a\,\partial\bar{a}}\bigl(a^{\bar{a}}\bigr) \;=\; a^{\bar{a}}\,\frac{1 + \bar{a}\ln a}{a}.\;} \tag{1.6}$$
   *Since $a^{\bar{a}} \neq 0$ everywhere on $\mathbb{C} \setminus (-\infty, 0]$, $\bar{\partial}(a^{\bar{a}}) = 0 \iff \ln a = 0 \iff a = 1$ (a single isolated point!). Hence $a^{\bar{a}}$ is **NOWHERE holomorphic on any non-empty open subset of $\mathbb{C}$** (`[NULL]` for holomorphicity!).*

2. **Exact Real-Analytic CR & Bishop Complex-Tangent Structure of the Graph $\Gamma := \{(a, w) : w = a^{\bar{a}}\} \subset \mathbb{C}^2$ (Check `1.4`):**
   *Viewed as a real-analytic 2-dimensional submanifold $\Gamma \subset \mathbb{C}^2$ (real codimension $2$):*
   - *At **EVERY** point $a \neq 1$, $\partial_{\bar{a}} h(a) \neq 0$ forces $T^{\mathbb{C}}_{(a, h(a))}\Gamma = \{0\}$ ($\dim_{\mathbb{C}} = 0$), so **$\Gamma \setminus \{(1, 1)\}$ is everywhere TOTALLY REAL**.*
   - *At the **UNIQUE** point $(1, 1) \in \Gamma$, $\partial_{\bar{a}} h(1) = 0$ and $\partial_a h(1) = 1$, creating an **isolated complex tangent** $T^{\mathbb{C}}_{(1, 1)}\Gamma = \mathbb{C}(\partial_a + \partial_w)$ ($\dim_{\mathbb{C}} = 1$). Expanding $a = 1 + \zeta$ around $\zeta = 0$ yields the exact third-order normal form (`SymPy` Check `1.4`):*
     $$\boxed{\;h(1 + \zeta) \;=\; 1 \;+\; \zeta \;+\; |\zeta|^2 \;+\; \frac{1}{2}\,\zeta^2\bar{\zeta} \;+\; O\bigl(|\zeta|^4\bigr)\;} \tag{1.7}$$
     *(both quadratic pure terms $\zeta^2, \bar{\zeta}^2$ AND the cubic holomorphic term $\zeta^3$ cancel identically!). In biholomorphic coordinates $(z_1, z_2) := (a - 1,\; w - a)$, $\Gamma$ takes the canonical Bishop form $z_2 = |z_1|^2 + O(|z_1|^3)$ with **exact Bishop invariant $\gamma_B = \mathbf{0} < \frac{1}{2}$** — a **strictly elliptic (circular/umbilic) Bishop point**, so by Bishop's Theorem (`[CITED]`) $\Gamma$ bounds a canonical local 1-parameter family of analytic disks shrinking to $(1, 1)$!*

3. **Exact Levi Form & Levi-Flat Wall of the Associated Real-Analytic CR 3-Hypersurface $\Sigma_{\mathrm{mod}} \subset \mathbb{C}^2$ (Check `1.4`):**
   *Lifting the modulus relation $|w| = |a^{\bar{a}}|$ to the smooth real-analytic CR 3-hypersurface $\Sigma_{\mathrm{mod}} := \{(a, w) \in (\mathbb{C} \setminus (-\infty, 0]) \times \mathbb{C}^\times : \tilde{\rho}(a, w) := \ln|w| - \operatorname{Re}(\bar{a}\ln a) = 0\}$ (real codimension $1$, CR dimension $1$), the complex tangent bundle is $T^{(1,0)}_{(a,w)}\Sigma_{\mathrm{mod}} = \{\xi_1\partial_a + \xi_2\partial_w : \xi_2 = 2w(\partial_a u)\xi_1\}$ ($u(a) := \operatorname{Re}(\bar{a}\ln a)$), and its **exact Levi form** is:*
   $$\boxed{\;\mathcal{L}_{\tilde{\rho}}(\xi, \xi) \;=\; -\frac{\partial^2 u}{\partial a\,\partial\bar{a}}\,|\xi_1|^2 \;=\; -\frac{\operatorname{Re} a}{|a|^2}\,|\xi_1|^2 \;=\; -\operatorname{Re}\!\left(\frac{1}{a}\right)|\xi_1|^2.\;} \tag{1.8}$$
   *Consequently, $\Sigma_{\mathrm{mod}}$ exhibits an exact three-regime pseudoconvexity transition across the imaginary axis:*
   - *$\operatorname{Re} a > 0$: $\mathcal{L}_{\tilde{\rho}} < 0$ (**strictly pseudoconvex** on the interior $|w| < |a^{\bar{a}}|$);*
   - *$\operatorname{Re} a = 0$ ($a = i y, y \neq 0$): **EXACT LEVI-FLAT WALL** $\mathcal{L}_{\tilde{\rho}} \equiv 0$ (where $u(iy) = \frac{\pi}{2}|y|$ is linear/harmonic along the axis!);*
   - *$\operatorname{Re} a < 0$ (off $(-\infty, 0]$): $\mathcal{L}_{\tilde{\rho}} > 0$ (**exact Levi sign flip** — strictly pseudoconvex on $|w| > |a^{\bar{a}}|$)!*
   *(Similarly, for the imaginary-part hypersurface $\Sigma_{\mathrm{Im}} := \{\phi(a, w) := \operatorname{Im}(w - a^{\bar{a}}) = 0\}$, the exact Levi form is $\mathcal{L}_\phi(\xi, \xi) = -\operatorname{Im}\!\bigl(a^{\bar{a}}\frac{1 + \bar{a}\ln a}{a}\bigr)|\xi_1|^2$, which vanishes at $(1, 1)$ while $\mathcal{L}_{\operatorname{Re}(w - a^{\bar{a}})} = -|\xi_1|^2 < 0$.)*

*Proof.*
(1) Writing $a = x + iy$, $\bar{a} = x - iy$ and applying $\partial_a = \frac{1}{2}(\partial_x - i\partial_y)$, $\partial_{\bar{a}} = \frac{1}{2}(\partial_x + i\partial_y)$ directly to $e^{\bar{a}\ln a}$ yields (1.6) identically (`SymPy` Check `1.4`; confirmed to `4.6e-68` via finite differences at $a = 2 + 3i$).
(2) A $(1, 0)$ tangent vector $V = \alpha\partial_a + \beta\partial_w$ belongs to $T^{\mathbb{C}}\Gamma$ iff $V(w - h) = \beta - (\partial_a h)\alpha = 0$ and $V(\bar{w} - \bar{h}) = -\overline{(\partial_{\bar{a}} h)}\,\alpha = 0$. Thus $\dim_{\mathbb{C}} T^{\mathbb{C}}\Gamma = 0$ whenever $\partial_{\bar{a}} h \neq 0$ ($a \neq 1$), and $\dim_{\mathbb{C}} T^{\mathbb{C}}\Gamma = 1$ at $a = 1$. Expanding $(1 + \bar{\zeta})\ln(1 + \zeta) = \zeta + \zeta\bar{\zeta} - \frac{1}{2}\zeta^2 - \frac{1}{2}\zeta^2\bar{\zeta} + \frac{1}{3}\zeta^3 + O(4)$ and exponentiating cancels $\zeta^2$ ($-\frac{1}{2} + \frac{1}{2} = 0$) and $\zeta^3$ ($\frac{1}{3} - \frac{1}{2} + \frac{1}{6} = 0$), yielding (1.7) and $\gamma_B = 0$ (`SymPy` Check `1.4`).
(3) Because $\ln|w| = \frac{1}{2}(\ln w + \ln\bar{w})$ is pluriharmonic on $\mathbb{C}^\times$, $\partial_w\partial_{\bar{w}}\tilde{\rho} = \partial_a\partial_{\bar{w}}\tilde{\rho} = 0$, leaving $\mathcal{L}_{\tilde{\rho}}(\xi, \xi) = -(\partial_a\partial_{\bar{a}} u)|\xi_1|^2$. Since $u = \frac{1}{2}(\bar{a}\ln a + a\ln\bar{a})$, $\partial_a u = \frac{1}{2}(\frac{\bar{a}}{a} + \ln\bar{a})$ and $\partial_a\partial_{\bar{a}} u = \frac{1}{2}(\frac{1}{a} + \frac{1}{\bar{a}}) = \frac{\operatorname{Re} a}{|a|^2}$, proving (1.8) (`SymPy` Check `1.4`). $\blacksquare$

---

## Part II — Front 2: $\mathbb{C}^\times$ Hopf Reduction ($\mathcal{M}_7/\mathbb{C}^\times \to \mathbb{CP}^1$) & $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse ($J^3\mathcal{M}_7 / \operatorname{PSL}_2(\mathbb{C})$)

### 2.1 Theorem 2.1: $\mathbb{C}^\times$ Hopf Reduction & $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse

**Theorem 2.1 ($\mathbb{C}^\times$ Hopf Reduction, Rank-3 Scale-Breaking `[NULL]`, & $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse $J^3_{\mathrm{reg}}/\operatorname{PSL}_2(\mathbb{C})$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Cayley/Schwarz + `[NULL]`, Checks `2.1–2.2`).**

1. **$\mathbb{C}^\times$ Hopf Reduction $\mathcal{M}_7/\mathbb{C}^\times \to \mathbb{CP}^1$ & $S^1$ Hopf Fibration (Check `2.1`):**
   *On the punctured operand bundle $\mathcal{M}_7^\circ := \mathbb{R}^3_{(s, u, r)} \times (\mathbb{C}^2 \setminus \{(0, 0)\})$, the diagonal $\mathbb{C}^\times$-dilation $\lambda\cdot(a, b) = (\lambda a, \lambda b)$ drops real dimension from $7$ to $5$:*
   $$\boxed{\;\mathcal{M}_7^\circ / \mathbb{C}^\times \;=\; \mathbb{R}^3_{(s, u, r)} \times \mathbb{CP}^1_{[a : b]} \qquad \bigl(z := a/b \in \mathbb{CP}^1\bigr).\;} \tag{2.1}$$
   *Restricting to the Hermitian Rank-2 unit sphere $S^3 = \{a\bar{a} + b\bar{b} = 1\}$ reduces the quotient group to $U(1) = S^1$ ($\lambda = e^{i\theta}$), realizing the exact **Hopf fibration** $\pi_H : S^3 \to S^2 \cong \mathbb{CP}^1$, $\pi_H(a, b) = (2\operatorname{Re}(a\bar{b}), 2\operatorname{Im}(a\bar{b}), |a|^2 - |b|^2)$ with $|\pi_H(a, b)|^2 = (|a|^2 + |b|^2)^2 = 1$ and normalized Fubini–Study Kähler form $\omega_{\mathrm{FS}} = \frac{i}{2\pi}\frac{dz\wedge d\bar{z}}{(1 + |z|^2)^2}$ ($\int_{\mathbb{CP}^1}\omega_{\mathrm{FS}} = 1 = c_1(\mathcal{O}(1))$, Check `2.1`).*
   - *Rank-Homogeneity Stratification & Honest Rank-3 `[NULL]` Wall:* *Rank-1 ratios $\frac{a + b}{a - b} = \frac{z + 1}{z - 1}$ descend strictly as functions on $\mathbb{CP}^1$; Rank-2 products $ab \mapsto \lambda^2 ab$ descend as holomorphic sections of $\mathcal{O}_{\mathbb{CP}^1}(2)$; **Rank-3 exponentiation $a^b$ breaks $\mathbb{C}^\times$-equivariance completely** ($(\lambda a)^{\lambda b} = \lambda^{\lambda b} a^{\lambda b}$ cannot factor as $\lambda^k a^b$ for any $k \in \mathbb{Z}$ — **`[NULL]`** for descending Rank 3 to any line bundle $\mathcal{O}(k)$ over $\mathbb{CP}^1$!).*

2. **$\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Jet Collapse ($J^3_{\mathrm{reg}}(\mathbb{C}, \mathbb{C}) / \operatorname{PSL}_2(\mathbb{C}) \cong \mathbb{C}_z \times \mathbb{C}_S$, Check `2.2`):**
   *Let $J^3_{\mathrm{reg}}(\mathbb{C}, \mathbb{C}) = \{(z; f_0, f_1, f_2, f_3) : f_1 \neq 0\}$ be the bundle of regular holomorphic 3-jets ($\dim_{\mathbb{C}} = 5$, $\dim_{\mathbb{R}} = 10$). Left post-composition $f \mapsto M \circ f$ by $M(w) = \frac{\alpha w + \beta}{\gamma w + \delta} \in \operatorname{PSL}_2(\mathbb{C})$ ($\alpha\delta - \beta\gamma = 1$) acts **FREELY AND TRANSITIVELY** on every 2-jet fiber $(f_0, f_1, f_2)$: for each $(f_0, f_1, f_2)$ with $f_1 \neq 0$, the unique Möbius map $M_{\mathrm{can}}(w) := \frac{w - f_0}{f_1 + \frac{f_2}{2 f_1}(w - f_0)} \in \operatorname{PSL}_2(\mathbb{C})$ normalizes $(f_0, f_1, f_2) \mapsto (0, 1, 0)$ and expands identically as*
   $$\boxed{\;M_{\mathrm{can}}\bigl(f(z + \varepsilon)\bigr) \;=\; \varepsilon \;+\; \frac{1}{6}\,\{f, z\}\,\varepsilon^3 \;+\; O(\varepsilon^4), \qquad \{f, z\} \;:=\; \frac{f'''(z)}{f'(z)} - \frac{3}{2}\left(\frac{f''(z)}{f'(z)}\right)^2.\;} \tag{2.2}$$
   *Consequently (`SymPy` Check `2.2`, all 4 identities identically `0`):*
   - **(Quotient Collapse & Uniqueness):** *$J^3_{\mathrm{reg}} / \operatorname{PSL}_2(\mathbb{C}) \cong \mathbb{C}_z \times \mathbb{C}_S$ (dropping fiber complex dimension $4 \to 1$, real dimension by $6 = \dim_{\mathbb{R}}\operatorname{PSL}_2(\mathbb{C})$); $\{f, z\}$ is the **unique** generating differential invariant of order $3$, with $\{M \circ f, z\} \equiv \{f, z\}$ for ALL $M \in \operatorname{PSL}_2(\mathbb{C})$ and $\{f, z\} \equiv 0 \iff f \in \operatorname{PSL}_2(\mathbb{C})$.*
   - **(Cayley Cocycle):** *For all regular compositions $g \circ f$,*
     $$\{g \circ f, z\} \;=\; \{g, f(z)\}\,\bigl(f'(z)\bigr)^2 \;+\; \{f, z\}. \tag{2.3}$$
   - **(Exact Inversion Duality):** *Setting $g = f^{-1}$ in (2.3) yields unconditionally:*
     $$\boxed{\;\{f^{-1}, w\} \;=\; -\frac{\{f, z\}}{\bigl(f'(z)\bigr)^2} \qquad \bigl(w = f(z)\bigr).\;} \tag{2.4}$$

*Proof.* Direct algebra from (2.1)–(2.2); all four identities in (2.2)–(2.4) are certified symbolically with `0` residual in `SymPy` (Checks `2.1–2.2`). $\blacksquare$

---

### 2.2 Theorem 2.2: Exact Flagship 5D/7D Schwarzian Atlas, Universal $+\frac{3}{8}$ Fuchsian Branch-Point Law, & ODE–Schwarzian Unification

**Theorem 2.2 (Complete Closed-Form 5D/7D Schwarzian Atlas, Universal $+\frac{3}{8}$ Branch-Point Law, & 135-dps ODE–Schwarzian Unification; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]`, Checks `2.3–2.5`).**

1. **Exact Closed-Form Schwarzians Across All Flagship 5D/7D Slices (Check `2.3`, `SymPy` exact + 135-dps Cauchy `max_err = 8.897e-143`):**

   | 5D/7D Slice & Function | Definition | Exact Closed-Form Schwarzian $\{f, x\}$ | Notable Exact Specializations |
   |---|---|---|---|
   | **$s = -1$ Möbius / Homographic Charts** | $M(x) = \frac{\alpha x + \beta}{\gamma x + \delta}$, $A_{-1,q}^{\mathrm{BC}}(x, b)$, $R_{a,b}^{(-1,\mathrm{BC})}(x)$, $F_{b,c}(x, u) = \frac{x+u+bxu}{1-cxu}$, $v_q(x) = (1-q) + qx$, $\Phi_{0,2}^{\mathrm{BC}}(x) = 1 - x^{-1}$ | **$\equiv 0$** | Exact $\operatorname{PSL}_2(\mathbb{C})$ zero locus! |
   | **$s = -1$ Box–Cox Picard Generator** *(honest distinction!)* | $\Phi_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln\bigl((1-q) + q x\bigr)$ & inverse $(\Phi_{-1,q}^{\mathrm{BC}})^{-1}(w) = \frac{e^{qw} - (1-q)}{q}$ | $\{\Phi_{-1,q}^{\mathrm{BC}}, x\} = \dfrac{q^2}{2\bigl((1-q)+qx\bigr)^2}$, $\{(\Phi_{-1,q}^{\mathrm{BC}})^{-1}, w\} = -\dfrac{q^2}{2}$ | Logarithmic generator has nonzero rational Schwarzian; its exponential chart $v_q = e^{q\Phi_{-1,q}^{\mathrm{BC}}}$ has $\{v_q, x\} \equiv 0$! |
   | **$s = 0$ Strip-3 & Box–Cox** | $e^x$,\; $\ln x$,\; $\Phi_{0,q}^{\mathrm{BC}}(x) = \frac{x^{1-q} - 1}{1 - q}$ | $\{e^x, x\} = -\dfrac{1}{2}$,\; $\{\ln x, x\} = \dfrac{1}{2 x^2}$,\; $\{\Phi_{0,q}^{\mathrm{BC}}, x\} = \dfrac{q(2 - q)}{2 x^2}$ | Vanishes iff $q \in \{0, 2\}$ (identity $x$ & harmonic Möbius $1 - x^{-1}$)! |
   | **$s = +1$ Construction A** | $\Phi_{1,q}(x) = (1 - q)x + q\ln x$ & inverse $\Phi_{1,q}^{-1}(w) = \alpha^{-1} W_0(\alpha e^{w/q})$ | $\{\Phi_{1,q}, x\} = \dfrac{q\bigl(4(1-q)x + q\bigr)}{2 x^2\bigl((1-q)x + q\bigr)^2}$,\; $\{\Phi_{1,q}^{-1}, w\} = -\dfrac{q\bigl(4(1-q)x + q\bigr)}{2\bigl((1-q)x + q\bigr)^4}$ | Pole $-\frac{3/2}{(x + c_q)^2}$ at off-carrier zero $x = -c_q = -\frac{q}{1-q}$; interpolates $0\,(q=0)$ to $\frac{1}{2x^2}\,(q=1)$! |
   | **$s = -2$ Conic / Relativistic** | $\Phi_{-2,q}'(x) = \bigl((1-q) + q x^2\bigr)^{-1/2}$, curvature $K_q := -\dfrac{q}{1 - q}$ | $\{\Phi_{-2,q}, x\} = \dfrac{q^2 x^2 - 2 q(1 - q)}{2\bigl((1-q) + q x^2\bigr)^2} = \dfrac{K_q\bigl(2 + K_q x^2\bigr)}{2\bigl(1 - K_q x^2\bigr)^2}$ | **$\{\Phi_{-2,q}, 0\} \equiv K_q = \frac{1}{3}\Lambda_{\mathrm{cosmo}}(q)$** (literally the $\mathrm{dS}_4/\mathrm{AdS}_4$ sectional curvature at the origin!!); $\frac{1}{2x^2}$ at $q=1$! |

2. **Exact Closed-Form Schwarzians of the Super-Root Tower $N_1, W_1$ and $N_2, W_2$ (Check `2.4`, `SymPy` exact + 142-dps `err_SW2_reg = 5.22e-143`):**
   - *Depth 1 ($N_1(t) = t e^t$, $W_1 = N_1^{-1}$):*
     $$\boxed{\;\{N_1, t\} \;=\; -\frac{t^2 + 4 t + 6}{2(t + 1)^2} \;=\; -\frac{1}{2} - \frac{1}{t + 1} - \frac{3/2}{(t + 1)^2},\qquad \{W_1, x\} \;=\; \frac{t^2 + 4 t + 6}{2 e^{2 t}(t + 1)^4} \;=\; \frac{W_1(x)^2\bigl(W_1(x)^2 + 4 W_1(x) + 6\bigr)}{2 x^2\bigl(1 + W_1(x)\bigr)^4}.\;} \tag{2.5}$$
   - *Depth 2 ($N_2(t) = t e^{t e^t}$, $W_2 = N_2^{-1}$, $E := e^t$, $R_2(t) := 1 + t(1+t)e^t$):*
     $$\boxed{\;\{N_2, t\} \;=\; \frac{P_2(t, e^t)}{2\,R_2(t)^2}, \qquad \{W_2, x\} \;=\; \frac{-P_2(W_2, e^{W_2})}{2\,e^{2 W_2 e^{W_2}}\,R_2(W_2)^4} \;=\; \frac{-W_2^2\,P_2(W_2, e^{W_2})}{2\,x^2\,R_2(W_2)^4},\;} \tag{2.6}$$
     *where $P_2(t, E)$ is the exact degree-$4$ exponential polynomial (`SymPy` Check `2.4`):*
     $$P_2(t, E) \;=\; -t^2(t + 1)^4 E^4 \;-\; 4 t(t + 1)^3 E^3 \;-\; \bigl(t^4 + 4 t^3 + 12 t^2 + 12 t + 6\bigr) E^2 \;+\; 2\bigl(t^2 + 6 t + 6\bigr) E. \tag{2.7}$$

3. **Universal Fuchsian Square-Root Branch-Point Law (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `2.4`):**
   *Let $N(t)$ be **ANY** holomorphic function near a critical point $t_*$ of order $p - 1 \ge 1$ ($N(t) = x_* + c_p(t - t_*)^p + O((t - t_*)^{p+1})$, $c_p \neq 0$), and let $W = N^{-1}$ be any local branch of its inverse near $x_* = N(t_*)$. Then $\{W, x\}$ has a universal leading double pole matching the Fuchsian indicial exponent $\alpha = 1/p$:*
   $$\{W, x\} \;=\; \frac{1 - p^{-2}}{2(x - x_*)^2} \;+\; O\!\left((x - x_*)^{-2 + 1/p}\right). \tag{2.8}$$
   *In particular, at **EVERY simple critical point** ($p = 2$, $N'(t_*) = 0, N''(t_*) \neq 0$ — including $t_* = -1$ for $W_1$, Track D's $t_*^{(2)}$ for $W_2$, and every simple critical point of $N_m$ for all $m \ge 1$!), the fractional $(x - x_*)^{-3/2}$ term **CANCELS IDENTICALLY**, leaving the **exact universal $+\frac{3}{8}$ double-pole law**:*
   $$\boxed{\;\{W_m, x\} \;=\; \frac{3/8}{(x - x_*)^2} \;+\; O\!\left((x - x_*)^{-1}\right) \qquad \left(\frac{1 - \alpha^2}{2}\Big|_{\alpha = 1/2} = \frac{3}{8}\right).\;} \tag{2.9}$$
   - *Symbolic $W_1$ Puiseux Certification at $x_* = -e^{-1}$ (`SymPy` Check `2.4`):* Setting $s := \sqrt{2 e(x + e^{-1})}$,
     $$(x + e^{-1})^2 \{W_1, x\} \;=\; \frac{3}{8} + 0\cdot s + \frac{1}{16} s^2 - \frac{4}{45} s^3 + O(s^4) \;\Longrightarrow\; \{W_1, x\} \;=\; \frac{3/8}{(x + e^{-1})^2} + \frac{e/8}{x + e^{-1}} - \frac{8\sqrt{2}\,e^{3/2}}{45(x + e^{-1})^{1/2}} + O(1)$$
     *(note the genuine non-meromorphic square-root term $-\frac{8\sqrt{2} e^{3/2}}{45}(x + e^{-1})^{-1/2}$ at order $-\frac{1}{2}$ — `[NULL]` for single-valued meromorphicity of $\{W_1, x\}$ at $-e^{-1}$ despite its single-valued principal part!).*
   - *136-dps $W_2$ Certification at Track D's Primary Conjugate Branch Point $z_{2, 1}$ (`|z_{2,1}| = 0.449544113030792...`, Check `2.4`):* Evaluating $(N_2(t_*^{(2)} + \delta) - z_{2,1})^2\{W_2, N_2(t_*^{(2)} + \delta)\}$ at $|\delta| = \sqrt{2}\cdot 10^{-68}$ (280 dps) certifies $\bigl|(x - z_{2,1})^2 \{W_2, x\} - \frac{3}{8}\bigr| = \mathbf{6.69 \times 10^{-137}}$ and confirms exact cancellation of the $(x - z_{2,1})^{-3/2}$ term!

4. **Exact ODE–Schwarzian Unification (151-dps Certifications, Check `2.5`):**
   *For any linear ODE $y'' + p(z) y' + q(z) y = 0$ with linearly independent solutions $y_1, y_2$, the ratio $f = y_2/y_1$ obeys $\{f, z\} = 2 q(z) - p'(z) - \frac{1}{2} p(z)^2$ (`[CITED]` Schwarz–Cayley). Applied to our two flagship ODE systems (independently certified via direct Cauchy-circle differentiation of $f$ with NO ODE shortcut!):*
   - **Paper 20's Airy Ratio** ($y'' - z y = 0$, $f_{\mathrm{Ai}}(z) := \operatorname{Bi}(z)/\operatorname{Ai}(z)$):
     $$\boxed{\;\{f_{\mathrm{Ai}}, z\} \;=\; -2 z \qquad \bigl(\text{155-dps check across } z \in \{0.7, -1.3, 0.5 + 0.8 i\}:\; \text{max err } \mathbf{9.408 \times 10^{-153}}\bigr).\;} \tag{2.10}$$
   - **Agent 5 / Master Orbifold's Legendre Elliptic Ratio** ($\lambda(1-\lambda) y'' + (1-2\lambda) y' - \frac{1}{4} y = 0$, $\tau(\lambda) := i K(1-\lambda)/K(\lambda)$):
     $$\boxed{\;\{\tau(\lambda), \lambda\} \;=\; \frac{1 - \lambda + \lambda^2}{2\lambda^2(1 - \lambda)^2} \qquad \bigl(\text{155-dps check across } \lambda \in \{\tfrac{1}{2}, \tfrac{1}{3}, 0.4 + 0.3 i\}:\; \text{max err } \mathbf{1.292 \times 10^{-151}}\bigr),\;} \tag{2.11}$$
     *exhibiting exact parabolic cusp exponent $\alpha = 0$ (double-pole residue $\frac{1 - 0^2}{2} = +\frac{1}{2}$) at all three singular cusps $\lambda \in \{0, 1, \infty\}$!*

*Proof.*
(1)–(2) Direct symbolic differentiation and exact Inversion Duality (2.4), verified with `0` residual in `SymPy` (Checks `2.3–2.4`). For $s = -2$, writing $R^2 = (1 - q) + q x^2$ gives $\frac{\Phi''}{\Phi'} = -\frac{q x}{R^2}$, whence $\{\Phi_{-2,q}, x\} = \frac{q^2 x^2 - 2q(1-q)}{2 R^4}$; dividing numerator and denominator by $(1 - q)^2$ and substituting $K_q = -\frac{q}{1 - q}$ yields $\frac{K_q(2 + K_q x^2)}{2(1 - K_q x^2)^2}$ immediately.
(3) Let $u := t - t_*$ and $N(t) = x_* + \frac{g_2}{2} u^2 + \frac{g_3}{6} u^3 + O(u^4)$ ($g_2 \neq 0$). Then $\frac{N''}{N'} = \frac{1}{u} + \frac{g_3}{2 g_2} + O(u)$, so $\{N, t\} = -\frac{3/2}{u^2} - \frac{g_3}{2 g_2 u} + O(1)$, while $(N')^2 = g_2^2 u^2(1 + \frac{g_3}{g_2} u + O(u^2))$ and $(x - x_*)^2 = \frac{g_2^2}{4} u^4(1 + \frac{2 g_3}{3 g_2} u + O(u^2))$. By Inversion Duality (2.4):
$$(x - x_*)^2 \{W, x\} \;=\; -(x - x_*)^2\frac{\{N, t\}}{(N'(t))^2} \;=\; \frac{3}{8}\cdot\frac{\bigl(1 + \frac{2 g_3}{3 g_2} u\bigr)\bigl(1 + \frac{g_3}{3 g_2} u\bigr)}{1 + \frac{g_3}{g_2} u} + O(u^2) \;=\; \frac{3}{8} + 0\cdot u + O(u^2),$$
proving **both** the universal $+\frac{3}{8}$ coefficient AND the exact vanishing of the $O(u) = O((x - x_*)^{1/2})$ (i.e. $(x - x_*)^{-3/2}$) term unconditionally! For general order $p \ge 2$, $N(t) = x_* + c_p u^p(1 + O(u))$ gives $\{N, t\} = \frac{1 - p^2}{2 u^2}(1 + O(u))$ and $(x - x_*)^2/(N')^2 = \frac{u^2}{p^2}(1 + O(u))$, multiplying to $\frac{p^2 - 1}{2 p^2} = \frac{1 - p^{-2}}{2}$.
(4) Putting $u = y\exp(\frac{1}{2}\int p)$ converts $y'' + p y' + q y = 0$ to $u'' + P u = 0$ with $P = q - \frac{1}{2} p' - \frac{1}{4} p^2$ without changing $f = y_2/y_1 = u_2/u_1$; constant Wronskian $W = u_1 u_2' - u_2 u_1'$ gives $f' = W/u_1^2 \implies f''/f' = -2 u_1'/u_1 \implies \{f, z\} = -2 u_1''/u_1 = 2 P$, yielding (2.10)–(2.11) (`SymPy` & 155-dps Cauchy Check `2.5`). $\blacksquare$

---

## Part III — Front 3: The Functional-Inversion $\mathbb{Z}/2\mathbb{Z}$ Jet Orbifold ($J^k\mathcal{M}_7 / \iota$) & Exact Babbage Fixed-Point Manifold

Let $J^k_{\mathrm{reg}} := \{(a_1, a_2, \dots, a_k) \in \mathbb{C}^\times \times \mathbb{C}^{k-1}\}$ be the complex $k$-dimensional Nottingham / jet-diffeomorphism group of regular origin-fixing formal $k$-jets $f(z) = \sum_{n=1}^k a_n z^n \pmod{z^{k+1}}$ under composition. Compositional inversion $\iota : f \mapsto f^{-1}$ ($b(f(z)) \equiv z \pmod{z^{k+1}}$) is an exact holomorphic involution ($\iota^2 = \mathrm{id}$) generating the **Functional-Inversion $\mathbb{Z}/2\mathbb{Z}$ Jet Orbifold** $\mathcal{O}_\iota^{(k)} := J^k_{\mathrm{reg}} / \langle\iota\rangle$ (and on $\mathcal{M}_7$: $J^k_{\mathrm{reg}}\mathcal{M}_7 / \iota$).

### 3.1 Theorem 3.1: Order-$7$ Faà di Bruno Jet Inversion & Complete Babbage Fixed-Point Dichotomy

**Theorem 3.1 (Order-$7$ Faà di Bruno / Lagrange–Bürmann Involution $\iota$ & Complete Babbage Fixed-Point Dichotomy on $J^k_{\mathrm{reg}}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.1–3.2`).**

1. **Exact Order-$7$ Jet-Inversion Formulas $\iota(a_1, \dots, a_7) = (b_1, \dots, b_7)$ (Check `3.1`):**
   *By Lagrange–Bürmann reversion $b_n = \frac{1}{n}[z^{n-1}](z/f(z))^n$, the exact formulas through order $k = 7$ are (with Catalan numbers $C_{n-1} = 1, 1, 2, 5, 14, 42, 132$ governing the pure $a_2^{n-1}$ terms, and $\iota^2(a_1, \dots, a_7) \equiv (a_1, \dots, a_7)$ verified symbolically in `SymPy`!):*
   $$\begin{aligned}
   b_1 &= \frac{1}{a_1}, \qquad b_2 = -\frac{a_2}{a_1^3}, \qquad b_3 = \frac{2 a_2^2 - a_1 a_3}{a_1^5}, \qquad b_4 = \frac{-5 a_2^3 + 5 a_1 a_2 a_3 - a_1^2 a_4}{a_1^7}, \\
   b_5 &= \frac{14 a_2^4 - 21 a_1 a_2^2 a_3 + 3 a_1^2 a_3^2 + 6 a_1^2 a_2 a_4 - a_1^3 a_5}{a_1^9}, \\
   b_6 &= \frac{-42 a_2^5 + 84 a_1 a_2^3 a_3 - 28 a_1^2 a_2 a_3^2 - 28 a_1^2 a_2^2 a_4 + 7 a_1^3 a_3 a_4 + 7 a_1^3 a_2 a_5 - a_1^4 a_6}{a_1^{11}}, \\
   b_7 &= \frac{132 a_2^6 - 330 a_1 a_2^4 a_3 + 180 a_1^2 a_2^2 a_3^2 + 120 a_1^2 a_2^3 a_4 - 12 a_1^3 a_3^3 - 72 a_1^3 a_2 a_3 a_4 - 36 a_1^3 a_2^2 a_5 + 4 a_1^4 a_4^2 + 8 a_1^4 a_3 a_5 + 8 a_1^4 a_2 a_6 - a_1^5 a_7}{a_1^{13}}.
   \end{aligned} \tag{3.1}$$

2. **Complete Babbage Fixed-Point Dichotomy $\mathrm{Fix}(\iota) = \mathrm{Fix}_{+1}(\iota) \sqcup \mathrm{Fix}_{-1}(\iota)$ on $J^k_{\mathrm{reg}}$ (for ALL $k \ge 1$, Check `3.2`):**
   *A $k$-jet $f \in J^k_{\mathrm{reg}}$ satisfies Babbage's functional equation $f \circ f \equiv \mathrm{id} \pmod{z^{k+1}}$ only if $a_1^2 = 1$ ($a_1 \in \{+1, -1\}$), splitting the singular locus of $\mathcal{O}_\iota^{(k)}$ into two sharply distinct connected components:*
   - **Branch $+1$ ($a_1 = +1$):** *$\mathrm{Fix}_{+1}(\iota) = \{\mathrm{id}\} = \{(1, 0, \dots, 0)\}$ ($a_n = 0$ for **ALL** $n \ge 2$) — a **unique isolated $0$-dimensional fixed point** of exact complex codimension $k$ in $J^k_{\mathrm{reg}}$ (real codimension $2k$)!*
   - **Branch $-1$ ($a_1 = -1$):** *For **EVERY** $k \ge 1$, the even coefficients $(a_2, a_4, \dots, a_{2\lfloor k/2\rfloor})$ are **COMPLETELY FREE**, while **EVERY odd coefficient $a_{2m+1}$ ($m \ge 1$) is a UNIQUE UNIVERSAL INTEGER POLYNOMIAL** in $\mathbb{Z}[a_2, a_4, \dots, a_{2m}]$! Consequently, $\mathrm{Fix}_{-1}(\iota) \subset J^k_{\mathrm{reg}}$ is a **smooth half-dimensional algebraic fixed-point manifold** of exact complex dimension $\lfloor k/2 \rfloor$ and exact complex codimension $\lceil k/2 \rceil$, canonically isomorphic to $\mathbb{C}^{\lfloor k/2\rfloor}$ via the exact symmetric implicit bijection*
     $$\boxed{\;z + f(z) \;=\; \sum_{r=1}^{\lfloor k/2\rfloor} c_r\,\bigl(z\,f(z)\bigr)^r \pmod{z^{k+1}} \qquad \bigl(c_r \in \mathbb{Z}[a_2, a_4, \dots, a_{2r}]\;\text{unitriangular}\bigr)!\;} \tag{3.2}$$
   - **Certified Exact Universal Babbage Odd Polynomials & Symmetric Invariants (`SymPy` Check `3.2`):**
     $$\boxed{\;\begin{aligned}
     a_3 &\;=\; -a_2^2, \\
     a_5 &\;=\; 2 a_2^4 - 3 a_2 a_4, \\
     a_7 &\;=\; -13 a_2^6 + 18 a_2^3 a_4 - 4 a_2 a_6 - 2 a_4^2, \\
     a_9 &\;=\; 145 a_2^8 - 221 a_2^5 a_4 + 35 a_2^3 a_6 + 50 a_2^2 a_4^2 - 5 a_2 a_8 - 5 a_4 a_6,
     \end{aligned}\;} \tag{3.3}$$
     $$c_1 = -a_2, \qquad c_2 = a_4 - a_2^3, \qquad c_3 = -a_6 + 6 a_2^2 a_4 - 5 a_2^5. \tag{3.4}$$
   - **Exact 1-Parameter Involutive Möbius Model Family:** *Setting $c_r = 0$ for all $r \ge 2$ (equivalently $a_{2m} = a_2^{2m-1}$) in (3.2) cuts out the exact 1-parameter involutive Möbius slice in $\operatorname{PSL}_2(\mathbb{C})$:*
     $$z + f(z) = -a_2 z f(z) \;\Longleftrightarrow\; M_{a_2}(z) \;=\; \frac{-z}{1 + a_2 z} \;=\; -z + a_2 z^2 - a_2^2 z^3 + a_2^3 z^4 - a_2^4 z^5 + \cdots \qquad \bigl(\text{or } \tfrac{-z}{1 - \tilde{a}_2 z} \text{ for } \tilde{a}_2 = -a_2\bigr). \tag{3.5}$$

*Complete Unconditional Proof of Part (2) (including ALL-$m$ Even-Order Vanishing & ALL-$m$ Integrality!).*
- **Branch $+1$:** If $f(z) = z + a_n z^n + O(z^{n+1})$ with $n \ge 2$ minimal such that $a_n \neq 0$, then $f(f(z)) = z + 2 a_n z^n + O(z^{n+1})$, so $[z^n] f(f(z)) = 0 \implies 2 a_n = 0 \implies a_n = 0$, contradiction.
- **Branch $-1$ — Step A (3-Line Associativity Proof of Automatic Even-Order Vanishing $C_{2m} \equiv 0$):** Suppose $f(z) = -z + \sum_{j=2}^{2m} a_j z^j$ already satisfies $f(f(z)) = z + c_{2m} z^{2m} + O(z^{2m+1})$. Computing $f \circ f \circ f$ in two ways via associativity gives
  $$(f \circ f)(f(z)) = f(z) + c_{2m}(-z)^{2m} + O(z^{2m+1}) = f(z) + c_{2m} z^{2m} + O(z^{2m+1}),$$
  $$f((f \circ f)(z)) = f(z) + f'(z)\cdot c_{2m} z^{2m} + O(z^{2m+1}) = f(z) - c_{2m} z^{2m} + O(z^{2m+1}).$$
  Equating coefficients of $z^{2m}$ forces $+c_{2m} = -c_{2m} \implies c_{2m} \equiv 0$ identically! Meanwhile, at odd degree $2m + 1$, $[z^{2m+1}] f(f(z)) = -2 a_{2m+1} + P_{2m+1}(a_2, \dots, a_{2m}) = 0$ solves **uniquely** for $a_{2m+1}$ in terms of $(a_2, a_4, \dots, a_{2m})$.
- **Branch $-1$ — Step B (Unconditional Proof of Universal Integrality $a_{2m+1} \in \mathbb{Z}[a_2, a_4, \dots, a_{2m}]$ for ALL $m \ge 1$!):** Let $R := \mathbb{Z}[a_2, a_4, \dots]$ be the integer polynomial ring in the free even coefficients. Construct $c_m \in \mathbb{Z}[a_2, \dots, a_{2m}]$ and $\tilde{a}_{2m+1} \in \mathbb{Z}[a_2, \dots, a_{2m}]$ simultaneously by induction on $m \ge 1$ so that $\tilde{f}(z) = -z + \sum_{n=2}^\infty \tilde{a}_n z^n$ ($\tilde{a}_{2m} := a_{2m}$) satisfies the **symmetric implicit equation** $z + \tilde{f}(z) = \sum_{r=1}^\infty c_r (z \tilde{f}(z))^r$ in $R[[z]]$:
  - At even degree $2m$: since $(z\tilde{f}(z))^r = O(z^{2r})$, only $1 \le r \le m$ contributes; the $r = m$ term is $(-1)^m c_m$, and for $r < m$, $[z^{2m-r}] \tilde{f}(z)^r$ involves only $\tilde{a}_j$ with $j \le 2m - 2r + 1 \le 2m - 1$ (already in $\mathbb{Z}[a_2, \dots, a_{2m-2}]$!). Thus $a_{2m} = (-1)^m c_m + Q_{2m}$ solves **unitriangularly over $\mathbb{Z}$** as $c_m = (-1)^m(a_{2m} - Q_{2m}) \in \mathbb{Z}[a_2, \dots, a_{2m}]$.
  - At odd degree $2m + 1$: only $1 \le r \le m$ contributes (as $2(m+1) > 2m+1$), and $[z^{2m+1-r}]\tilde{f}(z)^r$ involves only $\tilde{a}_j$ with $j \le 2m - 2r + 2 \le 2m$ (all already in $R$!), so $\tilde{a}_{2m+1} = \sum_{r=1}^m c_r [z^{2m+1-r}]\tilde{f}(z)^r \in \mathbb{Z}[a_2, a_4, \dots, a_{2m}]$ has **pure integer coefficients**!
  - Because $z + w = H(z w)$ is symmetric in $(z, w)$ with $\partial_w(z + w - H(zw))|_{(0,0)} = 1$, uniqueness of the formal implicit solution forces $\tilde{f}(\tilde{f}(z)) \equiv z$ identically! By Step A's uniqueness of the odd coefficients given $(a_2, a_4, \dots)$, we conclude **$a_{2m+1} = \tilde{a}_{2m+1} \in \mathbb{Z}[a_2, a_4, \dots, a_{2m}]$ for EVERY $m \ge 1$**, and $\mathrm{Fix}_{-1}(\iota) \subset J^k_{\mathrm{reg}}$ is an explicit smooth polynomial graph over $\mathbb{C}^{\lfloor k/2 \rfloor}$! $\blacksquare$

---

### 3.2 Theorem 3.2: Mirror Jet Pairing ($N_m \leftrightarrow W_m$) & Exact Schwarzian Anti-Symmetry Law on $\mathrm{Fix}_{-1}(\iota)$

**Theorem 3.2 (Exact Order-$7$ Mirror Jet Pairings $N_m \leftrightarrow W_m$ & Exact Schwarzian Anti-Symmetry Law on the Babbage Locus; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Checks `3.3–3.4`).**

1. **Exact Order-$7$ Mirror Jet Pairings $N_m \leftrightarrow W_m$ ($m = 1, 2, 3, \infty$) & $\sigma$-Conjugacy (Check `3.3`):**
   *Under the jet involution $\iota$, the forward exponential towers $N_m(t) = t e^{N_{m-1}(t)}$ ($N_0(t) = t$, $N_\infty(t) = -W_1(-t)$) pair identically with the Super-Root inverses $W_m(x)$ ($W_\infty(x) = x e^{-x}$):*

   | Depth $m$ | Exact Forward $7$-Jet $N_m[1..7]$ | Exact Mirror Inverse $7$-Jet $W_m = \iota(N_m)[1..7]$ | $\|N_m - W_m\|_7$ | $\|N_m \circ N_m - \mathrm{id}\|_7$ |
   |---|---|---|---|---|
   | **$m = 1$** | $\bigl[1,\, 1,\, \frac{1}{2},\, \frac{1}{6},\, \frac{1}{24},\, \frac{1}{120},\, \frac{1}{720}\bigr]$ | $\bigl[1,\, -1,\, \frac{3}{2},\, -\frac{8}{3},\, \frac{125}{24},\, -\frac{54}{5},\, \frac{16807}{720}\bigr]$ | `26.4834985311` | `9.22147796528` |
   | **$m = 2$** | $\bigl[1,\, 1,\, \frac{3}{2},\, \frac{5}{3},\, \frac{41}{24},\, \frac{49}{30},\, \frac{1057}{720}\bigr]$ | $\bigl[1,\, -1,\, \frac{1}{2},\, \frac{5}{6},\, -\frac{59}{24},\, \frac{259}{120},\, \frac{2311}{720}\bigr]$ | **`5.13464539509`** | `158.141435783` |
   | **$m = 3$** | $\bigl[1,\, 1,\, \frac{3}{2},\, \frac{8}{3},\, \frac{101}{24},\, \frac{63}{10},\, \frac{6607}{720}\bigr]$ | $\bigl[1,\, -1,\, \frac{1}{2},\, -\frac{1}{6},\, \frac{25}{24},\, -\frac{301}{120},\, \frac{1561}{720}\bigr]$ | `12.2376071100` | `327.100522985` |
   | **$m = \infty$** | $\bigl[1,\, 1,\, \frac{3}{2},\, \frac{8}{3},\, \frac{125}{24},\, \frac{54}{5},\, \frac{16807}{720}\bigr]$ | $\bigl[1,\, -1,\, \frac{1}{2},\, -\frac{1}{6},\, \frac{1}{24},\, -\frac{1}{120},\, \frac{1}{720}\bigr]$ | `26.4834985311` | `415.575023655` |

   *Moreover, the sign involution $\sigma(z) := -z \in \mathrm{Fix}_{-1}(\iota)$ conjugates depth $m = 1$ **identically** to the Shell–Thron limit $m = \infty$ while reversing forward and inverse:*
   $$\boxed{\;W_\infty \;=\; \sigma \circ N_1 \circ \sigma, \qquad N_\infty \;=\; \sigma \circ W_1 \circ \sigma \;=\; \iota(W_\infty) \quad\Longrightarrow\quad \|N_1 - W_1\|_k \equiv \|N_\infty - W_\infty\|_k \;\; (\forall\, k \ge 1)!\;} \tag{3.6}$$

2. **Exact Schwarzian Anti-Symmetry Law on the Babbage Locus $\mathrm{Fix}(\iota)$ (Check `3.4`, `SymPy` exact + 142-dps `err = 7.852e-143`):**
   *For **EVERY** holomorphic (or formal) involution $f \in \mathrm{Fix}(\iota)$ ($f \circ f = \mathrm{id}$), the quadratic differential $\mathcal{Q}_f := \{f, z\}\,dz^2$ is **EXACTLY ANTI-INVARIANT** under pullback by $f$:*
   $$\boxed{\;\{f, f(z)\}\,\bigl(f'(z)\bigr)^2 \;+\; \{f, z\} \;=\; 0 \quad\Longleftrightarrow\quad f^*\!\bigl(\{f, z\}\,dz^2\bigr) \;=\; -\{f, z\}\,dz^2.\;} \tag{3.7}$$
   *Expanding $\{f, z\}$ on the universal Branch-$-1$ Babbage manifold $\mathrm{Fix}_{-1}(\iota)$ directly unifies Front 2 (Schwarzian geometry) and Front 3 (Babbage odd-coefficient tower):*
   $$\boxed{\;\{f, z\} \;=\; \underbrace{-6(a_3 + a_2^2)}_{=\,0} \;-\; 24\,c_2\,z \;-\; 60\,c_1 c_2\,z^2 \;+\; 120\bigl(c_3 - c_1^2 c_2\bigr)\,z^3 \;+\; O(z^4),\;} \tag{3.8}$$
   *where $c_1 = -a_2$, $c_2 = a_4 - a_2^3$, $c_3 = -a_6 + 6 a_2^2 a_4 - 5 a_2^5$: the vanishing of $\{f, 0\} = 0$ IS LITERALLY the first Babbage equation $a_3 = -a_2^2$, the leading slope $\{f, z\}'|_{z=0} = -24(a_4 - a_2^3) = -24 c_2$ measures exact departure from the Möbius Babbage slice $M_{a_2}(z) = \frac{-z}{1 + a_2 z}$, and every even Taylor coefficient of $\{f, z\}$ is locked by (3.7)! Certified symbolically through $z^4$ on the general 7-jet AND to `7.852e-143` on the explicit non-Möbius algebraic involution $f(z) = \frac{-2 z}{(1 + \frac{1}{2} z) + \sqrt{(1 + \frac{1}{2} z)^2 + \frac{4}{5} z^3}}$ solving $z + w = -\frac{1}{2} z w + \frac{1}{5} z^2 w^2$ (where $|\{f, 0.15 + 0.07i\}| = 0.663231 \neq 0$, Check `3.4`).*

*Proof.*
(1) Direct exact rational reversion and evaluation in `SymPy` (Check `3.3`); since $W_\infty(x) = x e^{-x} = -(-x)e^{-x} = -N_1(-x)$, $\sigma \circ N_1 \circ \sigma = W_\infty$ and taking $\iota$ yields $N_\infty = \sigma \circ W_1 \circ \sigma$ (as $\sigma^{-1} = \sigma$); since $\sigma$ multiplies the $k$-th coefficient by $(-1)^{k+1}$ (preserving magnitudes), $\|N_1 - W_1\|_k = \|N_\infty - W_\infty\|_k$ for every $k$.
(2) Setting $g = f$ in Cayley's cocycle (2.3) gives $0 = \{\mathrm{id}, z\} = \{f \circ f, z\} = \{f, f(z)\}(f'(z))^2 + \{f, z\}$, proving (3.7). Evaluating at $z = 0$ ($f(0) = 0, f'(0) = -1$) forces $2\{f, 0\} = 0 \implies \{f, 0\} = -6(a_3 + a_2^2) = 0$; substituting (3.3)–(3.4) into $\{f, z\}$ produces (3.8) (`SymPy` Check `3.4`). $\blacksquare$

---

## Part IV — Front 4: Complete Verification Ledger, Consolidated `[NULL]` Atlas, & Honest `[OPEN]` Frontier

### 4.1 Complete Verification Audit (`13/13` PASSED, `0` FAILED in `16.26 s`, Exit Code `0`)

Executed strictly under the 4-thread CPU cap via [`verify_jet_7d_schwarzian_inverse_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_jet_7d_schwarzian_inverse_collapse_5d.py):

| Check | Front & Scope | Method | Certified Metric / Residual | Status |
|---|---|---|---|---|
| **`1.1`** | Holomorphic Diagonal ($b = a$): $a^a, a^{-a}$ | `SymPy` + 145 dps | Exact $a_* = e^{-1}$, $e^{\mp 1/e}$, $f_\pm''(e^{-1}) = \pm e^{1 \mp 1/e}$ | **PASS** |
| **`1.2`** | Complex-Inverse ($b = a^{-1}$): Joukowsky & Steiner | `SymPy` exact | $\{J, a\} = -\frac{6}{(a^2-1)^2}$, $\{J^{-1}, w\} = +\frac{6}{(w^2-4)^2}$, Bernstein ellipse, $S(e) = e^{1/e}$ | **PASS** |
| **`1.3`** | Shell–Thron Endpoint Duality ($b=a \leftrightarrow b=a^{-1}$) | `SymPy` + 145 dps | `max_err = 2.002e-146` across $S(e^{-1}) = e^{-e}, S(e) = e^{1/e}, u = e^{0.7 i}$ | **PASS** |
| **`1.4`** | Hermitian Collapse ($b = \bar{a}$): Wirtinger, Bishop, Levi | `SymPy` + 145 dps | $\bar{\partial}(a^{\bar{a}}) = a^{\bar{a}}\ln a$, $\gamma_B = 0$, $\mathcal{L}_{\tilde{\rho}} = -\frac{\operatorname{Re} a}{|a|^2}|\xi_1|^2$, `err_num = 4.6e-68` | **PASS** |
| **`2.1`** | $\mathbb{C}^\times$ Hopf Reduction & $S^3 \to S^2 \cong \mathbb{CP}^1$ | `SymPy` exact | $|\pi_H|^2 = (|a|^2 + |b|^2)^2$, $U(1)$-invariance, $\int \omega_{\mathrm{FS}} = 1$ | **PASS** |
| **`2.2`** | $\operatorname{PSL}_2(\mathbb{C})$ Schwarzian Invariance, Uniqueness, Cocycle, Duality | `SymPy` exact | All 4 symbolic differential/jet identities identically `0` | **PASS** |
| **`2.3`** | Flagship 5D/7D Schwarzians ($s = -1, 0, +1, -2$) | `SymPy` + 145 dps | `max_err = 8.897e-143`, $\{\Phi_{-2,q}, 0\} = K_q$ | **PASS** |
| **`2.4`** | $W_1/N_1$ & $W_2/N_2$ Schwarzians + Universal $+\frac{3}{8}$ Law | `SymPy` + 145/280 dps | $W_1$ Puiseux exact, `err_SW2_reg = 5.22e-143`, `err_W2_3/8 = 6.69e-137` | **PASS** |
| **`2.5`** | ODE–Schwarzian Unification (Airy & Legendre) | `SymPy` + 155 dps | `err_Airy = 9.408e-153`, `err_Leg = 1.292e-151` | **PASS** |
| **`3.1`** | Order-7 Faà di Bruno / Lagrange–Bürmann $\iota$ | `SymPy` exact | Exact $b_1 \dots b_7$, $a(b) = \mathrm{id}$, LB match, & $\iota^2 = \mathrm{id}$ | **PASS** |
| **`3.2`** | Complete Babbage Dichotomy (Branches $+1$ & $-1$) | `SymPy` exact ($k=9$) | Branch $+1$ isolated; exact $a_3, a_5, a_7, a_9$; $z + f = H(zf)$ & Möbius slice | **PASS** |
| **`3.3`** | Order-7 Mirror Jet Pairings $N_m \leftrightarrow W_m$ ($m = 1, 2, 3, \infty$) | `SymPy` exact | All 4 rational pairings & $\sigma$-conjugacy $W_\infty = \sigma \circ N_1 \circ \sigma$ | **PASS** |
| **`3.4`** | Schwarzian Anti-Symmetry Law on $\mathrm{Fix}_{-1}(\iota)$ | `SymPy` + 145 dps | $S(0) = 0$, $S'(0) = -24 c_2$, non-Möbius `|S|=0.6632`, `err_num = 7.852e-143` | **PASS** |

---

### 4.2 Consolidated `[NULL]` Obstructions & Honest `[OPEN]` Frontier

#### Honest `[NULL]` Boundaries Proved in This Monograph
1. **Hermitian Non-Holomorphicity (`[NULL]`, Thm. 1.2(1)):** On $b = \bar{a}$, $\bar{\partial}(a^{\bar{a}}) = a^{\bar{a}}\ln a$ vanishes ONLY at the isolated point $a = 1$, obstructing holomorphicity on every non-empty open subset of $\mathbb{C}$ and forcing $\Gamma = \{w = a^{\bar{a}}\}$ to be totally real everywhere off $(1, 1)$.
2. **Rank-3 $\mathbb{C}^\times$-Equivariance Breaking (`[NULL]`, Thm. 2.1(1)):** While Rank-1 ratios descend to $\mathbb{CP}^1$ and Rank-2 products descend to $\mathcal{O}_{\mathbb{CP}^1}(2)$, Rank-3 exponentiation $a^b$ breaks $\mathbb{C}^\times$-homogeneity completely and cannot descend to any line bundle $\mathcal{O}(k)$ over $\mathbb{CP}^1$.
3. **Box–Cox Picard $s = -1$ Generator vs. Möbius Charts (`[NULL]` for vanishing of $\{\Phi_{-1,q}^{\mathrm{BC}}, x\}$, Thm. 2.2(1)):** Whereas all Möbius / homographic $\mathfrak{sl}_2$ maps and the exponential projective chart $v_q(x) = (1-q) + qx$ have identically zero Schwarzian, the logarithmic Box–Cox Picard generator $\Phi_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln((1-q)+qx)$ itself has nonzero rational Schwarzian $\frac{q^2}{2((1-q)+qx)^2}$ for every $q \neq 0$.
4. **Non-Meromorphicity of $\{W_1, x\}$ at $x_* = -e^{-1}$ (`[NULL]`, Thm. 2.2(3)):** Although the $(x + e^{-1})^{-2}$ and $(x + e^{-1})^{-1}$ principal parts of $\{W_1, x\}$ are single-valued (with exact universal $+\frac{3}{8}$ residue and vanishing $(x + e^{-1})^{-3/2}$ term!), the explicit Puiseux term $-\frac{8\sqrt{2} e^{3/2}}{45}(x + e^{-1})^{-1/2}$ proves $\{W_1, x\}$ is genuinely ramified (two-sheeted) rather than single-valued meromorphic at $x_* = -e^{-1}$.

#### Genuine `[OPEN]` Problems Isolated by This Investigation
1. **Global Convergent Analytic Disks Bound by $\Gamma = \{w = a^{\bar{a}}\}$ (`[OPEN]`):** Theorem 1.2(2) proves via Bishop's theorem that $\Gamma$ bounds a local 1-parameter family of analytic disks shrinking to the circular elliptic Bishop point $(1, 1)$ ($\gamma_B = 0$). What is the maximal global envelope of holomorphy (hull of holomorphy) of $\Gamma$ inside $(\mathbb{C} \setminus (-\infty, 0]) \times \mathbb{C}$, and how does it interact with the Levi-flat wall $\operatorname{Re} a = 0$ of $\Sigma_{\mathrm{mod}}$?
2. **Closed-Form Generating Function for the Universal Babbage Polynomials $a_{2m+1} \in \mathbb{Z}[a_2, \dots, a_{2m}]$ (`[OPEN]`):** Theorem 3.1 proves unconditionally that every $a_{2m+1}$ lies in $\mathbb{Z}[a_2, a_4, \dots, a_{2m}]$ and computes $a_3, a_5, a_7, a_9$ explicitly. Is there a single closed-form combinatorial tree-sum formula (analogous to Lagrange–Bürmann's Catalan/rooted-tree coefficients in (3.1)) for the integer coefficient of each monomial $\prod a_{2j}^{k_j}$ in $a_{2m+1}$, and what is the sharp growth rate of the leading pure-$a_2^{2m}$ sequence $1, 2, 13, 145, \dots$?
3. **Global Analyticity & Realization of Convergent Non-Möbius Babbage Involutions Inside $\mathcal{M}_7$ (`[OPEN]`):** While every finite truncatable $H(u) = \sum_{r=1}^d c_r u^r$ produces an explicit algebraic non-Möbius Babbage involution solving $z + w = H(z w)$ (as in Check `3.4`), does any canonical Strip-1 / Strip-2 / $W_m$ operation of $\mathcal{M}_5/\mathcal{M}_7$ admit a nontrivial transcendental (non-algebraic) solution lying on $\mathrm{Fix}_{-1}(\iota)$ with nonzero Schwarzian satisfying (3.7)?
4. **All-$m$ Schwarzian Denominator Structure of $\{N_m, t\}$ & $\{W_m, x\}$ (`[OPEN]`):** Theorems 2.2(2)–(3) establish $\{N_1, t\} = P_1(t)/(2 R_1(t)^2)$ and $\{N_2, t\} = P_2(t, e^t)/(2 R_2(t)^2)$ with universal $+\frac{3}{8}$ double poles at simple zeros of $R_m(t) = 0$. Does $\{N_m, t\} = P_m(t, E_1, \dots, E_{m-1}) / (2 R_m(t)^2)$ hold for ALL $m \ge 1$ with an explicit recursive formula for the differential polynomial $P_m$ directly extending $R_m = 1 + t E_{m-1} R_{m-1}$?
