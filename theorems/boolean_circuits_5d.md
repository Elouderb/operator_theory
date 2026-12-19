# Mapping Boolean Algebra, Boolean Circuits, and SAT Formulas into the Collapsed 5D Continuous-Hyperoperation Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$

> *Companion files:* [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md), [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md), [`measured_growth_6d.md`](file:///D:/Math/operator_theory/theorems/measured_growth_6d.md), [`rank_minus_one.md`](file:///D:/Math/operator_theory/theorems/rank_minus_one.md), and [`TNorm.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/TNorm.lean).  
> *Verification script:* [`verify_boolean_circuits_5d.py`](file:///D:/Math/operator_theory/scratch/verify_boolean_circuits_5d.py) (exact `SymPy` symbolic proofs & full truth-table verification + 40-digit `mpmath` + `NumPy` SAT ensembles; **100% assertions passed in $16.33\,\mathrm{s}$**, exit code `0`, at $\le 4$ CPU threads).

**Date:** 2026-12-13  
**Status:** Complete algebraic, circuit-compilation, complex-analytic, and epistemic investigation of Boolean logic, Algebraic Branching Programs (ABPs), logical implication chains, and $k$-SAT formulas inside the collapsed 5D continuous-hyperoperation space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained mathematical proof given in this document (using elementary algebra, combinatorics, complex analysis, or explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof includes an exact symbolic `SymPy` identity or exhaustive truth-table verification executed in [`verify_boolean_circuits_5d.py`](file:///D:/Math/operator_theory/scratch/verify_boolean_circuits_5d.py). |
| **`[CITED]`** | Classical theorem cited from literature (Schaefer 1978, Margulis 1974 / Russo 1981, Valiant 1979, Krein–Nudelman 1977). |
| **`[NUMERICAL]`** | High-precision `mpmath` (40 dps) or deterministic ensemble computation in [`verify_boolean_circuits_5d.py`](file:///D:/Math/operator_theory/scratch/verify_boolean_circuits_5d.py). |
| **`[NULL]`** | Proved obstruction, invariance collapse, or negative separation result refuting a naive claim. |
| **`[OPEN]`** | Precisely formulated open problem emerging from this investigation. |

---

## Executive Summary & Master Theorem Index

How does discrete Boolean logic—truth tables, implication chains, layered Boolean circuits, and $k$-SAT formulas—embed into the collapsed 5D continuous-hyperoperation space $(s, u, r, a, b)$? Three complementary geometric layers emerge, together with one sharp `[NULL]` complexity barrier that keeps the theory completely honest:

1. **Gate Level (Part I, $s = -1$ and tropical limits):** On the zero-centered Picard slice $s = -1$, the single binary operation $u \oplus_q v := u + v + q u v$ realizes **exact Boolean OR** at $q = -1$, **exact Boolean XOR** at $q = -2$, and **exact integer addition** at $q = 0$, while $r = 2$ gives **exact Boolean AND** ($uv$). De Morgan conjugation $\neg((\neg u) \oplus_q (\neg v))$ does **not** remain inside $\oplus_{q'}$ (`[NULL]`), but instead acts as an **exact gauge-exchange involution** mapping $A_{-1, q}^{\mathrm{zero}}$ identically to the Box–Cox $s = -1$ operation $A_{-1, -q}^{\mathrm{BC}}(u, v) = (1 + q)(u + v - 1) - q u v$—which for $p = -q \in [0, 1]$ is literally the **Sugeno–Weber nilpotent Archimedean t-norm** with parameter $\lambda = c_p = \frac{p}{1 - p}$, directly paralleling [`TNorm.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/TNorm.lean)! Meanwhile, the $n$-ary fold $F_{n, q}(x) = q^{-1}(\prod_{i=1}^n (1 + q x_i) - 1)$ continuously deforms **$\mathrm{Parity}_n$** ($q = -2$, $\deg_{\mathbb{F}_2} = 1$, $\oplus\mathrm{L}$/$\mathrm{P}$) into **$\mathrm{OR}_n$** ($q = -1$, $\deg_{\mathbb{F}_2} = n$, universal with NOT, 3-SAT $\mathrm{NP}$-complete) while remaining inside $[0, 1]$ for all $q \in [-2, -1]$ and smoothly sweeping the exact binomial Fourier spectral center $p_{\mathrm{spec}}(q) = \frac{q^2}{q^2 + (2+q)^2}$ from $1$ to $\frac{1}{2}$.
2. **Circuit & Logic-Chain Level (Part II, multivariate nilpotent matrix-rank $M_{-1, Q_C}^{\mathrm{zero}}$):** Extending [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(4a) and [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Prop. III.3 to arbitrary multivariate DAGs and Algebraic Branching Programs (ABPs), **every** layered ABP of depth $d$ and $m$ vertices compiles into $[M_{-1, Q_C(x)}^{\mathrm{zero}}(I_m, d + 1)]_{1, m} = P_C(x)$, **every** unlayered weighted DAG compiles with zero layering overhead at Strip-2 exponent $b = -1$ via $[M_{-1, Q_C(x)}^{\mathrm{zero}}(-I_m, -1)]_{1, m} = [(I_m - Q_C(x))^{-1}]_{1, m} = P_C(x)$, and **every** Boolean formula of leaf-size $S$ over $\{\wedge, \vee, \neg\}$ compiles into an $(S + 1) \times (S + 1)$ strictly upper-triangular nilpotent rank matrix $Q_F(x)$ (zero vertex cost for negation!).
3. **Global Analytic & SAT-Profile Level (Part III, 5D rank curves $r_C(t)$):** Mapping the shifted reliability polynomial $f_C(t) = 1 + \mathbb{E}_{x \sim \mathrm{Bern}(t)^{\otimes n}}[C(x)] \in [1, 2]$ onto the 5D Strip-1 rank curve $r_C(t)$ at universal base $(\frac{1}{2}, f_C(0))$ guarantees **global real-analyticity on $[0, 1]$** for every Boolean circuit $C$. For every nontrivial monotone circuit ($c_0 = 1$), $r_C(t)$ crosses the exact addition rung $r_C(t_c) = 1$ at the critical threshold $p_C(t_c) = \frac{1}{2}$ (separating subcritical $W_0$ from supercritical $W_{-1}$) with **exact Russo–Margulis critical rank-velocity** $|r_C'(t_c)| = \frac{1}{\ln 3} I^{(t_c)}(C)$. At the same time, we prove an exact **`[NULL]` complexity-separation obstruction**: because $r_C(t)$ depends solely on the $S_n$-symmetrized weight-count histogram $\{N_k(C)\}_{k=0}^n$, neither the 5D pinch radius $R_{r_C}$ nor $|r_C'(t_c)|$ separates $\mathrm{P}$ from $\mathrm{NP}$—confirmed empirically across 2-SAT, 3-Horn-SAT, and 3-SAT ensembles at $n \in \{6, 8, 10\}$.

| Part & Label | Headline Result | Provenance |
|---|---|---|
| **I · Thm. I.1** | **Exact Boolean Algebra on $s = -1$ & De Morgan / Sugeno–Weber $q$-Duality:** Exact OR ($q=-1$), XOR ($q=-2$), ADD ($q=0$), AND ($r=2$), NOT, IMP, NAND, NOR, XNOR; exact involution $\neg((\neg u)\oplus_q(\neg v)) \equiv A_{-1, -q}^{\mathrm{BC}}(u, v) = (1+q)(u+v-1) - quv$ (never inside $\oplus_{q'}$); exact Sugeno–Weber t-norm identity at $\lambda = c_p = \frac{p}{1-p}$. | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **I · Thm. I.2** | **Continuous Schaefer $q$-Deformation ($q \in [-2, -1]$) & Exact Fourier Spectrum:** Mod-2 dichotomy for $q \in \mathbb{Z}$; $F_{n,q}(x) = M_{-1,q}^{\mathrm{zero}}(1, |x|) \in [0, 1]$ on $\{0, 1\}^n$; exact Fourier coefficients $\widehat{F_{n,q}}(S) = q^{-1}(1+\frac{q}{2})^{n-|S|}(-\frac{q}{2})^{|S|}$ and spectral concentration $p_{\mathrm{spec}}(q) = \frac{q^2}{q^2 + (2+q)^2}$ sweeping $\mathrm{Parity}_n$ ($q=-2$, $\oplus\mathrm{L}$) $\leftrightarrow$ $\mathrm{OR}_n$ ($q=-1$, $\mathrm{NP}$-complete 3-SAT). | `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` |
| **I · Thm. I.3** | **Three Tropical Limits ($s = 0$ Power-Mean, Rational $s \to \pm\infty$, Bennett Rank $-\infty$):** Exact $\max/\min$ OR/AND via $A_{0, 1-p}^{(0)}$ ($p \to \pm\infty$) and Bennett $a[-\infty]_c b$ ($c > e^{1/e}$); piecewise product/Łukasiewicz limits of $\Phi_{s,q}^{\mathrm{BC}}$ as $s \to \pm\infty$; exact floor-$4$ obstruction (`[NULL]` on $\{0,1\}$, resolved on $\{4,5\}$) at $2[r]2 = 4$ ($c = \sqrt{2}$). | `[PROVED]` + `[NUMERICAL]` + `[NULL]` |
| **II · Thm. II.1** | **Exact DAG / ABP / Boolean-Formula Compilation into $M_{-1, Q_C}^{\mathrm{zero}}$:** Layered ABP ($b = d+1$, dim $m$), constant-nilpotent Kronecker lift ($Q = J_d \otimes I_m$, dim $dm$, $[Q, A]=0$), unlayered DAG / Valiant path-sum ($b = -1$, dim $m$), and exact $(S + 1) \times (S + 1)$ compiler for ANY Boolean formula of leaf-size $S$. | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **II · Thm. II.2** | **Exact Dimensions & Sharp Bounds for Canonical Boolean Families:** `AND_n` ($n+1$), `OR_n` ($n+1$), `Parity_n` ($n+1$ DAG / $2n$ ABP / $n$ Method A), `Majority_{2k+1}` ($(k+1)^2 + 1 = \Theta(n^2)$ diamond DAG matching the proved $(k+1)(k+2)$ Myhill–Nerode ROBP lower bound vs. $n$ via $\mathbb{Q}$-cancellation Method A), $m$-clause $k$-CNF ($mk+1$), $r$-term $k$-DNF ($rk+1$), implication chain ($2k$ ABP / $2k-1$ CNF-DAG). All truth tables verified symbolically in `SymPy`. | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **III · Thm. III.1** | **Global Real-Analyticity of $r_C(t)$ & Exact Russo–Margulis Influence Law:** Universal sandwich $[1, 2] \subset (f_-(\frac{1}{2}, c_0), f_+(\frac{1}{2}, c_0))$, strict negative sensitivity $r_C'(t) = -\kappa(f_C(t); c_0) p_C'(t)$, exact rung crossing $r_C(t_c) = 1$ (subcritical $W_0$ $\leftrightarrow$ supercritical $W_{-1}$), and exact $|r_C'(t_c)| = \frac{1}{\ln 3} I^{(t_c)}(C)$ for every nontrivial monotone circuit. | `[PROVED]` + `[CITED]` + `[NUMERICAL]` (40 dps) |
| **III · Thm. III.2** | **Exact 5D Pinch Radii & Lee–Yang Zeros for `Parity_n`, `Majority_n`, & Implication Chains:** Closed-form $R_{r_{\mathrm{Parity}_n}} = \frac{(3 - 2 f_-)^{1/n} - 1}{2} \sim \frac{0.505204}{n}$ and $R_Z = \tan(\pi/n)$; exact odd/even $k$ real-vs.-conjugate pinch alternation for `Majority_{2k+1}`; closed-form $p_{\mathrm{Imp}_n}(t) = \frac{(1-t)^{n+1}-t^{n+1}}{1-2t}$ with $R_Z \equiv 1$ and $R_{r_{\mathrm{Imp}_n}} = \Theta(1/n)$. | `[PROVED]` + `[NUMERICAL]` (40 dps) |
| **III · Thm. III.3** | **$S_n$-Histogram Invariance Obstruction & 2-SAT / Horn-SAT / 3-SAT Empirical Comparison:** Proves $r_C(t)$ cannot separate $\mathrm{P}$ from $\mathrm{NP}$ (`[NULL]`); documents ensemble scaling of $R_{r_C}$, $R_Z$, and $\max|r_C'|$ across $n \in \{6, 8, 10\}$ and $\alpha \in \{1, 2, 3, 4.26, 6\}$, showing solution sparsity *increases* $R_{r_C}$ and *suppresses* $\max|r_C'|$ near the 3-SAT threshold. | `[PROVED]` + `[NULL]` + `[NUMERICAL]` |

---

## Part I — Exact Boolean Algebra on the $s = -1$ Slice, Schaefer $q$-Deformation, De Morgan $q$-Duality & Tropical Limits

Recall from [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (Standing Notation) that on the Picard slice $s = -1$, the zero-centered generator $\Phi_{-1, q}^{\mathrm{zero}}(u) = \frac{1}{q}\ln(1 + q u)$ and Box–Cox (unit-anchored) generator $\Phi_{-1, p}^{\mathrm{BC}}(x) = \frac{1}{p}\ln\bigl((1 - p) + p x\bigr)$ induce the polynomial Strip-1 and Strip-2 operations
$$u \oplus_q v := A_{-1, q}^{\mathrm{zero}}(u, v) = u + v + q u v, \qquad M_{-1, q}^{\mathrm{zero}}(u, n) = \frac{(1 + q u)^n - 1}{q}, \tag{1.1}$$
$$A_{-1, p}^{\mathrm{BC}}(u, v) = \frac{\bigl((1 - p) + p u\bigr)\bigl((1 - p) + p v\bigr) - (1 - p)}{p} = (1 - p)(u + v - 1) + p u v, \tag{1.2}$$
defined identically as entire polynomials on $\mathbb{C}^2$ for all $q, p \in \mathbb{C}$, with multiplicative homomorphisms $1 + q(u \oplus_q v) = (1 + q u)(1 + q v)$ and $(1 - p) + p A_{-1, p}^{\mathrm{BC}}(u, v) = ((1 - p) + p u)((1 - p) + p v)$.

### 1.1 Exact Boolean Gates, De Morgan $q$-Duality, & the Sugeno–Weber T-Norm Bridge

**Theorem I.1 (Exact Boolean realization on $s = -1$ and exact De Morgan / Sugeno–Weber $q$-duality; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Let $\neg u := 1 - u$ be the affine Boolean negation involution on $\mathbb{C}$.*

1. **(Exact Boolean gate dictionary on $\{0, 1\}^2$):** *Restricting $u, v \in \{0, 1\}$, the collapsed 5D space realizes the entire classical Boolean algebra exactly without rounding or approximation:*
   - **Boolean OR ($\vee$):** $u \oplus_{-1} v = u + v - u v$ *(at $s = -1, q = -1$; on $[0, 1]^2$, the probabilistic-sum t-conorm dual to product $T_{\mathrm{prod}}$ in [`TNorm.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/TNorm.lean));*
   - **Boolean XOR ($\oplus$):** $u \oplus_{-2} v = u + v - 2 u v$ *(at $s = -1, q = -2$, where $u \mapsto 1 - 2u = (-1)^u$ is the exact group isomorphism $(\{0, 1\}, \oplus_{-2}) \xrightarrow{\sim} (\{+1, -1\}, \times) \cong \mathbb{Z}/2\mathbb{Z}$);*
   - **Integer addition ($+$):** $u \oplus_0 v = u + v$ *(at $s = -1, q = 0$, Strip-1 lower endpoint $r = 1$);*
   - **Boolean AND ($\wedge$):** $u \wedge v = u v = A_{s, 1}^{\mathrm{can}}(u, v)$ *(Strip-1 upper endpoint $r = 2$, extended continuously to $0$);*
   - **Derived universal & logical connectives:**
     $$\neg u = 1 - u, \qquad (u \to v) = (\neg u) \oplus_{-1} v = 1 - u + u v, \qquad \mathrm{NAND}(u, v) = 1 - u v = (\neg u) \oplus_{-1} (\neg v),$$
     $$\mathrm{NOR}(u, v) = (1 - u)(1 - v) = \neg(u \oplus_{-1} v), \qquad \mathrm{XNOR}(u, v) = 1 - u - v + 2 u v = \neg(u \oplus_{-2} v).$$

2. **(Exact De Morgan $q$-Duality Involution & Non-Closure Inside $\oplus_{q'}$ — `[PROVED]` + `[NULL]`):** *Define the De Morgan dual of $\oplus_q$ by $u \otimes_q v := \neg\bigl((\neg u) \oplus_q (\neg v)\bigr)$. Then for **every** $q \in \mathbb{C}$ and **every** $u, v \in \mathbb{C}$:*
   $$\boxed{\;u \otimes_q v \;=\; -(1 + q) + (1 + q)(u + v) - q u v \;=\; (1 + q)(u + v - 1) - q u v \;\equiv\; A_{-1,\, -q}^{\mathrm{BC}}(u, v),\;} \tag{1.3}$$
   *and identically for all $n$-ary folds ($n \ge 2$):*
   $$\boxed{\;\neg\!\left(\bigoplus_{i=1}^n{}_{\!(-1, q)}^{\mathrm{zero}}\; (\neg x_i)\right) \;\equiv\; A_{-1,\, -q}^{\mathrm{BC}}(x_1, \dots, x_n) \;=\; \frac{\prod_{i=1}^n \bigl((1 + q) - q x_i\bigr) - (1 + q)}{-q}.\;} \tag{1.4}$$
   - *Non-closure inside the zero-centered family (`[NULL]`):* There exists **no** pair $(q, q') \in \mathbb{C}^2$ such that $u \otimes_q v \equiv u \oplus_{q'} v$ identically (matching the constant term requires $1 + q = 0$, whereas matching the linear coefficient requires $1 + q = 1$, a contradiction). Instead, De Morgan negation acts as an **exact involution exchanging the zero-centered gauge $A_{-1, q}^{\mathrm{zero}}$ (neutral element $0$) and the Box–Cox unit-anchored gauge $A_{-1, -q}^{\mathrm{BC}}$ (neutral element $1$) with sign flip $q \mapsto -q$**:
     - $q = -1$ (OR) $\longleftrightarrow$ $p = +1$ ($A_{-1, 1}^{\mathrm{BC}}(u, v) = u v$, **exact AND**);
     - $q = -2$ (XOR) $\longleftrightarrow$ $p = +2$ ($A_{-1, 2}^{\mathrm{BC}}(u, v) = 1 - u - v + 2uv$, **exact XNOR**);
     - $q = 0$ (addition) $\longleftrightarrow$ $p = 0$ ($A_{-1, 0}^{\mathrm{BC}}(u, v) = u + v - 1$, **exact Łukasiewicz pre-t-norm**).

3. **(Exact Sugeno–Weber T-Norm Bridge to [`TNorm.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/TNorm.lean); `[PROVED]`):** *Setting $p := -q \in [0, 1)$ and $\lambda := c_p := \frac{p}{1 - p} \in [0, \infty)$ (the exact Łukasiewicz-to-Product defect ratio of `TNorm.lean`), the Box–Cox $s = -1$ generator $g_{-1, p}(x) := -\Phi_{-1, p}^{\mathrm{BC}}(x) = -\frac{1}{p}\ln((1 - p) + p x)$ is strictly decreasing, strictly convex, and **bounded** on $[0, 1]$ ($g_{-1, p}(0) = -\frac{1}{p}\ln(1 - p) < \infty$). Its pseudo-inverse generates the **nilpotent Archimedean Sugeno–Weber t-norm family***
   $$\boxed{\;T_{-1, p}^{\mathrm{SW}}(x, y) := \max\!\bigl(A_{-1, p}^{\mathrm{BC}}(x, y),\; 0\bigr) = \max\!\left(\frac{x + y - 1 + c_p\,x y}{1 + c_p},\; 0\right) \qquad (x, y \in [0, 1]),\;} \tag{1.5}$$
   *with exact De Morgan dual t-conorm $S_{-1, p}^{\mathrm{SW}}(x, y) = \min(x \oplus_{-p} y, 1) = \min(x + y - p x y, 1)$. Thus whereas Construction A ($s = 1$, `TNorm.lean`) interpolates Łukasiewicz ($q \to 0^+$) to Product ($q = 1$) through **strict** Archimedean t-norms ($g_{1, q}(0^+) = +\infty$), the Picard slice ($s = -1$) interpolates the exact same endpoints through **nilpotent** Sugeno–Weber t-norms via the identical defect parameter $c_p = \frac{p}{1 - p}$!*

*Proof.*
(1) Direct evaluation on $(u, v) \in \{0, 1\}^2$ gives $(0,0) \mapsto 0$, $(0,1),(1,0) \mapsto 1$, and $(1,1) \mapsto 2 + q$, yielding OR at $q = -1$, XOR at $q = -2$, and integer addition at $q = 0$; the derived identities follow immediately from $\neg u = 1 - u$. At $q = -2$, $1 - 2(u \oplus_{-2} v) = (1 - 2u)(1 - 2v)$ maps $\{0, 1\}$ bijectively onto $\{+1, -1\}$ via $u \mapsto (-1)^u$.
(2) Expanding $1 - [(1 - u) + (1 - v) + q(1 - u)(1 - v)] = 1 - [2 + q - (1 + q)(u + v) + q u v] = -(1 + q) + (1 + q)(u + v) - q u v$ and comparing with (1.2) at $p = -q$ proves (1.3). For $n$-ary folds, substituting $x_i \mapsto 1 - x_i$ in $q^{-1}(\prod (1 + q u_i) - 1)$ yields
$$1 - \frac{\prod_{i=1}^n (1 + q - q x_i) - 1}{q} = \frac{(1 + q) - \prod_{i=1}^n ((1 + q) - q x_i)}{q} = \frac{\prod_{i=1}^n ((1 - p) + p x_i) - (1 - p)}{p}$$
for $p = -q$, proving (1.4). Equating $u \otimes_q v$ with $u \oplus_{q'} v = u + v + q' u v$ gives $-(1 + q) = 0$ and $1 + q = 1$, impossible.
(3) On $[0, 1]$ for $p \in (0, 1)$, $g_{-1, p}'(x) = -\frac{1}{(1-p)+px} < 0$ and $g_{-1, p}''(x) = \frac{p}{((1-p)+px)^2} > 0$, with $g_{-1, p}(1) = 0$ and $g_{-1, p}(0) = -\frac{1}{p}\ln(1 - p) < \infty$. Hence by Ling's representation theorem for continuous Archimedean t-norms, $g_{-1, p}^{(-1)}(g_{-1, p}(x) + g_{-1, p}(y)) = \max(A_{-1, p}^{\mathrm{BC}}(x, y), 0)$ is a nilpotent t-norm. Since $1 - p = \frac{1}{1 + c_p}$ and $p = \frac{c_p}{1 + c_p}$, (1.2) rewrites identically as (1.5). $\blacksquare$

*(Verified symbolically in `verify_boolean_circuits_5d.py` Part I, including $n = 4$ $n$-ary De Morgan identity.)*

---

### 1.2 The Continuous Schaefer $q$-Deformation ($q \in [-2, -1]$) & Exact Fourier Spectrum

Schaefer's Dichotomy Theorem (`[CITED]`: Schaefer 1978, *STOC*) classifies Boolean CSPs into six tractable ($\mathrm{P}$) classes—notably **affine ($\mathbb{F}_2$-linear / XOR-SAT)**, **2-SAT**, and **Horn-SAT**—with all other constraint sets **$\mathrm{NP}$-complete** (epitomized by **3-SAT** built from OR + NOT). Remarkably, the single real parameter $q \in [-2, -1]$ on the $s = -1$ slice continuously connects the tractable affine endpoint ($\mathrm{Parity}_n$, $q = -2$) to the universal non-affine endpoint ($\mathrm{OR}_n$, $q = -1$) while keeping every Boolean evaluation inside $[0, 1]$ and inducing an exact one-parameter binomial Fourier flow:

**Theorem I.2 (Continuous Schaefer $q$-deformation & exact Boolean Fourier flow; `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]`).**
*For $n \ge 1$ and $q \in \mathbb{C}$, define the $n$-ary zero-centered $s = -1$ fold*
$$F_{n, q}(x_1, \dots, x_n) := \bigoplus_{i=1}^n{}_{\!q}\; x_i = \frac{\prod_{i=1}^n (1 + q x_i) - 1}{q} = \sum_{k=1}^n q^{k-1} e_k(x_1, \dots, x_n), \tag{1.6}$$
*where $e_k$ is the $k$-th elementary symmetric polynomial (with $F_{n, 0}(x) = \sum_{i=1}^n x_i$).*

1. **(Mod-2 integer dichotomy):** *For every integer $q \in \mathbb{Z}$ and all $x \in \{0, 1\}^n$:*
   $$F_{n, q}(x) \equiv \begin{cases} x_1 \oplus \cdots \oplus x_n = \mathrm{Parity}_n(x) \pmod 2, & q \text{ even } (\deg_{\mathbb{F}_2} = 1,\; \text{affine / } \oplus\mathrm{L} \subseteq \mathrm{P}), \\ x_1 \vee \cdots \vee x_n = \mathrm{OR}_n(x) \pmod 2, & q \text{ odd } (\deg_{\mathbb{F}_2} = n,\; \text{universal with }\neg,\; \text{3-SAT }\mathrm{NP}\text{-complete}). \end{cases} \tag{1.7}$$

2. **(Exact Strip-2 Hamming-weight collapse & $[0, 1]$ invariance on $q \in [-2, -1]$):** *For every $x \in \{0, 1\}^n$ with Hamming weight $w = |x| = \sum_{i=1}^n x_i$,*
   $$F_{n, q}(x) = \frac{(1 + q)^w - 1}{q} = M_{-1, q}^{\mathrm{zero}}(1,\; |x|). \tag{1.8}$$
   *Writing $\theta := -(1 + q) \in [0, 1]$ for $q \in [-2, -1]$, we have $F_{n, q}(x) = \frac{1 - (-\theta)^w}{1 + \theta} \in [0, 1]$ for **every** $n \ge 1$, **every** $x \in \{0, 1\}^n$, and **every** $q \in [-2, -1]$ (with endpoints $F_{n, -2} = \mathrm{Parity}_n$ and $F_{n, -1} = \mathrm{OR}_n$).*

3. **(Exact Boolean Fourier spectrum & continuous spectral collapse):** *In the Fourier basis $y_i := 1 - 2 x_i \in \{-1, +1\}$ with characters $\chi_S(y) := \prod_{i \in S} y_i$ ($S \subseteq [n]$), $F_{n, q}$ has the exact closed-form Fourier expansion*
   $$\boxed{\;\widehat{F_{n, q}}(\emptyset) = \frac{(1 + q/2)^n - 1}{q}, \qquad \widehat{F_{n, q}}(S) = \frac{1}{q}\left(1 + \frac{q}{2}\right)^{n - |S|}\left(-\frac{q}{2}\right)^{|S|} \quad (S \neq \emptyset).\;} \tag{1.9}$$
   *Consequently, for $q \in [-2, -1]$, the non-constant degree-$k$ Fourier energy $W_k(F_{n, q}) := \sum_{|S| = k} \widehat{F_{n, q}}(S)^2$ ($1 \le k \le n$) follows a rescaled $\mathrm{Binomial}\bigl(n, p_{\mathrm{spec}}(q)\bigr)$ profile with spectral center*
   $$\boxed{\;p_{\mathrm{spec}}(q) := \frac{(q/2)^2}{(1 + q/2)^2 + (q/2)^2} = \frac{q^2}{q^2 + (2 + q)^2} \in \left[\tfrac{1}{2},\; 1\right]:\;} \tag{1.10}$$
   - *At $q = -1$ ($\mathrm{OR}_n$):* $p_{\mathrm{spec}}(-1) = \frac{1}{2}$—**maximal binomial dispersion**, flat spectrum $\widehat{F_{n, -1}}(S) = -2^{-n}$ across all $2^n - 1$ nonempty subsets $S$, centered at degree $n / 2$;
   - *At $q = -2$ ($\mathrm{Parity}_n$):* $p_{\mathrm{spec}}(-2) = 1$—**complete spectral collapse**, where the factor $(1 + q/2)^{n - |S|}$ annihilates all $2^n - 2$ intermediate modes $1 \le |S| \le n - 1$, leaving only $\widehat{F_{n, -2}}(\emptyset) = \frac{1}{2}$ and $\widehat{F_{n, -2}}([n]) = -\frac{1}{2}$ (real multilinear degree $n$, yet $\mathbb{F}_2$-degree $1$!).

*Proof.*
(1) Reducing $F_{n, q}(x) = \sum_{k=1}^n q^{k-1} e_k(x)$ modulo $2$: for even $q$, every term $k \ge 2$ vanishes mod $2$, leaving $e_1(x) \equiv \bigoplus x_i$; for odd $q$, $q^{k-1} \equiv 1 \pmod 2$, giving $\sum_{k=1}^n e_k(x) \equiv \prod(1 + x_i) - 1 \equiv 1 - \prod(1 - x_i) = \mathrm{OR}_n(x) \pmod 2$. Complexity classifications of XOR-SAT ($\oplus\mathrm{L} \subseteq \mathrm{P}$) and 3-SAT ($\mathrm{NP}$-complete) are standard (`[CITED]`: Schaefer 1978).
(2) On $\{0, 1\}^n$, $\prod_{i=1}^n (1 + q x_i) = (1 + q)^{|x|} \cdot 1^{n - |x|} = (1 + q)^w$, proving (1.8). For $q = -(1 + \theta)$ with $\theta \in [0, 1]$, $F = 0$ if $w = 0$, while for $w \ge 1$, $|(-\theta)^w| = \theta^w \le \theta \le 1$, hence $0 \le \frac{1 - \theta}{1 + \theta} \le \frac{1 - (-\theta)^w}{1 + \theta} \le \frac{1 + \theta}{1 + \theta} = 1$.
(3) Substituting $x_i = \frac{1 - y_i}{2}$ gives $1 + q x_i = (1 + \frac{q}{2}) - \frac{q}{2} y_i$. Expanding $\prod_{i=1}^n \bigl((1 + \frac{q}{2}) - \frac{q}{2} y_i\bigr)$ directly gives (1.9). Squaring and summing over $\binom{n}{k}$ subsets of size $k$ yields $W_k(F_{n, q}) = q^{-2}\bigl((1+q/2)^2 + (q/2)^2\bigr)^n \binom{n}{k} p_{\mathrm{spec}}(q)^k (1 - p_{\mathrm{spec}}(q))^{n - k}$, proving (1.10). $\blacksquare$

*(Symbolically verified at $n = 4$ and numerically for $n \in \{1, 2, 3, 5, 8\}$ in `verify_boolean_circuits_5d.py` Part I.)*

---

### 1.3 Three Tropical Limits: Zero-Degree-Blowup Boolean OR/AND & the Rank $-\infty$ Floor Obstruction

Over $\mathbb{R}$, polynomial encodings like $\mathrm{OR}_n(x) = 1 - \prod_{i=1}^n (1 - x_i)$ incur multilinear degree $n$. Passing to the tropical boundaries of the 5D space eliminates polynomial degree blowup entirely via three distinct, cleanly separated limits:

**Theorem I.3 (Tropical Boolean limits in 5D & the $2[r]2 = 4$ floor obstruction; `[PROVED]` + `[NUMERICAL]` + `[NULL]`).**
1. **(Box–Cox $s = 0$ power-mean tropical limit — exact $\max$/$\min$):** *In boundary-zero gauge on $s = 0$, $A_{0, 1-p}^{(0)}(a, b) = (a^p + b^p)^{1/p}$ ($p := 1 - q \in \mathbb{R}^\times$) satisfies*
   $$\lim_{p \to +\infty} A_{0, 1-p}^{(0)}(a, b) = \max(a, b), \qquad \lim_{p \to -\infty} A_{0, 1-p}^{(0)}(a, b) = \min(a, b) \qquad (\forall a, b > 0,\; \text{ext.\ cont.\ to } 0), \tag{1.11}$$
   *realizing exact Boolean OR ($\max$) and Boolean AND ($\min$) on $\{0, 1\}^n$ with piecewise-linear (degree-$1$) tropical expressions and zero polynomial degree blowup.*

2. **(Rational $(s, q)$-surface $s \to \pm\infty$ piecewise tropicalization):** *For every fixed $q \in (0, 1)$, the generator derivative $\Phi'_{s, q}(x) = ((1 - q) + q x^{-s})^{1/s}$ converges pointwise as $s \to \pm\infty$ independently of $q$:*
   $$\lim_{s \to +\infty} \Phi'_{s, q}(x) = \max(1, x^{-1}), \qquad \lim_{s \to -\infty} \Phi'_{s, q}(x) = \min(1, x^{-1}), \tag{1.12}$$
   *producing Box–Cox limiting operations $A_{+\infty}^{\mathrm{BC}}(a, b) = a b$ on $(0, 1]^2$ (exact Boolean AND / product t-norm) and $A_{-\infty}^{\mathrm{BC}}(a, b) = a + b - 1$ on $\{a, b \in (0, 1] : a + b \ge 1\}$ (exact Łukasiewicz t-norm upon $0$-truncation).*

3. **(Bennett Rank $-\infty$ bottom limit & the $2[r]2 = 4$ floor obstruction — `[PROVED]` + `[NULL]`):** *By [`rank_minus_one.md`](file:///D:/Math/operator_theory/theorems/rank_minus_one.md) Thms. 2.3 & 3.2, the Bennett exponential-conjugation bottom limit $a[-\infty]_c b := \lim_{n \to \infty} \log_c^{\circ n}(c^{\circ n}(a) + c^{\circ n}(b))$ exhibits a sharp Boolean encoding dichotomy at Euler's threshold $c = e^{1/e}$:*
   - *Supercritical base $c > e^{1/e}$ (e.g., $c = e$ or $c = 2$):* $a[-\infty]_c b = \max(a, b)$ globally on $\mathbb{R}^2$, giving **exact Boolean OR** on $\{0, 1\}^2$ (and via De Morgan $\neg(\max(\neg a, \neg b)) = \min(a, b)$, **exact Boolean AND**).
   - *Subcritical $2[r]2 = 4$ base $c = \sqrt{2} < e^{1/e}$ (`[NULL]` on $\{0, 1\}$):* $a[-\infty]_{\sqrt{2}} b = \max(a, b, 4)$ has a hard floor at $4$, collapsing $\{0, 1\}^2 \mapsto \{4\}$! Direct Boolean encoding on $\{0, 1\}$ is **obstructed**; it is restored identically by shifting Boolean truth values above the floor to $\{4, 5\}$ ($u \mapsto u + 4$), where $(u + 4)[-\infty]_{\sqrt{2}} (v + 4) - 4 = \max(u, v) = u \vee v$.

*Proof.*
(1) For $0 < a \le b$ and $p > 0$, $b \le (a^p + b^p)^{1/p} = b(1 + (a/b)^p)^{1/p} \le 2^{1/p} b \to b = \max(a, b)$; for $p = -r < 0$, $(a^{-r} + b^{-r})^{-1/r} = a(1 + (a/b)^r)^{-1/r} \to a = \min(a, b)$.
(2) For $s > 0$: if $x \ge 1$, $((1-q) + q x^{-s})^{1/s} \in [(1-q)^{1/s}, 1] \to 1$; if $0 < x < 1$, $x^{-1}((1-q)x^s + q)^{1/s} \to x^{-1}$, giving $\Phi_{+\infty}^{\mathrm{BC}}(x) = \ln x$ on $(0, 1]$ and $x - 1$ on $[1, \infty)$, hence $A_{+\infty}^{\mathrm{BC}}(a, b) = ab$ on $(0, 1]^2$. Setting $s = -r \to -\infty$ replaces $\max(1, x^{-1})$ by $\min(1, x^{-1})$, giving $\Phi_{-\infty}^{\mathrm{BC}}(x) = x - 1$ on $(0, 1]$ and $\ln x$ on $[1, \infty)$.
(3) Immediate from [`rank_minus_one.md`](file:///D:/Math/operator_theory/theorems/rank_minus_one.md) Thms. 2.3 and 3.2: on $\{4, 5\}^2$, $\max(u + 4, v + 4, 4) - 4 = \max(u, v)$. $\blacksquare$

*(Numerically verified in `verify_boolean_circuits_5d.py` Part I using overflow-free log-space Bennett iteration: $c = e$ matches $\max(x, y)$ to $4.41 \times 10^{-9}$ at $n = 5$; $c = \sqrt{2}$ hits floor $4$ on $(0, 0)$ and recovers $\max$ on $\{4, 5\}^2 - 4$.)*

---

## Part II — Exact Compilation of Boolean Circuits, DAGs, ABPs & Logic Chains into Multivariate Nilpotent Matrix-Rank $M_{-1, Q_C}^{\mathrm{zero}}$

In [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(4a) (Method A), any univariate degree-$d$ polynomial $P(x)$ was compiled into a single $d \times d$ nilpotent matrix-rank evaluation $[M_{-1, Q_P}^{\mathrm{zero}}(A_P(x), d)]_{1, d} = P(x)$, and in [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Prop. III.3 the Strip-2 exponent $b = -1$ eliminated the degree cutoff $d$ via the geometric Neumann series $M_{-1, Q}^{\mathrm{zero}}(A, -1) = \sum_{k=1}^\infty (-1)^k Q^{k-1} A^k$.

We now extend Method A from univariate polynomials to **arbitrary multivariate weighted DAGs, Algebraic Branching Programs (ABPs), logical implication chains, and general Boolean formulas over $\{\wedge, \vee, \neg\}$**!

### 2.1 The Exact DAG / ABP / Formula-to-Nilpotent-Rank Compilation Theorem

Let $G = (V, E, w)$ be a directed acyclic graph on $m = |V|$ vertices in topological order $1, 2, \dots, m$, with unique source $s = 1$, unique sink $t = m$, and affine-linear edge weights $w_{i, j}(x) \in \mathbb{R}[x_1, \dots, x_n]$ ($i < j$). Its weighted adjacency matrix $N_G(x) := (w_{i, j}(x))_{1 \le i, j \le m}$ is **strictly upper-triangular**, hence **nilpotent** ($N_G(x)^m = 0$, and $N_G(x)^{d+1} = 0$ if the longest directed path has length $d$). The polynomial computed by $G$ is its $s \to t$ path-sum
$$P_G(x_1, \dots, x_n) := \sum_{\text{directed paths }\gamma: 1 \to m} \;\prod_{e \in \gamma} w_e(x). \tag{2.1}$$
When $G$ is a **layered ABP** of depth $d$ (layers $V_0 = \{1\}, V_1, \dots, V_d = \{m\}$ with layer transition matrices $L_\ell(x) \in \mathbb{R}[x]^{|V_{\ell-1}| \times |V_\ell|}$), $N_G(x)$ is strictly block-superdiagonal and $P_G(x) = L_1(x) L_2(x) \cdots L_d(x)$.

**Theorem II.1 (Exact DAG / ABP / Boolean-formula compilation into $M_{-1, Q_C}^{\mathrm{zero}}$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Define the nilpotent matrix Strip-2 operator for commuting pairs $[Q, A] = 0$ (with $Q$ or $A$ nilpotent so the series terminates identically) by*
$$M_{-1, Q}^{\mathrm{zero}}(A, d) := \sum_{k=1}^d \binom{d}{k} Q^{k-1} A^k \;\; (d \in \mathbb{Z}_{\ge 1}), \qquad M_{-1, Q}^{\mathrm{zero}}(A, -1) := \sum_{k=1}^{\infty} (-1)^k Q^{k-1} A^k.$$

1. **(Layered ABP compilation — three exact commuting realizations):** *For **any** layered ABP $C$ of depth $d \ge 1$ and $m$ vertices with nilpotent adjacency matrix $N_C(x)$ ($N_C(x)^{d+1} = 0$):*
   - *(1a) Minimal-dimension nilpotent rank $Q_C(x) = N_C(x)$, constant input $A = I_m$ ($[Q_C(x), I_m] = 0$, dim $m$):*
     $$\boxed{\;\Bigl[M_{-1,\, Q_C(x)}^{\mathrm{zero}}\bigl(I_m,\; d + 1\bigr)\Bigr]_{1, m} = \bigl[N_C(x)^d\bigr]_{1, m} = P_C(x_1, \dots, x_n).\;} \tag{2.2}$$
   - *(1b) Dual scalar-rank $q = 1$, nilpotent input $A_C(x) = N_C(x)$ (dim $m$):*
     $$\Bigl[M_{-1,\, 1}^{\mathrm{zero}}\bigl(N_C(x),\; d\bigr)\Bigr]_{1, m} = P_C(x_1, \dots, x_n). \tag{2.3}$$
   - *(1c) Input-independent constant nilpotent rank $Q_{\mathrm{const}} := J_d \otimes I_m$ ($Q_{\mathrm{const}}^d = 0$, where $J_d$ is the $d \times d$ Jordan shift block) and commuting input $A_C(x) := I_d \otimes N_C(x)$ ($[Q_{\mathrm{const}}, A_C(x)] = 0$, dim $d m$):*
     $$\Bigl[M_{-1,\, J_d \otimes I_m}^{\mathrm{zero}}\bigl(I_d \otimes N_C(x),\; d\bigr)\Bigr]_{1, d m} = P_C(x_1, \dots, x_n). \tag{2.4}$$

2. **(Arbitrary unlayered DAG compilation at Strip-2 exponent $b = -1$ — Valiant path-sum identity, ZERO layering overhead):** *For **any** unlayered weighted DAG $G$ on $m \ge 2$ vertices (paths of arbitrary varying lengths $\ell \in \{1, \dots, d\}$) with nilpotent rank matrix $Q_G(x) := N_G(x)$ ($Q_G(x)^{d+1} = 0$):*
   $$\boxed{\;\Bigl[M_{-1,\, Q_G(x)}^{\mathrm{zero}}\bigl(-I_m,\; -1\bigr)\Bigr]_{1, m} = \Bigl[\bigl(I_m - Q_G(x)\bigr)^{-1}\Bigr]_{1, m} = \sum_{k=1}^d \bigl[Q_G(x)^k\bigr]_{1, m} = P_G(x_1, \dots, x_n)\;} \tag{2.5}$$
   *(and dually $\bigl[M_{-1, 1}^{\mathrm{zero}}(-N_G(x), -1)\bigr]_{1, m} = P_G(x_1, \dots, x_n)$).*

3. **(Exact $(S + 1) \times (S + 1)$ Boolean-Formula Compiler over $\{\wedge, \vee, \neg\}$):** *Every Boolean formula $F(x_1, \dots, x_n)$ over $\{\wedge, \vee, \neg\}$ containing $S \ge 1$ literal occurrences (leaves) compiles inductively—with **ZERO extra vertices for negation**—into an exact single-source, single-sink strictly upper-triangular nilpotent matrix $Q_F(x)$ of dimension*
   $$\boxed{\;m(F) \;\le\; S + 1\;} \tag{2.6}$$
   *such that $\bigl[M_{-1, Q_F(x)}^{\mathrm{zero}}(-I_m, -1)\bigr]_{1, m} = F(x_1, \dots, x_n)$ for **every** $x \in \{0, 1\}^n$!*

*Proof.*
(1) Since $N_C(x)$ is strictly block-superdiagonal with $d + 1$ blocks, $N_C(x)^k$ has nonzero blocks solely on the $k$-th block-superdiagonal. Hence $[N_C(x)^k]_{1, m} = 0$ for all $k \neq d$, and $[N_C(x)^d]_{1, m} = L_1(x)\cdots L_d(x) = P_C(x)$.
- In (2.2), $M_{-1, Q_C(x)}^{\mathrm{zero}}(I_m, d+1) = \sum_{k=1}^{d+1} \binom{d+1}{k} N_C(x)^{k-1}$; only $k = d + 1$ contributes to entry $(1, m)$, with coefficient $\binom{d+1}{d+1} = 1$.
- In (2.3), $M_{-1, 1}^{\mathrm{zero}}(N_C(x), d) = \sum_{k=1}^d \binom{d}{k} N_C(x)^k$; only $k = d$ contributes to $(1, m)$, with coefficient $\binom{d}{d} = 1$.
- In (2.4), $(J_d \otimes I_m)(I_d \otimes N_C) = J_d \otimes N_C = (I_d \otimes N_C)(J_d \otimes I_m)$ proves exact commutation, and $Q_{\mathrm{const}}^d = J_d^d \otimes I_m = 0$. In $\sum_{k=1}^d \binom{d}{k} (J_d^{k-1} \otimes N_C^k)$, the $(1, d)$-block of $J_d^{k-1}$ is nonzero only at $k = d$ (where it equals $1$), giving entry $(1, d m)$ equal to $[N_C(x)^d]_{1, m} = P_C(x)$.

(2) Setting $A = -I_m$ in $M_{-1, Q_G}^{\mathrm{zero}}(A, -1)$ gives $\sum_{k=1}^{d+1} (-1)^k Q_G^{k-1} (-I_m)^k = \sum_{k=0}^d Q_G(x)^k = (I_m - Q_G(x))^{-1}$ (exact finite termination since $Q_G^{d+1} = 0$). Since $1 \neq m$, $(I_m)_{1, m} = 0$, so the $(1, m)$ entry is $\sum_{k=1}^d [Q_G(x)^k]_{1, m} = \sum_{\gamma: 1 \to m} \prod_{e \in \gamma} w_e(x) = P_G(x)$.

(3) We maintain the structural invariant that $G_F$ is a DAG on $m \le S + 1$ vertices in topological order with source $1$ (in-degree $0$), sink $m$ (out-degree $0$), and path-sum $P_{G_F}(x) = F(x)$ on $\{0, 1\}^n$:
- *Base case ($S = 1$, literal $\ell \in \{x_i, 1 - x_i\}$):* $m = 2$, single edge $1 \xrightarrow{\ell} 2$. Clearly $m = 2 = S + 1$ and $P = \ell$.
- *Negation ($\neg F$, same leaf-size $S$):* Negate every outgoing edge of source $1$ (multiplying every $1 \to m$ path by $-1$, giving $-P_{G_F}$), and add $+1$ to the direct edge $(1, m)$. Because $1$ has in-degree $0$ and $m$ has out-degree $0$, adding $(1, m)$ preserves acyclicity and appears ONLY in the length-$1$ path $1 \to m$, shifting the path-sum to $1 - P_{G_F}(x)$ with **zero new vertices** ($m(\neg F) = m(F) \le S + 1$).
- *Conjunction ($F_1 \wedge F_2$, leaf-size $S_1 + S_2$):* Series-concatenate $G_{F_1}$ and $G_{F_2}$ by identifying sink $m_1$ of $G_{F_1}$ with source $1$ of $G_{F_2}$. Every $1 \to (m_1 + m_2 - 1)$ path passes uniquely through the cut-vertex $m_1$, factoring the path-sum identically into $P_{G_{F_1}} \cdot P_{G_{F_2}}$ with $m = m_1 + m_2 - 1 \le (S_1 + 1) + (S_2 + 1) - 1 = (S_1 + S_2) + 1$ vertices!
- *Disjunction ($F_1 \vee F_2 = \neg(\neg F_1 \wedge \neg F_2)$):* Applying negation (0 vertices) and series conjunction yields $1 - (1 - P_{G_{F_1}})(1 - P_{G_{F_2}})$ with $m \le S_1 + S_2 + 1$ vertices! $\blacksquare$

---

### 2.2 Exact Dimensions, Sharp Bounds & Symbolic Verification for Canonical Boolean Families

**Theorem II.2 (Exact nilpotent matrix-rank dimensions & Myhill–Nerode lower bound for canonical Boolean families; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $D_{\mathrm{DAG}}(C)$ denote the minimal dimension of an unlayered DAG nilpotent matrix $Q_C(x)$ compiling $C$ via (2.5), $D_{\mathrm{ABP}}(C)$ the minimal dimension of a layered ABP via (2.2), and $D_{\mathrm{Method\,A}}(C)$ the dimension of Method A (`polynomial_encoding_6d.md` Thm. II.1(4a)) with constant $Q_P$ for symmetric functions $C(x) = P_C(\sum_{i=1}^n x_i)$.*

| Boolean Family $C(x_1, \dots, x_n)$ | Unlayered DAG dim $m$ ($b = -1$) | Layered ABP dim $m$ ($b = d+1$) | Method A const $Q_P$ dim (symmetric) | Exact Construction & Structural Notes |
|---|---|---|---|---|
| **$\mathrm{AND}_n$** | **$n + 1$** | **$n + 1$** ($W = 1, d = n$) | $n$ | Width-$1$ chain $v_{i-1} \xrightarrow{x_i} v_i$. |
| **$\mathrm{OR}_n$** | **$n + 1$** | $2n$ ($W = 2, d = n$) | $n$ | Bypass $v_0 \xrightarrow{1} v_n$ plus negated chain $-(1 - x_1), 1-x_2, \dots, 1-x_n$ (or $\{0,1\}$-weighted $v_{i-1} \xrightarrow{x_i} t$, $v_{i-1} \xrightarrow{1-x_i} v_i$). |
| **$\mathrm{Parity}_n$ ($\mathrm{XOR}_n$)** | **$n + 1$** ($O(n)$!) | **$2n$** ($W = 2, d = n$) | $n$ | Unlayered: $v_0 \xrightarrow{1/2} v_n$ plus chain $-\frac{1}{2}(1-2x_1), 1-2x_2, \dots, 1-2x_n$. Layered: $2 \times 2$ Markov matrix $\binom{1-x_i \;\; x_i}{x_i \;\; 1-x_i}$. |
| **$\mathrm{Majority}_{2k+1}$** | **$(k + 1)^2 + 1 = \frac{(n+1)^2}{4} + 1$** ($O(n^2)$!) | $(k+1)^2 + k + 1$ ($W = k + 2$) | **$n$** (linear over $\mathbb{Q}$!) | **Diamond grid DAG** $\{(a, b) : 0 \le a, b \le k\} \cup \{t\}$ with $0$-$1$ transitions $x_i, 1 - x_i$. **Sharp ROBP lower bound** proved below: $\ge (k+1)(k+2) = \Theta(n^2)$! |
| **Implication Chain** $\bigwedge_{i=1}^{k-1}(x_i \to x_{i+1})$ | **$2k - 1$** (2-SAT CNF) | **$2k$** ($W = 2, d = k$) | N/A | Width-$2$ monotone-bitstring automaton $T(x_i) = \binom{1-x_i \;\; x_i}{0 \;\; x_i}$ (or $(k-1)$-clause 2-CNF of size $2(k-1) + 1 = 2k - 1$). |
| **$m$-clause $k$-CNF** (incl. 2-SAT, Horn-SAT, 3-SAT) | **$\le m k + 1$** ($3m + 1$ for 3-SAT!) | $\le 2 m k$ ($W = 2$) | N/A | Series concatenation of $m$ clause DAGs ($k + 1$ vertices each). |
| **$r$-term $k$-DNF** | **$\le r k + 1$** | $\le 2 r k$ ($W = 2$) | N/A | De Morgan negation of series concatenation of $r$ negated terms. |

**Exact Myhill–Nerode Lower Bound for $\mathrm{Majority}_{2k+1}$ Read-Once Oblivious Branching Programs (`[PROVED]`):**
*Every read-once oblivious branching program (ROBP) computing $\mathrm{Majority}_{2k+1}$ (reading variables in any fixed order $x_{\pi(1)}, \dots, x_{\pi(2k+1)}$) must contain at least $(k + 1)(k + 2) = \frac{(n + 1)(n + 3)}{4} = \Theta(n^2)$ live vertices!*
*Proof.* After reading the first $i$ variables ($1 \le i \le 2k$), two partial assignments of Hamming weights $a < b$ in the active range $\max(0, i - k) \le a < b \le \min(i, k + 1)$ are Myhill–Nerode inequivalent: setting the remaining $2k + 1 - i$ variables to weight $k + 1 - b$ (which satisfies $0 \le k + 1 - b \le 2k + 1 - i$ whenever $a < b \le k + 1$ and $b > i - k$) yields total weight $\le k$ (output $0$) from $a$ and total weight $k + 1$ (output $1$) from $b$. Thus layer $i$ requires at least $i + 1$ live states for $1 \le i \le k$ and $(2k + 2 - i)$ live states for $k + 1 \le i \le 2k$. Summing with source and sink gives
$$1 + \sum_{i=1}^k (i + 1) + \sum_{i=k+1}^{2k} (2k + 2 - i) + 1 = 2 + 2\sum_{j=2}^{k+1} j = (k + 1)(k + 2) = \Theta(n^2),$$
matching our $(k + 1)^2 + 1$ unlayered diamond DAG and $(k + 1)^2 + k + 1$ layered diamond ABP up to an additive $O(n)$ term! *(By contrast, over $\mathbb{Q}$, Lagrange interpolation of $\mathrm{Majority}_n(x) = P_n(\sum x_i)$ exploits rational cancellation to achieve exact Method-A dimension $n$—demonstrating a quadratic separation between non-negative/Boolean-transition ABPs and signed rational-field Method A!)* $\blacksquare$

#### Exhaustive Symbolic `SymPy` Truth-Table Verification Table (`[PROVED (computer-assisted)]`)

Every test circuit below was compiled into $Q_C(x)$, verified for exact nilpotency ($Q_C^r = 0$) and commutation, evaluated symbolically via $M_{-1, Q_C}^{\mathrm{zero}}$, and checked on **all $2^n$ Boolean inputs $\{0, 1\}^n$** in [`verify_boolean_circuits_5d.py`](file:///D:/Math/operator_theory/scratch/verify_boolean_circuits_5d.py) Part II:

| Test Circuit / Formula | $n$ | Compiled Nilpotent Realization(s) | Exact Matrix Dim $m$ | Inputs Verified |
|---|---|---|---|---|
| `Parity_4` | $4$ | Layered width-2 ABP ($b = 5$, $b = 4$, & constant $J_4 \otimes I_8$); Unlayered DAG ($b = -1$); Method A ($P(w) = -\frac{1}{3}w^4 + \frac{8}{3}w^3 - \frac{20}{3}w^2 + \frac{16}{3}w$) | $8$ / $5$ / $4$ | **16 / 16** |
| `Majority_3` | $3$ | Diamond DAG ($b = -1$); Method A ($P(w) = -\frac{1}{3}w^3 + \frac{3}{2}w^2 - \frac{7}{6}w$) | $5$ / $3$ | **8 / 8** |
| `Majority_5` | $5$ | Diamond DAG ($b = -1$); Method A (degree-$5$ symmetric $Q_P$) | $10$ / $5$ | **32 / 32** |
| 4-var Implication Chain $(x_1 \to x_2) \wedge (x_2 \to x_3) \wedge (x_3 \to x_4)$ | $4$ | Layered width-2 ABP ($b = 5$); Formula-compiled 2-CNF DAG ($b = -1$) | $8$ / $7$ | **16 / 16** |
| 4-var Horn-SAT $x_1 \wedge (x_1 \to x_2) \wedge (x_1 \wedge x_2 \to x_3) \wedge (\neg x_3 \vee x_4)$ | $4$ | Formula-compiled DAG ($b = -1$, $1+2+3+2+1$ vertices) | $9$ | **16 / 16** |
| 4-var 4-clause 3-SAT $(x_1\vee x_2\vee x_3)\wedge(\neg x_1\vee x_2\vee x_4)\wedge(x_1\vee\neg x_2\vee\neg x_4)\wedge(\neg x_2\vee\neg x_3\vee x_4)$ | $4$ | Formula-compiled 3-CNF DAG ($b = -1$, $3\cdot 4 + 1 = 13$ vertices; $8$ solutions) | $13$ | **16 / 16** |
| `AND_4`, `OR_4`, & 2-term 3-DNF $(x_1\wedge\neg x_2\wedge x_3)\vee(\neg x_1\wedge x_2\wedge x_4)$ | $4$ | Formula-compiled DAGs ($b = -1$) | $5$ / $5$ / $7$ | **16 / 16 each** |

> [!NOTE]
> **Epistemic Clarity on Complexity (`[PROVED]`):** Compiling any $m$-clause 3-SAT formula into a linear-size $(3m + 1) \times (3m + 1)$ nilpotent rank matrix $Q_\Phi(x)$ does **not** collapse $\mathrm{NP}$ to $\mathrm{P}$! Evaluating $\bigl[(I - Q_\Phi(x))^{-1}\bigr]_{1, 3m+1}$ on a *single* assignment $x \in \{0, 1\}^n$ merely computes the truth value $\Phi(x)$ in $O(m^3)$ time ($\in \mathrm{NC}^2 / \mathrm{DET} \subseteq \mathrm{P}$). Deciding **3-SAT** asks whether $\exists x \in \{0, 1\}^n$ making this matrix entry nonzero (equivalently whether $\sum_{x \in \{0, 1\}^n} [(I - Q_\Phi(x))^{-1}]_{1, 3m+1} > 0$), which remains $\mathrm{NP}$-complete ($\#\mathrm{P}$-complete for counting). Likewise, compiling an arbitrary **circuit** with fan-out $> 1$ into a formula/ABP can incur exponential blowup unless the circuit lies in $\mathrm{VBP}$ (polynomially bounded Algebraic Branching Programs, [`[CITED]`: Valiant 1979]).

---

## Part III — Mapping Entire Circuits & SAT Formulas to 5D Analytic Rank Profiles $r_C(t)$, Russo–Margulis Influence & Complex Pinch Singularities

For any Boolean circuit or CNF formula $C : \{0, 1\}^n \to \{0, 1\}$, let $N_k(C) := \#\{x \in \{0, 1\}^n : |x| = k,\; C(x) = 1\}$ ($0 \le k \le n$) be its exact solution weight-count histogram. Define:
- **Reliability polynomial:** $p_C(t) := \mathbb{E}_{x \sim \mathrm{Bern}(t)^{\otimes n}}[C(x)] = \sum_{k=0}^n N_k(C)\,t^k (1 - t)^{n - k}$;
- **Shifted strictly-positive reliability polynomial:** $f_C(t) := 1 + p_C(t) \in [1, 2]$ for all $t \in [0, 1]$, with base value $c_0 := f_C(0) = 1 + C(0^n) \in \{1, 2\}$;
- **Partition (solution-counting) polynomial:** $Z_C(z) := \sum_{x \in \{0,1\}^n} C(x)\,z^{|x|} = \sum_{k=0}^n N_k(C)\,z^k = (1 + z)^n p_C\!\left(\frac{z}{1 + z}\right)$.

Applying the collapsed 5D Strip-1 rank-profile bijection of [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.1 with the universal base $(a, b) = (\frac{1}{2}, c_0)$ maps $C$ bijectively (up to its reliability polynomial $p_C$) onto the analytic 5D rank curve:
$$\boxed{\;r_C(t) := 1 + \frac{\frac{1}{2} + c_0 - f_C(t)}{\bigl(\frac{1}{2} + c_0 - f_C(t)\bigr) + \ln\!\bigl(2 f_C(t) / c_0\bigr)}.\;} \tag{3.1}$$

### 3.1 Global Real-Analyticity on $[0, 1]$ & Exact Russo–Margulis Rank-Velocity Law

**Theorem III.1 (Global regularity on $[0, 1]$, phase-boundary crossing $r_C(t_c) = 1$, & Russo–Margulis critical rank-velocity law; `[PROVED]` + `[CITED]` + `[NUMERICAL]` to 40 dps).**
*Let $C : \{0, 1\}^n \to \{0, 1\}$ be any Boolean function with $c_0 = f_C(0) \in \{1, 2\}$, and let $f_\pm(\frac{1}{2}, c_0) := -W_{0/-1}\bigl(-\frac{c_0}{2} e^{-(c_0 + 1/2)}\bigr)$ be its two real Lambert-$W$ pole values.*

1. **(Universal real regularity on $[0, 1]$):** *For both $c_0 = 1$ ($f_- = 0.12662545\dots$, $f_+ = 3.42393875\dots$) and $c_0 = 2$ ($f_- = 0.08979707\dots$, $f_+ = 3.84739675\dots$), the entire range $[1, 2]$ lies strictly inside the pole-free interval:*
   $$0 < f_-\!\left(\tfrac{1}{2}, c_0\right) < 1 \le f_C(t) \le 2 < f_+\!\left(\tfrac{1}{2}, c_0\right) \qquad (\forall t \in [0, 1]). \tag{3.2}$$
   *Hence $r_C(t)$ is **real-analytic on an open neighborhood of the entire unit interval $[0, 1]$** for EVERY Boolean function $C$.*

2. **(Strict negative sensitivity & exact monotone phase-boundary crossing):** *For every $y \in [1, 2]$, the sensitivity factor $\kappa(y; c_0) := -\frac{dr}{dy}$ is strictly positive:*
   $$\boxed{\;r_C'(t) = -\kappa\bigl(f_C(t);\, c_0\bigr)\,p_C'(t), \qquad \kappa(y; c_0) := \frac{\frac{\frac{1}{2} + c_0}{y} - 1 + \ln\!\left(\frac{2y}{c_0}\right)}{\Bigl(\frac{1}{2} + c_0 - y + \ln\!\left(\frac{2y}{c_0}\right)\Bigr)^2} > 0.\;} \tag{3.3}$$
   *In particular, for every nontrivial **monotone** circuit $C$ ($C(0^n) = 0 \implies c_0 = 1$, $C(1^n) = 1$), $p_C(t)$ is strictly increasing from $0$ to $1$ on $[0, 1]$, so $r_C(t)$ is **strictly decreasing** from $r_C(0) = 1 + \frac{1}{1 + 2\ln 2} \approx 1.41906$ to $r_C(1) = 1 - \frac{1}{4\ln 2 - 1} \approx 0.43585$, crossing the **exact Strip-1 / Strip-0 addition rung $r = 1$** at the unique critical threshold $p_C(t_c) = \frac{1}{2}$:*
   - *Subcritical phase ($p_C(t) < \frac{1}{2}$):* $r_C(t) \in (1, 1.41906]$ ($q > 0$, principal $W_0$ sheet of $A_{r_C(t)-1}(\frac{1}{2}, 1) = f_C(t)$);
   - *Critical threshold ($p_C(t_c) = \frac{1}{2}$):* **$r_C(t_c) = 1$** ($q = 0$, $f_C(t_c) = \frac{3}{2} = \frac{1}{2} + 1$);
   - *Supercritical phase ($p_C(t) > \frac{1}{2}$):* $r_C(t) \in [0.43585, 1)$ ($q < 0$, smooth analytic continuation onto the $W_{-1}$ branch of $\Phi_q^{-1}$ on $x > -\frac{1}{\alpha}$).

3. **(Exact Russo–Margulis critical influence proportionality):** *By the Russo–Margulis Lemma (`[CITED]`: Margulis 1974; Russo 1981), every monotone Boolean function satisfies $p_C'(t) = \sum_{i=1}^n \mathrm{Inf}_i^{(t)}(C) =: I^{(t)}(C)$. Evaluating $\kappa(\frac{3}{2}; 1) = \frac{\ln 3}{(\ln 3)^2} = \frac{1}{\ln 3}$ yields the **exact universal critical rank-velocity law***
   $$\boxed{\;r_C'(t_c) = -\frac{1}{\ln 3}\,I^{(t_c)}(C), \qquad \bigl|r_C'(t_c)\bigr| = \frac{1}{\ln 3}\sum_{i=1}^n \mathrm{Inf}_i^{(t_c)}(C) \qquad \left(\frac{1}{\ln 3} \approx 0.9102392266\right).\;} \tag{3.4}$$
   *In particular, sharp thresholds ($I^{(t_c)}(C) \to \infty$) manifest geometrically as **vertical rank-velocity blowup** $|r_C'(t_c)| \to \infty$ as $r_C(t)$ crosses $r = 1$:*
   - *Dictator $x_1$:* $|r'(t_c)| = \frac{1}{\ln 3}$;
   - *$\mathrm{Majority}_{2k+1}$ ($t_c = \frac{1}{2}$):* $|r'_{\mathrm{Maj}_n}(\frac{1}{2})| = \frac{n}{\ln 3 \cdot 2^{n-1}}\binom{n-1}{(n-1)/2} \sim \frac{1}{\ln 3}\sqrt{\frac{2n}{\pi}}$;
   - *$\mathrm{AND}_n$ ($t_c = 2^{-1/n}$):* $|r'_{\mathrm{AND}_n}(2^{-1/n})| = \frac{n \cdot 2^{1/n}}{2\ln 3} \sim \frac{n}{2\ln 3}$.

*Proof.*
(1) Put $g(x) := x e^{-x}$ (unimodal on $(0, \infty)$ with maximum $e^{-1}$ at $x = 1$). For $c_0 \in \{1, 2\}$, $K(\frac{1}{2}, c_0) = \frac{1}{2}e^{-1/2} g(c_0) \le \frac{1}{2} e^{-3/2}$. Since $g(2) = 2 e^{-2} > \frac{1}{2} e^{-3/2} \iff 4 > \sqrt{e} \iff 16 > e$ (true!), we have $K(\frac{1}{2}, c_0) < g(2) < g(1)$, which forces $f_-(\frac{1}{2}, c_0) < 1 < 2 < f_+(\frac{1}{2}, c_0)$ and proves (3.2).
(2) Differentiating $r(y) = 1 + \frac{N(y)}{D(y)}$ with $N(y) = a + b - y$ and $D(y) = N(y) + \ln(y/(ab))$ yields
$$r'(y) = \frac{-D(y) - N(y)\bigl(\frac{1}{y} - 1\bigr)}{D(y)^2} = \frac{1 - \frac{a + b}{y} - \ln\frac{y}{ab}}{D(y)^2} =: \frac{h(y)}{D(y)^2}.$$
Now $h'(y) = \frac{a + b - y}{y^2}$ vanishes uniquely at $y = a + b$, where $h$ attains its **global maximum on $(0, \infty)$**:
$$h_{\max} = h(a + b) = -\ln\!\left(\frac{1}{a} + \frac{1}{b}\right) = -\ln\!\left(2 + \frac{1}{c_0}\right) < -\ln 2 < 0!$$
Hence $\kappa(y; c_0) = -r'(y) = -h(y)/D(y)^2 > 0$ strictly for all $y \in (f_-, f_+)$, proving (3.3). When $c_0 = 1$, $a + b = \frac{3}{2}$: at $y = \frac{3}{2}$, $N(\frac{3}{2}) = 0 \implies r(\frac{3}{2}) = 1$, $D(\frac{3}{2}) = \ln 3$, and $-h(\frac{3}{2}) = \ln 3$, giving $\kappa(\frac{3}{2}; 1) = \frac{1}{\ln 3}$. When $y > \frac{3}{2}$, $q = r - 1 < 0$ and $\alpha = \frac{1-q}{q} < -1$, so $\alpha y < -1$, placing the unique root of $\alpha y e^{\alpha y} = \alpha a b e^{\alpha(a+b)}$ on the $W_{-1}$ branch.
(3) Combining (3.3) at $y = \frac{3}{2}$ with $p_C'(t_c) = I^{(t_c)}(C)$ proves (3.4). $\blacksquare$

*(Verified to 38–40 digits in `verify_boolean_circuits_5d.py` Part III, including $W_0$ and $W_{-1}$ forward reconstruction $A_{r_C(t)-1}(\frac{1}{2}, c_0) = f_C(t)$ to $< 10^{-35}$!)*

---

### 3.2 Complex Zeros & Exact 5D Pinch Radii for `Parity_n`, `Majority_n`, and Implication Chains

By [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.1(2, 4), since $f_C(t)$ is a polynomial ($R_{f_C} = \infty$) and $D(f)$ has **no non-real roots on the slit plane**, every principal-sheet singularity of $r_C(t)$ is an exact algebraic root of one of three polynomial equations:
$$f_C(t) = 0 \;\; (\text{log branch point}), \qquad f_C(t) = f_-\!\left(\tfrac{1}{2}, c_0\right) \;\; (\text{pole}), \qquad f_C(t) = f_+\!\left(\tfrac{1}{2}, c_0\right) \;\; (\text{pole}), \tag{3.5}$$
giving the principal-sheet 5D pinch radius $R_{r_C} = \min\bigl(R_0(f_C),\, R_{f_-},\, R_{f_+}\bigr)$ (cross-checked directly against degree-50 jet Taylor series ratios of $r_C(t)$ to confirm no non-principal winding pole intervenes!).

**Theorem III.2 (Exact complex zero & 5D pinch-radius laws for `Parity_n`, `Majority_n`, and Implication Chains; `[PROVED]` + `[NUMERICAL]` to 40 dps).**
1. **(`Parity_n`, exact closed form for all $n \ge 2$):** *Since $p_{\mathrm{Parity}_n}(t) = \frac{1 - (1 - 2t)^n}{2}$ ($c_0 = 1$) and $Z_{\mathrm{Parity}_n}(z) = \frac{(1+z)^n - (1-z)^n}{2}$:*
   - *All nonzero Lee–Yang partition zeros lie purely on the imaginary axis at $z_k = i\tan\frac{k\pi}{n}$, with nearest nonzero modulus $R_Z = \tan(\pi / n)$ ($n \ge 3$; $R_Z = \infty$ at $n = 2$).*
   - *The exact 5D pinch radius is attained at the **negative real $f_-$ pole** for EVERY $n \ge 1$:*
     $$\boxed{\;R_{r_{\mathrm{Parity}_n}} = \frac{\bigl(3 - 2 f_-(\tfrac{1}{2}, 1)\bigr)^{1/n} - 1}{2} = \frac{\ln\!\bigl(3 - 2 f_-(\tfrac{1}{2}, 1)\bigr)}{2 n} + O(n^{-2}) \approx \frac{0.505204}{n} \longrightarrow 0.\;} \tag{3.6}$$
   - *At $t = \frac{1}{2}$, $r_{\mathrm{Parity}_n}$ has an **order-$(n - 1)$ flat critical point** ($r'(\frac{1}{2}) = 0$ for all $n \ge 2$), while $|r'_{\mathrm{Parity}_n}(0)| = \frac{2n}{1 + 2\ln 2}$.*

2. **(`Majority_{2k+1}`, exact parity alternation of the nearest $f_-$ pinch):** *Since $p_{\mathrm{Maj}_{2k+1}}(t) = \binom{2k+1}{k+1} t^{k+1} + O(t^{k+2})$ ($c_0 = 1$), solving $p_{\mathrm{Maj}_{2k+1}}(t) = f_-(\frac{1}{2}, 1) - 1 < 0$ near $t = 0$ produces a **negative real nearest pinch** when $k + 1$ is odd ($k$ even: $n = 5, 9, \dots$) and a **complex-conjugate nearest pinch pair** when $k + 1$ is even ($k$ odd: $n = 3, 7, \dots$)!*

3. **(Implication Chain $\mathrm{Imp}_n = \bigwedge_{i=1}^{n-1}(x_i \to x_{i+1})$, exact closed form):** *Since $N_k(\mathrm{Imp}_n) \equiv 1$ for all $0 \le k \le n$ ($n + 1$ monotone bitstrings $0^j 1^{n-j}$):*
   $$Z_{\mathrm{Imp}_n}(z) = \frac{z^{n+1} - 1}{z - 1} \;\; \bigl(\text{all roots on } |z| = 1 \implies R_Z \equiv 1\bigr), \qquad p_{\mathrm{Imp}_n}(t) = \frac{(1 - t)^{n+1} - t^{n+1}}{1 - 2t} \;\; (c_0 = 2). \tag{3.7}$$
   *Since $f_{\mathrm{Imp}_n}(t) = 2 - n t + O(t^2)$ near $t = 0$, $R_{r_{\mathrm{Imp}_n}} = \Theta(1/n)$ (attained at a negative real $f_+$-pole) and $|r'_{\mathrm{Imp}_n}(t_c)| = \Theta(n)$ at $t_c \sim \frac{\ln 2}{n}$.*

*Proof.*
(1) Setting $f_{\mathrm{Parity}_n}(t) = \frac{3 - (1 - 2t)^n}{2} = w$ gives $(1 - 2t)^n = 3 - 2w$. For $w = f_- \approx 0.126625$, $3 - 2f_- \approx 2.746750 > 0$ has positive real $n$-th root $R_- = (3 - 2f_-)^{1/n} > 1$, yielding the negative real root $t_0^{(-)} = \frac{1 - R_-}{2}$ of modulus $\frac{R_- - 1}{2}$. For $w = 0$, $3 > 3 - 2f_-$ gives strictly larger modulus $\frac{3^{1/n} - 1}{2}$; for $w = f_+ \approx 3.423939$, $3 - 2f_+ \approx -3.847878 < 0$ gives roots $t_k^{(+)} = \frac{1}{2}(1 - |3-2f_+|^{1/n} e^{i(2k+1)\pi/n})$, whose minimum modulus is $\frac{1}{2}\sqrt{1 - 2R_+\cos(\pi/n) + R_+^2} > \frac{R_+ - 1}{2} > \frac{R_- - 1}{2}$ (since $R_+ > R_- > 1$). Since $f_{\mathrm{Parity}_n}$ is real and $> f_-$ on $(t_0^{(-)}, 0]$, no non-principal sheet is entered inside $|t| < |t_0^{(-)}|$, proving (3.6). Setting $(1+z)^n = (1-z)^n$ yields $\frac{1+z}{1-z} = e^{2\pi i k/n} \implies z_k = i\tan\frac{k\pi}{n}$.
(2) Near $t = 0$, $t^{k+1} = -\epsilon$ ($\epsilon > 0$) has a negative real root iff $k + 1$ is odd; confirmed exactly for $n \in \{3, 5, 7, 9\}$ below.
(3) $\sum_{k=0}^n t^k (1 - t)^{n-k} = \frac{(1-t)^{n+1} - t^{n+1}}{(1-t) - t} = \frac{(1-t)^{n+1} - t^{n+1}}{1 - 2t}$ is a geometric sum, and $Z_{\mathrm{Imp}_n}(z) = \sum_{k=0}^n z^k = \frac{z^{n+1}-1}{z-1}$. $\blacksquare$

#### Verified Exact Singularity & Influence Table (`[NUMERICAL]` in `verify_boolean_circuits_5d.py` Part III)

| Circuit Family | $n$ | $t_c$ | $I^{(t_c)}$ / $\|r_C'(t_c)\|$ | Exact 5D Pinch $R_{r_C}$ (type & $z_*$) | Lee–Yang $R_Z$ |
|---|---|---|---|---|---|
| `Parity_n` | $2$ | $0.50000$ | $0$ / **$0$** | **$0.32866596$** ($f_-$, real $-0.3287$) | $\infty$ |
| `Parity_n` | $4$ | $0.50000$ | $0$ / **$0$** | **$0.14368702$** ($f_-$, real $-0.1437$) | $1.000000$ |
| `Parity_n` | $6$ | $0.50000$ | $0$ / **$0$** | **$0.09170672$** ($f_-$, real $-0.0917$) | $0.577350$ |
| `Parity_n` | $8$ | $0.50000$ | $0$ / **$0$** | **$0.06731253$** ($f_-$, real $-0.0673$) | $0.414214$ |
| `Parity_n` | $10$ | $0.50000$ | $0$ / **$0$** | **$0.05316145$** ($f_-$, real $-0.0532$) | $0.324920$ |
| `Majority_n` | $3$ | $0.50000$ | $1.50000$ / **$1.365359$** | **$0.513096$** ($f_-$, conj. $-0.0794 \pm 0.5069i$) | $3.000000$ |
| `Majority_n` | $5$ | $0.50000$ | $1.87500$ / **$1.706699$** | **$0.375614$** ($f_-$, real $-0.3756$) | $3.162278$ |
| `Majority_n` | $7$ | $0.50000$ | $2.18750$ / **$1.991148$** | **$0.341187$** ($f_-$, conj. $-0.2656 \pm 0.2142i$) | $2.987806$ |
| `Majority_n` | $9$ | $0.50000$ | $2.46094$ / **$2.240042$** | **$0.307779$** ($f_-$, real $-0.3078$) | $2.797220$ |
| `ImpChain_n` | $6$ | $0.13363$ | — / **$1.45197$** | **$0.224395$** ($f_+$, real) | $1.000000$ |
| `ImpChain_n` | $8$ | $0.09573$ | — / **$2.02971$** | **$0.158120$** ($f_+$, real) | $1.000000$ |
| `ImpChain_n` | $10$ | $0.07480$ | — / **$2.58828$** | **$0.121817$** ($f_+$, real) | $1.000000$ |

---

### 3.3 The $S_n$-Histogram Invariance Obstruction (`[NULL]`) & 2-SAT / Horn-SAT / 3-SAT Ensemble Analysis

Does the 5D pinch radius $R_{r_C}$, the nearest Lee–Yang zero $R_Z$, or the critical rank-velocity $|r_C'(t_c)|$ separate tractable SAT families (**2-SAT**, **Horn-SAT** $\in \mathrm{P}$) from hard **3-SAT** ($\mathrm{NP}$-complete)? We give a **complete, rigorous negative answer (`[NULL]`)** backed by exact SAT ensemble measurements:

**Theorem III.3 ($S_n$-histogram invariance obstruction for univariate 5D rank profiles; `[PROVED]` + `[NULL]` + `[NUMERICAL]`).**
1. **(Exact `[NULL]` invariance collapse):** *Because $p_C(t) = \sum_{k=0}^n N_k(C) t^k(1 - t)^{n-k}$ and $Z_C(z) = \sum_{k=0}^n N_k(C) z^k$ depend **exclusively** on the $n + 1$ weight counts $\{N_k(C)\}_{k=0}^n$, the entire 5D rank profile $r_C(t)$, its Taylor coefficients, its complex Lambert-$W$ pinch radius $R_{r_C}$, its Lee–Yang zeros $Z_C(z) = 0$, and its critical influence $|r_C'(t_c)|$ are **invariant under arbitrary weight-preserving permutations of $\{0, 1\}^n$**! In particular, ANY computationally hard 3-SAT formula $C$ shares the exact same $(r_C(t), R_{r_C}, R_Z, |r_C'|)$ as every other Boolean function having the same weight histogram $\{N_k\}$ (including functions with completely different clause structure and tractability). Therefore, **no univariate invariant of $r_C(t)$ alone can separate $\mathrm{P}$ from $\mathrm{NP}$**.*

2. **(Empirical inversion across 2-SAT, 3-Horn-SAT, and 3-SAT ensembles — `[NUMERICAL]`):** *Across 30 deterministic random trials per $(n, \text{family}, \alpha)$ at $n \in \{6, 8, 10\}$ and clause densities $\alpha = m/n \in \{1, 2, 3, 4.26, 6\}$ (`verify_boolean_circuits_5d.py` Part III.3.4b, reporting medians over nontrivial SAT instances):*

| $n$ | Density $\alpha = m/n$ | **2-SAT** ($\mathrm{P}$): SAT · med $R_{r_C}$ · med $R_Z$ · med $\max\|r'\|$ | **3-Horn-SAT** ($\mathrm{P}$): SAT · med $R_{r_C}$ · med $R_Z$ · med $\max\|r'\|$ | **3-SAT** ($\mathrm{NP}$-c): SAT · med $R_{r_C}$ · med $R_Z$ · med $\max\|r'\|$ |
|---|---|---|---|---|
| **$6$** | $1.00$ | $30/30$ · $0.4546$ · $0.9071$ · $0.8381$ | $30/30$ · $0.5311$ · $0.2889$ · $0.8153$ | $30/30$ · $0.3369$ · $0.5678$ · $2.5144$ |
| **$6$** | $2.00$ | $18/30$ · $0.5855$ · $1.0000$ · $0.1742$ | $30/30$ · $0.3898$ · $0.2318$ · $0.9828$ | $30/30$ · $0.3581$ · $0.6028$ · $1.8149$ |
| **$6$** | $3.00$ | $7/30$ · $0.5981$ · $1.0000$ · $0.1129$ | $30/30$ · $0.3395$ · $0.2077$ · $1.0913$ | $30/30$ · $0.4910$ · $1.0000$ · $0.8381$ |
| **$6$** | $4.26$ | $0/30$ · — | $30/30$ · $0.3014$ · $0.1895$ · $1.1890$ | $24/30$ · $0.5981$ · $1.0000$ · $0.1129$ |
| **$6$** | $6.00$ | $0/30$ · — | $30/30$ · $0.2812$ · $0.1792$ · $1.2602$ | $15/30$ · $0.5981$ · $1.0000$ · $0.0853$ |
| **$8$** | $1.00$ | $30/30$ · $0.4749$ · $0.8689$ · $0.8381$ | $30/30$ · $0.4567$ · $0.2568$ · $0.9055$ | $30/30$ · $0.3124$ · $0.5448$ · $1.7709$ |
| **$8$** | $2.00$ | $17/30$ · $0.5247$ · $1.0000$ · $0.0735$ | $30/30$ · $0.3292$ · $0.2014$ · $1.1433$ | $30/30$ · $0.3579$ · $0.5507$ · $0.8381$ |
| **$8$** | $3.00$ | $2/30$ · $0.6344$ · $1.0000$ · $0.0592$ | $30/30$ · $0.2759$ · $0.1763$ · $1.2946$ | $30/30$ · $0.4886$ · $0.6433$ · $0.1310$ |
| **$8$** | $4.26$ | $0/30$ · — | $30/30$ · $0.2427$ · $0.1583$ · $1.4301$ | $19/30$ · $0.4839$ · $1.0000$ · $0.0612$ |
| **$8$** | $6.00$ | $0/30$ · — | $30/30$ · $0.2130$ · $0.1424$ · $1.5788$ | $11/30$ · $0.4911$ · $1.0000$ · $0.0276$ |
| **$10$** | $1.00$ | $29/30$ · $0.4821$ · $0.6559$ · $0.1761$ | $30/30$ · $0.3914$ · $0.2334$ · $1.0239$ | $30/30$ · $0.3374$ · $0.3733$ · $1.9875$ |
| **$10$** | $2.00$ | $19/30$ · $0.5728$ · $1.0000$ · $0.0276$ | $30/30$ · $0.2740$ · $0.1758$ · $1.3030$ | $30/30$ · $0.3825$ · $0.5631$ · $0.8381$ |
| **$10$** | $3.00$ | $2/30$ · $0.3199$ · $1.0000$ · $0.4244$ | $30/30$ · $0.2312$ · $0.1514$ · $1.5059$ | $30/30$ · $0.4488$ · $0.6810$ · $0.0887$ |
| **$10$** | $4.26$ | $0/30$ · — | $30/30$ · $0.2123$ · $0.1413$ · $1.6455$ | $21/30$ · $0.5241$ · $1.0000$ · $0.0165$ |
| **$10$** | $6.00$ | $0/30$ · — | $30/30$ · $0.1815$ · $0.1243$ · $1.7764$ | $7/30$ · $0.5728$ · $1.0000$ · $0.0107$ |

**Exact Structural Interpretation of the Ensemble Data (`[PROVED]` mechanism + `[NUMERICAL]`):**
- **Solution-sparsity expansion in 2-SAT & 3-SAT:** As clause density $\alpha$ increases toward the satisfiability threshold ($\alpha \approx 1$–$2$ for 2-SAT, $\alpha \approx 4.26$ for 3-SAT), surviving SAT instances retain very few solutions (mostly with $0^n \notin \mathrm{Sol}$, so $c_0 = 1$). Consequently $p_C(t) \ll 1$ across $[0, 1]$, driving **$\max|r_C'|$ DOWN toward $0$** (for $n = 10$ 3-SAT: $1.9875 \to 0.0165$) and pushing the complex Lambert-$W$ pole $p_C(t) = f_- - 1 \approx -0.873$ **FURTHER OUT** ($R_{r_C}$ *increases* from $0.3374$ to $0.5241$)! Meanwhile, sparse 2-solution spectra $Z_C(z) = z^k(1 + z)$ lock $R_Z$ onto $1.0000$ in BOTH 2-SAT and 3-SAT.
- **Boundary-anchored compression in 3-Horn-SAT:** Because every random 3-Horn clause with $\ge 1$ negative literal is automatically satisfied by $0^n$, $0^n$ remains a solution ($c_0 = 2$) for $30/30$ instances at all $\alpha$. Increasing $\alpha$ eliminates positive-weight solutions rapidly, steepening $p_C(t)$ at $t = 0$ and driving **$R_{r_C}$ DOWN** ($0.3914 \to 0.1815$) and **$\max|r_C'|$ UP** ($1.0239 \to 1.7764$)—the exact *opposite* direction from random 3-SAT!
- **Conclusion:** $R_{r_C}$ and $|r_C'|$ faithfully measure **solution-weight geometry and Boolean influence**, NOT $\mathrm{P}$ vs. $\mathrm{NP}$ hardness! Indeed, tractable `Parity_n` ($R_{r_C} = 0.0532$ at $n = 10$) and tractable `ImpChain_n` ($R_{r_C} = 0.1218$) sit far closer to $t = 0$ than critical 3-SAT instances ($R_{r_C} = 0.5241$)!

---

## Part IV — Unified Epistemic Summary, Repository Integration & Open Problems

### 4.1 Complete Epistemic Map

| Claim | Status | Exact Scope & Caveat |
|---|---|---|
| Exact Boolean gates (OR, XOR, ADD, AND, NOT, IMP, NAND, NOR, XNOR) on $s = -1$ and $r = 2$ | **`[PROVED]`** | Exact on $\{0, 1\}^2$ with zero rounding; extends smoothly to $\mathbb{C}^2$. |
| De Morgan dual of $\oplus_q$ equals Box–Cox $A_{-1, -q}^{\mathrm{BC}}$ and Sugeno–Weber t-norm | **`[PROVED]`** | Exact binary & $n$-ary identity; never closes inside $\oplus_{q'}$ (`[NULL]`). |
| Continuous Schaefer $q$-deformation ($q \in [-2, -1]$) with exact binomial Fourier flow | **`[PROVED]`** | Exact $[0, 1]$-valued deformation between $\mathrm{Parity}_n$ ($\oplus\mathrm{L}$) and $\mathrm{OR}_n$ (universal). |
| Tropical $\max/\min$ OR/AND limits & floor-$4$ obstruction at $2[r]2 = 4$ | **`[PROVED]` + `[NULL]`** | Box–Cox $s=0$ ($p \to \pm\infty$) and Bennett ($c > e^{1/e}$) exact on $\{0, 1\}$; $c = \sqrt{2}$ requires $\{4, 5\}$ shift. |
| Exact compilation of ANY layered ABP ($b = d+1$), unlayered DAG ($b = -1$), or leaf-size-$S$ formula ($m \le S + 1$) into $M_{-1, Q_C}^{\mathrm{zero}}$ | **`[PROVED]`** | Verified symbolically on all $2^n$ inputs for 9 canonical/SAT circuits. Does **not** solve 3-SAT in $\mathrm{P}$ (evaluation $\neq$ existential search). |
| Exact Russo–Margulis critical rank-velocity law $|r_C'(t_c)| = \frac{1}{\ln 3} I^{(t_c)}(C)$ & global regularity on $[0, 1]$ | **`[PROVED]`** | Holds for **every** nontrivial monotone circuit at universal base $(\frac{1}{2}, 1)$ where $r_C(t_c) = 1$. |
| Closed-form $R_{r_{\mathrm{Parity}_n}} \sim \frac{0.5052}{n}$ and $R_Z \equiv 1$ for `ImpChain_n` | **`[PROVED]`** | Verified to 12+ digits against polynomial root-finding and degree-50 Taylor jets. |
| Separation of $\mathrm{P}$ vs. $\mathrm{NP}$ via univariate 5D rank profiles $r_C(t)$, $R_{r_C}$, or $R_Z$ | **`[NULL]`** | Rigorously refuted by $S_n$-histogram invariance + empirical 2-SAT / Horn-SAT / 3-SAT data. |

### 4.2 Direct Connections to the Existing Repository

1. **[`lean/Hyperops/Groups/TNorm.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/TNorm.lean):** Proved that Construction A ($s = 1$) gives a *strict* Archimedean t-norm interpolating Łukasiewicz ($q \to 0^+$) and Product ($q = 1$) with defect ratio $c_q = \frac{q}{1 - q}$. Theorem I.1(2–3) reveals the exact $s = -1$ counterpart: De Morgan conjugation of zero-centered Boolean OR-deformation $u \oplus_q v$ yields $A_{-1, p}^{\mathrm{BC}}(u, v)$ ($p = -q$), whose $0$-truncation is the **nilpotent Sugeno–Weber t-norm** with the **exact same parameter** $\lambda = c_p = \frac{p}{1 - p}$!
2. **[`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md):** Method A (Thm. II.1(4a), univariate $d \times d$ nilpotent $Q_P$) generalizes directly to **multivariate** DAGs, ABPs, and Boolean formulas in Theorem II.1, while symmetric Boolean functions (`Parity_n`, `Majority_n`) invoke Method A directly in $w = \sum x_i$ at linear dimension $n$ (exposing a quadratic $n$ vs. $\Theta(n^2)$ gap against non-negative ROBPs!).
3. **[`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md):** Both the universal Strip-1 rank-profile bijection $r_f(x)$ with base $(\frac{1}{2}, c_0)$ (Thm. I.1) and the Strip-2 $b = -1$ Neumann series $M_{-1, Q}^{\mathrm{zero}}(A, -1)$ (Prop. III.3) play load-bearing roles here: the former yields the exact Russo–Margulis critical rank-velocity law (Thm. III.1) and Lambert-$W$ pinch radii (Thm. III.2), while the latter turns $M_{-1, Q_G(x)}^{\mathrm{zero}}(-I_m, -1)$ into Valiant's unlayered DAG path-sum $(I_m - Q_G(x))^{-1}$ (Thm. II.1(2)).
4. **[`measured_growth_6d.md`](file:///D:/Math/operator_theory/theorems/measured_growth_6d.md) & [`rank_minus_one.md`](file:///D:/Math/operator_theory/theorems/rank_minus_one.md):** The growth-ruler picture of `measured_growth_6d.md` shows why $s = -1$ uniquely balances polynomial algebra with factorial asymptotics, while `rank_minus_one.md` Thms. 2.3 & 3.2 govern the Bennett tropical Boolean limit and explain the $2[r]2 = 4$ floor obstruction (Thm. I.3(3)).

### 4.3 Open Problems (`[OPEN]`)

1. **Multivariate 5D Rank-Profile Tensor $r_C(t_1, \dots, t_n)$ (`[OPEN]`):** Theorem III.3 proved that univariate $r_C(t)$ collapses $C$ to its $S_n$-symmetrized weight histogram $\{N_k\}$. Lifting to the $n$-variable product-measure reliability polynomial $p_C(t_1, \dots, t_n) = \mathbb{E}_{x_i \sim \mathrm{Bern}(t_i)}[C(x)]$ recovers $C$ **without information loss** (bijectively on all $2^{2^n}$ Boolean functions!). Characterize the complex Lambert-$W$ hypersurface $D(1 + p_C(z_1, \dots, z_n)) = 0$ in $\mathbb{C}^n$ and its relation to multivariate Lee–Yang zero-free polydisks (Barvinok / Patel–Regts correlation-decay regions).
2. **Minimum Nilpotent Matrix-Rank Dimension $D_{\mathrm{DAG}}(C)$ vs. $\mathrm{VBP}$ & Skew-Circuit Depth (`[OPEN]`):** Theorem II.1(3) gives $D_{\mathrm{DAG}}(F) \le S + 1$ for formulas of leaf-size $S$, while `Majority_n` achieves $n$ over $\mathbb{Q}$ via Method A vs. $\Theta(n^2)$ for monotone/0-1 ROBPs. Characterize the exact minimum dimension of a commuting nilpotent matrix-rank pair $(Q_C, A_C(x))$ (allowing affine-linear entries in both $Q_C$ and $A_C$) relative to determinantal complexity $\mathrm{dc}(P_C)$ and algebraic branching program size $\mathrm{abp}(P_C)$.
3. **Elliptic 5D Boolean Rank Profiles $r_C^{\mathrm{ell}}(t; \tau)$ (`[OPEN]`):** Lifting $f_C(t) = 1 + p_C(t) \in [1, 2]$ onto the lemniscate elliptic 5D curve $E_i$ ($\omega_1 = 2$, [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.2) maps every Boolean circuit onto a doubly periodic meromorphic rank profile $r_C^{\mathrm{ell}}(t; i)$; determine how the elliptic critical-value pinches $\wp(u_*) = -\frac{1-q}{q}$ interact with the Lee–Yang zeros of $Z_C(z)$.

---

## Verification Certificate ([`verify_boolean_circuits_5d.py`](file:///D:/Math/operator_theory/scratch/verify_boolean_circuits_5d.py))

Single deterministic execution (`OMP_NUM_THREADS=4`, `python -u`, **runtime $16.33\,\mathrm{s}$**, **exit code `0`**, exact `SymPy` + 40-digit `mpmath` + `NumPy`):
- **Part I:** All 9 Boolean connectives verified exhaustively on $\{0, 1\}^2$; binary & $n = 4$ De Morgan / Box–Cox / Sugeno–Weber identities proved symbolically (`simplify == 0`); mod-2 dichotomy for $q \in \{-4, \dots, 4\}$, exact $n = 4$ Fourier expansion, and $[0, 1]$ range preservation on $q \in [-2, -1]$ verified; Box–Cox $s = 0$, rational $s \to \pm\infty$, and overflow-free Bennett Rank $-\infty$ limits ($c = e$ and $c = \sqrt{2}$ floor $4$ + $\{4, 5\}$ shift) verified.
- **Part II:** All three layered ABP realizations (including exact Kronecker commutation $[J_4 \otimes I_8, I_4 \otimes Q] = 0$), Valiant $b = -1$ unlayered DAG compilation, Method A symmetric compilation, and the general $(S + 1) \times (S + 1)$ formula compiler verified symbolically (`simplify == 0`) and exhaustively across **all $2^n$ Boolean inputs** for `Parity_4` (16/16), `Majority_3` (8/8), `Majority_5` (32/32), 4-var Implication Chain (16/16), 4-var Horn-SAT (16/16), 4-var 4-clause 3-SAT (16/16), `AND_4` (16/16), `OR_4` (16/16), and 2-term 3-DNF (16/16).
- **Part III:** Universal sandwich $[1, 2] \subset (f_-, f_+)$, exact sensitivity $\kappa(\frac{3}{2}; 1) = \frac{1}{\ln 3}$, and 38-digit $W_0$/$W_{-1}$ forward reconstruction verified; exact closed-form `Parity_n` ($n = 2..10$), `Majority_n` ($n = 3, 5, 7, 9$), `AND_n` ($n = 3, 5, 8$), and `ImpChain_n` ($n = 6, 8, 10$) pinch radii, Lee–Yang zeros, and critical influences matched to $< 10^{-12}$ (and cross-checked via degree-50 Taylor jets); full 30-trial ensemble comparison across 2-SAT, 3-Horn-SAT, and 3-SAT for $n \in \{6, 8, 10\}$ and $\alpha \in \{1, 2, 3, 4.26, 6\}$ completed cleanly.
