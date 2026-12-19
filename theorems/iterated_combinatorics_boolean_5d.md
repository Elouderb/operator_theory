# Iterated Calculus ($D^m, I^m, \Psi^{(m)}_{1,q}$), Combinatorics, and 5D Boolean Circuits

> *Companion files:* [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md), [`iterated_growth_complexity_5d.md`](file:///D:/Math/operator_theory/theorems/iterated_growth_complexity_5d.md), [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md), [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md), and [`measured_growth_6d.md`](file:///D:/Math/operator_theory/theorems/measured_growth_6d.md).  
> *Verification script:* [`verify_iterated_combinatorics_boolean_5d.py`](file:///D:/Math/operator_theory/scratch/verify_iterated_combinatorics_boolean_5d.py) (**380/380 checks passing in $20.45\,\mathrm{s}$**, exit code `0`, at $\le 4$ CPU threads: exact `SymPy` symbolic proofs, exhaustive truth-table verification, and 50-digit `mpmath` high-precision validation).

**Date:** 2026-12-13  
**Status:** Complete, self-contained mathematical synthesis connecting higher-order iterated differentiation $D^m$, iterated integration $I^m$, Construction A's $\Psi^{(m)}_{1,q}$-potential tower, Boolean Fourier/noise analysis, and enumerative circuit combinatorics inside the collapsed 5D continuous-hyperoperation space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document by pure algebraic, combinatorial, or analytic argument (or using explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof includes exact symbolic `SymPy` identity verification or exhaustive $\{0,1\}^n$ truth-table checks executed in [`verify_iterated_combinatorics_boolean_5d.py`](file:///D:/Math/operator_theory/scratch/verify_iterated_combinatorics_boolean_5d.py). |
| **`[CITED]`** | Classical or literature theorem (Margulis 1974 / Russo 1981, Shapley–Shubik 1954, Krein–Nudelman 1977, Riordan–Shannon 1942 / Otter 1948 / Moon 1987, Zuev 1989 / Ojha 2000, Robinson 1973, Kleitman–Markowsky 1975 / Korshunov 1981). |
| **`[NUMERICAL]`** | High-precision 50-digit `mpmath` computation (residuals $10^{-51}$–$10^{-39}$ on exact identities and $\Psi^{(m)}_{1,q}$ convergence tests). |
| **`[NULL]`** | Proved obstruction, boundary failure, or negative membership result sharpening the exact scope of a theorem. |
| **`[OPEN]`** | Precisely formulated open problem emerging from this synthesis. |

---

## Executive Summary & Master Theorem Index

Building directly on the Boolean-gate & 5D rank-profile framework of [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md), the $\Psi^{(m)}_{1,q}$ complexity phase-transition theorem of [`iterated_growth_complexity_5d.md`](file:///D:/Math/operator_theory/theorems/iterated_growth_complexity_5d.md), and the all-order iterated calculus of [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md), this investigation establishes three interlocking pillars:

1. **Higher-Order Iterated Calculus on Boolean Reliability & 5D Rank Curves (Part I):** Differentiating $p_C(t)$ to arbitrary order $m$ yields an exact **triple identity** linking $D^m p_C(t)$ to Möbius subcube discrete derivatives $\Delta_S C$, Bernstein slice-density forward differences $\Delta^m \bar{N}_k(C)$, and level-$m$ $t$-biased Boolean Fourier sums $\sum_{|S|=m}\widehat{C}^{(t)}(S)$. Transporting $D^m$ through Faà di Bruno's formula onto the 5D rank curve $r_C(t)$ at the critical addition rung $r_C(t_c) = 1$ reveals a **universal self-dual curvature law**: for **every** monotone self-dual Boolean circuit $C$ (including `Majority_{2k+1}`, iterated majorities, dictators, and asymmetric weighted self-dual games), $D^2 p_C(\frac{1}{2}) = 0$ forces $r_C''(\frac{1}{2}) = -\frac{2}{3(\ln 3)^2}\bigl(I^{(1/2)}(C)\bigr)^2$, and the dimensionless curvature ratio $r_C''(\frac{1}{2})/\bigl(r_C'(\frac{1}{2})\bigr)^2 \equiv -\frac{2}{3}$ is an **exact rational constant independent of both $C$ and $n$**! Dually, $m$-fold iterated integration $I^m[p_C](1)$ evaluates as a combinatorial Beta-moment tower whose $m = 1$ coordinate derivative is literally the **Shapley–Shubik power index** $\phi_i^{\mathrm{SS}}(C)$, satisfies the higher-order conservation law $\sum_{i=1}^n I^m[\mathrm{Inf}_i^{(\cdot)}(C)](1) = I^{m-1}[p_C](1)$ ($m \ge 2$), admits elementary closed forms across all canonical families, and maps **every** Boolean function unconditionally into the $s = -1$ **Hausdorff Hankel PSD cone** sandwiched between $0$ and the exact Hilbert matrix $\mathcal{H}_r = (\frac{1}{i+j+1})$ (whereas $p_{\mathrm{OR}_2}(t)$ itself fails direct Box–Cox PSD membership, `[NULL]`).
2. **Iterated Calculus on the Schaefer $q$-Fold $F_{n, q}(x)$, Stirling–Möbius Duality, & Exact Bonami–Beckner Möbius Rank Flow (Part II):** Repeated $q$-differentiation of the continuous Schaefer fold $F_{n, q}(x) = q^{-1}(\prod_{i=1}^n (1 + q x_i) - 1)$ generates the elementary symmetric basis $m!\,e_{m+1}(x)$ at $q = 0$, signed Boolean-lattice Möbius sums at $q = -2$, and—unexpectedly—**all $n$ exact Boolean threshold gates $\mathrm{Thr}_{m+1}^n(x) = \mathbf{1}[|x| \ge m + 1]$ at $q = -1$**, so that $\mathrm{Majority}_{2k+1}(x) \equiv \frac{1}{k!}\partial_q^k F_{2k+1, q}(x)\big|_{q=-1}$ on $\{0, 1\}^{2k+1}$! Expanding $p_C(t)$ in Construction A's $\Psi^{(m)}_{1, q_0}$ basis reveals an exact **Stirling-1 $\leftrightarrow$ Boolean-Lattice Möbius Duality** with strict sign alternation for `OR_n`, `Parity_n`, and `Majority_{2k+1}`. Most remarkably, the **Bonami–Beckner noise semigroup $T_\rho$** acts on the $s = -1$ Schaefer family as an **EXACT 1-parameter Möbius group flow on the rank $q$**:
   $$\tilde{q}(\rho, q) = \frac{2\rho\,q}{2 + q(1 - \rho)}, \qquad \xi(\tilde{q}) = \rho\,\xi(q) \quad \left(\xi(q) := \frac{q}{2 + q}\right), \qquad \frac{d\tilde{q}}{d\tau} = -\frac{\tilde{q}(\tilde{q} + 2)}{2}\;\;(\rho = e^{-\tau}),$$
   with $q = -2$ (`Parity`, repelling) and $q = 0$ (addition, attracting) as its exact fixed points, smoothly deforming `OR` ($q = -1$) toward addition along $\tilde{q}(\rho, -1) = -\frac{2\rho}{1+\rho}$, collapsing $q < -2$ onto pure `AND_n` at finite noise $\rho_* = 1 + 2/q$, and reproducing De Morgan / bit-flip involution at $\rho = -1$!
3. **5D $\Psi^{(m)}_{1,q}$ Growth-Calculus Atlas of 8 Combinatorial Circuit & Boolean-Function Classes (Part III):** Locating all 8 fundamental enumerative classes—Symmetric ($q_{\max} = \frac{1}{3}$), Affine $\mathbb{F}_2$ ($\frac{1}{3}$), Series–Parallel ($\frac{1}{1+c_{\mathrm{SP}}} \approx 0.219258$), Catalan binary trees ($\frac{1}{5}$), Read-once $\{\wedge, \vee\}$ Schröder formulas ($\frac{2-\sqrt{2}}{4} \approx 0.146447$; labeled Borel-2 lift $1 - \frac{1}{2\ln 2} \approx 0.278652$), Linear Threshold Functions ($2^{n^2 - O(n\log n)}$, $q_{\max}^{(k)} = 0\;\forall k$, $\mathcal{R} = (1, (2, 0), 0)$), Labeled DAGs ($q_{\max}^{(k)} = 0\;\forall k$, yet **graphic-Borel lift** $q_{\max}^{\mathrm{graph}} = \frac{p}{1+p} \approx 0.598083 \in (\frac{1}{2}, 1)$ inside the integer forbidden gap!), and Monotone / Dedekind functions ($M(n) \sim 2^{\binom{n}{\lfloor n/2 \rfloor}}$)—yields a sharp quantitative stratigraphy verified to 40–51 digits, culminating in the exact double-logarithmic shift $\frac{1}{2}\log_2(\pi n/2) + O(1/n)$ separating Dedekind from all $2^{2^n}$ Boolean functions on Strip 3.

| Part & Label | Headline Result | Provenance |
|---|---|---|
| **I · Thm. I.1** | **Exact $m$-th Order Russo–Margulis / Möbius–Bernstein–Fourier Law & Universal Self-Dual 5D Curvature:** $D^m p_C(t) = m!\sum_{|S|=m}\mathbb{E}[\Delta_S C] = \frac{n!}{(n-m)!}\sum \binom{n-m}{k} t^k(1-t)^{n-m-k}\Delta^m\bar{N}_k = \frac{m!}{(t(1-t))^{m/2}}\sum_{|S|=m}\widehat{C}^{(t)}(S)$; exact Faà di Bruno $r_C'(t_c), r_C''(t_c), r_C'''(t_c)$; universal self-dual curvature $r_C''(\frac{1}{2}) = -\frac{2}{3(\ln 3)^2}(I^{(1/2)}(C))^2$ and exact rational invariant $r_C''(\frac{1}{2})/(r_C'(\frac{1}{2}))^2 \equiv -\frac{2}{3}$. | `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` (50 dps) |
| **I · Thm. I.2** | **Shapley–Shubik $I^m[p_C](1)$ Beta-Moment Tower & $s = -1$ Hausdorff Hankel PSD Sandwich:** Exact slice formula $I^m[p_C](1) = \frac{n!}{(n+m)!}\sum_{k=0}^n \binom{n-k+m-1}{m-1}\bar{N}_k(C)$; exact Shapley–Shubik power index $\int_0^1 \mathrm{Inf}_i^{(t)}(C)\,dt = \phi_i^{\mathrm{SS}}(C)$ and higher conservation $\sum_i I^m[\mathrm{Inf}_i](1) = I^{m-1}[p_C](1)$; closed forms for `AND_n`, `OR_n`, `Parity_n`, `Majority_{2k+1}`, `ImpChain_n`; exact Markov–Hausdorff PSD sandwich $0 \preceq H_0^{(r)}(C) \preceq \mathcal{H}_r$ vs. `[NULL]` direct Box–Cox failure for $p_{\mathrm{OR}_2}$. | `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` |
| **II · Thm. II.1** | **Iterated $q$- & Variable-Calculus on Schaefer $F_{n,q}(x)$ & Exact Threshold-Gate Generating Function:** $\partial_q^m F_{n,q}(x) = \sum_{k=m+1}^n \frac{(k-1)!}{(k-1-m)!} q^{k-1-m} e_k(x)$; at $q = 0$: $m!\,e_{m+1}(x)$; at $q = -1$: $\frac{1}{m!}\partial_q^m F_{n,q}(x)\big|_{q=-1} \equiv \mathrm{Thr}_{m+1}^n(x)$ on $\{0, 1\}^n$ (so $\mathrm{Majority}_{2k+1} = \frac{1}{k!}\partial_q^k F_{2k+1,q}|_{q=-1}$!); at $q = -2$: exact signed subcube sum; self-similar $\partial_{x_S} F_{n,q} = q^{|S|-1}(1 + q F_{n-|S|, q})$. | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **II · Thm. II.2** | **Stirling-1 / Stirling-2 $\longleftrightarrow$ Boolean-Lattice Möbius Duality in $\Psi^{(m)}_{1,q_0}$:** Exact universal formula $\beta_m(q_0; p_C) = \frac{1}{(1-q_0)^m}\sum_{k=m+1}^n (-1)^{k-1-m} k |s(k,k-m)| \rho_0^{k-1-m}\sum_{|S|=k}\Delta_S C(0^n)$; closed forms & proved strict sign alternation for `AND_n`, `OR_n`, `Parity_n`, `Majority_{2k+1}`, and diagonal $f_{n,q}(t)$. | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **II · Thm. II.3** | **Exact Bonami–Beckner Noise Semigroup $T_\rho$ as a 1-Parameter Möbius Rank Flow on $s = -1$** *(Flagship)*: $T_\rho[F_{n,q}](x) = C_n(\rho,q) + A_n(\rho,q) F_{n,\tilde{q}(\rho,q)}(x)$ with $\tilde{q}(\rho,q) = \frac{2\rho q}{2 + q(1-\rho)}$; exact semigroup law, Cayley linearization $\xi(\tilde{q}) = \rho\,\xi(q)$, logistic OU ODE $\frac{d\tilde{q}}{d\tau} = -\frac{\tilde{q}(\tilde{q}+2)}{2}$, equilibria $q = 0$ (ADD) & $q = -2$ (`Parity`), `OR` flow $-\frac{2\rho}{1+\rho}$, finite-noise `AND` collapse at $\rho_* = 1 + 2/q$, bit-flip involution $\tilde{q}(-1,q) = -\frac{q}{1+q}$, spectral-center flow, and closed-form $\mathrm{Stab}_\rho(F_{n,q})$. | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **III · Thm. III.1** | **5D $\Psi^{(m)}_{1,q}$ Growth-Calculus Atlas of 8 Combinatorial Circuit & Boolean-Function Classes:** Exact $q_{\max}$, Borel-$k$ & graphic-Borel lifts, 3-tier ruler $\mathcal{R}$, and 40–51 digit subcritical/supercritical verification across Symmetric, Affine $\mathbb{F}_2$, Series–Parallel ($c_{\mathrm{SP}} = 3.560839\dots$), Catalan ($\frac{1}{5}$), Read-Once Schröder ($\frac{2-\sqrt{2}}{4}$), LTFs ($2^{n^2 - O(n\log n)}$), Labeled DAGs (graphic-Borel $q_{\max}^{\mathrm{graph}} = \frac{p}{1+p} \approx 0.598083 \in (\frac{1}{2}, 1)$!), and Dedekind vs. $2^{2^n}$ (exact $\frac{1}{2}\log_2(\pi n/2)$ double-log shift). | `[PROVED]` + `[CITED]` + `[NUMERICAL]` (50 dps) |

---

## Part I — Higher-Order Iterated Calculus ($D^m$ and $I^m$) on Boolean Reliability Polynomials $p_C(t)$ & 5D Rank Profiles $r_C(t)$

Let $C : \{0, 1\}^n \to \{0, 1\}$ be any Boolean function (all linear identities below hold verbatim for arbitrary real-valued $C : \{0, 1\}^n \to \mathbb{R}$). Recall from [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md) Part III:
- **Weight histogram & slice density:** $N_k(C) := \sum_{|x|=k} C(x)$ and $\bar{N}_k(C) := N_k(C) / \binom{n}{k} \in [0, 1]$ ($0 \le k \le n$);
- **Reliability polynomial:** $p_C(t) := \mathbb{E}_{x \sim \mathrm{Bern}(t)^{\otimes n}}[C(x)] = \sum_{k=0}^n N_k(C)\,t^k(1-t)^{n-k} = \sum_{k=0}^n \binom{n}{k}\bar{N}_k(C)\,t^k(1-t)^{n-k}$;
- **5D Strip-1 rank profile at universal base $(\frac{1}{2}, c_0)$** ($c_0 := 1 + C(0^n) \in \{1, 2\}$, $f_C(t) := 1 + p_C(t) \in [1, 2]$):
  $$r_C(t) := R_{c_0}\bigl(f_C(t)\bigr), \qquad R_{c_0}(y) := 1 + \frac{\frac{1}{2} + c_0 - y}{\frac{1}{2} + c_0 - y + \ln(2y / c_0)}. \tag{I.1}$$
For every coordinate $i \in [n]$, let $(\Delta_i C)(x) := C(x^{i \to 1}) - C(x^{i \to 0})$ denote the discrete partial derivative, and for every subset $S \subseteq [n]$ define the **iterated discrete partial derivative (Möbius difference on the subcube $S$)**
$$\Delta_S C(x) := \left(\prod_{i \in S} \Delta_i\right) C(x) = \sum_{A \subseteq S} (-1)^{|S| - |A|}\,C\bigl(x^{S \to A}\bigr), \tag{I.2}$$
where $x^{S \to A}$ sets coordinates in $A$ to $1$, coordinates in $S \setminus A$ to $0$, and preserves coordinates outside $S$. For $t \in (0, 1)$, let $\phi_i^{(t)}(x_i) := \frac{x_i - t}{\sqrt{t(1-t)}}$ be the orthonormal $t$-biased Fourier basis ($\mathbb{E}[\phi_i^{(t)}] = 0$, $\mathbb{E}[(\phi_i^{(t)})^2] = 1$) with level-$S$ Fourier coefficient $\widehat{C}^{(t)}(S) := \mathbb{E}_{x \sim \mathrm{Bern}(t)^{\otimes n}}\bigl[C(x)\prod_{i \in S}\phi_i^{(t)}(x_i)\bigr]$.

### I.1 Theorem I.1 — Exact $m$-th Order Russo–Margulis / Möbius–Bernstein–Fourier Law & Universal Self-Dual 5D Curvature

**Theorem I.1 (All-order derivatives of $p_C(t)$ and $r_C(t)$ & universal self-dual curvature; `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` to 50 dps).**
*Let $C : \{0, 1\}^n \to \{0, 1\}$ be any Boolean function and $D := \frac{d}{dt}$.*

1. **(Exact Triple Identity for $D^m p_C(t)$; `[PROVED]` + `[PROVED (computer-assisted)]`):** *For every integer $0 \le m \le n$ and every $t \in \mathbb{C}$ (with $t \notin \{0, 1\}$ in the third equality; $D^m p_C \equiv 0$ for $m > n$):*
   $$\boxed{\;D^m p_C(t) \;=\; m!\sum_{\substack{S \subseteq [n] \\ |S| = m}} \mathbb{E}_{x \sim \mathrm{Bern}(t)^{\otimes n}}\!\bigl[\Delta_S C(x)\bigr] \;=\; \frac{n!}{(n - m)!}\sum_{k=0}^{n-m}\binom{n - m}{k} t^k (1 - t)^{n - m - k}\,\Delta^m \bar{N}_k(C) \;=\; \frac{m!}{\bigl(t(1 - t)\bigr)^{m/2}}\sum_{\substack{S \subseteq [n] \\ |S| = m}} \widehat{C}^{(t)}(S),\;} \tag{I.3}$$
   *where $\Delta^m \bar{N}_k(C) := \sum_{j=0}^m (-1)^{m - j}\binom{m}{j}\bar{N}_{k+j}(C)$ is the $m$-th forward difference of the slice densities. In particular:*
   - *At $m = 1$ for monotone $C$:* $\Delta_i C(x) = \mathbf{1}[C(x^{i\to 1}) \neq C(x^{i\to 0})]$, recovering the classical **Russo–Margulis Lemma** (`[CITED]`: Margulis 1974; Russo 1981) $D^1 p_C(t) = \sum_{i=1}^n \mathrm{Inf}_i^{(t)}(C) = I^{(t)}(C)$.
   - *At $t = 0$:* $D^m p_C(0) = \frac{n!}{(n - m)!}\Delta^m \bar{N}_0(C) = m!\sum_{|S|=m} \Delta_S C(0^n)$.
   - *At $t = \frac{1}{2}$ (in the $\chi_S(y) = \prod_{i \in S}(1 - 2x_i)$ convention of [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md)):* $D^m p_C(\frac{1}{2}) = (-2)^m m!\sum_{|S|=m} \widehat{C}(S)$.

2. **(Exact All-Order Faà di Bruno Law for $D^m r_C(t)$ at the Critical Addition Rung $r_C(t_c) = 1$; `[PROVED]` + `[PROVED (computer-assisted)]`):** *For every $m \ge 1$ and every $t \in [0, 1]$,*
   $$D^m r_C(t) = \sum_{k=1}^m R_{c_0}^{(k)}\!\bigl(f_C(t)\bigr)\,B_{m, k}\!\bigl(D^1 p_C(t),\, D^2 p_C(t),\, \dots,\, D^{m-k+1} p_C(t)\bigr). \tag{I.4}$$
   *When $C(0^n) = 0$ ($c_0 = 1$) and $t_c \in (0, 1)$ is a critical threshold ($p_C(t_c) = \frac{1}{2}$, $f_C(t_c) = \frac{3}{2}$, $r_C(t_c) = 1$), the Taylor derivatives of $R_1(y)$ at $y = \frac{3}{2}$ are*
   $$R_1\!\left(\tfrac{3}{2}\right) = 1, \qquad R_1'\!\left(\tfrac{3}{2}\right) = -\frac{1}{\ln 3}, \qquad R_1''\!\left(\tfrac{3}{2}\right) = -\frac{2}{3(\ln 3)^2}, \qquad R_1'''\!\left(\tfrac{3}{2}\right) = -\frac{2(2\ln 3 + 1)}{3(\ln 3)^3}, \tag{I.5}$$
   *yielding the exact closed-form critical rank-velocity, rank-curvature, and rank-jerk:*
   $$\boxed{\begin{aligned}
   r_C'(t_c) &= -\frac{1}{\ln 3}\,D^1 p_C(t_c), \\[4pt]
   r_C''(t_c) &= -\frac{1}{\ln 3}\,D^2 p_C(t_c) - \frac{2}{3(\ln 3)^2}\,\bigl(D^1 p_C(t_c)\bigr)^2, \\[4pt]
   r_C'''(t_c) &= -\frac{1}{\ln 3}\,D^3 p_C(t_c) - \frac{2}{(\ln 3)^2}\,D^1 p_C(t_c)\,D^2 p_C(t_c) - \frac{2(2\ln 3 + 1)}{3(\ln 3)^3}\,\bigl(D^1 p_C(t_c)\bigr)^3.
   \end{aligned}} \tag{I.6}$$

3. **(Exact Universal Curvature Relation for ALL Self-Dual Boolean Functions; `[PROVED]` + `[PROVED (computer-assisted)]`):** *Suppose $C : \{0, 1\}^n \to \{0, 1\}$ is **self-dual** ($C(\mathbf{1} - x) = 1 - C(x)$ for all $x \in \{0, 1\}^n$) with $C(0^n) = 0$ (in particular, **every** monotone self-dual Boolean function: dictators, $\mathrm{Majority}_{2k+1}$, iterated odd majorities, and odd-total-weight symmetric/asymmetric threshold games). Then $p_C(1 - t) + p_C(t) \equiv 1$, $t_c = \frac{1}{2}$, and **$D^{2j} p_C(\frac{1}{2}) = 0$ for every integer $j \ge 1$**. Consequently, $r_C$ obeys the **exact $C$- and $n$-independent universal curvature law***
   $$\boxed{\;r_C''\!\left(\tfrac{1}{2}\right) = c_{\mathrm{univ}}\,\bigl(I^{(1/2)}(C)\bigr)^2, \qquad c_{\mathrm{univ}} := -\frac{2}{3(\ln 3)^2} \approx -0.5523569664601487,\;} \tag{I.7}$$
   *and whenever $I^{(1/2)}(C) \neq 0$, the **dimensionless curvature ratio is an exact pure rational invariant** (even $\ln 3$ cancels identically!):*
   $$\boxed{\;\frac{r_C''(\tfrac{1}{2})}{\bigl(r_C'(\tfrac{1}{2})\bigr)^2} \;\equiv\; -\frac{2}{3} \qquad \bigl(\text{independent of } C \text{ and } n!\bigr).\;} \tag{I.8}$$
   *For $\mathrm{Majority}_{2k+1}$ ($n = 2k + 1$), $D^1 p_{\mathrm{Maj}_n}(t) = n\binom{2k}{k} t^k(1-t)^k$ yields $D^3 p_{\mathrm{Maj}_n}(\frac{1}{2}) = -4(n - 1)\,I^{(1/2)}(\mathrm{Maj}_n)$ and exact critical jerk*
   $$r_{\mathrm{Maj}_n}'''\!\left(\tfrac{1}{2}\right) = \frac{4(n - 1)}{\ln 3}\,I^{(1/2)}(\mathrm{Maj}_n) - \frac{2(2\ln 3 + 1)}{3(\ln 3)^3}\,\bigl(I^{(1/2)}(\mathrm{Maj}_n)\bigr)^3 \sim \sqrt{\frac{2}{\pi}}\!\left[\frac{4}{\ln 3} - \frac{4(2\ln 3 + 1)}{3\pi(\ln 3)^3}\right] n^{3/2} \;>\; 0. \tag{I.9}$$

*Proof.*
(1) Define the $n$-variable multilinear extension $P_C(t_1, \dots, t_n) := \mathbb{E}_{x_i \sim \mathrm{Bern}(t_i)}[C(x)] = \sum_{x \in \{0,1\}^n} C(x)\prod_{i=1}^n t_i^{x_i}(1-t_i)^{1-x_i}$. Because $P_C$ is affine in each $t_i$ separately, $\partial_{t_i}^2 P_C \equiv 0$, while $\partial_{t_i} P_C(t_1, \dots, t_n) = \mathbb{E}[\Delta_i C(x)]$. Iterating over any subset $S \subseteq [n]$ of distinct coordinates yields $\partial_{t_S} P_C(t_1, \dots, t_n) = \mathbb{E}[\Delta_S C(x)]$. Since $p_C(t) = P_C(t, \dots, t)$, the chain rule gives $D^m p_C(t) = (\sum_{i=1}^n \partial_{t_i})^m P_C(t, \dots, t)$; every multinomial term with a repeated coordinate vanishes identically, leaving $m!$ identical ordered tuples for each $m$-subset $S \subseteq [n]$, which proves the first equality of (I.3). For the second equality, induct on $m$: at $m = 1$, differentiating $\sum_{k=0}^n \binom{n}{k}\bar{N}_k t^k(1-t)^{n-k}$ and applying $k\binom{n}{k} = n\binom{n-1}{k-1}$ and $(n-k)\binom{n}{k} = n\binom{n-1}{k}$ yields $n\sum_{k=0}^{n-1}\binom{n-1}{k} t^k(1-t)^{n-1-k}(\bar{N}_{k+1} - \bar{N}_k)$; repeating $m - 1$ times yields the Bernstein finite-difference identity. For the third equality, for any single coordinate $i$ and $x_i \sim \mathrm{Bern}(t)$, $\mathbb{E}_{x_i}[\phi_i^{(t)}(x_i) g(x_i)] = t\sqrt{\frac{1-t}{t}}g(1) - (1-t)\sqrt{\frac{t}{1-t}}g(0) = \sqrt{t(1-t)}\,\Delta_i g$; applying Fubini's theorem across all $i \in S$ proves $\widehat{C}^{(t)}(S) = (t(1-t))^{|S|/2}\mathbb{E}[\Delta_S C(x)]$, establishing (I.3).

(2) Equation (I.4) is Faà di Bruno's chain rule applied to $r_C(t) = R_{c_0}(1 + p_C(t))$. For $c_0 = 1$, set $u := y - \frac{3}{2}$ and $L := \ln 3$. Then
$$R_1\!\left(\tfrac{3}{2} + u\right) = 1 - \frac{u}{L + \ln(1 + \frac{2}{3}u) - u} = 1 - \frac{u}{L\left(1 - \frac{1}{3L}u - \frac{2}{9L}u^2 + O(u^3)\right)} = 1 - \frac{1}{L}u - \frac{1}{3L^2}u^2 - \frac{2L + 1}{9L^3}u^3 + O(u^4).$$
Extracting $k!\,[u^k] R_1(\frac{3}{2} + u)$ gives (I.5), and substituting into (I.4) with $B_{1,1} = p'$, $B_{2,1} = p''$, $B_{2,2} = (p')^2$, $B_{3,1} = p'''$, $B_{3,2} = 3 p' p''$, $B_{3,3} = (p')^3$ proves (I.6).

(3) Self-duality $C(\mathbf{1} - x) = 1 - C(x)$ implies $p_C(1 - t) = \mathbb{E}_{x \sim \mathrm{Bern}(1-t)}[C(x)] = \mathbb{E}_{y \sim \mathrm{Bern}(t)}[C(\mathbf{1} - y)] = 1 - p_C(t)$. Differentiating $2j$ times and setting $t = \frac{1}{2}$ yields $2 D^{2j} p_C(\frac{1}{2}) = 0$ for all $j \ge 1$. Plugging $D^2 p_C(\frac{1}{2}) = 0$ into (I.6) proves (I.7)–(I.8). For $\mathrm{Majority}_{2k+1}$, $\bar{N}_j = \mathbf{1}[j \ge k+1]$ has $\Delta^1 \bar{N}_j = \delta_{j, k}$, so (I.3) immediately collapses to $D^1 p_{\mathrm{Maj}_{2k+1}}(t) = (2k+1)\binom{2k}{k} t^k(1-t)^k$; differentiating twice gives $D^3 p_{\mathrm{Maj}_{2k+1}}(\frac{1}{2}) = -2k(2k+1)\binom{2k}{k} 2^{-2(k-1)} = -8k\,I^{(1/2)}(\mathrm{Maj}_{2k+1}) = -4(n-1)I^{(1/2)}(\mathrm{Maj}_n)$, proving (I.9). $\blacksquare$

#### Verified Critical Rank Derivatives for $\mathrm{Majority}_{2k+1}$ & Non-Self-Dual Circuits (`[PROVED (computer-assisted)]` + `[NUMERICAL]`, 50 dps)

| Circuit $C$ | $t_c$ | $I^{(t_c)}(C)$ | $r_C'(t_c)$ | $r_C''(t_c)$ | $r_C''(t_c)/(r_C'(t_c))^2$ | $r_C'''(t_c)$ |
|---|---|---|---|---|---|---|
| `Majority_3` | $\frac{1}{2}$ | $\frac{3}{2} = 1.500000$ | $-1.365358840$ | $-1.242803175$ | **$-\frac{2}{3}$** *(exact)* | $+5.497588895$ |
| `Majority_5` | $\frac{1}{2}$ | $\frac{15}{8} = 1.875000$ | $-1.706698550$ | $-1.941879960$ | **$-\frac{2}{3}$** *(exact)* | $+16.71092324$ |
| `Majority_7` | $\frac{1}{2}$ | $\frac{35}{16} = 2.187500$ | $-1.991148308$ | $-2.643114390$ | **$-\frac{2}{3}$** *(exact)* | $+30.96110119$ |
| `Majority_9` | $\frac{1}{2}$ | $\frac{315}{128} = 2.460938$ | $-2.240041847$ | $-3.345191650$ | **$-\frac{2}{3}$** *(exact)* | $+47.72335466$ |
| `IteratedMaj_9` | $\frac{1}{2}$ | $\frac{9}{4} = 2.250000$ | $-\frac{9}{4\ln 3}$ | $-\frac{27}{8(\ln 3)^2}$ | **$-\frac{2}{3}$** *(exact)* | exact (`SymPy`) |
| `WeightedSD_5` ($\mathbf{1}[2x_1+2x_2+x_3+x_4+x_5 \ge 4]$) | $\frac{1}{2}$ | $\frac{15}{8} = 1.875000$ | $-\frac{15}{8\ln 3}$ | $-\frac{75}{32(\ln 3)^2}$ | **$-\frac{2}{3}$** *(exact)* | exact (`SymPy`) |
| `AND_3` *(non-self-dual, $D^2 p \neq 0$)* | $2^{-1/3}$ | $\frac{3}{2} 2^{1/3}$ | matches 64-pt Cauchy ($1.60\times 10^{-50}$) | matches 64-pt Cauchy ($1.07\times 10^{-50}$) | $\neq -\frac{2}{3}$ | matches Cauchy ($4.23\times 10^{-48}$) |
| `OR_3` *(non-self-dual, $D^2 p \neq 0$)* | $1 - 2^{-1/3}$ | $\frac{3}{2} 2^{1/3}$ | matches 64-pt Cauchy ($2.14\times 10^{-50}$) | matches 64-pt Cauchy ($1.18\times 10^{-49}$) | $\neq -\frac{2}{3}$ | matches Cauchy ($1.71\times 10^{-47}$) |

---

### I.2 Theorem I.2 — Exact $m$-Fold Iterated Integration $I^m[p_C](1)$ $\longleftrightarrow$ Shapley–Shubik Power Index & $s = -1$ Hausdorff Hankel PSD Cone

Now apply the $m$-fold iterated antiderivative $I^m[\varphi](x) := \frac{1}{(m-1)!}\int_0^x (x - t)^{m-1}\varphi(t)\,dt$ (`iterative_calculus_6d.md` §0) to $p_C(t)$ at $x = 1$:

**Theorem I.2 (Beta-moment tower of $I^m[p_C](1)$, Shapley–Shubik power index, canonical closed forms, & $s = -1$ Hausdorff Hankel PSD sandwich; `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` to 50 dps).**
*Let $C : \{0, 1\}^n \to \{0, 1\}$ be any Boolean function and $m \in \mathbb{Z}_{\ge 1}$.*

1. **(Exact Combinatorial Beta-Moment & Slice-Weighted Formula; `[PROVED]`):**
   $$\boxed{\;I^m[p_C](1) = \frac{1}{(m - 1)!}\int_0^1 (1 - t)^{m-1} p_C(t)\,dt = \frac{1}{(m - 1)!}\sum_{k=0}^n N_k(C)\,\mathrm{B}(k + 1,\, n - k + m) = \frac{n!}{(n + m)!}\sum_{k=0}^n \binom{n - k + m - 1}{m - 1}\,\bar{N}_k(C),\;} \tag{I.10}$$
   *with exact asymptotic limit $\lim_{m \to \infty} m!\,I^m[p_C](1) = p_C(0) = C(0^n)$. Moreover, the map $p_C \mapsto \bigl(I^1[p_C](1), \dots, I^{n+1}[p_C](1)\bigr)$ is a **linear bijection** onto $\mathbb{R}^{n+1}$, determining $\{N_k(C)\}_{k=0}^n$ uniquely.*

2. **(Shapley–Shubik Power Index & Higher-Order Conservation Law; `[PROVED]` + `[CITED]`):**
   - *At $m = 1$, $I^1[p_C](1) = \frac{1}{n+1}\sum_{k=0}^n \bar{N}_k(C)$ is the exact uniform-slice expected acceptance. For every monotone Boolean function $C$ with $C(0^n) = 0, C(1^n) = 1$, the $1$-fold integral of each coordinate's influence equals its exact **Shapley–Shubik power index** (`[CITED]`: Shapley–Shubik 1954):*
     $$\boxed{\;I^1\bigl[\mathrm{Inf}_i^{(\cdot)}(C)\bigr](1) = \int_0^1 \mathrm{Inf}_i^{(t)}(C)\,dt = \frac{1}{n!}\sum_{\pi \in S_n}\Bigl(C\bigl(S_\pi(i) \cup \{i\}\bigr) - C\bigl(S_\pi(i)\bigr)\Bigr) =: \phi_i^{\mathrm{SS}}(C), \qquad \sum_{i=1}^n \phi_i^{\mathrm{SS}}(C) = 1.\;} \tag{I.11}$$
   - *For every order $m \ge 2$ and every monotone $C$ with $C(0^n) = 0$, the higher-order Shapley–Shubik Beta-semivalues $\phi_i^{(m)}(C) := I^m[\mathrm{Inf}_i^{(\cdot)}(C)](1)$ obey the exact conservation law:*
     $$\boxed{\;\sum_{i=1}^n I^m\bigl[\mathrm{Inf}_i^{(\cdot)}(C)\bigr](1) = I^{m-1}[p_C](1) \qquad (\forall m \ge 2).\;} \tag{I.12}$$

3. **(Exact Closed Forms for Canonical Boolean Families; `[PROVED]` + `[PROVED (computer-assisted)]`):** *For all $n \ge 1$ and $m \ge 1$:*
   $$\begin{aligned}
   I^m[p_{\mathrm{AND}_n}](1) &= \frac{n!}{(n + m)!} = \frac{1}{m!\binom{n+m}{m}}, \\[4pt]
   I^m[p_{\mathrm{OR}_n}](1) &= \frac{n}{m!\,(n + m)}, \\[4pt]
   I^m[p_{\mathrm{Parity}_n}](1) &= \frac{1}{2\,m!} - \frac{1}{2^{m+1}(m - 1)!}\sum_{r=0}^{m-1}\binom{m - 1}{r}\frac{1 + (-1)^{n+r}}{n + r + 1} \qquad \left(m=1:\; \tfrac{n}{2(n+1)}\text{ even }n,\; \tfrac{1}{2}\text{ odd }n\right), \\[4pt]
   I^m[p_{\mathrm{Maj}_{2k+1}}](1) &= \frac{(2k + 1)!}{(2k + 1 + m)!}\binom{k + m}{m} = \frac{1}{m!}\prod_{j=1}^m \frac{k + j}{2k + 1 + j} \qquad \left(m=1:\; \tfrac{1}{2};\quad m=2:\; \tfrac{k+2}{4(2k+3)}\right), \\[4pt]
   I^m[p_{\mathrm{Imp}_n}](1) &= \frac{1}{(m - 1)!}\sum_{k=0}^n \mathrm{B}(k + 1,\, n - k + m) = m\,I^{m+1}[p_{\mathrm{Imp}_{n-1}}](1) + \frac{n!}{(n + m)!}, \quad I^1[p_{\mathrm{Imp}_n}](1) = \frac{1}{2^{n+1}}\sum_{j=1}^{n+1}\frac{2^j}{j}.
   \end{aligned} \tag{I.13}$$

4. **(Exact $s = -1$ Hausdorff Hankel PSD Equivalence & Hilbert-Matrix Markov Sandwich vs. `[NULL]` Direct Box–Cox Obstruction; `[PROVED]` + `[CITED]` + `[NULL]`):**
   *Define the rescaled Beta-moment sequence $\mu_r(C) := r!\,I^{r+1}[p_C](1) = \int_0^1 u^r\,p_C(1 - u)\,du$ ($r \ge 0$).*
   - **Universal Hausdorff PSD Membership:** *For **every** Boolean function $C : \{0, 1\}^n \to \{0, 1\}$, $d\nu_C(u) := p_C(1 - u)\,du$ and $d\nu_{\neg C}(u) := (1 - p_C(1 - u))\,du$ are nonnegative Borel measures on $[0, 1]$. Consequently, for every truncation order $d \ge 1$, the moment vector $(\mu_0(C), \dots, \mu_d(C))$ lies unconditionally inside the exact $s = -1$ **truncated Hausdorff Hankel PSD cone** of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem II.1(3) ($H_0, H_1, H_+, H_- \succeq 0$, strictly positive definite whenever $C \not\equiv 0, 1$), and its Box–Cox polynomial moment transform*
     $$P_{C, d}^{\mathrm{BC}}(x) := \sum_{k=0}^d \binom{d}{k}\mu_k(C)\,(x - 1)^k = \int_0^1 \bigl((1 - u) + u x\bigr)^d\,p_C(1 - u)\,du \tag{I.14}$$
     *is unconditionally a **positive $s = -1$ rank mixture**! Furthermore, the Markov box constraint $0 \le p_C(1-u) \le 1$ enforces the exact **Hilbert-matrix operator sandwich** for every $r \ge 0$:*
     $$\boxed{\;\mathbf{0} \;\preceq\; H_0^{(r)}(C) := \bigl(\mu_{i+j}(C)\bigr)_{0 \le i,j \le r} \;\preceq\; \mathcal{H}_r := \left(\frac{1}{i + j + 1}\right)_{0 \le i,j \le r},\;} \tag{I.15}$$
     *with $\mathcal{H}_r - H_0^{(r)}(C) = H_0^{(r)}(\neg C) \succeq 0$.*
   - **Sharp Contrast (`[NULL]` Direct Box–Cox Failure):** *In contrast, the reliability polynomial $p_C(t)$ **itself** does NOT generically lie in the degree-$n$ positive $s = -1$ rank-mixture cone (where $m_k(p_C) = \frac{D^k p_C(1)}{n(n-1)\cdots(n-k+1)} = \Delta^k \bar{N}_{n-k}(C)$). Explicit witness: $p_{\mathrm{OR}_2}(t) = 2t - t^2 = 1 - (t - 1)^2$ has $(m_0, m_1, m_2) = (1, 0, -1)$ and $\det H_0 = -1 < 0$. Passing from $p_C$ to its iterated-integral tower $I^{r+1}[p_C](1)$ is precisely the smoothing transform that lifts **every** Boolean circuit into the $s = -1$ Hausdorff PSD cone!*

*Proof.*
(1) Integrating $p_C(t) = \sum_{k=0}^n N_k(C) t^k(1-t)^{n-k}$ against $\frac{(1-t)^{m-1}}{(m-1)!}$ uses $\int_0^1 t^k(1-t)^{n-k+m-1}\,dt = \mathrm{B}(k+1, n-k+m) = \frac{k!\,(n-k+m-1)!}{(n+m)!}$; substituting $N_k(C) = \frac{n!}{k!\,(n-k)!}\bar{N}_k(C)$ cancels $k!$ and gives $\binom{n-k+m-1}{m-1}$, proving (I.10). As $m \to \infty$, $m(1-t)^{m-1}\,dt \Rightarrow \delta_0$, giving $m!\,I^m[p_C](1) \to p_C(0) = C(0^n)$. For uniqueness, if $\int_0^1 u^r q(u)\,du = 0$ for all $0 \le r \le n$ and $\deg q \le n$, then $\int_0^1 q(u)^2\,du = 0 \implies q \equiv 0$.

(2) Since $\mathrm{Inf}_i^{(t)}(C) = \sum_{S \subseteq [n]\setminus\{i\}} t^{|S|}(1-t)^{n-1-|S|}\Delta_i C(\mathbf{1}_S)$, integrating on $[0, 1]$ yields $\sum_{k=0}^{n-1}\frac{k!(n-1-k)!}{n!}\sum_{|S|=k}\Delta_i C(\mathbf{1}_S) = \phi_i^{\mathrm{SS}}(C)$, and summing over $i$ gives $\int_0^1 p_C'(t)\,dt = p_C(1) - p_C(0) = 1$, proving (I.11). For $m \ge 2$, integration by parts yields
$$\sum_{i=1}^n I^m[\mathrm{Inf}_i^{(\cdot)}(C)](1) = \frac{1}{(m-1)!}\int_0^1 (1 - t)^{m-1} p_C'(t)\,dt = -\frac{p_C(0)}{(m-1)!} + \frac{1}{(m-2)!}\int_0^1 (1-t)^{m-2} p_C(t)\,dt = I^{m-1}[p_C](1)$$
whenever $p_C(0) = 0$, proving (I.12).

(3) `AND_n` ($\bar{N}_k = \delta_{k,n}$) and `OR_n` ($p(t) = 1 - (1-t)^n$) follow immediately from (I.10). For `Parity_n`, putting $u = 1 - t$ and expanding $u^{m-1} = 2^{-(m-1)}\sum_{r=0}^{m-1}\binom{m-1}{r}(2u-1)^r$ evaluates $\int_0^1 u^{m-1}(2u-1)^n\,du = 2^{-m}\sum_{r=0}^{m-1}\binom{m-1}{r}\frac{1+(-1)^{n+r}}{n+r+1}$, proving the `Parity_n` formula. For `Majority_{2k+1}`, $\bar{N}_j = \mathbf{1}[j \ge k+1]$ in (I.10) reduces by the hockey-stick identity $\sum_{r=0}^k \binom{r+m-1}{m-1} = \binom{k+m}{m}$ to $\frac{(2k+1)!}{(2k+1+m)!}\binom{k+m}{m}$. For `ImpChain_n`, $p_{\mathrm{Imp}_n}(t) = (1-t)p_{\mathrm{Imp}_{n-1}}(t) + t^n$ integrates directly to $I^m[p_{\mathrm{Imp}_n}](1) = m\,I^{m+1}[p_{\mathrm{Imp}_{n-1}}](1) + \frac{n!}{(n+m)!}$, while at $m = 1$ substituting $t = \frac{1-v}{2}$ in $\int_0^1 \frac{(1-t)^{n+1}-t^{n+1}}{1-2t}\,dt$ gives $2^{-(n+1)}\int_0^1 \frac{(1+v)^{n+1}-(1-v)^{n+1}}{v}\,dv = 2^{-(n+1)}\sum_{j=1}^{n+1}\frac{2^j}{j}$.

(4) Because $p_C(1-u) \ge 0$ and $1 - p_C(1-u) \ge 0$ on $[0, 1]$, for every vector $v = (v_0, \dots, v_r) \in \mathbb{R}^{r+1}$ we have $v^\top H_0^{(r)}(C) v = \int_0^1 (\sum_{i=0}^r v_i u^i)^2 p_C(1-u)\,du \ge 0$ and similarly for $H_1, H_+, H_-$ and $\mathcal{H}_r - H_0^{(r)}(C) = H_0^{(r)}(\neg C)$ (with strict positivity whenever $p_C \not\equiv 0, 1$, since a nonzero polynomial has finitely many roots), proving (I.14)–(I.15) by [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem II.1(3) (`[CITED]`: Krein–Nudelman 1977). The $p_{\mathrm{OR}_2}$ witness is direct arithmetic. $\blacksquare$

*(Verified symbolically across all 8 test functions, $n = 3..6$, $m = 1..5$, direct $n!$-permutation Shapley–Shubik sums on asymmetric weighted games, and 6×6 50-digit Hankel eigenvalues in `verify_iterated_combinatorics_boolean_5d.py` Group 1, Checks #109–#259.)*

---

## Part II — Iterated Calculus on the Continuous Schaefer $q$-Fold $F_{n,q}(x)$, Stirling–Möbius Duality & Exact Bonami–Beckner Möbius Rank Flow

Recall from [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md) Theorem I.2 the $n$-ary zero-centered $s = -1$ Schaefer $q$-fold:
$$F_{n, q}(x_1, \dots, x_n) := \bigoplus_{i=1}^n{}_{\!q}\; x_i = \frac{\prod_{i=1}^n (1 + q x_i) - 1}{q} = \sum_{k=1}^n q^{k-1}\,e_k(x_1, \dots, x_n), \tag{II.1}$$
which deforms integer addition ($q = 0$) through $\mathrm{OR}_n$ ($q = -1$) to $\mathrm{Parity}_n$ ($q = -2$) while staying inside $[0, 1]$ on $\{0, 1\}^n$ for all $q \in [-2, -1]$.

### II.1 Theorem II.1 — Iterated $q$- & Variable-Differentiation on $F_{n,q}(x)$: Exact Threshold-Gate Generating Function

**Theorem II.1 (All-order $\partial_q^m$ and $\partial_{x_S}$ calculus of $F_{n,q}(x)$ & exact Boolean threshold-gate tower at $q = -1$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*For every $n \ge 1$ and $0 \le m \le n - 1$ (and identically $0$ for $m \ge n$):*

1. **(Exact Elementary-Symmetric Formula):** *For all $x \in \mathbb{C}^n$ and $q \in \mathbb{C}$,*
   $$\boxed{\;\partial_q^m F_{n, q}(x) = \sum_{k=m+1}^n \frac{(k - 1)!}{(k - 1 - m)!}\,q^{k - 1 - m}\,e_k(x) = m!\sum_{k=m+1}^n \binom{k - 1}{m} q^{k - 1 - m}\,e_k(x).\;} \tag{II.2}$$

2. **(Three Distinguished Boolean Specializations on $\{0, 1\}^n$, $w := |x|$):**
   - **At $q = 0$ (additive / symmetric basis):** $\left.\partial_q^m F_{n, q}(x)\right|_{q = 0} = m!\,e_{m+1}(x) = m!\binom{|x|}{m+1}$. Hence $\{1\} \cup \{\frac{1}{m!}\partial_q^m F_{n,q}(x)|_{q=0}\}_{m=0}^{n-1}$ spans the space of ALL symmetric Boolean functions via $g(|x|) = g(0) + \sum_{m=0}^{n-1}\frac{\Delta^{m+1}g(0)}{m!}\partial_q^m F_{n,q}(x)\big|_{q=0}$.
   - **At $q = -1$ (`OR_n` $\implies$ EXACT Boolean Threshold-Gate Generating Function!):** *On $\{0, 1\}^n$, the $m$-th $q$-derivative at $q = -1$ is **identically $m!$ times the $(m+1)$-threshold Boolean gate $\mathrm{Thr}_{m+1}^n(x) := \mathbf{1}[|x| \ge m + 1]$**!*
     $$\boxed{\;\frac{1}{m!}\left.\partial_q^m F_{n, q}(x)\right|_{q = -1} \equiv \mathrm{Thr}_{m+1}^n(x) = \mathbf{1}\bigl[|x| \ge m + 1\bigr] \qquad \Longleftrightarrow \qquad F_{n, q}(x) \equiv \sum_{m=0}^{n-1} \mathrm{Thr}_{m+1}^n(x)\,(1 + q)^m \quad (\forall x \in \{0, 1\}^n).\;} \tag{II.3}$$
     *In particular, $m = 0$ gives $\mathrm{OR}_n$, $m = n - 1$ gives $\mathrm{AND}_n$, and for odd $n = 2k + 1$ at $m = k$:*
     $$\boxed{\;\mathrm{Majority}_{2k+1}(x) \;\equiv\; \frac{1}{k!}\left.\partial_q^k F_{2k+1,\, q}(x)\right|_{q = -1} \qquad (\forall x \in \{0, 1\}^{2k+1})!\;} \tag{II.4}$$
   - **At $q = -2$ (`Parity_n` $\implies$ exact signed Boolean-lattice Möbius sum):**
     $$\frac{1}{m!}\left.\partial_q^m F_{n, q}(x)\right|_{q = -2} = \sum_{k=m+1}^n (-2)^{k-1-m}\binom{k - 1}{m} e_k(x) = \frac{1}{2^{m+1}}\left[1 - (-1)^w\sum_{r=0}^m (-2)^r \binom{w}{r}\right] \qquad (x \in \{0, 1\}^n,\; w = |x|). \tag{II.5}$$

3. **(Self-Similar Iterated Variable-Differentiation):** *For every nonempty subset $S \subseteq [n]$ of size $|S| = m$,*
   $$\frac{\partial^m F_{n, q}}{\partial x_S}(x) = q^{m - 1}\prod_{i \notin S}(1 + q x_i) = q^{m - 1}\Bigl(1 + q\,F_{n - m,\, q}\bigl(x_{[n]\setminus S}\bigr)\Bigr), \tag{II.6}$$
   *and on the symmetric diagonal $f_{n, q}(t) := F_{n, q}(t, \dots, t) = \frac{(1+qt)^n - 1}{q}$, $D_t^m f_{n, q}(t) = \frac{n!}{(n-m)!}\,q^{m-1}(1+qt)^{n-m}$.*

*Proof.*
(1) Term-by-term differentiation of (II.1) yields (II.2) immediately.
(2) Setting $q = 0$ in (II.2) retains only $k = m + 1$, giving $m!\,e_{m+1}(x)$. For $x \in \{0, 1\}^n$ with $w = |x|$, $F_{n, q}(x) = \frac{(1+q)^w - 1}{q} = \sum_{m=0}^{w-1}(1+q)^m = \sum_{m=0}^{n-1}\mathbf{1}[w \ge m + 1](1+q)^m$ (empty sum $0$ if $w = 0$); extracting $m!\,[(1+q)^m]$ proves (II.3)–(II.4) in one line! For $q = -2$, writing $q = -2 + \delta$ gives $F_{n, -2+\delta}(x) = \frac{1 - (-1)^w(1 - \delta)^w}{2 - \delta} = \bigl(\sum_{j=0}^\infty \frac{\delta^j}{2^{j+1}}\bigr)\bigl(1 - (-1)^w\sum_{r=0}^w (-1)^r\binom{w}{r}\delta^r\bigr)$; extracting $[\delta^m]$ gives $\frac{1}{2^{m+1}} - (-1)^w\sum_{r=0}^m \frac{(-1)^r\binom{w}{r}}{2^{m-r+1}} = \frac{1}{2^{m+1}}[1 - (-1)^w\sum_{r=0}^m (-2)^r\binom{w}{r}]$, proving (II.5).
(3) Differentiating $q^{-1}(\prod_{i=1}^n (1 + q x_i) - 1)$ with respect to each $x_i$ ($i \in S$) pulls down $q$ per variable, yielding (II.6). $\blacksquare$

---

### II.2 Theorem II.2 — Exact Stirling-1 / Stirling-2 $\longleftrightarrow$ Boolean-Lattice Möbius Duality in $\Psi^{(m)}_{1, q_0}$

Recall from [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem II.4 and [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) Theorem I.1 that Construction A's higher potential polynomials $\Psi^{(m)}_{1, q_0}(t) = \sum_{k=1}^{m+1}(1-q_0)^{k-1} q_0^{m+1-k} a_{m,k}\,t^k$ (reciprocal Stirling-2 coefficients $a_{m,k} = \frac{1}{k!}h_{m+1-k}(1, \frac{1}{2}, \dots, \frac{1}{k})$) form an exact basis of $t\,\mathbb{R}_{\le n-1}[t]$ for every $q_0 \in [0, 1)$, inverted by unsigned Stirling numbers of the first kind $|s(k, j)|$ via $t^k = \frac{k}{(1-q_0)^{k-1}}\sum_{m=0}^{k-1}(-1)^{k-1-m}|s(k, k-m)| q_0^{k-1-m}\Psi^{(m)}_{1,q_0}(t)$.

**Theorem II.2 (Stirling-1 / Boolean-lattice Möbius duality & exact $\Psi^{(m)}_{1,q_0}$ expansions of canonical Boolean functions; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Fix $q_0 \in [0, 1)$ and set $\rho_0 := \frac{q_0}{1 - q_0}$.*

1. **(Universal Stirling–Möbius Duality Formula):** *Every Boolean function $C : \{0, 1\}^n \to \{0, 1\}$ has the exact finite $\Psi^{(m)}_{1, q_0}$-basis expansion $p_C(t) = C(0^n) + \sum_{m=0}^{n-1} \beta_m(q_0; p_C)\,\Psi^{(m)}_{1, q_0}(t)$ with coefficients governed jointly by unsigned Stirling numbers $|s(k, k-m)|$ and $k$-subcube Möbius differences anchored at $0^n$:*
   $$\boxed{\;\beta_m(q_0; p_C) = \frac{1}{(1 - q_0)^m}\sum_{k=m+1}^n (-1)^{k - 1 - m}\,k\,\bigl|s(k,\, k - m)\bigr|\,\rho_0^{k - 1 - m}\left(\sum_{|S| = k} \Delta_S C(0^n)\right) \qquad (0 \le m \le n - 1).\;} \tag{II.7}$$

2. **(Exact Closed Forms & Strict Sign Alternation for Canonical Boolean Families):** *For $0 \le m \le n - 1$:*
   - **$\mathrm{AND}_n$** *(pure single unsigned Stirling-1 term)*:
     $$\beta_m\bigl(q_0;\, p_{\mathrm{AND}_n}\bigr) = \frac{n}{(1 - q_0)^m}\,(-1)^{n - 1 - m}\,\bigl|s(n,\, n - m)\bigr|\,\rho_0^{n - 1 - m}. \tag{II.8}$$
   - **$\mathrm{OR}_n$** *(zero cancellation; strict sign $(-1)^m$ for all $q_0 \in (0, 1)$)*:
     $$\beta_m\bigl(q_0;\, p_{\mathrm{OR}_n}\bigr) = \frac{(-1)^m}{(1 - q_0)^m}\sum_{k=m+1}^n k\binom{n}{k}\,\bigl|s(k,\, k - m)\bigr|\,\rho_0^{k - 1 - m}. \tag{II.9}$$
   - **$\mathrm{Parity}_n$** *(zero cancellation; strict sign $(-1)^m$ for all $q_0 \in (0, 1)$)*:
     $$\beta_m\bigl(q_0;\, p_{\mathrm{Parity}_n}\bigr) = \frac{(-1)^m 2^m}{(1 - q_0)^m}\sum_{k=m+1}^n k\binom{n}{k}\,\bigl|s(k,\, k - m)\bigr|\,(2\rho_0)^{k - 1 - m}. \tag{II.10}$$
   - **$\mathrm{Majority}_{2k+1}$** ($n = 2k + 1$; *zero cancellation; strict sign $(-1)^{k+m}$ for all $q_0 \in (0, 1)$!*):
     $$\boxed{\;\beta_m\bigl(q_0;\, p_{\mathrm{Maj}_{2k+1}}\bigr) = \frac{(-1)^{k + m}}{(1 - q_0)^m}\sum_{r=\max(k+1,\, m+1)}^{2k+1} r\binom{2k + 1}{r}\binom{r - 1}{k}\,\bigl|s(r,\, r - m)\bigr|\,\rho_0^{r - 1 - m}.\;} \tag{II.11}$$
   - **Diagonal Schaefer $q$-fold** $f_{n, q}(t) = \frac{(1+qt)^n - 1}{q}$:
     $$\beta_m\bigl(q_0;\, f_{n, q}\bigr) = \frac{1}{(1 - q_0)^m}\sum_{k=m+1}^n (-1)^{k - 1 - m}\,k\binom{n}{k} q^{k-1}\,\bigl|s(k,\, k - m)\bigr|\,\rho_0^{k - 1 - m}. \tag{II.12}$$

*Proof.*
By Theorem I.1(1) at $t = 0$, the Maclaurin coefficient $[t^k] p_C(t)$ equals $\frac{D^k p_C(0)}{k!} = \sum_{|S|=k} \Delta_S C(0^n)$. Substituting into [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem II.4(3) proves (II.7). Specializing $[t^k] p_C(t)$ gives: $\delta_{k,n}$ for $\mathrm{AND}_n$; $(-1)^{k-1}\binom{n}{k}$ for $\mathrm{OR}_n$; $(-1)^{k-1} 2^{k-1}\binom{n}{k}$ for $\mathrm{Parity}_n$; and $\binom{n}{k} q^{k-1}$ for $f_{n,q}$, yielding (II.8)–(II.10) and (II.12). For $\mathrm{Majority}_{2k+1}$, expanding $p_{\mathrm{Maj}_{2k+1}}(t) = \sum_{j=k+1}^{2k+1}\binom{2k+1}{j} t^j (1-t)^{2k+1-j}$ gives $[t^r] p_{\mathrm{Maj}_{2k+1}} = \binom{2k+1}{r}\sum_{j=k+1}^r (-1)^{r-j}\binom{r}{j} = (-1)^{r-k-1}\binom{2k+1}{r}\binom{r-1}{k}$ ($k+1 \le r \le 2k+1$). Multiplying $(-1)^{r-k-1}$ by $(-1)^{r-1-m}$ yields $(-1)^{k+m}$ independently of $r$, proving (II.11) and strict sign alternation! $\blacksquare$

---

### II.3 Theorem II.3 — Flagship Discovery: Exact Bonami–Beckner Noise Operator $T_\rho$ as a 1-Parameter Möbius Rank Flow on $s = -1$

Recall the **Bonami–Beckner noise operator** $T_\rho$ ($\rho \in [-1, 1]$, extended polynomially to $\rho \in \mathbb{C}$): for $x \in \{0, 1\}^n$, draw $x' \sim N_\rho(x)$ independently per coordinate with $\mathbb{P}[x_i' = x_i] = \frac{1+\rho}{2}$ and $\mathbb{P}[x_i' = 1 - x_i] = \frac{1-\rho}{2}$, and set $(T_\rho f)(x) := \mathbb{E}_{x' \sim N_\rho(x)}[f(x')] = \sum_{S \subseteq [n]} \rho^{|S|} \widehat{f}(S)\chi_S(1 - 2x)$. Remarkably, **$T_\rho$ preserves the $s = -1$ Schaefer $q$-fold family identically (up to affine scaling) by acting as an exact 1-parameter Möbius group flow on the hyperoperation rank $q$!**

**Theorem II.3 (Exact Bonami–Beckner Möbius rank flow on $s = -1$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $n \ge 1$ and $(q, \rho) \in \mathbb{C}^2$ with $\Lambda(\rho, q) := 1 + \frac{q(1 - \rho)}{2} \neq 0$. Define the **noise-renormalized Möbius rank***
$$\boxed{\;\tilde{q}(\rho, q) := \frac{2\rho\,q}{2 + q(1 - \rho)} = \frac{\rho\,q}{\Lambda(\rho, q)}.\;} \tag{II.13}$$

1. **(Exact Closure of the Schaefer $q$-Fold Under $T_\rho$):** *For **every** $x \in \{0, 1\}^n$ (and identically as multilinear polynomials in $x_1, \dots, x_n$),*
   $$\boxed{\;T_\rho\bigl[F_{n, q}\bigr](x) \;=\; \underbrace{\frac{\bigl(1 + \frac{q(1 - \rho)}{2}\bigr)^n - 1}{q}}_{\displaystyle C_n(\rho, q) \;=\; F_{n, q}\!\left(\tfrac{1-\rho}{2},\dots,\tfrac{1-\rho}{2}\right)} \;+\; \underbrace{\rho\left(1 + \frac{q(1 - \rho)}{2}\right)^{n - 1}}_{\displaystyle A_n(\rho, q)}\,F_{n,\, \tilde{q}(\rho, q)}(x).\;} \tag{II.14}$$

2. **(Exact Semigroup Law, Cayley Linearization, & Logistic Ornstein–Uhlenbeck Heat-Flow ODE):**
   - *Möbius group law:* $\tilde{q}\bigl(\rho_1,\, \tilde{q}(\rho_2, q)\bigr) \equiv \tilde{q}(\rho_1\rho_2,\, q)$ and $\tilde{q}(1, q) \equiv q$.
   - *Exact Cayley linearization:* Under the **Schaefer Cayley coordinate** $\xi(q) := \frac{q}{2 + q} \in \mathbb{CP}^1$, the Möbius flow conjugates to **pure multiplicative scaling**:
     $$\boxed{\;\xi\bigl(\tilde{q}(\rho, q)\bigr) \equiv \rho\,\xi(q).\;} \tag{II.15}$$
   - *Exact logistic heat-flow ODE:* Setting $\rho = e^{-\tau}$ ($\tau \ge 0$, so $T_{e^{-\tau}} = e^{-\tau L}$ is the Boolean hypercube heat semigroup generated by the number operator $L \chi_S = |S|\chi_S$), the rank $\tilde{q}(\tau) := \tilde{q}(e^{-\tau}, q)$ solves the **exact autonomous logistic ODE**:
     $$\boxed{\;\frac{d\tilde{q}}{d\tau} = -\frac{\tilde{q}(\tilde{q} + 2)}{2}.\;} \tag{II.16}$$

3. **(Complete Phase Portrait, Fixed Points, `OR` Decay, `AND` Pole, & Bit-Flip Duality):**
   - **Exact Fixed Points:** **$q = 0$** (integer addition $\sum x_i$, globally attracting as $\tau \to +\infty$ with eigenvalue $-1$: $T_\rho[\sum x_i] = n\frac{1-\rho}{2} + \rho\sum x_i$) and **$q = -2$** ($\mathrm{Parity}_n$, repelling as $\tau \to +\infty$ with eigenvalue $+1$: $\tilde{q}(\rho, -2) \equiv -2$, $T_\rho[\mathrm{Parity}_n] = \frac{1-\rho^n}{2} + \rho^n\mathrm{Parity}_n$!).
   - **Smooth Decay of $\mathrm{OR}_n$ ($q = -1$) Toward Addition:** For $\rho \in [0, 1]$,
     $$\tilde{q}(\rho, -1) = -\frac{2\rho}{1 + \rho} \in [-1, 0], \qquad T_\rho[\mathrm{OR}_n](x) = 1 - \left(\frac{1+\rho}{2}\right)^n + \rho\left(\frac{1+\rho}{2}\right)^{n-1} F_{n,\, -\frac{2\rho}{1+\rho}}(x). \tag{II.17}$$
     *(Thus the Boolean interval $[-2, 0]$ is positively invariant under noise, whereas the Schaefer interval $[-2, -1]$ is NOT: any noise $\rho < 1$ pushes $\mathrm{OR}_n$ strictly into $(-1, 0)$ toward additive linearity, while hypercontractive reverse noise $\rho > 1$ drives $(-1, 0)$ back across $-1$ toward $\mathrm{Parity}_n$!)*
   - **Finite-Noise Collapse to Pure $\mathrm{AND}_n$ for $q < -2$:** At the exact pole $\Lambda(\rho_*, q) = 0 \iff \rho_* = 1 + \frac{2}{q} \in (0, 1)$ (e.g., $q = -4, \rho_* = \frac{1}{2}$), $\tilde{q} \to \infty$ and $T_{\rho_*}[F_{n,q}](x) = -\frac{1}{q} + q^{n-1}\rho_*^n\,\mathrm{AND}_n(x)$ collapses onto **pure $\mathrm{AND}_n$**!
   - **Bit-Flip / De Morgan Involution ($\rho = -1$):** At $\rho = -1$ ($T_{-1} f(x) = f(\mathbf{1} - x)$), $\tilde{q}(-1, q) = -\frac{q}{1 + q}$ is an exact Möbius involution (mapping $q = -1$ to the $\mathrm{AND}_n$ pole $\infty$ via $\mathrm{OR}_n(\mathbf{1}-x) = 1 - \mathrm{AND}_n(x)$, and fixing $q = 0, -2$), conjugate to the De Morgan gauge flip $q \mapsto -q$ of [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md) Theorem I.1(2).

4. **(Exact Spectral-Center Flow & Closed-Form Noise Stability):** *Under $T_\rho$, the binomial Fourier spectral center $p_{\mathrm{spec}}(q) = \frac{q^2}{q^2 + (2+q)^2} = \frac{\xi(q)^2}{1 + \xi(q)^2}$ of [`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md) Theorem I.2(3) and the Boolean noise stability $\mathrm{Stab}_\rho(F_{n,q}) := \mathbb{E}_{x \sim \mathrm{Unif}}[F_{n,q}(x)\,T_\rho F_{n,q}(x)]$ obey the exact closed laws*
   $$\boxed{\;p_{\mathrm{spec}}\bigl(\tilde{q}(\rho, q)\bigr) = \frac{\rho^2\,p_{\mathrm{spec}}(q)}{\bigl(1 - p_{\mathrm{spec}}(q)\bigr) + \rho^2\,p_{\mathrm{spec}}(q)},\;} \tag{II.18}$$
   $$\mathrm{Stab}_\rho\bigl(F_{n, q}\bigr) = \left(\frac{(1 + q/2)^n - 1}{q}\right)^2 + \frac{1}{q^2}\left[\left(\Bigl(1 + \frac{q}{2}\Bigr)^2 + \rho\Bigl(\frac{q}{2}\Bigr)^2\right)^n - \Bigl(1 + \frac{q}{2}\Bigr)^{2n}\right]. \tag{II.19}$$

*Proof.*
(1) Since coordinates $x_1', \dots, x_n'$ are conditionally independent given $x$ with $\mathbb{E}[x_i' \mid x_i] = \frac{1-\rho}{2} + \rho x_i$,
$$T_\rho[1 + q x_i] = 1 + q\left(\frac{1-\rho}{2} + \rho x_i\right) = \Lambda(\rho, q)\Bigl(1 + \tilde{q}(\rho, q)\,x_i\Bigr).$$
Taking the product over $i = 1, \dots, n$, subtracting $1$, dividing by $q$, and substituting $\prod_{i=1}^n (1 + \tilde{q} x_i) = 1 + \tilde{q}\,F_{n, \tilde{q}}(x)$ with $\Lambda(\rho, q)\tilde{q} = \rho q$ yields
$$T_\rho[F_{n,q}](x) = \frac{\Lambda^n(1 + \tilde{q} F_{n,\tilde{q}}(x)) - 1}{q} = \frac{\Lambda^n - 1}{q} + \rho\,\Lambda^{n-1} F_{n, \tilde{q}}(x),$$
proving (II.14).
(2) Directly,
$$\xi\bigl(\tilde{q}(\rho, q)\bigr) = \frac{2\rho q}{2(2 + q(1-\rho)) + 2\rho q} = \frac{2\rho q}{4 + 2q} = \rho\,\xi(q),$$
proving (II.15). The semigroup law $\tilde{q}(\rho_1, \tilde{q}(\rho_2, q)) = \tilde{q}(\rho_1\rho_2, q)$ is immediate from $\xi^{-1}(\rho_1(\rho_2 \xi(q))) = \xi^{-1}(\rho_1\rho_2 \xi(q))$. Differentiating $\xi(\tilde{q}(\tau)) = e^{-\tau}\xi(q)$ with $\xi'(u) = \frac{2}{(2+u)^2}$ gives $\frac{2}{(2+\tilde{q})^2}\frac{d\tilde{q}}{d\tau} = -\frac{\tilde{q}}{2+\tilde{q}}$, proving (II.16).
(3) Every specialization follows directly by evaluating (II.13)–(II.14) at $q = 0, -2, -1$, $\rho = 1 + 2/q$, and $\rho = -1$.
(4) Since $\frac{p_{\mathrm{spec}}(q)}{1 - p_{\mathrm{spec}}(q)} = \xi(q)^2$, (II.15) gives $\frac{p_{\mathrm{spec}}(\tilde{q})}{1 - p_{\mathrm{spec}}(\tilde{q})} = \rho^2\frac{p_{\mathrm{spec}}(q)}{1 - p_{\mathrm{spec}}(q)}$, proving (II.18). By Parseval and `boolean_circuits_5d.md` eq. (1.9), $\mathrm{Stab}_\rho(F_{n,q}) = \widehat{F_{n,q}}(\emptyset)^2 + \sum_{k=1}^n \binom{n}{k}\rho^k \frac{1}{q^2}(1+q/2)^{2(n-k)}(q/2)^{2k}$, summing by the binomial theorem to (II.19). $\blacksquare$

*(Every single identity in Theorem II.3—including direct $2^n$-outcome probabilistic expectation sums, symbolic Fourier verification for $n = 2, 3, 4$, semigroup law, Cayley linearization, logistic ODE, all fixed points/poles/involutions, spectral-center flow, and noise stability—passed exact `SymPy` symbolic verification in `verify_iterated_combinatorics_boolean_5d.py` Group 2, Checks #317–#332.)*

---

## Part III — Exact 5D $\Psi^{(m)}_{1,q}$ Growth-Calculus Atlas of 8 Combinatorial Circuit & Boolean-Function Classes

Applying the $\Psi^{(m)}_{1,q}$ Complexity-Class Phase-Transition Theorem and Iterated Borel–EGF Ladder of [`iterated_growth_complexity_5d.md`](file:///D:/Math/operator_theory/theorems/iterated_growth_complexity_5d.md) Theorems I.1 & I.3—where any sequence $a = (a_n)$ with EGF $F_a(y) = \sum_{n \ge 0} a_n \frac{y^n}{n!}$ has exact critical convergence rank $q_{\max}(a) = \frac{1}{1 + \tau(a)}$ ($\tau(a) = \limsup |a_n|^{1/n}$), level-$k$ Borel lift $q_{\max}^{(k)}(a) = (1 + \limsup(|a_n|/(n!)^{k-1})^{1/n})^{-1}$, and 3-tier measured-growth coordinate $\mathcal{R}(a) = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$—we now classify **8 fundamental enumerative combinatorial circuit and Boolean-function classes** alongside the universal ceiling of all $2^{2^n}$ Boolean functions!

**Theorem III.1 (Exact 5D $\Psi^{(m)}_{1,q}$ growth-calculus classification of 8 combinatorial circuit & Boolean classes; `[PROVED]` + `[CITED]` + `[NUMERICAL]` to 50 dps).**

1. **(Single-Exponential / Regime-2 Circuit Classes — Strict Interior Stratification Below $q = \frac{1}{2}$):**
   - **Class 1 — Symmetric Boolean functions** ($a_n = 2^{n+1}$, EGF $2e^{2y}$, OGF $\frac{2}{1-2x}$): $\tau = 2 \implies \mathbf{q_{\max} = \frac{1}{3}}$.
   - **Class 2 — Linear / Affine $\mathbb{F}_2$ Boolean functions** (linear $2^n$, affine $2^{n+1}$; EGF $e^{2y}$ / $2e^{2y}$): $\tau = 2 \implies \mathbf{q_{\max} = \frac{1}{3}}$. *(Same 5D growth rank as symmetric functions, yet intersecting them in only 4 functions $\{0, 1, \mathrm{Parity}_n, \neg\mathrm{Parity}_n\}$!)*
   - **Class 3 — Catalan binary formula trees** ($C_n = \frac{1}{n+1}\binom{2n}{n}$, OEIS A000108; OGF $\frac{1-\sqrt{1-4x}}{2x}$, **exact Bessel EGF** $F_{\mathrm{Cat}}(y) = e^{2y}\bigl(I_0(2y) - I_1(2y)\bigr) = {}_1F_1(\frac{1}{2}; 2; 4y)$): $C_n \sim \frac{4^n}{\sqrt{\pi}\,n^{3/2}}$, $\tau = 4 \implies \mathbf{q_{\max} = \frac{1}{5} = 0.2}$.
   - **Class 4 — Unlabeled series–parallel circuits** (Riordan–Shannon 1942 / Otter 1948 / Moon 1987 `[CITED]`; essentially-series $b_n$ A000669: $1, 1, 2, 5, 12, 33, 90, 261, 766, 2312, \dots$; total $a_n^{\mathrm{SP}} = 2 b_n$ for $n \ge 2$ A000084: $1, 2, 4, 10, 24, 66, 180, 522, 1532, 4624, \dots$, satisfying $1 + 2 B(x) - x = \exp(\sum_{k=1}^\infty \frac{B(x^k)}{k})$): dominant square-root singularity $\rho_{\mathrm{SP}}$ solves $\frac{1+\rho}{2} + \sum_{k=2}^\infty \frac{B(\rho^k)}{k} = \ln 2$, giving
     $$\rho_{\mathrm{SP}} = 0.28083266698420035539\ldots, \qquad c_{\mathrm{SP}} = \rho_{\mathrm{SP}}^{-1} = 3.56083930953894332953\ldots, \qquad \boxed{\;q_{\max}(\mathrm{SP}) = \frac{1}{1 + c_{\mathrm{SP}}} = 0.21925788920221578961\ldots\;}$$
   - **Class 5 — Ordered read-once $\{\wedge, \vee\}$ Boolean formulas / Schröder trees** ($a_1 = 1$, $a_n = 2 s_n$ for $n \ge 2$, where little Schröder numbers $s_n$ A001003: $1, 1, 3, 11, 45, 197, 903, 4279, \dots$ have OGF $T(x) = \frac{1 + x - \sqrt{1 - 6x + x^2}}{4}$ and $s_n \sim \frac{\sqrt{3\sqrt{2}-4}}{4\sqrt{\pi}}\frac{(3+2\sqrt{2})^n}{n^{3/2}}$): $\tau = 3 + 2\sqrt{2} = (1 + \sqrt{2})^2 \implies$
     $$\boxed{\;q_{\max}(\mathrm{ReadOnce}_{\mathrm{ord}}) = \frac{1}{4 + 2\sqrt{2}} = \frac{2 - \sqrt{2}}{4} = 0.14644660940672623780\ldots\;}$$
     *(Remark — Labeled monotone read-once functions, OEIS A000311: $r_n = 1, 1, 4, 26, 236, 2752, \dots$ with EGF $e^{R(y)} = 1 + 2 R(y) - y$ and $\rho_{\mathrm{lab}} = 2\ln 2 - 1$ lie in Regime 3b with $q_{\max}^{(1)} = 0$ and exact **Borel-2 lift** $q_{\max}^{(2)} = \frac{2\ln 2 - 1}{2\ln 2} = 1 - \frac{1}{2\ln 2} = 0.27865247955551829632\ldots$!)*
   - **Exact Strict Ordering Inside $(0, \frac{1}{2})$:**
     $$\boxed{\;0 \;<\; \underbrace{\frac{2 - \sqrt{2}}{4}}_{\mathrm{ReadOnce}} \;<\; \underbrace{\frac{1}{5}}_{\mathrm{Catalan}} \;<\; \underbrace{\frac{1}{1 + c_{\mathrm{SP}}}}_{\mathrm{Series\text{-}Parallel}} \;<\; \underbrace{\frac{1}{3}}_{\mathrm{Symm}\;/\;\mathrm{Affine}} \;<\; \underbrace{\frac{1}{2}}_{\mathrm{Stolarsky / ETH}}.\;} \tag{III.1}$$

2. **(Super-Gevrey / Quadratic-Exponential Regime-3c Classes — Beyond ALL Finite Borel-$k$ Lifts, Yet Below Barnes $G$ & Dedekind!):**
   - **Class 6 — Linear Threshold Functions (LTFs / halfspaces on $\{0, 1\}^n$, OEIS A000609):** $L(0..8) = 2, 4, 14, 104, 1882, 94572, 15028134, 8378070864, 17561539552946$. By Zuev (1989) / Ojha (2000) / Schläfli–Cover (`[CITED]`), $L(n) = 2^{n^2 - O(n\log n)}$ ($\ln L(n) \sim (\ln 2) n^2$). Since $n^2 \gg k n \ln n$ for every fixed $k \ge 1$:
     $$\mathbf{q_{\max}^{(k)}(\mathrm{LTF}) = 0 \quad (\forall k \in \mathbb{Z}_{\ge 1})}, \qquad \mathcal{R}(\mathrm{LTF}) = \bigl(1,\; (2, 0),\; 0\bigr), \qquad (\mathcal{E}_1, \mathcal{E}_2) = (\infty,\; 2). \tag{III.2}$$
     *Thus LTFs transcend the ENTIRE finite-Gevrey factorial ladder $(n!)^k$ ($s_{\mathrm{scale}} = (1, 1)$), yet remain strictly below Barnes $G(n+2) \sim e^{\frac{1}{2}n^2\ln n}$ ($s_{\mathrm{scale}} = (2, 1)$) and strictly below Strip-3 Dedekind!*
   - **Class 7 — Labeled DAGs (circuit topologies on $n$ nodes, Robinson 1973 `[CITED]`, OEIS A003024):** $a_0 = 1$, $a_n = \sum_{k=1}^n (-1)^{k-1}\binom{n}{k} 2^{k(n-k)} a_{n-k}$ ($1, 1, 3, 25, 543, 29281, 3781503, 1138779265, 783702329343, \dots$) obeys Robinson's graphic GF $\sum_{n \ge 0} \frac{a_n}{n!\,2^{\binom{n}{2}}} x^n = \bigl(\sum_{n \ge 0} \frac{(-1)^n x^n}{n!\,2^{\binom{n}{2}}}\bigr)^{-1}$ and asymptotic $a_n \sim \frac{n!\,2^{\binom{n}{2}}}{M\,p^n}$ with
     $$p = 1.48807854559971029466\ldots, \qquad M = -p\,F'_{\mathrm{alt}}(p) = 0.57436237330931147692\ldots$$
     Again **$q_{\max}^{(k)}(\mathrm{DAG}) = 0$ for all finite $k \ge 1$** and $\mathcal{R}(\mathrm{DAG}) = (1, (2, 0), 0)$, $\mathcal{E}_2 = 2$. However, passing to the **graphic-Borel EGF** $F_{\mathrm{DAG}}^{\mathrm{graph}}(y) := \sum_{n=0}^\infty \frac{a_n}{2^{\binom{n}{2}}(n!)^2}\,y^n$ rescales $b_n := \frac{a_n}{n!\,2^{\binom{n}{2}}} \sim \frac{1}{M\,p^n}$ to exponential type $\tau = p^{-1} < 1$, assigning Labeled DAGs an **exact interior 5D rank INSIDE the integer forbidden gap $(\frac{1}{2}, 1)$**:
     $$\boxed{\;q_{\max}^{\mathrm{graph}}(\mathrm{DAG}) = \frac{1}{1 + p^{-1}} = \frac{p}{1 + p} = 0.59808342796550802050\ldots \in \left(\tfrac{1}{2},\; 1\right)!\;} \tag{III.3}$$

3. **(Doubly-Exponential / Strip-3 Boolean Classes & Exact $\frac{1}{2}\log_2(\pi n/2)$ Shift):**
   - **Class 8 — Monotone Boolean functions (Dedekind numbers $M(n)$, OEIS A000372)** ($M(0..9) = 2, 3, 6, 20, 168, 7581, 7828354, 2414682040998, 56130437228687557907788, 286386577668298411128469151667598498812366$) **vs. All Boolean functions ($B(n) = 2^{2^n}$):**
     By Kleitman–Markowsky (1975) / Korshunov (1981) (`[CITED]`), $\log_2 M(n) = \binom{n}{\lfloor n/2 \rfloor}(1 + O(2^{-n/2})) \sim \sqrt{\frac{2}{\pi n}}\,2^n$. Both $M(n)$ and $B(n) = 2^{2^n}$ have $q_{\max}^{(k)} = 0$ for all finite $k \ge 1$ and occupy the exact same **Strip-3 doubly-exponential tier** $\mathcal{R} = (2, (1, 0), 0)$ ($\mathcal{E}_1 = \mathcal{E}_2 = \infty$). Inside the base-2 Kneser super-logarithm $\operatorname{slog}_2(2^{2^u}) = 2 + \operatorname{slog}_2(u)$, peeling two logarithms separates them cleanly by the exact **Stirling–Korshunov double-log shift**:
     $$\boxed{\;\log_2\log_2 B(n) - \log_2\log_2 M(n) = \frac{1}{2}\log_2\!\left(\frac{\pi n}{2}\right) + O\!\left(\frac{1}{n}\right), \qquad \operatorname{slog}_2 B(n) - \operatorname{slog}_2 M(n) = \frac{\frac{1}{2}\log_2(\pi n/2)}{V_2(n)}\bigl(1 + o(1)\bigr) \to 0^+.\;} \tag{III.4}$$

*Proof.*
Every $q_{\max} = \frac{1}{1+\tau}$ and Borel-$k$ formula follows directly from [`iterated_growth_complexity_5d.md`](file:///D:/Math/operator_theory/theorems/iterated_growth_complexity_5d.md) Theorems I.1 & I.3 once $\tau$ is determined:
- Classes 1–2: $\tau = 2$ trivially.
- Class 3: ${}_1F_1(\frac{1}{2}; 2; 4y) = \sum_{n=0}^\infty \frac{(2n)!}{4^n n!(n+1)!}\frac{(4y)^n}{n!} = \sum_{n=0}^\infty C_n\frac{y^n}{n!}$, and Kummer's Bessel identity gives ${}_1F_1(\frac{1}{2}; 2; 4y) = e^{2y}(I_0(2y) - I_1(2y))$; Stirling's formula gives $C_n \sim 4^n / (\sqrt{\pi} n^{3/2}) \implies \tau = 4$.
- Class 4: Differentiating $1 + 2B(x) - x = \exp(B(x) + \sum_{k \ge 2} B(x^k)/k)$ in $B$ gives the square-root branch condition $2 = \exp(\dots) = 1 + 2B(\rho) - \rho \implies B(\rho) = \frac{1+\rho}{2}$ and $\frac{1+\rho}{2} + \sum_{k \ge 2} B(\rho^k)/k = \ln 2$, uniquely determining $\rho_{\mathrm{SP}} = c_{\mathrm{SP}}^{-1}$ (`[CITED]`: Otter 1948 / Moon 1987).
- Class 5: Little Schröder OGF $T(x) = \frac{1+x-\sqrt{1-6x+x^2}}{4}$ has dominant singularity $\rho = 3 - 2\sqrt{2} \implies \tau = 3 + 2\sqrt{2}$, so $q_{\max} = \frac{1}{4 + 2\sqrt{2}} = \frac{2-\sqrt{2}}{4}$. For labeled read-once $e^{R(y)} = 1 + 2R(y) - y$, $e^{R(\rho)} = 2 \implies R(\rho) = \ln 2 \implies \rho_{\mathrm{lab}} = 2\ln 2 - 1$, giving $\tau_2 = (2\ln 2 - 1)^{-1}$ and $q_{\max}^{(2)} = \frac{2\ln 2 - 1}{2\ln 2} = 1 - \frac{1}{2\ln 2}$.
- Classes 6–7: Since $\ln L(n) \sim (\ln 2) n^2$ and $\ln a_n^{\mathrm{DAG}} \sim \frac{\ln 2}{2} n^2$, for every fixed $k \ge 1$ we have $(a_n / (n!)^{k-1})^{1/n} \to +\infty$, giving $q_{\max}^{(k)} = 0$ and $\mathcal{R} = (1, (2, 0), 0)$. For Labeled DAGs, $F_{\mathrm{alt}}(x) = \sum_{k=0}^\infty \frac{(-1)^k x^k}{k!\,2^{\binom{k}{2}}}$ is entire with smallest positive simple root $p \approx 1.48808$, so $b_n = [x^n] F_{\mathrm{alt}}(x)^{-1} \sim (-p F'_{\mathrm{alt}}(p))^{-1} p^{-n} = M^{-1} p^{-n}$ has $\tau(b) = p^{-1}$, proving (III.3).
- Class 8: Taking $\log_2$ of $\log_2 M(n) = \sqrt{\frac{2}{\pi n}} 2^n (1 + O(n^{-1}))$ yields $\log_2\log_2 M(n) = n - \frac{1}{2}\log_2(\frac{\pi n}{2}) + O(n^{-1})$, and applying the mean-value asymptotic of $\operatorname{slog}_2$ (`measured_growth_6d.md` Lem. II.1(2)) proves (III.4). $\blacksquare$

#### Master Quantitative 8-Class Atlas & 50-Digit $\Psi^{(m)}_{1,q}$ Verification Table (`[NUMERICAL]`, $y = 0.7$, `verify_iterated_combinatorics_boolean_5d.py` Group 3)

| # | Combinatorial Circuit / Boolean Class | Exact Sequence / Asymptotics | $\tau$ | **5D $\Psi^{(m)}_{1,q}$ Rank $q_{\max}$** | Borel / Graphic Lift | **3-Tier Ruler $\mathcal{R}$** & $(\mathcal{E}_1, \mathcal{E}_2)$ | Subcritical Err / Supercritical Blowup ($y = 0.7$) |
|---|---|---|---|---|---|---|---|
| **1** | **Symmetric Boolean functions** | $2^{n+1}$ | $2$ | **$\frac{1}{3} \approx 0.333333$** | $q_{\mathrm{Tier1}} = 1$ | $(1,(1,0),0)$ · $(\infty,1)$ | $q=0.18$: **$2.01\times 10^{-39}$** / $q=0.42$: $8.65\times 10^{8}$ |
| **2** | **Linear / Affine $\mathbb{F}_2$ functions** | $2^n$ / $2^{n+1}$ | $2$ | **$\frac{1}{3} \approx 0.333333$** | $q_{\mathrm{Tier1}} = 1$ | $(1,(1,0),0)$ · $(\infty,1)$ | $q=0.18$: **$2.01\times 10^{-39}$** / $q=0.42$: $8.65\times 10^{8}$ |
| **3** | **Catalan binary formula trees** | $C_n \sim \frac{4^n}{\sqrt{\pi} n^{3/2}}$ (A000108) | $4$ | **$\frac{1}{5} = 0.200000$** | $q_{\mathrm{Tier1}} = 1$ | $(1,(1,0),0)$ · $(\infty,1)$ | $q=0.11$: **$3.49\times 10^{-39}$** / $q=0.28$: $2.09\times 10^{8}$ |
| **4** | **Series–Parallel circuits** | $a_n^{\mathrm{SP}}$ (A000084/A000669) | $c_{\mathrm{SP}} \approx 3.560839$ | **$0.2192578892\ldots$** | $q_{\mathrm{Tier1}} = 1$ | $(1,(1,0),0)$ · $(\infty,1)$ | $q=0.11$: **$2.30\times 10^{-45}$** / $q=0.30$: $3.47\times 10^{7}$ |
| **5** | **Read-Once $\{\wedge,\vee\}$ / Schröder** | $2 s_n \sim C(3+2\sqrt{2})^n n^{-3/2}$ | $3+2\sqrt{2} \approx 5.828427$ | **$\frac{2-\sqrt{2}}{4} \approx 0.146447$** | *Labeled:* $q_{\max}^{(2)} \approx 0.278652$ | $(1,(1,0),0)$ · $(\infty,1)$ | $q=0.07$: **$3.28\times 10^{-44}$** / $q=0.22$: $5.03\times 10^{9}$ |
| **6** | **Linear Threshold Functions (LTFs)** | $2^{n^2 - O(n\log n)}$ (A000609) | $+\infty$ | **$0$** *(Regime 3c)* | **$q_{\max}^{(k)} = 0\;\forall k$** | **$(1,(2,0),0)$** · $(\infty,2)$ | Borel $k=1,2,3$ all explode ($> 10^{15}$ at $n=60$) |
| **7** | **Labeled DAGs (circuit topologies)** | $\sim \frac{n!\,2^{\binom{n}{2}}}{M p^n}$ (A003024) | $+\infty$ | **$0$** *(Regime 3c)* | **$q_{\max}^{\mathrm{graph}} = \frac{p}{1+p} \approx 0.598083$** | **$(1,(2,0),0)$** · $(\infty,2)$ | Graphic lift $q=0.35$: **$1.34\times 10^{-51}$** / $q=0.72$: $3.66\times 10^{9}$ |
| **8** | **Monotone Boolean (Dedekind $M(n)$)** | $\sim 2^{\binom{n}{\lfloor n/2 \rfloor}}$ (A000372) | $+\infty$ | **$0$** *(Regime 3c)* | **$q_{\max}^{(k)} = 0\;\forall k$** | **$(2,(1,0),0)$** · $(\infty,\infty)$ | Shift vs. $2^{2^n}$: $\frac{1}{2}\log_2(\frac{\pi n}{2})$ ($|\mathrm{diff}| = 3.61\times 10^{-5}$ at $n=10^4$) |
| *Ceil.* | **All Boolean functions** | $2^{2^n}$ | $+\infty$ | **$0$** *(Regime 3c)* | $q_{\max}^{(k)} = 0\;\forall k$ | **$(2,(1,0),0)$** · $(\infty,\infty)$ | Strip-3 universal ceiling |

---

## Part IV — Unified Epistemic Summary, Repository Integration & Open Problems

### IV.1 Direct Connections to the Existing Repository

1. **[`boolean_circuits_5d.md`](file:///D:/Math/operator_theory/theorems/boolean_circuits_5d.md):** Theorem I.1 upgrades the first-order Russo–Margulis critical rank-velocity law $|r_C'(t_c)| = I^{(t_c)}(C)/\ln 3$ (Thm. III.1) to ALL derivative orders $m \ge 1$ and discovers the exact rational self-dual curvature invariant $r_C''(\frac{1}{2})/(r_C'(\frac{1}{2}))^2 \equiv -\frac{2}{3}$. Theorem II.1 shows that the continuous Schaefer $q$-fold $F_{n,q}(x)$ (Thm. I.2) generates ALL $n$ Boolean threshold gates at $q = -1$, while Theorem II.3 proves that Bonami–Beckner noise $T_\rho$ acts on $F_{n,q}$ as an exact 1-parameter Möbius rank flow whose Cayley coordinate $\xi(q) = \frac{q}{2+q}$ directly drives the binomial Fourier spectral center $p_{\mathrm{spec}}(q) = \frac{\xi(q)^2}{1+\xi(q)^2}$!
2. **[`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) & [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md):** Theorem I.2(4) resolves the $s = -1$ Hausdorff Hankel PSD cone (Thm. II.1(3)) for Boolean functions: $p_C(t)$ itself fails PSD membership (`OR_2`, `[NULL]`), whereas its $m$-fold iterated-integral tower $\mu_r(C) = r!\,I^{r+1}[p_C](1)$ maps EVERY Boolean function into the Hilbert-bounded Hausdorff PSD cone $0 \preceq H_0^{(r)}(C) \preceq \mathcal{H}_r$. Theorem II.2 binds Construction A's $\Psi^{(m)}_{1,q_0}$ Stirling-1 inversion (Thm. II.4) directly to Boolean-lattice Möbius subcube differences $\Delta_S C(0^n)$.
3. **[`iterated_growth_complexity_5d.md`](file:///D:/Math/operator_theory/theorems/iterated_growth_complexity_5d.md):** Theorem III.1 populates the single-exponential strip $(0, \frac{1}{2})$, the super-Gevrey quadratic-exponential stratum $(1, (2, 0), 0)$, and Strip 3 $(2, (1, 0), 0)$ with 8 canonical combinatorial circuit classes, and shows how Robinson's graphic-Borel lift places Labeled DAGs at $q_{\max}^{\mathrm{graph}} = \frac{p}{1+p} \approx 0.598083$ directly inside the integer forbidden gap $(\frac{1}{2}, 1)$!

### IV.2 Open Problems (`[OPEN]`)

1. **Hypercontractive Noise-Flow Extension Beyond the $s = -1$ Slice (`[OPEN]`):** Theorem II.3 proves that Bonami–Beckner noise $T_\rho$ acts as an exact Möbius flow $\tilde{q}(\rho, q) = \frac{2\rho q}{2 + q(1-\rho)}$ on the $s = -1$ Schaefer $q$-fold. Does the Box–Cox / elliptic generalization $A_{s, q;\, \tau}^{\mathrm{ell}}$ admit an approximate or exact renormalization-group rank flow under $T_\rho$ (or under $p$-biased noise $T_\rho^{(t)}$), and how does the Bonami–Beckner hypercontractivity threshold $(p-1)/(q'-1) = \rho^2$ interact with the 5D rank coordinate $q$?
2. **Exact Characterization of Boolean Functions Inside the Direct $s = -1$ Box–Cox PSD Cone (`[OPEN]`):** Theorem I.2(4) shows that `AND_n` lies inside the direct degree-$n$ Box–Cox positive rank-mixture cone while `OR_2` does not (`[NULL]`). Classify all Boolean functions $C : \{0, 1\}^n \to \{0, 1\}$ whose reliability polynomial $p_C(t)$ satisfies the degree-$n$ truncated Hausdorff Hankel PSD conditions directly (equivalently, $\Delta^k \bar{N}_{n-k}(C)$ is a truncated Hausdorff moment sequence).
3. **Graphic-Borel & Quadratic-Exponential $\Psi^{(m)}_{1,q}$ Lifts for LTFs (`[OPEN]`):** For Labeled DAGs, dividing by $n!\,2^{\binom{n}{2}}$ yielded the exact graphic-Borel critical rank $q_{\max}^{\mathrm{graph}} = \frac{p}{1+p} \approx 0.598083$. For Linear Threshold Functions ($L(n) = 2^{n^2 - n\log_2 n + O(n)}$), does the rescaled sequence $b_n^{\mathrm{LTF}} := L(n) / (2^{n^2} / n!)$ admit a finite nonzero exponential type $\tau_{\mathrm{LTF}} \in (0, \infty)$ and hence a sharp interior 5D critical rank $q_{\max}^{\mathrm{LTF}} = \frac{1}{1+\tau_{\mathrm{LTF}}} \in (0, 1)$?

---

## Verification Certificate ([`verify_iterated_combinatorics_boolean_5d.py`](file:///D:/Math/operator_theory/scratch/verify_iterated_combinatorics_boolean_5d.py))

Single deterministic execution (`OMP_NUM_THREADS=4`, `python -u`, **runtime $20.45\,\mathrm{s}$**, **380/380 checks PASS**, **exit code `0`**):
- **Group 1 (259 checks — Part I):** Exact `SymPy` symbolic proofs of $D^m p_C(t)$ Möbius/Bernstein/Fourier triple identity across 8 monotone & non-monotone Boolean circuits ($n = 3..5$, all $m = 0..n$); symbolic proof of $R_1^{(k)}(\frac{3}{2})$ ($k = 0..3$) and exact self-dual universal curvature $r_C''(\frac{1}{2})/(r_C'(\frac{1}{2}))^2 = -\frac{2}{3}$ across 7 self-dual families (including `IteratedMaj_9` and asymmetric `WeightedSelfDual_5`); 50-digit 64-point Cauchy verification of non-self-dual `AND_3` and `OR_3` ($1.07\times 10^{-50}$–$1.71\times 10^{-47}$); exact `SymPy` Beta-moment and closed-form checks for `AND_n`, `OR_n`, `Parity_n`, `Majority_{2k+1}`, `ImpChain_n` (incl. Sury's $m=1$ formula & recurrence); direct $n!$-permutation Shapley–Shubik power index & higher conservation checks; 50-digit 6×6 Hausdorff Hankel PSD + Hilbert-sandwich eigenvalue checks across 6 circuits + `[NULL]` `OR_2` witness.
- **Group 2 (73 checks — Part II):** Exact `SymPy` verification of $\partial_q^m F_{n,q}(x)$ ($n = 4, 5$), exhaustive $\{0, 1\}^n$ proof of $\frac{1}{m!}\partial_q^m F_{n,q}|_{q=-1} = \mathrm{Thr}_{m+1}^n(x)$ and $q = -2$ closed forms, variable derivatives $\partial_{x_S} F_{n,q}$; symbolic $\Psi^{(m)}_{1,q_0}$ Stirling-1 expansions & strict sign alternation for `AND_n`, `OR_n`, `Parity_n`, `Majority_{2k+1}`, diagonal Schaefer, and `AsymNonMon_4`; complete symbolic `SymPy` proof of the **Bonami–Beckner Möbius rank flow $\tilde{q}(\rho, q) = \frac{2\rho q}{2 + q(1-\rho)}$** (direct $2^n$-outcome probabilistic expectation, Fourier expansion for $n = 2, 3, 4$, semigroup law, Cayley linearization, logistic ODE, fixed points $q = 0, -2$, `OR` flow, `AND_3` collapse at $(q=-4, \rho_*=1/2)$, bit-flip involution, spectral-center flow, and exact $\mathrm{Stab}_\rho(F_{3,q})$).
- **Group 3 (48 checks — Part III):** 50-digit `mpmath` computation of exact sequences, 42-digit constants ($c_{\mathrm{SP}}$, $q_{\max}(\mathrm{SP})$, $q_{\max}(\mathrm{ReadOnce})$, Robinson $p, M$, $q_{\max}^{\mathrm{graph}}(\mathrm{DAG})$), exact Bessel EGF for Catalan ($5.35\times 10^{-51}$), subcritical $\Psi^{(m)}_{1,q}$ convergence ($1.34\times 10^{-51}$–$3.49\times 10^{-39}$) vs. supercritical divergence across all single-exponential & lifted classes, Schläfli–Cover & super-Gevrey checks for LTFs ($n = 0..8$), exact Robinson asymptotics at $n = 35$ ($4.46\times 10^{-19}$), exact Dedekind $M(0..9)$ Kleitman–Markowsky decay, and $\frac{1}{2}\log_2(\pi n/2)$ double-log shift ($3.61\times 10^{-5}$ at $n = 10^4$).
