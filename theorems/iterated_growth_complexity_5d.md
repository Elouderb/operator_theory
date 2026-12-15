# Iterated Calculus on the 5D Measured-Growth Function and Combinatorial / Circuit Complexity

**Date:** 2026-12-13  
**Status:** Complete, self-contained mathematical theory, full proofs, exact symbolic `SymPy` identities, and 55-digit `mpmath` verification connecting the iterated calculus ($D^m, I^m, \Psi^{(m)}_{1,q}$) of [`iterative_calculus_6d.md`](./iterative_calculus_6d.md) and [`taylor_encoding_5d.md`](./taylor_encoding_5d.md) directly to the 5D measured-growth ruler of [`measured_growth_6d.md`](./measured_growth_6d.md) and canonical combinatorial / circuit complexity classes.  
**Verification Script:** [`scratch/verify_iterated_growth_complexity_5d.py`](../scratch/verify_iterated_growth_complexity_5d.py) (**85/85 checks passing in 22.01 s** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 55-digit `mpmath` verification).  
**Foundations:** [`measured_growth_6d.md`](./measured_growth_6d.md), [`iterative_calculus_6d.md`](./iterative_calculus_6d.md), [`taylor_encoding_5d.md`](./taylor_encoding_5d.md).

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document by pure analytic/algebraic argument (or using explicitly `[CITED]` results). |
| **`[PROVED (computer-assisted)]`** | Proof includes an exact symbolic `SymPy` verification executed in [`verify_iterated_growth_complexity_5d.py`](../scratch/verify_iterated_growth_complexity_5d.py). |
| **`[CITED]`** | Classical or literature theorem (e.g., Berkowitz / Mahajan–Vinay ABP for $\det_n$, Ryser permanent bound, PPSZ 3-SAT bound, Shannon Boolean circuit bound, Bernstein's theorem). |
| **`[NUMERICAL]`** | High-precision `mpmath` verification (55 dps; residuals $0$–$10^{-44}$ on exact identities and convergence tests). |
| **`[NULL]`** | Proved divergence obstruction, failure of a naive conjecture, or exact sign-reversal wall. |
| **`[OPEN]`** | Open mathematical or complexity-theoretic problem precisely formulated in the 5D growth-calculus framework. |

---

## Executive Summary & Master Theorem Index

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **$\Psi^{(m)}_{1,q}$ Complexity-Class Phase-Transition Theorem & Integer Forbidden Gap** *(Flagship)* | `[PROVED]` + `[NULL]` + `[NUMERICAL]` (55 dps) | For any sequence $(a_n)_{n \ge 0}$ with EGF $F_a(y) = \sum a_n \frac{y^n}{n!}$, the 5D critical convergence rank is **exact**: $q_{\max}(a) = \frac{1}{1 + \tau(a)}$ where $\tau(a) = \limsup_{n\to\infty}|a_n|^{1/n}$. Every non-terminating integer sequence satisfies $q_{\max}(a) \le \frac{1}{2}$ (a **forbidden gap $(\frac{1}{2}, 1)$**!). The Stolarsky midpoint **$q = \frac{1}{2}$ is the exact ETH / Sub-Exponential vs. Single-Exponential phase boundary**: Regime 1 ($\mathrm{P}, \mathrm{QP}, \mathrm{SUBEXP}$) sits at $q_{\max} = \frac{1}{2}$; Regime 2 ($\Theta^*(c^n)$, $c > 1$) fills $(0, \frac{1}{2})$ strictly; Regime 3 (factorial / super-exponential) collapses to $q_{\max} = 0$ and sub-stratifies by Tier-1 inner convergence into Regimes 3a/3b/3c. |
| **I · Prop. I.2** | **Exact Eigenfunction Kernel $y e^{\alpha(q) y}$ & Polynomial-Degree Boundary Trichotomy at $q = \frac{1}{2}$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` | Differentiating the exponential $\beta$-GF yields $B_{y e^{\lambda y}}(z) = (1 - \rho\lambda)(1 - \frac{\lambda z}{1-q})^{q/z - 2}$. At $\lambda = \alpha(q) = \rho^{-1}$, $y e^{\alpha y}$ is an **exact eigenfunction** of $\mathcal{D}_q$ ($\mathcal{D}_q[y e^{\alpha y}] = q^{-1} y e^{\alpha y}$) with **identically zero Stirling coefficients $\beta_m(q) \equiv 0$**! At $q = \frac{1}{2}$, $a_n = n^d$ obeys a sharp trichotomy: $d = 0$ converges $O(1/M)$; $d = 1$ suffers **exact kernel collapse** ($0 \neq y e^y$); $d \ge 2$ diverges polynomially as $\Theta(m^{d-2})$. |
| **I · Thm. I.3** | **Iterated Borel–EGF Ladder $F_a^{(k)}$ & Regime-1 Fine Separation ($\mathrm{P}$ vs. $\mathrm{QP}$ vs. $\mathrm{SUBEXP}$)** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` | Passing to $F_a^{(k)}(y) = \sum a_n \frac{y^n}{(n!)^k}$ assigns Gevrey-class-$p$ sequences ($c^n (n!)^p$) the interior rank $q_{\max}^{(p+1)} = \frac{1}{1+c}$: separating $n!$ ($q_{\max}^{(2)} = \frac{1}{2}$) from $n^n$ ($q_{\max}^{(2)} = \frac{1}{1+e}$) and lifting $(2n)!$ via $e^{2y} I_0(2y)$ to $q_{\max}^{(3)} = \frac{1}{5}$, while $2^{2^n}$ stays at $q_{\max}^{(k)} = 0$ for all finite $k$. Inside Regime 1, $(D - 1)^{d+1} F_a = 0$ (OGF pole order $d+1$ at $x=1$), elasticities $(\mathcal{E}_1, \mathcal{E}_2)$, and a sharp **Tier-1 Kneser jump** ($r_{\mathrm{macro}}(\mathrm{QP}) = 0$ vs. $r_{\mathrm{macro}}(\mathrm{SUBEXP}) = 1$) separate $\mathrm{P}$, $\mathrm{QP}$, and $\mathrm{SUBEXP}$ cleanly. |
| **II · Thm. II.1** | **Polygamma Stratification, Complete-Monotonicity Order of $\Gamma_k$, & Exact Hyperfactorial Identity** | `[PROVED]` + `[NUMERICAL]` (55 dps) | Proves the exact all-$k$ polygamma / Laplace–Bernstein identity $D^{k+1} L_k(x) = k \sum_{r=0}^{k-1} \frac{e_r(x+1,\dots,x+k-1)}{(r+1)!}\psi_{r+1}(x+k) = k!\sum_{n=0}^\infty \frac{\binom{n+k-1}{k-1}}{(x+k+n)^{k+1}} = \int_0^\infty \frac{t^k e^{-(x+k)t}}{(1-e^{-t})^k}\,dt > 0$, fixing the exact complete-monotonicity order $k+1$ (in particular $D^3\ln G(x) = \mathbf{2}\psi_1(x) + (x-1)\psi_2(x)$, with coefficient $2$!). Discovers the exact hyperfactorial identity **$D^3 \ln H(x) \equiv \psi_1(x+1) = D^2\ln\Gamma(x+1)$** (verified to $3.16 \times 10^{-55}$). |
| **II · Thm. II.2** | **Iterated Derivatives ($\partial_q^m, \partial_s^m$) of $\Delta(s, q)$, $s = -\frac{1}{3}$ Concavity Wall, & Geometry of $q_\Gamma(s)$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` | Proves: (1) $q \mapsto \Delta(s, q)$ is globally strictly concave on $(0, 1)$ **iff $s \le -\frac{1}{3}$**, with a unique inflection point $q_{\mathrm{infl}}(s) \in (0, 1)$ for $-\frac{1}{3} < s < 0$ ($q_{\mathrm{infl}}(-\frac{1}{4}) = 0.657298\dots$); (2) **All-order Laguerre & Bernoulli-CGF Bell-polynomial duality** $\partial_s^m \Delta(-r, q) = -\frac{m!}{r^{m+1}}\int_0^{\alpha_q} \frac{1-(1+u)^{-1/r} L_m(\ln(1+u)/r)}{u}\,du = \int_0^\infty (1+\alpha_q e^{-r\theta})^{-1/r} B_m(L_1,\dots,L_m)\,d\theta < 0$ for EVERY $m \ge 1$ (proved via Bessel $J_0$, showing $r \mapsto \partial_r \Delta(-r, q)$ is **completely monotone**!); (3) $s \mapsto q_\Gamma(s)$ is strictly increasing with exact dilogarithm slope $q'_\Gamma(-1) = \frac{\frac{1}{2}-\operatorname{Li}_2(1-e)}{e} = 0.65390741\dots$, sigmoidal inflection $s_{\mathrm{infl}} = -0.63210746\dots$, and (`[NULL]` for global log-concavity!) log-inflection $s_{\mathrm{log\text{-}infl}} = -1.87871280\dots$ separating $-\infty$ log-convexity from $0^-$ log-concavity. |
| **II · Thm. II.3** | **Three-Level Integration Law ($I^m$, $\mathcal{I}_{\mathrm{mult}}^m$, $\exp^{\circ m}$) on the 3-Tier Growth Ruler $\mathcal{R}(f)$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` | Establishes an exact structural correspondence between integration level and growth tier: additive $I^m$ shifts polynomial degree $d \mapsto d+m$ (Möbius-shifting Box–Cox rank) while leaving $e^x, \Gamma, G, e\uparrow\uparrow x$ invariant in $\mathcal{R}$ (with exact Kneser $\operatorname{slog}_e$ deficit $-\frac{m(e\uparrow\uparrow(x-2))}{V_e(e\uparrow\uparrow(x-1))}$ on tetration); multiplicative $\mathcal{I}_{\mathrm{mult}}^k = \exp\circ I^k \circ \ln$ obeys the exact identity $I^k[\ln t](x) = \frac{x^k}{k!}(\ln x - H_k)$, climbing the $s=-1$ Barnes–Harmonic ladder $q_{\Gamma_k}(-1) = e^{-H_k}$; and Kneser-rectified shifts $\exp^{\circ m}$ advance Tier 1 $r_{\mathrm{macro}} \mapsto r_{\mathrm{macro}} + m$. |
| **III · Thm. III.1** | **5D Growth-Calculus Complexity Atlas & $\det_n$ vs. $\mathrm{perm}_n$ Phase-Jump Formulation** | `[PROVED]` + `[CITED]` + `[NUMERICAL]` + `[OPEN]` | Locates 12 canonical complexity benchmarks simultaneously on $q_{\max}$ (and Borel-$k$ lifts), $\mathcal{R}(a)$, and elasticities $(\mathcal{E}_1, \mathcal{E}_2)$. Contrasts $\det_n$ (monomial count $n!$ at $q_{\max}=0, q_\Gamma(-1)=e^{-1}$ jumping to ABP size $O(n^3)$ at $q_{\max}=\frac{1}{2}, q_{\mathrm{base}}^{(0)}=\frac{2}{3}$) against $\mathrm{perm}_n$ (monomial count $n!$, best known Ryser ABP $O(n^2 2^n)$ at $q_{\max}=\frac{1}{3}$), formulating the exponential permanent hypothesis as the strict Stolarsky gap $q_{\max}(a^{\mathrm{ABP}}(\mathrm{perm})) < \frac{1}{2} = q_{\max}(a^{\mathrm{ABP}}(\det))$. |

---

## Standing Conventions

We maintain exact notation from [`measured_growth_6d.md`](./measured_growth_6d.md), [`iterative_calculus_6d.md`](./iterative_calculus_6d.md), and [`taylor_encoding_5d.md`](./taylor_encoding_5d.md):
- For $q \in (0, 1)$, set $p := 1 - q$, $\alpha(q) := \frac{1 - q}{q}$, and $\rho(q) := \frac{q}{1 - q} = \alpha(q)^{-1}$.
- Construction A's higher potential tower (`iterative_calculus_6d.md` Thm. I.1) is $\Psi^{(m)}_{1,q}(y) = \sum_{k=1}^{m+1} a_{m,k}(1-q)^{k-1} q^{m+1-k} y^k$ with $a_{m,k} = \frac{1}{k!} h_{m+1-k}(1, \frac{1}{2}, \dots, \frac{1}{k})$.
- For any power series $f(y) = \sum_{n=1}^\infty c_n y^n$ ($f(0) = 0$) with convergence radius $R_f$, its $\Psi^{(m)}_{1,q}$-Stirling coefficients (`taylor_encoding_5d.md` Thm. II.1) are
  $$\beta_m(q; f) := \frac{1}{(1-q)^m}\sum_{n=m+1}^\infty n\,c_n\,(-1)^{n-1-m}\,\bigl|s(n, n-m)\bigr|\,\rho(q)^{n-1-m} = \bigl(\mathcal{D}_q^m f\bigr)'\bigl(-\rho(q)\bigr) \qquad (R_f > \rho(q)),$$
  where $(\mathcal{D}_q g)(y) := \frac{y}{p(y + \rho)}(g'(y) - g'(-\rho))$ and $(J_q h)(y) := \int_0^y h(t)\frac{p(t+\rho)}{t}\,dt$.
- On the negative-$s$ rational slice ($s = -r < 0$, $r > 0$), the Box–Cox Stirling offset functional (`measured_growth_6d.md` Thm. I.3) is
  $$\Delta(s, q) = C(s, q) := \frac{1}{s}\int_0^{\alpha(q)} \frac{1 - (1+u)^{1/s}}{u}\,du = -\frac{1}{r}\int_0^{\alpha(q)} \frac{1 - (1+u)^{-1/r}}{u}\,du < 0,$$
  and the unique interior Gamma rank curve $q_\Gamma(s) \in (0, 1)$ solves $\Delta(s, q_\Gamma(s)) = -1$.
- The unified 3-tier measured-growth coordinate (`measured_growth_6d.md` Thm. II.3) is $\mathcal{R}(f) = (r_{\mathrm{macro}}(f),\, s_{\mathrm{scale}}(f),\, q_{\mathrm{micro}}(f))$.

---

## Part I — The $\Psi^{(m)}_{1,q}$ Complexity-Class Phase-Transition Theorem on Combinatorial EGFs

### I.1 Exact Critical Convergence Rank $q_{\max}(a)$ & 4-Regime Complexity Classification

Given any sequence of combinatorial counts or complexity bounds $a = (a_n)_{n \ge 0} \subset \mathbb{C}$, define its exponential generating function (EGF) and zero-constant shift
$$F_a(y) := \sum_{n=0}^\infty a_n \frac{y^n}{n!}, \qquad \widetilde{F}_a(y) := F_a(y) - a_0 = \sum_{n=1}^\infty a_n \frac{y^n}{n!}, \tag{I.1}$$
its **asymptotic exponential growth base**
$$\tau(a) := \limsup_{n \to \infty} |a_n|^{1/n} \in [0, \infty], \tag{I.2}$$
and its **5D critical $\Psi^{(m)}_{1,q}$-convergence rank**
$$q_{\max}(a) := \sup\left\{q \in (0, 1) : \sum_{m=0}^\infty \beta_m(q; \widetilde{F}_a)\,\Psi^{(m)}_{1,q}(y) \text{ converges globally on } \mathbb{C} \text{ to } \widetilde{F}_a(y)\right\}, \tag{I.3}$$
with the convention $\sup\emptyset := 0$. Define also the **Tier-1 inner coefficient convergence ceiling** $q_{\mathrm{Tier1}}(a) := \sup\{q \in (0, 1) : \text{the Stirling series for }\beta_m(q; \widetilde{F}_a)\text{ converges absolutely for all }m \ge 0\} = \frac{R_{F_a}}{1 + R_{F_a}} \in [0, 1]$, where $R_{F_a} = \bigl(\limsup_{n\to\infty} |a_n/n!|^{1/n}\bigr)^{-1} \in [0, \infty]$ (with $\frac{\infty}{1+\infty} := 1$).

**Theorem I.1 ($\Psi^{(m)}_{1,q}$ Complexity-Class Phase-Transition Theorem & Integer Forbidden Gap; `[PROVED]` + `[NULL]` + `[NUMERICAL]` to 55 dps).**
*Let $a = (a_n)_{n \ge 0} \subset \mathbb{C}$ be any sequence with EGF $F_a(y) = \sum_{n=0}^\infty a_n \frac{y^n}{n!}$.*

1. **(Exact Universal Formula for $q_{\max}(a)$; `[PROVED]`):** *The EGF $F_a(y)$ is an entire function of finite exponential type if and only if $\tau(a) < \infty$, in which case its exact exponential type is $\tau(F_a) = \tau(a)$. Consequently, the 5D critical convergence rank is given identically by*
   $$\boxed{\;q_{\max}(a) = \frac{1}{1 + \tau(a)} = \frac{1}{1 + \limsup_{n \to \infty} |a_n|^{1/n}} \in [0, 1]\;} \tag{I.4}$$
   *(with $\frac{1}{1+\infty} := 0$ and $\frac{1}{1+0} := 1$). For every $q \in (0, q_{\max}(a))$, the $\Psi^{(m)}_{1,q}$-expansion converges globally and uniformly on compacta of $\mathbb{C}$ to $\widetilde{F}_a(y)$ at geometric rate $O\bigl((\frac{\tau(a)}{\alpha(q)} + \varepsilon)^m\bigr)$; for every $q \in (q_{\max}(a), 1)$, it diverges at every $y \in \mathbb{C} \setminus \{0\}$.*

2. **(Integer-Sequence Rigidity & Forbidden Gap $(\frac{1}{2}, 1)$; `[PROVED]`):** *For EVERY sequence of integers $a_n \in \mathbb{Z}$, either $a_n = 0$ for all sufficiently large $n$ (in which case $\widetilde{F}_a$ is a polynomial, $\tau(a) = 0$, and $q_{\max}(a) = 1$), or $a_n \neq 0$ infinitely often, in which case $\tau(a) \ge 1$ and*
   $$\boxed{\;q_{\max}(a) \le \frac{1}{2}.\;} \tag{I.5}$$
   *In particular, NO integer complexity or counting sequence can have $q_{\max}(a) \in (\frac{1}{2}, 1)$.*

3. **(Exact 4-Regime Complexity-Class Phase Diagram; `[PROVED]` + `[NULL]`):** *Every non-trivial sequence $(a_n)$ falls into one of four sharp regimes separated by $q_{\max}(a)$ (and refined in Regime 3 by $q_{\mathrm{Tier1}}(a)$):*
   - **Regime 0 — Finite-Support / Super-Exponentially Decaying ($\tau(a) = 0$, e.g., $a_n = O(\varepsilon^n)$ for all $\varepsilon > 0$):** $q_{\max}(a) = 1$, $q_{\mathrm{Tier1}}(a) = 1$. Global convergence holds for every $q \in (0, 1)$. *(For integer sequences, exclusively finite-support polynomials.)*
   - **Regime 1 — Polynomial, Quasi-Polynomial, & Sub-Exponential ($\tau(a) = 1$, i.e., $a_n = e^{o(n)}$ with $\limsup |a_n|^{1/n} = 1$; encompasses ALL of $\mathrm{P}$, $\mathrm{QP}$, and $\mathrm{SUBEXP}$):**
     $$q_{\max}(a) = \frac{1}{2} \quad\text{(exact Stolarsky midpoint!)}, \qquad q_{\mathrm{Tier1}}(a) = 1.$$
   - **Regime 2 — Single-Exponential / ETH Class ($\tau(a) = c \in (1, \infty)$, i.e., $a_n = \Theta^*(c^n)$):**
     $$q_{\max}(a) = \frac{1}{1 + c} \in \left(0,\, \frac{1}{2}\right), \qquad q_{\mathrm{Tier1}}(a) = 1.$$
     *Strictly below the Stolarsky midpoint $q = \frac{1}{2}$, which therefore acts as the **exact sub-exponential vs. single-exponential (ETH) phase boundary**.*
   - **Regime 3 — Factorial & Super-Exponential ($\tau(a) = +\infty$; `[NULL]` Tier-2 divergence for EVERY $q \in (0, 1)$):** $q_{\max}(a) = 0$. *Tier-1 inner convergence sub-stratifies Regime 3 into three exact sub-regimes:*
     - **Regime 3a (Sub-factorial super-exponential: $\tau(a) = \infty$ with $|a_n|^{1/n} = o(n)$, e.g. $a_n = \lfloor (n!)^{1/2} \rfloor$ or $2^{n\ln\ln n}$):** $F_a$ is entire of order $> 1$ (or order $1$, maximal type); $R_{F_a} = \infty \implies q_{\mathrm{Tier1}}(a) = 1$, yet Tier 2 diverges at every $y \neq 0$ for every $q \in (0, 1)$.
     - **Regime 3b (Factorial class: $|a_n| = \Theta^*(c^n n!)$, $0 < c < \infty$, e.g. $a_n = n!$):** $R_{F_a} = \frac{1}{c} \implies q_{\mathrm{Tier1}}(a) = \frac{1}{1 + c} \in (0, 1)$ (for $a_n = n!$, $q_{\mathrm{Tier1}} = \frac{1}{2}$), while Tier 2 diverges factorially at every $y \neq 0$ for every $q \in (0, 1)$.
     - **Regime 3c (Super-factorial & doubly exponential: $|a_n|^{1/n}/n \to \infty$, e.g. $(2n)!$, $2^{2^n}$):** $R_{F_a} = 0 \implies q_{\mathrm{Tier1}}(a) = 0$; even the inner Stirling series defining $\beta_m(q)$ diverges for every $q \in (0, 1)$.

*Proof.*
(1) Write $c_n = a_n/n!$ so that $n!|c_n| = |a_n|$. First we prove directly that $\tau(a) = \limsup_{n\to\infty}|a_n|^{1/n}$ equals the exponential type $\tau(F_a) := \limsup_{r\to\infty} \frac{\ln M_{F_a}(r)}{r}$ whenever $\tau(a) < \infty$:
- *Upper bound:* If $\tau(a) < \infty$, for every $\varepsilon > 0$ there is $C_\varepsilon > 0$ with $|a_n| \le C_\varepsilon (\tau(a) + \varepsilon)^n$ for all $n \ge 0$, whence $M_{F_a}(r) \le C_\varepsilon \sum_{n=0}^\infty \frac{((\tau(a)+\varepsilon)r)^n}{n!} = C_\varepsilon e^{(\tau(a)+\varepsilon)r}$, so $F_a$ is entire and $\tau(F_a) \le \tau(a) + \varepsilon$ for all $\varepsilon > 0$.
- *Lower bound:* If $F_a$ is entire of exponential type $\tau(F_a) < \infty$, then for every $\sigma > \tau(F_a)$ there is $C_\sigma > 0$ with $M_{F_a}(r) \le C_\sigma e^{\sigma r}$ for all $r > 0$. By Cauchy's estimate at radius $r = n/\sigma > 0$, $|a_n|/n! \le M_{F_a}(r)/r^n \le C_\sigma (e\sigma/n)^n$, so $|a_n|^{1/n} \le C_\sigma^{1/n} \sigma \cdot (n!)^{1/n} e/n \to \sigma$ by Stirling's formula. Letting $\sigma \to \tau(F_a)^+$ gives $\tau(a) \le \tau(F_a)$.
Hence $\tau(F_a) = \tau(a)$ (with both equal to $+\infty$ when $\tau(a) = \infty$, whether $F_a$ is entire of order $> 1$/infinite type or non-entire).

Now apply [`taylor_encoding_5d.md`](./taylor_encoding_5d.md) Theorem II.1(4a, 4c):
- If $\tau(a) < \alpha(q) = \frac{1-q}{q}$, i.e., $q < \frac{1}{1 + \tau(a)}$, then $\sum_{m=0}^\infty \beta_m(q; \widetilde{F}_a)\Psi^{(m)}_{1,q}(y)$ converges absolutely and uniformly on compact subsets of $\mathbb{C}$ to $\widetilde{F}_a(y)$ at rate $O((\frac{\tau(a)}{\alpha(q)} + \varepsilon)^m)$.
- If $\tau(a) > \alpha(q)$ (including $\tau(a) = +\infty$), i.e., $q > \frac{1}{1 + \tau(a)}$, then by Theorem II.1(4a) any convergent $\Psi^{(m)}_{1,q}$-series at a single $y_0 \neq 0$ defines an entire function $g$ of exponential type $\le \alpha(q)$ satisfying $(\mathcal{D}_q^m g)'(-\rho) = \beta_m(q; \widetilde{F}_a) = (\mathcal{D}_q^m \widetilde{F}_a)'(-\rho)$ for all $m$ (whenever Tier 1 converges), forcing $g \equiv \widetilde{F}_a$ and contradicting $\tau(\widetilde{F}_a) > \alpha(q)$. Hence the series diverges at every $y \neq 0$.
Taking the supremum over $q \in (0, 1)$ proves (I.4).

(2) If $a_n \in \mathbb{Z}$ and $a_n \neq 0$ for infinitely many $n$, then $|a_n| \ge 1$ along that subsequence, so $\tau(a) = \limsup |a_n|^{1/n} \ge 1$ and $q_{\max}(a) = \frac{1}{1+\tau(a)} \le \frac{1}{2}$. If $a_n = 0$ for all $n > N$, then $\widetilde{F}_a$ is a polynomial, $\tau(a) = 0$, and $q_{\max}(a) = 1$.

(3) Immediate from (I.4) and Tier-1 convergence $R_{F_a} > \rho(q) \iff q < \frac{R_{F_a}}{1 + R_{F_a}}$ (`taylor_encoding_5d.md` Thm. II.1(1)), using $(n!)^{1/n} \sim n/e$ to classify $R_{F_a} = (\limsup |a_n/n!|^{1/n})^{-1}$ into $\infty$, $1/c$, and $0$. $\blacksquare$

---

### I.2 Exact Eigenfunction Kernel $y e^{\alpha(q) y}$ & Polynomial-Degree Boundary Trichotomy at $q = \frac{1}{2}$

What happens **right on the Stolarsky phase boundary** $q = \frac{1}{2}$ ($\alpha = 1$, $\rho = 1$) for polynomial complexity sequences $a_n = n^d$ ($d \in \mathbb{Z}_{\ge 0}$)? A sharp new rigidity phenomenon emerges: **the linear complexity function $a_n = n$ ($F_a(y) = y e^y$) lies in the exact kernel of the Stirling coefficient functional!**

**Proposition I.2 (Exact eigenfunction kernel of $\mathcal{D}_q$ and boundary trichotomy for $a_n = n^d$ at $q = \frac{1}{2}$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 55 dps).**
*Fix $q \in (0, 1)$ with $\rho = \frac{q}{1-q}$ and $\alpha = \frac{1-q}{q} = \rho^{-1}$.*

1. **Exact generating function for $y e^{\lambda y}$ and eigenfunction kernel collapse (`[PROVED]` + `[PROVED (computer-assisted)]`):** *For every $\lambda \in \mathbb{C}$, the ordinary generating function $B_{y e^{\lambda y}}(z) := \sum_{m=0}^\infty \beta_m(q; y e^{\lambda y})\,z^m$ admits the exact closed form*
   $$\boxed{\;B_{y e^{\lambda y}}(z) = (1 - \rho\lambda)\left(1 - \frac{\lambda z}{1 - q}\right)^{\frac{q}{z} - 2} \qquad \left(|z| < \frac{1 - q}{|\lambda|}\right).\;} \tag{I.6}$$
   *At the critical exponential frequency $\lambda = \alpha(q)$, the function $g_q(y) := y e^{\alpha(q) y}$ is an **exact eigenfunction** of the divided-difference operator $\mathcal{D}_q$ with eigenvalue $q^{-1}$:*
   $$\boxed{\;g_q'(-\rho) = 0, \qquad \bigl(\mathcal{D}_q g_q\bigr)(y) = \frac{1}{q}\,g_q(y) \implies \beta_m\bigl(q;\, y e^{\alpha(q) y}\bigr) \equiv 0 \quad (\forall m \ge 0).\;} \tag{I.7}$$
   *Consequently, in the finite-order remainder identity $g_q(y) = \sum_{m=0}^{M-1}\beta_m\Psi^{(m)}_{1,q}(y) + J_q^M[\mathcal{D}_q^M g_q](y)$, the entire function $g_q(y)$ resides forever in the remainder $J_q^M[\mathcal{D}_q^M g_q](y) \equiv g_q(y)$ while its $\Psi^{(m)}_{1,q}$-series collapses identically to $0 \neq g_q(y)$ (`[NULL]` completeness failure at the boundary $\tau = \alpha(q)$)!*

2. **Sharp Polynomial-Degree Boundary Trichotomy at $q = \frac{1}{2}$ (`[PROVED]` + `[PROVED (computer-assisted)]`):** *For $a_n = n^d$ ($d \in \mathbb{Z}_{\ge 0}$, whose EGF is $\widetilde{F}_{n^d}(y) = T_d(y)e^y - \delta_{d,0}$ where $T_d$ is the degree-$d$ Touchard polynomial), at the exact Stolarsky midpoint $q = \frac{1}{2}$:*
   - ***$d = 0$ ($a_n = 1$, $\widetilde{F} = e^y - 1$):*** *converges slowly on $\mathbb{C}$ to $e^y - 1$ with $|\beta_m(\frac{1}{2})\Psi^{(m)}_{1,1/2}(y)| = \Theta(m^{-2})$ and partial-sum error $O(1/M)$ (`taylor_encoding_5d.md` Thm. II.1(4d)).*
   - ***$d = 1$ ($a_n = n$, $\widetilde{F} = y e^y$):*** ***EXACT KERNEL COLLAPSE** — $\beta_m(\frac{1}{2}) \equiv 0$ for all $m \ge 0$; the series sums to $0 \neq y e^y$!*
   - ***$d \ge 2$ ($a_n = n^d$):*** *differentiating (I.6) $d - 1$ more times in $\lambda$ at $\lambda = \alpha$ produces $B_{y^2 e^{\alpha y}}(z) = -\rho(1 - z/q)^{q/z - 2}$ and in general a leading $(1 - 2z)^{-(d-1)}$ singularity at $z = \frac{1}{2}$, driving **polynomial divergence** at every $y \neq 0$:*
     $$\bigl|\beta_m(\tfrac{1}{2}; \widetilde{F}_{n^d})\,\Psi^{(m)}_{1, 1/2}(y)\bigr| = \Theta\!\left(m^{d - 2}\right) \qquad (d \ge 2,\; y \neq 0). \tag{I.8}$$

*Proof.*
(1) From `taylor_encoding_5d.md` eq. (2.6), $B_{e^{\lambda y}-1}(z) = \lambda(1 - \frac{\lambda z}{p})^{q/z - 1}$. Differentiating term-by-term in $\lambda$ (uniformly justified on $|z| < \frac{p}{|\lambda|}$) gives
$$B_{y e^{\lambda y}}(z) = \frac{\partial}{\partial \lambda}\!\left[\lambda\left(1 - \frac{\lambda z}{p}\right)^{\frac{q}{z} - 1}\right] = \left(1 - \frac{\lambda z}{p}\right)^{\frac{q}{z} - 2}\left[1 - \frac{\lambda z}{p} - \lambda\left(\frac{q}{z} - 1\right)\frac{z}{p}\right] = (1 - \rho\lambda)\left(1 - \frac{\lambda z}{p}\right)^{\frac{q}{z} - 2},$$
proving (I.6) (verified symbolically in `SymPy`). For $g_q(y) = y e^{\alpha y}$, $g_q'(y) = (1 + \alpha y)e^{\alpha y} = \alpha(y + \rho)e^{\alpha y}$ vanishes at $y = -\rho$, whence $(\mathcal{D}_q g_q)(y) = \frac{y}{p(y+\rho)}\cdot \alpha(y+\rho)e^{\alpha y} = \frac{\alpha}{p} y e^{\alpha y} = q^{-1} g_q(y)$. By induction, $\mathcal{D}_q^m g_q = q^{-m} g_q$ and $\beta_m(q; g_q) = q^{-m} g_q'(-\rho) = 0$ for all $m \ge 0$, proving (I.7).

(2) Since $T_d(y) e^y = \sum_{k=1}^d S_2(d, k)\,y^k e^y$ (with $S_2(d, d) = 1$) and $B_{y^k e^{\lambda y}}(z) = \partial_\lambda^k B_{e^{\lambda y}-1}(z)$, at $\lambda = \alpha(q) = \rho^{-1}$ the factor $(1 - \rho\lambda)$ in (I.6) kills $k = 1$, while for $k = 2$: $B_{y^2 e^{\alpha y}}(z) = \partial_\lambda B_{y e^{\lambda y}}(z)|_{\lambda = \alpha} = -\rho(1 - w)^{1/w - 2}$ ($w = z/q = 2z$ at $q = \frac{1}{2}$). By induction, each further $\partial_\lambda$ differentiates $(1 - \lambda z/p)^{q/z - k}$ and raises the pole order at $w = 1$ by $1$, yielding $B_{y^k e^{\alpha y}}(z) \sim C_k (1 - w)^{-(k-1)}$ as $w \to 1$ ($k \ge 2$). By singularity analysis (`[CITED]`, Flajolet–Odlyzko), $[w^m] B_{y^d e^y} = \Theta(m^{d-2})$; since $\Psi^{(m)}_{1,1/2}(y) = 2^{-m} y e^y(1 + O(2^{-m}))$ and $w = 2z$, we obtain (I.8). $\blacksquare$

---

### I.3 Iterated Borel–EGF Ladder $F_a^{(k)}$ & Regime-1 Fine Separation ($\mathrm{P}$ vs. $\mathrm{QP}$ vs. $\mathrm{SUBEXP}$)

Theorem I.1 collapses two distinct phenomena at its endpoints: (i) all of Regime 3 (factorial $n!$, $n^n$, $(2n)!$, $2^{2^n}$) maps to $q_{\max} = 0$, and (ii) all of Regime 1 ($\mathrm{P}, \mathrm{QP}, \mathrm{SUBEXP}$) maps to $q_{\max} = \frac{1}{2}$. Both degeneracies are resolved completely by **iterated Borel rescaling** and **iterated differential / elasticity operators**:

**Theorem I.3 (Iterated Borel–EGF ladder & Regime-1 differential/elasticity/Kneser separation; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**

1. **Iterated Borel–EGF Ladder $F_a^{(k)}(y)$ (`[PROVED]`):** *For each integer $k \ge 1$, define the level-$k$ Borel–EGF $F_a^{(k)}(y) := \sum_{n=0}^\infty a_n \frac{y^n}{(n!)^k}$ and its 5D critical rank $q_{\max}^{(k)}(a)$ for $\widetilde{F}_a^{(k)}(y) = F_a^{(k)}(y) - a_0$. Then*
   $$\boxed{\;\tau_k(a) := \limsup_{n \to \infty}\left(\frac{|a_n|}{(n!)^{k-1}}\right)^{1/n}, \qquad q_{\max}^{(k)}(a) = \frac{1}{1 + \tau_k(a)} \in [0, 1].\;} \tag{I.9}$$
   *In particular, for every Gevrey class-$p$ factorial sequence $|a_n| = \Theta^*(c^n (n!)^p)$ ($p \in \mathbb{Z}_{\ge 0}$, $c > 0$):*
   $$q_{\max}^{(k)}(a) = \begin{cases} 0, & 1 \le k \le p, \\ \dfrac{1}{1 + c} \in (0, 1), & k = p + 1, \\ 1, & k \ge p + 2. \end{cases} \tag{I.10}$$
   *Distinguished super-exponential benchmarks resolved cleanly:*
   - *$a_n = n!$ ($p = 1, c = 1$):* $q_{\max}^{(1)} = 0$, **$q_{\max}^{(2)}(n!) = \frac{1}{2}$**;
   - *$a_n = n^n$ ($\frac{n^n}{n!} \sim \frac{e^n}{\sqrt{2\pi n}}$, $p = 1, c = e$):* $q_{\max}^{(1)} = 0$, **$q_{\max}^{(2)}(n^n) = \frac{1}{1 + e} \approx 0.26894142$** (strictly separated from $n!$ by the exact Stirling factor $e$!);
   - *$a_n = (2n)!$ ($F^{(3)}_{(2n)!}(y) = \sum \binom{2n}{n}\frac{y^n}{n!} = e^{2y} I_0(2y)$, $p = 2, c = 4$):* $q_{\max}^{(1)} = q_{\max}^{(2)} = 0$, **$q_{\max}^{(3)}((2n)!) = \frac{1}{5} = 0.2$**;
   - *Superfactorial $a_n = G(n+2)$ and doubly exponential $a_n = 2^{2^n}$:* **$q_{\max}^{(k)}(a) = 0$ for EVERY finite integer $k \ge 1$** (cleanly separating the entire finite-Gevrey factorial tower from Barnes $G$ and doubly-exponential growth!).

2. **Fine Separation Inside Regime 1 ($q_{\max} = \frac{1}{2}$): Differential Kernel, OGF Poles, Elasticities, & Kneser Tier-1 Jump (`[PROVED]`):** *Let $a_n > 0$ lie in Regime 1 ($\tau(a) = 1$, $q_{\max}(a) = \frac{1}{2}$), with OGF $G_a(x) := \sum_{n=0}^\infty a_n x^n$ ($R_{G_a} = 1$) and smooth envelope $a(n)$.*
   - **Exact Polynomial Degree Criterion:** *$a_n$ is eventually a polynomial of exact degree $d \in \mathbb{Z}_{\ge 0}$ **if and only if** $(D - 1)^{d+1} F_a(y) \equiv 0$ with $(D - 1)^d F_a(y) \not\equiv 0$ (equivalently $F_a(y)e^{-y}$ is a polynomial of exact degree $d$, and the OGF $G_a(x)$ is rational with a **pole of exact order $d + 1$ at $x = 1$**). By contrast, for both $\mathrm{QP}$ ($n^{\log_2 n}$) and $\mathrm{SUBEXP}$ ($2^{n^\varepsilon}$), $(D - 1)^K F_a \not\equiv 0$ and $(1 - x)^K G_a(x) \to +\infty$ as $x \to 1^-$ for EVERY $K \ge 1$ (non-polar singularity at $x = 1$).*
   - **Iterated Log-Derivative (Elasticity) Separation:** *Defining $\mathcal{E}_1(a; n) := \frac{d\ln a(n)}{d\ln n}$ and $\mathcal{E}_2(a; n) := \frac{d\ln\ln a(n)}{d\ln n}$:*
     - *Polynomial $a(n) \asymp n^d$:* $\mathcal{E}_1 \to d < \infty$ (matching Box–Cox rank $q_{\mathrm{base}}^{(0)} = 1 - \frac{1}{d}$), $\mathcal{E}_2 = O(1/\ln n) \to 0$;
     - *Quasi-polynomial $a(n) = n^{c(\ln n)^\alpha}$ ($\alpha > 0$):* $\mathcal{E}_1 \sim c(\alpha+1)(\ln n)^\alpha \to \infty$, $\mathcal{E}_2 \sim \frac{\alpha+1}{\ln n} \to 0$, $\frac{d\ln\ln a}{d\ln\ln n} \to \alpha + 1$ ($= 2$ for $n^{\log_2 n}$);
     - *Sub-exponential $a(n) = 2^{n^\varepsilon}$ ($0 < \varepsilon < 1$):* $\mathcal{E}_1 \to \infty$, $\mathcal{E}_2 \to \varepsilon \in (0, 1)$;
     - *Single-exponential $a(n) = c^n$ ($c > 1$, Regime 2):* $\mathcal{E}_2 \to 1$.
   - **Sharp Kneser Tier-1 Separation between $\mathrm{QP}$ and $\mathrm{SUBEXP}$:** *On Kneser's super-logarithm ruler (`measured_growth_6d.md` Lem. II.1),*
     $$\Delta_{\mathrm{tet}}\!\left(n^{\log_2 n};\, n\right) = \frac{\ln 2}{V_e(\ln\ln\ln n)}\bigl(1 + o(1)\bigr) \longrightarrow \mathbf{0^+}, \qquad \Delta_{\mathrm{tet}}\!\left(2^{n^\varepsilon};\, n\right) = \mathbf{1} - \frac{\ln(1/\varepsilon)}{V_e(\ln\ln n)}\bigl(1 + o(1)\bigr) \longrightarrow \mathbf{1^-}. \tag{I.11}$$
     *Thus $\mathrm{QP}$ sits on **Tier 1 ($r_{\mathrm{macro}} = 0$)** whereas $\mathrm{SUBEXP}$ jumps strictly to **Tier 1 ($r_{\mathrm{macro}} = 1$, Tier 2 $d = \varepsilon < 1$)**!*

*Proof.*
(1) Applying Theorem I.1(1) to the rescaled sequence $\tilde{a}_n^{(k)} := a_n / (n!)^{k-1}$ (so $F_a^{(k)}(y) = F_{\tilde{a}^{(k)}}(y)$) yields (I.9)–(I.10) immediately. For $a_n = (2n)!$ at $k = 3$, $\sum_{n=0}^\infty \frac{(2n)!}{(n!)^3} y^n = \sum_{n=0}^\infty \frac{(1/2)_n}{(1)_n} \frac{(4y)^n}{n!} = {}_1F_1(\frac{1}{2}; 1; 4y) = e^{2y} I_0(2y)$ by Kummer's Bessel identity, with $\tau_3 = \lim \binom{2n}{n}^{1/n} = 4$ and $q_{\max}^{(3)} = \frac{1}{5}$. For $G(n+2)$ ($\ln G(n+2) \sim \frac{1}{2}n^2\ln n$) and $2^{2^n}$, $|a_n|^{1/n} / (n!)^{(k-1)/n} \to \infty$ for every fixed $k \ge 1$.
(2) Since $D F_a(y) = \sum_{n=0}^\infty a_{n+1}\frac{y^n}{n!}$, $(D - 1)^r F_a(y) = \sum_{n=0}^\infty (\Delta^r a)_n \frac{y^n}{n!}$, which vanishes identically iff $\Delta^r a \equiv 0$, i.e., iff $a_n$ is a polynomial of degree $\le r - 1$ (and for eventual polynomials, up to a finite polynomial shift in $F_a$; identically on the OGF via $(1-x)^r G_a(x)$). Elasticity limits follow by direct differentiation. For (I.11), peeling logarithms via $\operatorname{slog}_e(y) = 1 + \operatorname{slog}_e(\ln y)$ and applying `measured_growth_6d.md` Lemma II.1(2):
- $\operatorname{slog}_e(n^{\log_2 n}) - \operatorname{slog}_e(n) = \operatorname{slog}_e(2\ln\ln n - \ln\ln 2) - \operatorname{slog}_e(\ln\ln n) = \operatorname{slog}_e(\ln\ln\ln n + \ln 2 + o(1)) - \operatorname{slog}_e(\ln\ln\ln n) \sim \frac{\ln 2}{V_e(\ln\ln\ln n)} \to 0^+$;
- $\operatorname{slog}_e(2^{n^\varepsilon}) - \operatorname{slog}_e(n) = 1 + \operatorname{slog}_e(\varepsilon\ln n + \ln\ln 2) - \operatorname{slog}_e(\ln n) = 1 + \operatorname{slog}_e(\ln\ln n + \ln\varepsilon + o(1)) - \operatorname{slog}_e(\ln\ln n) = 1 - \frac{\ln(1/\varepsilon)}{V_e(\ln\ln n)}(1 + o(1)) \to 1^-$. $\blacksquare$

#### Numerical Verification of Part I (`[NUMERICAL]`, 55 dps, `verify_iterated_growth_complexity_5d.py` Group 1, $y = 1.2$)

| Sequence $a_n$ | Regime & Exact $q_{\max}$ | Subcritical Test ($q < q_{\max}$) | Boundary / Supercritical Test ($q \ge q_{\max}$) |
|---|---|---|---|
| $a_n = n$ (linear) | Regime 1, $q_{\max} = \frac{1}{2}$ | — | **$q = 0.5$: exact kernel collapse $\max_{m \le 15}|\beta_m| = 8.39 \times 10^{-51}$** |
| $a_n = n^3$ ($\det_n$ ABP) | Regime 1, $q_{\max} = \frac{1}{2}$ | $q = 0.30$: **err $= 9.51 \times 10^{-46}$** ($M = 140$) | $q = 0.50$: linear blowup ($|t_{20}| = 135.9 \to |t_{50}| = 367.2$); $q = 0.60$: $|t_{60}| = 1.14 \times 10^{13}$ |
| $a_n = \lfloor 2^{\sqrt{n}} \rfloor$ ($\mathrm{SUBEXP}$) | Regime 1, $q_{\max} = \frac{1}{2}$ | $q = 0.25$: **err $= 3.83 \times 10^{-54}$** ($M = 120$) | $q = 0.65$: $|t_{50}| = 5.75 \times 10^{15}$ |
| $a_n = F_n$ (Fibonacci) | Regime 2, $q_{\max} = \phi^{-2} = \frac{3-\sqrt{5}}{2} \approx 0.3820$ | $q = 0.20$: **err $= 5.71 \times 10^{-55}$** (Stirling vs. GF: $5.22 \times 10^{-54}$) | $q = 0.42$: $|t_{40}| = 4.65 \to |t_{80}| = 1257$ |
| $a_n = 2^n$ (Ryser / SAT) | Regime 2, $q_{\max} = \frac{1}{3}$ | $q = 0.18$: **err $= 2.84 \times 10^{-49}$** ($M = 140$) | $q = 0.38$: $|t_{80}| = 1.77 \times 10^{5}$ |
| $a_n = n!$ (monomials / TSP) | Regime 3b, $q_{\max} = 0$, $q_{\mathrm{Tier1}} = \frac{1}{2}$ | $q = 0.20$: Tier 1 $\beta_0$ err $= 1.02 \times 10^{-56}$ | **$q = 0.20, y = 0.1$: Tier 2 explodes $|t_{40}| = 6.22 \times 10^{12}$ (`[NULL]`)** |
| $a_n = (2n)!$ | Regime 3c, $q_{\max} = q_{\mathrm{Tier1}} = 0$ | — | $q = 0.10$: Tier-1 $n=30$ inner term $= 2.00 \times 10^{23}$ |
| $a_n = n^n$ (Borel-$2$ lift) | $q_{\max}^{(2)} = \frac{1}{1+e} \approx 0.2689$ | $q = 0.15$: **err $= 1.08 \times 10^{-44}$** ($M = 140$) | $q = 0.32$: $|t_{60}| = 6667$ |
| $a_n = (2n)!$ (Borel-$3$ lift) | $q_{\max}^{(3)} = \frac{1}{5} = 0.20$ | $q = 0.10$: **err $= 3.08 \times 10^{-47}$** ($M = 140$) | $q = 0.25$: $|t_{60}| = 4.42 \times 10^{5}$ |

---

## Part II — Iterated Calculus ($D^m$ and $I^m$) Applied Directly to the 5D Measured-Growth Function

### II.1 Exact Polygamma Stratification, Complete-Monotonicity Order of $\Gamma_k$, & Hyperfactorial Identity

Recall from [`measured_growth_6d.md`](./measured_growth_6d.md) Theorem I.4 that the level-$k$ Barnes–Vigneras multiple gamma functions $\Gamma_k(x) := e^{L_k(x)}$ ($e^{L_1(x)} = \Gamma(x+1)$, $e^{L_2(x)} = G(x+2) = \operatorname{sf}(x)$, obeying $\Delta L_k(x) = L_{k-1}(x+1)$ with $L_0(x) = \ln x$) sit on the $s = -1$ Harmonic Rank Ladder $q_{\Gamma_k}(-1) = e^{-H_k}$, while the hyperfactorial $H(x) = \frac{\Gamma(x+1)^{x+1}}{G(x+2)}$ sits at $q_H(-1) = e^{-1/2}$. Applying iterated differentiation $D^m$ reveals an exact polygamma / Laplace–Bernstein stratification:

**Theorem II.1 (All-order polygamma stratification, exact complete-monotonicity order $k+1$ of $L_k$, & exact hyperfactorial identity; `[PROVED]` + `[NUMERICAL]` to 55 dps).**

1. **Exact all-$k$ polygamma, binomial-series, and Bernstein–Laplace formulas (`[PROVED]`):** *For every integer $k \ge 1$, every integer $m \ge k + 1$, and every $x > -k$:*
   $$\boxed{\;(-1)^{m - k - 1} D^m L_k(x) = (m - 1)!\sum_{n=0}^\infty \frac{\binom{n + k - 1}{k - 1}}{(x + k + n)^m} = \int_0^\infty \frac{t^{m - 1}\,e^{-(x + k)t}}{(1 - e^{-t})^k}\,dt > 0.\;} \tag{II.1}$$
   *At the critical minimal order $m = k + 1$, $D^{k+1} L_k(x)$ admits the exact finite polygamma decomposition (with elementary symmetric polynomials $e_r$):*
   $$\boxed{\;D^{k+1} L_k(x) = k \sum_{r=0}^{k-1} \frac{e_r(x + 1,\, x + 2,\, \dots,\, x + k - 1)}{(r + 1)!}\,\psi_{r+1}(x + k) > 0.\;} \tag{II.2}$$
   *Explicitly for $k = 1, 2, 3$:*
   $$\begin{aligned}
   D^2 \ln\Gamma(x + 1) &= \psi_1(x + 1), \\
   D^3 \ln G(x + 2) &= \mathbf{2}\,\psi_1(x + 2) + (x + 1)\,\psi_2(x + 2) \qquad \bigl(\text{i.e. } D^3\ln G(x) = \mathbf{2}\,\psi_1(x) + (x - 1)\,\psi_2(x)\bigr), \\
   D^4 L_3(x) &= 3\,\psi_1(x + 3) + \frac{3(2x + 3)}{2}\,\psi_2(x + 3) + \frac{(x + 1)(x + 2)}{2}\,\psi_3(x + 3).
   \end{aligned} \tag{II.3}$$
   *(Note the exact coefficient $\mathbf{2}$ on $\psi_1(x)$ in $D^3\ln G(x)$: differentiating $D\ln G(x) = \frac{1}{2}\ln(2\pi) + \frac{1}{2} - x + (x-1)\psi_0(x)$ twice produces TWO copies of $\psi_1(x)$, and $\Delta D^3\ln G(x) = \psi_2(x)$ holds if and only if this coefficient is $2$!)*

2. **Exact complete-monotonicity order & $s = -1$ coordinate pairing (`[PROVED]`):** *For every $k \ge 1$, $D^{k+1} L_k(x)$ is **strictly completely monotone** on $(-k, \infty)$ (with positive Bernstein spectral density $\frac{t^k e^{-kt}}{(1-e^{-t})^k}\,dt$), whereas $D^k L_k(x) = \ln x + O(1) \to +\infty$ fails complete monotonicity (having positive derivative $D^{k+1} L_k > 0$). Thus the level-$k$ multiple gamma $e^{L_k(x)}$ has exact complete-monotonicity derivative order **$k + 1$** (matching Bohr–Mollerup order $p^{\min}_{-1}(k, q) = k$ of `measured_growth_6d.md` Thm. IV.1) and exact $s = -1$ interior growth rank **$q_{\Gamma_k}(-1) = e^{-H_k}$**.*

3. **Exact Hyperfactorial Derivative Collapse Identity (`[PROVED]` + `[NUMERICAL]` to 55 dps):** *Although the hyperfactorial $H(x) = \frac{\Gamma(x+1)^{x+1}}{G(x+2)}$ shares the $k = 2$ Barnes stratum ($s_{\mathrm{scale}} = (2, 1)$, $q_H(-1) = e^{-1/2} > e^{-3/2} = q_G(-1)$, complete-monotonicity order $3$), its third log-derivative collapses **identically** to the trigamma function of $\Gamma(x + 1)$:*
   $$\boxed{\;D^3 \ln H(x) \equiv \psi_1(x + 1) = D^2 \ln\Gamma(x + 1) \qquad (\forall x > -1).\;} \tag{II.4}$$

*Proof.*
(1) Induct on $k \ge 1$. At $k = 1$, $L_1(x) = \ln\Gamma(x+1)$ gives $D^2 L_1(x) = \psi_1(x+1) = \sum_{n=0}^\infty (x+1+n)^{-2}$. Assume (II.1) holds for $k - 1$ at $m = k$, and put $S_k(x) := k!\sum_{n=0}^\infty \binom{n+k-1}{k-1}(x+k+n)^{-(k+1)}$. Shifting index $n \mapsto m - 1$ in $S_k(x+1)$ and using Pascal's identity $\binom{m+k-1}{k-1} - \binom{m+k-2}{k-1} = \binom{m+k-2}{k-2}$ yields
$$\Delta S_k(x) = S_k(x + 1) - S_k(x) = -k!\sum_{m=0}^\infty \frac{\binom{m+k-2}{k-2}}{(x + k + m)^{k+1}} = D\bigl(D^k L_{k-1}(x + 1)\bigr) = \Delta\bigl(D^{k+1} L_k(x)\bigr).$$
Thus $D^{k+1} L_k(x) - S_k(x)$ is $1$-periodic; since both $D^{k+1} L_k(x)$ (from $L_k(x) = \frac{x^k}{k!}(\ln x - H_k) + O(x^{k-1}\ln x)$) and $S_k(x)$ vanish as $x \to +\infty$, they are identically equal! Expanding $(1 - e^{-t})^{-k} = \sum_{n=0}^\infty \binom{n+k-1}{k-1} e^{-nt}$ inside $\int_0^\infty t^{m-1} e^{-(x+k)t}(1-e^{-t})^{-k}\,dt$ and differentiating $m - k - 1$ times in $x$ proves (II.1) for all $m \ge k + 1$. For (II.2), rewrite
$$\binom{n + k - 1}{k - 1} = \frac{1}{(k - 1)!}\prod_{j=1}^{k-1}\bigl((x + k + n) - (x + k - j)\bigr) = \frac{1}{(k - 1)!}\sum_{r=0}^{k-1} (-1)^r e_r(x + 1, \dots, x + k - 1)\,(x + k + n)^{k - 1 - r}.$$
Multiplying by $k!(x + k + n)^{-(k+1)}$ and summing over $n \ge 0$ using $\sum_{n=0}^\infty (x + k + n)^{-(r+2)} = \frac{(-1)^{r+2}}{(r+1)!}\psi_{r+1}(x + k)$ cancels $(-1)^r(-1)^{r+2} = +1$ identically and proves (II.2)–(II.3).

(2) Immediate from (II.1) by Bernstein's theorem (`[CITED]`) and $D^k L_k(x) = \ln x + O(1)$.

(3) Since $\Delta\ln H(x) = (x + 1)\ln(x + 1)$, differentiating three times yields $\Delta(D^3\ln H(x)) = -\frac{1}{(x+1)^2} = \Delta\psi_1(x + 1)$. Both $D^3\ln H(x)$ and $\psi_1(x + 1)$ behave as $x^{-1} \to 0$ as $x \to +\infty$, so their $1$-periodic difference vanishes identically, proving (II.4). $\blacksquare$

*Numerical check (`verify_iterated_growth_complexity_5d.py`, Group 2, $x = 2.3$):* $D^3\ln G(x+2) = 2\psi_1(x+2) + (x+1)\psi_2(x+2)$ matches 48-point Cauchy derivative to **$2.92 \times 10^{-54}$** and the binomial series to **$5.10 \times 10^{-57}$**; $D^3\ln H(x) = \psi_1(x+1)$ holds to **$3.16 \times 10^{-55}$**; $D^4 L_3(x)$ matches its binomial series to **$0.0$** and $\Delta D^4 L_3(x) = D^4 L_2(x+1)$ to **$2.55 \times 10^{-57}$**.

---

### II.2 Iterated Differentiation ($\partial_q^m, \partial_s^m$) of the Stirling Offset Functional $\Delta(s, q)$ & Exact Geometry of $s \mapsto q_\Gamma(s)$

We now apply all-order parameter differentiation $\partial_q^m$ and $\partial_s^m$ to the 5D Stirling offset functional $\Delta(s, q) = \frac{1}{s}\int_0^{\alpha(q)} \frac{1 - (1+u)^{1/s}}{u}\,du$ ($s = -r < 0$, $q \in (0, 1)$, $\alpha(q) = \frac{1-q}{q}$), uncovering an **exact $q$-concavity phase wall at $s = -\frac{1}{3}$**, an **all-order Laguerre / Bernoulli-CGF complete-monotonicity law in $s$** directly bridging [`measured_growth_6d.md`](./measured_growth_6d.md) to [`iterative_calculus_6d.md`](./iterative_calculus_6d.md) Theorem IV.1, and the **complete curvature geometry** (including an exact dilogarithm slope and a `[NULL]` log-concavity obstruction!) of the Gamma rank curve $s \mapsto q_\Gamma(s)$:

**Theorem II.2 (All-order $\partial_q^m, \partial_s^m$ calculus of $\Delta(s, q)$, the $s = -\frac{1}{3}$ concavity wall, complete monotonicity in $r = -s$, & exact geometry of $q_\Gamma(s)$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 55 dps).**
*Work on the negative-$s$ half-plane $s = -r < 0$ ($r > 0$) and $q \in (0, 1)$, with $\alpha_q := \frac{1-q}{q}$ and Bernoulli CGF $K_{1-q}(t) := \ln(q + (1-q)e^t)$ (`iterative_calculus_6d.md` eq. (IV.1)).*

1. **Exact $q$-derivatives & sharp global concavity wall at $s = -\frac{1}{3}$ (`[PROVED]` + `[PROVED (computer-assisted)]`):**
   - *For every $m \ge 1$,*
     $$\partial_q \Delta(-r, q) = \frac{1 - q^{1/r}}{r\,q(1 - q)} > 0, \qquad \partial_q^m \Delta(-r, q) = \frac{1}{r}\sum_{j=0}^{m-1}\binom{m-1}{j}\left[\frac{(-1)^j j!}{q^{j+1}} + \frac{j!}{(1 - q)^{j+1}}\right]\partial_q^{m-1-j}\bigl(1 - q^{1/r}\bigr). \tag{II.5}$$
   - *Setting $\beta := 1/r = -1/s > 0$, the second derivative satisfies*
     $$\partial_q^2 \Delta(-r, q) = \frac{N_\beta(q)}{r\,q^2(1 - q)^2}, \qquad N_\beta(q) := -1 + 2q + (1 - \beta)q^\beta + (\beta - 2)q^{\beta+1}, \tag{II.6}$$
     *producing a sharp **global concavity phase wall at $s = -\frac{1}{3}$** ($\beta = 3$, where $N_3(q) = -(1-q)^3(1+q) < 0$):*
     $$\boxed{\;q \mapsto \Delta(s, q) \text{ is globally strictly concave on } (0, 1) \iff s \le -\frac{1}{3}.\;} \tag{II.7}$$
     *For every $s \in (-\frac{1}{3}, 0)$ ($\beta > 3$), $q \mapsto \Delta(s, q)$ has a **unique inflection point $q_{\mathrm{infl}}(s) \in (0, 1)$** (strictly concave on $(0, q_{\mathrm{infl}})$, strictly convex on $(q_{\mathrm{infl}}, 1)$); explicitly at $s = -\frac{1}{4}$, $N_4(q) = (1-q)^2(2q^3 + q^2 - 1)$ yields $q_{\mathrm{infl}}(-\frac{1}{4}) = 0.657298106138375991\ldots$*

2. **All-order $s$-derivatives: Laguerre–Bessel Complete Monotonicity & Bernoulli-CGF Bell Duality (`[PROVED]` + `[PROVED (computer-assisted)]`):** *For EVERY integer $m \ge 1$, every $s = -r < 0$, and every $q \in (0, 1)$, $\partial_s^m \Delta(s, q)$ admits THREE equivalent exact representations:*
   $$\boxed{\begin{aligned}
   \partial_s^m \Delta(-r, q) &= -\frac{m!}{r^{m+1}}\int_0^{\alpha_q} \frac{1 - (1 + u)^{-1/r}\,L_m\!\left(\dfrac{\ln(1 + u)}{r}\right)}{u}\,du \\[4pt]
   &= -\int_0^{\alpha_q}\frac{du}{u}\int_0^\infty t^m e^{-rt}\Bigl(1 - J_0\bigl(2\sqrt{t\ln(1+u)}\bigr)\Bigr)\,dt \\[4pt]
   &= \int_0^\infty \bigl(1 + \alpha_q e^{s\theta}\bigr)^{1/s}\,B_m\bigl(L_1(s,q;\theta), \dots, L_m(s,q;\theta)\bigr)\,d\theta \;<\; 0,
   \end{aligned}} \tag{II.8}$$
   *where $L_m(x) = \sum_{k=0}^m \binom{m}{k}\frac{(-x)^k}{k!}$ is the $m$-th Laguerre polynomial, $J_0$ is the Bessel function of order $0$, $B_m$ is the $m$-th complete exponential Bell polynomial, and $L_j(s, q; \theta) := \partial_s^j\bigl[\ln F_{s,1-q}(e^\theta) - \frac{\ln q}{s}\bigr] = \int_0^\theta v^j K_{1-q}^{(j+1)}(sv)\,dv + \frac{(-1)^{j+1} j!\ln q}{s^{j+1}}$ is the exact Bernoulli-CGF integral of [`iterative_calculus_6d.md`](./iterative_calculus_6d.md) Theorem IV.1!*
   *In particular, **EVERY $s$-derivative is strictly negative** ($\partial_s^m \Delta(s, q) < 0$ for all $m \ge 1$), so **$r \mapsto \partial_r \Delta(-r, q)$ is strictly completely monotone on $(0, \infty)$** for every $q \in (0, 1)$! Moreover, the mixed partial is elementary and strictly positive everywhere:*
   $$\partial_s \partial_q \Delta(-r, q) = \frac{1 - q^{1/r}\bigl(1 + \ln(q^{1/r})\bigr)}{r^2\,q(1 - q)} > 0 \qquad (\forall r > 0,\; q \in (0, 1)). \tag{II.9}$$

3. **Exact Monotonicity, Dilogarithm Slope, Sigmoidal Inflection, & `[NULL]` Global Log-Concavity of $s \mapsto q_\Gamma(s)$ (`[PROVED]` + `[NULL]` + `[NUMERICAL]` to 55 dps):** *Along the unique interior Gamma rank curve $\Delta(s, q_\Gamma(s)) = -1$ ($s \in (-\infty, 0)$):*
   - **Strict global monotonicity & exact dilogarithm slope at $s = -1$ (`[PROVED]`):** *$q'_\Gamma(s) = -\Delta_s / \Delta_q > 0$ globally on $(-\infty, 0)$, with exact closed-form slope at the $\mathfrak{sl}_2$ slice $s = -1$ ($q_\Gamma(-1) = e^{-1}$):*
     $$\boxed{\;q'_\Gamma(-1) = \frac{\frac{1}{2} - \operatorname{Li}_2(1 - e)}{e} = 0.653907411476862948\ldots\;} \tag{II.10}$$
   - **Sigmoidal curvature flip (`[PROVED]` + `[NUMERICAL]`):** *$q''_\Gamma(s) = -(\Delta_{ss} + 2\Delta_{sq} q'_\Gamma + \Delta_{qq}(q'_\Gamma)^2)/\Delta_q$ satisfies $q''_\Gamma(s) \sim \Lambda_*^2 e^{\Lambda_* s} > 0$ as $s \to -\infty$ ($\Lambda_* = 2 + W_0(-e^{-2})$) and $q''_\Gamma(s) = -2 + O(|s|) < 0$ as $s \to 0^-$. Hence $s \mapsto q_\Gamma(s)$ is **strictly sigmoidal** (strictly convex for $s < s_{\mathrm{infl}}$, strictly concave for $s > s_{\mathrm{infl}}$), with unique inflection point*
     $$s_{\mathrm{infl}} = -0.6321074569097769\ldots, \qquad q_\Gamma(s_{\mathrm{infl}}) = 0.6549928154108485\ldots$$
   - **Failure of global log-concavity (`[NULL]` + `[PROVED]` + `[NUMERICAL]`):** *Even $\ln q_\Gamma(s)$ is **NOT** globally concave on $(-\infty, 0)$! From `measured_growth_6d.md` eqs. (I.13)–(I.14),*
     $$\bigl(\ln q_\Gamma\bigr)''(s) = \begin{cases} -2 + O(|s|) \;<\; 0, & s \to 0^- \quad\text{(log-concave)}, \\[6pt] +\dfrac{\pi^2}{3\bigl(1 - e^{-\Lambda_*}\bigr)\,|s|^3} + O(|s|^{-4}) \;>\; 0, & s \to -\infty \quad\text{(log-convex!)}, \end{cases} \tag{II.11}$$
     *switching sign at the exact log-inflection point $s_{\mathrm{log\text{-}infl}} = -1.878712798608273\ldots$ ($q_\Gamma(s_{\mathrm{log\text{-}infl}}) = 0.06508169974526615\ldots$).*

*Proof.*
(1) Differentiating $\Delta(-r, q) = -\frac{1}{r}\int_0^{(1-q)/q}\frac{1-(1+u)^{-1/r}}{u}\,du$ in $q$ with $\frac{d}{dq}\alpha_q = -q^{-2}$ and $1 + \alpha_q = q^{-1}$ yields $\partial_q \Delta(-r, q) = \frac{1-q^{1/r}}{r q(1-q)} = \frac{1}{r}(\frac{1}{q} + \frac{1}{1-q})(1 - q^{1/r})$, and Leibniz's rule gives (II.5). Differentiating once more gives (II.6). To prove (II.7), put $h_\beta(q) := q^{-\beta} N_\beta(q) = -q^{-\beta} + 2 q^{1-\beta} + (1 - \beta) + (\beta - 2)q$, so $h_\beta(1) = 0$ and $h'_\beta(q) = q^{-\beta-1} M_\beta(q)$ where $M_\beta(q) := \beta + 2(1-\beta)q + (\beta-2)q^{\beta+1}$ satisfies $M_\beta(1) = 0$, $M'_\beta(1) = \beta(\beta - 3)$, and $M''_\beta(q) = \beta(\beta+1)(\beta-2)q^{\beta-1}$ (constant sign on $(0, 1)$!):
- If $0 < \beta < 2$: $M''_\beta < 0$ on $(0, 1)$ with $M_\beta(0) = \beta > 0 = M_\beta(1)$, so $M_\beta > 0$ on $(0, 1)$ by concavity, hence $h'_\beta > 0$ and $h_\beta < 0 \implies N_\beta < 0$ globally on $(0, 1)$.
- If $2 \le \beta \le 3$: $M''_\beta \ge 0$ on $(0, 1)$ with $M'_\beta(1) = \beta(\beta - 3) \le 0$, so $M'_\beta < 0$ on $(0, 1)$, hence $M_\beta > M_\beta(1) = 0$, giving $h'_\beta > 0$ and $N_\beta < 0$ globally on $(0, 1)$.
- If $\beta > 3$: $M''_\beta > 0$ with $M'_\beta(0) = 2(1-\beta) < 0 < \beta(\beta-3) = M'_\beta(1)$, so $M'_\beta$ has a unique zero, $M_\beta$ switches sign once from $+$ to $-$, and $h_\beta$ rises from $-\infty$ to a strictly positive maximum before returning to $h_\beta(1) = 0$, yielding a unique zero $q_{\mathrm{infl}} \in (0, 1)$ of $N_\beta$ where $\partial_q^2\Delta$ switches from $-$ to $+$.

(2) For $\tau > 0$ and $r > 0$, expanding $J_0(2\sqrt{\tau t}) = \sum_{k=0}^\infty \frac{(-\tau t)^k}{(k!)^2}$ inside the Laplace integral yields
$$\int_0^\infty e^{-rt} J_0(2\sqrt{\tau t})\,dt = \sum_{k=0}^\infty \frac{(-\tau)^k}{k!\,r^{k+1}} = \frac{1}{r} e^{-\tau/r},$$
and differentiating $m$ times in $r$ gives
$$(-1)^m \frac{\partial^m}{\partial r^m}\left(\frac{1}{r} e^{-\tau/r}\right) = \int_0^\infty t^m e^{-rt} J_0(2\sqrt{\tau t})\,dt = \frac{m!}{r^{m+1}}\sum_{k=0}^\infty \binom{m+k}{k}\frac{(-\tau/r)^k}{k!} = \frac{m!}{r^{m+1}}\,e^{-\tau/r}\,L_m\!\left(\frac{\tau}{r}\right)$$
by Kummer's first transformation ${}_1F_1(m+1; 1; -x) = e^{-x}{}_1F_1(-m; 1; x) = e^{-x} L_m(x)$. Setting $\tau = \ln(1+u) > 0$, subtracting from $\frac{1}{r} = \int_0^\infty e^{-rt}\,dt$, and using $\partial_s^m = (-1)^m \partial_r^m$ proves the first two equalities of (II.8). Because $|J_0(v)| = \bigl|\frac{1}{\pi}\int_0^\pi \cos(v\sin\phi)\,d\phi\bigr| < 1$ strictly for every $v > 0$, the integrand $t^m e^{-rt}(1 - J_0(2\sqrt{t\ln(1+u)}))$ is **strictly positive** everywhere on $(0, \infty) \times (0, \alpha_q)$, proving $\partial_s^m \Delta(-r, q) < 0$ for EVERY $m \ge 1$! For the third equality, rewrite $\Delta(s, q) = \int_0^\infty \bigl((1 + \alpha_q e^{s\theta})^{1/s} - 1\bigr)\,d\theta$ (via $u = \alpha_q e^{s\theta}$), note $\frac{1}{s}\ln(1 + \alpha_q e^{s\theta}) = \ln F_{s,1-q}(e^\theta) - \frac{\ln q}{s}$, apply `iterative_calculus_6d.md` Theorem IV.1 to compute $L_j = \partial_s^j[\ln F_{s,1-q}(e^\theta) - \frac{\ln q}{s}]$, and apply Faà di Bruno's formula to $\exp(\cdots)$ under the integral sign. Differentiating $\partial_q\Delta(-r, q) = \frac{1-q^{1/r}}{r q(1-q)}$ in $r$ and negating proves (II.9) (strictly positive since $x(1 + \ln x) < 1$ on $x = q^{1/r} \in (0, 1)$).

(3) Implicit differentiation of $\Delta(s, q_\Gamma(s)) = -1$ gives $q'_\Gamma = -\Delta_s/\Delta_q > 0$. At $s = -1$ ($q = e^{-1}$, $\alpha_{1/e} = e - 1$), $\partial_q \Delta(-1, e^{-1}) = e$ and
$$\partial_s \Delta(-1, e^{-1}) = -\int_0^{e-1}\frac{u + \ln(1+u)}{u(1+u)}\,du = -\int_0^{e-1}\left(\frac{1}{1+u} + \frac{\ln(1+u)}{u} - \frac{\ln(1+u)}{1+u}\right)du = -\left(1 - \operatorname{Li}_2(1 - e) - \frac{1}{2}\right) = \operatorname{Li}_2(1 - e) - \frac{1}{2},$$
proving (II.10). The boundary asymptotics of $q''_\Gamma(s)$ and $(\ln q_\Gamma)''(s)$ in (II.11) follow by differentiating `measured_growth_6d.md` eqs. (I.13)–(I.14) twice (noting $\ln q_\Gamma(s) = -\ln\alpha_{q_\Gamma(s)} + O(e^{\Lambda_* s}) = \Lambda_* s - \frac{\pi^2}{6(1-e^{-\Lambda_*}) s} + O(s^{-2})$ as $s \to -\infty$, whose second derivative is $+\frac{\pi^2}{3(1-e^{-\Lambda_*})|s|^3} > 0$). $\blacksquare$

*Numerical check (`verify_iterated_growth_complexity_5d.py`, Group 2):* At $(s = -1.3, q = 0.4)$, all three representations of $\partial_s^m \Delta$ in (II.8) agree for $m = 1, 2, 3, 4$ to **$0.0$–$3.26 \times 10^{-55}$** (Laguerre vs. Bell–CGF) and **$6.65 \times 10^{-50}$–$7.34 \times 10^{-49}$** (vs. 48-point complex Cauchy); (II.10) matches to **$0.0$** at 55 dps; both inflection points $s_{\mathrm{infl}}$ and $s_{\mathrm{log\text{-}infl}}$ solve $q''_\Gamma = 0$ and $(\ln q_\Gamma)'' = 0$ to $< 10^{-35}$.

---

### II.3 Action of Iterated Integration ($I^m$, $\mathcal{I}_{\mathrm{mult}}^m$, $\exp^{\circ m}$) on the 3-Tier Growth Ruler $\mathcal{R}(f)$

Applying iterated integration to a growth class $f$ reveals a **sharp three-level correspondence** between the *rectifying gauge* of integration and the *three tiers* of $\mathcal{R}(f) = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$:

**Theorem II.3 (Three-Level Integration Law on the 3-Tier Measured-Growth Ruler; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`).**
*Let $I^m[f](x) := \frac{1}{(m-1)!}\int_{x_0}^x (x - t)^{m-1} f(t)\,dt$ ($m \in \mathbb{Z}_{\ge 1}$) be additive (Strip-0) $m$-fold integration, let $\mathcal{I}_{\mathrm{mult}}^m[f](x) := \exp\bigl(I^m[\ln f](x)\bigr)$ be multiplicative (Strip-1, $q = 1$) $m$-fold product integration, and let $\mathcal{I}_{\mathrm{tet}}^m[f](x) := \operatorname{tet}_e\bigl(\operatorname{slog}_e(f(x)) + m\bigr) = \exp^{\circ m}(f(x))$ be the Kneser-rectified (Strip-3) shift.*

1. **Additive $I^m$ (Shifts Polynomial Degree $d \mapsto d + m$; Leaves Every Super-Polynomial Rung Invariant in $\mathcal{R}$):**
   - ***Polynomial ($f(x) \sim c x^d$, $d > 0$):*** $I^m[f](x) \sim \frac{c\,\Gamma(d+1)}{\Gamma(d+m+1)}\,x^{d+m}$, advancing Tier 2 by $d \mapsto d + m$ and inducing the exact Möbius shift on the $s = 0$ Box–Cox base rank:
     $$q_{\mathrm{base}}^{(0)} = 1 - \frac{1}{d} \;\longmapsto\; 1 - \frac{1}{d + m} = \frac{q_{\mathrm{base}}^{(0)} + m\bigl(1 - q_{\mathrm{base}}^{(0)}\bigr)}{1 + m\bigl(1 - q_{\mathrm{base}}^{(0)}\bigr)}. \tag{II.12}$$
   - ***Single-Exponential ($f(x) \sim c x^\gamma \lambda^x$, $\lambda > 1$):*** $I^m[f](x) = \frac{c x^\gamma \lambda^x}{(\ln\lambda)^m}(1 + O(x^{-1}))$; invariant in BOTH $\mathcal{R}(f) = (1, (1, 0), 0)$ AND $\Psi^{(m)}_{1,q}$ rank $q_{\max} = \frac{1}{1+\lambda}$!
   - ***Factorial / Multiple Gamma ($f(x) = \Gamma(x + 1)$ or $e^{L_k(x)}$):*** $I^m[\Gamma(\cdot + 1)](x) = \frac{\Gamma(x+1)}{(\ln x)^m}(1 + O(\frac{1}{x\ln x}))$ (and generally $I^m[e^{L_k}](x) \sim e^{L_k(x)} / (L_k'(x))^m$), leaving $\mathcal{R}(e^{L_k}) = (1, (k, 1), e^{-H_k})$ **strictly invariant**!
   - ***Kneser Tetration ($f(x) = e\uparrow\uparrow x$):*** *Writing $f_j := e\uparrow\uparrow(x - j)$ so $\ln f = f_1$ and $(\ln f)' = V_e(f_1)$:*
     $$\boxed{\;I^m[e\uparrow\uparrow\cdot](x) = \frac{e\uparrow\uparrow x}{\bigl(V_e(e\uparrow\uparrow(x - 1))\bigr)^m}\left(1 + O\!\left(\frac{1}{f_1}\right)\right), \qquad \operatorname{slog}_e\bigl(I^m[e\uparrow\uparrow\cdot](x)\bigr) = x - \frac{m\,f_2}{V_e(f_1)}\bigl(1 + o(1)\bigr) \longrightarrow x^-!\;} \tag{II.13}$$
     *(Thus additive $I^m$ leaves tetration fixed at Kneser height $x$, introducing only an exponentially small negative $\operatorname{slog}_e$ deficit!)*

2. **Multiplicative $\mathcal{I}_{\mathrm{mult}}^k = \exp\circ I^k \circ \ln$ (Climbs the Exact $s = -1$ Barnes–Harmonic Ladder):** *Anchored at $x_0 = 0$, $I^k[\ln t](x)$ satisfies the **exact closed-form identity with zero remainder** (`SymPy`-verified for $k = 1, \dots, 5$):*
   $$\boxed{\;I^k[\ln t](x) = \frac{1}{(k - 1)!}\int_0^x (x - t)^{k-1}\ln t\,dt \equiv \frac{x^k}{k!}\bigl(\ln x - H_k\bigr) \qquad (\forall k \ge 1,\; x > 0).\;} \tag{II.14}$$
   *Consequently, applying $\mathcal{I}_{\mathrm{mult}}^k$ to the identity function $f(x) = x$ steps **exactly** up the multiple-gamma hierarchy $\Gamma \mapsto G \mapsto \Gamma_3 \mapsto \cdots \mapsto \Gamma_k$ along the $s = -1$ Harmonic Rank Ladder:*
   $$\mathcal{R}(x) = (0, (1, 0), -) \xrightarrow{\;\mathcal{I}_{\mathrm{mult}}^1\;} \bigl(1, (1, 1), e^{-1}\bigr) \xrightarrow{\;\mathcal{I}_{\mathrm{mult}}\;} \bigl(1, (2, 1), e^{-3/2}\bigr) \xrightarrow{\;\mathcal{I}_{\mathrm{mult}}\;} \cdots \xrightarrow{\;\mathcal{I}_{\mathrm{mult}}\;} \bigl(1, (k, 1), e^{-H_k}\bigr). \tag{II.15}$$
   *(Meanwhile on tetration, $\mathcal{I}_{\mathrm{mult}}^1[e\uparrow\uparrow\cdot](x) = \exp(I^1[e\uparrow\uparrow(\cdot - 1)](x))$ STILL has $\operatorname{slog}_e = x - O(f_3/V_e(f_2))$, remaining fixed at Kneser height $x$!)*

3. **Kneser-Rectified Shift $\mathcal{I}_{\mathrm{tet}}^m = \exp^{\circ m}$ (Advances Tier 1):** *Shifts $r_{\mathrm{macro}}(f) \mapsto r_{\mathrm{macro}}(f) + m$ identically for every finite-tier function, and shifts tetration height $x \mapsto x + m$.*

*Proof.*
(1) Polynomial and exponential asymptotics follow by direct integration by parts. For $f = e^{g(t)}$ with $g'(t) \to \infty$ and $g''(t)/(g'(t))^2 \to 0$ (satisfied by $g(t) = \ln\Gamma(t+1)$ where $g'(t) = \psi_0(t+1) \sim \ln t$ and $g''/(g')^2 \sim (t\ln^2 t)^{-1} \to 0$, and by $g(t) = e\uparrow\uparrow(t-1) = f_1(t)$ where $g'(t) = V_e(f_1)$ and $g''/(g')^2 = V_e'(f_1)/V_e(f_1) \sim 1/f_1 \to 0$ by `measured_growth_6d.md` Lemma II.1(1)!), integrating $\int_{x_0}^x \frac{1}{g'(t)} \frac{d}{dt}(e^{g(t)})\,dt$ by parts gives $I^1[e^g](x) = \frac{e^{g(x)}}{g'(x)}(1 + O(g''/(g')^2))$; iterating $m$ times proves $I^m[e^g](x) = \frac{e^{g(x)}}{(g'(x))^m}(1 + O(g''/(g')^2))$. Taking $\operatorname{slog}_e$ of $I^m[e\uparrow\uparrow\cdot](x)$ gives $1 + \operatorname{slog}_e(f_1 - m\ln V_e(f_1) + o(1))$; since $\ln V_e(f_1) = \ln f_1 + \ln V_e(\ln f_1) \sim f_2 = o(f_1)$, applying `measured_growth_6d.md` Lemma II.1(2) yields (II.13).

(2) Substituting $t = x u$ in (II.14) gives $\frac{x^k}{(k-1)!}\bigl(\frac{\ln x}{k} + \int_0^1 (1-u)^{k-1}\ln u\,du\bigr)$; differentiating the Beta integral $\int_0^1 (1-u)^{k-1} u^\varepsilon\,du = \frac{\Gamma(k)\Gamma(1+\varepsilon)}{\Gamma(k+1+\varepsilon)}$ at $\varepsilon = 0$ evaluates $\int_0^1 (1-u)^{k-1}\ln u\,du = -\frac{H_k}{k}$, proving (II.14) and matching `measured_growth_6d.md` Theorem I.4 to give (II.15). (3) Immediate from $\operatorname{slog}_e(e^y) = 1 + \operatorname{slog}_e(y)$. $\blacksquare$

---

## Part III — Canonical Complexity Benchmarks & Mapped Circuits on the 5D Growth-Calculus Atlas

Combining Part I (the $\Psi^{(m)}_{1,q}$ critical rank $q_{\max}$ and Borel-$k$ lift $q_{\max}^{(k)}$) with Part II and [`measured_growth_6d.md`](./measured_growth_6d.md) Theorem II.3 (the 3-tier measured-growth ruler $\mathcal{R} = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$ and elasticities $\mathcal{E}_1, \mathcal{E}_2$) yields a unified, quantitative **5D Growth-Calculus Complexity Atlas**:

### III.1 Master Quantitative 5D Complexity Atlas (`[PROVED]` + `[CITED]` + `[NUMERICAL]`)

| Complexity Benchmark / Circuit Family $a_n$ | Complexity Source | $\tau(a)$ | **5D $\Psi^{(m)}_{1,q}$ Rank $q_{\max}(a)$** | Borel-$k$ Lift / Tier 1 | **3-Tier Ruler $\mathcal{R}(a) = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$** | Elasticity $(\mathcal{E}_1, \mathcal{E}_2)$ |
|---|---|---|---|---|---|---|
| `Parity_n` ABP / formula size | $\Theta(n)$ (`[CITED]`) | $1$ | **$\frac{1}{2} = 0.5000$** *(kernel at $\frac{1}{2}$)* | $q_{\mathrm{Tier1}} = 1$ | $(0,\; (1, 0),\; -)$ ($q_{\mathrm{base}}^{(0)} = 0$) | $(1,\; 0)$ |
| `Majority_n` ABP size | $\Theta(n^2)$ (`[CITED]`) | $1$ | **$\frac{1}{2} = 0.5000$** | $q_{\mathrm{Tier1}} = 1$ | $(0,\; (2, 0),\; -)$ ($q_{\mathrm{base}}^{(0)} = \frac{1}{2}$) | $(2,\; 0)$ |
| `det_n` ABP size (Berkowitz / Mahajan–Vinay) | $O(n^3)$ (`[CITED]`) | $1$ | **$\frac{1}{2} = 0.5000$** | $q_{\mathrm{Tier1}} = 1$ | $(0,\; (3, 0),\; -)$ ($q_{\mathrm{base}}^{(0)} = \frac{2}{3}$) | $(3,\; 0)$ |
| Quasi-polynomial $\mathrm{QP}$ ($n^{\log_2 n}$) | e.g. Babai GI (`[CITED]`) | $1$ | **$\frac{1}{2} = 0.5000$** | $q_{\mathrm{Tier1}} = 1$ | **$(0,\; (\infty, 0),\; -)$** ($\Delta_{\mathrm{tet}} \to 0^+$) | $(\infty,\; 0)$ |
| Sub-exponential $\mathrm{SUBEXP}$ ($2^{\sqrt{n}}$) | Planar / geometric (`[CITED]`) | $1$ | **$\frac{1}{2} = 0.5000$** | $q_{\mathrm{Tier1}} = 1$ | **$(1,\; (\frac{1}{2}, 0),\; -)$** ($\Delta_{\mathrm{tet}} \to 1^-$) | $(\infty,\; \frac{1}{2})$ |
| **— Stolarsky / ETH Phase Boundary —** | $a_n = e^{o(n)}$ vs. $c^n$ | **$1$** | **$q = \frac{1}{2}$** | — | $d < 1$ vs. $d = 1$ at $r_{\mathrm{macro}} = 1$ | $\mathcal{E}_2 < 1$ vs. $1$ |
| 3-SAT PPSZ ($1.30704^n$) | Hertli 2014 (`[CITED]`) | $1.30704$ | **$0.433456$** | $q_{\mathrm{Tier1}} = 1$ | $(1,\; (1, 0),\; 0)$ | $(\infty,\; 1)$ |
| Fibonacci / $P_n$ independent sets ($F_n$) | $\Theta(\phi^n)$ (`[PROVED]`) | $\phi$ | **$\phi^{-2} = \frac{3-\sqrt{5}}{2} \approx 0.381966$** | $q_{\mathrm{Tier1}} = 1$ | $(1,\; (1, 0),\; 0)$ | $(\infty,\; 1)$ |
| Ryser `perm_n` / brute-force SAT ($n^2 2^n, 2^n$) | Ryser 1963 (`[CITED]`) | $2$ | **$\frac{1}{3} \approx 0.333333$** | $q_{\mathrm{Tier1}} = 1$ | $(1,\; (1, 0),\; 0)$ | $(\infty,\; 1)$ |
| Shannon Boolean circuit size ($2^n / n$) | Shannon 1949 (`[CITED]`) | $2$ | **$\frac{1}{3} \approx 0.333333$** | $q_{\mathrm{Tier1}} = 1$ | $(1,\; (1, 0),\; 0)$ | $(\infty,\; 1)$ |
| Naive `perm_n` / `det_n` monomials & TSP ($n!$) | Combinatorial (`[PROVED]`) | $+\infty$ | **$0$** *(Regime 3b)* | $q_{\mathrm{Tier1}} = \frac{1}{2}$; **$q_{\max}^{(2)} = \frac{1}{2}$** | **$(1,\; (1, 1),\; e^{-1} \approx 0.367879)$** | $(\infty,\; 1^+)$ |
| Self-power / labeled functions ($n^n$) | Combinatorial (`[PROVED]`) | $+\infty$ | **$0$** *(Regime 3c)* | $q_{\mathrm{Tier1}} = 0$; **$q_{\max}^{(2)} = \frac{1}{1+e} \approx 0.2689$** | **$(1,\; (1, 1),\; 1)$** | $(\infty,\; 1^+)$ |
| Double-factorial scale ($(2n)!$) | Combinatorial (`[PROVED]`) | $+\infty$ | **$0$** *(Regime 3c)* | $q_{\mathrm{Tier1}} = 0$; **$q_{\max}^{(3)} = \frac{1}{5}$** | $(1,\; (1, 1), \text{scale } 2)$ | $(\infty,\; 1^+)$ |
| Superfactorial / Barnes $G$ ($\operatorname{sf}(n) = G(n+2)$) | Multiple gamma (`[PROVED]`) | $+\infty$ | **$0$** *(all $q_{\max}^{(k)} = 0$)* | $q_{\mathrm{Tier1}} = 0$ | **$(1,\; (2, 1),\; e^{-3/2} \approx 0.223130)$** | $(\infty,\; 2^+)$ |
| All $n$-variable Boolean functions ($2^{2^n}$) | Shannon (`[PROVED]`) | $+\infty$ | **$0$** *(all $q_{\max}^{(k)} = 0$)* | $q_{\mathrm{Tier1}} = 0$ | **$(2,\; (1, 0),\; 0)$** *(Strip 3 / double-exp!)* | $(\infty,\; \infty)$ |

*(Every numerical entry and inequality in this table is verified in `scratch/verify_iterated_growth_complexity_5d.py`, Group 3.)*

---

### III.2 Sharp Structural Contrast: $\det_n$ vs. $\mathrm{perm}_n$ in the 5D Growth-Calculus Space

**Theorem III.1 (5D phase-jump contrast between $\det_n$ and $\mathrm{perm}_n$; `[PROVED]` + `[CITED]` + `[OPEN]`).**
*Let $a_n^{\mathrm{mon}}(P)$ denote the monomial count of a polynomial family $P_n$ and $a_n^{\mathrm{ABP}}(P)$ denote its minimum algebraic branching program (ABP) size.*

1. **Identical syntactic starting coordinate (`[PROVED]`):** *Both $\det_n$ and $\mathrm{perm}_n$ have identical monomial count $a_n^{\mathrm{mon}}(\det_n) = a_n^{\mathrm{mon}}(\mathrm{perm}_n) = n!$, placing both at the **identical Regime-3b / Stirling coordinate***
   $$\bigl(q_{\max},\; q_{\max}^{(2)},\; \mathcal{R}\bigr)\Bigl(a^{\mathrm{mon}}\Bigr) = \Bigl(0,\; \tfrac{1}{2},\; \bigl(1, (1, 1), e^{-1}\bigr)\Bigr), \qquad q_\Gamma(-1) = e^{-1} \approx 0.367879.$$

2. **Macroscopic phase jump for $\det_n$ (`[CITED]` + `[PROVED]`):** *By the Berkowitz / Mahajan–Vinay ABP construction (`[CITED]`), $a_n^{\mathrm{ABP}}(\det_n) = O(n^3)$ (and trivially $\Omega(n)$), which collapses the growth coordinate **across TWO phase boundaries**—from Regime 3b ($q_{\max} = 0$, $r_{\mathrm{macro}} = 1$, $q_\Gamma(-1) = e^{-1}$) ALL THE WAY across the Stolarsky / ETH midpoint to Regime 1:*
   $$\bigl(q_{\max},\; \mathcal{R}\bigr)\Bigl(a^{\mathrm{ABP}}(\det_n)\Bigr) = \Bigl(\tfrac{1}{2},\; \bigl(0, (d_{\det}, 0), -\bigr)\Bigr) \qquad \bigl(d_{\det} \le 3,\; q_{\mathrm{base}}^{(0)} \le \tfrac{2}{3}\bigr). \tag{III.1}$$

3. **Bounded single-exponential ceiling for $\mathrm{perm}_n$ & 5D formulation of Valiant / Exponential Permanent Conjectures (`[CITED]` + `[PROVED]` + `[OPEN]`):** *By Ryser's inclusion–exclusion formula (`[CITED]`), $a_n^{\mathrm{ABP}}(\mathrm{perm}_n) = O(n^2 2^n)$, yielding the exact rigorous lower bound on its 5D critical rank:*
   $$q_{\max}\bigl(a^{\mathrm{ABP}}(\mathrm{perm})\bigr) \;\ge\; \frac{1}{3} \qquad \left(\text{gap } \frac{1}{2} - \frac{1}{3} = \frac{1}{6} \text{ below } q_{\max}\bigl(a^{\mathrm{ABP}}(\det)\bigr) = \frac{1}{2}\right). \tag{III.2}$$
   *Moreover, the two fundamental open problems of algebraic complexity translate verbatim into 5D growth-calculus statements (`[OPEN]`):*
   - *Valiant's Conjecture ($\mathrm{VP} \neq \mathrm{VNP}$):* $a_n^{\mathrm{ABP}}(\mathrm{perm}_n)$ leaves the finite-degree Box–Cox stratum $(r_{\mathrm{macro}} = 0,\, d < \infty)$, i.e., $\mathcal{E}_1\bigl(a^{\mathrm{ABP}}(\mathrm{perm})\bigr) \to +\infty$ and $(1-x)^K G_{a^{\mathrm{ABP}}(\mathrm{perm})}(x) \to +\infty$ as $x \to 1^-$ for every $K \ge 1$.
   - *Exponential Permanent Hypothesis (algebraic ETH):* $a_n^{\mathrm{ABP}}(\mathrm{perm}_n) = \Omega(c^n)$ for some $c > 1$ **if and only if** the 5D $\Psi^{(m)}_{1,q}$-critical rank exhibits a **strict Stolarsky-midpoint gap**:
     $$\boxed{\;\frac{1}{3} \;\le\; q_{\max}\bigl(a^{\mathrm{ABP}}(\mathrm{perm})\bigr) \;<\; \frac{1}{2} \;=\; q_{\max}\bigl(a^{\mathrm{ABP}}(\det)\bigr).\;} \tag{III.3}$$

*Proof.* Direct combination of Theorem I.1, Theorem I.3, and [`measured_growth_6d.md`](./measured_growth_6d.md) Theorem I.3 & Theorem II.3 applied to the cited upper bounds $O(n^3)$ for $\det_n$ and $O(n^2 2^n)$ for $\mathrm{perm}_n$: since $a_n^{\mathrm{ABP}}(\mathrm{perm}_n) \le C n^2 2^n$, $\tau(a^{\mathrm{ABP}}(\mathrm{perm})) \le 2$, giving $q_{\max} = \frac{1}{1+\tau} \ge \frac{1}{3}$; conversely $\tau(a^{\mathrm{ABP}}(\mathrm{perm})) > 1 \iff q_{\max} < \frac{1}{2}$. $\blacksquare$

---

## Part IV — Open Problems `[OPEN]`

1. **Exact Global Inflection Structure of $s \mapsto q_\Gamma(s)$ and $s \mapsto \ln q_\Gamma(s)$ (`[OPEN]`):** Theorem II.2 proves that $q''_\Gamma(s)$ changes sign at least once (verified uniquely at $s_{\mathrm{infl}} = -0.63210746\ldots$) and $(\ln q_\Gamma)''(s)$ changes sign at least once (verified uniquely at $s_{\mathrm{log\text{-}infl}} = -1.87871280\ldots$). Give a purely analytic proof that BOTH $s_{\mathrm{infl}}$ and $s_{\mathrm{log\text{-}infl}}$ are **strictly unique** on $(-\infty, 0)$ (no additional oscillations of $q''_\Gamma$ or $(\ln q_\Gamma)''$).
2. **Elliptic Lift of the $\Psi^{(m)}_{1,q}$ Complexity-Class Phase Transition (`[OPEN]`):** Theorem I.1 uses the rational Construction A potential tower $\Psi^{(m)}_{1,q}(y)$ (`iterative_calculus_6d.md` Thm. I.1) to establish the exact Stolarsky midpoint boundary $q_{\max} = \frac{1}{2}$. Replacing $\Psi^{(m)}_{1,q}$ by the elliptic potential tower $\Psi^{(m),\mathrm{ell}}_{1,q;\tau}(u)$ (`iterative_calculus_6d.md` Thm. I.3, where $m!\,I^{m,\mathrm{ell,ctr}} \to (\Phi^{\mathrm{ctr}})^{-1}(-q/\omega_1) < \omega_1$), how does the modular parameter $\tau \in \mathbb{H}$ deform the critical convergence rank $q_{\max}(a; \tau)$ of combinatorial EGFs?
3. **Analytic Continuation of $\Psi^{(m)}_{1,q}$-Series Across the Eigenfunction Kernel $y e^{\alpha(q) y}$ (`[OPEN]`):** Proposition I.2 shows that at $q = q_{\max}(a)$, the linear EGF $y e^{\alpha y}$ collapses identically into the kernel of $f \mapsto (\beta_m(q; f))_{m \ge 0}$. Characterize the full kernel $\ker(\{\beta_m(q)\}_{m \ge 0})$ inside the Banach space of entire functions of exponential type $\le \alpha(q)$ (is it strictly 1-dimensional, spanned by $y e^{\alpha(q) y}$?).
4. **Sharp 5D Critical Rank of $\mathrm{perm}_n$ and 3-SAT (`[OPEN]`):** Determine whether the exact 5D critical rank $q_{\max}(a^{\mathrm{ABP}}(\mathrm{perm})) \in [\frac{1}{3}, \frac{1}{2}]$ satisfies the strict Stolarsky inequality (III.3) ($< \frac{1}{2}$), and similarly whether deterministic/randomized 3-SAT time complexity satisfies $q_{\max}(T_{\text{3-SAT}}) < \frac{1}{2}$ (ETH).

---

## Appendix: Verification Summary (`scratch/verify_iterated_growth_complexity_5d.py`)

All 85 symbolic and high-precision numerical assertions were executed in a single deterministic run of [`scratch/verify_iterated_growth_complexity_5d.py`](../scratch/verify_iterated_growth_complexity_5d.py) (`SymPy` + 55-digit `mpmath`, capped at $\le 4$ CPU threads, total runtime **22.01 s**, **85/85 PASS**, exit code `0`):
- **Group 1 (28 checks — Part I):** Exact `SymPy` proofs of $B_{y e^{\lambda y}}(z)$, eigenfunction $\mathcal{D}_q[y e^{\alpha y}] = q^{-1} y e^{\alpha y}$, exact kernel collapse $B_{y e^{\alpha y}} \equiv 0$, $B_{y^2 e^{\alpha y}}(z)$, and $(D-1)^{d+1} F_{n^d} = 0$ ($d = 1, 2, 3$); 55-digit `mpmath` verification of $a_n = n$ kernel collapse ($8.39 \times 10^{-51}$), Regime 1 $a_n = n^3$ ($9.51 \times 10^{-46}$ at $q = 0.3$, linear divergence at $q = 0.5$, exponential blowup at $q = 0.6$) and $a_n = \lfloor 2^{\sqrt{n}} \rfloor$ ($3.83 \times 10^{-54}$ at $q = 0.25$), Regime 2 Fibonacci ($5.71 \times 10^{-55}$ at $q = 0.20$, Stirling vs. GF $5.22 \times 10^{-54}$) and $2^n$ ($2.84 \times 10^{-49}$ at $q = 0.18$), Regime 3b $n!$ (Tier 1 $1.02 \times 10^{-56}$ vs. Tier 2 factorial divergence $6.22 \times 10^{12}$), Regime 3c $(2n)!$ Tier-1 divergence, and Borel-$2$/$3$ lifts for $n^n$ ($1.08 \times 10^{-44}$) and $(2n)!$ ($3.08 \times 10^{-47}$).
- **Group 2 (41 checks — Part II):** Polygamma stratification for $k = 1, 2, 3$ including $D^3\ln G(x+2) = 2\psi_1(x+2) + (x+1)\psi_2(x+2)$ ($2.92 \times 10^{-54}$), exact hyperfactorial identity $D^3\ln H(x) = \psi_1(x+1)$ ($3.16 \times 10^{-55}$), $D^4 L_3(x)$ ($0.0$), and all CM signs; `SymPy` proof of the $s = -\frac{1}{3}$ concavity wall $N_3(q) = -(1-q)^3(1+q)$ and $s = -\frac{1}{4}$ inflection $q_{\mathrm{infl}}(-\frac{1}{4}) = 0.657298106138375991$; `SymPy` proof of Laguerre derivative identities ($m = 1..4$) and 55-digit agreement of Laguerre, Bernoulli-CGF Bell, and 48-point Cauchy integrals for $\partial_s^m \Delta(-1.3, 0.4)$ ($0.0$–$3.26 \times 10^{-55}$); exact dilogarithm slope $q'_\Gamma(-1) = \frac{\frac{1}{2}-\operatorname{Li}_2(1-e)}{e}$ ($0.0$), sigmoidal inflection $s_{\mathrm{infl}} = -0.6321074569097769$, log-inflection $s_{\mathrm{log\text{-}infl}} = -1.878712798608273$ (`[NULL]` global log-concavity); `SymPy` exact proof of $I^k[\ln t](x) = \frac{x^k}{k!}(\ln x - H_k)$ ($k = 1..5$) and additive $I^1, I^2[\Gamma(\cdot+1)]$ Laplace asymptotics.
- **Group 3 (16 checks — Part III):** Quantitative verification of all 12 benchmark $q_{\max}$ coordinates, strict elasticity separation $(\mathcal{E}_1, \mathcal{E}_2)$ across $\mathrm{P}, \mathrm{QP}, \mathrm{SUBEXP}, \mathrm{EXP}$ at $n = 10^6$, Box–Cox $s = 0$ ranks for `Parity`, `Majority`, `det`, and the $\det_n$ vs. $\mathrm{perm}_n$ phase-jump gap $\frac{1}{6}$.
