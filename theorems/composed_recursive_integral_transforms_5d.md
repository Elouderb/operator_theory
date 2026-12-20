# Composed Recursive Integral–Function Transforms on the 5D Master Space $\mathcal{M}_5$: Exact Fixed-Point Classification, Super-Exponential Picard Dynamics, Strip-2 Conjugation–Linearization, Commutator Rigidity, and Unconditional Transcendence

> *Direct foundations:* [`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md) ($W_n$, $\operatorname{Ei}$, Euler–Mascheroni $\gamma$, and Gompertz $\delta = e E_1(1)$), [`sr_plane_forcing_and_relativistic_s2_5d.md`](file:///D:/Math/operator_theory/theorems/sr_plane_forcing_and_relativistic_s2_5d.md) (relativistic $s = -2$ Lorentz $\operatorname{SO}^+(1,1)$ generator $\Phi_{-2,q}^{\mathrm{BC}}$ and Strip-2 scaling $M_{-2,q}^{\mathrm{BC}}$), [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) (5D Master Space $\mathcal{M}_5 = (s, u, r, a, b)$ and Strip-1/Strip-2 transcendence), and [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) (canonical Construction A $\Phi_{1,q}(x) = (1-q)x + q\ln x$ and Lambert $W_0$).  
> *Verification script:* [`verify_composed_recursive_integral_transforms_5d.py`](file:///D:/Math/operator_theory/scratch/verify_composed_recursive_integral_transforms_5d.py) (**8/8 checks PASSED, 0 FAILED in $301.74\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` symbolic derivations + 145-dps `mpmath` Chebyshev–Lobatto spectral Picard & quadrature certifications achieving $\ge 120$ exact certified decimal digits with residuals `0.0`–`2.20e-123`).

**Date:** 2026-12-20  
**Scope:** Develops a complete, self-contained mathematical theory of **composed recursive integral–function transformations**
$$\mathcal{T}_{\Phi, \Psi; c}[f](x) \;:=\; \Phi\!\left(c + \int_0^x \Psi\bigl(f(t)\bigr)\,dt\right)$$
and their infinite compositions $\Phi(\int \Psi(\Phi(\int \dots)))$ across four coupled fronts on Ethan Louderback's 5D Master Space $\mathcal{M}_5$:

1. **Front 1 — Exact Fixed-Point Classification, Factorial Convergence, & Basin Dichotomies of Canonical Towers (`[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]`):** Completely classifies the **Exponential–Integral Tower** $\mathcal{T}_{\exp;c}$ (exact fixed point $(e^{-c}-x)^{-1}$, sharp unweighted sup-norm contraction constant $L_\infty(\rho) = -W_0(-\rho e^c)$ for $\rho < e^{-c-1}$, Bielecki contraction & exact factorial bound $y(x)\frac{(-\ln(1-e^c x))^n}{n!}$ on the invariant dominated cone $\mathcal{K}_\rho$ for ALL $\rho < e^{-c}$, Bell-number EGF $f_3(x) = e^{e^x-1}$, AND a **Seed-Triggered Premature Blowup Obstruction** proving divergence at ANY $x_0 \in (0, e^{-c})$ for sufficiently large seeds!); the **Logarithmic–Integral Tower** $\mathcal{T}_{\log;c}$ ($\operatorname{Ei}(y) = \operatorname{Ei}(\ln c) + x$, global real-analyticity on $\mathbb{R}$, exact asymptotic $y(x) = \ln x + \ln\ln x + O(\frac{\ln\ln x}{\ln x})$, global unweighted sup-norm contraction on $[0,\infty)$ for $c \ge e$, exact $\gamma$ & Ramanujan–Soldner $\mu_{\mathrm{R}}$ bridges, plus the **Decay Logarithmic Tower** $\mathcal{T}_{\log}^{(-)}$ with blowup at $x_{\mathrm{blow}} = -E_1(1) = -e^{-1}\delta_{\mathrm{Gompertz}}$ and exact global integral $\int_{-E_1(1)}^\infty \frac{z(x)}{1+z(x)}\,dx = \delta_{\mathrm{Gompertz}}$!); the **Power/Radical $(\alpha,\beta)$ Blowup-vs-Global Trichotomy** via exact conjugation $v = f^\alpha$; and all three **Alternating 2-Step Towers** ($\mathcal{T}_{\exp}\circ\mathcal{T}_{\log}$ global blowup taming with entire closed form $e^{x+1+e^x}$ at $K_0=0$; $\mathcal{T}_{\sin}\circ\mathcal{T}_{\cos}$ Hamiltonian elliptic oscillations with $m = 1 - H_0^2/4$ and $\operatorname{sech} x$ separatrix; $\mathcal{T}_{\sinh}\circ\mathcal{T}_{\cosh}$ universal blowup with exact lemniscate Jacobi $\operatorname{sc}(\sqrt{2}x \mid \frac{1}{2})$ blowing up at **half the lemniscate constant $\varpi/2$** and golden-ratio elliptic $m = \frac{5+\sqrt{5}}{10}$ at $(0,0)$!).
2. **Front 2 — 5D Master Space $\Phi_{s,u,q}$-Conjugated & Unconjugated Recursive Integral Transforms (`[PROVED (unconditional)]` + `[NUMERICAL]`):** Proves the **Exact Conjugation–Linearization & Strip-2 Generation Law** $\mathcal{T}_{s,u,q;c}^{\circ n}[e_{s,u,q}](x) = M_{s,u,q}(a, \sum_{k=0}^{n-1} x^k/k!) \to M_{s,u,q}(a, e^x)$; and solves the genuinely nonlinear **unconjugated** transform $\widetilde{\mathcal{T}}_{s,u,q;c}[f](x) = \Phi_{s,u,q}^{-1}(c + \int_0^x f)$ in exact closed form across ALL key 5D slices: **$s = 1$ Construction A** (exact **Lambert-$W_0$** global closed form acting as a singular-perturbation blowup regularization of $\mathcal{T}_{\exp;c}$!), **$s = 0$** (power blowup), **$s = -1$** (logistic/Riccati blowup), **$s = -2, u = 0$** (relativistic $\operatorname{csch}$ / hyperbolic closed form), **$s = -2, u \neq 0$ Quartic Elliptic** (genuine Jacobi elliptic generator whose unconjugated ODE undergoes an **exact even-symmetry genus collapse $g = 1 \to 0$** across all three discriminant regimes $\Delta \lesseqqgtr 0$!), and **$s = -2, u > 0$ Cubic Elliptic** (breaking $y \mapsto -y$ symmetry to yield an **irreducible genus-1 Weierstrass $\sigma / \zeta_W / \wp$ closed form** and exact elliptic blowup time $x_*^{\mathrm{cub}}$!).
3. **Front 3 — Operator Commutativity Rigidity & Unconditional Transcendence (`[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` + `[NULL]` + `[OPEN]`):** Computes the exact commutator jet $[a_0^k x^{k+1}][\mathcal{T}_1, \mathcal{T}_2][a_0] = \frac{\Phi_1'(c_1)\Phi_2^{(k)}(c_2) - \Phi_2'(c_2)\Phi_1^{(k)}(c_1)}{(k+1)!}$, proving a complete **3-Class Commutativity Rigidity Theorem** (identity, zero-centered linear scaling, or odd-parity reflection); and proves **unconditional transcendence** across Construction A, relativistic $s = -2$, quartic $s = -2$, alternating elliptic towers, and the lemniscate blowup time $\varpi/2$ (via Hermite–Lindemann, Gelfond–Schneider, Six Exponentials + Lindemann–Weierstrass, Schneider 1937, and Nesterenko 1996), while delineating the exact algebraic-vs-transcendental phase boundaries and honest `[OPEN]` frontiers.
4. **Front 4 — 120-dps Certified Atlas (`[NUMERICAL]`):** Certifies 13 canonical fixed-point and blowup landmarks to $\ge 120$ exact decimal digits (`145`-dps working precision, all 8 verification modules passing with `0` failures).

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained analytical, differential, or Diophantine proof in this monograph relying strictly on elementary/complex analysis and explicitly `[CITED]` proved theorems. |
| **`[PROVED (conditional)]`** | Complete proof explicitly conditional on **Schanuel's Conjecture (SC)**. |
| **`[PROVED (computer-assisted)]`** | Proof incorporating exact `SymPy` symbolic identities verified in [`verify_composed_recursive_integral_transforms_5d.py`](file:///D:/Math/operator_theory/scratch/verify_composed_recursive_integral_transforms_5d.py). |
| **`[CITED]`** | Named proved external theorem (§0.2) or verified repository theorem cited explicitly. |
| **`[NUMERICAL]`** | Certified 145-dps `mpmath` evaluations ($\ge 120$ exact decimal digits); never substituted for a proof. |
| **`[NULL]`** | Proved obstruction, seed-triggered premature blowup, non-commutativity wall, or even-symmetry genus collapse. |
| **`[OPEN]`** | Open mathematical problem sharply delineated without overclaim (e.g. $y_{\log;e}(1) \notin \overline{\mathbb{Q}}$, $x_{\mathrm{blow}} = -E_1(1) \notin \overline{\mathbb{Q}}$, single-point $M_{-2,q}^{\mathrm{BC}}(a, e^x) \notin \overline{\mathbb{Q}}$ for $x \in \overline{\mathbb{Q}}^\times$). |

### 0.2 External Theorems Cited (`[CITED]`)

| Theorem | Statement | Provenance |
|---|---|---|
| **Hermite–Lindemann (1882)** | For every $\beta \in \overline{\mathbb{Q}}^\times$, $e^\beta \notin \overline{\mathbb{Q}}$ (equivalently $\ln\alpha \notin \overline{\mathbb{Q}}$ for $\alpha \in \overline{\mathbb{Q}}^\times \setminus \{1\}$). | `[CITED]` |
| **Lindemann–Weierstrass (1885)** | If $\beta_1, \dots, \beta_n \in \overline{\mathbb{Q}}$ are distinct, then $e^{\beta_1}, \dots, e^{\beta_n}$ are $\overline{\mathbb{Q}}$-linearly independent. | `[CITED]` |
| **Gelfond–Schneider (1934)** | For $\alpha \in \overline{\mathbb{Q}} \setminus \{0, 1\}$ and $\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$, $\alpha^\beta \notin \overline{\mathbb{Q}}$. | `[CITED]` |
| **Schneider (1937)** | If $g_2, g_3 \in \overline{\mathbb{Q}}$ ($g_2^3 - 27g_3^2 \neq 0$) and $\alpha \in \overline{\mathbb{Q}}^\times$ is not a pole of $\wp(z; g_2, g_3)$, then $\wp(\alpha; g_2, g_3) \notin \overline{\mathbb{Q}}$; moreover every nonzero period $\omega$ of $\wp$ is transcendental (in particular $\varpi = \sqrt{2} K(1/2) \notin \overline{\mathbb{Q}}$). | `[CITED]` |
| **Baker (1966)** | If $\ln\alpha_1, \dots, \ln\alpha_n$ ($\alpha_j \in \overline{\mathbb{Q}}^\times$) are $\mathbb{Q}$-linearly independent, then $1, \ln\alpha_1, \dots, \ln\alpha_n$ are $\overline{\mathbb{Q}}$-linearly independent. | `[CITED]` |
| **Six Exponentials (Lang / Ramachandra 1966)** | If $\{x_1, x_2\} \subset \mathbb{C}$ and $\{y_1, y_2, y_3\} \subset \mathbb{C}$ are each $\mathbb{Q}$-linearly independent, then at least one of $e^{x_i y_j}$ ($1 \le i \le 2, 1 \le j \le 3$) is transcendental. | `[CITED]` |
| **Nesterenko (1996)** | $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(1/4)) = 3$; in particular $\varpi = \frac{\Gamma(1/4)^2}{2\sqrt{2\pi}} \notin \overline{\mathbb{Q}}$. | `[CITED]` |

### 0.3 Master Theorem Index

| Part & Theorem | Headline Result | Verification (`8/8 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. I.1** | **Exponential–Integral Tower $\mathcal{T}_{\exp;c}$: Exact Blowup, Sharp $L_\infty = -W_0(-\rho e^c)$, Factorial Convergence $L(x)^n/n!$, Bell EGF $f_3$, & Seed-Triggered Premature Blowup** | Check `1.1` (`SymPy` + 145 dps, `fp_res = 9.21e-145`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **I · Thm. I.2** | **Logarithmic–Integral Tower $\mathcal{T}_{\log;c}$ ($\operatorname{Ei}$ Global Solution, $\gamma$ & $\mu_{\mathrm{R}}$) & Decay-Log Tower $\mathcal{T}_{\log}^{(-)}$ ($E_1$ Blowup $-\delta/e$ & Exact Gompertz Integral)** | Check `1.2` (145 dps, `err_gamma = 7.01e-146`, `err_gomp_seg = 0.0`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **I · Thm. I.3** | **Power/Radical Towers $\mathcal{T}_{\alpha,\beta;c}$: Exact $v = f^\alpha$ Conjugation & Sharp $(\alpha,\beta)$ Blowup-vs-Global Trichotomy** | Check `1.3` (`SymPy` + 145 dps, 6 regimes `max_err = 2.20e-145`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. I.4** | **Alternating 2-Step Towers ($\mathcal{T}_{\exp}\circ\mathcal{T}_{\log}$, $\mathcal{T}_{\sin}\circ\mathcal{T}_{\cos}$, $\mathcal{T}_{\sinh}\circ\mathcal{T}_{\cosh}$): First Integrals, Double-Factorial $(2n)!$ Convergence, & Lemniscate $\varpi/2$ Blowup** | Check `1.4` (`SymPy` + 145 dps, `err <= 4.51e-143`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **II · Thm. II.1** | **5D Conjugated Operator $\mathcal{T}_{s,u,q;c}$: Exact Conjugation–Linearization & Recursive-Integral Construction of Strip-2 $M_{s,u,q}(a, e^x)$** | Check `2.1` (145 dps, `err <= 3.60e-145`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **II · Thm. II.2** | **5D Unconjugated Operator $\widetilde{\mathcal{T}}_{s,u,q;c}$: Exact Lambert-$W_0$ ($s=1$), Logistic ($s=-1$), Relativistic $\operatorname{csch}$ ($s=-2$), Quartic Genus-0 Collapse, & Cubic Weierstrass Genus-1 Closed Forms** | Check `2.2` (`SymPy` + 145 dps, `err <= 2.91e-141`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **III · Thm. III.1** | **Exact Commutator Jet Formula & Complete 3-Class Commutativity Rigidity Theorem** | Check `3.1` (`SymPy` + 145 dps, `odd-comm = 0.0`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **III · Thm. III.2** | **Unconditional Transcendence of Fixed Points & Exact Algebraic-vs-Transcendental Phase Boundaries** | Check `3.2` (13 landmarks, $\ge 120$ exact digits) | `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` + `[OPEN]` |

---

## Part I — Front 1: Exact Fixed-Point Classification, Super-Exponential Convergence, & Basin Dichotomies of Canonical Towers

### 1.0 General Autonomous Differential Law

Let $I, J \subset \mathbb{R}$ be open intervals, let $\Phi : I \to J$ be a $C^1$-diffeomorphism, let $\Psi : J \to \mathbb{R}$ be continuous, and fix $c \in I$. On continuous functions $f : [0, R] \to J$ satisfying $c + \int_0^x \Psi(f(t))\,dt \in I$ for all $x \in [0, R]$, define the **recursive integral–function transform**
$$\mathcal{T}_{\Phi, \Psi; c}[f](x) \;:=\; \Phi\!\left(c + \int_0^x \Psi\bigl(f(t)\bigr)\,dt\right), \qquad f_{n+1} := \mathcal{T}_{\Phi, \Psi; c}[f_n]. \tag{1.1}$$

**Lemma I.0 (Autonomous Differential & Quadrature Law; `[PROVED (unconditional)]`).**
*A continuous function $y : [0, R] \to J$ is a fixed point of $\mathcal{T}_{\Phi, \Psi; c}$ if and only if $y \in C^1([0, R]; J)$ solves the autonomous initial-value problem*
$$\bigl(\Phi^{-1}\bigr)'\bigl(y(x)\bigr)\,y'(x) \;=\; \Psi\bigl(y(x)\bigr), \qquad y(0) \;=\; y_0 \;:=\; \Phi(c). \tag{1.2}$$
*Whenever $\Psi(w) \neq 0$ along the trajectory, $y(x)$ is determined uniquely by the implicit quadrature*
$$\int_{y_0}^{y(x)} \frac{(\Phi^{-1})'(w)}{\Psi(w)}\,dw \;=\; x. \tag{1.3}$$

*Proof.* Since $y(x) = \Phi(c + \int_0^x \Psi(y(t))\,dt)$ and $\Phi$ is a $C^1$-diffeomorphism, $\Phi^{-1}(y(x)) = c + \int_0^x \Psi(y(t))\,dt$ is $C^1$ with initial value $\Phi^{-1}(y(0)) = c$; differentiating gives (1.2), and separating variables gives (1.3). Conversely, integrating (1.2) from $0$ to $x$ and applying $\Phi$ recovers $y = \mathcal{T}_{\Phi, \Psi; c}[y]$. $\blacksquare$

---

### 1.1 Theorem I.1 — The Exponential–Integral Tower $\mathcal{T}_{\exp; c}$

Set $\Phi(z) = e^z$, $\Psi(w) = w$, $c \in \mathbb{R}$, so $\mathcal{T}_{\exp; c}[f](x) := \exp\!\bigl(c + \int_0^x f(t)\,dt\bigr)$.

**Theorem I.1 (Exponential–Integral Tower: Exact Blowup, Sharp Contraction, Super-Exponential Factorial Convergence, Bell EGF, & Seed-Triggered Premature Blowup; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]`, Check `1.1`).**

1. **Exact Unique Fixed Point & Finite-Time Blowup (`[PROVED (unconditional)]`):**
   *The unique fixed point of $\mathcal{T}_{\exp; c}$ is*
   $$\boxed{\;y_{\exp; c}(x) \;=\; \frac{1}{e^{-c} - x} \;=\; \frac{e^c}{1 - e^c x}, \qquad x \in [0, x_*), \qquad x_* \;:=\; e^{-c},\;} \tag{1.4}$$
   *which has a simple pole at $x_* = e^{-c}$. For every $x \ge e^{-c}$, the iterates from $f_0 \equiv 0$ diverge monotonically: $\lim_{n \to \infty} f_n(x) = +\infty$.*

2. **Sharp Unweighted Sup-Norm Contraction ($\rho < e^{-c-1}$) vs. Global-up-to-Blowup Bielecki Contraction ($\rho < e^{-c}$) (`[PROVED (unconditional)]`):**
   - *Unweighted sup-norm:* A closed ball $B_M := \{f \in C([0, \rho]) : 0 \le f \le M\}$ is $\mathcal{T}_{\exp; c}$-invariant iff $e^{c + \rho M} \le M$, which is solvable iff $\rho \le e^{-c-1}$. For every $\rho \in (0, e^{-c-1})$, the minimal invariant radius $M_-(\rho) := -\frac{1}{\rho}W_0(-\rho e^c) \in (e^c, e^{c+1})$ makes $\mathcal{T}_{\exp; c} : B_{M_-(\rho)} \to B_{M_-(\rho)}$ an unweighted $\|\cdot\|_\infty$-Banach contraction with **sharp contraction constant**
     $$\boxed{\;L_\infty(\rho) \;=\; \rho M_-(\rho) \;=\; -W_0\!\bigl(-\rho e^c\bigr) \;\in\; (0, 1).\;} \tag{1.5}$$
   - *All the way to blowup ($\rho < e^{-c}$):* For **every** $\rho \in (0, e^{-c})$, the pointwise-dominated cone
     $$\mathcal{K}_\rho \;:=\; \left\{f \in C([0, \rho]) \;:\; 0 \le f(x) \le y_{\exp; c}(x) = \frac{1}{e^{-c} - x} \;\forall x \in [0, \rho]\right\} \tag{1.6}$$
     is closed, convex, and **$\mathcal{T}_{\exp; c}$-invariant**. Equipped with the Bielecki norm $\|f\|_\lambda := \sup_{x \in [0, \rho]} e^{-\lambda x}|f(x)|$ for any $\lambda > M_\rho := \frac{1}{e^{-c} - \rho}$, $\mathcal{T}_{\exp; c} : \mathcal{K}_\rho \to \mathcal{K}_\rho$ is a Banach contraction with constant $M_\rho / \lambda < 1$.

3. **Exact Super-Exponential Factorial Error Law, Bell-Number EGF, & Sharp Leading Taylor Discrepancy (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`):**
   *Starting from $f_0 \equiv 0$, every finite iterate $f_n = \mathcal{T}_{\exp; c}^{\circ n}[0]$ is an entire function satisfying $0 = f_0 \le f_1 \le f_2 \le \dots \le y_{\exp; c}$ on $[0, e^{-c})$, with the **exact pointwise factorial error bound***
   $$\boxed{\;0 \;\le\; y_{\exp; c}(x) - f_n(x) \;\le\; y_{\exp; c}(x)\,\frac{L(x)^n}{n!} \;=\; \frac{1}{e^{-c} - x}\,\frac{\bigl(-\ln(1 - e^c x)\bigr)^n}{n!} \qquad \forall x \in [0, e^{-c}),\; \forall n \ge 0,\;} \tag{1.7}$$
   *which is **asymptotically exact at $x = 0$ for every $n \ge 0$**:*
   $$y_{\exp; c}(x) - f_n(x) \;=\; e^{(n+1)c}\,\frac{x^n}{n!} + O(x^{n+1}) \qquad (f_0 \equiv 0), \qquad y_{\exp; c}(x) - f_n^{[1]}(x) \;=\; (e^c - 1)\,e^{n c}\,\frac{x^n}{n!} + O(x^{n+1}) \qquad (f_0 \equiv 1,\; c \neq 0). \tag{1.8}$$
   *At $c = 0$, $f_0 \equiv 0$ yields $f_1(x) = 1$, $f_2(x) = e^x$, and **$f_3(x) = e^{e^x - 1} = \sum_{k=0}^\infty B_k \frac{x^k}{k!}$** (the exact exponential generating function of the Bell numbers $1, 1, 2, 5, 15, 52, 203, \dots$), while $f_0 \equiv 1$ is the 1-step shift $f_n^{[1]} = f_{n+1}^{[0]}$.*

4. **Seed-Triggered Premature Blowup Obstruction (`[PROVED (unconditional)]` + `[NULL]`):**
   *Banach convergence on $[0, \rho]$ ($\rho < e^{-c}$) does **NOT** hold for arbitrary seeds $f_0 \in C([0, \rho])$: for EVERY $x_0 \in (0, e^{-c})$ strictly before the fixed-point pole $x_* = e^{-c}$, there exists an explicit threshold $M_*(x_0, c)$ such that starting from $f_0 \equiv M \ge M_*(x_0, c)$ causes **super-exponential divergence $f_n(x_0) \to +\infty$** even though $y_{\exp; c}(x_0)$ is finite!*

*Proof.*
(1) By Lemma I.0, $\frac{y'}{y} = y \implies y' = y^2$ with $y(0) = e^c$, giving $y(x) = (e^{-c} - x)^{-1}$. Since $f_n$ is nondecreasing in $x$ and $f_n(x') \to (e^{-c} - x')^{-1}$ for every $x' < e^{-c}$, any $x \ge e^{-c}$ satisfies $\liminf_{n \to \infty} f_n(x) \ge (e^{-c} - x')^{-1}$ for all $x' < e^{-c}$, forcing $f_n(x) \to +\infty$.
(2) Maximizing $\frac{\ln M - c}{M}$ gives $M = e^{c+1}$ and $\rho_{\max} = e^{-c-1}$; for $\rho < e^{-c-1}$, $M_-(\rho) = -\frac{1}{\rho}W_0(-\rho e^c)$ solves $e^{c + \rho M_-} = M_-$, and the Mean Value Theorem on $e^z$ gives $|\mathcal{T}[f](x) - \mathcal{T}[g](x)| \le e^{c + \rho M_-}\int_0^x |f - g| \le \rho M_- \|f - g\|_\infty = -W_0(-\rho e^c)\|f - g\|_\infty$. For $\rho < e^{-c}$ and $f \in \mathcal{K}_\rho$, $c + \int_0^x f \le c + \int_0^x \frac{dt}{e^{-c}-t} = -\ln(e^{-c}-x) = \ln y_{\exp;c}(x)$, so $\mathcal{T}_{\exp;c}[f] \in \mathcal{K}_\rho$; by MVT, $|\mathcal{T}[f](x) - \mathcal{T}[g](x)| \le y_{\exp;c}(x)\int_0^x |f - g| \le M_\rho \int_0^x e^{\lambda t}\,dt\,\|f - g\|_\lambda \le \frac{M_\rho}{\lambda}e^{\lambda x}\|f - g\|_\lambda$.
(3) Put $E_n(x) := y_{\exp;c}(x) - f_n(x) \ge 0$ and $L(x) := \int_0^x y_{\exp;c}(t)\,dt = -\ln(1 - e^c x)$, so $dL = y_{\exp;c}(t)\,dt$. Since $1 - e^{-u} \le u$ for $u \ge 0$,
$$0 \;\le\; E_n(x) \;=\; y_{\exp;c}(x)\!\left(1 - \exp\!\left(-\int_0^x E_{n-1}(t)\,dt\right)\right) \;\le\; y_{\exp;c}(x)\int_0^x E_{n-1}(t)\,dt.$$
Base case $n = 0$: $E_0(x) = y_{\exp;c}(x) = y_{\exp;c}(x)\frac{L(x)^0}{0!}$. Inductive step: $E_n(x) \le y_{\exp;c}(x)\int_0^x y_{\exp;c}(t)\frac{L(t)^{n-1}}{(n-1)!}\,dt = y_{\exp;c}(x)\int_0^{L(x)} \frac{u^{n-1}}{(n-1)!}\,du = y_{\exp;c}(x)\frac{L(x)^n}{n!}$, proving (1.7). Expanding $1 - e^{-u} = u + O(u^2)$ inductively yields (1.8).
(4) Fix $x_0 \in (0, e^{-c})$. Define $a_0 := x_0/2$, $\varepsilon_n := \frac{x_0}{4}2^{-n}$, $a_{n+1} := a_n + \varepsilon_n < x_0$ (since $\sum_{n \ge 0}\varepsilon_n = x_0/2$). Choose $M > 0$ large enough that $u_0 := \varepsilon_0 M = \frac{x_0 M}{4} \ge \max(10,\; 2|c| + 4)$ and $e^{c + u_0} \ge 4 M$. Assume inductively that $f_n \ge K_n$ on $[a_n, x_0]$ with $u_n := \varepsilon_n K_n \ge u_0$ (and $f_n \ge 0$ on $[0, x_0]$). Then on $[a_{n+1}, x_0]$, $f_{n+1}(x) \ge \exp(c + \int_{a_n}^{a_{n+1}} K_n\,dt) = \exp(c + u_n) =: K_{n+1}$. Since $u_n \ge 10$ and $u_n \ge 2|c| + 4$, $K_{n+1} = e^{c + u_n} \ge e^{u_n/2} \cdot e^2 > 4 K_n$ and $u_{n+1} = \frac{\varepsilon_n}{2} K_{n+1} = \frac{u_n}{2}\frac{e^{c + u_n}}{K_n} \ge 2 u_n$, closing the induction and forcing $f_n(x_0) \ge K_n \ge 4^n M \to +\infty$. $\blacksquare$

---

### 1.2 Theorem I.2 — The Logarithmic–Integral Tower $\mathcal{T}_{\log; c}$, Euler–Mascheroni $\gamma$, & the Decay-Log Gompertz $\delta$ Bridge

Set $\mathcal{T}_{\log; c}[f](x) := \ln\!\bigl(c + \int_0^x f(t)\,dt\bigr)$ ($c > 1$) and define the companion **decay logarithmic–integral tower** $\mathcal{T}_{\log; c}^{(-)}[f](x) := -\ln\!\bigl(c + \int_0^x f(t)\,dt\bigr)$ ($c \in (0, 1)$, canonically $c = e^{-1}$).

**Theorem I.2 (Logarithmic–Integral Tower: Global $\operatorname{Ei}$-Solution, Global Contraction, $\gamma$/Ramanujan–Soldner Bridge, & Gompertz $\delta$ Decay Tower; `[PROVED (unconditional)]` + `[NUMERICAL]`, Check `1.2`).**

1. **Exact Global Fixed Point & Asymptotic Growth (`[PROVED (unconditional)]`):**
   *For every $c > 1$, the unique fixed point of $\mathcal{T}_{\log; c}$ solves $y' = y e^{-y}$, $y(0) = \ln c > 0$, with exact implicit closed form*
   $$\boxed{\;\operatorname{Ei}\bigl(y_{\log; c}(x)\bigr) \;=\; \operatorname{Ei}(\ln c) + x \qquad \Longleftrightarrow \qquad y_{\log; c}(x) \;=\; \operatorname{Ei}^{-1}\!\bigl(\operatorname{Ei}(\ln c) + x\bigr),\;} \tag{1.9}$$
   *where $\operatorname{Ei}(u) = \gamma + \ln|u| + \sum_{k=1}^\infty \frac{u^k}{k\cdot k!}$ is a $C^\omega$-diffeomorphism $(0, \infty) \xrightarrow{\sim} \mathbb{R}$. Hence $y_{\log; c}$ is **globally real-analytic and strictly positive on ALL of $(-\infty, +\infty)$ with ZERO blowup**, strictly concave for $y > 1$ ($y'' = y(1-y)e^{-2y} < 0$), and satisfies the exact strictly sub-algebraic ($o(x^\varepsilon)$ $\forall \varepsilon > 0$) logarithmic-plus-iterated-logarithmic asymptotic expansion*
   $$y_{\log; c}(x) \;=\; \ln x + \ln\ln x + \frac{\ln\ln x - 1}{\ln x} + O\!\left(\frac{(\ln\ln x)^2}{(\ln x)^2}\right) \quad (x \to +\infty), \qquad y_{\log; c}(x) \;\sim\; e^{-\gamma + \operatorname{Ei}(\ln c) + x} \quad (x \to -\infty). \tag{1.10}$$
   *(Precision note: $y_{\log; c}(x)/\ln x \to 1^+$ as $x \to +\infty$, so the growth is strictly sub-algebraic and logarithmically dominated $O(\ln x)$, not $o(\ln x)$.)*

2. **Global Unweighted Contraction ($c \ge e$) & Super-Exponential Factorial Error Bound (`[PROVED (unconditional)]`):**
   *For every $c > 1$ and $R > 0$, $\mathcal{T}_{\log; c}$ maps $\mathcal{C}_+ := \{f \in C([0, R]) : f \ge \ln c\}$ into itself with*
   $$\bigl|\mathcal{T}_{\log; c}[f](x) - \mathcal{T}_{\log; c}[g](x)\bigr| \;\le\; \frac{1}{c + x\ln c}\int_0^x |f(t) - g(t)|\,dt \;\le\; \frac{R}{c + R\ln c}\,\|f - g\|_\infty. \tag{1.11}$$
   - *If $c \ge e$ ($\ln c \ge 1$): $\frac{R}{c + R\ln c} < \frac{1}{\ln c} \le 1$ for **EVERY $R > 0$** — $\mathcal{T}_{\log; c}$ is a **global unweighted $\|\cdot\|_\infty$-Banach contraction** on every compact $[0, R]$ (and on $C_b([0, \infty)) \cap \{f \ge \ln c\}$ when $c > e$)!*
   - *If $1 < c < e$: unweighted contraction holds for $R < \frac{c}{1 - \ln c}$, and Bielecki contraction ($\lambda > 1/c$) holds for ALL $R > 0$.*
   - *For **every** $c > 1$, **every** $x \ge 0$, and **every** seed $f_0 \ge \ln c$ (or $f_0 \ge 0$ after step 1), the iterates satisfy the **exact global factorial bound***
     $$\boxed{\;\bigl|f_n(x) - y_{\log; c}(x)\bigr| \;\le\; \|f_0 - y_{\log; c}\|_{L^\infty[0, x]}\,\frac{h_c(x)^n}{n!}, \qquad h_c(x) \;:=\; \frac{1}{\ln c}\ln\!\left(1 + \frac{x\ln c}{c}\right).\;} \tag{1.12}$$

3. **Exact Bridges to Euler–Mascheroni $\gamma$, Ramanujan–Soldner $\mu_{\mathrm{R}}$, & Gompertz $\delta = e E_1(1)$ (`[PROVED (unconditional)]` + `[NUMERICAL]` to 146 dps):**
   - *Euler–Mascheroni $\gamma$ and Ramanujan–Soldner $\mu_{\mathrm{R}}$:* At $c = e$ ($y_{\log;e}(0) = 1$),
     $$\gamma \;=\; \operatorname{Ei}\bigl(y_{\log; e}(x)\bigr) - x - \sum_{k=1}^\infty \frac{1}{k\cdot k!} \quad (\forall x \in \mathbb{R}), \qquad y_{\log; e}\!\bigl(-\operatorname{Ei}(1)\bigr) \;=\; \ln\mu_{\mathrm{R}} \quad \bigl(\operatorname{li}(\mu_{\mathrm{R}}) = 0\bigr). \tag{1.13}$$
   - *Gompertz $\delta$ via the Decay Logarithmic Tower $\mathcal{T}_{\log; e^{-1}}^{(-)}$:* The fixed point $z(x) = -\ln\bigl(e^{-1} + \int_0^x z(t)\,dt\bigr)$ solves $E_1(z(x)) = E_1(1) + x$, exists globally on $(-E_1(1), +\infty)$, is strictly decreasing to $0^+$ as $x \to +\infty$, and satisfies the three exact constant identities
     $$\boxed{\;x_{\mathrm{blow}} \;=\; -E_1(1) \;=\; -\frac{\delta_{\mathrm{Gompertz}}}{e}, \qquad \int_0^\infty z(x)\,dx \;=\; 1 - e^{-1}, \qquad \int_{-E_1(1)}^\infty \frac{z(x)}{1 + z(x)}\,dx \;=\; \delta_{\mathrm{Gompertz}}.\;} \tag{1.14}$$

*Proof.*
(1) By Lemma I.0, $e^y y' = y \implies \int_{\ln c}^y \frac{e^w}{w}\,dw = x$, giving (1.9). Inverting the standard asymptotic $\operatorname{Ei}(u) = \frac{e^u}{u}(1 + u^{-1} + O(u^{-2}))$ yields (1.10); as $u \to 0^+$, $\operatorname{Ei}(u) = \ln u + \gamma + O(u)$, giving the $x \to -\infty$ decay.
(2) For $f, g \ge \ln c$, $c + \int_0^x f \ge c + x\ln c$, so MVT on $\ln$ yields (1.11). Since $h_c'(t) = \frac{1}{c + t\ln c} \ge \frac{1}{c + x\ln c}$ for $t \in [0, x]$, $|f_n(x) - y(x)| \le \int_0^x h_c'(t)|f_{n-1}(t) - y(t)|\,dt$, and induction gives (1.12).
(3) (1.13) is immediate from $\operatorname{Ei}(1) = \gamma + \sum_{k \ge 1} \frac{1}{k\cdot k!}$ and $\operatorname{li}(e^u) = \operatorname{Ei}(u)$. For (1.14), $e^{-z} = e^{-1} + \int_0^x z$ gives $-e^{-z} z' = z \implies \int_{z(x)}^1 \frac{e^{-w}}{w}\,dw = x \iff E_1(z(x)) = E_1(1) + x$. As $x \to -E_1(1)^+$, $E_1(z) \to 0^+ \implies z \to +\infty$. Letting $x \to +\infty$ gives $z \to 0^+$, hence $\int_0^\infty z = 1 - e^{-1}$. Substituting $dx = -\frac{e^{-z}}{z}\,dz$ yields $\int_{-E_1(1)}^\infty \frac{z(x)}{1 + z(x)}\,dx = \int_0^\infty \frac{e^{-w}}{1 + w}\,dw = e E_1(1) = \delta_{\mathrm{Gompertz}}$. $\blacksquare$

---

### 1.3 Theorem I.3 — Power/Radical Towers & Exact $(\alpha, \beta)$ Blowup-vs-Global Trichotomy

Set $\mathcal{T}_{\alpha, \beta; c}[f](x) := \bigl(c + \int_0^x f(t)^\alpha\,dt\bigr)^\beta$ with $c > 0$, $\alpha > 0$, $\beta > 0$.

**Theorem I.3 (Exact $v = f^\alpha$ Conjugation & Sharp $(\alpha, \beta)$ Trichotomy; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `1.3`).**
*Under the bijection $v(x) := f(x)^\alpha$, $\mathcal{T}_{\alpha, \beta; c}$ is **exact-conjugate** to the single-parameter tower $\widehat{\mathcal{T}}_{\gamma; c}[v](x) := \bigl(c + \int_0^x v(t)\,dt\bigr)^\gamma$ with **universal exponent product $\gamma := \alpha\beta > 0$**. Consequently, the unique fixed point $y_{\alpha, \beta; c}$ obeys the sharp three-regime trichotomy:*

| Regime | Condition | Exact Closed-Form Fixed Point $y_{\alpha, \beta; c}(x)$ | Domain & Global Behavior | Picard Convergence ($f_0 \ge 0$) |
|---|---|---|---|---|
| **I (Supercritical Blowup)** | $\alpha\beta > 1$ | $\Bigl(c^{1 - \alpha\beta} - (\alpha\beta - 1)x\Bigr)^{-\frac{\beta}{\alpha\beta - 1}}$ | Finite-time blowup at $x_* = \dfrac{c^{1 - \alpha\beta}}{\alpha\beta - 1}$ | Bielecki contraction on $\mathcal{K}_\rho = \{0 \le f \le y\}$ for all $\rho < x_*$ |
| **II (Critical Exponential)** | $\alpha\beta = 1$ | $c^{1/\alpha}\,e^{x/\alpha} = c^\beta\,e^{\beta x}$ | Globally entire on $\mathbb{R}$, exact exponential growth | Exact linear in $v$: $f_n^{[0]}(x) = \bigl(c\sum_{k=0}^{n-1}\frac{x^k}{k!}\bigr)^{1/\alpha}$, global for all $f_0 \ge 0$ |
| **III (Subcritical Global Algebraic)** | $0 < \alpha\beta < 1$ | $\Bigl(c^{1 - \alpha\beta} + (1 - \alpha\beta)x\Bigr)^{\frac{\beta}{1 - \alpha\beta}}$ | Global on $\bigl(-\frac{c^{1-\alpha\beta}}{1-\alpha\beta}, \infty\bigr)$, algebraic $O(x^{\beta/(1-\alpha\beta)})$ | Global factorial bound $|v_n - v_*| \le \|v_0 - v_*\|_\infty \frac{(\gamma c^{\gamma-1}x)^n}{n!}$ for **ALL** $f_0 \ge 0$ |

*(Notable special case: the square-root tower $\alpha = 1, \beta = \frac{1}{2}$ has the **exact linear fixed point** $y_{1, 1/2; c}(x) = \sqrt{c} + \frac{x}{2}$!)*

*Proof.* Raising $\mathcal{T}_{\alpha,\beta;c}[f]$ to the power $\alpha$ gives $v_{n+1}(x) = (c + \int_0^x v_n(t)\,dt)^\gamma$. By Lemma I.0, $\frac{1}{\gamma}v_*^{1/\gamma - 1} v_*' = v_* \iff v_*^{1/\gamma - 2} v_*' = \gamma$, which integrates to the three closed forms according to whether $1/\gamma - 1 = \frac{1-\gamma}{\gamma}$ is negative, zero, or positive; taking $y = v_*^{1/\alpha}$ yields the table. For $\gamma = 1$, $\widehat{\mathcal{T}}_{1;c}[v] = c + \int_0^x v$ is linear Volterra. For $0 < \gamma < 1$, $\Phi(z) = z^\gamma$ has $0 < \Phi'(z) = \gamma z^{\gamma-1} \le \gamma c^{\gamma-1}$ on $z \ge c$, giving global factorial convergence for all $v_0 \ge 0$. For $\gamma > 1$, $\widehat{\mathcal{T}}_{\gamma;c}$ preserves $\{0 \le v \le v_*\}$ on $[0, \rho]$ ($\rho < x_*$) with Lipschitz kernel bounded by $\gamma v_*(\rho)^{1 - 1/\gamma}$, giving Bielecki contraction on $\mathcal{K}_\rho$. $\blacksquare$

---

### 1.4 Theorem I.4 — Alternating 2-Step Towers ($\mathcal{T}_{\exp}\circ\mathcal{T}_{\log}$, $\mathcal{T}_{\sin}\circ\mathcal{T}_{\cos}$, & $\mathcal{T}_{\sinh}\circ\mathcal{T}_{\cosh}$)

**Theorem I.4 (Alternating 2-Step Towers: Exact First Integrals, Double-Factorial $(2n)!$ Convergence, Blowup Taming, & Elliptic/Lemniscate Closed Forms; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `1.4`).**

1. **Alternating Exp–Log Tower $\mathcal{A}_{\exp,\log; c_1, c_2}[y](x) := \exp\!\bigl(c_1 + \int_0^x \ln(c_2 + \int_0^t y(s)\,ds)\,dt\bigr)$ ($c_2 > 0$):**
   *Setting $z(x) := \ln(c_2 + \int_0^x y)$, the fixed point satisfies the exact 2D autonomous system, exact conservation law, and exact quadrature:*
   $$\boxed{\;y' = y z, \quad z' = y e^{-z}, \qquad y(x) - \bigl(z(x) - 1\bigr)e^{z(x)} \equiv K_0 := e^{c_1} - c_2(\ln c_2 - 1), \qquad \int_{\ln c_2}^{z(x)} \frac{dw}{K_0 e^{-w} + w - 1} = x.\;} \tag{1.15}$$
   - **Global Blowup Taming:** *Alternating with $\mathcal{T}_{\log}$ **completely destroys** the finite-time blowup of $\mathcal{T}_{\exp}$: since $z' = z - 1 + K_0 e^{-z}$ grows at most linearly in $z$, $(y, z)$ exists **globally on all of $[0, \infty)$** for EVERY $(c_1, c_2) \in \mathbb{R} \times (0, \infty)$, with double-exponential growth $z(x) \sim C e^x$, $y(x) \sim C e^{x + C e^x}$.*
   - **Exact Elementary Entire Curve ($K_0 = 0$, e.g. $c_1 = 2, c_2 = e^2$):**
     $$\boxed{\;z(x) \;=\; 1 + (\ln c_2 - 1)e^x, \qquad y(x) \;=\; (\ln c_2 - 1)\,\exp\!\bigl(x + 1 + (\ln c_2 - 1)e^x\bigr) \quad \bigl(y(x) = e^{x + 1 + e^x}\text{ at }c_1=2, c_2=e^2\bigr).\;} \tag{1.16}$$
   - **Double-Factorial Convergence:** *On every $[0, R]$, $\mathcal{A}_{\exp,\log}$ preserves $\mathcal{K}_R = \{0 \le f \le y\}$ with $|f_n(x) - y(x)| \le \|f_0 - y\|_{L^\infty[0,x]} \frac{(y(R)/c_2)^n x^{2n}}{(2n)!}$.*

2. **Alternating Sin–Cos Tower $\mathcal{A}_{\sin,\cos; c_1, c_2}[y](x) := \sin\!\bigl(c_1 + \int_0^x \cos(c_2 + \int_0^t y(s)\,ds)\,dt\bigr)$:**
   *Setting $u(x) := c_1 + \int_0^x \cos v$, $v(x) := c_2 + \int_0^x \sin u$ ($y = \sin u$, $z = \cos v$), the fixed point is a **globally bounded canonical Hamiltonian system** on $\mathbb{R}$ with exact Hamiltonian and elliptic modulus*
   $$\boxed{\;u' = \cos v, \quad v' = \sin u, \qquad H_{\mathrm{trig}}(u, v) := \cos u + \sin v \equiv H_0 := \cos c_1 + \sin c_2, \qquad m(H_0) = 1 - \frac{H_0^2}{4}.\;} \tag{1.17}$$
   *For **EVERY** seed $f_0 \in C([0, R])$ and **EVERY** $R > 0$ (no cone restriction!), $\mathcal{A}_{\sin,\cos}$ converges globally at the exact double-factorial rate $|f_n(x) - y(x)| \le \|f_0 - y\|_{L^\infty[0, x]} \frac{x^{2n}}{(2n)!}$ (unweighted sup-norm contraction iff $R < \sqrt{2}$). Moreover:*
   - *Separatrix ($H_0 = 0$, e.g. $c_1 = \frac{\pi}{2}, c_2 = 0$):* $\boxed{\;y(x) = z(x) = \operatorname{sech} x,\quad v(x) = \operatorname{gd}(x),\quad R_{\mathbb{C}} = \frac{\pi}{2}.\;} \tag{1.18}$
   - *Canonical Origin ($H_0 = 1$, $c_1 = c_2 = 0$, modulus $m = \frac{3}{4}$):*
     $$\boxed{\;y(x) \;=\; \frac{2\,\operatorname{sn}\!\bigl(x \mid \tfrac{3}{4}\bigr)\,\operatorname{dn}\!\bigl(x \mid \tfrac{3}{4}\bigr)}{2 - \operatorname{sn}^2\!\bigl(x \mid \tfrac{3}{4}\bigr)}, \qquad z(x) \;=\; \frac{2\,\operatorname{cn}\!\bigl(x \mid \tfrac{3}{4}\bigr)}{2 - \operatorname{sn}^2\!\bigl(x \mid \tfrac{3}{4}\bigr)}, \qquad T = 4K\!\left(\tfrac{3}{4}\right),\;} \tag{1.19}$$
     *with exact nearest complex poles at $z_* = \pm F\!\bigl(\arcsin\sqrt{2/3} \mid \frac{3}{4}\bigr) \pm i K(\frac{1}{4})$ (where $\operatorname{sn}^2(z_* \mid \frac{3}{4}) = 2$).*

3. **Alternating Sinh–Cosh Tower $\mathcal{A}_{\sinh,\cosh; c_1, c_2}[y](x) := \sinh\!\bigl(c_1 + \int_0^x \cosh(c_2 + \int_0^t y(s)\,ds)\,dt\bigr)$:**
   *Setting $u := c_1 + \int_0^x \cosh v$, $v := c_2 + \int_0^x \sinh u$ ($y = \sinh u$, $z = \cosh v$), the fixed point is a canonical Hamiltonian system with exact first integral*
   $$\boxed{\;u' = \cosh v, \quad v' = \sinh u, \qquad H_{\mathrm{hyp}}(u, v) := \cosh u - \sinh v \equiv H_0 := \cosh c_1 - \sinh c_2.\;} \tag{1.20}$$
   *Writing $w := \sinh v$ gives $(w')^2 = (1 + w^2)((H_0 + w)^2 - 1) \sim w^4$, forcing **universal finite-time blowup** $x_*(c_1, c_2) < \infty$ (with Bielecki contraction and $O(C_\rho^n x^{2n}/(2n)!)$ convergence on $\mathcal{K}_\rho$ for all $\rho < x_*$):*
   - **Exact Lemniscate Blowup ($H_0 = 0$, e.g. $c_1 = 0, c_2 = \operatorname{arsinh} 1$):** $(w')^2 = w^4 - 1$ yields
     $$\boxed{\;y(x) = \operatorname{sc}\!\bigl(\sqrt{2}\,x \mid \tfrac{1}{2}\bigr), \qquad z(x) = \sqrt{2}\,\operatorname{dc}\!\bigl(\sqrt{2}\,x \mid \tfrac{1}{2}\bigr), \qquad x_* = \frac{K(1/2)}{\sqrt{2}} = \frac{\Gamma(1/4)^2}{4\sqrt{2\pi}} = \frac{\varpi}{2}!\;} \tag{1.21}$$
   - **Exact Golden-Ratio Elliptic Blowup ($H_0 = 1$, $c_1 = c_2 = 0$):** $(w')^2 = w(w+2)(1+w^2)$ gives modulus $m_* = \frac{5+\sqrt{5}}{10}$,
     $$\boxed{\;w(x) = \frac{2\bigl(1 - \operatorname{cn}(5^{1/4}x \mid m_*)\bigr)}{(\sqrt{5}-1) + (\sqrt{5}+1)\operatorname{cn}(5^{1/4}x \mid m_*)}, \quad y(x) = \sqrt{w(w+2)}, \quad x_*(0,0) = 5^{-1/4}F\!\left(\arccos\!\frac{1-\sqrt{5}}{1+\sqrt{5}} \;\middle|\; m_*\right).\;} \tag{1.22}$$

*Proof.*
(1) Differentiating $y = \exp(c_1 + \int_0^x z)$ and $z = \ln(c_2 + \int_0^x y)$ yields $y' = y z, z' = y e^{-z}$, whence $\frac{d}{dx}(y - (z-1)e^z) = yz - z e^z(y e^{-z}) \equiv 0$. Substituting $y = K_0 + (z-1)e^z$ into $z' = y e^{-z}$ gives (1.15) and immediately (1.16) at $K_0 = 0$. Since $z' = z - 1 + K_0 e^{-z} \le z + |K_0|e^{-z_0}$ on $z \ge z_0$, Gronwall excludes finite-time blowup. Double integration of $|\mathcal{T}_{\exp}[\mathcal{T}_{\log}[f]] - \mathcal{T}_{\exp}[\mathcal{T}_{\log}[g]]| \le \frac{y(R)}{c_2}\int_0^x (x-s)|f-g|$ gives the $(2n)!$ bound by induction.
(2) Differentiating $u, v$ gives $u' = \cos v = \partial_v H_{\mathrm{trig}}$, $v' = \sin u = -\partial_u H_{\mathrm{trig}}$. For $w = \sin v$, $(w')^2 = (1 - w^2)(1 - (H_0 - w)^2)$ has roots $\{-1, H_0 - 1, 1, H_0 + 1\}$ with cross-ratio $m(H_0) = \frac{(2-H_0)(2+H_0)}{4} = 1 - H_0^2/4$. At $H_0 = 0$, $w' = 1 - w^2 \implies w = \tanh x \implies y = z = \operatorname{sech} x$. At $H_0 = 1$, substituting $w = \frac{s}{2-s}$ ($s = \operatorname{sn}^2(x \mid 3/4)$) reduces $w(1-w)(1+w)(2-w) = \frac{4 s(1-s)(4-3s)}{(2-s)^4} = (w')^2$ identically, giving (1.19); poles of $y$ solve $\operatorname{sn}^2(z \mid 3/4) = 2$, and using $\operatorname{sn}(t + i K' \mid m) = \frac{1}{\sqrt{m}\operatorname{sn}(t \mid m)}$ locates $z_*$ exactly. Since $|\sin'|, |\cos'| \le 1$, double integration yields the global $x^{2n}/(2n)!$ bound for every $f_0$.
(3) Differentiating $u, v$ gives $u' = \cosh v, v' = \sinh u$ and $\frac{d}{dx}(\cosh u - \sinh v) \equiv 0$. At $H_0 = 0$, $w = \operatorname{nc}(\sqrt{2}x \mid \frac{1}{2})$ satisfies $(w')^2 = 2\frac{\operatorname{sn}^2\operatorname{dn}^2}{\operatorname{cn}^4} = w^4 - 1$, yielding (1.21) with first pole at $\sqrt{2} x_* = K(1/2)$. At $H_0 = 1$, $Q(w) = w(w+2)(w^2+1)$ has Byrd–Friedman parameters $a = 0, b = -2, A = 1, B = \sqrt{5}, g = \sqrt{AB} = 5^{1/4}$, $m_* = \frac{(A+B)^2 - (a-b)^2}{4AB} = \frac{5+\sqrt{5}}{10}$, yielding (1.22). $\blacksquare$

---

## Part II — Front 2: 5D Master Space $\Phi_{s, u, q}$-Conjugated & Unconjugated Recursive Integral Transforms

Let $\Phi_{s, u, q} : I \xrightarrow{\sim} J$ be a smooth strictly increasing generator on Ethan Louderback's 5D Master Space $\mathcal{M}_5$ (with $u = 0$ recovering the rational Box–Cox/canonical family $\Phi'_{s, 0, q}(t) = ((1-q) + q t^{-s})^{1/s}$ and $s = -2, u \neq 0$ encoding the quartic/cubic elliptic deformations below), inducing Strip-1 addition $A_{s,u,q}(a, b) = \Phi_{s,u,q}^{-1}(\Phi_{s,u,q}(a) + \Phi_{s,u,q}(b))$, neutral element $e_{s,u,q} := \Phi_{s,u,q}^{-1}(0)$ (when $0 \in J$), and Strip-2 scalar multiplication $M_{s,u,q}(a, b) = \Phi_{s,u,q}^{-1}(b\,\Phi_{s,u,q}(a))$. Define the **conjugated** and **unconjugated** 5D recursive integral operators:
$$\mathcal{T}_{s, u, q; c}[f](x) \;:=\; \Phi_{s, u, q}^{-1}\!\left(c + \int_0^x \Phi_{s, u, q}\bigl(f(t)\bigr)\,dt\right), \qquad \widetilde{\mathcal{T}}_{s, u, q; c}[f](x) \;:=\; \Phi_{s, u, q}^{-1}\!\left(c + \int_0^x f(t)\,dt\right). \tag{2.1}$$

### 2.1 Theorem II.1 — Exact Conjugation–Linearization & Strip-2 Generation Law

**Theorem II.1 (Conjugation–Linearization & Strip-2 Generation Law for $\mathcal{T}_{s, u, q; c}$; `[PROVED (unconditional)]` + `[NUMERICAL]`, Check `2.1`).**
*Let $\Phi := \Phi_{s, u, q} : I \xrightarrow{\sim} J$ be any 5D Master Space generator, $c \in J$, and $a := \Phi^{-1}(c) \in I$. Then:*

1. **Exact Linearization:** *In the $\Phi$-coordinate $g := \Phi \circ f$, $\mathcal{T}_{s,u,q;c} = \Phi^{-1} \circ \mathcal{V}_c \circ \Phi$ where $\mathcal{V}_c[g](x) := c + \int_0^x g(t)\,dt$ is linear Volterra integration. For every $n \ge 1$ and every $f_0 \in C([0, R]; I)$ (on any $R > 0$ such that the $\mathcal{V}_c$-iterates stay in $J$),*
   $$\mathcal{T}_{s, u, q; c}^{\circ n}[f_0](x) \;=\; \Phi_{s, u, q}^{-1}\!\left(c\sum_{k=0}^{n-1}\frac{x^k}{k!} + \int_0^x \frac{(x - t)^{n-1}}{(n-1)!}\,\Phi_{s, u, q}\bigl(f_0(t)\bigr)\,dt\right). \tag{2.2}$$
2. **Recursive-Integral Realization of Strip-2 Scaling $M_{s,u,q}(a, e^x)$:** *On every compact $[0, R]$ with $c e^x \in J$, $\mathcal{T}_{s,u,q;c}$ is a global Banach contraction in the $\Phi$-Bielecki metric $d_{\Phi, \lambda}(f, h) := \sup_{x \in [0, R]} e^{-\lambda x}|\Phi(f(x)) - \Phi(h(x))|$ ($\lambda > 1$, constant $1/\lambda$), and converges super-exponentially ($O(R^n/n!)$ in $d_\Phi$) to the **exact Strip-2 exponential scaling fixed point***
   $$\boxed{\;f_*(x) \;=\; \Phi_{s, u, q}^{-1}\!\bigl(c\,e^x\bigr) \;=\; M_{s, u, q}\!\bigl(a,\; e^x\bigr) \qquad \bigl(a = \Phi_{s, u, q}^{-1}(c)\bigr).\;} \tag{2.3}$$
   *In particular, starting from the neutral element $f_0 \equiv e_{s,u,q}$ ($\Phi(e_{s,u,q}) = 0$), the $n$-th iterate is literally the $n$-th truncated Taylor Strip-2 scaling:*
   $$\mathcal{T}_{s, u, q; c}^{\circ n}[e_{s, u, q}](x) \;=\; M_{s, u, q}\!\left(a,\; \sum_{k=0}^{n-1}\frac{x^k}{k!}\right) \;\xrightarrow{n \to \infty}\; M_{s, u, q}\!\bigl(a,\; e^x\bigr). \tag{2.4}$$
   *More generally, the weighted operator $\Phi^{-1}(c + \lambda\int_0^x \Phi(f))$ has fixed point $M_{s,u,q}(a, e^{\lambda x})$, realizing EVERY Strip-2 value $M_{s,u,q}(a, b)$ ($b > 0$) at $x = 1, \lambda = \ln b$.*

*Proof.* Immediate from the exact similarity $\mathcal{T}_{s,u,q;c}^{\circ n} = \Phi^{-1}\circ \mathcal{V}_c^{\circ n}\circ \Phi$ and Cauchy's repeated-integration formula $(\mathcal{V}_c^{\circ n}[g_0])(x) = c\sum_{k=0}^{n-1}\frac{x^k}{k!} + \int_0^x \frac{(x-t)^{n-1}}{(n-1)!}g_0(t)\,dt \to c e^x$. $\blacksquare$

---

### 2.2 Theorem II.2 — Exact Nonlinear Unconjugated 5D Fixed-Point Atlas Across All Key Slices

By contrast, $\widetilde{\mathcal{T}}_{s,u,q;c}[f](x) = \Phi_{s,u,q}^{-1}(c + \int_0^x f(t)\,dt)$ is **genuinely nonlinear**; by Lemma I.0 its fixed point solves $\Phi'_{s,u,q}(y)\,y' = y$, $y(0) = y_0 := \Phi_{s,u,q}^{-1}(c)$.

**Theorem II.2 (Exact Closed-Form Solutions of the Unconjugated 5D Transform $\widetilde{\mathcal{T}}_{s,u,q;c}$ Across Construction A, Affine/Power, Relativistic $s = -2$, Quartic Elliptic Genus Collapse, & Cubic Weierstrass Elliptic Slices; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]`, Check `2.2`).**

1. **Construction A Slice ($s = 1, u = 0$; $\Phi_{1, q}(y) = (1 - q)y + q\ln y$, $q \in (0, 1)$, $\kappa := \frac{q}{1-q}$):**
   *The ODE $\bigl((1-q) + \frac{q}{y}\bigr)y' = y$ integrates to $(1-q)\ln(y/y_0) - q(\frac{1}{y} - \frac{1}{y_0}) = x$ and inverts **globally on ALL of $\mathbb{R}$** via the principal Lambert branch $W_0$ (written $W_1$ in the nested ladder $W_n$):*
   $$\boxed{\;y_{1, q; c}(x) \;=\; \frac{q}{(1 - q)\,W_0\!\left(\dfrac{q}{(1 - q)y_0}\,\exp\!\left(\dfrac{q}{(1 - q)y_0} - \dfrac{x}{1 - q}\right)\right)} \qquad (\forall x \in \mathbb{R}).\;} \tag{2.5}$$
   - **Global Real-Analyticity & Blowup Regularization:** *For every $q \in (0, 1)$, $y_{1,q;c}$ is globally real-analytic and strictly positive on $(-\infty, +\infty)$ with $y_{1,q;c}(x) \sim y_0 e^{-\kappa/y_0} e^{x/(1-q)}$ ($x \to +\infty$) and $y_{1,q;c}(x) \sim q/|x|$ ($x \to -\infty$). As $q \to 1^-$, $y_{1,q;c}(x) \to \frac{1}{e^{-c} - x} = y_{\exp;c}(x)$ uniformly on compacts of $[0, e^{-c})$: **Construction A ($0 < q < 1$) is a global singular-perturbation regularization destroying the finite-time blowup of $\mathcal{T}_{\exp; c}$**!*
   - **Global Unconditional Factorial Convergence:** *Because $0 < (\Phi_{1,q}^{-1})'(z) < \frac{1}{1-q}$ everywhere on $\mathbb{R}$, $\widetilde{\mathcal{T}}_{1,q;c}$ is globally Lipschitz on $C([0, R])$ for EVERY continuous seed $f_0 \in C([0, R])$ (no positivity or cone restriction!), with*
     $$\bigl|f_n(x) - y_{1, q; c}(x)\bigr| \;\le\; \|f_0 - y_{1, q; c}\|_{L^\infty[0, x]}\,\frac{\bigl(x / (1 - q)\bigr)^n}{n!} \qquad (\forall x \ge 0,\; \forall n \ge 0). \tag{2.6}$$

2. **Power ($s = 0$) & Affine ($s = -1$) Slices ($q \in (0, 1)$, $y_0 > 0$):**
   - *$s = 0$ ($\Phi_{0,q}^{\mathrm{BC}}(y) = \frac{y^{1-q}-1}{1-q}$):* $y_{0, q; c}(x) = \bigl(y_0^{-q} - q x\bigr)^{-1/q}$, finite-time blowup at $x_*^{(0)} = \frac{y_0^{-q}}{q}$.
   - *$s = -1$ ($\Phi_{-1,q}^{\mathrm{BC}}(y) = \frac{1}{q}\ln((1-q)+qy)$):* Exact Riccati/logistic blowup
     $$\boxed{\;y_{-1, q; c}(x) \;=\; \frac{(1 - q)\,y_0\,e^{(1 - q)x}}{(1 - q) + q y_0\bigl(1 - e^{(1 - q)x}\bigr)}, \qquad x_*^{(-1)} \;=\; \frac{1}{1 - q}\ln\!\left(1 + \frac{1 - q}{q y_0}\right).\;} \tag{2.7}$$

3. **Relativistic Lorentz Slice ($s = -2, u = 0$; $\Phi'_{-2, q}(y) = ((1-q) + q y^2)^{-1/2}$, $q \in (0, 1)$, $y_0 > 0$):**
   *Setting $a := \sqrt{1-q}$, $b := \sqrt{q}$, $R_{y_0} := \sqrt{(1-q) + q y_0^2}$, and $\tau_0 := \operatorname{arsinh}\!\bigl(\frac{a}{b y_0}\bigr) = \operatorname{artanh}\!\bigl(\frac{a}{R_{y_0}}\bigr) > 0$, the exact fixed point and finite-time blowup are*
   $$\boxed{\;y_{-2, q; c}(x) \;=\; \sqrt{\frac{1 - q}{q}}\,\operatorname{csch}\!\bigl(\tau_0 - \sqrt{1 - q}\,x\bigr) \;=\; \frac{2 a\,y_0}{(a - R_{y_0})e^{a x} + (a + R_{y_0})e^{-a x}}, \qquad x_*^{(-2)} \;=\; \frac{\tau_0}{\sqrt{1 - q}}.\;} \tag{2.8}$$

4. **Quartic Elliptic Deformation ($s = -2, u \neq 0$; $\Phi'_{-2, u, q}(t) = ((1-q) + q t^2 + u t^4)^{-1/2}$) — Elliptic Conjugated vs. Elementary Unconjugated Genus Collapse (`[PROVED (unconditional)]` + `[NULL]`):**
   - *Conjugated Fixed Point (Genuine Genus-1 Jacobi Elliptic):* When $u > 0$ and $(1-q) + q t^2 + u t^4 = u(t^2 + r_1^2)(t^2 + r_2^2)$ ($r_1 > r_2 > 0$, $m = 1 - r_2^2/r_1^2$), $\Phi_{-2,u,q}(y) = \frac{1}{\sqrt{u}\,r_1}(F(\arctan(y/r_2) \mid m) - \phi_0)$ ($\phi_0 := F(\arctan(1/r_2)\mid m)$), so the conjugated fixed point is the **exact Jacobi elliptic tangent** $f_*(x) = r_2\,\operatorname{sc}\!\bigl(\sqrt{u}\,r_1 c e^x + \phi_0 \mid m\bigr)$.
   - *Unconjugated Genus Collapse ($g = 1 \to 0$, `[NULL]` Elliptic Obstruction):* Substituting $w = y^2$ in $\frac{dy}{y\sqrt{(1-q)+q y^2 + u y^4}} = dx$ quotients out the even symmetry $y \mapsto -y$, collapsing the genus-1 integral to $\frac{1}{2}\int \frac{dw}{w\sqrt{(1-q) + q w + u w^2}}$ — **purely elementary across ALL three discriminant regimes $\Delta := q^2 - 4(1-q)u \lesseqqgtr 0$**:
     $$\boxed{\;y_{-2, u, q; c}(x) \;=\; \begin{cases} \sqrt{\dfrac{2(1 - q)}{\sigma\sinh(\theta_0 - 2\sqrt{1-q}\,x) - q}}, & \Delta < 0,\quad \sigma = \sqrt{-\Delta},\quad \theta_0 = \operatorname{arsinh}\!\left(\dfrac{2(1-q)/y_0^2 + q}{\sigma}\right), \\[10pt] \sqrt{\dfrac{2(1 - q)}{\delta\cosh(\tilde{\theta}_0 - 2\sqrt{1-q}\,x) - q}}, & \Delta > 0,\quad \delta = \sqrt{\Delta},\quad \tilde{\theta}_0 = \operatorname{arcosh}\!\left(\dfrac{2(1-q)/y_0^2 + q}{\delta}\right), \\[10pt] \left[\left(\dfrac{1}{y_0^2} + \dfrac{q}{2(1-q)}\right)e^{-2\sqrt{1-q}\,x} - \dfrac{q}{2(1-q)}\right]^{-1/2}, & \Delta = 0,\quad u = \dfrac{q^2}{4(1-q)}. \end{cases}\;} \tag{2.9}$$

5. **Cubic Elliptic Deformation ($s = -2, u > 0$; $\Phi'_{-2, u, q; \mathrm{cub}}(t) = ((1-q) + q t^2 + u t^3)^{-1/2}$) — Genuine Irreducible Genus-1 Weierstrass Closed Form (`[PROVED (unconditional)]`):**
   *Breaking $y \mapsto -y$ symmetry gives a smooth genus-1 curve $Y^2 = u y^3 + q y^2 + (1-q)$ with Weierstrass invariants*
   $$g_2 \;=\; \frac{q^2}{12}, \qquad g_3 \;=\; -\frac{q^3}{216} - \frac{(1 - q)u^2}{16}, \qquad y(\zeta) \;=\; \frac{4}{u}\bigl(\wp(\zeta) - \wp(\zeta_0)\bigr), \qquad \wp(\zeta_0) = \frac{q}{12}. \tag{2.10}$$
   *Its unconjugated fixed point is an **irreducible elliptic integral of the third kind**, parametrized explicitly on $\zeta \in (0, \zeta_{\mathrm{init}}]$ ($\wp(\zeta_{\mathrm{init}}) = \frac{q}{12} + \frac{u y_0}{4}$) by Weierstrass $\sigma$ and $\zeta_W$:*
   $$\boxed{\;x(\zeta) \;=\; F(\zeta) - F(\zeta_{\mathrm{init}}), \qquad F(\zeta) \;:=\; \frac{1}{\sqrt{1 - q}}\left(\ln\frac{\sigma(\zeta_0 - \zeta)}{\sigma(\zeta_0 + \zeta)} + 2\zeta_W(\zeta_0)\,\zeta\right),\;} \tag{2.11}$$
   *with **exact finite-time elliptic blowup** at $\zeta \to 0^+$:*
   $$\boxed{\;x_*^{\mathrm{cub}}(q, u; y_0) \;=\; \int_{y_0}^\infty \frac{dy}{y\sqrt{(1-q) + q y^2 + u y^3}} \;=\; \frac{1}{\sqrt{1 - q}}\left(\ln\frac{\sigma(\zeta_0 + \zeta_{\mathrm{init}})}{\sigma(\zeta_0 - \zeta_{\mathrm{init}})} - 2\zeta_W(\zeta_0)\,\zeta_{\mathrm{init}}\right).\;} \tag{2.12}$$

*Proof.*
(1) Rewriting $(1-q)\ln(y/y_0) - q(1/y - 1/y_0) = x$ as $\ln(\frac{\kappa}{y}) + \frac{\kappa}{y} = \ln(\frac{\kappa}{y_0}) + \frac{\kappa}{y_0} - \frac{x}{1-q}$ and exponentiating gives $\frac{\kappa}{y}e^{\kappa/y} = \frac{\kappa}{y_0}e^{\kappa/y_0 - x/(1-q)} > 0$; inverting via $W_0$ yields (2.5). As $q \to 1^-$, $W_0(Z) \sim \ln Z \sim \frac{1}{1-q}(y_0^{-1} - x)$ for $x < y_0^{-1} = e^{-c}$, giving $\lim_{q \to 1^-} y_{1,q;c}(x) = (e^{-c} - x)^{-1}$. Since $\Phi'_{1,q}(y) > 1 - q$, $(\Phi_{1,q}^{-1})' < \frac{1}{1-q}$, giving (2.6) by induction.
(2)–(3) Direct integration of $y^{-q-1}dy = dx$, $\frac{dy}{y((1-q)+qy)} = dx$, and $\frac{dy}{y\sqrt{a^2 + b^2 y^2}} = -\frac{1}{a}\,d\bigl(\operatorname{arsinh}\frac{a}{by}\bigr) = dx$ yields (2.7)–(2.8); the exponential form in (2.8) follows from $\sinh(\tau_0 - ax) = \sinh\tau_0\cosh(ax) - \cosh\tau_0\sinh(ax)$ with $\sinh\tau_0 = \frac{a}{b y_0}, \cosh\tau_0 = \frac{R_{y_0}}{b y_0}$.
(4) For the quartic, $v = 1/y^2$ transforms $\frac{dy}{y\sqrt{a^2 + q y^2 + u y^4}} = -\frac{dv}{2\sqrt{a^2 v^2 + q v + u}}$; completing the square yields all three branches of (2.9) (`SymPy` Check `2.2`).
(5) Putting $y = \frac{4}{u}t - \frac{q}{3u}$ turns $Y^2 = u y^3 + q y^2 + (1-q)$ into $Y^2 = \frac{16}{u^2}(4t^3 - g_2 t - g_3)$ with $g_2, g_3$ in (2.10). On $(0, \omega_1)$, $\wp'(\zeta) < 0$ so $Y = -\frac{4}{u}\wp'(\zeta) > 0$, $\wp'(\zeta_0) = -\frac{u}{4}\sqrt{1-q}$, and $\frac{dy}{y Y} = -\frac{u}{4}\frac{d\zeta}{\wp(\zeta)-\wp(\zeta_0)} = \frac{1}{\sqrt{1-q}}\frac{\wp'(\zeta_0)\,d\zeta}{\wp(\zeta)-\wp(\zeta_0)} = F'(\zeta)\,d\zeta$ via $\frac{\wp'(\zeta_0)}{\wp(\zeta)-\wp(\zeta_0)} = \zeta_W(\zeta-\zeta_0) - \zeta_W(\zeta+\zeta_0) + 2\zeta_W(\zeta_0)$. Integrating from $\zeta_{\mathrm{init}}$ down to $\zeta$ gives (2.11), and $\lim_{\zeta \to 0^+} F(\zeta) = 0$ gives (2.12). $\blacksquare$

---

## Part III — Front 3: Operator Commutativity Rigidity & Unconditional Transcendence of Fixed-Point Values

### 3.1 Theorem III.1 — Exact Commutator Jet & Complete 3-Class Commutativity Rigidity Theorem

Consider two unconjugated recursive integral transforms $\mathcal{T}_j[f](x) := \Phi_j(c_j + \int_0^x f(t)\,dt)$ ($j = 1, 2$) with $\Phi_j$ real-analytic near $c_j$ and $\Phi_j'(c_j) \neq 0$, and define their commutator $[\mathcal{T}_1, \mathcal{T}_2] := \mathcal{T}_1 \circ \mathcal{T}_2 - \mathcal{T}_2 \circ \mathcal{T}_1$.

**Theorem III.1 (Exact Commutator Jet & Complete 3-Class Commutativity Rigidity Theorem; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Check `3.1`).**

1. **Exact Commutator Jet Formula:** *For any constant seed $f \equiv a_0 \in \mathbb{R}$,*
   $$\begin{aligned}
   [\mathcal{T}_1, \mathcal{T}_2][a_0](x) \;=&\; \bigl(\Phi_1(c_1) - \Phi_2(c_2)\bigr) + \bigl(\Phi_1'(c_1)\Phi_2(c_2) - \Phi_2'(c_2)\Phi_1(c_1)\bigr)x \\
   &+ \frac{1}{2}\bigl(\Phi_1''(c_1)\Phi_2(c_2)^2 - \Phi_2''(c_2)\Phi_1(c_1)^2\bigr)x^2 + O(x^3),
   \end{aligned} \tag{3.1}$$
   *and for **EVERY** $k \ge 1$, the leading $a_0^k x^{k+1}$ coefficient is identically*
   $$\boxed{\;\bigl[a_0^k\,x^{k+1}\bigr]\bigl([\mathcal{T}_1, \mathcal{T}_2][a_0](x)\bigr) \;=\; \frac{\Phi_1'(c_1)\,\Phi_2^{(k)}(c_2) - \Phi_2'(c_2)\,\Phi_1^{(k)}(c_1)}{(k + 1)!} \qquad (\forall k \ge 1).\;} \tag{3.2}$$

2. **Complete 3-Class Commutativity Rigidity (`[PROVED (unconditional)]` + `[NULL]`):**
   *The operators $\mathcal{T}_1$ and $\mathcal{T}_2$ commute on all constant seeds $a_0$ in any nonempty open interval (equivalently, on ALL continuous functions $f$ near $0$) **IF AND ONLY IF** one of the following **EXACT THREE CASES** holds:*
   - **(Class 1 — Identity):** $\Phi_1(c_1 + z) \equiv \Phi_2(c_2 + z)$ ($\mathcal{T}_1 \equiv \mathcal{T}_2$);
   - **(Class 2 — Zero-Centered Linear Scaling):** $\Phi_1(c_1 + z) = \alpha_1 z$ and $\Phi_2(c_2 + z) = \alpha_2 z$ ($\alpha_1, \alpha_2 \in \mathbb{R}^\times$);
   - **(Class 3 — Odd-Parity Sign Reflection):** $\Phi_2(c_2 + z) \equiv -\Phi_1(c_1 + z)$ with $\Phi_1(c_1 + z)$ an **odd** function of $z$ (e.g. $[\mathcal{T}_{\sin; 0}, \mathcal{T}_{-\sin; 0}] \equiv 0$).

   *In particular (`[NULL]`), **NO** two distinct positive-valued nonlinear recursive integral transforms — including $[\mathcal{T}_{\exp}, \mathcal{T}_{\log}]$ and ANY two distinct 5D unconjugated transforms $\widetilde{\mathcal{T}}_{s_1,q_1;c_1}, \widetilde{\mathcal{T}}_{s_2,q_2;c_2}$ — EVER commute! (Notably, matching $y_0 = 1$ at $q = \frac{1}{2}$ between Construction A $s = 1$ and relativistic $s = -2$ satisfies $\Phi'_{1,1/2}(1) = \Phi'_{-2,1/2}(1) = 1$ AND $\Phi''_{1,1/2}(1) = \Phi''_{-2,1/2}(1) = -\frac{1}{2}$, causing **exact 3rd-order osculation** $[\widetilde{\mathcal{T}}_{1,1/2;1/2}, \widetilde{\mathcal{T}}_{-2,1/2;0}][f](x) = -\frac{1}{8}x^3 + O(x^4)$!)*

*Proof.*
Expanding $\mathcal{T}_2[a_0](t) = \sum_{k=0}^\infty \frac{\Phi_2^{(k)}(c_2)}{k!}a_0^k t^k$ gives $I_2(x) = \sum_{k=0}^\infty \frac{\Phi_2^{(k)}(c_2)}{(k+1)!}a_0^k x^{k+1}$. In $\Phi_1(c_1 + I_2(x)) = \sum_{m=0}^\infty \frac{\Phi_1^{(m)}(c_1)}{m!}I_2(x)^m$, every term with $m \ge 2$ contributes $a_0^j x^{j + m}$ with $j \le k + 1 - m < k$, so the sole contribution to $a_0^k x^{k+1}$ comes from $m = 1$, proving (3.2) (and (3.1) by direct expansion, verified in `SymPy` Check `3.1`).
If $[\mathcal{T}_1, \mathcal{T}_2][a_0] \equiv 0$ on an open interval of $a_0$, then (3.1) at $x^0$ gives $\Phi_1(c_1) = \Phi_2(c_2) =: y_0$, and (3.2) for all $k \ge 1$ gives $\Phi_2^{(k)}(c_2) = \lambda\,\Phi_1^{(k)}(c_1)$ with $\lambda := \Phi_2'(c_2)/\Phi_1'(c_1) \neq 0$, whence $\Phi_2(c_2 + z) \equiv y_0 + \lambda(\Phi_1(c_1 + z) - y_0)$ by real-analyticity.
- If $y_0 \neq 0$, the $x^1$ defect $y_0\Phi_1'(c_1)(1 - \lambda) = 0$ forces $\lambda = 1$ (Class 1).
- If $y_0 = 0$, then $(\mathcal{T}_1\circ\mathcal{T}_2)[a_0](x) = \Phi_1(c_1 + \lambda U)$ and $(\mathcal{T}_2\circ\mathcal{T}_1)[a_0](x) = \lambda\Phi_1(c_1 + U)$ where $U(x) := \int_0^x \Phi_1(c_1 + a_0 t)\,dt$ sweeps a neighborhood of $0$, forcing $(\lambda^k - \lambda)\Phi_1^{(k)}(c_1) = 0$ for all $k \ge 2$. If $\lambda = 1$, Class 1; if $\lambda = -1$, $\Phi_1^{(2m)}(c_1) = 0$ $\forall m \ge 0$ (Class 3); if $\lambda \notin \{0, \pm 1\}$, $\Phi_1^{(k)}(c_1) = 0$ $\forall k \ge 2$ (Class 2). Sufficiency of all three classes is immediate. $\blacksquare$

---

### 3.2 Theorem III.2 — Unconditional Transcendence of Fixed-Point Values & Exact Algebraic-vs-Transcendental Phase Boundaries

**Theorem III.2 (Unconditional Transcendence & Exact Phase Boundaries Across Canonical & 5D Fixed Points; `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` + `[OPEN]`, Check `3.2`).**

1. **Unconjugated 5D Slices ($s \in \{1, -1, -2\}$ & Quartic $s = -2, u \neq 0$) (`[PROVED (unconditional)]` via Hermite–Lindemann 1882):**
   *Let $q \in (0, 1) \cap \overline{\mathbb{Q}}$, $y_0 \in \overline{\mathbb{Q}}_{>0}$, and $x \in \overline{\mathbb{Q}}^\times$ (in the real domain of existence). Then EVERY ONE of the following fixed-point evaluations is **unconditionally transcendental**:*
   - *Construction A ($s = 1$):* $y_{1, q; c}(x) \notin \overline{\mathbb{Q}}$ (and even for arbitrary algebraic $c \in \overline{\mathbb{Q}}$, $y_{1,q;c}(x) \neq 1$ unconditionally!);
   - *Affine ($s = -1$):* $y_{-1, q; c}(x) \notin \overline{\mathbb{Q}}$ (and its blowup time $x_*^{(-1)} = \frac{1}{1-q}\ln(1 + \frac{1-q}{qy_0}) \notin \overline{\mathbb{Q}}$!);
   - *Relativistic ($s = -2, u = 0$):* $y_{-2, q; c}(x) \notin \overline{\mathbb{Q}}$ (and its blowup time $x_*^{(-2)} = \frac{1}{\sqrt{1-q}}\operatorname{arsinh}\bigl(\frac{\sqrt{1-q}}{\sqrt{q}\,y_0}\bigr) \notin \overline{\mathbb{Q}}$!);
   - *Quartic Elliptic ($s = -2, u \in \overline{\mathbb{Q}}^\times$):* $y_{-2, u, q; c}(x) \notin \overline{\mathbb{Q}}$ across all three discriminant regimes $\Delta \lesseqqgtr 0$!

2. **Exact Algebraic-vs-Transcendental Coincidence on Power Towers & Exponential Towers (`[PROVED (unconditional)]`):**
   - *Power/Radical Towers ($\alpha, \beta \in \mathbb{Q}_{>0}$, $c, x \in \overline{\mathbb{Q}}_{>0}$):*
     $$y_{\alpha, \beta; c}(x) \;\in\; \overline{\mathbb{Q}} \iff \alpha\beta \neq 1; \qquad y_{\alpha, 1/\alpha; c}(x) = c^{1/\alpha} e^{x/\alpha} \;\notin\; \overline{\mathbb{Q}} \quad (\forall x \in \overline{\mathbb{Q}}^\times). \tag{3.3}$$
     *The blowup-vs-global critical line $\alpha\beta = 1$ coincides **identically** with the algebraic-vs-transcendental phase boundary!*
   - *Exponential–Integral Tower:* $y_{\exp; 0}(x) = \frac{1}{1-x} \in \overline{\mathbb{Q}}$ for all $x \in \overline{\mathbb{Q}}\setminus\{1\}$, whereas for every $c \in \overline{\mathbb{Q}}^\times$ and every $x \in \overline{\mathbb{Q}}$, $y_{\exp; c}(x) = \frac{1}{e^{-c}-x} \notin \overline{\mathbb{Q}}$ unconditionally.

3. **Alternating 2-Step Elliptic Towers & Lemniscate Blowup Time (`[PROVED (unconditional)]` via Hermite–Lindemann, Schneider 1937, & Nesterenko 1996):**
   - *Sin–Cos ($H_0 = 0$):* $y(x) = \operatorname{sech} x \notin \overline{\mathbb{Q}}$ for every $x \in \overline{\mathbb{Q}}^\times$ (Hermite–Lindemann).
   - *Sin–Cos ($H_0 = 1$, $m = 3/4 \in \mathbb{Q}$), Sinh–Cosh ($H_0 = 0$, $m = 1/2$), & Sinh–Cosh ($H_0 = 1$, $m_* = \frac{5+\sqrt{5}}{10} \in \overline{\mathbb{Q}}$):* At EVERY $x \in \overline{\mathbb{Q}}^\times$ in the real domain, $y(x) \notin \overline{\mathbb{Q}}$ **unconditionally by Schneider (1937)**; moreover, the exact lemniscate blowup time $x_*^{\mathrm{lemn}} = \frac{\varpi}{2} = \frac{\Gamma(1/4)^2}{4\sqrt{2\pi}} \notin \overline{\mathbb{Q}}$ is unconditionally transcendental (Schneider 1937 / Nesterenko 1996)!

4. **Sharp 4-Regime Transcendence Boundary for Relativistic Conjugated Fixed Points $f_{-2, q}(x) = M_{-2, q}^{\mathrm{BC}}(a, e^x)$ (`[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[OPEN]`):**
   *Fix $q \in (0, 1)\cap\overline{\mathbb{Q}}$ and $a \in \overline{\mathbb{Q}} \setminus \{1\}$, so $\lambda_q(a) = \frac{\sqrt{q}\,a + \sqrt{(1-q)+q a^2}}{1+\sqrt{q}} \in \overline{\mathbb{Q}}_{>0}\setminus\{1\}$ and $\lambda_q(f_{-2,q}(x)) = \lambda_q(a)^{e^x}$:*
   - *$x = \ln r$ ($r \in \mathbb{Q}$):* $M_{-2,q}^{\mathrm{BC}}(a, r) \in \overline{\mathbb{Q}}$ (**always algebraic**, `[PROVED (unconditional)]`);
   - *$x = \ln\beta$ ($\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$):* $M_{-2,q}^{\mathrm{BC}}(a, \beta) \notin \overline{\mathbb{Q}}$ (**unconditionally transcendental** by **Gelfond–Schneider 1934**, `[PROVED (unconditional)]`);
   - *Single $x \in \overline{\mathbb{Q}}^\times$ ($e^x \in \mathbb{T}$):* $M_{-2,q}^{\mathrm{BC}}(a, e^x) \notin \overline{\mathbb{Q}}$ is **`[OPEN]` unconditionally** (equivalent in difficulty to $\alpha^{e^x} \notin \overline{\mathbb{Q}}$ such as $2^e \notin \overline{\mathbb{Q}}$!) and **`[PROVED (conditional)]` under Schanuel's Conjecture**;
   - *Unconditional 4-Term Six-Exponentials Disjunction (`[PROVED (unconditional)]`):* For ANY two multiplicatively independent algebraic seeds $\lambda_q(a_1), \lambda_q(a_2)$ (e.g. $a_1 = 2, a_2 = 3$) and ANY two distinct $x_1, x_2 \in \overline{\mathbb{Q}}^\times$, **at least one** of the four values $\bigl\{M_{-2,q}^{\mathrm{BC}}(a_i, e^{x_j})\bigr\}_{i, j \in \{1, 2\}}$ is unconditionally transcendental!

5. **Honest `[OPEN]` Frontier:** *Unconditional transcendence (and even irrationality) of $y_{\log; c}(x) = \operatorname{Ei}^{-1}(\operatorname{Ei}(\ln c) + x)$ at algebraic $x \neq 0$, of $x_{\mathrm{blow}} = -E_1(1) = -\delta_{\mathrm{Gompertz}}/e$, and of single-point conjugated $M_{1,q}(a, e^x)$ and $M_{-2,q}^{\mathrm{BC}}(a, e^x)$ at $x \in \overline{\mathbb{Q}}^\times$ remain **`[OPEN]`**.*

*Proof.*
(1) For $s = 1$: if $y = y_{1,q;c}(x) \in \overline{\mathbb{Q}}_{>0}$ with $x \in \overline{\mathbb{Q}}^\times$, then $y \neq y_0$, so $\alpha := y/y_0 \in \overline{\mathbb{Q}}_{>0}\setminus\{1\}$ satisfies $\ln\alpha = \frac{x + q(y^{-1} - y_0^{-1})}{1-q} \in \overline{\mathbb{Q}}$, contradicting Hermite–Lindemann (1882). (If $c \in \overline{\mathbb{Q}}\setminus\{1-q\}$ and $y(x) = 1$, eliminating $\ln y_0 = \frac{c-(1-q)y_0}{q}$ yields a nontrivial quadratic for $y_0$ over $\overline{\mathbb{Q}}$, contradicting $y_0 = \Phi_{1,q}^{-1}(c) \notin \overline{\mathbb{Q}}$!) For $s = -1$, $E := e^{(1-q)x} \notin \overline{\mathbb{Q}}$ is a rational function of $y$ over $\overline{\mathbb{Q}}$, forcing $y \notin \overline{\mathbb{Q}}$. For $s = -2$ ($u = 0$), $E := e^{\sqrt{1-q}\,x} \notin \overline{\mathbb{Q}}$ solves the nontrivial quadratic $(a - R_{y_0})y E^2 - 2 a y_0 E + (a + R_{y_0})y = 0$ (leading coeff $\neq 0$ since $R_{y_0} > a > 0$), forcing $y \notin \overline{\mathbb{Q}}$; identically for all three quartic $u \neq 0$ regimes (2.9) using $E = e^{2\sqrt{1-q}\,x} \notin \overline{\mathbb{Q}}$. The blowup times $x_*^{(-1)}, x_*^{(-2)}$ are algebraic multiples of $\ln\alpha$ ($\alpha \in \overline{\mathbb{Q}}_{>1}$), hence transcendental by Hermite–Lindemann.
(2) Immediate from Theorem I.3, Theorem I.1, and Hermite–Lindemann.
(3) For every Jacobi elliptic function $\operatorname{sn}(\Omega x \mid m), \operatorname{cn}(\Omega x \mid m)$ with $\Omega, m \in \overline{\mathbb{Q}}$ ($m \notin \{0, 1\}$), the corresponding Weierstrass invariants $g_2, g_3$ lie in $\overline{\mathbb{Q}}$ ($g_2^3 - 27g_3^2 \neq 0$) and $\operatorname{sn}^2(\Omega x \mid m)$ is a nonconstant algebraic function of $\wp(x; g_2, g_3)$; thus Schneider (1937) forces $y(x) \notin \overline{\mathbb{Q}}$ for every $x \in \overline{\mathbb{Q}}^\times$ in the domain.
(4) The cases $x = \ln r$ and $x = \ln\beta$ follow from $\lambda_q(y) = \lambda_q(a)^{e^x}$ and Gelfond–Schneider (1934) since $y \leftrightarrow \lambda_q(y)$ is algebraic. Under SC, applying SC to $\{x, \ln\lambda_q(a)\}$ gives $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(e^x, \ln\lambda_q(a)) = 2$, so $\{x, \ln\lambda_q(a), e^x\ln\lambda_q(a)\}$ is $\mathbb{Q}$-linearly independent; applying SC again yields $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\ln\lambda_q(a), e^x, \lambda_q(a)^{e^x}) \ge 3$, forcing $\lambda_q(a)^{e^x} \notin \overline{\mathbb{Q}}$. For the 4-term disjunction, $\{1, e^{x_1}, e^{x_2}\}$ is $\mathbb{Q}$-linearly independent by Lindemann–Weierstrass (1885) and $\{\ln\lambda_q(a_1), \ln\lambda_q(a_2)\}$ is $\mathbb{Q}$-linearly independent by hypothesis; Six Exponentials (1966) forces at least one of the 4 nontrivial exponentials $\lambda_q(a_i)^{e^{x_j}}$ to be transcendental. $\blacksquare$

---

## Part IV — Front 4: 120-dps Certified Atlas & Verification Summary

All 8 checks in [`verify_composed_recursive_integral_transforms_5d.py`](file:///D:/Math/operator_theory/scratch/verify_composed_recursive_integral_transforms_5d.py) were executed at **145 dps** working precision (strictly $\le 4$ CPU threads), passing **8/8 with 0 failures** and certifying $\ge 120$ exact decimal digits across every theorem and landmark below:

| # | Landmark Fixed Point / Blowup Time | Transcendence Status | Certified Value (first 50 of 125 certified digits, `145` dps working precision) |
|---|---|---|---|
| 1 | $y_{\exp; 1}(1/4) = (e^{-1} - \frac{1}{4})^{-1}$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, HL) | `8.4832434736911676075076624389379105287997457042056...` |
| 2 | $y_{\log; e}(1) = \operatorname{Ei}^{-1}(\operatorname{Ei}(1) + 1)$ | `[OPEN]` | `1.3610922238709553357284604641603864775560287320056...` |
| 3 | $x_{\mathrm{blow}}^{\mathrm{decay\text{-}log}} = -E_1(1) = -\delta/e$ | `[OPEN]` | `-0.2193839343955202736771637754601216490310472934069...` |
| 4 | $y_{1, 1/2; 1/2}(1) = 1 / W_0(e^{-1})$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, HL) | `3.5911214766686221366492229257416348421030754015928...` |
| 5 | $y_{-2, 1/2; 0}(1/2) = \operatorname{csch}(\operatorname{arsinh} 1 - \frac{1}{2\sqrt{2}})$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, HL) | `1.8093921350687062598392982313543687838417871424431...` |
| 6 | $x_*^{(-2)}(q=\frac{1}{2}, y_0=1) = \sqrt{2}\operatorname{arsinh}(1)$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, HL) | `1.2464504802804610267880401605011360053013906246931...` |
| 7 | $M_{-2, 1/2}^{\mathrm{BC}}(2, \sqrt{2})$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, GS) | `2.5799794347048599363023759202678425574296280664173...` |
| 8 | $M_{-2, 1/2}^{\mathrm{BC}}(2, e)$ | `[OPEN]` uncond. / `[PROVED (conditional)]` (SC) | `5.5207254480749191074665707118935300725855043885382...` |
| 9 | $y_{\sin,\cos; 0, 0}(1) = \frac{2\operatorname{sn}(1|3/4)\operatorname{dn}(1|3/4)}{2 - \operatorname{sn}^2(1|3/4)}$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, Schneider) | `0.8294750067391147929446650665769897297532892949115...` |
| 10 | $y_{\sinh,\cosh; H_0=0}(1) = \operatorname{sc}(\sqrt{2} \mid \frac{1}{2})$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, Schneider) | `3.0588336186575693480489175850070587552765837072555...` |
| 11 | $x_*^{\mathrm{lemn}} = \frac{K(1/2)}{\sqrt{2}} = \frac{\varpi}{2}$ | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, Schneider/Nest.) | `1.3110287771460599052324197949455597068413774757158...` |
| 12 | $y_{-2, u=1/2, q=1/2}^{\mathrm{quart}}(1/4)$ ($\Delta < 0$) | `[PROVED (unconditional)]` ($\notin \overline{\mathbb{Q}}$, HL) | `1.4593945947596926112176265112798786670745986196191...` |
| 13 | $x_*^{\mathrm{cub}}(q=\frac{1}{2}, u=1, y_0=1)$ (Weierstrass $\sigma/\zeta_W$) | `[OPEN]` (genus-1 3rd-kind elliptic integral) | `0.5578451988260871582105730691816837037149271951038...` |

*(Full 125-digit decimal expansions of all 13 landmarks are printed directly by Check `3.2` of [`verify_composed_recursive_integral_transforms_5d.py`](file:///D:/Math/operator_theory/scratch/verify_composed_recursive_integral_transforms_5d.py).)*

### Verification Residual Ledger (`8/8 PASSED, 0 FAILED`)

| Check | Verified Content | Max Residual / Error (`145` dps) |
|---|---|---|
| **1.1** | `SymPy` Bell EGF $f_3$ & exact leading errors $e^{(n+1)c}x^n/n!$; 145-dps Picard ($n=40$ on $[0,0.01]$ & $n=65$ on $[0,0.2]$), factorial domination (`max(err/bnd) = 1.0`), sharp $L_\infty = -W_0(-\rho e^c)$, & premature-blowup witness | `fp_res = 9.21e-145`, `err_65 = 6.87e-134`, `err_40(R=0.01) = 1.51e-128`, `err_70(c=1/2) = 2.20e-123` |
| **1.2** | $\operatorname{Ei}(y)=\operatorname{Ei}(\ln c)+x$ Picard & factorial bound, $\gamma$ & Ramanujan–Soldner $\mu_{\mathrm{R}}$, decay-log $E_1$ Picard & exact Gompertz $\delta$ integral | `fp_res = 2.00e-146`, `err_55 = 5.84e-140`, `err_gamma = 7.01e-146`, `err_gomp_seg = 0.0`, `err_z_pic = 1.14e-125` |
| **1.3** | `SymPy` 3-regime ODEs + 6 Picard towers across supercritical, critical, & subcritical $(\alpha,\beta)$ | `max_err = 2.20e-145` |
| **1.4** | `SymPy` first integrals + 145-dps Exp–Log ($K_0=0,1$), Sin–Cos ($H_0=0,1$ + complex pole), & Sinh–Cosh ($H_0=0,1$ + $\varpi/2$ & golden-ratio blowup) | `Exp-Log <= 4.81e-145`, `Sin-Cos <= 2.00e-146`, `Sinh-Cosh <= 4.51e-143` |
| **2.1** | 5D Conjugated linearization & exact truncated-Taylor Strip-2 iterates across $s=1, s=-2$, & quartic Jacobi elliptic | `s=1: 2.60e-145`, `s=-2: 3.60e-145`, `Jacobi gen: 2.00e-146`, `conj: 1.40e-145` |
| **2.2** | `SymPy` ODEs + 145-dps Picard/quadrature across $s=1$ ($W_0$), $s=-1$, $s=-2$ ($\operatorname{csch}$), quartic ($\Delta \lesseqqgtr 0$), & cubic Weierstrass $\sigma/\zeta_W/\wp$ | `s=1: 4.00e-146`, `s=-1: 4.00e-146`, `s=-2: 6.01e-146`, `quartic: 1.49e-140`, `cubic: 2.91e-141` |
| **3.1** | `SymPy` commutator jet & $[a_0^k x^{k+1}]$ law; 145-dps odd-parity & linear commutativity vs. $[\mathcal{T}_{\exp}, \mathcal{T}_{\log}]$ & 3rd-order osculating 5D defect | `odd-comm = 0.0`, `lin-comm = 1.25e-146` |
| **3.2** | 13-entry 125-digit certified fixed-point & transcendence atlas | $\ge 120$ exact certified decimal digits |
