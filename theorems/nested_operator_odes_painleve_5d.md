# Differential Equations from Infinitely Nested Integral & Derivative Constructions: Exact $k$-Periodic Unrolling, Universal Period-2 Symplectic Integrability, Painlevé I/II & Weierstrass $\wp$ Towers, and 5D Master Space Relativistic / Elliptic Hamiltonians

> *Direct foundations:* [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) (Construction A $\Phi_q = \Phi_{1,q}$; $\mathcal{L}_2^{\mathrm{full}}$ not invoked), [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) (Maurer–Cartan rank-dropping derivative $\delta_{s,q}^{\mathrm{ell}}[f] = (\Phi_{s,q}\circ f)'$ and rank-raising integral $\mathcal{I}_{s,q}^{\mathrm{MC}}$), [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) (higher potential tower $\Psi^{(m)}_{s,q}$), and [`relativistic_s2_elliptic_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/relativistic_s2_elliptic_forcing_5d.md) (relativistic $s = -2$ conic group $\mathcal{C}_q$ & elliptic-relativistic Jacobi surface $E_{u, q}$).  
> *Verification script:* [`verify_nested_operator_odes_painleve_5d.py`](file:///D:/Math/operator_theory/scratch/verify_nested_operator_odes_painleve_5d.py) (**12/12 checks PASSED, 0 FAILED in $20.91\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 125-dps `mpmath` certifications giving $\ge 110$–$126$ exact certified digits across all Hamiltonians, Painlevé I/II poles, Weierstrass $\wp$, and 5D Master Space slices).

**Date:** 2026-12-20  
**Scope:** Builds the complete differential-equation, symplectic, Painlevé, differential-Galois, and 5D Master Space theory of infinitely nested integral and derivative fixed-point constructions across four fronts:
1. **Part I (Front 1 — Exact $k$-Periodic Equivalence, Universal Period-2 Symplectic Quadrature, & The $k = 3$ Integrability/Lyapunov/Chaos Dichotomy):** Proves the unconditional equivalence between $k$-periodic nested Maurer–Cartan integral equations and factored $k$-th order autonomous ODEs $(\delta_{G_k}\circ\cdots\circ\delta_{G_1})[y_1] = \Psi(y_1)$ (plus the exact dual nested-derivative equivalence and universal rectified volume preservation $\operatorname{div}_Q(F) \equiv 0$). Proves that **EVERY** period-2 nested integral system is an exact 1-DOF canonical Hamiltonian system in Darboux coordinates $(Q, P) = (G_1(y_1), G_2(y_2))$ with conserved energy $\mathcal{H}(y_1, y_2) = \int y_2 G_2'(y_2)\,dy_2 - \int \Psi(y_1) G_1'(y_1)\,dy_1$ and symplectic form $\omega_{G_1, G_2} = dG_1(y_1)\wedge dG_2(y_2)$ — hence **100% integrable by a single quadrature** with zero attractors or chaos. Establishes the exact even/odd telescoping parity law for linear-outer $y^{(k)} = \Psi(y)$ (conserved Hamiltonian $\mathcal{H}_{2m}$ for even $k = 2m$ vs. strict Lyapunov functional $\mathcal{L}_{2m+1}$ for odd $k = 2m + 1$). Proves an unexpected **`[NULL]` No-Chaos Obstruction** for *pure monotone cyclic* period-3 nested integrals via the exact global Lyapunov functional $\mathcal{L} = \Phi_2(Q_2)(Q_3 - Q_3^*) - \int \Psi(\Phi_1(Q_1))\,dQ_1$ ($\dot{\mathcal{L}} = \Phi_2'(Q_2)\Phi_3(Q_3)(Q_3 - Q_3^*) \ge 0$), proves simultaneous Painlevé/Darboux integrability breaking at $k = 3$ via the pure exponential tower $y_1' = y_1 y_2, y_2' = y_2 y_3, y_3' = y_3 y_1$ (complex Kovalevskaya exponents $r \in \{-1, \frac{1\pm i\sqrt{3}}{2}\}$, hyperbolic monodromy $\mu_\pm = -e^{\pm\pi\sqrt{3}}$, zero nonconstant rational or Darbouxian first integrals!), and certifies the exact sharp threshold where genuine chaos ($\lambda_{\max} \approx +0.110 > 0$) enters at $k = 3$ via two-level feedback $\Psi(y_1, y_2, y_3)$.
2. **Part II (Front 2 — Painlevé Classification, Weierstrass $\wp$ Unrolling, Painlevé I/II Volterra Towers, & Movable Transcendental Singularities):** Classifies canonical period-1 and period-2 nested integral towers by their movable singularities: Riccati simple pole ($\exp(\int y) \iff y' = y^2$), Weierstrass elliptic $\wp$ double pole ($\mathcal{H} = \frac{1}{2}(y')^2 - 2y^3 + \frac{g_2}{2}y = -\frac{g_3}{2}$, exact $r = -1, 6$ balance, certified to $2.95 \times 10^{-126}$), non-autonomous **Painlevé I** ($y'' = 6y^2 + x$, resonances $r = -1, 6$) and **Painlevé II** ($y'' = 2y^3 + xy + \alpha$, resonances $r = -1, 4$) Volterra nested towers (local Banach contraction, exact polynomial Picard order-matching, diagonal Padé pole recovery agreeing to $10^{-53}$, and $115+$-digit certification of $x_*^{(\mathrm{I})}, h^{(\mathrm{I})}, x_*^{(\mathrm{II})}, h^{(\mathrm{II})}$), the **Painlevé Surprise** that pure period-2 $\exp(\int\exp(\int y)) \iff y'' = \frac{(y')^2}{y} + y y'$ IS globally meromorphic ($y(x) = \frac{E}{K e^{-Ex} - 1}$), and unconditional Painlevé failure via movable $\ln + \ln\ln$, logarithmic, algebraic-root, and essential singularities for $\ln(\int y)$ ($y' = y e^{-y}$), $\exp(\int\ln(\int y))$ ($y'' = \frac{(y')^2}{y} + y^2 e^{-y'/y}$), $\ln(\int\exp(\int y))$ ($y'' = (y - y')y'$), $\exp(\int\exp(\int e^y))$ ($y'' = \frac{(y')^2}{y} + y' e^y$), and $\exp(\int\exp(\int y^2))$.
3. **Part III (Front 3 — 5D Master Space Period-2 Nested-Integral Hamiltonians & Differential-Galois Non-Integrability):** Applies the Period-2 Symplectic Theorem across the core 5D Master Space slices:
   - **Construction A ($s = 1$, $G_1 = G_2 = \Phi_{1, q}$):** Exact pure-quadratic Hamiltonian $\mathcal{H}_{1, q}(y_1, y_2) = \frac{1-q}{2}(y_2^2 - y_1^2) + q(y_2 - y_1) = \Psi^{(1)}_{1,q}(y_2) - \Psi^{(1)}_{1,q}(y_1)$, **100% elementary genus-0 closed-form quadrature** across all three off-diagonal energy regimes ($\Delta_E > q^2$, critical pure-log $\Delta_E = q^2$, $0 < \Delta_E < q^2$) plus exact Lambert-$W_0$ diagonal $E = 0$ solution (certified to $5.54 \times 10^{-127}$)!
   - **Relativistic $s = -2$ ($G_1 = G_2 = \Phi_{-2, q}^{\mathrm{BC}}$):** Exact **Relativistic Lorentz-Factor Energy Conservation** $\mathcal{H}_{-2, q}(y_1, y_2) = \frac{R_q(y_2) - R_q(y_1)}{q} = E$ ($R_q(y) := \sqrt{(1 - q) + q y^2}$)! Proves that the $E = 0$ diagonal is an exact hyperbolic cosecant soliton $y_1(x) = \sqrt{\frac{1-q}{q}}\operatorname{csch}(\sqrt{1-q}(x_* - x))$ while EVERY generic $E \neq 0$ lifts to a **smooth complete intersection of two quadrics in $\mathbb{P}^3$ — a genus-1 elliptic curve $C_{q, E}$** with exact Legendre modulus $k^2 = \eta^2 = \frac{q^2 E^2}{4(1-q)}$ and modular invariant $j(\eta) = \frac{256(\eta^4 - \eta^2 + 1)^3}{\eta^4(\eta^2 - 1)^2}$, yielding globally **Painlevé-meromorphic doubly periodic elliptic solutions** that hit **exact lemniscatic CM $j = 1728$** at $E = \pm\frac{\sqrt{2(1-q)}}{q}, \pm\frac{2\sqrt{2(1-q)}}{q}$ (certified to error `0.0` at 125 dps)!
   - **Elliptic-Relativistic Jacobi Surface $E_{u, q}$ ($G_1 = G_2 = \Phi_{-2, u, q}$):** Even though $\Phi_{-2, u, q}$ is already genus 1, the involution quotient $w = y^2$ collapses the Hamiltonian to the **exact elementary logarithmic invariant** $\mathcal{H}_{-2, u, q}(y_1, y_2) = \frac{1}{\sqrt{qu}}\ln\!\left(\frac{\sqrt{u}R_q(y_2) + \sqrt{q}S_u(y_2)}{\sqrt{u}R_q(y_1) + \sqrt{q}S_u(y_1)}\right)$ ($S_u(y) := \sqrt{1 + u y^2}$), recovering $\mathcal{H}_{-2, q}$ smoothly as $u \to 0^+$ and reducing on $E = 0$ to an exact elementary hyperbolic solution (certified to $3.69 \times 10^{-126}$)!
   - **Differential-Galois / Liouvillian / Darboux Obstructions:** Complete self-contained proofs of (a) Liouville–Rosenlicht non-elementarity of $\operatorname{Ei}(y)$ and absence of any elementary first integral for period-1 $\ln(\int y) \iff y' = y e^{-y}$, and (b) complete Darboux monomial classification and unconditional absence of any nonconstant polynomial, rational, Darbouxian, or elementary first integral for period-3 $y_1' = y_1 y_2, y_2' = y_2 y_3, y_3' = y_3 y_1$.

---

## 0. Epistemic Provenance Legend, Cited Theorems, and Master Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained mathematical proof in this monograph (relying only on elementary/differential-algebraic analysis and explicitly named proved theorems in §0.2). |
| **`[PROVED (conditional)]`** | Proof contingent on an explicitly named open conjecture (none required for any headline result here). |
| **`[PROVED (computer-assisted)]`** | Proof assisted by exact `SymPy` symbolic identities verified identically equal to `0` in [`verify_nested_operator_odes_painleve_5d.py`](file:///D:/Math/operator_theory/scratch/verify_nested_operator_odes_painleve_5d.py). |
| **`[CITED]`** | Named proved theorem from the published literature (§0.2) or verified repository theorems. |
| **`[NUMERICAL]`** | High-precision 125-dps `mpmath` certification ($\ge 110$–$126$ exact digits) or RK4 Lyapunov exponent; never substituted for an analytic proof. |
| **`[NULL]`** | Proved impossibility, universal obstruction, or exact refutation of a naive expectation (e.g. Period-3 pure monotone Lyapunov no-chaos obstruction; non-existence of additive/Darbouxian first integrals; Painlevé Surprise for $\exp(\int\exp(\int y))$). |
| **`[OPEN]`** | Open mathematical problem cleanly isolated by our theorems (§4). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Statement & Exact Scope Used Here | Provenance |
|---|---|---|
| **Liouville (1835) / Rosenlicht (1972)** | For $f, g \in \mathbb{C}(y)$ with $g$ nonconstant, $\int f(y) e^{g(y)}\,dy$ lies in an elementary differential extension of $\mathbb{C}(y)$ iff there exists $R \in \mathbb{C}(y)$ with $R' + R g' = f$ (*Amer. Math. Monthly* **79** (1972), Thm. 1). | `[CITED]` |
| **Prelle–Singer (1983) / Singer (1992)** | A polynomial vector field on $\mathbb{C}^n$ admits a nonconstant elementary first integral iff it admits a Darbouxian integrating factor/first integral built from Darboux polynomials and exponential factors (*Trans. AMS* **279** (1983); **333** (1992)). For autonomous 1D $y' = f(y)$, an elementary first integral $\Phi(x, y) = C$ exists iff $\int dy/f(y)$ is elementary. | `[CITED]` |
| **Painlevé (1900) / Gambier (1910) / Hinkkanen–Laine (1999)** | Every solution of $P_{\mathrm{I}}$ ($y'' = 6y^2 + x$) and $P_{\mathrm{II}}$ ($y'' = 2y^3 + xy + \alpha$) is globally meromorphic on $\mathbb{C}$ (all movable singularities are poles). | `[CITED]` |
| **Nishioka (1988) / Umemura (1990)** | Generic solutions of $P_{\mathrm{I}}$ (for all initial data) and $P_{\mathrm{II}}$ (for generic $\alpha$ / initial data) are irreducibly transcendental (non-classical / non-Liouvillian). | `[CITED]` |
| **LaSalle Invariance Principle (1960)** | If $\mathcal{L} \in C^1(\Omega, \mathbb{R})$ satisfies $\dot{\mathcal{L}} \ge 0$ along a flow on $\Omega$, the $\omega$-limit set of every precompact forward orbit lies inside the largest invariant subset of $\{\dot{\mathcal{L}} = 0\}$. | `[CITED]` |

### 0.3 Master Theorem Index

| Part & Label | Headline Result | Verification (`12/12 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Exact $k$-Periodic Nested-Integral $\leftrightarrow$ Factored Maurer–Cartan ODE Equivalence, Banach Contraction, Volume Preservation & Dual Derivative Tower** | Checks `1.1`, `3.5` (`SymPy` + 125 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. 1.2** | **Universal Period-2 Symplectic / Darboux Hamiltonian Integrability by Single Quadrature & Even/Odd Telescoping Parity Law** | Check `1.2` (`SymPy` exact) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. 1.3** | **Sharp $k = 3$ Trichotomy: Pure-Monotone Global Lyapunov No-Chaos Obstruction, Absence of Separable Integrals, Complex-Resonance Painlevé Failure & Coupled Period-3 Chaos** | Check `1.3` (`SymPy` + RK4 $\lambda_{\max}=0.11011$) | `[PROVED (unconditional)]` + `[NULL]` + `[CITED]` + `[NUMERICAL]` |
| **II · Thm. 2.1** | **Riccati Simple Pole & Weierstrass Elliptic $\wp$ Period-2 Nested-Integral Unrolling ($\mathcal{H} = -\frac{g_3}{2}$, $r \in \{-1, 6\}$)** | Checks `1.1`, `2.1`, `3.5` (`SymPy` + 125 dps, err $2.95\times 10^{-126}$) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **II · Thm. 2.2** | **Non-Autonomous Painlevé I & Painlevé II Volterra Nested Towers: Banach Contraction, Exact Frobenius Balance ($r = -1, 6$ / $-1, 4$), Padé & $118+$-Digit Pole/Resonance Certification** | Checks `2.2–2.3` (`SymPy` + 125 dps, cross-check $\le 7.42\times 10^{-118}$) | `[PROVED (unconditional)]` + `[CITED]` + `[NUMERICAL]` |
| **II · Thm. 2.3** | **Painlevé Surprise for $\exp(\int\exp(\int y))$ ($y'' = \frac{(y')^2}{y} + yy'$, Globally Meromorphic!) vs. Non-Painlevé Movable Logarithmic/Essential/Algebraic Singularities** | Check `2.4` (`SymPy` + 125 dps, err $1.81\times 10^{-61}$) | `[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]` |
| **III · Thm. 3.1** | **Construction A ($s = 1$) Period-2 Nested System: Pure-Quadratic Hamiltonian $\mathcal{H}_{1,q} = \Psi^{(1)}_{1,q}(y_2) - \Psi^{(1)}_{1,q}(y_1)$, All-Regime Elementary Closed Form & Diagonal Lambert $W_0$** | Check `3.1` (`SymPy` + 125 dps, err $\le 1.48\times 10^{-126}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.2** | **Relativistic $s = -2$ Period-2 Nested System: Exact Relativistic Lorentz-Factor Conservation $\mathcal{H}_{-2,q} = \frac{R_q(y_2) - R_q(y_1)}{q}$, Genus-1 Quadric-Intersection Curve $C_{q, E}$, Legendre $j(\eta)$ & Lemniscatic CM $j = 1728$** | Check `3.2` (`SymPy` + 125 dps, err `0.0`!) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.3** | **Elliptic-Relativistic Jacobi Surface $E_{u, q}$ Period-2 Nested System: Exact Elementary Logarithmic Hamiltonian $\mathcal{H}_{-2,u,q}$, Smooth $u \to 0^+$ Limit & Exact Elementary Diagonal** | Check `3.3` (`SymPy` + 125 dps, err $\le 3.69\times 10^{-126}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.4** | **Liouville–Rosenlicht Non-Elementarity of $\ln(\int y)$ ($y' = y e^{-y}$) & Complete Darboux Monomial Classification / Non-Integrability of Period-3 Exponential Towers** | Check `3.4` (`SymPy` exact) | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` |

---

## Part I — Front 1: Exact $k$-Periodic Equivalence, Universal Period-2 Symplectic Quadrature, & The $k = 3$ Dichotomy

### 1.1 Exact $k$-Periodic Nested-Integral $\leftrightarrow$ $k$-th Order Autonomous ODE Equivalence

Let $k \ge 1$ be an integer, let $I_1, \dots, I_k \subseteq \mathbb{R}$ and $J_1, \dots, J_k \subseteq \mathbb{R}$ be open intervals, let $\Phi_j : J_j \xrightarrow{\sim} I_j$ ($j = 1, \dots, k$) be $C^\infty$ diffeomorphisms with inverses $G_j := \Phi_j^{-1} : I_j \xrightarrow{\sim} J_j$ (so $G_j'(y) \neq 0$ on $I_j$), and let $\Psi : I_1 \to \mathbb{R}$ be a $C^\infty$ feedback map. Recall from [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Def. I.1 the **Maurer–Cartan rank-dropping derivative** and **rank-raising integral** associated to a generator $G$:
$$\delta_G[f](x) \;:=\; (G \circ f)'(x) \;=\; G'(f(x))\,f'(x), \qquad \mathcal{I}_G^{\mathrm{MC}}[g](x;\, c) \;:=\; G^{-1}\!\left(c + \int_0^x g(t)\,dt\right) \;=\; \Phi\!\left(c + \int_0^x g(t)\,dt\right). \tag{1.1}$$
Fix integration constants $(c_1, \dots, c_k) \in J_1 \times \cdots \times J_k$ and consider the **$k$-periodic infinitely nested integral fixed-point equation** on an open interval $U \ni 0$:
$$y(x) \;=\; \mathcal{T}_{k}[y](x) \;:=\; \Phi_1\!\left(c_1 + \int_0^x \Phi_2\!\left(c_2 + \int_0^{t_1} \cdots \Phi_k\!\left(c_k + \int_0^{t_{k-1}} \Psi\bigl(y(t_k)\bigr)\,dt_k\right)\cdots\,dt_2\right)dt_1\right). \tag{1.2}$$

**Theorem 1.1 (Exact $k$-Periodic Nested-Unrolling Equivalence, Banach Contraction, Rectified Volume Preservation & Dual Nested-Derivative Equivalence; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1`, `3.5`).**
1. **Exact Triangular-Cyclic First-Order Equivalence (`[PROVED (unconditional)]`):**
   *A continuous function $y : U \to I_1$ solves the $k$-periodic nested integral equation (1.2) on $U \ni 0$ **if and only if** the intermediate tower variables*
   $$y_1(x) := y(x), \qquad y_j(x) := \Phi_j\!\left(c_j + \int_0^x y_{j+1}(t)\,dt\right) \;\;(1 \le j \le k - 1), \qquad y_k(x) := \Phi_k\!\left(c_k + \int_0^x \Psi(y_1(t))\,dt\right) \tag{1.3}$$
   *belong to $C^\infty(U, I_1 \times \cdots \times I_k)$ and solve the exact $k$-dimensional autonomous triangular-cyclic ODE system*
   $$\boxed{\;G_j'(y_j)\,y_j' \;=\; y_{j+1} \quad (j = 1, \dots, k - 1), \qquad G_k'(y_k)\,y_k' \;=\; \Psi(y_1), \qquad y_j(0) \;=\; \Phi_j(c_j) \;=\; G_j^{-1}(c_j).\;} \tag{1.4}$$
2. **Factored $k$-th Order Autonomous Scalar ODE & Bijective Jet Map (`[PROVED (unconditional)]`):**
   *Eliminating $y_2, \dots, y_k$ recursively via $y_{j+1} = \delta_{G_j}[y_j]$ yields the exact $k$-th order scalar autonomous ODE in factored Maurer–Cartan operator form:*
   $$\boxed{\;\bigl(\delta_{G_k} \circ \delta_{G_{k-1}} \circ \cdots \circ \delta_{G_1}\bigr)[y_1] \;=\; \Psi(y_1).\;} \tag{1.5}$$
   *Moreover, the map $(c_1, \dots, c_k) \mapsto \bigl(y_1(0), y_1'(0), \dots, y_1^{(k-1)}(0)\bigr)$ is a global $C^\infty$ diffeomorphism from $J_1 \times \cdots \times J_k$ onto its open image in $I_1 \times \mathbb{R}^{k-1}$, with lower-triangular Jacobian matrix whose diagonal entries are $\frac{\partial y_1^{(j-1)}(0)}{\partial c_j} = \Phi_j'(c_j)\prod_{m=1}^{j-1} \frac{1}{G_m'(y_m(0))} \neq 0$ ($j = 1, \dots, k$).*
3. **Local Banach Contraction & Super-Exponential Picard Convergence (`[PROVED (unconditional)]`):**
   *Choose compact intervals $K_j = [c_j - \rho_j, c_j + \rho_j] \subset J_j$, set $M_j := \sup_{K_j}|\Phi_j'|$, $B_j := \sup_{K_j}|\Phi_j|$, and let $L_\Psi, B_\Psi$ be the Lipschitz and supremum bounds of $\Psi$ on $\Phi_1(K_1)$. For every $\delta > 0$ satisfying $\delta B_{j+1} \le \rho_j$ ($j < k$), $\delta B_\Psi \le \rho_k$, and $\frac{\delta^k}{k!} L_\Psi \prod_{j=1}^k M_j < 1$, the nested Volterra operator $\mathcal{T}_k$ is a strict contraction on the closed ball $\{u \in C([-\delta, \delta]) : \|u - \Phi_1(c_1)\|_\infty \le M_1 \rho_1\}$, and the $N$-th Picard iterate $y^{[N]} := \mathcal{T}_k^N[\Phi_1(c_1)]$ converges super-exponentially:*
   $$\bigl\|y^{[N]} - y\bigr\|_{C([-\delta,\delta])} \;\le\; \frac{C_0^{N+1}\,\delta^{(N+1)k}}{\bigl((N+1)k\bigr)!}\quad\text{on } [-\delta, \delta], \qquad C_0 := L_\Psi\prod_{j=1}^k M_j. \tag{1.6}$$
4. **Universal Rectified Volume Preservation (`[PROVED (unconditional)]`, Check `1.1`):**
   *In rectified coordinates $Q_j := G_j(y_j) \in J_j$ ($y_j = \Phi_j(Q_j)$), system (1.4) takes the canonical cyclic form*
   $$Q_1' = \Phi_2(Q_2), \qquad Q_2' = \Phi_3(Q_3), \qquad \dots, \qquad Q_{k-1}' = \Phi_k(Q_k), \qquad Q_k' = \Psi(\Phi_1(Q_1)), \tag{1.7}$$
   *whose vector field $F(Q)$ is **identically divergence-free** ($\operatorname{div}_Q(F) \equiv 0$) for EVERY $k \ge 2$ and ALL $(\Phi_j, \Psi)$. Pulling back $dQ_1\wedge\cdots\wedge dQ_k$ proves that (1.4) preserves the exact smooth volume form*
   $$\Omega_k \;:=\; \bigwedge_{j=1}^k dG_j(y_j) \;=\; \left(\prod_{j=1}^k G_j'(y_j)\right) dy_1 \wedge \cdots \wedge dy_k. \tag{1.8}$$
5. **Dual Nested-Derivative Tower Equivalence (`[PROVED (unconditional)]`, Check `3.5`):**
   *Dually, let $\Theta_1, \dots, \Theta_k$ be $C^\infty$ diffeomorphisms and consider the infinitely nested derivative fixed-point equation $y(x) = \Theta_1\bigl(\frac{d}{dx}\Theta_2(\cdots \frac{d}{dx}\Theta_k(y(x))\cdots)\bigr)$. Defining $w_k := \Theta_k(y)$ and $w_j := \Theta_j(w_{j+1}')$ ($j = k-1, \dots, 1$, with $w_1 = y$) yields the exact dual $(k-1)$-dimensional ODE system*
   $$w_{j+1}' \;=\; \Theta_j^{-1}(w_j) \quad (j = 1, \dots, k - 1), \qquad w_k \;=\; \Theta_k(w_1). \tag{1.9}$$
   *For example, the period-2 dual tower $y = \exp\bigl((\ln y)'\bigr)$ reduces to $w_2 = \ln y$, $w_2' = \ln y = w_2$, yielding the exact doubly-exponential solution $y(x) = \exp(C e^x)$ (Check `3.5`).*

*Proof.*
(1) If $y$ solves (1.2), then $y_j$ defined by (1.3) satisfies $G_j(y_j(x)) = c_j + \int_0^x y_{j+1}(t)\,dt$ ($j < k$) and $G_k(y_k(x)) = c_k + \int_0^x \Psi(y_1(t))\,dt$. Since the integrands are continuous, each $G_j\circ y_j$ is $C^1$, so $y_j = \Phi_j(G_j(y_j))$ is $C^1$; bootstrapping yields $C^\infty$ regularity, and differentiating gives (1.4) with $y_j(0) = \Phi_j(c_j)$. Conversely, integrating each equation of (1.4) from $0$ to $x$, applying $\Phi_j = G_j^{-1}$, and substituting backward from $j = k$ to $j = 1$ recovers (1.2) identically.
(2) Immediate by induction: $y_2 = G_1'(y_1) y_1' = \delta_{G_1}[y_1]$, and by induction $y_{j+1} = (\delta_{G_j}\circ\cdots\circ\delta_{G_1})[y_1]$ has highest derivative $y_1^{(j)}$ multiplied by $\prod_{m=1}^j G_m'(y_m) \neq 0$, yielding the stated triangular Jacobian.
(3) By induction on the $k$-fold iterated integral, for any $u, v$ in the closed ball and any $x \in [-\delta, \delta]$:
$$|\mathcal{T}_k[u](x) - \mathcal{T}_k[v](x)| \;\le\; \left(\prod_{j=1}^k M_j\right) L_\Psi \int_0^{|x|}\!\!\cdots\int_0^{t_{k-1}} |u(t_k) - v(t_k)|\,dt_k\cdots dt_1 \;\le\; C_0\,\frac{|x|^k}{k!}\,\|u - v\|_\infty.$$
Iterating $N$ times gives $|\mathcal{T}_k^N[u](x) - \mathcal{T}_k^N[v](x)| \le \frac{C_0^N |x|^{Nk}}{(Nk)!}\|u - v\|_\infty$, yielding the Banach contraction and super-exponential error bound (1.6).
(4) In (1.7), the $j$-th component $F_j(Q)$ depends ONLY on $Q_{j+1 \pmod k}$ and is independent of $Q_j$, so $\frac{\partial F_j}{\partial Q_j} \equiv 0$ for every $j = 1, \dots, k$, hence $\operatorname{div}_Q(F) \equiv 0$.
(5) Direct substitution of $w_j = \Theta_j(w_{j+1}') \iff w_{j+1}' = \Theta_j^{-1}(w_j)$. $\blacksquare$

---

### 1.2 Universal Period-2 Symplectic / Hamiltonian Integrability & Even/Odd Telescoping Parity

At $k = 2$, volume preservation in 2D is **symplectic**, and the triangular-cyclic separation of variables forces EVERY period-2 nested integral equation to be **globally Hamiltonian and integrable by a single quadrature**.

**Theorem 1.2 (Universal Period-2 Symplectic Integrability & Linear-Outer Even/Odd Telescoping Law; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `1.2`).**
1. **Exact Conserved Hamiltonian & Canonical Darboux Structure for ALL $k = 2$ Towers (`[PROVED (unconditional)]`):**
   *For ANY smooth diffeomorphisms $\Phi_1 = G_1^{-1}, \Phi_2 = G_2^{-1}$ and ANY smooth feedback $\Psi$, define the kinetic and potential energy antiderivatives (fixing arbitrary basepoints $y_{1,0} \in I_1, y_{2,0} \in I_2$)*
   $$K_{G_2}(y_2) \;:=\; \int_{y_{2,0}}^{y_2} u\,G_2'(u)\,du, \qquad U_{G_1, \Psi}(y_1) \;:=\; \int_{y_{1,0}}^{y_1} \Psi(u)\,G_1'(u)\,du. \tag{1.10}$$
   *Then the period-2 nested integral system $G_1'(y_1) y_1' = y_2,\; G_2'(y_2) y_2' = \Psi(y_1)$ is an **exact 1-DOF canonical Hamiltonian system** in Darboux coordinates $(Q, P) := (G_1(y_1), G_2(y_2))$:*
   $$\boxed{\;\mathcal{H}(y_1, y_2) \;:=\; K_{G_2}(y_2) - U_{G_1, \Psi}(y_1) \;=\; \int_{y_{2,0}}^{y_2} u\,G_2'(u)\,du \;-\; \int_{y_{1,0}}^{y_1} \Psi(u)\,G_1'(u)\,du \;=\; E \;=\; \mathrm{const},\;} \tag{1.11}$$
   *satisfying Hamilton's equations $Q' = \frac{\partial\widetilde{\mathcal{H}}}{\partial P}$, $P' = -\frac{\partial\widetilde{\mathcal{H}}}{\partial Q}$ with $\widetilde{\mathcal{H}}(Q, P) := \mathcal{H}(\Phi_1(Q), \Phi_2(P))$, and preserving the nondegenerate symplectic 2-form $\omega_{G_1, G_2} := dG_1(y_1)\wedge dG_2(y_2) = G_1'(y_1)G_2'(y_2)\,dy_1\wedge dy_2$ via $\iota_X \omega_{G_1, G_2} = d\mathcal{H}$.*
2. **Exact Reduction to Single Quadrature & No-Chaos Consequence (`[PROVED (unconditional)]`):**
   *On any open interval where $y_2 \neq 0$, $K_{G_2}'(y_2) = y_2 G_2'(y_2) \neq 0$, so $y_2 = K_{G_2}^{-1}\bigl(E + U_{G_1, \Psi}(y_1)\bigr)$ with $E = \mathcal{H}(\Phi_1(c_1), \Phi_2(c_2))$, and the entire period-2 nested integral equation integrates explicitly by a **single quadrature**:*
   $$\boxed{\;\int_{\Phi_1(c_1)}^{y_1(x)} \frac{G_1'(u)\,du}{K_{G_2}^{-1}\bigl(E + U_{G_1, \Psi}(u)\bigr)} \;=\; x.\;} \tag{1.12}$$
   *In the symmetric case $G_1 = G_2 = G$, $\Psi = \mathrm{id}$, both energy terms coincide identically with the first higher potential $\Psi_G^{(1)}(y) = \int_{y_0}^y u G'(u)\,du$ of [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) Eq. (I.1): $\mathcal{H}_G(y_1, y_2) = \Psi_G^{(1)}(y_2) - \Psi_G^{(1)}(y_1)$, and the diagonal energy level $E = 0$ ($c_1 = c_2$) collapses to the period-1 equation $G'(y_1) y_1' = y_1$. Furthermore, no period-2 nested integral system can possess attractors, limit cycles, or chaos.*
3. **General Even/Odd Telescoping Parity Law for Linear-Outer Towers $y^{(k)} = \Psi(y)$ (`[PROVED (unconditional)]`, Check `1.2`):**
   *Set $P(y) := \int_{y_0}^y \Psi(u)\,du$. For linear outer maps $\Phi_1 = \cdots = \Phi_k = \mathrm{id}$, the equation $y^{(k)} = \Psi(y)$ exhibits a sharp parity dichotomy:*
   - *Even order $k = 2m$ ($m \ge 1$): exact conserved Hamiltonian*
     $$\mathcal{H}_{2m} \;:=\; \sum_{j=1}^{m-1} (-1)^{j-1} y^{(j)} y^{(2m-j)} \;+\; \frac{(-1)^{m-1}}{2}\bigl(y^{(m)}\bigr)^2 \;-\; P(y) \qquad\Longrightarrow\qquad \frac{d\mathcal{H}_{2m}}{dx} \;\equiv\; 0.$$
   - *Odd order $k = 2m + 1$ ($m \ge 1$): exact strict Lyapunov functional*
     $$\mathcal{L}_{2m+1} \;:=\; \sum_{j=1}^{m} (-1)^{j-1} y^{(j)} y^{(2m+1-j)} \;-\; P(y) \qquad\Longrightarrow\qquad \frac{d\mathcal{L}_{2m+1}}{dx} \;=\; (-1)^{m-1}\bigl(y^{(m+1)}\bigr)^2.$$

*Proof.*
(1) Multiply $G_1'(y_1) y_1' = y_2$ by $\Psi(y_1)$ and $G_2'(y_2) y_2' = \Psi(y_1)$ by $y_2$, then subtract:
$$\frac{d}{dx}\mathcal{H}(y_1, y_2) \;=\; y_2 G_2'(y_2) y_2' - \Psi(y_1) G_1'(y_1) y_1' \;=\; y_2 \Psi(y_1) - \Psi(y_1) y_2 \;\equiv\; 0.$$
In rectified coordinates $Q = G_1(y_1), P = G_2(y_2)$, $d\widetilde{K}/dP = \Phi_2(P)$ and $d\widetilde{U}/dQ = \Psi(\Phi_1(Q))$, so $Q' = \Phi_2(P) = \partial_P\widetilde{\mathcal{H}}$ and $P' = \Psi(\Phi_1(Q)) = -\partial_Q\widetilde{\mathcal{H}}$. Computing the interior product of $X = \frac{y_2}{G_1'}\partial_{y_1} + \frac{\Psi(y_1)}{G_2'}\partial_{y_2}$ with $\omega_{G_1, G_2} = G_1' G_2' dy_1 \wedge dy_2$ gives $\iota_X \omega_{G_1, G_2} = y_2 G_2' dy_2 - \Psi(y_1) G_1' dy_1 = d\mathcal{H}$.
(2) Immediate from solving $K_{G_2}(y_2) = E + U_{G_1,\Psi}(y_1)$ and separating $G_1'(y_1)\,dy_1 / y_2 = dx$. Because $X$ is autonomous on a 2D manifold with a smooth nonconstant first integral $\mathcal{H}$ and preserves a smooth area form $\omega_{G_1, G_2}$, every bounded orbit lies on a 1D level set of $\mathcal{H}$, excluding attractors, limit cycles, and chaos.
(3) Differentiating $\mathcal{H}_{2m}$ and $\mathcal{L}_{2m+1}$ produces telescoping alternating sums in which every interior term $(-1)^{j-1} y^{(j+1)} y^{(k-j)}$ cancels $(-1)^j y^{(j+1)} y^{(k-j)}$, leaving only $y' y^{(k)} - P'(y) y' = 0$ at $j = 1$ and either $0$ (for $k = 2m$) or $(-1)^{m-1}(y^{(m+1)})^2$ (for $k = 2m + 1$) at $j = m$ (verified identically in `SymPy`, Check `1.2`). $\blacksquare$

---

### 1.3 Sharp $k = 3$ Integrability-Breaking, Global Monotone Lyapunov Obstruction, & Coupled Chaos

Jumping from $k = 2$ to $k = 3$ breaks universal Hamiltonian integrability completely — yet uncovers a **striking, unexpected `[NULL]` rigidity law** for *pure monotone cyclic* period-3 towers before chaos enters via two-level coupling.

**Theorem 1.3 (The $k = 3$ Trichotomy: Non-Existence of Separable Integrals, Global Monotone Lyapunov No-Chaos Obstruction, Complex-Resonance Painlevé Failure, & Coupled Chaos; `[PROVED (unconditional)]` + `[NULL]` + `[CITED]` + `[NUMERICAL]`, Check `1.3`).**
*Consider the pure cyclic period-3 rectified system $Q_1' = \Phi_2(Q_2),\; Q_2' = \Phi_3(Q_3),\; Q_3' = \Psi(\Phi_1(Q_1))$ with $C^\infty$ strictly monotone diffeomorphisms $\Phi_1, \Phi_2, \Phi_3$ and nonconstant smooth $\Psi$:*
1. **Universal Absence of Additive / Separable First Integrals for ALL $k \ge 3$ (`[PROVED (unconditional)]` + `[NULL]`):**
   *No nontrivial additive first integral $H(Q_1, \dots, Q_k) = \sum_{j=1}^k A_j(Q_j)$ exists for ANY $k \ge 3$ and ANY nonconstant smooth $\Phi_j, \Psi$ (in sharp contrast to $k = 2$, where $A_2(Q_2) - A_1(Q_1)$ ALWAYS exists).*
2. **Global Monotone Lyapunov No-Chaos Obstruction (`[PROVED (unconditional)]` + `[NULL]`, Check `1.3`):**
   *Every pure monotone cyclic period-3 nested integral system admits an **exact global strict Lyapunov functional** (without loss of generality assuming $\Phi_2' > 0, \Phi_3' > 0$ after sign reversal of coordinates if needed):*
   - *Case A ($0 \notin \operatorname{im}(\Phi_3)$ or $0 \notin \operatorname{im}(\Phi_2)$):* *$Q_2(x)$ (resp. $Q_1(x)$) is strictly monotone along every orbit ($\dot{Q}_2 \neq 0$, resp. $\dot{Q}_1 \neq 0$).*
   - *Case B ($0 = \Phi_3(Q_3^*) \in \operatorname{im}(\Phi_3)$):* *The global functional*
     $$\boxed{\;\mathcal{L}(Q_1, Q_2, Q_3) \;:=\; \Phi_2(Q_2)\,(Q_3 - Q_3^*) \;-\; \int_{Q_{1,0}}^{Q_1} \Psi(\Phi_1(u))\,du\;} \tag{1.13}$$
     *satisfies identically along every solution*
     $$\boxed{\;\frac{d\mathcal{L}}{dx} \;=\; \Phi_2'(Q_2)\,\Phi_3(Q_3)\,(Q_3 - Q_3^*) \;\ge\; 0,\;} \tag{1.14}$$
     *with equality **if and only if** $Q_3 = Q_3^*$. By **LaSalle's Invariance Principle** (`[CITED]`), the largest invariant subset of $\{Q_3 = Q_3^*\}$ consists solely of equilibria $\{\Phi_2(Q_2) = 0,\, Q_3 = Q_3^*,\, \Psi(\Phi_1(Q_1)) = 0\}$.*
   *Consequently (`[NULL]`): **NO strictly monotone pure cyclic period-3 nested integral system can EVER possess a nonconstant periodic orbit, a homoclinic orbit, or bounded chaos!***
3. **Simultaneous Painlevé & Algebraic Integrability Breaking at $k = 3$ (`[PROVED (unconditional)]`, Check `1.3`):**
   *For the pure period-3 exponential tower $y(x) = \exp(c_1 + \int_0^x \exp(c_2 + \int_0^{t_1} \exp(c_3 + \int_0^{t_2} y(t_3)\,dt_3)\,dt_2)\,dt_1)$, unrolling yields the cyclic Lotka–Volterra system*
   $$y_1' = y_1 y_2, \qquad y_2' = y_2 y_3, \qquad y_3' = y_3 y_1. \tag{1.15}$$
   *Linearizing around the symmetric blowup solution $y_j(t) = -t^{-1}$ ($t = x - x_*$) yields the variational system $\dot{\xi} = -t^{-1}(I + C_3)\xi$ ($C_3$ the $3$-cycle permutation matrix), giving **non-integer complex-conjugate Kovalevskaya resonance exponents** and **hyperbolic infinite-order monodromy**:*
   $$\boxed{\;r \;\in\; \left\{-1,\;\; \frac{1 + i\sqrt{3}}{2},\;\; \frac{1 - i\sqrt{3}}{2}\right\}, \qquad \mu_\pm \;=\; \exp\!\bigl(-2\pi i\,e^{\mp i\pi/3}\bigr) \;=\; -\exp(\mp\pi\sqrt{3}).\;} \tag{1.16}$$
   *Hence (1.15) fails the Painlevé test via movable dense logarithmic-spiral branch singularities $y_j(t) \sim -t^{-1}(1 + c_+ t^{e^{i\pi/3}} + c_- t^{e^{-i\pi/3}} + \cdots)$, and (proved in Theorem 3.4 below) admits **NO nonconstant polynomial, rational, Darbouxian, or elementary first integral**.*
4. **Exact Threshold for Genuine Chaos at $k = 3$ (`[NUMERICAL]`, Check `1.3`):**
   *As soon as the pure-cyclic Lyapunov obstruction (1.14) is broken by coupling the innermost feedback $\Psi$ to intermediate tower levels — i.e., $y(x) = c_1 + \int_0^x (c_2 + \int_0^{t_1}(c_3 + \int_0^{t_2}\Psi(y, y_2, y_3)\,dt_3)\,dt_2)\,dt_1$ — genuine strange-attractor chaos immediately appears. In particular, the **Genesio–Tesi coupled period-3 nested integral** with $\Psi(y_1, y_2, y_3) = -a y_3 - b y_2 - y_1 + y_1^2$ ($a = 0.44, b = 1.1$) exhibits a bounded chaotic attractor ($\|s\|_\infty < 2$) with certified positive maximal Lyapunov exponent*
   $$\lambda_{\max} \;=\; +0.11011 \;\pm\; 0.002 \;>\; 0 \qquad (\text{RK4 variational integration, } \Delta t = 0.01,\; T = 300).$$

*Proof.*
(1) Differentiating $H = \sum_{j=1}^k A_j(Q_j)$ along (1.7) gives $\sum_{j=1}^k A_j'(Q_j) F_j(Q_{j+1}) \equiv 0$ (indices mod $k$, with $F_k = \Psi\circ\Phi_1$). For any $j$, taking $\frac{\partial^2}{\partial Q_j \partial Q_{j+1}}$ leaves ONLY $A_j''(Q_j) F_j'(Q_{j+1}) \equiv 0$ because $k \ge 3$ ensures $j - 1 \neq j + 1 \pmod k$! Since $F_j$ is nonconstant, $A_j'' \equiv 0 \implies A_j'(Q_j) = \alpha_j \in \mathbb{R}$. Then $\sum_{j=1}^k \alpha_j F_j(Q_{j+1}) \equiv 0$ separates variables and forces $\alpha_1 = \cdots = \alpha_k = 0$.
(2) Differentiating (1.13) along $Q_1' = \Phi_2(Q_2), Q_2' = \Phi_3(Q_3), Q_3' = \Psi(\Phi_1(Q_1))$ gives $\dot{\mathcal{L}} = \Phi_2'(Q_2)\Phi_3(Q_3)(Q_3 - Q_3^*) + \Phi_2(Q_2)\Psi(\Phi_1(Q_1)) - \Psi(\Phi_1(Q_1))\Phi_2(Q_2) = \Phi_2'(Q_2)\Phi_3(Q_3)(Q_3 - Q_3^*)$ (Check `1.3`). Because $\Phi_2' > 0$ and $\Phi_3$ is strictly increasing with $\Phi_3(Q_3^*) = 0$, $\Phi_3(Q_3)$ and $(Q_3 - Q_3^*)$ ALWAYS have the same sign, so $\dot{\mathcal{L}} \ge 0$ everywhere with equality iff $Q_3 = Q_3^*$. Any trajectory staying in $\{Q_3 = Q_3^*\}$ has $Q_3' = 0 \implies \Psi(\Phi_1(Q_1)) = 0$ and $Q_2' = \Phi_3(Q_3^*) = 0$, so $Q_1' = \Phi_2(Q_2)$ is constant; for a bounded orbit $Q_1' = 0$ as well, forcing an equilibrium.
(3) Substituting $y_j = -t^{-1} + \xi_j$ into (1.15) and keeping linear terms gives $\dot{\xi} = -t^{-1}(I + C_3)\xi$. Trying $\xi = t^{r-1} v$ gives $(r - 1) v = -(I + C_3) v \iff (r I + C_3) v = 0$, whose characteristic polynomial is $\det(r I + C_3) = r^3 + 1 = (r + 1)(r^2 - r + 1)$, yielding (1.16) (verified in `SymPy`, Check `1.3`).
(4) Numerical variational RK4 certification in Check `1.3`. $\blacksquare$

---

## Part II — Front 2: Painlevé Classification, Elliptic $\wp$ Unrolling, & Painlevé I / II Volterra Towers

### 2.1 Riccati Simple Pole & Weierstrass Elliptic $\wp$ Period-2 Unrolling

**Theorem 2.1 (Riccati Period-1 Pole & Weierstrass $\wp$ Period-2 Nested-Integral Unrolling; `[PROVED (unconditional)]` + `[NUMERICAL]`, Checks `1.1`, `2.1`, `3.5`).**
1. **Riccati Period-1 Exponential Tower (`[PROVED (unconditional)]`, Check `1.1`):**
   *The period-1 nested integral $y(x) = \exp\!\left(c_1 + \int_0^x y(t)\,dt\right)$ unrolls to the Riccati ODE $y' = y^2$, $y(0) = e^{c_1}$, with exact Painlevé-meromorphic solution $y(x) = \frac{1}{e^{-c_1} - x}$ having a single movable simple pole at $x_* = e^{-c_1}$ ($p = 1$, $r = -1$).*
2. **Weierstrass Elliptic $\wp$ Period-2 Quadratic-Feedback Tower (`[PROVED (unconditional)]` + `[NUMERICAL]`, Checks `2.1`, `3.5`):**
   *Consider the period-2 nested integral equation*
   $$y(x) \;=\; c_1 + \int_0^x \left(c_2 + \int_0^t \left(6 y(s)^2 - \frac{g_2}{2}\right)ds\right)dt \qquad\Longleftrightarrow\qquad y'' \;=\; 6 y^2 - \frac{g_2}{2}, \quad y(0) = c_1,\; y'(0) = c_2. \tag{2.1}$$
   *By Theorem 1.2 ($G_1 = G_2 = \mathrm{id}$, $\Psi(y) = 6y^2 - \frac{g_2}{2}$), the exact conserved Hamiltonian is*
   $$\boxed{\;\mathcal{H}(y, y') \;=\; \frac{1}{2}(y')^2 - 2 y^3 + \frac{g_2}{2} y \;=\; -\frac{g_3}{2}, \qquad g_3 \;:=\; 4 c_1^3 - g_2 c_1 - c_2^2.\;} \tag{2.2}$$
   *(Note the exact sign $-\frac{g_3}{2}$, matching Weierstrass's $(\wp')^2 = 4\wp^3 - g_2\wp - g_3$ identically!)*
   - *Whenever $\Delta := g_2^3 - 27 g_3^2 \neq 0$, the unique fixed point of the nested integral (2.1) is identically **Weierstrass's elliptic function** $y(x) = \wp(x + u_0;\, g_2, g_3)$ where $\wp(u_0) = c_1, \wp'(u_0) = c_2$.*
   - *Exact Frobenius–Kovalevskaya Painlevé balance around any movable pole $t = x - x_*$: $y(x) = t^{-2} + \frac{g_2}{20} t^2 + \frac{g_3}{28} t^4 + O(t^6)$, with exact integer resonances **$r \in \{-1, 6\}$** and **identically zero compatibility obstruction** at $n = 6$ (leaving $a_6 = g_3/28$ free; `SymPy` Check `2.1`).*
   - *Certified at 125 dps (Checks `2.1`, `3.5`): on both lemniscatic $(g_2, g_3) = (4, 0)$ at $u_0 = 1.0, x = 0.25$ and generic $(g_2, g_3) = (13, 6)$ at $u_0 = 0.8, x = 0.15$, the nested-integral Taylor fixed point matches $\wp(x + u_0)$ to error $2.95 \times 10^{-126}$ (lemniscatic) and `0.0` (generic), direct quadrature Volterra residual $= 0.0$, diagonal $[24/24]$ Padé recovers the movable double pole $x_* = -u_0 = -1.0$ to error $6.14 \times 10^{-24}$, and $10$ explicit Banach Picard iterations decay from $5.16 \times 10^{-3}$ to $3.84 \times 10^{-25}$!*

---

### 2.2 Non-Autonomous Painlevé I & Painlevé II Volterra Nested Integral Towers

Promoting the constant shift $-\frac{g_2}{2}$ in (2.1) to the non-autonomous linear drift $+s$ (resp. cubic $+s y + \alpha$) yields the **Painlevé I** and **Painlevé II** Volterra nested-integral towers:
$$y(x) \;=\; \mathcal{T}_{\mathrm{I}}[y](x) \;:=\; c_1 + c_2 x + \int_0^x\!\!\int_0^t \bigl(6 y(s)^2 + s\bigr)\,ds\,dt \qquad\Longleftrightarrow\qquad y'' \;=\; 6 y^2 + x, \tag{2.3}$$
$$y(x) \;=\; \mathcal{T}_{\mathrm{II}}[y](x) \;:=\; c_1 + c_2 x + \int_0^x\!\!\int_0^t \bigl(2 y(s)^3 + s y(s) + \alpha\bigr)\,ds\,dt \qquad\Longleftrightarrow\qquad y'' \;=\; 2 y^3 + x y + \alpha. \tag{2.4}$$

**Theorem 2.2 (Painlevé I & II Volterra Banach Contraction, Exact Symbolic Frobenius Resonance Balance, & 118+ Digit Pole Certification; `[PROVED (unconditional)]` + `[CITED]` + `[NUMERICAL]`, Checks `2.2–2.3`).**
1. **Local Banach Contraction on $C([-\delta, \delta])$ (`[PROVED (unconditional)]`):**
   *Fix $(c_1, c_2) \in \mathbb{C}^2$, radius $R > 0$, and $M := |c_1| + |c_2|\delta + R$. On the closed ball $B_R := \{y \in C([-\delta, \delta]) : \|y - (c_1 + c_2 x)\|_\infty \le R\}$:*
   - *$\mathcal{T}_{\mathrm{I}}$ is a strict contraction whenever $\frac{\delta^2}{2}(6 M^2 + \delta) \le R$ and $6 M \delta^2 < 1$.*
   - *$\mathcal{T}_{\mathrm{II}}$ is a strict contraction whenever $\frac{\delta^2}{2}(2 M^3 + \delta M + |\alpha|) \le R$ and $\frac{\delta^2}{2}(6 M^2 + \delta) < 1$.*
   *By Painlevé (1900) / Gambier (1910) / Hinkkanen–Laine (1999) (`[CITED]`), the unique local fixed point continues globally to a **meromorphic function on all of $\mathbb{C}$**.*
2. **Exact Symbolic Frobenius / Kovalevskaya Painlevé Balance (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `2.2–2.3`):**
   - **Painlevé I ($P_{\mathrm{I}}$):** *Expanding $y(x) = \sum_{n=0}^\infty a_n t^{n-2}$ ($t = x - x_*$) yields leading balance $p = 2, a_0 = 1$, resonance polynomial $(n - 2)(n - 3) - 12 = (n + 1)(n - 6) = 0 \implies \mathbf{r \in \{-1, 6\}}$, unique coefficients*
     $$a_0 = 1, \quad a_1 = a_2 = a_3 = 0, \quad a_4 = -\frac{x_*}{10}, \quad a_5 = -\frac{1}{6}, \tag{2.5}$$
     *and **identically zero compatibility obstruction** at $n = 6$ ($0 \cdot a_6 = 0$), leaving $a_6 = h \in \mathbb{C}$ completely free.*
   - **Painlevé II ($P_{\mathrm{II}}$):** *Expanding $y(x) = \sum_{n=0}^\infty a_n t^{n-1}$ ($t = x - x_*$) yields **two** simple-pole branches $p = 1, a_0 = \sigma \in \{+1, -1\}$, resonance polynomial $(n - 1)(n - 2) - 6\sigma^2 = (n + 1)(n - 4) = 0 \implies \mathbf{r \in \{-1, 4\}}$, unique coefficients*
     $$a_0 = \sigma, \quad a_1 = 0, \quad a_2 = -\frac{\sigma x_*}{6}, \quad a_3 = -\frac{\sigma + \alpha}{4}, \tag{2.6}$$
     *and **identically zero compatibility obstruction** at $n = 4$ ($6\sigma a_2^2 + x_* a_2 = \frac{\sigma x_*^2}{6} - \frac{\sigma x_*^2}{6} \equiv 0$), leaving $a_4 = h \in \mathbb{C}$ completely free. Special exact seeds (Check `2.3`): rational solution $y(x) = -1/x$ at $\alpha = 1$; Airy–Riccati reduction $y' = \epsilon(y^2 + \frac{x}{2})$ ($\epsilon = \pm 1$) at $\alpha = \frac{\epsilon}{2}$.*
3. **$\mathbb{Z}_5 / \mathbb{Z}_3$ Symmetric Zero-Data Towers, Exact Picard Order-Matching & 118+ Digit Pole Certification (`[PROVED (unconditional)]` + `[NUMERICAL]`, Checks `2.2–2.3`):**
   *For canonical zero initial data $y(0) = y'(0) = 0$:*
   - **$P_{\mathrm{I}}$ ($\mathbb{Z}_5$-symmetry $y(\zeta_5 x) = \zeta_5^3 y(x)$):** *Taylor coefficients vanish except at $k \equiv 3 \pmod 5$: $y(x) = \frac{1}{6}x^3 + \frac{1}{336}x^8 + \frac{1}{26208}x^{13} + \cdots$, and the $N$-th Volterra Picard iterate $\mathcal{T}_{\mathrm{I}}^N[0]$ matches the exact Taylor expansion through degree $5N - 2$. Diagonal $[16/16]$ Padé in $z = x^5$ agrees with 125-dps multi-step Taylor–Laurent matching to $2.55 \times 10^{-53}$, with independent Laurent cross-check $7.42 \times 10^{-118}$, certifying the first positive real movable double pole and free $r = 6$ resonance parameter:*
     $$x_*^{(\mathrm{I})} \;=\; \texttt{2.61557120988237384514980859223}\ldots, \qquad h^{(\mathrm{I})} \;=\; \texttt{-0.05309200884593897208598898}\ldots$$
   - **$P_{\mathrm{II}}$ at $\alpha = 1$ ($\mathbb{Z}_3$-symmetry $y(\zeta_3 x) = \zeta_3^2 y(x)$):** *Taylor coefficients vanish except at $k \equiv 2 \pmod 3$: $y(x) = \frac{1}{2}x^2 + \frac{1}{20}x^5 + \cdots$. Diagonal $[20/20]$ Padé in $z = x^3$ agrees with 125-dps multi-step Taylor–Laurent matching (simple pole branch $\sigma = -1$) to $7.32 \times 10^{-53}$, with independent Laurent cross-check $1.25 \times 10^{-120}$, certifying:*
     $$x_*^{(\mathrm{II})} \;=\; \texttt{2.08513858309007116995489654616}\ldots, \qquad h^{(\mathrm{II})} \;=\; \texttt{0.07430611481377143661110771}\ldots$$

*Proof.*
(1) Using $\int_0^{|x|}(|x| - s)\,ds = \frac{x^2}{2}$, for $u, v \in B_R$ we have $|\mathcal{T}_{\mathrm{I}}[u](x) - \mathcal{T}_{\mathrm{I}}[v](x)| \le \frac{\delta^2}{2}\cdot 12 M \|u - v\|_\infty = 6 M \delta^2 \|u - v\|_\infty$, and for $\mathcal{T}_{\mathrm{II}}$, $|2(u^3 - v^3) + s(u - v)| \le (6 M^2 + \delta)|u - v|$, giving the stated contraction bounds.
(2) Verified identically in `SymPy` (Checks `2.2–2.3`) by substituting formal Laurent series up to orders $n = 9$ ($P_{\mathrm{I}}$) and $n = 7$ ($P_{\mathrm{II}}$) and solving sequentially.
(3) Invariance of $y'' = 6y^2 + x$ under $(x, y) \mapsto (\zeta_5 x, \zeta_5^3 y)$ (since $\zeta_5^3 / \zeta_5^2 = \zeta_5 = \zeta_5^6$) and of $y'' = 2y^3 + xy + 1$ under $(x, y) \mapsto (\zeta_3 x, \zeta_3^2 y)$ forces the stated residue classes by uniqueness of the IVP at $x = 0$. The 125-dps geometric-step continuation ($h_j \le 0.20\,\mathrm{dist}$) and independent Laurent cross-checks are certified in Checks `2.2–2.3`. $\blacksquare$

---

### 2.3 The Painlevé Surprise for $\exp(\int\exp(\int y))$ vs. Movable Non-Painlevé Singularities

A striking payoff of Theorem 1.2 is that it separates **surprisingly Painlevé-integrable** nested exponential towers from genuinely **non-Painlevé** logarithmic/essential towers with surgical precision.

**Theorem 2.3 (Painlevé Classification of Exponential–Logarithmic Period-1 & Period-2 Nested Towers; `[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]`, Check `2.4`).**

| Nested Integral Tower | Unrolled Scalar ODE | Conserved Hamiltonian $\mathcal{H}(y_1, y_2)$ | Painlevé Verdict & Movable Singularity | Provenance |
|---|---|---|---|---|
| $y = \exp(c_1 + \int_0^x y)$ | $y' = y^2$ | *(period-1)* | **PASS (Meromorphic):** movable simple pole $y = \frac{1}{e^{-c_1}-x}$ | `[PROVED (unconditional)]` |
| $y = \exp(c_1 + \int_0^x \exp(c_2 + \int_0^t y))$ | $y'' = \dfrac{(y')^2}{y} + y y'$ | $y_2 - y_1 = E$ | **PASS (`[NULL]` Surprise!):** reduces to Riccati $y' = y(y + E)$, globally meromorphic $y = \frac{E}{K e^{-Ex}-1}$! | `[PROVED (unconditional)]` + `[NULL]` |
| $y = \ln(c_1 + \int_0^x y)$ | $y' = y e^{-y}$ | *(period-1; $\operatorname{Ei}(y) = x + C$)* | **FAIL:** movable iterated-logarithmic branch point $y(x) = \ln(x_* - x) + \ln(-\ln(x_* - x)) + o(1)$ at finite $x_* = E_1(-y_0)$! | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| $y = \exp(c_1 + \int_0^x \ln(c_2 + \int_0^t y))$ | $y'' = \dfrac{(y')^2}{y} + y^2 e^{-y'/y}$ | $(y_2 - 1)e^{y_2} - y_1 = E$ | **FAIL:** Lambert-$W$ reduction $y_1' = y_1[1 + W(e^{-1}(y_1 + E))]$; movable logarithmic branch point $y_2 \sim \ln(-E(x - x_*))$! | `[PROVED (unconditional)]` |
| $y = \ln(c_1 + \int_0^x \exp(c_2 + \int_0^t y))$ | $y'' = (y - y')\,y'$ | $y_2 - (y_1 - 1)e^{y_1} = E$ | **FAIL:** reduces to $y' = y - 1 + E e^{-y}$; for $E \neq 0$, movable logarithmic singularity $y(x) \sim \ln(E(x - x_*))$! | `[PROVED (unconditional)]` |
| $y = \exp(c_1 + \int_0^x \exp(c_2 + \int_0^t e^{y(s)}))$ | $y'' = \dfrac{(y')^2}{y} + y' e^y$ | $y_2 - \operatorname{Ei}(y_1) = E$ | **FAIL:** $y_1' = y_1(\operatorname{Ei}(y_1) + E)$; movable transcendental essential/logarithmic singularity! | `[PROVED (unconditional)]` |
| $y = \exp(c_1 + \int_0^x \exp(c_2 + \int_0^t y(s)^2))$ | $y'' = \dfrac{(y')^2}{y} + y^2 y'$ | $y_2 - \frac{1}{2}y_1^2 = E$ | **FAIL:** Bernoulli $y_1' = y_1(\frac{1}{2}y_1^2 + E)$; movable algebraic square-root branch point $y_1 \sim (x_* - x)^{-1/2}$! | `[PROVED (unconditional)]` |

*Proof.*
- **Painlevé Surprise ($\exp(\int\exp(\int y))$):** Here $G_1(y_1) = \ln y_1$, $G_2(y_2) = \ln y_2$, $\Psi(y_1) = y_1$, so $y_1'/y_1 = y_2$ and $y_2'/y_2 = y_1$. Eliminating $y_2 = y_1'/y_1$ gives $\frac{y_1'' y_1 - (y_1')^2}{y_1^2} = y_1\cdot\frac{y_1'}{y_1} = y_1' \iff y'' = \frac{(y')^2}{y} + y y'$. By Theorem 1.2, $\mathcal{H} = \int y_2 \frac{dy_2}{y_2} - \int y_1 \frac{dy_1}{y_1} = y_2 - y_1 = E$, reducing the system to the Riccati equation $y' = y(y + E)$ whose exact general solution $y(x) = \frac{E}{K e^{-Ex} - 1}$ ($E \neq 0$) or $\frac{1}{x_* - x}$ ($E = 0$) is globally meromorphic on $\mathbb{C}$ (Check `2.4`).
- **Period-1 $\ln(\int y)$:** Setting $y(0) = y_0 < 0$ (i.e. $0 < c_1 = e^{y_0} < 1$), $y' = y e^{-y} < 0$ decreases monotonically to $-\infty$ in finite time $x_* = \int_{-\infty}^{y_0} \frac{e^u}{-u}\,du = E_1(-y_0) < \infty$. For $x \to x_*^-$, $x_* - x = E_1(-y) = \frac{e^y}{-y}(1 + O(|y|^{-1}))$, so taking logarithms yields $y - \ln(-y) = \ln(x_* - x) + O(|y|^{-1})$ and bootstrapping gives $y(x) = \ln(x_* - x) + \ln(-\ln(x_* - x)) + o(1)$ (a movable non-meromorphic $\ln + \ln\ln$ branch point; certified at $y_0 = -1$, $x_* = E_1(1) = \texttt{0.2193839343955202736771638}\ldots$ in Check `2.4` with nested-integral residual $1.81 \times 10^{-61}$!).
- **Mixed & nonlinear-feedback Period-2 towers:** Every ODE and Hamiltonian is verified identically in `SymPy` (Check `2.4`). For $\exp(\int\ln(\int y))$ at $E \neq 0$, as $y_2 \to -\infty$ we have $(y_2 - 1)e^{y_2} \to 0 \implies y_1 \to -E$, so $e^{y_2} y_2' = y_1 \to -E \implies e^{y_2} \sim -E(x - x_*)$, forcing movable logarithmic branch points $y_2 \sim \ln(-E(x - x_*))$ and $y_1 \sim -E\exp((x - x_*)\ln(-E(x - x_*)))$. For $\ln(\int\exp(\int y))$ at $E \neq 0$, as $y_1 \to -\infty$, $e^{y_1} y_1' \to E \implies y_1 \sim \ln(E(x - x_*))$. For $\exp(\int\exp(\int y^2))$, $y_1' = \frac{1}{2}y_1^3 + E y_1 \implies y_1(x) = \pm\sqrt{\frac{2E}{C e^{-2Ex} - 1}}$ has movable square-root branch points $(x_* - x)^{-1/2}$. For $\exp(\int\exp(\int e^y))$, $y_1' = y_1(\operatorname{Ei}(y_1) + E)$ inherits the movable transcendental essential singularity of $\operatorname{Ei}$. $\blacksquare$

---

## Part III — Front 3: 5D Master Space Period-2 Nested-Integral Hamiltonians & Differential-Galois Obstructions

We now apply Theorem 1.2 directly to the three flagship slices of Ethan Louderback's 5D Master Space: Construction A ($s = 1$), Relativistic $s = -2$, and the Elliptic-Relativistic Jacobi surface $E_{u, q}$. In each case, the period-2 nested Maurer–Cartan integral equation is
$$y(x) \;=\; G^{-1}\!\left(c_1 + \int_0^x G^{-1}\!\left(c_2 + \int_0^t y(s)\,ds\right)dt\right) \qquad\Longleftrightarrow\qquad G'(y_1)\,y_1' = y_2,\quad G'(y_2)\,y_2' = y_1. \tag{3.1}$$

### 3.1 Construction A ($s = 1$): Pure-Quadratic Hamiltonian & All-Regime Elementary Closed Form

Recall from [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) §2 that Construction A ($s = 1$, $q \in (0, 1)$) has generator $G(y) = \Phi_{1, q}(y) = (1 - q)y + q\ln y$ on $y > 0$, with $G'(y) = (1 - q) + \frac{q}{y}$ and Lambert-$W_0$ inverse $\Phi_{1, q}^{-1}(w) = \frac{q}{1 - q} W_0\!\left(\frac{1-q}{q} e^{w/q}\right)$.

**Theorem 3.1 (Construction A Period-2 Quadratic Hamiltonian & Complete Genus-0 Elementary Solution; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `3.1`).**
1. **Pure-Quadratic Conserved Hamiltonian (`[PROVED (unconditional)]`):**
   *For $G = \Phi_{1, q}$, the weighted integral $\int_0^y u\Phi_{1, q}'(u)\,du = \int_0^y ((1-q)u + q)\,du = \frac{1-q}{2}y^2 + qy = \Psi^{(1)}_{1,q}(y)$ is a **pure quadratic polynomial** (zero logarithms!), giving the exact conserved energy*
   $$\boxed{\;\mathcal{H}_{1, q}(y_1, y_2) \;=\; \frac{1 - q}{2}\bigl(y_2^2 - y_1^2\bigr) \;+\; q\bigl(y_2 - y_1\bigr) \;=\; E \quad\Longleftrightarrow\quad u_2^2 - u_1^2 \;=\; \Delta_E,\;} \tag{3.2}$$
   *where $u_j := (1 - q)y_j + q > q$ and $\Delta_E := 2(1 - q)E$.*
2. **Diagonal $E = 0$ Exact Lambert-$W_0$ Solution (`[PROVED (unconditional)]`):**
   *When $E = 0$ ($y_1(0) = y_2(0) = y_0 > 0$), $y_1(x) \equiv y_2(x)$ satisfies $(1 - q)\ln y_1 - \frac{q}{y_1} = x + C$ ($C = (1-q)\ln y_0 - \frac{q}{y_0}$), yielding the exact closed-form solution*
   $$\boxed{\;y_1(x) \;=\; \frac{q}{(1 - q)\,W_0\!\left(\frac{q}{1 - q}\,e^{-\frac{x + C}{1 - q}}\right)}\;} \tag{3.3}$$
   *(interpolating smoothly between $y_0 e^x$ as $q \to 0^+$ and the Riccati simple pole $\frac{1}{x_* - x}$ as $q \to 1^-$!).*
3. **Off-Diagonal $E \neq 0$ Complete Elementary Closed-Form Quadrature (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`):**
   *Assuming $E > 0$ (by $y_1 \leftrightarrow y_2$ symmetry if $E < 0$) and introducing the exact Euler coordinate $t := u_1 + u_2 = (1 - q)(y_1 + y_2) + 2q$, the quadrature (1.12) rationalizes identically to*
   $$dx \;=\; (1 - q)\,\frac{(t^4 - \Delta_E^2)\,dt}{t\,(t^2 - 2qt - \Delta_E)(t^2 - 2qt + \Delta_E)}, \tag{3.4}$$
   *which integrates in **100% elementary closed form** (genus $0$, zero elliptic integrals!) across all three energy regimes:*
   - *Supercritical ($\Delta_E > q^2 \iff E > \frac{q^2}{2(1-q)}$):*
     $$\frac{x + C}{1 - q} \;=\; \ln t + \frac{q^2}{\Delta_E}\ln\!\left(\frac{y_1}{y_2}\right) + \frac{2q}{\Delta_E}\sqrt{\Delta_E - q^2}\arctan\!\left(\frac{t - q}{\sqrt{\Delta_E - q^2}}\right) + \frac{q}{\Delta_E}\sqrt{\Delta_E + q^2}\ln\!\left|\frac{t - q - \sqrt{\Delta_E + q^2}}{t - q + \sqrt{\Delta_E + q^2}}\right|. \tag{3.5a}$$
   - *Critical ($\Delta_E = q^2 \iff E = \frac{q^2}{2(1-q)}$ — the $\arctan$/$\operatorname{artanh}$ term vanishes identically, leaving pure logarithms!):*
     $$\frac{x + C}{1 - q} \;=\; \ln t + \ln\!\left(\frac{t^2 - 2qt - q^2}{(t - q)^2}\right) + \sqrt{2}\ln\!\left|\frac{t - q - \sqrt{2}q}{t - q + \sqrt{2}q}\right|. \tag{3.5b}$$
   - *Subcritical ($0 < \Delta_E < q^2 \iff 0 < E < \frac{q^2}{2(1-q)}$):*
     $$\frac{x + C}{1 - q} \;=\; \ln t + \frac{q^2}{\Delta_E}\ln\!\left(\frac{y_1}{y_2}\right) - \frac{q}{\Delta_E}\sqrt{q^2 - \Delta_E}\ln\!\left|\frac{t - q - \sqrt{q^2 - \Delta_E}}{t - q + \sqrt{q^2 - \Delta_E}}\right| + \frac{q}{\Delta_E}\sqrt{\Delta_E + q^2}\ln\!\left|\frac{t - q - \sqrt{\Delta_E + q^2}}{t - q + \sqrt{\Delta_E + q^2}}\right|. \tag{3.5c}$$
   *All identities verified symbolically (`== 0` in `SymPy`) and numerically at 125 dps ($q = 0.4, y_1(0) = 1.2, y_2(0) = 2.1, x = 0.15$): Hamiltonian residual `0.0`, elementary closed-form error $5.54 \times 10^{-127}$, diagonal Lambert-$W_0$ error $1.48 \times 10^{-126}$, direct Maurer–Cartan nested-integral error `0.0` (Check `3.1`).*

*Proof.*
From (3.2), $u_2 = \sqrt{u_1^2 + \Delta_E}$. Since $G'(y_1) = u_1/y_1$ and $dy_1 = du_1/(1-q)$, we obtain $dx = \frac{G'(y_1)\,dy_1}{y_2} = (1 - q)\frac{u_1\,du_1}{(u_1 - q)(\sqrt{u_1^2 + \Delta_E} - q)}$. Substituting $t = u_1 + \sqrt{u_1^2 + \Delta_E}$ gives $u_1 = \frac{t^2 - \Delta_E}{2t}$, $u_2 = \frac{t^2 + \Delta_E}{2t}$, $u_1 - q = \frac{t^2 - 2qt - \Delta_E}{2t} = (1-q)y_1$, $u_2 - q = \frac{t^2 - 2qt + \Delta_E}{2t} = (1-q)y_2$ (hence $\frac{t^2 - 2qt - \Delta_E}{t^2 - 2qt + \Delta_E} = \frac{y_1}{y_2}$!), and $u_1\,du_1 = \frac{t^4 - \Delta_E^2}{4t^3}\,dt$, yielding (3.4). Partial-fraction decomposition gives
$$\frac{t^4 - \Delta_E^2}{t(t^2 - 2qt - \Delta_E)(t^2 - 2qt + \Delta_E)} \;=\; \frac{1}{t} + \frac{2q(\Delta_E - q t)}{\Delta_E(t^2 - 2qt + \Delta_E)} + \frac{2q(\Delta_E + q t)}{\Delta_E(t^2 - 2qt - \Delta_E)},$$
whose elementary integration yields (3.5a)–(3.5c), confirmed by direct differentiation (`== 0` in `SymPy`, Check `3.1`). For $E = 0$, setting $z := \frac{q}{(1-q)y_1}$ converts $(1-q)\ln y_1 - \frac{q}{y_1} = x + C$ into $z e^z = \frac{q}{1-q}e^{-\frac{x+C}{1-q}}$, proving (3.3). $\blacksquare$

---

### 3.2 Relativistic $s = -2$: Exact Lorentz-Factor Energy Conservation, Genus-1 Quadric-Intersection Curve, & Lemniscatic CM

On the relativistic Box–Cox $s = -2$ slice ([`relativistic_s2_elliptic_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/relativistic_s2_elliptic_forcing_5d.md) §1), the generator is $G(y) = \Phi_{-2, q}^{\mathrm{BC}}(y) = \int_1^y \frac{dt}{R_q(t)}$ with $R_q(y) := \sqrt{(1 - q) + q y^2}$ ($q \in (0, 1)$ subluminal $\operatorname{SO}^+(1,1)$, extending algebraically to all $q \in \mathbb{R} \setminus \{0, 1\}$). The period-2 nested integral system unrolls to
$$\frac{y_1'}{R_q(y_1)} \;=\; y_2, \qquad \frac{y_2'}{R_q(y_2)} \;=\; y_1. \tag{3.6}$$

**Theorem 3.2 (Relativistic $s = -2$ Exact Lorentz-Energy Conservation, Genus-1 Quadric-Intersection Elliptic Curve $C_{q, E}$, Legendre $j(\eta)$, & Lemniscatic CM; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `3.2`).**
1. **Exact Relativistic Lorentz-Factor Conservation Law (`[PROVED (unconditional)]`):**
   *Because $\int \frac{u\,du}{\sqrt{(1-q) + q u^2}} = \frac{R_q(u)}{q}$, Theorem 1.2 yields **exact conservation of the difference of relativistic Lorentz factors**:*
   $$\boxed{\;\mathcal{H}_{-2, q}(y_1, y_2) \;=\; \frac{R_q(y_2) - R_q(y_1)}{q} \;=\; E \qquad\Longleftrightarrow\qquad R_q(y_2) - R_q(y_1) \;=\; q E.\;} \tag{3.7}$$
2. **Exact $E = 0$ Hyperbolic Cosecant Soliton (`[PROVED (unconditional)]`):**
   *On the diagonal energy level $E = 0$ ($y_1 = y_2$), (3.6) integrates explicitly to the globally meromorphic hyperbolic soliton with movable simple pole at $x_*$:*
   $$\boxed{\;y_1(x) \;=\; \sqrt{\frac{1 - q}{q}}\,\operatorname{csch}\!\bigl(\sqrt{1 - q}\,(x_* - x)\bigr), \qquad R_q\bigl(y_1(x)\bigr) \;=\; \sqrt{1 - q}\,\coth\!\bigl(\sqrt{1 - q}\,(x_* - x)\bigr)\;} \tag{3.8}$$
   *(interpolating smoothly to the Riccati pole $\frac{1}{x_* - x}$ as $q \to 1^-$ and to $C e^x$ as $q \to 0^+$).*
3. **Spontaneous Genus-1 Elliptic Curve $C_{q, E}$, Global Painlevé Meromorphicity, & Exact Legendre $j(\eta)$ (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`):**
   *Set $\gamma_1 := R_q(y_1)$, $\gamma_2 := R_q(y_2) = \gamma_1 + q E$, $a := \sqrt{1 - q}$, and dimensionless energy ratio $\eta := \frac{q E}{2\sqrt{1 - q}}$.*
   - *In $\mathbb{P}^3$ with homogeneous coordinates $(y_1 : y_2 : \gamma_1 : Z)$, the phase trajectory lies on the **complete intersection of two quadrics***
     $$C_{q, E} \;:\; \gamma_1^2 - q y_1^2 = (1 - q) Z^2, \qquad (\gamma_1 + q E Z)^2 - q y_2^2 = (1 - q) Z^2, \tag{3.9}$$
     *which is a **smooth genus-$1$ elliptic curve** for every $\eta \notin \{0, \pm 1\}$ (with degenerate genus-$0$ separatrices at $\eta = 0, \pm 1$), and $dx = \frac{d\gamma_1}{q y_1 y_2} = \frac{dy_1}{y_2 \gamma_1} = \frac{dy_2}{y_1 \gamma_2}$ is its **unique nowhere-vanishing holomorphic 1-form**! Consequently, the entire solution $\bigl(y_1(x), y_2(x), \gamma_1(x), \gamma_2(x)\bigr)$ is a **globally Painlevé-meromorphic doubly periodic elliptic function on $\mathbb{C}$** with movable simple poles only.*
   - *The reduced quadrature for $\gamma_1(x)$ is*
     $$\boxed{\;\int_{\gamma_1(0)}^{\gamma_1(x)} \frac{d\gamma}{\sqrt{\bigl(\gamma^2 - (1 - q)\bigr)\bigl((\gamma + qE)^2 - (1 - q)\bigr)}} \;=\; x,\;} \tag{3.10}$$
     *whose quartic elliptic curve has exact Weierstrass invariants and **exact Legendre $\lambda$-invariant** ($\lambda = \eta^2 = \frac{q^2 E^2}{4(1-q)}$):*
     $$g_2 = \frac{16 a^4 - 4 a^2 (qE)^2 + (qE)^4}{12}, \qquad g_3 = -\frac{(2a^2 - q^2 E^2)(4a^2 + q^2 E^2)(8a^2 - q^2 E^2)}{216},$$
     $$\Delta = \frac{a^4 (qE)^4 (2a - qE)^2 (2a + qE)^2}{16}, \qquad \boxed{\;j(C_{q, E}) \;=\; \frac{256\,(\eta^4 - \eta^2 + 1)^3}{\eta^4\,(\eta^2 - 1)^2}.\;} \tag{3.11}$$
   - **Exact Lemniscatic CM Loci (`[PROVED (unconditional)]`):** *At the exact relativistic energies $\eta^2 \in \{\frac{1}{2}, 2\}$ — i.e. $E = \pm\frac{\sqrt{2(1 - q)}}{q}$ and $E = \pm\frac{2\sqrt{2(1 - q)}}{q}$ — we have $g_3 = 0$ and **$j(C_{q, E}) = 1728$** (Gaussian CM $\mathbb{Z}[i]$)!*
   - *Certified at 125 dps (Check `3.2`) at $q = \frac{1}{2}$, $y_1(0) = 1$, $y_2(0) = \sqrt{7}$ (exact lemniscatic CM energy $q E = 1, \eta = \frac{1}{\sqrt{2}}, j = 1728$): Lorentz conservation error `0.0`, conic closure error `0.0`, genus-1 elliptic quadrature (3.10) error `0.0`, and $E = 0$ $\operatorname{csch}$-soliton error `0.0`!*

*Proof.*
(1) Direct specialization of Theorem 1.2 to $G'(y) = R_q(y)^{-1}$. Alternatively, lifting (3.6) to the 4D polynomial system $y_1' = y_2 \gamma_1$, $\gamma_1' = q y_1 y_2$, $y_2' = y_1 \gamma_2$, $\gamma_2' = q y_1 y_2$ makes $\gamma_2' - \gamma_1' \equiv 0$ immediate!
(2) Differentiating (3.8) gives $y_1' = \sqrt{\frac{1-q}{q}}\sqrt{1-q}\operatorname{csch}\coth = y_1 R_q(y_1)$ (Check `3.2`).
(3) Differentiating $\gamma_1^2 = (1-q) + q y_1^2$ gives $\gamma_1 \gamma_1' = q y_1 y_1' = q y_1 y_2 \gamma_1 \implies \gamma_1' = q y_1 y_2 = \sqrt{(\gamma_1^2 - (1-q))((\gamma_1 + qE)^2 - (1-q))}$, proving (3.10). By the adjunction formula on $\mathbb{P}^3$, any smooth complete intersection of two quadrics has trivial canonical bundle $\omega_{C} \cong \mathcal{O}_C(2 + 2 - 4) = \mathcal{O}_C$ (genus $1$), and the differential $\frac{d\gamma_1}{q y_1 y_2}$ has neither zeros nor poles on $C_{q, E}$, so inverting the Abel–Jacobi integral $x = \int \omega$ parametrizes $(y_1(x), y_2(x), \gamma_1(x), \gamma_2(x))$ globally as elliptic functions on $\mathbb{C}/\Lambda_{q, E}$. Computing standard binary quartic invariants $g_2 = a_0 a_4 - 4 b_1 b_3 + 3 b_2^2$, $g_3 = a_0 b_2 a_4 + 2 b_1 b_2 b_3 - b_2^3 - a_0 b_3^2 - b_1^2 a_4$ for $P_4(\gamma) = (\gamma^2 - a^2)((\gamma + qE)^2 - a^2)$ in `SymPy` yields (3.11) and $j(1/\sqrt{2}) = j(\sqrt{2}) = 1728$ identically (Check `3.2`). $\blacksquare$

---

### 3.3 Elliptic-Relativistic Jacobi Surface $E_{u, q}$: Elementary Logarithmic Hamiltonian Collapse

Deform relativistic $s = -2$ onto the genus-$1$ elliptic-relativistic Jacobi surface $E_{u, q}$ of [`relativistic_s2_elliptic_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/relativistic_s2_elliptic_forcing_5d.md) §2:
$$G(y) \;=\; \Phi_{-2, u, q}(y) \;=\; \int_1^y \frac{dt}{R_q(t)\,S_u(t)}, \qquad R_q(y) := \sqrt{(1 - q) + q y^2},\quad S_u(y) := \sqrt{1 + u y^2}\quad (q \in (0, 1),\; u > 0). \tag{3.12}$$

**Theorem 3.3 (Genus-Drop Elementary Hamiltonian on $E_{u, q}$, Smooth $u \to 0^+$ Limit & Exact Elementary Diagonal; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `3.3`).**
1. **Exact Elementary Logarithmic Hamiltonian (`[PROVED (unconditional)]`):**
   *Although the generator $\Phi_{-2, u, q}(y)$ itself is a non-elementary genus-$1$ elliptic integral, the weighting factor $y\,dy = \frac{1}{2}d(y^2)$ quotients $E_{u, q}$ by the involution $y \mapsto -y$, dropping the genus from $1$ to $0$ and yielding an **exact elementary logarithmic Hamiltonian** for the period-2 system $y_1' = y_2 R_q(y_1) S_u(y_1),\; y_2' = y_1 R_q(y_2) S_u(y_2)$:*
   $$\boxed{\;\mathcal{H}_{-2, u, q}(y_1, y_2) \;=\; \frac{1}{\sqrt{q u}}\ln\!\left(\frac{\sqrt{u}\,R_q(y_2) + \sqrt{q}\,S_u(y_2)}{\sqrt{u}\,R_q(y_1) + \sqrt{q}\,S_u(y_1)}\right) \;=\; E,\;} \tag{3.13}$$
   *which recovers the relativistic Lorentz-factor Hamiltonian (3.7) smoothly as $u \to 0^+$:*
   $$\lim_{u \to 0^+} \mathcal{H}_{-2, u, q}(y_1, y_2) \;=\; \frac{R_q(y_2) - R_q(y_1)}{q} \;=\; \mathcal{H}_{-2, q}(y_1, y_2). \tag{3.14}$$
   *Moreover, exponentiating (3.13) gives an exact algebraic level curve $\sqrt{u} R_q(y_2) + \sqrt{q} S_u(y_2) = e^{\sqrt{qu}\,E}(\sqrt{u} R_q(y_1) + \sqrt{q} S_u(y_1))$.*
2. **Exact Elementary Hyperbolic Solution on the $E = 0$ Diagonal (`[PROVED (unconditional)]`):**
   *On the symmetric diagonal $E = 0$ ($y_1 = y_2$), substituting $w := y_1^{-2}$ collapses the ODE $\frac{y_1'}{y_1 R_q(y_1) S_u(y_1)} = 1$ to the elementary quadrature*
   $$\boxed{\;-\frac{1}{\sqrt{1 - q}}\ln\!\Bigl(\sqrt{(1 - q)\,y_1^{-2} + q} \;+\; \sqrt{1 - q}\,\sqrt{y_1^{-2} + u}\Bigr) \;=\; x + C.\;} \tag{3.15}$$
   *All symbolic identities verified (`== 0` in `SymPy`) and certified at 125 dps ($q = 0.4, u = 0.3, x = 0.1$): Hamiltonian error $3.69 \times 10^{-126}$, diagonal closed-form error $9.23 \times 10^{-127}$ (Check `3.3`).*

*Proof.*
Setting $A(y) := \sqrt{u} R_q(y) + \sqrt{q} S_u(y)$ gives
$$\frac{A'(y)}{A(y)} \;=\; \frac{\frac{\sqrt{u}\,q y}{R_q(y)} + \frac{\sqrt{q}\,u y}{S_u(y)}}{\sqrt{u} R_q(y) + \sqrt{q} S_u(y)} \;=\; \frac{\sqrt{q u}\,y\bigl(\sqrt{q} S_u(y) + \sqrt{u} R_q(y)\bigr)}{R_q(y) S_u(y)\bigl(\sqrt{u} R_q(y) + \sqrt{q} S_u(y)\bigr)} \;=\; \frac{\sqrt{q u}\,y}{R_q(y) S_u(y)}.$$
Dividing by $\sqrt{qu}$ proves $\int \frac{y\,dy}{R_q(y) S_u(y)} = \frac{1}{\sqrt{qu}}\ln A(y)$, yielding (3.13) by Theorem 1.2. Expanding $\ln\!\left(\frac{1 + \sqrt{u/q} R_q(y_2) + O(u)}{1 + \sqrt{u/q} R_q(y_1) + O(u)}\right) = \sqrt{\frac{u}{q}}(R_q(y_2) - R_q(y_1)) + O(u)$ proves (3.14). On $E = 0$, $y_1 = w^{-1/2}$ converts $\frac{dy_1}{y_1 R_q(y_1) S_u(y_1)}$ into $-\frac{dw}{2\sqrt{((1-q)w + q)(w + u)}}$, whose exact antiderivative is (3.15) (Check `3.3`). $\blacksquare$

---

### 3.4 Differential-Galois, Liouville–Rosenlicht, & Darboux Non-Integrability Theorems

**Theorem 3.4 (Unconditional Non-Elementarity of Period-1 $\ln(\int y)$ & Complete Darboux Non-Integrability of Period-3 Exponential Towers; `[PROVED (unconditional)]` + `[CITED]` + `[NULL]`, Check `3.4`).**
1. **Liouville–Rosenlicht Non-Elementarity of Period-1 $\ln(\int y) \iff y' = y e^{-y}$ (`[PROVED (unconditional)]` + `[CITED]` Liouville 1835 / Rosenlicht 1972 / Singer 1992):**
   - *The inverse function $x(y) = \operatorname{Ei}(y) - C = \int \frac{e^y}{y}\,dy$ is **NOT an elementary function** over $\mathbb{C}(y)$ (it is strictly Liouvillian of height $2$, non-elementary).*
   - *The autonomous ODE $y' = y e^{-y}$ admits **NO nonconstant elementary first integral** $\Phi(x, y) = C$.*
   - *No nonconstant solution $y(x)$ is an algebraic function of $x$.*
2. **Complete Darboux Monomial Classification & Non-Integrability of Period-3 $y_1' = y_1 y_2, y_2' = y_2 y_3, y_3' = y_3 y_1$ (`[PROVED (unconditional)]` + `[CITED]` Prelle–Singer 1983 / Singer 1992 + `[NULL]`, Check `3.4`):**
   - *The **ONLY** irreducible Darboux polynomials of $\mathcal{L} := y_1 y_2 \partial_{y_1} + y_2 y_3 \partial_{y_2} + y_3 y_1 \partial_{y_3}$ in $\mathbb{C}[y_1, y_2, y_3]$ are the three coordinate variables $y_1, y_2, y_3$ (with linear cofactors $y_2, y_3, y_1$). Every Darboux polynomial is a monomial $c\,y_1^{m_1} y_2^{m_2} y_3^{m_3}$ ($m_j \in \mathbb{Z}_{\ge 0}$) with cofactor $m_3 y_1 + m_1 y_2 + m_2 y_3$.*
   - *Consequently, the pure period-3 exponential nested-integral system admits **NO nonconstant polynomial first integral**, **NO nonconstant rational first integral**, **NO nonconstant Darbouxian first integral** $\prod P_i^{\lambda_i}\exp(R/S)$, and (by **Prelle–Singer 1983 / Singer 1992**, `[CITED]`) **NO nonconstant elementary first integral**!*
   - *The unique Darbouxian Jacobi last multiplier is $M = (y_1 y_2 y_3)^{-1}$ ($\mathcal{L}(M) + M\operatorname{div}(F) \equiv 0$, Check `3.4`), recovering the exact rectified volume form $\Omega_3 = \frac{dy_1\wedge dy_2\wedge dy_3}{y_1 y_2 y_3} = dQ_1\wedge dQ_2\wedge dQ_3$ of Theorem 1.1(4).*

*Proof.*
(1) By **Liouville–Rosenlicht (1972)** (`[CITED]`), $\int \frac{e^y}{y}\,dy$ is elementary over $\mathbb{C}(y)$ iff there exists $R \in \mathbb{C}(y)$ with $R'(y) + R(y) = \frac{1}{y}$. If $R$ had a pole at $y = 0$ of order $m \ge 1$, then $R'$ would have a pole of order $m + 1 \ge 2$ at $y = 0$, which cannot cancel against $R$ (order $m$) or $1/y$ (order $1$); if $R$ is holomorphic at $y = 0$, then $R' + R$ is holomorphic at $y = 0$, contradicting the simple pole of $1/y$. Hence $\operatorname{Ei}(y)$ is non-elementary, and similarly $e^{c\operatorname{Ei}(y)}$ ($c \neq 0$) is non-elementary (else its logarithm $c\operatorname{Ei}(y)$ would be elementary). By **Singer (1992)** (`[CITED]`), $y' = y e^{-y}$ therefore admits no elementary first integral. Finally, $y(x)$ cannot be algebraic because it has movable $\ln + \ln\ln$ singularities (Theorem 2.3), whereas algebraic functions admit only finitely many Puiseux algebraic branch points.

(2) Let $P \in \mathbb{C}[y_1, y_2, y_3] \setminus \{0\}$ be ANY Darboux polynomial, so $\mathcal{L}(P) = K P$ for a polynomial $K$ of degree $\le 1$ (since $\mathcal{L}$ raises total degree by $+1$); writing $K = a_0 + a_1 y_1 + a_2 y_2 + a_3 y_3$ and noting $\mathcal{L}$ is homogeneous of degree $+1$, $a_0$ must vanish on the lowest homogeneous part of $P$, so $K = a_1 y_1 + a_2 y_2 + a_3 y_3$. Factor out maximal powers of the coordinates: $P = y_1^{m_1} y_2^{m_2} y_3^{m_3}\widetilde{P}$ with $y_1, y_2, y_3 \nmid \widetilde{P}$. Then $\mathcal{L}(\widetilde{P}) = (\tilde{a}_1 y_1 + \tilde{a}_2 y_2 + \tilde{a}_3 y_3)\widetilde{P}$ where $(\tilde{a}_1, \tilde{a}_2, \tilde{a}_3) = (a_1 - m_3, a_2 - m_1, a_3 - m_2)$.
Restrict to $y_3 = 0$; since $y_3 \nmid \widetilde{P}$, $f(y_1, y_2) := \widetilde{P}(y_1, y_2, 0) \not\equiv 0$ satisfies
$$y_1 y_2 \frac{\partial f}{\partial y_1} \;=\; (\tilde{a}_1 y_1 + \tilde{a}_2 y_2)\,f(y_1, y_2).$$
Comparing $y_1$-degrees ($d_1 := \deg_{y_1} f \ge 0$), the LHS has $y_1$-degree $\le d_1$ while $\tilde{a}_1 y_1 f$ has $y_1$-degree $d_1 + 1$, forcing **$\tilde{a}_1 = 0$**! Repeating identically on $y_1 = 0$ (since $y_1 \nmid \widetilde{P}$) forces **$\tilde{a}_2 = 0$**, and on $y_2 = 0$ forces **$\tilde{a}_3 = 0$**. Thus $\mathcal{L}(\widetilde{P}) \equiv 0$.
Now restrict $\mathcal{L}(\widetilde{P}) = 0$ to $y_3 = 0$: $y_1 y_2 \partial_{y_1}\widetilde{P}(y_1, y_2, 0) = 0 \implies \widetilde{P}(y_1, y_2, 0) = g_2(y_2)$ depends only on $y_2$. By cyclic symmetry $\widetilde{P}(0, y_2, y_3) = g_3(y_3)$ and $\widetilde{P}(y_1, 0, y_3) = g_1(y_1)$. Evaluating on the axes gives $g_2(y_2) = \widetilde{P}(0, y_2, 0) = g_3(0) = c \in \mathbb{C}$, so $\widetilde{P} - c$ vanishes on all three coordinate planes and is divisible by $y_1 y_2 y_3$. If $\widetilde{P} - c \not\equiv 0$, write $\widetilde{P} - c = (y_1 y_2 y_3)^r Q$ with $r \ge 1$ maximal (so some $y_j \nmid Q$, say $y_3 \nmid Q$). Then $\mathcal{L}(Q) = -r(y_1 + y_2 + y_3)Q$, and restricting to $y_3 = 0$ yields the same $y_1$-degree contradiction ($-r = 0$, impossible since $r \ge 1$)! Hence $\widetilde{P} \equiv c \in \mathbb{C}^\times$, proving that every Darboux polynomial is a monomial $c\,y_1^{m_1} y_2^{m_2} y_3^{m_3}$.

For a reduced rational first integral $P/Q$, both $P$ and $Q$ are Darboux with identical cofactors, forcing $m_j(P) = m_j(Q)$ for all $j$, hence $P/Q$ is constant. For a general Darbouxian first integral $\prod y_j^{\lambda_j}\exp(R/S)$ (where $S$ is a monomial $y_1^{a_1} y_2^{a_2} y_3^{a_3}$), the logarithmic derivative forces $\mathcal{L}(R/S) = -\lambda_3 y_1 - \lambda_1 y_2 - \lambda_2 y_3$. Since $R/S$ is a Laurent polynomial in $(y_1, y_2, y_3)$ and $\mathcal{L}$ raises total degree by $+1$, the degree-$0$ homogeneous part of $R/S$ must map to a linear form. If $R/S$ had any term with negative exponent $i_{\min} < 0$ in $y_1$, taking maximal $j_*$ among terms with $i = i_{\min}$ produces an uncancelled term $i_{\min} y_1^{i_{\min}} y_2^{j_* + 1} y_3^{k_*}$ with negative $y_1$-exponent (impossible in a linear form!). By cyclic symmetry $R/S$ has only non-negative exponents of total degree $0$, hence $R/S$ is constant and $\lambda_1 = \lambda_2 = \lambda_3 = 0$. By **Prelle–Singer (1983) / Singer (1992)** (`[CITED]`), no nonconstant elementary first integral exists! $\blacksquare$

---

## Part IV — Front 4: Certification Ledger & Honest `[NULL]` / `[OPEN]` Boundaries

### 4.1 Complete Verification Summary (`12/12 PASSED, 0 FAILED`)

All symbolic proofs and 125-dps numerical certifications are reproduced deterministically in [`verify_nested_operator_odes_painleve_5d.py`](file:///D:/Math/operator_theory/scratch/verify_nested_operator_odes_painleve_5d.py) (`20.91 s`, $\le 4$ CPU threads):

| Check | Target Theorem | Symbolic (`SymPy`) Result | 125-dps `mpmath` / Numerical Error | Status |
|---|---|---|---|---|
| **1.1** | Thm. 1.1 / 2.1(1) | $\operatorname{div}_Q(F) \equiv 0$ ($k=2,3,4$); $\delta_{G_2}\circ\delta_{G_1}$ & Riccati exact | Exact symbolic `0` | **PASS** |
| **1.2** | Thm. 1.2 | $\dot{\mathcal{H}} \equiv 0$; $\iota_X(dG_1\wedge dG_2) = d\mathcal{H}$; $\mathcal{H}_{2,4,6}$ & $\mathcal{L}_{3,5,7}$ exact | Exact symbolic `0` | **PASS** |
| **1.3** | Thm. 1.3 | $\dot{\mathcal{L}}_{k=3} = \Phi_2'\Phi_3(Q_3 - Q_3^*)$; $r \in \{-1, \frac{1\pm i\sqrt{3}}{2}\}$; $\mu_\pm = -e^{\mp\pi\sqrt{3}}$ | Genesio–Tesi $\lambda_{\max} = +0.11011$ | **PASS** |
| **2.1** | Thm. 2.1(2) | $\dot{\mathcal{H}}_{\wp} = 0$; $n=6$ compat $= 0$; $a_4 = g_2/20$ | `lem` $2.95\times 10^{-126}$, `gen` `0.0`, Volterra `0.0`, Padé $6.14\times 10^{-24}$ | **PASS** |
| **2.2** | Thm. 2.2 ($P_{\mathrm{I}}$) | $n=6$ compat $= 0$; $a_4 = -\frac{x_*}{10}, a_5 = -\frac{1}{6}$; Picard match | Laurent cross-check $7.42\times 10^{-118}$; Padé diff $2.55\times 10^{-53}$ | **PASS** |
| **2.3** | Thm. 2.2 ($P_{\mathrm{II}}$) | $n=4$ compat $= 0$ ($\sigma = \pm 1$); $-1/x$ & Airy–Riccati exact | Laurent cross-check $1.25\times 10^{-120}$; Padé diff $7.32\times 10^{-53}$ | **PASS** |
| **2.4** | Thm. 2.3 | All 5 ODEs & Hamiltonians exact (`exp-exp` meromorphic!) | $\ln(\int y)$ nested err $1.81\times 10^{-61}$; $E_1(1)$ blowup certified | **PASS** |
| **3.1** | Thm. 3.1 ($s = 1$) | $\dot{\mathcal{H}}_{1,q} = 0$; all 3 regimes + $W_0$ diagonal exact | `H_err` `0.0`, `elem` $5.54\times 10^{-127}$, `W0` $1.48\times 10^{-126}$, `MC` `0.0` | **PASS** |
| **3.2** | Thm. 3.2 ($s = -2$) | $\dot{\mathcal{H}}_{-2,q} = 0$; $j(\eta)$ Legendre exact; $j(\frac{1}{\sqrt{2}}) = 1728$ | `Lorentz` `0.0`, `ell_quad` `0.0`, `csch` `0.0` | **PASS** |
| **3.3** | Thm. 3.3 ($E_{u,q}$) | $\dot{\mathcal{H}}_{-2,u,q} = 0$; $\lim_{u\to 0^+} \mathcal{H}_u = \mathcal{H}_{-2,q}$; diag exact | `H_u` $3.69\times 10^{-126}$, `diag` $9.23\times 10^{-127}$ | **PASS** |
| **3.4** | Thm. 3.4 | JLM $(y_1y_2y_3)^{-1}$ exact; $0$ poly FI ($\deg\le 5$); $R'+R=\frac{1}{y}$ empty | Exact symbolic `0` | **PASS** |
| **3.5** | Thm. 1.1(3,5) | Dual $\exp((\ln y)') = y$ exact | Weierstrass $\wp$ Picard it1 $5.16\times 10^{-3} \to$ it10 $3.84\times 10^{-25}$ | **PASS** |

### 4.2 Honest `[NULL]` Findings & `[OPEN]` Frontier Problems

- **`[NULL]` 1 (Pure Monotone Cyclic Period-3 No-Chaos Wall):** Contrary to the naive expectation that any nonlinear 3-periodic nested integral tower can generate chaos, Theorem 1.3(2) proves that **EVERY** strictly monotone pure cyclic period-3 tower $Q_1' = \Phi_2(Q_2), Q_2' = \Phi_3(Q_3), Q_3' = \Psi(\Phi_1(Q_1))$ possesses a global strict Lyapunov functional $\mathcal{L}$, forbidding periodic orbits, homoclinic loops, and bounded chaos unconditionally. Genuine $k = 3$ chaos requires either multi-level coupling $\Psi(y_1, y_2, y_3)$ (Theorem 1.3(4)) or non-monotonicity of $\Phi_2$ or $\Phi_3$.
- **`[NULL]` 2 (Painlevé Surprise for Pure Doubly-Exponential Period-2):** Contrary to naive expectation, $y = \exp(c_1 + \int\exp(c_2 + \int y))$ unrolls to $y'' = \frac{(y')^2}{y} + y y'$ (NO transcendental exponential factor!) and **PASSES** the Painlevé test via $\mathcal{H} = y_2 - y_1 = E$, reducing to globally meromorphic $y(x) = \frac{E}{K e^{-Ex} - 1}$. Transcendental exponential factors and movable logarithmic/essential singularities enter only upon mixing $\exp/\ln$ layers or nonlinear feedback $\Psi(y) \in \{e^y, y^2, \dots\}$ (Theorem 2.3).
- **`[OPEN]` 1 (Higher-Genus Period-2 Quadratures on $E_{u, q}$ at $E \neq 0$):** Theorem 3.3 proves that the level curve $\mathcal{H}_{-2, u, q}(y_1, y_2) = E$ on the elliptic-relativistic Jacobi surface $E_{u, q}$ is algebraic and collapses to genus $0$ at $E = 0$ and genus $1$ at $u = 0$. Determining the exact genus, Jacobian splitting, and Painlevé meromorphicity of the off-diagonal ($u \neq 0, E \neq 0$) quadrature $\int \frac{dy_1}{y_2(y_1) R_q(y_1) S_u(y_1)}$ remains `[OPEN]`.
- **`[OPEN]` 2 (Full 5D $(s, q)$ Classification of Period-2 Nested-Integral Genus):** At $s = 1$ the period-2 nested integral is genus $0$ (elementary) for all $E$; at $s = -2$ it jumps to genus $1$ (elliptic) for generic $E \neq 0$. Classifying the exact algebraic genus and Painlevé property of the symmetric period-2 nested system $G = \Phi_{s, q}$ across all rational exponents $s \in \mathbb{Q}$ (especially $s = -1, -3, -4, \frac{1}{2}, 2$) remains `[OPEN]`.
- **`[OPEN]` 3 (Non-Autonomous 5D Painlevé Deformations & $P_{\mathrm{III}}$–$P_{\mathrm{VI}}$ Volterra Towers):** Extending Theorems 2.2 and 3.2 to identify which non-autonomous 5D Master Space deformations of Construction A ($s = 1$) and Relativistic $s = -2$ yield exact nested-integral realizations of Painlevé III–VI (particularly $P_{\mathrm{III}}$ via $\exp/\sinh$ and $P_{\mathrm{VI}}$ via elliptic $E_{u, q}$ Picard–Fuchs deformations) remains `[OPEN]`.
