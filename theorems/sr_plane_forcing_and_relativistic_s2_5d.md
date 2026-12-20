# 2D $(s, r)$-Plane Transcendence Forcing Theory & the Relativistic $s = -2$ Lorentz Slice of Ethan Louderback's 5D Master Space $\mathcal{M}_5$

> *Direct foundations:* [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) (Part II: Universal Rational $s$-Axis Theorem $s \in \{-2, -1, 0\}$, relativistic $s = -2$ $\operatorname{arsinh}$-addition law, Bernoulli KL monotonicity, and Open Problem 2) and [`pi_pi_epi_5d_tensor_bridge.md`](file:///D:/Math/operator_theory/theorems/pi_pi_epi_5d_tensor_bridge.md) (Part I: 5-line strict concavity Strip-1/Strip-2 curve theorems and 2-term miracles on $\{e\pi, e[2+q]\pi\}$ and $\{e[1+q_1]e, e[1+q_2]e\}$).  
> *Verification script:* [`verify_sr_plane_forcing_and_relativistic_s2_5d.py`](file:///D:/Math/operator_theory/scratch/verify_sr_plane_forcing_and_relativistic_s2_5d.py) (**14/14 checks PASSED, 0 FAILED in $10.16\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` algebraic/Lorentz/resultant proofs + 140-dps `mpmath` certifications giving $\ge 120$ exact certified digits across 90 $(pair, s, q)$ atlas entries with max relative residual $4.20 \times 10^{-134}$).

**Date:** 2026-12-20  
**Scope:** Develops the complete **2D $(s, r)$-Plane Transcendence Forcing Theory** and **Relativistic $s = -2$ Lorentz Geometry** across four coupled fronts:
1. **Front 1 (Part I — Relativistic $s = -2$ Lorentz Group Law, Higher Strips & 3-Slice Atlas):** Proves that $(\mathbb{R}, A_{-2, q}^{\mathrm{BC}})$ is a **global real algebraic 1D Lie group** isomorphic to $\operatorname{SO}^+(1, 1)$ and Einstein relativistic velocity addition, with exact closed-form square-root radical law, global algebraic inverse, symmetric **hyperbola** level curves, diagonal biquadratic + Strip-2 square root, **Chebyshev–Lucas Strip-2 law** $M_{-2, q}^{\mathrm{BC}}(a, n) = T_n(\gamma_q) + \frac{w_q}{\sqrt{q}} U_{n-1}(\gamma_q)$, exact **Strip-2 Rational-vs-Irrational Gelfond–Schneider Dichotomy**, **Strip-3 Height-3 Relativistic Tetration Transcendence** alongside the exact **Pell–NSW Integer Sub-Semigroup Exception** $\{1, 7, 41, 239, 1393, \dots\}$, and a complete side-by-side comparison of $s \in \{0, -1, -2\}$ (catching the subtle irrational-$q$ breakdown of $s = 0$!).
2. **Front 2 (Part II — 2D $(s, r)$-Plane Universal Transcendence Forcing Theorem & Resolution of Open Problem 2):** Proves **zero-exception 2-point algebraic collapse** across ALL 6 pairs of the infinite 2D algebraic grid $\mathcal{G}_{\mathrm{alg}} = (\{-2, -1\} \times ((0, 1)\cap\overline{\mathbb{Q}})) \cup (\{0\} \times ((0, 1)\cap\mathbb{Q}))$, yielding the **2D Universal Cross-Grid Forcing Theorem** (zero assumptions on $(a, b)$!), proves the **Global KL Jacobian Positivity Theorem** $\det\frac{\partial(A_{s_1}, A_{s_2})}{\partial(a, b)} > 0$ on $\{1 < a < b\}$ with sharp 2-hit transcendental witnesses on $(-1, 1)$ and $(-4, 1)$, proves exact ceilings on $\{-2, -1, 0, s_*\}$ ($\le 2$, sharp) and $\mathcal{G}_{\mathrm{alg}} \cup \{s = 1\}$ ($\le 3$ general, $\le 2$ for $(\pi, \pi)$ and $(\pi, e^\pi)$, $\le 1$ for $(e, e)$!), refutes global $s$-axis convexity/concavity (`[NULL]` via sigmoid inflection $s_{\mathrm{infl}} \approx -0.7969$ on $(e, \pi)$), and delineates the exact remaining `[OPEN]` frontier for $\ge 3$ hits inside $\mathbb{Q} \setminus \{-2, -1, 0\}$.
3. **Front 3 (Part III — Infinite 2-Term Miracles, Individual Diagonal/Nesterenko Transcendence, Six Exponentials & Effective Separation Bounds):** Generalizes Schneider's $\{e+\pi, e\pi\}$ theorem into a **2-parameter infinite family of unconditional 2-term disjunctions** on $(e, \pi), (\gamma, \pi), (G, \pi), (e, \gamma), (e, G)$ (needing ZERO irrationality assumptions on $\gamma$ or $G$!), proves **individual unconditional transcendence** across ALL of $\mathcal{G}_{\mathrm{alg}}$ for $(\pi, e^\pi)$ (via Nesterenko 1996) and for diagonals $(e, e), (\pi, \pi)$, proves **Six Exponentials 3-term Strip-2 transcendence** at arbitrary irrational exponents $b \in \{e, \pi, \zeta(3)\}$, and derives explicit effective quadratic-in-$e^2/\pi^2$ and MVT 2-logarithm separation pullbacks.
4. **Front 4 (Part IV — 120-dps Certified 2D $(s, q)$-Atlas):** Certifies 90 landmark values across 6 pairs $\times$ 5 curvatures $s \in \{-4, -2, -1, 0, 1\}$ $\times$ 3 ranks $q \in \{\frac{1}{4}, \frac{1}{2}, \frac{3}{4}\}$ to $\ge 120$ exact digits, including the closed-form $\operatorname{artanh}+\arctan$ formula for $s = -4$ at arbitrary $q \in (0, 1)$.

---

## 0. Epistemic Provenance Legend, Cited Theorems, and Executive Summary

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph using elementary/algebraic/differential/Galois methods and explicitly named proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Complete proof assuming an explicitly named open conjecture (e.g., Schanuel's Conjecture). |
| **`[PROVED (computer-assisted)]`** | Proof incorporating exact `SymPy` symbolic identities/resultants or high-precision certified numerical verification in [`verify_sr_plane_forcing_and_relativistic_s2_5d.py`](file:///D:/Math/operator_theory/scratch/verify_sr_plane_forcing_and_relativistic_s2_5d.py). |
| **`[CITED]`** | Named proved theorem from the published literature (§0.2) or verified repository theorems. |
| **`[NUMERICAL]`** | High-precision 140-dps `mpmath` certification ($\ge 120$ exact digits); never substitutes for a transcendence proof. |
| **`[NULL]`** | Proved impossibility, degeneracy locus, global convexity refutation, or algebraic-closure exception. |
| **`[OPEN]`** | Open mathematical problem sharply delineated by this work (never overclaiming transcendence of $\pi^\pi, e+\pi, \gamma, G$). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Statement & Exact Scope | Provenance |
|---|---|---|
| **Hermite–Lindemann (1882)** | For every $\beta \in \overline{\mathbb{Q}}^\times$, $e^\beta \notin \overline{\mathbb{Q}}$ (in particular $e, \pi \notin \overline{\mathbb{Q}}$). | `[CITED]` |
| **Gelfond–Schneider (1934)** | For every $\alpha \in \overline{\mathbb{Q}} \setminus \{0, 1\}$ and $\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$, $\alpha^\beta \notin \overline{\mathbb{Q}}$. | `[CITED]` |
| **Baker (1966)** | If $\ln\alpha_1, \dots, \ln\alpha_n$ ($\alpha_j \in \overline{\mathbb{Q}}^\times$) are $\mathbb{Q}$-linearly independent, then $1, \ln\alpha_1, \dots, \ln\alpha_n$ are $\overline{\mathbb{Q}}$-linearly independent. | `[CITED]` |
| **Six Exponentials (Lang / Ramachandra 1966)** | If $\{x_1, x_2\} \subset \mathbb{C}$ and $\{y_1, y_2, y_3\} \subset \mathbb{C}$ are each $\mathbb{Q}$-linearly independent, then at least one of the six numbers $e^{x_i y_j}$ ($1 \le i \le 2, 1 \le j \le 3$) is transcendental. | `[CITED]` |
| **Nesterenko (1996)** | $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(1/4)) = 3$; in particular $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi) = 2$ unconditionally. | `[CITED]` |
| **Mahler (1932) / Baker (1965)** | Effective transcendence measure of $e$ and $e^2$: for fixed degree $D$ and any nonzero $P \in \mathbb{Z}[X]$ of degree $\le D$ and height $H$, $|P(e^2)| > H^{-D - c(D)/\ln\ln H}$ (hence $|P(e^2)| > c_\varepsilon H^{-D - \varepsilon}$ for all $\varepsilon > 0$). | `[CITED]` |
| **Laurent–Mignotte–Nesterenko (1995) / Waldschmidt (1993, 2000)** | Explicit effective lower bounds for algebraic-coefficient linear forms in two logarithms $|\beta_1\ln\alpha_1 + \beta_2\ln\alpha_2|$ ($\alpha_i \in \overline{\mathbb{Q}}^\times$, $\beta_i \in \overline{\mathbb{Q}}$) and effective transcendence measure of $\pi^2$ (Waldschmidt 2000, Ch. 9 & 15). | `[CITED]` |
| **Universal Rational $s$-Axis Theorem** | [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) Thm. II.2(3): for $(a, b) \in (\overline{\mathbb{Q}}_{>0}\setminus\{1\})^2$, $q \in (0, 1)\cap\overline{\mathbb{Q}}$, and $s \in \mathbb{Q}\setminus\{-2, -1, 0\}$, $A_{s, q}^{\mathrm{BC}}(a, b) \notin \overline{\mathbb{Q}}$ unconditionally. | `[CITED]` |

### 0.3 Master Theorem Index

| Part & Theorem | Headline Result | Verification (`14/14 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. I.1** | **Exact Relativistic $s = -2$ Lorentz $\operatorname{SO}^+(1,1)$ Group Law, Radical Formula & Symmetric Hyperbola Level Curves** | Checks `1.1–1.2` (`SymPy` exact + 140 dps, res $\le 3.36\times 10^{-139}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. I.2** | **$s = -2$ Strip-2 Chebyshev–Lucas Law, Exact Gelfond–Schneider Dichotomy, Strip-3 Height-3 Tetration Transcendence & Pell–NSW Semigroup Exception** | Checks `1.3–1.5` (`SymPy` + 140 dps, err $\le 4.40\times 10^{-134}$) | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` |
| **II · Thm. II.1** | **2D $(s, r)$-Plane Universal Transcendence Forcing Theorem (Zero-Exception 2-Point Collapse on $\mathcal{G}_{\mathrm{alg}}$ & Cross-Grid Forcing)** | Checks `2.1`, `2.4` (`SymPy` exact resultants, all 6 pairs) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` |
| **II · Thm. II.2** | **Global KL Jacobian Positivity, Sharp 2-Hit $s$-Axis Witnesses, Combined Grid Ceilings & Sigmoid Inflection Geometry (`[NULL]` Global Convexity)** | Checks `2.2–2.3` (140 dps err $\le 1.14\times 10^{-138}$; $s_{\mathrm{infl}} \approx -0.7969$) | `[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]` + `[OPEN]` |
| **III · Thms. III.1–III.2** | **Infinite 2-Term Miracles on $(e,\pi),(\gamma,\pi),(G,\pi)$, Individual Nesterenko/Diagonal Transcendence, Six-Exponentials Strip-2 Triples & Effective Separation Bounds** | Checks `3.1–3.3` (140 dps, err $\le 2.15\times 10^{-131}$) | `[PROVED (unconditional)]` + `[CITED]` + `[NUMERICAL]` |
| **IV · Table IV.1** | **120-dps Certified 2D $(s, q)$-Atlas (90 Entries Across 6 Pairs $\times$ 5 Curvatures $\times$ 3 Ranks) & General-$q$ Closed Form for $s = -4$** | Checks `4.1–4.2` (max rel res $4.20\times 10^{-134}$) | `[PROVED (unconditional)]` + `[NUMERICAL]` |

---

## Part I — Front 1: Exact Geometry, Relativistic Lorentz Group Law, & Higher Strips of $s = -2$ (and the 3-Slice Atlas $s \in \{0, -1, -2\}$)

Recall the Box–Cox ($\gamma = 0$) Strip-1 generator and binary operation on $\mathcal{M}_5$:
$$\Phi_{s, q}^{\mathrm{BC}}(x) := \int_1^x \bigl((1 - q) + q t^{-s}\bigr)^{1/s}\,dt \quad (s \neq 0), \qquad \Phi_{0, q}^{\mathrm{BC}}(x) := \frac{x^{1 - q} - 1}{1 - q}, \qquad A_{s, q}^{\mathrm{BC}}(a, b) := (\Phi_{s, q}^{\mathrm{BC}})^{-1}\!\bigl(\Phi_{s, q}^{\mathrm{BC}}(a) + \Phi_{s, q}^{\mathrm{BC}}(b)\bigr), \tag{1.1}$$
with Strip-2 scalar-multiplication operation
$$M_{s, q}^{\mathrm{BC}}(a, b) := (\Phi_{s, q}^{\mathrm{BC}})^{-1}\!\bigl(b\,\Phi_{s, q}^{\mathrm{BC}}(a)\bigr) \tag{1.2}$$
and discrete iterated Strip-3 (tetration) tower $T_{s, q}^{(1)}(a) := a$, $T_{s, q}^{(n+1)}(a) := M_{s, q}^{\mathrm{BC}}\bigl(a,\; T_{s, q}^{(n)}(a)\bigr)$. Note that $\Phi_{s, q}^{\mathrm{BC}}(1) = 0$ for all $(s, q)$, so $e_{\mathrm{id}} = 1$ is the universal Strip-1 identity element and $\mathcal{L}_{\mathrm{BC}} := \{a = 1\} \cup \{b = 1\}$ is the Box–Cox stationary/identity locus ($A_{s, q}^{\mathrm{BC}}(1, b) = b$, $A_{s, q}^{\mathrm{BC}}(a, 1) = a$).

---

### 1.1 Theorem I.1: Exact Relativistic $\operatorname{SO}^+(1, 1)$ Lorentz Group Law, Closed-Form Radical Law, & Hyperbola Level Curves on $s = -2$

At $s = -2$, the integrand $\bigl((1 - q) + q t^2\bigr)^{-1/2}$ is globally real-analytic and strictly positive on the **ENTIRE real line $t \in \mathbb{R}$** (zero singularities, zero branch cuts on $\mathbb{R}$!). Put $\kappa := \sqrt{\frac{q}{1 - q}} \in (0, \infty)$ and $R_x := \sqrt{(1 - q) + q x^2} > 0$, and define the **Lorentz rapidity**, **light-cone coordinate**, **relativistic velocity**, and **2×2 Lorentz boost matrix** of $x \in \mathbb{R}$:
$$\begin{aligned}
\eta_q(x) &:= \sqrt{q}\,\Phi_{-2, q}^{\mathrm{BC}}(x) = \operatorname{arsinh}(\kappa x) - \operatorname{arsinh}(\kappa) \in \mathbb{R}, &
\lambda_q(x) &:= e^{\eta_q(x)} = \frac{\sqrt{q}\,x + \sqrt{(1 - q) + q x^2}}{1 + \sqrt{q}} \in \mathbb{R}_{>0}, \\
v_q(x) &:= \tanh\eta_q(x) = \frac{\lambda_q(x)^2 - 1}{\lambda_q(x)^2 + 1} \in (-1, 1), &
B_q(x) &:= \begin{pmatrix} \cosh\eta_q(x) & \sinh\eta_q(x) \\ \sinh\eta_q(x) & \cosh\eta_q(x) \end{pmatrix} \in \operatorname{SO}^+(1, 1).
\end{aligned} \tag{1.3}$$

**Theorem I.1 (Global Relativistic Lorentz Group Law, Exact Radical Formula & Symmetric Hyperbola Level Curves on $s = -2$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.2`).**
*For EVERY $q \in (0, 1)$, the pair $(\mathbb{R},\; A_{-2, q}^{\mathrm{BC}})$ is a **global 1D real algebraic Abelian Lie group** on ALL of $\mathbb{R}$ (with no positivity restriction!) satisfying:*

1. **Exact Global Group Isomorphisms:** *The maps $\lambda_q : (\mathbb{R}, A_{-2, q}^{\mathrm{BC}}) \xrightarrow{\sim} (\mathbb{R}_{>0}, \times)$, $B_q : (\mathbb{R}, A_{-2, q}^{\mathrm{BC}}) \xrightarrow{\sim} \operatorname{SO}^+(1, 1)$, and $v_q : (\mathbb{R}, A_{-2, q}^{\mathrm{BC}}) \xrightarrow{\sim} \bigl((-1, 1),\, \oplus_{\mathrm{Ein}}\bigr)$ are global real-analytic algebraic-radical group isomorphisms with exact inverse $x(\lambda) = \frac{(1 + \sqrt{q})\lambda - (1 - \sqrt{q})\lambda^{-1}}{2\sqrt{q}}$, realizing $A_{-2, q}^{\mathrm{BC}}$ as **exact 1D Einstein relativistic velocity addition** in the rest frame of $x = 1$ (reference velocity $v_{\mathrm{ref}} = \sqrt{q}$):*
   $$\boxed{\;\lambda_q\!\bigl(A_{-2, q}^{\mathrm{BC}}(a, b)\bigr) = \lambda_q(a)\,\lambda_q(b), \qquad B_q\!\bigl(A_{-2, q}^{\mathrm{BC}}(a, b)\bigr) = B_q(a)\,B_q(b), \qquad v_q\!\bigl(A_{-2, q}^{\mathrm{BC}}(a, b)\bigr) = \frac{v_q(a) + v_q(b)}{1 + v_q(a)\,v_q(b)}.\;} \tag{1.4}$$
2. **Exact Closed-Form Radical Law & Global Algebraic Inverse (Rational in $q$, Free of $\sqrt{q}$!):** *For ALL $(a, b) \in \mathbb{R}^2$ and $q \in (0, 1)$ (associative, commutative, identity $e_{\mathrm{id}} = 1$, smoothly connecting $\lim_{q \to 0^+} A_{-2, q}^{\mathrm{BC}}(a, b) = a + b - 1$ to $\lim_{q \to 1^-} A_{-2, q}^{\mathrm{BC}}(a, b) = ab$ on $\mathbb{R}_{>0}^2$):*
   $$\boxed{\;A_{-2, q}^{\mathrm{BC}}(a, b) \;=\; \frac{a\sqrt{(1 - q) + q b^2} + b\sqrt{(1 - q) + q a^2} - \sqrt{(1 - q) + q a^2}\sqrt{(1 - q) + q b^2} - q a b}{1 - q},\qquad a^{\ominus_{-2}} \;=\; \frac{2\sqrt{(1 - q) + q a^2} - (1 + q)a}{1 - q}.\;} \tag{1.5}$$
3. **Exact Symmetric Hyperbola Level Curve (Degree 2, Not Degree 4!):** *For EVERY $u \in \mathbb{R} \setminus \{-1\}$ (and degenerating to $a + b = 0$ at $u = -1$), the level curve $A_{-2, q}^{\mathrm{BC}}(a, b) = u$ is the **single irreducible symmetric hyperbola***
   $$\boxed{\;a^2 + 2\cosh(\Theta_{q, u})\,a b + b^2 \;=\; \frac{\sinh^2(\Theta_{q, u})}{\kappa^2} \;=\; \frac{(u + R_u)^2}{1 - q}, \qquad \cosh(\Theta_{q, u}) \;=\; \frac{R_u + q u}{1 - q} > 1 \quad (u > -1),\;} \tag{1.6}$$
   *where $\Theta_{q, u} := \operatorname{arsinh}(\kappa u) + \operatorname{arsinh}(\kappa)$. (The quartic $(a^2 + b^2 - D)^2 - 4 a^2 b^2 C^2 = 0$ of [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) Check `2.6` factors identically into the two hyperbolas $a^2 \pm 2 C ab + b^2 = D$!)*
4. **Exact Diagonal Biquadratic & Strip-2 Square-Root Formula:** *On the diagonal $a = b = x > 0$, $y = A_{-2, q}^{\mathrm{BC}}(x, x) = M_{-2, q}^{\mathrm{BC}}(x, 2)$ has **exact degree $2$ over $\mathbb{Q}(q, x)$** and satisfies the **biquadratic** in $x$ (quadratic in $x^2$!), whose exact inverse is the closed-form Strip-2 square root:*
   $$\boxed{\;4 q x^4 + 4\bigl(1 - q(y + 1)\bigr)x^2 - (1 - q)(y + 1)^2 \;=\; 0 \quad\Longleftrightarrow\quad x \;=\; M_{-2, q}^{\mathrm{BC}}\!\left(y,\; \tfrac{1}{2}\right) \;=\; \sqrt{\frac{q(y + 1) - 1 + \sqrt{(1 - q) + q y^2}}{2 q}}.\;} \tag{1.7}$$

*Proof.*
(1)–(2) Direct integration gives $\Phi_{-2, q}^{\mathrm{BC}}(x) = \frac{1}{\sqrt{q}}(\operatorname{arsinh}(\kappa x) - \operatorname{arsinh}(\kappa))$, whence $\lambda_q(x) = \frac{\kappa x + \sqrt{1+\kappa^2 x^2}}{\kappa + \sqrt{1+\kappa^2}} = \frac{\sqrt{q}\,x + R_x}{1 + \sqrt{q}}$ after cancelling $\sqrt{1 - q}$ identically. Since $(R_x + \sqrt{q}\,x)(R_x - \sqrt{q}\,x) = 1 - q = (1 + \sqrt{q})(1 - \sqrt{q})$, we get $\lambda_q(x)^{-1} = \frac{R_x - \sqrt{q}\,x}{1 - \sqrt{q}}$, from which $x(\lambda) = \frac{(1+\sqrt{q})\lambda - (1-\sqrt{q})\lambda^{-1}}{2\sqrt{q}}$, (1.4), and (1.5) follow by pure algebra (`SymPy` Check `1.1`).
(3) Setting $s := e^{\operatorname{arsinh}(\kappa a)} > 0$ and $\Theta := \Theta_{q, u} = \operatorname{arsinh}(\kappa a) + \operatorname{arsinh}(\kappa b)$ gives $2\kappa a = s - s^{-1}$ and $2\kappa b = e^\Theta s^{-1} - e^{-\Theta} s$. Solving linearly for $(s, s^{-1})$ yields $s = \frac{\kappa(e^\Theta a + b)}{\sinh\Theta}$ and $s^{-1} = \frac{\kappa(e^{-\Theta} a + b)}{\sinh\Theta}$; multiplying $s\cdot s^{-1} = 1$ gives $\kappa^2(a^2 + 2\cosh(\Theta)ab + b^2) = \sinh^2(\Theta)$, i.e. (1.6) (`SymPy` Check `1.2`).
(4) Setting $a = b = x$ in (1.5) gives $(1 - q)(y + 1) + 2 q x^2 = 2 x R_x$; squaring and dividing by $1 - q > 0$ produces the biquadratic in (1.7), whose discriminant in $x^2$ simplifies identically to $16(1 - 2q(y+1) + q(y+1)^2) = 16 R_y^2$, yielding $M_{-2, q}^{\mathrm{BC}}(y, \frac{1}{2})$ (`SymPy` Check `1.2`). $\blacksquare$

---

### 1.2 Theorem I.2: Strip-2 Chebyshev–Lucas Law, Exact Gelfond–Schneider Dichotomy, Strip-3 Tetration & the Pell–NSW Integer Exception

**Theorem I.2 ($s = -2$ Strip-2 Chebyshev–Lucas Law, Rational-vs-Irrational GS Dichotomy, Strip-3 Height-3 Tetration Transcendence & Pell–NSW Sub-Semigroup; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Gelfond–Schneider 1934 + `[NULL]`, Checks `1.3–1.5`).**

1. **Exact Strip-2 Formula & Chebyshev–Lucas Polynomial Law (`[PROVED (unconditional)]`, Check `1.3`):**
   *For ALL $a, b \in \mathbb{R}$ and $q \in (0, 1)$,*
   $$\boxed{\;M_{-2, q}^{\mathrm{BC}}(a, b) \;=\; \frac{(1 + \sqrt{q})\,\lambda_q(a)^b - (1 - \sqrt{q})\,\lambda_q(a)^{-b}}{2\sqrt{q}} \;=\; \cosh\!\bigl(b\,\eta_q(a)\bigr) + \frac{1}{\sqrt{q}}\,\sinh\!\bigl(b\,\eta_q(a)\bigr).\;} \tag{1.8}$$
   *For every integer $n \in \mathbb{Z}_{\ge 1}$, $M_{-2, q}^{\mathrm{BC}}(a, n)$ is an exact **Chebyshev–Lucas polynomial** lying in the **quadratic** extension $\mathbb{Q}(q, a, R_a)$ (free of $\sqrt{q}$!):*
   $$M_{-2, q}^{\mathrm{BC}}(a, n) \;=\; T_n\bigl(\gamma_q(a)\bigr) + \frac{w_q(a)}{\sqrt{q}}\,U_{n-1}\bigl(\gamma_q(a)\bigr), \qquad \gamma_q(a) := \frac{R_a - q a}{1 - q},\quad \frac{w_q(a)}{\sqrt{q}} := \frac{a - R_a}{1 - q}. \tag{1.9}$$

2. **Exact $s = -2$ Strip-2 Rational-vs-Irrational Gelfond–Schneider Dichotomy (`[PROVED (unconditional)]` + `[CITED]` GS 1934, Check `1.3`):**
   *For EVERY $a \in \overline{\mathbb{Q}} \setminus \{1\}$, $q \in (0, 1) \cap \overline{\mathbb{Q}}$, and $b \in \overline{\mathbb{Q}}$:*
   $$\boxed{\;M_{-2, q}^{\mathrm{BC}}(a, b) \;\in\; \overline{\mathbb{Q}} \quad\Longleftrightarrow\quad b \;\in\; \mathbb{Q}!\;} \tag{1.10}$$
   *When $b \in \mathbb{Q}$, $M_{-2, q}^{\mathrm{BC}}(a, b) \in \overline{\mathbb{Q}}$ (a radical in $\lambda_q(a)$); when $b \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$ (algebraic irrational), $M_{-2, q}^{\mathrm{BC}}(a, b) \notin \overline{\mathbb{Q}}$ **UNCONDITIONALLY**! Certified witness:*
   $$M_{-2,\, 1/2}^{\mathrm{BC}}\!\bigl(2,\; \sqrt{2}\bigr) \;=\; \texttt{2.57997943470485993630237592026784255742962807}\ldots \;\in\; \mathbb{T} \qquad (\text{res } < 10^{-135}).$$

3. **Exact Strip-3 Relativistic Tetration Dichotomy & the Pell–NSW Integer Sub-Semigroup (`[PROVED (unconditional)]` + `[NULL]`, Checks `1.4–1.5`):**
   *For EVERY rational $a \in \mathbb{Q}_{>1}$, $q \in (0, 1) \cap \mathbb{Q}$, and integer $n \ge 2$:*
   $$\boxed{\;M_{-2, q}^{\mathrm{BC}}(a, n) \;\in\; \mathbb{Q} \quad\Longleftrightarrow\quad (1 - q) + q a^2 \;\in\; (\mathbb{Q}^\times)^2.\;} \tag{1.11}$$
   *Consequently, for integer bases $a \in \mathbb{Z}_{\ge 2}$ at $q \in (0, 1) \cap \mathbb{Q}$:*
   - *(Generic Non-Pell Case $(1 - q) + q a^2 \notin (\mathbb{Q}^\times)^2$):* Height-2 tetration $T_{-2, q}^{(2)}(a) = M_{-2, q}^{\mathrm{BC}}(a, a) \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$ is a **real quadratic irrational**, so **height-3 relativistic tetration $T_{-2, q}^{(3)}(a)$ is UNCONDITIONALLY TRANSCENDENTAL by Gelfond–Schneider (1934)**! Explicitly at $(a, q) = (2, \frac{1}{2})$:
     $$T_{-2,\, 1/2}^{(2)}(2) = -9 + 4\sqrt{10} \in \overline{\mathbb{Q}}\setminus\mathbb{Q} \quad\Longrightarrow\quad T_{-2,\, 1/2}^{(3)}(2) = \texttt{9.36654941532787176760265579404542297173761361}\ldots \in \mathbb{T}!$$
   - *(Exact Pell–NSW Integer Sub-Semigroup Exception at $q = \frac{1}{2}$ — `[NULL]` for universal transcendence):* At $q = \frac{1}{2}$, $(1 + a^2)/2 = r^2$ is the negative Pell equation $a^2 - 2 r^2 = -1$, whose positive solutions are the **Newman–Shanks–Williams (NSW) Pell integers** $a_k = \frac{(1 + \sqrt{2})^{2k+1} + (1 - \sqrt{2})^{2k+1}}{2} = 1, 7, 41, 239, 1393, 8119, 47321, 275807, \dots$ ($a_{k+1} = 6 a_k - a_{k-1}$). Because $\lambda_{1/2}(a_k) = (1 + \sqrt{2})^{2k}$ identically, $\{a_k\}_{k \ge 0}$ forms an **EXACT INTEGRAL SUB-SEMIGROUP under ALL THREE hyperoperation strips**:
     $$\boxed{\;A_{-2,\, 1/2}^{\mathrm{BC}}(a_j, a_k) \;=\; a_{j + k}, \qquad M_{-2,\, 1/2}^{\mathrm{BC}}(a_k, n) \;=\; a_{n k}, \qquad T_{-2,\, 1/2}^{(m)}(a_k) \;\in\; \mathbb{Z} \quad (\forall m \ge 1)!\;} \tag{1.12}$$
     *(Certified: $T_{-2, 1/2}^{(2)}(7) = M_{-2, 1/2}^{\mathrm{BC}}(7, 7) = a_7 = \mathbf{275807} \in \mathbb{Z}$, $M_{-2, 1/2}^{\mathrm{BC}}(41, 2) = a_4 = \mathbf{1393} \in \mathbb{Z}$, err $\le 2.75 \times 10^{-135}$!)*

*Proof.*
(1) Immediate from $\lambda_q(M_{-2, q}^{\mathrm{BC}}(a, b)) = \lambda_q(a)^b = e^{b\eta_q(a)}$ and $\cosh(n\eta) = T_n(\cosh\eta)$, $\sinh(n\eta) = \sinh(\eta) U_{n-1}(\cosh\eta)$.
(2) Setting $Y := M_{-2, q}^{\mathrm{BC}}(a, b)$ and $Z := \lambda_q(a)^b > 0$, (1.8) is the quadratic $(1 + \sqrt{q})Z^2 - (2\sqrt{q}\,Y)Z - (1 - \sqrt{q}) = 0$, so $Y \in \overline{\mathbb{Q}} \iff Z \in \overline{\mathbb{Q}}$ (`SymPy` Check `1.3`). Since $a \neq 1 \iff \lambda_q(a) \in \overline{\mathbb{Q}}_{>0} \setminus \{1\}$, **Gelfond–Schneider (1934)** forces $Z \notin \overline{\mathbb{Q}}$ for every $b \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$.
(3) Suppose $R_a = \sqrt{(1-q)+q a^2} \notin \mathbb{Q}$ and let $\sigma$ be the Galois involution $R_a \mapsto -R_a$ (fixing $\sqrt{q}$ if $\sqrt{q} \notin \mathbb{Q}(R_a)$, or simply algebraically negating $R_a$ in $M_{-2, q}^{\mathrm{BC}}(a, n) = c_0 + c_1 R_a$ since $c_0, c_1 \in \mathbb{Q}$ are free of $\sqrt{q}$!). Sending $R_a \mapsto -R_a$ transforms $\lambda = \lambda_q(a) > 1$ to $\sigma(\lambda) = -\frac{1-\sqrt{q}}{1+\sqrt{q}}\lambda^{-1} =: -\tilde{\lambda}$. Therefore, for every $a > 1$ and $n \ge 2$,
$$\bigl|\sigma\bigl(M_{-2, q}^{\mathrm{BC}}(a, n)\bigr)\bigr| = \frac{(1+\sqrt{q})\bigl(\frac{1+\sqrt{q}}{1-\sqrt{q}}\bigr)^{n-1}\lambda^n - (1-\sqrt{q})\bigl(\frac{1-\sqrt{q}}{1+\sqrt{q}}\bigr)^{n-1}\lambda^{-n}}{2\sqrt{q}} > \frac{(1+\sqrt{q})\lambda^n - (1-\sqrt{q})\lambda^{-n}}{2\sqrt{q}} = M_{-2, q}^{\mathrm{BC}}(a, n) > 0,$$
since $\frac{1+\sqrt{q}}{1-\sqrt{q}} > 1$ and $n - 1 \ge 1$. Hence $c_1 \neq 0$, proving (1.11)! For (1.12), $a_k^2 + 1 = 2 r_k^2 \implies \lambda_{1/2}(a_k) = \frac{a_k + r_k\sqrt{2}}{1 + \sqrt{2}} = (1 + \sqrt{2})^{2k}$, and $x((1+\sqrt{2})^{2m}) = a_m$ identically (Check `1.5`). $\blacksquare$

---

### 1.3 Side-by-Side Comparison of ALL Three Algebraic Slices $s \in \{0, -1, -2\}$ (Including the Irrational-$q$ Refinement!)

| Property | **$s = 0$** *(Power-Mean / $\mathbb{G}_a$)* | **$s = -1$** *(Bilinear / $\mathbb{G}_m$)* | **$s = -2$** *(Relativistic / $\operatorname{SO}^+(1,1)$)* |
|---|---|---|---|
| **Generator $\Phi_{s, q}^{\mathrm{BC}}(x)$** | $\frac{x^{1 - q} - 1}{1 - q}$ | $\frac{1}{q}\ln\bigl((1 - q) + q x\bigr)$ | $\frac{1}{\sqrt{q}}\bigl(\operatorname{arsinh}(\kappa x) - \operatorname{arsinh}(\kappa)\bigr)$ |
| **Strip 1 $A_{s, q}^{\mathrm{BC}}(a, b)$** | $\bigl(a^{1 - q} + b^{1 - q} - 1\bigr)^{\frac{1}{1 - q}}$ | $(1 - q)(a + b - 1) + q\,ab$ *(polynomial!)* | $\frac{a R_b + b R_a - R_a R_b - q a b}{1 - q}$ *(quadratic radicals)* |
| **Group Isomorphism & Domain** | $\mathbb{G}_a$ on $x^{1-q} > 0$ (semigroup; blows down at $a^{1-q}+b^{1-q} \le 1$) | $\mathbb{G}_m$ via $\zeta_{-1}(x) = (1-q)+qx$ on $x > 1 - \frac{1}{q}$ (Möbius inverse) | **$\operatorname{SO}^+(1,1)$ on ALL OF $\mathbb{R}$** (zero poles, global inverse $\frac{2R_a - (1+q)a}{1-q}$!) |
| **Irrational Algebraic $q \in (\overline{\mathbb{Q}}\setminus\mathbb{Q})\cap(0,1)$** | **BREAKS $\overline{\mathbb{Q}}$-closure** (`[OPEN]` general $y^p - a^p - b^p = -1$; Schanuel $\implies \mathbb{T}$; GS kills $y = a^r$)! | **STAYS IN $\overline{\mathbb{Q}}$** (e.g. $A_{-1, 1/\sqrt{2}}^{\mathrm{BC}}(2, 3) = 4 + \sqrt{2}$!) | **STAYS IN $\overline{\mathbb{Q}}$** (e.g. $A_{-2, 1/\sqrt{2}}^{\mathrm{BC}}(2, 3) = 5.665562\ldots \in \overline{\mathbb{Q}}$!) |
| **Strip 2 $M_{s, q}^{\mathrm{BC}}(a, b)$** | $\bigl(1 + b(a^{1-q} - 1)\bigr)^{\frac{1}{1-q}}$ | $\frac{((1 - q) + q a)^b - (1 - q)}{q}$ | $T_b(\gamma_q) + \frac{w_q}{\sqrt{q}} U_{b-1}(\gamma_q)$ / $\frac{(1+\sqrt{q})\lambda^b - (1-\sqrt{q})\lambda^{-b}}{2\sqrt{q}}$ |
| **Strip-2 Irrational Alg. $b \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$ ($q \in \mathbb{Q}$)** | **ALWAYS ALGEBRAIC $\in \overline{\mathbb{Q}}$** (e.g. $M_{0, 1/2}(2, \sqrt{2}) = 11 - 6\sqrt{2}$!) | **UNCONDITIONALLY $\mathbb{T}$** (GS 1934!) | **UNCONDITIONALLY $\mathbb{T}$** (GS 1934!) |
| **Integer Tetration $T_{s, 1/2}^{(n)}(2)$** | Always algebraic for all $n$ (rational powers) | $T^{(2)}(2) = \frac{7}{2} \in \mathbb{Q}$, $T^{(3)}(2) = \frac{27\sqrt{6}}{8} - 1 \implies$ **$T^{(4)}(2) \in \mathbb{T}$** (GS 1934!) | $T^{(2)}(2) = -9 + 4\sqrt{10} \implies$ **$T^{(3)}(2) \in \mathbb{T}$** (GS 1934!), except Pell–NSW $\{7, 41, \dots\} \subset \mathbb{Z}$! |

> **Epistemic Refinement of [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) Thm. II.2(3):** For irrational algebraic $q \in (\overline{\mathbb{Q}}\setminus\mathbb{Q})\cap(0,1)$, the transcendence forcing direction $s \in \mathbb{Q}\setminus\{-2,-1,0\} \implies A_{s,q}^{\mathrm{BC}}(a,b) \notin \overline{\mathbb{Q}}$ holds for ALL algebraic $q$, whereas exact algebraic closure on $s = 0$ holds strictly for **rational** $q \in (0, 1) \cap \mathbb{Q}$ (leaving $s \in \{-2, -1\}$ as the ONLY two slices algebraically closed at irrational algebraic $q$!).

---

## Part II — Front 2: 2D $(s, r)$-Plane Universal Transcendence Forcing Theorem & Resolution of Open Problem 2

Define the **infinite 2D algebraic curvature grid** (with endpoints on $s = -1$) and the **infinite 2D transcendental curvature grid** in the $(s, q)$-plane:
$$\mathcal{G}_{\mathrm{alg}} := \Bigl(\{-2, -1\} \times \bigl((0, 1) \cap \overline{\mathbb{Q}}\bigr)\Bigr) \;\cup\; \Bigl(\{0\} \times \bigl((0, 1) \cap \mathbb{Q}\bigr)\Bigr), \qquad \overline{\mathcal{G}}_{\mathrm{alg}} := \mathcal{G}_{\mathrm{alg}} \cup \{(-1, 0), (-1, 1)\}, \tag{2.1}$$
$$\mathcal{G}_{\mathrm{tr}} := \bigl(\mathbb{Q} \setminus \{-2, -1, 0\}\bigr) \times \bigl((0, 1) \cap \overline{\mathbb{Q}}\bigr). \tag{2.2}$$
*(On $s = -1$, the endpoints $(-1, 0) \mapsto a + b - 1$ and $(-1, 1) \mapsto ab$ are polynomial limits of $A_{-1, q}^{\mathrm{BC}}(a, b) = (1 - q)(a + b - 1) + q\,ab$.)*

### 2.1 Theorem II.1: 2D $(s, r)$-Plane Universal Transcendence Forcing Theorem

**Theorem II.1 (Zero-Exception 2-Point Algebraic Collapse on $\overline{\mathcal{G}}_{\mathrm{alg}}$ & 2D Cross-Grid Universal Transcendence Forcing; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Thm. II.2(3) & Nesterenko 1996, Checks `2.1`, `2.4`).**

Let $(a, b) \in (\mathbb{R}_{>0} \setminus \{1\})^2$ be **COMPLETELY ARBITRARY** (ZERO transcendence or algebraicity assumptions on $a, b$!).

1. **Zero-Exception 2-Point Algebraic Collapse Across ALL of $\overline{\mathcal{G}}_{\mathrm{alg}}$:**
   *If **ANY TWO** distinct points $(s_1, q_1) \neq (s_2, q_2) \in \overline{\mathcal{G}}_{\mathrm{alg}}$ satisfy $A_{s_1, q_1}^{\mathrm{BC}}(a, b) \in \overline{\mathbb{Q}}$ AND $A_{s_2, q_2}^{\mathrm{BC}}(a, b) \in \overline{\mathbb{Q}}$ (assuming well-definedness $a^{1-q} + b^{1-q} > 1$ whenever $s = 0$), then **BOTH $a \in \overline{\mathbb{Q}}$ AND $b \in \overline{\mathbb{Q}}$ UNCONDITIONALLY**!*
2. **Exact Global Stratification on $\overline{\mathcal{G}}_{\mathrm{alg}}$:**
   $$\boxed{\;N_{\overline{\mathcal{G}}_{\mathrm{alg}}}^{\mathrm{BC}}(a, b) \;:=\; \Bigl|\bigl\{(s, q) \in \overline{\mathcal{G}}_{\mathrm{alg}} : A_{s, q}^{\mathrm{BC}}(a, b) \in \overline{\mathbb{Q}}\bigr\}\Bigr| \;=\; \begin{cases} \mathbf{\infty}\;\;(\text{every point of }\overline{\mathcal{G}}_{\mathrm{alg}}), & \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(a, b) = 0, \\ \mathbf{\le 1}\;\;(\text{sharp } = 1), & \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(a, b) = 1, \\ \mathbf{0}\;\;(\text{e.g. }(\pi, e^\pi)\text{ by Nesterenko 1996!}), & \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(a, b) = 2. \end{cases}\;} \tag{2.3}$$
3. **2D Cross-Grid Universal Forcing Law (ZERO Assumptions on $(a, b) \in (\mathbb{R}_{>0} \setminus \{1\})^2$!):**
   *If ANY TWO distinct points $(s_1, q_1) \neq (s_2, q_2) \in \overline{\mathcal{G}}_{\mathrm{alg}}$ hit $\overline{\mathbb{Q}}$, then $(a, b) \in (\overline{\mathbb{Q}}_{>0}\setminus\{1\})^2$, and consequently **EVERY SINGLE point $(s, q) \in \mathcal{G}_{\mathrm{tr}}$** (all rational curvatures $s \notin \{-2,-1,0\}$ at all algebraic ranks $q \in (0,1)\cap\overline{\mathbb{Q}}$, including ALL of Box–Cox Strip 1 $s = 1$, plus $s = -4, -3, 2, \frac{1}{2}, \dots$) — AND every canonical Construction-A Strip-1 value $A_{1, q}^{\mathrm{can}}(a, b)$ when $a + b \neq ab$ — is **UNCONDITIONALLY TRANSCENDENTAL**! Equivalently, for **EVERY** $(a, b) \in (\mathbb{R}_{>0} \setminus \{1\})^2$, ANY two distinct $(s_1, q_1) \neq (s_2, q_2) \in \overline{\mathcal{G}}_{\mathrm{alg}}$, and ANY $(s_3, q_3) \in \mathcal{G}_{\mathrm{tr}}$:*
   $$\boxed{\;\text{\textbf{AT LEAST ONE} of }\ \Bigl\{\, A_{s_1, q_1}^{\mathrm{BC}}(a, b),\;\; A_{s_2, q_2}^{\mathrm{BC}}(a, b),\;\; A_{s_3, q_3}^{\mathrm{BC}}(a, b) \,\Bigr\}\ \text{\textbf{is UNCONDITIONALLY TRANSCENDENTAL!}}\;} \tag{2.4}$$
4. **Combined 2D Grid $\overline{\mathcal{G}}_{\mathrm{alg}} \cup \bigl(\{1\} \times ((0, 1)\cap\overline{\mathbb{Q}})\bigr)$ Ceilings:**
   *For any transcendental pair $(a, b) \in (\mathbb{R}_{>0}\setminus\{1\})^2 \setminus \overline{\mathbb{Q}}^2$, the total algebraic-hit count across $\overline{\mathcal{G}}_{\mathrm{alg}}$ combined with the ENTIRE $s = 1$ Strip-1 line (Box–Cox OR Canonical) satisfies:*
   - *General $\operatorname{trdeg}(a, b) = 1$: **$\le 3$** unconditionally ($\le 1$ on $\overline{\mathcal{G}}_{\mathrm{alg}}$ + $\le 2$ on $s = 1$; drops to **$\le 2$** if the $\overline{\mathcal{G}}_{\mathrm{alg}}$ hit is $(-1, 0)$ or $(-1, 1)$, since then $s = 1$ drops to Case IIa/IIb $\le 1$!).*
   - *General $\operatorname{trdeg}(a, b) = 2$ (e.g. $(\pi, e^\pi)$) OR diagonal $(\pi, \pi)$: **`0` on $\overline{\mathcal{G}}_{\mathrm{alg}}$** and **$\le 2$ total**!*
   - *Diagonal $(e, e)$: **`0` on $\overline{\mathcal{G}}_{\mathrm{alg}}$** and **$\le 1$ total** (by Case III-log sharpening $\sup y'(u) = 2 - \ln(2e - 1) = 0.5101\ldots < 2 = \ln e^2$ on Box–Cox $s = 1$, Check `2.4`!).*

*Proof.*
We verify all **6 exhaustive cases** for two distinct points $(s_1, q_1) \neq (s_2, q_2) \in \overline{\mathcal{G}}_{\mathrm{alg}}$ (verified symbolically in `SymPy` Check `2.1`):
1. **$s_1 = s_2 = -1$ ($q_1 \neq q_2 \in [0, 1]\cap\overline{\mathbb{Q}}$):** Writing $S' = (a-1)+(b-1), P' = (a-1)(b-1)$, we have $S' + q_i P' = u_i - 1 \in \overline{\mathbb{Q}}$ ($i = 1, 2$), uniquely giving $P' = \frac{u_1 - u_2}{q_1 - q_2} \in \overline{\mathbb{Q}}$ and $S' \in \overline{\mathbb{Q}} \implies a, b \in \overline{\mathbb{Q}}$ (zero exceptions!).
2. **$s_1 = s_2 = -2$ ($q_1 \neq q_2 \in (0, 1)\cap\overline{\mathbb{Q}}$):** By Theorem I.1(3), $a^2 + b^2 + 2 C_i ab = D_i$ with $C_i = \cosh\Theta_i \in \overline{\mathbb{Q}}_{>1}$ and $D_i = (C_i^2 - 1)/\kappa_i^2 \in \overline{\mathbb{Q}}_{>0}$. Subtracting yields $2(C_1 - C_2)ab = D_1 - D_2$. If $C_1 = C_2 > 1$, then $D_1 - D_2 = (C_1^2 - 1)(\kappa_1^{-2} - \kappa_2^{-2}) \neq 0$, contradiction; hence $C_1 \neq C_2$, giving $ab, a^2 + b^2 \in \overline{\mathbb{Q}} \implies a, b \in \overline{\mathbb{Q}}$!
3. **$s_1 = s_2 = 0$ ($q_1 \neq q_2 \in (0, 1)\cap\mathbb{Q}$):** Put $1 - q_i = m_i / D$ ($1 \le m_1 < m_2 < D$) and $X = a^{1/D}, Y = b^{1/D} > 0$. The two smooth Fermat curves $X^{m_1} + Y^{m_1} = c_1 > 0$ and $X^{m_2} + Y^{m_2} = c_2 > 0$ are **irreducible of distinct degrees $m_1 \neq m_2$**, hence intersect in $\le m_1 m_2$ isolated algebraic points by Bézout's theorem (`deg(0 cap 0) = 6, LC = 2` for $q = (\frac{1}{2}, \frac{2}{3})$).
4. **$(s_1, s_2) = (-1, -2)$:** The irreducible hyperbola $q_1 ab + (1 - q_1)(a + b) = U_1$ (points at infinity $[1:0:0], [0:1:0]$; or line $a+b = U_1$ at $q_1 = 0$, point $[1:-1:0]$; or $ab = U_1$ at $q_1 = 1$, points $[1:0:0], [0:1:0]$) has **disjoint points at infinity** from the irreducible hyperbola $a^2 + 2 C_2 ab + b^2 = D_2$ (points $[1 : -e^{\pm\Theta_2} : 0]$ with $e^{\pm\Theta_2} \neq 1$ since $C_2 > 1$!), forcing a $0$-dimensional intersection of $\le 4$ algebraic points (`deg = 4, LC = q1^2` in Check `2.1`).
5. **$(s_1, s_2) = (-1, 0)$:** In $(X, Y) = (a^{1/D}, b^{1/D})$, the smooth irreducible Fermat curve $X^m + Y^m = c_0 > 0$ ($1 \le m < D$) has projective points at infinity $[1 : \zeta : 0]$ ($\zeta^m = -1$), disjoint from $s = -1$'s $[1:0:0], [0:1:0]$ (for $q_1 > 0$) and distinct degree $m < D$ (for $q_1 = 0$, where $X^D + Y^D = U_1$ is a Fermat curve of strictly larger degree $D > m$!).
6. **$(s_1, s_2) = (-2, 0)$:** In $(X, Y) = (a^{1/D}, b^{1/D})$, the Fermat curve $X^m + Y^m = c_0 > 0$ has infinity slopes on the unit circle $|Y/X| = 1$, completely disjoint from $s = -2$'s $X^{2D} + 2 C_1 X^D Y^D + Y^{2D} = D_1$ whose infinity slopes satisfy $|Y/X| = e^{\pm\Theta_1/D} \neq 1$ (`deg = 4, LC = 2(1 + C_1) > 4` in Check `2.1`).

Parts (2)–(4) follow immediately from (1), the Universal Rational $s$-Axis Theorem (`[CITED]`), and Strip-1 Theorem I.1 of [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md). $\blacksquare$

---

### 2.2 Theorem II.2: Global KL Jacobian Positivity, Sharp 2-Hit $s$-Axis Witnesses, Sigmoid Geometry & Exact Status of Open Problem 2

**Theorem II.2 (Global KL Jacobian Positivity, Exact 4-Point Ceiling on $\{-2, -1, 0, s_*\}$, & Sigmoid Inflection Geometry; `[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]` + `[OPEN]`, Checks `2.2–2.3`).**

1. **Global KL Jacobian Positivity (`[PROVED (unconditional)]`, Check `2.2`):**
   *For **EVERY** pair of curvatures $s_1 < s_2 \in \mathbb{R}$, **EVERY** $q \in (0, 1)$, and **EVERY** $(a, b)$ in the open wedge $\{1 < a < b\}$:*
   $$\boxed{\;\det\frac{\partial\bigl(A_{s_1, q}^{\mathrm{BC}},\, A_{s_2, q}^{\mathrm{BC}}\bigr)}{\partial(a, b)} \;=\; \frac{\Phi'_{s_1, q}(a)\,\Phi'_{s_2, q}(b)}{\Phi'_{s_1, q}(u_1)\,\Phi'_{s_2, q}(u_2)}\left(1 - \frac{\Phi'_{s_2, q}(a)/\Phi'_{s_1, q}(a)}{\Phi'_{s_2, q}(b)/\Phi'_{s_1, q}(b)}\right) \;>\; 0 \quad \text{\textbf{STRICTLY EVERYWHERE!}}\;} \tag{2.5}$$
   *Consequently, $(a, b) \mapsto (A_{s_1, q}^{\mathrm{BC}}(a, b), A_{s_2, q}^{\mathrm{BC}}(a, b))$ is a **local diffeomorphism everywhere on $\{1 < a < b\}$**!*
2. **Exact Sharpness $= 2$ on $\{-2, -1, 0, s_*\}$ AND Inside $\mathbb{Q}\setminus\{-2, -1, 0\}$ (`[PROVED (unconditional)]` + `[NUMERICAL]`, Check `2.2`):**
   - *For EVERY single $s_* \in \mathbb{Q} \setminus \{-2, -1, 0\}$, every transcendental pair $(a, b) \in (\mathbb{R}_{>0}\setminus\{1\})^2 \setminus \overline{\mathbb{Q}}^2$ hits $\overline{\mathbb{Q}}$ at **AT MOST `2`** points of the 4-point set $\{-2, -1, 0, s_*\}$ (by Theorem II.1(1)).*
   - ***Sharpness $= 2$ is achieved everywhere*** *(certified to $\le 1.14 \times 10^{-138}$ at $q = \frac{1}{2}$, Check `2.2`):*
     - *On $\{-1, +1\}$ (hitting $(5, \frac{23}{5}) \in \mathbb{Q}^2$):* $a = \texttt{1.3963138238477}\ldots$, $b = \texttt{4.0076913468420}\ldots \in \mathbb{R}_{>1} \setminus \overline{\mathbb{Q}}$ (err $1.05 \times 10^{-140}$);
     - *Strictly outside $\{-2, -1, 0\}$, on $\{-4, +1\}$ (hitting exact integers $(6, 5) \in \mathbb{N}^2$!):* $a = \texttt{1.4262056105149}\ldots$, $b = \texttt{4.3565372665343}\ldots \in \mathbb{R}_{>1} \setminus \overline{\mathbb{Q}}$ (err $1.14 \times 10^{-138}$)!
3. **Global $s$-Axis Sigmoid Inflection Geometry (`[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]`, Check `2.3`):**
   - *Because $s \mapsto y(s) := A_{s, q}^{\mathrm{BC}}(a, b)$ ($a, b > 1$) decreases smoothly between **two finite horizontal asymptotes** $\lim_{s\to-\infty} y(s) = ab$ and $\lim_{s\to+\infty} y(s) = a + b - 1$, **global convexity AND global concavity on $\mathbb{R}$ are UNCONDITIONALLY FALSE (`[NULL]`)** for both $y(s)$ and $\ln y(s)$!*
   - *Instead, $y(s)$ is an S-curve with $y''(s) < 0$ for $s \ll 0$ and $y''(s) > 0$ for $s \gg 0$, possessing at least one inflection point. Numerically on $(e, \pi)$ at $q = \frac{1}{2}$, BOTH $y(s)$ and $\ln y(s)$ exhibit a **unique sigmoid inflection point** (`[NUMERICAL]`): $s_{\mathrm{infl}}(e, \pi; \frac{1}{2}) = \mathbf{-0.796876\ldots}$ ($s_{\mathrm{infl}}^{\log} \in (-1.0, -0.5)$)!*
   - *Sign reversal across chambers:* In the mixed chamber $(a - 1)(b - 1) < 0$ (instantiated by $(\gamma, \pi)$ and $(G, \pi)$!), $ab < a + b - 1$, so $s \mapsto A_{s, q}^{\mathrm{BC}}(a, b)$ sweeps **upward** from $ab$ to $a + b - 1$ (confirmed in Table IV.1!).
4. **Honest Boundary on Open Problem 2 (`[OPEN]`):**
   *Theorem II.1 + II.2 completely settles Open Problem 2 of [`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) on ALL sets of the form $\overline{\mathcal{G}}_{\mathrm{alg}} \cup \{(s_*, q_*)\}$ (sharp ceiling $= 2$) and $\overline{\mathcal{G}}_{\mathrm{alg}} \cup (\{1\} \times \overline{\mathbb{Q}})$ (ceiling $\le 3$, $\le 2$ for $\operatorname{trdeg}=2$ and $(\pi,\pi)$, $\le 1$ for $(e,e)$). Whether an arbitrary transcendental pair $(a, b) \in \mathbb{T}_{>1}^2$ can hit $\overline{\mathbb{Q}}$ at **$\ge 3$ distinct rational curvatures strictly inside $\mathbb{Q} \setminus \{-2, -1, 0\}$** (e.g., $s \in \{-4, 1, 2\}$) remains **`[OPEN]`** (unlike fixed $s = 1$ varying $u$, varying $s$ couples $(a, b)$ nonlinearly across distinct algebraic-logarithmic functions, blocking linear-form elimination without Schanuel-type theorems for transcendental inputs).*

*Proof of (1).*
Differentiating $\Phi_{s_i, q}^{\mathrm{BC}}(u_i) = \Phi_{s_i, q}^{\mathrm{BC}}(a) + \Phi_{s_i, q}^{\mathrm{BC}}(b)$ gives $\partial_a u_i = \Phi'_{s_i}(a)/\Phi'_{s_i}(u_i)$ and $\partial_b u_i = \Phi'_{s_i}(b)/\Phi'_{s_i}(u_i)$, yielding the determinant formula in (2.5). By the Bernoulli KL identity ([`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) Check `2.5`), $\partial_s\ln\Phi'_{s, q}(t) = \frac{1}{s^2} D_{\mathrm{KL}}(\mathrm{Bern}(p_{s, q}(t)) \| \mathrm{Bern}(q))$ is **strictly increasing** in $t \in (1, \infty)$ for all $s \in \mathbb{R}$. Integrating over $s \in [s_1, s_2]$ ($s_1 < s_2$) shows $\ln(\Phi'_{s_2}(t)/\Phi'_{s_1}(t))$ is strictly increasing on $(1, \infty)$, so for $1 < a < b$ the ratio in (2.5) is strictly $< 1$, proving $\det > 0$! $\blacksquare$

---

## Part III — Front 3: Infinite 2-Term Miracles, Individual Diagonal/Nesterenko Transcendence, Six Exponentials & Effective Separation Bounds

### 3.1 Theorem III.1: Infinite 2-Term Disjunctions, Individual Transcendence, & Six-Exponentials Strip-2 Triples

**Theorem III.1 (2D $(s, r)$-Plane 2-Term Miracles, Individual Transcendence & Six-Exponentials Strip-2 Triples; `[PROVED (unconditional)]` + `[CITED]` Hermite–Lindemann 1882, Nesterenko 1996, Six Exponentials 1966, Checks `3.1–3.2`).**

1. **Infinite 2-Parameter Family of Unconditional 2-Term Miracles (`[PROVED (unconditional)]`):**
   *Let $(a, b)$ be **ANY** pair with $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(a, b) \ge 1$ — unconditionally satisfied by **$(e, \pi)$**, **$(\gamma, \pi)$**, **$(G, \pi)$**, **$(e, \gamma)$**, and **$(e, G)$** (requiring **ZERO** irrationality assumptions on $\gamma$ or $G$!). Then for **EVERY** pair of distinct points $(s_1, q_1) \neq (s_2, q_2) \in \overline{\mathcal{G}}_{\mathrm{alg}}$:*
   $$\boxed{\;\text{\textbf{AT LEAST ONE} of }\ \Bigl\{\, A_{s_1, q_1}^{\mathrm{BC}}(a, b),\;\; A_{s_2, q_2}^{\mathrm{BC}}(a, b) \,\Bigr\}\ \text{\textbf{is UNCONDITIONALLY TRANSCENDENTAL!}}\;} \tag{3.1}$$
   *This directly generalizes Schneider's classical theorem on $\{e + \pi, e\pi\}$ (which is the $(-1, 0)$ vs. $(-1, 1)$ endpoint pair!) to an entire 2-parameter infinite family including:*
   - *$\bigl\{e + \pi,\; A_{-2, q}^{\mathrm{BC}}(e, \pi)\bigr\}$, $\bigl\{e\pi,\; A_{-2, q}^{\mathrm{BC}}(e, \pi)\bigr\}$, $\bigl\{A_{-1, q}^{\mathrm{BC}}(e, \pi),\; A_{-2, q}^{\mathrm{BC}}(e, \pi)\bigr\}$, $\bigl\{A_{0, q}^{\mathrm{BC}}(e, \pi),\; A_{-2, q}^{\mathrm{BC}}(e, \pi)\bigr\}$;*
   - *Pure relativistic 2-rank pairs $\bigl\{A_{-2, q_1}^{\mathrm{BC}}(e, \pi),\; A_{-2, q_2}^{\mathrm{BC}}(e, \pi)\bigr\}$ ($q_1 \neq q_2 \in (0, 1)\cap\overline{\mathbb{Q}}$);*
   - *$\gamma$- and $G$-anchored pairs $\bigl\{\gamma + \pi,\; A_{-2, q}^{\mathrm{BC}}(\gamma, \pi)\bigr\}$, $\bigl\{\gamma\pi,\; A_{-2, q}^{\mathrm{BC}}(\gamma, \pi)\bigr\}$, $\bigl\{G + \pi,\; A_{-2, q}^{\mathrm{BC}}(G, \pi)\bigr\}$, $\bigl\{G\pi,\; A_{-2, q}^{\mathrm{BC}}(G, \pi)\bigr\}$ — with the bonus **$\gamma/G$-dependence dichotomy**: if EVEN ONE point of $\overline{\mathcal{G}}_{\mathrm{alg}}$ at $(\gamma, \pi)$ (resp. $(G, \pi)$) were algebraic, then $\gamma$ (resp. $G$) would be **transcendental AND algebraically dependent on $\pi$** ($\gamma \in \overline{\mathbb{Q}}(\pi) \setminus \overline{\mathbb{Q}}$)!*

2. **Individual Unconditional Transcendence (ZERO Disjunctions Needed!):**
   - *(Nesterenko Pairs — `[PROVED (unconditional)]` + `[CITED]` Nesterenko 1996):* *For **EVERY SINGLE** $(s, q) \in \overline{\mathcal{G}}_{\mathrm{alg}}$ (infinitely many points!), **$A_{s, q}^{\mathrm{BC}}(\pi, e^\pi) \in \mathbb{T}$** (and likewise for $(\pi, \Gamma(\frac{1}{4}))$ and $(e^\pi, \Gamma(\frac{1}{4}))$) is **INDIVIDUALLY UNCONDITIONALLY TRANSCENDENTAL**!*
   - *(Diagonal Pairs — `[PROVED (unconditional)]`):* *For EVERY $x \in \mathbb{T}_{>0}$ (e.g. $x \in \{e, \pi, e^\pi, \ln 2, \Gamma(\frac{1}{4})\}$) and EVERY $(s, q) \in \overline{\mathcal{G}}_{\mathrm{alg}}$:*
     $$A_{-2, q}^{\mathrm{BC}}(x, x) \;\in\; \mathbb{T}, \qquad A_{-1, q}^{\mathrm{BC}}(x, x) \;\in\; \mathbb{T}, \qquad A_{0, q}^{\mathrm{BC}}(x, x) \;\in\; \mathbb{T} \qquad \text{\textbf{INDIVIDUALLY & UNCONDITIONALLY!}}$$
     *(Certified at $q = \frac{1}{2}$: $A_{-2, 1/2}^{\mathrm{BC}}(e, e) = \texttt{6.4906472883920618905}\ldots$, $A_{-2, 1/2}^{\mathrm{BC}}(\pi, \pi) = \texttt{8.5563465515047893856}\ldots$, Check `3.1`.)*

3. **Six Exponentials 3-Term Strip-2 Unconditional Transcendence on $s = -2$ and $s = -1$ (`[PROVED (unconditional)]` + `[CITED]` Six Exponentials 1966, Check `3.2`):**
   *For **EVERY** irrational real number $b \in \mathbb{R} \setminus \mathbb{Q}$ (unconditionally including $b = e, \pi, e^\pi, \zeta(3)$, as well as $\gamma$ or $G$ conditionally on irrationality!):*
   - *(Varying Base at Fixed $q = \frac{1}{2}$):* **AT LEAST ONE** of $\bigl\{M_{-2, 1/2}^{\mathrm{BC}}(2, b),\; M_{-2, 1/2}^{\mathrm{BC}}(3, b),\; M_{-2, 1/2}^{\mathrm{BC}}(4, b)\bigr\}$ is **UNCONDITIONALLY TRANSCENDENTAL**!
   - *(Varying Rank at Fixed Base $a = 2$):* **AT LEAST ONE** of $\bigl\{M_{-2, 1/2}^{\mathrm{BC}}(2, b),\; M_{-2, 1/3}^{\mathrm{BC}}(2, b),\; M_{-2, 1/4}^{\mathrm{BC}}(2, b)\bigr\}$ — and likewise **AT LEAST ONE** of $\bigl\{M_{-1, 1/2}^{\mathrm{BC}}(2, b),\; M_{-1, 1/3}^{\mathrm{BC}}(2, b),\; M_{-1, 1/4}^{\mathrm{BC}}(2, b)\bigr\}$ — is **UNCONDITIONALLY TRANSCENDENTAL**!

*Proof.*
(1)–(2) Direct consequences of Theorem II.1(2) and Theorem I.1(4). For the $\gamma/G$-dependence dichotomy: if $\gamma \in \overline{\mathbb{Q}}$ (so $\gamma \neq 1$), then $\pi \mapsto A_{s, q}^{\mathrm{BC}}(\gamma, \pi)$ is a non-constant algebraic function of $\pi$ over $\overline{\mathbb{Q}}$ for every $(s, q) \in \overline{\mathcal{G}}_{\mathrm{alg}}$, so $A_{s, q}^{\mathrm{BC}}(\gamma, \pi) \in \overline{\mathbb{Q}}$ would force $\pi \in \overline{\mathbb{Q}}$, impossible.
(3) For $q = \frac{1}{2}$ and $a \in \{2, 3, 4\}$, $\lambda_{1/2}(a) = \frac{a + \sqrt{1 + a^2}}{1 + \sqrt{2}}$ introduces the disjoint square roots $\sqrt{5}, \sqrt{10}, \sqrt{17}$ over $\mathbb{Q}(\sqrt{2})$. If $\sum_{i=1}^3 c_i \ln\lambda_{1/2}(a_i) = 0$ ($c_i \in \mathbb{Z}$), applying the Galois automorphism $\sigma_5$ (negating $\sqrt{5}$ while fixing $\sqrt{2}, \sqrt{10}, \sqrt{17}$) divides the relation by its conjugate to yield $(2 + \sqrt{5})^{2 c_1} = 1 \implies c_1 = 0$; similarly $\sigma_{10} \implies c_2 = 0$ and $\sigma_{17} \implies c_3 = 0$. For $a = 2$ and $q \in \{\frac{1}{2}, \frac{1}{3}, \frac{1}{4}\}$, $\lambda_{q}(2) \in \bigl\{\frac{2+\sqrt{5}}{1+\sqrt{2}},\, \frac{2+\sqrt{6}}{1+\sqrt{3}},\, \frac{2+\sqrt{7}}{3}\bigr\}$ has disjoint $\sqrt{5}$ and $\sqrt{7}$, so $\sigma_5 \implies c_1 = 0$, $\sigma_7 \implies c_3 = 0$, and then $c_2 = 0$. Applying **Six Exponentials (1966)** to $\{1, b\}$ and $\{\ln\lambda_1, \ln\lambda_2, \ln\lambda_3\}$ (and recalling $M_{-2, q}^{\mathrm{BC}}(a, b) \in \overline{\mathbb{Q}} \iff \lambda_q(a)^b \in \overline{\mathbb{Q}}$) proves (3). (For $s = -1$, $\alpha_i = (1 - q_i) + 2 q_i \in \{\frac{3}{2}, \frac{4}{3}, \frac{5}{4}\}$ are multiplicatively independent by unique factorization of primes $2, 3, 5$.) $\blacksquare$

---

### 3.2 Theorem III.2: Explicit Effective Transcendence Separation Bounds on $s = -2$

**Theorem III.2 (Effective Transcendence Separation Bounds for $A_{-2, q}^{\mathrm{BC}}(e, e)$, $A_{-2, q}^{\mathrm{BC}}(\pi, \pi)$, and $M_{-2, q}^{\mathrm{BC}}(a, b)$; `[PROVED (unconditional)]` + `[CITED]` Mahler 1932, Baker 1965, Laurent–Mignotte–Nesterenko 1995, Waldschmidt 2000, Check `3.3`).**

1. **Exact Quadratic-in-$x^2$ Pullback for Diagonal $A_{-2, q}^{\mathrm{BC}}(e, e)$ & $A_{-2, q}^{\mathrm{BC}}(\pi, \pi)$:**
   *For any rational $q = m/d \in (0, 1) \cap \mathbb{Q}$, any $x \in \{e, \pi\}$, $y_* := A_{-2, q}^{\mathrm{BC}}(x, x)$, and any rational approximation $p/r \in \mathbb{Q}$ ($r \ge 1$), clearing denominators in (1.7) produces the explicit **degree-$2$ integer polynomial in $x^2$**,*
   $$Q_{p, r}(T) := 4 m r^2 T^2 + 4 r\bigl(d r - m(p + r)\bigr)T - (d - m)(p + r)^2 \;\in\; \mathbb{Z}[T], \tag{3.2}$$
   *satisfying the **exact algebraic identity** (verified to $2.15 \times 10^{-131}$ on 7th CF convergents $\frac{48232}{7431}$ and $\frac{1215}{142}$, Check `3.3`):*
   $$\boxed{\;Q_{p, r}(x^2) \;=\; r^2\left(y_* - \frac{p}{r}\right)\left[(d - m)\left(y_* + \frac{p}{r} + 2\right) + 4 m x^2\right].\;} \tag{3.3}$$
   *Since $H(Q_{p, r}) \le C_q r^2$, applying **Mahler (1932) / Baker (1965)** (`[CITED]`, $D = 2$ for $e^2$) gives the sharp **polynomial irrationality-type bound** for EVERY $\varepsilon > 0$:*
   $$\boxed{\;\left|A_{-2, q}^{\mathrm{BC}}(e, e) - \frac{p}{r}\right| \;>\; c_{q, \varepsilon}\, r^{-\mathbf{6} - \varepsilon} \qquad (\forall p/r \in \mathbb{Q},\;\; r \ge 1),\;} \tag{3.4}$$
   *while applying **Waldschmidt (2000, Ch. 15)** (`[CITED]`) to $Q_{p, r}(\pi^2)$ gives $\bigl|A_{-2, q}^{\mathrm{BC}}(\pi, \pi) - \frac{p}{r}\bigr| > \exp\bigl(-C_{q, \pi}\,(\ln r + 2)\ln(\ln r + 2)\bigr)$.*
2. **Effective MVT 2-Logarithm Separation for $s = -2$ Strip-2 Values at Irrational Algebraic $b \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$:**
   *For $a \in \overline{\mathbb{Q}} \setminus \{1\}$, $q \in (0, 1) \cap \overline{\mathbb{Q}}$, $b \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$, and $Y_* := M_{-2, q}^{\mathrm{BC}}(a, b) \in \mathbb{T}$, every algebraic approximation $\alpha \in \overline{\mathbb{Q}}$ (degree $d$, logarithmic height $h(\alpha)$) satisfies the exact MVT identity*
   $$\boxed{\;\bigl|\alpha - Y_*\bigr| \;=\; \frac{\sqrt{(1 - q) + q\xi^2}}{\sqrt{q}}\,\bigl|\ln\lambda_q(\alpha) - b\ln\lambda_q(a)\bigr| \;\ge\; \sqrt{\frac{1 - q}{q}}\,\bigl|\ln\lambda_q(\alpha) - b\ln\lambda_q(a)\bigr|,\;} \tag{3.5}$$
   *where $\Lambda := \ln\lambda_q(\alpha) - b\ln\lambda_q(a) \neq 0$ is a **2-logarithm linear form with algebraic coefficients** $(1, -b)$, bounded effectively from below by **Waldschmidt (1993 Thm. 1.1; 2000 Ch. 9)** (`[CITED]`; note Baker–Wüstholz 1993 applies to $\mathbb{Z}$-coefficients, whereas irrational algebraic $b$ invokes Waldschmidt / Laurent–Mignotte–Nesterenko 1995!):*
   $$\bigl|\alpha - M_{-2, q}^{\mathrm{BC}}(a, b)\bigr| \;>\; \sqrt{\frac{1 - q}{q}}\,\exp\!\Bigl(-C_{a, b, q}\,D^4\bigl(h(\alpha) + \ln D\bigr)\bigl(\ln D + \ln(h(\alpha) + 2)\bigr)^2\Bigr) \qquad \bigl(D = [\mathbb{Q}(a, b, \sqrt{q}, \alpha, R_\alpha) : \mathbb{Q}]\bigr). \tag{3.6}$$
   *(Verified at $M_{-2, 1/2}^{\mathrm{BC}}(2, \sqrt{2})$ on its 7th CF convergent: exact MVT ratio $2.766519708 \in [2.766038599, 2.767000882]$, Check `3.3`!)*

---

## Part IV — Front 4: 120-dps Certified 2D $(s, q)$-Atlas & General-$q$ Closed Form for $s = -4$

For arbitrary $q \in (0, 1)$, the Chebyshev reduction ([`general_5d_transcendence_forcing_theory.md`](file:///D:/Math/operator_theory/theorems/general_5d_transcendence_forcing_theory.md) eq. (2.7)) gives the exact closed-form generator at $s = -4$ (verified against direct quadrature to $8.36 \times 10^{-49}$ in Check `4.2`):
$$\Phi_{-4, q}^{\mathrm{BC}}(x) \;=\; \frac{1}{2 q^{1/4}}\Bigl(\operatorname{artanh} z_q(x) + \arctan z_q(x) - \operatorname{artanh} q^{1/4} - \arctan q^{1/4}\Bigr), \qquad z_q(x) := \frac{q^{1/4} x}{\bigl((1 - q) + q x^4\bigr)^{1/4}} \in (0, 1). \tag{4.1}$$

#### Table IV.1 — 140-dps Certified 2D $(s, q)$-Atlas at $q = \frac{1}{2}$ (28 of 130+ Exact Certified Digits Shown; 90 Total $(pair, s, q)$ Entries Across $q \in \{\frac{1}{4}, \frac{1}{2}, \frac{3}{4}\}$ Certified with Max Relative Residual $4.20 \times 10^{-134}$, Check `4.1`)

| Pair $(a, b)$ | $s = -4$ *(transc. curve)* | **$s = -2$** *(Relativistic $\operatorname{SO}^+(1,1)$)* | **$s = -1$** *(Bilinear $\mathbb{G}_m$)* | **$s = 0$** *(Power-Mean $\mathbb{G}_a$)* | $s = +1$ *(Box–Cox Strip 1)* | Unconditional Status on $\overline{\mathcal{G}}_{\mathrm{alg}}$ |
|---|---|---|---|---|---|---|
| **$(e, \pi)$** | `8.144535946586254409015725025` | `7.453528706863719412277675624` | `6.699804352361202769643240862` | `5.862088969482105854612540465` | `5.331055179438116257495279544` | $\le \mathbf{1}$ hit (every 2-term pair $\in \mathbb{T}$!) |
| **$(\pi, \pi)$** | `9.408228886208850245106890216` | `8.556346551504789385608435550` | `7.576394854134472547879888883` | `6.476555210737108844657903600` | `5.812614593200093506499730019` | **`0` hits** (ALL individually $\in \mathbb{T}$!) |
| **$(e, e)$** | `7.050545243300117509814412727` | `6.490647288392061890526423389` | `5.912809877924370348975501202` | `5.278242231035668354046546734` | `4.856289075401847351910331803` | **`0` hits** (ALL individually $\in \mathbb{T}$; $\le 1$ on $s=1$!) |
| **$(\gamma, \pi)$** | `2.127154745591080594719295578` | `2.201090673969773767672860539` | `2.266092405441464799341145002` | `2.347639771991586723511983704` | `2.427242890946299109008162264` | $\le \mathbf{1}$ hit *(increasing in $s$; zero $\gamma$ assumptions!)* |
| **$(G, \pi)$** | `2.922363974172540132367918102` | `2.947178696951280219572881218` | `2.967574514687586702647413532` | `2.991221323961062056174248775` | `3.011930441711405139472652496` | $\le \mathbf{1}$ hit *(increasing in $s$; zero $G$ assumptions!)* |
| **$(\pi, e^\pi)$** | `69.25643767723236154282522894` | `61.73899635482217961658536972` | `48.99045763024393238572818037` | `31.16912113979916413018231191` | `26.29907409283971635777597955` | **`0` hits** (ALL individually $\in \mathbb{T}$ via Nesterenko!) |

---

## Honest `[NULL]` & `[OPEN]` Boundaries

1. **`[NULL]` Global $s$-Axis Convexity/Concavity:** Neither $y(s) = A_{s, q}^{\mathrm{BC}}(a, b)$ nor $\ln y(s)$ is globally convex or concave on $\mathbb{R}$; both are bounded S-curves with inflection ($s_{\mathrm{infl}}(e, \pi; \frac{1}{2}) \approx -0.7969$).
2. **`[NULL]` Universal Strip-3 Tetration Transcendence on $s = -2$:** The Pell–NSW integers $\{a_k\} = \{1, 7, 41, 239, 1393, \dots\}$ stay strictly inside $\mathbb{Z}$ at ALL tetration heights $m \ge 1$ at $q = \frac{1}{2}$ (generalized Pell conics $(d - m) + m a^2 = d r^2$ at general $q = m/d$).
3. **`[OPEN]` $\ge 3$ Rational $s$-Axis Hits Strictly Inside $\mathbb{Q} \setminus \{-2, -1, 0\}$:** While we proved sharp ceiling $\le 2$ on $\overline{\mathcal{G}}_{\mathrm{alg}} \cup \{(s_*, q_*)\}$ and certified 2-hit transcendental witnesses on $(-4, 1)$, ruling out 3 simultaneous algebraic hits at three transcendental curvatures (e.g., $s \in \{-4, 1, 2\}$) for an arbitrary transcendental pair $(a, b) \in \mathbb{T}_{>1}^2$ remains open unconditionally.
4. **`[OPEN]` Irrational Algebraic $q$ on $s = 0$:** For $q \in (\overline{\mathbb{Q}}\setminus\mathbb{Q})\cap(0,1)$ and algebraic $(a, b)$, proving $A_{0, q}^{\mathrm{BC}}(a, b) \notin \overline{\mathbb{Q}}$ unconditionally for all algebraic targets $y$ (i.e., $y^p - a^p - b^p = -1$) requires Three-Exponentials/Schanuel beyond Gelfond–Schneider (which already rules out $y = a^r, r \in \mathbb{Q}$).
5. **`[OPEN]` Individual Transcendence of $e + \pi, e\pi, \pi^\pi, \gamma, G$:** Every unconditional theorem here respects the classical transcendence barrier; individual transcendence of $e+\pi, e\pi, \pi^\pi, \gamma, G$ remains open unconditionally.

---

## Verification Ledger ([`verify_sr_plane_forcing_and_relativistic_s2_5d.py`](file:///D:/Math/operator_theory/scratch/verify_sr_plane_forcing_and_relativistic_s2_5d.py))

Single deterministic run (`OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`, `RAYON_NUM_THREADS=4`, `python -u`, **14/14 PASSED, 0 FAILED in $10.16\,\mathrm{s}$**, exit code `0`):
- **Part 1 (`1.1–1.5`, 5/5 PASS):** `SO^+(1,1)` / Einstein velocity addition / radical law / global inverse / $q \to 0, 1$ limits (`1.1`); symmetric hyperbola level curve + diagonal biquadratic + Strip-2 square root (`1.2`); Chebyshev–Lucas Strip-2 law + GS witnesses $M_{-2, 1/2}(2, \sqrt{2})$ vs algebraic $M_{0, 1/2}(2, \sqrt{2}) = 11 - 6\sqrt{2}$ (`1.3`); Strip-3 height-3 transcendence $T_{-2, 1/2}^{(3)}(2) \in \mathbb{T}$, Pell exception $T_{-2, 1/2}^{(2)}(7) = 275807 \in \mathbb{Z}$, $s = -1$ height-4 transcendence $T_{-1, 1/2}^{(4)}(2) \in \mathbb{T}$ (`1.4`); NSW Pell sub-semigroup $A(a_j, a_k) = a_{j+k}, M(a_k, n) = a_{nk}$ + irrational-$q$ closure at $q = 1/\sqrt{2}$ (`1.5`).
- **Part 2 (`2.1–2.4`, 4/4 PASS):** Exact `SymPy` zero-exception 2-point collapse across all 6 pairs of $\mathcal{G}_{\mathrm{alg}}$ (`2.1`); KL Jacobian positivity + 140-dps 2-hit transcendental witnesses on $(-1, 1)$ and $(-4, 1)$ (`2.2`); sigmoid inflection $s_{\mathrm{infl}}(e, \pi; \frac{1}{2}) = -0.796876\ldots$ (`2.3`); Box–Cox $(e, e)$ Case III-log sharpening $\sup y'(u) = 2 - \ln(2e - 1) < 2 \implies N_{\mathrm{int}}^{(1, \mathrm{BC})}(e, e) \le 1$ (`2.4`).
- **Part 3 (`3.1–3.3`, 3/3 PASS):** Diagonal $(e, e), (\pi, \pi)$, Nesterenko $(\pi, e^\pi)$, and $(\gamma, \pi), (G, \pi)$ 140-dps certifications (`3.1`); Six Exponentials disjoint-Galois Strip-2 triples (`3.2`); exact quadratic-in-$e^2/\pi^2$ pullbacks and MVT 2-log pullback on CF convergents (`3.3`).
- **Part 4 (`4.1–4.2`, 2/2 PASS):** 90-entry 140-dps 2D $(s, q)$-atlas (max rel res `4.20e-134`, `4.1`) and general-$q$ closed-form $s = -4$ vs direct quadrature (`8.36e-49`, `4.2`).
