# Integration Within the $(s, q, r, a, b)$ Geometry

**Author:** `(s, q, r, a, b)` Geometry Integration Researcher  
**Scope:** Rigorous integration theory across all coordinates of the $(s, q, r, a, b)$ hyperoperation geometry — covering rank integration in $q$ (Part I), duality-exponent and Stieltjes/Thorin mixture integration over $(s, q)$ (Part II), carrier integration in $(a, b)$ including the exact $\Psi$-Potential Theorem, unit-square hyperoperation volumes, and the $(s, q)$-deformed Sophomore's Dream (Part III), complex contour and elliptic Legendre-circle period integrals (Part IV), and rank-calculus integration with canonical $\Phi$-weighted volume forms via the second potential $\Omega_{s,q}$ (Part V).  
**Companion files:** [`theorems/DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) ($\mathcal{L}_2$ convention: $\{ab = a^b\}$), [`theorems/sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md), [`theorems/iterated_sophomores_dream.md`](file:///D:/Math/operator_theory/theorems/iterated_sophomores_dream.md), [`paper4/sections/surface.tex`](file:///D:/Math/operator_theory/paper4/sections/surface.tex), [`paper4/sections/calculus.tex`](file:///D:/Math/operator_theory/paper4/sections/calculus.tex), [`paper4/sections/elliptic.tex`](file:///D:/Math/operator_theory/paper4/sections/elliptic.tex), and [`lean/Hyperops/Groups/QuantumRank.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/QuantumRank.lean).  
**Verification script:** [`scratch/verify_sqr_integration.py`](file:///D:/Math/operator_theory/scratch/verify_sqr_integration.py) (30-digit `mpmath` batched run; all assertions passed in $15.34\,\mathrm{s}$).

**Provenance tags:**
- **`[PROVED]`**: Complete, self-contained analytic proof in this file (or direct reduction to a proved theorem in Papers 2–4 / `sur_geometry_continuation.md`).
- **`[NUMERICAL]`**: High-precision numerical verification in `scratch/verify_sqr_integration.py` (typically $24$–$31$ digits for closed forms, $12$–$16$ digits for multi-dimensional volumes).
- **`[OPEN]`**: Precisely formulated open problem.

---

## Executive Summary of Main Results

| Part & Label | Headline Result | Status |
|---|---|---|
| **I · Thm. I.1** | **Elementary Inverse-Rank Reduction ($s = 1$):** Lambert $W$ disappears completely from $\overline{A}_1(a,b) = \mathcal{F}(a+b, ab)$ and $\overline{M}_1(a,b) = \mathcal{F}(ab, a^b)$, where $\mathcal{F}(u,v) = v - \int_u^v \frac{y-u}{(y-u)-\ln(y/v)}\,dy$, with sharp midpoint bias ($\mathcal{F}(u,v)$ strictly closer to $u$ on $[1,\infty)^2$ and to $v$ on $(0,1]^2$). | `[PROVED]` + `[NUMERICAL]` |
| **I · Thm. I.2** | **Non-Elementarity of Inverse-Rank & Rank Antiderivatives:** For all $u \in \mathbb{C}, v \in \mathbb{C}^\times$, $\int \frac{y-u}{(y-u)-\ln(y/v)}\,dy \notin \mathcal{E}_y$; consequently $\int A_{1,q}(a,b)\,dq \notin \mathcal{E}_q$ off $\mathcal{L}_1$ and $\int M_{1,q}(a,b)\,dq \notin \mathcal{E}_q$ off $\mathcal{L}_2$ (10-line Liouville proof). | `[PROVED]` |
| **I · Thm. I.3** | **Exact Closed Forms at $s = -1$ and $s = -2$:** $\overline{A}_{-1}^{\mathrm{BC}} = \frac{a+b+ab-1}{2}$, $\overline{M}_{-1}^{\mathrm{BC}}(a,b) = 1 + \int_1^a \frac{t^b-1}{t-1}\,dt$, $\overline{A}_{-1}^{\mathrm{deg}} = 4 + (8\ln 2 - 5)(S-4) + (4 - 5\ln 2)(P-4)$, $\overline{A}_{-1}^{\mathrm{can}} = 1 + J + \frac{S+P-3}{2}E_0$ (depends ONLY on $a+b+ab$!), and elementary $\overline{A}_{-2}^{(0)}(a,b) = a\,I(b) + b\,I(a)$. | `[PROVED]` + `[NUMERICAL]` |
| **I · Thm. I.4** | **Exact $s$-Monotonicity & Reversal:** Via $\partial_s(\Phi''_{s,q}/\Phi'_{s,q}) = \frac{q(1-q)x^{s-1}\ln x}{(q+(1-q)x^s)^2}$, $\overline{A}_s^{\mathrm{can}}(a,b)$ (for $a,b \ge 1$) and $\overline{M}_s^{\mathrm{can}}(a,b)$ (for $a \ge 1, b > 1$) are strictly decreasing in $s \in \mathbb{R}$; in Box–Cox gauge, $\overline{A}_s^{\mathrm{BC}}$ decreases in $s$ on $(1,\infty)^2$ and **reverses** (increases) on $(0,1)^2$. | `[PROVED]` + `[NUMERICAL]` |
| **I · Thm. I.5** | **$s$-Generalization of `QuantumRank.lean`:** Exact $s$-invariant identity $-\ln x = \int_0^1 \frac{1 - a_{s,q}(x)^s}{s q}\,dq$ for all $s \in \mathbb{R}$; unpowered $K_s(x) = \int_0^1 \frac{1-a_{s,q}(x)}{q}\,dq$ strictly increases in $s$ from linear entropy $1 - x$ ($s = -1$) through $\operatorname{Ein}(-\ln x)$ ($s = 0$) to Umegaki $-\ln x$ ($s = 1$). | `[PROVED]` + `[NUMERICAL]` |
| **II · Thm. II.1** | **Stolarsky-Mean & Reflection Duality Theorem:** $\int_0^1 \Phi'_{s,q}(x)\,dq = \frac{s}{s+1}\frac{x^{s+1}-1}{x(x^s-1)} = E_{s+1, s}(1, x^{-1})$ for all $s \in \mathbb{R}$, obeying exact reflection duality $\overline{\Phi}'_s(x)\,\overline{\Phi}'_{-1-s}(x) = x^{-1}$ about $s = -\frac{1}{2}$ (where $\overline{\Phi}'_{-1/2}(x) = x^{-1/2}$) and exact log-average $\int_{-1}^0 \ln\overline{\Phi}'_s(x)\,ds = -\frac{1}{2}\ln x$. | `[PROVED]` + `[NUMERICAL]` |
| **II · Prop. II.2–II.3** | **Rank-Averaged Stieltjes Mixtures & $\overline{\Phi}_s^{\mathrm{can}}(x)$:** Averaging $\nu_{s,q}$ over $q \in [0,1]$ yields the log-odds Cauchy law $\frac{db}{b(1-b)(\pi^2 + \ln^2(b/(1-b)))}$ at $s = 0$ and the exact **arcsine law** $\operatorname{Beta}(\frac{1}{2},\frac{1}{2})$ at $s = -\frac{1}{2}$. Exact closed forms for $\overline{\Phi}_s^{\mathrm{can}}(x)$ include $\frac{1}{2} - \operatorname{Li}_2(1-x)$ ($s = -1$) and $\frac{1}{2} - \operatorname{Ein}(-\ln x)$ ($s = 0$). | `[PROVED]` + `[NUMERICAL]` |
| **III · Thm. III.1** | **$\Psi$-Potential Integration Theorem:** $\int_{b_1}^{b_2} M_{s,q}(a,b)\,db = \frac{\Psi_{s,q}(M_{s,q}(a,b_2)) - \Psi_{s,q}(M_{s,q}(a,b_1))}{\Phi_{s,q}(a)}$ with $\Psi'_{s,q}(y) = y\Phi'_{s,q}(y)$ (elementary iff $s = 0$ or $2/s \in \mathbb{Z}$ by Chebyshev's theorem; quadratic $\frac{1-q}{2}y^2 + qy$ at $s = 1$). Reduces $V_M(1, q)$ to a single **Lambert-$W$-free** 1D integral, and gives exact closed forms for $V_M^{\mathrm{BC}}(-1, q)$ and $V_M^{\mathrm{can}}(-1, q)$ via $\Lambda_2(z)$. | `[PROVED]` + `[NUMERICAL]` |
| **III · Thm. III.2** | **Unit-Square Hyperoperation Volumes & $r = 2$ V-Corner:** Exact Rank-0 closed form $V_0(h) = \frac{2}{3} + \frac{\pi^2}{6}h^2 - 2h^3(\frac{3}{4}\zeta(3) + \operatorname{Li}_3(-e^{-1/h}))$; integer-rank bounce $V_0(1/\ln 2) \approx 1.5143 \to 1 \to \frac{1}{4} \to \ln 2 \approx 0.6931$; exact endpoint slopes $V'_A(0^+) = -\frac{1}{2}-2\ln 2$, $V'_A(1^-) = -\frac{2}{9}$, $V'_M(0^+) = \frac{3}{2}$, $V'_M(1^-) = \frac{5}{2}\ln 3 - 2\ln 2 - 1$; exact 3D volumes at $s = -1$ and 3D/4D numerical strip volumes. | `[PROVED]` + `[NUMERICAL]` |
| **III · Thm. III.3** | **$(s, q)$-Deformed Sophomore's Dream $I(s, q) = \int_0^1 M_{s,q}(x,x)\,dx$:** Exact incomplete-gamma series for $I^{\mathrm{BC}}(-1, q)$ reducing term-by-term to Bernoulli's $\sum (-1)^{m-1} m^{-m}$ at $q = 1$; exact **rational Beta-sum sequences** $I^{\mathrm{can}}(0, 1 - \frac{1}{m}), I^{\mathrm{BC}}(0, 1-\frac{1}{m}) \in \mathbb{Q}$ ($m = 2 \implies \frac{341}{560}, \frac{341}{420}$) converging to $\int_0^1 x^x\,dx$; exact $I(1, q)$ endpoint slopes $\frac{7}{4}$ and $\sum (-1)^n(\frac{2^n}{(n+1)^{n+1}} - \frac{1}{(n+3)^{n+1}})$; non-monotone $s$-crossover at $q \approx 0.48$. | `[PROVED]` + `[NUMERICAL]` |
| **IV · Thm. IV.1** | **Period-Integral Characterization of $\mathcal{L}_1, \mathcal{L}_2$ & $s$-Contrast:** At $s = 1$, all loop continuation integrals of $\mathbf{A}_{1,a,b}\,dq$ vanish $\iff (a,b) \in \mathcal{L}_1$ (with local jump $-\frac{4}{3}c_k \varepsilon^{3/2}$ and double-loop uniformizer residue $2c_k \neq 0$); at $s = -1$ canonical gauge all periods vanish identically; in degeneracy gauge $\operatorname{Res}_{q=-1} A_{-1,q}^{\mathrm{deg}} = 8(a+b) - 5ab - 12$. | `[PROVED]` + `[NUMERICAL]` |
| **IV · Thm. IV.2** | **Elliptic Legendre-Circle Exterior Cauchy Moments:** On any circle $\widetilde{\Gamma}_R$ encircling the Legendre circle $\mathcal{C}_\Lambda$ and principal singularities in $\mathbb{C}_\alpha$, $\frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} A_\alpha^{\mathrm{ell}}\,d\alpha = \zeta(a+b) - \zeta(a) - \zeta(b)$ (vanishing $\iff (a,b) \in \mathcal{L}_1^{\mathrm{ell}}$), with exact higher moments $-\wp(a+b)\Delta\zeta$ and $(\wp(a+b)^2 - \frac{1}{2}\wp'(a+b)\Delta\zeta)\Delta\zeta$. | `[PROVED]` + `[NUMERICAL]` |
| **V · Thm. V.1** | **Second Potential $\Omega_{s,q}$ & Exact Double $\Phi$-Weighted Integrals:** With $\Omega'_{s,q} = \Psi_{s,q}\Phi'_{s,q}$ (cubic polynomial at $s = 1$, monomial at $s = 0$), BOTH $\iint_{[a_1,a_2]\times[b_1,b_2]} A_{s,q}\,d\Phi_{s,q}(a)\,d\Phi_{s,q}(b)$ and $\iint_{[a_1,a_2]\times[b_1,b_2]} M_{s,q}\,\Phi_{s,q}(a)\,d\Phi_{s,q}(a)\,db$ collapse to exact 4-corner evaluations of $\Omega_{s,q}$, clarifying the incompatible canonical 4-forms on Strip 1 vs. Strip 2. | `[PROVED]` + `[NUMERICAL]` |

---

## Standing Conventions and Gauges

We adopt the exact generator surface and gauge conventions of [`sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md) §1.1 and [`paper4/sections/surface.tex`](file:///D:/Math/operator_theory/paper4/sections/surface.tex) Definition `def:surface`:
- For $s \in \mathbb{R}$, $q \in [0, 1]$, and $u > 0$,
  $$\Phi'_{s,q}(u) := \begin{cases} \bigl[(1-q) + q u^{-s}\bigr]^{1/s}, & s \neq 0, \\ u^{-q}, & s = 0, \end{cases} \qquad a_{s,q}(u) := \frac{1}{\Phi'_{s,q}(u)}.$$
- **Canonical $+ \to \times$ gauge:** $\Phi_{s,q}^{\mathrm{can}}(u) := (1-q) + \int_1^u \Phi'_{s,q}(t)\,dt$, satisfying $\Phi_{s,0}^{\mathrm{can}}(u) = u$ and $\Phi_{s,1}^{\mathrm{can}}(u) = \ln u$ for every $s \in \mathbb{R}$ (matching Construction A identically at $s = 1$).
- **Box–Cox / identity-$1$ gauge:** $\Phi_{s,q}^{\mathrm{BC}}(u) := \int_1^u \Phi'_{s,q}(t)\,dt$.
- **Degeneracy ($2\circ 2 = 4$) gauge:** $\Phi_{s,q}^{\mathrm{deg}}(u) := \Phi_{s,q}^{\mathrm{can}}(u) - (\Phi_{s,q}^{\mathrm{can}}(4) - 2\Phi_{s,q}^{\mathrm{can}}(2))$, with $e(q) = \frac{4q}{1+3q}$ at $s = -1$.
- **Boundary-zero gauge ($s \le 0, q \in [0,1)$):** $\Phi_{s,q}^{(0)}(u) := \int_0^u \Phi'_{s,q}(t)\,dt$.
- Transported operations: $A_{s,q}(a, b) := \Phi_{s,q}^{-1}(\Phi_{s,q}(a) + \Phi_{s,q}(b))$ (Strip 1, $r = 1 + q$) and $M_{s,q}(a, b) := \Phi_{s,q}^{-1}(b\,\Phi_{s,q}(a))$ (Strip 2, $r = 2 + q$), with rank-averaged operations $\overline{A}_s(a, b) := \int_0^1 A_{s,q}(a, b)\,dq$ and $\overline{M}_s(a, b) := \int_0^1 M_{s,q}(a, b)\,dq$.

---

## Part I — Rank Integration Across the $(s, q)$ Surface

### 1.1. Elementary Inverse-Rank Reduction at $s = 1$ (Construction A)

For $s = 1$, $\Phi_{1,q}(u) = (1-q)u + q\ln u$ is **affine in $q$**, so the defining equations of both Strip 1 and Strip 2 invert algebraically for $q$ as a rational-logarithmic function of the output $y$, eliminating Lambert $W$ completely from the rank-averaged operations.

**Theorem I.1 (Elementary inverse-rank reduction and midpoint bias at $s = 1$).** `[PROVED]`  
Define the two-variable strict mean $\mathcal{F} : \mathbb{R}_{>0}^2 \to \mathbb{R}_{>0}$ by
$$\mathcal{F}(u, v) := \begin{cases} v - \displaystyle\int_u^v \frac{y - u}{(y - u) - \ln(y/v)}\,dy = u + \int_u^v \frac{\ln(v/y)}{(y - u) + \ln(v/y)}\,dy, & u \neq v, \\[8pt] u, & u = v. \end{cases} \tag{1.1}$$
1. **Universal Lambert-$W$-free reduction:** For every $(a, b) \in \mathbb{R}_{>0}^2$,
   $$\overline{A}_1(a, b) := \int_0^1 A_{1,q}(a, b)\,dq = \mathcal{F}(a + b,\, ab), \qquad \overline{M}_1(a, b) := \int_0^1 M_{1,q}(a, b)\,dq = \mathcal{F}(ab,\, a^b). \tag{1.2}$$
   In particular, $\overline{A}_1(a,b) = a+b = ab$ on $\mathcal{L}_1 = \{a+b = ab\}$ and $\overline{M}_1(a,b) = ab = a^b$ on $\mathcal{L}_2 = \{ab = a^b\}$.
2. **Exact diagonal tangent (small-gap weight):** $\mathcal{F}$ is $C^\infty$ on $\mathbb{R}_{>0}^2$, and as $v \to u > 0$,
   $$\mathcal{F}(u, v) = u + w(u)(v - u) + O\bigl((v - u)^2\bigr), \qquad w(u) := \begin{cases} \dfrac{u\ln u - (u - 1)}{(u - 1)^2}, & u \neq 1, \\[6pt] \tfrac{1}{2}, & u = 1. \end{cases} \tag{1.3}$$
3. **Global midpoint bias:** For all $u \neq v$:
   - If $u, v \ge 1$, then $\mathcal{F}(u, v)$ lies **strictly closer to $u$** than to $v$:
     $$u < \mathcal{F}(u, v) < \frac{u + v}{2} \quad (1 \le u < v), \qquad \frac{u + v}{2} < \mathcal{F}(u, v) < u \quad (1 \le v < u).$$
   - If $0 < u, v \le 1$, then $\mathcal{F}(u, v)$ lies **strictly closer to $v$** than to $u$:
     $$\frac{u + v}{2} < \mathcal{F}(u, v) < v \quad (0 < u < v \le 1), \qquad v < \mathcal{F}(u, v) < \frac{u + v}{2} \quad (0 < v < u \le 1).$$

*Proof.*
(1) Put $u := a+b$, $v := ab$ on Strip 1 (resp. $u := ab$, $v := a^b$ on Strip 2). In either case, $y(q)$ solves
$$(1 - q)(y - u) + q\ln(y/v) = 0 \qquad (q \in [0, 1]), \tag{1.4}$$
with $y(0) = u$ and $y(1) = v$. If $u = v$, then $y(q) \equiv u$ and $\int_0^1 y(q)\,dq = u = \mathcal{F}(u, u)$. Assume $u \neq v$. For every $q \in (0, 1)$, $y(q)$ lies strictly between $u$ and $v$ (if $u < v$ and $y \le u$, both terms in (1.4) are $\le 0$ and the second is $< 0$; symmetrically for $y \ge v$ and for $v < u$). Differentiating (1.4) in $q$ and using $\ln(y/v) = -\frac{1-q}{q}(y - u)$ yields
$$\Phi'_{1,q}(y)\,y'(q) = (y - u) - \ln(y/v) = \frac{y - u}{q},$$
which has the strict constant sign $\operatorname{sgn}(v - u) \neq 0$ on $(0, 1)$. Hence $q \mapsto y(q)$ is a strictly monotone real-analytic diffeomorphism from $[0, 1]$ onto the closed interval between $u$ and $v$, with inverse
$$q(y) = \frac{y - u}{(y - u) - \ln(y/v)} = \frac{y - u}{(y - u) + \ln(v/y)}, \qquad q(u) = 0,\quad q(v) = 1.$$
Integrating by parts on $[0, 1]$ and substituting $y = y(q)$ gives
$$\int_0^1 y(q)\,dq = \bigl[q\,y(q)\bigr]_0^1 - \int_0^1 q\,y'(q)\,dq = v - \int_u^v q(y)\,dy = u + \int_u^v (1 - q(y))\,dy,$$
valid for both orientations $u < v$ and $v < u$ because $\int_u^v dy = v - u$ carries the orientation sign. This proves (1.1)–(1.2).

(2) Putting $y = u + t(v - u)$ ($t \in [0, 1]$) and $v = u + \varepsilon$ yields $y - u = t\varepsilon$ and $\ln(v/y) = \frac{(1-t)\varepsilon}{u} + O(\varepsilon^2)$ uniformly on $[0, 1]$, so $1 - q(y) = \frac{1-t}{1 + (u-1)t} + O(\varepsilon)$. Integrating over $t \in [0, 1]$ gives
$$w(u) = \int_0^1 \frac{1 - t}{1 + (u - 1)t}\,dt = \frac{1}{(u - 1)^2}\int_1^u \frac{u - s}{s}\,ds = \frac{u\ln u - (u - 1)}{(u - 1)^2} \quad (u \neq 1),$$
with limit $w(1) = \frac{1}{2}$ (and $w(u) \sim \frac{\ln u}{u} \to 0$ as $u \to \infty$, $w(u) \to 1$ as $u \to 0^+$).

(3) If $1 \le u < v$, then every $y \in (u, v)$ satisfies $y > 1$, so $\ln(v/y) < \frac{v}{y} - 1 = \frac{v - y}{y} < v - y$. Since $t \mapsto \frac{t}{(y-u)+t}$ is strictly increasing for $t > 0$ (as $y - u > 0$),
$$1 - q(y) = \frac{\ln(v/y)}{(y - u) + \ln(v/y)} < \frac{v - y}{(y - u) + (v - y)} = \frac{v - y}{v - u}.$$
Integrating over $y \in [u, v]$ yields $\mathcal{F}(u, v) < u + \frac{v - u}{2} = \frac{u + v}{2}$. If $1 \le v < u$, then every $y \in (v, u)$ satisfies $y > v \ge 1$, so $\ln(y/v) < \frac{y - v}{v} \le y - v$, giving $\frac{\ln(y/v)}{(u-y)+\ln(y/v)} < \frac{y-v}{u-v}$; integrating over $[v, u]$ yields $\mathcal{F}(u, v) = u - \int_v^u (1 - q(y))\,dy > u - \frac{u - v}{2} = \frac{u + v}{2}$. For $0 < u, v \le 1$, the reverse elementary inequality $\ln(1/x) > 1 - x$ ($x \in (0, 1)$) gives $\ln(v/y) > \frac{v - y}{v} \ge v - y$ (for $u < y < v \le 1$) and $\ln(y/v) > \frac{y - v}{y} > y - v$ (for $v < y < u \le 1$), reversing both inequalities. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py` (30 dps): direct quadrature of $A_{1,q}, M_{1,q}$ vs. (1.1)–(1.2) agrees to **$0.0$** ($< 10^{-30}$) across all nine test pairs:

| Operation | Pair $(a, b)$ | Endpoints $(u, v)$ | Exact rank average (22 digits) | $|\text{direct} - \text{IBP}|$ |
|---|---|---|---|---|
| $\overline{A}_1$ | $(2, 3)$ | $(5, 6)$ | $5.237228839055423632731$ | $0.0$ |
| $\overline{A}_1$ | $(1, 1)$ | $(2, 1)$ | $1.535221959572285409106$ | $0.0$ |
| $\overline{A}_1$ | $(\tfrac{1}{2}, \tfrac{1}{2})$ | $(1, \tfrac{1}{4})$ | $0.5058478345900620490941$ | $0.0$ |
| $\overline{A}_1$ | $(3, \tfrac{3}{2}) \in \mathcal{L}_1$ | $(\tfrac{9}{2}, \tfrac{9}{2})$ | $4.5$ | $0.0$ |
| $\overline{M}_1$ | $(2, 3)$ | $(6, 8)$ | $6.414211604982329894301$ | $0.0$ |
| $\overline{M}_1$ | $(3, 2)$ | $(6, 9)$ | $6.594022858998081484611$ | $0.0$ |
| $\overline{M}_1$ | $(\tfrac{1}{2}, 2)$ | $(1, \tfrac{1}{4})$ | $0.5058478345900620490941$ | $0.0$ |
| $\overline{M}_1$ | $(\tfrac{1}{2}, \tfrac{1}{2})$ | $(\tfrac{1}{4}, \tfrac{1}{\sqrt{2}})$ | $0.5178321333134604065771$ | $0.0$ |
| $\overline{M}_1$ | $(2, 2) \in \mathcal{L}_2$ | $(4, 4)$ | $4.0$ | $0.0$ |

*(Notice $\overline{A}_1(\tfrac{1}{2}, \tfrac{1}{2}) = \overline{M}_1(\tfrac{1}{2}, 2) = \mathcal{F}(1, \tfrac{1}{4})$, confirming Theorem I.1(1) directly!)*

---

### 1.2. Non-Elementarity of the Inverse-Rank and Rank Antiderivatives

**Theorem I.2 (Non-elementarity via Liouville's Theorem).** `[PROVED]`  
1. For **every** $u \in \mathbb{C}$ and $v \in \mathbb{C}^\times$, the indefinite integral
   $$\int \frac{y - u}{(y - u) - \ln(y/v)}\,dy \;\notin\; \mathcal{E}_y$$
   is **non-elementary** over $\mathbb{C}(y)$. (Equivalently, $\int \frac{\ln(v/y)}{(y-u)-\ln(y/v)}\,dy \notin \mathcal{E}_y$.)
2. Consequently, for every $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$, the rank antiderivative $\int A_{1,q}(a, b)\,dq \notin \mathcal{E}_q$ is **non-elementary** as a function of $q$; and for every $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_2$, $\int M_{1,q}(a, b)\,dq \notin \mathcal{E}_q$.

*Proof.*
(1) Let $k := \mathbb{C}(y)$ with derivation $' = d/dy$, and let $F := k(\ell)$ where $\ell := \ln(y/v)$ ($\ell' = 1/y$, transcendental over $k$, constant field $\mathbb{C}$). Put $p(\ell) := \ell - (y - u) \in k[\ell]$ (a monic linear irreducible polynomial in $k[\ell]$), so the integrand is $f = \frac{u - y}{p(\ell)} \in F$. Notice that
$$p'(\ell) = \frac{1}{y} - 1 = \frac{1 - y}{y} \in k^\times,$$
so $\deg_\ell(p') = 0 < 1 = \deg_\ell(p)$ and $\gcd_{k[\ell]}(p, p') = 1$.

Suppose for contradiction that $\int f\,dy \in \mathcal{E}_y$. By Liouville's Theorem over the elementary differential field $F = k(\ell)$, there exist $w \in F$, constants $c_1, \dots, c_m \in \mathbb{C}$, and $u_1, \dots, u_m \in F^\times$ such that
$$f = w' + \sum_{j=1}^m c_j\,\frac{u_j'}{u_j}. \tag{1.5}$$
Let $v_p$ be the $p$-adic valuation on $F = k(\ell)$. Writing $u_j = p^{n_j} \tilde u_j$ ($n_j \in \mathbb{Z}$, $v_p(\tilde u_j) = 0$) gives
$$\frac{u_j'}{u_j} = n_j\,\frac{p'}{p} + \frac{\tilde u_j'}{\tilde u_j}, \qquad v_p\!\left(\frac{\tilde u_j'}{\tilde u_j}\right) \ge 0,$$
so every logarithmic term has $v_p \ge -1$. Since $v_p(f) = -1$, (1.5) forces $v_p(w') \ge -1$. On the other hand, if $v_p(w) = -r \le -1$, writing $w = a p^{-r} + O(p^{-r+1})$ with $a \in k^\times$ gives $w' = -r a p'\,p^{-(r+1)} + O(p^{-r})$, so $v_p(w') = -(r + 1) \le -2$ (since $p' \in k^\times$), a contradiction. Hence $v_p(w) \ge 0$, which implies $v_p(w') \ge 0$ (as $k[\ell]$ is $'$-stable and $p \nmid p'$). Multiplying (1.5) by $p(\ell)$ and evaluating modulo $p(\ell)$ (setting $\ell = y - u$) extracts the exact $p^{-1}$-residue in $k = \mathbb{C}(y)$:
$$u - y = \left(\sum_{j=1}^m c_j n_j\right) p' = C\,\frac{1 - y}{y}, \qquad C := \sum_{j=1}^m c_j n_j \in \mathbb{C}.$$
Clearing the denominator $y$ yields the polynomial identity $-y^2 + (u + C)y - C = 0$ in $\mathbb{C}[y]$, forcing $-1 = 0$, contradiction.

(2) Let $(a, b) \notin \mathcal{L}_1$ ($u = a+b \neq ab = v$), and suppose $G(q) \in \mathcal{E}_q$ satisfies $G'(q) = A_{1,q}(a, b)$ on a subinterval of $(0, 1)$. Because $q_A(y) = \frac{y-u}{(y-u)-\ln(y/v)}$ is elementary in $y$ and $A_{1, q_A(y)}(a, b) = y$, the composition $H(y) := y\,q_A(y) - G(q_A(y))$ lies in $\mathcal{E}_y$ and satisfies
$$H'(y) = q_A(y) + y\,q_A'(y) - G'(q_A(y))\,q_A'(y) = q_A(y) + \bigl(y - A_{1, q_A(y)}(a,b)\bigr)q_A'(y) = q_A(y),$$
contradicting part (1). The Strip-2 proof for $(a,b) \notin \mathcal{L}_2$ is identical. $\square$

*(Remark: Theorem I.2 settles non-elementarity of the **indefinite** integrals in $y$ and $q$; whether the **definite** function $(u, v) \mapsto \mathcal{F}(u, v)$ is elementary in $(u, v)$ remains `[OPEN]`, see Open Problem 1.)*

---

### 1.3. Exact Closed Forms at $s = -1$ and $s = -2$

Unlike $s = 1$, for $s \neq 1$ the curve $q \mapsto A_{s,q}^{\mathrm{can}}(a,b)$ is not monotone in general (for instance, at $s = -1$ and $(2, 2)$, $A_{-1,0}^{\mathrm{can}} = A_{-1,1}^{\mathrm{can}} = 4$ while $A_{-1, 1/2}^{\mathrm{can}}(2,2) = \frac{9}{2}e^{1/4} - 1 \approx 4.778 > 4$). Nevertheless, the exact algebraic/exponential structure of $s = -1$ and $s = -2$ (`sur_geometry_continuation.md` Theorem I.4) yields completely explicit closed forms for the rank averages.

**Theorem I.3 (Exact rank averages at $s = -1$ and $s = -2$).** `[PROVED]`  
Fix $a, b > 0$ and put $S := a + b$, $P := ab$. Define the two universal Gaussian constants
$$E_0 := \int_0^1 e^{q(1-q)}\,dq = e^{1/4}\sqrt{\pi}\,\operatorname{erf}\!\left(\frac{1}{2}\right), \qquad J := \int_0^1 \frac{e^{q(1-q)} - 1}{q}\,dq = \sum_{n=1}^\infty \frac{(n-1)!}{(2n)!} = \frac{1}{2}\,{}_2F_2\!\left(1, 1;\, \frac{3}{2}, 2;\, \frac{1}{4}\right).$$
1. **At $s = -1$, Box–Cox gauge ($e \equiv 1$):**
   $$\overline{A}_{-1}^{\mathrm{BC}}(a, b) = \frac{a + b + ab - 1}{2}, \qquad \overline{M}_{-1}^{\mathrm{BC}}(a, b) = 1 + \int_1^a \frac{t^b - 1}{t - 1}\,dt. \tag{1.6}$$
   In particular, for every integer $b = n \in \mathbb{Z}_{\ge 1}$, $\overline{M}_{-1}^{\mathrm{BC}}(a, n) = 1 + \sum_{j=1}^n \frac{a^j - 1}{j} = 1 - H_n + \sum_{j=1}^n \frac{a^j}{j}$; for $b = \frac{1}{2}$, $\overline{M}_{-1}^{\mathrm{BC}}(a, \frac{1}{2}) = 1 + 2(\sqrt{a} - 1 - \ln\frac{\sqrt{a}+1}{2})$; and as $a \to 0^+$, $\overline{M}_{-1}^{\mathrm{BC}}(0^+, b) = 1 - \psi(b+1) - \gamma$.
2. **At $s = -1$, Degeneracy $2\circ 2 = 4$ gauge ($e(q) = \frac{4q}{1+3q}$):**
   $$A_{-1,q}^{\mathrm{deg}}(a, b) = \frac{S + (P + 2S - 4)q + (3P - 3S + 4)q^2}{(1 + q)^2} = (3P - 3S + 4) + \frac{8S - 5P - 12}{1 + q} + \frac{2(P - 2S + 4)}{(1 + q)^2}, \tag{1.7}$$
   and consequently
   $$\overline{A}_{-1}^{\mathrm{deg}}(a, b) = 4 + (8\ln 2 - 5)(S - 4) + (4 - 5\ln 2)(P - 4) = (8\ln 2 - 5)S + (4 - 5\ln 2)P + (8 - 12\ln 2). \tag{1.8}$$
3. **At $s = -1$, Canonical $+ \to \times$ gauge ($\Phi_{-1,q}^{\mathrm{can}}(1) = 1-q$):**
   $$\overline{A}_{-1}^{\mathrm{can}}(a, b) = 1 + J + \frac{a + b + ab - 3}{2}\,E_0, \tag{1.9}$$
   which is an **exact affine function of $a + b + ab = (a+1)(b+1) - 1$ alone**.
4. **At $s = -2$, Boundary-zero gauge ($A_{-2,q}^{(0)}(a,b) = a\sqrt{1+\frac{q}{1-q}b^2} + b\sqrt{1+\frac{q}{1-q}a^2}$):**
   The integrable $(1-q)^{-1/2}$ endpoint singularity yields the completely elementary closed form
   $$\overline{A}_{-2}^{(0)}(a, b) = a\,I(b) + b\,I(a), \qquad I(c) := \begin{cases} 1 + \dfrac{c^2}{\sqrt{c^2 - 1}}\arccos\!\left(\dfrac{1}{c}\right), & c > 1, \\[8pt] 2, & c = 1, \\[6pt] 1 + \dfrac{c^2}{\sqrt{1 - c^2}}\operatorname{arcosh}\!\left(\dfrac{1}{c}\right), & 0 < c < 1. \end{cases} \tag{1.10}$$

*Proof.*
(1) $A_{-1,q}^{\mathrm{BC}}(a,b) = (1-q)(S-1) + qP$ integrates immediately to $\frac{S-1+P}{2}$. For Strip 2, $M_{-1,q}^{\mathrm{BC}}(a,b) = 1 + \frac{(1+q(a-1))^b - 1}{q}$; substituting $t = 1 + q(a-1)$ gives $\frac{dq}{q} = \frac{dt}{t-1}$ and yields $\overline{M}_{-1}^{\mathrm{BC}}(a,b) = 1 + \int_1^a \frac{t^b-1}{t-1}\,dt$. The specializations follow from geometric-sum expansion ($b \in \mathbb{Z}_{\ge 1}$), $t = u^2$ ($b = \frac{1}{2}$), and Gauss's digamma integral $\int_0^1 \frac{1-t^b}{1-t}\,dt = \psi(b+1) + \gamma$.

(2) Substituting $e(q) = \frac{4q}{1+3q}$ into `sur_geometry_continuation.md` Theorem I.4(1), clearing denominators and cancelling the common factor $q$ gives the rational formula in (1.7). Expanding in powers of $u = 1 + q$ yields the exact partial-fraction decomposition (1.7); integrating $1, u^{-1}, u^{-2}$ over $u \in [1, 2]$ gives $(3P-3S+4) + (8S-5P-12)\ln 2 + (P-2S+4) = (8\ln 2 - 5)S + (4-5\ln 2)P + (8-12\ln 2)$, which equals (1.8).

(3) Expanding $A_{-1,q}^{\mathrm{can}}(a,b) = 1 + \frac{e^{q(1-q)}-1}{q} + ((S-2) + (P-S+1)q)e^{q(1-q)}$ and invoking the reflection symmetry $q \leftrightarrow 1 - q$ gives $\int_0^1 q\,e^{q(1-q)}\,dq = \frac{1}{2}\int_0^1 e^{q(1-q)}\,dq = \frac{1}{2}E_0$, whence $(S-2)E_0 + (P-S+1)\frac{E_0}{2} = \frac{S+P-3}{2}E_0$. Expanding $e^{q(1-q)} - 1 = \sum_{n=1}^\infty \frac{q^n(1-q)^n}{n!}$ and integrating termwise via $\int_0^1 q^{n-1}(1-q)^n\,dq = \frac{(n-1)!\,n!}{(2n)!}$ gives $J = \sum_{n=1}^\infty \frac{(n-1)!}{(2n)!} = \frac{1}{2}\,{}_2F_2(1,1;\frac{3}{2},2;\frac{1}{4})$ (using $(2k+2)! = 2\cdot 4^k (\frac{3}{2})_k (2)_k$).

(4) Put $u = 1 - q \in (0, 1]$, so $I(c) = \int_0^1 \sqrt{\frac{c^2 - (c^2-1)u}{u}}\,du$. For $c = 1$, $\int_0^1 u^{-1/2}\,du = 2$. For $c > 1$, setting $u = \frac{c^2}{c^2-1}\sin^2\theta$ ($\theta \in [0, \arccos(1/c)]$) gives $\frac{2c^2}{\sqrt{c^2-1}}\int_0^{\arccos(1/c)} \cos^2\theta\,d\theta = 1 + \frac{c^2}{\sqrt{c^2-1}}\arccos(1/c)$; for $0 < c < 1$, setting $u = \frac{c^2}{1-c^2}\sinh^2\phi$ yields $1 + \frac{c^2}{\sqrt{1-c^2}}\operatorname{arcosh}(1/c)$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified to $\le 3.16 \times 10^{-30}$ in `scratch/verify_sqr_integration.py`, with
$$E_0 = 1.1845930729386531513208301\ldots, \qquad J = 0.54460012675222418066984234\ldots$$

---

### 1.4. Exact Monotonicity and Reversal in $s$

**Theorem I.4 (Exact $s$-ordering of $A_{s,q}, M_{s,q}$ and their rank averages).** `[PROVED]`  
Fix $q \in (0, 1)$ and let $s_1 < s_2$ in $\mathbb{R}$.
1. **Universal curvature-derivative identity:** For every $s \in \mathbb{R}$ and $x > 0$, writing $W_{s,q}(x) := \frac{q}{q + (1-q)x^s}$ (`paper4/sections/surface.tex`, Theorem `thm:ambient-beta`),
   $$\frac{\Phi''_{s,q}(x)}{\Phi'_{s,q}(x)} = -\frac{W_{s,q}(x)}{x}, \qquad \frac{\partial}{\partial s}\!\left(\frac{\Phi''_{s,q}(x)}{\Phi'_{s,q}(x)}\right) = \frac{q(1-q)\,x^{s-1}\ln x}{\bigl(q + (1-q)x^s\bigr)^2}. \tag{1.11}$$
   Consequently, the transition map $h := \Phi_{s_2, q} \circ \Phi_{s_1, q}^{-1}$ is **strictly convex** on $\Phi_{s_1, q}((1, \infty))$ and **strictly concave** on $\Phi_{s_1, q}((0, 1))$.
2. **Canonical gauge ordering:**
   - For all $a, b \ge 1$ and $q \in (0, 1)$, $A_{s_2, q}^{\mathrm{can}}(a, b) < A_{s_1, q}^{\mathrm{can}}(a, b)$, hence $\overline{A}_{s_2}^{\mathrm{can}}(a, b) < \overline{A}_{s_1}^{\mathrm{can}}(a, b)$.
   - For all $a \ge 1$, $b > 1$, and $q \in (0, 1)$, $M_{s_2, q}^{\mathrm{can}}(a, b) < M_{s_1, q}^{\mathrm{can}}(a, b)$, hence $\overline{M}_{s_2}^{\mathrm{can}}(a, b) < \overline{M}_{s_1}^{\mathrm{can}}(a, b)$.
3. **Box–Cox gauge ordering and exact $(0,1)^2$ reversal:**
   - For all $a, b > 1$, $A_{s_2, q}^{\mathrm{BC}}(a, b) < A_{s_1, q}^{\mathrm{BC}}(a, b)$ and $\overline{A}_{s_2}^{\mathrm{BC}}(a, b) < \overline{A}_{s_1}^{\mathrm{BC}}(a, b)$.
   - For all $0 < a, b < 1$ (wherever $A_{s_j, q}^{\mathrm{BC}}(a,b)$ is defined, e.g., $s_j \ge 0$, or whenever $a, b$ stay in the common domain), the ordering **strictly reverses**: $A_{s_2, q}^{\mathrm{BC}}(a, b) > A_{s_1, q}^{\mathrm{BC}}(a, b)$ and $\overline{A}_{s_2}^{\mathrm{BC}}(a, b) > \overline{A}_{s_1}^{\mathrm{BC}}(a, b)$.
   - Likewise, for $a > 1, b > 1$ (resp. $0 < a < 1, 0 < b < 1$), $M_{s,q}^{\mathrm{BC}}(a,b)$ and $\overline{M}_s^{\mathrm{BC}}(a,b)$ strictly **decrease** in $s$; for $a > 1, 0 < b < 1$ (resp. $0 < a < 1, b > 1$ where defined), they strictly **increase** in $s$.

*Proof.*
(1) Differentiating $\ln\Phi'_{s,q}(x) = \frac{1}{s}\ln((1-q) + q x^{-s})$ ($s \neq 0$) or $-q\ln x$ ($s = 0$) in $x$ gives $\frac{\Phi''_{s,q}(x)}{\Phi'_{s,q}(x)} = -\frac{q}{x(q + (1-q)x^s)} = -\frac{W_{s,q}(x)}{x}$. Differentiating in $s$ yields (1.11), which is strictly positive for $x > 1$ and strictly negative for $0 < x < 1$. For $h = \Phi_{s_2, q} \circ \Phi_{s_1, q}^{-1}$, setting $u = \Phi_{s_1, q}(x)$ gives $h'(u) = \Phi'_{s_2,q}(x)/\Phi'_{s_1,q}(x) > 0$ and
$$\frac{h''(u)}{h'(u)} = \frac{1}{\Phi'_{s_1, q}(x)}\left(\frac{\Phi''_{s_2,q}(x)}{\Phi'_{s_2,q}(x)} - \frac{\Phi''_{s_1,q}(x)}{\Phi'_{s_1,q}(x)}\right),$$
which is $> 0$ for $x > 1$ and $< 0$ for $0 < x < 1$.

(2) In the canonical gauge, $u_0 := \Phi_{s_1, q}^{\mathrm{can}}(1) = 1 - q > 0$, $h(u_0) = u_0$, and $h'(u_0) = \Phi'_{s_2, q}(1)/\Phi'_{s_1, q}(1) = 1$. Since $h'' > 0$ on $(u_0, \infty)$, we have $h'(u) > 1$ and $h(u) > u$ for all $u > u_0$. For $u, v \ge u_0$, $g(u, v) := h(u + v) - h(u) - h(v)$ satisfies $\partial_u g = h'(u+v) - h'(u) > 0$, $\partial_v g = h'(u+v) - h'(v) > 0$, and $g(u_0, u_0) = h(2u_0) - 2u_0 > 0$, so $h(u+v) > h(u) + h(v)$ for all $u, v \ge u_0$. Applying $h^{-1}$ (strictly increasing) yields $A_{s_2, q}^{\mathrm{can}}(a,b) < A_{s_1, q}^{\mathrm{can}}(a,b)$ for all $a, b \ge 1$. Similarly, for $b > 1$ and $u \ge u_0$, $d(u) := h(bu) - b h(u)$ satisfies $d'(u) = b(h'(bu) - h'(u)) > 0$ and $d(u_0) = h(b u_0) - b u_0 > 0$, giving $M_{s_2, q}^{\mathrm{can}}(a,b) < M_{s_1, q}^{\mathrm{can}}(a,b)$ for all $a \ge 1, b > 1$. Integrating over $q \in (0, 1)$ gives strict inequality for $\overline{A}_s^{\mathrm{can}}, \overline{M}_s^{\mathrm{can}}$.

(3) In Box–Cox gauge, $h(0) = 0$. A strictly convex function on $[0, \infty)$ with $h(0) = 0$ is strictly superadditive ($h(u+v) > h(u)+h(v)$ for $u,v > 0$) and satisfies $h(bu) > b h(u)$ for $b > 1$, $h(bu) < b h(u)$ for $0 < b < 1$. On $(-\infty, 0]$, $h$ is strictly concave with $h(0) = 0$, reversing every inequality ($h(u+v) < h(u) + h(v)$ for $u, v < 0$; $h(bu) < b h(u)$ for $b > 1$; $h(bu) > b h(u)$ for $0 < b < 1$). Applying $h^{-1}$ proves all claims. $\square$

**Numerical verification (`[NUMERICAL]`):** Monotonicity at $(2, 3)$ (canonical gauge) and Box–Cox reversal between $(2, 3)$ and $(\frac{1}{2}, \frac{1}{2})$ (`scratch/verify_sqr_integration.py`):

| $s$ | $-2$ | $-1$ | $-1/2$ | $0$ | $1/2$ | $1$ | $2$ |
|---|---|---|---|---|---|---|---|
| $\overline{A}_s^{\mathrm{can}}(2, 3)$ | $6.95990098$ | $6.28297242$ | $5.96195020$ | $5.67582027$ | $5.43381645$ | $5.23722884$ | $4.96136997$ |
| $\overline{M}_s^{\mathrm{can}}(2, 3)$ | $11.03012808$ | $8.99492931$ | $8.11771889$ | $7.39696566$ | $6.83646338$ | $6.41421160$ | $5.86692819$ |

Box–Cox reversal: $\overline{A}_s^{\mathrm{BC}}(2, 3)$ decreases $5.0000 \to 4.7292 \to 4.4908$ across $s \in \{-1, 0, 1\}$, whereas $\overline{A}_s^{\mathrm{BC}}(\frac{1}{2}, \frac{1}{2})$ **increases** $0.1250 \to 0.1580 \to 0.1868$!

---

### 1.5. Generalization of `QuantumRank.lean` Across All $s \in \mathbb{R}$

In [`lean/Hyperops/Groups/QuantumRank.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/QuantumRank.lean) (`neg_log_rank_integral`), the $s = 1$ translation velocity $a_{1,q}(x) = x/((1-q)x+q)$ obeys $-\ln x = \int_0^1 (1 - a_{1,q}(x))\,\frac{dq}{q}$ (expressing the Umegaki relative-entropy kernel as the rank integral of Le Cam pieces). Extending to $a_{s,q}(x) := 1/\Phi'_{s,q}(x)$ across all $s \in \mathbb{R}$ reveals **two** distinct generalizations: an exact $s$-invariant identity and a monotone entropy-interpolating family $K_s(x)$.

**Theorem I.5 ($s$-generalization of `QuantumRank.lean`).** `[PROVED]`  
Let $x > 0$ and $a_{s,q}(x) := 1/\Phi'_{s,q}(x) = [(1-q) + q x^{-s}]^{-1/s}$ ($a_{0,q}(x) = x^q$).
1. **Exact $s$-invariant Umegaki identity:** For every $s \in \mathbb{R} \setminus \{0\}$,
   $$-\ln x = \int_0^1 \frac{1 - a_{s,q}(x)^s}{s\,q}\,dq, \tag{1.12}$$
   with pointwise limit $\lim_{s \to 0} \frac{1 - a_{s,q}(x)^s}{s q} = -\ln x$ identically in $q \in (0, 1)$.
2. **Unpowered rank-entropy family $K_s(x) := \int_0^1 \frac{1 - a_{s,q}(x)}{q}\,dq$:** For every $s \neq 0$,
   $$K_s(x) = \int_1^{x^{-s}} \frac{1 - u^{-1/s}}{u - 1}\,du, \tag{1.13}$$
   and for every $x \neq 1$, $s \mapsto K_s(x)$ is **strictly increasing** on $\mathbb{R}$, interpolating continuously from the **linear entropy** at $s = -1$ through the **exponential-integral entropy** at $s = 0$ to the **Umegaki logarithm** at $s = 1$:
   $$\begin{aligned}
   K_{-2}(x) &= 2\left(1 - x + \ln\frac{1 + x}{2}\right), &
   K_{-1}(x) &= 1 - x \quad (\text{linear entropy}), \\
   K_{-1/2}(x) &= \frac{3}{2} - \sqrt{x} - \frac{x}{2}, &
   K_0(x) &= \operatorname{Ein}(-\ln x) := \sum_{n=1}^\infty \frac{(-1)^{n-1}(-\ln x)^n}{n\cdot n!}, \\
   K_{1/2}(x) &= -\frac{1}{2}\ln x + (1 - \sqrt{x}), &
   K_1(x) &= -\ln x \quad (\text{Umegaki / Shannon}), \\
   K_2(x) &= 2\ln\!\left(\frac{1 + x}{2x}\right), &
   K_{1/m}(x) &= -\frac{1}{m}\ln x + \sum_{k=1}^{m-1}\frac{1 - x^{k/m}}{k} \quad (m \in \mathbb{Z}_{\ge 1}).
   \end{aligned}$$

*Proof.*
(1) Since $a_{s,q}(x)^s = \frac{1}{(1-q) + q x^{-s}} = a_{1,q}(x^s)$, `QuantumRank.lean`'s identity gives $\int_0^1 \frac{1 - a_{s,q}(x)^s}{q}\,dq = -\ln(x^s) = -s\ln x$; dividing by $s \neq 0$ yields (1.12). As $s \to 0$, $a_{s,q}(x)^s = \exp(-s\ln\Phi'_{s,q}(x)) = 1 + s q\ln x + O(s^2)$, so $\frac{1 - a_{s,q}(x)^s}{s q} \to -\ln x$.

(2) Substituting $u = (1-q) + q x^{-s}$ gives $q = \frac{u - 1}{x^{-s} - 1}$ and $\frac{dq}{q} = \frac{du}{u - 1}$, yielding (1.13). At $s = 0$, $K_0(x) = \int_0^1 \frac{1 - e^{q\ln x}}{q}\,dq = \int_0^{-\ln x} \frac{1 - e^{-t}}{t}\,dt = \operatorname{Ein}(-\ln x)$. The explicit evaluations at $s \in \{\pm 2, \pm 1, \pm \frac{1}{2}, \frac{1}{m}\}$ follow by substituting $u = v^2$ ($s = \pm 2$) or dividing $1 - u^{\pm m}$ by $u - 1$ ($s = \pm 1/m$). Finally, by the power-mean inequality, $s \mapsto \Phi'_{s,q}(x)$ is strictly increasing for all $x \neq 1, q \in (0, 1)$, so $s \mapsto a_{s,q}(x)$ is strictly decreasing and hence $s \mapsto K_s(x)$ is strictly increasing on $\mathbb{R}$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py` at $x = 0.3$ and $x = 2.7$ across all seven slices: max error $\le 1.97 \times 10^{-31}$.

---

## Part II — Duality-Exponent Integration, Stolarsky Means, and Stieltjes Mixtures

### 2.1. Exact Stolarsky-Mean Formula and $s \leftrightarrow -1 - s$ Reflection Duality

Integrating the generator derivative $\Phi'_{s,q}(x)$ across $q \in [0, 1]$ produces the classical one-parameter **Stolarsky (extended logarithmic) mean** $E_{s+1, s}(1, x^{-1})$ and reveals an unexpected exact functional reflection about $s = -\frac{1}{2}$.

**Theorem II.1 (Stolarsky-mean rank average and $s \leftrightarrow -1 - s$ reflection duality).** `[PROVED]`  
For every $s \in \mathbb{R}$ and $x > 0$, define $\overline{\Phi}'_s(x) := \int_0^1 \Phi'_{s,q}(x)\,dq$.
1. **Exact Stolarsky-mean formula:** For all $x > 0$ ($x \neq 1$; with $\overline{\Phi}'_s(1) = 1$),
   $$\overline{\Phi}'_s(x) = \begin{cases} \dfrac{s}{s + 1}\,\dfrac{x^{s+1} - 1}{x(x^s - 1)} = E_{s+1, s}(1, x^{-1}), & s \notin \{0, -1\}, \\[8pt] \dfrac{1 - x^{-1}}{\ln x} = L(1, x^{-1}), & s = 0, \\[8pt] \dfrac{\ln x}{x - 1} = \dfrac{1}{L(1, x)}, & s = -1, \end{cases} \tag{2.1}$$
   where $L(a, b) = \frac{a - b}{\ln a - \ln b}$ is the logarithmic mean. In particular, $\overline{\Phi}'_1(x) = \frac{1 + x^{-1}}{2}$ (arithmetic mean), $\overline{\Phi}'_{-1/2}(x) = x^{-1/2}$ (geometric mean), and $\overline{\Phi}'_{-2}(x) = \frac{2}{1 + x}$ (harmonic mean of $1$ and $x^{-1}$ times $x^{-1}$? No: $\frac{2}{1 + x} = x^{-1}\cdot\frac{2x}{1+x} = H(1, x^{-1})$ directly, since $\frac{2 \cdot 1 \cdot x^{-1}}{1 + x^{-1}} = \frac{2}{x + 1}$!).
2. **Exact reflection duality about $s = -\frac{1}{2}$:** For **every** $s \in \mathbb{R}$ and **every** $x > 0$,
   $$\boxed{\;\overline{\Phi}'_s(x)\,\overline{\Phi}'_{-1-s}(x) = \frac{1}{x} = \bigl(\overline{\Phi}'_{-1/2}(x)\bigr)^2.\;} \tag{2.2}$$
   In particular, $\overline{\Phi}'_0(x)\,\overline{\Phi}'_{-1}(x) = 1/x$ and $\overline{\Phi}'_1(x)\,\overline{\Phi}'_{-2}(x) = 1/x$.
3. **Exact symmetric log-integral across $s$:** For every $L > 0$ and every $x > 0$,
   $$\frac{1}{2L}\int_{-1/2 - L}^{-1/2 + L} \ln\bigl(\overline{\Phi}'_s(x)\bigr)\,ds = -\frac{1}{2}\ln x, \qquad\text{in particular}\quad \int_{-1}^0 \ln\bigl(\overline{\Phi}'_s(x)\bigr)\,ds = -\frac{1}{2}\ln x. \tag{2.3}$$

*Proof.*
(1) For $s \notin \{0, -1\}$ and $x \neq 1$, substituting $u = (1-q) + q x^{-s}$ ($du = (x^{-s}-1)\,dq$) yields
$$\int_0^1 \bigl[(1-q) + q x^{-s}\bigr]^{1/s}\,dq = \frac{1}{x^{-s} - 1}\int_1^{x^{-s}} u^{1/s}\,du = \frac{s}{s+1}\,\frac{x^{-(s+1)} - 1}{x^{-s} - 1} = \frac{s}{s+1}\,\frac{x^{s+1} - 1}{x(x^s - 1)}.$$
Taking $s \to 0$ (using $x^s - 1 = s\ln x + O(s^2)$) gives $\frac{x - 1}{x\ln x} = \frac{1 - x^{-1}}{\ln x}$; taking $s \to -1$ (using $x^{s+1} - 1 = (s+1)\ln x + O((s+1)^2)$) gives $\frac{\ln x}{x - 1}$. Direct evaluation at $s = -\frac{1}{2}$ gives $\frac{-1/2}{1/2}\frac{\sqrt{x}-1}{x(x^{-1/2}-1)} = x^{-1/2}$, and at $s = -2$ gives $\frac{2}{1+x} = H(1, x^{-1})$.

(2) Substituting $s \mapsto -1 - s$ in (2.1) for $s \notin \{0, -1\}$ gives
$$\overline{\Phi}'_{-1-s}(x) = \frac{-1-s}{-s}\,\frac{x^{-s} - 1}{x(x^{-1-s} - 1)} = \frac{s+1}{s}\,\frac{x^s(x^{-s} - 1)}{1 - x^{s+1}} = \frac{s+1}{s}\,\frac{x^s - 1}{x^{s+1} - 1},$$
whose product with $\overline{\Phi}'_s(x)$ cancels identically to $x^{-1}$. The cases $s \in \{0, -1\}$ follow by continuity (or directly: $\frac{x-1}{x\ln x}\cdot\frac{\ln x}{x-1} = \frac{1}{x}$).

(3) By (2.2), $u \mapsto \ln\overline{\Phi}'_{-1/2 + u}(x) + \frac{1}{2}\ln x$ is an **odd** continuous function of $u \in \mathbb{R}$, so its integral over $[-L, L]$ vanishes identically; taking $L = \frac{1}{2}$ gives (2.3). $\square$

---

### 2.2. Rank-Averaged Stieltjes/Thorin Mixing Measures on $|s| \le 1$

By `paper4/sections/surface.tex`, Theorem `thm:mixture-rep`, for $|s| \le 1$ and $q \in (0, 1)$ there is a unique probability measure $\nu_{s,q}$ on $[0, 1]$ with $\Phi'_{s,q}(x) = \int_0^1 \frac{1}{(1-b)+bx}\,d\nu_{s,q}(b)$. Integrating over $q \in [0, 1]$ via Tonelli's theorem defines the **rank-averaged mixing measure** $\bar{\nu}_s := \int_0^1 \nu_{s,q}\,dq$ on $[0, 1]$ satisfying $\overline{\Phi}'_s(x) = \int_0^1 \frac{d\bar{\nu}_s(b)}{(1-b)+bx}$ (mean $\frac{1}{2}$, variance $\int_0^1 \frac{1+s}{2}q(1-q)\,dq + \operatorname{Var}(U) = \frac{1+s}{12} + \frac{1}{12} = \frac{2+s}{12}$ by the law of total variance!).

**Proposition II.2 (Explicit rank-averaged Stieltjes measures on $|s| \le 1$).** `[PROVED]`  
1. **$s = 1$:** $\bar{\nu}_1 = \frac{1}{2}\delta_0 + \frac{1}{2}\delta_1$ (two-point Bernoulli($\frac{1}{2}$), variance $\frac{1}{4}$).
2. **$s = 0$ (log-odds Cauchy law):** Averaging $\nu_{0,q} = \operatorname{Beta}(q, 1-q)$ yields the explicit smooth density on $(0, 1)$:
   $$\frac{d\bar{\nu}_0}{db} = \frac{1}{b(1 - b)\Bigl(\pi^2 + \ln^2\!\bigl(\frac{b}{1-b}\bigr)\Bigr)}, \qquad \int_0^1 \frac{1}{(1-b)+bx}\,d\bar{\nu}_0(b) = \frac{1 - x^{-1}}{\ln x} \quad (x > 0). \tag{2.4}$$
   Under the logit map $t = \ln\frac{b}{1-b} \in \mathbb{R}$, $\bar{\nu}_0$ is the exact **Cauchy distribution** $\frac{dt}{\pi^2 + t^2}$ of scale $\pi$.
3. **$s = -\frac{1}{2}$ (exact arcsine law):** Averaging the Poisson–Dirichlet law $\nu_{-1/2, q}$ over $q \in [0, 1]$ produces the **exact arcsine distribution**:
   $$\bar{\nu}_{-1/2} = \operatorname{Beta}\!\left(\tfrac{1}{2}, \tfrac{1}{2}\right) = \frac{db}{\pi\sqrt{b(1-b)}}, \qquad \int_0^1 \frac{1}{(1-b)+bx}\,\frac{db}{\pi\sqrt{b(1-b)}} = x^{-1/2}. \tag{2.5}$$
4. **$s = -1$:** $\bar{\nu}_{-1} = \operatorname{Uniform}[0, 1]$ (Lebesgue measure $db$, variance $\frac{1}{12}$).

*Proof.*
(1) and (4) are immediate from $\nu_{1,q} = (1-q)\delta_0 + q\delta_1$ and $\nu_{-1,q} = \delta_q$. For (2), $\nu_{0,q}$ has density $\frac{b^{q-1}(1-b)^{-q}}{B(q, 1-q)} = \frac{\sin(\pi q)}{\pi b}\left(\frac{b}{1-b}\right)^q$ by Euler's reflection formula. Putting $\lambda = \ln\frac{b}{1-b}$ and integrating by parts twice yields $\int_0^1 \sin(\pi q)\,e^{\lambda q}\,dq = \frac{\pi(1 + e^\lambda)}{\pi^2 + \lambda^2} = \frac{\pi}{(1-b)(\pi^2 + \lambda^2)}$, giving (2.4). For (3), Theorem II.1(1) gives $\overline{\Phi}'_{-1/2}(x) = x^{-1/2} = \Phi'_{0, 1/2}(x) = \int_0^1 \frac{1}{(1-b)+bx}\,d\operatorname{Beta}(\frac{1}{2}, \frac{1}{2})(b)$; uniqueness of the Stieltjes transform on $[0, 1]$ forces $\bar{\nu}_{-1/2} = \operatorname{Beta}(\frac{1}{2}, \frac{1}{2})$. $\square$

---

### 2.3. Exact Closed Forms for $\overline{\Phi}_s^{\mathrm{can}}(x)$ and the $(s, q)$ Stokes Flux

**Proposition II.3 (Rank-averaged generators $\overline{\Phi}_s^{\mathrm{can}}(x)$ and $(s, q)$ Stokes flux).** `[PROVED]`  
1. For every $s \in \mathbb{R}$ and $x > 0$, $\overline{\Phi}_s^{\mathrm{can}}(x) := \int_0^1 \Phi_{s,q}^{\mathrm{can}}(x)\,dq = \frac{1}{2} + \int_1^x \overline{\Phi}'_s(t)\,dt$. It is **elementary for every rational $s \in \mathbb{Q} \setminus \{0, -1\}$**, and at the six canonical slices evaluates to:
   $$\begin{aligned}
   \overline{\Phi}_2^{\mathrm{can}}(x) &= \frac{2}{3}x - \frac{1}{6} + \frac{2}{3}\ln\!\left(\frac{2x}{x+1}\right), &
   \overline{\Phi}_1^{\mathrm{can}}(x) &= \frac{x + \ln x}{2}, \\
   \overline{\Phi}_0^{\mathrm{can}}(x) &= \frac{1}{2} - \operatorname{Ein}(-\ln x) = \frac{1}{2} - K_0(x), &
   \overline{\Phi}_{-1/2}^{\mathrm{can}}(x) &= 2\sqrt{x} - \frac{3}{2}, \\
   \overline{\Phi}_{-1}^{\mathrm{can}}(x) &= \frac{1}{2} - \operatorname{Li}_2(1 - x), &
   \overline{\Phi}_{-2}^{\mathrm{can}}(x) &= \frac{1}{2} + 2\ln\!\left(\frac{1 + x}{2}\right).
   \end{aligned} \tag{2.6}$$
2. **Exact 2D Stokes flux on the operator-monotone rectangle $R = [-1, 1] \times [0, 1]$:** Since $A_{s,0}^{\mathrm{can}}(a,b) = a+b$ and $A_{s,1}^{\mathrm{can}}(a,b) = ab$ are independent of $s$, Green's theorem applied to the 1-form $A_{s,q}^{\mathrm{can}}(a,b)\,dq$ on $R$ yields
   $$\iint_{[-1, 1]\times[0, 1]} \partial_s A_{s,q}^{\mathrm{can}}(a, b)\,ds\,dq = \oint_{\partial R} A_{s,q}^{\mathrm{can}}(a, b)\,dq = \overline{A}_1^{\mathrm{can}}(a, b) - \overline{A}_{-1}^{\mathrm{can}}(a, b), \tag{2.7}$$
   which is strictly negative for all $a, b \ge 1$ by Theorem I.4(2) (at $(2, 3)$, equal to $-1.045743579451413153222\ldots$).

*Proof.* (1) Fubini's theorem gives $\overline{\Phi}_s^{\mathrm{can}}(x) = \frac{1}{2} + \int_1^x \overline{\Phi}'_s(t)\,dt$. For $s = p/m \in \mathbb{Q} \setminus \{0, -1\}$, substituting $t = v^m$ makes $\overline{\Phi}'_s(t)\,dt$ a rational function of $v$, hence elementary. Direct integration gives $s \in \{2, 1, -\frac{1}{2}, -2\}$; at $s = -1$, putting $w = 1 - t$ yields $\int_1^x \frac{\ln t}{t-1}\,dt = \int_0^{1-x} \frac{\ln(1-w)}{w}\,dw = -\operatorname{Li}_2(1 - x)$; at $s = 0$, putting $u = \ln t$ yields $\int_0^{\ln x} \frac{e^u - 1}{u}\,du = -\operatorname{Ein}(-\ln x)$. (2) Immediate from the Fundamental Theorem of Calculus / Green's theorem on $R = [-1, 1] \times [0, 1]$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py` at $x = 0.4$ and $x = 2.5$: Stolarsky formula, $s \leftrightarrow -1-s$ duality, and log-integral max error $1.18 \times 10^{-30}$; Stieltjes mixtures err $\le 5.72 \times 10^{-30}$ ($s = 0$) and $0.0$ ($s = -\frac{1}{2}$); all six closed forms in (2.6) max error $1.97 \times 10^{-31}$.

---

## Part III — Carrier Integration in $(a, b)$: $\Psi$-Potentials, Hyperoperation Volumes, and Deformed Sophomore's Dream

### 3.1. The $\Psi$-Potential Integration Theorem

**Lemma III.0 (Universal moving identity in canonical gauge).** `[PROVED]`  
For **every** $s \in \mathbb{R}$ and **every** $q \in (0, 1)$, $\Phi'_{s,q}(t) > 1$ for all $t \in (0, 1)$, hence $\Phi_{s,q}^{\mathrm{can}}(0^+) = (1-q) - \int_0^1 \Phi'_{s,q}(t)\,dt < 0 < 1 - q = \Phi_{s,q}^{\mathrm{can}}(1)$. Consequently, there exists a **unique** moving identity $e_{s,q}^{\mathrm{can}} \in (0, 1)$ solving $\Phi_{s,q}^{\mathrm{can}}(e_{s,q}^{\mathrm{can}}) = 0$, and $M_{s,q}^{\mathrm{can}}(a, b)$ is well-defined, continuous, and bounded in $(0, 1]$ on the entire unit square $(0, 1]^2$.

*Proof.* Fix $t \in (0, 1)$ and $q \in (0, 1)$. If $s > 0$, then $t^{-s} > 1$, so $(1-q) + q t^{-s} > 1$ and raising to $1/s > 0$ gives $\Phi'_{s,q}(t) > 1$. If $s = 0$, $t^{-q} > 1$. If $s < 0$, then $t^{-s} = t^{|s|} < 1$, so $0 < (1-q) + q t^{|s|} < 1$, and raising to $1/s = -1/|s| < 0$ again gives $\Phi'_{s,q}(t) > 1$. Integrating over $(0, 1)$ yields $\int_0^1 \Phi'_{s,q}(t)\,dt > 1 > 1 - q$, proving $\Phi_{s,q}^{\mathrm{can}}(0^+) < 0 < \Phi_{s,q}^{\mathrm{can}}(1)$. By strict monotonicity and continuity, a unique root $e_{s,q}^{\mathrm{can}} \in (0, 1)$ exists. For $(a, b) \in (0, 1] \times [0, 1]$, $b\,\Phi_{s,q}^{\mathrm{can}}(a)$ lies in the closed interval between $0 = \Phi_{s,q}^{\mathrm{can}}(e_{s,q}^{\mathrm{can}})$ and $\Phi_{s,q}^{\mathrm{can}}(a)$, which lies inside $\Phi_{s,q}^{\mathrm{can}}((0, 1])$, so $M_{s,q}^{\mathrm{can}}(a, b) \in (0, 1]$ is globally well-defined on $(0, 1]^2$. $\square$

*(Domain caveat for Strip 1 on $(0, 1]^2$: `[PROVED]`)* In contrast to $M_{s,q}^{\mathrm{can}}$, for $s \le 0$ the lower image endpoint $\Phi_{s,q}^{\mathrm{can}}(0^+)$ is finite and negative (e.g., $-\frac{q(2-q)}{1-q}$ at $s = 0$), so $\Phi_{s,q}^{\mathrm{can}}(a) + \Phi_{s,q}^{\mathrm{can}}(b)$ exits $\Phi_{s,q}^{\mathrm{can}}(\mathbb{R}_{>0})$ near $(0, 0)$ (e.g., where $a^{1-q} + b^{1-q} \le q(2-q)$ at $s = 0$); by contrast, $A_{s,q}^{\mathrm{can}}$ is globally positive on $(0, \infty)^2$ for all $s > 0$ (since $\Phi_{s,q}^{\mathrm{can}}(0^+) = -\infty$), while at $s = -1$ the explicit formula $A_{-1,q}^{\mathrm{can}}(a,b) = \frac{((1-q)+qa)((1-q)+qb)e^{q(1-q)} - (1-q)}{q}$ continues analytically (taking negative values near $(0, 0)$) to all of $[0, 1]^2$.

Now define the **$\Psi$-potential** (first moment of the invariant 1-form $d\Phi_{s,q}$):
$$\Psi_{s,q}(y) := \int y\,\Phi'_{s,q}(y)\,dy = \int \bigl[(1-q)y^s + q\bigr]^{1/s}\,dy \quad (s \neq 0), \qquad \Psi_{0,q}(y) := \frac{y^{2-q}}{2 - q}. \tag{3.1}$$

**Theorem III.1 (The $\Psi$-Potential Integration Theorem and Chebyshev classification).** `[PROVED]`  
Fix $s \in \mathbb{R}$, $q \in (0, 1)$, and any additive gauge $\Phi_{s,q}$ on $I = (0, \infty)$.
1. **Exact $b$-antiderivative of Strip 2 ($M_{s,q}$):** For every $a > 0$ with $\Phi_{s,q}(a) \neq 0$ and every $[b_1, b_2]$ such that $b\,\Phi_{s,q}(a) \in \Phi_{s,q}(I)$ on $[b_1, b_2]$,
   $$\boxed{\;\int_{b_1}^{b_2} M_{s,q}(a, b)\,db = \frac{\Psi_{s,q}\bigl(M_{s,q}(a, b_2)\bigr) - \Psi_{s,q}\bigl(M_{s,q}(a, b_1)\bigr)}{\Phi_{s,q}(a)}.\;} \tag{3.2}$$
   At the zero $a = e_{s,q}$ of $\Phi_{s,q}$ (where $M_{s,q}(e_{s,q}, b) \equiv e_{s,q}$), the right-hand side has a **removable singularity** with exact L'Hôpital limit $(b_2 - b_1)\,e_{s,q}$.
2. **Exact Chebyshev classification of elementary $\Psi_{s,q}$:** Among rational $s \in \mathbb{Q}$, $\Psi_{s,q}(y)$ is an elementary function of $y$ **if and only if** $s = 0$ or $2/s \in \mathbb{Z}$ (i.e., $s \in \{0\} \cup \{2/k : k \in \mathbb{Z} \setminus \{0\}\}$). Explicit closed forms on the seven elementary slices:
   $$\begin{aligned}
   \Psi_{2,q}(y) &= \frac{1}{2}y\sqrt{(1-q)y^2+q} + \frac{q}{2\sqrt{1-q}}\operatorname{arsinh}\!\left(\sqrt{\frac{1-q}{q}}\,y\right), \\
   \Psi_{1,q}(y) &= \frac{1-q}{2}y^2 + qy \qquad (\text{quadratic polynomial!}), \\
   \Psi_{1/2,q}(y) &= \frac{(1-q)^2}{2}y^2 + \frac{4}{3}q(1-q)y^{3/2} + q^2 y, \\
   \Psi_{0,q}(y) &= \frac{y^{2-q}}{2 - q}, \\
   \Psi_{-1/2,q}(y) &= \frac{2}{q^4}\left(\frac{w^2}{2} - 3(1-q)w + 3(1-q)^2\ln w + \frac{(1-q)^3}{w}\right), \quad w := (1-q) + q\sqrt{y}, \\
   \Psi_{-1,q}(y) &= \frac{y}{q} - \frac{1-q}{q^2}\ln\bigl((1-q) + q y\bigr), \\
   \Psi_{-2,q}(y) &= \frac{1}{q}\sqrt{(1-q) + q y^2}.
   \end{aligned} \tag{3.3}$$
3. **Exact 1D reduction of the unit-square Strip-2 volume $V_M(s, q)$:** For every $s \in \mathbb{R}$ and $q \in (0, 1)$,
   $$\boxed{\;V_M^{\mathrm{can}}(s, q) := \iint_{[0, 1]^2} M_{s,q}^{\mathrm{can}}(a, b)\,da\,db = \int_0^1 \frac{\Psi_{s,q}(a) - \Psi_{s,q}(e_{s,q}^{\mathrm{can}})}{\Phi_{s,q}^{\mathrm{can}}(a)}\,da.\;} \tag{3.4}$$
   In particular, for Construction A ($s = 1$, $e_q = e^{-W((1-q)/q)}$), **all Lambert $W$ functions disappear from the integrand**:
   $$V_M(1, q) = \int_0^1 \frac{\frac{1-q}{2}(a^2 - e_q^2) + q(a - e_q)}{(1-q)a + q\ln a}\,da, \tag{3.5}$$
   connecting $V_M(1, 0^+) = \int_0^1 \frac{a}{2}\,da = \frac{1}{4}$ to $V_M(1, 1^-) = \int_0^1 \frac{a-1}{\ln a}\,da = \ln 2$.
4. **Exact closed forms at $s = -1$ via the entire function $\Lambda_2(z)$:** Define the entire function $\Lambda_2(z) := \sum_{n=1}^\infty \frac{2^n - 1}{n\cdot n!}\,z^n = \int_1^{e^z} \frac{v - 1}{\ln v}\,dv = \operatorname{Ein}(-z) - \operatorname{Ein}(-2z)$ (with $\Lambda_2(-\infty) = -\ln 2$). Then for all $q \in (0, 1)$, with $c := q(1-q)$,
   $$\begin{aligned}
   V_M^{\mathrm{BC}}(-1, q) &= -\frac{1 - q}{q} - \frac{1}{q^2}\,\Lambda_2\bigl(\ln(1 - q)\bigr) = -\frac{1-q}{q} + \frac{1}{q^2}\Bigl(\ln 2 - \operatorname{li}\bigl((1-q)^2\bigr) + \operatorname{li}(1-q)\Bigr), \\
   V_M^{\mathrm{can}}(-1, q) &= -\frac{1 - q}{q} + \frac{e^{-2c}}{q^2}\Bigl[\Lambda_2(c) - \Lambda_2\bigl(c + \ln(1 - q)\bigr)\Bigr].
   \end{aligned} \tag{3.6}$$
5. **Strip-1 weighted $\Psi$-potential identity:** For fixed $a > 0$ and $[b_1, b_2] \subset (0, \infty)$,
   $$\int_{b_1}^{b_2} A_{s,q}(a, b)\,\Phi'_{s,q}(b)\,db = \Psi_{s,q}\bigl(A_{s,q}(a, b_2)\bigr) - \Psi_{s,q}\bigl(A_{s,q}(a, b_1)\bigr). \tag{3.7}$$

*Proof.*
(1) Fixing $a$ with $\Phi_{s,q}(a) \neq 0$, substitute $y = M_{s,q}(a, b)$, so $\Phi_{s,q}(y) = b\,\Phi_{s,q}(a)$ and $db = \frac{\Phi'_{s,q}(y)}{\Phi_{s,q}(a)}\,dy$. Then
$$\int_{b_1}^{b_2} M_{s,q}(a, b)\,db = \frac{1}{\Phi_{s,q}(a)}\int_{M_{s,q}(a, b_1)}^{M_{s,q}(a, b_2)} y\,\Phi'_{s,q}(y)\,dy = \frac{\Psi_{s,q}(M_{s,q}(a, b_2)) - \Psi_{s,q}(M_{s,q}(a, b_1))}{\Phi_{s,q}(a)}.$$
At $a = e_{s,q}$, differentiating $\Phi_{s,q}(M_{s,q}(a, b)) = b\Phi_{s,q}(a)$ in $a$ at $a = e_{s,q}$ gives $\partial_a M_{s,q}(e_{s,q}, b) = b$, so L'Hôpital's rule yields $\frac{\Psi'_{s,q}(e_{s,q})(b_2 - b_1)}{\Phi'_{s,q}(e_{s,q})} = \frac{e_{s,q}\Phi'_{s,q}(e_{s,q})(b_2 - b_1)}{\Phi'_{s,q}(e_{s,q})} = (b_2 - b_1)e_{s,q}$.

(2) In (3.1), $y\,\Phi'_{s,q}(y) = y^0(q + (1-q)y^s)^{1/s}$ is a Chebyshev binomial differential $y^m(A + B y^n)^p$ with $m = 0$, $n = s$, $p = 1/s$, $A = q \neq 0$, $B = 1-q \neq 0$. By Chebyshev's theorem on binomial differentials (1853), for $s \in \mathbb{Q} \setminus \{0\}$ the antiderivative is elementary iff $p \in \mathbb{Z}$, $\frac{m+1}{n} \in \mathbb{Z}$, or $\frac{m+1}{n} + p \in \mathbb{Z}$ — i.e., $\frac{1}{s} \in \mathbb{Z}$ or $\frac{2}{s} \in \mathbb{Z}$, equivalently $2/s \in \mathbb{Z}$. Differentiating each entry of (3.3) verifies $\Psi'_{s,q}(y) = y\Phi'_{s,q}(y)$ identically.

(3) Set $b_1 = 0$ ($M_{s,q}^{\mathrm{can}}(a, 0) = e_{s,q}^{\mathrm{can}}$) and $b_2 = 1$ ($M_{s,q}^{\mathrm{can}}(a, 1) = a$) in (3.2) and integrate over $a \in (0, 1]$ via Fubini's theorem (justified since $0 < M_{s,q}^{\mathrm{can}} \le 1$ on $(0, 1]^2$ by Lemma III.0).

(4) At $s = -1$, putting $t = (1-q) + q a \in [1-q, 1]$ ($da = dt/q$) in (3.4) with Box–Cox gauge gives $V_M^{\mathrm{BC}}(-1, q) = -\frac{1-q}{q} + \frac{1}{q^2}\int_{1-q}^1 \frac{t-1}{\ln t}\,dt = -\frac{1-q}{q} - \frac{1}{q^2}\Lambda_2(\ln(1-q))$. In canonical gauge, $\Phi_{-1,q}^{\mathrm{can}}(a) = \frac{1}{q}\ln(t e^c)$ with $c = q(1-q)$, so setting $v = t e^c \in [(1-q)e^c, e^c]$ ($t = e^{-c}v$, $dt = e^{-c}dv$) gives
$$V_M^{\mathrm{can}}(-1, q) = -\frac{1-q}{q} + \frac{e^{-2c}}{q^2}\int_{(1-q)e^c}^{e^c} \frac{v - 1}{\ln v}\,dv = -\frac{1-q}{q} + \frac{e^{-2c}}{q^2}\bigl[\Lambda_2(c) - \Lambda_2(c + \ln(1-q))\bigr],$$
where the removable singularity at $v = 1 \in ((1-q)e^c, e^c)$ is automatically smooth in the entire function $\Lambda_2$.

(5) Setting $y = A_{s,q}(a, b)$ gives $\Phi'_{s,q}(y)\,dy = \Phi'_{s,q}(b)\,db$, so $\int_{b_1}^{b_2} A_{s,q}(a,b)\Phi'_{s,q}(b)\,db = \int y\,\Phi'_{s,q}(y)\,dy = \Psi_{s,q}(A_{s,q}(a, b_2)) - \Psi_{s,q}(A_{s,q}(a, b_1))$. $\square$

---

### 3.2. Unit-Square Hyperoperation Volumes, Rank-0 Closed Form, and the $r = 2$ V-Corner

**Theorem III.2 (Unit-square hyperoperation volumes across Ranks $0, 1, 2, 3$ and Strip 1–2 slopes).** `[PROVED]`  
1. **Rank-0 ($\operatorname{lse}_h$) exact polylogarithm formula:** For every temperature $h > 0$,
   $$\boxed{\;V_0(h) := \iint_{[0, 1]^2} h\ln\!\left(e^{a/h} + e^{b/h}\right)da\,db = \frac{2}{3} + \frac{\pi^2}{6}\,h^2 - 2h^3\left(\frac{3}{4}\,\zeta(3) + \operatorname{Li}_3\!\left(-e^{-1/h}\right)\right).\;} \tag{3.8}$$
   (Note that the $\operatorname{Li}_2(-e^{-1/h})$ terms cancel identically, and $V_0(0^+) = \frac{2}{3} = \iint_{[0,1]^2}\max(a,b)\,da\,db$.)
2. **Integer-rank volume bounce:**
   $$V_0(1/\ln 2) \approx 1.5143269 \;\longrightarrow\; V(1) = 1 \;\longrightarrow\; V(2) = \frac{1}{4} \;\longrightarrow\; V(3) = \iint_{[0,1]^2} a^b\,da\,db = \int_0^1 \frac{db}{b+1} = \ln 2 \approx 0.6931472.$$
3. **Exact endpoint slopes of Construction A ($s = 1$) unit-square volumes:**
   $$\begin{aligned}
   \left.\frac{d}{dq} V_A(1, q)\right|_{q=0^+} &= -\frac{1}{2} - 2\ln 2 \approx -1.88629436, &
   \left.\frac{d}{dq} V_A(1, q)\right|_{q=1^-} &= -\frac{2}{9} \approx -0.22222222, \\
   \left.\frac{d}{dq} V_M(1, q)\right|_{q=0^+} &= \frac{3}{2} = 1.5, &
   \left.\frac{d}{dq} V_M(1, q)\right|_{q=1^-} &= \frac{5}{2}\ln 3 - 2\ln 2 - 1 \approx 0.36023636.
   \end{aligned} \tag{3.9}$$
   In particular, $r = 2$ ($V = \frac{1}{4}$) is a sharp **V-shaped local minimum** with corner jump $-\frac{2}{9} - \frac{3}{2} = -\frac{31}{18}$.
4. **Exact 2D and 3D Strip-1 volumes at $s = -1$:**
   $$V_A^{\mathrm{can}}(-1, q) = \frac{(1 - \frac{q}{2})^2 e^{q(1-q)} - (1-q)}{q}, \qquad \int_0^1 V_A^{\mathrm{can}}(-1, q)\,dq = 1 + J - \frac{7}{8}\,E_0, \tag{3.10}$$
   $$V_A^{\mathrm{deg}}(-1, q) = \frac{1 - \frac{7}{4}q + \frac{7}{4}q^2}{(1+q)^2}, \qquad \int_0^1 V_A^{\mathrm{deg}}(-1, q)\,dq = 4 - \frac{21}{4}\ln 2. \tag{3.11}$$

*Proof.*
(1) By $(a, b)$-symmetry, split $[0, 1]^2$ into $b \le a$ and $a \le b$ (factor $2$). On $0 \le b \le a \le 1$, $h\ln(e^{a/h}+e^{b/h}) = a + h\ln(1 + e^{-(a-b)/h})$. The first term gives $2\int_0^1 a^2\,da = \frac{2}{3}$. Setting $t = a - b \in [0, 1]$ (which has slice length $1 - t$ in $a$) gives $2h\int_0^1 (1-t)\ln(1 + e^{-t/h})\,dt$. Expanding $\ln(1 + e^{-t/h}) = \sum_{n=1}^\infty \frac{(-1)^{n-1}}{n} e^{-nt/h}$ and integrating termwise via $\int_0^1 (1-t)e^{-\alpha t}\,dt = \frac{1}{\alpha} - \frac{1 - e^{-\alpha}}{\alpha^2}$ ($\alpha = n/h$, justified by dominated convergence) yields
$$2h^2\sum_{n=1}^\infty \frac{(-1)^{n-1}}{n^2} - 2h^3\sum_{n=1}^\infty \frac{(-1)^{n-1}}{n^3} + 2h^3\sum_{n=1}^\infty \frac{(-1)^{n-1} e^{-n/h}}{n^3} = \frac{\pi^2}{6}h^2 - \frac{3}{2}\zeta(3)h^3 - 2h^3\operatorname{Li}_3(-e^{-1/h}).$$
(2) By Fubini's theorem, $\iint_{[0,1]^2} a^b\,da\,db = \int_0^1 (\int_0^1 a^b\,da)\,db = \int_0^1 \frac{db}{b+1} = \ln 2$.
(3) Differentiating under the integral sign (justified by uniform integrable domination on $(0, 1]^2$) and using `sur_geometry_continuation.md` Theorem III.1(2):
- $q = 0^+$ (Strip 1): $\iint_{[0,1]^2} \ln\frac{ab}{a+b}\,da\,db = (-2) - (2\ln 2 - \frac{3}{2}) = -\frac{1}{2} - 2\ln 2$.
- $q = 1^-$ (Strip 1): $\iint_{[0,1]^2} ab((a-1)(b-1) - 1)\,da\,db = (-\frac{1}{6})^2 - (\frac{1}{2})^2 = -\frac{2}{9}$.
- $q = 0^+$ (Strip 2): $\iint_{[0,1]^2} ((b-1)\ln a - \ln b)\,da\,db = (-\frac{1}{2})(-1) - (-1) = \frac{3}{2}$.
- $q = 1^-$ (Strip 2): $\partial_q M_{1,q}(a,b)|_{q=1^-} = a^b(a^b - ab)$, whose integral is $\int_0^1 \frac{db}{2b+1} - \int_0^1 \frac{b}{b+2}\,db = \frac{1}{2}\ln 3 - (1 - 2\ln\frac{3}{2}) = \frac{5}{2}\ln 3 - 2\ln 2 - 1$.
(4) Follows immediately by integrating Theorem I.3(2)–(3) over $(a, b) \in [0, 1]^2$ using $\iint S = 1$, $\iint P = \frac{1}{4}$, and $\int_0^1 ((1-q)+qa)\,da = 1 - \frac{q}{2}$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py`:
- $\Psi$-potential identity (3.2) across all 7 slices: max error $2.05 \times 10^{-29}$.
- $V_M(1, 0.5) = 0.517142754477599993941628\ldots$ (`|1D - 2D| = 2.72e-27`).
- $s = -1$ closed forms (3.6), (3.10), (3.11) and 3D integrals ($0.5080811879309026732641\ldots$ and $0.3609773020602871255595\ldots$): errors $\le 5.92 \times 10^{-31}$.
- Rank-0 volumes (3.8): $V_0(1) = 1.213645137371117193076\ldots$, $V_0(1/\ln 2) = 1.514326873006703974529\ldots$, $V_0(2/\ln 2) = 2.50720589059150556632\ldots$ (errors $\le 3.94 \times 10^{-31}$).
- Unit-square volume curves at $s = 1$:

| $q$ | $0.00$ | $0.25$ | $0.50$ | $0.75$ | $1.00$ |
|---|---|---|---|---|---|
| $V_A(1, q)$ | $1.0$ | $0.641736801772706$ | $0.441185057144389$ | $0.322015209906539$ | $0.25$ |
| $V_M(1, q)$ | $0.25$ | $0.415068572238941$ | $0.517142754477600$ | $0.605725878826674$ | $\ln 2 = 0.693147180559945$ |

- **3D and 4D Strip Volumes (`[NUMERICAL]`):**
  - $\int_0^1 V_A(1, q)\,dq = 0.49880541409193\ldots$
  - $\int_0^1 V_M^{\mathrm{can}}(s, q)\,dq$: $s = -1 \mapsto 0.507620459855$, $s = -\frac{1}{2} \mapsto 0.506908634691$, $s = 0 \mapsto 0.506157425267$, $s = \frac{1}{2} \mapsto 0.505736806921$, $s = 1 \mapsto 0.506021276524$ (note the shallow interior minimum near $s \approx 0.6$!).
  - 4D Strip-2 volume on $[-1, 1] \times [0, 1]^3$ (5-slice Boole rule): $\int_{-1}^1 \int_0^1 V_M^{\mathrm{can}}(s, q)\,dq\,ds \approx 1.0127563420$ (average $\approx 0.5063781710$).

---

### 3.3. The $(s, q)$-Deformed Sophomore's Dream $I(s, q) := \int_0^1 M_{s,q}(x, x)\,dx$

By Lemma III.0, $I^{\mathrm{can}}(s, q) := \int_0^1 M_{s,q}^{\mathrm{can}}(x, x)\,dx$ is well-defined and smooth for all $(s, q) \in \mathbb{R} \times [0, 1]$, interpolating $I^{\mathrm{can}}(s, 0) = \int_0^1 x^2\,dx = \frac{1}{3}$ to Bernoulli's Sophomore's Dream $I^{\mathrm{can}}(s, 1) = \int_0^1 x^x\,dx = \sum_{m=1}^\infty (-1)^{m-1} m^{-m} \approx 0.7834305107121344\ldots$ (while $I^{\mathrm{BC}}(s, q)$ connects $\int_0^1 (x^2-x+1)\,dx = \frac{5}{6}$ to $\int_0^1 x^x\,dx$). Recall from `iterated_sophomores_dream.md` Theorem 4.5 that at $s = 1$, the indefinite integral $\int M_{1,q}(x, x)\,dx \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for every $q \in (0, 1)$.

**Theorem III.3 (Deformed Sophomore's Dream series, rational approximations, and slopes).** `[PROVED]`  
1. **Generalized Sophomore's Dream series at $s = -1$ (Box–Cox gauge):** For every $q \in (0, 1)$,
   $$\boxed{\;I^{\mathrm{BC}}(-1, q) = -\frac{1 - q}{q} + \sum_{n=0}^\infty \frac{(-1)^n}{\bigl((n + 2)q - 1\bigr)^{n+1}}\,\frac{q^{-1}}{n!}\,\gamma\!\left(n + 1,\; -\frac{(n + 2)q - 1}{q}\ln(1 - q)\right),\;} \tag{3.12}$$
   with unconditional absolute convergence, where $\gamma(n+1, z) = n!\bigl(1 - e^{-z}\sum_{k=0}^n \frac{z^k}{k!}\bigr)$ is the lower incomplete gamma function (and at the removable pole $(n+2)q = 1$, the $n$-th summand equals $\frac{(-1)^n (-\ln(1-q))^{n+1}}{(n+1)\,n!\,q^{n+2}}$). As $q \to 1^-$, the $n$-th term converges directly to $\frac{(-1)^n}{(n+1)^{n+1}}$, recovering Bernoulli's Sophomore's Dream term-by-term.
2. **Exact rational Beta-sum sequences at $s = 0$ converging to Bernoulli's Sophomore's Dream:** At $q = 1 - \frac{1}{m}$ ($m \in \mathbb{Z}_{\ge 1}$), BOTH $I^{\mathrm{can}}(0, 1 - \frac{1}{m})$ and $I^{\mathrm{BC}}(0, 1 - \frac{1}{m})$ are **exact rational numbers**:
   $$\begin{aligned}
   I^{\mathrm{can}}\!\left(0, 1 - \frac{1}{m}\right) &= \sum_{k=0}^m \binom{m}{k}\!\left(1 - \frac{1}{m^2}\right)^{\!m-k} B\!\left(k + \frac{k}{m} + 1,\; m - k + 1\right) \in \mathbb{Q}, \\
   I^{\mathrm{BC}}\!\left(0, 1 - \frac{1}{m}\right) &= \sum_{k=0}^m \binom{m}{k}\,B\!\left(k + \frac{k}{m} + 1,\; m - k + 1\right) \in \mathbb{Q},
   \end{aligned} \tag{3.13}$$
   both converging to $\int_0^1 x^x\,dx$ as $m \to \infty$ (with $m = 1 \implies \frac{1}{3}, \frac{5}{6}$ and $m = 2 \implies \frac{341}{560}, \frac{341}{420}$).
3. **Exact endpoint derivatives and rank average at $s = 1$ (Construction A):**
   $$\left.\frac{d}{dq} I(1, q)\right|_{q=0^+} = \frac{7}{4}, \qquad \left.\frac{d}{dq} I(1, q)\right|_{q=1^-} = \sum_{n=0}^\infty (-1)^n\left(\frac{2^n}{(n + 1)^{n+1}} - \frac{1}{(n + 3)^{n+1}}\right) \approx 0.343285361454, \tag{3.14}$$
   and the rank-averaged Sophomore's Dream eliminates Lambert $W$ via Theorem I.1:
   $$\int_0^1 I(1, q)\,dq = \int_0^1 \mathcal{F}(x^2,\, x^x)\,dx \approx 0.595702019390564.$$

*Proof.*
(1) Put $p := 1 - q \in (0, 1)$ and $u := p + qx \in [p, 1]$ ($x = (u-p)/q$, $dx = du/q$). Then
$$I^{\mathrm{BC}}(-1, q) = -\frac{p}{q} + \frac{1}{q^2}\int_p^1 u^{-p/q}\,e^{\frac{1}{q} u\ln u}\,du.$$
Since $|u\ln u| \le e^{-1}$ on $[p, 1]$ and $u^{-p/q}$ is bounded on $[p, 1]$ ($p > 0$), expanding $e^{\frac{1}{q}u\ln u} = \sum_{n=0}^\infty \frac{u^n(\ln u)^n}{q^n n!}$ and integrating termwise via dominated convergence yields
$$I^{\mathrm{BC}}(-1, q) = -\frac{p}{q} + \sum_{n=0}^\infty \frac{1}{q^{n+2} n!}\int_p^1 u^{n - p/q}(\ln u)^n\,du.$$
Substituting $t = -\ln u \in [0, -\ln p]$ gives $\int_p^1 u^\alpha (\ln u)^n\,du = (-1)^n \int_0^{-\ln p} t^n e^{-(\alpha+1)t}\,dt = \frac{(-1)^n}{(\alpha+1)^{n+1}}\gamma(n+1, -(\alpha+1)\ln p)$ for $\alpha + 1 = n + 1 - \frac{p}{q} = \frac{(n+2)q - 1}{q} \neq 0$, yielding (3.12).

(2) At $s = 0$, $z = 1 - q = \frac{1}{m}$, we have $M_{0, 1-1/m}^{\mathrm{can}}(x, x) = (x^{1+1/m} + (1 - m^{-2})(1-x))^m$ and $M_{0, 1-1/m}^{\mathrm{BC}}(x, x) = (x^{1+1/m} + (1-x))^m$. Expanding by the binomial theorem and integrating $\int_0^1 x^{k(1+1/m)}(1-x)^{m-k}\,dx = B(k + \frac{k}{m} + 1, m - k + 1)$ yields (3.13); since $m - k + 1 \in \mathbb{Z}_{\ge 1}$, $B(r, N) = \frac{(N-1)!}{r(r+1)\cdots(r+N-1)} \in \mathbb{Q}$ for every $r \in \mathbb{Q}_{>0}$. Convergence to $\int_0^1 x^x\,dx$ follows by dominated convergence.

(3) At $q = 0^+$, $\int_0^1 R_1(x, x)\,dx = \int_0^1 (x - 2)\ln x\,dx = -\frac{1}{4} + 2 = \frac{7}{4}$. At $q = 1^-$, $\int_0^1 x^x(x^x - x^2)\,dx = \int_0^1 (e^{2x\ln x} - x^2 e^{x\ln x})\,dx$; expanding termwise and using $\int_0^1 x^m (\ln x)^n\,dx = (-1)^n n!/(m+1)^{n+1}$ yields (3.14). Fubini's theorem plus Theorem I.1 gives $\int_0^1 I(1, q)\,dq = \int_0^1 \mathcal{F}(x^2, x^x)\,dx$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py` (incomplete-gamma series (3.12) agrees to $\le 2.96 \times 10^{-31}$; rational Beta-sums (3.13) agree to $\le 9.86 \times 10^{-32}$). Notice the **non-monotone $s$-crossover** of $I^{\mathrm{can}}(s, q)$ near $q \approx 0.48$ (increasing in $s$ at $q = 0.25$, decreasing at $q = 0.50, 0.75$):

| $q$ | $I^{\mathrm{can}}(-1, q)$ | $I^{\mathrm{can}}(0, q)$ | $I^{\mathrm{can}}(1, q)$ |
|---|---|---|---|
| $0.00$ | $0.3333333333333333$ | $0.3333333333333333$ | $0.3333333333333333$ |
| $0.25$ | $0.4893794657729371$ | $0.4960694776192235$ | $0.5029255624750242$ |
| $0.50$ | $0.6089955761473742$ | $0.6089285714285714$ ($=\frac{341}{560}$) | $0.6080679184879100$ |
| $0.75$ | $0.7060445501897028$ | $0.7014172509294540$ | $0.6978970027359656$ |
| $1.00$ | $0.7834305107121344$ | $0.7834305107121344$ | $0.7834305107121344$ |

---

## Part IV — Complex Contour and Period Integrals in $\mathbb{C}_s \times \mathbb{C}_q$ and on the Elliptic Legendre Circle

### 4.1. Period-Integral Characterization of $\mathcal{L}_1, \mathcal{L}_2$ and $s$-Slice Contrast

**Theorem IV.1 (Period-integral characterization of $\mathcal{L}_1, \mathcal{L}_2$ and contrast across $s \in \{-1, 0, 1\}$).** `[PROVED]`  
Fix $(a, b) \in \mathbb{R}_{>0}^2$ with $S = a + b$, $P = ab$.
1. **Construction A ($s = 1$) period characterization:** Let $\mathcal{P}(\gamma; \mathfrak{g}) := \int_\gamma \mathbf{A}_{1,a,b}(q)\,dq$ be the contour integral of a germ $\mathfrak{g}$ of $\mathbf{A}_{1,a,b}$ analytically continued along a piecewise-$C^1$ closed loop $\gamma$ in $\mathbb{C}_q$ avoiding branch points. Then
   $$\mathcal{P}(\gamma; \mathfrak{g}) = 0 \quad \forall \text{ admissible } (\gamma, \mathfrak{g}) \iff (a, b) \in \mathcal{L}_1 \quad (a + b = ab). \tag{4.1}$$
   Specifically, for $(a, b) \notin \mathcal{L}_1$, at every branch point $q_k$ ($k \in \mathbb{Z}$, $y_k = -\frac{q_k}{1-q_k}$, $q_k \sim \frac{S}{2\pi i k}$), the local Puiseux expansion $y_\pm(q) = y_k \pm c_k(q - q_k)^{1/2} + d_k(q - q_k) + O(|q - q_k|^{3/2})$ has exact nonzero coefficient
   $$c_k = \pm \frac{\sqrt{2(S - y_k)}}{1 - q_k} \neq 0.$$
   For sufficiently small $\varepsilon > 0$:
   - On the **double loop** $\gamma_k^{(2)}(\varepsilon)$ (closed on the Riemann surface $\mathcal{R}_{a,b}$, uniformizer $t = (q - q_k)^{1/2}$): $\oint_{\gamma_k^{(2)}} \mathbf{A}_{1,a,b}\,dq = 0$ (local holomorphy of $y\,dq = 2t y(t)\,dt$), while the **weighted uniformizer residue** is
     $$\frac{1}{2\pi i}\oint_{\gamma_k^{(2)}(\varepsilon)} \frac{\mathbf{A}_{1,a,b}(q)}{(q - q_k)^{3/2}}\,dq = 2 c_k \neq 0. \tag{4.2}$$
   - On the **single counterclockwise loop** $\gamma_k(\varepsilon)$ starting at $q_0 = q_k + \varepsilon$ (which exchanges sheets $y_+ \leftrightarrow y_-$), shrinking to the cut $[q_k, q_0]$ yields the nonzero jump integral
     $$\int_{\gamma_k(\varepsilon)} \mathbf{A}_{1,a,b}(q)\,dq = -\int_{q_k}^{q_0} \bigl(y_+(q) - y_-(q)\bigr)\,dq = -\frac{4}{3}\,c_k\,\varepsilon^{3/2}\bigl(1 + O(\varepsilon)\bigr) \neq 0. \tag{4.3}$$
   Verbatim on Strip 2 with $(S, P) \mapsto (ab, a^b)$: all loop integrals of $\mathbf{M}_{1,a,b}\,dq$ vanish $\iff (a, b) \in \mathcal{L}_2$.
2. **$s = 0$ (Box–Cox) infinite-order log-jump integrals:** For $(a, b)$ with $a, b \neq 1$, at any zero $z_0 = 1 - q_0$ of $a^z + b^z - 1 = 0$ of multiplicity $m \ge 1$ (`sur_geometry_continuation.md` Theorem I.3), continuing $A_{0,q}^{\mathrm{BC}}(a,b)$ once around $q_0$ multiplies the germ by the non-constant factor $e^{2\pi i m/(1-q)}$, yielding generically nonzero single-loop integrals $\int_{|q-q_0|=\varepsilon} A_{0,q}^{\mathrm{BC}}(a,b)\,dq$ (and vanishing for all loops $\iff a = 1$ or $b = 1$).
3. **$s = -1$ complete dissolution and exact degeneracy-gauge residue:**
   - In **canonical gauge**, $q \mapsto A_{-1,q}^{\mathrm{can}}(a,b)$ is **entire** on $\mathbb{C}_q$, so $\oint_\gamma A_{-1,q}^{\mathrm{can}}(a,b)\,dq = 0$ for **every** closed loop $\gamma$ and **every** $(a, b) \in \mathbb{R}_{>0}^2$.
   - In **degeneracy gauge** ($e(q) = \frac{4q}{1+3q}$), $A_{-1,q}^{\mathrm{deg}}(a,b)$ is rational with a unique pole at $q = -1$, whose exact Cauchy residue for any counterclockwise loop $\gamma$ encircling $q = -1$ is
     $$\boxed{\;\frac{1}{2\pi i}\oint_{\gamma} A_{-1,q}^{\mathrm{deg}}(a, b)\,dq = \operatorname{Res}_{q = -1} A_{-1,q}^{\mathrm{deg}}(a, b) = 8(a + b) - 5ab - 12.\;} \tag{4.4}$$
     This residue vanishes on the hyperbola $8(a+b) - 5ab = 12$ (which meets $\mathcal{L}_1$ solely at $(2, 2)$ and takes the nonzero value $+\frac{3}{2}$ at $(3, \frac{3}{2}) \in \mathcal{L}_1$!).

*Proof.*
(1) ($\Leftarrow$) On $\mathcal{L}_1$, $A_{1,q} \equiv S$ is entire, so every closed-loop integral vanishes by Cauchy's theorem. ($\Rightarrow$) Off $\mathcal{L}_1$, `sur_geometry_continuation.md` Theorem I.2 gives infinitely many branch points $q_k$ where $F(q, y) = (1-q)(y-S) + q(\ln(y/P) + 2\pi i k) = 0$ and $\partial_y F = (1-q_k) + q_k/y_k = 0$. At $(q_k, y_k)$: $\partial_q F = -(y_k - S) + \ln(y_k/P) + 2\pi i k = -\frac{y_k - S}{q_k} \neq 0$ (since $y_k = S$ forces $\ln(S/P) + 2\pi i k = 0$, impossible off $\mathcal{L}_1$) and $\partial_{yy} F = -q_k/y_k^2 = -(1-q_k)^2/q_k \neq 0$. Expanding $F = 0$ gives $(\delta y)^2 = -\frac{2\,\partial_q F}{\partial_{yy} F}\,\delta q = \frac{2(S - y_k)}{(1-q_k)^2}\,\delta q$, determining $c_k$. In the local uniformizer $t = (q-q_k)^{1/2}$ ($dq = 2t\,dt$), $\frac{y(t)\,dq}{t^3} = \frac{2y_k}{t^2} + \frac{2c_k}{t} + O(1)$ has residue $2c_k$, giving (4.2). On the single loop $\gamma_k(\varepsilon)$ ($q - q_k = \varepsilon e^{i\theta}$, $\theta \in [0, 2\pi]$), deforming onto the slit $[q_k, q_k + \varepsilon]$ yields $-\int_0^\varepsilon (2c_k w^{1/2} + O(w^{3/2}))\,dw = -\frac{4}{3}c_k \varepsilon^{3/2}(1 + O(\varepsilon)) \neq 0$ for small $\varepsilon > 0$. (2) Follows from Theorem I.3(3) of `sur_geometry_continuation.md`. (3) Canonical gauge follows from entirety (`sur_geometry_continuation.md` Theorem I.4(1)); degeneracy gauge follows immediately from the partial-fraction expansion (1.7). $\square$

**Numerical verification (`[NUMERICAL]`):** At $(2, 3)$ ($s = 1$, $q_1 = 0.147693851619795 - 0.6379441539780817i$), double-loop uniformizer residue matches $2c_1$ to $1.52 \times 10^{-28}$, and single-loop jump integral at $\varepsilon = 10^{-4}$ matches $-\frac{4}{3}c_1 \varepsilon^{3/2}$ to relative error $2.53 \times 10^{-4}$ ($O(\varepsilon)$). At $s = -1$ degeneracy gauge, residues at $(2, 3) \mapsto -2$, $(3, \frac{3}{2}) \mapsto +1.5$, $(2, 2) \mapsto 0$ match (4.4) to $\le 7.91 \times 10^{-31}$. At $s = 0$ Box–Cox $(2, 3)$, single-loop integral around $z_0 \approx 0.6383 + 6.4985i$ ($\varepsilon = 0.05$) is $-0.060818 - 0.053329i \neq 0$.

---

### 4.2. Elliptic Legendre-Circle Exterior Cauchy Moments

Let $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_2\mathbb{Z}$ be a real-invariant lattice with Legendre circle $\mathcal{C}_\Lambda = \{\alpha \in \mathbb{C} : |\alpha - G_2^*(\Lambda)| = \frac{\pi}{\operatorname{Area}(\Lambda)}\}$ and elliptic pencil $\Phi_s(u) = (1-s)u - s\zeta(u)$ (`sur_geometry_continuation.md` Part II, $\alpha = (1-s)/s$). For fixed $a, b \in I = (0, 2\omega_1)$ with $c := a + b \in I$, put $\Delta\zeta := \zeta(a+b) - \zeta(a) - \zeta(b)$.

**Theorem IV.2 (Elliptic Legendre-circle exterior Cauchy moments).** `[PROVED]`  
1. **Exterior Laurent expansion at $\alpha = \infty$ ($s = 0$):** The principal germ $A_\alpha^{\mathrm{ell}}(a, b)$ is holomorphic on $\{|\alpha - G_2^*(\Lambda)| \ge R_0\} \cup \{\infty\}$ for sufficiently large $R_0 = R_0(a, b, \Lambda) > \frac{\pi}{\operatorname{Area}(\Lambda)}$, with exact expansion
   $$A_\alpha^{\mathrm{ell}}(a, b) = (a + b) + \frac{\Delta\zeta}{\alpha} - \frac{\wp(a+b)\,\Delta\zeta}{\alpha^2} + \frac{\bigl(\wp(a+b)^2 - \frac{1}{2}\wp'(a+b)\,\Delta\zeta\bigr)\Delta\zeta}{\alpha^3} + O(\alpha^{-4}). \tag{4.5}$$
2. **Exterior Legendre-circle contour integrals ($\alpha$-plane):** For **every** counterclockwise circle $\widetilde{\Gamma}_R := \{|\alpha - G_2^*(\Lambda)| = R\}$ ($R \ge R_0$) encircling the entire Legendre circle $\mathcal{C}_\Lambda$ and all principal-sheet singularities,
   $$\boxed{\begin{aligned}
   \frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha &= \zeta(a+b) - \zeta(a) - \zeta(b), \\[4pt]
   \frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} \alpha\,A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha &= -\wp(a+b)\,\Delta\zeta, \\[4pt]
   \frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} \bigl(\alpha - G_2^*(\Lambda)\bigr)\,A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha &= -\bigl(\wp(a+b) + G_2^*(\Lambda)\bigr)\,\Delta\zeta, \\[4pt]
   \frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} \alpha^2\,A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha &= \Bigl(\wp(a+b)^2 - \frac{1}{2}\wp'(a+b)\,\Delta\zeta\Bigr)\,\Delta\zeta.
   \end{aligned}} \tag{4.6}$$
   In particular, the single zeroth exterior moment detects the elliptic degeneracy locus identically:
   $$\frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha = 0 \iff (a, b) \in \mathcal{L}_1^{\mathrm{ell}},$$
   and verbatim on Strip 2 ($\Delta\zeta_M := \zeta(ta) - t\zeta(a) = 0 \iff (a, t) \in \mathcal{L}_2^{\mathrm{ell}}$).
3. **$s$-plane contour moments around $s = 0$ (strictly outside $\mathcal{S}_\Lambda$):** On any small counterclockwise circle $\Gamma_0 = \{|s| = \varepsilon\}$ inside the holomorphy disc of $s \mapsto A_s^{\mathrm{ell}}(a,b)$ around $s = 0$,
   $$\frac{1}{2\pi i}\oint_{\Gamma_0} \frac{A_s^{\mathrm{ell}}(a,b)}{s}\,ds = a + b, \qquad \frac{1}{2\pi i}\oint_{\Gamma_0} \frac{A_s^{\mathrm{ell}}(a,b)}{s^2}\,ds = \Delta\zeta, \qquad \frac{1}{2\pi i}\oint_{\Gamma_0} \frac{A_s^{\mathrm{ell}}(a,b)}{s^3}\,ds = \bigl(1 - \wp(a+b)\bigr)\,\Delta\zeta. \tag{4.7}$$

*Proof.* By `sur_geometry_continuation.md` Theorem II.1(1) and Theorem II.2(3), $s = 0$ ($\alpha = \infty$) is a regular point of $A^{\mathrm{ell}}$ strictly outside the compact circle $\mathcal{S}_\Lambda$ (resp. $\mathcal{C}_\Lambda$). Writing $\delta := y - c$ in $\alpha\,\delta = \zeta(c + \delta) - \zeta(a) - \zeta(b) = \Delta\zeta - \wp(c)\delta - \frac{1}{2}\wp'(c)\delta^2 + O(\delta^3)$ and iterating in powers of $\alpha^{-1}$ yields (4.5) directly. Integrating $\alpha^m A_\alpha^{\mathrm{ell}}(a, b)\,d\alpha$ counterclockwise around $\widetilde{\Gamma}_R$ extracts the exact coefficient of $\alpha^{-1}$ in $\alpha^m A_\alpha^{\mathrm{ell}}$ (the negative of the residue at $\infty$), giving (4.6). Substituting $\alpha = (1-s)/s = s^{-1} - 1$ into (4.5) gives $y(s) = c + \Delta\zeta\,s + (1 - \wp(c))\Delta\zeta\,s^2 + O(s^3)$, yielding (4.7) by Cauchy's integral formula. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified on the rhombic lattice $\Lambda = 2\mathbb{Z} + (1 + 0.5i)\mathbb{Z}$ ($\operatorname{Area}(\Lambda) = 1$, $G_2^* \approx -0.29489885$, Legendre radius $\pi$) in `scratch/verify_sqr_integration.py`:
- At generic $(a, b) = (0.3, 0.4)$ on $|\alpha - G_2^*| = 40$: errors on the four moments in (4.6) are $6.90 \times 10^{-27}$, $2.17 \times 10^{-26}$, $2.38 \times 10^{-26}$, and $2.03 \times 10^{-24}$; on $|s| = 0.02$ in (4.7), errors are $9.86 \times 10^{-32}$, $1.91 \times 10^{-30}$, and $1.02 \times 10^{-28}$.
- At the elliptic $2[r]2 = 4$ point $a_0 = 0.56099057433768\ldots \in \mathcal{L}_1^{\mathrm{ell}}$: exterior moment $|\frac{1}{2\pi i}\oint_{\widetilde{\Gamma}_R} A_\alpha^{\mathrm{ell}}(a_0, a_0)\,d\alpha| = 6.24 \times 10^{-31}$.

---

## Part V — Rank-Calculus Integration, Second Potential $\Omega_{s,q}$, and Canonical Forms on $(s, q, r, a, b)$

Connecting Paper 4's Maurer–Cartan rank-dropping derivative $\delta_{s,q} f(x) := (\Phi_{s,q} \circ f)'(x)$ (`paper4/sections/calculus.tex` Theorem `thm:rank-calc`) and the warped Fourier invariant measure $d\Phi_{s,q}(x) = \Phi'_{s,q}(x)\,dx$ (`calculus.tex` Remark `rem:hilbert-deficiency`) to the $\Psi$-potential of Part III yields an exact **second potential** $\Omega_{s,q}$ that evaluates double $\Phi$-weighted integrals of **both** $A_{s,q}$ and $M_{s,q}$ in closed form.

Define the **second potential** $\Omega_{s,q}(y)$ by
$$\Omega_{s,q}(y) := \int \Psi_{s,q}(y)\,\Phi'_{s,q}(y)\,dy, \tag{5.1}$$
whose explicit forms on the three distinguished slices are:
$$\begin{aligned}
\Omega_{1,q}(y) &= \frac{(1-q)^2}{6}\,y^3 + \frac{3}{4}q(1-q)\,y^2 + q^2 y \qquad (\text{cubic polynomial!}), \\
\Omega_{0,q}(y) &= \frac{y^{3 - 2q}}{(2 - q)(3 - 2q)} \qquad (\text{monomial!}), \\
\Omega_{-1,q}(y) &= \frac{y}{q^2} - \frac{1 - q}{q^3}\ln\bigl((1-q) + q y\bigr) - \frac{1 - q}{2q^3}\Bigl[\ln\bigl((1-q) + q y\bigr)\Bigr]^2.
\end{aligned} \tag{5.2}$$

**Theorem V.1 (Double $\Phi$-weighted $\Omega$-Potential Theorem and canonical 4-forms on $(s, q, r, a, b)$).** `[PROVED]`  
Fix $s \in \mathbb{R}$, $q \in (0, 1)$, and any additive gauge $\Phi_{s,q}$.
1. **Exact Strip-1 double $\Phi$-weighted integral:** For every rectangle $[a_1, a_2] \times [b_1, b_2] \subset (0, \infty)^2$ on which $A_{s,q}$ is defined,
   $$\boxed{\;\iint_{[a_1, a_2] \times [b_1, b_2]} A_{s,q}(a, b)\,d\Phi_{s,q}(a)\,d\Phi_{s,q}(b) = \Omega_{s,q}\bigl(A_{s,q}(a_2, b_2)\bigr) - \Omega_{s,q}\bigl(A_{s,q}(a_2, b_1)\bigr) - \Omega_{s,q}\bigl(A_{s,q}(a_1, b_2)\bigr) + \Omega_{s,q}\bigl(A_{s,q}(a_1, b_1)\bigr).\;} \tag{5.3}$$
2. **Exact Strip-2 double $\Phi$-weighted integral:** For every rectangle $[a_1, a_2] \times [b_1, b_2]$ ($0 < a_1 < a_2$, $b_1, b_2 \neq 0$) on which $M_{s,q}$ is defined,
   $$\boxed{\;\iint_{[a_1, a_2] \times [b_1, b_2]} M_{s,q}(a, b)\,\Phi_{s,q}(a)\,d\Phi_{s,q}(a)\,db = \frac{\Omega_{s,q}(M_{s,q}(a_2, b_2)) - \Omega_{s,q}(M_{s,q}(a_1, b_2))}{b_2} - \frac{\Omega_{s,q}(M_{s,q}(a_2, b_1)) - \Omega_{s,q}(M_{s,q}(a_1, b_1))}{b_1}.\;} \tag{5.4}$$
   At the boundary $b_1 = 0$ (when $e_{s,q} \in (0, \infty)$ exists), the second term has the exact L'Hôpital limit $\Psi_{s,q}(e_{s,q})\bigl(\Phi_{s,q}(a_2) - \Phi_{s,q}(a_1)\bigr)$.
3. **Rank-calculus integration by parts and product-integral inversion:**
   - Solving $\delta_{s,q} F = g$ gives the $(s, q)$-product integral $F(x) = \Phi_{s,q}^{-1}(\Phi_{s,q}(F(x_0)) + \int_{x_0}^x g(t)\,dt)$ (Newton additive integral at $q = 0$, Volterra multiplicative integral $F(x_0)\exp(\int_{x_0}^x g(t)\,dt)$ at $q = 1$).
   - The $\Phi$-weighted integral $\mathcal{I}_{s,q}[f](x_1, x_2) := \int_{x_1}^{x_2} f(t)\,d\Phi_{s,q}(t)$ satisfies $\mathcal{I}_{s,q}[\mathrm{id}] = \Delta\Psi_{s,q}$, $\mathcal{I}_{s,q}[\Psi_{s,q}] = \Delta\Omega_{s,q}$, and rank-calculus integration by parts $\int_{x_1}^{x_2} g(t)\,\delta_{s,q} f(t)\,dt = [g(t)\Phi_{s,q}(f(t))]_{x_1}^{x_2} - \int_{x_1}^{x_2} g'(t)\Phi_{s,q}(f(t))\,dt$.
4. **Incompatible canonical volume forms on $(s, q, r, a, b)$:** On the Strip-1 coordinate chart $(s, q, a, b)$ ($r = 1+q$), the translation-invariant, $\Omega$-exact 4-form is the **symmetric** form
   $$\omega_4^{(1)} := ds \wedge dq \wedge d\Phi_{s,q}(a) \wedge d\Phi_{s,q}(b) = \Phi'_{s,q}(a)\,\Phi'_{s,q}(b)\,ds \wedge dq \wedge da \wedge db,$$
   preserved by $(a, b) \mapsto (a, A_{s,q}(a, b))$ (unit Jacobian in $(\Phi_{s,q}(a), \Phi_{s,q}(b))$ coordinates). On the Strip-2 chart ($r = 2+q$), the $\Omega$-exact 4-form is the **asymmetric** form
   $$\omega_4^{(2)} := \Phi_{s,q}(a)\,ds \wedge dq \wedge d\Phi_{s,q}(a) \wedge db = \Phi_{s,q}(a)\,\Phi'_{s,q}(a)\,ds \wedge dq \wedge da \wedge db.$$
   Their mismatch along the $\{r = 2\}$ seam ($\omega_4^{(1)}|_{q=1} = \frac{1}{ab}\,ds\wedge dq\wedge da\wedge db$ vs. $\omega_4^{(2)}|_{q=0} = a\,ds\wedge dq\wedge da\wedge db$) is the integral-geometric reflection of the slot-type jump and symmetry obstruction of `sur_geometry_continuation.md` Theorem III.2.

*Proof.*
Set $u = \Phi_{s,q}(a)$, $v = \Phi_{s,q}(b)$, and define $\widetilde{\Psi}(w) := \Psi_{s,q}(\Phi_{s,q}^{-1}(w))$ and $\widetilde{\Omega}(w) := \Omega_{s,q}(\Phi_{s,q}^{-1}(w))$. By the chain rule,
$$\widetilde{\Psi}'(w) = \Psi'_{s,q}(y)\frac{1}{\Phi'_{s,q}(y)} = y = \Phi_{s,q}^{-1}(w), \qquad \widetilde{\Omega}'(w) = \Omega'_{s,q}(y)\frac{1}{\Phi'_{s,q}(y)} = \Psi_{s,q}(y) = \widetilde{\Psi}(w).$$
Hence $\widetilde{\Omega}''(w) = \Phi_{s,q}^{-1}(w)$. For (1), $\frac{\partial^2}{\partial u\,\partial v}\widetilde{\Omega}(u + v) = \widetilde{\Omega}''(u + v) = \Phi_{s,q}^{-1}(u + v) = A_{s,q}(a, b)$; integrating over $[u_1, u_2] \times [v_1, v_2]$ yields (5.3). For (2), integrating in $b$ first via Theorem III.1(1) cancels $\Phi_{s,q}(a)$ and gives $\int_{u_1}^{u_2} [\widetilde{\Psi}(b_2 u) - \widetilde{\Psi}(b_1 u)]\,du = [\frac{1}{b_2}\widetilde{\Omega}(b_2 u) - \frac{1}{b_1}\widetilde{\Omega}(b_1 u)]_{u_1}^{u_2}$, yielding (5.4). As $b_1 \to 0$, $\frac{\widetilde{\Omega}(b_1 u_2) - \widetilde{\Omega}(b_1 u_1)}{b_1} \to \widetilde{\Omega}'(0)(u_2 - u_1) = \Psi_{s,q}(e_{s,q})(\Phi_{s,q}(a_2) - \Phi_{s,q}(a_1))$. Differentiating (5.2) confirms $\Omega'_{s,q} = \Psi_{s,q}\Phi'_{s,q}$ on all three slices. Parts (3)–(4) follow immediately by differentiation and substitution. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified in `scratch/verify_sqr_integration.py` on $[0.6, 1.8] \times [0.5, 1.4]$ (and $[0.6, 1.8] \times [0, 1.4]$) at $q = 0.4$ across $s \in \{1, 0, -1\}$: Strip-1 (5.3), Strip-2 (5.4), and Strip-2 ($b_1 = 0$) errors all lie between $6.57 \times 10^{-29}$ and $2.33 \times 10^{-24}$.

---

## Open Problems (`[OPEN]`)

1. **Elementarity / transcendence of the definite rank-average mean $\mathcal{F}(u, v)$ (`[OPEN]`):** Theorem I.2 proves that the *indefinite* integrals $\int \frac{y-u}{(y-u)-\ln(y/v)}\,dy \notin \mathcal{E}_y$ and $\int A_{1,q}(a,b)\,dq \notin \mathcal{E}_q$ are non-elementary. Is the *definite* two-variable function $(u, v) \mapsto \mathcal{F}(u, v) = v - \int_u^v \frac{y-u}{(y-u)-\ln(y/v)}\,dy$ itself non-elementary as a function of $(u, v)$ (and non-expressible in closed form via classical polylogarithms / $\operatorname{li}$)?
2. **Closed-form arithmetic nature of the 3D Construction A strip volumes (`[OPEN]`):** While $V_A^{\mathrm{can}}(-1, q)$ and $V_M^{\mathrm{can}}(-1, q)$ have exact closed forms in terms of $\operatorname{erf}$, ${}_2F_2$, and $\Lambda_2$ (Theorems III.1–III.2), do the 1D-reduced Construction A volumes $V_M(1, q) = \int_0^1 \frac{\frac{1-q}{2}(a^2-e_q^2) + q(a-e_q)}{(1-q)a + q\ln a}\,da$ or the 3D strip volumes $\int_0^1 V_A(1, q)\,dq \approx 0.4988054141$ and $\int_0^1 V_M(1, q)\,dq \approx 0.5060212765$ admit closed forms in classical constants?
3. **Exact location and mechanism of the $I^{\mathrm{can}}(s, q)$ $s$-crossover curve (`[OPEN]`):** Part III.3 revealed numerically that $s \mapsto I^{\mathrm{can}}(s, q) = \int_0^1 M_{s,q}^{\mathrm{can}}(x, x)\,dx$ increases in $s$ at $q = 0.25$ and decreases in $s$ at $q = 0.50, 0.75$ (crossing near $q \approx 0.48$). Prove the exact crossover locus $\partial_s I^{\mathrm{can}}(s, q) = 0$ on $[-1, 1] \times (0, 1)$, and determine whether the 3D Strip-2 volume $s \mapsto \int_0^1 V_M^{\mathrm{can}}(s, q)\,dq$ has a unique interior minimum on $(-1, 1)$ (located numerically near $s \approx 0.6$).
4. **Closed-cycle Riemann-surface periods on $\mathcal{R}_{a,b}$ and $\mathcal{V}_{a,b}^{\mathrm{ell}}$ (`[OPEN]`):** Theorem IV.1 established the exact single-loop jump integrals and uniformizer residues at individual branch points $q_k$, and Theorem IV.2 computed the exterior Cauchy moments around the Legendre circle $\mathcal{C}_\Lambda$. Compute the exact homology periods $\oint_{\gamma} A_{1,q}(a,b)\,dq$ over non-trivial closed $1$-cycles $\gamma \in H_1(\mathcal{R}_{a,b}, \mathbb{Z})$ connecting pairs of conjugate branch points $(q_k, \overline{q_k})$, and determine whether the elliptic jump distribution along $\mathcal{C}_\Lambda$ admits an explicit Stieltjes/Cauchy density representation of $A_\alpha^{\mathrm{ell}}(a,b)$ outside $\mathcal{C}_\Lambda$.
