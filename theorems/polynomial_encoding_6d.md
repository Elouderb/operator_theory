# Encoding Polynomials Inside $a[r]b$ via the 6D $(s, u, q, r, a, b)$ Geometry and Hypercomplex / Operator / Jet Number Systems

> *Companion files:* [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md), [`hypercomplex_rank.md`](file:///D:/Math/operator_theory/theorems/hypercomplex_rank.md), [`weyl_operator_rank.md`](file:///D:/Math/operator_theory/theorems/weyl_operator_rank.md), [`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md), [`sqr_geometry_integration.md`](file:///D:/Math/operator_theory/theorems/sqr_geometry_integration.md), and [`pi_elliptic_transcendence_frontier.md`](file:///D:/Math/operator_theory/theorems/pi_elliptic_transcendence_frontier.md).  
> *Verification script:* [`verify_polynomial_encoding_6d.py`](file:///D:/Math/operator_theory/scratch/verify_polynomial_encoding_6d.py) (exact `SymPy` symbolic identities + 45-digit `mpmath`, all assertions passed in $6.81\,\mathrm{s}$ at $\le 4$ CPU threads).

**Date:** 2026-12-12  
**Status:** Complete algebraic, analytic, hypercomplex, operator-theoretic, and elliptic resolution of polynomial encoding inside continuous hyperoperations $a[r]b$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document (using only elementary analysis, algebra, or explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof relies on an exact symbolic `SymPy` computation verified in [`verify_polynomial_encoding_6d.py`](file:///D:/Math/operator_theory/scratch/verify_polynomial_encoding_6d.py). |
| **`[CITED]`** | Standard classical theorem (Ax 1971/1972, Kirby 2009, Bertrand 2009, Krein–Nudelman 1977, Gordon–Motzkin 1965, Ritt 1923, Abel 1826). |
| **`[NUMERICAL]`** | High-precision `mpmath` verification (45 dps; errors $10^{-47}$–$10^{-40}$). |
| **`[NULL]`** | Proved obstruction, codimension defect, or sharpness boundary blocking a naive encoding. |
| **`[OPEN]`** | Open mathematical problem identified by this investigation. |

---

## Executive Summary & Theorem Index

Why was encoding arbitrary polynomials $P(x) = \sum_{k=0}^d c_k x^k$ directly inside scalar Construction A ($s = 1$) a persistent sticking point? **Part I** proves this obstruction completely: at $s = 1$, every nontrivial scalar evaluation of $A_{1,q}$ and $M_{1,q}$ is unconditionally **transcendental** over $\mathbb{C}(x)$, and across the entire rational $(s, q)$ surface ($q \in (0, 1)$), **$s = -1$ is the unique interior slice** where Strip 1 and all integer Strip 2 operations are polynomials in $x$ (with two subtle boundary-zero gauge edge cases discovered and classified: odd-only hyperbolic Chebyshev polynomials at $s = -2$, and trivial linear collapse at $s = 0$).

**Part II** then proves **four exact, constructive universal encoding theorems** showing how combining the 6D $s$-axis with richer number systems—Hermitian/nilpotent matrices, complex/quaternionic/octonionic algebras, truncated jet algebras $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$, and the Construction A $\Psi^{(m)}_{1,q}$-potential tower—encodes **EVERY** degree-$d$ polynomial $P(x)$ without approximation. **Part III** extends the analysis to the full 6D elliptic space $E_\tau$, proving the exact elliptic division / Chebyshev collapse at $q = 0$, the exact **if-and-only-if** functional transcendence criterion for $q \in (0, 1)$ (including the unexpected discovery of an explicit Abel/Chebyshev **pseudo-elliptic** algebraic exception on $E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$ at $q = \frac{1}{2}$!), and the exact **Rosenlicht algebraic recovery** on $J_{\tau, p}$.

| Section & Label | Headline Result | Provenance |
|---|---|---|
| **I · Thm. I.1** | **Complete Scalar Polynomial Rigidity on $(s, q)$:** At $s = 1$, $A_{1,q}(a,x)$, $M_{1,q}(a,x)$, $M_{1,q}(x,b)$, $M_{1,q}(x,x)$ are NEVER algebraic over $\mathbb{C}(x)$. Across all $(s, q) \in \mathbb{R} \times (0, 1)$: $s = -1$ is strictly unique for Strip 1 (all gauges) and for Strip 2 ($n \ge 2$) in every $+ \to \times$ / Box–Cox gauge; in boundary-zero gauge, $s = -2$ admits **odd-only hyperbolic Chebyshev polynomials** $M_{-2,q}^{(0)}(x, 2k+1)$ and $s = 0$ collapses to linear $b^{1/(1-q)}x$; $s = 0, q = 1 - \frac{1}{m}$ is polynomial only in $t = x^{1/m}$. | `[PROVED]` + `[NULL]` |
| **II · Thm. II.1** | **Encoding 1 — Matrix-Rank, Hausdorff Moment Cone & Zero-Weight Nilpotent Encodings:** Exposes the exact codimension-1 Box–Cox obstruction $P'(1) = dP(1)$ and resolves it in 3 exact ways (shifted-power $B_{d,Q}$, matrix-exponent $D = \operatorname{diag}(d,\dots,d,0)$, canonical gauge $M_{-1,Q}^{\mathrm{can}}$). Proves the exact truncated Hausdorff Hankel PSD cone for $\mu_P \ge 0$ (strictly finer than Bernstein differences at $d \ge 2$). Constructs a **zero-weight $d \times d$ nilpotent rank matrix $Q_P$** with commuting $A(x)$ giving $[M_{-1,Q_P}^{\mathrm{zero}}(A(x), d)]_{1,d} = P(x)$, plus a scalar-rank $(d+1)\times(d+1)$ Toeplitz encoding. | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. II.2** | **Encoding 2 — $\mathbb{C}$, $\mathbb{H}$, $\mathbb{O}$ Root-Factorization Strip-1 Folds:** Every $P \in \mathbb{C}[x]$ is an exact $d$-fold associative $A_{-1,q}^{\mathrm{zero}}$-fold; every irreducible real quadratic is a single binary fold over an entire **$S^2$-sphere** of conjugate quaternionic roots $r_{\mathbf{n}}$; ordered $\mathbb{H}$-folds encode Gordon–Motzkin quaternionic polynomials (commutator defect $q[r_1, r_2]$); $\mathbb{O}$-folds exhibit exact parenthesization defect $-q^2[r_1, r_2, r_3]$ (real $x$) and $q^2([x, r_2-r_1, r_3-r_1] - [r_1, r_2, r_3])$ (octonionic $x$, linear by alternativity). | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **II · Thm. II.3** | **Encoding 3 — Truncated Jet Algebras $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$ Across ALL 6D:** For EVERY $(s, q, \tau)$, $\Phi_{s,q;\tau}^{\mathbb{J}_d}$ is an exact polynomial-ring diffeomorphism ($\det = (\Phi'(a_0))^{d+1} > 0$), deforming polynomial addition ($q=0$) into truncated Cauchy convolution $P\cdot R \bmod \varepsilon^{d+1}$ ($q=1$). **Jet-Rank Surjectivity:** Off $\mathcal{L}_1$, $Q(\varepsilon) \mapsto A_Q^{\mathbb{J}_d}(a,b)$ is a global bijection with **1-line closed-form quotient** $Q_P = (a+b-P)/(u(P)-u(a)-u(b))$ at $s=1$ (universal base $(a,b) = (\frac{1}{2}, c_0)$, $q_0 = \frac{1}{1+2\ln 2}$ for every $c_0 > 0$). | `[PROVED]` + `[NUMERICAL]` (45 dps) |
| **II · Thm. II.4** | **Encoding 4 — Construction A $\Psi^{(m)}_{1,q}(y)$ Polynomial Basis & Stirling Inverse Matrix:** Proves the exact harmonic-binomial closed form $\alpha_{m,k} = \frac{1}{k!}\sum_{j=1}^k (-1)^{j-1}\binom{k}{j} j^{-(m-k+1)}$ for $\Psi^{(m)}_{1,q}(y) = \Phi_q(a)^m I_b^m[M_q(a,\cdot)] + \text{const}$, and proves that the exact monomial-to-$\Psi$ inverse matrix is governed by **unsigned Stirling numbers of the first kind**: $y^n = \frac{n}{(1-q)^{n-1}}\sum_{m=0}^{n-1}(-1)^{n-1-m}|s(n, n-m)|q^{n-1-m}\Psi^{(m)}_{1,q}(y)$ (explicitly tabulated for $d \le 5$, verified for $d \le 6$). | `[PROVED]` + `[PROVED (computer-assisted)]` |
| **III · Thm. III.1** | **Elliptic Division Polynomials ($q = 0$) & Nodal Chebyshev Collapse:** At $q = 0$, $M_{s,0}^{\mathrm{ell}}(u, n) = nu$ pushes forward to $\wp(nu) = x - \frac{\psi_{n-1}\psi_{n+1}}{\psi_n^2}$; in the trigonometric nodal limit, $X = 1 - \frac{2a}{\wp + a/3}$ collapses $\wp(nu)$ identically to Chebyshev $T_n(X)$ with $1 - T_n(X) = (1-X)U_{n-1}(\sqrt{(1+X)/2})^2$. | `[PROVED]` + `[NUMERICAL]` (40+ dps) |
| **III · Thm. III.2** | **Elliptic $q \in (0, 1)$ Transcendence Obstruction & Abel/Chebyshev Pseudo-Elliptic Exception:** For $s = 1$, $\wp(M_{1,q;\tau}^{\mathrm{ell}}(u, n))$ is ALWAYS transcendental over $\mathbb{C}(\wp(u))$ ($\operatorname{trdeg} = 5$). For $s = -1$, $\wp(M_{-1,q;\tau}^{\mathrm{ell}}(u, n))$ is algebraic over $\mathbb{C}(\wp(u))$ **if and only if** $\omega_{-1,q;\tau}$ is pseudo-elliptic ($p$ torsion and $\widetilde{A} = 0$), explicitly witnessed by $E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$ at $q = \frac{1}{2}$ (where $\Phi_{-1,1/2}(u) = \frac{2}{\sqrt{3}}\arctan\frac{2(3\wp+2)}{\sqrt{3}\wp'}$ and $\wp(M(u,2))$ satisfies an irreducible cubic over $\mathbb{Q}(\wp(u))$!). | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **III · Thm. III.3** | **Exact Rosenlicht Algebraic Quotient Recovery on $J_{\tau, p}$:** Keeping both $P = (x,y) \in E_\tau$ and the $\mathbb{G}_m$-fiber coordinate $w = e^\xi F_p(u)^{-1}$, group addition uses the exact rational 2-cocycle $R_p(P_1, P_2) = \frac{y_p + y_1 + \lambda(x_p - x_1)}{-y_p + y_1 + \lambda(x_p - x_1)}$ and $n \cdot_{J_{\tau,p}}(P, w) = ([n]P, w^n \mathcal{R}_{p,n}(x,y))$ is **purely rational** in $(x, y, w)$. | `[PROVED]` + `[NUMERICAL]` (45 dps) |

---

## Standing Notation and Gauges

On the rational $(s, q)$ generator surface ([`sqr_geometry_integration.md`](file:///D:/Math/operator_theory/theorems/sqr_geometry_integration.md)), for $s \in \mathbb{R}$, $q \in (0, 1)$, and $x > 0$:
$$\Phi'_{s,q}(x) := \begin{cases} \bigl((1 - q) + q x^{-s}\bigr)^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0, \end{cases} \qquad \Phi_{s,q}(x) := \int_1^x \Phi'_{s,q}(t)\,dt + C(s, q),$$
with four standard additive gauges (plus the $x \mapsto x + 1$ zero-centered shift at $s = -1$):
- **Canonical $+ \to \times$ gauge:** $C = 1 - q$ ($\Phi_{s,0}^{\mathrm{can}}(x) = x$, $\Phi_{s,1}^{\mathrm{can}}(x) = \ln x$; coincides with Construction A $\Phi_q(x) = (1-q)x + q\ln x$ at $s = 1$).
- **Box–Cox / identity-$1$ gauge:** $C = 0$ ($\Phi_{s,q}^{\mathrm{BC}}(1) = 0$; at $s = -1$, $\Phi_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln((1-q) + qx)$).
- **Zero-centered $s = -1$ gauge ($y = x - 1$):** $\Phi_{-1,q}^{\mathrm{zero}}(y) := \Phi_{-1,q}^{\mathrm{BC}}(1 + y) = \frac{1}{q}\ln(1 + qy)$, inducing
  $$A_{-1,q}^{\mathrm{zero}}(u, v) := u \oplus_q v := u + v + q u v, \qquad M_{-1,q}^{\mathrm{zero}}(u, n) := \frac{(1 + q u)^n - 1}{q} = \sum_{k=1}^n \binom{n}{k} q^{k-1} u^k.$$
- **Boundary-zero gauge ($s \le 0$):** $\Phi_{s,q}^{(0)}(x) := \int_0^x \Phi'_{s,q}(t)\,dt$ (neutral element $e_{s,q}^{(0)} = 0$).

Transported operations are $A_{s,q}(a, b) := \Phi_{s,q}^{-1}(\Phi_{s,q}(a) + \Phi_{s,q}(b))$ (Strip 1, $r = 1+q$) and $M_{s,q}(a, b) := \Phi_{s,q}^{-1}(b\,\Phi_{s,q}(a))$ (Strip 2, $r = 2+q$).

---

## Part I — Exact Scalar Polynomial Rigidity Across the $(s, q)$ Surface

**Theorem I.1 (Complete scalar polynomial & algebraicity classification on the $(s, q)$ surface; `[PROVED]` + `[NULL]`).**
*Fix $q \in (0, 1)$ and an additive gauge $\Phi_{s,q}(x) = \int_1^x \Phi'_{s,q}(t)\,dt + C$ ($C \in \mathbb{R}$), with neutral element $e_{s,q}$ (solving $\Phi_{s,q}(e_{s,q}) = 0$ when it exists).*

1. **(Construction A $s = 1$ unconditional non-algebraicity):** *For **every** $q \in (0, 1)$ and **every** additive gauge $C \in \mathbb{R}$, none of the four scalar maps*
   - *$x \mapsto A_{1,q}(a, x)$ (for any fixed $a > 0$ with $a \neq e_{1,q}$, i.e., $\Phi_{1,q}(a) \neq 0$),*
   - *$x \mapsto M_{1,q}(a, x)$ (for any fixed $a > 0$ with $a \neq e_{1,q}$),*
   - *$x \mapsto M_{1,q}(x, b)$ (for any fixed $b \in \mathbb{R} \setminus \{0, 1\}$),*
   - *$x \mapsto M_{1,q}(x, x)$ (diagonal Strip 2),*
   *is a polynomial in $x$; in fact, **every one of them is transcendental over $\mathbb{C}(x)$** (never algebraic)!*
   *(The excluded cases $a = e_{1,q}$ and $b \in \{0, 1\}$ are trivial constants or the identity map $x$.)*

2. **(Strip 1 polynomial uniqueness across all $(s, q) \in \mathbb{R} \times (0, 1)$ and all gauges):** *For fixed $a > 0$ with $\Phi_{s,q}(a) \neq 0$, the Strip-1 map $x \mapsto A_{s,q}(a, x)$ is a polynomial in $x$ on a nonempty open interval $I \subset (0, \infty)$ **if and only if $s = -1$** (in which case it is affine in $x$ for every $C \in \mathbb{R}$: $A_{-1,q}(a, x) = \frac{e^{qC}((1-q)+qa)((1-q)+qx) - (1-q)}{q}$).*

3. **(Strip 2 integer-exponent polynomial classification across all $(s, q) \in \mathbb{R} \times (0, 1)$ and all gauges):** *For integer $n \in \mathbb{Z}_{\ge 2}$, the Strip-2 map $x \mapsto M_{s,q}(x, n)$ is a polynomial in $x$ on a nonempty open interval $I \subset (0, \infty)$ **if and only if** one of the following three exhaustive cases holds:*
   - *(a) **$s = -1$, ANY gauge $C \in \mathbb{R}$ and ANY $n \in \mathbb{Z}_{\ge 1}$** (the **unique** interior slice working in canonical/Box–Cox/degeneracy gauges and for all $n$):*
     $$M_{-1,q}(x, n) = \frac{e^{(n-1)qC}\bigl((1-q) + qx\bigr)^n - (1-q)}{q} \qquad (\deg = n). \tag{1.1}$$
   - *(b) **$s = -2$, boundary-zero gauge ONLY ($e_{-2,q}^{(0)} = 0$), and ODD $n = 2k + 1$ ONLY** (hyperbolic Chebyshev polynomials):*
     $$M_{-2,q}^{(0)}(x, 2k+1) = \sqrt{\frac{1-q}{q}}\,\sinh\!\left((2k+1)\operatorname{arsinh}\!\left(\sqrt{\frac{q}{1-q}}\,x\right)\right) \qquad \left(n=3:\; 3x + \frac{4q}{1-q}x^3;\quad n=5:\; 5x + \frac{20q}{1-q}x^3 + \frac{16q^2}{(1-q)^2}x^5\right), \tag{1.2}$$
     *which fails to be polynomial for ALL even $n$, for ALL nonzero gauges $C \neq 0$, and for ALL Strip-1 maps.*
   - *(c) **$s = 0$, boundary-zero gauge ONLY ($e_{0,q}^{(0)} = 0$):** trivial degree-$1$ homogeneous collapse $M_{0,q}^{(0)}(x, b) = b^{1/(1-q)}x$ (`[NULL]` for degree $\ge 2$ encoding).*
   - *(Remark on $s = 0$ radical reparametrization): In Box–Cox/canonical gauges at $s = 0$ and $q = 1 - \frac{1}{m}$ ($m \in \mathbb{Z}_{\ge 2}$), $M_{0, 1-1/m}^{\mathrm{BC}}(t^m, n) = (nt - (n-1))^m$ is a polynomial of fixed degree $m$ in the **radical coordinate** $t = x^{1/m}$, never in $x$ itself.*

*Proof.*
**(1) Construction A ($s = 1$) transcendence:** Write $\alpha := (1-q)/q > 0$.
- *Map $y(x) = A_{1,q}(a, x)$ ($c := \Phi_{1,q}(a)/q \neq 0$):* The defining identity $\alpha(y - x) + \ln(y/x) = c$ exponentiates to $e^{\alpha(y - x)} = e^c x / y$. If $y(x)$ were algebraic over $\mathbb{C}(x)$, then both $u(x) := \alpha(y(x) - x)$ and $e^{u(x)} = e^c x / y(x)$ would be algebraic over $\mathbb{C}(x)$. Because $e^t$ has an essential singularity at $\infty$ whereas algebraic functions have finite-order poles, $e^t$ is transcendental over $\mathbb{C}(t)$ (equivalently by Ax 1971 `[CITED]`), forcing $u(x) \equiv k$ (constant). Then $y(x) = x + k/\alpha$, so $e^c x / (x + k/\alpha) \equiv e^k$ forces $k = 0$ and hence $c = 0$, contradicting $a \neq e_{1,q}$.
- *Map $y(x) = M_{1,q}(a, x)$ ($c = \Phi_{1,q}(a)/q \neq 0$):* Exponentiating $\alpha y + \ln y = cx - C/q$ gives $e^{\alpha y - cx} = e^{-C/q}/y$. Algebraicity of $y$ would make both $u(x) := \alpha y - cx$ and $e^{u(x)}$ algebraic over $\mathbb{C}(x)$, forcing $u(x) \equiv k$ and $y(x) = (cx + k)/\alpha$ non-constant, contradicting $e^{-C/q}/y(x) \equiv e^k$.
- *Map $y(x) = M_{1,q}(x, b)$ ($b \in \mathbb{R} \setminus \{0, 1\}$):* The defining equation is $\alpha y + \ln y = b(\alpha x + \ln x) + (b-1)C/q$.
  - If $b > 0$, $b \neq 1$: as $x \to +\infty$, writing $y(x) = bx + \delta(x)$ yields $\alpha\delta = (b-1)\ln x + O(1)$, so $y(x) - bx \sim \frac{b-1}{\alpha}\ln x$. Every algebraic function over $\mathbb{C}(x)$ admits a Puiseux series $\sum_{n \ge -N} c_n x^{-n/m}$ at $\infty$ with purely rational exponents and no logarithmic term, contradiction!
  - If $b < 0$: as $x \to +\infty$, $\alpha b x + b\ln x \to -\infty$, forcing $y(x) \sim e^{(b-1)C/q} x^b e^{\alpha b x}$ to decay exponentially, impossible for any nonzero algebraic function.
- *Map $y(x) = M_{1,q}(x, x)$:* As $x \to +\infty$, $\alpha y + \ln y = \alpha x^2 + x\ln x + O(x)$ yields $\frac{y(x) - x^2}{x} = \frac{1}{\alpha}\ln x + O(1)$, incompatible with any Puiseux expansion at $\infty$. (Ax 1971 furthermore implies joint algebraic independence across distinct ranks; cf. [`pi_tower_transcendence.md`](file:///D:/Math/operator_theory/theorems/pi_tower_transcendence.md) Part IV.)

**(2) Strip 1 across all $(s, q)$:** Suppose $y(x) = A_{s,q}(a, x)$ ($\Phi_{s,q}(a) = c \neq 0$) is a polynomial $y(x) = \alpha_d x^d + \dots$ ($d \ge 1, \alpha_d > 0$) on $I$; by analyticity it solves $\Phi'_{s,q}(y(x))\,y'(x) = \Phi'_{s,q}(x)$ for all large $x > 0$.
- *If $s > 0$:* As $x \to +\infty$, $\Phi'_{s,q}(x) \to (1-q)^{1/s}$, so $y'(x) \to 1$, forcing $d = 1$ and $y(x) = x + \beta$ ($\beta \neq 0$). Raising $\Phi'_{s,q}(x+\beta) = \Phi'_{s,q}(x)$ to the $s$-th power gives $(x+\beta)^{-s} = x^{-s}$, forcing $\beta = 0$, contradiction.
- *If $s = 0$:* $y(x) = (x^{1-q} + (1-q)c)^{1/(1-q)} = x + c x^q + O(x^{2q-1})$ as $x \to +\infty$, which contains the non-integer power $x^q$ ($q \in (0, 1)$), impossible for a polynomial.
- *If $s < 0$ ($r := -s > 0$):* As $x \to +\infty$, $\Phi'_{s,q}(x) \sim q^{-1/r} x^{-1}$, so $\Phi'_{s,q}(y) y' \sim d q^{-1/r} x^{-1}$ forces $d = 1$, i.e. $y(x) = \lambda x + \mu$ ($\lambda > 0$). Raising $\Phi'_{s,q}(\lambda x + \mu)\lambda = \Phi'_{s,q}(x)$ to the $(-r)$-th power gives $\lambda^{-r}((1-q) + q(\lambda x + \mu)^r) = (1-q) + q x^r$. Differentiating in $x$ yields $(\lambda x + \mu)^{r-1} = \lambda^{r-1} x^{r-1}$. If $r \neq 1$ ($s \neq -1$), this forces $\mu = 0$ and then $\lambda^{-r} = 1 \implies \lambda = 1 \implies y(x) \equiv x \implies c = 0$, contradiction. Only $r = 1$ ($s = -1$) survives.

**(3) Strip 2 across all $(s, q)$:** Suppose $y(x) = M_{s,q}(x, n) = \alpha_d x^d + \dots$ ($d \ge 1, \alpha_d > 0, n \ge 2$) solves $\Phi'_{s,q}(y(x))\,y'(x) = n\,\Phi'_{s,q}(x)$.
- *If $s > 0$:* Letting $x \to +\infty$ gives $y'(x) \to n \implies y(x) = nx + \beta$; raising $\Phi'_{s,q}(nx+\beta)\cdot n = n\Phi'_{s,q}(x)$ to the $s$-th power forces $nx + \beta = x \implies n = 1$, contradiction.
- *If $s = 0$:* $y(x) = (n x^{1-q} + \gamma)^{1/(1-q)}$ with $\gamma := (n-1)((1-q)C - 1)$. If $\gamma = 0$ (boundary-zero gauge $C = \frac{1}{1-q}$), $y(x) = n^{1/(1-q)} x$ (case (c)). If $\gamma \neq 0$ (canonical, Box–Cox, or any $e_{0,q} > 0$ gauge), $y(x) = n^{1/(1-q)} x + \frac{n^{q/(1-q)}\gamma}{1-q} x^q + \dots$ has non-integer exponent $q \in (0, 1)$, never polynomial in $x$.
- *If $s < 0$ ($r := -s > 0$):* Asymptotics as $x \to +\infty$ give $d q^{-1/r} x^{-1} = n q^{-1/r} x^{-1} \implies d = n$. Raising to the $(-r)$-th power gives
  $$(1 - q) + q\,y(x)^r = n^{-r}\bigl((1 - q) + q x^r\bigr)\,y'(x)^r. \tag{1.3}$$
  Put $\lambda := \frac{1-q}{q} > 0$, $u(x) := \frac{y(x)}{\alpha_n x^n} = 1 + O(x^{-1})$, $v(x) := \frac{y'(x)}{n\alpha_n x^{n-1}} = 1 + O(x^{-1})$; dividing (1.3) by $q\alpha_n^r x^{nr}$ yields
  $$u(x)^r - v(x)^r = \lambda\,x^{-r}\,v(x)^r - \frac{\lambda}{\alpha_n^r}\,x^{-nr}.$$
  - *If $r \notin \mathbb{Z}_{>0}$:* The LHS is a pure integer-power series in $x^{-1}$ near $\infty$, whereas on the RHS the leading non-integer-power term $\lambda x^{-r}$ has nonzero coefficient $\lambda > 0$ and strictly larger exponent than $-nr$ (since $n \ge 2$), contradiction!
  - *If $r \in \mathbb{Z}_{\ge 2}$:* Equation (1.3) is a polynomial identity in $\mathbb{C}[x]$. Since $\deg y' = n - 1 \ge 1$, pick any complex root $x_0 \in \mathbb{C}$ of $y'(x_0) = 0$ of multiplicity $m \ge 1$. At $x_0$, the RHS vanishes to order $\ge r m$, forcing $y(x_0)^r = -\lambda \neq 0$, hence $y(x_0) \neq 0$. Differentiating $(1-q) + q y(x)^r$ gives $qr y(x)^{r-1} y'(x)$, so the LHS vanishes at $x_0$ to **exact** order $m + 1$. Thus $m + 1 \ge r m$, i.e. $(r - 1)m \le 1$, which is **impossible for every $r \ge 3$**!
  - *Remaining case $r = 2$ ($s = -2$):* Explicit integration gives $\Phi_{-2,q}(x) = \frac{1}{\sqrt{q}}\operatorname{arsinh}(\sqrt{\frac{q}{1-q}} x) + C$. Putting $t := \sqrt{\frac{q}{1-q}} x$ and $\delta := \sqrt{q}(n-1)C \in \mathbb{R}$, we have
    $$\sqrt{\frac{q}{1-q}}\,M_{-2,q}(x, n) = \sinh(n\operatorname{arsinh} t)\cosh\delta + \cosh(n\operatorname{arsinh} t)\sinh\delta.$$
    For odd $n$, $\sinh(n\operatorname{arsinh} t)$ is an odd polynomial of degree $n$ while $\cosh(n\operatorname{arsinh} t) = \sqrt{1+t^2}\,Q_{n-1}(t)$ with nonzero polynomial $Q_{n-1}$, so the sum is polynomial iff $\sinh\delta = 0 \iff C = 0$ (case (b)). For even $n$, $\cosh(n\operatorname{arsinh} t)$ is a polynomial while $\sinh(n\operatorname{arsinh} t) = \sqrt{1+t^2}\,R_{n-1}(t)$ ($R_{n-1} \not\equiv 0$); since $\cosh\delta \ge 1$ for all $C \in \mathbb{R}$, the irrational factor never vanishes! Finally, $r = 1$ ($s = -1$) gives (1.1) for all $C \in \mathbb{R}$ and $n \ge 1$. $\blacksquare$

*(Symbolically verified in `verify_polynomial_encoding_6d.py` Part I.)*

---

## Part II — Four Exact Universal Polynomial Encodings via $s = -1$ and Richer Number Systems

Theorem I.1 explains why scalar Construction A never yields polynomials and singles out $s = -1$ as the algebraic gateway. We now prove **four distinct, exact universal encodings** of arbitrary degree-$d$ polynomials $P(x) = \sum_{k=0}^d c_k x^k \in \mathbb{R}[x]$ (or $\mathbb{C}[x]$).

### 2.1 Encoding 1 — Single Matrix-Rank Evaluation, Hausdorff Moment Cone & Zero-Weight Nilpotent Encodings

First, we expose and resolve an essential **codimension-1 gauge subtlety** of Box–Cox $s = -1$ Strip 2.

**Theorem II.1 (Matrix-rank polynomial encodings, Hausdorff positive cone, and zero-weight nilpotent encodings; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Let $P(x) = \sum_{k=0}^d c_k x^k = \sum_{k=0}^d a_k (x - 1)^k \in \mathbb{R}_{\le d}[x]$ ($d \ge 1$).*

1. *(Exact Box–Cox codimension-1 obstruction — `[NULL]` boundary):* For fixed scalar exponent $d$, every Box–Cox function $M_{-1, q}^{\mathrm{BC}}(x, d) = 1 + \sum_{k=1}^d \binom{d}{k} q^{k-1} (x - 1)^k$ satisfies $M_{-1,q}^{\mathrm{BC}}(1, d) = 1$ and $\partial_x M_{-1,q}^{\mathrm{BC}}(1, d) = d$ **independently of $q$**. Consequently, $\operatorname{span}_{\mathbb{R}}\{M_{-1,q}^{\mathrm{BC}}(x, d) : q \in \mathbb{R}\} = \{P \in \mathbb{R}_{\le d}[x] : P'(1) = d\,P(1)\}$ has dimension $d$ (codimension $1$ in $\mathbb{R}_{\le d}[x]$).

2. *(Three exact universal diagonal-rank encodings for ALL $P \in \mathbb{R}_{\le d}[x]$ — `[PROVED]` + exact `SymPy`):*
   - **(2a) Shifted-power / $Q$-weighted Box–Cox trace (scalar $d$, arbitrary $d + 1$ distinct ranks $q_0, \dots, q_d \in \mathbb{R}$):** Set $Q := \operatorname{diag}(q_0, \dots, q_d) \in \mathrm{Herm}_{d+1}$ and $B_{d, Q}(x) := (I - Q) + Q\,M_{-1, Q}^{\mathrm{BC}}(x I_{d+1}, d) = \operatorname{diag}\!\bigl(((1-q_j) + q_j x)^d\bigr)_{j=0}^d$. The expansion matrix in $\{(x-1)^k\}_{k=0}^d$ is $\operatorname{diag}\!\bigl(\binom{d}{0}, \dots, \binom{d}{d}\bigr)\,V(q_0, \dots, q_d)$ with exact nonzero Vandermonde determinant
     $$\det = \left(\prod_{k=0}^d \binom{d}{k}\right) \prod_{0 \le i < j \le d} (q_j - q_i) \neq 0. \tag{2.1}$$
     Hence there exists a **unique** weight matrix $W_P = \operatorname{diag}(w_0, \dots, w_d)$ (given explicitly by $w_j = \sum_{k=0}^d \frac{a_k}{\binom{d}{k}} \ell_{j, k}$, where $\ell_j(t) = \prod_{i \neq j}\frac{t - q_i}{q_j - q_i} = \sum_{k=0}^d \ell_{j,k} t^k$ is the $j$-th Lagrange basis polynomial!) such that
     $$P(x) = \operatorname{Tr}\!\Bigl(W_P \cdot \bigl((I - Q) + Q\,M_{-1, Q}^{\mathrm{BC}}(x I_{d+1},\; d)\bigr)\Bigr) = \operatorname{Tr}\!\bigl(\widetilde{W}_P\,M_{-1, Q}^{\mathrm{BC}}(x I_{d+1}, d)\bigr) + c_P \qquad (\forall x \in \mathbb{R}), \tag{2.2}$$
     with $\widetilde{W}_P = W_P Q$ and $c_P = \operatorname{Tr}(W_P(I - Q))$.
   - **(2b) Pure Box–Cox trace with zero shift (matrix exponent $D = \operatorname{diag}(d, \dots, d, 0)$, $d$ distinct ranks $q_1, \dots, q_d$ + any $q_0$):** Since $M_{-1, q_0}^{\mathrm{BC}}(x, 0) \equiv 1$, there exists a **unique** $W_P = \operatorname{diag}(w_1, \dots, w_d, w_0)$ (with $w_j$ solving $\sum_{j=1}^d q_j^{k-1} w_j = a_k/\binom{d}{k}$ for $1 \le k \le d$, and $w_0 = a_0 - \sum_{j=1}^d w_j$) such that
     $$P(x) = \operatorname{Tr}\!\Bigl(W_P \cdot M_{-1, Q}^{\mathrm{BC}}(x I_{d+1},\; D)\Bigr) \qquad (\forall x \in \mathbb{R}). \tag{2.3}$$
     *(And for zero-constant polynomials $P(0) = 0$, zero-centered $M_{-1, Q}^{\mathrm{zero}}(x I_d, d)$ achieves $P(x) = \operatorname{Tr}(W_P \cdot M_{-1, Q}^{\mathrm{zero}}(x I_d, d))$ with scalar $d$ and $d \times d$ matrices!)*
   - **(2c) Canonical $s = -1$ gauge (scalar $d$, zero shift):** Because $M_{-1, q}^{\mathrm{can}}(1, d) = 1 + \frac{e^{(d-1)q(1-q)} - 1}{q}$ varies nontrivially with $q$ relative to $\partial_x M_{-1, q}^{\mathrm{can}}(1, d) = d\,e^{(d-1)q(1-q)}$, the $(d+1)$ functions $\{M_{-1, q_j}^{\mathrm{can}}(x, d)\}_{j=0}^d$ span **all** of $\mathbb{R}_{\le d}[x]$ for generic distinct ranks $q_0, \dots, q_d$ (no matrix exponent $D$ or shift needed).

3. *(Signed & positive rank-mixture characterization — Truncated Hausdorff Moment Bridge; `[PROVED]` + `[CITED]` Krein–Nudelman 1977):*
   - Every $P(x) = \sum_{k=0}^d a_k (x-1)^k \in \mathbb{R}_{\le d}[x]$ admits a signed Borel measure $\mu_P$ on $[0, 1]$ with $P(x) = \int_0^1 \bigl((1-q) + qx\bigr)^d\,d\mu_P(q)$ (e.g., $\mu_P = \sum_{j=0}^d w_j \delta_{q_j}$ from (2.2)).
   - Put $m_k := \frac{a_k}{\binom{d}{k}} = \frac{P^{(k)}(1)}{d(d-1)\cdots(d-k+1)}$ ($0 \le k \le d$). A **positive** measure $\mu_P \ge 0$ on $[0, 1]$ exists **if and only if** $(m_0, \dots, m_d)$ satisfies the **truncated Hausdorff Hankel PSD criterion**:
     - For even $d = 2r$: $H_0 := (m_{i+j})_{0 \le i,j \le r} \succeq 0$ and $H_1 := (m_{i+j+1} - m_{i+j+2})_{0 \le i,j \le r-1} \succeq 0$;
     - For odd $d = 2r + 1$: $H_+ := (m_{i+j+1})_{0 \le i,j \le r} \succeq 0$ and $H_- := (m_{i+j} - m_{i+j+1})_{0 \le i,j \le r} \succeq 0$.
   - *Sharp separation from Bernstein differences (`[NULL]` trap avoided):* Every positive rank mixture necessarily satisfies the Bernstein complete-monotonicity inequalities $b_k := \sum_{j=0}^{d-k} (-1)^j \binom{d-k}{j} m_{k+j} = \int_0^1 q^k(1-q)^{d-k}\,d\mu_P(q) \ge 0$ ($0 \le k \le d$), **but for $d \ge 2$ the Bernstein-difference cone is strictly larger** than the positive rank-mixture cone (witness at $d = 2$: $(m_0, m_1, m_2) = (2, 1, 0)$ has $b_0 = 0, b_1 = 1, b_2 = 0 \ge 0$, yet $\det H_0 = m_0 m_2 - m_1^2 = -1 < 0$, so no $\mu_P \ge 0$ exists).

4. *(Single matrix operation WITHOUT external weight matrix $W_P$ — Zero-Weight Nilpotent Rank Matrix $Q_P$ & Scalar-Rank Toeplitz Encoding; `[PROVED]` + exact `SymPy`):*
   - **(4a) Single $d \times d$ nilpotent matrix-rank evaluation ($d \ge 2$, ZERO weights, ZERO shift, exact commutation $[Q_P, A(x)] = 0$):** Define the strictly upper-triangular nilpotent rank matrix $Q_P \in M_d(\mathbb{R})$ ($Q_P^d = 0$) and commuting input matrix $A_P(x) \in M_d(\mathbb{R})$ by
     $$Q_P := \begin{pmatrix} 0 & b_1 & b_2 & \cdots & b_{d-1} \\ 0 & 0 & 1 & \cdots & 0 \\ \vdots & & \ddots & \ddots & \vdots \\ 0 & & & 0 & 1 \\ 0 & 0 & 0 & \cdots & 0 \end{pmatrix}, \qquad b_{d-m} := \frac{c_{m+1}}{\binom{d}{m+1}} \;\; (1 \le m \le d-1), \qquad A_P(x) := x I_d + \frac{c_0 + c_1 x}{d}\,E_{1, d}. \tag{2.4}$$
     Defining $M_{-1, Q}^{\mathrm{zero}}(A, d) := \sum_{k=1}^d \binom{d}{k} Q^{k-1} A^k$ (the unique entire analytic continuation of $Q^{-1}((I + QA)^d - I)$ to all commuting pairs in $M_d(\mathbb{C})$), we have $[Q_P, A_P(x)] = 0$ identically and
     $$\Bigl[M_{-1, Q_P}^{\mathrm{zero}}\bigl(A_P(x),\; d\bigr)\Bigr]_{1,\, d} = \sum_{k=0}^d c_k x^k = P(x) \qquad (\forall x \in \mathbb{R})! \tag{2.5}$$
   - **(4b) Scalar-rank $(d+1) \times (d+1)$ Toeplitz-nilpotent encoding (pure scalar $q \in \mathbb{C}^\times$, ZERO matrix rank, ZERO weights):** With the $(d+1)\times(d+1)$ shift nilpotent $N$ ($N_{i, i+1} = 1$, $N^{d+1} = 0$) and upper-triangular Toeplitz matrix $C_P := \frac{c_d - q^{d-1}}{q^d} I_{d+1} + \sum_{k=0}^{d-1} \frac{c_k}{\binom{d}{k} q^k}\,N^{d-k}$,
     $$\Bigl[A_{-1, q}^{\mathrm{zero}}\!\Bigl(C_P,\; M_{-1, q}^{\mathrm{zero}}(x N,\; d)\Bigr)\Bigr]_{1,\, d+1} = \sum_{k=0}^d c_k x^k = P(x) \qquad (\forall x \in \mathbb{R},\; \forall q \in \mathbb{C}^\times)! \tag{2.6}$$

*Proof.*
(1) Expanding $M_{-1,q}^{\mathrm{BC}}(x, d) = 1 + \frac{(1 + q(x-1))^d - 1}{q} = 1 + d(x-1) + \sum_{k=2}^d \binom{d}{k} q^{k-1}(x-1)^k$ shows both $M(1, d) = 1$ and $M'(1, d) = d$ are $q$-independent, so every linear combination obeys $P'(1) = dP(1)$.

(2) In (2a), $\sum_{j=0}^d w_j (1 + q_j(x-1))^d = \sum_{k=0}^d \binom{d}{k}\bigl(\sum_{j=0}^d w_j q_j^k\bigr)(x-1)^k$, so matching $a_k$ reduces to the Vandermonde linear system $\sum_{j=0}^d q_j^k w_j = a_k / \binom{d}{k}$ ($0 \le k \le d$). Since $\sum_{j=0}^d q_j^k \ell_{j, r} = \delta_{k, r}$ for Lagrange basis polynomials $\ell_j(t) = \sum_r \ell_{j, r} t^r$, the unique inverse is $w_j = \sum_{r=0}^d \frac{a_r}{\binom{d}{r}} \ell_{j, r}$, with determinant (2.1). Part (2b) applies the exact same $d \times d$ Vandermonde system to $k = 1, \dots, d$ and absorbs the constant term via $w_0 = a_0 - \sum_{j=1}^d w_j$. Part (2c) follows because $e^{(d-1)q(1-q)}$ is non-polynomial in $q$ (verified explicitly for $d = 3$ at $q_j = \frac{j+1}{5}$ in `verify_polynomial_encoding_6d.py`, $\det = 0.05270789777 \neq 0$).

(3) Matching coefficients of $(x-1)^k$ in $P(x) = \int_0^1 (1 + q(x-1))^d\,d\mu_P(q)$ is literally $\int_0^1 q^k\,d\mu_P(q) = m_k$ ($0 \le k \le d$), the classical truncated Hausdorff moment problem on $[0, 1]$, whose exact necessary and sufficient solvability condition is positive semidefiniteness of $(H_0, H_1)$ (even $d$) or $(H_+, H_-)$ (odd $d$) (`[CITED]`: Krein–Nudelman 1977, *The Markov Moment Problem and Extremal Problems*, Ch. III). The $d = 2$ counterexample $(m_0, m_1, m_2) = (2, 1, 0)$ has $b_0 = b_2 = 0, b_1 = 1 \ge 0$, yet $\det H_0 = -1 < 0$.

(4) For (4a): because column $1$ and row $d$ of $Q_P$ are identically zero, $Q_P E_{1,d} = E_{1,d} Q_P = 0$, proving $[Q_P, A_P(x)] = 0$. By induction on $m = 1, \dots, d-1$, row $1$ of $Q_P^m$ is $(0, \dots, 0, b_1, \dots, b_{d-m})$, so $(Q_P^m)_{1, d} = b_{d-m}$. Since $E_{1, d}^2 = 0$, $A_P(x)^k = x^k I_d + k x^{k-1}\frac{c_0 + c_1 x}{d} E_{1, d}$. Thus in $\sum_{k=1}^d \binom{d}{k} Q_P^{k-1} A_P(x)^k$: the $k = 1$ term has $(1, d)$-entry $d \cdot \frac{c_0 + c_1 x}{d} = c_0 + c_1 x$, while each $k \ge 2$ term kills $E_{1, d}$ via $Q_P E_{1,d} = 0$ and contributes $\binom{d}{k} (Q_P^{k-1})_{1, d} x^k = \binom{d}{k} b_{d-(k-1)} x^k = c_k x^k$, proving (2.5). For (4b): $I + q A_{-1,q}^{\mathrm{zero}}(C_P, M_{-1,q}^{\mathrm{zero}}(xN, d)) = (I + q C_P)(I + q x N)^d$, whose $N^d$-coefficient is $(1 + q\alpha_0) q^d x^d + \sum_{k=0}^{d-1} q\alpha_{d-k}\binom{d}{k} q^k x^k = q P(x)$; dividing by $q$ proves (2.6). $\blacksquare$

*Exact symbolic witnesses (`verify_polynomial_encoding_6d.py` Part II.1):* Verified symbolically (`simplify(lhs - rhs) == 0`) across all five matrix encodings for $P_3(x) = 2 - 5x + 3x^2 - 7x^3$ at $Q = \operatorname{diag}(\frac{1}{5}, \frac{2}{5}, \frac{3}{5}, \frac{4}{5})$ (weights $w_{P_3} = (\frac{671}{18}, -\frac{673}{6}, \frac{707}{6}, -\frac{899}{18})$) and $P_4(x) = 1 + 4x - 2x^2 + 6x^3 - 3x^4$ at $Q = \operatorname{diag}(\frac{1}{6}, \frac{2}{6}, \frac{3}{6}, \frac{4}{6}, \frac{5}{6})$ (weights $w_{P_4} = (-\frac{145}{4}, \frac{329}{2}, -\frac{525}{2}, \frac{395}{2}, -\frac{229}{4})$).

---

### 2.2 Encoding 2 — Root-Factorization Strip-1 Folds over $\mathbb{C}$, $\mathbb{H}$, and $\mathbb{O}$

Over any unital $\mathbb{R}$-algebra $\mathbb{A} \in \{\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}\}$, the zero-centered $s = -1$ operation $u \oplus_q v := A_{-1, q}^{\mathrm{zero}}(u, v) = u + v + q u v$ ($q \in \mathbb{R}^\times$, or $q \in \mathbb{C}^\times$ over $\mathbb{C}$) satisfies the exact multiplicative homomorphism identity
$$1 + q(u \oplus_q v) = (1 + q u)(1 + q v) \qquad (\forall u, v \in \mathbb{A}). \tag{2.7}$$

**Theorem II.2 (Complex, quaternionic, and octonionic root-factorization encodings; `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]`).**
1. *(Universal complex root-fold encoding over $\mathbb{C}$):* Let $P(x) = c_d \prod_{k=1}^d (x - r_k) \in \mathbb{C}[x]$ ($c_d \neq 0$, roots $r_1, \dots, r_d \in \mathbb{C}$ by the Fundamental Theorem of Algebra). For every $q \in \mathbb{C}^\times$, the associative $d$-fold Strip-1 evaluation satisfies
   $$A_{-1, q}^{\mathrm{zero}}\!\left(x - r_1 - \frac{1}{q},\; \dots,\; x - r_d - \frac{1}{q}\right) = q^{d-1}\prod_{k=1}^d (x - r_k) - \frac{1}{q}, \tag{2.8}$$
   and absorbing $c_d$ via $u_0 := \frac{c_d q^{-d} - 1}{q}$ yields $P(x) = \frac{1}{q} + A_{-1,q}^{\mathrm{zero}}(u_0,\; x - r_1 - q^{-1}, \dots, x - r_d - q^{-1})$.

2. *(Real irreducible quadratics and the $S^2$-sphere of conjugate quaternionic roots over $\mathbb{H}$):* Every irreducible real quadratic $x^2 + p x + c$ ($p^2 < 4c$; $\alpha := -\frac{p}{2}$, $\beta := \frac{1}{2}\sqrt{4c - p^2} > 0$) is encoded by a **single binary operation** $A_{-1, q}^{\mathrm{zero}}$ over $\mathbb{C}$ via $r = \alpha + i\beta, \bar{r} = \alpha - i\beta$, and more generally over the **entire $2$-sphere $S^2 \subset \operatorname{Im}\mathbb{H}$** of conjugate quaternionic pairs $r_{\mathbf{n}} := \alpha + \beta\mathbf{n}$, $\bar{r}_{\mathbf{n}} := \alpha - \beta\mathbf{n}$ ($\mathbf{n} \in S^2$):
   $$A_{-1, q}^{\mathrm{zero}}\!\left(x - r_{\mathbf{n}} - \frac{1}{q},\; x - \bar{r}_{\mathbf{n}} - \frac{1}{q}\right) = q(x^2 + px + c) - \frac{1}{q} \in \mathbb{R}[x] \qquad (\forall \mathbf{n} \in S^2). \tag{2.9}$$
   Consequently, every real polynomial $P \in \mathbb{R}[x]$ is an associative $A_{-1,q}^{\mathrm{zero}}$-fold of real linear terms and conjugate-pair binary operations (with an independent $S^2$-gauge freedom on every irreducible quadratic factor).

3. *(Non-commutative quaternionic Gordon–Motzkin folds):* Over $\mathbb{H}$, $\oplus_q$ is **associative** (hence parenthesization-independent) but **non-commutative**, with exact commutator defect
   $$\bigl(x - r_1 - q^{-1}\bigr) \oplus_q \bigl(x - r_2 - q^{-1}\bigr) - \bigl(x - r_2 - q^{-1}\bigr) \oplus_q \bigl(x - r_1 - q^{-1}\bigr) = q\,[r_1, r_2] \qquad (x \in \mathbb{R}). \tag{2.10}$$
   By the **Gordon–Motzkin Theorem** (1965 `[CITED]`), every monic unilateral polynomial $P(x) = x^d + \sum_{k=0}^{d-1} c_k x^k \in \mathbb{H}[x]$ (with central/real indeterminate $x \in \mathbb{R}$, or under the slice-regular $*$-product) admits an ordered factorization $P(x) = (x - r_1)(x - r_2)\cdots(x - r_d)$ ($r_k \in \mathbb{H}$), hence is encoded identically by the **ordered** $d$-fold quaternionic Strip-1 fold (2.8). *(Epistemic caveat: at a non-real evaluation point $x \in \mathbb{H} \setminus \mathbb{R}$ not commuting with $r_k$, pointwise $(x - r_1)\cdots(x - r_d)$ differs from $\sum c_k x^k$; equality holds identically on $\mathbb{R}$ and in the slice-regular $*$-ring $\mathbb{H}[x]$.)*

4. *(Octonionic non-associativity obstruction and exact alternativity-linearized defect):* Over $\mathbb{O}$, $\oplus_q$ is **neither commutative nor associative**, with exact associator defect
   $$(u \oplus_q v) \oplus_q w - u \oplus_q (v \oplus_q w) = q^2\,[u, v, w] \qquad (\forall u, v, w \in \mathbb{O},\; q \in \mathbb{R}). \tag{2.11}$$
   For a cubic root-fold $u_k = x - r_k - q^{-1}$:
   - For **real $x \in \mathbb{R} = N(\mathbb{O})$**: the parenthesization defect is the **$x$-independent constant** $-q^2[r_1, r_2, r_3]$ (affecting ONLY the $x^0$ coefficient!).
   - For **octonionic $x \in \mathbb{O}$**: by alternativity of $\mathbb{O}$ ($[x, x, \cdot] = 0$), all $x^3$ and $x^2$ terms cancel identically, leaving the **at-most-linear** defect
     $$(u_1 \oplus_q u_2) \oplus_q u_3 - u_1 \oplus_q (u_2 \oplus_q u_3) = q^2\Bigl([x,\, r_2 - r_1,\, r_3 - r_1] - [r_1, r_2, r_3]\Bigr). \tag{2.12}$$

*Proof.*
(1)–(3) By associativity of $\mathbb{C}$ and $\mathbb{H}$, iterating (2.7) with $1 + q(x - r_k - q^{-1}) = q(x - r_k)$ yields $1 + q A_{-1,q}^{\mathrm{zero}}(u_1, \dots, u_d) = q^d (x - r_1)\cdots(x - r_d)$, proving (2.8). For $r_{\mathbf{n}} = \alpha + \beta\mathbf{n}$ ($\mathbf{n}^2 = -1$) and $x \in \mathbb{R}$, $(x - r_{\mathbf{n}})(x - \bar{r}_{\mathbf{n}}) = (x - \alpha)^2 - \beta^2\mathbf{n}^2 = (x - \alpha)^2 + \beta^2 = x^2 + px + c$, proving (2.9). Direct subtraction gives $u_1 \oplus_q u_2 - u_2 \oplus_q u_1 = q[u_1, u_2] = q[r_1, r_2]$ (since $x - q^{-1} \in Z(\mathbb{H})$), proving (2.10).
(4) Direct expansion gives $(u \oplus_q v) \oplus_q w = u + v + w + q(uv + uw + vw) + q^2(uv)w$ and $u \oplus_q (v \oplus_q w) = u + v + w + q(uv + uw + vw) + q^2 u(vw)$, whose difference is (2.11). Since $\mathbb{R} = N(\mathbb{O})$, $q^{-1}$ drops out of $[u_1, u_2, u_3] = [x - r_1, x - r_2, x - r_3]$. Expanding by trilinearity and applying alternativity ($[x, x, y] = [x, y, x] = [y, x, x] = 0$) leaves $[x, r_2, r_3] + [r_1, x, r_3] + [r_1, r_2, x] - [r_1, r_2, r_3] = [x, r_2 - r_1, r_3 - r_1] - [r_1, r_2, r_3]$ (using total antisymmetry of the associator in $\mathbb{O}$), proving (2.12); when $x \in \mathbb{R}$, the first term vanishes. $\blacksquare$

*(All four parts verified symbolically in `verify_polynomial_encoding_6d.py` Part II.2, including full symbolic $S^2$ check and exact Cayley–Dickson octonionic check on $r_1 = 1 + e_1, r_2 = 2 + e_2, r_3 = 3 + e_4$ giving defect $-2q^2 e_7$.)*

---

### 2.3 Encoding 3 — Truncated Jet Algebras $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$ Across the Entire 6D Space

Lifting the dual-number construction $\mathbb{D} = \mathbb{J}_1$ of [`hypercomplex_rank.md`](file:///D:/Math/operator_theory/theorems/hypercomplex_rank.md) Part I to arbitrary degree $d \ge 1$ defines the $(d+1)$-dimensional commutative local Artinian algebra
$$\mathbb{J}_d := \mathbb{R}[\varepsilon]/(\varepsilon^{d+1}) = \left\{\sum_{k=0}^d c_k \varepsilon^k : c_k \in \mathbb{R},\; \varepsilon^{d+1} = 0\right\},$$
in which **every degree-$\le d$ polynomial IS a single number**. Remarkably, unlike scalar polynomiality (which was rigidly restricted to $s = -1$), the jet encoding works **across the ENTIRE 6D elliptic master space $(s, u, q, r, a, b)$**, including Construction A ($s = 1$), Box–Cox ($s = 0$), Picard ($s = -1$), and smooth elliptic curves $E_\tau$!

**Theorem II.3 (Universal 6D jet-algebra diffeomorphism, convolution interpolation, and Jet-Rank Surjectivity; `[PROVED]` + `[NUMERICAL]` to 45 dps).**
*For any open interval $U \subseteq \mathbb{R}$, set $\mathbb{J}_d(U) := \{a_0 + \delta \in \mathbb{J}_d : a_0 \in U,\; \delta \in (\varepsilon)\}$.*

1. *(Universal 6D Weil-functor diffeomorphism):* For **every** $C^d$ strictly monotone diffeomorphism $\Phi : U \xrightarrow{\sim} V$—in particular for **every** $(s, q, \tau)$ in the 6D elliptic/rational master space (on $U = (0, \infty)$ for rational $(s, q)$, and on $U = I_0$ or $I = (0, 2\omega_1)$ for elliptic $(s, q; \tau)$ with $e_1 > 0$)—the Taylor-truncated jet lift
   $$\Phi^{\mathbb{J}_d}(a_0 + \delta) := \sum_{m=0}^d \frac{\Phi^{(m)}(a_0)}{m!}\,\delta^m \in \mathbb{J}_d(V) \tag{2.13}$$
   is a **global polynomial-ring diffeomorphism** $\Phi^{\mathbb{J}_d} : \mathbb{J}_d(U) \xrightarrow{\sim} \mathbb{J}_d(V)$ with exact inverse $(\Phi^{-1})^{\mathbb{J}_d}$ and everywhere positive Jacobian determinant
   $$\det D\Phi^{\mathbb{J}_d}(a_0 + \delta) = \bigl(\Phi'(a_0)\bigr)^{d+1} > 0. \tag{2.14}$$
   Consequently, whenever $V = \mathbb{R}$, $(\mathbb{J}_d(U), A_{\Phi}^{\mathbb{J}_d}, M_{\Phi}^{\mathbb{J}_d})$ is a **free rank-$1$ $\mathbb{J}_d$-module** isomorphic to $(\mathbb{J}_d, +, \cdot)$.

2. *(Continuous deformation of polynomial addition $\leftrightarrow$ Cauchy convolution & truncated powers):* On the rational $(s, q)$ surface in canonical gauge (for **every** $s \in \mathbb{R}$, in particular Construction A $s = 1$), for all $P(\varepsilon), R(\varepsilon) \in \mathbb{J}_d(\mathbb{R}_{>0})$ and $b \in \mathbb{R}$:
   $$\begin{aligned}
   A_{s, 0}^{\mathbb{J}_d}(P, R) &= P(\varepsilon) + R(\varepsilon) &\xrightarrow{\;q \in (0, 1)\;}&\qquad A_{s, 1}^{\mathbb{J}_d}(P, R) = P(\varepsilon)\cdot R(\varepsilon) \bmod \varepsilon^{d+1}, \\
   M_{s, 0}^{\mathbb{J}_d}(P, b) &= b\,P(\varepsilon) &\xrightarrow{\;q \in (0, 1)\;}&\qquad M_{s, 1}^{\mathbb{J}_d}(P, b) = P(\varepsilon)^b \bmod \varepsilon^{d+1}.
   \end{aligned} \tag{2.15}$$

3. *(Jet-Rank Surjectivity Theorem & 1-line Construction A inversion formula):* Fix ANY scalar pair $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ (i.e., $a + b \neq ab$) and base rank $q_0 \in (0, 1)$ in Construction A ($s = 1$), with $y_0 := A_{q_0}(a, b)$. Then the **jet-rank evaluation map**
   $$\mathcal{E}_{a, b}^{(q_0)} : \bigl\{q_0 + \varepsilon\mathbb{J}_{d-1}\bigr\} \xrightarrow{\;\sim\;} \bigl\{y_0 + \varepsilon\mathbb{J}_{d-1}\bigr\}, \qquad Q(\varepsilon) \longmapsto A_{Q(\varepsilon)}^{\mathbb{J}_d}(a, b),$$
   is a **global bijection** with **exact closed-form quotient inverse** (requiring ZERO iterative root-finding!):
   $$Q_P(\varepsilon) = \frac{a + b - P(\varepsilon)}{u^{\mathbb{J}_d}(P(\varepsilon)) - u(a) - u(b)} \in \mathbb{J}_d, \qquad u(x) := \ln x - x! \tag{2.16}$$
   *Universal arbitrary-constant-term encoding:* For **EVERY** degree-$d$ polynomial $P(\varepsilon) = c_0 + \sum_{k=1}^d c_k \varepsilon^k \in \mathbb{J}_d$ with $c_0 > 0$, choosing the canonical scalar pair $(a, b) := (\frac{1}{2}, c_0) \notin \mathcal{L}_1$ fixes the universal $c_0$-independent base rank $q_0 = \frac{1}{1 + 2\ln 2}$ (since $e_{q_0} = \frac{1}{2} \implies A_{q_0}(\frac{1}{2}, c_0) = c_0$) and yields the **unique** jet rank
   $$Q_P(\varepsilon) = \frac{\frac{1}{2} - \sum_{k=1}^d c_k \varepsilon^k}{\frac{1}{2} + \ln 2 + \bigl(u^{\mathbb{J}_d}(P(\varepsilon)) - u(c_0)\bigr)} \in \mathbb{J}_d\bigl((0, 1)\bigr) \tag{2.17}$$
   satisfying $A_{Q_P(\varepsilon)}^{\mathbb{J}_d}(\frac{1}{2}, c_0) = P(\varepsilon)$ identically in $\mathbb{J}_d$! *(Identically on Strip 2 off $\mathcal{L}_2 = \{ab = a^b\}$: $Q_P(\varepsilon) = \frac{ab - P(\varepsilon)}{u^{\mathbb{J}_d}(P(\varepsilon)) - b u(a)}$.)*

*Proof.*
(1) Since $(\varepsilon)^{d+1} = 0$, the Weil-functor jet lift satisfies $(f \circ g)^{\mathbb{J}_d} = f^{\mathbb{J}_d} \circ g^{\mathbb{J}_d}$ by Faà di Bruno's chain rule up to order $d$; thus $(\Phi^{-1})^{\mathbb{J}_d} \circ \Phi^{\mathbb{J}_d} = \mathrm{id}_{\mathbb{J}_d(U)}$ and $\Phi^{\mathbb{J}_d} \circ (\Phi^{-1})^{\mathbb{J}_d} = \mathrm{id}_{\mathbb{J}_d(V)}$. In coordinates $\delta = \sum_{k=1}^d a_k \varepsilon^k$, the $\varepsilon^k$-component of $\Phi^{\mathbb{J}_d}(a_0 + \delta)$ is $\Phi'(a_0) a_k + R_k(a_0, a_1, \dots, a_{k-1})$, so $D\Phi^{\mathbb{J}_d}$ is lower-triangular with diagonal $(\Phi'(a_0), \dots, \Phi'(a_0))$, proving (2.14).

(2) In canonical gauge, $\Phi_{s,0}^{\mathrm{can}}(x) = x$ and $\Phi_{s,1}^{\mathrm{can}}(x) = \ln x$. Since $\ln^{\mathbb{J}_d}(P \cdot R) = \ln^{\mathbb{J}_d}(P) + \ln^{\mathbb{J}_d}(R)$ and $\exp^{\mathbb{J}_d}(b\ln^{\mathbb{J}_d}(P)) = P^b \bmod \varepsilon^{d+1}$, (2.15) follows immediately.

(3) In Construction A, $\Phi_{Q}^{\mathbb{J}_d}(X) = X + Q\,u^{\mathbb{J}_d}(X)$ ($u(x) = \ln x - x$) is affine in $Q \in \mathbb{J}_d$ and globally invertible on $\mathbb{J}_d(\mathbb{R}_{>0})$ for $q_0 \in (0, 1]$ (lower-triangular Jacobian with diagonal $\Phi'_{q_0}(x_0) > 0$). Thus $A_{Q}^{\mathbb{J}_d}(a, b) = P$ is equivalent to
$$P + Q\,u^{\mathbb{J}_d}(P) = (a + b) + Q\bigl(u(a) + u(b)\bigr) \quad\Longleftrightarrow\quad Q\bigl(u^{\mathbb{J}_d}(P) - u(a) - u(b)\bigr) = a + b - P.$$
Because $(a, b) \notin \mathcal{L}_1$ and $y_0 = A_{q_0}(a, b)$, we have $u(y_0) - u(a) - u(b) = \frac{a + b - y_0}{q_0} \neq 0$ (by [`hypercomplex_rank.md`](file:///D:/Math/operator_theory/theorems/hypercomplex_rank.md) Thm. 1.2(1)); hence the denominator $u^{\mathbb{J}_d}(P) - u(a) - u(b)$ is a **unit** in the local ring $\mathbb{J}_d$, yielding the unique closed-form inverse (2.16)! Equivalently, $A_{Q}^{\mathbb{J}_d}(a, b) = (q \mapsto A_q(a, b))^{\mathbb{J}_d}(Q)$ has triangular Jacobian with nonzero diagonal $\partial_q A_{q_0}(a, b) = \frac{y_0 - (a+b)}{q_0 \Phi'_{q_0}(y_0)} \neq 0$. At $(a, b) = (\frac{1}{2}, c_0)$ and $q_0 = \frac{1}{1 + 2\ln 2}$, $\Phi_{q_0}(\frac{1}{2}) = 0$ gives $A_{q_0}(\frac{1}{2}, c_0) = c_0$ and $-u(\frac{1}{2}) = \frac{1}{2} + \ln 2 > 0$, proving (2.17). $\blacksquare$

*(Verified in `verify_polynomial_encoding_6d.py` Part II.3: symbolic endpoints in $\mathbb{J}_4$; $q = \frac{1}{2}$ inversion error $1.10 \times 10^{-47}$; Jet-Rank Surjectivity recovery of $P(\varepsilon) = 3 - 2\varepsilon + 5\varepsilon^2 - 7\varepsilon^3 + 11\varepsilon^4$ from $(\frac{1}{2}, 3)$ yields $Q_P \approx 0.41905978 + 1.2079429\varepsilon - 4.2916752\varepsilon^2 + 12.267804\varepsilon^3 - 38.100078\varepsilon^4$ with forward residual $4.20 \times 10^{-45}$!)*

---

### 2.4 Encoding 4 — Construction A ($s = 1$) Exact Polynomial Basis via the Iterated $\Psi^{(m)}_{1,q}$-Potential Tower

Even though Construction A ($s = 1$) never produces scalar polynomials directly (Theorem I.1(1)), its **iterated Strip-2 antiderivatives** ([`sqr_geometry_integration.md`](file:///D:/Math/operator_theory/theorems/sqr_geometry_integration.md) Thms. III.1 & V.1) generate a **pure polynomial tower** $\bigl\{\Psi^{(m)}_{1,q}(y)\bigr\}_{m \ge 0}$ whose inverse transition matrix is governed by unsigned Stirling numbers of the first kind!

Define inductively for $q \in [0, 1)$ and $m \ge 0$:
$$\Psi^{(0)}_{1,q}(y) := y, \qquad \Psi^{(m)}_{1,q}(y) := \int_0^y \Psi^{(m-1)}_{1,q}(t)\,\Phi'_{1,q}(t)\,dt = \int_0^y \Psi^{(m-1)}_{1,q}(t)\left((1 - q) + \frac{q}{t}\right)dt. \tag{2.18}$$
(Thus $\Psi^{(1)}_{1,q}(y) = \Psi_{1,q}(y) = \frac{1-q}{2}y^2 + qy$ and $\Psi^{(2)}_{1,q}(y) = \Omega_{1,q}(y) = \frac{(1-q)^2}{6}y^3 + \frac{3}{4}q(1-q)y^2 + q^2 y$ recover the first and second potentials of [`sqr_geometry_integration.md`](file:///D:/Math/operator_theory/theorems/sqr_geometry_integration.md) identically!)

**Theorem II.4 (Construction A $\Psi^{(m)}_{1,q}$ polynomial basis and exact Stirling change-of-basis matrices; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Fix $q \in [0, 1)$ and any $a > 0$ with $\Phi_q(a) \neq 0$.*

1. *(Iterated Strip-2 antiderivative identity):* For every $m \ge 0$, setting $y(b) := M_{1,q}(a, b)$,
   $$\frac{d^m}{db^m}\,\Psi^{(m)}_{1,q}\bigl(M_{1,q}(a, b)\bigr) = \Phi_q(a)^m\,M_{1,q}(a, b) \quad\Longleftrightarrow\quad \Psi^{(m)}_{1,q}\bigl(M_{1,q}(a, b)\bigr) = \Phi_q(a)^m\,I_b^m\bigl[M_{1,q}(a, \cdot)\bigr](b) + \sum_{j=0}^{m-1} \gamma_j b^j. \tag{2.19}$$

2. *(Exact harmonic-binomial closed form of $\Psi^{(m)}_{1,q}$):* For every $m \ge 0$, $\Psi^{(m)}_{1,q}(y)$ is a pure polynomial of degree $m + 1$ with $\Psi^{(m)}_{1,q}(0) = 0$ and strictly positive coefficients on $y, y^2, \dots, y^{m+1}$:
   $$\Psi^{(m)}_{1,q}(y) = \sum_{k=1}^{m+1} \alpha_{m, k}\,(1 - q)^{k-1} q^{m+1-k}\,y^k, \qquad \alpha_{m, k} = \frac{1}{k!}\sum_{j=1}^k (-1)^{j-1}\binom{k}{j}\,\frac{1}{j^{m - k + 1}}, \tag{2.20}$$
   with leading coefficient $\alpha_{m, m+1}(1-q)^m = \frac{(1-q)^m}{(m+1)!} > 0$ and linear coefficient $\alpha_{m, 1} q^m = q^m$. In particular, $\{1, \Psi^{(0)}_{1,q}, \Psi^{(1)}_{1,q}, \dots, \Psi^{(d-1)}_{1,q}\}$ is an **exact basis of $\mathbb{R}_{\le d}[y]$** for every $q \in [0, 1)$ (degenerate solely at $q = 1$, where $\Psi^{(m)}_{1,1}(y) \equiv y$ for all $m$).

3. *(Exact Stirling-number monomial-to-$\Psi$ inverse formula):* For every $n \in \mathbb{Z}_{\ge 1}$,
   $$\boxed{\;y^n = \frac{n}{(1 - q)^{n-1}} \sum_{m=0}^{n-1} (-1)^{n-1-m}\,\bigl|s(n,\, n - m)\bigr|\,q^{n-1-m}\,\Psi^{(m)}_{1,q}(y),\;} \tag{2.21}$$
   where $|s(n, k)|$ are the **unsigned Stirling numbers of the first kind** (generating polynomial $\prod_{j=0}^{n-1}(t + j) = \sum_{k=1}^n |s(n, k)| t^k$).

*Proof.*
(1) Differentiating $\Phi_q(M_q(a, b)) = b\Phi_q(a)$ gives $\Phi'_q(y)\,\partial_b y = \Phi_q(a)$, so $\frac{d}{db}\Psi^{(m)}_{1,q}(y) = \Psi^{(m-1)}_{1,q}(y)\,\Phi'_q(y)\,\partial_b y = \Phi_q(a)\,\Psi^{(m-1)}_{1,q}(y)$. Inducting $m$ times yields (2.19).

(2) Inducting on $m$ shows $\Psi^{(m)}_{1,q}(0) = 0$ (so the $1/t$ pole in $\Phi'_{1,q}(t) = (1-q) + q/t$ cancels at every step!) and gives the recurrence $k\,\alpha_{m, k} = \alpha_{m-1, k-1} + \alpha_{m-1, k}$ ($\alpha_{0,1} = 1$, $\alpha_{m, 0} = \alpha_{m, m+2} = 0$). Forming the ordinary generating function $A_k(t) := \sum_{m=k-1}^\infty \alpha_{m, k} t^m$ gives $A_1(t) = \frac{1}{1-t}$ and $(k - t) A_k(t) = t A_{k-1}(t)$, hence
$$A_k(t) = \frac{t^{k-1}}{\prod_{j=1}^k (j - t)} = t^{k-1} \sum_{j=1}^k \frac{(-1)^{j-1}}{(j-1)!(k-j)!}\,\frac{1}{j - t} = t^{k-1}\sum_{j=1}^k \frac{(-1)^{j-1}}{j!(k-j)!}\sum_{r=0}^\infty \frac{t^r}{j^r}.$$
Extracting $[t^m] A_k(t)$ ($r = m - k + 1$) proves (2.20); for $k = m + 1$, $\alpha_{m, m+1} = \frac{1}{(m+1)!}\sum_{j=1}^{m+1} (-1)^{j-1}\binom{m+1}{j} = \frac{1}{(m+1)!}$.

(3) Let $J_q[F](y) := \int_0^y F(t)((1-q) + q/t)\,dt$, so $J_q^m[\Psi^{(0)}_{1,q}] = \Psi^{(m)}_{1,q}$. Acting on $y^k$ ($k \ge 1$) yields $J_q[y^k] = \frac{1-q}{k+1}y^{k+1} + \frac{q}{k}y^k$, i.e., $y^{k+1} = \frac{k+1}{1-q}(J_q - \frac{q}{k})[y^k]$. Iterating from $y^1 = \Psi^{(0)}_{1,q}$ gives the commuting operator product
$$y^n = \frac{n!}{(1 - q)^{n-1}}\left[\prod_{k=1}^{n-1}\left(J_q - \frac{q}{k}\right)\right]\Psi^{(0)}_{1,q}(y) = \frac{n}{(1 - q)^{n-1}}\left[\prod_{k=1}^{n-1}\bigl(k J_q - q\bigr)\right]\Psi^{(0)}_{1,q}(y).$$
Expanding $\prod_{k=1}^{n-1}(k t - q) = \sum_{m=0}^{n-1} (-1)^{n-1-m}\,|s(n, n-m)|\,q^{n-1-m}\,t^m$ (using $\prod_{k=1}^{n-1}(k + z) = \sum_{j=1}^n |s(n, j)| z^{j-1}$ at $z = -q/t$) and substituting $J_q^m[\Psi^{(0)}_{1,q}] = \Psi^{(m)}_{1,q}$ proves (2.21)! $\blacksquare$

#### Explicit Change-of-Basis Matrices for $d \le 5$ (Verified Symbolically in `SymPy` up to $d = 6$)

Writing $p := 1 - q$, the exact **$\Psi$-to-monomial** basis formulas ($\mathbf{\Psi} = T_q \mathbf{y}$) are:
$$\begin{aligned}
\Psi^{(0)}_{1,q}(y) &= y, \\
\Psi^{(1)}_{1,q}(y) &= q y + \tfrac{1}{2} p y^2, \\
\Psi^{(2)}_{1,q}(y) &= q^2 y + \tfrac{3}{4} pq y^2 + \tfrac{1}{6} p^2 y^3, \\
\Psi^{(3)}_{1,q}(y) &= q^3 y + \tfrac{7}{8} pq^2 y^2 + \tfrac{11}{36} p^2 q y^3 + \tfrac{1}{24} p^3 y^4, \\
\Psi^{(4)}_{1,q}(y) &= q^4 y + \tfrac{15}{16} pq^3 y^2 + \tfrac{85}{216} p^2 q^2 y^3 + \tfrac{25}{288} p^3 q y^4 + \tfrac{1}{120} p^4 y^5.
\end{aligned}$$

And the exact **monomial-to-$\Psi$** change-of-basis matrix $T_q^{-1}$ ($\mathbf{y} = T_q^{-1} \mathbf{\Psi}$, $d \le 5$, determinant $\det T_q^{-1} = \frac{1!2!3!4!5!}{(1-q)^{10}} = \frac{34560}{(1-q)^{10}}$) is:
$$\begin{pmatrix} 1 \\ y \\ y^2 \\ y^3 \\ y^4 \\ y^5 \end{pmatrix} =
\begin{pmatrix}
1 & 0 & 0 & 0 & 0 & 0 \\[4pt]
0 & 1 & 0 & 0 & 0 & 0 \\[4pt]
0 & -\dfrac{2q}{p} & \dfrac{2}{p} & 0 & 0 & 0 \\[8pt]
0 & \dfrac{3q^2}{p^2} & -\dfrac{9q}{p^2} & \dfrac{6}{p^2} & 0 & 0 \\[8pt]
0 & -\dfrac{4q^3}{p^3} & \dfrac{24q^2}{p^3} & -\dfrac{44q}{p^3} & \dfrac{24}{p^3} & 0 \\[8pt]
0 & \dfrac{5q^4}{p^4} & -\dfrac{50q^3}{p^4} & \dfrac{175q^2}{p^4} & -\dfrac{250q}{p^4} & \dfrac{120}{p^4}
\end{pmatrix}
\begin{pmatrix} 1 \\ \Psi^{(0)}_{1,q}(y) \\ \Psi^{(1)}_{1,q}(y) \\ \Psi^{(2)}_{1,q}(y) \\ \Psi^{(3)}_{1,q}(y) \\ \Psi^{(4)}_{1,q}(y) \end{pmatrix}, \qquad p := 1 - q.$$

---

## Part III — Polynomial Encoding Inside the 6D Elliptic Space $(s, u, q, r, a, b)$

On a smooth elliptic curve $E_\tau = \mathbb{C}/\Lambda$ ($y^2 = 4x^3 - g_2 x - g_3$, $\Delta = g_2^3 - 27g_3^2 \neq 0$), the elliptic $(s, u, q)$ surface is generated by $\Phi'_{s,q;\tau}(u) = ((1-q) + q\wp(u;\tau)^s)^{1/s}$ ([`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md)). We now determine **exactly** where polynomial/rational structure lives and where transcendence takes over.

### 3.1 Elliptic Division Polynomials ($q = 0$) and Nodal Chebyshev Collapse

**Theorem III.1 (Elliptic division polynomials at $q = 0$ and exact Chebyshev nodal collapse; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`).**
1. *(Elliptic $q = 0$ multiplication-by-$n$ rational maps):* For every $s \in \mathbb{R}$, $\Phi_{s, 0; \tau}^{\mathrm{ell}}(u) = u$, so Strip 2 is $M_{s, 0; \tau}^{\mathrm{ell}}(u, n) = n u$ ($n \in \mathbb{Z}_{\ge 1}$). Pushing forward along $x = \wp(u)$ yields the rational multiplication-by-$n$ map
   $$\wp\bigl(M_{s, 0; \tau}^{\mathrm{ell}}(u, n)\bigr) = \wp(n u) = x - \frac{\psi_{n-1}(x)\,\psi_{n+1}(x)}{\psi_n(x)^2}, \tag{3.1}$$
   built from the Weierstrass **elliptic division polynomials** $\psi_n$ ($\psi_1 = 1$, $\psi_2 = -\wp'(u)$, $\psi_3 = 3x^4 - \frac{3}{2}g_2 x^2 - 3g_3 x - \frac{1}{16}g_2^2$, $\psi_4 = -\wp'(u)(2x^6 - \frac{5}{2}g_2 x^4 - 10g_3 x^3 - \frac{5}{8}g_2^2 x^2 - \frac{1}{2}g_2 g_3 x + \frac{1}{32}g_2^3 - g_3^2)$, $\psi_{2m+1} = \psi_{m+2}\psi_m^3 - \psi_{m-1}\psi_{m+1}^3$), with $\deg_x(\psi_n) = \frac{n^2 - 1}{2}$ for odd $n$ and $\deg_x(\psi_n^2) = n^2 - 1$ for all $n \ge 1$.
2. *(Trigonometric nodal degeneration $\to$ exact Chebyshev polynomials $T_n(X)$):* In the trigonometric nodal limit $\omega_3 = i\omega_3' \to i\infty$ at fixed $\omega_1 > 0$ ($a := \frac{\pi^2}{4\omega_1^2}$, $g_2 \to \frac{4}{3}a^2$, $g_3 \to \frac{8}{27}a^3$, $\wp_{\mathrm{trig}}(u) = a(\csc^2(\frac{\pi u}{2\omega_1}) - \frac{1}{3})$), the exact Möbius reparametrization
   $$X(u) := 1 - \frac{2a}{\wp_{\mathrm{trig}}(u) + \frac{a}{3}} = \cos\!\left(\frac{\pi u}{\omega_1}\right) \in [-1, 1] \tag{3.2}$$
   collapses (3.1) **identically** to the **Chebyshev polynomials of the first kind** $T_n(X) = \cos(n\arccos X)$:
   $$X\bigl(M_{s, 0}^{\mathrm{nodal}}(u, n)\bigr) = T_n\bigl(X(u)\bigr), \qquad 1 - T_n(X) = (1 - X)\,U_{n-1}\!\left(\sqrt{\frac{1 + X}{2}}\right)^2, \qquad \wp_{\mathrm{trig}}(nu) + \frac{a}{3} = \frac{\wp_{\mathrm{trig}}(u) + \frac{a}{3}}{U_{n-1}(\cos\frac{\pi u}{2\omega_1})^2}. \tag{3.3}$$
   *(By Ritt's / Julia's commuting-polynomial classification `[CITED]`, up to affine conjugation, the rational $s = -1$ power family $M_{-1, q}(x, n)$ and the nodal $q = 0$ Chebyshev family $\pm T_n(X)$ are the **ONLY** two polynomial families closed under Strip-2 power-law composition $P_m \circ P_n = P_{mn}$!)*

*Proof.* (1) Classical Weierstrass elliptic division polynomial identity (verified numerically to $< 10^{-40}$ for $n = 2, 3, 4$ in `verify_polynomial_encoding_6d.py`). (2) Since $\csc^2\theta = \frac{2}{1 - \cos(2\theta)}$, solving $\wp_{\mathrm{trig}}(u) = a(\frac{2}{1 - X} - \frac{1}{3})$ gives (3.2) with $X = \cos(2\theta) = \cos(\pi u/\omega_1)$. Then $X(nu) = \cos(n\pi u/\omega_1) = T_n(X)$, and $\frac{1 - T_n(X)}{1 - X} = \frac{1 - \cos(2n\theta)}{1 - \cos(2\theta)} = \frac{\sin^2(n\theta)}{\sin^2\theta} = U_{n-1}(\cos\theta)^2$ with $\cos\theta = \sqrt{(1+X)/2}$, proving (3.3). (Also cross-verified symbolically in `SymPy` by direct substitution of $g_2 = \frac{4}{3}a^2, g_3 = \frac{8}{27}a^3$ into (3.1) for $n = 2, 3, 4$.) $\blacksquare$

---

### 3.2 Exact Functional Transcendence on $E_\tau$ for $q \in (0, 1)$ & the Pseudo-Elliptic Exception

Does the rational miracle at $s = -1$ (Theorem I.1) survive on a smooth elliptic curve $E_\tau$? **NO — with a remarkable, provably exact Abel/Chebyshev pseudo-elliptic nuance!**

**Theorem III.2 (Elliptic $q \in (0, 1)$ transcendence obstruction and exact $s = -1$ pseudo-elliptic characterization; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Let $E_\tau$ be ANY smooth complex elliptic curve ($\Delta \neq 0$), $q \in (0, 1)$, and $n \in \mathbb{Z}_{\ge 2}$.*

1. *(Unconditional transcendence on the $s = 1$ elliptic pencil — ZERO exceptions):* Writing $y(u) := M_{1, q; \tau}^{\mathrm{ell}}(u, n)$,
   $$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\Bigl(u,\; \wp(u),\; \zeta(u),\; y(u),\; \wp(y(u))\Bigr) = 5. \tag{3.4}$$
   In particular, $\wp(M_{1, q; \tau}^{\mathrm{ell}}(u, n))$ is **ALWAYS transcendental over $\mathbb{C}(\wp(u))$** for every smooth $E_\tau$, every $q \in (0, 1)$, and every $n \ge 2$.

2. *(Exact if-and-only-if transcendence vs. pseudo-elliptic dichotomy on the $s = -1$ elliptic Picard slice):* Let $c_q = q/(1-q)$ and $\wp(p) = -c_q$.
   - **(a) Generic / non-torsion $p$ (all but countably many $q \in (0, 1)$):** Writing $y(u) := M_{-1, q; \tau}^{\mathrm{ell}}(u, n)$, Semi-Abelian Ax–Schanuel on $(E^\natural \times_E J_{\tau, p}) \times J_{\tau, p}$ yields
     $$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\Bigl(u,\; \wp(u),\; \zeta(u),\; \Phi_{-1, q; \tau}(u),\; y(u),\; \wp(y(u))\Bigr) = 6, \tag{3.5}$$
     so $\wp(M_{-1, q; \tau}^{\mathrm{ell}}(u, n))$ is **transcendental over $\mathbb{C}(\wp(u))$**!
   - **(b) 2-torsion walls ($p = \omega_k$, $-c_q = e_k$):** $J_{\tau, p}$ degenerates to translated $E^\natural_{\omega_k}$; Elliptic Ax–Schanuel gives $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(u, \wp(u), \zeta(u), y(u), \wp(y(u))) = 5$, again **transcendental over $\mathbb{C}(\wp(u))$**.
   - **(c) Torsion $p \in E_\tau[N]_{\mathrm{tors}}$ ($N \ge 3$):** Write $\Phi_{-1, q; \tau}(u) = \widetilde{A}(q, \tau)\,u - \frac{B_q}{N}\ln h(u)$ where $h \in \mathbb{C}(E_\tau)^\times$ has divisor $N([p] - [-p])$.
     - If **$\widetilde{A}(q, \tau) \neq 0$** (in particular for **every** $q$ in the split-torus Phase B of [`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md) Thm. 1.1(3), where $\operatorname{Re}(\widetilde{A}) = \frac{\Pi_A}{2\omega_1} > 0$), then Ax–Schanuel on $E_\tau \times E_\tau \times \mathbb{G}_m$ forces $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(u, y(u), \wp(u), \wp(y(u))) = 4$, so $\wp(y(u))$ is **STILL unconditionally transcendental over $\mathbb{C}(\wp(u))$**!
     - If **$\widetilde{A}(q, \tau) = 0$** (an **Abel/Chebyshev pseudo-elliptic integral** `[CITED]`: Abel 1826), then $\Phi_{-1, q; \tau}(u) = -\frac{B_q}{N}\ln h(u)$ is purely logarithmic, and $M_{-1, q; \tau}^{\mathrm{ell}}(u, n)$ satisfies the exact **algebraic** relation $h(M_{-1, q; \tau}^{\mathrm{ell}}(u, n)) = h(u)^n$!
   - **(d) Explicit smooth pseudo-elliptic witness (`[PROVED (computer-assisted)]`):** On the smooth rectangular elliptic curve $E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$ ($\Delta = 16 > 0$, $e_1 > 0$) at $q = \frac{1}{2}$ ($c_q = 1$, $3$-torsion point $p = (-1, \frac{2i}{\sqrt{3}}) \in (0, \omega_3)$ in Phase A),
     $$\Phi_{-1, 1/2; \tau_*}(u) = \frac{2}{\sqrt{3}}\arctan\!\left(\frac{2\bigl(3\wp(u) + 2\bigr)}{\sqrt{3}\,\sqrt{4\wp(u)^3 - 4\wp(u) - \frac{4}{3}}}\right) \qquad \left(u \in (0, \omega_1)\right) \tag{3.6}$$
     is **completely elementary**! Yet even here, $X := \wp(M_{-1, 1/2; \tau_*}^{\mathrm{ell}}(u, 2))$ is **still NOT a polynomial or rational function** of $x = \wp(u)$: it satisfies a **degree-$3$ irreducible algebraic equation** over $\mathbb{Q}(x)$ (at $x = 2$: $4352 X^3 - 6627 X^2 - 13188 X - 4396 = 0$, irreducible over $\mathbb{Q}$).

*Proof.*
(1) Put $\alpha := (1-q)/q > 0$, so $\alpha y - \zeta(y) = n(\alpha u - \zeta(u))$. By [`pi_elliptic_transcendence_frontier.md`](file:///D:/Math/operator_theory/theorems/pi_elliptic_transcendence_frontier.md) Lemma II.0(3) (Elliptic Ax–Schanuel on $(E^\natural)^2$, Ax 1972 / Kirby 2009 `[CITED]`), it suffices to prove $u$ and $y(u)$ are $\operatorname{End}(E_\tau)$-linearly independent mod $\mathbb{C}$. Suppose $D y(u) = DC + \psi u$ ($D \in \mathbb{Z}_{\ge 1}$, $\psi \in \operatorname{End}(E_\tau) \setminus \{0\}$). Differentiating gives $(\alpha + \wp(y))\frac{\psi}{D} = n(\alpha + \wp(u))$, so $\wp(C + \frac{\psi}{D}u)$ is a degree-$1$ linear function of $\wp(u)$. Matching period lattices and poles forces $u_0 := \frac{\psi}{D} \in \operatorname{Aut}(E_\tau)$ ($|u_0| = 1$) and $C \in \Lambda$, hence $\wp(y) = \wp(u_0 u) = u_0^{-2}\wp(u)$. Comparing coefficients of $\wp(u)$ and $1$ gives $u_0^{-2} = n u_0^{-1}$ and $n u_0^{-1} = 1$, forcing $u_0 = n$, contradicting $|u_0| = 1$ and $n \ge 2$. Thus $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(u, \wp(u), \zeta(u), y, \wp(y)) = 5$ (since $\zeta(y) \in \mathbb{C}(u, y, \zeta(u))$).

(2) First check $\operatorname{End}(E_\tau)$-independence of $u$ and $y(u) = M_{-1,q;\tau}^{\mathrm{ell}}(u, n)$ for **every** $q \in (0, 1)$: if $D y = DC + \psi u$, differentiating $\Phi_{-1,q;\tau}(y) = n\Phi_{-1,q;\tau}(u)$ gives $\frac{\wp(y)}{(1-q)\wp(y)+q}\frac{\psi}{D} = n\frac{\wp(u)}{(1-q)\wp(u)+q}$, making $\wp(y)$ a degree-$1$ Möbius function of $\wp(u)$. Matching period lattices and poles again forces $u_0 = \psi/D \in \operatorname{Aut}(E_\tau)$, $C \in \Lambda$, and $\wp(y) = u_0^{-2}\wp(u)$. Letting $\wp(u) \to \infty$ gives $\frac{u_0}{1-q} = \frac{n}{1-q} \implies u_0 = n$, contradicting $|u_0| = 1$ and $n \ge 2$.
- For (a) ($p$ non-torsion): apply Semi-Abelian Ax–Schanuel (Kirby 2009 / Bertrand 2009 `[CITED]`) on $G = (E^\natural \times_E J_{\tau,p}) \times J_{\tau,p}$ ($\dim G = 5$, NVQ, subgroup-rigid since $[2p] \notin E_\tau(\mathbb{C})_{\mathrm{tors}}$) exactly as in [`pi_elliptic_transcendence_frontier.md`](file:///D:/Math/operator_theory/theorems/pi_elliptic_transcendence_frontier.md) Thm. II.2(2), yielding (3.5).
- For (b) ($p = \omega_k$): by [`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md) Thm. 1.1(2), $\Phi_{-1,q_k;\tau}(u) = A u - B(\zeta(u+\omega_k) - \eta_k)$ ($B \neq 0$), so Lemma II.0(3) on $(E^\natural)^2$ gives $\operatorname{trdeg} = 5$.
- For (c) ($p \in E_\tau[N]_{\mathrm{tors}}$ with $N \ge 3$): $\operatorname{div}(h) = N([p] - [-p])$ makes $\omega_{-1,q;\tau} + \frac{B_q}{N}\frac{dh}{h} = \widetilde{A}\,du$ a holomorphic differential on $E_\tau$. If $\widetilde{A} \neq 0$, then $e^{\frac{N\widetilde{A}}{B_q}(y - nu)} = h(y)/h(u)^n \in \mathbb{C}(\wp(u), \wp'(u), \wp(y), \wp'(y))$. Because $u, y$ are $\operatorname{End}(E_\tau)$-independent mod $\mathbb{C}$, $y - nu$ is non-constant, so the curve $u \mapsto (u, y(u), \frac{N\widetilde{A}}{B_q}(y - nu))$ in $\operatorname{Lie}(E_\tau \times E_\tau \times \mathbb{G}_m)$ avoids every proper algebraic subgroup translate. Ax–Schanuel on $E_\tau \times E_\tau \times \mathbb{G}_m$ ($\dim = 3$, NVQ) yields $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(u, y, \wp(u), \wp(y)) \ge 3 + 1 = 4$, proving $\wp(y)$ is transcendental over $\mathbb{C}(\wp(u))$! In Phase B, $B_q \in \mathbb{R}_{>0}$ and $\int_0^{2\omega_1} \frac{dh}{h} \in 2\pi i \mathbb{Z}$, so $\operatorname{Re}(2\omega_1\widetilde{A}) = \Pi_A(-1,q;\tau) > 0 \implies \widetilde{A} \neq 0$.
- For (d) ($E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$, $q = \frac{1}{2}$): setting $T(x) := \frac{2(3x+2)}{\sqrt{3}\,y}$ gives $1 + T^2 = \frac{4(x+1)^3}{y^2}$ and $\frac{d}{du}[\frac{2}{\sqrt{3}}\arctan T] = \frac{2x}{x+1} = \Phi'_{-1,1/2;\tau_*}(u)$ identically (verified in `verify_polynomial_encoding_6d.py`). Then $\Phi(M(u, 2)) = 2\Phi(u)$ gives $T(X) = \frac{2 T(x)}{1 - T(x)^2}$, so $4(X+1)^3 = (1 + T(X)^2)(4X^3 - 4X - \frac{4}{3})$ is a cubic in $X$ over $\mathbb{Q}(x)$, verified irreducible at $x = 2$ in `SymPy`. $\blacksquare$

---

### 3.3 Exact Rosenlicht Algebraic Quotient Recovery on $J_{\tau, p}$

Theorem III.2 shows that collapsing $J_{\tau, p}$ down to the base coordinate $\wp(u)$ along the $1$-parameter flow $\Phi_{-1,q;\tau}$ destroys algebraicity. Keeping **both** the elliptic base point $P = (x, y) = (\wp(u), \wp'(u)) \in E_\tau$ AND the $\mathbb{G}_m$-fiber coordinate $w := e^\xi F_p(u)^{-1}$ restores **exact rational/algebraic group arithmetic**!

**Theorem III.3 (Exact Rosenlicht rational 2-cocycle and algebraic Strip-2 multiplication on $J_{\tau, p}$; `[PROVED]` + `[NUMERICAL]` to 45 dps).**
*Let $E_\tau : y^2 = 4x^3 - g_2 x - g_3$ be a smooth elliptic curve and $p \in \mathbb{C} \setminus \Lambda$ with $2p \notin \Lambda$ ($P_p = (x_p, y_p) = (\wp(p), \wp'(p))$, $y_p \neq 0$). Set $F_p(u) := \frac{\sigma(p - u)}{\sigma(p + u)} e^{2\zeta(p)u}$.*
1. *(Exact rational 2-cocycle of $J_{\tau, p}$):* For all $u_1, u_2 \in \mathbb{C}$ with $P_1 = (x_1, y_1)$, $P_2 = (x_2, y_2)$ generic on $E_\tau$ and chord/tangent slope $\lambda := \frac{y_2 - y_1}{x_2 - x_1}$ (or $\frac{12 x_1^2 - g_2}{2 y_1}$ if $P_1 = P_2$),
   $$\frac{F_p(u_1 + u_2)}{F_p(u_1)\,F_p(u_2)} = R_p(P_1, P_2) := \frac{y_p + y_1 + \lambda(x_p - x_1)}{-y_p + y_1 + \lambda(x_p - x_1)} \in \mathbb{C}(E_\tau \times E_\tau)^\times. \tag{3.7}$$
2. *(Purely rational group law & Strip-2 multiplication on $J_{\tau, p}$):* In exponential coordinates $(P, w) = \exp_{J_{\tau,p}}(u, \xi) = \bigl(\wp(u), \wp'(u), e^\xi F_p(u)^{-1}\bigr) \in J_{\tau, p}$, group addition and integer multiplication ($n \in \mathbb{Z}_{\ge 1}$) are **purely rational algebraic maps** in $(x, y, w)$:
   $$(P_1, w_1) \oplus_{J_{\tau,p}} (P_2, w_2) = \bigl(P_1 +_{E_\tau} P_2,\;\; w_1 w_2\,R_p(P_1, P_2)^{-1}\bigr), \tag{3.8}$$
   $$n \cdot_{J_{\tau, p}} (P, w) = \Bigl([n]P,\;\; w^n \cdot \mathcal{R}_{p, n}(x, y)\Bigr), \qquad \mathcal{R}_{p, n}(x, y) := \frac{F_p(u)^n}{F_p(n u)} = \prod_{k=1}^{n-1} R_p\bigl(P, [k]P\bigr)^{-1} \in \mathbb{C}(E_\tau)^\times. \tag{3.9}$$

*Proof.* View both sides of (3.7) as meromorphic functions of $p \in E_\tau$. On the LHS, the $e^{2\zeta(p)u}$ factors cancel identically, leaving $\frac{\sigma(p - u_1 - u_2)\sigma(p + u_1)\sigma(p + u_2)}{\sigma(p + u_1 + u_2)\sigma(p - u_1)\sigma(p - u_2)}$, which is elliptic in $p$ (all quasi-period shifts cancel since $(u_1 + u_2) + (-u_1) + (-u_2) = 0$) with divisor $[u_1 + u_2] + [-u_1] + [-u_2] - [-(u_1+u_2)] - [u_1] - [u_2]$. On the RHS, $\ell_{-P_1,-P_2}(P_p) = y_p + y_1 + \lambda(x_p - x_1)$ is the secant/tangent line through $-P_1, -P_2, P_1 + P_2$, while $-\ell_{P_1,P_2}(P_p) = -y_p + y_1 + \lambda(x_p - x_1)$ is the line through $P_1, P_2, -(P_1 + P_2)$; their ratio has the **exact same divisor** on $E_\tau$. Letting $p \to 0$: LHS $\to \frac{\sigma(-u_1-u_2)\sigma(u_1)\sigma(u_2)}{\sigma(u_1+u_2)\sigma(-u_1)\sigma(-u_2)} = -1$ (oddness of $\sigma$), while RHS $\sim \frac{y_p}{-y_p} = -1$. By Liouville's theorem, (3.7) holds identically. Transporting $(u_1 + u_2, \xi_1 + \xi_2)$ and $(nu, n\xi)$ through $\exp_{J_{\tau,p}}$ immediately yields (3.8)–(3.9). $\blacksquare$

*(Verified to $5.11 \times 10^{-46}$ for (3.7) and $\le 1.04 \times 10^{-45}$ for (3.9) ($n = 2, 3, 4$) in `verify_polynomial_encoding_6d.py` Part III.)*

---

## Part IV — Unified Comparison Table & Computational / ML Implications

### 4.1 Synthesis of All 6D Polynomial-Encoding Mechanisms

| # | Mechanism | 6D Slice / Parameter | Ambient Number System | Encodable Polynomial Class | Exact Cost for Degree $d$ | Algebraic / Transcendental Barrier | Exact Reversibility (Coefficients $\leftrightarrow$ Code) |
|---|---|---|---|---|---|---|---|
| **1** | **Scalar $s = -1$ (and $s = -2$ odd)** | $s = -1$ (any $q \neq 0$); $s = -2$ ($e=0$, odd $n$) | $\mathbb{R}$ or $\mathbb{C}$ | 1-param binomials $\frac{(1+qx)^d - 1}{q}$ (or odd hyperbolic Chebyshev at $s=-2$) | $O(1)$ (1 Strip-2 call) | Strictly obstructed for all $s \notin \{-1, -2, 0\}$ (Thm. I.1) | Only 1-parameter family (cannot encode arbitrary $c_0,\dots,c_d$) |
| **2a** | **Matrix-Rank Trace (Diagonal $Q$)** | $s = -1$, $Q \in \mathrm{Herm}_{d+1}$ | Diagonal $\mathrm{Herm}_{d+1}$ | **ALL** $P \in \mathbb{R}_{\le d}[x]$ (via $B_{d,Q}$, $D = \operatorname{diag}(d,\dots,d,0)$, or canonical gauge) | $d + 1$ parallel scalar $M_{-1,q_j}$ ops + weighted sum | Box–Cox scalar-$d$ codim-1 trap $P'(1)=dP(1)$ (resolved); $\mu_P \ge 0 \iff$ Hausdorff Hankel PSD | **Exact** Lagrange / Vandermonde inverse (Thm. II.1(2)) |
| **2b** | **Zero-Weight Nilpotent Rank $Q_P$ / Toeplitz** | $s = -1$, nilpotent $Q_P \in M_d(\mathbb{R})$ (or scalar $q$ Toeplitz) | Upper-triangular $M_d(\mathbb{R})$ (or $M_{d+1}(\mathbb{R})$) | **ALL** $P \in \mathbb{R}_{\le d}[x]$ (no external $W_P$!) | Single $d \times d$ matrix $M_{-1,Q_P}^{\mathrm{zero}}(A_P(x), d)$ | Nilpotent $Q_P$ requires polynomial continuation of $Q^{-1}((I+QA)^d - I)$ | **Exact** 1-step formula $b_{d-m} = c_{m+1}/\binom{d}{m+1}$ (Thm. II.1(4)) |
| **3** | **Root-Factorization Strip-1 Fold** | $s = -1$ (any $q \neq 0$) | $\mathbb{C}$, $\mathbb{H}$ ($S^2$ roots / Gordon–Motzkin), $\mathbb{O}$ | **ALL** $P \in \mathbb{C}[x]$, $\mathbb{R}[x]$, and unilateral $\mathbb{H}[x]$ | $d$ sequential Strip-1 ops ($\oplus_q$) | Non-commutative in $\mathbb{H}$ ($q[r_1,r_2]$); non-associative in $\mathbb{O}$ ($-q^2[r_1,r_2,r_3]$) | Requires root factorization (Vieta / Gordon–Motzkin; $S^2$ gauge on real quadratics) |
| **4** | **Truncated Jet Algebra $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$** | **ENTIRE 6D space** (all $s, q, \tau$, incl. Construction A $s=1$!) | Local Artinian ring $\mathbb{J}_d$ | **ALL** $P(\varepsilon) \in \mathbb{J}_d$ (with $c_0 > 0$ for Jet-Rank Surjectivity) | $O(d^2)$ Cauchy convolution ($O(d\log d)$ via FFT) | **Zero** $(s, q, \tau)$-barrier! Only requires $(a,b) \notin \mathcal{L}_1$ for Jet-Rank Surjectivity | **Exact** 1-line quotient $Q_P = \frac{a+b-P}{u(P)-u(a)-u(b)}$ at $s=1$ (Thm. II.3(3)) |
| **5** | **Construction A $\Psi^{(m)}_{1,q}$-Potential Tower** | $s = 1$, any $q \in [0, 1)$ | $\mathbb{R}_{\le d}[y]$ via $I_b^m[M_{1,q}(a,\cdot)]$ | **ALL** $P \in \mathbb{R}_{\le d}[y]$ | $d$ iterated $b$-integrals / lower-triangular transform | Degenerates solely at $q = 1$ ($\det T_q \propto (1-q)^{d(d-1)/2}$) | **Exact** unsigned Stirling-number inverse $T_q^{-1}$ (Thm. II.4(3)) |
| **6** | **Elliptic Division / Chebyshev / Rosenlicht** | $q = 0$ on $E_\tau$ (or nodal $T_n$); $s=-1$ on $J_{\tau,p}$ | $\mathbb{C}(E_\tau)$ / $J_{\tau,p}$ | Division $\psi_n$, Chebyshev $T_n(X)$, Rosenlicht rational cocycles | $\deg \psi_n^2 = n^2 - 1$ (elliptic) $\to \deg T_n = n$ (nodal) | Transcendental on $E_\tau$ for $q \in (0,1)$ except pseudo-elliptic $s=-1$ ($\widetilde{A}=0$, Thm. III.2); rational on full $J_{\tau,p}$ (Thm. III.3) | Exact rational inversion on $J_{\tau,p}$; Chebyshev orthogonal projection for $T_n$ |

### 4.2 Computational and Machine-Learning Implications (`[PROVED]` structural properties)

1. **Differentiable Spectral-Rank Polynomial Layers (`Matrix-Rank` & `Hausdorff Cone`):** Equation (2.2) realizes any degree-$d$ polynomial activation $P(x)$ as a weighted parallel bank of $d + 1$ identical Box–Cox $s = -1$ hyperoperation neurons $M_{-1, q_j}^{\mathrm{BC}}(x, d)$ parameterized by learnable ranks $q_j \in (0, 1)$ and weights $w_j$. Constraining $w_j \ge 0$ (the Hausdorff Hankel PSD cone of Theorem II.1(3)) automatically enforces monotonicity and convexity on $x \ge 1$ ($P^{(k)}(1) \ge 0$ for all $k$) while maintaining exact polynomial expressivity inside the positive cone; relaxing $w_j \in \mathbb{R}$ gives universal degree-$d$ approximation with explicit Vandermonde conditioning controlled by the rank nodes $q_j$ (e.g., Chebyshev nodes on $[0, 1]$ minimize the Vandermonde condition number).
2. **Smooth Addition-to-Convolution Interpolation in $\mathbb{J}_d$ (`Jet-Algebra` Layer):** By Theorem II.3(2), lifting Construction A ($s = 1$) to $\mathbb{J}_d$ creates a **globally smooth, strictly invertible** ($C^\infty$, positive Jacobian $(\Phi'_q(a_0))^{d+1} > 0$) rank-$q$ neural layer that continuously interpolates between **elementwise residual addition** ($q = 0$: $P + R$) and **causal 1D convolution** ($q = 1$: $P \cdot R \bmod \varepsilon^{d+1}$), while Strip 2 $M_q^{\mathbb{J}_d}(P, b)$ smoothly interpolates scalar gating ($q = 0$) into fractional causal-convolution powers $P^b \bmod \varepsilon^{d+1}$ ($q = 1$).
3. **Structured Construction A Basis (`Stirling Tower`):** Because $\Psi^{(m)}_{1,q}(y)$ has strictly positive coefficients $\alpha_{m,k}(1-q)^{k-1}q^{m+1-k}$ and exact Stirling inverse (2.21), expanding smooth targets in $\{\Psi^{(m)}_{1,q}\}$ directly links polynomial regression coefficients to iterated Strip-2 integral moments $I_b^m[M_{1,q}(a, \cdot)]$ without ever invoking Lambert $W$ in the basis evaluation.
4. **Quaternion-Symmetric Factorization (`$S^2$ Root-Folds`):** Theorem II.2(2) shows that real polynomials with complex-conjugate roots admit a continuous $S^2$-invariant parameterization in $\mathbb{H}$ via single binary $A_{-1,q}^{\mathrm{zero}}$-folds, allowing smooth gradient transport between real and complex root pairs without hitting the codimension-1 real discriminant wall $\Delta = 0$ prematurely.

---

## Open Problems (`[OPEN]`)

1. **Classification of ALL pseudo-elliptic pairs $(E_\tau, q)$ on the $s = -1$ elliptic surface (`[OPEN]`):** Theorem III.2(2d) explicitly constructed the $N = 3$ pseudo-elliptic witness $E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$ at $q = \frac{1}{2}$ where $\widetilde{A}(q, \tau) = 0$ and $\Phi_{-1,1/2;\tau_*}(u)$ collapses to an elementary $\arctan$. Classify the complete moduli curve $\mathcal{P}_N \subset Y_1(N)$ of all smooth elliptic curves and ranks $q \in (0, 1)$ where $\omega_{-1,q;\tau}$ is pseudo-elliptic of torsion order $N \ge 3$ (and determine whether any real Phase A/C pseudo-elliptic pair exists for every $N \ge 3$, as well as whether the minimal algebraic degree of $\wp(M_{-1,q;\tau}^{\mathrm{ell}}(u, n))$ over $\mathbb{C}(\wp(u))$ is always $N$ for generic $n$).
2. **Optimal Vandermonde conditioning & non-commuting $Q_P$ extensions (`[OPEN]`):** In Theorem II.1(2a), what rank distribution $\{q_0, \dots, q_d\} \subset [0, 1]$ minimizes the operator norm $\|V(q_0, \dots, q_d)^{-1}\|_2$ for polynomial encoding in $(x-1)^k$ vs. $x^k$? Furthermore, can a **non-commuting** Hermitian rank matrix $Q \in \mathrm{Herm}_n$ (via $\Phi_Q^{\mathrm{Weyl}}$ of [`weyl_operator_rank.md`](file:///D:/Math/operator_theory/theorems/weyl_operator_rank.md) Thm. 2.3) encode multivariate non-commutative polynomials in $(X, Y)$?
3. **Jet-Rank Surjectivity on the full elliptic $(s, u, q)$ surface (`[OPEN]`):** Theorem II.3(3) gave a 1-line closed-form Jet-Rank inverse (2.16) at $s = 1$ using affineness in $Q$. For general $(s, q_0; \tau)$ on $E_\tau$, determine the exact stationary locus $\partial_q A_{s,q_0;\tau}^{\mathrm{ell}}(a, b) = 0$ where elliptic Jet-Rank Surjectivity degenerates.

---

## Verification Certificate (`scratch/verify_polynomial_encoding_6d.py`)

Single batched execution (`OMP_NUM_THREADS=4`, `python -u`, runtime **$6.81\,\mathrm{s}$**, exit code `0`, `mpmath` 45 dps + exact `SymPy`):
- **Part I:** Exact symbolic verification of $s = -1$ polynomials, Box–Cox codim-1 identity $M'(1) = d M(1)$, $s = -2$ boundary-zero odd Chebyshev polynomials ($n = 3, 5$) and their Pell/Chebyshev ODE, and $s = 0$ radical reparametrization ($m = 2, 3$).
- **Part II.1:** Exact `SymPy` equality (`simplify(lhs - rhs) == 0`) across all 5 matrix encodings (shifted-power $B_{d,Q}$, matrix-exponent $D$, zero-centered, zero-weight $d \times d$ nilpotent $Q_P$ with $[Q_P, A_P(x)] = 0$, and scalar-rank $(d+1)\times(d+1)$ Toeplitz) for both $P_3(x) = 2 - 5x + 3x^2 - 7x^3$ and $P_4(x) = 1 + 4x - 2x^2 + 6x^3 - 3x^4$; canonical-gauge full-span determinant ($0.05270789777 \neq 0$); Hausdorff Hankel PSD vs. Bernstein-difference $d = 2$ separation ($\det H_0 = -1$).
- **Part II.2:** Exact symbolic $\mathbb{C}$ root-fold (real quadratic & cubic), $\mathbb{H}$ full-$S^2$ conjugate-sphere fold & Gordon–Motzkin commutator defect $q[r_A, r_B] = 2q\mathbf{k}$, and exact Cayley–Dickson $\mathbb{O}$ associator defect ($-q^2[r_1,r_2,r_3] = -2q^2 e_7$ for real $x$, and linear-in-$x$ alternativity formula for octonionic $x$).
- **Part II.3:** Exact symbolic $\mathbb{J}_4$ Construction A endpoint laws ($q = 0 \to P + R$, $q = 1 \to P \cdot R \bmod \varepsilon^5$); $q = \frac{1}{2}$ inversion error $1.095 \times 10^{-47}$; Jet-Rank Surjectivity recovery of $3 - 2\varepsilon + 5\varepsilon^2 - 7\varepsilon^3 + 11\varepsilon^4$ from $(\frac{1}{2}, 3)$ via closed-form quotient (2.17) with forward error $4.204 \times 10^{-45}$.
- **Part II.4:** Exact symbolic verification of the harmonic-binomial formula (2.20) for $m = 0, \dots, 5$ and the unsigned Stirling-number inverse matrix $T_q T_q^{-1} = I_7$ for all $d \le 6$.
- **Part III:** Elliptic division polynomials $\psi_1, \dots, \psi_5$ and $\wp(nu)$ verified to $< 10^{-40}$ ($n = 2, 3, 4$); exact symbolic trigonometric nodal collapse to Chebyshev $T_n(X)$ & $U_{n-1}^2$ ($n = 2, 3, 4$); exact symbolic verification of the pseudo-elliptic witness $E_* : y^2 = 4x^3 - 4x - \frac{4}{3}$ at $q = \frac{1}{2}$ (and irreducible degree-$3$ algebraic equation at $x = 2$); Rosenlicht rational 2-cocycle $R_p(P_1, P_2)$ verified to $5.107 \times 10^{-46}$ and Strip-2 fiber factor $\mathcal{R}_{p,n}$ ($n = 2, 3, 4$) verified to $1.041 \times 10^{-45}$.
