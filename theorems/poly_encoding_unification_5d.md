# Continuous Unification of the Four Universal Polynomial Encodings Inside the 5D Space $(s, u, r, a, b)$

> *Direct foundations:* [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (the four universal polynomial encodings E1–E4), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) (collapsed 5D rank profiles $r_f(x)$ & $\Psi^{(m)}_{1,q}$ tower), [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) (higher potential tower $\Psi^{(m)}_{s,q}$ and bivariate generating function $G_q(y,z)$), and [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md) (Cayley–Dickson $\mathcal{O}_\gamma$ family & bilinear algebra pencil $\star_{q_{\mathrm{alg}}}$).  
> *Verification script:* [`verify_poly_encoding_unification_5d.py`](file:///D:/Math/operator_theory/scratch/verify_poly_encoding_unification_5d.py) (**36/36 checks passing** in $61.29\,\mathrm{s}$ at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 65-digit `mpmath` verification).

**Date:** 2026-12-13  
**Status:** Complete structural unification of the four polynomial encodings (E1–E4) inside the 5D master space $\mathcal{M}_5 = (s, u, r, a, b)$ — proving the exact continuous homotopies, Lie-group Lax flows, spectral/Vieta bridges, $s \leftrightarrow -s$ polynomiality mirror duality, and sharp obstruction walls connecting all four encodings.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document (using elementary analysis, linear/Lie algebra, or explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof includes an exact symbolic `SymPy` computation verified in [`verify_poly_encoding_unification_5d.py`](file:///D:/Math/operator_theory/scratch/verify_poly_encoding_unification_5d.py). |
| **`[CITED]`** | Classical theorem or previously verified repository theorem ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md), [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md)). |
| **`[NUMERICAL]`** | High-precision `mpmath` verification (65 dps working precision; residuals $0$–$10^{-64}$). |
| **`[NULL]`** | Proved obstruction, rigidity wall, or degeneracy boundary blocking a naive continuous path. |
| **`[OPEN]`** | Open mathematical problem identified by this investigation. |

---

## Executive Summary & Master Theorem Index

In [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Part II, we established **four universal encodings** of an arbitrary degree-$d$ polynomial $P(x) = \sum_{k=0}^d c_k x^k$:
- **E1 ($s = -1$ Matrix-Rank):** Zero-weight nilpotent rank matrix $Q_P$ ($[M_{-1, Q_P}^{\mathrm{zero}}(A_P(x), d)]_{1,d} = P(x)$) and diagonal Hermitian trace $\operatorname{Tr}(W_P B_{d,Q}(x))$ / Hausdorff moment measure $\mu_P$.
- **E2 ($s = -1$ Root-Factorization Fold):** $P(x) = c_d\prod_{k=1}^d (x - r_k)$ realized as a $d$-fold $A_{-1,q}^{\mathrm{zero}}$-fold over $\mathbb{C}, \mathbb{H}, \mathbb{O}$.
- **E3 (Arbitrary $s$ / $s = +1$ 5D Jet Rank-Profile):** $A_{s, r_P^{(s)}(x)-1}(a, b) = P(x)$ inside the truncated jet ring $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$.
- **E4 ($s = +1$ Iterated-Integral Basis):** $P(y) = c_0 + \sum_{m=0}^{d-1} \beta_m(q)\,\Psi^{(m)}_{1,q}(y)$ governed by the unsigned Stirling-1 inverse matrix $T_d(q)^{-1}$.

**Main Question:** *Do E1, E2, E3, and E4 belong to a single connected continuous mathematical structure inside $\mathcal{M}_5 = (s, u, r, a, b)$, or are they separated by insurmountable analytic walls?*

**Complete Answer:** **Both — with surgical precision.** All four encodings lie on a **single connected moduli chain** linked by **explicit real-analytic homotopies, exact spectral/determinant identities, and a Borel Lie-group Lax flow**, while being separated along naive shortcuts by **three exact sharp walls** (the $s = -1 \leftrightarrow s = +1$ Polynomiality Mirror Wall, the Vieta discriminant wall $\Delta(P) = 0$, and the $q \to 1^-$ Stirling rank-1 collapse $\det T_d(q) \to 0$):

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Exact Nilpotent-to-Diagonal Matrix Homotopy (E1$_{\mathrm{nilp}} \xleftrightarrow{\varepsilon}$ E1$_{\mathrm{diag}}$)** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` | Explicit $(d+1)\times(d+1)$ $\varepsilon$-polynomial matrix $Q(\varepsilon)$ ($\varepsilon \in [0, 1]$) with spectrum $\{0, \varepsilon\lambda_2, \dots, \varepsilon\lambda_{d+1}\}$ satisfies $\operatorname{Tr}(E_P B_{d,Q(\varepsilon)}(x)) \equiv P(x)$ **identically for all $\varepsilon \in [0, 1]$**, interpolating smoothly from nilpotent $Q(0)$ ($Q(0)^{d+1}=0$, recovering $Q_P$ of Thm. II.1(4a)) to diagonalizable $Q(\varepsilon) = S(\varepsilon) D(\varepsilon) S(\varepsilon)^{-1}$ whose similarity weights $\operatorname{diag}(S(\varepsilon)^{-1} E_P S(\varepsilon))$ equal the **exact unique Lagrange/Vandermonde weights $W_P(\varepsilon)$**! In $\mathcal{D}'(\mathbb{R})$, $\mu_{P,\varepsilon} = \sum w_j(\varepsilon)\delta_{\varepsilon\lambda_j} \to \sum_{k=0}^d \frac{(-1)^k m_k}{k!}\delta_0^{(k)}$ at exact $O(\varepsilon)$ rate (Newton divided differences $\to$ derivatives). |
| **I · Thm. I.2** | **Spectral/Fredholm Determinant $\leftrightarrow A_{-1,q}^{\mathrm{zero}}$-Fold & Companion–Vieta Bridge (E1 $\longleftrightarrow$ E2)** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | For EVERY $U \in M_d(\mathbb{C})$ and $q \in \mathbb{C}$, $\frac{\det(I_d + q U) - 1}{q} = \bigoplus_{k=1}^d{}_{\!(-1, q)} \lambda_k(U) = \sum_{k=1}^d q^{k-1}\operatorname{Tr}(\Lambda^k U)$ (with $\lim_{q\to 0} = \operatorname{Tr}(U)$). Setting $U_P(x) = (x - q^{-1})I_d - C_P$ (companion matrix) yields $q^{d-1}P(x) - q^{-1} = \bigoplus_{k=1}^d{}_{\!(-1,q)}(x - r_k - q^{-1})$ **identically**, bridging E1 $\leftrightarrow$ E2 via the Vieta quotient $\mathcal{V}: \mathbb{C}^d/S_d \xrightarrow{\sim} \mathbb{C}^d$ (local biholomorphism off the **discriminant wall** $\Delta(P) = 0$; $S_d$-monodromy across it), lifting continuously into $\mathbb{H}, \mathbb{O}$ via the $S^2$ root sphere, $\mathcal{O}_\gamma$, and Paper 8's bilinear pencil $\star_{q_{\mathrm{alg}}}$. |
| **II · Thm. II.1** | **Global $(s, \gamma)$-Homotopy of 5D Rank Profiles & Exact Affine Box–Cox Picard Law (E3$_{s=-1} \xleftrightarrow{s}$ E3$_{s=+1}$)** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` (65 dps) | At $s = -1$ in Box–Cox gauge, the 5D rank profile collapses to an **EXACT AFFINE-LINEAR FUNCTION OF $P(x)$ ITSELF**: $r_P^{(-1,\mathrm{BC})}(x) = 1 + \frac{P(x)-(a+b-1)}{(a-1)(b-1)}$, linking E3 directly to E1/E2 in one line! Proves the universal monotonicity identity $\partial_t(\partial_q\ln\Phi'_{s,q}(t)) = -\frac{t^{-s-1}}{((1-q)+qt^{-s})^2} < 0$ for all $s \in \mathbb{R}$, yielding $\operatorname{sgn}(\partial_q A_{s,q}^{\mathrm{BC}}(a,b)) = \operatorname{sgn}((a-1)(b-1))$ globally and establishing a singularity-free **$C^\omega$ real-analytic 2-parameter homotopy** $(s,\gamma) \in \mathbb{R}\times[0,1] \mapsto r_P^{(s,\gamma)}(x) \in \mathbb{J}_d$ across the removable $s = 0$ seam (universal Box–Cox base $(c_0+1, \frac{c_0}{c_0+2})$ fixes $q_0^{(-1,\mathrm{BC})} = \frac{1}{2}$; universal canonical base $(\frac{1}{2}, c_0)$ has $\partial_q F^{\mathrm{can}} > 1$ globally). Verified to $10^{-64}$–$10^{-66}$ on $P(x) = 1 + 2x - x^2 + 3x^3$. |
| **III · Thm. III.1** | **Borel Lie-Group Lax Flow & Exact PDE/ODE of E4's Stirling Basis Matrix $T_d(q)$ (E3 $\longleftrightarrow$ E4)** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | Proves the exact Borel factorization $T_d(q) = q^{N_d} A_d \alpha^{N_d} = (1-q)^{N_d}\operatorname{Ad}_{\rho^{N_d}}(A_d)$ ($\rho = \frac{q}{1-q}$, $\alpha = \rho^{-1}$), proving that $\widehat{T}_d(\rho) := (1-q)^{-N_d} T_d(q)$ satisfies the **exact Lax equation** $\rho\frac{d}{d\rho}\widehat{T}_d(\rho) = [N_d, \widehat{T}_d(\rho)]$. Computes exact rational logarithmic derivatives $\widetilde{L}_d(q) = T_d' T_d^{-1} = \frac{1}{1-q}(-N_d + q^{-1}q^{N_d}G_d q^{-N_d})$ and $L_d(q) = T_d^{-1}T_d' = \frac{1}{1-q}(-N_d + \rho^{-1}\rho^{N_d}H_d \rho^{-N_d})$ (regular at $q=0$!) with $(G_d)_{n,n-1} = H_{n-1}$, $(H_d)_{n,n-1} = n H_{n-1}$, $(H_d)_{n,1} = n(n-2)!$, and proves the exact scaling PDE $(q(1-q)\partial_q + y\partial_y)\Psi^{(m)}_{1,q} = (m+1-mq)\Psi^{(m)}_{1,q}$ and 2-term $q$-ODE. Hits a sharp rank-1 collapse wall at $q \to 1^-$ ($\det T_d(q) = \frac{(1-q)^{\binom{d}{2}}}{\prod_{k=1}^d k!} \to 0$). |
| **III · Thm. III.2** | **The $s = -1 \longleftrightarrow s = +1$ Polynomiality Mirror Theorem** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | Driven by the exact mirror involution $\mathcal{I}(s, q) = (-s, 1-q)$ satisfying $(y\,\Phi'_{s,q}(y))\,\Phi'_{-s, 1-q}(y) \equiv 1$ (equivalently $y\Phi'_{s,q}(y) = V_{-s, 1-q}(y)$): direct operations $A_{s,q}, M_{s,q}(\cdot, n)$ are polynomial **iff $s = -1$** (canonical/Box–Cox gauges), whereas the iterated integral $\Psi^{(1)}_{s,q;y_0}(y)$ is polynomial **iff $s = +1$** and the full tower $\{\Psi^{(m)}_{s,q;y_0}\}_{m\ge 0}$ is polynomial **iff $s = +1$ AND $y_0 = 0$**! Hence **E3 ($r_P^{(s,\gamma)}(x)$) is the unique continuous bridge** smoothly traversing the $s \in [-1, +1]$ mirror chasm. |
| **IV · Thm. IV.1** | **Unified 5D Polynomial-Encoding Master Moduli Diagram** | `[PROVED]` + `[NULL]` | Synthesizes all continuous paths and exact codimension-1 walls into one global moduli picture on $\mathcal{M}_5$. |

---

## Standing Notation

On the rational $(s, q)$ generator surface ($\mathcal{M}_5$ with rank $r = 1 + q$ on Strip 1 and $r = 2 + q$ on Strip 2), for $s \in \mathbb{R}$, $q \in (0, 1)$, and $x > 0$:
$$\Phi'_{s, q}(x) := \begin{cases} \bigl((1 - q) + q x^{-s}\bigr)^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0, \end{cases} \qquad \Phi_{s, q}^{(\gamma)}(x) := \int_1^x \Phi'_{s, q}(t)\,dt + \gamma(1 - q) \qquad (\gamma \in [0, 1]).$$
- $\gamma = 0$ is the **Box–Cox / identity-$1$ gauge** $\Phi_{s, q}^{\mathrm{BC}}$ ($\Phi_{s,q}^{\mathrm{BC}}(1) = 0$);
- $\gamma = 1$ is the **canonical $+ \to \times$ gauge** $\Phi_{s, q}^{\mathrm{can}}$ ($\Phi_{s,0}^{\mathrm{can}}(x) = x$, $\Phi_{s,1}^{\mathrm{can}}(x) = \ln x$; coincides with Construction A $\Phi_q(x) = (1-q)x + q\ln x$ at $s = 1$).
- At $s = -1$, the zero-centered gauge $\Phi_{-1,q}^{\mathrm{zero}}(u) = \frac{1}{q}\ln(1 + q u)$ induces $u \oplus_q v := A_{-1,q}^{\mathrm{zero}}(u, v) = u + v + q u v$ and $M_{-1,q}^{\mathrm{zero}}(u, d) = \frac{(1+qu)^d - 1}{q} = \sum_{k=1}^d \binom{d}{k} q^{k-1} u^k$, while the shifted-power Box–Cox operator is $B_{d, Q}(x) := (I - Q) + Q M_{-1, Q}^{\mathrm{BC}}(xI, d) = (I + Q(x - 1))^d$.
- Write $p := 1 - q$, $\rho := \frac{q}{1 - q}$, $\alpha := \frac{1 - q}{q} = \rho^{-1}$, and $\mathbb{J}_d := \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$.

---

## Part I — Continuous Bridge E1 $\longleftrightarrow$ E2 Inside the $s = -1$ Slice

### 1.1 Exact Smooth Homotopy Between E1 (Nilpotent $Q_P$) and E1 (Diagonal Trace $Q = \operatorname{diag}(q_j)$)

Encoding 1 in [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1 appeared in two superficially different matrix forms: a **diagonal Hermitian trace** $P(x) = \operatorname{Tr}(W_P B_{d, Q}(x))$ over $d + 1$ distinct eigenvalues $q_0, \dots, q_d$ (with Lagrange/Vandermonde weights $W_P$ and Hausdorff measure $\mu_P = \sum w_j \delta_{q_j}$), versus a **single nilpotent matrix entry** $[M_{-1, Q_P}^{\mathrm{zero}}(A_P(x), d)]_{1, d} = P(x)$ with spectrum $\{0\}$. We now prove that these two encodings are the exact $\varepsilon > 0$ and $\varepsilon = 0$ endpoints of a **single smooth, polynomial-in-$\varepsilon$ matrix homotopy** whose functional-calculus limit is literally the passage from **Newton divided differences to Taylor derivatives**.

**Theorem I.1 (Exact nilpotent-to-diagonal matrix homotopy and distributional divided-difference limit; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`).**
*Let $P(x) = \sum_{k=0}^d c_k x^k = \sum_{k=0}^d a_k (x - 1)^k \in \mathbb{R}_{\le d}[x]$ ($d \ge 1$) with normalized Taylor moments $m_k := \frac{a_k}{\binom{d}{k}}$ ($0 \le k \le d$). Fix ANY $d$ distinct nonzero real numbers $\lambda_2, \dots, \lambda_{d+1} \in \mathbb{R} \setminus \{0\}$ (setting $\lambda_1 := 0$), let $J(\varepsilon) := \operatorname{diag}(\varepsilon\lambda_2, \dots, \varepsilon\lambda_{d+1}) + N_d \in M_d(\mathbb{R})$ be the upper-bidiagonal Jordan perturbation ($N_d$ the $d \times d$ superdiagonal shift), and define the $(d+1)\times(d+1)$ rank-1 probe matrix $E_P := a_0 E_{1, 1} + E_{d+1, 1}$.*

1. **(Unique $\varepsilon$-polynomial matrix homotopy with constant output $P(x)$):** *For every $\varepsilon \in \mathbb{R}$, the $d \times d$ column matrix $U(\varepsilon) := \bigl[\mathbf{e}_d,\; J(\varepsilon)\mathbf{e}_d,\; \dots,\; J(\varepsilon)^{d-1}\mathbf{e}_d\bigr]$ is anti-triangular with $1$'s on its anti-diagonal ($\det U(\varepsilon) = (-1)^{d(d-1)/2}$ independently of $\varepsilon$). Hence there exists a **unique** polynomial vector $\mathbf{b}(\varepsilon) = (b_1(\varepsilon), \dots, b_d(\varepsilon))^\top \in \mathbb{R}[\varepsilon]^d$ solving $U(\varepsilon)^\top \mathbf{b}(\varepsilon) = (m_1, \dots, m_d)^\top$ such that the smooth matrix family*
   $$Q(\varepsilon) := \begin{pmatrix} 0 & b_1(\varepsilon) & b_2(\varepsilon) & \cdots & b_d(\varepsilon) \\ 0 & \varepsilon\lambda_2 & 1 & \cdots & 0 \\ \vdots & & \ddots & \ddots & \vdots \\ 0 & & & \varepsilon\lambda_d & 1 \\ 0 & 0 & 0 & \cdots & \varepsilon\lambda_{d+1} \end{pmatrix} \in M_{d+1}(\mathbb{R}[\varepsilon]) \tag{1.1}$$
   *encodes $P(x)$ **identically for every $\varepsilon \in [0, 1]$ and every $x \in \mathbb{R}$**:*
   $$\boxed{\;\operatorname{Tr}\!\Bigl(E_P \cdot B_{d, Q(\varepsilon)}(x)\Bigr) = a_0 + \bigl[B_{d, Q(\varepsilon)}(x)\bigr]_{1,\, d+1} \equiv P(x) \qquad (\forall \varepsilon \in [0, 1],\; \forall x \in \mathbb{R}).\;} \tag{1.2}$$

2. **(Exact endpoint interpolation: Nilpotent $Q(0)$ $\xleftrightarrow{\varepsilon}$ Diagonal Vandermonde Trace $W_P(\varepsilon)$):**
   - *At $\varepsilon = 0$:* $Q(0)$ is **strictly upper-triangular nilpotent** ($Q(0)^{d+1} = 0$, spectrum $\{0\}$) with $b_{d+1-k}(0) = m_k$ ($1 \le k \le d$). *(Analogously, in $x$-coordinates with $d \times d$ bidiagonal $Q_P(\varepsilon)$ having distinct spectrum $\{\varepsilon\lambda_1, \dots, \varepsilon\lambda_d\}$, $[M_{-1, Q_P(\varepsilon)}^{\mathrm{zero}}(xI_d, d)]_{1,d} = \sum_{k=2}^d c_k x^k$ identically in $(x, \varepsilon)$, recovering the exact zero-weight nilpotent matrix $Q_P$ of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(4a) at $\varepsilon = 0$.)*
   - *For every $\varepsilon > 0$:* $Q(\varepsilon)$ has $d + 1$ **strictly distinct eigenvalues** $q_j(\varepsilon) = \varepsilon\lambda_{j+1}$ ($0 \le j \le d$, $q_0(\varepsilon) = 0$), hence is diagonalizable: $Q(\varepsilon) = S(\varepsilon)\,D(\varepsilon)\,S(\varepsilon)^{-1}$ with $D(\varepsilon) = \operatorname{diag}(0, \varepsilon\lambda_2, \dots, \varepsilon\lambda_{d+1})$. Moreover,
     $$\operatorname{Tr}\!\Bigl(E_P\,B_{d, Q(\varepsilon)}(x)\Bigr) = \operatorname{Tr}\!\Bigl(W_P(\varepsilon)\,B_{d, D(\varepsilon)}(x)\Bigr) \qquad (\forall \varepsilon > 0), \tag{1.3}$$
     where the diagonal matrix $W_P(\varepsilon) := \operatorname{diag}\!\bigl((S(\varepsilon)^{-1} E_P S(\varepsilon))_{j, j}\bigr)_{j=0}^d$ coincides **identically** with the unique Lagrange/Vandermonde weight matrix of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(2a)!

3. **(Distributional Newton-divided-difference $\to$ derivative limit as $\varepsilon \to 0^+$):** *For every $\varepsilon > 0$, the discrete signed measure $\mu_{P, \varepsilon} := \sum_{j=0}^d w_j(\varepsilon)\,\delta_{\varepsilon\lambda_{j+1}}$ satisfies $\int f(q)\,d\mu_{P,\varepsilon}(q) = \operatorname{Tr}(E_P\,f(Q(\varepsilon)))$ for all $f \in C^\infty(\mathbb{R})$, and converges in the space of distributions $\mathcal{D}'(\mathbb{R})$ (at exact $O(\varepsilon)$ rate on smooth test functions) to the finite-order derivative functional at $q = 0$:*
   $$\boxed{\;\mu_{P, \varepsilon} = \sum_{j=0}^d w_j(\varepsilon)\,\delta_{\varepsilon\lambda_{j+1}} \;\xrightarrow[\mathcal{D}'(\mathbb{R})]{\varepsilon \to 0^+}\; \mu_{P, 0} := \sum_{k=0}^d \frac{(-1)^k m_k}{k!}\,\delta_0^{(k)}, \qquad \langle \mu_{P, 0}, f \rangle = \sum_{k=0}^d m_k\,\frac{f^{(k)}(0)}{k!}.\;} \tag{1.4}$$

*Proof.*
(1) By block induction on $k \ge 1$, the first row and column of $Q(\varepsilon)^k$ satisfy
$$Q(\varepsilon)^k = \begin{pmatrix} 0 & \mathbf{b}(\varepsilon)^\top J(\varepsilon)^{k-1} \\ \mathbf{0} & J(\varepsilon)^k \end{pmatrix} \qquad (k \ge 1),$$
while $Q(\varepsilon)^0 = I_{d+1}$ has $(1, 1)$-entry $1$ and $(1, d+1)$-entry $0$. Hence $(Q(\varepsilon)^k)_{1, 1} = \delta_{k, 0}$ and $(Q(\varepsilon)^k)_{1, d+1} = \mathbf{b}(\varepsilon)^\top J(\varepsilon)^{k-1}\mathbf{e}_d$ for all $k \ge 1$. Because $J(\varepsilon)$ is upper bidiagonal with $1$'s on its superdiagonal, $J(\varepsilon)^{k-1}\mathbf{e}_d$ has $1$ in coordinate $d + 1 - k$ and $0$ in coordinates $1, \dots, d - k$. Thus $U(\varepsilon)$ is anti-triangular with unit anti-diagonal and constant determinant $(-1)^{d(d-1)/2} = \pm 1$. Solving $U(\varepsilon)^\top \mathbf{b}(\varepsilon) = (m_1, \dots, m_d)^\top$ by back-substitution therefore produces unique polynomials $\mathbf{b}(\varepsilon) \in \mathbb{R}[\varepsilon]^d$ with $(Q(\varepsilon)^k)_{1, d+1} = m_k$ for $1 \le k \le d$. Expanding $B_{d, Q(\varepsilon)}(x) = \sum_{k=0}^d \binom{d}{k} Q(\varepsilon)^k (x - 1)^k$ and applying $\operatorname{Tr}(E_P M) = a_0 M_{1, 1} + M_{1, d+1}$ yields $a_0 + \sum_{k=1}^d \binom{d}{k} m_k (x - 1)^k = P(x)$ identically for all $\varepsilon$, proving (1.2).

(2) At $\varepsilon = 0$, $J(0) = N_d$ gives $U(0)_{i, k} = \delta_{i,\, d+1-k}$, so $b_{d+1-k}(0) = m_k$ and $Q(0)^{d+1} = 0$. For $\varepsilon > 0$, $Q(\varepsilon)$ is upper triangular with $d + 1$ distinct diagonal entries $q_j(\varepsilon) = \varepsilon\lambda_{j+1}$, so it admits a similarity diagonalization $Q(\varepsilon) = S(\varepsilon) D(\varepsilon) S(\varepsilon)^{-1}$. By cyclicity of the trace and diagonality of $B_{d, D(\varepsilon)}(x)$,
$$\operatorname{Tr}\!\bigl(E_P B_{d, Q(\varepsilon)}(x)\bigr) = \operatorname{Tr}\!\bigl(S(\varepsilon)^{-1} E_P S(\varepsilon)\,B_{d, D(\varepsilon)}(x)\bigr) = \sum_{j=0}^d \bigl(S(\varepsilon)^{-1} E_P S(\varepsilon)\bigr)_{j, j}\,\bigl(1 + q_j(\varepsilon)(x - 1)\bigr)^d = P(x).$$
By uniqueness of the Vandermonde solution in [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(2a), the diagonal entries $(S(\varepsilon)^{-1} E_P S(\varepsilon))_{j, j}$ must coincide identically with the Lagrange/Vandermonde weights $w_j(\varepsilon)$, proving (1.3).

(3) For any $f \in C^\infty(\mathbb{R})$ and $\varepsilon > 0$, the matrix functional calculus gives $\langle \mu_{P, \varepsilon}, f \rangle = \operatorname{Tr}(W_P(\varepsilon) f(D(\varepsilon))) = \operatorname{Tr}(E_P f(Q(\varepsilon)))$. Because $Q(\varepsilon) \in M_{d+1}(\mathbb{R}[\varepsilon])$ depends smoothly on $\varepsilon$ down to $\varepsilon = 0$, $f(Q(\varepsilon))$ is continuous (in fact $C^\infty$) in $\varepsilon$ on $[0, 1]$ by Cauchy's integral / Hermite interpolation formula for matrix functions; its $\varepsilon \to 0^+$ limit is
$$\lim_{\varepsilon \to 0^+} \operatorname{Tr}\!\bigl(E_P f(Q(\varepsilon))\bigr) = \operatorname{Tr}\!\bigl(E_P f(Q(0))\bigr) = \sum_{k=0}^d \frac{f^{(k)}(0)}{k!}\,\operatorname{Tr}\!\bigl(E_P Q(0)^k\bigr) = \sum_{k=0}^d m_k\,\frac{f^{(k)}(0)}{k!} = \langle \mu_{P, 0}, f \rangle,$$
proving (1.4). *(Even though individual weights blow up as $w_j(\varepsilon) = O(\varepsilon^{-d})$, their alternating sum is a linear combination of Newton divided differences that converges smoothly at $O(\varepsilon)$ rate to the Taylor derivatives at $q = 0$!)* $\blacksquare$

*Exact symbolic & numerical witnesses (`verify_poly_encoding_unification_5d.py` Part I.1a, Checks #01–#08):* Verified symbolically in `SymPy` for $P_3(x) = 1 + 2x - x^2 + 3x^3$ ($d=3$) and $P_4(x) = 2 - 3x + 5x^2 - x^3 + 4x^4$ ($d=4$), plus the direct $3 \times 3$ $Q_P(\varepsilon)$ homotopy to Thm. II.1(4a). Distributional test on $f(q) = e^{2q}$ for $P_3$ gives $|\langle \mu_{P_3, \varepsilon} - \mu_{P_3, 0}, e^{2q}\rangle| = 1.20 \times 10^{-5}$ ($\varepsilon = 10^{-6}$), $1.20 \times 10^{-8}$ ($\varepsilon = 10^{-9}$), and $1.20 \times 10^{-11}$ ($\varepsilon = 10^{-12}$) — exact $O(\varepsilon)$ convergence.

---

### 1.2 Exact Bridge Between E1 (Matrix-Rank) and E2 (Root-Fold): Spectral/Fredholm Determinant & Companion–Vieta Map

How do we pass continuously inside the $s = -1$ slice from **matrix coefficients (E1)** to **root-factorization folds over $\mathbb{C}, \mathbb{H}, \mathbb{O}$ (E2)**? The link is an **exact algebraic identity** converting the Fredholm determinant of ANY matrix $U$ directly into the $A_{-1, q}^{\mathrm{zero}}$-fold of its spectrum, combined with the companion matrix $C_P$ and the Vieta covering map.

**Theorem I.2 (Spectral/Fredholm determinant $\leftrightarrow A_{-1, q}^{\mathrm{zero}}$-fold identity, Companion–Vieta diffeomorphism, discriminant wall, and hypercomplex lifts; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
1. **(Exact Fredholm/spectral determinant $\leftrightarrow$ Strip-1 fold identity):** *For **every** matrix $U \in M_d(\mathbb{C})$ with eigenvalues $\lambda_1(U), \dots, \lambda_d(U) \in \mathbb{C}$ (counted with algebraic multiplicity) and **every** $q \in \mathbb{C}^\times$ (extending holomorphically to $q = 0$):*
   $$\boxed{\;\frac{\det(I_d + q U) - 1}{q} = \bigoplus_{k=1}^d{}_{\!(-1, q)}\,\lambda_k(U) = \sum_{k=1}^d q^{k-1}\,\operatorname{Tr}\!\bigl(\Lambda^k U\bigr), \qquad \lim_{q \to 0} \frac{\det(I_d + q U) - 1}{q} = \operatorname{Tr}(U) = \sum_{k=1}^d \lambda_k(U).\;} \tag{1.5}$$

2. **(Exact E1 $\longleftrightarrow$ E2 Companion–Vieta Bridge):** *Let $P(x) = x^d + \sum_{k=0}^{d-1} c_k x^k = \prod_{k=1}^d (x - r_k) \in \mathbb{C}[x]$ be any monic polynomial with companion matrix $C_P \in M_d(\mathbb{C})$ ($\det(x I_d - C_P) = P(x)$). Setting $U_P(x) := (x - q^{-1})I_d - C_P$ yields the **exact E1 $\leftrightarrow$ E2 identity***
   $$\boxed{\;\underbrace{\frac{\det\!\bigl(I_d + q\,U_P(x)\bigr) - 1}{q}}_{\text{E1 matrix determinant in } C_P(\mathbf{c})} = q^{d-1} P(x) - \frac{1}{q} = \underbrace{\bigoplus_{k=1}^d{}_{\!(-1, q)}\!\left(x - r_k - \frac{1}{q}\right)}_{\text{E2 } A_{-1,q}^{\mathrm{zero}}\text{-root fold}} \qquad (\forall q \in \mathbb{C}^\times,\; \forall x \in \mathbb{C}).\;} \tag{1.6}$$
   *Since both $Q_P$ (E1 nilpotent), $W_P$ (E1 diagonal trace), and $C_P$ are explicit affine-linear bijections of the coefficient vector $\mathbf{c} = (c_0, \dots, c_{d-1}) \in \mathbb{C}^d$, the transition E1 $\longleftrightarrow$ E2 is governed globally by the **Vieta quotient homeomorphism** $\mathcal{V} : \mathbb{C}^d / S_d \xrightarrow{\sim} \mathbb{C}^d$, whose Jacobian on $\mathbb{C}^d$ satisfies*
   $$\det D\mathcal{V}(r_1, \dots, r_d) = \pm \prod_{1 \le i < j \le d} (r_j - r_i), \qquad \bigl(\det D\mathcal{V}\bigr)^2 = \Delta(P). \tag{1.7}$$
   - **Smooth bridge (`[PROVED]`):** *On the complement of the **discriminant hypersurface** $\Sigma_\Delta := \{\mathbf{c} \in \mathbb{C}^d : \Delta(P) = 0\}$, $\mathcal{V}$ is a holomorphic $d!$-sheeted covering map, so **E1 $\longleftrightarrow$ E2 is a local $C^\omega$ biholomorphism**.*
   - **Sharp branching wall (`[NULL]`):** *At $\Sigma_\Delta$, $\mathcal{V}^{-1}$ loses differentiability (developing a $1/m$-root Puiseux branch point at an $m$-fold colliding root), with nontrivial monodromy group $S_d$ on loops encircling $\Sigma_\Delta$.*

3. **(Continuous hypercomplex lift $\mathbb{C} \hookrightarrow \mathbb{H} \hookrightarrow \mathbb{O}$ along $S^2$, $\mathcal{O}_\gamma$, and Paper 8's bilinear pencil $\star_{q_{\mathrm{alg}}}$):**
   - *For every irreducible real quadratic $x^2 + p x + c = (x - \alpha)^2 + \beta^2$ ($\beta > 0$), the binary E2 fold lifts continuously from $\mathbb{C}$ to $\mathbb{H}$ and $\mathcal{O}_\gamma$ ($\gamma \in [-1, 0]$) along the entire $2$-sphere $S^2 \subset \operatorname{Im}\mathbb{H} \subset \operatorname{Im}\mathcal{O}_\gamma$: with $\mathbf{n}(\theta, \phi) = \cos\theta\,\mathbf{i} + \sin\theta\cos\phi\,\mathbf{j} + \sin\theta\sin\phi\,\mathbf{k}$,*
     $$(x - (\alpha + \beta\mathbf{n}) - q^{-1}) \oplus_{q;\,\mathcal{O}_\gamma} (x - (\alpha - \beta\mathbf{n}) - q^{-1}) \equiv q\bigl((x - \alpha)^2 + \beta^2\bigr) - \frac{1}{q} \qquad (\forall \theta, \phi, \gamma). \tag{1.8}$$
   - *Across Paper 8's continuous bilinear algebra pencil $\star_{q_{\mathrm{alg}}} = (1 - q_{\mathrm{alg}})\star_0 + q_{\mathrm{alg}}\star_1$ ($q_{\mathrm{alg}} \in [0, 1]$, [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md) §2.3–2.4) connecting associative dual quaternions $\mathbb{H}[\varepsilon]/(\varepsilon^2)$ ($q_{\mathrm{alg}} = 0$) to octonions $\mathbb{O}$ ($q_{\mathrm{alg}} = 1$), the cubic E2 fold $u_k = x - r_k - q^{-1}$ ($x \in \mathbb{R}$) interpolates smoothly from **zero parenthesization defect** at $q_{\mathrm{alg}} = 0$ to the octonionic associator defect $-q^2[r_1, r_2, r_3]_{\mathbb{O}}$ at $q_{\mathrm{alg}} = 1$ via an exact polynomial of degree $\le 2$ in $q_{\mathrm{alg}}$ (and linearly in $\gamma$ along Cayley–Dickson $\mathcal{O}_\gamma$).*

*Proof.*
(1) Over $\mathbb{C}$, $U$ is upper-triangularizable ($U = T R T^{-1}$ with diagonal $\lambda_1, \dots, \lambda_d$), so $\det(I_d + q U) = \prod_{k=1}^d (1 + q\lambda_k) = 1 + \sum_{k=1}^d q^k e_k(\lambda_1, \dots, \lambda_d) = 1 + \sum_{k=1}^d q^k \operatorname{Tr}(\Lambda^k U)$. By the multiplicative homomorphism identity $1 + q(u \oplus_q v) = (1 + q u)(1 + q v)$ of $A_{-1, q}^{\mathrm{zero}}$, $1 + q\bigoplus_{k=1}^d{}_{\!(-1, q)}\lambda_k = \prod_{k=1}^d (1 + q\lambda_k) = \det(I_d + q U)$. Subtracting $1$ and dividing by $q$ yields (1.5), whose $q \to 0$ limit is $e_1(\lambda_1, \dots, \lambda_d) = \operatorname{Tr}(U)$.

(2) Substituting $U_P(x) = (x - q^{-1})I_d - C_P$ gives $I_d + q U_P(x) = q(x I_d - C_P)$, whose determinant is $q^d \det(x I_d - C_P) = q^d P(x)$ and whose eigenvalues are $\lambda_k(U_P(x)) = x - r_k - q^{-1}$; inserting into (1.5) proves (1.6). The map $\mathcal{V}: (r_1, \dots, r_d) \mapsto ((-1)^d e_d, \dots, -e_1)$ has classical Jacobian determinant $\pm \prod_{i < j}(r_j - r_i)$ (a homogeneous antisymmetric polynomial of degree $\binom{d}{2}$ with leading coefficient $\pm 1$), proving (1.7) and the local biholomorphism off $\Sigma_\Delta = \{\Delta(P) = 0\}$.

(3) Since $\mathbb{H} \hookrightarrow \mathcal{O}_\gamma$ as a subalgebra for every $\gamma \in \mathbb{R}$, $\mathbf{n}(\theta, \phi)^2 = -1$ holds independently of $\gamma$, giving (1.8). For $x \in \mathbb{R}$, $(u_1 \oplus_{q;\star} u_2) \oplus_{q;\star} u_3 - u_1 \oplus_{q;\star}(u_2 \oplus_{q;\star} u_3) = q^2[u_1, u_2, u_3]_\star = -q^2[r_1, r_2, r_3]_\star$ (as real scalars lie in the nucleus of every unital bilinear pencil $\star_{q_{\mathrm{alg}}}$ and of $\mathcal{O}_\gamma$). By [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md) Thm. 1.2, $[r_1, r_2, r_3]_{q_{\mathrm{alg}}}$ is exact quadratic in $q_{\mathrm{alg}}$ and vanishes identically at $q_{\mathrm{alg}} = 0$. $\blacksquare$

*(Symbolically verified in `verify_poly_encoding_unification_5d.py` Part I.1b, Checks #09–#18: Fredholm determinant & companion–Vieta identities for $d = 2, 3, 4$; $S^2$ invariance in $\mathcal{O}_\gamma$; $\mathcal{O}_\gamma$ defect $+2\gamma q^2 e_3$ on $(e_4, e_5, e_2)$; bilinear pencil $\star_{q_{\mathrm{alg}}}$ defect $-2q_{\mathrm{alg}}q^2 e_7$ on $(1+e_1, 2+e_2, 3+e_4)$ and $-2q_{\mathrm{alg}}^2 q^2 e_3$ on $(e_4, e_5, e_2)$.)*

---

## Part II — Continuous Bridge E3($s = -1$) $\longleftrightarrow$ E3($s = +1$): The Global $(s, \gamma)$-Homotopy of 5D Rank Profiles $r_P^{(s, \gamma)}(x)$

Encoding 1 and Encoding 2 live strictly on the algebraic Picard slice $s = -1$, whereas Encoding 4 lives strictly on Construction A $s = +1$. We now prove that **Encoding 3 (the 5D jet rank-profile $r_P^{(s,\gamma)}(x) \in \mathbb{J}_d$)** forms a **global, singularity-free $C^\omega$ real-analytic bridge** across the entire $s \in (-\infty, +\infty)$ axis and across the gauge homotopy $\gamma \in [0, 1]$ — AND that at the Box–Cox Picard endpoint $(s, \gamma) = (-1, 0)$, the 5D rank profile **collapses identically to an affine-linear copy of $P(x)$ itself**, tying E3 directly to E1/E2 in one single algebraic line!

### 2.1 Universal Monotonicity Lemma Across All $(s, q) \in \mathbb{R} \times (0, 1)$

**Lemma II.1 (Universal Box–Cox rank monotonicity across all $s \in \mathbb{R}$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*For every $s \in \mathbb{R}$, every $q \in (0, 1)$, and every $t > 0$, define $h_{s, q}(t) := \partial_q \ln \Phi'_{s, q}(t) = \frac{t^{-s} - 1}{s((1 - q) + q t^{-s})}$ (with smooth $s = 0$ value $h_{0, q}(t) = -\ln t$).*
1. *For ALL $(s, q, t) \in \mathbb{R} \times (0, 1) \times (0, \infty)$,*
   $$\boxed{\;\frac{\partial}{\partial t}\,h_{s, q}(t) = -\frac{t^{-s - 1}}{\bigl((1 - q) + q t^{-s}\bigr)^2} < 0,\;} \tag{2.1}$$
   *and hence $h_{s, q}(t) > 0$ for all $t \in (0, 1)$, $h_{s, q}(1) = 0$, and $h_{s, q}(t) < 0$ for all $t \in (1, \infty)$.*
2. *Consequently, for **every** $s \in \mathbb{R}$, **every** $q \in (0, 1)$, and **every** $(a, b) \in \mathbb{R}_{>0}^2$ for which $y := A_{s, q}^{\mathrm{BC}}(a, b) > 0$ exists:*
   $$\boxed{\;\operatorname{sgn}\!\Bigl(\partial_q A_{s, q}^{\mathrm{BC}}(a, b)\Bigr) = \operatorname{sgn}\!\bigl((a - 1)(b - 1)\bigr).\;} \tag{2.2}$$
   *In particular, the Box–Cox Strip-1 stationary locus is **exactly** $\mathcal{L}_1^{\mathrm{BC}} = \{(a, b) : (a - 1)(b - 1) = 0\}$ **independently of $s \in \mathbb{R}$**!*

*Proof.*
(1) For $s \neq 0$, putting $u := t^{-s} > 0$ ($du/dt = -s t^{-s-1}$) gives
$$\frac{\partial}{\partial t}\left(\frac{u - 1}{s((1 - q) + q u)}\right) = \frac{1}{s((1 - q) + q u)^2}\cdot(-s t^{-s-1}) = -\frac{t^{-s-1}}{((1 - q) + q t^{-s})^2} < 0;$$
at $s = 0$, $\frac{d}{dt}(-\ln t) = -t^{-1}$ matches (2.1) identically. Since $h_{s,q}(1) = 0$, $h_{s,q}$ is strictly positive on $(0, 1)$ and strictly negative on $(1, \infty)$.

(2) Differentiating $\Phi_{s, q}^{\mathrm{BC}}(y) = \Phi_{s, q}^{\mathrm{BC}}(a) + \Phi_{s, q}^{\mathrm{BC}}(b)$ with respect to $q$ gives
$$\Phi'_{s, q}(y)\,\partial_q A_{s, q}^{\mathrm{BC}}(a, b) = \partial_q \Phi_{s, q}^{\mathrm{BC}}(a) + \partial_q \Phi_{s, q}^{\mathrm{BC}}(b) - \partial_q \Phi_{s, q}^{\mathrm{BC}}(y) = \int_1^a h\,d\mu + \int_1^b h\,d\mu - \int_1^y h\,d\mu,$$
where $d\mu(t) := \Phi'_{s, q}(t)\,dt > 0$ and $h := h_{s, q}$. If $a = 1$ or $b = 1$, $A_{s, q}^{\mathrm{BC}}(a, b) \equiv b$ or $a$ has zero derivative. Otherwise, by symmetry of $(a, b)$:
- *Case $a \ge b > 1$:* Then $1 < b \le a < y$ and $\mu([1, b]) = \Phi^{\mathrm{BC}}(b) = \Phi^{\mathrm{BC}}(y) - \Phi^{\mathrm{BC}}(a) = \mu([a, y]) > 0$. Since $h$ is strictly decreasing, $\int_1^b h\,d\mu > h(b)\mu([1, b]) \ge h(a)\mu([a, y]) > \int_a^y h\,d\mu$, so $\Phi'(y)\partial_q A^{\mathrm{BC}} = \int_1^b h\,d\mu - \int_a^y h\,d\mu > 0$.
- *Case $0 < a \le b < 1$:* Then $0 < y < a \le b < 1$ and $\mu([y, a]) = \mu([b, 1]) > 0$. By strict decrease of $h$, $\int_y^a h\,d\mu > \int_b^1 h\,d\mu$, so $\Phi'(y)\partial_q A^{\mathrm{BC}} = \int_y^a h\,d\mu - \int_b^1 h\,d\mu > 0$.
- *Case $0 < b < 1 < a$:* Then $b < y < a$. If $1 \le y < a$, $\mu([y, a]) = \mu([b, 1]) > 0$ and $\int_y^a h\,d\mu < \int_b^1 h\,d\mu \implies \Phi'(y)\partial_q A^{\mathrm{BC}} = \int_y^a h\,d\mu - \int_b^1 h\,d\mu < 0$. If $b < y < 1$, $\mu([1, a]) = \mu([b, y]) > 0$ and $\int_1^a h\,d\mu < \int_b^y h\,d\mu \implies \Phi'(y)\partial_q A^{\mathrm{BC}} = \int_1^a h\,d\mu - \int_b^y h\,d\mu < 0$.
In every case, $\operatorname{sgn}(\partial_q A_{s,q}^{\mathrm{BC}}(a,b)) = \operatorname{sgn}((a-1)(b-1))$. $\blacksquare$

---

### 2.2 Global $C^\omega$ $(s, \gamma)$-Homotopy Theorem & Exact Affine Box–Cox $s = -1$ Collapse

**Theorem II.1 (Global $C^\omega$ $(s, \gamma)$-homotopy of 5D rank profiles and exact Box–Cox $s = -1$ affine collapse; `[PROVED]` + `[NUMERICAL]` to 65 dps).**
*Let $P(x) = \sum_{k=0}^d c_k x^k \in \mathbb{J}_d$ be ANY degree-$d$ polynomial with $c_0 > 0$, and consider the 2-parameter family of generators $\Phi_{s, q}^{(\gamma)}(x) = \int_1^x \Phi'_{s, q}(t)\,dt + \gamma(1 - q)$ for $(s, \gamma) \in \mathbb{R} \times [0, 1]$ (connecting Box–Cox gauge $\gamma = 0$ to canonical $+ \to \times$ gauge $\gamma = 1$).*

1. **(Exact Box–Cox $s = -1$ affine-linear law — direct 1-line link E3 $\longleftrightarrow$ E1/E2):** *At $(s, \gamma) = (-1, 0)$, for **every** base $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1^{\mathrm{BC}}$ (i.e. $a \neq 1, b \neq 1$), the implicit 5D Strip-1 equation $\Phi_{-1, q}^{\mathrm{BC}}(P(x)) = \Phi_{-1, q}^{\mathrm{BC}}(a) + \Phi_{-1, q}^{\mathrm{BC}}(b)$ linearizes identically upon dividing by $q \neq 0$, yielding an **EXACT AFFINE-LINEAR POLYNOMIAL IN $P(x)$ ITSELF**:*
   $$\boxed{\;r_P^{(-1, \mathrm{BC})}(x) = 1 + q_P^{(-1, \mathrm{BC})}(x) = 1 + \frac{P(x) - (a + b - 1)}{(a - 1)(b - 1)} \qquad (\text{zero poles, exact degree } d!).\;} \tag{2.3}$$
   *Choosing the **universal Box–Cox base** $(a, b) := \bigl(c_0 + 1,\; \frac{c_0}{c_0 + 2}\bigr)$ places $c_0$ at the exact arithmetic midpoint of $(ab, a + b - 1)$ and fixes the **$c_0$-independent base rank** $r_P^{(-1, \mathrm{BC})}(0) = \frac{3}{2}$ ($q_0 = \frac{1}{2}$) for **every** $c_0 > 0$!*

2. **(Global singularity-free $C^\omega$ 2-parameter homotopy across $(s, \gamma) \in \mathbb{R} \times [0, 1]$):** *With the universal base $(a, b) = \bigl(c_0 + 1,\; \frac{c_0}{c_0 + 2}\bigr)$, the residual $F^{(\gamma)}(s, q; c_0) := \Phi_{s, q}^{(\gamma)}(c_0) - \Phi_{s, q}^{(\gamma)}(a) - \Phi_{s, q}^{(\gamma)}(b)$ satisfies $F^{(\gamma)}(s, 0; c_0) < 0 < F^{(\gamma)}(s, 1; c_0)$ and **strictly positive Jacobian** $\partial_q F^{(\gamma)}(s, q; c_0) > 0$ everywhere on $\mathbb{R} \times (0, 1) \times [0, 1]$. Consequently, there exists a **unique** 5D jet rank-profile*
   $$(s, \gamma) \in (-\infty, +\infty) \times [0, 1] \;\longmapsto\; r_P^{(s, \gamma)}(x) = 1 + Q_P^{(s, \gamma)}(x) \in \mathbb{J}_d\bigl((0, 1)\bigr)$$
   *solving $\Phi_{s, Q}^{\mathbb{J}_d, (\gamma)}(P) = \Phi_{s, Q}^{\mathbb{J}_d, (\gamma)}(a) + \Phi_{s, Q}^{\mathbb{J}_d, (\gamma)}(b)$, which is **jointly $C^\omega$ real-analytic** across the entire strip $\mathbb{R} \times [0, 1]$ — passing smoothly through the removable $s = 0$ Box–Cox seam and uniting all six canonical/Box–Cox landmarks:*

   | Landmark $(s, \gamma)$ | Governing 5D Jet Equation in $\mathbb{J}_d$ | Analytic Form of $q_P(x) = r_P(x) - 1$ |
   |---|---|---|
   | $(-1, 0)$ Box–Cox Picard | $(1-q) + q P = ((1-q)+qa)((1-q)+qb)$ | **Exact affine polynomial:** $q_P = \frac{P(x) - (a+b-1)}{(a-1)(b-1)}$ |
   | $(0, 0)$ Box–Cox seam | $P(x)^{1-q} = a^{1-q} + b^{1-q} - 1$ | Implicit power-mean jet profile |
   | $(+1, 0)$ Box–Cox Constr. A | $(1-q)(P-1) + q\ln P = (1-q)(a+b-2) + q\ln(ab)$ | **1-line log quotient:** $q_P = \frac{a+b-1-P}{(a+b-1-P)+\ln(P/(ab))}$ |
   | $(-1, 1)$ Canonical Picard | $(1-q) + q P = e^{q(1-q)}((1-q)+qa)((1-q)+qb)$ | Implicit exponential-algebraic jet profile |
   | $(0, 1)$ Canonical seam | $P(x)^{1-q} - a^{1-q} - b^{1-q} = -q(2 - q)$ | Implicit power-mean jet profile |
   | $(+1, 1)$ Canonical Constr. A (**E3**) | $(1-q)P + q\ln P = (1-q)(a+b) + q\ln(ab)$ | **1-line log quotient:** $q_P = \frac{a+b-P}{(a+b-P)+\ln(P/(ab))}$ |

3. **(Global canonical-gauge $s$-homotopy at universal base $(\frac{1}{2}, c_0)$):** *Working directly in canonical gauge ($\gamma = 1$) with the universal base $(a, b) = (\frac{1}{2}, c_0)$ of [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.1(3), $F^{(1)}(s, q_0; c_0) = -\Phi_{s, q_0}^{\mathrm{can}}(\frac{1}{2})$ is **independent of $c_0 > 0$** and obeys $\partial_q F^{(1)}(s, q; c_0) = 1 + \int_{1/2}^1 \partial_q \Phi'_{s, q}(t)\,dt > 1$ for **every** $(s, q) \in \mathbb{R} \times (0, 1)$, guaranteeing a global $C^\omega$ canonical homotopy $s \in (-\infty, +\infty) \mapsto r_P^{(s, \mathrm{can})}(x) \in \mathbb{J}_d$ for **every** $P$ with $c_0 > 0$!*

*Proof.*
(1) At $(s, \gamma) = (-1, 0)$, $\Phi_{-1, q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln(1 + q(x - 1))$, so exponentiating $q\,\Phi_{-1,q}^{\mathrm{BC}}(P) = q(\Phi_{-1,q}^{\mathrm{BC}}(a) + \Phi_{-1,q}^{\mathrm{BC}}(b))$ gives
$$1 + q(P - 1) = \bigl(1 + q(a - 1)\bigr)\bigl(1 + q(b - 1)\bigr) = 1 + q(a + b - 2) + q^2(a - 1)(b - 1).$$
Subtracting $1$ and dividing by $q \neq 0$ (which extends smoothly to $q = 0$) gives $P - 1 = (a + b - 2) + q(a - 1)(b - 1)$, i.e. (2.3). At $(a, b) = (c_0 + 1, \frac{c_0}{c_0 + 2})$, $a + b - 1 = c_0 + \frac{c_0}{c_0 + 2}$ and $(a - 1)(b - 1) = -\frac{2c_0}{c_0 + 2}$, so $q_P^{(-1, \mathrm{BC})}(0) = \frac{-c_0/(c_0+2)}{-2c_0/(c_0+2)} = \frac{1}{2}$.

(2) **Joint real-analyticity through $s = 0$:** For all $t > 0$ and $q \in (0, 1)$, $\ln \Phi'_{s, q}(t) = \frac{1}{s} K_q(-s\ln t)$, where $K_q(z) := \ln((1 - q) + q e^z)$ is the cumulant generating function of $\mathrm{Bern}(q)$, holomorphic on $\{|\operatorname{Im} z| < \pi\}$ with $K_q(0) = 0$. Therefore $\frac{1}{s}K_q(-s\ln t) = \sum_{n=1}^\infty \frac{\kappa_n(\mathrm{Bern}(q))}{n!}(-1)^n (\ln t)^n s^{n-1}$ is jointly $C^\omega$ on $\mathbb{R} \times (0, 1) \times (0, \infty)$ (smoothly removing the $s = 0$ coordinate singularity), and hence $\Phi_{s, q}^{(\gamma)}(x)$ is jointly $C^\omega$ on $\mathbb{R} \times (0, 1) \times (0, \infty) \times \mathbb{R}$.

**Global strict positivity of $\partial_q F^{(\gamma)}(s, q; c_0)$:** At $(a, b) = (c_0 + 1, \frac{c_0}{c_0 + 2})$, we have $0 < b < 1 < a$ AND $b < c_0 < a$ for every $c_0 > 0$. By Lemma II.1(1), $h_{s,q}(t) > 0$ on $(0, 1)$ and $h_{s,q}(t) < 0$ on $(1, \infty)$:
- If $c_0 \ge 1$ ($b < 1 \le c_0 < a$): $\partial_q F^{(\gamma)}(s, q; c_0) = \int_1^{c_0} h\,d\mu - \int_1^a h\,d\mu - \int_1^b h\,d\mu + \gamma = \int_b^1 h\,d\mu - \int_{c_0}^a h\,d\mu + \gamma > 0$ (sum of two strictly positive integrals plus $\gamma \ge 0$!).
- If $0 < c_0 < 1$ ($b < c_0 < 1 < a$): $\partial_q F^{(\gamma)}(s, q; c_0) = \int_b^{c_0} h\,d\mu - \int_1^a h\,d\mu + \gamma > 0$ (again sum of two strictly positive integrals plus $\gamma \ge 0$!).
At the endpoints, $F^{(\gamma)}(s, 0; c_0) = -\frac{c_0}{c_0 + 2} - \gamma < 0$ and $F^{(\gamma)}(s, 1; c_0) = \ln\frac{c_0 + 2}{c_0 + 1} > 0$. Thus $F^{(\gamma)}(s, q_0; c_0) = 0$ has a unique root $q_0(s, \gamma) \in (0, 1)$ with $\partial_q F^{(\gamma)} > 0$. In the jet ring $\mathbb{J}_d$, the $\varepsilon^k$-component of $\Phi_{s, Q}^{\mathbb{J}_d,(\gamma)}(P) - \Phi_{s, Q}^{\mathbb{J}_d,(\gamma)}(a) - \Phi_{s, Q}^{\mathbb{J}_d,(\gamma)}(b) = 0$ is lower-triangular in $(q_0, q_1, \dots, q_d)$ with EVERY diagonal entry equal to $\partial_q F^{(\gamma)}(s, q_0; c_0) > 0$; by the real-analytic Implicit Function Theorem, $(s, \gamma) \mapsto Q_P^{(s, \gamma)}(\varepsilon) \in \mathbb{J}_d$ is globally $C^\omega$ on $\mathbb{R} \times [0, 1]$. The six landmark equations follow by direct integration at $s \in \{-1, 0, +1\}$.

(3) At $(a, b) = (\frac{1}{2}, c_0)$ in canonical gauge ($\gamma = 1$), $\Phi_{s, q}^{\mathrm{can}}(c_0)$ cancels identically, leaving $F^{(1)}(s, q; c_0) = -\Phi_{s, q}^{\mathrm{can}}(\frac{1}{2}) = \int_{1/2}^1 \Phi'_{s, q}(t)\,dt - (1 - q)$. Since $h_{s,q}(t) > 0$ on $(\frac{1}{2}, 1)$ by Lemma II.1(1), $\partial_q F^{(1)}(s, q; c_0) = 1 + \int_{1/2}^1 h_{s,q}(t)\Phi'_{s,q}(t)\,dt > 1 > 0$ for all $(s, q) \in \mathbb{R} \times (0, 1)$, with $F^{(1)}(s, 0) = -\frac{1}{2} < 0 < \ln 2 = F^{(1)}(s, 1)$, yielding a global $C^\omega$ canonical $s$-homotopy across all $s \in \mathbb{R}$. $\blacksquare$

#### Explicit 65-Digit Verification of the Smooth $s$-Homotopy on $P(x) = 1 + 2x - x^2 + 3x^3$ (`[NUMERICAL]`)

From [`verify_poly_encoding_unification_5d.py`](file:///D:/Math/operator_theory/scratch/verify_poly_encoding_unification_5d.py) Part II (Checks #19–#28; working precision 65 dps, jet residuals $\le 1.90 \times 10^{-65}$ everywhere):

**Box–Cox gauge ($\gamma = 0$) at universal base $(a, b) = (2, \frac{1}{3})$:**

| $s$ | $r_0(s) = 1 + q_0(s)$ | $r_1(s)$ | $r_2(s)$ | $r_3(s)$ | $\partial_q F$ | Jet residual |
|---|---|---|---|---|---|---|
| **$-1.00$** *(exact affine)* | $1.50000000000$ ($=\frac{3}{2}$) | $-3.00000000000$ | $+1.50000000000$ | $-4.50000000000$ | $0.6667$ | $7.12 \times 10^{-66}$ |
| $-0.50$ | $1.48872036927$ | $-2.86381427967$ | $+1.70387126814$ | $-8.93712169796$ | $0.6984$ | $1.90 \times 10^{-65}$ |
| **$0.00$** *(Box–Cox seam)* | $1.47669473115$ | $-2.76902019882$ | $+1.94571038032$ | $-11.8639946646$ | $0.7223$ | $4.75 \times 10^{-66}$ |
| $+0.50$ | $1.46410581249$ | $-2.71723368325$ | $+2.23463379930$ | $-13.5431166904$ | $0.7360$ | $2.37 \times 10^{-66}$ |
| **$+1.00$** *(log quotient)* | $1.45118304890$ | $-2.70709829341$ | $+2.57494600840$ | $-14.2389546209$ | $0.7388$ | $2.37 \times 10^{-66}$ |

*(Smoothness across the $s = 0$ seam: left/right difference quotients at $h = 10^{-6}$ agree to $|\Delta_+ r - \Delta_- r| = 4.99 \times 10^{-6} = O(h)$; endpoints match exact closed formulas to $9.50 \times 10^{-65}$ at $s = -1$, $1.38 \times 10^{-64}$ at $s = 0$, and $5.13 \times 10^{-64}$ at $s = +1$.)*

**Canonical $+ \to \times$ gauge ($\gamma = 1$) at universal base $(a, b) = (\frac{1}{2}, 1)$:**

| $s$ | $r_0(s) = 1 + q_0(s)$ | $r_1(s)$ | $r_2(s)$ | $r_3(s)$ | $\partial_q F$ | Jet residual |
|---|---|---|---|---|---|---|
| **$-1.00$** *(canonical Picard)* | $1.43600676887$ | $-1.70514134675$ | $+1.41701559287$ | $-6.19873974085$ | $1.1729$ | $1.90 \times 10^{-65}$ |
| $-0.50$ | $1.43199719502$ | $-1.69562552023$ | $+1.43795206751$ | $-6.39074835333$ | $1.1795$ | $1.90 \times 10^{-65}$ |
| **$0.00$** *(canonical seam)* | $1.42780471398$ | $-1.68743141588$ | $+1.46627308878$ | $-6.58652862574$ | $1.1852$ | $0.00$ |
| $+0.50$ | $1.42347435561$ | $-1.68089091845$ | $+1.50102953260$ | $-6.77934077320$ | $1.1898$ | $4.75 \times 10^{-66}$ |
| **$+1.00$** *(E3 Constr. A)* | $1.41905978420$ | $-1.67623913679$ | $+1.54056397932$ | $-6.96317330769$ | $1.1931$ | $0.00$ |

*(Plus full 2-parameter grid $(s, \gamma) \in \{-1, 0, +1\} \times \{0, 0.5, 1\}$ at $(2, \frac{1}{3})$ verified with all residuals $< 10^{-50}$ and $\partial_q F > 0$.)*

---

## Part III — Continuous Bridge E3 $\longleftrightarrow$ E4 (Inside $s = +1$) & the $s = +1 \leftrightarrow s = -1$ Polynomiality Mirror Wall

### 3.1 Exact Borel Lie-Group Lax Flow, Infinitesimal Generators $L_d(q), \widetilde{L}_d(q)$, and Scaling PDE of E4's Stirling Matrix $T_d(q)$

Let $T_d(q) \in B_d^-(\mathbb{R}) \subset GL_d(\mathbb{R})$ ($q \in [0, 1)$) be the $d \times d$ lower-triangular change-of-basis matrix mapping monomials $\mathbf{y} = (y, y^2, \dots, y^d)^\top$ to Construction A's higher potential basis $\mathbf{\Psi}_q = (\Psi^{(0)}_{1, q}(y), \dots, \Psi^{(d-1)}_{1, q}(y))^\top$:
$$\bigl(T_d(q)\bigr)_{n, k} = a_{n-1, k}\,(1 - q)^{k-1}\,q^{n - k} \quad (1 \le k \le n \le d), \qquad a_{m, k} = \frac{1}{(k-1)!}\sum_{j=1}^k \frac{(-1)^{j-1}\binom{k-1}{j-1}}{j^{m-k+2}},$$
with unsigned Stirling-1 inverse $(T_d(q)^{-1})_{n, k} = \frac{n}{(1-q)^{n-1}} (-1)^{n-k} |s(n, n+1-k)| q^{n-k}$ ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.4). Define the constant combinatorial matrix $A_d \in B_d^-(\mathbb{Q})$ by $(A_d)_{n, k} := a_{n-1, k}$ (so $(A_d^{-1})_{n, k} = n(-1)^{n-k}|s(n, n+1-k)|$) and the degree-grading operator $N_d := \operatorname{diag}(0, 1, 2, \dots, d - 1)$.

**Theorem III.1 (Borel Lie-group Lax flow of $T_d(q)$, exact rational logarithmic derivatives, exact $\Psi^{(m)}_{1,q}$ PDE/ODE, and E3 $\longleftrightarrow$ E4 bridge; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*For every $d \ge 1$ and $q \in (0, 1)$, set $\rho := \frac{q}{1 - q} \in (0, \infty)$ and $\alpha := \frac{1 - q}{q} = \rho^{-1}$.*

1. **(Exact Borel-group adjoint factorization & Lax equation):** *$T_d(q)$ factors identically as a diagonal scaling times a 1-parameter adjoint orbit of the constant Stirling matrix $A_d$ inside the lower-triangular Borel Lie group $B_d^-(\mathbb{R})$:*
   $$\boxed{\;T_d(q) = q^{N_d}\,A_d\,\alpha^{N_d} = (1 - q)^{N_d}\,\widehat{T}_d(\rho), \qquad \widehat{T}_d(\rho) := \rho^{N_d}\,A_d\,\rho^{-N_d} = \operatorname{Ad}_{\exp((\ln\rho) N_d)}(A_d),\;} \tag{3.1}$$
   *where the rescaled matrix $\widehat{T}_d(\rho)$ evolves along the **exact Lax equation** in $t := \ln\rho \in (-\infty, +\infty)$:*
   $$\boxed{\;\frac{d}{dt}\widehat{T}_d(e^t) = \rho\,\frac{d}{d\rho}\widehat{T}_d(\rho) = \bigl[N_d,\; \widehat{T}_d(\rho)\bigr].\;} \tag{3.2}$$

2. **(Exact rational infinitesimal generators $L_d(q), \widetilde{L}_d(q)$ — regular at $q = 0$!):** *Define the two strictly lower-triangular constant rational matrices $G_d := [N_d, A_d] A_d^{-1} = N_d - A_d N_d A_d^{-1}$ and $H_d := A_d^{-1}[N_d, A_d] = A_d^{-1} N_d A_d - N_d \in \mathfrak{n}_d(\mathbb{Q})$. Then the right and left logarithmic derivatives of $T_d(q)$ have **NO pole at $q = 0$** and admit the exact closed forms*
   $$\boxed{\;\begin{aligned}
   \widetilde{L}_d(q) &:= \left(\frac{d}{dq} T_d(q)\right) T_d(q)^{-1} = \frac{1}{1 - q}\Bigl(-N_d + q^{-1}\,q^{N_d}\,G_d\,q^{-N_d}\Bigr), \\
   L_d(q) &:= T_d(q)^{-1}\frac{d}{dq} T_d(q) = \frac{1}{1 - q}\Bigl(-N_d + \rho^{-1}\,\rho^{N_d}\,H_d\,\rho^{-N_d}\Bigr),
   \end{aligned}\;} \tag{3.3}$$
   *with exact Stirling/reciprocal-Stirling entries ($1 \le k < n \le d$)*
   $$\bigl(G_d\bigr)_{n, k} = \sum_{j=k}^{n-1} (n - j)\,a_{n-1, j}\,j\,(-1)^{j - k}\,\bigl|s(j, j + 1 - k)\bigr|, \qquad \bigl(H_d\bigr)_{n, k} = \sum_{j=k+1}^{n} n\,(-1)^{n - j}\,\bigl|s(n, n + 1 - j)\bigr|\,(j - k)\,a_{j-1, k}, \tag{3.4}$$
   *and distinguished closed diagonals (for every $n \ge 2$, with harmonic numbers $H_{n-1} = \sum_{j=1}^{n-1} \frac{1}{j}$):*
   $$\bigl(G_d\bigr)_{n,\, n-1} = H_{n-1}, \qquad \bigl(H_d\bigr)_{n,\, n-1} = n\,H_{n-1}, \qquad \bigl(H_d\bigr)_{n,\, 1} = n\,(n - 2)!. \tag{3.5}$$

3. **(Exact scaling PDE & 2-term $q$-ODE for $\Psi^{(m)}_{1, q}(y)$):** *For every $m \ge 0$, $\Psi^{(m)}_{1, q}(y) = \frac{q^{m+1}}{1 - q}\,\widehat{\Psi}^{(m)}(\alpha y)$ (with $q$-independent $\widehat{\Psi}^{(m)}(u) := \sum_{k=1}^{m+1} a_{m, k} u^k$) satisfies the **exact first-order scaling PDE** and **exact 2-term differential-recurrence ODE** (for $m \ge 1$):*
   $$\boxed{\;\left(q(1 - q)\frac{\partial}{\partial q} + y\frac{\partial}{\partial y}\right)\Psi^{(m)}_{1, q}(y) = (m + 1 - m q)\,\Psi^{(m)}_{1, q}(y),\;} \tag{3.6}$$
   $$\boxed{\;q(1 - q)\frac{\partial}{\partial q}\Psi^{(m)}_{1, q}(y) = (m + 1 - m q)\,\Psi^{(m)}_{1, q}(y) - \bigl((1 - q)y + q\bigr)\,\Psi^{(m-1)}_{1, q}(y).\;} \tag{3.7}$$

4. **(Continuous E3 $\longleftrightarrow$ E4 bridge on $q \in [0, 1)$ & sharp $q \to 1^-$ Stirling degeneracy wall `[NULL]`):**
   - *At $q \to 0^+$:* $T_d(0) = \operatorname{diag}\!\bigl(1, \frac{1}{2!}, \dots, \frac{1}{d!}\bigr)$ recovers the Taylor monomial basis $\Psi^{(m)}_{1,0}(y) = \frac{y^{m+1}}{(m+1)!}$, whose coefficients are literally the jet coordinates of $P \in \mathbb{J}_d$. For **every** fixed $q \in [0, 1)$, $\det T_d(q) = \frac{(1 - q)^{\binom{d}{2}}}{\prod_{k=1}^d k!} > 0$, so the composition*
     $$\beta(q) = (T_d(q)^\top)^{-1}\mathbf{c} \;\longleftrightarrow\; P(y) = c_0 + \sum_{m=0}^{d-1}\beta_m(q)\,\Psi^{(m)}_{1, q}(y) \;\longleftrightarrow\; r_P^{(1)}(y) = 1 + \frac{a + b - P(y)}{(a + b - P(y)) + \ln(P(y)/(ab))}$$
     *is a **$C^\omega$ diffeomorphism** smoothly connecting E4 to E3 (with $\beta(q)$ flowing along $\frac{d}{dq}\beta(q) = -L_d(q)^\top \beta(q)$!).*
   - *Sharp boundary wall at $q \to 1^-$ (`[NULL]`):* As $q \to 1^-$, $\det T_d(q) = \frac{(1-q)^{\binom{d}{2}}}{\prod_{k=1}^d k!} \to 0$ and $T_d(q) \to \mathbf{1}\mathbf{e}_1^\top$ (rank-$1$ collapse onto $\mathbb{R}\cdot y$, since $\Psi^{(m)}_{1,1}(y) \equiv y$ for all $m \ge 0$), causing E4 coordinates $\beta(q)$ to blow up as $O\bigl((1 - q)^{-(d-1)}\bigr)$!

*Proof.*
(1) Directly comparing entries ($1 \le k \le n \le d$):
$$\bigl(q^{N_d} A_d \alpha^{N_d}\bigr)_{n, k} = q^{n-1}\,a_{n-1, k}\,\left(\frac{1 - q}{q}\right)^{k-1} = a_{n-1, k}\,(1 - q)^{k-1}\,q^{n - k} = \bigl(T_d(q)\bigr)_{n, k},$$
and $(1 - q)^{n-1} \rho^{n-1} a_{n-1, k} \rho^{-(k-1)} = (1 - q)^{k-1} q^{n-k} a_{n-1, k}$, proving (3.1). Differentiating $\widehat{T}_d(e^t) = e^{t N_d} A_d e^{-t N_d}$ in $t = \ln\rho$ immediately yields the Lax equation (3.2).

(2) Differentiating $T_d(q) = q^{N_d} A_d \alpha^{N_d}$ using $\frac{d}{dq}(\ln\alpha) = -\frac{1}{q(1-q)}$ gives
$$\frac{d}{dq} T_d(q) = \frac{1}{q} N_d T_d(q) - \frac{1}{q(1 - q)} T_d(q) N_d.$$
Multiplying on the right by $T_d(q)^{-1}$ and using $T_d(q) N_d T_d(q)^{-1} = q^{N_d}(A_d N_d A_d^{-1}) q^{-N_d} = N_d - q^{N_d} G_d q^{-N_d}$ gives
$$\widetilde{L}_d(q) = \frac{1}{q} N_d - \frac{1}{q(1 - q)}\bigl(N_d - q^{N_d} G_d q^{-N_d}\bigr) = \frac{1}{1 - q}\Bigl(-N_d + q^{-1} q^{N_d} G_d q^{-N_d}\Bigr).$$
Because $G_d$ is strictly lower-triangular (nonzero only for $n - k \ge 1$), every entry of $q^{-1} q^{N_d} G_d q^{-N_d}$ carries a non-negative power $q^{n-k-1}$, cancelling the $q^{-1}$ pole identically! Similarly, multiplying on the left by $T_d(q)^{-1}$ and using $T_d(q)^{-1} N_d T_d(q) = \rho^{N_d}(A_d^{-1} N_d A_d)\rho^{-N_d} = N_d + \rho^{N_d} H_d \rho^{-N_d}$ gives
$$L_d(q) = \frac{1}{q}\rho^{N_d} H_d \rho^{-N_d} - \frac{1}{1 - q} N_d = \frac{1}{1 - q}\Bigl(-N_d + \rho^{-1}\rho^{N_d} H_d \rho^{-N_d}\Bigr),$$
proving (3.3). Since $([N_d, A_d])_{n, j} = (n - j)a_{n-1, j}$, matrix multiplication yields (3.4). For $k = n - 1$, only a single term contributes to each sum: $(G_d)_{n, n-1} = 1\cdot a_{n-1, n-1}\cdot (n-1)|s(n-1, 1)| = \frac{H_{n-1}}{(n-1)!}(n-1)(n-2)! = H_{n-1}$ and $(H_d)_{n, n-1} = n|s(n, 1)|\cdot 1\cdot a_{n-1, n-1} = n H_{n-1}$. For $k = 1$ ($a_{j-1, 1} = 1$), setting $r = n + 1 - j$ gives $(H_d)_{n, 1} = n\sum_{r=1}^{n-1} (-1)^{r-1}|s(n, r)|(n - r)$. Using $\sum_{r=1}^n (-1)^{n-r}|s(n, r)| t^r = t(t-1)\cdots(t-n+1) =: (t)_n$, evaluating $(n(t)_n - t(t)_n')|_{t=1} = 0 - (-1)^{n-2}(n-2)!$ gives $(H_d)_{n, 1} = n(n - 2)!$ for all $n \ge 2$, proving (3.5).

(3) Writing $\Psi^{(m)}_{1, q}(y) = \frac{q^{m+1}}{1 - q}\widehat{\Psi}^{(m)}(\alpha y)$ gives $y\partial_y \Psi^{(m)} = \frac{q^{m+1}}{1-q}\alpha y (\widehat{\Psi}^{(m)})'(\alpha y)$ and $\partial_q \Psi^{(m)} = \frac{m + 1 - mq}{q(1-q)}\Psi^{(m)} - \frac{1}{q(1-q)} y\partial_y \Psi^{(m)}$, proving (3.6). Substituting the defining recurrence $\partial_y \Psi^{(m)}_{1, q}(y) = \bigl((1-q) + \frac{q}{y}\bigr)\Psi^{(m-1)}_{1, q}(y)$ ($m \ge 1$) into (3.6) immediately yields (3.7).

(4) Since $T_d(q)$ is lower-triangular with diagonal $(1, \frac{1-q}{2!}, \dots, \frac{(1-q)^{d-1}}{d!})$, $\det T_d(q) = \frac{(1-q)^{\binom{d}{2}}}{\prod_{k=1}^d k!}$, which is strictly positive on $[0, 1)$ and vanishes to order $\binom{d}{2}$ at $q = 1$, where $(T_d(1))_{n, k} = a_{n-1, 1}\delta_{k, 1} = \delta_{k, 1}$ (rank $1$). $\blacksquare$

*Explicit symbolic witness (`verify_poly_encoding_unification_5d.py` Part III.3a, Checks #29–#33 & #36):* Verified symbolically for ALL $d \in \{2, 3, 4, 5, 6\}$. For $P(y) = 1 + 2y - y^2 + 3y^3$, the exact E4 Stirling coordinates flow smoothly as
$$\beta_0(q) = \frac{9q^2 - 2q + 2}{(1 - q)^2}, \qquad \beta_1(q) = -\frac{25q + 2}{(1 - q)^2}, \qquad \beta_2(q) = \frac{18}{(1 - q)^2},$$
interpolating from Taylor coordinates $(2, -2, 18)$ at $q = 0$ to the sharp $(1 - q)^{-2}$ blowup wall as $q \to 1^-$.

---

### 3.2 The $s = -1 \longleftrightarrow s = +1$ Polynomiality Mirror Theorem

Why does E1/E2 work **exclusively** at $s = -1$ while E4 works **exclusively** at $s = +1$, with **zero overlap** anywhere on the rational $(s, q)$ surface? We now prove that this is an **exact algebraic mirror symmetry** governed by the involution $\mathcal{I}(s, q) := (-s,\; 1 - q)$.

**Theorem III.2 (The $s = -1 \longleftrightarrow s = +1$ Polynomiality Mirror Theorem; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Fix any $q \in (0, 1)$, and consider the generalized higher potential tower $\Psi^{(0)}_{s, q; y_0}(y) := y$, $\Psi^{(m)}_{s, q; y_0}(y) := \int_{y_0}^y \Psi^{(m-1)}_{s, q; y_0}(t)\,\Phi'_{s, q}(t)\,dt$ ($m \ge 1$) anchored at $y_0 \in [0, \infty)$.*

1. **(Exact Mirror Involution on the $(s, q)$ surface):** *Under the involution $\mathcal{I}(s, q) := (-s,\; 1 - q)$ (whose fixed line is the Box–Cox seam $s = 0$, with unique self-dual fixed point $(0, \frac{1}{2})$), the generator derivative $\Phi'_{s, q}$ and translation vector field $V_{s, q}(y) := 1/\Phi'_{s, q}(y)$ satisfy the exact identities for **every** $(s, q, y) \in \mathbb{R} \times [0, 1] \times (0, \infty)$:*
   $$\boxed{\;\bigl(y\,\Phi'_{s, q}(y)\bigr)\cdot \Phi'_{-s,\, 1 - q}(y) \equiv 1 \quad\Longleftrightarrow\quad y\,\Phi'_{s, q}(y) \equiv V_{-s,\, 1 - q}(y), \qquad \Phi'_{s, q}(y)\,\Phi'_{-s, q}(y^{-1}) \equiv 1.\;} \tag{3.8}$$

2. **(Strict $s = +1$ uniqueness of E4 polynomiality — mirror of $s = -1$ uniqueness of E1/E2; `[PROVED]` + `[NULL]`):**
   - *(Level $m = 1$):* For ANY real anchor $y_0 \in [0, \infty)$, the first potential $\Psi^{(1)}_{s, q; y_0}(y) = \int_{y_0}^y t\,\Phi'_{s, q}(t)\,dt$ is a polynomial in $y$ on a nonempty open interval $I \subset (0, \infty)$ **if and only if $s = +1$**!
   - *(Full tower $m \ge 1$, anchor rigidity):* The higher potential tower $\bigl\{\Psi^{(m)}_{s, q; y_0}(y)\bigr\}_{m \ge 0}$ consists of polynomials in $y$ for all $m \ge 0$ (in fact, already for $m = 1, 2$) **if and only if BOTH $s = +1$ AND $y_0 = 0$**!
   - *(Exact mirror classification across the $s$-axis):*

   | Slice $s$ | Direct Ops $A_{s,q},\, M_{s,q}(\cdot, n)$ (E1/E2) | Vector Field $V_{s,q}(y) = \frac{1}{\Phi'_{s,q}(y)}$ | Iterated Potential $\Psi^{(m)}_{s,q; y_0}(y)$ (E4) |
   |---|---|---|---|
   | **$s = -1$** | **EXACT POLYNOMIALS** (all $n$, all gauges; E1/E2!) | **Degree-$1$ polynomial** $(1-q) + qy$ | **TRANSCENDENTAL** ($\deg m$ in $\ln((1-q)+qy)$) |
   | $s = -2$ | Odd-only boundary-zero hyperbolic Chebyshev; else algebraic/irrational | $\sqrt{(1-q) + q y^2}$ (irrational) | $\Psi^{(1)}$ algebraic radical $\sqrt{(1-q)+qy^2}$; $\Psi^{(2)}_{y_0=0}$ involves $\operatorname{arsinh}$ |
   | **$s = 0$** *(mirror line)* | Non-integer power $x^{1-q}$ (no poly for $n \ge 2$ off $e=0$) | $y^q$ (non-integer power) | Non-integer power $y^{1 + m(1-q)}$ (never poly at $m=1$) |
   | **$s = +1$** | **TRANSCENDENTAL** (Lambert $W$; never algebraic!) | Rational $\frac{y}{(1-q)y + q}$ (pole at $-\rho$) | **EXACT POLYNOMIALS** of degree $m+1$ (**iff $y_0 = 0$**; E4!) |
   | All other $s \notin \{-1, 0, 1\}$ | Non-polynomial (transcendental/irrational) | Irrational algebraic / non-polynomial | Non-polynomial ($y\Phi'_{s,q}(y)$ never polynomial) |

3. **(Uniqueness of E3 as the continuous cross-chasm bridge):** *Because E1/E2's polynomiality is strictly locked to $s = -1$ and E4's polynomiality is strictly locked to $s = +1$, **NO** direct-operation polynomial homotopy and **NO** iterated-integral polynomial homotopy exists across $s \in (-1, +1)$. **Encoding 3** (the implicit jet rank-profile $r_P^{(s, \gamma)}(x) \in \mathbb{J}_d$ of Theorem II.1) is the **unique** encoding among the four that crosses the entire $s \in [-1, +1]$ Polynomiality Mirror Wall smoothly!*

*Proof.*
(1) For $s \neq 0$, $y\,\Phi'_{s, q}(y) = y((1-q) + q y^{-s})^{1/s} = ((1-q)y^s + q)^{1/s}$, while $\Phi'_{-s, 1-q}(y) = (q + (1-q)y^s)^{-1/s}$, so their product is identically $1$; at $s = 0$, $y\cdot y^{-q}\cdot y^{-(1-q)} = 1$. Likewise $\Phi'_{-s, q}(y^{-1}) = ((1-q) + q y^{-s})^{-1/s} = (\Phi'_{s,q}(y))^{-1}$, proving (3.8).

(2) Differentiating $\Psi^{(1)}_{s, q; y_0}(y) = \int_{y_0}^y t\,\Phi'_{s, q}(t)\,dt$ shows that $\Psi^{(1)}_{s, q; y_0}(y)$ is a polynomial in $y$ iff $R(y) := y\,\Phi'_{s, q}(y)$ is a polynomial in $y$:
- *If $s = 0$:* $R(y) = y^{1 - q}$ with $1 - q \in (0, 1)$ strictly non-integer, never a polynomial.
- *If $s < 0$ ($r := -s > 0$):* $R(y) = ((1-q)y^{-r} + q)^{-1/r} \to q^{-1/r} \in (0, \infty)$ as $y \to +\infty$. Any bounded polynomial is constant, contradicting $R'(y) = (1-q)y^{-r-1}((1-q)y^{-r}+q)^{-1/r-1} > 0$ ($q \in (0, 1)$).
- *If $s > 0$:* As $y \to +\infty$,
  $$R(y) = \bigl((1 - q)y^s + q\bigr)^{1/s} = (1 - q)^{1/s}\,y + \frac{q}{s}(1 - q)^{1/s - 1}\,y^{1 - s} + O(y^{1 - 2s}).$$
  Because $R(y) \sim (1-q)^{1/s} y$ as $y \to +\infty$, any polynomial equal to $R(y)$ must be linear: $R(y) = A y + B$ ($A = (1-q)^{1/s} > 0$). If $B = 0$, then $(1-q)y^s = (1-q)y^s + q \implies q = 0$, impossible. Thus $B \neq 0$, so matching the subleading exponent $y^0$ against the nonzero term $\frac{q}{s}(1-q)^{1/s - 1} y^{1-s}$ forces $1 - s = 0 \implies s = +1$!

Conversely, at $s = +1$, $R(y) = (1-q)y + q$ is a polynomial, so $\Psi^{(1)}_{1, q; y_0}(y)$ is a polynomial for every $y_0 \ge 0$. For $m \ge 2$, the anchor-shift identity ([`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) Lemma I.0(3)) gives
$$\Psi^{(2)}_{1, q; y_0}(y) = \Psi^{(2)}_{1, q; 0}(y) - \Psi^{(2)}_{1, q; 0}(y_0) - \Psi^{(1)}_{1, q; 0}(y_0)\bigl(\Phi_{1, q}(y) - \Phi_{1, q}(y_0)\bigr).$$
Because $\Phi_{1, q}(y) = (1-q)y + q\ln y$ contains $q\ln y$ ($q > 0$) and $\Psi^{(1)}_{1, q; 0}(y_0) = q y_0 + \frac{1-q}{2} y_0^2 > 0$ for every $y_0 > 0$, $\Psi^{(2)}_{1, q; y_0}(y)$ contains the logarithmic term $-q\Psi^{(1)}_{1,q;0}(y_0)\ln y$ and is polynomial **if and only if $y_0 = 0$** (in which case every $\Psi^{(m)}_{1, q; 0}(y)$ is an exact degree-$(m+1)$ polynomial by [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.4). Note also how (3.8) mirrors the proof: $y\Phi'_{s,q}(y)$ is polynomial iff $V_{-s, 1-q}(y)$ is polynomial iff $-s = -1 \iff s = +1$!

(3) Combines Part (2) with [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. I.1 and Theorem II.1 above. $\blacksquare$

*(Symbolically verified in `verify_poly_encoding_unification_5d.py` Part III.3b, Checks #34–#35, including explicit witnesses at $s \in \{-1, -2, 0, \frac{1}{2}\}$ and the logarithmic $y_0 = 1$ obstruction in $\Psi^{(2)}_{1, q; 1}$.)*

---

## Part IV — The Unified 5D Polynomial-Encoding Master Moduli Diagram

Synthesizing Theorems I.1, I.2, II.1, III.1, and III.2 yields the complete global topology of the four polynomial encodings inside $\mathcal{M}_5 = (s, u, r, a, b)$:

**Theorem IV.1 (Unified 5D polynomial-encoding moduli chain and complete wall classification; `[PROVED]` + `[NULL]`).**
*For every degree-$d$ polynomial $P(x) = \sum_{k=0}^d c_k x^k$ with $c_0 > 0$ (and monic $c_d = 1$ for the companion–Vieta lift), all four universal encodings **E1, E2, E3, E4** are connected by a single continuous, piecewise-$C^\omega$ chain inside $\mathcal{M}_5$:*

```mermaid
flowchart LR
    E1N["E1 Nilpotent Q_P (s = -1, spec = 0)"]
    E1D["E1 Diagonal Trace W_P (s = -1, spec = eps*lam_j)"]
    E2C["E2 C/H/O Root-Fold (s = -1, A_{-1,q}^zero-fold)"]
    E3M["E3 Box-Cox Picard (s = -1, gamma = 0; affine in P)"]
    E3Z["E3 Box-Cox Seam (s = 0; power-mean)"]
    E3P["E3 Constr. A Jet Profile (s = +1, gamma = 1; log quotient)"]
    E4["E4 Psi_{1,q} Basis (s = +1, q in 0..1; Borel Lax flow)"]

    E1N <-->|"Thm I.1: eps in 0..1, Q(eps) poly-homotopy"| E1D
    E1D <-->|"Thm I.2: Fredholm det and Companion-Vieta off Delta=0"| E2C
    E1D <-->|"Thm II.1(1): 1-line affine r_P in P(x)"| E3M
    E3M <-->|"Thm II.1(2): C^omega s in -1..0"| E3Z
    E3Z <-->|"Thm II.1(2): C^omega (s, gamma) in 0..1 x 0..1"| E3P
    E3P <-->|"Thm III.1: C^omega diffeo beta(q) = (T_d(q)^T)^-1 c"| E4
```

*And the exact classification of **continuous paths** versus **sharp walls (`[NULL]`)** is exhaustive:*

1. **Five continuous $C^\omega$ bridges (`[PROVED]`):**
   - **Bridge 1 (E1$_{\mathrm{nilp}} \xleftrightarrow{\varepsilon}$ E1$_{\mathrm{diag}}$):** Smooth polynomial-in-$\varepsilon$ matrix homotopy $Q(\varepsilon)$ ($\varepsilon \in [0, 1]$, Thm. I.1) turning nilpotent Taylor moments into diagonal Vandermonde traces (and divided differences into derivatives).
   - **Bridge 2 (E1 $\xleftrightarrow{\det/\mathcal{V}}$ E2):** Exact spectral/Fredholm determinant identity $\frac{\det(I+qU)-1}{q} = \bigoplus_{k=1}^d{}_{\!(-1,q)} \lambda_k(U)$ and Companion–Vieta local biholomorphism off $\Delta(P) = 0$, lifting continuously into $\mathbb{H}, \mathbb{O}$ via $S^2 \subset \operatorname{Im}\mathcal{O}_\gamma$ and Paper 8's pencil $\star_{q_{\mathrm{alg}}}$ (Thm. I.2).
   - **Bridge 3 (E1/E2 $\xleftrightarrow{s=-1,\mathrm{BC}}$ E3$_{s=-1}$):** Exact 1-line affine identification $r_P^{(-1, \mathrm{BC})}(x) = 1 + \frac{P(x) - (a + b - 1)}{(a - 1)(b - 1)}$ (Thm. II.1(1)).
   - **Bridge 4 (E3$_{s=-1} \xleftrightarrow{(s, \gamma)}$ E3$_{s=+1}$):** Global singularity-free $C^\omega$ real-analytic 2-parameter homotopy $(s, \gamma) \in \mathbb{R} \times [0, 1] \mapsto r_P^{(s, \gamma)}(x) \in \mathbb{J}_d$ passing cleanly across the removable $s = 0$ seam (Thm. II.1(2)–(3)).
   - **Bridge 5 (E3$_{s=+1} \xleftrightarrow{q \in [0, 1)}$ E4):** Exact Borel Lie-group adjoint/Lax flow $T_d(q) = (1-q)^{N_d}\operatorname{Ad}_{\rho^{N_d}}(A_d)$ with smooth $C^\omega$ diffeomorphism $\beta(q) = (T_d(q)^\top)^{-1}\mathbf{c}$ onto Taylor jet coordinates at $q = 0$ (Thm. III.1).

2. **Three sharp obstruction walls (`[NULL]`):**
   - **Wall 1 — The $s = -1 \leftrightarrow s = +1$ Polynomiality Mirror Wall (Thm. III.2):** Explicit direct operations $A_{s,q}, M_{s,q}(\cdot, n)$ are polynomial **only at $s = -1$**, whereas iterated integrals $\Psi^{(m)}_{s, q; y_0}$ are polynomial **only at $s = +1$ (with $y_0 = 0$)**, dualized by $(y\Phi'_{s,q}(y))\Phi'_{-s, 1-q}(y) \equiv 1$. Only the **implicit rank profile E3** traverses the $s \in (-1, +1)$ chasm smoothly.
   - **Wall 2 — The Vieta Discriminant Hypersurface $\Sigma_\Delta = \{\Delta(P) = 0\}$ (Thm. I.2(2)):** Blocks global single-valued differentiability of E1 $\to$ E2 via $1/m$-root Puiseux branching and $S_d$ monodromy.
   - **Wall 3 — The $q \to 1^-$ Stirling Rank-1 Degeneracy Wall (Thm. III.1(4)):** At $q = 1$, $\det T_d(q) = \frac{(1-q)^{\binom{d}{2}}}{\prod_{k=1}^d k!} = 0$ and $T_d(1) = \mathbf{1}\mathbf{e}_1^\top$ collapses the entire $d$-dimensional basis $\Psi^{(m)}_{1,q}$ onto the single line $\mathbb{R}\cdot y$, blowing up E4 coordinates as $O((1-q)^{-(d-1)})$.

---

### Open Problems (`[OPEN]`)

1. **Infinite-dimensional ($d \to \infty$) lift of the nilpotent-to-diagonal homotopy (Thm. I.1 $\to$ `taylor_encoding_5d.md` Thm. III.1 & Prop. III.3):** Does the $(d+1)\times(d+1)$ polynomial homotopy $Q(\varepsilon)$ lift under $q = \lambda / d$, $d \to \infty$ to a continuous operator homotopy in $\mathcal{B}(\ell^2)$ connecting the infinite commuting shift operator $Q_f$ (`taylor_encoding_5d.md` Prop. III.3) to the Bernstein–Widder Laplace–Borel spectral measure $d\nu(\lambda)$ (`taylor_encoding_5d.md` Thm. III.1)?
2. **Elliptic 6D lift of the $(s, \gamma)$-homotopy and Mirror Wall:** On a smooth elliptic curve $E_\tau$ ($\Phi'_{s,q;\tau}(u) = ((1-q) + q\wp(u)^s)^{1/s}$), does the universal monotonicity Lemma II.1(2) hold across all $s \in \mathbb{R}$ on $I = (0, 2\omega_1)$, yielding a global $C^\omega$ elliptic $s$-homotopy $r_P^{(s), \mathrm{ell}}(x)$ connecting the Rosenlicht rational $s = -1$ slice (`polynomial_encoding_6d.md` Thm. III.3) to the $s = +1$ elliptic rank profile (`taylor_encoding_5d.md` Thm. I.2)?
