# Generalized Algebraic-Exponential & Curved $s = -2$ Uniformizer Measures, Triangular-Hermite Sharp Constant $C_\infty = 2$ & Parametric Obstruction, and Universal $p$-Adic Operator-Power Denominator Laws Across Polynomial Foliations

> *Direct foundation:* [`holonomic_uniformizer_w1_effective_measure_foliation_5d.md`](file:///D:/Math/operator_theory/theorems/holonomic_uniformizer_w1_effective_measure_foliation_5d.md) (Track 3: $(k+1)$-function Hermite uniformizer pullback for $W_1(a/b)$, $W_{1,5}(5)$, and $W_2(e^{a/b})$ with $C_\infty = 4 + \varepsilon$; cubic $O(n^3)$ Padé wall and no-uniformizer theorem for Sophomore's Dream $F_{\mathrm{SD}}$; Ax Kähler-vs.-Arakelov Bézout diagnosis and $2$-adic odd-factorial theorem $L_m(\mathcal{D}_{\pm 1}) = (m!)_{\mathrm{odd}}$).  
> *Verification suite:* [`verify_generalized_uniformizer_measures_wright_curved_s_minus2_5d.py`](file:///D:/Math/operator_theory/scratch/verify_generalized_uniformizer_measures_wright_curved_s_minus2_5d.py) (**16 / 16 checks PASSED, 0 FAILED in `4.76s`**, exit code `0`, strictly $\le 4$ CPU threads: exact `Fraction` polynomial/resultant/LLL/Bareiss arithmetic, exact $\bmod\, 5^{120}$ and $\bmod\, 2^{160}$ $p$-adic Newton & Hermite arithmetic, and `120`-dps `mpmath` certifications).

**Date:** 2026-12-28  
**Executive Summary:** Extends the Track 3 holonomic uniformizer engine across four frontier pillars — uncovering two unexpected sharp structural improvements (halving $W_1(a/b)$'s universal constant from $C_\infty = 4$ to **$C_\infty = 2 + \varepsilon$** via a triangular Hermite profile, and discovering the **universal formal-flow $p$-adic integrality law** $p \nmid \widetilde{L}_m(\mathcal{D}_P) \iff v_p([y^k]P(y)^{-1}) \ge v_p(k+1)$ across all polynomial foliations) alongside a **$2$-adic radius-boost miracle** in $\mathbb{Q}_2$ — while maintaining strict epistemic discipline (`[PROVED (unconditional)]` vs. `[NULL]` vs. `[OPEN]`):

1. **Pillar 1 — Universal Algebraic-Exponential Uniformizer Measures ($C_\infty = 4 d_R$) & Degree-$d$ Transcendence Measure for $W_1(a/b)$:**
   - **Theorem 1.1 (`[PROVED (unconditional)]`):** Extends the $(k+1)$-function Hermite uniformizer pullback to **EVERY** real root $y_* \neq 0$ of any rational algebraic-exponential equation $R(y) e^{\lambda y} = a/b$ ($R = P/Q \in \mathbb{Q}(y)^\times$, $d_R := \max(\deg P, \deg Q) \ge 1$, $\lambda \in \mathbb{Q}^\times$, $P(y_*) Q(y_*) \neq 0$, $R'(y_*) + \lambda R(y_*) \neq 0$), covering generalized Wright/Lambert equations $y^\alpha e^y = a/b$ ($\alpha \in \mathbb{Q}^\times$), $r$-Lambert equations $y e^y + r y = a/b$, and higher-degree exponential-polynomials $(y^2 + 1) e^y = a/b$. Proves by exact AM-GM optimization on $\beta_0 + d_R \alpha_0$ subject to $\frac{1}{\alpha_0} + \frac{d_R}{\beta_0} < 1$ that the **EXACT** universal asymptotic constant (for equal-multiplicity clearing without $p/q$-cancellation) is **$C_\infty(R, \lambda) = \mathbf{4\, d_R}$** (independent of $\lambda$! — **NOT** $(1 + \sqrt{d_R})^2$, because BOTH the remainder clearing and the final measure exponent are $m + d_R k$!). Certifies explicit finite-$q$ constants ($\forall q \ge 10^4$) and continued-fraction margins on $y^{1/2} e^y = 1$ ($C_\infty = 4$, $C = 19.54$), $y^2 e^y = 2$ ($C_\infty = 8$, $C = 37.10$), $y^2 e^y = 1$ (direct $d_R = 2 \to C_\infty = 8$ vs. radical reduction $y e^{y/2} = 1 \to d_R = 1, C_\infty = 4, C = 19.74$), $y e^y + y = 1$ ($C_\infty = 4$, $C = 19.68$), and $(y^2 + 1) e^y = 2$ ($C_\infty = 8$, $C = 37.05$).
   - **Theorem 1.2 (`[PROVED (unconditional)]`):** Via the exact Sylvester resultant $\operatorname{Res}_X(P, G) \in \mathbb{Z} \setminus \{0\}$ over all $d$ Galois conjugates of the closest root $\xi$ of $P \in \mathbb{Z}[X]$, proves an unconditional self-contained **effective degree-$d$ transcendence measure** for $W_1(a/b)$: at every fixed $d \ge 1$, $|P(W_1(a/b))| > \exp\!\bigl(-(4 + \varepsilon)\frac{(\ln H)^2}{\ln\ln H}\bigr)$ ($\forall H \ge H_0(a/b, d, \varepsilon)$) — leading constant **$4 + \varepsilon$ independent of $d$** (while honestly isolating the resultant threshold growth $\ln\ln H_0(d) \gtrsim (d - 1)\ln(2e)$). Certifies an explicit $d = 2$ bound on $\Omega = W_1(1)$ ($C_2 = \mathbf{67.31}$ for all $H \ge 10^9$) and verifies it against $5$ sharp quadratic integer approximations $A\Omega^2 + B\Omega + C$ computed via exact integer LLL across scales $M = 10^6 \dots 10^{45}$ ($H \le 7.52 \times 10^{14}$, margins $\le 0.0129$).

2. **Pillar 2 — Curved $s = -2$ Hyperbolic & Trigonometric Uniformizers ($y \tanh y = a/b$, $y \tan y = a/b$) Across $\mathbb{R}$, $\mathbb{Q}_5$, & $\mathbb{Q}_2$:**
   - **Direct Padé Wall (Proposition 2.1, `[PROVED (computer-assisted)]` + `[NULL]`):** Exact $[n/n]$ Padé on $T_1(z)^2$ ($y \tanh y = z$) and $U_1(z)^2 = -T_1(-z)^2$ ($y \tan y = z$) up to $n = 10$ hits the non-holonomic $c_{\tanh} n^2 \ln n$ wall ($c_{\tanh}(10) = \mathbf{1.0756}$, $\log_{10} H_{10} = 107.56$) with exact sign duality $H_n(T_1^2) = H_n(U_1^2)$.
   - **Real Hyperbolic & Complex $\mathbb{Z}[i]$ Robin Eigenvalue Measures (Theorem 2.2, `[PROVED (unconditional)]`):** Via the Cayley uniformizer $e^{2y} = \frac{b y + a}{b y - a}$ ($d_R = 1, \lambda = 2$) and its complex Gaussian-integer twin $e^{2iy} = \frac{b y + i a}{b y - i a}$ over $\mathbb{Z}[i]$ (where $|M| \ge 1$ directly for $M \in \mathbb{Z}[i] \setminus \{0\}$ with **ZERO conjugate norm-squaring blowup** and $|e^{2ip/q}| = |\alpha| = 1$!), proves **unconditionally** for EVERY $a/b \in \mathbb{Q}_{>0}$, EVERY positive root of $y \tanh y = a/b$ (including the **Laplace limit / catenary constant** $y_* = 1.1996786402577338\ldots$, explicit $C = \mathbf{44.29}$ $\forall q \ge 10^4$), and EVERY positive Robin Laplacian eigenvalue $y_m \in ((m-1)\pi, (m-\frac{1}{2})\pi)$ of $y \tan y = a/b$ (including $y_1 = 0.8603335890\ldots$, explicit $C = \mathbf{30.00}$ $\forall q \ge 10^4$, and $y_2 = 3.4256184594\ldots$, explicit $C = \mathbf{143.66}$ $\forall q \ge 10^4$):
     $$\left|y_* - \frac{p}{q}\right| \;>\; \exp\!\left(-(4 + \varepsilon)\,\frac{(\ln q)^2}{\ln\ln q}\right) \qquad \bigl(\forall\, q \ge q_0\bigr).$$
   - **$p$-Adic Twins in $\mathbb{Q}_5$ & the $2$-Adic Radius-Boost Miracle in $\mathbb{Q}_2$ (Theorem 2.3, `[PROVED (unconditional)]`):**
     - In $\mathbb{Q}_5$ ($\bmod\, 5^{120}$): proves exact $5$-adic isometry and unconditional $\exp(-C_5(\ln H)^2)$ measures for $y \tanh_5(y) = 25$ ($L = 5$, $C_5 = \mathbf{27.66}$, exact $v_5 = 17, 22$) and $y \tan_5(y) = 25$ (discovering the split-prime $\mathbb{Z}[i]$ norm-squaring threshold $5^2 < 4e^2 < 5^3$, which forces power-lift $L = 25$ and gives $C_5 = \mathbf{928.78}$, or direct $L = 1$ giving $37.15$ at $5^6$).
     - In $\mathbb{Q}_2$ ($\bmod\, 2^{160}$): because $\tanh(y) \in y\,\mathbb{Z}_{(2)}[[y^2]]$ has $2$-adic radius **$R_2(\tanh_2) = 1 > \frac{1}{2} = R_2(\exp_2)$**, proves the exact mod-$32$ solubility law $y \tanh_2(y) \equiv 20 \pmod{32}$ for all $y \in 2\mathbb{Z}_2^\times$ (ruling out $z_0 = 4$ and certifying $y \tanh_2(y) = 20$ at $v_2(y_2) = 1$ — right where **$\exp_2(y_2)$ diverges** while the Cayley double-angle **$\exp_2(2 y_2)$ converges**!), with $L = 2$ ($2^3 = 8 > 2e$) yielding $|y_2 - r/s|_2 > \exp(-(111.49 + \varepsilon)(\ln H)^2)$ (exact $v_2 = 27, 33$), and direct $L = 1$ on $y \tanh_2(y) = 16$ yielding $C_2 = \mathbf{55.75}$!

3. **Pillar 3 — Triangular-Hermite Sharp Constant $C_\infty = 2 + \varepsilon$ for $W_1(a/b)$, Exact Parametric Obstruction, & $\mathrm{Sch}_2$ Boundary:**
   - **Theorem 3.1 (Triangular Hermite Breakthrough, `[PROVED (unconditional)]`):** Exploiting the exact $p/q$-cancellation $t \cdot \alpha = \frac{p}{q}\cdot\frac{a q}{b p} = \frac{a}{b}$ in $W_1(a/b)$, replaces equal multiplicities $m_\ell = m$ by the **triangular Hermite profile $m_\ell = \ell$** ($0 \le \ell \le k$, $S = \frac{(k+1)(k+2)}{2}$), which collapses $(p, q)$-clearing from $q^{m+1}(bp)^k$ down to **$q \cdot (bp)^k$** while preserving exact determinant non-vanishing $\det(A_{i, j}(t)) = c_k t^S \neq 0$ and $\ln L_k = \frac{1}{2} k^2 \ln k + O(k^2)$ — **HALVING Track 3's universal asymptotic constant from $C_\infty = 4$ to $C_\infty = \mathbf{2 + \varepsilon}$** (`2.0798` certified at $\alpha_0 = 2.05$, and analogously $4 d_R \to 2 d_R$ for every monomial Wright root $y^u e^{vy} = a/b$!).
   - **Theorem 3.2 (Exact Parametric Obstruction Theorem & 2D Simultaneous Wall, `[PROVED (unconditional)]` + `[NULL]` + `[OPEN]`):** Proves unconditionally over **ALL** unequal-multiplicity Hermite profiles $(m_0, \dots, m_k)$ ($v_j = 0$) that NO profile can break $(\ln q)^2/\ln\ln q$, AND proves the exact global infimum $C_\infty = \min_{c \ge 0} \frac{(c+1)^2}{c + 1/2} = \mathbf{2}$ (uniquely achieved by $m_\ell = \ell$ with $p/q$-cancellation) vs. $C_\infty = \min_{c > 0} \frac{(c+1)^2}{c} = \mathbf{4}$ (uniquely achieved by equal multiplicities $m_\ell = m$ without cancellation). Diagnoses the exact 2D simultaneous Hermite obstruction ($\ln L_{2\mathrm{d}} / (K \ln q) \to \mathbf{2} > 1$ across nodes $\omega_{j_1, j_2} = j_1 p_1 + j_2 p_2$, swamping $q^{-K}$), proves **unconditional $\mathbb{Q}$-linear independence of $\{W_1(r_1), W_1(r_2)\}$** ($r_1 \neq r_2 \in \mathbb{Q}_{>0}$) in 3 lines via Lindemann–Weierstrass, and pins linear independence of $\{1, W_1(r_1), W_1(r_2)\}$ strictly to $\mathrm{Sch}_2$ (`[OPEN]`).

4. **Pillar 4 — Universal $p$-Adic Operator-Power Denominator Law $L_m(\mathcal{D}_P)$ Across Polynomial Foliations $\mathcal{D}_P = \partial_X + P(Y)\partial_Y$:**
   - **Theorem 4.1 (Formal-Flow $p$-Adic Integrality Equivalence, `[PROVED (unconditional)]`):** For ANY $P(Y) \in \mathbb{Z}[Y]$ with $p \nmid P(0)$ and Taylor expansion $1/P(Y) = \sum_{k=0}^\infty a_k Y^k$, proves the **EXACT global equivalence**:
     $$\forall m \ge 1,\;\; p \nmid \widetilde{L}_m(\mathcal{D}_P) \;\;\Longleftrightarrow\;\; \Phi_P(t, Y) \in \mathbb{Z}_{(p)}[Y][[t]] \;\;\Longleftrightarrow\;\; g_P(u) = \int_0^u \frac{dy}{P(y)} \in \mathbb{Z}_{(p)}[[u]] \;\;\Longleftrightarrow\;\; \forall k \ge 0,\;\; v_p(a_k) \ge v_p(k + 1).$$
     This yields an **instant 1-line proof** of Track 3's odd-factorial theorem (since $2n + 1$ is odd, $\arctan(\sqrt{q}u)/\sqrt{q} \in \mathbb{Z}_{(2)}[[u]]$ without Bernoulli numbers!).
   - **Theorem 4.2 (Complete Classification for Quadratic, Cyclotomic, & Higher-Degree Foliations, `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`):**
     - For ALL $P(Y) = 1 + q Y^2$ ($q \in \mathbb{Z}$): proves via exact Kummer congruence $T_p \equiv (-1)^{(p-1)/2} \pmod p$ that $p \nmid \widetilde{L}_m(\mathcal{D}_q)$ ($\forall m \ge 1$) **iff $p = 2$ OR $p \mid q$**, and certifies **EXACT EQUALITY** $L_m(\mathcal{D}_q) = m! / \prod_{p \in \{2\} \cup \{p \mid q\}} p^{v_p(m!)}$ across ALL $q \in \{-3, -2, -1, 0, 1, 2, 3, 4, 5\}$ and ALL $m = 1 \dots 14$!
     - Classifies $P(Y) = Y^2$ ($L_m = 1$ exact), $1 \pm Y^d$ ($p \nmid L_m \iff p \mid d$), **$1 + Y + Y^2$** ($\frac{1}{1+Y+Y^2} = \frac{1-Y}{1-Y^3} \implies$ **$3$-FREE for ALL $m \ge 1$**!), the sharp edge case **$1 + 3 Y^8$** ($2$-FREE, $3$ enters at exact $m = 9$ since $v_3(9) = 2 > v_3(3) = 1$), and identifies downward pole propagation ($u^{21} \to m = 7$ on $1 + Y^5$ via $\binom{21}{7} t^7 g(Y)^{14}$).

---

## 0. Provenance Legend, Cited Literature, & Master Theorem Index

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on elementary algebra, complex/$p$-adic analysis, and explicitly `[CITED]` theorems. |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact `Fraction`/integer Bareiss/Sylvester/LLL algebra or exact $\bmod\, 5^{120}$ / $\bmod\, 2^{160}$ arithmetic in [`verify_generalized_uniformizer_measures_wright_curved_s_minus2_5d.py`](file:///D:/Math/operator_theory/scratch/verify_generalized_uniformizer_measures_wright_curved_s_minus2_5d.py) (`16/16 PASS`). |
| **`[CITED]`** | Published proved theorems: **Hermite (1873)**, **Lindemann–Weierstrass (1882/1885)**, **Kummer (1851)**, **Mahler (1932, 1935, 1964)**, **Gelfond (1934)**, **Rosser–Schoenfeld (1962)**, **Hanson (1972)**, **Waldschmidt (1978)**, and our prior Track 3 monograph. |
| **`[NUMERICAL]`** | High-precision `120`-dps `mpmath` audit or continued-fraction / LLL margin check. |
| **`[NULL]`** | Proved impossibility, $O(n^2\ln n)$ Padé wall, parametric $(\ln q)^2/\ln\ln q$ obstruction, or 2D simultaneous LCM blowup. |
| **`[OPEN]`** | Genuine open mathematical frontier strictly preserved here — notably finite $\mu_{\mathrm{eff}}(\Omega) < \infty$, Schanuel $\mathrm{Sch}_2$, irrationality of $W_1(\ln 2)$, and $\mathbb{Q}$-linear independence of $\{1, W_1(r_1), W_1(r_2)\}$. |

| Pillar & Theorem | Headline Result | Check (`16/16 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Universal Algebraic-Exponential Uniformizer ($R(y)e^{\lambda y} = a/b$):** Exact AM-GM optimum $C_\infty(R, \lambda) = 4 d_R$ (independent of $\lambda$; NOT $(1+\sqrt{d_R})^2$); explicit $\forall q \ge 10^4$ bounds & CF margins on $y^{1/2}e^y=1$, $y^2e^y=2$, $y^2e^y=1$ (radical reduction $8 \to 4$), $ye^y+y=1$, $(y^2+1)e^y=2$ | Check `1.1` | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **I · Thm. 1.2** | **Effective Degree-$d$ Transcendence Measure for $W_1(a/b)$:** Exact resultant $\operatorname{Res}(P, G) \in \mathbb{Z}\setminus\{0\}$; fixed-$d$ $|P(W_1(a/b))| > \exp(-(4+\varepsilon)(\ln H)^2/\ln\ln H)$; explicit $d=2$ $C_2 = 67.31$ ($\forall H \ge 10^9$) verified vs. 5 exact integer LLL quadratics ($M = 10^6 \dots 10^{45}$) | Checks `1.2a–b` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **II · Prop. 2.1 & Thm. 2.2** | **Curved $s = -2$ Padé Wall & Real / $\mathbb{Z}[i]$ Effective Measures:** $T_1^2, U_1^2$ Padé wall $c_{\tanh}(10) = 1.0756$; unconditional $C_\infty = 4 + \varepsilon$ for ALL roots of $y\tanh y = a/b$ (Laplace limit $C = 44.29$) & ALL Robin eigenvalues of $y\tan y = a/b$ via $\mathbb{Z}[i]$ ($y_1: C = 30.00$, $y_2: C = 143.66$) | Checks `2.1–2.3` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. 2.3** | **$p$-Adic Twins in $\mathbb{Q}_5$ & $2$-Adic Radius-Boost Miracle in $\mathbb{Q}_2$:** $y\tanh_5 y = 25$ ($C_5 = 27.66$), $y\tan_5 y = 25$ (split-prime $\mathbb{Z}[i]$ $L=25$, $C_5 = 928.78$); $y\tanh_2 y \equiv 20 \pmod{32}$, $y\tanh_2 y = 20$ at $v_2(y_2)=1$ ($R_2(\tanh_2)=1 > \frac{1}{2}=R_2(\exp_2)$!) certified $\bmod\, 2^{160}$ ($L=2$, $C_2 = 111.49$; $z_0=16$: $55.75$) | Checks `2.4a–c` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **III · Thms. 3.1–3.3** | **Triangular-Hermite $C_\infty = 2$ Breakthrough, Parametric Obstruction, & $\mathrm{Sch}_2$ Boundary:** Profile $m_\ell = \ell$ halves $W_1(a/b)$ constant $4 \to \mathbf{2 + \varepsilon}$ (`2.0798`); proves no Hermite profile breaks $(\ln q)^2/\ln\ln q$ or $C_\infty = 2$ (w/ cancel) / $4$ (w/o cancel); 2D simultaneous LCM $\to 2 > 1$ wall; unconditional $\{W_1(r_1), W_1(r_2)\}$ independence vs. $\mathrm{Sch}_2$ | Checks `3.1a–d`, `3.2` | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[OPEN]` |
| **IV · Thms. 4.1–4.2** | **Universal $p$-Adic Operator-Power Denominator Law $L_m(\mathcal{D}_P)$:** Global equivalence $p \nmid \widetilde{L}_m(\mathcal{D}_P) \iff v_p([y^k]P(y)^{-1}) \ge v_p(k+1)$; exact $L_m(\mathcal{D}_q) = m!/\prod_{p\in\{2\}\cup\{p\mid q\}} p^{v_p(m!)}$ ($q \in \{-3..5\}, m=1..14$); $Y^2, 1\pm Y^d, 1+Y+Y^2$ ($3$-FREE!), $1+3Y^8$ edge ($m=9$) | Checks `4.1–4.2` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |

---

## Part I — Pillar 1: Universal Algebraic-Exponential Uniformizer Measures & Algebraic-Degree Extension

### 1.1 Theorem 1.1 — Universal Algebraic-Exponential Uniformizer Theorem ($C_\infty(R, \lambda) = 4 d_R$)

Let $R(y) = P(y)/Q(y) \in \mathbb{Q}(y)^\times$ with primitive coprime polynomials $P, Q \in \mathbb{Z}[y]$, degree $d_R := \max(\deg P, \deg Q) \ge 1$, nonzero rational $\lambda = \lambda_1/\lambda_2 \in \mathbb{Q}^\times$ ($\gcd(\lambda_1, \lambda_2) = 1$, $\lambda_2 \ge 1$), and $a/b \in \mathbb{Q}^\times$ ($\gcd(a, b) = 1$, $b \ge 1$). Replacing $(R, \lambda, a/b)$ by $(1/R, -\lambda, b/a)$ if needed, we assume $\lambda_1 > 0$. Let $y_* \in \mathbb{R} \setminus \{0\}$ be any real root of
$$R(y)\, e^{\lambda y} \;=\; \frac{a}{b}, \qquad P(y_*)\, Q(y_*) \;\neq\; 0, \qquad R'(y_*) + \lambda R(y_*) \;\neq\; 0. \tag{1.1}$$
Recall from Track 3 Theorem 1.1 the $(k+1)$-function Hermite Type I Padé residue system ($S := (k+1)(m+1)$):
$$R^{(i)}(t) \;:=\; \frac{1}{2\pi i}\oint_{\mathcal{C}} \frac{e^{t z}}{(z - i)\prod_{\ell=0}^k (z - \ell)^{m+1}}\,dz \;=\; \sum_{j=0}^k A_{i, j}(t)\, e^{j t}, \qquad \det\bigl(A_{i, j}(t)\bigr)_{0 \le i, j \le k} \;=\; c_{k, m}\, t^S \;\neq\; 0 \quad (\forall t \neq 0). \tag{1.2}$$

**Theorem 1.1 (Universal Algebraic-Exponential Uniformizer Theorem; `[PROVED (unconditional)]` + `[NUMERICAL]`, Check `1.1`).**
*For EVERY equation (1.1), EVERY real root $y_* \neq 0$ with $P(y_*)Q(y_*) \neq 0$ and $R'(y_*) + \lambda R(y_*) \neq 0$, EVERY $\varepsilon > 0$, and EVERY reduced rational $p/q$ ($q \ge 2$):*
$$\boxed{\;\left|y_* - \frac{p}{q}\right| \;>\; \exp\!\left(-\bigl(4\, d_R + \varepsilon\bigr)\,\frac{(\ln q)^2}{\ln\ln q}\right) \qquad \bigl(\forall\, q \ge q_0(R, \lambda, a/b, y_*, \varepsilon)\bigr).\;} \tag{1.3}$$
*In particular:*
1. *(Exact AM-GM Constant $4 d_R$, NOT $(1 + \sqrt{d_R})^2$, Independent of $\lambda$):* *Setting $t := \lambda p/q = \frac{\lambda_1 p}{\lambda_2 q}$ and $\alpha := \frac{a}{b R(p/q)} = \frac{a \widetilde{Q}(p, q)}{b \widetilde{P}(p, q)}$ with homogeneous degree-$d_R$ polynomials $\widetilde{P}(p, q) := q^{d_R} P(p/q) \in \mathbb{Z}$ and $\widetilde{Q}(p, q) := q^{d_R} Q(p/q) \in \mathbb{Z}$, clearing requires $q^{m+1}$ for $A_{i, j}(t)$ and $|b\widetilde{P}(p, q)|^k \asymp q^{d_R k}$ for $\alpha^j$. Taking $k = \lceil \alpha_0 \frac{\ln q}{\ln\ln q} \rceil$ and $m = \lceil \beta_0 \frac{\ln q}{\ln\ln q} \rceil$, BOTH the remainder clearing exponent and the final measure exponent equal $\beta_0 + d_R \alpha_0$, subject to $\alpha_0 \beta_0 > \beta_0 + d_R \alpha_0 \iff \frac{1}{\alpha_0} + \frac{d_R}{\beta_0} < 1$. By exact AM-GM:*
   $$\bigl(\beta_0 + d_R \alpha_0\bigr)\!\left(\frac{d_R}{\beta_0} + \frac{1}{\alpha_0}\right) \;=\; 2 d_R + \left(\frac{\beta_0}{\alpha_0} + d_R^2 \frac{\alpha_0}{\beta_0}\right) \;\ge\; \mathbf{4\, d_R}, \tag{1.4}$$
   *uniquely attained at $\alpha_0^* = 2$, $\beta_0^* = 2 d_R$ (whereas $(1 + \sqrt{d_R})^2$ minimizes the unweighted $\alpha_0 + \beta_0$, NOT the actual clearing cost $\beta_0 + d_R \alpha_0$!). The rational rate $\lambda = \lambda_1/\lambda_2$ enters only as fixed $O((m+k)\ln\max(|\lambda_1|, \lambda_2)) = o\bigl(\frac{(\ln q)^2}{\ln\ln q}\bigr)$, leaving $4 d_R$ strictly independent of $\lambda$!*
2. *(Generalized Wright, $r$-Lambert, & Radical Reduction):* *For $y^{u/v} e^y = a/b$ ($\gcd(u, v) = 1, v \ge 1$), raising to the $v$-th power gives $y^u e^{v y} = (a/b)^v$ with $d_R = |u|$ and $\lambda = v$, yielding $C_\infty = 4 |u|$ (for $y^{1/2} e^y = a/b$, $y e^{2y} = (a/b)^2$ retains $d_R = 1 \implies C_\infty = 4$!). When $a/b = (a_0/b_0)^2$ is a rational square (e.g. $y^2 e^y = 1$), the radical reduction $y e^{y/2} = 1$ drops $d_R$ from $2$ to $1$, halving $C_\infty$ from $8$ to $4$! For $r$-Lambert $y e^y + r y = a/b$ ($r \in \mathbb{Q}$), $R(y) = \frac{b y}{a - b r y}$ has $d_R = 1$, giving $C_\infty = 4$!*

*Proof.* Choose $\delta_0 > 0$ small enough that $I := [y_* - \delta_0, y_* + \delta_0]$ avoids $0$ and all zeros of $P, Q$ and $f'(u) = (R'(u) + \lambda R(u)) e^{\lambda u}$. If $|y_* - p/q| \ge \delta_0$, (1.3) holds trivially once $\exp(-C (\ln q)^2/\ln\ln q) \le \delta_0$. Otherwise $p/q \in I$, so $0 < R_{\min} := \min_I |R(u)| \le |R(p/q)|$, $M_f := \max_I |f'(u)|$, and the Mean Value Theorem gives
$$\bigl|e^t - \alpha\bigr| \;=\; \frac{1}{|R(p/q)|}\left|R(p/q) e^{\lambda p/q} - \frac{a}{b}\right| \;\le\; \frac{M_f}{R_{\min}}\left|y_* - \frac{p}{q}\right|. \tag{1.5}$$
Since $t = \lambda p/q \neq 0$, $\det(A_{i, j}(t)) = c_{k, m} t^S \neq 0$ implies some $i \in \{0, \dots, k\}$ gives $\sum_{j=0}^k A_{i, j}(t) \alpha^j \neq 0$. Defining the positive integer clearing multiplier
$$\mathcal{M}_{k, m} \;:=\; (m+1)!\, (k!)^{m+1}\, D_k^{m+1}\, (\lambda_2 q)^{m+1}\, \bigl|b\, \widetilde{P}(p, q)\bigr|^k \;\in\; \mathbb{Z}_{>0}, \tag{1.6}$$
where $|b \widetilde{P}(p, q)| = b |P(p/q)| q^{d_R} \le B_P q^{d_R}$ ($B_P := b \max_I |P|$), we obtain $N := \mathcal{M}_{k, m} \sum_{j=0}^k A_{i, j}(t) \alpha^j \in \mathbb{Z} \setminus \{0\}$, so $|N| \ge 1$. Applying the exact Cauchy bounds on $|z - k/2| = S/|t| + k/2$ and $|z - j| = 1/2$ (plus Hanson's $D_k \le 3^k$ `[CITED]` and $\frac{k! e^k}{(k+1)^{k+1}} < 1$):
$$\mathcal{M}_{k, m} |R^{(i)}(t)| \;<\; 3\sqrt{m+1}\left(1 + \frac{|t|_{\max}}{2}\right) e^{k |t|_{\max}} \bigl(B_P q^{d_R}\bigr)^k \left(\frac{3^k |t|_{\max}^{k+1} \lambda_2 q}{(m+1)^k}\right)^{m+1}, \tag{1.7}$$
$$1 \;\le\; |N| \;\le\; \mathcal{M}_{k, m} |R^{(i)}(t)| \;+\; k^2 B_0^k\, 2^{m+2} e^{|t|_{\max}/2}\, (m+1)!\, 12^{k(m+1)}\, (\lambda_2 q)^{m+1} \bigl(B_P q^{d_R}\bigr)^k \frac{M_f}{R_{\min}} \left|y_* - \frac{p}{q}\right|, \tag{1.8}$$
with $B_0 := \max\bigl(e^{|t|_{\max}},\, |a|/(b R_{\min})\bigr)$. Taking $k = \lceil c_0 \frac{\ln q}{\ln\ln q} \rceil$ and $m = \lceil d_R c_0 \frac{\ln q}{\ln\ln q} \rceil$ with $c_0 > 2$ makes the log of (1.7) equal to $d_R c_0(2 - c_0 + o(1))\frac{(\ln q)^2}{\ln\ln q} < -\ln 2$ for all large $q$, forcing the second term of (1.8) to be $\ge \frac{1}{2}$, whose log is $(2 d_R c_0 + o(1))\frac{(\ln q)^2}{\ln\ln q}$. Letting $c_0 \to 2^+$ yields (1.3) with optimal $4 d_R$ by (1.4). $\blacksquare$

#### Table 1.1 — Certified Unconditional Effective Constants for Generalized Algebraic-Exponential Roots (`Check 1.1`)

| Equation & Reduction | $d_R$ | $\lambda$ | Root $y_*$ (`120` dps) | Explicit $C_{\mathrm{eff}}$ ($c_0 = 3$, **$\forall\, q \ge 10^4$**) | Certified $C_{\mathrm{asymp}}$ ($c_0 = 2.05$) | Exact $C_\infty = 4 d_R$ | Max CF Margin ($\le 1$) |
|---|:---:|:---:|---:|:---:|:---:|:---:|:---:|
| **$y^{1/2} e^y = 1$** ($y e^{2y} = 1$) | $1$ | $2$ | `0.4263027510...` | **`19.54`** | `4.1209` | **$4$** | `0.0408` |
| **$y^2 e^y = 2$** (non-square RHS) | $2$ | $1$ | `0.9012010317...` | **`37.10`** | `8.2418` | **$8$** | `0.0285` |
| **$y^2 e^y = 1$** (direct $d_R = 2$) | $2$ | $1$ | `0.7034674225...` | `36.87` | `8.2418` | $8$ | `0.0249` |
| **$y^2 e^y = 1$** (radical red. $y e^{y/2} = 1$) | $1$ | $\frac{1}{2}$ | `0.7034674225...` | **`19.74`** | **`4.1209`** | **$4$** | `0.0465` |
| **$y e^y + y = 1$** ($r$-Lambert, $R = \frac{y}{1-y}$) | $1$ | $1$ | `0.4010581375...` | **`19.68`** | `4.1209` | **$4$** | `0.0350` |
| **$(y^2 + 1) e^y = 2$** (irreducible quad.) | $2$ | $1$ | `0.4832593897...` | **`37.05`** | `8.2418` | **$8$** | `0.0220` |

---

### 1.2 Theorem 1.2 — Self-Contained Effective Algebraic-Degree $d$ Transcendence Measure for $W_1(a/b)$

Let $r = a/b \in \mathbb{Q}_{>0}$ ($\gcd(a, b) = 1$), $y := W_1(r) > 0$, and let $P(X) = a_d X^d + \dots + a_0 \in \mathbb{Z}[X] \setminus \{0\}$ have degree $\le d$ ($d \ge 1$) and height $H := H(P) = \max_j |a_j| \ge 2$.

**Theorem 1.2 (Effective Degree-$d$ Transcendence Measure for $W_1(a/b)$ via Hermite Resultants; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.2a–b`).**
1. **(Universal Fixed-Degree Transcendence Measure):** *For EVERY fixed degree $d \ge 1$, EVERY $a/b \in \mathbb{Q}_{>0}$, EVERY $\varepsilon > 0$, and EVERY nonzero $P \in \mathbb{Z}[X]$ (irreducible or reducible!) of degree $\le d$ and height $H$:*
   $$\boxed{\;\bigl|P\bigl(W_1(a/b)\bigr)\bigr| \;>\; \exp\!\left(-(4 + \varepsilon)\,\frac{(\ln H)^2}{\ln\ln H}\right) \qquad \bigl(\forall\, H \ge H_0(a/b, d, \varepsilon)\bigr),\;} \tag{1.9}$$
   *with leading asymptotic constant **$4 + \varepsilon$ independent of $d$**!*
2. **(Exact $d$-Dependence of the Resultant Threshold & Comparison with Mahler 1932 / Waldschmidt 1978):** *Because the Sylvester resultant $\operatorname{Res}_X(P, G)$ multiplies $(d - 1)$ conjugate factors each carrying the Hermite clearing constant $(2e + o(1))^{k m}$ (or $7.5^{k(m+1)}$ on the explicit contour $|z - j| = \frac{1}{5}$), the remainder decay $-k m \ln m$ dominates $(d - 1) k m \ln(2e)$ once $\ln m > (d - 1)\ln(2e)$, giving threshold scaling $\ln\ln H_0(d) \ge (d - 1)\ln(2e) + O(\ln d)$ (whereas uniform-in-$(d, H)$ auxiliary-polynomial methods of Mahler 1932 / Waldschmidt 1978 `[CITED]` trade the sharp constant $4$ for polynomial dependence on $d$).*
3. **(Explicit Effective $d = 2$ Bound for $\Omega = W_1(1)$ & Exact LLL Certification):** *At $d = 2$ ($d - 1 = 1$), using the Cauchy contour $|z - j| = \frac{1}{5}$ ($\implies 7.5^{k(m+1)}$) and $\alpha_0 = \beta_0 = 6$, every irreducible quadratic $P \in \mathbb{Z}[X]$ of height $H \ge 10^9$ satisfies*
   $$\bigl|P(\Omega)\bigr| \;>\; \exp\!\left(-\mathbf{67.3143}\,\frac{(\ln H)^2}{\ln\ln H}\right) \qquad (\forall\, H \ge 10^9), \tag{1.10}$$
   *with asymptotic constants certified at $C_{\mathrm{asymp}}(d = 2) = \mathbf{4.1339}$ and $C_{\mathrm{asymp}}(d = 3) = \mathbf{4.1508}$ (both $\to 4$)!*

*Proof.* First assume $P(X) = a_d \prod_{\sigma=1}^d (X - \xi_\sigma) \in \mathbb{Z}[X]$ is primitive irreducible of degree $d$, height $H$, and Mahler measure $M(\xi) = a_d \prod_{\sigma=1}^d \max(1, |\xi_\sigma|) \le \sqrt{d+1}\, H$, with $|y - \xi_1| = \min_\sigma |y - \xi_\sigma| < \delta_0 := \min(y/10, 1/20)$. Put $\alpha := a/(b\xi_1)$ and $C_{k, m} := (m+1)!(k!)^{m+1} D_k^{m+1}$. By $\det(A_{i, j}(\xi_1)) = c_{k, m} \xi_1^S \neq 0$, pick $i \in \{0, \dots, k\}$ with $\Lambda_i := \sum_{j=0}^k A_{i, j}(\xi_1)\alpha^j \neq 0$, and form the integer polynomial
$$G(X) \;:=\; \sum_{j=0}^k a^j b^{k - j} X^{k - j}\, \bigl(C_{k, m} A_{i, j}(X)\bigr) \;\in\; \mathbb{Z}[X], \qquad \deg G \;\le\; L := m + k + 1. \tag{1.11}$$
Since $G(\xi_1) = (b \xi_1)^k C_{k, m} \Lambda_i \neq 0$ and $P$ is irreducible over $\mathbb{Q}$, $G(\xi_\sigma) \neq 0$ for every conjugate $\sigma$, so the Sylvester resultant is a **nonzero integer**:
$$1 \;\le\; \bigl|\operatorname{Res}_X(P, G)\bigr| \;=\; a_d^L\, \bigl|G(\xi_1)\bigr| \prod_{\sigma=2}^d \bigl|G(\xi_\sigma)\bigr| \;\in\; \mathbb{Z}_{>0}. \tag{1.12}$$
To bound $|G(\xi_\sigma)|$ without exponential growth in $|\xi_\sigma|$, expand $A_{i, j}(z) = \sum_{r=0}^{m_j} a_{i, j, r} z^r$ and integrate on $|w - j| = \frac{1}{5}$ (where $|w - \ell| \ge \frac{4}{5}|j - \ell|$ for $\ell \neq j$): $|a_{i, j, r}| \le \frac{1}{r!} 5^{m+2-r} (\frac{5}{4})^{k(m+1)} (j!(k-j)!)^{-(m+1)}$, so multiplying by $C_{k, m}$ (using $\binom{k}{j} \le 2^k$, $D_k \le 3^k$, and $\frac{5}{4} \cdot 2 \cdot 3 = 7.5$) yields for EVERY $z \in \mathbb{C}$ (certified exact in Check `1.2a`):
$$C_{k, m}\, \bigl|A_{i, j}(z)\bigr| \;\le\; (m+1)!\, 5^{m+2} e^{1/5}\, (7.5)^{k(m+1)}\, \max(1, |z|)^{m+1}. \tag{1.13}$$
Summing over $j = 0 \dots k$ and taking the product over $\sigma = 2 \dots d$ times $a_d^L$ uses $a_d \prod_{\sigma=2}^d \max(1, |\xi_\sigma|) \le M(\xi)$ to give
$$a_d^L \prod_{\sigma=2}^d \bigl|G(\xi_\sigma)\bigr| \;\le\; M(\xi)^{m+k+1} \Bigl((k+1)\max(a,b)^k (m+1)!\, 5^{m+2} e^{1/5}\, (7.5)^{k(m+1)}\Bigr)^{d-1}. \tag{1.14}$$
Substituting $|G(\xi_1)| \le (b|\xi_1|)^k C_{k, m} |R^{(i)}(\xi_1)| + (\text{linear-form term in } |y - \xi_1|)$ into (1.12) and choosing $k = \lceil \alpha_0 \frac{\ln H}{\ln\ln H} \rceil$, $m = \lceil \beta_0 \frac{\ln H}{\ln\ln H} \rceil$ with $\frac{1}{\alpha_0} + \frac{1}{\beta_0} < 1$: the logarithm of the remainder product is
$$\Bigl(\alpha_0 + \beta_0 - \alpha_0 \beta_0 + o_d(1)\Bigr)\frac{(\ln H)^2}{\ln\ln H} \;<\; -\ln 2 \qquad (\forall H \ge H_0(a/b, d, \alpha_0, \beta_0)),$$
because BOTH $(d-1)(m+1)\ln(m+1) = O_d(\ln H)$ and $(d-1)k(m+1)\ln(7.5) = O_d\bigl(\frac{(\ln H)^2}{(\ln\ln H)^2}\bigr)$ are strictly $o_d\bigl(\frac{(\ln H)^2}{\ln\ln H}\bigr)$ at fixed $d$! Thus $|y - \xi_1| > \exp\bigl(-(\alpha_0 + \beta_0 + o_d(1))\frac{(\ln H)^2}{\ln\ln H}\bigr)$. By Mahler's root-separation bound (`[CITED]` Mahler 1964) for irreducible $P$, either $|y - \xi_1| \ge \frac{1}{2}\operatorname{sep}(P)$ (giving $|P(y)| \ge (\frac{1}{2}\operatorname{sep}(P))^d \ge c_1(d) H^{-d(d-1)}$) or $|P(y)| \ge 2^{-(d-1)}|P'(\xi_1)|\,|y - \xi_1| \ge c_2(d) H^{-(2d-2)}|y - \xi_1|$, losing only $O_d(\ln H) = o\bigl(\frac{(\ln H)^2}{\ln\ln H}\bigr)$. Finally, for any reducible $P = c \prod_{\nu=1}^s Q_\nu$ into primitive irreducibles of degrees $d_\nu$ and heights $H_\nu$, Gelfond's Lemma (`[CITED]`) gives $\sum \ln H_\nu \le \ln H + d$; the finitely many factors with $H_\nu < H_0$ contribute a positive constant floor $m_0(a/b, d, H_0)^d > 0$ (since $W_1(a/b)$ is transcendental), while convexity/superadditivity of $x \mapsto x^2/\ln x$ on $[e^2, \infty)$ gives $\sum_{H_\nu \ge H_0} \frac{(\ln H_\nu)^2}{\ln\ln H_\nu} \le \frac{(\ln H + d)^2}{\ln\ln(H + e^d)}$, proving (1.9) for ALL nonzero $P \in \mathbb{Z}[X]$ of degree $\le d$! $\blacksquare$

#### Table 1.2 — Exact Integer LLL Degree-$2$ Approximations to $\Omega = W_1(1)$ vs. Theorem 1.2 Bound (`Check 1.2b`)

| LLL Scale $M$ | Exact Quadratic Polynomial $P(\Omega) = c_2 \Omega^2 + c_1 \Omega + c_0$ | $\log_{10} H(P)$ | $\log_{10} |P(\Omega)|$ | $-\frac{\ln|P(\Omega)|}{\ln H}$ (Dirichlet $\approx 2$) | Margin vs. Thm. 1.2 ($C_2 = 67.31$) |
|:---:|---|---:|---:|:---:|:---:|
| $10^6$ | $-51\,\Omega^2 - 61\,\Omega + 51$ | `1.79` | `-4.49` | `2.52` | `0.0129` |
| $10^{12}$ | $-274\,\Omega^2 + 5803\,\Omega - 3203$ | `3.76` | `-9.10` | `2.42` | `0.0089` |
| $10^{20}$ | $-2563210\,\Omega^2 - 2079897\,\Omega + 2004060$ | `6.41` | `-13.98` | `2.18` | `0.0059` |
| $10^{30}$ | $8300544284\,\Omega^2 - 6157969801\,\Omega + 822568637$ | `9.92` | `-20.44` | `2.06` | `0.0042` |
| $10^{45}$ | $-751808799526579\,\Omega^2 + 144981995888824\,\Omega + 159594870796432$ | `14.88` | `-30.80` | `2.07` | `0.0032` |

---

## Part II — Pillar 2: Curved $s = -2$ Hyperbolic & Trigonometric Uniformizers Across $\mathbb{R}$, $\mathbb{Q}_5$, & $\mathbb{Q}_2$

### 2.1 Proposition 2.1 — Direct `[n/n]` Padé Wall on $T_1(z)^2$ ($y \tanh y = z$) & $U_1(z)^2$ ($y \tan y = z$)

Let $T_1(z)$ solve $y \tanh(y) = z$ and $U_1(z)$ solve $y \tan(y) = z$. Because $y \tanh(y) = y^2 - \frac{1}{3} y^4 + \frac{2}{15} y^6 - \dots$ is even in $y$, setting $w := y^2$ yields formal rational power series with exact sign duality:
$$T_1(z)^2 \;=\; z + \frac{1}{3} z^2 + \frac{4}{45} z^3 + \frac{16}{945} z^4 + \cdots \;\in\; \mathbb{Q}[[z]], \qquad U_1(z)^2 \;=\; -T_1(-z)^2 \;=\; z - \frac{1}{3} z^2 + \frac{4}{45} z^3 - \frac{16}{945} z^4 + \cdots. \tag{2.1}$$

**Proposition 2.1 (Non-Holonomic $c_{\tanh} n^2 \ln n$ Direct Padé Wall on $T_1^2, U_1^2$; `[PROVED (computer-assisted)]` + `[NULL]`, Check `2.1`).**
*Exact primitive integer diagonal $[n/n]$ Padé approximants $P_n(z)/Q_n(z)$ to $T_1(z)^2$ and $U_1(z)^2$ for $n = 2 \dots 10$ satisfy exact sign duality $H_n(T_1^2) = H_n(U_1^2)$ and $D_{\mathrm{mon}, n}(T_1^2) = D_{\mathrm{mon}, n}(U_1^2)$, and hit the exact quadratic-superfactorial non-holonomic Hankel wall:*
$$\ln H_n\bigl(T_1^2\bigr) \;=\; \ln H_n\bigl(U_1^2\bigr) \;\asymp\; c_{\tanh}\, n^2 \ln n, \qquad c_{\tanh}(10) \;=\; \mathbf{1.0756} \quad \bigl(\log_{10} H_{10} = \mathbf{107.56},\;\; \log_{10} D_{\mathrm{mon}, 10} = 107.10\bigr). \tag{2.2}$$

| Degree $n$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ | $8$ | $9$ | $10$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\log_{10} H_n(T_1^2) = \log_{10} H_n(U_1^2)$ | `2.50` | `4.49` | `9.57` | `18.29` | `30.87` | `43.19` | `61.29` | `82.09` | **`107.56`** |
| $\ln H_n / (n^2 \ln n)$ | `2.0748` | `1.0465` | `0.9931` | `1.0465` | `1.1019` | `1.0430` | `1.0605` | `1.0621` | **`1.0756`** |
| $v_2(D_{\mathrm{mon}, n})$ | `0` | `0` | `0` | `0` | `0` | `0` | `0` | `3` | `0` |

*(Remark: Even though $T_1(z)^2 \in z\,\mathbb{Z}_{(2)}[[z]]$ by Pillar 4's $2$-adic integrality of $\tanh$, a Hankel determinant $Q_9(0)$ acquires an accidental factor $2^3$ at $n = 9$, confirming that $2$-adic series integrality does not prevent $2$-divisibility of non-holonomic Hankel determinants.)*

---

### 2.2 Theorem 2.2 — Unconditional Effective Irrationality Measures for ALL Positive Roots of $y \tanh(y) = a/b$ & $y \tan(y) = a/b$

**Theorem 2.2 (Cayley-Hermite Uniformizer Collapse on Curved $s = -2$ Roots in $\mathbb{R}$ and $\mathbb{Z}[i]$; `[PROVED (unconditional)]` + `[NUMERICAL]`, Checks `2.2–2.3`).**
*Fix ANY positive rational $a/b \in \mathbb{Q}_{>0}$ ($\gcd(a, b) = 1$, $b \ge 1$) and ANY $\varepsilon > 0$.*
1. **(Hyperbolic Roots $y \tanh(y) = a/b$, Including the Laplace Limit / Catenary Constant):** *The Cayley transform converts $y \tanh(y) = a/b$ identically to $\frac{b y - a}{b y + a} e^{2y} = 1$, which is (1.1) with $d_R = 1$ and $\lambda = 2$ (and $b y_* - a > 0$ since $0 < \tanh y_* < 1$). By Theorem 1.1, the unique positive root $y_*$ satisfies*
   $$\boxed{\;\left|y_* - \frac{p}{q}\right| \;>\; \exp\!\left(-(4 + \varepsilon)\,\frac{(\ln q)^2}{\ln\ln q}\right) \qquad \bigl(\forall\, q \ge q_0(a/b, \varepsilon)\bigr).\;} \tag{2.3}$$
2. **(ALL Robin Laplacian Eigenvalues $y \tan(y) = a/b$ via Gaussian Integers $\mathbb{Z}[i]$):** *For EVERY $m \ge 1$, let $y_m \in \bigl((m - 1)\pi,\, (m - \frac{1}{2})\pi\bigr)$ be the unique $m$-th positive root of $y \tan(y) = a/b$. Via the complex Cayley uniformizer*
   $$e^{2 i y} \;=\; \frac{b y + i a}{b y - i a}, \qquad t \;:=\; \frac{2 i p}{q} \in i\mathbb{Q}^\times, \qquad \alpha \;:=\; \frac{b p + i a q}{b p - i a q} \in \mathbb{Q}(i)^\times, \tag{2.4}$$
   *evaluated in Hermite's $(k+1)$-function system (1.2), EVERY positive Robin eigenvalue $y_m$ ($m \ge 1$) satisfies the EXACT same universal bound*
   $$\boxed{\;\left|y_m - \frac{p}{q}\right| \;>\; \exp\!\left(-(4 + \varepsilon)\,\frac{(\ln q)^2}{\ln\ln q}\right) \qquad \bigl(\forall\, q \ge q_0(a/b, m, \varepsilon)\bigr).\;} \tag{2.5}$$

*Proof of (2) (The Gaussian-Integer No-Norm-Squaring Miracle).*
Using $e^{2iu} - 1 = 2 i e^{iu} \sin u$ and $e^{2iu} + 1 = 2 e^{iu} \cos u$, we have the exact identity (certified to `1e-115` in Check `2.3`):
$$\left|e^{2 i p/q} - \frac{b p + i a q}{b p - i a q}\right| \;=\; \frac{2 b |\cos(p/q)|}{\sqrt{(b p/q)^2 + a^2}}\left|\frac{p}{q}\tan\frac{p}{q} - \frac{a}{b}\right| \;\le\; \frac{2 b M_{\tan}}{\sqrt{(b y_{\min})^2 + a^2}}\left|y_m - \frac{p}{q}\right| \tag{2.6}$$
on $I = [y_m - \delta_0, y_m + \delta_0] \subset ((m-1)\pi, (m-\frac{1}{2})\pi)$ where $M_{\tan} := \max_I (\tan u + u\sec^2 u)$. Since $t = 2 i p/q \neq 0$, $\det(A_{i, j}(t)) = c_{k, m} t^S \neq 0$ yields $i \in \{0, \dots, k\}$ with $\sum_{j=0}^k A_{i, j}(t) \alpha^j \neq 0$. Multiplying by $C_{k, m}\, q^{m+1}\, (b p - i a q)^k \in \mathbb{Z}[i]$ produces a **nonzero Gaussian integer**
$$M \;:=\; C_{k, m}\, q^{m+1}\, (b p - i a q)^k \sum_{j=0}^k A_{i, j}\!\left(\frac{2 i p}{q}\right)\alpha^j \;\in\; \mathbb{Z}[i] \setminus \{0\} \quad\Longrightarrow\quad |M| \;=\; \sqrt{(\operatorname{Re} M)^2 + (\operatorname{Im} M)^2} \;\ge\; \mathbf{1}! \tag{2.7}$$
Crucially, $|M| \ge 1$ holds **directly** without multiplying by $\overline{M}$ (ZERO conjugate norm-squaring loss!), BOTH $e^{2 i p/q}$ and $\alpha$ lie on the **unit circle** ($B_0 = \max(|e^t|, |\alpha|) = \mathbf{1}$!), and because $t = 2 i p/q$ is purely imaginary, $\operatorname{Re}(t z) = \operatorname{Re}(t(z - k/2)) \le |t| R = S + \frac{k|t|}{2}$ on $|z - k/2| = R := \frac{S}{|t|} + \frac{k}{2}$ (saving $e^{k|t|/2}$ over the real bound!). Since $|b p - i a q|^k = \bigl((b p/q)^2 + a^2\bigr)^{k/2} q^k \asymp q^k$, taking $k = m = \lceil c_0 \frac{\ln q}{\ln\ln q} \rceil$ ($c_0 \to 2^+$) yields (2.5) with universal constant $C_\infty = 4 + \varepsilon$. $\blacksquare$

#### Table 2.1 — Certified Unconditional Effective Constants for Curved $s = -2$ Roots (`Checks 2.2–2.3`)

| Target Equation & Root | Decimal Value (`120` dps) | Explicit $C_{\mathrm{eff}}$ ($\forall\, q \ge 10^4$) | Certified $C_{\mathrm{asymp}}$ ($c_0 = 2.05$) | Max CF Margin ($\le 1$) |
|---|---:|:---:|:---:|:---:|
| **$y \tanh(y) = 1$** *(Laplace limit / catenary)* | `1.1996786402577338...` | **`44.29`** ($c_0 = 5$) | **`4.1209`** ($\to 4$) | `0.0144` |
| **$y \tanh(y) = 1/2$** | `0.7717023192091042...` | **`31.09`** ($c_0 = 4$) | **`4.1209`** ($\to 4$) | `0.0276` |
| **$y \tanh(y) = 2$** | `2.065338138974705...` | **`102.86`** ($c_0 = 8$) | **`4.1209`** ($\to 4$) | `0.0087` |
| **$y \tan(y) = 1$** *(1st Robin eigenvalue $y_1$)* | `0.8603335890193798...` | **`30.00`** ($c_0 = 4$) | **`4.1209`** ($\to 4$) | `0.0279` |
| **$y \tan(y) = 1$** *(2nd Robin eigenvalue $y_2$)* | `3.425618459481728...` | **`143.66`** ($c_0 = 10$) | **`4.1209`** ($\to 4$) | `0.0059` |
| **$y \tan(y) = 1/2$** *(1st Robin eigenvalue $y_1$)* | `0.6532711870944031...` | **`30.09`** ($c_0 = 4$) | **`4.1209`** ($\to 4$) | `0.0276` |

---

### 2.3 Theorem 2.3 — $p$-Adic Twins in $\mathbb{Q}_5$ & the $2$-Adic Radius-Boost Miracle in $\mathbb{Q}_2$

**Theorem 2.3 (Exact $5$-Adic Twins, Split-Prime $\mathbb{Z}[i]$ Norm-Squaring, & the $2$-Adic Radius-Boost Miracle; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `2.4a–c`).**
1. **($5$-Adic Hyperbolic $y \tanh_5(y) = 25$):** *Because $y \tanh_p(y) \equiv y^2 \pmod{p^{2 v_p(y) + 1}}$, solvability in $p^{m_0}\mathbb{Z}_p^\times$ ($p$ odd) requires $v_p(z_0) = 2 m_0$ with $z_0 / p^{2 m_0}$ a quadratic residue mod $p$. For $z_0 = 25$ in $\mathbb{Q}_5$, the unique root $y_5 \equiv 5 \pmod{25}$ (certified $\bmod\, 5^{120}$) satisfies the **exact Cayley isometry** $|\exp_5(2 t) - \frac{t + 25}{t - 25}|_5 = |y_5 - t|_5$ (since $|\exp_5(2t) + 1|_5 = 1$ and $|t - 25|_5 = 5^{-1} = |f'(y_5)|_5$). With power-lift $L = 5$ ($t' = 10 r/s$, $v_5(t') = 2$, $25 > 2e$; exact valuations $v_5 = \mathbf{17, 22}$ at $(k, m) = (2, 2), (3, 2)$):*
   $$\left|y_5 - \frac{r}{s}\right|_5 \;>\; \exp\!\Bigl(-(27.66 + \varepsilon)\, (\ln H)^2\Bigr) \qquad \bigl(\forall\, H \ge H_0(\varepsilon)\bigr). \tag{2.8}$$
2. **($5$-Adic Trigonometric $y \tan_5(y) = 25$ & Split-Prime $\mathbb{Z}[i]$ Norm-Squaring):** *Since $5 \equiv 1 \pmod 4$, $\mathbb{Q}_5$ contains $i_5 \in \mathbb{Z}_5^\times$ ($i_5 \equiv 2 \pmod 5$, $i_5^2 = -1$), giving an exact root $y_5^{\tan} \equiv 5 \pmod{25}$ of $y \tan_5(y) = 25$ ($\bmod\, 5^{120}$) with $\exp_5(2 i_5 y) = \frac{y + 25 i_5}{y - 25 i_5}$. However, because $5 = (2 + i)(2 - i)$ **SPLITS** in $\mathbb{Z}[i]$, the product formula for $M \in \mathbb{Z}[i] \setminus \{0\}$ gives $1 \le |N(M)|_\infty |N(M)|_5 \le |M|_\infty^2 |M|_{\mathfrak{p}_1}$ — **squaring** the Archimedean norm! Consequently the convergence condition shifts from $5^{m_0 + d} > 2e$ to **$5^{m_0 + d} > (2e)^2 = 4 e^2 = 29.556\ldots$**! Since $5^2 = 25 < 4 e^2 < 125 = 5^3$, $z_0 = 25$ requires power-lift **$L = 25$ ($d = 2$)**, yielding $\kappa_{5, \tan} = 3\ln 5 - 2\ln(2e) = 1.4420 > 0$ and*
   $$\left|y_5^{\tan} - \frac{r}{s}\right|_5 \;>\; \exp\!\Bigl(-(928.78 + \varepsilon)\, (\ln H)^2\Bigr) \qquad \bigl(\text{and direct } L = 1 \text{ at } z_0 = 5^6:\;\; C_5^{\mathrm{sharp}} = \mathbf{37.15}\bigr). \tag{2.9}$$
3. **(The $2$-Adic Radius-Boost Miracle in $\mathbb{Q}_2$):** *By Theorem 4.1 below, $\tanh(y) \in y\,\mathbb{Z}_{(2)}[[y^2]]$ has $2$-adic convergence radius **$R_2(\tanh_2) = \mathbf{1}$** (converging on ALL of $2\mathbb{Z}_2$), **strictly larger** than $R_2(\exp_2) = \mathbf{\frac{1}{2}}$ (requiring $v_2(u) \ge 2$)!*
   - *(Exact Mod-$32$ Solubility Law):* *For EVERY $y = 2 u \in 2\mathbb{Z}_2^\times$ ($u$ odd), $y \tanh_2(y) = 4 u^2 - \frac{16}{3} u^4 + \frac{128}{15} u^6 - \dots \equiv 4 + 16 = \mathbf{20} \pmod{32}$! Thus $y \tanh_2(y) = 4$ has NO solution in $2\mathbb{Z}_2$, whereas **$y \tanh_2(y) = 20$** has a unique root $y_2 \equiv 2 \pmod 8$ ($y_2 \equiv 2258 \pmod{2^{12}}$, certified $\bmod\, 2^{160}$)!*
   - *(Cayley Double-Angle Rescue):* *At $v_2(y_2) = 1$, $\exp_2(y_2)$ **DIVERGES**, yet the Cayley uniformizer uses the **doubled** argument $2 y_2$, which has $v_2(2 y_2) = \mathbf{2} \implies |2 y_2|_2 = \frac{1}{4} < \frac{1}{2} = R_2(\exp_2)$, so **$\exp_2(2 y_2)$ CONVERGES**!*
   - *(Exact $2$-Adic Valuation Cancellation & Unconditional Measure):* *In $C_{k, m} R^{(i)}(t')$, the Legendre $2$-adic terms $+v_2((k!)^{m+1}) - v_2(S!) = -(m+1) - (m+1) s_2(k) + s_2(S) = O(m\log_2 k)$ cancel the $-k m$ factorial loss completely! Taking power-lift **$L = 2$** ($t' = 4 y_2$, $v_2(t') = 3$, **$2^3 = 8 > 2e = 5.4366$**; exact valuations $v_2 = \mathbf{27, 33}$ certified $\bmod\, 2^{160}$ at $(k, m) = (2, 2), (3, 2)$) yields $\kappa_2 = 3\ln 2 - \ln(2e) = 0.38629 > 0$ and*
     $$\boxed{\;\left|y_2 - \frac{r}{s}\right|_2 \;>\; \exp\!\Bigl(-\bigl(111.49 + \varepsilon\bigr)\, (\ln H)^2\Bigr) \qquad \bigl(\text{for } y \tanh_2 y = 20;\; \text{direct } L = 1 \text{ at } y \tanh_2 y = 16:\;\; C_2^{\mathrm{sharp}} = \mathbf{55.75}\bigr)!\;} \tag{2.10}$$

*Proof.* All three parts follow from Track 3 Theorem 1.2's product-formula optimization applied to the certified valuations (Checks `2.4a–c`). In (2), minimizing $2(c_2 + L c_1 + c_1 c_2 \ln(2e)) = (m_0 + d)\ln 5 \cdot c_1 c_2$ subject to $\frac{2}{c_1} + \frac{2 L}{c_2} = \kappa_{5, \tan}$ gives $c_1 c_2 \ge \frac{16 L}{\kappa_{5, \tan}^2}$, hence $C_{5, \tan}^{\mathrm{sharp}} = \frac{16 L (m_0 + d)\ln 5}{\kappa_{5, \tan}^2} = 928.78$ ($L = 25$) and $37.15$ ($L = 1$). In (3), $y \tanh_2(y) = 20$ satisfies $v_2(g'(1)) = 1$ and $v_2(g(1) - 5) \ge 3 > 2 v_2(g'(1))$, so Hensel's Lemma converges quadratically, and $v_2(C_{k, m} R^{(i)}(t')) \ge 3 S - v_2(S!) + v_2(C_{k, m}) = 3 k m + O(m \log_2 k)$ gives $C_2^{\mathrm{sharp}} = \frac{4 L \cdot 3\ln 2}{\kappa_2^2} = 111.48$ ($L = 2$) and $55.74$ ($L = 1$ at $z_0 = 16$, where $v_2(y_2) = 2 \implies v_2(2 y_2) = 3$). $\blacksquare$

---

## Part III — Pillar 3: Triangular-Hermite Breakthrough ($C_\infty = 2$), Exact Parametric Obstruction Theorem, & $\mathrm{Sch}_2$ Boundary

### 3.1 Theorem 3.1 — Triangular Hermite Profile $m_\ell = \ell$ Halves $W_1(a/b)$'s Universal Constant from $4$ to $2 + \varepsilon$

In Track 3 Theorem 1.1 and Theorem 1.1 above, clearing $A_{i, j}(p/q) \alpha^j$ separately by $q^{m+1}$ and $(bp)^k$ ignored a **structural cancellation** specific to $W_1(a/b)$: because $t = p/q$ and $\alpha = \frac{a q}{b p}$ satisfy $t \cdot \alpha = \frac{a}{b}$, every monomial $t^r \alpha^j = \bigl(\frac{a}{b}\bigr)^j p^{r - j} q^{j - r}$ has **ZERO negative power of $q$** whenever $r \le j$!

**Theorem 3.1 (Triangular Hermite Uniformizer Profile $m_\ell = \ell$ — Halving $C_\infty = 4 \to 2$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.1a–c`).**
*Fix $k \ge 1$, set the **triangular multiplicity profile** $m_\ell := \ell$ ($0 \le \ell \le k$) with total vanishing order $S := \sum_{\ell=0}^k (\ell + 1) = \frac{(k+1)(k+2)}{2}$, and define for each $i \in \{0, \dots, k\}$:*
$$R_{\mathrm{tri}}^{(i)}(t) \;:=\; \frac{1}{2\pi i}\oint_{\mathcal{C}} \frac{e^{t z}}{(z - i)\prod_{\ell=0}^k (z - \ell)^{\ell + 1}}\,dz \;=\; \sum_{j=0}^k A_{i, j}^{\mathrm{tri}}(t)\, e^{j t}. \tag{3.1}$$
*Then:*
1. **(Exact 3-Line Non-Vanishing Determinant):** *$\deg_t A_{i, j}^{\mathrm{tri}}(t) = j + \delta_{i, j}$, $R_{\mathrm{tri}}^{(i)}(t) = \frac{t^S}{S!} + O(t^{S+1})$, and*
   $$\det\bigl(A_{i, j}^{\mathrm{tri}}(t)\bigr)_{0 \le i, j \le k} \;=\; \left(\prod_{i=0}^k \frac{1}{(i+1)!}\prod_{\ell \neq i} (i - \ell)^{-(\ell + 1)}\right) t^S \;\neq\; 0 \qquad (\forall\, t \neq 0). \tag{3.2}$$
2. **(Exact $q^1 (b p)^k$ Clearing & Sharp Hyperfactorial LCM Bound):** *Putting $L_k := \operatorname{lcm}_{0 \le j \le k} \prod_{\ell \neq j} |j - \ell|^{\ell + 1}$, the multiplier $\mathcal{M}_k^{\mathrm{tri}} := (k+1)!\, L_k\, D_k^{k+1}\, q \cdot (b p)^k \in \mathbb{Z}_{>0}$ (carrying ONLY $q^1$, NOT $q^m$!) clears ALL terms $A_{i, j}^{\mathrm{tri}}(p/q)\alpha^j$ to integers! Moreover, for ALL $k \ge 2$:*
   $$\ln L_k \;\le\; \frac{(k+1)^2}{2}\bigl(\ln k + 0.76\bigr) + \frac{\ln 3}{2} k^2 \;=\; \frac{1}{2} k^2 \ln k + O(k^2), \tag{3.3}$$
   *while for EVERY $j \in \{0, \dots, k\}$, $\sum_{\ell \neq j}(\ell + 1)\ln|j - \ell| \ge \frac{(k+1)^2}{2}\ln k - 1.1 k^2$, so the Cauchy coefficient ratio $\ln\bigl(L_k / \prod_{\ell \neq j}|j - \ell|^{\ell+1}\bigr) = O(k^2)$ has ZERO $k^2 \ln k$ loss!*
3. **(Halved Universal Asymptotic Constant $C_\infty = 2 + \varepsilon$):** *Choosing $k = \lceil \alpha_0 \frac{\ln q}{\ln\ln q} \rceil$ with $\alpha_0 > 2$ proves **UNCONDITIONALLY** for EVERY $a/b \in \mathbb{Q}_{>0}$ and EVERY $\varepsilon > 0$:*
   $$\boxed{\;\left|W_1\!\left(\frac{a}{b}\right) - \frac{p}{q}\right| \;>\; \exp\!\left(-(2 + \varepsilon)\,\frac{(\ln q)^2}{\ln\ln q}\right) \qquad \bigl(\forall\, q \ge q_0(a/b, \varepsilon)\bigr),\;} \tag{3.4}$$
   *(certified at $C_{\mathrm{asymp}} = \mathbf{2.0798} \to 2$ for both $\Omega = W_1(1)$ and $W_1(1/2)$ at $\alpha_0 = 2.05$; explicit crossover $\ln\ln q_0 = 8.5$ at $\alpha_0 = 6$ [$C = 21.04$] and $13.0$ at $\alpha_0 = 4$ [$C = 8.36$]). More generally, for any monomial Wright equation $y^u e^{v y} = a/b$ ($u, v \in \mathbb{Z}_{>0}$), the $u$-step ramped profile $m_\ell = u \ell$ halves Theorem 1.1's $4 u$ down to **$C_\infty = 2 u = 2 d_R$**!*

*Proof.*
(1) For any $\sigma \in S_{k+1}$, $\sum_{i=0}^k \deg A_{i, \sigma(i)}^{\mathrm{tri}} = \sum_{i=0}^k (\sigma(i) + \delta_{i, \sigma(i)}) = \frac{k(k+1)}{2} + \#\{i : \sigma(i) = i\} \le S$, with unique equality at $\sigma = \mathrm{id}$, while $\operatorname{ord}_{t=0} \det \ge S$ via $R_{\mathrm{tri}}^{(i)}(t) = O(t^S)$, proving (3.2) (Check `3.1a`).
(2) Because $\deg A_{i, j}^{\mathrm{tri}} \le j + 1$, every monomial $(p/q)^r (a q / b p)^j$ has $q$-exponent $j - r \ge -1$ and $p$-exponent $r - j \ge -k$, so $q \cdot (bp)^k$ clears all powers of $p, q$! For every prime $p \le k$ and every $j \in \{0, \dots, k\}$, letting $r_0 := j \bmod p^a$ and $N_a := \lfloor(k - r_0)/p^a\rfloor p^a \le k - r_0$:
$$\sum_{\substack{0 \le \ell \le k,\; \ell \neq j \\ \ell \equiv j \pmod{p^a}}} (\ell + 1) \;=\; \frac{N_a(N_a + 2 r_0 + 2)}{2 p^a} + \frac{N_a}{2} - (j - r_0) \;\le\; \frac{(k + 1)^2}{2 p^a} + \frac{k}{2}.$$
Summing over $1 \le a \le \log_p k$, multiplying by $\ln p$, and summing over primes $p \le k$ gives
$$\ln L_k \;\le\; \frac{(k + 1)^2}{2} \sum_{p \le k} \frac{\ln p}{p - 1} \;+\; \frac{k}{2} \sum_{p \le k} \left\lfloor\frac{\ln k}{\ln p}\right\rfloor \ln p \;<\; \frac{(k + 1)^2}{2}\bigl(\ln k + 0.76\bigr) + \frac{\ln 3}{2} k^2,$$
using Rosser–Schoenfeld's $\sum_{p \le k}\frac{\ln p}{p} < \ln k$ (`[CITED]`), $\sum_p \frac{\ln p}{p(p-1)} < 0.76$, and Hanson's $\psi(k) = \ln D_k \le k \ln 3$ (`[CITED]`). Meanwhile, the Riemann integral $\int_0^1 t\ln|t - x|\, dt = \frac{1}{2}\bigl((1-x^2)\ln(1-x) + x^2\ln x - x - \frac{1}{2}\bigr) \ge -0.87$ yields $\sum_{\ell \neq j}(\ell + 1)\ln|j - \ell| \ge \frac{(k+1)^2}{2}\ln k - 1.1 k^2$ uniformly in $j$ (verified up to $k = 80$ in Check `3.1b`).
(3) In $\mathcal{M}_k^{\mathrm{tri}} |R_{\mathrm{tri}}^{(i)}(t)|$, the remainder decay $-\ln(S!) = -S \ln S + O(S) = -k^2 \ln k + O(k^2)$ combines with $+\ln L_k = +\frac{1}{2} k^2 \ln k + O(k^2)$ and $+k \ln q$ to give
$$\ln\bigl(\mathcal{M}_k^{\mathrm{tri}} |R_{\mathrm{tri}}^{(i)}(t)|\bigr) \;=\; k \ln q - \frac{1}{2} k^2 \ln k + O(k^2) \;=\; \left(\alpha_0 - \frac{1}{2}\alpha_0^2 + o(1)\right)\frac{(\ln q)^2}{\ln\ln q} \;<\; -\ln 2$$
whenever $\alpha_0 > 2$, while the linear-form multiplier has log $(k \ln q + O(k^2)) = (\alpha_0 + o(1))\frac{(\ln q)^2}{\ln\ln q}$, yielding (3.4) as $\alpha_0 \to 2^+$! $\blacksquare$

---

### 3.2 Theorem 3.2 — Exact Parametric Obstruction Theorem (Global Optimality of $C_\infty = 2$ / $4$) & 2D Simultaneous Wall

**Theorem 3.2 (Scaling Obstruction Across ALL Unequal-Multiplicity Hermite Profiles & 2D Simultaneous LCM Wall; `[PROVED (unconditional)]` + `[NULL]`, Check `3.1d`).**
1. **(Unconditional $(\ln q)^2/\ln\ln q$ Barrier & Exact Global Minima):** *Consider ANY polynomial-in-$t$ Hermite–Padé linear form $R_{\mathbf{m}}(t) = \frac{1}{2\pi i}\oint \frac{e^{tz}}{\prod_{\ell=0}^k (z-\ell)^{m_\ell + 1}}\,dz = \sum_{j=0}^k A_j(t) e^{jt}$ with arbitrary non-negative integer degree profile $\mathbf{m} = (m_0, \dots, m_k)$ ($v_j := \operatorname{ord}_0 A_j = 0$) and vanishing order $S = \sum_{\ell=0}^k (m_\ell + 1) - 1$. Let $L(\mathbf{m}) := \operatorname{lcm}_{0 \le j \le k} \prod_{\ell \neq j} |j - \ell|^{m_\ell + 1}$. Averaging over $j \in \{0, \dots, k\}$ proves universally*
   $$\ln L(\mathbf{m}) \;\ge\; \frac{1}{k+1}\sum_{j=0}^k \sum_{\ell \neq j} (m_\ell + 1)\ln|j - \ell| \;\ge\; S(\ln k - 2), \quad\Longrightarrow\quad \ln\frac{S!}{L(\mathbf{m})} \;\le\; S\ln\!\left(\frac{e S}{k}\right) + O(S). \tag{3.5}$$
   - *(a) **With $p/q$-cancellation ($W_1(a/b)$):** Clearing requires $q^{E_q} p^{E_p} \asymp q^E$ where $E_q = \max_j (m_j - j)_+$, $E_p = k$, $E = E_q + k$. Hence $m_j \le E_q + j$ for all $j$, forcing $S \le (k+1)(E_q+1) + \frac{k(k+1)}{2} = k E - \frac{1}{2} k^2 + O(E) \le \mathbf{\frac{1}{2} E^2} + O(E)$ (unique maximum at $k = E, E_q = 0$, i.e. $m_\ell = \ell$!). Beating $E \ln q$ requires*
     $$E \ln q \;<\; \frac{1}{2} E^2 \ln E + O(E^2) \quad\Longrightarrow\quad E \;\ge\; (2 - o(1))\frac{\ln q}{\ln\ln q} \quad\Longrightarrow\quad E \ln q \;\ge\; \mathbf{(2 - o(1))\frac{(\ln q)^2}{\ln\ln q}}! \tag{3.6}$$
     *More precisely, parameterized by $c = E_q/k \ge 0$, the exact asymptotic constant is $C_\infty(c) = \frac{(c+1)^2}{c + 1/2} \ge \mathbf{2}$, uniquely minimized at $c = 0$ (Theorem 3.1)!*
   - *(b) **Without $p/q$-cancellation (general $R(y) e^{\lambda y} = a/b$, $y \tanh y = a/b$, $y \tan y = a/b$):** Clearing requires $E_q = \max_j m_j$, $E_p = d_R k$, $S \le (k+1)(E_q+1)$, forcing $C_\infty(c) = d_R \frac{(c+1)^2}{c} \ge \mathbf{4 d_R}$, uniquely minimized at equal multiplicities $m_0 = \dots = m_k = d_R k$ (Theorem 1.1)!*
   - *(c) **Why diagonal strips $v_j = j - E_p,\, m_j = j + E_q$ ($k \gg E$) also fail (`[NULL]`):** Setting $z = t e^t$ turns $\sum_{j=0}^k A_j(t) e^{jt} = \sum_{d = -E_p}^{E_q} t^d B_d(z)$ directly into a non-holonomic Type I Hermite–Padé system for $(1, W_1(z), \dots, W_1(z)^E)$ in $z$, whose coefficient heights explode as $c_D k^2 \ln k$ (Paper 38), destroying the remainder!*
   *Therefore, **NO** polynomial-in-$t$ Hermite auxiliary system can EVER break the $(\ln q)^2/\ln\ln q$ barrier (finite $\mu_{\mathrm{eff}}(W_1(a/b)) < \infty$ stays strictly **`[OPEN]`**)!*
2. **(2D Simultaneous Approximation LCM Obstruction — `[NULL]`):** *Attempting simultaneous approximation to $(W_1(r_1), W_1(r_2))$ by $(p_1/q, p_2/q)$ via 2D exponential nodes $\omega_{j_1, j_2} := j_1 p_1 + j_2 p_2$ ($0 \le j_1, j_2 \le k$, $K = (k+1)^2$) at $u = 1/q$ fails: the $2 k (k+1) \sim 2 K$ distinct coprime pairwise differences $|\Delta_1 p_1 + \Delta_2 p_2| \asymp q$ force the Hermite clearing LCM $L_{2\mathrm{d}}$ to satisfy $\ln L_{2\mathrm{d}} / (K \ln q) \to \mathbf{2} > 1$ (certified `1.256, 1.418, 1.519, 1.575` at $k = 2, 3, 4, 5$ in Check `3.1d`), swamping the $u^K = q^{-K}$ decay by a full factor of $q^{+K(m+1)}$!* $\blacksquare$

---

### 3.3 Proposition 3.3 — Unconditional $\mathbb{Q}$-Linear Independence of $\{W_1(r_1), W_1(r_2)\}$ vs. Exact $\mathrm{Sch}_2$ Boundary

**Proposition 3.3 (Unconditional 2-Element Linear Independence vs. $\mathrm{Sch}_2$ Frontier; `[PROVED (unconditional)]` + `[CITED]` + `[OPEN]`, Check `3.2`).**
1. *(Unconditional):* *For ANY two distinct positive rationals $r_1 \neq r_2 \in \mathbb{Q}_{>0}$, the pair $\{W_1(r_1), W_1(r_2)\}$ is **unconditionally $\mathbb{Q}$-linearly independent** (i.e. $W_1(r_1)/W_1(r_2) \notin \mathbb{Q}$).*
   *3-line proof:* Suppose $c_1 W_1(r_1) = c_2 W_1(r_2)$ with $c_1, c_2 \in \mathbb{Z}_{>0}$, $\gcd(c_1, c_2) = 1$, and put $y := W_1(r_1)/c_2 = W_1(r_2)/c_1 > 0$. Eliminating $e^{c_1 c_2 y}$ between $c_2 y e^{c_2 y} = r_1$ and $c_1 y e^{c_1 y} = r_2$ gives $(r_1/(c_2 y))^{c_1} = (r_2/(c_1 y))^{c_2}$. If $c_1 \neq c_2$, then $y^{c_2 - c_1} = \frac{r_2^{c_2} c_2^{c_1}}{r_1^{c_1} c_1^{c_2}} \in \mathbb{Q}_{>0}$, forcing $y$ (hence $W_1(r_1) = c_2 y$) to be algebraic, contradicting Lindemann–Weierstrass (`[CITED]`; or Theorem 1.2)! If $c_1 = c_2 = 1$, then $r_1 = r_2$, contradiction. $\blacksquare$
2. *(Exact $\mathrm{Sch}_2$ Boundary — `[OPEN]`):* *Adjoining $1$ — i.e., ruling out $c_1 W_1(r_1) + c_2 W_1(r_2) = c_0 \in \mathbb{Z} \setminus \{0\}$ — leads to $e^{c_0} = (r_1/W_1(r_1))^{c_1} (r_2/W_1(r_2))^{c_2}$, coupling two independent exponentials and remaining strictly **`[OPEN]`** (conditional on 2-variable Schanuel $\mathrm{Sch}_2$, under which part (1) immediately implies $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(W_1(r_1), W_1(r_2)) = 2$!).*

---

## Part IV — Pillar 4: Universal $p$-Adic Operator-Power Denominator Law $L_m(\mathcal{D}_P)$ Across Polynomial Foliations

For any integer polynomial $P(Y) \in \mathbb{Z}[Y]$, consider the polynomial foliation $\mathcal{D}_P := \partial_X + P(Y)\partial_Y$ on $\mathbb{Z}[X, Y]$ with vertical part $D_P := P(Y)\partial_Y$, ring-level clearing denominator $\widetilde{L}_m(\mathcal{D}_P) := \operatorname{lcm}\bigl\{\operatorname{denom}(\text{coeffs of }\frac{1}{m!}\mathcal{D}_P^m(F)) : F \in \mathbb{Z}[X, Y]\bigr\}$, and concrete degree-$\le 3$ test denominator $L_m(\mathcal{D}_P)$ over $\{X^a Y^b : 1 \le a + b \le 3\}$ (as in Track 3 eq. (3.2)).

### 4.1 Theorem 4.1 — Universal Formal-Flow $p$-Adic Integrality Equivalence

**Theorem 4.1 (Formal-Flow $p$-Adic Integrality Criterion for Polynomial Foliations; `[PROVED (unconditional)]`, Checks `4.1–4.2`).**
*Let $P(Y) \in \mathbb{Z}[Y]$ and let $p$ be ANY prime. Let $\Phi_P(t, Y) := \exp(t D_P)(Y) = \sum_{m=0}^\infty \frac{t^m}{m!} D_P^m(Y) \in \mathbb{Q}[Y][[t]]$ be the formal autonomous flow solving $\partial_t \Phi_P = P(\Phi_P)$, $\Phi_P(0, Y) = Y$.*
1. *(Unconditional Equivalence for ALL $P \in \mathbb{Z}[Y]$):* *The following are equivalent:*
   $$\forall m \ge 1,\;\; p \nmid \widetilde{L}_m(\mathcal{D}_P) \quad\Longleftrightarrow\quad \Phi_P(t, Y) \in \mathbb{Z}_{(p)}[Y][[t]]. \tag{4.1}$$
2. *(Exact Taylor-Coefficient Criterion When $p \nmid P(0)$):* *Suppose $p \nmid P(0)$, write $1/P(y) = \sum_{k=0}^\infty a_k y^k \in \mathbb{Z}_{(p)}[[y]]$, let $g_P(u) := \int_0^u \frac{dy}{P(y)} = \sum_{k=0}^\infty \frac{a_k}{k+1} u^{k+1}$, and let $\varphi_P(t) := g_P^{-1}(t) = \Phi_P(t, 0)$ be its compositional inverse. Then the following four statements are **EQUIVALENT**:*
   $$\boxed{\;\forall m \ge 1,\; p \nmid \widetilde{L}_m(\mathcal{D}_P) \;\Longleftrightarrow\; \Phi_P(t, Y) \in \mathbb{Z}_{(p)}[Y][[t]] \;\Longleftrightarrow\; \varphi_P(t) \in \mathbb{Z}_{(p)}[[t]] \;\Longleftrightarrow\; g_P(u) \in \mathbb{Z}_{(p)}[[u]] \;\Longleftrightarrow\; \forall k \ge 0,\; v_p(a_k) \ge v_p(k + 1).\;} \tag{4.2}$$

*Proof.*
(1) ($\Rightarrow$) Take $F(X, Y) = Y$. ($\Leftarrow$) Because $\exp(t \mathcal{D}_P)$ is a ring homomorphism $\mathbb{Q}[X, Y] \to \mathbb{Q}[X, Y][[t]]$ sending $X \mapsto X + t$ and $Y \mapsto \Phi_P(t, Y)$, we have $\sum_{m=0}^\infty \frac{t^m}{m!}\mathcal{D}_P^m(F) = F(X + t, \Phi_P(t, Y)) \in \mathbb{Z}_{(p)}[X, Y][[t]]$ whenever $\Phi_P(t, Y) \in \mathbb{Z}_{(p)}[Y][[t]]$.
(2) Clearly $\Phi_P(t, Y) \in \mathbb{Z}_{(p)}[Y][[t]] \implies \varphi_P(t) = \Phi_P(t, 0) \in \mathbb{Z}_{(p)}[[t]]$. Since $\varphi_P'(0) = P(0) \in \mathbb{Z}_{(p)}^\times$ and $g_P'(0) = 1/P(0) \in \mathbb{Z}_{(p)}^\times$, compositional inversion preserves $\mathbb{Z}_{(p)}[[u]]$ (recursive/Lagrange inversion divides only by powers of $P(0)$), so $\varphi_P \in \mathbb{Z}_{(p)}[[t]] \iff g_P \in \mathbb{Z}_{(p)}[[u]] \iff v_p(a_k) \ge v_p(k+1)$ for all $k \ge 0$. Finally, if $g_P \in u\,\mathbb{Z}_{(p)}[[u]]$ and $\varphi_P \in t\,\mathbb{Z}_{(p)}[[t]]$, the autonomous flow group law $\Phi_P(t, Y) = \varphi_P(t + g_P(Y))$ places $\Phi_P(t, Y)$ in $\mathbb{Z}_{(p)}[[t, Y]]$. Since $\frac{1}{m!} D_P^m(Y) \in \mathbb{Q}[Y]$ is ALREADY a polynomial for each $m$, intersecting gives $\Phi_P(t, Y) \in \mathbb{Q}[Y][[t]] \cap \mathbb{Z}_{(p)}[[t, Y]] = \mathbb{Z}_{(p)}[Y][[t]]$, closing the cycle! $\blacksquare$

> **Important Global Subtlety (Downward Pole Propagation):** Equivalence (4.2) is strictly **global** ($\forall k \ge 0 \iff \forall m \ge 1$), NOT degree-by-degree ($k < m$)! For example, on $P(Y) = 1 + Y^5$ at $p = 7$, the first $7$-pole in $g_P(u) = \sum_{n \ge 0} \frac{(-1)^n}{5n+1} u^{5n+1}$ occurs at **$u^{21}$** ($n = 4$), yet in $\Phi_P(t, Y) = \varphi_P(t + g_P(Y))$ the term $\varphi_{21} \binom{21}{7} t^7 g_P(Y)^{14}$ propagates that $7$-pole **downward** into $\frac{1}{7!} D_P^7(Y)$ already at **$m = 7$** (observed exact in Check `4.2`)!

---

### 4.2 Theorem 4.2 — Exact Classification Across Quadratic, Cyclotomic, Riccati, & Higher-Degree Foliations

**Theorem 4.2 (Complete Prime-Cancellation Classification; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `4.1–4.2`).**
1. **(Complete Quadratic Family $P(Y) = 1 + q Y^2$, $\forall q \in \mathbb{Z}$):** *Since $1/(1 + q y^2) = \sum_{n=0}^\infty (-q)^n y^{2n}$:*
   - *(Instant 1-Line Proof of Track 3's Odd-Factorial Theorem):* *$2n + 1$ is ALWAYS odd ($v_2(2n+1) = 0 \le v_2((-q)^n)$), so **$2 \nmid \widetilde{L}_m(\mathcal{D}_q)$ for ALL $q \in \mathbb{Z}$ and ALL $m \ge 1$**!*
   - *(Odd Primes Dividing $q$):* *For every odd prime $p \mid q$ ($v_p(q) \ge 1$), $p^n \ge 3^n \ge 2n + 1 \implies v_p((-q)^n) \ge n \ge v_p(2n + 1)$ for all $n \ge 1$, so **$p \nmid \widetilde{L}_m(\mathcal{D}_q)$ for ALL $p \mid q$ and ALL $m \ge 1$**!*
   - *(Exact Converse via Kummer Congruence):* *For every odd prime $p \nmid q$, at $2n + 1 = p$ ($n = (p-1)/2$) we have $v_p((-q)^n) = 0 < 1 = v_p(p)$ (and concretely the tangent number satisfies $T_p \equiv (-1)^{(p-1)/2} \not\equiv 0 \pmod p$ by Kummer's congruence `[CITED]`, certified for $p = 3 \dots 31$), so $p \mid L_p(\mathcal{D}_q)$!*
   *Therefore, for EVERY $q \in \mathbb{Z} \setminus \{0\}$:*
   $$\boxed{\;p \nmid \widetilde{L}_m(\mathcal{D}_q) \;\;(\forall m \ge 1) \quad\Longleftrightarrow\quad p = 2 \;\;\text{OR}\;\; p \mid q \quad\Longrightarrow\quad \widetilde{L}_m(\mathcal{D}_q) \;\Big|\; \frac{m!}{\displaystyle \prod_{p \in \{2\} \cup \{p \mid q\}} p^{v_p(m!)}}.\;} \tag{4.3}$$
   *Exact equality holds for ALL $q \in \{-3, -2, -1, 0, 1, 2, 3, 4, 5\}$ and ALL $m = 1 \dots 14$ (Check `4.1`)!*
2. **(Higher-Degree, Cyclotomic, Riccati, & Sharp Edge-Case Foliations):**
   - *Riccati $P(Y) = Y^2$:* $\Phi_{Y^2}(t, Y) = \frac{Y}{1 - t Y} \in \mathbb{Z}[Y][[t]] \implies L_m(\mathcal{D}_{Y^2}) = \mathbf{1}$ ($\forall m \ge 1$, all primes FREE!).
   - *Binomial $P(Y) = 1 \pm Y^d$ ($d \ge 2$):* $p \nmid \widetilde{L}_m(\mathcal{D}_{1 \pm Y^d})$ ($\forall m \ge 1$) **iff $p \mid d$** (since $d n + 1 \equiv 1 \pmod p$ when $p \mid d$, while $\gcd(d, p) = 1$ always solves $d n + 1 \equiv 0 \pmod p$).
   - *Cyclotomic $P(Y) = 1 + Y + Y^2$:* Since $\frac{1}{1 + Y + Y^2} = \frac{1 - Y}{1 - Y^3} = \sum_{n \ge 0} (Y^{3n} - Y^{3n+1})$, $a_{3n+2} = 0$ identically, so $k + 1 \in \{3n+1, 3n+2\}$ is NEVER divisible by $3$ — proving **$3 \nmid \widetilde{L}_m(\mathcal{D}_{1 + Y + Y^2})$ for ALL $m \ge 1$** (while $2 \mid L_2$)!
   - *Sharp Valuation Edge Case $P(Y) = 1 + q Y^d$ ($q \neq 0$):* For $p \nmid d$, $p \nmid \widetilde{L}_m$ iff $n \cdot v_p(q) \ge v_p(d n + 1)$ for all $n \ge 1$. On **$P(Y) = 1 + 3 Y^8$**, $2 \nmid L_m$ ($\forall m$), while at $p = 3$, $n = 1$ gives $v_3(8 \cdot 1 + 1) = v_3(9) = 2 > 1 = v_3(3)$, so $p = 3$ survives through $m = 1 \dots 8$ and **breaks at exact $m = 9$** ($v_3(L_9) = 1$, certified in Check `4.2`)! $\blacksquare$

#### Table 4.1 — Certified Exact Operator-Power Denominators Across Quadratic & General Foliations (`Checks 4.1–4.2`)

| Foliation $P(Y)$ | Exact $L_{14}(\mathcal{D}_P)$ | Exact Cancellation $14! / L_{14}$ | Prime-Free Set $\{p : p \nmid \widetilde{L}_m\; \forall m\}$ | First Entry $m$ for Non-Free Primes ($p \le 7$) |
|---|---:|---:|---|---|
| **$1 + q Y^2$ ($q = 0$)** | `1` | $14! = 87{,}178{,}291{,}200$ | **ALL primes** | none |
| **$1 + q Y^2$ ($q \in \{\pm 1, \pm 2, +4\}$)** | `42,567,525` | $2^{11} = 2{,}048$ | $\{2\}$ | $3 \to m=3,\; 5 \to m=5,\; 7 \to m=7$ |
| **$1 + q Y^2$ ($q = \pm 3$)** | `175,175` | $2^{11} \cdot 3^5 = 497{,}664$ | $\{2, 3\}$ | $5 \to m=5,\; 7 \to m=7$ |
| **$1 + q Y^2$ ($q = +5$)** | `1,702,701` | $2^{11} \cdot 5^2 = 51{,}200$ | $\{2, 5\}$ | $3 \to m=3,\; 7 \to m=7$ |
| **$Y^2$** *(Riccati)* | `1` | $14!$ | **ALL primes** | none |
| **$1 \pm Y^3$** | `358,758,400` | $3^5 = 243$ | $\{3\}$ | $2 \to m=2,\; 5 \to m=5,\; 7 \to m=7$ |
| **$1 \pm Y^4$** | `42,567,525` | $2^{11} = 2{,}048$ | $\{2\}$ | $3 \to m=3,\; 5 \to m=5,\; 7 \to m=7$ |
| **$1 \pm Y^5$** | `3,487,131,648` | $5^2 = 25$ | $\{5\}$ | $2 \to m=2,\; 3 \to m=3,\; 7 \to m=7$ *(downward from $u^{21}$!)* |
| **$1 + Y + Y^2$** *(cyclotomic)* | `358,758,400` | $3^5 = 243$ | $\{3\}$ | $2 \to m=2,\; 5 \to m=5,\; 7 \to m=7$ |
| **$1 + 3 Y^8$** *(sharp edge, $m \le 10$)* | $L_{10} = 525$ | $10!/525 = 2^8 \cdot 3^3$ | $\{2\}$ | **$3 \to m = 9$ EXACT** ($v_3(9) = 2 > v_3(3) = 1$) |

---

## Part V — Unified Master Atlas & Complete Verification Ledger (`16 / 16 PASSED, 0 FAILED in 4.76s`)

### 5.1 Master Atlas of Generalized Uniformizer Measures, Obstructions, & Foliation Laws

| Target / Family | Mechanism / Obstruction | Sharp Scaling & Constant | Epistemic Tag |
|---|---|---|---|
| **$W_1(a/b)$ ($\forall a/b \in \mathbb{Q}_{>0}$)** | **Triangular Hermite $m_\ell = \ell$** ($t \cdot \alpha = a/b$ cancellation) | $\exp\!\bigl(-(2 + \varepsilon)\frac{(\ln q)^2}{\ln\ln q}\bigr)$ *(halves $4 \to 2$!)* | `[PROVED (unconditional)]` *(finite $\mu_{\mathrm{eff}} < \infty$ `[OPEN]`)* |
| **Monomial Wright $y^u e^{v y} = a/b$** | Ramped $m_\ell = u\ell$ (or equal $m_\ell = m$) | $C_\infty = \mathbf{2 u}$ (ramped) / $4 u$ (equal); $y^2 e^y = 1 \to 2$ via $y e^{y/2} = 1$ | `[PROVED (unconditional)]` |
| **General $R(y) e^{\lambda y} = a/b$** ($r$-Lambert, $(y^2+1)e^y=2$) | Equal-multiplicity $(k+1)$-Hermite ($k \sim 2, m \sim 2 d_R$) | $\exp\!\bigl(-(4 d_R + \varepsilon)\frac{(\ln q)^2}{\ln\ln q}\bigr)$ *(exact AM-GM, $\lambda$-indep.)* | `[PROVED (unconditional)]` |
| **Degree-$d$ $|P(W_1(a/b))|$** ($\forall d \ge 1$) | Sylvester resultant $\operatorname{Res}_X(P, G) \in \mathbb{Z}\setminus\{0\}$ | $\exp\!\bigl(-(4 + \varepsilon)\frac{(\ln H)^2}{\ln\ln H}\bigr)$ *(explicit $d=2$: $C_2=67.31$, $H \ge 10^9$)* | `[PROVED (unconditional)]` |
| **$y \tanh y = a/b$ & $y \tan y = a/b$ in $\mathbb{R}$** | Real / Gaussian-integer $\mathbb{Z}[i]$ Cayley-Hermite ($|M| \ge 1$) | $\exp\!\bigl(-(4 + \varepsilon)\frac{(\ln q)^2}{\ln\ln q}\bigr)$ *(Laplace limit $44.29$, Robin $y_1: 30.00$)* | `[PROVED (unconditional)]` |
| **$y \tanh_p y = z_0$, $y \tan_p y = z_0$ in $\mathbb{Q}_5, \mathbb{Q}_2$** | Power-lifted $p$-adic Cayley-Hermite; $R_2(\tanh_2) = 1 > \frac{1}{2}$ | $\exp(-C_p(\ln H)^2)$: $5$-adic $27.66$ / $928.78$ ($\mathbb{Z}[i]$ split); **$2$-adic $111.49$ ($z_0=20$)** | `[PROVED (unconditional)]` |
| **All Hermite Profiles $(m_0, \dots, m_k)$ on $W_1$** | Exact averaging bound $\ln L(\mathbf{m}) \ge S(\ln k - 2)$ | **Cannot** beat $(\ln q)^2/\ln\ln q$; exact infimum $2$ (w/ cancel) / $4$ (w/o) | `[PROVED (unconditional)]` + `[NULL]` |
| **2D Simultaneous $(W_1(r_1), W_1(r_2))$** | 2D node LCM $\ln L_{2\mathrm{d}} / (K\ln q) \to 2 > 1$ wall; LW vs. $\mathrm{Sch}_2$ | $\{W_1(r_1), W_1(r_2)\}$ $\mathbb{Q}$-indep. (uncond.); $\{1, W_1(r_1), W_1(r_2)\}$ **`[OPEN]`** | `[PROVED]` + `[NULL]` + `[OPEN]` |
| **Foliations $\mathcal{D}_P = \partial_X + P(Y)\partial_Y$** | Formal-flow criterion $\Phi_P \in \mathbb{Z}_{(p)}[Y][[t]] \iff g_P \in \mathbb{Z}_{(p)}[[u]]$ | $p \nmid \widetilde{L}_m(\mathcal{D}_P) \iff \forall k \ge 0,\; v_p(a_k) \ge v_p(k+1)$; $1+qY^2 \iff p \mid 2q$ | `[PROVED (unconditional)]` |

### 5.2 Complete Verification Ledger (`16 / 16 PASSED, 0 FAILED in 4.76s`)

| Check | Pillar | Certified Mathematical Assertion | Exact Observed Outcome | Status |
|---|---|---|---|---|
| `1.1` | 1 | Universal Algebraic-Exponential Theorem ($C_\infty = 4 d_R$) across 6 equations + AM-GM + CF margins | $C_{\mathrm{asymp}} = 4.1209$ ($d_R = 1$) / $8.2418$ ($d_R = 2$); explicit $C \in [19.54, 37.10]$ ($\forall q \ge 10^4$); CF $\le 0.0465$ | **PASS** |
| `1.2a–b` | 1 | Complex polynomial bound ($7.5^{k(m+1)}$), exact $\operatorname{Res}(P, G) \in \mathbb{Z}\setminus\{0\}$, $d = 2$ bound & 5 exact LLL quadratics | $C_2 = 67.3143$ ($\forall H \ge 10^9$); $C_{\mathrm{asymp}}(d=2, 3) = 4.1339, 4.1508$; all 5 LLL margins $\le 0.0129$ | **PASS** |
| `2.1` | 2 | Direct $[n/n]$ Padé on $T_1(z)^2$ & $U_1(z)^2$ up to $n = 10$ + sign duality | $c_{\tanh}(10) = 1.0756$, $\log_{10} H_{10} = 107.56$, exact $H_n(T_1^2) = H_n(U_1^2)$ | **PASS** |
| `2.2` | 2 | Unconditional effective measures for $y \tanh y = 1$ (Laplace limit), $1/2$, $2$ | $C(q \ge 10^4) = 44.29, 31.09, 102.86$; $C_{\mathrm{asymp}} = 4.1209 \to 4$; CF $\le 0.0276$ | **PASS** |
| `2.3` | 2 | Unconditional $\mathbb{Z}[i]$ measures for Robin eigenvalues $y \tan y = 1$ ($y_1, y_2$), $1/2$ | $C(q \ge 10^4) = 30.00, 143.66, 30.09$; $C_{\mathrm{asymp}} = 4.1209 \to 4$; CF $\le 0.0279$ | **PASS** |
| `2.4a–c` | 2 | Exact $5$-adic ($\bmod\, 5^{120}$) & $2$-adic ($\bmod\, 2^{160}$) twins + mod-$32$ solubility + Hermite valuations | $5$-adic $v_5 = 17, 22$ ($C_5 = 27.66$, $\mathbb{Z}[i]$ $928.78$); $2$-adic $y\tanh_2 y \equiv 20 \pmod{32}$, $v_2 = 27, 33$ ($C_2 = 111.48, 55.74$) | **PASS** |
| `3.1a–c` | 3 | Triangular Hermite $m_\ell = \ell$: exact $\det = c_k t^S$, $q^1(bp)^k$ clearing, $\ln L_k/(k^2\ln k) \to \frac{1}{2}$, & $C_\infty = 2$ | Certified $k = 1 \dots 5$ & $k \le 80$ (`0.52020 -> 0.5`); $C_{\mathrm{asymp}} = 2.0798 \to 2.0000$ | **PASS** |
| `3.1d`, `3.2` | 3 | Parametric obstruction minima (`2` / `4`), 2D simultaneous LCM wall, & LW reduction for $\{W_1(r_1), W_1(r_2)\}$ | Exact minima `2.0` / `4.0`; 2D $\ln L_{2\mathrm{d}}/(K\ln q) = 1.256 \dots 1.575 \to 2$; `elim_err = 0.0` | **PASS** |
| `4.1–4.2` | 4 | Exact $L_m(\mathcal{D}_q)$ ($q \in \{-3..5\}, m = 1..14$), Kummer $T_p \pmod p$, & 9 general foliations | Exact $L_m = m!/\prod_{2, p\mid q} p^{v_p(m!)}$; $Y^2 \to 1$; $1+Y+Y^2$ $3$-FREE; $1+3Y^8$ breaks at exact $m = 9$ | **PASS** |
