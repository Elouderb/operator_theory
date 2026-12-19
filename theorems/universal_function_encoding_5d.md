# The Universal Function Encoding Frontier Inside the Collapsed 5D Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$

> *Direct foundations:* [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (Encodings E1–E4 for finite-degree polynomials), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) (local analytic rank profiles $r_f(x)$, $\Psi^{(m)}_{1,q}$ All-or-Nothing Entirety Law, Weierstrass infinite folds, $\ell^2(\mathbb{Z}_{\ge 0})$ shift operator $Q_f$), and [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) (exact $s = -1$ Box–Cox affine law, global $C^\omega$ $(s, \gamma)$-homotopy, nilpotent-to-diagonal distributional limit $\mu_{P, \varepsilon} \to \mu_{P, 0}$).  
> *Verification script:* [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) (**34/34 checks passing** in $4.81\,\mathrm{s}$ at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 50–85-digit `mpmath` + `numpy`/`scipy` Fourier, Gibbs, and 2D approximation benchmarks).

**Date:** 2026-12-13  
**Status:** Complete global function-theoretic, complex-analytic, harmonic-analytic, approximation-theoretic, differential, and distributional theory extending 5D continuous-hyperoperation encodings from polynomials and local Taylor germs to **arbitrary global functions and Schwartz distributions**.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document (using elementary, complex, harmonic, or functional analysis, plus explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof includes an exact symbolic `SymPy` verification executed in [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py). |
| **`[CITED]`** | Standard classical theorem (Wiener–Lévy 1934, Stone–Weierstrass, Cybenko 1989, Leshno–Lin–Pinkus–Schocken 1993, Barron 1993, Schwartz distribution structure & impossibility theorems). |
| **`[NUMERICAL]`** | High-precision `mpmath` (50–85 dps) or `numpy`/`scipy` verification (exact identities to $0$–$10^{-84}$; asymptotics and Gibbs/Voronovskaya rates matching theoretical constants). |
| **`[NULL]`** | Proved obstruction, sharpness wall, fold-point defect, or impossibility theorem refuting a naive global encoding. |
| **`[OPEN]`** | Open mathematical problem identified by this investigation. |

---

## Executive Summary & Master Theorem Index

Previous papers established exact 5D encodings for **polynomials** ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md)), **local analytic Taylor germs** ([`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md)), and their **continuous 5D unification** ([`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md)). This paper pushes the encoding frontier all the way to **arbitrary global functions**—continuous, discontinuous, $L^p$, nowhere-differentiable fractal (Weierstrass), unbounded, meromorphic/Laurent, $L^2(\mathbb{T})$ and Wiener-algebra $A(\mathbb{T})$ Fourier series, multivariate $C(K)$ and ridge/neural networks, and **Schwartz distributions $\mathcal{D}'(\mathbb{R})$**:

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Universal Global Encoding at $s = -1$ Box–Cox — ZERO Poles, ZERO Positivity Restriction** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | At $(a, b) = (2, 2)$, $r_f^{(-1, \mathrm{BC})}(x) = f(x) - 2$ encodes **EVERY** function $f: X \to \mathbb{C}$ on **ANY** set $X$ globally, bijectively, and **isometrically** (zero poles, zero smoothness/positivity assumptions). Confines every bounded positive $f: X \to [m, M]$ strictly inside Strip 1 $r \in (1, 2)$ via $(a, b) = (M + 1, \frac{m}{2(M+1)}) \in \mathbb{R}_{>0}^2$, and every bounded signed $f: X \to [m, M] \subset \mathbb{R}$ via $(a, b) = (1 - R, 1 - R)$ ($R = 2 + |m| + |M|$), with sharp `[NULL]` positive-base Strip-1 bound $M \le \frac{(1+m)^2}{4}$ when $m \le 0$. |
| **I · Thm. I.2** | **Global Pole-Free Construction A ($s = +1$) Encoding for ALL Bounded Positive Functions + Unbounded `[NULL]` Obstruction** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (60 dps) | Proves exact monotonicity law $R'_{a, b}(y) = -\frac{h_{a,b}(y)}{D_{a,b}(y)^2} < 0$ everywhere on $(f_-, f_+)$ iff $a + b > ab$ (and sharp `[NULL]` fold-point defect when $a + b < ab$). Gives TWO explicit constructive pole-free bases for ANY $f: X \to [m, M] \subset (0, \infty)$: (A) $b = 1, a = \kappa = \min(me^{-m}, Me^{-M})$ ($0 < f_- < m \le M < f_+$) and (B) Strip-1 confined base $a = M + 1, b = \frac{m}{2(M+1)}$ ($r_f^{(1)}(x) \in (1, 2)$ globally!). Preserves $C^k, C^\infty, C^\omega$, Lip, Hölder-$C^\alpha$ (**verified on the Weierstrass fractal** $W(x) = 3 + \sum 2^{-k}\cos(7^k\pi x)$ to $4.7 \times 10^{-61}$ with exact $\alpha = \frac{\ln 2}{\ln 7} = 0.356207$!), and $L^p$. Proves sharp `[NULL]` obstruction for unbounded positive $f$ at fixed $(a, b)$, resolved globally via a **$\sigma$-compact Strip-1 atlas** and $s = -1$ Box–Cox homotopy. |
| **II · Thm. II.1** | **Meromorphic & Laurent Series on 5D — Exact Pole-to-Rung-$2$ & Zero-to-Rung-$1$ Compression** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` (85 dps) | Under Construction A ($s = +1$), EVERY isolated pole of order $m \ge 1$ is compressed continuously into the **exact multiplication rung $r = 2$** as a $C^{m-1}$-smooth logarithmic cusp $r_f^{(1)}(z) = 2 + \frac{m}{c_{-m}}(z - z_0)^m\ln\frac{1}{z - z_0} + O(|z - z_0|^m) \to 2$, while EVERY isolated zero of order $m \ge 1$ is compressed continuously into the **exact addition rung $r = 1$** as $r_f^{(1)}(z) = 1 + \frac{a+b}{m\ln(z-z_0)} + \dots \to 1$! Verified to **46–84 digits** on $\frac{z-1}{z-2}$, $(z-2)^{-2}$, and $\Gamma(z)$ at $z_0 = 0, -1, -2$. |
| **II · Thm. II.2** | **Fourier Series, Wiener Algebra $A(\mathbb{T})$, Bilateral $\ell^2(\mathbb{Z})$ Shift Operator $Q_f$, & Nonlinear Gibbs Distortion** | `[PROVED]` + `[CITED]` + `[NUMERICAL]` (55 dps) | Proves Wiener-algebra closure $f \in A(\mathbb{T}) \iff r_f^{(1)} \in A(\mathbb{T})$ (via Wiener–Lévy `[CITED]`). Constructs a **bounded commuting weighted-shift operator $Q_f = Q_+ \oplus Q_-$ on $\ell^2(\mathbb{Z})$** (log-Lipschitz weights $w_k \in [1/\sqrt{2}, \sqrt{2}]$!) encoding **EVERY** $f \in A(\mathbb{T})$ (even non-analytic!) in a single entry $[M_{-1, Q_f}^{\mathrm{zero}}(A_f(e^{i\theta}), -1)]_{0, 1} = f(\theta)$ (verified to $2 \times 10^{-56}$, $\|[Q_f, A_f]\| = 0$). Proves exact **asymmetric nonlinear Gibbs distortion** of square waves under $r_f^{(1)}$ with leading derivative ratio $\frac{R'_{a,b}(2.5)}{R'_{a,b}(2.0)}$ (+63% pole-proximity amplification at $(\frac{1}{2}, 2)$, verified at $N = 200$ to $8 \times 10^{-6}$!). |
| **III · Thm. III.1** | **5D Multivariate Universal Approximation in $C(K)$ ($s = -1$ Tensor-Bernstein & $s = +1$ Construction-A Ridge Networks)** | `[PROVED]` + `[CITED]` + `[NUMERICAL]` | Proves uniform density in $C(K)$ for BOTH $s = -1$ rank mixtures $\sum w_j ((1 - q_j) + q_j \langle v_j, x\rangle)^d$ (with exact $(1 + \frac{\sqrt{n}}{2})\omega_{f,2}(d^{-1/2})$ and $O(1/d)$ Voronovskaya rates) AND **Construction-A ($s = +1$) Strip-1 ridge networks**—turning `polynomial_encoding_6d.md`'s `[NULL]` transcendence obstruction into a **self-contained universal neural activation** requiring ZERO external $\sigma$! Benchmarked on $f(x, y) = \exp(\sin(2x) + \cos(3y))$ on $[0, 1]^2$ (exact $s = +1$ rank profile to $2.9 \times 10^{-55}$; $O(1/d)$ Voronovskaya ratio $0.9846$; ridge networks reaching $1.46 \times 10^{-6}$ and $1.10 \times 10^{-4}$). |
| **IV · Thm. IV.1** | **Exact Functorial Algebra & Rational Derivative-Transport ODE on 5D Rank-Profile Space** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (55 dps) | Proves universal composition equivariance $r_{f \circ g} = r_f \circ g$, induced ring laws $\oplus_{\mathrm{rk}}, \odot_{\mathrm{rk}}$, and the **exact logarithm-free rational derivative transport law** $f'(x) = -\frac{f(a+b-f)}{(r_f - 1)((2-r_f)f + (r_f-1))} r_f'(x)$ (contrast: purely linear $r_{f'} = (r_f)' - 2$ at $s = -1$ Box–Cox vs. nonlinear weighted-Lambert conjugation at $s = +1$; verified to $1.02 \times 10^{-56}$). |
| **IV · Thm. IV.2** | **Encoding Schwartz Distributions $\mathcal{D}'(\mathbb{R})$ via $s = -1$ Box–Cox Duality & Finite-Rank Weak-* Measures (+ $s = +1$ `[NULL]` Obstruction)** | `[PROVED]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` (50 dps) | Encodes **EVERY** $T \in \mathcal{D}'(\mathbb{R})$ linearly via $r_T^{(-1, \mathrm{BC})} = T - 2$ AND realizes every $T \in \mathcal{E}'(\mathbb{R})$ (explicitly $\delta_{x_0}^{(k)}$, $H(x)$, $\operatorname{PV}(1/x)$) as weak-* limits of smooth / finite-rank $s = -1$ measures $\mu_{T, \varepsilon} \xrightarrow{\mathcal{D}'} T$ (verified on $C_c^\infty$ bump to $10^{-13}$, matching exact rate constants $\frac{\varepsilon^2}{4}$ for $H$ to $1.000000$ and $\pi\varepsilon$ for $\operatorname{PV}(1/x)$ to $0.999887$!). Proves sharp **`[NULL]` Dirac-mass collapse** at $s = +1$ (all $\delta$-masses collapse to $r = 2$ with non-integrable poles!). |

---

## Standing Collapsed-5D Notation

In the collapsed 5D coordinate space $\mathcal{M}_5 = (s, u, r, a, b)$ (rational slice; elliptic extension $\mathcal{M}_5(\tau)$ as in [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) §1.2), the continuous rank coordinate $r = n + q$ combines integer rung $n = \lfloor r \rfloor$ and strip position $q = r - n \in [0, 1)$:
- **Strip 1 ($r = 1 + q \in [1, 2]$):** $A_{s, q}^{(\gamma)}(a, b) := (\Phi_{s, q}^{(\gamma)})^{-1}\bigl(\Phi_{s, q}^{(\gamma)}(a) + \Phi_{s, q}^{(\gamma)}(b)\bigr)$.
- **Picard Box–Cox slice ($s = -1, \gamma = 0$):** $\Phi_{-1, q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln\bigl(1 + q(x - 1)\bigr)$, inducing the exact bilinear polynomial operation
  $$A_{-1, q}^{\mathrm{BC}}(a, b) = (a + b - 1) + q(a - 1)(b - 1) \qquad (q = r - 1),$$
  and zero-centered Strip-2 operation $M_{-1, Q}^{\mathrm{zero}}(A, b) := Q^{-1}\bigl((I + QA)^b - I\bigr)$ (at $b = -1$: $M_{-1, Q}^{\mathrm{zero}}(A, -1) = \sum_{k=1}^\infty (-1)^k Q^{k-1} A^k$).
- **Construction A canonical slice ($s = +1, \gamma = 1$):** $\Phi_{1, q}(x) = (1 - q)x + q\ln x$, with Strip-1 stationary locus $\mathcal{L}_1 := \{(a, b) \in \mathbb{R}_{>0}^2 : a + b = ab\}$, Lambert-$W$ invariant $K(a, b) := ab\,e^{-(a + b)} \in (0, e^{-2}]$, positive real poles
  $$0 < f_-(a, b) := -W_0\bigl(-K(a, b)\bigr) < 1 < f_+(a, b) := -W_{-1}\bigl(-K(a, b)\bigr) < \infty,$$
  denominator $D_{a, b}(y) := (a + b - y) + \ln\!\bigl(y / (ab)\bigr)$, and closed-form rank map
  $$R_{a, b}(y) := 1 + \frac{a + b - y}{D_{a, b}(y)} = 1 + \frac{a + b - y}{(a + b - y) + \ln\!\bigl(y / (ab)\bigr)}, \qquad r_f^{(1)}(x) := R_{a, b}\bigl(f(x)\bigr).$$

---

## Part I — Global Pole-Free Function Encoding Theorems ($C(X)$, $L^\infty$, Fractal, Unbounded)

### 1.1 Universal Global Encoding at $s = -1$ Box–Cox (Zero Poles, Zero Positivity Restriction)

In [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) Theorem II.1(1), we discovered that on the Box–Cox Picard slice $(s, \gamma) = (-1, 0)$, the 5D rank profile linearizes identically. Pushing this observation from formal polynomials to **arbitrary functions on arbitrary sets** yields a completely unconditional global encoding theorem with zero regularity, boundedness, or positivity restrictions.

**Theorem I.1 (Universal global isometric encoding at $s = -1$ Box–Cox & Strip-1 confinement; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Let $X$ be **any** nonempty set (no topology, measure, or smoothness required), and consider the entire algebraic continuation $A_{-1, r - 1}^{\mathrm{BC}}(a, b) = (a + b - 1) + (r - 1)(a - 1)(b - 1)$ on $\mathbb{C}^3$.*

1. **(Universal global isometric bijection for ALL $f : X \to \mathbb{C}$):** *Fix the positive base $(a, b) = (2, 2) \in \mathbb{R}_{>0}^2$ (so $a - 1 = b - 1 = 1$ and $a + b - 1 = 3$). Then for **every** function $f : X \to \mathbb{C}$ (continuous, discontinuous, measurable, unbounded, complex-valued, nowhere-differentiable fractal, or multivariate), there exists a **unique** rank profile $r_f^{(-1, \mathrm{BC})} : X \to \mathbb{C}$ solving $A_{-1,\, r_f(x) - 1}^{\mathrm{BC}}(2, 2) = f(x)$ globally on $X$, given by*
   $$\boxed{\;r_f^{(-1, \mathrm{BC})}(x) = f(x) - 2 \qquad (\forall x \in X).\;} \tag{1.1}$$
   *It has **ZERO poles**, requires **ZERO positivity assumption**, and is a **global isometry** in every translation-invariant metric or seminorm:*
   $$\bigl|r_f^{(-1, \mathrm{BC})}(x) - r_g^{(-1, \mathrm{BC})}(x)\bigr| = \bigl|f(x) - g(x)\bigr| \qquad (\forall x \in X),$$
   *preserving $C^k$, $C^\infty$, $C^\omega$, $\mathrm{Lip}$, Hölder-$C^{0,\alpha}$, $L^p$ ($1 \le p \le \infty$), Sobolev $W^{k, p}$, and $BV$ identically (with unit isometric distortion constant $1$ on all differences and derivatives).*

2. **(Strict Strip-1 confinement $r \in (1, 2)$ for ALL bounded functions):** *Let $f : X \to [m, M] \subset \mathbb{R}$ be any bounded real function ($-\infty < m \le M < \infty$).*
   - *(a) Positive range ($0 < m \le M < \infty$) with strictly positive bases $(a, b) \in \mathbb{R}_{>0}^2$:* Setting
     $$a := M + 1 > 1, \qquad b := \frac{m}{2(M + 1)} \in \left(0, \tfrac{1}{2}\right) \tag{1.2}$$
     gives $ab = \frac{m}{2} < m \le f(x) \le M < M + \frac{m}{2(M+1)} = a + b - 1$, confining the unique affine rank profile $r_f^{(-1, \mathrm{BC})}(x) = 1 + \frac{f(x) - (a + b - 1)}{(a - 1)(b - 1)}$ **strictly inside Strip 1**: $r_f^{(-1, \mathrm{BC})}(x) \in (1, 2)$ for every $x \in X$!
   - *(b) Arbitrary signed range ($-\infty < m \le M < \infty$, including $m \le 0$) with signed real bases $(a, b) \in \mathbb{R}^2$:* Setting $R := 2 + |m| + |M| \ge 2$ and $a = b := 1 - R < 0$ gives $A_{-1, 0}^{\mathrm{BC}}(a, b) = 1 - 2R < m \le f(x) \le M < (R - 1)^2 = A_{-1, 1}^{\mathrm{BC}}(a, b)$ and $(a - 1)(b - 1) = R^2 > 0$, again confining $r_f^{(-1, \mathrm{BC})}(x) = 1 + \frac{f(x) + 2R - 1}{R^2} \in (1, 2)$ strictly for every $x \in X$!
   - *(c) Sharp `[NULL]` boundary for strictly positive bases confined to Strip 1:* If one simultaneously requires **both** $(a, b) \in \mathbb{R}_{>0}^2$ **and** $r_f^{(-1, \mathrm{BC})}(x) \in [1, 2]$ on $X$, then necessarily $f(x) > -1$ everywhere, and whenever $m = \inf_X f \le 0$ the upper bound must obey $M = \sup_X f \le \frac{(1 + m)^2}{4}$ (so positive bases confined to Strip 1 cannot encode a signed function taking both $-0.5$ and $+1$).

*Proof.*
(1) At $(a, b) = (2, 2)$, $A_{-1, r-1}^{\mathrm{BC}}(2, 2) = 3 + (r - 1)\cdot 1 = r + 2$, so $r + 2 = f(x) \iff r = f(x) - 2$, which is bijective and globally isometric on $\mathbb{C}^X$ (verified symbolically in `SymPy`, Checks #01–#02).
(2a) For $a = M + 1$ and $b = \frac{m}{2(M+1)}$ ($0 < m \le M$), both $a, b > 0$, $(a - 1)(b - 1) = M\bigl(\frac{m}{2(M+1)} - 1\bigr) < 0$, and $A_{-1, q}^{\mathrm{BC}}(a, b)$ decreases linearly from $a + b - 1 = M + \frac{m}{2(M+1)} > M$ at $q = 0$ ($r = 1$) to $ab = \frac{m}{2} < m$ at $q = 1$ ($r = 2$) (Check #03); hence $r_f^{(-1, \mathrm{BC})}(x) \in (1, 2)$ strictly for all $x \in X$.
(2b) With $R = 2 + |m| + |M|$ and $a = b = 1 - R$: $1 - 2R = -3 - 2|m| - 2|M| < m$ and $(R - 1)^2 = (1 + |m| + |M|)^2 > M$, while $(a - 1)(b - 1) = R^2 > 0$, so $q(f) = \frac{f - (1 - 2R)}{R^2} \in (0, 1)$, i.e. $r_f^{(-1, \mathrm{BC})}(x) \in (1, 2)$.
(2c) For $(a, b) \in \mathbb{R}_{>0}^2$ and $q \in [0, 1]$, $A_{-1, q}^{\mathrm{BC}}(a, b) = (1 - q)(a + b - 1) + q(ab)$ lies between $a + b - 1 > -1$ and $ab > 0$. If $m \le 0$ lies in this interval, then necessarily $a + b - 1 \le m$, so $a + b \le 1 + m$; by AM–GM, $ab \le \frac{(a + b)^2}{4} \le \frac{(1 + m)^2}{4}$, bounding the entire Strip-1 image above by $\frac{(1 + m)^2}{4}$. $\blacksquare$

---

### 1.2 Global Pole-Free Construction A ($s = +1$) Encoding for ALL Bounded Positive Functions & Unbounded `[NULL]` Obstruction

On the canonical Construction A slice ($s = +1$), the denominator $D_{a, b}(y) = (a + b - y) + \ln(y/(ab))$ introduces two positive real Lambert-$W$ poles $0 < f_-(a, b) < 1 < f_+(a, b) < \infty$. A subtle question immediately arises: is $R_{a, b}$ even **injective** across all of $(f_-, f_+)$? We first prove the **exact global monotonicity dichotomy** ($a + b > ab$ vs. $a + b < ab$), and then construct explicit pole-free bases encoding **EVERY** bounded positive function globally as a real-analytic diffeomorphism.

**Theorem I.2 (Global pole-free Construction A encoding, regularity preservation, & sharp unbounded `[NULL]` obstruction; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 60 dps).**
*Fix $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ and let $R_{a, b}(y) = 1 + \frac{a + b - y}{D_{a, b}(y)}$ on $(0, \infty) \setminus \{f_-(a, b), f_+(a, b)\}$.*

1. **(Exact global monotonicity law & fold-point `[NULL]` dichotomy):** *For every $y \in (0, \infty) \setminus \{f_-, f_+\}$,*
   $$\boxed{\;R'_{a, b}(y) = -\frac{h_{a, b}(y)}{D_{a, b}(y)^2}, \qquad h_{a, b}(y) := \frac{a + b}{y} - 1 + \ln\!\left(\frac{y}{ab}\right), \qquad \Phi'_{1,\, R_{a,b}(y) - 1}(y) = \frac{h_{a, b}(y)}{D_{a, b}(y)}.\;} \tag{1.3}$$
   *The auxiliary function $h_{a, b}(y)$ attains its unique global minimum on $(0, \infty)$ at $y = a + b$ with value $h_{a, b}(a + b) = \ln\!\bigl(\frac{a + b}{ab}\bigr)$. Consequently:*
   - **If $a + b > ab$ (equivalently $\frac{1}{a} + \frac{1}{b} > 1$):** *$h_{a, b}(y) > 0$ for **every** $y > 0$, so $R'_{a, b}(y) < 0$ everywhere! In particular, $R_{a, b}$ restricts to a **global real-analytic diffeomorphism** on all three pole-separated intervals:*
     $$(0, f_-) \xrightarrow{\;\sim\;} (-\infty, 1), \qquad (f_-, f_+) \xrightarrow{\;\sim\;} (-\infty, +\infty), \qquad (f_+, \infty) \xrightarrow{\;\sim\;} (2, +\infty), \tag{1.4}$$
     *and $\Phi'_{1,\, R_{a,b}(y) - 1}(y) > 0$ strictly everywhere on $(f_-, f_+)$.*
   - **Sharp `[NULL]` fold-point defect when $a + b < ab$:** *If $a + b < ab$, then $h_{a, b}(a + b) < 0$ while $h_{a, b}(0^+) = h_{a, b}(+\infty) = +\infty$, so $R'_{a, b}$ vanishes at two interior fold points inside $(f_-, f_+)$ (losing global injectivity on $(f_-, f_+)$, though remaining strictly increasing on Strip 1 $[a + b, ab]$).*

2. **(Two explicit constructive pole-free base selections for EVERY bounded positive function):** *Let $X$ be ANY set and $f : X \to [m, M] \subset (0, \infty)$ ($0 < m \le M < \infty$) be ANY bounded positive function. Set $\kappa(m, M) := \min\bigl(m e^{-m},\; M e^{-M}\bigr) > 0$.*
   - **(A) Lambert-$W$ universal envelope base ($b = 1$):** *Choose $b = 1$ and **any** $a > 0$ with $a e^{-a} < e\,\kappa(m, M)$ (explicitly $a := \kappa(m, M)$, or any large $a > 2\ln(1/\kappa) + 2$). Then $a + b > ab$ automatically, $K(a, 1) = e^{-1} a e^{-a} < \kappa(m, M)$, and*
     $$0 < f_-(a, 1) < m \le f(x) \le M < f_+(a, 1) < \infty \qquad (\forall x \in X). \tag{1.5}$$
   - **(B) Strip-1 confined pole-free base ($r_f^{(1)}(x) \in (1, 2)$ globally!):** *Choose*
     $$\boxed{\;a := M + 1 > 1, \qquad b := \frac{m}{2(M + 1)} \in \left(0, \tfrac{1}{2}\right).\;} \tag{1.6}$$
     *Then $a + b > ab$ automatically, and by strict concavity of $D_{a, b}(y)$ ($D''_{a,b}(y) = -y^{-2} < 0$),*
     $$0 < f_-(a, b) < ab = \frac{m}{2} < m \le f(x) \le M < M + 1 < a + b < f_+(a, b) < \infty \qquad (\forall x \in X), \tag{1.7}$$
     *so $r_f^{(1)}(x) = R_{a, b}(f(x)) \in (1, 2)$ lies **strictly inside Strip 1** everywhere on $X$ with exact global reconstruction $A_{1,\, r_f^{(1)}(x) - 1}(a, b) = f(x)$!*

3. **(Exact preservation of ALL classical function spaces, including nowhere-differentiable fractals):** *For either Base (A) or Base (B), $R_{a, b} : [m, M] \xrightarrow{\sim} R_{a, b}([m, M])$ is a $C^\omega$ bi-Lipschitz diffeomorphism with $0 < c_1 \le |R'_{a, b}(y)| \le c_2 < \infty$ on $[m, M]$. Therefore $f \mapsto r_f^{(1)} = R_{a, b} \circ f$ is a global bijection preserving $C^k(X)$, $C^\infty(X)$, $C^\omega(X)$, $\mathrm{Lip}(X)$, Hölder spaces $C^{0, \alpha}(X)$ ($0 < \alpha \le 1$, with identical sharp exponent $\alpha$ and identical nowhere-differentiability!), and $L^p(X, \mu)$ ($1 \le p \le \infty$; $\|r_f^{(1)} - r_g^{(1)}\|_{L^p} \asymp \|f - g\|_{L^p}$).*

4. **(Sharp `[NULL]` obstruction for unbounded positive functions at $s = +1$ & global resolutions):**
   - **Obstruction (`[NULL]`):** *For **every** fixed base $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$, $0 < f_-(a, b) < 1 < f_+(a, b) < \infty$ are strictly finite. Hence **NO** fixed base $(a, b)$ can encode any surjective positive function $f : X \to (0, \infty)$ (or any continuous $f$ on a connected space with $\inf f < f_+$ and $\sup f = \infty$) without hitting $D_{a, b}(f(x)) = 0$ and producing genuine poles $|r_f^{(1)}(x)| = \infty$.*
   - **Resolution 1 ($\sigma$-compact Strip-1 atlas at $s = +1$):** *For **every** $f : X \to (0, \infty)$, covering $X = \bigcup_{n=1}^\infty V_n$ with $V_n := \{x \in X : \frac{1}{n+1} < f(x) < n + 1\}$ and Strip-1 bases $(a_n, b_n) := \bigl(n + 2,\; \frac{1}{2(n+1)(n+2)}\bigr)$ yields a global pole-free Strip-1 atlas with exact $C^\omega$ transition diffeomorphisms $r_{n'} = R_{a_{n'}, b_{n'}} \circ R_{a_n, b_n}^{-1}(r_n)$ on every overlap $V_n \cap V_{n'}$.*
   - **Resolution 2 (Global $s = -1$ Box–Cox lift via 5D $s$-homotopy):** *Transitioning along the $C^\omega$ $(s, \gamma)$-homotopy of [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) Thm. II.1 to $(s, \gamma) = (-1, 0)$ eliminates both poles $f_\pm$ completely (Theorem I.1), providing a single global chart for every unbounded function.*

*Proof.*
(1) Setting $N(y) = a + b - y$ and $L(y) = \ln(y/(ab))$, $D = N + L$ satisfies $N' = -1$, $D' = \frac{1}{y} - 1$, so
$$R'_{a,b}(y) = \frac{-(N + L) - N(y^{-1} - 1)}{D^2} = -\frac{N/y + L}{D^2} = -\frac{h_{a,b}(y)}{D(y)^2}.$$
Similarly, $\Phi'_{1, q(y)}(y) = 1 + q(y)(y^{-1} - 1) = \frac{D + N(y^{-1} - 1)}{D} = \frac{h_{a,b}(y)}{D(y)}$ (both identities verified symbolically in `SymPy`, Checks #04–#06). Since $h'_{a,b}(y) = \frac{y - (a+b)}{y^2}$, $h_{a,b}$ decreases strictly on $(0, a+b)$ and increases strictly on $(a+b, \infty)$, attaining its unique global minimum $\ln\frac{a+b}{ab}$ at $y = a + b$. When $a + b > ab$, $h_{a,b}(y) > 0$ everywhere on $(0, \infty)$, so $R'_{a,b}(y) < 0$ everywhere; checking endpoint limits at $0^+$ ($R \to 1^-$), $f_-^\pm$ ($R \to \mp\infty$), $f_+^\pm$ ($R \to \mp\infty$), and $+\infty$ ($R \to 2^+$) establishes the three global diffeomorphisms (1.4). When $a + b < ab$, $h_{a,b}(a+b) < 0$ while $h_{a,b}(0^+) = h_{a,b}(+\infty) = +\infty$ forces two zeros of $h_{a,b}$ (which lie inside $(f_-, f_+)$ because $R(a+b) = 1 < 2 = R(ab)$ forces $R' > 0$ on $[a+b, ab]$ whereas $R(y) \to -\infty$ as $y \to f_+^-$ forces $R' < 0$ near $f_+$).

(2) Because $g(y) = y e^{-y}$ is unimodal with global maximum at $y = 1$, $\min_{y \in [m, M]} g(y) = \min(g(m), g(M)) = \kappa(m, M) > 0$. For Base (A): $b = 1 \implies a + b = a + 1 > a = ab$, and $K(a, 1) = e^{-1} a e^{-a} < \kappa(m, M)$ whenever $a e^{-a} < e\kappa$ (in particular $a = \kappa$ gives $a e^{-a} < \kappa < e\kappa$); hence $D_{a,1}(y) = \ln(g(y)/K(a,1)) > 0$ on $[m, M]$, proving (1.5). For Base (B): $ab = \frac{m}{2} < m \le M < M + 1 < a + b$, so $a + b > ab$, $D_{a,b}(ab) = a + b - ab > 0$, and $D_{a,b}(a+b) = \ln\frac{a+b}{ab} > 0$. Since $D''_{a,b}(y) = -y^{-2} < 0$, $D_{a,b}$ is strictly concave, so $D_{a,b}(y) > 0$ on all of $[ab, a+b]$, proving (1.7).

(3)–(4) Follow immediately from $0 < c_1 \le |R'_{a,b}(y)| \le c_2 < \infty$ on compact $[m, M]$ (chain rule, Faà di Bruno, and bi-Lipschitz inequality $c_1|y_1 - y_2| \le |R_{a,b}(y_1) - R_{a,b}(y_2)| \le c_2|y_1 - y_2|$), finiteness of $f_\pm(a, b) = -W_{-1/0}(-K(a,b))$, and composition of $C^\omega$ diffeomorphisms on overlaps $V_n \cap V_{n'}$. $\blacksquare$

#### Explicit Fractal Verification: Weierstrass Nowhere-Differentiable Function (`[NUMERICAL]`, 60 dps)

In [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) Part I (Checks #07–#13), we encode the nowhere-differentiable Weierstrass fractal
$$W(x) := 3 + \sum_{k=0}^\infty 2^{-k}\cos(7^k \pi x) \in [1, 5] \qquad \left(\text{exact Hölder exponent } \alpha = \frac{\ln 2}{\ln 7} = 0.356207187\dots\right):$$

| Encoding Base $(a, b)$ | Lambert-$W$ Window $(f_-, f_+)$ | Rank Range of $r_W^{(1)}(x)$ | 60-dps Max Forward Error | Hölder $\alpha$ / Local Derivative Check |
|---|---|---|---|---|
| **Base (A):** $(5e^{-5}, 1) \approx (0.03369, 1)$ | $(0.012129,\; 6.25813)$ | Pole-free on $\mathbb{R}$ | **$1.556 \times 10^{-61}$** | Strict enclosure $K = 0.01198 < \kappa = 0.03369$ |
| **Base (B) (Strip 1):** $(6, \frac{1}{12})$ | $(0.001142,\; 8.97041)$ ($ab = 0.5, a+b = 6.0833$) | **$[1.31995,\; 1.88001] \subset (1, 2)$** | **$4.667 \times 10^{-61}$** | Scale-to-scale slope at $h = 7^{-19}$: $\alpha_W = \mathbf{0.356207}$, $\alpha_{r_W} = \mathbf{0.356206}$; $\frac{|dr|}{|dW|} = 0.21974439$ vs $|R'(W(0))| = 0.21974479$ (rel $1.83 \times 10^{-6}$) |

*(Also verified in Checks #12–#13: unbounded $f(x) = e^x$ at fixed Base (B) hits exact Lambert-$W$ poles at $x_- = -6.7753389$ and $x_+ = 2.1939316$ with $|D| < 6.22 \times 10^{-61}$; the $\sigma$-compact Strip-1 atlas transition $r_5 = R_{a_5, b_5} \circ R_{a_2, b_2}^{-1}(r_2)$ on overlap matches to `0.0` at 60 dps.)*

---

## Part II — Meromorphic / Laurent Series, Fourier Series ($L^2(\mathbb{T})$ & Wiener Algebra $A(\mathbb{T})$), and Gibbs / Pole Geometry

### 2.1 Meromorphic & Laurent Series on 5D — Exact Pole-to-Rung-$2$ and Zero-to-Rung-$1$ Compression

What happens when a meromorphic function $f(z)$ hits an isolated **pole** ($f(z) \to \infty$) or **zero** ($f(z) \to 0$) under the Construction-A 5D encoding $r_f^{(1)}(z)$? Remarkably, **neither** produces a pole in rank space: instead, Construction A's logarithmic denominator **compresses every pole continuously into the exact multiplication rung $r = 2$** and **compresses every zero continuously into the exact addition rung $r = 1$**!

**Theorem II.1 (Meromorphic pole-to-rung-$2$ & zero-to-rung-$1$ compression and Laurent annulus closure; `[PROVED]` + `[NUMERICAL]` to 85 dps).**
*Fix $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$, put $A := a + b$, $B := ab$, and let $f(z)$ be meromorphic on a domain $\Omega \subset \mathbb{C}$.*

1. **(Exact Pole-to-Rung-$2$ Compression with $C^{m-1}$-smooth logarithmic cusp):** *Suppose $f$ has an isolated pole of order $m \ge 1$ at $z_0 \in \Omega$, so $f(z) = c_{-m}(z - z_0)^{-m}\bigl(1 + O(z - z_0)\bigr)$ ($c_{-m} \neq 0$). On any punctured slit disk $0 < |z - z_0| < \delta$ (choosing a continuous branch of $\ln(f(z)/B)$), the exact identity $r_f^{(1)}(z) = 2 + \frac{\ln(f(z)/B)}{f(z) - A - \ln(f(z)/B)}$ yields the universal asymptotic expansions:*
   $$\boxed{\;r_f^{(1)}(z) = 2 + \frac{\ln(f(z)/B)}{f(z)} + \frac{\bigl(\ln(f(z)/B)\bigr)^2 + A\ln(f(z)/B)}{f(z)^2} + O\!\left(\frac{(\ln|f|)^3}{|f|^3}\right),\;} \tag{2.1}$$
   $$\boxed{\;r_f^{(1)}(z) = 2 + \frac{m}{c_{-m}}\,(z - z_0)^m\,\ln\!\left(\frac{1}{z - z_0}\right) + \frac{\ln(c_{-m}/B)}{c_{-m}}\,(z - z_0)^m + O\!\left(|z - z_0|^{m+1}\ln\frac{1}{|z - z_0|}\right) \;\xrightarrow{\;z \to z_0\;}\; 2.\;} \tag{2.2}$$
   *In particular, along every real ray approaching $z_0$ (with $f > 0$), $r_f^{(1)}$ extends across the pole to a **$C^{m-1}$-smooth function** taking the exact multiplication-rung value $r_f^{(1)}(z_0) = 2$ (with $m$-th derivative blowing up logarithmically as $\pm\frac{m!\,m}{c_{-m}}\ln|z - z_0|^{-1}$), while in $\mathbb{C}$ a counterclockwise loop around $z_0$ induces the vanishing logarithmic monodromy $\Delta r_f^{(1)}(z) = -\frac{2\pi i m}{c_{-m}}(z - z_0)^m\bigl(1 + O(z - z_0)\bigr)$.*

2. **(Exact Zero-to-Rung-$1$ Compression):** *Suppose $f$ has an isolated zero of order $m \ge 1$ at $z_0 \in \Omega$, so $f(z) = c_m(z - z_0)^m\bigl(1 + O(z - z_0)\bigr)$ ($c_m \neq 0$). Writing $L(z) := \ln(f(z)/B) = m\ln(z - z_0) + \ln(c_m/B) + O(z - z_0)$, for every integer $N \ge 1$:*
   $$\boxed{\;r_f^{(1)}(z) = 1 + \sum_{k=1}^N (-1)^{k-1}\frac{A^k}{L(z)^k} + O\!\left(\frac{1}{|L(z)|^{N+1}}\right) = 1 + \frac{a + b}{m\ln(z - z_0)} - \frac{(a + b)\bigl(a + b + \ln(c_m/B)\bigr)}{m^2\bigl(\ln(z - z_0)\bigr)^2} + O\!\left(\frac{1}{|\ln(z - z_0)|^3}\right) \;\xrightarrow{\;z \to z_0\;}\; 1.\;} \tag{2.3}$$
   *Every zero of $f$ is therefore compressed continuously into the exact addition rung $r = 1$ (with a non-Lipschitz inverse-logarithmic modulus of continuity).*

3. **(Laurent-Series Annulus Closure):** *If $f(z) = \sum_{n=-\infty}^\infty c_n z^n$ is holomorphic on an annulus $\mathbb{A}(r_1, r_2) = \{r_1 < |z| < r_2\}$ with $f(\mathbb{A}) \subset \mathbb{C} \setminus (-\infty, 0]$ avoiding $f_\pm(a, b)$ (in particular, whenever $\operatorname{Re} f > 0$ on $\mathbb{A}$ and $f(\mathbb{A}) \cap \{f_-, f_+\} = \emptyset$, e.g. by selecting $(a, b)$ via Theorem I.2), then $r_f^{(1)}(z) = \sum_{n=-\infty}^\infty \rho_n z^n$ is itself a **globally convergent holomorphic Laurent series** on $\mathbb{A}(r_1, r_2)$.*

*Proof.*
(1) Algebraically, $\frac{A - w}{A - w + L} = 1 - \frac{L}{A - w + L} = 1 + \frac{L}{w - A - L}$ for $w = f(z)$, $L = \ln(w/B)$. Thus
$$r_f^{(1)}(z) = 1 + \left(1 + \frac{L}{w - A - L}\right) = 2 + \frac{L}{w}\cdot\frac{1}{1 - \frac{A + L}{w}} = 2 + \frac{L}{w} + \frac{L^2 + A L}{w^2} + O\!\left(\frac{|L|^3}{|w|^3}\right),$$
proving (2.1). Substituting $w = c_{-m}(z - z_0)^{-m}(1 + O(z - z_0))$ gives $L = m\ln\frac{1}{z - z_0} + \ln\frac{c_{-m}}{B} + O(z - z_0)$ and $w^{-1} = c_{-m}^{-1}(z - z_0)^m(1 + O(z - z_0))$; multiplying produces (2.2). Differentiating $(z - z_0)^m\ln(z - z_0)^{-1}$ $j$ times yields a $O(|z - z_0|^{m-j}\ln|z - z_0|^{-1})$ term vanishing at $z_0$ for $0 \le j \le m - 1$ and blowing up logarithmically at $j = m$.
(2) Near a zero of order $m$, $w = O(|z - z_0|^m) = O(e^{\operatorname{Re} L})$ is exponentially negligible compared to every power $L^{-k}$, so
$$r_f^{(1)}(z) = 1 + \frac{A - w}{L\bigl(1 + \frac{A - w}{L}\bigr)} = 1 + \sum_{k=1}^N (-1)^{k-1}\frac{A^k}{L^k} + O\bigl(|L|^{-N-1}\bigr).$$
Expanding $L^{-1} = \frac{1}{m\ln(z-z_0)}\bigl(1 - \frac{\ln(c_m/B)}{m\ln(z-z_0)} + \dots\bigr)$ yields (2.3).
(3) By [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.1(2), $D_{a,b}(w)$ has NO zeros on $\mathbb{C} \setminus (-\infty, 0]$ other than $f_\pm(a, b)$; hence $R_{a, b}$ is single-valued holomorphic on $\mathbb{C} \setminus ((-\infty, 0] \cup \{f_-, f_+\})$, so $r_f^{(1)} = R_{a,b} \circ f$ is holomorphic on $\mathbb{A}(r_1, r_2)$ and admits a unique convergent Laurent expansion there. $\blacksquare$

#### 45–84-Digit Verification of Pole-to-$2$ & Zero-to-$1$ Compression (`[NUMERICAL]`, 85 dps)

From [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) Part II (Checks #14–#17, base $(a, b) = (2, \frac{1}{3})$):

| Meromorphic Function $f(z)$ | Singularity / Zero $z_0$ | Approach Point $z$ | 2-Term $f$-Asymptotic Error (2.1) / Geometric $1/L$ Error (2.3) | Laurent-Log $z$-Asymptotic Error (2.2) |
|---|---|---|---|---|
| $\frac{z - 1}{z - 2}$ (simple pole, $m=1, c_{-1}=1$) | $z_0 = 2$ | $2 + 10^{-25}$ (real) | **$2.108 \times 10^{-70}$** | **$3.439 \times 10^{-47}$** |
| $\frac{z - 1}{z - 2}$ (simple pole, complex ray) | $z_0 = 2$ | $2 + 10^{-25} e^{i\pi/3}$ | **$2.109 \times 10^{-70}$** | Complex phase exact |
| $\frac{z - 1}{z - 2}$ (simple zero, $m=1, c_1=-1$) | $z_0 = 1$ | $1 - 10^{-50}$ | **$9.082 \times 10^{-53}$** ($34$-term $1/L$ series; $r(z) = 0.979239\dots \to 1$) | $2$-term error $1.175 \times 10^{-5}$ |
| $(z - 2)^{-2}$ (double pole, $m=2$, $C^1$ cusp!) | $z_0 = 2$ | $2 + 10^{-22}$ | $|r(z) - 2| = 1.017 \times 10^{-42}$ | **$1.062 \times 10^{-84}$** |
| $\Gamma(z)$ ($m=1, c_{-1}=1$) | $z_0 = 0$ | $+10^{-25}$ | **$2.11 \times 10^{-70}$** | **$3.53 \times 10^{-47}$** |
| $\Gamma(z)$ ($m=1, c_{-1}=-1$) | $z_0 = -1$ | $-1 - 10^{-25}$ | **$2.11 \times 10^{-70}$** | **$3.52 \times 10^{-47}$** |
| $\Gamma(z)$ ($m=1, c_{-1}=\frac{1}{2}$) | $z_0 = -2$ | $-2 + 10^{-25}$ | **$1.63 \times 10^{-69}$** | **$1.36 \times 10^{-46}$** |

---

### 2.2 Fourier Series, Wiener Algebra $A(\mathbb{T})$, Bilateral $\ell^2(\mathbb{Z})$ Shift Operator $Q_f$, & Exact Nonlinear Gibbs Phenomenon

We now lift harmonic analysis on the circle $\mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$ into collapsed 5D via **two complementary exact encodings**—a periodic $s = +1$ rank profile preserving the Wiener algebra $A(\mathbb{T}) = \{f(\theta) = \sum_{k \in \mathbb{Z}} \hat{f}_k e^{ik\theta} : \|f\|_{A(\mathbb{T})} := \sum_{k \in \mathbb{Z}} |\hat{f}_k| < \infty\}$, and a **bilateral weighted-shift operator $Q_f$ on $\ell^2(\mathbb{Z})$** lifting [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Prop. III.3 from unilateral Taylor series to ALL bilateral Wiener-algebra Fourier series—and prove the exact **asymmetric nonlinear Gibbs distortion law** for discontinuous square waves.

**Theorem II.2 (Fourier / Wiener-algebra closure, bilateral $\ell^2(\mathbb{Z})$ commuting operator $Q_f$, and nonlinear Gibbs distortion; `[PROVED]` + `[CITED]` + `[NUMERICAL]` to 55 dps).**

1. **(Periodic $s = +1$ rank profile & Wiener-algebra closure; `[PROVED]` + `[CITED]` Wiener–Lévy):** *Let $f : \mathbb{T} \to [m, M] \subset (0, \infty)$ ($0 < m \le M < \infty$) and fix a pole-free base $(a, b) \in \mathbb{R}_{>0}^2$ with $a + b > ab$ and $[m, M] \subset (f_-(a, b), f_+(a, b))$ (e.g., Base (B) of Theorem I.2). Then $r_f^{(1)}(\theta) = R_{a, b}(f(\theta))$ is $2\pi$-periodic with Fourier coefficients $\widehat{r_f^{(1)}}(k) = \frac{1}{2\pi}\int_0^{2\pi} R_{a, b}(f(\theta)) e^{-ik\theta}\,d\theta$, satisfying:*
   - *$f \in L^2(\mathbb{T}) \iff r_f^{(1)} \in L^2(\mathbb{T})$ (and $\|r_f^{(1)} - r_g^{(1)}\|_{L^2} \asymp \|f - g\|_{L^2}$);*
   - *$f \in C^\omega(\mathbb{T}) \iff r_f^{(1)} \in C^\omega(\mathbb{T})$ (exponentially decaying Fourier coefficients $|\widehat{r_f^{(1)}}(k)| \le C e^{-\delta'|k|}$);*
   - **Wiener-Algebra Closure:** *$f \in A(\mathbb{T}) \iff r_f^{(1)} \in A(\mathbb{T})$!*

2. **(Bilateral commuting weighted-shift operator $Q_f$ on $\ell^2(\mathbb{Z})$ for EVERY $f \in A(\mathbb{T})$ at $s = -1, b = -1$; `[PROVED]`):** *Let $f(\theta) = \sum_{k \in \mathbb{Z}} \hat{f}_k e^{ik\theta} \in A(\mathbb{T})$ be **any** Wiener-algebra function (no analyticity, positivity, or smoothness required!). Decompose $\ell^2(\mathbb{Z}) = \mathcal{H}_+ \oplus \mathcal{H}_-$ with orthonormal bases $\{e_n^+\}_{n \ge 0}$ and $\{e_n^-\}_{n \ge 0}$, and rotate the $(0, 1)$-modes via $\tilde{e}_0 := \frac{e_0^+ + e_0^-}{\sqrt{2}}$, $\tilde{e}_1 := \frac{e_1^+ + e_1^-}{\sqrt{2}}$. On each branch $\pm$, set $a_m^+ := |\hat{f}_{m+1}|$, $a_m^- := |\hat{f}_{-(m+1)}|$ ($m \ge 1$), define the log-Lipschitz summable envelope*
   $$\tilde{a}_m^\pm := \sum_{j=1}^\infty 2^{-|m - j|}\,a_j^\pm + 2^{-m} > 0, \qquad \sigma_m^\pm := \sqrt{\frac{\tilde{a}_m^\pm}{\tilde{a}_1^\pm}}, \qquad w_m^\pm := \frac{\sigma_{m+1}^\pm}{\sigma_m^\pm} \in \left[\frac{1}{\sqrt{2}},\; \sqrt{2}\right], \tag{2.4}$$
   *and define the bounded operators $Q_f := Q_+ \oplus Q_-$ and $A_f(e^{i\theta}) := A_+(e^{i\theta}) \oplus A_-(e^{i\theta})$ on $\ell^2(\mathbb{Z})$ by*
   $$\begin{aligned}
   Q_\pm e_0^\pm &:= 0, & Q_\pm e_m^\pm &:= b_m^\pm e_0^\pm + w_m^\pm e_{m+1}^\pm \;\; (m \ge 1), & b_m^+ &:= \frac{2(-1)^{m+1}\hat{f}_{m+1}}{\sigma_m^+}, \quad b_m^- := \frac{2(-1)^{m+1}\hat{f}_{-(m+1)}}{\sigma_m^-}, \\
   A_+(e^{i\theta}) &:= e^{i\theta} I_+ - 2(\hat{f}_0 + \hat{f}_1 e^{i\theta}) E_{0, 1}^+, & A_-(e^{i\theta}) &:= e^{-i\theta} I_- - 2(\hat{f}_{-1} e^{-i\theta}) E_{0, 1}^-.
   \end{aligned} \tag{2.5}$$
   *Then:*
   - *$Q_f, A_f(e^{i\theta}) \in \mathcal{B}(\ell^2(\mathbb{Z}))$ are **bounded operators** (with $\|Q_\pm\| \le \sqrt{2} + 2\sqrt{\tilde{a}_1^\pm \sum_{m \ge 1} a_m^\pm} < \infty$);*
   - **$[Q_f, A_f(e^{i\theta})] = 0$ identically** *for all $\theta \in \mathbb{T}$;*
   - *the vector Neumann series $\sum_{k=1}^\infty (-1)^k Q_f^{k-1} A_f(e^{i\theta})^k \tilde{e}_1$ converges **in $\ell^2(\mathbb{Z})$-norm uniformly for all $\theta \in \mathbb{T}$**, and its $(0, 1)$ matrix entry recovers $f(\theta)$ identically:*
     $$\boxed{\;\Bigl[M_{-1,\, Q_f}^{\mathrm{zero}}\bigl(A_f(e^{i\theta}),\; -1\bigr)\Bigr]_{0, 1} := \left\langle \tilde{e}_0,\; \sum_{k=1}^\infty (-1)^k Q_f^{k-1} A_f(e^{i\theta})^k\,\tilde{e}_1 \right\rangle = \sum_{k \in \mathbb{Z}} \hat{f}_k e^{ik\theta} = f(\theta) \qquad (\forall \theta \in \mathbb{T})!\;} \tag{2.6}$$

3. **(Exact Asymmetric Nonlinear Gibbs Phenomenon of a Square Wave under $r_f^{(1)}$; `[PROVED]`):** *Consider the discontinuous square wave $f_J(\theta) := y_0 + J\operatorname{sgn}(\sin\theta)$ jumping between $y_- = y_0 - J$ and $y_+ = y_0 + J$ (benchmark $y_0 = 2, J = \frac{1}{2}$, so $y_- = 1.5, y_+ = 2.5$), with $N$-th Fourier partial sum $S_N(\theta) = y_0 + \frac{4J}{\pi}\sum_{2m+1 \le N}\frac{\sin((2m+1)\theta)}{2m+1}$ and classical Wilbraham–Gibbs constant $G_{\mathrm{WG}} := \frac{1}{\pi}\operatorname{Si}(\pi) - \frac{1}{2} \approx 0.08948987$. Fix a pole-free base $(a, b)$ enclosing $[y_- - 2JG_{\mathrm{WG}}, y_+ + 2JG_{\mathrm{WG}}]$. Then pushing $S_N(\theta)$ into 5D rank space $R_{a, b}(S_N(\theta))$ produces exact **asymmetric** upper and lower relative Gibbs overshoots:*
   $$\boxed{\;\mathcal{G}_+(J) := \lim_{N\to\infty}\frac{R_{a,b}(S_N(\pi/N)) - R_{a,b}(y_+)}{R_{a,b}(y_+) - R_{a,b}(y_-)} = \frac{R_{a,b}(y_+ + 2JG_{\mathrm{WG}}) - R_{a,b}(y_+)}{R_{a,b}(y_+) - R_{a,b}(y_-)} = G_{\mathrm{WG}}\,\frac{R'_{a,b}(y_+)}{R'_{a,b}(y_0)} + O(J^2),\;} \tag{2.7}$$
   $$\boxed{\;\mathcal{G}_-(J) := \lim_{N\to\infty}\frac{R_{a,b}(S_N(-\pi/N)) - R_{a,b}(y_-)}{R_{a,b}(y_-) - R_{a,b}(y_+)} = \frac{R_{a,b}(y_- - 2JG_{\mathrm{WG}}) - R_{a,b}(y_-)}{R_{a,b}(y_-) - R_{a,b}(y_+)} = G_{\mathrm{WG}}\,\frac{R'_{a,b}(y_-)}{R'_{a,b}(y_0)} + O(J^2).\;} \tag{2.8}$$
   *In contrast, at $s = -1$ Box–Cox ($R' \equiv \text{const}$), $\mathcal{G}_+ = \mathcal{G}_- = G_{\mathrm{WG}}$ identically; and conversely, forming the Fourier partial sum $S_N[r_{f_J}]$ directly in rank space yields symmetric $G_{\mathrm{WG}}$ in rank space, whose inverse map $R_{a,b}^{-1}(S_N[r_{f_J}])$ distorts value-space Gibbs by the **reciprocal** derivative ratio $\frac{R'_{a,b}(y_0)}{R'_{a,b}(y_\pm)}$!*

*Proof.*
(1) Since $R_{a, b}$ is holomorphic on an open neighborhood $U \subset \mathbb{C}$ of the compact Gelfand spectrum $\sigma_{A(\mathbb{T})}(f) = f(\mathbb{T}) \subset [m, M] \subset (f_-, f_+)$, the **Wiener–Lévy Theorem** (`[CITED]`: Lévy 1934) implies $r_f^{(1)} = R_{a, b} \circ f \in A(\mathbb{T})$; symmetrically, $R_{a, b}^{-1}$ is holomorphic on a neighborhood of $r_f^{(1)}(\mathbb{T})$, giving the converse. The $L^2$ and $C^\omega$ equivalences follow from Theorem I.2(3).

(2) For each branch $\pm$, by Tonelli's theorem $\sum_{m=1}^\infty \tilde{a}_m^\pm \le 3\sum_{j=1}^\infty a_j^\pm + 1 < \infty$, and because $2^{-|m+1-j|} \in [\frac{1}{2}, 2]\cdot 2^{-|m-j|}$ and $2^{-(m+1)} \in [\frac{1}{2}, 2]\cdot 2^{-m}$, we have $\frac{1}{2}\tilde{a}_m^\pm \le \tilde{a}_{m+1}^\pm \le 2\tilde{a}_m^\pm$, proving $w_m^\pm = \sqrt{\tilde{a}_{m+1}^\pm/\tilde{a}_m^\pm} \in [\frac{1}{\sqrt{2}}, \sqrt{2}]$. Furthermore, $\sum_{m=1}^\infty |b_m^\pm|^2 = 4\tilde{a}_1^\pm \sum_{m=1}^\infty \frac{(a_m^\pm)^2}{\tilde{a}_m^\pm} \le 4\tilde{a}_1^\pm \sum_{m=1}^\infty a_m^\pm < \infty$ (since $\tilde{a}_m^\pm \ge a_m^\pm$), so $Q_\pm$ is a bounded rank-1 perturbation of a bounded weighted shift, hence $Q_f \in \mathcal{B}(\ell^2(\mathbb{Z}))$. Because $Q_\pm e_0^\pm = 0$ and $\langle e_1^\pm, Q_\pm e_m^\pm \rangle = 0$ for all $m \ge 1$ ($m + 1 \ge 2$), $Q_\pm E_{0,1}^\pm = E_{0,1}^\pm Q_\pm = 0$, giving $[Q_\pm, A_\pm(e^{\pm i\theta})] = 0 \implies [Q_f, A_f(e^{i\theta})] = 0$. By induction on $m \ge 1$ (with $\sigma_1^\pm = 1$), $Q_\pm^m e_1^\pm = \sigma_m^\pm b_m^\pm e_0^\pm + \sigma_{m+1}^\pm e_{m+1}^\pm$. Hence for $z_\pm := e^{\pm i\theta}$:
$$\sum_{k=1}^N (-1)^k Q_+^{k-1} A_+(z_+)^k e_1^+ = 2\left(\sum_{k=0}^N \hat{f}_k e^{ik\theta}\right) e_0^+ + \sum_{k=1}^N (-1)^k e^{ik\theta} \sigma_k^+ e_k^+,$$
and identically on $\mathcal{H}_-$ with $2(\sum_{k=1}^N \hat{f}_{-k} e^{-ik\theta}) e_0^-$. Because $\sum |\hat{f}_k| < \infty$ and $\sum (\sigma_k^\pm)^2 = (\tilde{a}_1^\pm)^{-1}\sum \tilde{a}_k^\pm < \infty$ (with orthogonal $\{e_k^\pm\}$), the partial sums converge in $\ell^2(\mathbb{Z})$-norm uniformly in $\theta \in \mathbb{T}$. Taking the inner product $\langle \tilde{e}_0, \cdot \rangle = \frac{1}{2}(\langle e_0^+, \cdot \rangle + \langle e_0^-, \cdot \rangle)$ proves (2.6).

(3) Since $S_N(\pm\pi/N) \to y_\pm \pm 2JG_{\mathrm{WG}}$ as $N \to \infty$, continuity of $R_{a,b}$ yields the exact finite-jump formulas in (2.7)–(2.8). Taylor expanding numerator and denominator around $y_\pm$ and $y_0$ yields $R_{a,b}(y_\pm \pm 2JG_{\mathrm{WG}}) - R_{a,b}(y_\pm) = \pm 2JG_{\mathrm{WG}} R'_{a,b}(y_\pm) + O(J^2)$ and $R_{a,b}(y_+) - R_{a,b}(y_-) = 2J R'_{a,b}(y_0) + O(J^3)$; dividing yields the leading derivative ratios $\frac{R'_{a,b}(y_\pm)}{R'_{a,b}(y_0)} + O(J^2)$. $\blacksquare$

#### Numerical Verification of Bilateral $\ell^2(\mathbb{Z})$ Operator & Nonlinear Square-Wave Gibbs (`[NUMERICAL]`)

From [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) Part II (Checks #18–#23):
- **Wiener-algebra periodic encoding** on $f(\theta) = 3 + \cos\theta + \frac{1}{2}\sin(2\theta)$ (Base $(6, \frac{1}{12})$): $\|r_f^{(1)}\|_{A(\mathbb{T})} = 1.821561$, Fourier tail $\max_{|k| \ge 64}|\widehat{r_f^{(1)}}(k)| = 5.55 \times 10^{-17}$.
- **Bilateral $\ell^2(\mathbb{Z})$ operator $Q_f$** (55 dps): $\|[Q_f, A_f(e^{i\theta})]\| = \mathbf{0.0}$, weights $w_k \in [0.70711, 1.069] \subset [1/\sqrt{2}, \sqrt{2}]$, trig polynomial reconstruction error **$2.039 \times 10^{-56}$**, and non-analytic Wiener series $2 + \sum k^{-2}\cos(k\theta) + \sum k^{-3}\sin(k\theta)$ exact partial-sum match **$4.078 \times 10^{-56}$**!
- **Square-wave Gibbs phenomenon ($f_{\mathrm{sq}}(\theta) = 2 + \frac{1}{2}\operatorname{sgn}(\sin\theta)$, $N = 200$ harmonics, $G_{\mathrm{WG}} = 0.089490$):**

| Base $(a, b)$ | $f_+(a, b)$ | Upper Overshoot $\mathcal{G}_+^{\mathrm{num}}$ ($N=200$) | Exact $\mathcal{G}_+$ (2.7) | Deriv. Ratio $\frac{R'(2.5)}{R'(2.0)}$ | Lower Undershoot $\mathcal{G}_-^{\mathrm{num}}$ ($N=200$) | Exact $\mathcal{G}_-$ (2.8) | Deriv. Ratio $\frac{R'(1.5)}{R'(2.0)}$ |
|---|---|---|---|---|---|---|---|
| Universal $(\frac{1}{2}, 2)$ | $3.8474$ | **$0.145923$** *(+63% pole-proximity boost!)* | $0.145915$ | $1.6473$ | **$0.068230$** *(−24% suppression!)* | $0.068227$ | $0.8193$ |
| Strip-1 $(4, \frac{1}{6})$ | $6.3320$ | **$0.096487$** | $0.096482$ | $1.0880$ | **$0.092821$** | $0.092817$ | $1.0328$ |
| Small-jump $J = 0.01$ at $(\frac{1}{2}, 2)$ | $3.8474$ | $\mathcal{G}_+/G_{\mathrm{WG}} = \mathbf{1.007770}$ | — | **$1.007139$** | Diff $= 6.31 \times 10^{-4}$ | — | — |

---

## Part III — Multivariate Universal Approximation ($C(K)$), 5D Ridge Networks, & Quantitative Jackson–Bernstein Rates

We now prove that **both** the $s = -1$ algebraic slice (via shifted-power rank mixtures) **and** the $s = +1$ Construction-A slice (via Strip-1 ridge networks) are **uniformly dense in $C(K)$ for EVERY compact $K \subset \mathbb{R}^n$**—converting the `[NULL]` non-polynomiality obstruction of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem I.1(1) directly into a **self-contained universal neural activation theorem**!

**Theorem III.1 (Multivariate 5D Universal Approximation Theorems & Quantitative Rates; `[PROVED]` + `[CITED]` + `[NUMERICAL]`).**
*Let $K \subset \mathbb{R}^n$ be any compact set ($n \ge 1$).*

1. **($s = -1$ Multivariate Rank-Mixture Universality & Exact Tensor-Bernstein Rates):** *Define the $s = -1$ shifted-power rank-mixture space and tensor-Bernstein space of degree $d$:*
   $$\mathcal{R}_d^{\mathrm{mix}}(\mathbb{R}^n) := \operatorname{span}_{\mathbb{R}}\!\Bigl\{\bigl((1 - q) + q\langle v, x\rangle\bigr)^d : q \in (0, 1),\; v \in \mathbb{R}^n\Bigr\}, \qquad \mathcal{B}_{d, \mathbf{Q}}^{\otimes n} := \operatorname{span}_{\mathbb{R}}\!\left\{\prod_{i=1}^n B_{d, q_{j_i}}(x_i) : 0 \le j_i \le d\right\}$$
   *(for any $d + 1$ distinct ranks $q_0, \dots, q_d \in [0, 1]$). Then:*
   - *(Exact polynomial exhaustion):* $\mathcal{R}_d^{\mathrm{mix}}(\mathbb{R}^n) = \mathbb{R}_{\le d}[x_1, \dots, x_n]$ and $\mathcal{B}_{d, \mathbf{Q}}^{\otimes n} = \mathbb{R}_{\le (d, \dots, d)}[x_1, \dots, x_n]$ **identically**; consequently $\bigcup_{d \ge 1} \mathcal{R}_d^{\mathrm{mix}}(\mathbb{R}^n)$ is **uniformly dense in $C(K)$** for every compact $K \subset \mathbb{R}^n$ (Stone–Weierstrass `[CITED]`).
   - *(Quantitative rates on $[0, 1]^n$):* For every $f \in C([0, 1]^n)$, the tensor-Bernstein approximant $B_d^{\otimes n}[f](x) := \sum_{\mathbf{k} \in \{0,\dots,d\}^n} f(\mathbf{k}/d)\prod_{i=1}^n \binom{d}{k_i} x_i^{k_i}(1 - x_i)^{d - k_i} \in \mathcal{B}_{d, \mathbf{Q}}^{\otimes n} \subset \mathcal{R}_{nd}^{\mathrm{mix}}(\mathbb{R}^n)$ satisfies:
     $$\boxed{\;\bigl\|B_d^{\otimes n}[f] - f\bigr\|_{L^\infty([0, 1]^n)} \le \left(1 + \frac{\sqrt{n}}{2}\right)\omega_{f, 2}\!\left(d^{-1/2}\right),\;} \tag{3.1}$$
     *where $\omega_{f, 2}(\delta) := \sup_{\|x - y\|_2 \le \delta}|f(x) - f(y)|$. Moreover, if $f \in C^2([0, 1]^n)$, then*
     $$\boxed{\;\bigl\|B_d^{\otimes n}[f] - f\bigr\|_{L^\infty([0, 1]^n)} \le \frac{n}{8 d}\,\sup_{z \in [0, 1]^n}\bigl\|\nabla^2 f(z)\bigr\|_{\mathrm{op}}, \qquad \lim_{d\to\infty} d\bigl(B_d^{\otimes n}[f](x) - f(x)\bigr) = \frac{1}{2}\sum_{i=1}^n x_i(1 - x_i)\frac{\partial^2 f}{\partial x_i^2}(x).\;} \tag{3.2}$$

2. **(Construction A $s = +1$ Strip-1 Ridge-Network Universal Approximation Theorem — Two Modes):**
   - **(2a) Sigmoidal Construction-A Ridge Networks:** *Fix any $a > 0$, $q \in (0, 1)$, and let $\sigma(t) = (1 + e^{-t})^{-1}$ (or any continuous strictly positive sigmoidal function with $\sigma(-\infty) = 0, \sigma(+\infty) = 1$). Then $\phi_{a, q; \sigma}(t) := A_{1, q}(a, \sigma(t))$ is a strictly increasing $C^\omega$ sigmoidal activation ($\lim_{t\to-\infty}\phi = 0$, $\lim_{t\to+\infty}\phi = A_{1, q}(a, 1) > 0$), so*
     $$\mathcal{N}_{a, q; \sigma}^{(1)}(K) := \operatorname{span}_{\mathbb{R}}\!\Bigl\{A_{1, q}\bigl(a,\; \sigma(\langle v, x\rangle + c)\bigr) : v \in \mathbb{R}^n,\; c \in \mathbb{R}\Bigr\}$$
     *is **uniformly dense in $C(K)$** (`[CITED]`: Cybenko 1989), and achieves the **dimension-free Barron $O(M^{-1/2})$ $L^2$-rate** for every function with finite spectral first moment $C_f = \int_{\mathbb{R}^n} \|\omega\|_2 |\hat{f}(\omega)|\,d\omega < \infty$ (`[CITED]`: Barron 1993).*
   - **(2b) Pure Construction-A Ridge Networks (ZERO External Activation $\sigma$!):** *Fix ANY $q \in (0, 1)$ and ANY $a > 0$ with $a \neq e_{1, q}$ (where $\Phi_{1, q}(e_{1, q}) = 0$). Because $t \mapsto A_{1, q}(a, t)$ is **transcendental** (never a polynomial on any interval, [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. I.1(1)), the pure 5D Strip-1 ridge span*
     $$\boxed{\;\mathcal{N}_{a, q}^{(1)}(K) := \operatorname{span}_{\mathbb{R}}\!\Bigl\{A_{1, q}\bigl(a,\; \langle v, x\rangle + c\bigr) : v \in \mathbb{R}^n,\; c \in \mathbb{R},\; \langle v, x\rangle + c > 0 \text{ on } K\Bigr\}\;} \tag{3.3}$$
     *is **uniformly dense in $C(K)$** for every compact $K \subset \mathbb{R}^n$!*

*Proof.*
(1) For fixed $q \in (0, 1)$, setting $w := \frac{q}{1 - q} v \in \mathbb{R}^n$ gives $((1 - q) + q\langle v, x\rangle)^d = (1 - q)^d (1 + \langle w, x\rangle)^d \in \mathbb{R}_{\le d}[x_1, \dots, x_n]$. Any linear functional $\Lambda \in (\mathbb{R}_{\le d}[x_1, \dots, x_n])^*$ vanishing on $\mathcal{R}_d^{\mathrm{mix}}$ satisfies $\Lambda_x[(1 + \langle w, x\rangle)^d] \equiv 0$ for all $w \in \mathbb{R}^n$; applying $\partial_w^\alpha|_{w=0}$ yields $\frac{d!}{(d - |\alpha|)!}\Lambda(x^\alpha) = 0$ for all $|\alpha| \le d$, forcing $\Lambda = 0$. By finite-dimensional duality, $\mathcal{R}_d^{\mathrm{mix}} = \mathbb{R}_{\le d}[x_1, \dots, x_n]$; tensoring [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(2a) gives $\mathcal{B}_{d, \mathbf{Q}}^{\otimes n} = \mathbb{R}_{\le (d, \dots, d)}[x_1, \dots, x_n]$. For $x \in [0, 1]^n$, let $X_i \sim \mathrm{Bin}(d, x_i)$ be independent and $Y := X/d$. Then $\mathbb{E}[Y] = x$ and $\mathbb{E}[\|Y - x\|_2^2] = \sum_{i=1}^n \frac{x_i(1 - x_i)}{d} \le \frac{n}{4d}$, so by Cauchy–Schwarz $\mathbb{E}[\|Y - x\|_2] \le \frac{\sqrt{n}}{2\sqrt{d}}$. Using subadditivity $\omega_{f, 2}(t) \le (1 + t/\delta)\omega_{f, 2}(\delta)$ with $\delta = d^{-1/2}$ proves (3.1). For $f \in C^2([0, 1]^n)$, Taylor's theorem with integral remainder gives
$$f(Y) - f(x) = \nabla f(x)\cdot(Y - x) + \int_0^1 (1 - t)(Y - x)^\top \nabla^2 f(x + t(Y - x))(Y - x)\,dt;$$
taking expectation eliminates the linear term, bounding $|(Y - x)^\top H (Y - x)| \le \|\nabla^2 f\|_{\mathrm{op},\infty}\|Y - x\|_2^2$ yields the first half of (3.2), and uniform continuity of $\nabla^2 f$ together with $\mathbb{E}[(Y_i - x_i)(Y_j - x_j)] = \delta_{ij}\frac{x_i(1 - x_i)}{d}$ yields the exact Voronovskaya limit in (3.2).

(2a) Since $\Phi_{1, q}(x) = (1 - q)x + q\ln x$ maps $(0, \infty)$ strictly increasingly onto $\mathbb{R}$, as $t \to -\infty$, $\Phi_{1, q}(\sigma(t)) \to -\infty \implies A_{1, q}(a, \sigma(t)) \to 0^+$, while as $t \to +\infty$, $\sigma(t) \to 1 \implies A_{1, q}(a, \sigma(t)) \to A_{1, q}(a, 1) > 0$. Rescaling by $A_{1, q}(a, 1)^{-1}$ yields a continuous sigmoidal function, so Cybenko (1989) and Barron (1993) (`[CITED]`) apply directly.

(2b) Self-contained elementary proof (also a corollary of Leshno–Lin–Pinkus–Schocken 1993 `[CITED]`): set $\phi(t) := A_{1, q}(a, t) \in C^\omega(0, \infty)$. By [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Theorem I.1(1), $\phi$ is transcendental over $\mathbb{C}(t)$, hence NOT a polynomial of degree $< d$ for ANY $d \ge 0$; thus for every $d \ge 0$, there exists $t_d > 0$ with $\phi^{(d)}(t_d) \neq 0$. For any $v \in \mathbb{R}^n$ and $h > 0$ small enough that $t_d + k h\langle v, x\rangle > 0$ for all $x \in K$ and $0 \le k \le d$, the $d$-th forward finite difference
$$\frac{1}{h^d \phi^{(d)}(t_d)}\sum_{k=0}^d (-1)^{d - k}\binom{d}{k}\phi\bigl(t_d + k h\langle v, x\rangle\bigr) \in \mathcal{N}_{a, q}^{(1)}(K)$$
converges uniformly on compact $K$ as $h \to 0^+$ to $\langle v, x\rangle^d$! Hence $\overline{\mathcal{N}_{a, q}^{(1)}(K)}$ contains $\operatorname{span}\{\langle v, x\rangle^d : v \in \mathbb{R}^n\} = \mathbb{R}_d^{\mathrm{hom}}[x_1, \dots, x_n]$ for every $d \ge 0$ (by Part (1)), hence all multivariate polynomials $\mathbb{R}[x_1, \dots, x_n]$, hence all of $C(K)$ by Stone–Weierstrass (`[CITED]`). $\blacksquare$

#### Quantitative 2D Benchmark: $f(x, y) = \exp(\sin(2x) + \cos(3y))$ on $[0, 1]^2$ (`[NUMERICAL]`)

From [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) Part III (Checks #24–#29; $f([0, 1]^2) \subset [0.3679, 7.3891]$):

| 5D Encoding Method | Parameters / Complexity | Test $L^\infty([0, 1]^2)$ Error | Key Diagnostic |
|---|---|---|---|
| **$s = -1$ Tensor-Bernstein** $B_d^{\otimes 2}[f] \in \mathcal{B}_{d, \mathbf{Q}}^{\otimes 2}$ | $d = 4 \to 8 \to 16 \to 32 \to 64$ | $0.9714 \to 0.5622 \to 0.3060 \to 0.1603 \to \mathbf{0.0821}$ | Exact match to $B_{d, q_i}(x)B_{d, q_j}(y)$ ($2.4 \times 10^{-14}$ at $d=4$); Voronovskaya ratio at $(0.37, 0.61)$, $d=64$: **$0.9846$** (exact $O(1/d)$!) |
| **Global $s = +1$ Strip-1 Rank Profile** $r_f^{(1)}(x, y)$ | Base $(8.389, 0.02193)$ | **$2.855 \times 10^{-55}$** *(exact at 55 dps!)* | Strictly Strip-1 confined: $r_f^{(1)}(x, y) \in [1.21724,\; 1.92061] \subset (1, 2)$ everywhere on $[0, 1]^2$ |
| **$s = +1$ Sigmoidal Ridge Network** $A_{1, 1/2}(1, \sigma(v_j\cdot x + c_j))$ | $M = 15 \to 40 \to 80 \to 140$ | $2.85 \times 10^{-1} \to 5.70 \times 10^{-3} \to 5.21 \times 10^{-4} \to \mathbf{1.46 \times 10^{-6}}$ | Smooth Cybenko/Barron convergence on $35 \times 35$ held-out test grid |
| **Pure $s = +1$ Ridge Network** $A_{1, 1/2}(2, v_j\cdot x + c_j)$ *(ZERO $\sigma$!)* | $M = 15 \to 40 \to 80 \to 140$ | $1.81 \times 10^{-1} \to 4.02 \times 10^{-3} \to 6.88 \times 10^{-4} \to \mathbf{1.10 \times 10^{-4}}$ | Self-contained universal approximation powered purely by $A_{1, 1/2}$'s transcendence! |

---

## Part IV — Exact Induced Algebraic & Differential Calculus on 5D Rank Space + Schwartz Distributions $\mathcal{D}'(\mathbb{R})$

### 4.1 Exact Functorial Laws for $f \circ g$, $f + g$, $f \cdot g$, and $f'$ Inside Rank Space

If two functions $f, g$ are stored purely by their collapsed 5D rank profiles $r_f, r_g$, how do composition, arithmetic, and differentiation act directly inside rank-profile space? Remarkably, at $s = +1$, **every logarithm cancels completely out of the derivative transport law**, reducing differentiation to a **rational first-order differential operator** coupled to the inverse Lambert-$W$ map $F_{a, b}(r) := A_{1, r - 1}(a, b)$!

**Theorem IV.1 (Exact functorial algebra & rational derivative-transport law on 5D rank-profile space; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**
*Fix a pole-free base $(a, b) \in \mathbb{R}_{>0}^2$ with $a + b > ab$, let $R_{a, b} : (f_-, f_+) \xrightarrow{\sim} \mathbb{R}$ be the Construction-A diffeomorphism of Theorem I.2(1), and let $F_{a, b} := R_{a, b}^{-1} : \mathbb{R} \xrightarrow{\sim} (f_-, f_+)$ (so $F_{a, b}(r) = A_{1, r - 1}(a, b)$).*

1. **(Universal composition equivariance — ALL $(s, \gamma)$):** *For every map $g : Y \to X$ and every $f : X \to (f_-, f_+)$, right-composition acts as pure pullback independently of $(s, \gamma, a, b)$:*
   $$\boxed{\;r_{f \circ g}^{(s, \gamma)}(y) = r_f^{(s, \gamma)}\bigl(g(y)\bigr) \qquad (\forall y \in Y).\;} \tag{4.1}$$

2. **(Induced pointwise ring operations $\oplus_{\mathrm{rk}}, \odot_{\mathrm{rk}}$):** *Whenever $f + g$ (resp. $f \cdot g$) takes values in $(f_-, f_+)$,*
   $$r_{f + g}^{(1)} = r_f^{(1)} \oplus_{\mathrm{rk}} r_g^{(1)} := R_{a, b}\!\Bigl(F_{a, b}(r_f^{(1)}) + F_{a, b}(r_g^{(1)})\Bigr), \qquad r_{f \cdot g}^{(1)} = r_f^{(1)} \odot_{\mathrm{rk}} r_g^{(1)} := R_{a, b}\!\Bigl(F_{a, b}(r_f^{(1)}) \cdot F_{a, b}(r_g^{(1)})\Bigr). \tag{4.2}$$
   *(Contrast at $s = -1$ Box–Cox, base $(2, 2)$: $r_{f + g}^{(-1, \mathrm{BC})} = r_f + r_g + 2$ and $r_{f \cdot g}^{(-1, \mathrm{BC})} = r_f r_g + 2(r_f + r_g) + 2$, purely polynomial!)*

3. **(Exact Logarithm-Free Rational Derivative-Transport Law & Inverse Rank ODE at $s = +1$):** *The forward map $F(r) := F_{a, b}(r) = A_{1, r - 1}(a, b)$ satisfies the exact first-order rational ODE*
   $$\boxed{\;\frac{dF}{dr} = \frac{F\,\bigl(F - (a + b)\bigr)}{(r - 1)\,\bigl((2 - r) F + (r - 1)\bigr)} = \frac{F - (a + b)}{(r - 1)\,\Phi'_{1, r - 1}(F)},\;} \tag{4.3}$$
   *with exact removable-singularity limits $F'(1) = -\ln\!\bigl(\frac{a + b}{ab}\bigr)$ (at $F(1) = a + b$) and $F'(2) = -ab\,(a + b - ab)$ (at $F(2) = ab$). Consequently, for every $C^1$ function $f : I \to (f_-, f_+)$ with $r_f(x) := r_f^{(1)}(x)$,*
   $$\boxed{\;f'(x) = -\frac{f(x)\,\bigl(a + b - f(x)\bigr)}{\bigl(r_f(x) - 1\bigr)\,\bigl((2 - r_f(x)) f(x) + (r_f(x) - 1)\bigr)}\,r_f'(x) = F'_{a, b}\bigl(r_f(x)\bigr)\,r_f'(x),\;} \tag{4.4}$$
   *and whenever $f'(x) \in (f_-, f_+)$, differentiation conjugates inside rank-profile space to:*
   - **At $s = -1$ Box–Cox, base $(2, 2)$:** *Purely linear differentiation plus constant shift:*
     $$r_{f'}^{(-1, \mathrm{BC})}(x) = \bigl(r_f^{(-1, \mathrm{BC})}\bigr)'(x) - 2.$$
   - **At $s = +1$ Construction A:** *Nonlinear weighted-Lambert differential operator:*
     $$r_{f'}^{(1)}(x) = R_{a, b}\!\Bigl(F'_{a, b}\bigl(r_f^{(1)}(x)\bigr)\,\bigl(r_f^{(1)}\bigr)'(x)\Bigr).$$

*Proof.*
(1)–(2) Follow immediately from $r_f = R_{a, b} \circ f$ and $f = F_{a, b} \circ r_f$.
(3) Writing $q = r - 1$, differentiate $(1 - q) f + q\ln f = (1 - q)(a + b) + q\ln(ab)$ with respect to $x$:
$$\left((1 - q) + \frac{q}{f}\right) f' = q'\Bigl(f - (a + b) - \ln\!\left(\frac{f}{ab}\right)\Bigr) = -r'\,D_{a, b}(f).$$
Using the exact defining identity $D_{a, b}(f) = \frac{a + b - f}{r - 1}$ eliminates the logarithm completely:
$$f'(x) = -\frac{a + b - f}{(r - 1)\bigl((2 - r) + (r - 1)/f\bigr)}\,r_f'(x) = -\frac{f(a + b - f)}{(r - 1)\bigl((2 - r) f + (r - 1)\bigr)}\,r_f'(x),$$
proving (4.3)–(4.4) (verified symbolically in `SymPy`, Check #30). As $r \to 1$ ($f \to a + b$), $\frac{a + b - f}{r - 1} = D_{a, b}(f) \to \ln\frac{a + b}{ab}$ and $(2 - r) + \frac{r - 1}{f} \to 1$, giving $F'(1) = -\ln\frac{a+b}{ab}$; at $r = 2$ ($f = ab$), $(2 - r)f + (r - 1) = 1$, giving $F'(2) = -ab(a + b - ab)$. At $s = -1$ Box–Cox $(2, 2)$, $(f - 2)' = f' \implies r_{f'} = f' - 2 = (r_f)' - 2$. $\blacksquare$

*(55-dps verification in `verify_universal_function_encoding_5d.py` Check #31 on $f(x) = 2 + \sin x$, $g(x) = e^{x/2}$ at $x = 0.42$, base $(6, \frac{1}{12})$: induced sum err $= \mathbf{0.0}$, induced product err $= \mathbf{0.0}$, derivative transport err $= \mathbf{1.02 \times 10^{-56}}$, and removable limits $F'(1), F'(2)$ match to $< 10^{-50}$.)*

---

### 4.2 Encoding Schwartz Distributions $\mathcal{D}'(\mathbb{R})$ Inside 5D (+ Sharp $s = +1$ `[NULL]` Obstruction)

Finally, we push function encoding past classical pointwise functions into the space of **Schwartz distributions $\mathcal{D}'(\mathbb{R})$** (and compactly supported distributions $\mathcal{E}'(\mathbb{R})$), generalizing the divided-difference limit $\mu_{P, \varepsilon} \to \sum \frac{(-1)^k m_k}{k!}\delta_0^{(k)}$ discovered in [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) Theorem I.1(3).

**Theorem IV.2 (Universal 5D distributional encoding at $s = -1$, finite-rank weak-* measure limits, and sharp $s = +1$ Dirac-collapse `[NULL]` obstruction; `[PROVED]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` to 50 dps).**

1. **(Universal topological isomorphism of $\mathcal{D}'(\mathbb{R})$ at $s = -1$ Box–Cox):** *For base $(a, b) = (2, 2)$ at $(s, \gamma) = (-1, 0)$, the dualized forward map $\langle A_{-1, r - 1}^{\mathrm{BC}}(2, 2), \varphi \rangle := \langle r, \varphi \rangle + 2\int_{\mathbb{R}} \varphi(x)\,dx$ ($\varphi \in C_c^\infty(\mathbb{R})$) induces a **global topological isomorphism** of $\mathcal{D}'(\mathbb{R})$ (and of $\mathcal{S}'(\mathbb{R}), \mathcal{E}'(\mathbb{R})$):*
   $$\boxed{\;r_T^{(-1, \mathrm{BC})} := T - 2 \in \mathcal{D}'(\mathbb{R}), \qquad r_{T'}^{(-1, \mathrm{BC})} = \bigl(r_T^{(-1, \mathrm{BC})}\bigr)' - 2 \qquad (\forall T \in \mathcal{D}'(\mathbb{R})),\;} \tag{4.5}$$
   *explicitly encoding $r_{\delta_{x_0}} = \delta_{x_0} - 2$, $r_{\delta_{x_0}^{(k)}} = \delta_{x_0}^{(k)} - 2$, $r_H = H - 2$, and $r_{\mathrm{PV}(1/x)} = \operatorname{PV}(1/x) - 2$.*

2. **(Weak-* limits of finite-rank & smooth $s = -1$ rank measures for $\mathcal{E}'(\mathbb{R})$ and canonical singular distributions):**
   - **(2a) Exact finite-rank divided-difference measures for $\delta_{x_0}^{(k)}$ ($k \ge 0$):** *For any $x_0 \in \mathbb{R}$, $k \ge 0$, and $k + 1$ distinct real nodes $\lambda_0 < \dots < \lambda_k$, the $(k + 1)$-atom $s = -1$ signed rank measure (realized at $x_0 = 0$ by the $(k + 1) \times (k + 1)$ matrix homotopy $Q(\varepsilon)$ of [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) Thm. I.1)*
     $$\boxed{\;\mu_{\delta_{x_0}^{(k)},\, \varepsilon} := \sum_{j=0}^k \frac{(-1)^k\,k!}{\varepsilon^k \prod_{i \neq j}(\lambda_j - \lambda_i)}\,\delta_{x_0 + \varepsilon\lambda_j} \;\xrightarrow[\mathcal{D}'(\mathbb{R})]{\varepsilon \to 0^+}\; \delta_{x_0}^{(k)}\;} \tag{4.6}$$
     *converges in $\mathcal{D}'(\mathbb{R})$ at exact $O(\varepsilon)$ rate in general and **$O(\varepsilon^2)$ rate** for symmetric nodes (e.g., $\lambda = (-1, 1)$ for $\delta_0'$, $\lambda = (-1, 0, 1)$ for $\delta_0''$).*
   - **(2b) Smooth $s = -1$ rank-profile & finite-rank weak-* approximation for EVERY $T \in \mathcal{E}'(\mathbb{R})$:** *By the Structure Theorem for $\mathcal{E}'(\mathbb{R})$ (`[CITED]`: Schwartz / Hörmander), convolving $T \in \mathcal{E}'(\mathbb{R})$ with a smooth compactly supported mollifier $\eta_\varepsilon \in C_c^\infty(\mathbb{R})$ yields $T_\varepsilon := T * \eta_\varepsilon \in C_c^\infty(\mathbb{R})$ with $r_{T_\varepsilon}^{(-1, \mathrm{BC})} = T_\varepsilon - 2 \xrightarrow{\mathcal{D}'} r_T^{(-1, \mathrm{BC})}$; Riemann-sum discretization of $T_\varepsilon\,dx$ yields finite-rank discrete atomic measures $\mu_{T, \varepsilon, M} \xrightarrow{\mathcal{D}'} T$. Explicitly:*
     - *Heaviside step $H(x)$:* $H_\varepsilon(x) := \frac{1}{2}(1 + \operatorname{erf}(x/\varepsilon)) \xrightarrow{\mathcal{D}'} H$ at exact $O(\varepsilon^2)$ rate $\langle H_\varepsilon - H, \psi\rangle = \frac{\varepsilon^2}{4}\psi'(0) + O(\varepsilon^4)$ (and $1 + H_\varepsilon(x) \in (1, 2)$ even embeds strictly inside Strip 1 at $s = +1$ for every $\varepsilon > 0$!);
     - *Cauchy principal value $\operatorname{PV}(1/x)$:* $\operatorname{PV}_\varepsilon(1/x) := \frac{x}{x^2 + \varepsilon^2} \xrightarrow{\mathcal{D}'} \operatorname{PV}(1/x)$ at exact $O(\varepsilon)$ rate $\langle \operatorname{PV}_\varepsilon - \operatorname{PV}, \psi\rangle = -\pi\varepsilon\,\psi'(0) + O(\varepsilon^2)$ (for $\psi \in \mathcal{S}(\mathbb{R})$).

3. **(Sharp `[NULL]` Obstruction — Construction A $s = +1$ Dirac-Mass Collapse & Non-Integrable Pole Blowup):** *No direct nonlinear extension of $R_{a, b}$ to $\mathcal{D}'(\mathbb{R})$ exists (`[CITED]`: Schwartz impossibility / non-existence of nonlinear distributional composition + Theorem I.2(4) finite window $(f_-, f_+)$). Concretely, for ANY fixed base $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ and ANY Dirac mass $c > 0$, feeding the positive Gaussian mollifier $f_{c, \varepsilon}(x) := 1 + \frac{c}{\varepsilon\sqrt{\pi}}e^{-x^2/\varepsilon^2} \xrightarrow{\mathcal{D}'} 1 + c\,\delta_0$ into $R_{a, b}$:*
   - *collapses the peak height to $R_{a, b}(f_{c, \varepsilon}(0)) \to 2$ **independently of the mass $c > 0$** (destroying all Dirac mass information!), AND*
   - *creates two **non-integrable simple poles** at $x_\pm(\varepsilon) = \pm\varepsilon\sqrt{\ln\frac{c}{\varepsilon\sqrt{\pi}(f_+(a, b) - 1)}}$ where $D_{a, b}(f_{c, \varepsilon}(x_\pm)) = 0$, so $R_{a, b}(f_{c, \varepsilon}) \notin L^1_{\mathrm{loc}}(\mathbb{R})$ for all sufficiently small $\varepsilon > 0$!*
   *Thus **$s = -1$ Box–Cox is the unique canonical distributional gateway in $\mathcal{M}_5$**.*

*Proof.*
(1) Since $\varphi \mapsto \int \varphi$ is continuous on $C_c^\infty(\mathbb{R})$, $T \mapsto T - 2$ is a continuous affine bijection of $\mathcal{D}'(\mathbb{R})$ onto itself with continuous inverse $r \mapsto r + 2$, and $(T - 2)' = T'$ in $\mathcal{D}'(\mathbb{R})$ yields $r_{T'} = (r_T)' - 2$.
(2a) For any $\varphi \in C_c^\infty(\mathbb{R})$, the Lagrange/Newton divided-difference Peano formula gives
$$\bigl\langle \mu_{\delta_{x_0}^{(k)}, \varepsilon},\; \varphi \bigr\rangle = (-1)^k\,k!\,\varphi[x_0 + \varepsilon\lambda_0, \dots, x_0 + \varepsilon\lambda_k] = (-1)^k\,\varphi^{(k)}(\xi_\varepsilon) \;\xrightarrow{\;\varepsilon \to 0^+\;}\; (-1)^k\,\varphi^{(k)}(x_0) = \langle \delta_{x_0}^{(k)}, \varphi \rangle,$$
where $\xi_\varepsilon \in [x_0 + \varepsilon\lambda_0, x_0 + \varepsilon\lambda_k]$, with error $O(\varepsilon)$ in general and $O(\varepsilon^2)$ when $\{\lambda_j\}$ is symmetric around $0$ (by parity cancellation of the $(k+1)$-th Taylor term).
(2b) Standard mollification gives $T * \eta_\varepsilon \in C_c^\infty(\mathbb{R})$ and $\langle T * \eta_\varepsilon, \varphi\rangle = \langle T, \tilde{\eta}_\varepsilon * \varphi\rangle \to \langle T, \varphi\rangle$ in $\mathcal{D}'(\mathbb{R})$. For $H_\varepsilon$ and $\operatorname{PV}_\varepsilon$ against smooth $\psi \in \mathcal{S}(\mathbb{R})$:
$$\langle H_\varepsilon - H, \psi\rangle = \frac{1}{2}\int_0^\infty \operatorname{erfc}(x/\varepsilon)\bigl(\psi(x) - \psi(-x)\bigr)\,dx = \varepsilon^2 \psi'(0)\int_0^\infty u\,\operatorname{erfc}(u)\,du + O(\varepsilon^4) = \frac{\varepsilon^2}{4}\psi'(0) + O(\varepsilon^4),$$
$$\langle \operatorname{PV}_\varepsilon - \operatorname{PV}, \psi\rangle = -\int_{-\infty}^\infty \frac{\varepsilon^2}{x^2 + \varepsilon^2}\frac{\psi(x) - \psi(0)}{x}\,dx = -\varepsilon\psi'(0)\int_{-\infty}^\infty \frac{du}{u^2 + 1} + O(\varepsilon^2) = -\pi\varepsilon\,\psi'(0) + O(\varepsilon^2).$$
(3) As $\varepsilon \to 0^+$, $f_{c, \varepsilon}(0) = 1 + \frac{c}{\varepsilon\sqrt{\pi}} \to +\infty$, so by Theorem II.1(1) $R_{a, b}(f_{c, \varepsilon}(0)) = 2 + O(\varepsilon\ln(1/\varepsilon)) \to 2$ regardless of $c > 0$. For $\varepsilon < \frac{c}{\sqrt{\pi}(f_+ - 1)}$, $f_{c, \varepsilon}(0) > f_+(a, b) > 1 = f_{c, \varepsilon}(\pm\infty)$, so $f_{c, \varepsilon}$ crosses $f_+(a, b)$ transversely at the two exact points $x_\pm(\varepsilon)$ with $f'_{c, \varepsilon}(x_\pm) \neq 0$ and $D'_{a, b}(f_+) = \frac{1 - f_+}{f_+} \neq 0$; hence $R_{a, b}(f_{c, \varepsilon}(x)) \sim \frac{\text{const}}{x - x_\pm(\varepsilon)}$ has non-integrable simple poles at $x_\pm(\varepsilon)$. $\blacksquare$

#### Distributional Weak-* Convergence & `[NULL]` Verification (`[NUMERICAL]`, 50 dps)

From [`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py) Part IV (Checks #32–#34, tested on the $C_c^\infty(-1, 1)$ bump $\varphi(x) = e^{-1/(1-x^2)}(1 + x + \frac{1}{2}x^2)$ and Schwartz test $\psi(x) = (1 + x)e^{-x^2}$):

| Distribution $T$ | 5D $s = -1$ Approximant | Test Error at $\varepsilon$ | Exact Scaling / Diagnostic |
|---|---|---|---|
| $\delta_0$ | Smooth Gaussian mollifier $\rho_\varepsilon$ | **$9.20 \times 10^{-14}$** ($\varepsilon = 10^{-6}$) | $O(\varepsilon^2)$ convergence to $\varphi(0) = e^{-1}$ |
| $\delta_0'$ | Symmetric 2-point measure $\frac{\delta_{-\varepsilon} - \delta_{+\varepsilon}}{2\varepsilon}$ | **$3.68 \times 10^{-13}$** ($\varepsilon = 10^{-6}$) | Exact $O(\varepsilon^2)$ (ratio $10^4$ per $10^2$ drop) |
| $\delta_0''$ | Symmetric 3-point $\frac{\delta_{-\varepsilon} - 2\delta_0 + \delta_{+\varepsilon}}{\varepsilon^2}$ / Asymmetric $(0, 1, 2)$ | **$7.36 \times 10^{-13}$** / $2.21 \times 10^{-6}$ ($\varepsilon = 10^{-6}$) | Exact $O(\varepsilon^2)$ symmetric vs. $O(\varepsilon)$ asymmetric |
| Heaviside $H(x)$ | Smooth $H_\varepsilon(x) = \frac{1}{2}(1 + \operatorname{erf}(x/\varepsilon))$ | **$2.50 \times 10^{-9}$** ($\varepsilon = 10^{-4}$) | Ratio to exact $\frac{\varepsilon^2}{4}\psi'(0)$: **$1.000000$**! |
| Cauchy $\operatorname{PV}(1/x)$ | Smooth $\frac{x}{x^2 + \varepsilon^2}$ | **$3.141 \times 10^{-4}$** ($\varepsilon = 10^{-4}$) | Ratio to exact $\pi\varepsilon\,\psi'(0)$: **$0.999887$**! |
| **`[NULL]`** $1 + c\delta_0$ at $s = +1$ | $R_{2, 1/3}(f_{c, \varepsilon})$ ($\varepsilon = 10^{-10}$) | $r_{\mathrm{peak}}(c=1) = 2.0000000041$, $r_{\mathrm{peak}}(c=5) = 2.0000000009$ | Complete mass collapse to $r = 2$ + exact non-integrable poles ($|D(x_{\mathrm{hit}})| = 1.36 \times 10^{-49}$) |

---

## Part V — Complete Universal Function-Class Atlas in Collapsed 5D $\mathcal{M}_5$

| Function Class | Optimal 5D Slice & Mechanism | Poles / Obstructions | Regularity / Topology Preserved |
|---|---|---|---|
| **Arbitrary $f : X \to \mathbb{C}$ (any set, unbounded, complex, discontinuous)** | $s = -1$ Box–Cox, $(a, b) = (2, 2)$: $r_f = f - 2$ (Thm. I.1) | **ZERO poles**, ZERO positivity restriction | Exact **global isometry** across all norms ($C^k, L^p, C^{0,\alpha}, W^{k,p}, BV$) |
| **Bounded positive $f : X \to [m, M] \subset (0, \infty)$ (incl. Weierstrass fractals)** | $s = +1$ Construction A, Strip-1 base $(M + 1, \frac{m}{2(M+1)})$ (Thm. I.2) | **ZERO poles** ($0 < f_- < m \le M < f_+$); $r_f^{(1)} \in (1, 2)$ strictly! | Global $C^\omega$ bi-Lipschitz diffeomorphism: preserves $C^k, C^\infty, C^\omega, \mathrm{Lip}, C^{0,\alpha}, L^p$ identically |
| **Unbounded positive $f : X \to (0, \infty)$** | $\sigma$-compact Strip-1 atlas at $s = +1$ OR global $s = -1$ Box–Cox lift (Thm. I.2(4)) | **`[NULL]`** fixed-$(a, b)$ $s = +1$ hits finite $f_\pm(a, b)$ | $C^\omega$ atlas transitions $R_{a',b'} \circ R_{a,b}^{-1}$ on overlaps |
| **Meromorphic & Laurent functions** | $s = +1$ Construction A rank profile $r_f^{(1)}(z)$ (Thm. II.1) | Poles compressed to **$r = 2$** ($C^{m-1}$ cusp); zeros compressed to **$r = 1$**; Laurent closure on annuli | Exact 2-term $f$-asymptotics & Laurent-log cusp geometry |
| **Fourier $L^2(\mathbb{T})$ & Wiener Algebra $A(\mathbb{T})$** | (i) Periodic $r_f^{(1)}(\theta)$ (Wiener–Lévy closed); (ii) Bilateral $\ell^2(\mathbb{Z})$ weighted-shift $Q_f$ at $s = -1, b = -1$ (Thm. II.2) | Nonlinear Gibbs distortion at $s = +1$ (asymmetric $\frac{R'(y_\pm)}{R'(y_0)}$); zero distortion at $s = -1$ | Exact Wiener-algebra closure $A(\mathbb{T}) \leftrightarrow A(\mathbb{T})$ & $\ell^2(\mathbb{Z})$-norm operator convergence |
| **Multivariate $C(K)$ ($K \subset \mathbb{R}^n$)** | (i) $s = -1$ rank mixtures / tensor-Bernstein; (ii) $s = +1$ Construction-A ridge networks (sigmoidal or pure!) (Thm. III.1) | None (uniformly dense in $C(K)$) | Exact $O(\omega_{f,2}(d^{-1/2}))$ & $O(1/d)$ Voronovskaya; Barron $O(M^{-1/2})$ $L^2$ |
| **Schwartz Distributions $\mathcal{D}'(\mathbb{R})$, $\mathcal{E}'(\mathbb{R})$** | $s = -1$ Box–Cox duality $r_T = T - 2$ & finite-rank weak-* measures $\mu_{T, \varepsilon} \xrightarrow{\mathcal{D}'} T$ (Thm. IV.2) | **`[NULL]`** at $s = +1$: Dirac masses collapse to $r = 2$ with non-integrable poles | Global topological isomorphism of $\mathcal{D}'(\mathbb{R})$; exact $O(\varepsilon)/O(\varepsilon^2)$ weak-* rates |

---

## Open Problems (`[OPEN]`)

1. **Elliptic Meromorphic Pole/Zero Compression on $E_\tau$ (`[OPEN]`):** Theorem II.1 proved that on the rational $s = +1$ slice, every meromorphic pole compresses to $r = 2$ and every zero compresses to $r = 1$. On the elliptic 5D slice $r_f^{\mathrm{ell}}(z) = 1 + \frac{f(z) - (a + b)}{(f(z) - (a + b)) + (\zeta(f(z)) - \zeta(a) - \zeta(b))}$ ([`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. I.2), every lattice hit $f(z) \to \omega \in \Lambda$ sends $\zeta(f(z)) \to \infty$ (compressing to $r = 1$!). Characterize the complete global Riemann-surface dynamics of $r_f^{\mathrm{ell}}(z)$ as $f(z)$ approaches an isolated pole $z_0$ where $f(z)$ crosses infinitely many lattice translates $\Lambda$ (essential-singularity clustering of $r = 1$ hits vs. quasi-periodic growth of $\zeta(f)$!).
2. **Sharp Barron / Spectral Approximation Rates for Pure Construction-A Ridge Networks (`[OPEN]`):** Theorem III.1(2b) proved uniform density in $C(K)$ for pure Construction-A ridge networks $\sum_{j=1}^M w_j A_{1, q}(a, \langle v_j, x\rangle + c_j)$ (with zero external activation $\sigma$), and the 2D benchmark achieved $L^\infty$ error $1.10 \times 10^{-4}$ at $M = 140$. Because $A_{1, q}(a, t) \sim t + \frac{q}{1-q}\ln t$ grows linearly with a logarithmic bend (resembling a $C^\omega$ softplus/ReLU on $t > 0$), establish the exact quantitative $M^{-\alpha(n, s)}$ approximation rate in Sobolev/Barron spaces as a function of rank $q \in (0, 1)$!
3. **Colombeau Nonlinear Generalized Functions for $s = +1$ Construction A (`[OPEN]`):** Theorem IV.2(3) proved that $R_{a, b}(f_{c, \varepsilon})$ fails to converge in $\mathcal{D}'(\mathbb{R})$ for Dirac mollifiers because of pole hits $x_\pm(\varepsilon)$ and mass collapse to $r = 2$. Can an adaptive-base family $(a_\varepsilon, b_\varepsilon)$ (scaling $a_\varepsilon \sim \varepsilon^{-1}$ with the mollifier) embed positive distributions $T \in \mathcal{E}'_+(\mathbb{R})$ consistently into Colombeau's algebra $\mathcal{G}(\mathbb{R})$ while staying strictly inside Strip 1 $r \in (1, 2)$?

---

## Verification Certificate ([`verify_universal_function_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_universal_function_encoding_5d.py))

Single batched execution (`OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`, `RAYON_NUM_THREADS=4`, `python -u`, **34/34 checks passed in $4.81\,\mathrm{s}$**, exit code `0`):
- **Part I (Checks #01–#13):** Exact `SymPy` proofs of $s = -1$ Box–Cox round-trip, $(2, 2)$ isometry, Strip-1 endpoints, $R'_{a,b} = -h/D^2$, unique global minimum $h(a+b) = \ln\frac{a+b}{ab}$, and $\Phi'_{1, q(y)} = h/D$; 60-dps Weierstrass fractal reconstruction ($1.56 \times 10^{-61}$ Base A, $4.67 \times 10^{-61}$ Strip-1 Base B, $r_W \in [1.320, 1.880]$) with exact Hölder slope preservation ($\alpha_W = 0.356207$, $\alpha_{r_W} = 0.356206$, $|dr/dW|$ vs $|R'(W(0))|$ rel $1.83 \times 10^{-6}$); unbounded $e^x$ exact pole hits ($|D| < 6.22 \times 10^{-61}$) and $\sigma$-compact Strip-1 atlas transition (`0.0` error at 60 dps).
- **Part II (Checks #14–#23):** 85-dps pole-to-$2$ and zero-to-$1$ compression on $\frac{z-1}{z-2}$ ($2.11 \times 10^{-70}$ real/complex, $3.44 \times 10^{-47}$ $z$-Laurent, $9.08 \times 10^{-53}$ zero $1/L$-series), $(z-2)^{-2}$ ($1.06 \times 10^{-84}$), and $\Gamma(z)$ at $z_0 = 0, -1, -2$ ($2.11 \times 10^{-70}$ to $1.63 \times 10^{-69}$ / $3.5 \times 10^{-47}$ to $1.4 \times 10^{-46}$); periodic $C^\omega$ Wiener closure ($\|r_f\|_{A(\mathbb{T})} = 1.8216$, tail $5.55 \times 10^{-17}$); 55-dps bilateral $\ell^2(\mathbb{Z})$ commuting operator $Q_f$ ($\|[Q, A]\| = 0.0$, weights $w_k \in [0.707, 1.069]$, trig poly err $2.04 \times 10^{-56}$, non-analytic Wiener series match $4.08 \times 10^{-56}$); square-wave $N = 200$ Gibbs distortion matching exact formulas to $< 10^{-5}$ ($\mathcal{G}_+ = 0.145923$ vs $0.145915$, $\mathcal{G}_- = 0.068230$ vs $0.068227$ at $(\frac{1}{2}, 2)$) and small-jump derivative-ratio law ($J = 0.01$, diff $6.31 \times 10^{-4}$).
- **Part III (Checks #24–#29):** 2D benchmark $f(x, y) = \exp(\sin(2x) + \cos(3y))$ on $[0, 1]^2$: exact equivalence of tensor-Bernstein with $s = -1$ $B_{d, q}$ basis ($2.40 \times 10^{-14}$ at $d=4$, $3.00 \times 10^{-12}$ at $d=6$), exact $O(1/d)$ decay ($0.9714 \to 0.0821$) and Voronovskaya ratio $0.9846$ at $d = 64$; global pole-free $s = +1$ Strip-1 rank profile ($r \in [1.217, 1.921]$, 55-dps err $2.86 \times 10^{-55}$); sigmoidal Construction-A ridge network ($L^\infty$ down to $1.46 \times 10^{-6}$ at $M = 140$) and pure Construction-A (zero $\sigma$) ridge network ($L^\infty$ down to $1.10 \times 10^{-4}$ at $M = 140$).
- **Part IV (Checks #30–#34):** Exact `SymPy` rational derivative-transport law and 55-dps verification of induced sum (`0.0`), product (`0.0`), derivative transport ($1.02 \times 10^{-56}$), and removable limits $F'(1), F'(2)$; 50-dps Schwartz weak-* convergence on $C_c^\infty$ bump for $\delta_0, \delta_0', \delta_0''$ ($9.2 \times 10^{-14}$ to $7.36 \times 10^{-13}$ at $\varepsilon = 10^{-6}$), Heaviside $H$ ($2.50 \times 10^{-9}$ at $\varepsilon = 10^{-4}$, ratio to $\varepsilon^2/4 = 1.000000$), and Cauchy $\operatorname{PV}(1/x)$ ($3.141 \times 10^{-4}$, ratio to $\pi\varepsilon = 0.999887$); `[NULL]` Construction-A Dirac mass collapse ($r_{\mathrm{peak}} \to 2$ for both $c = 1, 5$) with exact non-integrable poles ($|D(x_{\mathrm{hit}})| = 1.36 \times 10^{-49}$).
