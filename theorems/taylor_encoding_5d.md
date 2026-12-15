# Encoding General Taylor Series and Analytic Functions Inside the Collapsed 5D Space $(s, u, r, a, b)$

> *Direct foundations:* [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (finite-degree encodings $\mathbb{J}_d$, $Q_P$, $\Psi^{(m)}_{1,q}$, Hausdorff Hankel cone, $A_{-1,q}^{\mathrm{zero}}$, elliptic division/Rosenlicht) and [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) (bivariate generating function $G_q(y, z)$ and reciprocal-Stirling coefficients of $\Psi^{(m)}_{1,q}(y)$).  
> *Verification script:* [`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py) (exact `SymPy` symbolic proofs + 45-digit `mpmath`, **all assertions passed in $12.78\,\mathrm{s}$** at $\le 4$ CPU threads).

**Date:** 2026-12-13  
**Status:** Complete formal, analytic, functional-analytic, and elliptic theory for encoding arbitrary Taylor series $f(x) = \sum_{n=0}^\infty c_n x^n$ inside the collapsed 5D continuous-hyperoperation space $(s, u, r, a, b)$, where $r = n + q$ unifies integer rung $n = \lfloor r \rfloor$ and strip position $q = r - n \in [0, 1)$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained proof in this document (using elementary/complex/functional analysis or explicitly `[CITED]` theorems). |
| **`[PROVED (computer-assisted)]`** | Proof includes an exact symbolic `SymPy` verification executed in [`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py). |
| **`[CITED]`** | Classical theorem (Bernstein–Widder, Stieltjes, Pólya–Borel, Weierstrass–Hadamard factorization, Darboux asymptotics). |
| **`[NUMERICAL]`** | High-precision `mpmath` verification (45 dps; residuals $0$–$10^{-46}$ for exact identities, $\le 0.09\%$ for Darboux/Casorati singularity estimators). |
| **`[NULL]`** | Proved divergence obstruction, singularity wall, or sharpness boundary refuting a naive extension. |
| **`[OPEN]`** | Open mathematical problem identified by this investigation. |

---

## Executive Summary & Master Theorem Index

How does the finite-degree polynomial encoding theory of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) pass to **infinite Taylor series** $f(x) = \sum_{n=0}^\infty c_n x^n \in \mathbb{R}[[x]]$ and **convergent analytic germs** $\mathbb{C}\{x\}$ inside the collapsed 5D master space $(s, u, r, a, b)$? Passing from $d < \infty$ to $d = \infty$ reveals both **exact universal bijections** and **sharp, previously unseen analytic rigidity walls**:

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Formal Inverse Limit $\mathbb{J}_\infty = \mathbb{R}[[x]]$ & Exact Analytic Rank-Profile Bijection $r_f(x)$** | `[PROVED]` + `[NUMERICAL]` (45 dps) | For every $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ and $f(x) = \sum c_n x^n$ ($c_0 > 0$, $c_0 \notin \{f_-, f_+\}$), the 1-line quotient $r_f(x) = 1 + \frac{a+b-f(x)}{(a+b-f(x)) + \ln(f(x)/(ab))}$ is the **unique** formal/analytic rank-profile solving $A_{r_f(x)-1}(a, b) = f(x)$. On the slit plane $\mathbb{C} \setminus (-\infty, 0]$, the denominator has **ZERO non-real zeros**—only the two positive real Lambert-$W$ poles $f_\pm = -W_{-1/0}(-ab e^{-(a+b)})$! The universal base $(\frac{1}{2}, c_0)$ places EVERY $c_0 > 0$ strictly inside $(f_-, f_+)$ with $r_f(0) = 1 + \frac{1}{1+2\ln 2}$. Verified to $10^{-46}$ (with exact pole radii) on $e^x$, $2+\sin x$, $(1-x/2)^{-1}$, $\Gamma(1+x)$. |
| **I · Thm. I.2** | **Elliptic 5D Analytic Rank-Profile Lift $r_f^{\mathrm{ell}}(x)$** | `[PROVED]` + `[NUMERICAL]` (45 dps) | On smooth $E_\tau$ ($e_1 > 0$), $r_f^{\mathrm{ell}}(x) = 1 + \frac{f(x)-(a+b)}{(f(x)-(a+b)) + (\zeta(f(x))-\zeta(a)-\zeta(b))}$ encodes every analytic germ with $c_0 \in (0, 2\omega_1)$ bijectively; whenever $\eta_1 > 0$ (e.g. $\tau = i$), the universal base $(\omega_1, c_0)$ fixes $r_f^{\mathrm{ell}}(0) = 1 + \frac{\omega_1}{\omega_1 + \eta_1}$ independently of $c_0$ (verified to $0.0$ error at 45 dps on $\tau = i, \omega_1 = 2$). |
| **II · Thm. II.1** | **Two-Tier Convergence Law & All-or-Nothing Entirety Theorem for $\sum_{m=0}^\infty \beta_m(q)\Psi^{(m)}_{1,q}(y)$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (45 dps) | **Tier 1 (Inner coefficient existence):** Every Stirling coefficient $\beta_m(q)$ converges absolutely iff $R_f > \rho(q) = \frac{q}{1-q}$ (the exact pole radius of $V_q$) and equals the iterated divided-difference derivative $(\mathcal{D}_q^m f)'(-\rho)$ at $y_* = -\rho$, with exact exponential generating function $B_{e^{\lambda y}-1}(z) = \lambda(1 - \frac{\lambda z}{1-q})^{q/z - 1}$. **Tier 2 (Outer series convergence — `[NULL]` obstruction for non-entire germs!):** Because $\Psi^{(m)}_{1,q}(y) = q^m y e^{\alpha y} + O_K((q/2)^m)$ ($\alpha = \frac{1-q}{q}$), for $q \in (0, 1)$ the outer series converges at ANY $y \neq 0$ **ONLY for entire functions of exponential type $\tau \le \alpha(q)$**! It converges globally on $\mathbb{C}$ to $f(y)$ whenever $\tau < \alpha(q)$, exhibits an exact boundary trichotomy at $\tau = \alpha(q)$ ($\lambda = +\alpha$ converges as $O(1/m)$, $\lambda = -\alpha$ diverges linearly, $\lambda = \pm i\alpha$ oscillates $O(1)$), and **diverges factorially at every $y \neq 0$ for EVERY non-entire function** (even when $R_f > \rho(q)$!). |
| **III · Thm. III.1** | **Hausdorff $\to$ Bernstein–Widder Laplace–Borel Limit ($d \to \infty$, $q = \lambda / d$)** | `[PROVED]` + `[CITED]` + `[NUMERICAL]` | Under $q = \lambda/d$, $B_{d, \lambda/d}(x) = (1 + \frac{\lambda(x-1)}{d})^d \to e^{\lambda(x-1)}$ transforms the truncated Hausdorff Hankel PSD cone identically into the Stieltjes/Bernstein–Widder completely monotone cone $\int_0^\infty e^{\lambda(x-1)}d\nu(\lambda)$ ($\nu \ge 0$), and via Pólya–Borel contour measures encodes every entire function of exponential type at exact $O(1/d)$ rate (verified on $e^x$, $\cos x$, $(1+x)^{-1}$). |
| **III · Thm. III.2** | **Weierstrass–Hadamard Infinite $A_{-1,q}^{\mathrm{zero}}$-Folds & Elliptic $\sigma$-Self-Closure** | `[PROVED]` + `[CITED]` + `[NUMERICAL]` (45 dps) | Infinite associative folds $\bigoplus_{k=1}^\infty{}_{\!(-1,q)} u_k = q^{-1}(\prod(1+qu_k) - 1)$ encode every finite-order entire function via genus-$p$ Weierstrass summands $u_{q,p}(x; r) = q^{-1}(E_p(x/r) - 1)$: verified across Genus 0 ($\frac{\sin(\pi x)}{\pi x}, \cos(\pi x), \frac{\sinh(\pi x)}{\pi x}, J_0(x)$), Genus 1 ($\frac{1}{\Gamma(1+x)}$), and **Genus 2 Weierstrass $\sigma(u; \tau)$** (showing the very generator of elliptic $J_{\tau, p}$ is an infinite rational $A_{-1,q}^{\mathrm{zero}}$-fold over $\Lambda$; Jacobi $q_\tau$-fold verified to $5.25 \times 10^{-46}$!). |
| **III · Prop. III.3** | **Infinite Commuting Shift Operator $Q_f$ & Scalar-$q$ Toeplitz-Adjoint Encoding on $\mathbb{R}[[x]]$ / $\ell^2$** | `[PROVED]` + `[NUMERICAL]` (45 dps) | Eliminates the finite degree cutoff $d$ via Strip-2 exponent $b = -1$: constructs an infinite operator $Q_f$ on $\ell^2(\mathbb{Z}_{\ge 0})$ commuting with $A_f(x) = xI - (c_0+c_1 x)E_{0,1}$ such that $[M_{-1,Q_f}^{\mathrm{zero}}(A_f(x), -1)]_{0,1} = f(x)$ identically, plus a scalar-$q$ Hardy-space Toeplitz-adjoint encoding (verified to $7.01 \times 10^{-46}$). |
| **IV · Thms. IV.1–IV.2** | **Analytic Closure, Exact Lambert-$W$ Pinch Radius, Branch-Point Annihilation Jump & Elliptic Pinch Law** | `[PROVED]` + `[NUMERICAL]` | Establishes exact output convergence radii for $A_{s,q}(f, g)$ and $M_{s,q}(f, g)$ across $s \in \{-1, 0, 1\}$ and elliptic $E_\tau$. Proves that Strip-1 Construction A $A_{1,q}(f, g)$ is **holomorphic across zeros of $f, g$ on the principal sheet** (refuting naive $r_{\mathrm{zero}}$ truncation!), with exact Lambert-$W$ pinch radius $H_A(z_*) = -e^{-1}$. Discovers an exact **real-to-complex pinch collision & branch-point annihilation jump** for $A_{1,q}(2+x, 3+x)$ at $q_c = 0.472490648495\dots$ where $R(q)$ jumps discontinuously from $|z_c| = 2.276605\dots$ to $R(q_c) = 3$ (via smooth transfer onto $W_{-1}$ hitting $g(-3) = 0$!), plus exact elliptic critical-pinch verification ($|z_*| = 0.582984$ vs. Casorati $0.583256$, inside lattice hit $1$). |

---

## Standing Collapsed-5D Notation

In the collapsed 5D coordinate system $(s, u, r, a, b)$, the integer rung $n = \lfloor r \rfloor \in \mathbb{Z}_{\ge 1}$ and strip fraction $q = r - n \in [0, 1)$ merge into the single continuous rank coordinate $r = n + q$:
- **Strip 1 ($r = 1 + q \in [1, 2]$):** $A_{s, r-1}(a, b) := \Phi_{s, r-1}^{-1}\bigl(\Phi_{s, r-1}(a) + \Phi_{s, r-1}(b)\bigr)$, interpolating $a + b$ ($r = 1$) to $ab$ ($r = 2$) in canonical gauge on the rational slice, where $\Phi_{1, q}(x) = (1 - q)x + q\ln x = x + q\,u(x)$ with $u(x) := \ln x - x$ and $\alpha(q) := \frac{1 - q}{q}$, $\rho(q) := \frac{q}{1 - q} = \alpha(q)^{-1}$.
- **Strip 2 ($r = 2 + q \in [2, 3]$):** $M_{s, r-2}(a, b) := \Phi_{s, r-2}^{-1}\bigl(b\,\Phi_{s, r-2}(a)\bigr)$, interpolating $ab$ ($r = 2$) to $a^b$ ($r = 3$).
- **Picard slice ($s = -1$) zero-centered gauge:** $\Phi_{-1,q}^{\mathrm{zero}}(u) = \frac{1}{q}\ln(1 + qu)$, inducing $A_{-1,q}^{\mathrm{zero}}(u, v) = u \oplus_q v = u + v + quv$ and $M_{-1,q}^{\mathrm{zero}}(u, b) = \frac{(1+qu)^b - 1}{q}$.
- **Elliptic 5D $(s, u, r, a, b; \tau)$:** Smooth real lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0, \tau = \omega_3/\omega_1 \in \mathbb{H}, e_1 = \wp(\omega_1) > 0$), with $s = 1$ origin-gauge generator $\Phi^{\mathrm{orig}}_{1, q; \tau}(u) = (1 - q)u - q\,\zeta(u; \tau)$ on $I = (0, 2\omega_1)$ and $\mathcal{L}_1 := \{(a, b) \in \mathbb{R}_{>0}^2 : a + b = ab\}$ the rational Strip-1 stationary locus.

---

## Part I — Exact Analytic Rank-Profile Encoding of Arbitrary Taylor Series on Collapsed 5D

Passing to the projective limit $d \to \infty$ of the truncated jet algebras $\mathbb{J}_d = \mathbb{R}[\varepsilon]/(\varepsilon^{d+1})$ from [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.3 yields the formal power series ring $\mathbb{J}_\infty := \varprojlim_d \mathbb{J}_d = \mathbb{R}[[x]]$ (and its convergent subring $\mathbb{R}\{x\} \subset \mathbb{C}\{x\}$). On collapsed 5D, **every** formal or convergent Taylor series $f(x)$ with $c_0 = f(0) > 0$ is encoded as a **single scalar-input Strip-1 evaluation along a unique analytic rank-profile $r_f(x)$**!

### 1.1 Formal Inverse Limit & Exact Rational 5D Rank-Profile Bijection

**Theorem I.1 (Formal & analytic 5D rank-profile bijection and exact Lambert-$W$ pole theorem; `[PROVED]` + `[NUMERICAL]` to 45 dps).**
*Fix any scalar base pair $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ (so $a + b \neq ab$), set $K(a, b) := ab\,e^{-(a+b)}$, and define its two positive real Lambert-$W$ pole values*
$$0 < f_-(a, b) := -W_0\!\bigl(-K(a, b)\bigr) < 1 < f_+(a, b) := -W_{-1}\!\bigl(-K(a, b)\bigr) < \infty. \tag{1.1}$$
*Let $f(x) = \sum_{n=0}^\infty c_n x^n \in \mathbb{R}[[x]]$ be any formal power series with $c_0 > 0$.*

1. **(Exact formal bijection on $\mathbb{J}_\infty = \mathbb{R}[[x]]$):** *There exists a formal rank-profile $r_f(x) \in \mathbb{R}[[x]]$ solving $A_{r_f(x) - 1}(a, b) = f(x)$ identically in $\mathbb{R}[[x]]$ **if and only if** $c_0 \notin \{f_-(a, b), f_+(a, b)\}$. Whenever $c_0 \notin \{f_-(a, b), f_+(a, b)\}$, $r_f(x)$ is **unique** and given by the exact 1-line quotient*
   $$\boxed{\;r_f(x) = 1 + \frac{a + b - f(x)}{\bigl(a + b - f(x)\bigr) + \ln\!\bigl(f(x)/(ab)\bigr)} = 1 + \frac{a + b - f(x)}{u\bigl(f(x)\bigr) - u(a) - u(b)} \in \mathbb{R}[[x]].\;} \tag{1.2}$$
   *(Note the exact sign: $+\ln(f(x)/(ab))$ in the denominator, NOT minus! At $c_0 = a + b$ and $c_0 = ab$, the denominator is $\ln((a+b)/(ab)) \neq 0$ and $a+b-ab \neq 0$, so both endpoints $r_f(0) = 1$ and $r_f(0) = 2$ are completely regular.)*

2. **(Slit-plane reality of poles):** *For **every** $(a, b) \in \mathbb{R}_{>0}^2$, $0 < K(a, b) = (a e^{-a})(b e^{-b}) \le e^{-2} < e^{-1}$. On the entire slit complex plane $\mathbb{C} \setminus (-\infty, 0]$ (principal branch of $\ln f$), the denominator $D(f) := (a + b - f) + \ln(f/(ab))$ has **NO non-real zeros whatsoever**—its **only** zeros on $\mathbb{C} \setminus (-\infty, 0]$ are the two positive real roots $f_-(a, b)$ and $f_+(a, b)$!*

3. **(Universal $(a, b) = (\frac{1}{2}, c_0)$ positioning):** *For **every** $c_0 > 0$, choosing the universal base $(a, b) = (\frac{1}{2}, c_0) \notin \mathcal{L}_1$ satisfies $K(\frac{1}{2}, c_0) = \frac{1}{2}e^{-1/2}(c_0 e^{-c_0}) < c_0 e^{-c_0}$, forcing the strict universal sandwich*
   $$0 < f_-\!\left(\tfrac{1}{2}, c_0\right) < c_0 < f_+\!\left(\tfrac{1}{2}, c_0\right) < \infty \qquad (\forall c_0 > 0), \tag{1.3}$$
   *with $c_0$-independent base rank $r_f(0) = 1 + q_0 = 1 + \frac{1}{1 + 2\ln 2} \approx 1.4190597841964052 \in (1, 2)$!*

4. **(Analyticity preservation & exact pole radius):** *Suppose $f \in \mathbb{C}\{x\}$ has radius of convergence $R_f > 0$ and $c_0 \notin \{f_-(a, b), f_+(a, b)\}$. Put $R_0 := \min\bigl(R_f,\; \inf\{|z| < R_f : f(z) = 0\}\bigr) > 0$, and let $L_f(z) := \ln c_0 + \int_0^z \frac{f'(t)}{f(t)}\,dt$ be the unique holomorphic logarithm of $f$ on $\mathbb{D}(0, R_0)$, with $D_f(z) := (a + b - f(z)) + L_f(z) - \ln(ab)$. Then $r_f(z) \in \mathbb{C}\{z\}$ is meromorphic on $\mathbb{D}(0, R_0)$ with **strictly positive radius of convergence***
   $$\boxed{\;R_{r_f} \ge \min\!\Bigl(R_0,\; R_{\mathrm{pole}}(D_f)\Bigr) > 0, \qquad R_{\mathrm{pole}}(D_f) := \inf\bigl\{|z| < R_0 : D_f(z) = 0\bigr\},\;} \tag{1.4}$$
   *with **exact equality** $R_{r_f} = R_{\mathrm{pole}}(D_f)$ whenever $R_{\mathrm{pole}}(D_f) < R_0$ (since $(a, b) \notin \mathcal{L}_1$ forbids simultaneous vanishing of numerator and denominator), and exact equality $R_{r_f} = R_0$ whenever $f$ has a zero on $|z| = R_0$ (producing a logarithmic singularity $r_f(z) \sim 1 + \frac{a+b}{m\ln(z - z_0)}$).*

*Proof.*
(1) Writing $q(x) := r_f(x) - 1 \in \mathbb{R}[[x]]$, $\Phi_{q(x)}(f(x)) = \Phi_{q(x)}(a) + \Phi_{q(x)}(b)$ is equivalent in $\mathbb{R}[[x]]$ (projecting modulo $x^{d+1}$ for every $d \ge 0$ and applying [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.3(3)) to
$$(1 - q(x)) f(x) + q(x)\ln f(x) = (1 - q(x))(a + b) + q(x)\ln(ab) \iff q(x)\bigl[(a + b - f(x)) + \ln(f(x)/(ab))\bigr] = a + b - f(x).$$
The denominator series $D_f(x)$ is a unit in the local ring $\mathbb{R}[[x]]$ if and only if its constant term $D(c_0) = \ln(c_0 e^{-c_0}) - \ln(K(a, b))$ is nonzero. Since $x \mapsto x e^{-x}$ is strictly increasing on $(0, 1]$, achieves its global maximum $e^{-1}$ at $x = 1$, and is strictly decreasing on $[1, \infty)$, and since $K(a, b) = (a e^{-a})(b e^{-b}) \le e^{-2} < e^{-1}$, the equation $c_0 e^{-c_0} = K(a, b)$ has **precisely** the two positive real roots $f_-(a, b) = -W_0(-K) \in (0, 1)$ and $f_+(a, b) = -W_{-1}(-K) \in (1, \infty)$. Thus $D(c_0) \neq 0 \iff c_0 \notin \{f_-, f_+\}$, yielding the unique formal inverse (1.2).

(2) Write $f = \rho e^{i\theta}$ with $\rho > 0$ and $\theta \in (-\pi, \pi)$ on $\mathbb{C} \setminus (-\infty, 0]$. Then $D(f) = 0 \iff \operatorname{Im}(\ln f - f) = \theta - \rho\sin\theta = 0$ and $\operatorname{Re}(\ln f - f) = \ln\rho - \rho\cos\theta = \ln K(a, b)$. If $\theta = 0$, this yields $f_\pm(a, b)$. If $\theta \in (-\pi, \pi) \setminus \{0\}$, then $\rho = \theta/\sin\theta > 1$, so by evenness in $\theta$ we may assume $\theta \in (0, \pi)$ and set $\psi(\theta) := \ln(\theta/\sin\theta) - \theta\cot\theta$. Differentiating gives
$$\psi'(\theta) = \frac{1}{\theta} - 2\cot\theta + \theta\csc^2\theta = \frac{\theta^2 - 2\theta\sin\theta\cos\theta + \sin^2\theta}{\theta\sin^2\theta} = \frac{(\theta - \sin\theta\cos\theta)^2 + \sin^4\theta}{\theta\sin^2\theta} > 0 \qquad (\forall \theta \in (0, \pi)).$$
Since $\lim_{\theta \to 0^+} \psi(\theta) = -1$, we have $\operatorname{Re}(\ln f - f) = \psi(\theta) > -1$ along the entire non-real zero-imaginary-part locus, whereas $\ln K(a, b) \le -2 < -1$ for all $a, b > 0$! Hence $D(f)$ has **zero** non-real roots on $\mathbb{C} \setminus (-\infty, 0]$.

(3) Since $g(x) := x e^{-x} > 0$ is unimodal with maximum at $x = 1$, and $K(\frac{1}{2}, c_0) = (\frac{1}{2}e^{-1/2})g(c_0) < g(c_0)$ (as $\frac{1}{2}e^{-1/2} \approx 0.3033 < 1$), the two roots $f_- < 1 < f_+$ of $g(f) = K(\frac{1}{2}, c_0)$ necessarily enclose $c_0$: $f_-(\frac{1}{2}, c_0) < c_0 < f_+(\frac{1}{2}, c_0)$! Moreover $D(c_0) = \frac{1}{2} + \ln 2 > 0$ and $a + b - c_0 = \frac{1}{2}$, giving $q_f(0) = \frac{1}{1 + 2\ln 2}$ universally.

(4) On the simply connected disk $\mathbb{D}(0, R_0)$, $f$ is nonvanishing, so $L_f(z)$ and $D_f(z)$ are holomorphic with $D_f(0) \neq 0$, whence $r_f(z)$ is meromorphic on $\mathbb{D}(0, R_0)$ and holomorphic on $\mathbb{D}(0, \min(R_0, R_{\mathrm{pole}}(D_f)))$. If $D_f(z_*) = 0$ and $a + b - f(z_*) = 0$, then $L_f(z_*) = \ln(ab) \implies f(z_*) = e^{L_f(z_*)} = ab$, contradicting $a + b \neq ab$; hence every zero of $D_f$ in $\mathbb{D}(0, R_0)$ is a genuine pole of $r_f$. Note that if $f(z)$ wraps around $0$ inside $\mathbb{D}(0, R_0)$ (as for $e^z$ when $|\operatorname{Im} z| \ge \pi$), $L_f(z)$ moves onto non-principal sheets where complex zeros of $D_f(z) = 0$ occur (e.g., $z_k = -C_0 - W_k(-e^{-C_0})$ for $e^z$). Near a zero $z_0$ of $f$ of order $m \ge 1$, $L_f(z) = m\ln(z - z_0) + O(1)$ produces a genuine logarithmic singularity of $r_f$. $\blacksquare$

#### Explicit Worked Taylor Examples & Exact Pole-Radius Verification (`[NUMERICAL]`, 45 dps)

Using the universal base $(a, b) = (\frac{1}{2}, c_0)$ (so $r_f(0) = 1 + \frac{1}{1 + 2\ln 2} = 1.4190597841964052\dots$), [`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py) Part I verifies $A_{r_f(x)-1}(\frac{1}{2}, c_0) = f(x)$ to **45–46 digits** at $x \in \{-0.15, 0.25\}$, computes the exact Taylor series of $r_f(x)$ to degree 40 via jet arithmetic, and verifies the exact pole radius $R_{r_f}$ against high-order Taylor ratios:

| Target $f(x)$ | $c_0$ | $f_-(\frac{1}{2}, c_0)$, $f_+(\frac{1}{2}, c_0)$ | Leading Taylor series $r_f(x) = r_0 + r_1 x + r_2 x^2 + r_3 x^3 + r_4 x^4 + \cdots$ | Exact nearest pole $z_*$ & radius $R_{r_f}$ | Forward err ($x = 0.25, -0.15$) & ratio check |
|---|---|---|---|---|---|
| $e^x$ | $1$ | $0.126625$, $3.423939$ | $1.4190598 - 0.8381196x - 0.2434487x^2 - 0.4323718x^3 - 0.2393810x^4$ | Real $z_+ = \ln f_+ = \mathbf{1.23079156979}$ (closer than $|z_-| = 2.0665$, $|z_1| = 7.6260$) | $1.75 \times 10^{-46}$; ratio $1.2307915737$ (rel $3.1 \times 10^{-9}$) |
| $2 + \sin x$ | $2$ | $0.089797$, $3.847397$ | $1.4190598 - 0.6625085x - 0.2337279x^2 - 0.0715698x^3 + 0.0057827x^4$ | Conjugate $z_{f_+} = \frac{\pi}{2} \pm i\operatorname{arcosh}(f_+ - 2)$, $R = \mathbf{1.99137138290}$ (closer than $|z_{f_-}| = 2.0159$, $|z_0| = 2.0498$) | $0.0$; $n=40$ root est $1.9809$ ($D(z_{f_+}) < 10^{-40}$) |
| $\frac{1}{1 - x/2}$ | $1$ | $0.126625$, $3.423939$ | $1.4190598 - 0.4190598x - 0.1656271x^2 - 0.1193992x^3 - 0.0825394x^4$ | Real $z_+ = 2(1 - 1/f_+) = \mathbf{1.41587740149}$ (strictly inside pole $R_f = 2$!) | $1.75 \times 10^{-46}$; ratio $1.4158774024$ (rel $6.4 \times 10^{-10}$) |
| $\Gamma(1 + x)$ | $1$ | $0.126625$, $3.423939$ | $1.4190598 + 0.4837757x - 0.7704374x^2 + 0.6501243x^3 - 0.8860899x^4$ | Real $z_{\mathrm{neg}} = \mathbf{-0.736081224716}$ ($\Gamma(1 + z_{\mathrm{neg}}) = f_+$, inside pole $x = -1$!) | $0.0$; ratio $0.7360812271$ (rel $3.2 \times 10^{-9}$) |

---

### 1.2 Elliptic 5D Analytic Rank-Profile Lift

**Theorem I.2 (Elliptic 5D analytic rank-profile bijection; `[PROVED]` + `[NUMERICAL]` to 45 dps).**
*Let $E_\tau$ be a smooth real elliptic curve ($\omega_1 > 0, e_1 = \wp(\omega_1) > 0$) with $s = 1$ origin-gauge generator $\Phi^{\mathrm{orig}}_{1, q; \tau}(u) = (1 - q)u - q\,\zeta(u; \tau)$ on $I = (0, 2\omega_1)$. Fix $(a, b) \in I^2$ with $a + b - \zeta(a) - \zeta(b)$ finite and not on the elliptic stationary locus (where $a + b = \zeta^{-1}(\zeta(a) + \zeta(b))$), and let $f(x) = \sum_{n=0}^\infty c_n x^n \in \mathbb{C}\{x\}$ be any analytic germ with $c_0 \in (0, 2\omega_1)$ and $D^{\mathrm{ell}}(c_0) := \bigl(c_0 + \zeta(c_0)\bigr) - \bigl(a + b + \zeta(a) + \zeta(b)\bigr) \neq 0$.*

1. **(Unique elliptic rank-profile):** *The 1-line elliptic quotient*
   $$\boxed{\;r_f^{\mathrm{ell}}(x) = 1 + \frac{f(x) - (a + b)}{\bigl(f(x) - (a + b)\bigr) + \bigl(\zeta(f(x); \tau) - \zeta(a; \tau) - \zeta(b; \tau)\bigr)}\;} \tag{1.5}$$
   *is the **unique** formal/analytic rank-profile in collapsed 5D $(s = 1, u = f(x), r = r_f^{\mathrm{ell}}(x), a, b; \tau)$ satisfying $A^{\mathrm{ell,orig}}_{r_f^{\mathrm{ell}}(x) - 1}(a, b) = f(x)$ identically, with strictly positive radius of convergence bounded below by the nearest lattice hit $f(z) \in \Lambda$ or denominator pole $D^{\mathrm{ell}}(f(z)) = 0$.*

2. **(Universal elliptic base $(\omega_1, c_0)$):** *For any lattice with $\eta_1 = \zeta(\omega_1) > 0$ (in particular the lemniscate curve $\tau = i$, where $\eta_1 = \frac{\pi}{4\omega_1} > 0$), choosing $(a, b) = (\omega_1, c_0)$ yields $D^{\mathrm{ell}}(c_0) = -(\omega_1 + \eta_1) < 0$ **independently of $c_0 \in (0, 2\omega_1)$** and fixes the universal base rank*
   $$r_f^{\mathrm{ell}}(0) = 1 + \frac{\omega_1}{\omega_1 + \eta_1} \in (1, 2) \qquad \left(\text{at }\tau = i:\; 1 + \frac{4\omega_1^2}{4\omega_1^2 + \pi}\right). \tag{1.6}$$
   *(For any $\tau$ with $\eta_1 \le 0$, replacing $\omega_1$ by any small $a \in (0, \omega_1)$ with $\zeta(a) > 0$ achieves the identical universal property with $q_0 = \frac{a}{a + \zeta(a)} \in (0, 1)$.)*

*Proof.* Setting $q(x) = r_f^{\mathrm{ell}}(x) - 1$, the origin-gauge Strip-1 equation $(1 - q)f - q\zeta(f) = (1 - q)(a + b) - q(\zeta(a) + \zeta(b))$ rearranges linearly in $q$ to
$$q(x)\Bigl[\bigl(f(x) - (a + b)\bigr) + \bigl(\zeta(f(x)) - \zeta(a) - \zeta(b)\bigr)\Bigr] = f(x) - (a + b).$$
Since $\zeta$ is meromorphic on $\mathbb{C}$ with poles exclusively on $\Lambda$, $D^{\mathrm{ell}}(f(z))$ is holomorphic on $\mathbb{D}(0, \min(R_f, r_\Lambda(f)))$ and nonvanishing at $z = 0$ by assumption, yielding the unique analytic quotient (1.5). At $(a, b) = (\omega_1, c_0)$, both $c_0$ and $\zeta(c_0)$ cancel identically in $D^{\mathrm{ell}}(c_0) = -(\omega_1 + \eta_1) < 0$ and numerator $c_0 - (\omega_1 + c_0) = -\omega_1$, proving (1.6). $\blacksquare$

*Numerical verification (`[NUMERICAL]` in `verify_taylor_encoding_5d.py` Part I, on $\tau = i, \omega_1 = 2$, where $2\omega_1 = 4, e_1 \approx 0.429699, \eta_1 = \frac{\pi}{8}, q_0 = \frac{16}{16+\pi} \approx 0.8358761$):* Forward elliptic reconstruction $A^{\mathrm{ell,orig}}_{r_f^{\mathrm{ell}}(x)-1}(\omega_1, c_0) = f(x)$ matches to **$0.0$ error at 45 dps** across ALL four targets $e^x$, $2 + \sin x$, $(1 - x/2)^{-1}$, and $\Gamma(1 + x)$ at $x \in \{-0.15, 0.25\}$.

---

## Part II — Infinite Expansion in Construction A's $\Psi^{(m)}_{1,q}(y)$ Basis & the Two-Tier Convergence Law (Flagship)

In [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.4, we proved that Construction A's iterated Strip-2 potentials $\Psi^{(m)}_{1,q}(y) = \sum_{k=1}^{m+1} a_{m,k}(1-q)^{k-1} q^{m+1-k} y^k$ form an exact basis of $y\mathbb{R}[y]$ for every $q \in [0, 1)$, with unsigned Stirling-number inverse
$$y^n = \frac{n}{(1 - q)^{n-1}}\sum_{m=0}^{n-1} (-1)^{n-1-m}\,\bigl|s(n, n - m)\bigr|\,q^{n-1-m}\,\Psi^{(m)}_{1,q}(y) \qquad (n \ge 1). \tag{2.1}$$
Extending (2.1) to an infinite Taylor series $f(y) = \sum_{n=1}^\infty c_n y^n$ ($f(0) = 0$) formally produces
$$f(y) \;\sim\; \sum_{m=0}^\infty \beta_m(q)\,\Psi^{(m)}_{1,q}(y), \qquad \beta_m(q) := \frac{1}{(1 - q)^m}\sum_{n=m+1}^\infty n\,c_n\,(-1)^{n-1-m}\,\bigl|s(n, n - m)\bigr|\,\rho(q)^{n-1-m}, \tag{2.2}$$
where $\rho(q) := \frac{q}{1 - q} = \alpha(q)^{-1}$ is the **exact pole radius** of Construction A's translation vector field $V_q = \frac{y}{(1-q)y + q}\frac{d}{dy}$ (pole at $y_* = -\rho(q)$).

**Critical Rigor Finding:** A naive conjecture that $R_f > \rho(q)$ suffices for $\sum_{m=0}^\infty \beta_m(q)\Psi^{(m)}_{1,q}(y) = f(y)$ is **RIGOROUSLY FALSE (`[NULL]`)**! Instead, the infinite $\Psi^{(m)}_{1,q}$-expansion obeys a sharp **Two-Tier Convergence & All-or-Nothing Entirety Theorem** proved below.

### 2.1 Divided-Difference Characterization, Exact Generating Function & All-or-Nothing Entirety

Define the **removable-pole divided-difference operator** $\mathcal{D}_q$ on functions holomorphic near $y_* = -\rho(q)$ and its exact right inverse $J_q$ ($p := 1 - q > 0$):
$$\bigl(\mathcal{D}_q g\bigr)(y) := \frac{y}{p\bigl(y + \rho(q)\bigr)}\Bigl(g'(y) - g'\!\bigl(-\rho(q)\bigr)\Bigr), \qquad \bigl(J_q h\bigr)(y) := \int_0^y h(t)\,\frac{p(t + \rho(q))}{t}\,dt. \tag{2.3}$$

**Theorem II.1 (Two-Tier Convergence Law, exact $\mathcal{D}_q$ / Borel formulas, and All-or-Nothing Entirety Obstruction; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 45 dps).**
*Fix $q \in (0, 1)$, $p := 1 - q$, $\rho := \frac{q}{1-q}$, $\alpha := \frac{1-q}{q} = \rho^{-1}$, and let $f(y) = \sum_{n=1}^\infty c_n y^n$ ($f(0) = 0$) have radius of convergence $R_f \in (0, \infty]$.*

1. **(Tier 1 — Exact inner convergence threshold & divided-difference identity; `[PROVED]` + `[PROVED (computer-assisted)]`):**
   - *The Stirling series (2.2) defining $\beta_m(q)$ converges **absolutely for every $m \ge 0$** whenever $R_f > \rho = \frac{q}{1-q}$, and **diverges** whenever $R_f < \rho$.*
   - *Whenever $f$ is holomorphic on a simply connected domain containing both $0$ and $y_* = -\rho$ (in particular whenever $R_f > \rho$), $\beta_m(q)$ coincides identically with the iterated divided-difference derivative at the critical pole $y_* = -\rho$:*
     $$\boxed{\;\beta_m(q) = \bigl(\mathcal{D}_q^m f\bigr)'(-\rho) \qquad (m = 0, 1, 2, \dots),\;} \tag{2.4}$$
     *with exact finite-order remainder identity for every $M \ge 1$:*
     $$f(y) = \sum_{m=0}^{M-1} \beta_m(q)\,\Psi^{(m)}_{1,q}(y) + J_q^M\!\bigl[\mathcal{D}_q^M f\bigr](y). \tag{2.5}$$
     *(Explicitly: $\beta_0(q) = f'(-\rho)$ and $\beta_1(q) = \frac{1}{1-q}\bigl[f''(-\rho) - \frac{\rho}{2}f'''(-\rho)\bigr]$.)*

2. **(Exact exponential & Borel generating function of $\{\beta_m(q)\}$; `[PROVED]` + `[PROVED (computer-assisted)]`):**
   - *For the exponential basis function $f_\lambda(y) := e^{\lambda y} - 1$ ($\lambda \in \mathbb{C}$), the ordinary generating function $B_{f_\lambda}(z) := \sum_{m=0}^\infty \beta_m(q; \lambda)\,z^m$ admits the **exact closed form***
     $$\boxed{\;B_{e^{\lambda y} - 1}(z) = \lambda\,\left(1 - \frac{\lambda z}{1 - q}\right)^{\frac{q}{z} - 1} \qquad \left(|z| < \frac{1 - q}{|\lambda|}\right),\;} \tag{2.6}$$
     *which has a removable singularity at $z = 0$ ($B(0) = \lambda e^{-\lambda\rho}$) and exact nearest singularity $z_* = \frac{1 - q}{\lambda}$, giving $\limsup_{m\to\infty}|\beta_m(q; \lambda)|^{1/m} = \frac{|\lambda|}{1 - q}$.*
   - *For **every** entire function $f(y)$ ($f(0) = 0$) of finite exponential type $\tau < \infty$ with Borel transform $\mathcal{B}[f](\lambda) := \sum_{n=1}^\infty n!\,c_n\,\lambda^{-n-1}$,*
     $$B_f(z) = \frac{1}{2\pi i}\oint_{|\lambda| = \tau + \varepsilon} \lambda\left(1 - \frac{\lambda z}{1 - q}\right)^{\frac{q}{z} - 1} \mathcal{B}[f](\lambda)\,d\lambda \qquad \left(|z| < \frac{1 - q}{\tau}\right). \tag{2.7}$$

3. **(Exact $m \to \infty$ asymptotics & global uniform bound of $\Psi^{(m)}_{1,q}(y)$; `[PROVED]`):**
   *For every $m \ge 0$, every $k \in \{1, \dots, m + 1\}$, and every $y \in \mathbb{C}$, the combinatorial coefficients $a_{m, k}$ of [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) Thm. I.1 satisfy $0 < a_{m, k} \le \frac{1}{(k - 1)!}$, yielding the global bound and exact asymptotic:*
   $$\boxed{\;\bigl|\Psi^{(m)}_{1,q}(y)\bigr| \le q^m\,|y|\,e^{\alpha |y|}, \qquad \Psi^{(m)}_{1,q}(y) = q^m\,y\,e^{\alpha y} + O_K\!\left(\left(\frac{q}{2}\right)^m\right) \quad (m \to \infty),\;} \tag{2.8}$$
   *uniformly on every compact subset $K \subset \mathbb{C}$.*

4. **(Tier 2 — All-or-Nothing Entirety Law, Global Sufficiency, & Non-Entire Divergence Obstruction; `[PROVED]` + `[NULL]`):**
   - **(a) All-or-Nothing Entirety Rigidity (`[PROVED]` + `[NULL]`):** *For **any** sequence $\{\beta_m\} \subset \mathbb{C}$ and **any** $q \in (0, 1)$, the outer series $\sum_{m=0}^\infty \beta_m\,\Psi^{(m)}_{1,q}(y)$ converges at a single nonzero point $y_0 \in \mathbb{C} \setminus \{0\}$ **if and only if** the scalar series $\sum_{m=0}^\infty \beta_m q^m$ converges—in which case $\sum_{m=0}^\infty \beta_m\,\Psi^{(m)}_{1,q}(y)$ converges uniformly on **every** compact subset of $\mathbb{C}$ to an **entire function of exponential type $\le \alpha(q) = \frac{1 - q}{q}$**!*
   - **(b) Sharp Divergence for ALL Non-Entire Functions (`[NULL]`):** *For **every** analytic germ $f(y)$ with finite radius of convergence $R_f < \infty$ (even when $R_f > \rho(q)$ so that **every** $\beta_m(q)$ converges absolutely!), the outer series $\sum_{m=0}^\infty \beta_m(q)\,\Psi^{(m)}_{1,q}(y)$ **MUST DIVERGE AT EVERY $y \neq 0$** (its coefficients $\beta_m(q)$ grow factorially, so $B_f(z)$ has zero radius of convergence).*
   - **(c) Global Exponential-Type Sufficiency & Rank-Tuning Corollary (`[PROVED]`):** *If $f(y)$ ($f(0) = 0$) is an **entire function of exponential type $\tau < \alpha(q) = \frac{1 - q}{q}$**, then*
     $$\boxed{\;f(y) = \sum_{m=0}^\infty \beta_m(q)\,\Psi^{(m)}_{1,q}(y) \qquad (\forall y \in \mathbb{C}),\;} \tag{2.9}$$
     *converging absolutely and uniformly on every compact subset of $\mathbb{C}$ at geometric rate $O\bigl((\frac{\tau}{\alpha(q)} + \varepsilon)^m\bigr)$. Conversely, if $f$ has exponential type $\tau > \alpha(q)$, then (2.9) diverges at every $y \neq 0$. Consequently, for **every** entire function of finite exponential type $\tau > 0$, tuning the rank to ANY $q \in \bigl[0, \frac{1}{1 + \tau}\bigr)$ guarantees global convergence of (2.9) on all of $\mathbb{C}$!*
   - **(d) Exact Boundary Trichotomy at $\tau = \alpha(q)$ (`[PROVED]`):** *For $f_\lambda(y) = e^{\lambda y} - 1$ at the exact critical modulus $|\lambda| = \alpha(q)$ (e.g., $|\lambda| = 1$ at $q = \frac{1}{2}$), setting $w := \frac{\lambda z}{p}$ gives $B_{f_\lambda}(z) = \lambda (1 - w)^{\rho\lambda/w - 1}$ with singularity exponent $\gamma = \rho\lambda - 1$ at $w = 1$:*
     - *$\lambda = +\alpha(q)$ ($\rho\lambda = +1$, $\gamma = 0$):* $\beta_m q^m \sim C\,m^{-2}$, so $\sum \beta_m \Psi^{(m)}_{1,q}(y)$ **converges absolutely** on $\mathbb{C}$ (at algebraic tail rate $O(1/M)$)!
     - *$\lambda = -\alpha(q)$ ($\rho\lambda = -1$, $\gamma = -2$):* $\beta_m q^m \sim C\,m$, **diverging linearly** at every $y \neq 0$!
     - *$\lambda = \pm i\alpha(q)$ ($\sin(\alpha y)$, $\gamma = -1 \pm i$):* $|\beta_m q^m| \sim \text{const} > 0$, **oscillating without converging** at every $y \neq 0$!

*(Remark: At the degenerate endpoint $q = 0$, $\rho(0) = 0, \alpha(0) = +\infty$, and $\Psi^{(m)}_{1,0}(y) = \frac{y^{m+1}}{(m+1)!}$, recovering the ordinary Taylor series with convergence on $|y| < R_f$ for any $R_f > 0$. The instant $q > 0$, the linear term $q^m y$ in $\Psi^{(m)}_{1,q}(y)$ forces the All-or-Nothing Entirety Law!)*

*Proof.*
(1) For fixed $m \ge 0$, the unsigned Stirling numbers satisfy $|s(n, n - m)| = \frac{n^{2m}}{2^m m!}\bigl(1 + O(1/n)\bigr)$ as $n \to \infty$ (polynomial in $n$). Hence by Cauchy–Hadamard, $\limsup_{n\to\infty} \bigl|n c_n |s(n, n-m)| \rho^{n-1-m}\bigr|^{1/n} = \rho / R_f$, proving absolute convergence for $R_f > \rho$ and divergence for $R_f < \rho$. For (2.4)–(2.5), notice that if $g$ is holomorphic at $0$ and $-\rho$ with $g(0) = 0$, then $g'(y) - g'(-\rho)$ vanishes at $y = -\rho$, so $(\mathcal{D}_q g)(y)$ is holomorphic at $y = -\rho$ and vanishes at $y = 0$. Moreover, $\frac{d}{dy}\bigl(J_q[\mathcal{D}_q g](y)\bigr) = \frac{p(y+\rho)}{y}(\mathcal{D}_q g)(y) = g'(y) - g'(-\rho) = \frac{d}{dy}(g(y) - g'(-\rho)\Psi^{(0)}_{1,q}(y))$, and both sides vanish at $y = 0$, giving $g(y) = g'(-\rho)\Psi^{(0)}_{1,q}(y) + J_q[\mathcal{D}_q g](y)$. Iterating $M$ times yields (2.5) since $J_q^m[\Psi^{(0)}_{1,q}] = \Psi^{(m)}_{1,q}$. On monomials $y^n$, $\mathcal{D}_q^m[y^n]'|_{y=-\rho}$ is unique and matches (2.1), so by absolute convergence for $R_f > \rho$, (2.4) holds identically.

(2) From [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) line 269, $\sum_{m=0}^{n-1}(-1)^{n-1-m}|s(n, n-m)| q^{n-1-m} z^m = \prod_{j=1}^{n-1}(jz - q)$. Substituting into $B_f(z) = \sum_{m=0}^\infty \beta_m(q) z^m$ for $f_\lambda(y) = \sum_{n=1}^\infty \frac{\lambda^n}{n!} y^n$ gives
$$B_{f_\lambda}(z) = \sum_{n=1}^\infty \frac{n\,\lambda^n}{n!\,p^{n-1}}\prod_{j=1}^{n-1}(jz - q) = \lambda \sum_{k=0}^\infty \frac{\Gamma(k + 1 - q/z)}{k!\,\Gamma(1 - q/z)}\left(\frac{\lambda z}{p}\right)^k = \lambda\left(1 - \frac{\lambda z}{p}\right)^{-(1 - q/z)},$$
by the generalized binomial theorem for $|\frac{\lambda z}{p}| < 1$, proving (2.6) (verified symbolically in `SymPy` against $(\mathcal{D}_q^m f_\lambda)'(-\rho)$ for $m = 0, \dots, 5$). Integrating (2.6) against the Borel transform $\mathcal{B}[f](\lambda)$ along $|\lambda| = \tau + \varepsilon$ yields (2.7).

(3) We prove $0 < a_{m, k} \le \frac{1}{(k - 1)!}$ by induction on $m$: at $m = 0$, $a_{0, 1} = 1 = \frac{1}{0!}$; from the recurrence $k a_{m, k} = a_{m-1, k-1} + a_{m-1, k}$ (`iterative_calculus_6d.md` Thm. I.1),
$$k a_{m, k} \le \frac{1}{(k - 2)!} + \frac{1}{(k - 1)!} = \frac{k}{(k - 1)!} \implies a_{m, k} \le \frac{1}{(k - 1)!} \qquad (\forall m \ge 0,\; k \ge 1).$$
Therefore $|\Psi^{(m)}_{1,q}(y)| \le \sum_{k=1}^{m+1} \frac{1}{(k-1)!} p^{k-1} q^{m+1-k} |y|^k = q^m |y| \sum_{j=0}^m \frac{(\alpha|y|)^j}{j!} \le q^m |y| e^{\alpha|y|}$. Furthermore, in the exact harmonic-binomial formula $a_{m, k} = \frac{1}{(k-1)!}\sum_{j=1}^k (-1)^{j-1}\binom{k-1}{j-1} j^{-(m-k+2)}$, isolating the $j = 1$ term $\frac{1}{(k-1)!}$ leaves a remainder bounded by $\frac{2^{k-1}}{(k-1)!} 2^{-(m-k+2)} = \frac{2^{2k - m - 3}}{(k-1)!}$. Summing over $k = 1, \dots, m+1$ and adding the $k \ge m + 2$ tail of $y e^{\alpha y}$ yields
$$\bigl|\Psi^{(m)}_{1,q}(y) - q^m y e^{\alpha y}\bigr| \le \left(\frac{q}{2}\right)^m \frac{|y|}{4} e^{4\alpha|y|} + q^m \frac{(\alpha|y|)^{m+1}|y|}{(m+1)!} e^{\alpha|y|} = O_K\!\left(\left(\frac{q}{2}\right)^m\right),$$
proving (2.8) (equivalently from the simple pole of $G_q(y, z) = \sum_{k=1}^\infty \frac{p^{k-1} z^{k-1}}{\prod_{j=1}^k (j - qz)} y^k$ at $z = 1/q$ with residue $y e^{\alpha y}$, and next pole at $z = 2/q$).

(4) Write $\Psi^{(m)}_{1,q}(y) = q^m y e^{\alpha y} + R_m(y)$ with $|R_m(y)| \le C_K (q/2)^m$ on compact $K \subset \mathbb{C}$.
- *(4a):* If $\sum \beta_m \Psi^{(m)}_{1,q}(y_0)$ converges for some $y_0 \neq 0$, then since $\Psi^{(m)}_{1,q}(y_0) \sim q^m y_0 e^{\alpha y_0} \neq 0$, we must have $\beta_m q^m \to 0$, so $M := \sup_m |\beta_m q^m| < \infty$. Hence $\sum |\beta_m R_m(y)| \le M C_K \sum 2^{-m} < \infty$ converges uniformly on every compact $K \subset \mathbb{C}$ to an entire function! Subtracting $\sum \beta_m R_m(y_0)$ from $\sum \beta_m \Psi^{(m)}_{1,q}(y_0)$ shows $y_0 e^{\alpha y_0}\sum \beta_m q^m$ converges, so $\sum \beta_m q^m$ converges. Conversely, if $\sum \beta_m q^m$ converges, then $\sum \beta_m \Psi^{(m)}_{1,q}(y) = y e^{\alpha y}\sum \beta_m q^m + \sum \beta_m R_m(y)$ converges uniformly on compacts of $\mathbb{C}$ to an entire function $g(y)$; using $|\Psi^{(m)}_{1,q}(y)| \le q^m |y| e^{\alpha |y|}$ and summing over $m$ via Abel summation / dominated bound gives $|g(y)| \le C_\varepsilon e^{(\alpha + \varepsilon)|y|}$, so $g$ has exponential type $\le \alpha(q)$.
- *(4b):* If $R_f < \infty$, $f$ is not entire; by (4a), if $\sum \beta_m(q)\Psi^{(m)}_{1,q}(y_0)$ converged at any $y_0 \neq 0$, its sum $g$ would be entire. Wait—could $g$ converge to a *different* entire function than $f$? No! Because $\beta_m(q) = (\mathcal{D}_q^m f)'(-\rho)$ determines all derivatives of $g$ at $y = -\rho$ identically to those of $f$ (as termwise differentiation of the uniformly convergent series $\sum \beta_m \Psi^{(m)}_{1,q}$ yields $(\mathcal{D}_q^m g)'(-\rho) = \beta_m(q) = (\mathcal{D}_q^m f)'(-\rho)$ for all $m \ge 0$, forcing $g^{(k)}(-\rho) = f^{(k)}(-\rho)$ for all $k \ge 1$ and $g(0) = f(0) = 0$); by identity of holomorphic functions, $g \equiv f$, contradicting $R_f < \infty$! Thus $\sum \beta_m(q)\Psi^{(m)}_{1,q}(y)$ diverges at **every** $y \neq 0$.
- *(4c):* If $f(y) = \sum_{n=1}^\infty c_n y^n$ has exponential type $\tau < \alpha(q)$, then $\limsup (n!|c_n|)^{1/n} = \tau < \rho^{-1}$. Substituting (2.1) and applying the global bound $|\Psi^{(m)}_{1,q}(y)| \le q^m |y| e^{\alpha|y|}$ together with the exact Stirling row-sum identity $\sum_{m=0}^{n-1} |s(n, n-m)| = n!$, the double sum of absolute values is bounded by
  $$\sum_{n=1}^\infty |c_n|\frac{n}{p^{n-1}}\sum_{m=0}^{n-1}|s(n, n-m)| q^{n-1-m} q^m |y| e^{\alpha|y|} = |y| e^{\alpha|y|} \sum_{n=1}^\infty n\cdot n!\,|c_n|\,\rho^{n-1} < \infty!$$
  By Fubini's theorem, the summation swap is exact on ALL of $\mathbb{C}$, proving (2.9)! If $\tau > \alpha(q)$, then by (4a) no convergent $\Psi$-series can represent $f$ (which has type $> \alpha$), so (2.9) diverges at every $y \neq 0$.
- *(4d):* Setting $w = \frac{\lambda z}{p}$ in (2.6) gives $B_{f_\lambda}(z) = \lambda (1 - w)^{(\rho\lambda - 1) + \rho\lambda(1 - w) + O((1-w)^2)}$. By singularity analysis (Darboux/Flajolet–Odlyzko), $[w^m] B_{f_\lambda}$ behaves as $\frac{m^{-\rho\lambda}}{\Gamma(1 - \rho\lambda)}$ for $\rho\lambda \notin \mathbb{Z}_{\ge 1}$, and as $\sim C m^{-2}$ at $\rho\lambda = +1$ (from the leading singular term $(1 - w)\ln(1 - w)$). Since $|\frac{\lambda}{p}|^m q^m = |\rho\lambda|^m = 1$, this yields the exact trichotomy: $O(m^{-2})$ at $\lambda = +\alpha$, $\Theta(m)$ at $\lambda = -\alpha$, and $\Theta(1)$ at $\lambda = \pm i\alpha$. $\blacksquare$

#### Numerical Verification of the Two-Tier Law & Boundary Trichotomy (`[NUMERICAL]`, 45 dps)

From [`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py) Part II (at $y = 1.2$ for entire tests, $y = 0.1$ for geometric test):

| Target $f(y)$ | Rank $q$ ($\alpha = \frac{1-q}{q}$, $\rho = \frac{q}{1-q}$) | Regime | Tier 1 (Inner $\beta_m$) | Tier 2 (Outer $\sum_{m=0}^M \beta_m \Psi^{(m)}_{1,q}(y)$) |
|---|---|---|---|---|
| $e^y - 1$ ($\tau = 1$) | $q = 0.3$ ($\alpha = 2.333$) | $\tau < \alpha$ (subcritical) | Exact via (2.6) | **Converges:** $\|S_{120} - f\| = \mathbf{8.41 \times 10^{-45}}$ |
| $e^y - 1$ ($\lambda = +\alpha$) | $q = 0.5$ ($\alpha = 1.0$) | $\lambda = +\alpha$ (boundary) | Exact via (2.6) | **Slowly converges ($O(1/M)$):** $\|S_{120} - f\| = 0.0341$, $\|\text{term}_{120}\| = 2.92 \times 10^{-4}$ |
| $e^y - 1$ ($\tau = 1$) | $q = 0.6$ ($\alpha = 0.667$) | $\tau > \alpha$ (supercritical) | Exact via (2.6) | **Exponentially diverges:** $\|\text{term}_{120}\| = 8.37 \times 10^{17}$ |
| $e^{-y} - 1$ ($\lambda = -\alpha$) | $q = 0.5$ ($\alpha = 1.0$) | $\lambda = -\alpha$ (boundary) | Exact via (2.6) | **Linearly diverges:** $\|\text{term}_{20}\| = 98.83 \to \|\text{term}_{60}\| = 262.0$ |
| $\sin y$ ($\tau = 1$) | $q = 0.3$ / $0.5$ / $0.6$ | sub / boundary / super | Exact via $\operatorname{Im}$(2.6) | **$q = 0.3$: $5.96 \times 10^{-44}$**; $q = 0.5$: oscillates ($|\text{term}_{120}| = 2.84$); $q = 0.6$: $5.12 \times 10^{21}$ |
| $\frac{y}{1 - y/2}$ ($R_f = 2$) | $q = 0.25$ ($\rho = \frac{1}{3}$) | Non-entire, $R_f > \rho$ | **Converges** ($\beta_0$ err $1.75 \times 10^{-46}$; Stirling $= \mathcal{D}_q^m$ to $10^{-25}$) | **Factorially diverges (`[NULL]`):** $|\text{term}_m|$ at $m = 0, 8, 16, 24, 32, 40$: $0.0735 \to 3.22\times 10^{-5} \to 1.23\times 10^{-3} \to 1.66 \to 1.94\times 10^4 \to \mathbf{1.31 \times 10^9}$ |
| $\frac{y}{1 - y/0.2}$ ($R_f = 0.2$) | $q = 0.25$ ($\rho = \frac{1}{3}$) | Non-entire, $R_f < \rho$ | **Diverges** ($\beta_0$ $n=30$ term $= 8.14 \times 10^7$, grows as $(5/3)^n$) | Undefined / diverges |

---

## Part III — $d \to \infty$ Limit of $s = -1$ Encodings: Laplace–Borel Mixtures, Weierstrass Infinite Folds & Infinite Shift Operator $Q_f$

We now pass all three finite-degree $s = -1$ encodings of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Part II (rank mixtures / Hausdorff cone, root-factorization folds, and zero-weight nilpotent matrices $Q_P$) rigorously to $d \to \infty$.

### 3.1 Hausdorff $\to$ Bernstein–Widder Laplace–Borel Rank-Mixture Limit

**Theorem III.1 ($d \to \infty$ Laplace–Borel limit of $s = -1$ rank mixtures & positive-cone transition; `[PROVED]` + `[CITED]` + `[NUMERICAL]`).**
*In the $s = -1$ shifted-power basis $B_{d, q}(x) := \bigl((1 - q) + q x\bigr)^d = \bigl(1 + q(x - 1)\bigr)^d$, apply the Poisson rank scaling $q = \lambda / d$ ($\lambda \in \mathbb{C}$).*

1. **(Pólya–Borel complex contour encoding of all exponential-type entire functions; `[PROVED]` + `[CITED]`):** *Let $f(x)$ be any entire function of exponential type $\tau < \infty$, and let $\mathcal{B}[f_1](\lambda) := \sum_{k=0}^\infty f^{(k)}(1)\,\lambda^{-k-1}$ be the Borel transform of $f_1(t) := f(1 + t)$ (holomorphic on $|\lambda| > \tau$). For any $R > \tau$, the finite-$d$ $s = -1$ contour rank-mixtures*
   $$P_d(x) := \frac{1}{2\pi i}\oint_{|\lambda| = R} B_{d, \lambda/d}(x)\,\mathcal{B}[f_1](\lambda)\,d\lambda \tag{3.1}$$
   *converge uniformly on every compact subset $K \subset \mathbb{C}$ to $f(x)$ with exact $O(1/d)$ asymptotic error:*
   $$\boxed{\;f(x) - P_d(x) = \frac{(x - 1)^2}{2 d}\,f''(x) + O_K\!\left(\frac{1}{d^2}\right) \qquad (d \to \infty).\;} \tag{3.2}$$

2. **(Hausdorff $\to$ Stieltjes / Bernstein–Widder positive-cone limit; `[PROVED]` + `[CITED]`):** *Under $q = \lambda / d$, the rescaled Hausdorff moments $\widetilde{m}_k^{(d)} := d^k \frac{a_k}{\binom{d}{k}}$ ($a_k = \frac{f^{(k)}(1)}{k!}$) converge to $f^{(k)}(1)$, and the truncated Hausdorff Hankel matrices of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(3) rescale identically to the infinite Stieltjes Hankel matrices:*
   $$D_d H_0 D_d = \bigl(\widetilde{m}_{i+j}^{(d)}\bigr) \xrightarrow{d \to \infty} \bigl(f^{(i+j)}(1)\bigr)_{i, j \ge 0} \succeq 0, \qquad d\,D_d H_1 D_d = \bigl(\widetilde{m}_{i+j+1}^{(d)} - \tfrac{1}{d}\widetilde{m}_{i+j+2}^{(d)}\bigr) \xrightarrow{d \to \infty} \bigl(f^{(i+j+1)}(1)\bigr)_{i, j \ge 0} \succeq 0, \tag{3.3}$$
   *where $D_d := \operatorname{diag}(1, d, d^2, \dots)$. By the Bernstein–Widder theorem (`[CITED]`), a function $f$ on $(-\infty, 1]$ is the pointwise limit of positive $s = -1$ rank mixtures $\int_0^1 B_{d, q}(x)\,d\mu_d(q)$ ($\mu_d \ge 0$, bounded mass) **if and only if** $t \mapsto f(1 - t)$ is **completely monotone** on $[0, \infty)$, i.e., admits a unique finite positive Borel measure $\nu \ge 0$ on $[0, \infty)$ such that*
   $$\boxed{\;f(x) = \int_0^\infty e^{\lambda(x - 1)}\,d\nu(\lambda) = \lim_{d \to \infty} \int_0^d B_{d, \lambda/d}(x)\,d\nu(\lambda) \qquad (x \le 1).\;} \tag{3.4}$$
   *(Equivalently, in the reflected variable $y = 1 - x \ge 0$, $B_{d, \lambda/d}(1 - y) = (1 - \frac{\lambda y}{d})^d \to e^{-\lambda y}$ encodes every Stieltjes/Laplace transform $g(y) = \int_0^\infty e^{-\lambda y}\,d\nu(\lambda)$ on $[0, 1]$ via positive $s = -1$ rank mixtures!)*

*Proof.*
(1) For $|\lambda| = R$ and $x \in K$, $\bigl(1 + \frac{\lambda(x-1)}{d}\bigr)^d = e^{\lambda(x-1)}\bigl(1 - \frac{\lambda^2(x-1)^2}{2d} + O_K(d^{-2})\bigr)$ uniformly on $|\lambda| = R$. By Pólya's representation (`[CITED]`), $f(x) = \frac{1}{2\pi i}\oint_{|\lambda|=R} e^{\lambda(x-1)}\mathcal{B}[f_1](\lambda)\,d\lambda$, and differentiating twice in $x$ brings down $\lambda^2$, proving (3.1)–(3.2).
(2) For $x \le 1$ and $\lambda \in [0, d]$, $0 \le (1 - \frac{\lambda(1-x)}{d})^d \le e^{-\lambda(1-x)} \le 1$, so Dominated Convergence gives (3.4) from any finite $\nu \ge 0$. Conversely, if $P_d(x) = \int_0^1 B_{d,q}(x)\,d\mu_d(q) \to f(x)$ with $\mu_d \ge 0$ and $\sup_d \mu_d([0, 1]) < \infty$, pushing forward $\mu_d$ by $\lambda = d q$ yields uniformly bounded positive measures $\nu_d$ on $[0, \infty)$ whose vague limit points $\nu \ge 0$ (Helly's selection theorem) represent $f(x)$ via (3.4); the moment rescaling (3.3) follows directly from $\frac{d^k}{\binom{d}{k} k!} = \prod_{j=0}^{k-1}(1 - j/d)^{-1} \to 1$. $\blacksquare$

*Numerical verification (`[NUMERICAL]` in `verify_taylor_encoding_5d.py` Part III.1, at $x = 0.6$):*
- $e^x$ ($\nu = e\delta_1$, $P_d(x) = e(1 + \frac{x-1}{d})^d$): error decreases monotonically $0.01492$ ($d=10$) $\to 0.007372$ ($d=20$) $\to 0.003665$ ($d=40$) $\to 0.001827$ ($d=80$), with ratio $\text{err}/\text{pred} = 1.023 \to 1.011 \to 1.006 \to \mathbf{1.003}$ against (3.2).
- $\cos x$ (complex atoms $q = \pm i/d$, $P_d(x) = \operatorname{Re}(e^i B_{d, i/d}(x))$): error $0.006503 \to 0.003277 \to 0.001645 \to 0.0008239$.
- $(1 + x)^{-1} = \int_0^\infty e^{-\lambda x} e^{-\lambda}\,d\lambda$ (explicit positive Stieltjes measure $d\nu = e^{-\lambda}\,d\lambda$, $P_d(x) = \int_0^d B_{d, \lambda/d}(1 - x) e^{-\lambda}\,d\lambda$): error $0.009085 \to 0.004468 \to 0.002215 \to 0.001103$, matching the exact leading asymptotic $\frac{x^2}{d(1+x)^3}$ to ratio $1.034 \to 1.017 \to 1.008 \to \mathbf{1.004}$!

---

### 3.2 Weierstrass–Hadamard Infinite $A_{-1,q}^{\mathrm{zero}}$-Folds & Elliptic $\sigma$-Self-Closure

**Theorem III.2 (Weierstrass–Hadamard infinite $A_{-1,q}^{\mathrm{zero}}$-fold encoding of entire functions & elliptic $\sigma$-self-closure; `[PROVED]` + `[CITED]` + `[NUMERICAL]` to 45 dps).**
*Fix any $q \in \mathbb{C}^\times$ and define the infinite associative Strip-1 $s = -1$ fold of a sequence $\{u_k\}_{k=1}^\infty \subset \mathbb{C}$ by*
$$\bigoplus_{k=1}^\infty{}_{\!(-1, q)}\; u_k := \lim_{N \to \infty} A_{-1, q}^{\mathrm{zero}}(u_1, \dots, u_N) = \frac{\prod_{k=1}^\infty (1 + q u_k) - 1}{q}. \tag{3.5}$$

1. **(Exact convergence criterion & Weierstrass–Hadamard universality):** *The infinite fold (3.5) converges absolutely and unconditionally (invariant under all reorderings!) on a compact set $K \subset \mathbb{C}$ whenever $\sum_{k=1}^\infty \sup_{x \in K} |u_k(x)| < \infty$. Defining the **genus-$p$ Weierstrass $A_{-1,q}$-summand** for a nonzero root $r \in \mathbb{C}^\times$ by*
   $$u_{q, p}(x; r) := \frac{E_p(x / r) - 1}{q}, \qquad E_p(w) := (1 - w)\exp\!\left(\sum_{j=1}^p \frac{w^j}{j}\right), \tag{3.6}$$
   *every entire function $f$ of finite order $\rho$ (genus $p = \lfloor \rho \rfloor$, zero of order $m$ at $0$, nonzero zeros $\{r_k\}$ counted with multiplicity) admits the exact globally convergent infinite $A_{-1,q}^{\mathrm{zero}}$-fold representation (`[CITED]`: Weierstrass–Hadamard):*
   $$\boxed{\;f(x) = x^m\,e^{P(x)}\left(1 + q\bigoplus_{k=1}^\infty{}_{\!(-1, q)}\; u_{q, p}(x; r_k)\right) \qquad (\deg P \le \rho).\;} \tag{3.7}$$

2. **(Explicit Genus 0, Genus 1, and Genus 2 Elliptic Self-Closure encodings):**
   - **Genus 0:**
     $$\frac{\sin(\pi x)}{\pi x} = 1 + q\bigoplus_{k=1}^\infty{}_{\!(-1,q)}\!\left(-\frac{x^2}{q k^2}\right), \qquad \cos(\pi x) = 1 + q\bigoplus_{k=1}^\infty{}_{\!(-1,q)}\!\left(-\frac{4 x^2}{q(2k-1)^2}\right), \tag{3.8}$$
     $$\frac{\sinh(\pi x)}{\pi x} = 1 + q\bigoplus_{k=1}^\infty{}_{\!(-1,q)}\!\left(+\frac{x^2}{q k^2}\right), \qquad J_0(x) = 1 + q\bigoplus_{k=1}^\infty{}_{\!(-1,q)}\!\left(-\frac{x^2}{q\,j_{0,k}^2}\right). \tag{3.9}$$
   - **Genus 1 (Euler–Mascheroni convergence factors):**
     $$\frac{1}{\Gamma(1 + x)} = e^{\gamma x}\left(1 + q\bigoplus_{k=1}^\infty{}_{\!(-1,q)}\!\left(\frac{(1 + x/k)\,e^{-x/k} - 1}{q}\right)\right). \tag{3.10}$$
   - **Genus 2 — Elliptic Self-Closure via Weierstrass $\sigma(u; \tau)$:** *For every lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$, the Weierstrass $\sigma$-function—which itself builds the Rosenlicht $\mathbb{G}_m$-fiber $F_p(u) = \frac{\sigma(p-u)}{\sigma(p+u)}e^{2\zeta(p)u}$ of the elliptic 5D $s = -1$ Picard surface $J_{\tau, p}$—is **literally an infinite genus-2 rational $A_{-1,q}^{\mathrm{zero}}$-fold over $\Lambda \setminus \{0\}$**, and simultaneously admits an exponentially convergent Jacobi $q_\tau$-fold ($q_\tau := e^{2\pi i\tau}$):*
     $$\boxed{\;\sigma(u; \tau) = u\left(1 + q\bigoplus_{\omega \in \Lambda \setminus \{0\}}{}_{\!(-1,q)}\; u_{q, 2}(u; \omega)\right) = \frac{2\omega_1}{\pi}e^{\frac{\eta_1 u^2}{2\omega_1}}\sin\!\left(\frac{\pi u}{2\omega_1}\right)\left(1 + q\bigoplus_{n=1}^\infty{}_{\!(-1,q)}\; \frac{\frac{1 - 2q_\tau^n\cos(\pi u/\omega_1) + q_\tau^{2n}}{(1 - q_\tau^n)^2} - 1}{q}\right).\;} \tag{3.11}$$

*Proof.* By the multiplicative homomorphism $1 + q(u \oplus_q v) = (1 + qu)(1 + qv)$, $1 + q\bigoplus_{k=1}^N u_k = \prod_{k=1}^N (1 + q u_k)$. Absolute convergence of $\prod(1 + q u_k)$ is equivalent to $\sum |q u_k| < \infty$, and for Weierstrass elementary factors $|E_p(w) - 1| \le |w|^{p+1}$ on $|w| \le 1$, so $\sum |u_{q, p}(x; r_k)| < \infty$ whenever $\sum |r_k|^{-(p+1)} < \infty$. Substituting the classical product factorizations of $\sin, \cos, \sinh, J_0, 1/\Gamma$, and Weierstrass $\sigma$ (both the $\Lambda$-product and Jacobi $q_\tau$-product) yields (3.7)–(3.11). $\blacksquare$

*Numerical verification (`[NUMERICAL]` in `verify_taylor_encoding_5d.py` Part III.2, at $q = 0.37, x = 0.42$, and $u = 0.75$ on $\tau = i, \omega_1 = 2$):*
- **Genus 0:** $\frac{\sin(\pi x)}{\pi x}$ raw $N = 4000$ fold error $3.24 \times 10^{-5}$ (matching exact tail $x^2/N$ to $< 1\%$), Euler–Maclaurin infinite-fold error **`0.0` (45 dps)**; $\cos(\pi x)$ raw $1.10 \times 10^{-5}$; $\frac{\sinh(\pi x)}{\pi x}$ raw $5.80 \times 10^{-5}$; $J_0(x)$ (200 zeros) raw $8.54 \times 10^{-5}$.
- **Genus 1:** $\frac{1}{\Gamma(1 + x)}$ raw $N = 4000$ fold error $2.49 \times 10^{-5}$, Euler–Maclaurin infinite-fold error **`0.0` (45 dps)**.
- **Genus 2 (Weierstrass $\sigma(0.75; i)$):** 2D lattice genus-2 fold ($|m|, |n| \le 15$) error $3.21 \times 10^{-7}$; Jacobi $q_\tau$-fold (40 terms) error **`5.25 \times 10^{-46}` (45-digit exact agreement!)**.

---

### 3.3 Infinite Shift Operator $Q_f$ & Hardy-Space Toeplitz Encoding on $\mathbb{R}[[x]]$ and $\ell^2$

To lift the finite $d \times d$ nilpotent rank matrix $Q_P$ of [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(4) to arbitrary infinite Taylor series without any finite degree parameter $d$, we replace the Strip-2 exponent $d$ by the **fixed universal exponent $b = -1$** (where $M_{-1, Q}^{\mathrm{zero}}(A, -1) = \sum_{k=1}^\infty (-1)^k Q^{k-1} A^k$)!

**Proposition III.3 (Infinite commuting shift-operator $Q_f$ & scalar-$q$ Toeplitz-adjoint encoding; `[PROVED]` + `[NUMERICAL]` to 45 dps).**
*Let $f(x) = \sum_{k=0}^\infty c_k x^k \in \mathbb{C}[[x]]$ be any formal power series (with convergence radius $R_f > 0$ for the Hilbert-space realization), and let $\{e_0, e_1, e_2, \dots\}$ be the standard orthonormal basis of $\ell^2(\mathbb{Z}_{\ge 0})$, with backward shift $S e_k = e_{k-1}$ ($S e_0 = 0$) and forward shift $S^T e_k = e_{k+1}$.*

1. **(Zero-weight infinite commuting operator-rank encoding at $b = -1$):** *Define the infinite matrix operator $Q_f$ (with $b_m := (-1)^{m+1} c_{m+1}$ for $m \ge 1$) and commuting input operator $A_f(x)$ by*
   $$Q_f e_0 := 0, \qquad Q_f e_k := b_k e_0 + e_{k+1} \;\; (k \ge 1), \qquad A_f(x) := x I - (c_0 + c_1 x)\,E_{0, 1}, \tag{3.12}$$
   *where $E_{0, 1} v := \langle e_1, v \rangle e_0$. Then $Q_f E_{0, 1} = E_{0, 1} Q_f = 0$, hence **$[Q_f, A_f(x)] = 0$ identically**, and*
   $$\boxed{\;\Bigl[M_{-1, Q_f}^{\mathrm{zero}}\bigl(A_f(x),\; -1\bigr)\Bigr]_{0, 1} := \left\langle e_0,\; \sum_{k=1}^\infty (-1)^k Q_f^{k-1} A_f(x)^k\,e_1 \right\rangle = \sum_{k=0}^\infty c_k x^k = f(x)\;} \tag{3.13}$$
   *identically in $\mathbb{C}[[x]]$! Moreover, rescaling $e_{k+1} \mapsto r^{-1} e_{k+1}$ and $b_m \mapsto r^{m-1}(-1)^{m+1}c_{m+1}$ for any $0 < r < R_f$ makes $Q_f^{(r)}$ a **bounded operator on $\ell^2(\mathbb{Z}_{\ge 0})$** with spectral radius $r^{-1}$, so the Neumann series (3.13) converges in operator norm on the entire disk $|x| < r$.*

2. **(Scalar-$q$ Hardy-space Toeplitz-adjoint encoding):** *For any $q \in \mathbb{C}^\times$ and any $f \in H^\infty(\mathbb{D})$ with $\sum_{n=0}^\infty |c_n| < \infty$ (or $f(r z)$ for any $r < R_f$), define the bounded upper-triangular Toeplitz operator $U_f := \frac{1}{q}\bigl(\sum_{n=0}^\infty c_n S^n - I\bigr)$. Then for all $|x| < 1$,*
   $$\boxed{\;f(x) = 1 + q\left\langle e_0,\; A_{-1, q}^{\mathrm{zero}}\!\Bigl(U_f,\; M_{-1, q}^{\mathrm{zero}}\!\left(-\frac{x}{q} S^T,\; -1\right)\Bigr)\,e_0 \right\rangle.\;} \tag{3.14}$$

*Proof.*
(1) Clearly $Q_f E_{0,1} v = \langle e_1, v \rangle Q_f e_0 = 0$, while $E_{0,1} Q_f e_0 = 0$ and $E_{0,1} Q_f e_k = \langle e_1, b_k e_0 + e_{k+1}\rangle e_0 = 0$ for all $k \ge 1$ (since $k + 1 \ge 2$), proving $[Q_f, A_f(x)] = 0$. By induction on $m \ge 1$, $Q_f^m e_1 = b_m e_0 + e_{m+1}$, so $(Q_f^m)_{0, 1} = b_m$. Since $E_{0,1}^2 = 0$, $A_f(x)^k = x^k I - k x^{k-1}(c_0 + c_1 x) E_{0,1}$. In (3.13), the $k = 1$ term contributes $\langle e_0, -A_f(x) e_1 \rangle = c_0 + c_1 x$, while every $k \ge 2$ term kills $E_{0,1}$ via $Q_f E_{0,1} = 0$ and contributes $(-1)^k x^k (Q_f^{k-1})_{0,1} = (-1)^k x^k b_{k-1} = c_k x^k$. Under $r$-rescaling, $\sum_{m=1}^\infty |b_m^{(r)}|^2 = \sum |c_{m+1}|^2 r^{2m-2} < \infty$ for $r < R_f$, so $Q_f^{(r)}$ is bounded (a rank-1 perturbation of $r^{-1} S^T|_{\{e_0\}^\perp}$) with spectrum in $\{|\lambda| \le r^{-1}\}$.
(2) Since $I + q A_{-1,q}^{\mathrm{zero}}(U, V) = (I + q U)(I + q V)$ and $I + q M_{-1,q}^{\mathrm{zero}}(-\frac{x}{q}S^T, -1) = (I - x S^T)^{-1} = \sum_{n=0}^\infty x^n (S^T)^n$ (convergent in $\mathcal{B}(\ell^2)$ for $|x| < 1$), we obtain
$$\left\langle e_0,\; \Bigl(\sum_{m=0}^\infty c_m S^m\Bigr)\Bigl(\sum_{n=0}^\infty x^n (S^T)^n\Bigr) e_0 \right\rangle = \sum_{m, n \ge 0} c_m x^n \langle (S^T)^m e_0, (S^T)^n e_0 \rangle = \sum_{n=0}^\infty c_n x^n = f(x). \quad \blacksquare$$

*Numerical verification (`[NUMERICAL]` in `verify_taylor_encoding_5d.py` Part III.3):* Verified exact $[Q_f, A_f(x)] = 0$ and exact $8 \times 8$ matrix identity to $10^{-43}$, and $N = 60$ truncated Neumann series at $x = 0.35$ matching $e^x$ to **$7.01 \times 10^{-46}$** and $(1 - x/2)^{-1}$ to **`0.0` (45 dps)**.

---

## Part IV — Analytic Closure & Radius-of-Convergence Laws for Taylor-Series Arithmetic on 5D $(s, u, r, a, b)$

Given two convergent Taylor germs $f(x), g(x) \in \mathbb{C}\{x\}$ with positive convergence radii $R_f, R_g > 0$, how does the collapsed 5D arithmetic $A_{s, r-1}(f, g)$ (Strip 1, $r = 1 + q$) and $M_{s, r-2}(f, g)$ (Strip 2, $r = 2 + q$) preserve or shrink the radius of convergence? Below we prove the **exact singularity laws** across $s = -1, 0, +1$ and elliptic $(s, u, r)$, uncovering two striking phenomena at $s = 1$: **(i) principal-sheet regularity across zeros of $f, g$ on Strip 1**, and **(ii) discontinuous radius jumps via Lambert-$W$ branch-point annihilation**!

### 4.1 Rational 5D Radius-of-Convergence Laws ($s = -1, 0, +1$)

**Theorem IV.1 (Exact radius-of-convergence laws on the rational 5D slices $s \in \{-1, 0, 1\}$; `[PROVED]` + `[NUMERICAL]`).**
*Let $f, g \in \mathbb{C}\{x\}$ have radii of convergence $R_f, R_g > 0$ and positive base values $f(0) > 0, g(0) > 0$; fix $q \in (0, 1)$ and $\alpha := \frac{1 - q}{q} > 0$. Write $r_{\mathrm{zero}}(h) := \inf\{|z| < R_h : h(z) = 0\}$ and $r_{\mathrm{crit}}(h; q) := \inf\{|z| < R_h : h(z) = -\frac{1-q}{q}\}$.*

1. **(Picard slice $s = -1$):**
   - *Strip 1 ($r = 1 + q$):* **Zero radius shrinkage!** Since $A_{-1,q}(f, g)$ is polynomial in $(f, g)$,
     $$R\bigl(A_{-1, q}(f, g)\bigr) \ge \min(R_f, R_g). \tag{4.1}$$
   - *Strip 2 ($r = 2 + q$):* $M_{-1, q}^{\mathrm{BC}}(f, g) = q^{-1}\bigl(((1-q) + q f(x))^{g(x)} - (1-q)\bigr)$ satisfies
     $$R\bigl(M_{-1, q}(f, g)\bigr) \ge \begin{cases} R_f, & g(x) \equiv n \in \mathbb{Z}_{\ge 0}, \\ \min\bigl(R_f,\; R_g,\; r_{\mathrm{crit}}(f; q)\bigr), & \text{otherwise}, \end{cases} \tag{4.2}$$
     *with exact equality at $r_{\mathrm{crit}}(f; q)$ whenever $r_{\mathrm{crit}}(f; q) < \min(R_f, R_g)$ is attained at a simple zero $z_*$ of $(1-q) + q f(z)$ with $g(z_*) \notin \mathbb{Z}_{\ge 0}$ (pole if $g \equiv -n \in \mathbb{Z}_{<0}$, branch point if $g(z_*) \notin \mathbb{Z}$).*

2. **(Box–Cox slice $s = 0$):** *In boundary-zero gauge, $A_{0,q}^{(0)}(f, g) = (f^{1-q} + g^{1-q})^{1/(1-q)}$ has*
   $$R\bigl(A_{0, q}^{(0)}(f, g)\bigr) \ge \min\!\Bigl(R_f,\; R_g,\; r_{\mathrm{zero}}(f),\; r_{\mathrm{zero}}(g),\; r_{\mathrm{pinch}}^{(0)}(f, g; q)\Bigr), \tag{4.3}$$
   *where $r_{\mathrm{pinch}}^{(0)} := \inf\{|z| < \min(R_f, R_g, r_{\mathrm{zero}}(f), r_{\mathrm{zero}}(g)) : f(z)^{1-q} + g(z)^{1-q} = 0\}$, while $M_{0, q}^{(0)}(f, g) = g(x)^{1/(1-q)} f(x)$ satisfies $R \ge \min(R_f, R_g, r_{\mathrm{zero}}(g))$ (for $1/(1-q) \notin \mathbb{Z}_{\ge 0}$).*

3. **(Construction A slice $s = 1$ — Exact Lambert-$W$ Pinch Radius & Principal-Sheet Zero Regularity):**
   - *Strip 1 ($r = 1 + q$):* Writing $H_A(z) := \alpha\,f(z)\,g(z)\,e^{\alpha(f(z) + g(z))}$, we have $A_{1, q}(f(z), g(z)) = \frac{1}{\alpha} W_0(H_A(z))$ near $z = 0$. **Crucial Rigor Law:** Because $H_A$ is holomorphic across zeros of $f$ and $g$ and $W_0(w)$ is holomorphic at $w = 0$, **$r_{\mathrm{zero}}(f)$ and $r_{\mathrm{zero}}(g)$ are NEVER singularities on the principal $W_0$ sheet**! Every interior singularity inside $\mathbb{D}(0, \min(R_f, R_g))$ occurs ONLY at:
     - *(i) a **principal-sheet Lambert-$W$ pinch point** $H_A(z_*) = -e^{-1}$ (with $W(H_A(z)) \to -1$, yielding a square-root branch point $(z - z_*)^{1/2}$ whenever $H'_A(z_*) \neq 0$!), OR*
     - *(ii) a **non-principal zero hit** $f(z_*)g(z_*) = 0$ reached ONLY after analytic continuation has transferred onto a non-principal sheet $W_k$ ($k \neq 0$, where $w = 0$ is a logarithmic branch point!).*
     *Thus, letting $r_{\mathrm{branch}}^{(A)}(f, g; q)$ be the modulus of the nearest accessible pinch (or non-principal zero hit),*
     $$\boxed{\;R\bigl(A_{1, q}(f, g)\bigr) \ge \min\!\Bigl(R_f,\; R_g,\; r_{\mathrm{branch}}^{(A)}(f, g; q)\Bigr)\;} \tag{4.4}$$
     *(with exact equality $R = r_{\mathrm{branch}}^{(A)}$ whenever $r_{\mathrm{branch}}^{(A)} < \min(R_f, R_g)$).*
   - *Strip 2 ($r = 2 + q$):* $M_{1,q}(f, g) = \frac{1}{\alpha} W_0\bigl(\alpha f(z)^{g(z)} e^{\alpha g(z) f(z)}\bigr)$ is again regular at $f(z) = 0$ on the principal sheet when $g \equiv n \in \mathbb{Z}_{\ge 1}$, whereas for non-integer or non-constant $g(x)$, $f(z)^{g(z)}$ creates a genuine branch point at $r_{\mathrm{zero}}(f)$, giving $R(M_{1,q}(f, g)) \ge \min\bigl(R_f, R_g, r_{\mathrm{zero}}(f), r_{\mathrm{branch}}^{(M)}(f, g; q)\bigr)$.

4. **(Explicit Benchmark $A_{1, q}(2 + x, 3 + x)$ — Real-to-Complex Pinch Collision & Discontinuous Branch-Point Annihilation Jump; `[PROVED]` + `[NUMERICAL]`):**
   *For $f(x) = 2 + x$, $g(x) = 3 + x$ ($R_f = R_g = \infty$, $r_{\mathrm{zero}}(f) = 2$, $r_{\mathrm{zero}}(g) = 3$), set $H_A(z) = \alpha(2+z)(3+z)e^{\alpha(5+2z)}$. Along the real segment $[-2, 0]$, $H_A(t) \ge 0 > -e^{-1}$, so **$A_{1, q}(2 + x, 3 + x)$ is analytic at $x = -2$ for every $q \in (0, 1)$** and satisfies $R(q) > 2$ strictly everywhere! On $(-3, -2)$, $H_A$ attains its unique minimum $H_{\min}(\alpha) = -\frac{t}{2\alpha}e^t$ ($t := \sqrt{1 + \alpha^2} - 1$) at $z_{\min}(\alpha) = -\frac{5}{2} + \frac{t}{2\alpha}$, colliding with $-e^{-1}$ at the **exact critical collision rank***
   $$\boxed{\;t_c = 0.498815270234\dots, \qquad \alpha_c = \sqrt{t_c(t_c + 2)} = 1.11644400410\dots, \qquad q_c = \frac{1}{1 + \alpha_c} = 0.472490648495\dots,\;} \tag{4.5}$$
   *with double root $z_c = -\frac{5}{2} + \frac{t_c}{2\alpha_c} = -2.27660533426\dots$ ($H_A(z_c) = -e^{-1}$ and $H'_A(z_c) = 0$):*
   - *For $q \in (0, q_c)$ ($\alpha > \alpha_c$):* the nearest singularity is a **real** square-root pinch $z_*(q) \in (-3, -2)$ ($R(q) = |z_*(q)| > 2$).
   - *For $q \in (q_c, 1)$ ($\alpha < \alpha_c$):* the nearest singularities are a **complex-conjugate pair** of square-root pinches $z_*(q), \overline{z_*(q)}$ ($R(q) = |z_*(q)| > 2$).
   - *At the exact collision rank $q = q_c$:* since $H_A(z) + e^{-1} = \frac{1}{2} H''_A(z_c)(z - z_c)^2 + \cdots$ ($H''_A(z_c) \neq 0$), the two square-root branch points **annihilate each other** ($\sqrt{(z - z_c)^2} = \pm(z - z_c)$ is single-valued and holomorphic at $z_c$!), transferring analytic continuation smoothly across $z_c$ onto the **$W_{-1}$ sheet** until it hits the logarithmic branch point $g(-3) = 0$! Hence $R(q)$ undergoes an **exact discontinuous upward jump**:
     $$\lim_{q \to q_c} R(q) = |z_c| = 2.27660533426\dots \;<\; R(q_c) = 3! \tag{4.6}$$

*Proof.*
(1)–(2) Follow immediately from the closed forms of $A_{-1,q}, M_{-1,q}, A_{0,q}^{(0)}, M_{0,q}^{(0)}$ and the branch points of $w^g = e^{g\ln w}$ at $w = 0$.
(3) The Lambert $W$ Riemann surface has only two finite branch points: $w = -e^{-1}$ (square-root branch point joining $W_0$ and $W_{\pm 1}$) and $w = 0$ (logarithmic branch point on $W_k$ for all $k \neq 0$, while $W_0(w) = \sum_{n=1}^\infty \frac{(-n)^{n-1}}{n!} w^n$ is analytic on $|w| < e^{-1}$). Composing $W_0$ with the holomorphic function $H_A(z)$ on $\mathbb{D}(0, \min(R_f, R_g))$ can therefore develop a singularity ONLY upon hitting $w = -e^{-1}$ with $H'_A(z_*) \neq 0$ (square-root branch point) or hitting $w = 0$ after transitioning to a sheet $W_k$ ($k \neq 0$).
(4) Putting $u := z + \frac{5}{2}$, $H_A(z) = \alpha(u^2 - \frac{1}{4}) e^{2\alpha u}$, so $H'_A(z) = \alpha(2u + 2\alpha(u^2 - \frac{1}{4}))e^{2\alpha u} = 0$ on $(-\frac{1}{2}, \frac{1}{2})$ uniquely at $u_* = \frac{-1 + \sqrt{1+\alpha^2}}{2\alpha} = \frac{t}{2\alpha}$, where $\alpha(u_*^2 - \frac{1}{4}) = -u_*$ gives $H_{\min}(\alpha) = -\frac{t}{2\alpha} e^t$. Since $\frac{t}{2\sqrt{t(t+2)}} e^t$ is strictly increasing on $t > 0$ from $0$ to $+\infty$, $H_{\min}(\alpha) = -e^{-1}$ has the unique root (4.5). At $\alpha = \alpha_c$, $W(H_A(z)) = -1 + \sqrt{2 e (H_A(z) + e^{-1})} + O(H_A + e^{-1}) = -1 + \sqrt{e H''_A(z_c)}(z - z_c) + O((z - z_c)^2)$ is holomorphic at $z_c$ and changes branch from $W_0$ ($w > -1$ for $z > z_c$) to $W_{-1}$ ($w < -1$ for $z < z_c$) across $z_c$; continuing along $(-3, z_c)$ on $W_{-1}$ remains smooth until $H_A(-3) = 0$, which is a logarithmic branch point of $W_{-1}$. $\blacksquare$

#### Verified Pinch Table for $A_{1, q}(2 + x, 3 + x)$ (`[NUMERICAL]`, 45 dps)

From [`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py) Part IV:

| Rank $q$ ($\alpha = \frac{1-q}{q}$) | Pinch type | Exact nearest singularity $z_*$ | Exact radius $R(q)$ | Taylor Darboux / Casorati verification |
|---|---|---|---|---|
| $q = 0.25$ ($\alpha = 3$) | Real pinch | $z_* = -2.00638437823$ | **$2.00638437823 > 2$** | 2nd-order Richardson $R_{\mathrm{ext}} = 2.008164$ (rel $8.9 \times 10^{-4}$) |
| $q = q_c = 0.472490648495$ | **Collision / annihilation** | $z_c = -2.27660533426$ (removable!) $\to z = -3$ on $W_{-1}$ | **Jumps to $3$!** | Trivial monodromy on $\|z\| = 2.95$ ($3.34 \times 10^{-46}$); $W_{-1}$ transfer at $-2.95$ ($0.0$ err) |
| $q = 0.50$ ($\alpha = 1$) | Conjugate pinch pair | $z_* = -2.271007311 \pm 0.155055453i$ | **$2.27629444520 > 2$** | Casorati $R_{\mathrm{cas}} = 2.275406$ (rel $3.9 \times 10^{-4}$) |
| $q = 0.75$ ($\alpha = \frac{1}{3}$) | Conjugate pinch pair | $z_* = -2.210459454 \pm 0.788053457i$ | **$2.34673374020 > 2$** | Casorati $R_{\mathrm{cas}} = 2.346774$ (rel $1.7 \times 10^{-5}$) |

*(Also verified: $s = -1$ Strip-2 non-integer exponent $M_{-1, 0.5}^{\mathrm{BC}}(2+x, \frac{1}{2})$ has exact branch point at $z_* = -3 \implies R = 3$.)*

---

### 4.2 Elliptic 5D $(s, u, r)$ Radius-of-Convergence Law

**Theorem IV.2 (Elliptic 5D analytic closure & critical-pinch radius law; `[PROVED]` + `[NUMERICAL]`).**
*Let $E_\tau$ be a smooth real elliptic curve ($\omega_1 > 0, e_1 > 0$), $q \in (0, 1)$, $c_q := \frac{q}{1 - q}$, and let $f, g \in \mathbb{C}\{x\}$ have radii $R_f, R_g > 0$ with $f(0), g(0) \in (0, 2\omega_1)$. Define the lattice-hit radius $r_\Lambda(h) := \inf\{|z| < R_h : h(z) \in \Lambda\}$ and critical-hit radius $r_{\mathrm{crit}}^{\mathrm{ell}}(h) := \inf\{|z| < R_h : \wp(h(z); \tau)^s = -c_q^{-1}\}$.*

1. **(General elliptic $(s, q; \tau)$):** *For Strip 1 $y(z) = A_{s, q; \tau}^{\mathrm{ell}}(f(z), g(z))$ (and identically for Strip 2 with $g(z)\Phi(f(z))$),*
   $$R\bigl(A_{s, q; \tau}^{\mathrm{ell}}(f, g)\bigr) \ge \min\!\Bigl(R_f,\; R_g,\; r_\Lambda(f),\; r_\Lambda(g),\; r_{\mathrm{crit}}^{\mathrm{ell}}(f),\; r_{\mathrm{crit}}^{\mathrm{ell}}(g),\; r_{\mathrm{branch}}^{\mathrm{ell}}(f, g; s, q, \tau)\Bigr), \tag{4.7}$$
   *where $r_{\mathrm{branch}}^{\mathrm{ell}}$ is the nearest critical-value pinch $\Phi_{s,q;\tau}(f(z)) + \Phi_{s,q;\tau}(g(z)) = \Phi_{s,q;\tau}(u_*)$ ($\wp(u_*)^s = -c_q^{-1}$, where $\Phi'_{s,q;\tau}(u_*) = 0$ produces a branch point of $\Phi_{s,q;\tau}^{-1}$), plus the finite boundary hit $\Phi(f) + \Phi(g) = \Phi(0^+)$ in the compact $s < 0$ phase.*

2. **(Sharp $s = 1$ simplification):** *At $s = 1$, $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u)$ is single-valued meromorphic with poles exclusively on $\Lambda$, so $r_{\mathrm{crit}}^{\mathrm{ell}}(f)$ and $r_{\mathrm{crit}}^{\mathrm{ell}}(g)$ are **NOT** singularities of the forward sum $\Phi(f(z)) + \Phi(g(z))$! Thus at $s = 1$, (4.7) sharpens to*
   $$\boxed{\;R\bigl(A_{1, q; \tau}^{\mathrm{ell}}(f, g)\bigr) \ge \min\!\Bigl(R_f,\; R_g,\; r_\Lambda(f),\; r_\Lambda(g),\; r_{\mathrm{branch}}^{\mathrm{ell}}(f, g; 1, q, \tau)\Bigr),\;} \tag{4.8}$$
   *where $r_{\mathrm{branch}}^{\mathrm{ell}}$ is the nearest pinch hitting $\Phi_{1,q;\tau}^{\mathrm{orig}}(u_*)$ with $\wp(u_*) = -\frac{1 - q}{q}$ (square-root branch point of $\Phi_{1,q;\tau}^{-1}$ whenever $\wp'(u_*) \neq 0$).*

*Proof.* For $s \neq 1$, $\Phi'_{s,q;\tau}(u) = ((1-q) + q\wp(u)^s)^{1/s}$ is analytic away from $\Lambda$ and the critical locus $\wp(u)^s = -c_q^{-1}$, whereas at $s = 1$, $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u)$ is meromorphic everywhere with simple poles solely on $\Lambda$. By the inverse function theorem, $\Phi_{s,q;\tau}^{-1}(w)$ continues analytically away from critical values $\Phi_{s,q;\tau}(u_*)$ ($\Phi'(u_*) = 0 \iff \wp(u_*)^s = -c_q^{-1}$) and finite boundary values $\Phi(0^+)$ ($s < 0$), yielding (4.7)–(4.8). $\blacksquare$

*Numerical verification (`[NUMERICAL]` in `verify_taylor_encoding_5d.py` Part IV):* On the lemniscate curve $\tau = i, \omega_1 = 2$ at $q = 0.5$ ($\wp(u_*) = -1$), since $\wp(i t) = -\wp(t)$ on $g_3 = 0$, the critical point is $u_* = 1.02005759915\,i$ ($\wp(u_*) + 1 < 10^{-42}$). For $A_{1, 0.5; i}^{\mathrm{ell,orig}}(1 + x, 1.5 + x)$ (whose lattice hits lie at $|z| = 1$ and $1.5$), the exact conjugate critical-pinch pair occurs at
$$z_* = -0.3599749623 \pm 0.4585722801\,i, \qquad |z_*| = \mathbf{0.582984141829} < 1,$$
verified by trivial monodromy on $|z| = 0.50$ ($< 10^{-38}$) and Casorati Taylor-coefficient radius estimate $R_{\mathrm{cas}} = \mathbf{0.5832556}$ (relative error $4.66 \times 10^{-4}$, strictly inside the lattice-hit radius $1$!).

---

## Part V — Unified Comparison of All 5D Taylor-Series & Analytic Encodings

| # | 5D Encoding Mechanism | Slice $(s, r)$ | Target Function Class | Exact Inversion / Reconstruction | Exact Convergence / Singularity Barrier |
|---|---|---|---|---|---|
| **1** | **Rational 5D Rank-Profile $r_f(x)$** (Thm. I.1) | $s = 1$, Strip 1 $r = r_f(x)$ | **ALL** $f \in \mathbb{R}[[x]]$ & $\mathbb{C}\{x\}$ ($c_0 > 0$, universal base $(\frac{1}{2}, c_0)$) | **1-line closed quotient** (1.2); $A_{r_f(x)-1}(\frac{1}{2}, c_0) = f(x)$ | Nearest zero of $f$ or Lambert-$W$ denominator pole $D_f(z) = 0$ ($f_\pm$ real on slit plane!) |
| **2** | **Elliptic 5D Rank-Profile $r_f^{\mathrm{ell}}(x)$** (Thm. I.2) | Elliptic $s = 1$, Strip 1 $r = r_f^{\mathrm{ell}}(x)$ | **ALL** $f \in \mathbb{C}\{x\}$ with $c_0 \in (0, 2\omega_1)$ (universal base $(\omega_1, c_0)$ for $\eta_1 > 0$) | **1-line elliptic quotient** (1.5); $A^{\mathrm{ell,orig}}_{r_f^{\mathrm{ell}}(x)-1}(\omega_1, c_0) = f(x)$ | Nearest lattice hit $f(z) \in \Lambda$ or $D^{\mathrm{ell}}(f(z)) = 0$ |
| **3** | **Construction A $\Psi^{(m)}_{1,q}(y)$ Series** (Thm. II.1) | $s = 1$, fixed $q \in (0, 1)$ | **Entire functions of exponential type $\tau < \frac{1-q}{q}$** ($f(0) = 0$; rank-tunable for any $\tau < \infty$!) | $\beta_m(q) = (\mathcal{D}_q^m f)'(-\rho)$ / Borel integral (2.7) | **Two-Tier Wall (`[NULL]`):** inner $\beta_m$ needs $R_f > \frac{q}{1-q}$; outer sum **diverges for ALL non-entire germs** and all $\tau > \frac{1-q}{q}$ |
| **4** | **Laplace–Borel $s = -1$ Rank Mixtures** (Thm. III.1) | $s = -1$, $q = \lambda/d$ ($d \to \infty$) | **All exponential-type entire functions** (complex $\Gamma$); **all completely monotone functions** ($\nu \ge 0$) | Pólya–Borel contour transform / Bernstein–Widder measure $\nu \ge 0$ | Exact $O(1/d)$ convergence; positive cone $=$ Stieltjes Hankel PSD (3.3) |
| **5** | **Weierstrass–Hadamard Infinite $A_{-1,q}^{\mathrm{zero}}$-Folds** (Thm. III.2) | $s = -1$, Strip 1 (any $q \in \mathbb{C}^\times$) | **All finite-order entire functions** (Genus $0, 1, 2, \dots$, incl. Weierstrass $\sigma(u; \tau)$!) | Associative product homomorphism (3.5) with genus-$p$ summands $u_{q,p}$ | Requires zero factorization $\{r_k\}$ with $\sum |r_k|^{-(p+1)} < \infty$ |
| **6** | **Infinite Shift Operator $Q_f$ / Toeplitz-Adjoint** (Prop. III.3) | $s = -1$, Strip 2 ($b = -1$) | **ALL** $f \in \mathbb{C}[[x]]$ (formal); **ALL** $f \in \mathbb{C}\{x\}$ on $|x| < r < R_f$ (bounded on $\ell^2$) | Exact $[M_{-1, Q_f}^{\mathrm{zero}}(A_f(x), -1)]_{0,1} = f(x)$, $[Q_f, A_f] = 0$ | Zero restriction on $f \in \mathbb{C}\{x\}$ after $r$-rescaling ($r < R_f$) |

---

## Open Problems (`[OPEN]`)

1. **Borel–Padé Resummation of Divergent $\Psi^{(m)}_{1,q}$-Series for Non-Entire Functions (`[OPEN]`):** Theorem II.1(4b) proved that for $f(y) = \frac{y}{1 - y/R}$ with $R > \rho(q)$, every coefficient $\beta_m(q)$ converges absolutely yet $\sum \beta_m(q)\Psi^{(m)}_{1,q}(y)$ diverges factorially at every $y \neq 0$. Is the formal series $\sum_{m=0}^\infty \beta_m(q)\Psi^{(m)}_{1,q}(y)$ **Borel-summable** (or Mittag-Leffler summable) back to $f(y)$ on $|y| < R$ via the exact remainder representation $R_M(y) = J_q^M[\mathcal{D}_q^M f](y)$?
2. **Complete Characterization of Branch-Point Annihilation Loci in Construction A (`[OPEN]`):** Theorem IV.1(4) discovered an exact rank $q_c = 0.472490648495\dots$ where the two conjugate Lambert-$W$ pinch points of $A_{1, q}(2 + x, 3 + x)$ collide and annihilate, causing the convergence radius $R(q)$ to jump discontinuously from $2.2766\dots$ to $3$. For general polynomial pairs $(P(x), Q(x))$, characterize the real codimension-1 locus of pairs $(P, Q, q)$ admitting branch-point annihilation $H_A(z_c) = -e^{-1}, H'_A(z_c) = 0$ and classify the resulting discontinuous radius jumps!
3. **Elliptic $\Psi^{(m),\mathrm{ell}}_{1, q; \tau}$-Basis Convergence Theory (`[OPEN]`):** Extend the Two-Tier Convergence Law (Theorem II.1) to the elliptic higher potential tower $\Psi^{(m),\mathrm{ell}}_{1, q; \tau}(u)$ of [`iterative_calculus_6d.md`](file:///D:/Math/operator_theory/theorems/iterative_calculus_6d.md) Thm. I.3, where the critical pole $y_* = -\rho(q)$ is replaced by the elliptic critical point $\wp(u_*) = -\frac{1 - q}{q}$.

---

## Verification Certificate ([`verify_taylor_encoding_5d.py`](file:///D:/Math/operator_theory/scratch/verify_taylor_encoding_5d.py))

Single batched execution (`OMP_NUM_THREADS=4`, `python -u`, **runtime $12.78\,\mathrm{s}$**, exit code `0`, `mpmath` 45 dps + exact `SymPy`):
- **Part I:** Universal rational base $(\frac{1}{2}, c_0)$ and elliptic base $(\omega_1, c_0)$ ($\tau = i, \omega_1 = 2$) verified to $\le 1.75 \times 10^{-46}$ across $e^x$, $2 + \sin x$, $(1 - x/2)^{-1}$, $\Gamma(1 + x)$; exact Lambert-$W$ pole radii matched against degree-40 jet Taylor ratios to $6.4 \times 10^{-10}$–$3.2 \times 10^{-9}$ ($1.23079157$, $1.99137138$, $1.41587740$, $0.73608122$).
- **Part II:** Exact `SymPy` equality $B_{e^{\lambda y}-1}(z) = \lambda(1 - \frac{\lambda z}{1-q})^{q/z - 1} \equiv (\mathcal{D}_q^m f_\lambda)'(-\rho)$ for $m = 0, \dots, 5$; asymptotic $\Psi^{(50)} / (q^{50} y e^{\alpha y})$ verified to $1.22 \times 10^{-14}$ and global bound $|\Psi^{(m)}| \le q^m |y| e^{\alpha|y|}$ verified for $m = 0, \dots, 50$; subcritical convergence of $e^y - 1$ ($8.41 \times 10^{-45}$) and $\sin y$ ($5.96 \times 10^{-44}$) at $q = 0.3$; exact boundary trichotomy at $q = 0.5$ ($\lambda = +\alpha, -\alpha, \pm i\alpha$); supercritical divergence at $q = 0.6$; non-entire geometric series $y/(1 - y/2)$ at $q = 0.25$ ($R = 2 > \rho = \frac{1}{3}$) confirming inner convergence ($1.75 \times 10^{-46}$, Stirling $= \mathcal{D}_q^m$ to $10^{-25}$) alongside outer factorial blowup ($1.31 \times 10^9$ at $m = 40$).
- **Part III:** Laplace–Borel $d = 10, 20, 40, 80$ convergence matching exact $O(1/d)$ constants to $0.3\%$–$0.4\%$ for $e^x$, $\cos x$, $(1 + x)^{-1}$; Weierstrass infinite $A_{-1,q}^{\mathrm{zero}}$-folds verified across Genus 0 ($\frac{\sin(\pi x)}{\pi x}, \cos(\pi x), \frac{\sinh(\pi x)}{\pi x}, J_0(x)$), Genus 1 ($\frac{1}{\Gamma(1+x)}$), and Genus 2 Weierstrass $\sigma(0.75; i)$ (2D lattice $3.21 \times 10^{-7}$, Jacobi $q_\tau$-fold $5.25 \times 10^{-46}$, Euler–Maclaurin `0.0`); infinite shift operator $Q_f$ verified exact $[Q_f, A_f] = 0$, $8 \times 8$ matrix to $10^{-43}$, $N = 60$ Neumann error $7.01 \times 10^{-46}$ ($e^x$) and `0.0` ($(1 - x/2)^{-1}$).
- **Part IV:** Exact Lambert-$W$ pinch radii of $A_{1, q}(2 + x, 3 + x)$ verified at $q = 0.25$ (real $2.006384$, Richardson rel $8.9 \times 10^{-4}$), $q = 0.50$ (conjugate $2.276294$, Casorati rel $3.9 \times 10^{-4}$), $q = 0.75$ (conjugate $2.346734$, Casorati rel $1.7 \times 10^{-5}$); exact collision & branch-point annihilation at $q_c = 0.472490648495$ verified by trivial monodromy on $|z| = 2.95$ ($3.34 \times 10^{-46}$) and smooth $W_{-1}$ transfer at $x = -2.95$ (`0.0`); principal-sheet regularity at $f(-2) = 0$ and $s = -1$ Strip-2 branch point $z_* = -3$ verified; elliptic $s = 1$ Strip-1 pinch $z_* = -0.359975 \pm 0.458572i$ ($|z_*| = 0.582984$, Casorati $0.583256$, rel $4.7 \times 10^{-4}$) verified on $\tau = i, \omega_1 = 2$.
