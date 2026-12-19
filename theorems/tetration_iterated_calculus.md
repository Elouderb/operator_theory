# Iterated Calculus of Tetration: Derivatives, Antiderivatives, Fractional Integrals, and Transcendence

> *Companion to:* `theorems/tetration_derivatives.md` (Part A), `theorems/tower_integrals.md` (§§1–3), `theorems/iterated_sophomores_dream.md` (§§1–3), and `theorems/Wn_transcendence.md` (§4, Cor. 4.2, Cor. 4.4).
> *Verification script:* `scratch/verify_tetration_calculus.py` (SymPy symbolic checks + mpmath 28–110 dps + NumPy warm-up; all checks passing).
> *Status legend:* `[PROVED]` = complete, self-contained proof in this file (or cited theorem proved in a companion file of this repository); `[NUMERICAL]` = high-precision verified computation in `scratch/verify_tetration_calculus.py`; `[CITED]` = verified theorem from the literature read at source; `[CITED-unverified]` = classical attribution from secondary sources (never load-bearing); `[OPEN]` = open mathematical problem.

---

## 0. Executive Summary and Master Verdict Table

This file develops the complete theory of **iterated derivatives $\frac{d^m}{dx^m}$**, **iterated antiderivatives $I^m$** (and **fractional integrals $I^\alpha$**), **asymptotic/singular structures**, and **differential-field transcendence** for all four canonical tetration functions:

1. **$f(x) = e \uparrow\uparrow x$** (Kneser real-analytic tetration base $e$, alongside regular tetration $a \uparrow\uparrow x$ for $1 < a < e^{1/e}$),
2. **$t_2(x) = x \uparrow\uparrow 2 = x^x$**,
3. **$t_3(x) = x \uparrow\uparrow 3 = x^{x^x}$** (with general-height extensions $t_n(x) = x\uparrow\uparrow n$),
4. **$h(x) = x \uparrow\uparrow \infty = \frac{W_0(-\ln x)}{-\ln x} = e^{-W_0(-\ln x)}$** on $[e^{-e}, e^{1/e}]$.

| Function | Iterated Derivatives $\frac{d^m}{dx^m}$ | Iterated Antiderivatives $I^m$ | Membership in $\mathcal{E}$, $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$, $\mathcal{H}_{\mathrm{Liouv}}$ | Status |
|---|---|---|---|---|
| **$e \uparrow\uparrow x$** (Kneser) | Bell-polynomial shift $f^{(m)}(x+1) = f(x+1) B_m(f'(x),\dots,f^{(m)}(x))$; Julia flow $(V_e\frac{d}{dy})^m(y)\big|_{y=f(x)}$; pure pole $(-1)^{m-1}(m-1)!(x+2)^{-m}$ at $x \to -2^+$ (Thms. 1.1–1.3). | $\operatorname{slog}_e$ Cauchy formula $I_0^m[f](x) = \frac{1}{(m-1)!}\int_1^{f(x)}(x-\operatorname{slog}_e y)^{m-1}\frac{y\,dy}{V_e(y)}$; exact $C^{m-1}\setminus C^m$ branch $\frac{(x+2)^m}{m!}\ln(x+2)$ at $-2^+$ (Thm. 1.5). | Neither $f$, nor any $f^{(m)}$, nor any $I^m[f]$ ($m \ge 1$) lies in any real Liouvillian Hardy field $\mathcal{H}_{\mathrm{Liouv}} \supset \mathcal{H}_{\mathrm{elem}}$ (Thm. 1.6). | `[PROVED]` / `[NUMERICAL]` (15 dps) |
| **$a \uparrow\uparrow x$** ($1 < a < e^{1/e}$) | Exact Koenigs/Schröder series $(\ln\lambda)^m\sum_{k\ge 1} c_k k^m u_0^k \lambda^{kx}$ (Thm. 1.4). | Exact integer $I_0^m$, Riemann–Liouville $I_0^\alpha$ (Mittag-Leffler $E_{1,\alpha+1}$), and Weyl excess $W_+^\alpha$ series (Thm. 1.4). | $a\uparrow\uparrow x$ itself is non-elementary (`third_superroot_transcendence.md`); $\int (a\uparrow\uparrow x)\,dx$ over Koenigs field is `[OPEN]`. | `[PROVED]` / `[NUMERICAL]` (50 dps) |
| **$x^x$** ($x\uparrow\uparrow 2$) | Complete Bell form $x^x B_m(\ln x+1, x^{-1}, \dots, (-1)^m(m-2)! x^{-(m-1)})$; values at $1$: $1, 1, 2, 3, 8, 10, 54, -42, \dots$ (Prop. 2.1). | Purely rational series for $I^m[x^x](1)$ and polynomial-in-$\ln b$ series for $I^m[x^x](b)$ (Thm. 2.4). | $(x^x)^{(m)} \in \mathcal{E}$ for all $m \ge 0$; $I^m[x^x] \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for every $m \ge 1$ (Thm. 2.5). | `[PROVED]` / `[NUMERICAL]` (46 dps) |
| **$x^{x^x}$** ($x\uparrow\uparrow 3$) | $t_3^{(m)} = t_3 P_{3,m}(t_2, \ln x, 1/x)$ with $\deg_\ell = 2m$, $\deg_{t_2} = m$, and **new exact $1/x$-degree** $\deg_u P_{3,m} = m$ with $[u^m] P_{3,m} = (t_2)_m$ (Thm. 2.2); values at $1$: $1, 1, 2, 9, 32, 180, \dots$. | Purely rational Stirling double series for $I^m[x^{x^x}](1)$ and general-$b$ series for $I^m[x^{x^x}](b)$ (Thm. 2.4). | $(x\uparrow\uparrow n)^{(m)} \in \mathcal{E}$ for all $m \ge 0$; $I^m[x\uparrow\uparrow n] \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for every $n \ge 2, m \ge 1$ (Thm. 2.5). | `[PROVED]` / `[NUMERICAL]` (46 dps) |
| **$x \uparrow\uparrow \infty$** ($e^{-W_0(-\ln x)}$) | Euler derivatives $\theta^m h = \frac{h^{m+1}}{(1+W)^{2m-1}}\widetilde{Q}_m(W)$ ($\widetilde{Q}_m(0) = (m+1)^{m-1}$); ordinary derivatives $h^{(m)} = \frac{h^2}{x^m(1+W)^{2m-1}} R_m(W, h)$ via Stirling $s(m,k)$; $h^{(m)}(1) = \sum_{k=1}^m s(m,k)(k+1)^{k-1} = t_n^{(m)}(1)$ ($n \ge m$); sharp blowup $c_m(e^{1/e}-x)^{-(2m-1)/2}$ (Thms. 3.1–3.3). | Exact $W$-substitution $\int_{x_0}^x h\,dt = \int_w^{w_0}(1+u)e^{-ue^u}\,du$, Cauchy formula for $I^m[h]$, super-exponential $n$-series & rational $c_m$-series on $[e^{-e}, 1]$, $[1, e^{1/e}]$, $[e^{-e}, e^{1/e}]$ (Thms. 3.4, 3.6). | $h, h^{(m)} \in \mathcal{E}(W_1)$ for all $m \ge 0$, **yet** $I^m[h] \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for **every** $m \ge 1$ (Thm. 3.5). | `[PROVED]` / `[NUMERICAL]` (47 dps) |

**Standing notation for iterated and fractional integrals.** For a locally integrable function $\varphi$ on an interval containing $x_0$ and $x$, the $m$-fold iterated antiderivative ($m \in \mathbb{Z}_{\ge 1}$) and Riemann–Liouville fractional integral ($\alpha > 0$) anchored at $x_0$ are
$$I_{x_0}^m[\varphi](x) := \frac{1}{(m-1)!}\int_{x_0}^x (x - t)^{m-1}\,\varphi(t)\,dt, \qquad I_{x_0}^\alpha[\varphi](x) := \frac{1}{\Gamma(\alpha)}\int_{x_0}^x (x - t)^{\alpha - 1}\,\varphi(t)\,dt,$$
with $I^m[\varphi] := I_0^m[\varphi]$ when $x_0 = 0$. When stating non-membership in differential fields (Theorems 1.6, 2.5, 3.5), "$I^m[\varphi]$" denotes **any** $m$-fold antiderivative germ $y$ satisfying $y^{(m)} = \varphi$ (with arbitrary integration constants). Complete exponential Bell polynomials are denoted $B_m(z_1, \dots, z_m)$ ($B_0 = 1$, $\exp(\sum_{r \ge 1} z_r u^r/r!) = \sum_{m \ge 0} B_m(z_1,\dots,z_m) u^m/m!$).

---

## Part 1: $f(x) = e \uparrow\uparrow x$ (Kneser Tetration Base $e$) and Regular Tetration $a \uparrow\uparrow x$

### 1.1 Axiomatic Kneser setting, first derivative, and Julia vector field

By Kneser's construction (H. Kneser, *J. Reine Angew. Math.* **187** (1950), 56–67) and the uniqueness theorem of Paulsen–Cowgill (*Adv. Comput. Math.* **43** (2017), 1261–1282) `[CITED-unverified]`, there exists a unique holomorphic function $f : \mathbb{C} \setminus (-\infty, -2] \to \mathbb{C}$ satisfying:
- **(K1)** $f(0) = 1$ and $f(z + 1) = e^{f(z)}$ for all $z \in \mathbb{C} \setminus (-\infty, -2]$;
- **(K2)** $f(\bar z) = \overline{f(z)}$ (so $f$ is real-analytic on $(-2, \infty)$) and $f'(x) > 0$ strictly for all $x \in (-2, \infty)$;
- **(K3)** $\lim_{\operatorname{Im} z \to \pm\infty} f(z) = L_\pm$ uniformly on vertical strips, where
  $$L_+ := \overline{-W_0(-1)} = -W_{-1}(-1) \approx 0.3181315052047641 + 1.3372357014306894\,i, \qquad L_- := \overline{L_+}$$
  are the primary complex-conjugate fixed points of $e^z = z$ (note that $|L_\pm| \approx 1.374557 > 1$ and $|\operatorname{Im} L_\pm| < \pi$, so the principal logarithm satisfies $\operatorname{Log}(L_\pm) = L_\pm$ identically).

*Remark on normalization and singularity location.* Under the standard tetration normalization **(K1)** with $f(0) = 1$, we have $f(1) = e$, $f(2) = e^e$, and stepping backward via $f(x) = \ln f(x+1)$ gives **$f(-1) = \ln f(0) = 0$** (a completely regular analytic point!) and **$\lim_{x \to -2^+} f(x) = \ln(0^+) = -\infty$**. Some authors use the 1-unit shifted normalization $\tilde{f}(x) := f(x - 1)$ (so $\tilde{f}(0) = 0$, $\tilde{f}(1) = 1$, $\tilde{f}(2) = e$), which shifts the logarithmic singularity from $x = -2^+$ to $x = -1^+$. All local theorems below are proved for the standard normalization $f(0) = 1$ (singularity at $x = -2^+$), with the immediate 1-unit translation to $\tilde{f}$ at $x = -1^+$ recorded explicitly. Every proof in §§1.1–1.5 uses **only** (K1)–(K2) (not the construction of $f$) and is therefore unconditionally `[PROVED]` for any real-analytic solution of (K1)–(K2).

**Theorem 1.1 (First derivative, Julia product formula, and Kneser Julia vector field) `[PROVED]`.** *Let $f : (-2, \infty) \to \mathbb{R}$ be any $C^1$ strictly increasing solution of $f(x + 1) = e^{f(x)}$ with $f(0) = 1$ (in particular Kneser's $e\uparrow\uparrow x$), and let $\operatorname{slog}_e := f^{-1} : \mathbb{R} \to (-2, \infty)$ be its inverse (super-logarithm base $e$).*
1. *(Shift recursion and product formula)* For every $x > -2$ and every integer $n \ge 0$,
   $$\boxed{\;f'(x + 1) = f(x + 1)\,f'(x),\qquad f'(n + \xi) = f'(\xi)\prod_{k=1}^n \bigl(e\uparrow\uparrow(k + \xi)\bigr)\quad (\xi > -2).\;} \tag{1.1}$$
   In particular, $f'(-1) = f'(0)$ and $f'(x) = f'(x+1)/f(x+1)$ for all $x \in (-2, -1)$.
2. *(Kneser Julia vector field)* Define $V_e : \mathbb{R} \to (0, \infty)$ by
   $$V_e(y) := f'\bigl(\operatorname{slog}_e(y)\bigr) = \frac{1}{\operatorname{slog}_e'(y)}. \tag{1.2}$$
   Then $f$ is the autonomous flow $f'(x) = V_e(f(x))$ on $(-2, \infty)$, and $V_e$ satisfies the **Julia functional equation**
   $$\boxed{\;V_e(e^y) = e^y\,V_e(y)\qquad (\forall y \in \mathbb{R}),\;} \tag{1.3}$$
   with $V_e(0) = V_e(1) = f'(0)$ and exponential asymptotic $V_e(y) = e^{-y} V_e(e^y) = f'(0)\,e^{-y} + V_e'(0) + O(e^y)$ as $y \to -\infty$.

*Proof.* (1) Differentiating $f(x + 1) = e^{f(x)}$ yields $f'(x+1) = e^{f(x)} f'(x) = f(x+1) f'(x)$. Inducting on $n \ge 0$ gives $f'(n + \xi) = f'(\xi)\prod_{k=1}^n f(k + \xi)$. Setting $x = -1$ gives $f'(0) = f(0) f'(-1) = f'(-1)$, and for $x \in (-2, -1)$ we have $f(x+1) > 0$, allowing division.

(2) Since $f$ is strictly increasing with $f(-2^+) = -\infty$ and $f(+\infty) = +\infty$, $\operatorname{slog}_e = f^{-1} : \mathbb{R} \to (-2, \infty)$ is $C^1$ (real-analytic whenever $f$ is) with $\operatorname{slog}_e(e^y) = \operatorname{slog}_e(y) + 1$ and $\operatorname{slog}_e'(y) = 1/f'(\operatorname{slog}_e(y)) = 1/V_e(y) > 0$. Setting $x = \operatorname{slog}_e(y)$ in (1.1) gives $V_e(e^y) = f'(x + 1) = f(x+1) f'(x) = e^y V_e(y)$. Finally, $V_e(0) = f'(-1) = f'(0) = V_e(1)$, and rewriting (1.3) as $V_e(y) = e^{-y} V_e(e^y)$ and expanding $V_e$ at $0$ as $e^y \to 0^+$ ($y \to -\infty$) yields $V_e(y) = f'(0) e^{-y} + V_e'(0) + O(e^y)$. $\blacksquare$

---

### 1.2 Exact Laurent singularity decomposition at $x \to -2^+$ (and $x \to -1^+$ for $\tilde{f}$)

**Theorem 1.2 (Pure-pole Laurent structure of $f^{(m)}$ at the logarithmic singularity) `[PROVED]`.** *Assume $f$ satisfies (K1)–(K2), and set $\varepsilon := x + 2 > 0$. There exists $r_0 > 0$ such that on $(0, r_0)$,*
$$f(-2 + \varepsilon) = \ln\bigl(f'(0)\,\varepsilon\bigr) + g(\varepsilon), \qquad g(\varepsilon) := \ln\!\left(\frac{f(-1 + \varepsilon)}{f'(0)\,\varepsilon}\right) = \sum_{k=1}^\infty \beta_k \varepsilon^k, \tag{1.4}$$
*where $g$ is real-analytic on $(-r_0, r_0)$ with $g(0) = 0$ and leading coefficient $\beta_1 = \frac{f''(-1)}{2 f'(0)} = \frac{f''(0) - f'(0)^2}{2 f'(0)}$. Consequently, for **every** integer $m \ge 1$,*
$$\boxed{\;f^{(m)}(x) = \frac{(-1)^{m-1}(m - 1)!}{(x + 2)^m} + g^{(m)}(x + 2)\qquad \bigl(x \in (-2, -2 + r_0)\bigr),\;} \tag{1.5}$$
*so $f^{(m)}$ is meromorphic at $x = -2$ with a **pure pole of order $m$ and zero lower-order Laurent terms** (residue $1$ for $m = 1$, residue $0$ for all $m \ge 2$). Under the shifted normalization $\tilde{f}(x) := f(x - 1)$ ($\tilde{f}(0) = 0$, $\tilde{f}(1) = 1$), replacing $x + 2$ by $x + 1$ yields the exact expansion at $x \to -1^+$:*
$$\tilde{f}(x) = \ln\bigl(\tilde{f}'(0)(x + 1)\bigr) + g(x + 1), \qquad \tilde{f}^{(m)}(x) = \frac{(-1)^{m-1}(m-1)!}{(x + 1)^m} + g^{(m)}(x + 1). \tag{1.5$'$}$$

*Proof.* Since $f$ is real-analytic at $-1$ with $f(-1) = 0$ and $f'(-1) = f'(0) > 0$, the quotient $q(\varepsilon) := f(-1 + \varepsilon)/(f'(0)\varepsilon) = 1 + \frac{f''(-1)}{2 f'(0)}\varepsilon + O(\varepsilon^2)$ is real-analytic near $0$ with $q(0) = 1$. Hence there is $r_0 > 0$ such that $q(\varepsilon) > 0$ on $(-r_0, r_0)$ and $g(\varepsilon) := \ln q(\varepsilon)$ is real-analytic on $(-r_0, r_0)$ with $g(0) = 0$ and $g'(0) = q'(0) = \frac{f''(-1)}{2 f'(0)}$. Differentiating (1.1) at $x = -1$ gives $f''(0) = f(0)(f'(-1)^2 + f''(-1)) = f'(0)^2 + f''(-1)$, so $\beta_1 = (f''(0) - f'(0)^2)/(2 f'(0))$. For $\varepsilon \in (0, r_0)$, $f(-2 + \varepsilon) = \ln f(-1 + \varepsilon) = \ln(f'(0)\varepsilon) + g(\varepsilon)$, proving (1.4). Differentiating (1.4) $m$ times with respect to $\varepsilon$ yields $\frac{d^m}{d\varepsilon^m}\ln\varepsilon = (-1)^{m-1}(m-1)!\varepsilon^{-m}$, giving (1.5). Replacing $x$ by $x - 1$ (noting $\tilde{f}'(0) = f'(-1) = f'(0)$) gives (1.5$'$). $\blacksquare$

---

### 1.3 Iterated derivatives $f^{(m)}(x)$: Bell-polynomial shift and Julia-flow operator

**Theorem 1.3 (Iterated derivatives of $e\uparrow\uparrow x$) `[PROVED]`.** *For every $C^\infty$ strictly increasing solution $f$ of (K1)–(K2) and every integer $m \ge 1$:*
1. *(Faà di Bruno / Bell-polynomial shift recursion)* For all $x > -2$,
   $$\boxed{\;f^{(m)}(x + 1) = f(x + 1)\,B_m\!\bigl(f'(x), f''(x), \dots, f^{(m)}(x)\bigr).\;} \tag{1.6}$$
   Explicitly for $m = 1, 2, 3, 4$:
   $$\begin{aligned}
   f'(x + 1) &= f(x + 1)\,f'(x), \\
   f''(x + 1) &= f(x + 1)\bigl(f''(x) + f'(x)^2\bigr), \\
   f'''(x + 1) &= f(x + 1)\bigl(f'''(x) + 3 f''(x) f'(x) + f'(x)^3\bigr), \\
   f^{(4)}(x + 1) &= f(x + 1)\bigl(f^{(4)}(x) + 4 f'''(x) f'(x) + 3 f''(x)^2 + 6 f''(x) f'(x)^2 + f'(x)^4\bigr).
   \end{aligned} \tag{1.7}$$
2. *(Autonomous Julia-flow formula)* In terms of the Kneser Julia vector field $V_e(y) = f'(\operatorname{slog}_e(y))$,
   $$\boxed{\;f^{(m)}(x) = \left.\left(V_e(y)\frac{d}{dy}\right)^m(y)\right|_{y = f(x)} = \left[\left(V_e\frac{d}{dy}\right)^{m-1} V_e\right]\bigl(f(x)\bigr).\;} \tag{1.8}$$
   Explicitly: $f' = V_e \circ f$, $f'' = (V_e V_e') \circ f$, $f''' = \bigl(V_e(V_e'^2 + V_e V_e'')\bigr) \circ f$, and $f^{(4)} = \bigl(V_e(V_e'^3 + 4 V_e V_e' V_e'' + V_e^2 V_e''')\bigr) \circ f$.

*Proof.* (1) Write $f(x + 1) = e^{f(x)}$ and apply Faà di Bruno's formula in exponential form: for $y = e^u$, $y^{(m)} = y\,B_m(u', u'', \dots, u^{(m)})$, proved by induction via $B_{m+1}(z_1,\dots,z_{m+1}) = \sum_{k=0}^m \binom{m}{k} B_{m-k}(z_1,\dots,z_{m-k}) z_{k+1}$ (identical to `tetration_derivatives.md` Prop. A.2). Reading off $B_1, B_2, B_3, B_4$ yields (1.7).

(2) By Theorem 1.1(2), $f'(x) = V_e(f(x)) = (V_e \frac{d}{dy})(y)\big|_{y=f(x)}$, proving $m = 1$. If $f^{(m)}(x) = \phi_m(f(x))$ with $\phi_m = (V_e\frac{d}{dy})^m(y)$, differentiating by the chain rule gives $f^{(m+1)}(x) = \phi_m'(f(x)) f'(x) = (V_e \phi_m')(f(x)) = ((V_e\frac{d}{dy})^{m+1}(y))\big|_{y=f(x)}$. $\blacksquare$

---

### 1.4 Schröder/Koenigs derivative and fractional-integral series: regular bases vs. Kneser base $e$

**Theorem 1.4 (Exact iterated derivatives and fractional integrals for regular bases $1 < a < e^{1/e}$) `[PROVED]`.** *Fix $a \in (1, e^{1/e})$, and let $L = \frac{W_0(-\ln a)}{-\ln a} \in (1, e)$ be the attracting fixed point of $y \mapsto a^y$, $\lambda = L\ln a = -W_0(-\ln a) \in (0, 1)$, $\psi$ the Koenigs function ($\psi(L) = 0$, $\psi'(L) = 1$, $\psi(a^y) = \lambda \psi(y)$), $u_0 := \psi(1) < 0$, and $\varphi(u) := \psi^{-1}(u) = L + \sum_{k=1}^\infty c_k u^k$ ($c_1 = 1$) with convergence radius $R > 0$ (`tower_integrals.md` §3.2). Assume $|u_0| \lambda^{x_0} < R$ (in particular $x_0 = 0$ whenever $|u_0| < R$, or any sufficiently large $x_0$). Then for every $x \ge x_0$:*
1. *(Iterated derivatives, all $m \ge 1$)*
   $$\boxed{\;\frac{d^m}{dx^m}(a \uparrow\uparrow x) = (\ln\lambda)^m \sum_{k=1}^\infty c_k\,k^m\,u_0^k\,\lambda^{kx}.\;} \tag{1.9}$$
2. *(Integer iterated antiderivatives from $x_0$, all $m \ge 1$)*
   $$\boxed{\;I_{x_0}^m[a\uparrow\uparrow\cdot](x) = L\,\frac{(x - x_0)^m}{m!} + \sum_{k=1}^\infty c_k\,u_0^k\left[\frac{\lambda^{kx}}{(k\ln\lambda)^m} - \lambda^{kx_0}\sum_{j=0}^{m-1} \frac{(x - x_0)^j}{j!\,(k\ln\lambda)^{m-j}}\right].\;} \tag{1.10}$$
3. *(Riemann–Liouville fractional integral, all $\alpha > 0$)* With the entire two-parameter Mittag-Leffler function $E_{1,\alpha+1}(z) := \sum_{n=0}^\infty \frac{z^n}{\Gamma(n + \alpha + 1)}$,
   $$\boxed{\;I_{x_0}^\alpha[a\uparrow\uparrow\cdot](x) = L\,\frac{(x - x_0)^\alpha}{\Gamma(\alpha + 1)} + (x - x_0)^\alpha \sum_{k=1}^\infty c_k\,u_0^k\,\lambda^{kx_0}\,E_{1,\alpha+1}\!\bigl(k(x - x_0)\ln\lambda\bigr),\;} \tag{1.11}$$
   *converging absolutely and uniformly on every compact $[x_0, X]$.*
4. *(Weyl fractional integral of the excess, all $\operatorname{Re}\alpha > 0$)*
   $$\boxed{\;W_+^\alpha[a\uparrow\uparrow\cdot - L](x) := \frac{1}{\Gamma(\alpha)}\int_x^\infty (t - x)^{\alpha - 1}\bigl(a\uparrow\uparrow t - L\bigr)\,dt = \sum_{k=1}^\infty \frac{c_k\,u_0^k}{\bigl(k|\ln\lambda|\bigr)^\alpha}\,\lambda^{kx}.\;} \tag{1.12}$$

*Proof.* On $\{z \in \mathbb{C} : |u_0|\lambda^{\operatorname{Re} z} < R\}$, $a\uparrow\uparrow z = L + \sum_{k=1}^\infty c_k u_0^k \lambda^{kz}$ converges absolutely and uniformly on compact subsets; differentiating $m$ times term-by-term yields (1.9). For (1.11), put $s := x - x_0 \ge 0$ and $\mu := k\ln\lambda < 0$. By Beta-function evaluation of the Taylor series of $e^{\mu t}$,
$$\frac{1}{\Gamma(\alpha)}\int_{x_0}^x (x - t)^{\alpha - 1} e^{\mu t}\,dt = e^{\mu x_0} \frac{1}{\Gamma(\alpha)}\int_0^s (s - \tau)^{\alpha - 1} \sum_{n=0}^\infty \frac{\mu^n \tau^n}{n!}\,d\tau = e^{\mu x_0}\,s^\alpha \sum_{n=0}^\infty \frac{(\mu s)^n}{\Gamma(n + \alpha + 1)} = \lambda^{kx_0}\,s^\alpha E_{1,\alpha+1}(\mu s).$$
Because $\mu < 0$ implies $0 < e^{\mu\tau} \le 1$ on $[0, s]$, we have the uniform bound $0 < E_{1,\alpha+1}(\mu s) \le 1/\Gamma(\alpha + 1)$, so $\sum_{k=1}^\infty |c_k|\,|u_0|^k \lambda^{kx_0} E_{1,\alpha+1}(ks\ln\lambda) \le \frac{1}{\Gamma(\alpha+1)}\sum_{k=1}^\infty |c_k|(|u_0|\lambda^{x_0})^k < \infty$, justifying Fubini–Tonelli term-by-term integration and giving (1.11). Specializing (1.11) to integer $\alpha = m$ uses $z^m E_{1,m+1}(z) = e^z - \sum_{j=0}^{m-1} z^j/j!$, giving (1.10). For (1.12), $\frac{1}{\Gamma(\alpha)}\int_x^\infty (t - x)^{\alpha - 1} e^{-k|\ln\lambda| t}\,dt = e^{-k|\ln\lambda| x}/(k|\ln\lambda|)^\alpha$, and $\sum_{k=1}^\infty |c_k|(|u_0|\lambda^x)^k (k|\ln\lambda|)^{-\operatorname{Re}\alpha} < \infty$ justifies term-by-term integration by Tonelli–Fubini. $\blacksquare$

**Remark 1.4a (Base $e$ via complex-conjugate fixed points $L_\pm$ and Kneser's gluing / Cauchy integral).** For base $a = e > e^{1/e}$, $y \mapsto e^y$ has no real fixed point; its primary fixed points are the complex-conjugate repelling pair $L_\pm \approx 0.31813 \pm 1.33724\,i$ ($|L_\pm| > 1$, $\operatorname{Log}(L_\pm) = L_\pm$). The local inverse Schröder series $\varphi_+(u) = L_+ + \sum_{k=1}^\infty c_k^{(+)} u^k$ solving $\varphi_+(L_+ u) = \exp(\varphi_+(u))$ is **entire** in $u$ (since $|L_+| > 1$ allows analytic continuation $\varphi_+(u) = \exp(\varphi_+(u/L_+))$ to all of $\mathbb{C}$), and $\chi_+(z) := \varphi_+(e^{L_+ z})$ satisfies $\chi_+(z+1) = e^{\chi_+(z)}$ with $\chi_+(z) \to L_+$ as $\operatorname{Im} z \to +\infty$ (since $\operatorname{Im} L_+ > 0 \implies \operatorname{Re}(L_+ i y) = -(\operatorname{Im} L_+) y \to -\infty$). Because $\chi_+$ is non-real on $\mathbb{R}$, Kneser's Riemann mapping introduces a $1$-periodic holomorphic map $\theta(z)$ on $\mathbb{H} = \{\operatorname{Im} z > 0\}$ such that $f(z) = \chi_+(z + \theta(z))$ on $\mathbb{H}$ (and $f(\bar z) = \overline{f(z)}$ on $-\mathbb{H}$) glues real-analytically across $(-2, \infty)$. Numerically, $f(z)$ on the vertical strip $|\operatorname{Re} z| < 1$ satisfies **Kouznetsov's exact infinite-strip Cauchy integral equation** (`[PROVED]` directly from Cauchy's theorem on $[-1, 1] \times [-iY, iY]$ as $Y \to \infty$, since $f(\pm 1 + it) - L_\pm = O(e^{-\operatorname{Im}(L_+)|t|})$):
$$f(z) = L_+ I_+(z) + L_-(1 - I_+(z)) + \frac{1}{2\pi}\int_0^\infty \left[\frac{e^{f(it)} - L_+}{1 + it - z} - \frac{\ln f(it) - L_+}{-1 + it - z} + \frac{e^{\overline{f(it)}} - L_-}{1 - it - z} - \frac{\ln\overline{f(it)} - L_-}{-1 - it - z}\right] dt, \tag{1.13}$$
where $I_+(z) := \frac{1}{2\pi i}\bigl(\operatorname{Log}(i(z+1)) - \operatorname{Log}(i(z-1))\bigr)$. Solving (1.13) on $z = it$ ($t > 0$) by Newton's method (pinned by $\operatorname{Re} f(0) = 1$) yields $f(z)$ and all Cauchy-kernel derivatives $f^{(m)}(z)$ on $|\operatorname{Re} z| \le \frac{1}{2}$ — and hence on all of $(-2, \infty)$ via $f(x\pm 1) = \exp/\ln(f(x))$ — to high precision (§1.7).

---

### 1.5 Iterated antiderivatives $I^m[e\uparrow\uparrow\cdot]$ and exact branch behavior at $-2^+$

**Theorem 1.5 ($\operatorname{slog}_e$ Cauchy formula and $C^{m-1} \setminus C^m$ branch at $-2^+$) `[PROVED]`.** *Let $f$ satisfy (K1)–(K2) with inverse $\operatorname{slog}_e$ and Julia field $V_e = 1/\operatorname{slog}_e'$.*
1. *(First antiderivative — integration by parts)* For every $x > -2$,
   $$\boxed{\;I_0^1[f](x) = \int_0^x (e\uparrow\uparrow t)\,dt = x\,(e\uparrow\uparrow x) - \int_1^{e\uparrow\uparrow x} \operatorname{slog}_e(y)\,dy = \int_1^{e\uparrow\uparrow x} \frac{y\,dy}{V_e(y)}.\;} \tag{1.14}$$
2. *($m$-fold Cauchy representation)* For every integer $m \ge 1$ and every $x > -2$,
   $$\boxed{\;I_0^m[f](x) = \frac{1}{(m-1)!}\int_0^x (x - t)^{m-1}(e\uparrow\uparrow t)\,dt = \frac{1}{(m-1)!}\int_1^{e\uparrow\uparrow x} \bigl(x - \operatorname{slog}_e(y)\bigr)^{m-1}\frac{y\,dy}{V_e(y)}.\;} \tag{1.15}$$
3. *(Exact branch singularity as $x \to -2^+$)* Put $\varepsilon := x + 2 > 0$. For every $m \ge 1$, the improper integral $\int_{-2}^0 (-2 - t)^{r} f(t)\,dt$ converges absolutely for every $r \ge 0$, and on $\varepsilon \in (0, r_0)$ (with $r_0, g$ as in Theorem 1.2),
   $$\boxed{\;I_0^m[f](-2 + \varepsilon) = \frac{\varepsilon^m}{m!}\ln\varepsilon + A_m(\varepsilon),\;} \tag{1.16}$$
   *where $A_m$ is real-analytic on $(-r_0, r_0)$:*
   $$A_m(\varepsilon) := \sum_{j=0}^{m-1} \frac{\varepsilon^j}{j!\,(m - 1 - j)!}\int_0^{-2} (-2 - t)^{m-1-j} f(t)\,dt + \frac{\varepsilon^m}{m!}\bigl(\ln f'(0) - H_m\bigr) + I_0^m[g](\varepsilon),$$
   *with $H_m := \sum_{k=1}^m \frac{1}{k}$. In particular, $I_0^1[f]$ extends continuously to $x = -2^+$ with leading branch $(x+2)\ln(x+2)$, and for every $m \ge 1$,*
   $$I_0^m[f] \in C^{m-1}\bigl([-2, \infty)\bigr) \setminus C^m\bigl([-2, \infty)\bigr).$$
   *(Under the shifted normalization $\tilde{f}(x) = f(x - 1)$, $I_0^m[\tilde{f}] \in C^{m-1}([-1,\infty))\setminus C^m([-1,\infty))$ with leading singular term $\frac{(x+1)^m}{m!}\ln(x+1)$ as $x \to -1^+$.)*

*Proof.* (1)–(2) Substitute $y = f(t)$ ($t = \operatorname{slog}_e(y)$, $dt = \operatorname{slog}_e'(y)\,dy = dy/V_e(y)$, $f(0) = 1$) into $\frac{1}{(m-1)!}\int_0^x (x - t)^{m-1} f(t)\,dt$ to get (1.15). At $m = 1$, integrating $\int_1^{f(x)} y\,\operatorname{slog}_e'(y)\,dy$ by parts using $\operatorname{slog}_e(1) = 0$ and $\operatorname{slog}_e(f(x)) = x$ gives (1.14).

(3) By Theorem 1.2, $f(-2 + \varepsilon) = \ln\varepsilon + \ln f'(0) + g(\varepsilon)$ is in $L^1(0, 1)$, so every moment $\int_0^{-2} (-2 - t)^r f(t)\,dt$ ($r \ge 0$) is finite. Split the integration range in (1.15) at $-2$:
$$I_0^m[f](-2 + \varepsilon) = \frac{1}{(m-1)!}\int_0^{-2} (-2 - t + \varepsilon)^{m-1} f(t)\,dt + \frac{1}{(m-1)!}\int_0^\varepsilon (\varepsilon - s)^{m-1} f(-2 + s)\,ds.$$
Expanding $(-2 - t + \varepsilon)^{m-1}$ by the binomial theorem yields the polynomial part of $A_m(\varepsilon)$. For the second integral, verify by induction on $m \ge 1$ that $I_0^m[\ln\cdot](\varepsilon) = \frac{\varepsilon^m}{m!}(\ln\varepsilon - H_m)$: at $m = 1$, $\int_0^\varepsilon \ln s\,ds = \varepsilon(\ln\varepsilon - 1)$, and $\frac{d}{d\varepsilon}\bigl[\frac{\varepsilon^m}{m!}(\ln\varepsilon - H_m)\bigr] = \frac{\varepsilon^{m-1}}{(m-1)!}(\ln\varepsilon - H_m + \frac{1}{m}) = \frac{\varepsilon^{m-1}}{(m-1)!}(\ln\varepsilon - H_{m-1})$. Substituting $f(-2 + s) = \ln s + \ln f'(0) + g(s)$ yields (1.16), with $I_0^m[g]$ real-analytic on $(-r_0, r_0)$. For $0 \le k \le m - 1$, $\frac{d^k}{d\varepsilon^k}(\varepsilon^m \ln\varepsilon) = O(\varepsilon^{m-k}|\ln\varepsilon|) \to 0$ as $\varepsilon \to 0^+$, while the $m$-th derivative is $f(-2 + \varepsilon) \sim \ln\varepsilon \to -\infty$, proving $I_0^m[f] \in C^{m-1}([-2,\infty)) \setminus C^m([-2,\infty))$. $\blacksquare$

---

### 1.6 Non-elementarity and growth transcendence beyond every Liouvillian Hardy field

Recall that a **Hardy field** is a differential field of germs of real-valued $C^\infty$ functions at $+\infty$ (so every nonzero germ is eventually of constant sign, every germ has a limit in $[-\infty, +\infty]$, and if $h \to 0$ with $h \ne 0$, then $h'$ has constant sign eventually and $|h(x)| = \int_x^\infty |h'(s)|\,ds$). A **real Liouvillian (resp. real-elementary) Hardy field** $\mathcal{H}$ is a Hardy field built from $\mathbb{R}(x)$ by a finite tower $\mathbb{R}(x) = F_0 \subset F_1 \subset \dots \subset F_N = \mathcal{H}$ of Hardy fields where each step $F_k = F_{k-1}(t)$ adjoins either an algebraic germ, an exponential $t = e^g$ ($g \in F_{k-1}$), a logarithm $t = \ln|g|$ ($g \in F_{k-1}^\times$), or (in the Liouvillian case) an antiderivative $t' = g \in F_{k-1}$.

**Lemma 1.6a (Two-sided iterated-exponential growth bound for Liouvillian Hardy fields) `[PROVED]`.** *Let $\mathbb{R}(x) = F_0 \subset F_1 \subset \dots \subset F_N$ be any real Liouvillian Hardy field tower. Then for every nonzero germ $h \in F_N^\times$, there exists an integer $K \ge 1$ such that for all sufficiently large $x$,*
$$\frac{1}{\exp^{\circ K}(x)} \;\le\; |h(x)| \;\le\; \exp^{\circ K}(x). \tag{1.17}$$

*Proof.* We induct on the tower height $k \in \{0, \dots, N\}$. The base $F_0 = \mathbb{R}(x)$ is immediate since every nonzero rational function satisfies $x^{-d} \le |P/Q| \le x^d \le e^x$ for large $x$. Assume (1.17) holds for every nonzero element of $F_{k-1}$, and consider $F_k = F_{k-1}(t)$.

- *Algebraic step ($t$ algebraic over $F_{k-1}$):* Every $h \in F_k^\times$ satisfies a monic algebraic equation $h^d + a_{d-1} h^{d-1} + \dots + a_0 = 0$ over $F_{k-1}$. By Cauchy's root bound, $|h(x)| \le 1 + \max_{j < d} |a_j(x)| \le 1 + \exp^{\circ K}(x) \le \exp^{\circ(K+1)}(x)$ eventually. Applying the same upper bound to $1/h \in F_k^\times$ gives the lower bound.
- *Exponential step ($t = e^g$, $g \in F_{k-1}$):* By hypothesis $|g(x)| \le \exp^{\circ K_0}(x)$ eventually, so $\exp^{\circ(K_0+1)}(x)^{-1} \le t(x) \le \exp^{\circ(K_0+1)}(x)$. Hence every polynomial $P(t) = \sum_{j=0}^d c_j t^j \in F_{k-1}[t]$ satisfies the upper bound of (1.17); since $F_k = \operatorname{Frac}(F_{k-1}[t])$, it suffices to prove the lower bound for every nonzero $P(t) \in F_{k-1}[t]$, by induction on $d = \deg P$. For $d = 0$, $P \in F_{k-1}^\times$ is covered by hypothesis. For $d \ge 1$, factor out $t^r$ ($r \ge 0$) and divide by the nonzero lowest coefficient $c_r \in F_{k-1}^\times$ to obtain $\hat{P}(t) = 1 + \sum_{j=1}^{d-r} b_j t^j \in F_k^\times$. Because $F_k$ is a Hardy field, $L := \lim_{x\to\infty} \hat{P}(t)(x) \in [-\infty, +\infty]$ exists. If $L \ne 0$, then $|\hat{P}(t)| \ge \min(|L|/2, 1)$ eventually and we are done. If $L = 0$, differentiate: $\hat{P}(t)' = t\,Q(t)$, where $Q(t) = \sum_{j=1}^{d-r}(b_j' + j g' b_j) t^{j-1} \in F_{k-1}[t]$ has $\deg Q \le d - 1$ and $Q(t) \ne 0$ (otherwise $\hat{P}(t)' = 0 \implies \hat{P}(t) = L = 0$, impossible). By the degree-induction hypothesis, $|Q(t)(s)| \ge \exp^{\circ K_1}(s)^{-1}$ eventually, hence $|\hat{P}(t)'(s)| = t(s)|Q(t)(s)| \ge \exp^{\circ K_2}(s)^{-1}$ for all $s \ge x_0$. Because $\hat{P}(t)(x) \to 0$ and $\hat{P}(t)'$ has constant sign on $[x_0, \infty)$,
  $$|\hat{P}(t)(x)| = \int_x^\infty |\hat{P}(t)'(s)|\,ds \ge \int_x^{x+1} |\hat{P}(t)'(s)|\,ds \ge \frac{1}{\exp^{\circ K_2}(x + 1)} \ge \frac{1}{\exp^{\circ(K_2 + 1)}(x)}$$
  for all sufficiently large $x$, completing the degree induction.
- *Logarithmic or integral step ($t' = g \in F_{k-1}$, covering both $t = \ln|u|$ with $g = u'/u$ and antiderivatives):* Integrating $|g(s)| \le \exp^{\circ K_0}(s)$ gives $|t(x)| \le |t(x_0)| + x \exp^{\circ K_0}(x) \le \exp^{\circ(K_0+1)}(x)$, giving the upper bound for every $P(t) \in F_{k-1}[t]$. For the lower bound, induct on $d = \deg P$: base $d = 0$ is immediate; for $d \ge 1$, divide by the leading coefficient to make $\hat{P}(t) = t^d + \sum_{j=0}^{d-1} b_j t^j$ monic. If $\lim \hat{P}(t) \ne 0$, done; if $\lim \hat{P}(t) = 0$, then $\hat{P}(t)' = \sum_{j=0}^{d-1} b_j' t^j + g \sum_{j=1}^d j b_j t^{j-1}$ (with $b_d := 1$) is nonzero of degree $\le d - 1$ in $t$, so degree induction gives $|\hat{P}(t)'(s)| \ge \exp^{\circ K_1}(s)^{-1}$, and integrating over $[x, x+1]$ yields $|\hat{P}(t)(x)| \ge \exp^{\circ(K_1+1)}(x)^{-1}$. $\blacksquare$

**Theorem 1.6 (Growth transcendence of $e\uparrow\uparrow x$, all $f^{(m)}$, and all $I^m[e\uparrow\uparrow\cdot]$) `[PROVED]`.** *Let $f : (-2, \infty) \to \mathbb{R}$ be any $C^\infty$ strictly increasing solution of $f(x+1) = e^{f(x)}$ with $f(0) = 1$. Then:*
1. *For every integer $K \ge 0$, $f(x) > \exp^{\circ K}(x)$ for all sufficiently large $x$.*
2. *Neither $f$, nor any derivative $f^{(m)}$ ($m \ge 1$), nor any $m$-fold antiderivative $I^m[f]$ ($m \ge 1$) lies in any real Liouvillian Hardy field (in particular, none lies in any real-elementary Hardy field $\mathcal{H}_{\mathrm{elem}}$).*

*Proof.* (1) Since $e^u > 2u$ for all $u > 0$ and $f(1) = e$, induction gives $f(n) \ge e \cdot 2^{n-1}$ for all $n \in \mathbb{Z}_{\ge 1}$. For any real $t \ge 1$, monotonicity gives $f(t) \ge f(\lfloor t \rfloor) \ge e \cdot 2^{t - 2}$. Choose $T_K \ge 1$ so that $e \cdot 2^{t-2} > t + K$ for all $t \ge T_K$. Then for all $x \ge T_K + K$, $f(x - K) > x$; applying the strictly increasing function $\exp^{\circ K}$ yields $f(x) = \exp^{\circ K}(f(x - K)) > \exp^{\circ K}(x)$.

(2) Let $\mathcal{H}$ be any real Liouvillian Hardy field.
- *$f \notin \mathcal{H}$:* immediate from (1) and Lemma 1.6a.
- *$I^m[f] \notin \mathcal{H}$ ($m \ge 1$):* since $\mathcal{H}$ is closed under $d/dx$, $I^m[f] \in \mathcal{H}$ would imply $f = (I^m[f])^{(m)} \in \mathcal{H}$, contradiction.
- *$f^{(m)} \notin \mathcal{H}$ ($m \ge 1$):* suppose $f^{(m)} \in \mathcal{H}$. By Lemma 1.6a, there exist $K \ge 1$ and $x_0 \ge 1$ such that $|f^{(m)}(s)| \le \exp^{\circ K}(s)$ for all $s \ge x_0$. By Taylor's theorem with integral remainder, for all $x \ge x_0$,
  $$|f(x)| \le \sum_{j=0}^{m-1} \frac{|f^{(j)}(x_0)|}{j!}(x - x_0)^j + \frac{1}{(m-1)!}\int_{x_0}^x (x - s)^{m-1} \exp^{\circ K}(s)\,ds \le C (x - x_0)^m \exp^{\circ K}(x) \le \exp^{\circ(K+1)}(x)$$
  for all sufficiently large $x$, contradicting (1). $\blacksquare$

---

### 1.7 High-precision numerical verification `[NUMERICAL]`

All computations below are verified in `scratch/verify_tetration_calculus.py`.

#### A. Regular tetration $a = 1.3 \in (1, e^{1/e})$ (Theorem 1.4, verified to 50 digits)

At $a = 1.3$ ($L = 1.470988960090154267887675\dots$, $\lambda = 0.385934936553852874625955\dots$, $u_0 = -0.4273567630883134266777489\dots$), Koenigs series truncated at $M = 70$ (computed at 95 dps, evaluated at 50 dps) match direct numerical differentiation (`mp.diff`) and tanh–sinh quadrature to **50–51 digits**:

| Quantity | 32-digit verified value | $|\text{series} - \text{ref}|$ |
|---|---|---|
| $(1.3\uparrow\uparrow x)'\big|_{x=0.5}$ | $0.28453150833561337669431354483074$ | $0.0$ |
| $(1.3\uparrow\uparrow x)''\big|_{x=0.5}$ | $-0.30438623730997112523161991680130$ | $1.34 \times 10^{-51}$ |
| $(1.3\uparrow\uparrow x)'''\big|_{x=0.5}$ | $0.36039170420540248465213476814576$ | $0.0$ |
| $I_0^1[1.3\uparrow\uparrow\cdot](1)$ | $1.1764385724248499336119850741892$ | $5.35 \times 10^{-51}$ |
| $I_0^2[1.3\uparrow\uparrow\cdot](1)$ | $0.56374147290892318426715921855889$ | $6.68 \times 10^{-51}$ |
| $I_0^3[1.3\uparrow\uparrow\cdot](1)$ | $0.18339874581403443428300747490513$ | $1.00 \times 10^{-51}$ |
| $I_0^{1/2}[1.3\uparrow\uparrow\cdot](1)$ (Riemann–Liouville, eq. (1.11)) | $1.3772774524360562573172360020947$ | $2.67 \times 10^{-51}$ |
| $W_+^{1/2}[1.3\uparrow\uparrow\cdot - L](0)$ (Weyl excess, eq. (1.12)) | $-0.46893794985274006645687635626364$ | $0.0$ |

#### B. Kneser tetration $f(x) = e \uparrow\uparrow x$ (verified to 15 digits)

Solved via Kouznetsov's infinite-strip Cauchy integral equation (1.13) on a Bernstein-optimal 7-panel composite Gauss–Legendre grid ($162$ nodes on $[0, 38]$) using an exact bordered Newton solver (NumPy `complex128` warm-up to $4.44 \times 10^{-16}$ in 4 iterations, followed by 2 SVD-bordered `mpmath` Newton steps at 28 dps reaching $\max|\text{residual}| = 3.68 \times 10^{-18}$ and step norm $4.04 \times 10^{-28}$). Independent self-consistency diagnostics:
- Anchor values: $|f(0)-1| = |f(1)-e| = |f(2)-e^e| = |f(-1)-0| = 0$;
- Functional equation at half-integer boundary: $|f(0.5) - e^{f(-0.5)}| = 7.01 \times 10^{-16}$;
- $\operatorname{slog}_e$ integration-by-parts check (1.14): $\left|\int_0^1 f(t)\,dt - \bigl(e - \int_1^e \operatorname{slog}_e(y)\,dy\bigr)\right| = 1.72 \times 10^{-17}$;
- 40-pt vs. 28-pt Gauss–Legendre agreement on all integrals: $\le 2.77 \times 10^{-18}$.
- For the improper integral $\int_{-2}^{-1} f(t)\,dt$, Theorem 1.2's exact subtraction $f(-2+\varepsilon) = \ln(f'(0)\varepsilon) + g(\varepsilon)$ gives $\int_{-2}^{-1} f(t)\,dt = \ln f'(0) - 1 + \int_0^1 g(\varepsilon)\,d\varepsilon$, where $g$ is smooth on $[0, 1]$.

Reported to **15 verified significant digits**:

| Quantity | 15-digit verified value | Notes |
|---|---|---|
| $f(0.5) = e\uparrow\uparrow \frac{1}{2}$ | $1.64635423375119$ | $e^{f(-0.5)}$ agrees to $7.0 \times 10^{-16}$ |
| $f(-0.5) = e\uparrow\uparrow (-\frac{1}{2})$ | $0.498563287941114$ | $\ln f(0.5)$ |
| $f'(0) = f'(-1) = V_e(1) = V_e(0)$ | $1.09176735125832$ | At strip center $z = 0$ (max accuracy) |
| $f''(0)$ | $0.542966425803389$ | Strictly convex at $x = 0$ |
| $f'''(0)$ | $1.27471948905754$ | |
| $f^{(4)}(0)$ | $1.66896902735970$ | |
| $f''(-1) = f''(0) - f'(0)^2$ | $-0.648989523470221$ | Concave at $x = -1$ |
| $f'''(-1)$ | $2.09901761860294$ | |
| Unique inflection point $x_{\mathrm{infl}} \in (-1, 0)$ | $-0.521764792623216$ | $f''(x_{\mathrm{infl}}) = 0$, $f(x_{\mathrm{infl}}) = 0.477743094766768$ |
| $\int_0^1 (e\uparrow\uparrow t)\,dt = I_0^1[f](1)$ | $1.71452195889062$ | Matches $e - \int_1^e \operatorname{slog}_e(y)\,dy$ to $1.7 \times 10^{-17}$ |
| $\int_{-1}^0 (e\uparrow\uparrow t)\,dt$ | $0.499218182829991$ | Smooth analytic integral ($f(-1)=0$, $f(0)=1$) |
| $\int_{-2}^{-1} (e\uparrow\uparrow t)\,dt$ | $-0.987523348367173$ | Convergent improper integral at $-2^+$ singularity |
| $\int_{-2}^0 (e\uparrow\uparrow t)\,dt$ | $-0.488305165537182$ | $= -I_0^1[f](-2^+)$ (constant $C_1$ of Thm. 1.5(3)) |
| $I_0^2[e\uparrow\uparrow\cdot](1) = \int_0^1(1-t)(e\uparrow\uparrow t)\,dt$ | $0.719015673705377$ | 40-pt vs. 28-pt diff $1.2 \times 10^{-18}$ |
| $I_0^3[e\uparrow\uparrow\cdot](1) = \frac{1}{2}\int_0^1(1-t)^2(e\uparrow\uparrow t)\,dt$ | $0.218960894383785$ | 40-pt vs. 28-pt diff $2.7 \times 10^{-19}$ |

---

## Part 2: $x\uparrow\uparrow 2 = x^x$ and $x\uparrow\uparrow 3 = x^{x^x}$ — Iterated Derivatives and Antiderivatives

Throughout Part 2, $t_1(x) := x$, $t_n(x) := x \uparrow\uparrow n = x^{t_{n-1}(x)}$ ($n \ge 2$, $x > 0$), $\ell_x := \ln x$, and $u := 1/x$.

### 2.1 Iterated derivatives of $x^x$ and $x^{x^x}$ (sharpening `tetration_derivatives.md` Thm. A.3)

**Proposition 2.1 (Bell-polynomial closed form for $(x^x)^{(m)}$) `[PROVED]`** *(recalling `tetration_derivatives.md` Prop. A.2 & Cor. A.2.1; SymPy-checked for $m \le 6$).* *With $g(x) = x\ln x$, $g'(x) = \ell_x + 1$, and $g^{(j)}(x) = (-1)^j (j - 2)!\,u^{j-1}$ ($j \ge 2$),*
$$\boxed{\;\frac{d^m}{dx^m}(x^x) = x^x\,B_m\!\Bigl(\ell_x + 1,\; u,\; -u^2,\; 2!\,u^3,\; \dots,\; (-1)^m (m - 2)!\,u^{m-1}\Bigr)\qquad (m \ge 1).\;} \tag{2.1}$$
*Explicitly for $m = 1, 2, 3, 4$:*
$$\begin{aligned}
(x^x)' &= x^x(\ell_x + 1), \\
(x^x)'' &= x^x\bigl[(\ell_x + 1)^2 + u\bigr], \\
(x^x)''' &= x^x\bigl[(\ell_x + 1)^3 + 3(\ell_x + 1) u - u^2\bigr], \\
(x^x)^{(4)} &= x^x\bigl[(\ell_x + 1)^4 + 6(\ell_x + 1)^2 u - (4\ell_x + 1) u^2 + 2 u^3\bigr].
\end{aligned}$$
*Evaluating at $x = 1$ ($\ell_x = 0$, $u = 1$) gives $a_m := \left.\frac{d^m}{dx^m}(x^x)\right|_{x=1} = B_m(1, 1, -1, 2, -6, 24, \dots)$ (Lehmer–Comtet numbers / OEIS A005727 `[CITED-unverified]`; values SymPy-verified):*
$$a_0, \dots, a_{12} \;=\; 1,\; 1,\; 2,\; 3,\; 8,\; 10,\; 54,\; -42,\; 944,\; -5112,\; 47160,\; -419760,\; 4297512.$$

**Theorem 2.2 (Sharpened polynomial structure and exact $u$-degree for $t_n^{(m)}$, $n \ge 3$) `[PROVED]`.** *Let $n \ge 3$ and $m \ge 1$, and write $t_n^{(m)} = t_n\,P_{n,m}$ with $P_{n,m} \in R_n = \mathbb{Z}[\ell_x, u, t_2, \dots, t_{n-1}]$ as in `tetration_derivatives.md` Thm. A.3, where $P_{n,1} = t_{n-1}(\ell_x P_{n-1,1} + u)$ and $P_{n,m+1} = P_{n,m}' + P_{n,1} P_{n,m}$. Then:*
1. *(Exact $\ell_x$- and $t_k$-degrees, from Thm. A.3)* $\deg_{\ell_x} P_{n,m} = m(n - 1)$ with leading coefficient $(t_2\cdots t_{n-1})^m$, and $\deg_{t_k} P_{n,m} \le m$ for all $2 \le k \le n - 1$ (with equality $\deg_{t_{n-1}} P_{n,m} = m$ and divisibility $t_{n-1} \mid P_{n,m}$).
2. *(New exact $u$-degree and height-3 falling-factorial leading term)* For **every** $n \ge 3$ and every $m \ge 1$, $\deg_u P_{n,m} = m$ (with $\deg_{t_{n-1}}([u^m] P_{n,m}) = m$). At height $n = 3$ ($x^{x^x}$), the leading $u$-coefficient is independent of $\ell_x$ and equals the **falling factorial**:
   $$\boxed{\;\deg_u P_{3,m} = m, \qquad [u^m] P_{3,m} = (t_2)_m := t_2(t_2 - 1)\cdots(t_2 - m + 1) \qquad (m \ge 1).\;} \tag{2.2}$$
   *(In contrast, at $n = 2$ one has $\deg_u P_{2,1} = 0$ and $\deg_u P_{2,m} = m - 1$ with $[u^{m-1}] P_{2,m} = (-1)^m (m - 2)!$ for all $m \ge 2$.)*

*Proof.* (1) is Theorem A.3(2)–(4) of `tetration_derivatives.md`; divisibility $t_{n-1} \mid P_{n,m}$ follows by induction since $t_{n-1} \mid P_{n,1}$ and $(t_{n-1} Q)' = t_{n-1}(P_{n-1,1} Q + Q')$.

(2) First observe by induction on $k$ that $\deg_u P_{2,1} = 0$ and $\deg_u P_{k,1} = 1$ for every $k \ge 3$: indeed $P_{k,1} = t_{k-1}(\ell_x P_{k-1,1} + u)$ has $u$-coefficient $t_{k-1}(1 + \ell_x [u^1] P_{k-1,1})$, which is nonzero (at $k = 3$ it is $t_2$; for $k \ge 4$ its $\ell_x$-constant term is $t_{k-1} \ne 0$). Consequently, the derivation $G' = (\partial_{\ell_x} G) u + (\partial_u G)(-u^2) + \sum_{k=2}^{n-1} (\partial_{t_k} G)\,t_k P_{k,1}$ raises $\deg_u$ by at most $1$ and **never raises $\deg_{t_{n-1}}$** (since $t_{n-1}' = t_{n-1} P_{n-1,1}$ with $P_{n-1,1} \in R_{n-1}$ independent of $t_{n-1}$). By induction on $m \ge 1$ in $P_{n,m+1} = P_{n,m}' + P_{n,1} P_{n,m}$: $\deg_u(P_{n,m}') \le m + 1$ with $\deg_{t_{n-1}}(P_{n,m}') \le m$, whereas $P_{n,1} P_{n,m}$ has $u^{m+1}$-coefficient whose $t_{n-1}^{m+1}$-term is $([u^1] P_{n,1})^{m+1} \ne 0$ (which cannot cancel against $P_{n,m}'$). Thus $\deg_u P_{n,m} = m$ for all $n \ge 3, m \ge 1$.

At **$n = 3$**, because $t_2' = t_2(\ell_x + 1)$ has $\deg_u = 0$, we sharpen the induction to (2.2): at $m = 1$, $P_{3,1} = t_2 u + t_2(\ell_x^2 + \ell_x)$ has $[u^1] P_{3,1} = t_2 = (t_2)_1$. Assuming $P_{3,m} = (t_2)_m u^m + R$ with $\deg_u R \le m - 1$, we have $\deg_u(R') \le m$ and $\deg_u(((t_2)_m)' u^m) = m$, so the sole $u^{m+1}$-term in $P_{3,m}'$ is $-m (t_2)_m u^{m+1}$, while the sole $u^{m+1}$-term in $P_{3,1} P_{3,m}$ is $t_2 (t_2)_m u^{m+1}$. Adding gives $[u^{m+1}] P_{3,m+1} = (t_2 - m)(t_2)_m = (t_2)_{m+1}$. Finally, at $n = 2$, Proposition 2.1's block-partition expansion gives maximal $u$-power $u^{m-1}$ exclusively from the single-block partition $\{1,\dots,m\}$, yielding $\deg_u P_{2,m} = m - 1$ ($m \ge 2$) and $[u^{m-1}] P_{2,m} = (-1)^m (m - 2)!$. $\blacksquare$

*(SymPy-verified for $n = 3$, $m = 1, \dots, 7$ in `scratch/verify_tetration_calculus.py`.)*

**Explicit $n = 3$ formulas ($m = 1, 2, 3$) and values at $x = 1$.** With $\pi := \ell_x^2 + \ell_x + u$ (from `tetration_derivatives.md` §A.4, re-verified in `scratch/verify_tetration_calculus.py` for $m \le 4$; $P_{3,4}$ has $64$ monomials):
$$\begin{aligned}
t_3' &= t_3\,t_2\,\pi, \\
t_3'' &= t_3\,t_2\Bigl[t_2\,\pi^2 + \bigl(\ell_x^3 + 2\ell_x^2 + \ell_x + 3\ell_x u + 2u - u^2\bigr)\Bigr], \\
t_3''' &= t_3\,t_2\Bigl[t_2^2\,\pi^3 + 3 t_2\bigl(\ell_x^5 + 3\ell_x^4 + 3\ell_x^3 + 4\ell_x^3 u + 7\ell_x^2 u + \ell_x^2 - \ell_x^2 u^2 + 3\ell_x u + 2\ell_x u^2 + 2u^2 - u^3\bigr) \\
&\qquad\qquad + \bigl(\ell_x^4 + 3\ell_x^3 + 3\ell_x^2 + 6\ell_x^2 u + \ell_x + 9\ell_x u - 4\ell_x u^2 + 3u + 2u^3\bigr)\Bigr].
\end{aligned}$$
Evaluating at $x = 1$ ($\ell_x = 0$, $u = 1$, $t_2 = t_3 = 1$, where the $u^m$-leading term $(t_2)_m|_{x=1} = (1)_m = 0$ vanishes for all $m \ge 2$) gives the positive integer sequence $b_m := \left.\frac{d^m}{dx^m}(x^{x^x})\right|_{x=1}$ (SymPy-verified):
$$b_0, \dots, b_{10} \;=\; 1,\; 1,\; 2,\; 9,\; 32,\; 180,\; 954,\; 6524,\; 45016,\; 360144,\; 3023640.$$
Notice that $b_m$ agrees with $a_m = (x^x)^{(m)}|_{x=1}$ for $m \le 2$ ($1, 1, 2$) and with $h^{(m)}(1) = (x\uparrow\uparrow\infty)^{(m)}|_{x=1}$ for $m \le 3$ ($1, 1, 2, 9$), diverging at $m = 4$ ($32$ vs. $56$); this is explained uniformly by Theorem 3.2(2) below.

---

### 2.2 Iterated antiderivatives $I^m[x^x](b)$ and $I^m[x^{x^x}](b)$: exact closed series

**Lemma 2.3 (Exact partial-fraction and Leibniz evaluation of $L_b(r, p; m)$) `[PROVED]`.** *For every integer $m \ge 1$, real $r > -1$, integer $p \ge 0$, and upper limit $b > 0$,*
$$\begin{aligned}
L_b(r, p; m) &:= \frac{1}{(m - 1)!}\int_0^b (b - x)^{m-1}\,x^r\,(\ln x)^p\,dx \\
&\;=\; \frac{(-1)^p\,p!\,b^{r+m}}{(m - 1)!} \sum_{j=1}^m (-1)^{j-1}\binom{m - 1}{j - 1} \sum_{s=0}^p \frac{(-\ln b)^s}{s!\,(r + j)^{p - s + 1}}.
\end{aligned} \tag{2.3}$$
*In particular, at $b = 1$ (where only $s = 0$ survives),*
$$L_1(r, p; m) = \frac{(-1)^p\,p!}{(m - 1)!} \sum_{j=1}^m \frac{(-1)^{j-1}\binom{m - 1}{j - 1}}{(r + j)^{p + 1}}. \tag{2.4}$$

*Proof.* By Lemma 2.1 of `iterated_sophomores_dream.md`, $L_b(r, p; m) = \left.\frac{\partial^p}{\partial a^p}\bigl(b^{a+m}\frac{\Gamma(a+1)}{\Gamma(a+1+m)}\bigr)\right|_{a=r}$. Partial-fraction decomposition gives
$$\frac{\Gamma(a + 1)}{\Gamma(a + 1 + m)} = \frac{1}{\prod_{j=1}^m (a + j)} = \frac{1}{(m - 1)!}\sum_{j=1}^m \frac{(-1)^{j-1}\binom{m - 1}{j - 1}}{a + j}.$$
Applying Leibniz's rule to $b^{a+m}\cdot(a + j)^{-1}$:
$$\left.\frac{\partial^p}{\partial a^p}\left(\frac{b^{a+m}}{a + j}\right)\right|_{a=r} = b^{r+m}\sum_{q=0}^p \binom{p}{q}(\ln b)^{p-q}\frac{(-1)^q q!}{(r + j)^{q+1}} = (-1)^p p!\,b^{r+m}\sum_{s=0}^p \frac{(-\ln b)^s}{s!\,(r + j)^{p-s+1}},$$
where $s := p - q$. Summing over $j = 1, \dots, m$ proves (2.3), and setting $b = 1$ gives (2.4). $\blacksquare$

**Theorem 2.4 (Exact purely rational and general-$b$ closed series for $I^m[x^x]$ and $I^m[x^{x^x}]$) `[PROVED]`.** *For every integer $m \ge 1$ and every $b > 0$:*
1. *(Height 2, $x^x$)*
   $$\boxed{\;I^m[x^x](1) = \frac{1}{(m - 1)!}\sum_{n=0}^\infty (-1)^n \sum_{j=1}^m (-1)^{j-1}\binom{m - 1}{j - 1}\frac{1}{(n + j)^{n + 1}},\;} \tag{2.5}$$
   $$I^m[x^x](b) = \frac{b^m}{(m - 1)!}\sum_{n=0}^\infty (-b)^n \sum_{j=1}^m (-1)^{j-1}\binom{m - 1}{j - 1} \sum_{s=0}^n \frac{(-\ln b)^s}{s!\,(n + j)^{n - s + 1}}, \tag{2.5$_b$}$$
   *with unconditional absolute convergence.*
2. *(Height 3, $x^{x^x}$)* With Stirling numbers of the second kind $S_2(M, k)$,
   $$\boxed{\;I^m[x^{x^x}](1) = \frac{1}{(m - 1)!}\sum_{k=0}^\infty \sum_{M=k}^\infty (-1)^{k+M}\,\frac{S_2(M, k)\,(k + M)!}{M!}\sum_{j=1}^m (-1)^{j-1}\binom{m - 1}{j - 1}\frac{1}{(M + j + 1)^{k + M + 1}},\;} \tag{2.6}$$
   $$I^m[x^{x^x}](b) = \frac{b^{m+1}}{(m - 1)!}\sum_{k=0}^\infty \sum_{M=k}^\infty (-1)^{k+M}\,\frac{S_2(M, k)\,(k + M)!}{M!}\,b^M \sum_{j=1}^m (-1)^{j-1}\binom{m - 1}{j - 1} \sum_{s=0}^{k+M} \frac{(-\ln b)^s}{s!\,(M + j + 1)^{k + M - s + 1}}, \tag{2.6$_b$}$$
   *with unconditional absolute convergence.*
3. *(Fractional extension $\alpha > 0$ and general height $n \ge 2$)* By Theorem 2.2 of `iterated_sophomores_dream.md`, replacing $L_b(\cdot, \cdot; m)$ by the polygamma Bell form $L_b(r, p; \alpha) = b^{r+\alpha}\frac{\Gamma(r+1)}{\Gamma(r+1+\alpha)} B_p(\ln b + \Delta_1(r,\alpha), \Delta_2(r,\alpha), \dots, \Delta_p(r,\alpha))$ extends (2.5$_b$)–(2.6$_b$) to every real $\alpha > 0$ and every height $n \ge 2$.

*Proof.* Substitute Lemma 2.3 into Theorem 2.2 of `iterated_sophomores_dream.md` at $r = 0$, $\alpha = m$: at $n = 2$, $x^x = \sum_{n=0}^\infty \frac{1}{n!} x^n (\ln x)^n$ cancels $n!$ with $p! = n!$ in (2.3)–(2.4), giving (2.5) and (2.5$_b$); at $n = 3$, $x^{x^x} = x \sum_{k \ge 0}\sum_{M \ge k} \frac{S_2(M,k)}{M!} x^M (\ln x)^{k+M}$ has $(r, p) = (M + 1, k + M)$, giving (2.6) and (2.6$_b$). Absolute convergence is inherited directly from `iterated_sophomores_dream.md` Thm. 2.2 (uniform domination by $x^{\varepsilon_n} e^{\bar{w}_n(x)}$ on $(0, b]$). $\blacksquare$

---

### 2.3 Complete transcendence of all iterated antiderivatives $I^m[x \uparrow\uparrow n]$

**Theorem 2.5 (No iterated antiderivative of $x\uparrow\uparrow n$ lies in $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$) `[PROVED]`.** *For every integer $n \ge 2$, every integer $m \ge 1$, and every subset $S \subseteq \mathbb{Z}_{\ge 1}$, no germ $y \in \mathcal{M}$ satisfying $y^{(m)} = x \uparrow\uparrow n$ lies in $\mathcal{E}(W_S)$. In particular, for all $m \ge 1$,*
$$I^m[x^x],\; I^m[x^{x^x}],\; \dots,\; I^m[x \uparrow\uparrow n] \;\notin\; \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}).$$

*Proof.* Suppose $y \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ satisfies $y^{(m)} = x \uparrow\uparrow n$ ($m \ge 1$). Because $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ is a differential field (`Wn_transcendence.md` §0.1), the $(m - 1)$-th derivative $z := y^{(m-1)}$ also belongs to $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ and satisfies $z' = x \uparrow\uparrow n$, contradicting Corollary 4.4(1) of `Wn_transcendence.md`. $\blacksquare$

---

### 2.4 30-digit numerical verification `[NUMERICAL]`

Verified in `scratch/verify_tetration_calculus.py` at 45 dps ($N_{\max} = 55$ for $x^x$, $M_{\max} = 80$ for $x^{x^x}$) against direct tanh–sinh quadrature; every entry agrees to **46–48 digits**:

| Integral | 32-digit verified value | $|\text{series} - \text{quad}|$ |
|---|---|---|
| $I^1[x^x](1)$ | $0.78343051071213440705926438652698$ | $8.76 \times 10^{-47}$ |
| $I^2[x^x](1)$ | $0.38039606629061763163839175301954$ | $0.0$ |
| $I^3[x^x](1)$ | $0.12773961703440459727637539332526$ | $0.0$ |
| $I^4[x^x](1)$ | $0.032406357686920414001466642263051$ | $0.0$ |
| $I^2[x^x](\tfrac{1}{2})$ (eq. (2.5$_b$)) | $0.097438482340632373059495849197629$ | $1.10 \times 10^{-47}$ |
| $I^2[x^x](2)$ (eq. (2.5$_b$)) | $1.9533369684654199177280026813295$ | $3.50 \times 10^{-46}$ |
| $I^1[x^{x^x}](1)$ | $0.57312156704361958275883028508386$ | $4.38 \times 10^{-46}$ |
| $I^2[x^{x^x}](1)$ | $0.20980324231147186920725593605592$ | $1.10 \times 10^{-46}$ |
| $I^3[x^{x^x}](1)$ | $0.055802883929914778856821744775836$ | $4.38 \times 10^{-47}$ |
| $I^4[x^{x^x}](1)$ | $0.011640925490625795639648243696749$ | $1.37 \times 10^{-48}$ |
| $I^2[x^{x^x}](\tfrac{1}{2})$ (eq. (2.6$_b$)) | $0.030755297252145185019683494777078$ | $5.47 \times 10^{-48}$ |

---

## Part 3: $h(x) = x \uparrow\uparrow \infty = \frac{W_0(-\ln x)}{-\ln x} = e^{-W_0(-\ln x)}$ on $[e^{-e}, e^{1/e}]$

On Euler's convergence interval $x \in [e^{-e}, e^{1/e}]$ (`iterated_sophomores_dream.md` Thm. 3.2 for $[e^{-e}, 1]$ and classical monotone convergence on $[1, e^{1/e}]$), the infinite power tower $x \uparrow\uparrow \infty = \lim_{n \to \infty} t_n(x)$ converges to
$$h(x) := \frac{W_0(-\ln x)}{-\ln x} = e^{-W_0(-\ln x)}, \qquad W(x) := W_0(-\ln x) \in [-1, 1],$$
where the identity $W_0(z)/z = e^{-W_0(z)}$ removes the apparent singularity at $x = 1$ ($W(1) = 0$, $h(1) = 1$). Note that $h$ is real-analytic on $(0, e^{1/e})$, strictly increasing from $h(e^{-e}) = e^{-1}$ through $h(1) = 1$ to $h(e^{1/e}) = e$, and satisfies $h(x) = x^{h(x)}$.

### 3.1 Exact rational structure of Euler derivatives $\theta^m h$ and ordinary derivatives $h^{(m)}$

**Theorem 3.1 (Exact polynomial structure of $\theta^m h$ and $h^{(m)}$) `[PROVED]`.** *Put $W = W_0(-\ln x)$, $h = e^{-W}$, and let $\theta := x\frac{d}{dx}$ be the Euler derivation on $(0, e^{1/e})$.*
1. *(First derivatives)*
   $$\boxed{\;W'(x) = \frac{-h}{x(1 + W)}, \qquad h'(x) = \frac{h^2}{x(1 + W)}, \qquad \theta W = \frac{-h}{1 + W}, \qquad \theta h = \frac{h^2}{1 + W}.\;} \tag{3.1}$$
2. *(Euler derivatives $\theta^m h$ — pure $W$-polynomials)* For every integer $m \ge 1$,
   $$\boxed{\;\theta^m h(x) = \frac{h^{m+1}}{(1 + W)^{2m - 1}}\,\widetilde{Q}_m(W),\;} \tag{3.2}$$
   *where $\widetilde{Q}_m \in \mathbb{Z}_{\ge 0}[W]$ ($\deg \widetilde{Q}_m = m - 1$) satisfies $\widetilde{Q}_1(W) = 1$ and the exact differential recurrence*
   $$\widetilde{Q}_{m+1}(W) = \bigl((m + 1)(1 + W) + (2m - 1)\bigr)\widetilde{Q}_m(W) - (1 + W)\,\widetilde{Q}_m'(W). \tag{3.3}$$
   *Moreover, $\widetilde{Q}_m(0) = (m + 1)^{m-1}$ (Cayley's tree count) and $\widetilde{Q}_m(-1) = (2m - 3)!!$ (with $(-1)!! := 1$).*
3. *(Ordinary derivatives $h^{(m)}$ — exact rational structure and Stirling closed form)* For every integer $m \ge 1$,
   $$\boxed{\;h^{(m)}(x) = \frac{h^2}{x^m (1 + W)^{2m - 1}}\,R_m(W, h),\;} \tag{3.4}$$
   *where $R_m(W, h) \in \mathbb{Z}[W, h]$ ($\deg_h R_m = m - 1$, $\deg_W R_m = 2m - 2$) satisfies $R_1(W, h) = 1$ and the exact differential recurrence*
   $$R_{m+1}(W, h) = \Bigl[\bigl(2(1 + W) + (2m - 1)\bigr) h - m(1 + W)^2\Bigr] R_m + h(1 + W)\bigl(h\,\partial_h R_m - \partial_W R_m\bigr), \tag{3.5}$$
   *and admits the exact Stirling-number-of-the-first-kind closed form*
   $$\boxed{\;R_m(W, h) = \sum_{k=1}^m s(m, k)\,h^{k-1}(1 + W)^{2(m - k)}\,\widetilde{Q}_k(W).\;} \tag{3.6}$$
   *(Remark: $h^2$ — not $h^{m+1}$ — is the exact common $h$-factor of $h^{(m)}(x)$ for $m \ge 2$, because differentiating $x^{-m}$ does not raise the $h$-power, producing the $k = 1$ Stirling term $(-1)^{m-1}(m-1)!(1+W)^{2m-2}$; the $k = m$ top-$h$ term is $h^{m-1}\widetilde{Q}_m(W)$, giving overall leading $h$-power $h^{m+1}$ matching (3.2).)*

*Proof.* (1) Differentiating $W e^W = -\ln x$ gives $W' e^W(1 + W) = -1/x$, so $W' = -e^{-W}/(x(1+W)) = -h/(x(1+W))$. Then $h' = (e^{-W})' = -h W' = h^2/(x(1+W))$. Multiplying by $x$ gives $\theta W$ and $\theta h$.

(2) Induct on $m \ge 1$. Base $m = 1$: $\theta h = h^2/(1+W)$ gives $\widetilde{Q}_1 = 1$. Applying $\theta$ to $h^{m+1}(1+W)^{-(2m-1)}\widetilde{Q}_m(W)$ via (3.1) yields
$$\theta^{m+1} h = \frac{h^{m+2}}{(1+W)^{2m+1}}\Bigl[(m+1)(1+W)\widetilde{Q}_m + (2m-1)\widetilde{Q}_m - (1+W)\widetilde{Q}_m'\Bigr],$$
establishing (3.2)–(3.3). Setting $W = -1$ in (3.3) gives $\widetilde{Q}_{m+1}(-1) = (2m-1)\widetilde{Q}_m(-1)$, hence $\widetilde{Q}_m(-1) = (2m-3)!!$. For $\widetilde{Q}_m(0)$: from the Lagrange–Bürmann series $W_0(z) = \sum_{n=1}^\infty \frac{(-n)^{n-1}}{n!} z^n$ ($|z| < e^{-1}$), setting $z = -\ln x$ yields the Cayley tree series
$$h(x) = \frac{W_0(-\ln x)}{-\ln x} = \sum_{m=0}^\infty \frac{(m + 1)^{m-1}}{m!}\,(\ln x)^m \qquad \bigl(|\ln x| < e^{-1}\bigr). \tag{3.7}$$
Since $\theta = \frac{d}{d(\ln x)}$, evaluating $\theta^m h$ at $x = 1$ ($\ln x = 0$, $W = 0$, $h = 1$) gives $\widetilde{Q}_m(0) = \theta^m h\big|_{x=1} = (m + 1)^{m-1}$.

(3) From the classical operator identity $x^m \frac{d^m}{dx^m} = \theta(\theta - 1)\cdots(\theta - m + 1) = \sum_{k=1}^m s(m, k)\,\theta^k$ (where $s(m, k)$ are signed Stirling numbers of the first kind), substituting (3.2) yields
$$h^{(m)}(x) = \frac{1}{x^m}\sum_{k=1}^m s(m, k)\,\frac{h^{k+1}}{(1+W)^{2k-1}}\,\widetilde{Q}_k(W) = \frac{h^2}{x^m(1+W)^{2m-1}}\sum_{k=1}^m s(m, k)\,h^{k-1}(1+W)^{2(m-k)}\widetilde{Q}_k(W),$$
proving (3.4) and (3.6). Differentiating (3.4) directly via (3.1) produces (3.5). $\blacksquare$

**Explicit polynomials $\widetilde{Q}_m(W)$ and $R_m(W, h)$ for $m = 1, 2, 3, 4$** (SymPy-verified against direct differentiation and (3.6) up to $m = 10$):
$$\begin{aligned}
\widetilde{Q}_1(W) &= 1, \\
\widetilde{Q}_2(W) &= 2W + 3, \\
\widetilde{Q}_3(W) &= 6W^2 + 19W + 16, \\
\widetilde{Q}_4(W) &= 24W^3 + 118W^2 + 204W + 125,
\end{aligned}$$
$$\begin{aligned}
R_1(W, h) &= 1, \\
R_2(W, h) &= (2W + 3)h - (1 + W)^2, \\
R_3(W, h) &= (6W^2 + 19W + 16) h^2 - 3(2W + 3)(1 + W)^2 h + 2(1 + W)^4, \\
R_4(W, h) &= (24W^3 + 118W^2 + 204W + 125) h^3 - 6(6W^2 + 19W + 16)(1 + W)^2 h^2 \\
&\qquad + 11(2W + 3)(1 + W)^4 h - 6(1 + W)^6.
\end{aligned}$$

---

### 3.2 Exact values $h^{(m)}(1)$, Cayley-tree Stirling identity, and finite-tower jet agreement

**Theorem 3.2 (Values at $x = 1$ and finite-tower jet stabilization) `[PROVED]`.**
1. *(Cayley–Stirling exact values)* For every integer $m \ge 1$,
   $$\boxed{\;h^{(m)}(1) = R_m(0, 1) = \sum_{k=1}^m s(m, k)\,(k + 1)^{k - 1},\;} \tag{3.8}$$
   yielding the positive integer sequence (SymPy-verified for $m \le 10$):
   $$h^{(m)}(1)\ (m = 0,\dots,10) \;=\; 1,\; 1,\; 2,\; 9,\; 56,\; 480,\; 5094,\; 65534,\; 984808,\; 16992144,\; 330667680.$$
2. *(Exact jet agreement with finite towers $t_n = x\uparrow\uparrow n$)* For every integer $n \ge 0$, $t_n(x) - h(x) = O\bigl((x - 1)^{n+1}\bigr)$ as $x \to 1$. Consequently,
   $$\boxed{\;t_n^{(m)}(1) = h^{(m)}(1) \qquad \text{for every } 0 \le m \le n.\;} \tag{3.9}$$
   In particular, $(x^x)^{(m)}|_{x=1} = h^{(m)}(1)$ for $m \le 2$ ($1, 1, 2$; diverging at $m = 3$: $3$ vs. $9$) and $(x^{x^x})^{(m)}|_{x=1} = h^{(m)}(1)$ for $m \le 3$ ($1, 1, 2, 9$; diverging at $m = 4$: $32$ vs. $56$).

*Proof.* (1) Evaluate (3.6) at $W = 0, h = 1$ using $\widetilde{Q}_k(0) = (k+1)^{k-1}$. (2) Induct on $n \ge 0$: at $n = 0$, $t_0(x) - h(x) = 1 - h(x) = O(x - 1)$. Using $t_{n+1}(x) = e^{t_n(x)\ln x}$ and $h(x) = e^{h(x)\ln x}$ with $\ln x = O(x - 1)$,
$$t_{n+1}(x) - h(x) = h(x)\Bigl(e^{(t_n(x) - h(x))\ln x} - 1\Bigr) = O\bigl(|t_n(x) - h(x)|\cdot |x - 1|\bigr) = O\bigl((x - 1)^{n+2}\bigr),$$
which forces $t_n^{(m)}(1) = h^{(m)}(1)$ for all $0 \le m \le n$. $\blacksquare$

---

### 3.3 Exact leading blowup as $x \uparrow e^{1/e}$

**Theorem 3.3 (Sharp endpoint blowup of $h^{(m)}(x)$ as $x \uparrow e^{1/e}$) `[PROVED]`.** *Put $x_* := e^{1/e}$ and $\delta := x_* - x > 0$. As $x \uparrow x_*$, $h(x)$ admits a convergent Puiseux expansion in $\delta^{1/2}$:*
$$h(x_* - \delta) = e - \sqrt{2 e^{3 - 1/e}}\,\delta^{1/2} + B\,\delta + O(\delta^{3/2}) \qquad (B \in \mathbb{R}),$$
*and for every integer $m \ge 1$, $h^{(m)}(x) > 0$ near $x_*^-$ with exact leading blowup*
$$\boxed{\;h^{(m)}(x) = \frac{(2m - 3)!!}{2^m}\sqrt{2 e^{3 - 1/e}}\,(e^{1/e} - x)^{-(2m - 1)/2}\Bigl(1 + O\bigl((e^{1/e} - x)^{\gamma_m}\bigr)\Bigr),\;} \tag{3.10}$$
*where $\gamma_1 = \frac{1}{2}$ and $\gamma_m = 1$ for all $m \ge 2$ (and $(-1)!! := 1$).*

*Proof.* Write $W = -1 + \eta$ ($\eta \to 0^+$). Expanding $W e^W = (-1 + \eta) e^{-1 + \eta} = -\frac{1}{e} + \frac{\eta^2}{2e} + \frac{\eta^3}{3e} + O(\eta^4)$ and matching $-\ln(x_* - \delta) = -\frac{1}{e} + \frac{\delta}{x_*} + O(\delta^2)$ gives $\eta^2 = \frac{2e}{x_*}\delta(1 + O(\eta)) = 2 e^{1 - 1/e}\delta(1 + O(\delta^{1/2}))$, so by holomorphic implicit-function inversion in $\sqrt{\delta}$, $\eta = \sqrt{2 e^{1-1/e}}\,\delta^{1/2} + c_2 \delta + c_3 \delta^{3/2} + \cdots$ converges for small $\delta^{1/2} > 0$. Substituting into $h = e^{1 - \eta} = e - e\eta + \frac{e}{2}\eta^2 + \cdots$ yields $h(x_* - \delta) = e - A \delta^{1/2} + B\delta + C\delta^{3/2} + \cdots$ with $A = e\sqrt{2 e^{1-1/e}} = \sqrt{2 e^{3-1/e}}$. Differentiating $m$ times with respect to $x = x_* - \delta$ annihilates the $B\delta$ term whenever $m \ge 2$ (upgrading the relative remainder from $O(\delta^{1/2})$ to $O(\delta)$!) and gives $\frac{d^m}{dx^m}(-A\delta^{1/2}) = A \frac{(2m-3)!!}{2^m} \delta^{-(2m-1)/2}$, proving (3.10). (Independent cross-check from (3.4)–(3.6): as $W \to -1$, every $k < m$ term in (3.6) vanishes, leaving $R_m(-1, e) = e^{m-1}\widetilde{Q}_m(-1) = e^{m-1}(2m-3)!!$, and $\frac{e^{m+1}(2m-3)!!}{x_*^m (2 e^{1-1/e})^{(2m-1)/2}} = \frac{(2m-3)!!}{2^m}\sqrt{2 e^{3-1/e}}$.) $\blacksquare$

---

### 3.4 $W$-substitution, Cauchy formula for $I^m[h]$, and complete transcendence

**Theorem 3.4 (Exact $W$-substitution for $I^m[x\uparrow\uparrow\infty]$ and $I^\alpha[x\uparrow\uparrow\infty]$) `[PROVED]`.** *For any $x_0, x \in [e^{-e}, e^{1/e}]$, set $w_0 := W_0(-\ln x_0)$ and $w := W_0(-\ln x)$ (so $w_0, w \in [-1, 1]$). Then for every integer $m \ge 1$ (and every $\alpha > 0$ with $x \ge x_0$),*
$$\int_{x_0}^x (t \uparrow\uparrow \infty)\,dt = -\int_{w_0}^w (1 + u)\,e^{-u e^u}\,du = \int_w^{w_0} (1 + u)\,e^{-u e^u}\,du, \tag{3.11}$$
$$\boxed{\;I_{x_0}^m[x \uparrow\uparrow \infty](x) = \frac{1}{(m - 1)!}\int_w^{w_0} \bigl(e^{-w e^w} - e^{-u e^u}\bigr)^{m - 1}(1 + u)\,e^{-u e^u}\,du.\;} \tag{3.12}$$
*In particular, on the three canonical intervals $[e^{-e}, 1]$ ($w \in [0, 1]$), $[1, e^{1/e}]$ ($w \in [-1, 0]$), and $[e^{-e}, e^{1/e}]$ ($w \in [-1, 1]$),*
$$I_- := \int_{e^{-e}}^1 h(x)\,dx = \int_0^1 (1+u)e^{-ue^u}\,du, \qquad I_+ := \int_1^{e^{1/e}} h(x)\,dx = \int_{-1}^0 (1+u)e^{-ue^u}\,du,$$
$$I_{\mathrm{full}} := \int_{e^{-e}}^{e^{1/e}} h(x)\,dx = \int_{-1}^1 (1+u)e^{-ue^u}\,du.$$

*Proof.* Under $t = e^{-u e^u}$ ($u = W_0(-\ln t)$ strictly decreasing from $w_0$ to $w$), $dt = -(1+u)e^u e^{-ue^u}\,du$ and $h(t) = e^{-u}$, so $h(t)\,dt = -(1+u)e^{-ue^u}\,du$. Substituting into the Cauchy formula $I_{x_0}^m[h](x) = \frac{1}{(m-1)!}\int_{x_0}^x (x - t)^{m-1} h(t)\,dt$ gives (3.11) and (3.12). $\blacksquare$

**Theorem 3.5 (Complete transcendence of all $I^m[x\uparrow\uparrow\infty]$ — sharp contrast with $h^{(m)} \in \mathcal{E}(W_1)$) `[PROVED]`.**
1. *$\int (1 + w)\,e^{-w e^w}\,dw \notin \mathcal{E}$, and hence $\int (1 + w)\,e^{-w e^w}\,dw \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$.*
2. *For **every** integer $m \ge 1$ and every subset $S \subseteq \mathbb{Z}_{\ge 1}$, no $m$-fold antiderivative $I^m[x \uparrow\uparrow \infty]$ lies in $\mathcal{E}(W_S)$ — even though $h = x\uparrow\uparrow\infty \in \mathcal{E}(W_1)$ and **every** derivative $h^{(m)} \in \mathcal{E}(W_1)$ ($m \ge 1$).*

*Proof.* (1) Work in the differential field $\mathcal{M}(\mathbb{C})$ in the variable $w$ (derivation $\dot{} = d/dw$, constants $\mathbb{C}$). Put $s := e^w$, $E := e^{-w e^w} = e^{-w s}$, $F := \mathbb{C}(w, s)$, and $K := F(E)$. By monomial dominance as $w \to +\infty$ along $\mathbb{R}$ (`third_superroot_transcendence.md` Thm. 2.1, noting $E = (e^{w e^w})^{-1}$), $w, s, E$ are algebraically independent over $\mathbb{C}$, so $s$ is transcendental over $\mathbb{C}(w)$ with $\dot{s}/s = 1$, and $E$ is transcendental over $F$ with $\dot{E}/E = -(1 + w) s \in F^\times$.

Suppose $\int (1 + w) E\,dw \in \mathcal{E}$. By Lemma 1.4a (ascent) and Proposition 1.4 (Liouville's criterion for an exponential monomial, from Rosenlicht 1972) of `tower_integrals.md`, there exists $a \in F = \mathbb{C}(w)(s)$ satisfying
$$\dot{a} - (1 + w)\,s\,a = 1 + w. \tag{3.13}$$
We show (3.13) has no solution in $\mathbb{C}(w)(s)$ using Rosenlicht's Lemma (`tower_integrals.md` Lem. 1.2) and Corollary 1.3 of `tower_integrals.md` over $\mathbb{C}(w) \subset \mathbb{C}(w)(s)$:
- *Case 1: $a \in \mathbb{C}(w)[s, s^{-1}]$.* Clearly $a \ne 0$. Write $a = \sum_{j=\mu}^d a_j s^j$ with $a_\mu \ne 0 \ne a_d$ ($\mu \le d$). Then $\dot{a} = \sum_{j=\mu}^d (\dot{a}_j + j a_j) s^j$ has $s$-degree $\le d$ and $s$-order $\ge \mu$, while $-(1 + w) s a$ has $s$-degree $d + 1$ (leading coefficient $-(1 + w) a_d \ne 0$) and $s$-order $\mu + 1$. Comparing the coefficient of $s^{d+1}$ in (3.13): if $d + 1 \ne 0$, the RHS ($= 1 + w$, degree $0$ in $s$) contributes nothing, forcing $-(1+w) a_d = 0$, impossible. Hence $d = -1$, so $\mu \le -1 < 0$. Comparing the coefficient of $s^\mu$ then gives $\dot{a}_\mu + \mu a_\mu = 0$, i.e. $(a_\mu s^\mu)\dot{} = 0$, contradicting Rosenlicht's Lemma (`tower_integrals.md` Lem. 1.2, since $a_\mu \in \mathbb{C}(w)^\times$ and $\mu \ne 0$).
- *Case 2: $a \notin \mathbb{C}(w)[s, s^{-1}]$.* Pick a monic irreducible $p \in \mathbb{C}(w)[s]$, $p \ne s$, with $v_p(a) = -r \le -1$. By Corollary 1.3 of `tower_integrals.md`, $v_p(\dot{a}) = -(r + 1) < -r \le v_p(-(1+w) s a)$, so $v_p(\dot{a} - (1+w) s a) = -(r + 1) \le -2 \ne 0 = v_p(1 + w)$, contradiction.

Thus $\int (1 + w) e^{-w e^w}\,dw \notin \mathcal{E}$. Since $(1 + w) e^{-w e^w} \in \mathcal{E}$, Corollary 4.2 of `Wn_transcendence.md` yields $\int (1 + w) e^{-w e^w}\,dw \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$.

(2) Suppose for contradiction that for some $m \ge 1$ there exists a germ $y \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ on a nonempty open subset of $(e^{-e}, e^{1/e})$ satisfying $y^{(m)} = h$. Since $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ is a differential field (`Wn_transcendence.md` §0.1), $J := y^{(m-1)} \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ satisfies $J' = h$. Because $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ is closed under precomposition with nonconstant elementary germs (`Wn_transcendence.md` §0.1), precomposing $J$ with $\phi(w) := e^{-w e^w} \in \mathcal{E}$ (which maps $(-1, 1)$ bijectively onto $(e^{-e}, e^{1/e})$ with $W_0(-\ln\phi(w)) = w$ and $h(\phi(w)) = e^{-w}$) produces $G(w) := -J(e^{-w e^w}) \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ satisfying
$$\dot{G}(w) = -J'(\phi(w))\,\dot{\phi}(w) = -e^{-w}\bigl(-(1 + w) e^w e^{-w e^w}\bigr) = (1 + w)\,e^{-w e^w},$$
contradicting (1). (Conversely, $h = e^{-W_0(-\ln x)} \in \mathcal{E}(W_1)$ and every $h^{(m)} \in \mathcal{E}(W_1)$ by Theorem 3.1(3).) $\blacksquare$

---

### 3.5 Convergent series and 30-digit numerical tables for $I^m[x \uparrow\uparrow \infty]$

**Theorem 3.6 (Rapidly convergent series for $I_-$, $I_+$, and $I_{\mathrm{full}}$) `[PROVED]`.** *Put $c_m := \sum_{n=0}^m (-1)^n \binom{m}{n} n^{m-n}$ ($0^0 := 1$, so $e^{-w e^w} = \sum_{m=0}^\infty c_m w^m/m!$). Then:*
1. *(Purely rational entire-Taylor series, all absolutely convergent)*
   $$I_- = \sum_{m=0}^\infty \frac{2m + 3}{(m + 2)!}\,c_m, \qquad \boxed{\;I_+ = \sum_{m=0}^\infty \frac{(-1)^m}{(m + 2)!}\,c_m,\;} \qquad \boxed{\;I_{\mathrm{full}} = \sum_{m=0}^\infty \frac{2m + 3 + (-1)^m}{(m + 2)!}\,c_m.\;} \tag{3.14}$$
2. *(Super-exponentially convergent $n$-series)*
   $$\begin{aligned}
   I_- &= \frac{3}{2} + \sum_{n=1}^\infty \left[\frac{1}{n^{n+2}} + e^n\!\left(\frac{(-1)^n}{n\cdot n!} - \frac{1}{n^{n+2}}\sum_{j=0}^n \frac{(-n)^j}{j!}\right)\right], \\
   I_+ &= \frac{1}{2} + \sum_{n=1}^\infty \left[\frac{e^{-n}}{n\cdot n!} + \frac{1}{n^{n+2}}\!\left(e^{-n}\sum_{j=0}^n \frac{n^j}{j!} - 1\right)\right], \\
   I_{\mathrm{full}} &= 2 + \sum_{n=1}^\infty \left[\frac{e^{-n} + (-1)^n e^n}{n\cdot n!} + \frac{1}{n^{n+2}}\sum_{j=0}^n \frac{n^j}{j!}\bigl(e^{-n} - (-1)^j e^n\bigr)\right].
   \end{aligned} \tag{3.15}$$

*Proof.* (1) Term-by-term integration of the entire Maclaurin series $e^{-w e^w} = \sum_{m=0}^\infty c_m w^m/m!$ (`iterated_sophomores_dream.md` Thm. 3.3(3)) uses $\frac{1}{m!}\int_0^1 (1+w)w^m\,dw = \frac{2m+3}{(m+2)!}$ and $\frac{1}{m!}\int_{-1}^0 (1+w)w^m\,dw = \frac{1}{m!}(\frac{(-1)^m}{m+1} - \frac{(-1)^m}{m+2}) = \frac{(-1)^m}{(m+2)!}$; adding yields $I_{\mathrm{full}}$.

(2) $I_-$ is `iterated_sophomores_dream.md` Thm. 3.3(2). For $I_+$, expand $e^{-w e^w} = \sum_{n=0}^\infty \frac{(-1)^n}{n!} w^n e^{nw}$ (uniformly convergent on $[-1, 0]$ since $|w e^w| \le e^{-1}$!) and integrate term-by-term: $I_+ = \sum_{n=0}^\infty \frac{(-1)^n}{n!} K_n$ with $K_n := \int_{-1}^0 (1 + w) w^n e^{nw}\,dw$. At $n = 0$, $K_0 = \frac{1}{2}$. For $n \ge 1$, integrating $\frac{d}{dw}(w^{n+1} e^{nw}) = n(1+w)w^n e^{nw} + w^n e^{nw}$ over $[-1, 0]$ gives $K_n = \frac{(-1)^n e^{-n}}{n} - \frac{1}{n}\int_{-1}^0 w^n e^{nw}\,dw$, and repeated integration by parts yields $\int_{-1}^0 w^n e^{nw}\,dw = \frac{(-1)^n n!}{n^{n+1}}\bigl(1 - e^{-n}\sum_{j=0}^n n^j/j!\bigr)$. Multiplying by $(-1)^n/n!$ gives $I_+$; adding $I_- + I_+$ cancels $\pm n^{-(n+2)}$ and gives $I_{\mathrm{full}}$. $\blacksquare$

**Numerics `[NUMERICAL]`** (`scratch/verify_tetration_calculus.py`, mpmath 45 dps; $n$-series and $c_m$-series evaluated with `workdps(110)` to avoid intermediate cancellation):
- $I_-$, $I_+$, $I_{\mathrm{full}}$ agree across $w$-quadrature, $x$-quadrature (with $x = e^{1/e} - s^2$ removing the square-root endpoint singularity), $n$-series (3.15) ($N = 60$ / $N = 35$), and $c_m$-series (3.14) ($M = 115$) to **46–47 digits** ($|w - x| = 0.0$, $n$-series error $\le 1.48 \times 10^{-46}$, $c_m$-series error $\le 1.45 \times 10^{-46}$).
- All 12 iterated antiderivatives $I_{x_0}^m[h]$ ($m = 1, 2, 3, 4$) agree between $w$-quadrature (3.12) and $x$-quadrature to **47–48 digits**.
- Theorem 3.3's leading blowup at $\delta = e^{1/e} - x = 10^{-12}$ matches $h^{(m)}(x)$ to relative error $3.23 \times 10^{-6}$ ($m = 1$, confirming $O(\delta^{1/2})$) and $7.89 \times 10^{-12}$, $2.63 \times 10^{-12}$, $1.58 \times 10^{-12}$ ($m = 2, 3, 4$, confirming the upgraded $O(\delta)$ remainder!).

| Integral | 32-digit verified value | $|w\text{-quad} - x\text{-quad}|$ |
|---|---|---|
| $I_- = \int_{e^{-e}}^1 (x\uparrow\uparrow\infty)\,dx = I_{e^{-e}}^1[h](1)$ | $0.62544581058878807147051100876178$ | $0.0$ |
| $I_+ = \int_1^{e^{1/e}} (x\uparrow\uparrow\infty)\,dx = I_1^1[h](e^{1/e})$ | $0.61868549006264913689675055482260$ | $0.0$ |
| **$I_{\mathrm{full}} = \int_{e^{-e}}^{e^{1/e}} (x\uparrow\uparrow\infty)\,dx$** | **$1.2441313006514372083672615635844$** | **$0.0$** |
| $I_{e^{-e}}^2[h](1)$ | $0.24934531053258603640796780895960$ | $0.0$ |
| $I_{e^{-e}}^3[h](1)$ | $0.071219456691984942237251317892028$ | $0.0$ |
| $I_{e^{-e}}^4[h](1)$ | $0.015737436905331477535237385068143$ | $0.0$ |
| $I_1^2[h](e^{1/e})$ | $0.11967144386586090630385657926094$ | $1.09 \times 10^{-47}$ |
| $I_1^3[h](e^{1/e})$ | $0.016751668022154559103050217908474$ | $2.74 \times 10^{-48}$ |
| $I_1^4[h](e^{1/e})$ | $0.0018055344269264494774784608184402$ | $0.0$ |
| $I_{e^{-e}}^2[h](e^{1/e})$ | $0.64713240517048267241718999309678$ | $0.0$ |
| $I_{e^{-e}}^3[h](e^{1/e})$ | $0.26068151637255056515882938378981$ | $4.38 \times 10^{-47}$ |
| $I_{e^{-e}}^4[h](e^{1/e})$ | $0.083028715817457475669648574007589$ | $0.0$ |

---

## 4. Open Problems `[OPEN]`

1. **Differential-algebraic hypertranscendence of Kneser $e\uparrow\uparrow x$:** Theorem 1.6 proves unconditionally that $e\uparrow\uparrow x$, all $f^{(m)}$, and all $I^m[e\uparrow\uparrow\cdot]$ lie outside every real Liouvillian Hardy field. Does Kneser's $e\uparrow\uparrow x$ satisfy *no* nontrivial algebraic differential equation over $\mathbb{C}(x)$ (hypertranscendence, analogous to Hölder's theorem for $\Gamma$)?
2. **Exponential transcendence of $I^m[x\uparrow\uparrow n]$ and $I^m[x\uparrow\uparrow\infty]$ beyond $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$:** Theorems 2.5 and 3.5 exclude all these iterated antiderivatives from $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$. Do they also lie outside the full exponential algebraic closure $\operatorname{ecl}(\mathbb{C}(x))$?
3. **Closed forms for the definite constants:** Do $\int_0^1 (e\uparrow\uparrow t)\,dt \approx 1.71452195889062$, $\int_{-2}^0 (e\uparrow\uparrow t)\,dt \approx -0.488305165537182$, $I_-$, $I_+$, or $I_{\mathrm{full}} = \int_{-1}^1 (1+w)e^{-we^w}\,dw \approx 1.2441313006514372$ admit expressions in terms of classical mathematical constants?
4. **Non-elementarity of regular tetration integrals $\int (a\uparrow\uparrow x)\,dx$ ($1 < a < e^{1/e}$):** Open over a differential field containing the Koenigs function $\psi_a$ (inherited from `tower_integrals.md` (O2)).
