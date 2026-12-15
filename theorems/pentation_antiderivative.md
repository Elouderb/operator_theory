# Antiderivative and definite integrals of pentation: diagonal self-tetration $x\uparrow\uparrow\uparrow 2$ and the rank-5 Koenigs height integral

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.
> Construction-A objects ($\Phi_q$, $\alpha$, $e_q$, $a_\pm(q)$, $M_q$, $T_q$, $L$, $\lambda$, $\psi$, $V_a$)
> follow `DEFINITIONS.md` §§2, 7; fourth-strip objects ($g_a$, $\mathfrak D_a$, $p_0$, $p_1$, $\lambda_5$, $\mu$,
> $J_5$, $\psi_5$, $V^{(5)}$, $T^{(4)}_q$) follow `theorems/tetration_derivatives.md` Part C and
> `paper/sections/strip45.tex`; $\mathcal E$, $\mathcal E(W)$ follow `theorems/inverse_structure.md` §5.

**Date:** 2026-12-12 · **Sources:** `theorems/tower_integrals.md` (§1, §3), `theorems/third_strip.md`
(§1–§5), `theorems/tetration_derivatives.md` (Part B–C), `theorems/pentation_concavity.md` (§1–§4),
`theorems/super_root_path.md` (§2–§3), `theorems/base_monotonicity.md` (§2, §4),
`paper/sections/strip34.tex`, `paper/sections/strip45.tex` (including Thm. `thm:unique-inflection` resolving Q. 7.1) ·
**Verification script:** `scratch/verify_pentation_antideriv.py` (SymPy + mpmath at 42–55 dps; all checks passing) ·
**Provenance legend:** `DEFINITIONS.md` §1 (`[PROVED]`, `[CONDITIONAL]`, `[CITED]`, `[NUMERICAL]`, `[OPEN]`).

---

## 0. Scope and the two integration problems

By the fold identity $a\,[5]\,2 = a\,[4]\,a$, classical rank-5 pentation at height $2$ is **self-tetration**
$$x \uparrow\uparrow\uparrow 2 \;=\; x \uparrow\uparrow x \;=\; T_1(x, x),$$
and its Construction-A deformation for $q \in (0, 1)$ is the diagonal
$$x \longmapsto T_q(x, x),$$
which coincides with $T^{(4)}_q(x, 2) = g_x(x)$ throughout the upper half $1 < x < a_+(q)$
(`tetration_derivatives.md` Prop. C.4(2)), and remains real-analytic across $x = 1$ onto the lower half
$e_q < x < 1$ (where the fourth strip $T^{(4)}_q(x, \cdot)$ itself has negative multiplier $\lambda_5 < 0$,
`tetration_derivatives.md` Rem. C.8a).

There are therefore **two** distinct antiderivative problems at rank $5$:

1. **The diagonal pentation integral** $\int T_q(x, x)\,dx$ (base and height move together):
   its domain, exact singularities at $x = 1^+$ ($q = 1$) and $x = e_q^+$ ($q < 1$), regularization by $q < 1$,
   differential-algebraic obstructions, and definite integrals over $(1, e^{1/e})$, $(e_q, 1)$, and $(1, a_+(q))$
   (**§§1–2, §4.1–§4.3**).
2. **The fixed-base pentation height integral** $\int_0^y T^{(4)}_q(a, \tau)\,d\tau$ ($q \in (0, 1]$,
   $1 < a < a_+(q)$, base frozen): lifted one rank up from `tower_integrals.md` §3, yielding an exact
   rank-5 Koenigs change of variables on all of $\mathbb R$, a convergent Koenigs power series, exact two-sided
   linear asymptotes with finite upper and lower total excesses $I_+ < 0 < I_-$, and a complete global convexity
   profile of the antiderivative (**§3, §4.4**).

Throughout, $X := (0, \infty)$, $\Phi_q(x) = (1-q)x + q\ln x$ ($\Phi_1 = \ln$), $\alpha = (1-q)/q$,
$e_q = W(\alpha)/\alpha$ ($e_1 = 1$), $a_+(q) = W(\alpha e^{\alpha + 1/e})/\alpha$ ($a_+(1) = e^{1/e}$), and
$L = L(q, a)$, $\lambda = \lambda(q, a)$ denote the principal fixed point and multiplier of
$f_{q,a}(y) = \Phi_q^{-1}(y\,\Phi_q(a))$. When rank $3$ and rank $4$ Koenigs data appear together in §3,
we write $(L, \lambda_3, \psi_3, \varphi_3, R_3)$ at rank $3$ and $(p_0, p_1, \lambda_5, \mu, \psi_5, \varphi_5, R_5)$
at rank $4$.

---

## 1. Exact domain, regime structure, and endpoint singularities of $T_q(x, x)$

### 1.1 Classical $q = 1$: domain and Regime-B obstruction

**Theorem 1.1 (exact real domain of regular $T_1(x, x)$) [PROVED].** Let $f_{1,x}(y) = x^y$ on $X$.
1. **(Regime (A): $1 < x < e^{1/e}$.)** $f_{1,x}$ has attracting fixed point $L(x) = e^{-W_0(-\ln x)} \in (1, e)$
   with positive multiplier $\lambda(x) = L(x)\ln x = -W_0(-\ln x) \in (0, 1)$ and immediate basin
   $J_x = (0, L_2(x))$ ($L_2(x) = e^{-W_{-1}(-\ln x)} > e$). Regular (Koenigs/Szekeres) tetration
   $T_1(x, h) = \psi_x^{-1}(\lambda(x)^h \psi_x(1))$ is real-analytic jointly in $(x, h)$ on
   $\{(x, h) : 1 < x < e^{1/e},\ h > -1\}$. In particular $x \mapsto T_1(x, x)$ is real-analytic on
   $(1, e^{1/e})$, satisfies the strict sandwich
   $$\boxed{\ 1 \;<\; x \;=\; T_1(x, 1) \;<\; T_1(x, x) \;<\; T_1(x, 2) \;=\; x^x \;<\; L(x) \;<\; e\ }$$
   for all $x \in (1, e^{1/e})$, and extends continuously to $x = 1^+$ with $T_1(1^+, 1^+) = 1$. Consequently
   $\int_1^{e^{1/e}} T_1(x, x)\,dx$ is a proper convergent integral satisfying
   $$\frac{e^{2/e} - 1}{2} \;<\; \int_1^{e^{1/e}} T_1(x, x)\,dx \;<\; \int_1^{e^{1/e}} x^x\,dx.$$
2. **(Regime (B): $e^{-e} < x < 1$ — strict non-reality.)** Here $L(x) = e^{-W_0(-\ln x)} \in (1/e, 1)$ is
   attracting with **negative** multiplier $\lambda(x) = L(x)\ln x = -W_0(-\ln x) \in (-1, 0)$, and $1$ lies
   in the attracting basin $J_x$. The unique holomorphic Koenigs germ $\psi_x$ at $L(x)$ ($\psi_x(L) = 0$,
   $\psi_x'(L) = 1$, $\psi_x \circ f_{1,x} = \lambda \psi_x$) is real-valued on $J_x \cap X$ with
   $\psi_x'(y) > 0$ everywhere on $J_x \cap X$ and $\psi_x(1) > 0$. For any fixed branch $k \in \mathbb Z$
   of $\lambda(x)^x = |\lambda(x)|^x e^{i(2k+1)\pi x}$,
   $$\operatorname{Im}\!\bigl(\lambda(x)^x\,\psi_x(1)\bigr)
     = |\lambda(x)|^x\,\psi_x(1)\,\sin\!\bigl((2k+1)\pi x\bigr),$$
   which is nonzero for **every** $x \in (e^{-e}, 1)$ on the principal branches $k \in \{0, -1\}$ (since
   $\pm x \in (-1, 1)\setminus\{0\}$), and for general $k \in \mathbb Z$ vanishes only on the finite discrete
   set $\frac{1}{2k+1}\mathbb Z \cap (e^{-e}, 1)$. Hence **no** continuous branch yields a real-valued Koenigs
   $T_1(x, x) \in J_x \cap X$ on any open subinterval of $(e^{-e}, 1)$, and the principal Koenigs value is
   strictly non-real at every $x \in (e^{-e}, 1)$. Moreover, no continuous real solution of $T(h+1) = x^{T(h)}$
   with $T(0) = 1$ can avoid $L(x)$ (by the intermediate value theorem, $\psi_x(T(h+1)) = \lambda(x)\psi_x(T(h))$
   reverses sign on $[0, 1]$).
3. **(Period-doubling wall and Kneser regime.)** At $x = e^{-e}$, $\lambda(e^{-e}) = -1$ ($L = 1/e$), and for
   $0 < x < e^{-e}$ the fixed point $L(x)$ is repelling ($\lambda < -1$) while $f_{1,x}^{\circ 2}$ acquires a
   stable $2$-cycle (`strip34.tex` Thm. `thm:aminus`, Rem. `prop:period-doubling`). For $x > e^{1/e}$,
   $f_{1,x}$ has no real fixed point (`strip34.tex` Thm. `thm:aplus`), so Koenigs linearization is unavailable;
   the real-analytic extension of $x \uparrow\uparrow x$ to $(e^{1/e}, \infty)$ requires Kneser's complex-fixed-point
   construction (`strip34.tex` Rem. `rem:strip34-open`(b)), outside the Koenigs scope.

*Proof.* (1) Joint real-analyticity is `super_root_path.md` Lemma 2.3 (applied at $q = 1$, justified by
`tetration_derivatives.md` §C.0). Since $1 < x < e^{1/e} < 2$ and $h \mapsto T_1(x, h)$ is strictly increasing
with range $(0, L(x))$ (`third_strip.md` Props. 2.5(4), 2.6(3)), applying $T_1(x, \cdot)$ to $1 < x < 2 < \infty$
gives $x < T_1(x, x) < x^x < L(x) < e$. Squeezing as $x \downarrow 1^+$ gives $T_1(1^+, 1^+) = 1$, and boundedness
plus continuity on $(1, e^{1/e})$ gives proper integrability and the integral bounds.
(2) On $(e^{-e}, 1)$, $C_1(x) = \ln x \in (-e, 0)$, so $-W_0(-\ln x) \in (-1, 0)$ (since $W_0$ maps $(0, e)$
bijectively onto $(0, 1)$). Since $f_{1,x}$ is real on $X$, uniqueness of the holomorphic Koenigs germ gives
$\overline{\psi_x(\bar z)} = \psi_x(z)$, so $\psi_x$ is real on $J_x \cap X$. Because $f_{1,x}'(y) = x^y \ln x < 0$
everywhere on $X$, $(f_{1,x}^{\circ n})'$ has sign $(-1)^n = \operatorname{sign}(\lambda^n)$, so differentiating
$\psi_x(y) = \lambda^{-n}\psi_x(f_{1,x}^{\circ n}(y))$ gives $\psi_x'(y) > 0$ on $J_x \cap X$. Since
$1 > L(x)$ (as $f_{1,x}(1) = x < 1$ and $f_{1,x}$ decreases), $\psi_x(1) > \psi_x(L(x)) = 0$. Since
$\psi_x$ maps $J_x \cap X$ into $\mathbb R$, any real $y \in J_x \cap X$ solving $\psi_x(y) = \lambda(x)^x\psi_x(1)$
would require $\operatorname{Im}(\lambda(x)^x\psi_x(1)) = 0$, i.e. $\sin((2k+1)\pi x) = 0$. For $k \in \{0, -1\}$
this never occurs on $(e^{-e}, 1) \subset (0, 1)$; for general $k \in \mathbb Z$ it occurs only at the finite set
$\frac{1}{2k+1}\mathbb Z \cap (e^{-e}, 1)$. (While at an odd-denominator rational $x = p/r \in (e^{-e}, 1)$ the
choice $k = (r-1)/2$ yields a real value, $k$ depends on $r$ and gives no continuous branch on any subinterval.)
For the last clause, if $T$ is a continuous real solution of $T(h+1) = x^{T(h)}$ with $T(0) = 1$ and values in
$J_x \cap X$, then $\psi_x(T(1)) = \lambda(x)\psi_x(1) < 0 < \psi_x(1) = \psi_x(T(0))$, so by the intermediate
value theorem $\psi_x(T(h_0)) = 0$, i.e. $T(h_0) = L(x)$ for some $h_0 \in (0, 1)$.
(3) Immediate from `strip34.tex` Thms. `thm:aplus`, `thm:aminus`. $\blacksquare$

---

### 1.2 Exact $x \to 1^+$ asymptotic expansion and $C^2 \setminus C^3$ regularity of $T_1(x, x)$

As $x = 1 + \varepsilon \downarrow 1^+$, the multiplier $\lambda(1+\varepsilon) = \varepsilon + \frac{1}{2}\varepsilon^2 + \cdots$
vanishes, so the naive Schröder expansion degenerates at $\lambda = 0$. Rescaling by $t := \ln x$ removes the
degeneracy completely and makes the Koenigs functions jointly holomorphic at $\lambda = 0$.

**Lemma 1.2 (holomorphic rescaled Koenigs functions at $\lambda = 0$) [PROVED].** For $x \in (1, e^{1/e})$,
put $t := \ln x > 0$, $\lambda := -W_0(-t) \in (0, 1)$, $L := \lambda/t \in (1, e)$, and define
$$H_\lambda(v) := t\,\psi_x\!\left(L + \frac{v}{t}\right), \qquad
  G_\lambda(z) := t\left(\psi_x^{-1}\!\left(\frac{z}{t}\right) - L\right).$$
Then:
1. $H_\lambda$ and $G_\lambda = H_\lambda^{-1}$ satisfy the $t$-free functional equations
   $$H_\lambda\!\bigl(\lambda(e^v - 1)\bigr) = \lambda\,H_\lambda(v), \qquad
     G_\lambda(\lambda z) = \lambda\bigl(e^{G_\lambda(z)} - 1\bigr), \qquad
     H_\lambda(0) = G_\lambda(0) = 0, \quad H_\lambda'(0) = G_\lambda'(0) = 1.$$
2. For every $R > 0$ there exists $\delta(R) > 0$ such that $(\lambda, v) \mapsto H_\lambda(v)$ extends to a
   **jointly holomorphic** function on $\{|\lambda| < \delta(R)\} \times \{|v| < R\}$, with $H_0(v) = e^v - 1$
   and $\lambda$-expansion (writing $w := e^v - 1$):
   $$H_\lambda(v) = w + \frac{\lambda}{2} w^2 + \frac{\lambda^2}{6}(w^3 + 3w^2)
     + \frac{\lambda^3}{24}(w^4 + 12w^3 + 12w^2)
     + \frac{\lambda^4}{120}(w^5 + 35w^4 + 80w^3 + 60w^2) + O(\lambda^5).$$
3. Consequently $(\lambda, z) \mapsto G_\lambda(z)$ extends **jointly holomorphically** to a polydisc
   $\{|\lambda| < \delta_0\} \times \{|z| < r_0\}$ around $(0, 0)$, with $G_0(z) = \ln(1 + z)$ and
   $$G_\lambda(z) = z - \frac{1}{2(1-\lambda)}\,z^2 + O(z^3).$$

*Proof.* (1) Since $f_{1,x}(L + w) - L = L(e^{tw} - 1)$ and $Lt = \lambda$, setting $v = tw$ yields
$t(f_{1,x}(L + v/t) - L) = \lambda(e^v - 1) =: \tilde f_\lambda(v)$. The Schröder equation
$\psi_x(f_{1,x}(y)) = \lambda\psi_x(y)$ and its inverse $\psi_x^{-1}(\lambda u) = f_{1,x}(\psi_x^{-1}(u))$
immediately conjugate to the stated equations for $H_\lambda$ and $G_\lambda$.

(2) Define $H_{\lambda, 1}(v) := e^v - 1$ and, recursively for $n \ge 1$,
$$H_{\lambda, n+1}(v) := \frac{\exp\!\bigl(\lambda^n H_{\lambda, n}(v)\bigr) - 1}{\lambda^n}
  = \sum_{k=1}^{\infty} \frac{\lambda^{n(k-1)}}{k!}\,H_{\lambda, n}(v)^k.$$
Each $H_{\lambda, n}$ is **entire** in $(\lambda, v) \in \mathbb C^2$ (the removable division by $\lambda^n$
cancels identically), and for real $\lambda \in (0, 1)$, induction gives
$H_{\lambda, n}(v) = \lambda^{-n}\tilde f_\lambda^{\circ n}(v)$, whose limit as $n \to \infty$ is $H_\lambda(v)$.
Fix $R > 0$, let $M_1 := \sup_{|v|\le R} |e^v - 1| = e^R - 1$, and choose $\delta \in (0, 1/2)$ so small that
$2\delta M_1 \le 1/2$ and $4 M_1 \delta/(1-\delta) \le 1$. Using $|e^\zeta - 1 - \zeta| \le |\zeta|^2$ for
$|\zeta| \le 1$, induction on $n \ge 1$ shows that on $\{|\lambda| \le \delta\} \times \{|v| \le R\}$ one has
$|H_{\lambda, n}(v)| \le 2 M_1$ and
$$|H_{\lambda, n+1}(v) - H_{\lambda, n}(v)| \le |\lambda|^n\,|H_{\lambda, n}(v)|^2 \le 4 M_1^2\,|\lambda|^n,$$
since $\sum_{j=1}^{n-1} 4 M_1^2 \delta^j \le 4 M_1^2 \delta/(1-\delta) \le M_1$. Thus $H_{\lambda, n}$ converges
uniformly on $\{|\lambda| \le \delta\} \times \{|v| \le R\}$, so its limit $H_\lambda(v)$ is jointly holomorphic
by Weierstrass's theorem. Because $H_{\lambda, n+1} - H_{\lambda, n} = O(\lambda^n)$, the $\lambda^d$ coefficient
for $d \le 4$ is read off identically from $H_{\lambda, 5}$ (verified in SymPy, `verify_pentation_antideriv.py` §1).

(3) Since $H_0(v) = e^v - 1$ has $H_0(0) = 0$ and $H_0'(0) = 1 \neq 0$, the holomorphic inverse function theorem
yields a jointly holomorphic inverse $G_\lambda(z)$ near $(0, 0)$ with $G_0(z) = \ln(1+z)$. Comparing $z^2$ in
$G_\lambda(\lambda z) = \lambda(e^{G_\lambda(z)} - 1)$ gives $\tilde c_2 \lambda^2 = \lambda(\tilde c_2 + 1/2)$,
i.e. $\tilde c_2 = -1/(2(1-\lambda))$. $\blacksquare$

**Theorem 1.3 (exact $x \to 1^+$ asymptotic expansion and $C^2 \setminus C^3$ regularity of $T_1(x, x)$) [PROVED].**
Put $x = 1 + \varepsilon$ ($\varepsilon > 0$ small).
1. **(Convergent holomorphic data.)** The quantities $t(\varepsilon) = \ln(1+\varepsilon)$,
   $\lambda(\varepsilon) = -W_0(-t)$, $L(\varepsilon) = \lambda/t$, and $\psi_{1+\varepsilon}(1)$ all extend
   holomorphically across $\varepsilon = 0$, with Taylor series
   $$\begin{aligned}
     \lambda(1+\varepsilon) &= \varepsilon + \frac{1}{2}\varepsilon^2 + \frac{5}{6}\varepsilon^3
       + \frac{13}{12}\varepsilon^4 + \frac{28}{15}\varepsilon^5 + \frac{187}{60}\varepsilon^6 + O(\varepsilon^7), \\
     L(1+\varepsilon) &= 1 + \varepsilon + \varepsilon^2 + \frac{3}{2}\varepsilon^3
       + \frac{7}{3}\varepsilon^4 + 4\varepsilon^5 + \frac{283}{40}\varepsilon^6 + O(\varepsilon^7), \\
     \psi_{1+\varepsilon}(1) &= -\varepsilon - \varepsilon^2 - \varepsilon^3 - \frac{13}{12}\varepsilon^4
       - \varepsilon^5 + \frac{1747}{360}\varepsilon^6 + O(\varepsilon^7).
   \end{aligned}$$
2. **(Exact diagonal expansion.)** As $\varepsilon \to 0^+$,
   $$\boxed{\begin{aligned}
     T_1(1+\varepsilon, 1+\varepsilon)
       &= 1 + \varepsilon - \varepsilon^3\ln\varepsilon
        - \left(\frac{1}{2}\ln^2\varepsilon + \frac{3}{2}\ln\varepsilon + \frac{1}{2}\right)\varepsilon^4 \\
       &\quad - \left(\frac{1}{6}\ln^3\varepsilon + \frac{3}{4}\ln^2\varepsilon
        + \frac{17}{6}\ln\varepsilon + \frac{35}{24}\right)\varepsilon^5
        + O\!\bigl(\varepsilon^6 (\ln\varepsilon)^4\bigr).
   \end{aligned}}$$
   In particular, both the $\varepsilon^2$ term **and** the naive $\varepsilon^2\ln\varepsilon$ term vanish
   identically.
3. **(Exact regularity: $C^2 \setminus C^3$ at $1^+$.)** The function $x \mapsto T_1(x, x)$ is **$C^2$** on
   $[1, e^{1/e})$, with right-sided derivatives
   $$T_1(1^+, 1^+) = 1, \qquad
     \left.\frac{d}{dx}T_1(x, x)\right|_{x=1^+} = 1, \qquad
     \left.\frac{d^2}{dx^2}T_1(x, x)\right|_{x=1^+} = 0,$$
   and **fails to be $C^3$ at $1^+$**: as $\varepsilon \to 0^+$,
   $$\frac{d^3}{dx^3} T_1(1+\varepsilon, 1+\varepsilon)
     = -6\ln\varepsilon - 11 + O\!\bigl(\varepsilon(\ln\varepsilon)^2\bigr) \longrightarrow +\infty.$$
4. **(Antiderivative regularity: $C^3 \setminus C^4$ at $1^+$.)** The antiderivative
   $F_1(x) := \int_1^x T_1(s, s)\,ds$ is $C^3 \setminus C^4$ at $1^+$, with exact expansion
   $$\begin{aligned}
     F_1(1+\varepsilon)
       &= \varepsilon + \frac{1}{2}\varepsilon^2
        + \left(\frac{1}{16} - \frac{1}{4}\ln\varepsilon\right)\varepsilon^4
        - \left(\frac{1}{10}\ln^2\varepsilon + \frac{13}{50}\ln\varepsilon + \frac{6}{125}\right)\varepsilon^5 \\
       &\quad - \left(\frac{1}{36}\ln^3\varepsilon + \frac{1}{9}\ln^2\varepsilon
        + \frac{47}{108}\ln\varepsilon + \frac{221}{1296}\right)\varepsilon^6
        + O\!\bigl(\varepsilon^7(\ln\varepsilon)^4\bigr).
   \end{aligned}$$

*Proof.* (1) By Lagrange inversion for $-W_0(-t) = \sum_{n\ge 1} \frac{n^{n-1}}{n!}t^n$ (convergent for $|t| < 1/e$)
and $t = \ln(1+\varepsilon)$ holomorphic near $\varepsilon = 0$, both $\lambda$ and $L = \lambda/t$ are holomorphic
at $\varepsilon = 0$ with the displayed series. Next, $v_0(\varepsilon) := t(1 - L) = t - \lambda = O(\varepsilon^2)$
is holomorphic at $\varepsilon = 0$. By Lemma 1.2(2), $z_0(\varepsilon) := t\,\psi_{1+\varepsilon}(1) = H_\lambda(v_0)$
is holomorphic at $\varepsilon = 0$ and vanishes to order $2$ (as $H_\lambda(v_0) = v_0 + O(v_0^2) = O(\varepsilon^2)$).
Dividing by $t = \varepsilon(1 + O(\varepsilon))$ gives holomorphy of $\psi_{1+\varepsilon}(1) = z_0/t$ at
$\varepsilon = 0$ with the displayed coefficients (checked symbolically in `verify_pentation_antideriv.py` §1).

(2) By Lemma 1.2(3), writing $G_\lambda(z) = z + z^2 \widehat G(\lambda, z)$ with $\widehat G$ jointly holomorphic
near $(0, 0)$, we have for all small $\varepsilon > 0$
$$T_1(1+\varepsilon, h) = L + \frac{1}{t} G_\lambda(\lambda^h z_0)
  = L + \lambda^h \psi_{1+\varepsilon}(1) + \frac{\lambda^{2h} z_0^2}{t}\,\widehat G(\lambda, \lambda^h z_0).$$
Evaluating at $h = 1$ (where $T_1(1+\varepsilon, 1) = 1+\varepsilon$) and subtracting from $h = 1+\varepsilon$ gives
the **exact identity**
$$T_1(1+\varepsilon, 1+\varepsilon)
  = (1+\varepsilon) + A(\varepsilon)\bigl(\lambda^\varepsilon - 1\bigr) + \bigl(R(\varepsilon) - R_1(\varepsilon)\bigr),
  \tag{1.1}$$
where $A(\varepsilon) := \lambda\,\psi_{1+\varepsilon}(1) = -\varepsilon^2 - \frac{3}{2}\varepsilon^3 - \frac{7}{3}\varepsilon^4 - \frac{7}{2}\varepsilon^5 + O(\varepsilon^6)$ is holomorphic at $\varepsilon = 0$, and
$$R(\varepsilon) := \frac{\lambda^2 z_0^2}{t}\,\lambda^{2\varepsilon}\widehat G(\lambda, \lambda^{1+\varepsilon}z_0), \qquad
  R_1(\varepsilon) := \frac{\lambda^2 z_0^2}{t}\,\widehat G(\lambda, \lambda z_0).$$
Since $\frac{\lambda^2 z_0^2}{t} = O(\varepsilon^5)$ is holomorphic at $\varepsilon = 0$ and
$\lambda^\varepsilon - 1 = e^{\varepsilon\ln\lambda} - 1 = O(\varepsilon\ln\varepsilon)$, we have
$$R(\varepsilon) - R_1(\varepsilon) = O(\varepsilon^5) \cdot O(\varepsilon\ln\varepsilon) = O(\varepsilon^6\ln\varepsilon).$$
Thus every term of $T_1(1+\varepsilon, 1+\varepsilon)$ through order $\varepsilon^5$ comes exclusively from
$(1+\varepsilon) + A(\varepsilon)(\lambda^\varepsilon - 1)$. Writing
$\ln\lambda = \ln\varepsilon + \ln(\lambda/\varepsilon) = \ln\varepsilon + \frac{1}{2}\varepsilon + \frac{17}{24}\varepsilon^2 + \frac{17}{24}\varepsilon^3 + O(\varepsilon^4)$,
expanding $\lambda^\varepsilon - 1 = \sum_{k=1}^4 \frac{\varepsilon^k(\ln\lambda)^k}{k!} + O(\varepsilon^5(\ln\varepsilon)^5)$,
and multiplying by $A(\varepsilon)$ yields the boxed expansion (the SymPy check independently verifies
$L + A + R_1 = 1 + \varepsilon + O(\varepsilon^7)$).

(3) Because (1.1) is an exact composition of holomorphic functions of $\varepsilon$ with
$u(\varepsilon) := \lambda^\varepsilon - 1 = \exp(\varepsilon\ln\varepsilon + \varepsilon\ln(\lambda/\varepsilon)) - 1$,
differentiating (1.1) up to three times is strictly justified by the product and chain rules:
$u' = \ln\varepsilon + 1 + O(\varepsilon(\ln\varepsilon)^2)$, $u'' = \varepsilon^{-1} + O((\ln\varepsilon)^2)$,
$u''' = -\varepsilon^{-2} + O(\varepsilon^{-1}\ln\varepsilon)$, while $R(\varepsilon) - R_1(\varepsilon)$ has
$k$-th derivative $O(\varepsilon^{6-k}(\ln\varepsilon)^{k+1}) \to 0$ for $k = 1, 2, 3$. Using
$A(\varepsilon) = -\varepsilon^2 - \frac{3}{2}\varepsilon^3 + O(\varepsilon^4)$ gives
$(Au)' = -3\varepsilon^2\ln\varepsilon - \varepsilon^2 + O(\varepsilon^3(\ln\varepsilon)^2) \to 0$,
$(Au)'' = -6\varepsilon\ln\varepsilon - 5\varepsilon + O(\varepsilon^2(\ln\varepsilon)^2) \to 0$, and
$(Au)''' = -6\ln\varepsilon - 11 + O(\varepsilon(\ln\varepsilon)^2) \to +\infty$, proving $C^2 \setminus C^3$.

(4) Termwise integration of (2) over $[0, \varepsilon]$ using
$\int_0^\varepsilon s^d (\ln s)^j\,ds = \varepsilon^{d+1}\sum_{r=0}^j \frac{(-1)^r j!}{(j-r)!(d+1)^{r+1}}(\ln\varepsilon)^{j-r}$
yields the expansion of $F_1(1+\varepsilon)$; since $F_1'(x) = T_1(x, x)$ is $C^2 \setminus C^3$ at $1^+$,
$F_1$ is $C^3 \setminus C^4$ at $1^+$. $\blacksquare$

**Remark 1.3a (why the $\varepsilon^2\ln\varepsilon$ term cancels).** Although $\lambda(1+\varepsilon)^{1+\varepsilon} = \varepsilon + \varepsilon^2\ln\varepsilon + \cdots$ has an $\varepsilon^2\ln\varepsilon$ branch term,
in $T_1(x, x) = \psi_x^{-1}(\lambda^x \psi_x(1))$ it is multiplied by $\psi_{1+\varepsilon}(1) = -\varepsilon + O(\varepsilon^2)$,
which vanishes at $\varepsilon = 0$ because the base point $1$ collides with the fixed point $L(1) = 1$. That extra
factor of $-\varepsilon$ shifts the first non-analytic term from $\varepsilon^2\ln\varepsilon$ to $-\varepsilon^3\ln\varepsilon$,
upgrading the regularity of $T_1(x, x)$ at $1^+$ from $C^1 \setminus C^2$ to $C^2 \setminus C^3$.

---

### 1.3 Deformed $q \in (0, 1)$: real-analytic regularization across $x = 1$, left-endpoint cusp, and integral limits

**Theorem 1.4 (regularization of $T_q(x, x)$ across $x = 1$ and exact derivatives) [PROVED].** Fix $q \in (0, 1)$.
1. The diagonal $x \mapsto T_q(x, x)$ is **real-analytic on the entire Regime-(A) interval $(e_q, a_+(q))$** —
   in particular real-analytic **across $x = 1$** — and agrees with $T^{(4)}_q(x, 2)$ on $(1, a_+(q))$.
2. At $a = 1$, for every real height $h \in \mathbb R$,
   $$\boxed{\ \partial_a T_q(1, h) = \frac{1 - (1 - q)^h}{q}\ }.$$
3. Consequently, at $x = 1$,
   $$\boxed{\ T_q(1, 1) = 1, \qquad
     \left.\frac{d}{dx}T_q(x, x)\right|_{x=1} = 1, \qquad
     \left.\frac{d^2}{dx^2}T_q(x, x)\right|_{x=1} = \frac{2(1-q)}{q}\ln\!\left(\frac{1}{1-q}\right) > 0\ }.$$
   As $q \to 0^+$, $\frac{d^2}{dx^2}T_q(x, x)\big|_{x=1} \to 2 = (x^x)''\big|_{x=1}$; as $q \to 1^-$,
   $\frac{d^2}{dx^2}T_q(x, x)\big|_{x=1} \to 0 = T_1''(1^+)$ (matching Theorem 1.3(3)).

*Proof.* (1) For $q \in (0, 1)$, $e_q < 1 < a_+(q)$ and $\lambda(q, 1) = 1 - q \in (0, 1)$ (`third_strip.md` Prop. 1.3,
Cor. 1.4). By `super_root_path.md` Lemma 2.3, $(a, h) \mapsto T_q(a, h)$ is jointly real-analytic on the open set
$\{(a, h) : e_q < a < a_+(q),\ \lambda_a^h \psi_a(1) \in \psi_a(J_a)\}$, which contains
$\{(x, x) : e_q < x < a_+(q)\}$ because $x > 0$ lies in the $h$-domain for every $x \in (e_q, a_+(q))$
(`third_strip.md` Prop. 2.5(1)). Composing with $x \mapsto (x, x)$ yields real-analyticity on $(e_q, a_+(q))$.
On $(1, a_+(q))$, $T_q(x, x) = g_x(x) = T^{(4)}_q(x, 2)$ by `tetration_derivatives.md` Prop. C.4(2).

(2) Put $a = 1 + \delta$ ($\delta$ small). From $\frac{\ln L}{L} = C_q(a) = \alpha(a-1) + \ln a = \frac{1}{q}\delta + O(\delta^2)$
we get $L(1+\delta) = 1 + \frac{\delta}{q} + O(\delta^2)$, while $\lambda(1+\delta) = (1-q) + O(\delta)$.
Since $\psi_a(L(a)) = 0$, $\psi_a'(L(a)) = 1$, and $(a, y) \mapsto \psi_a(y)$ is smooth near $(1, 1)$,
$\psi_{1+\delta}(1) = (1 - L(1+\delta)) + O(\delta^2) = -\frac{\delta}{q} + O(\delta^2)$. Applying
$\psi_a^{-1}(u) = L(a) + u + O(u^2)$ to $u = \lambda_a^h \psi_a(1) = O(\delta)$ gives
$$T_q(1+\delta, h) = L(1+\delta) + \lambda(1+\delta)^h \psi_{1+\delta}(1) + O(\delta^2)
  = 1 + \frac{1 - (1-q)^h}{q}\,\delta + O(\delta^2),$$
giving $\partial_a T_q(1, h) = (1 - (1-q)^h)/q$.

(3) Since $T_q(1, h) \equiv 1$ and $T_q(a, 1) \equiv a$ (`third_strip.md` Prop. 2.6(1)), we have
$\partial_h T_q(1, 1) = \partial_{hh} T_q(1, 1) = 0$ and $\partial_a T_q(1, 1) = 1$, $\partial_{aa} T_q(1, 1) = 0$.
Therefore $\frac{d}{dx}T_q(x, x)\big|_{x=1} = \partial_a T_q(1, 1) + \partial_h T_q(1, 1) = 1$, and
$$\left.\frac{d^2}{dx^2}T_q(x, x)\right|_{x=1} = 2\,\partial_{ah}T_q(1, 1)
  = 2\left.\frac{\partial}{\partial h}\frac{1 - (1-q)^h}{q}\right|_{h=1}
  = \frac{2(1-q)}{q}\ln\!\left(\frac{1}{1-q}\right) > 0.$$
(Independent check via `base_monotonicity.md` Thm. 4.1: differentiating $\partial_h T_q = V_a(T_q)$ in $a$ at
$(1, 1)$ gives $\partial_{ah}T_q(1, 1) = D(1) + V_1'(1)\partial_a T_q(1, 1) = \frac{-\ln(1-q)}{q} + \ln(1-q)
= -\frac{1-q}{q}\ln(1-q)$.) The two endpoint limits are elementary: $\frac{1-q}{q}\ln\frac{1}{1-q} \to 1$ as
$q \to 0^+$ and $\to 0$ as $q \to 1^-$. $\blacksquare$

**Theorem 1.5 (left-endpoint cusp at $x \downarrow e_q^+$, sandwiches, and deformed integral limits) [PROVED, except (4) CONDITIONAL].**
Fix $q \in (0, 1)$.
1. **(Hölder-$e_q$ cusp at $x = e_q^+$ and discharge of `super_root_path.md` Thm. 3.1(1) for $0 < h < 1$.)**
   Writing $x = e_q + \delta$ ($\delta > 0$ small), one has $\lambda(q, e_q + \delta) = \delta + O(\delta^2)$,
   $\psi_x(1) = (1 - e_q) + O(\delta)$, and $|\psi_x(L+w) - w| = O(\delta |w|^2)$ uniformly on $|w| \le 1$.
   Hence for every fixed $h > 0$, $\lim_{a\downarrow e_q^+} T_q(a, h) = e_q$, and along the diagonal
   $$\boxed{\ T_q(e_q + \delta, e_q + \delta) = e_q + (1 - e_q)\,\delta^{e_q}
     + O\!\bigl(\delta^{e_q + 1}\ln(1/\delta)\bigr) + O(\delta) \longrightarrow e_q\ }
     \qquad (\delta \to 0^+).$$
   Since $e_q \in (0, 1)$, $T_q(x, x)$ is continuous at $e_q^+$ with vertical tangent $+\infty$.
2. **(Global sandwiches.)**
   $$e_q < x < T_q(x, x) < 1 \quad \bigl(x \in (e_q, 1)\bigr), \qquad
     1 < x < T_q(x, x) < M_q(x, x) < L(q, x) < e \quad \bigl(x \in (1, a_+(q))\bigr).$$
   In particular both deformed pentation integrals $I_{\mathrm{lo}}(q) := \int_{e_q}^1 T_q(x, x)\,dx$ and
   $I_{\mathrm{hi}}(q) := \int_1^{a_+(q)} T_q(x, x)\,dx$ are proper finite integrals.
3. **(Proved endpoint limits.)**
   $$\begin{aligned}
     I_{\mathrm{lo}}(q) &= (1 - e_q) + O\bigl((1-e_q)^2\bigr) = (1 - q) + O\bigl((1-q)^2\bigr) \longrightarrow 0
       && (q \to 1^-), \\
     I_{\mathrm{hi}}(q) &= \frac{q}{e} + O(q^2) \longrightarrow 0
       && (q \to 0^+), \\
     \lim_{q\to 1^-} I_{\mathrm{hi}}(q) &= \int_1^{e^{1/e}} T_1(x, x)\,dx
       && \text{(Dominated Convergence)}.
   \end{aligned}$$
4. **(Deformed pentation sophomore's dream — [CONDITIONAL on `third_strip.md` Prop. 5.3; NUMERICAL].)**
   Conditionally on pointwise convergence $T_q(x, x) \to x^x$ on $(0, 1)$ as $q \to 0^+$ (`third_strip.md` Prop. 5.3),
   dominated convergence (via $0 < T_q(x, x) < 1$ on $(e_q, 1)$ and $e_q \to 0^+$) yields
   $$\lim_{q\to 0^+} \int_{e_q}^1 T_q(x, x)\,dx \;=\; \int_0^1 x^x\,dx \;=\; \sum_{n=1}^{\infty} \frac{(-1)^{n+1}}{n^n}
     \;=\; 0.7834305107121344\ldots$$
   Thus $I_{\mathrm{lo}}(q)$ provides a real-analytic deformation of the classical sophomore's dream at rank $4+q$
   that has **no** real classical Koenigs counterpart on $(0, 1)$ (Theorem 1.1(2)).

*Proof.* (1) Put $c := \Phi_q(x) = \Phi_q'(e_q)\delta + O(\delta^2) > 0$. From $\Phi_q(L) = c L$ we get
$L = e_q + \frac{e_q}{\Phi_q'(e_q)}c + O(c^2) = e_q + e_q\delta + O(\delta^2)$, and
$$\lambda = \frac{\Phi_q(x)}{\Phi_q'(L)} = \frac{\Phi_q'(e_q)\delta + O(\delta^2)}{\Phi_q'(e_q) + O(\delta)}
  = \delta + O(\delta^2).$$
On the fixed complex disc $|w| \le 1$, $c(L+w)$ stays in a shrinking disc around $0$ on which $\Phi_q^{-1}$ is
holomorphic with uniformly bounded derivatives; hence $|f_{q,x}(L+w) - L - \lambda w| \le M c^2 |w|^2$ for a
$q$-dependent constant $M$ independent of small $\delta$. In the Koenigs convergence estimate (`third_strip.md` §2.2
/ `tower_integrals.md` Prop. 3.3), take $K = M c^2 = O(\delta^2)$, $\theta = 2\lambda$, and fixed radius $r = 1$:
for $\delta$ small enough that $\lambda < 1/4$ and $K \cdot 1 \le \lambda = \theta - \lambda$, we have
$\theta^2/\lambda = 4\lambda < 1$ and $K^* = \frac{K}{\lambda}(1 - 4\lambda)^{-1} = O(\delta)$, giving
$$|\psi_x(L+w) - w| \le K^* |w|^2 = O(\delta)|w|^2 \qquad (|w| \le 1),$$
and by Rouché (`tower_integrals.md` Prop. 3.3) $\psi_x^{-1}(u) = L + u + O(\delta|u|^2)$ on $|u| \le 1/2$.
Since $f_{q,x}(1) = x$, $\Phi_q(x) - \Phi_q(L) = c(1 - L)$ gives $x - L = \lambda(1 - e_q) + O(\delta^2)$, so
$$\psi_x(1) = \lambda^{-1}\psi_x(x) = \lambda^{-1}\bigl((x - L) + O(\delta(x - L)^2)\bigr) = (1 - e_q) + O(\delta).$$
Therefore, for any fixed $h > 0$, $\lambda^h \psi_x(1) = (1 - e_q)\delta^h(1 + O(\delta)) \to 0$, so
$T_q(e_q + \delta, h) = L + \lambda^h \psi_x(1) + O(\delta \lambda^{2h}) \to e_q$. Setting $h = e_q + \delta$ and
using $\lambda^{e_q + \delta} = \delta^{e_q}\bigl(1 + O(\delta\ln(1/\delta))\bigr)$ yields the boxed expansion
(noting $L - e_q = O(\delta)$).

(2) For $x \in (e_q, 1)$, $h \mapsto T_q(x, h)$ is strictly decreasing (`third_strip.md` Prop. 2.6(3)), so
$0 < x < 1 \implies 1 = T_q(x, 0) > T_q(x, x) > T_q(x, 1) = x > e_q$. For $x \in (1, a_+(q))$, $h \mapsto T_q(x, h)$
is strictly increasing and $1 < x < a_+(q) < e^{1/e} < 2$, so $x = T_q(x, 1) < T_q(x, x) < T_q(x, 2) = M_q(x, x) < L(q, x) < e$.

(3) From (2), $\frac{1 - e_q^2}{2} < I_{\mathrm{lo}}(q) < 1 - e_q$; since $e_q = e^{-W(\alpha)} = 1 - \alpha + O(\alpha^2)
= 1 - (1-q) + O((1-q)^2)$ as $q \to 1^-$, $1 - e_q^2 = 2(1-e_q) - (1-e_q)^2$, giving $I_{\mathrm{lo}}(q) = (1-e_q) + O((1-e_q)^2)$.
For $I_{\mathrm{hi}}(q)$ as $q \to 0^+$, $a_+(q) = 1 + \frac{q}{e} + O(q^2)$ (`third_strip.md` Prop. 5.1) and
$x < T_q(x, x) < M_q(x, x) < x^2$ on $(1, 2)$ (`tower_integrals.md` Thm. 2.6), so
$\frac{a_+^2 - 1}{2} < I_{\mathrm{hi}}(q) < \frac{a_+^3 - 1}{3}$, yielding $I_{\mathrm{hi}}(q) = \frac{q}{e} + O(q^2)$.
For $\lim_{q\to 1^-} I_{\mathrm{hi}}(q)$: every $x \in (1, e^{1/e})$ satisfies $x < a_+(q)$ for $q$ close enough
to $1$ (since $a_+(q) \uparrow e^{1/e}$), and `third_strip.md` Thm. 4.5 (with $[c, d] = [1, 2]$) gives
$T_q(x, x) \to T_1(x, x)$ pointwise on $(1, e^{1/e})$. Because $0 < \mathbf 1_{(1, a_+(q))}(x)\,T_q(x, x) < e$,
Lebesgue's dominated convergence theorem yields $\lim_{q\to 1^-} I_{\mathrm{hi}}(q) = \int_1^{e^{1/e}} T_1(x, x)\,dx$.

(4) Identical dominated convergence on $(0, 1)$ using $0 < \mathbf 1_{(e_q, 1)}(x)\,T_q(x, x) < 1$, $e_q \to 0^+$,
and the conditional hypothesis $T_q(x, x) \to x^x$. $\blacksquare$

---

## 2. Antiderivative structure, diagonal derivative, and transcendence analysis

### 2.1 The diagonal derivative in Koenigs/Abel coordinates

**Proposition 2.1 (diagonal derivative identity) [PROVED].** Let $q \in (0, 1]$ and
$x \in (e_q, a_+(q)) \setminus \{1\}$ (so $1 < x < e^{1/e}$ when $q = 1$). Let
$V_a(y) = \ln\lambda_a \cdot \psi_a(y)/\psi_a'(y)$ be the third-strip flow generator and
$D_a(y) := \partial_a V_a(y)$. Then
$$\boxed{\ \frac{d}{dx}T_q(x, x)
  = V_x\bigl(T_q(x, x)\bigr)\left[1 + \int_1^{T_q(x, x)} \frac{D_x(y)}{V_x(y)^2}\,dy\right]\ }. \tag{2.1}$$

*Proof.* We give two equivalent proofs.
*(Abel proof.)* On the forward orbit between $1$ and $L(x)$, $V_x$ has constant nonzero sign ($\operatorname{sign}(1-L(x))$
with opposite sign to $\ln\lambda_x < 0$: $V_x > 0$ for $x > 1$, $V_x < 0$ for $x < 1$), and the normalized Abel
function $\alpha_a(y) := \int_1^y \frac{dt}{V_a(t)}$ satisfies $\alpha_a(T_q(a, h)) = h$. Hence $y(x) := T_q(x, x)$
solves the implicit identity $\alpha_x(y(x)) = x$. Differentiating in $x$ (justified by joint real-analyticity,
`super_root_path.md` Lemma 2.3) gives
$$1 = (\partial_a\alpha_x)\bigl(y(x)\bigr) + \frac{y'(x)}{V_x(y(x))}
  = -\int_1^{y(x)} \frac{D_x(t)}{V_x(t)^2}\,dt + \frac{y'(x)}{V_x(y(x))},$$
which rearranges to (2.1).
*(Variation-of-constants check.)* In `super_root_path.md` Prop. 2.6,
$E_a(\tau, h) = \exp\int_\tau^h V_a'(T_q(a, \sigma))\,d\sigma = \frac{V_a(T_q(a, h))}{V_a(T_q(a, \tau))}$
(since $\partial_\sigma \ln|V_a(T_q(a, \sigma))| = V_a'(T_q(a, \sigma))$), so substituting $y = T_q(a, \tau)$
($dy = V_a(y)\,d\tau$) converts $R(h) = \int_0^h D_a(T_q)E_a\,d\tau$ into
$\partial_a T_q(a, h) = V_a(T_q(a, h))\int_1^{T_q(a, h)} \frac{D_a(y)}{V_a(y)^2}\,dy$. Adding
$\partial_h T_q(x, x) = V_x(T_q(x, x))$ yields (2.1). $\blacksquare$

**Remark 2.2 (why no Koenigs change of variables linearizes $\int T_q(x, x)\,dx$).** In the fixed-base height
integrals $\int_0^h T_q(a, \tau)\,d\tau$ (`tower_integrals.md` Thm. 3.1) and $\int_0^y T^{(4)}_q(a, \tau)\,d\tau$
(Theorem 3.1 below), the base $a$ is frozen, so the single Koenigs substitution $u = \lambda^\tau\psi(1)$
transforms the integral into $\frac{1}{\ln\lambda}\int \psi^{-1}(u)\,\frac{du}{u}$ and yields a convergent power
series. Along the diagonal $x \mapsto T_q(x, x)$, the Koenigs chart $\psi_x$ varies with the integration variable
$x$, injecting the non-local integral $\int_1^{T_q(x, x)} D_x(y)/V_x(y)^2\,dy$ into (2.1); integration by parts
$\int T_q(x, x)\,dx = x\,T_q(x, x) - \int x\,\frac{d}{dx}T_q(x, x)\,dx$ therefore cannot eliminate $\partial_a\psi_a$.

**Remark 2.3 (sign competition on $(e_q, 1)$).** On $(1, a_+(q))$, $\partial_h T_q(x, x) = V_x(T_q) > 0$, while
$\partial_a T_q(x, x) > 0$ is proved near $x = 1$ (`base_monotonicity.md` Thm. 4.1) and numerical throughout.
On $(e_q, 1)$, however, $\partial_h T_q(x, x) = V_x(T_q) < 0$ **opposes** $\partial_a T_q(x, x) > 0$. On our
numerical 9-point grid (§4.1), $T_q(x, x)$ is strictly increasing on $(e_q, 1)$ for $q \in \{0.1, 0.25, 0.5, 0.75\}$;
yet conditionally on `third_strip.md` Prop. 5.3 ($T_q(x, x) \to x^x$ as $q \to 0^+$), $T_q(x, x)$ **must** become
non-monotone on $(e_q, 1)$ for sufficiently small $q > 0$, since $T_q(e_q^+, e_q^+) = e_q \to 0$ while
$0.1^{0.1} \approx 0.7943 > e^{-1/e} \approx 0.6922 = (1/e)^{1/e}$.

---

### 2.2 Transcendence and non-elementarity analysis of $\int T_q(x, x)\,dx$

Recall that $\mathcal E$ denotes the differential field of elementary functions over $\mathbb C(x)$ (in Rosenlicht's
sense, `tower_integrals.md` §1.1), $\mathcal E(W)$ its closure under composition with Lambert $W$
(`inverse_structure.md` §5), and $\mathcal{DA}$ the differential field of differentially algebraic functions over
$\mathbb C(x)$ (functions satisfying a nontrivial algebraic ODE over $\mathbb C(x)$).

**Proposition 2.4 (what the $x = 1^+$ singularity proves — and what it does NOT prove) [PROVED].**
1. By Theorem 1.3(3)–(4), neither $T_1(x, x)$ nor $\int_1^x T_1(s, s)\,ds$ extends holomorphically, meromorphically,
   or as a finite Puiseux series (without logarithms) across $x = 1$.
2. **Singularity non-obstruction:** The presence of the logarithmic branch term $-\varepsilon^3\ln\varepsilon$
   (and indeed the entire $\varepsilon^k(\ln\varepsilon)^j$ transseries structure of $\lambda(1+\varepsilon)^{1+\varepsilon}$)
   does **not** by itself obstruct membership in $\mathcal E$ or $\mathcal E(W)$:
   - the elementary function $E(x) := x - (x-1)^3\ln(x-1) \in \mathcal E$ has the identical leading branch
     singularity and elementary antiderivative $\frac{1}{2}x^2 - \frac{1}{4}(x-1)^4\ln(x-1) + \frac{1}{16}(x-1)^4 \in \mathcal E$;
   - the factor $\lambda(x)^x = (-W_0(-\ln x))^x$ lies in $\mathcal E(W)$ and generates the same $\varepsilon^k(\ln\varepsilon)^j$
     log-power structure at $x = 1^+$.

*Proof.* Immediate from Theorem 1.3 and direct differentiation of $E$ and $(-W_0(-\ln x))^x$. $\blacksquare$

**Proposition 2.5 (differential-closure reduction) [PROVED].** Let $\mathcal C \in \{\mathcal E, \mathcal E(W), \mathcal{DA}\}$.
Then $\mathcal C$ is closed under $d/dx$; consequently, for every $q \in (0, 1]$,
$$T_q(x, x) \notin \mathcal C \;\Longrightarrow\; \int T_q(x, x)\,dx \notin \mathcal C.$$
In particular, if $T_q(x, x)$ is hypertranscendental (not in $\mathcal{DA}$), then its antiderivative is also
hypertranscendental (hence neither in $\mathcal E$ nor in $\mathcal E(W)$).

*Proof.* $\mathcal E$ is a differential field by definition; $\mathcal E(W)$ is closed under $d/dx$ because
$W'(z) = \frac{W(z)}{z(1+W(z))} \in \mathbb C(z, W(z))$ (chain rule); and $\mathcal{DA}$ is closed under $d/dx$
(if $P(x, y, y', \dots, y^{(k)}) = 0$ is a minimal-order algebraic ODE for $y$, then $y'$ satisfies the algebraic
ODE obtained by eliminating $y$ between $P = 0$ and $\frac{d}{dx}P = 0$, or directly by the fact that
$\operatorname{trdeg}_{\mathbb C(x)} \mathbb C(x, y, y', \dots) < \infty$ implies the same for the subfield
generated by $y', y'', \dots$). Thus $F \in \mathcal C$ with $F' = T_q(x, x)$ forces $T_q(x, x) \in \mathcal C$. $\blacksquare$

**Proposition 2.6 (growth obstruction in the Kneser regime $x > e^{1/e}$) [PROVED].** Let $\mathcal H_{\mathrm{elem}}$
denote the class of **real-elementary Hardy-field functions** at $+\infty$ (functions generated from $\mathbb R(x)$
by real algebraic operations and finitely many compositions with real $\exp$ and $\ln$ on some half-line $[B, \infty)$).
Let $f : (e^{1/e}, \infty) \to \mathbb R$ be **any** continuation of self-tetration satisfying $f(n) = n \uparrow\uparrow n$
for all integers $n \ge 2$ (in particular Kneser's real-analytic pentation diagonal). Then:
1. $f \notin \mathcal H_{\mathrm{elem}}$;
2. if $f \ge 0$ is nondecreasing for large $x$, then $\int_2^x f(s)\,ds \notin \mathcal H_{\mathrm{elem}}$.

*Proof.* By induction on the number $d$ of $\exp$-steps in a real-elementary tower over $\mathbb R(x)$, every
$g \in \mathcal H_{\mathrm{elem}}$ satisfies $|g(x)| \le \exp^{\circ(d+1)}(x)$ for all sufficiently large $x$
(indeed, if $u_1, \dots, u_m$ are bounded by $\exp^{\circ k}(x)$ for large $x$, then any rational function or
real algebraic function of $u_1, \dots, u_m$ is bounded by a polynomial in $\exp^{\circ k}(x)$ and hence by
$\exp^{\circ k}(2x) \le \exp^{\circ(k+1)}(x)$, and $\ln|u_i| \le |u_i|$, while $\exp(u_i) \le \exp^{\circ(k+1)}(x)$).
On the other hand, for every $K \ge 1$ and every integer $n \ge \max(3, K+2)$,
$f(n) = n \uparrow\uparrow n > e \uparrow\uparrow (K+2) > \exp^{\circ(K+1)}(n)$ (since $e^t > t$ and
$n \ge 3 \implies 3^n > e^n$, iterating $K+1$ times gives $n \uparrow\uparrow (K+2) > \exp^{\circ(K+1)}(n)$).
Thus $f$ cannot lie in $\mathcal H_{\mathrm{elem}}$. If $f \ge 0$ is eventually nondecreasing, then for large
integers $n$, $\int_2^{n+1} f(s)\,ds \ge \int_n^{n+1} f(s)\,ds \ge f(n) = n \uparrow\uparrow n$, so the same
growth bound excludes $\int_2^x f(s)\,ds$ from $\mathcal H_{\mathrm{elem}}$. $\blacksquare$

**Status of non-elementarity on the Koenigs window [OPEN].** On the Koenigs intervals $(1, e^{1/e})$ ($q = 1$)
and $(e_q, a_+(q))$ ($q < 1$), $T_q(x, x)$ is bounded by $e$, so growth arguments such as Proposition 2.6 do not
apply. Moreover, unlike integer-height power towers $x \uparrow\uparrow n \in K_{n-1}$ (`tower_integrals.md`
Thm. 1.10), where Rosenlicht–Liouville's theorem operates inside an explicit elementary tower, neither $T_q(x, x)$
nor the fixed-base Koenigs function $\psi_a$ is known to lie in an elementary or $\mathcal E(W)$ tower, and
Rosenlicht's Lemma 1.2 is unavailable (the exact obstruction already flagged in `tower_integrals.md` §1.5 and
Rem. 3.5). Consequently, the following remain **[OPEN]** in this repository:
- **(O-Diag-1)** Prove unconditionally that $x \mapsto T_1(x, x) \notin \mathcal E$ (or $\notin \mathcal E(W)$,
  or $\notin \mathcal{DA}$) on $(1, e^{1/e})$, and hence by Proposition 2.5 that $\int T_1(x, x)\,dx \notin \mathcal E$
  (resp. $\notin \mathcal E(W)$, $\notin \mathcal{DA}$).
- **(O-Diag-2)** Same question for deformed $T_q(x, x)$ on $(e_q, a_+(q))$ ($q \in (0, 1)$).

---

## 3. Fixed-base pentation height integral $\int_0^y T^{(4)}_q(a, \tau)\,d\tau$ (exact rank-5 Koenigs theory)

Throughout §3, fix $q \in (0, 1]$ and $1 < a < a_+(q)$ (upper half of Regime (A); $a_+(1) = e^{1/e}$). Recall
from `tetration_derivatives.md` Part C and `paper/sections/strip45.tex`:
- $g_a(x) := T_q(a, x)$ extends real-analytically to $\mathfrak D_a = (h_{\min} - 1, \infty)$ ($h_{\min} \le -1$,
  with equality iff $q = 1$), strictly increasing and strictly concave (`strip45.tex` Lem. `lem:height-map`);
- $g_a$ has exactly two hyperbolic fixed points $p_0 \in (h_{\min} - 1, h_{\min})$ (repelling, $\mu := g_a'(p_0) > 1$)
  and $p_1 \in (a, L)$ (attracting, $0 < \lambda_5 := g_a'(p_1) = V_a(p_1) < 1$), with immediate basin $J_5 = (p_0, \infty)$
  containing $1$;
- $\psi_5 : J_5 \to (-\infty, \lambda_5^{-1}\psi_5(L))$ is real-analytic, strictly increasing, strictly concave
  ($\psi_5'' < 0$, `pentation_concavity.md` Thm. 4.1), with $\psi_5(p_1) = 0$, $\psi_5'(p_1) = 1$,
  $\psi_5 \circ g_a = \lambda_5 \psi_5$, and $\psi_5(1) < 0$;
- $T^{(4)}_q(a, y) := \psi_5^{-1}(\lambda_5^y \psi_5(1))$ is a real-analytic, strictly increasing bijection
  $\mathbb R \to (p_0, p_1)$, with $T^{(4)}_q(a, 0) = 1$, $T^{(4)}_q(a, 1) = a$, $T^{(4)}_q(a, 2) = T_q(a, a)$,
  and flow generator $V^{(5)} = \ln\lambda_5 \cdot \psi_5/\psi_5' > 0$ on $(p_0, p_1)$.

### 3.1 The rank-5 Koenigs change of variables

**Theorem 3.1 (rank-5 Koenigs change of variables) [PROVED].** For every $q \in (0, 1]$, every $1 < a < a_+(q)$,
and **every** $y \in \mathbb R$ (with no domain restriction),
$$\boxed{\ \int_0^y T^{(4)}_q(a, \tau)\,d\tau
  = \frac{1}{\ln\lambda_5} \int_{\psi_5(1)}^{\lambda_5^{\,y}\psi_5(1)} \psi_5^{-1}(u)\,\frac{du}{u}
  = \int_1^{T^{(4)}_q(a, y)} \frac{x\,dx}{V^{(5)}(x)}\ }.$$

*Proof.* Put $u(\tau) := \lambda_5^\tau \psi_5(1)$. Since $\lambda_5 \in (0, 1)$ and $\psi_5(1) < 0$ (automatic
because $1 < a < p_1$), $u : \mathbb R \to (-\infty, 0)$ is a strictly increasing real-analytic bijection with
$u'(\tau) = (\ln\lambda_5)\,u(\tau) > 0$. Because $(-\infty, 0) \subset \psi_5(J_5) = (-\infty, \lambda_5^{-1}\psi_5(L))$,
for **every** $y \in \mathbb R$ the closed interval between $u(0) = \psi_5(1)$ and $u(y) = \lambda_5^y\psi_5(1)$
lies inside $(-\infty, 0) \subset \psi_5(J_5)$, avoiding $0$, and $\psi_5^{-1}$ is real-analytic on it. The
substitution rule gives
$$\int_0^y T^{(4)}_q(a, \tau)\,d\tau = \int_0^y \psi_5^{-1}\bigl(u(\tau)\bigr)\,d\tau
  = \frac{1}{\ln\lambda_5} \int_{u(0)}^{u(y)} \psi_5^{-1}(u)\,\frac{du}{u}.$$
Substituting $x = \psi_5^{-1}(u)$ ($u = \psi_5(x)$, $du/u = (\psi_5'(x)/\psi_5(x))\,dx = (\ln\lambda_5)\,dx/V^{(5)}(x)$)
gives the second equality. $\blacksquare$

### 3.2 Exact Taylor data, inverse Koenigs series, and radius bounds

Write $\varphi_5 := \psi_5^{-1}$ near $0$, with power series
$$\varphi_5(u) = p_1 + \sum_{m=1}^{\infty} c_m^{(5)} u^m, \qquad c_1^{(5)} = 1,$$
and let $R_5 > 0$ be its radius of convergence.

**Proposition 3.2 (rank-5 series coefficients and two-sided radius bounds) [PROVED].**
1. **(Exact Taylor coefficients of $g_a$ at $p_1$.)** Write $g_a(p_1 + w) = p_1 + \sum_{k=1}^{\infty} g_k w^k$.
   Whenever $|\psi_3(p_1)| < R_3$ (the radius of convergence of $\varphi_3 = \psi_3^{-1}$ at $0$, where
   $\varphi_3(v) = L + \sum_{m\ge 1} c_m^{(3)} v^m$), the coefficients $g_k$ admit the exact convergent series
   $$\boxed{\ g_k = \frac{(\ln\lambda_3)^k}{k!} \sum_{m=1}^{\infty} c_m^{(3)}\,m^k\,\psi_3(p_1)^m\ } \qquad (k \ge 1),$$
   whose $k = 1$ case recovers $g_1 = \lambda_5 = V_a(p_1)$ (`tetration_derivatives.md` Cor. C.2.1).
2. **(Triangular recursion and strict convexity.)** Comparing coefficients of $u^M$ in
   $\varphi_5(\lambda_5 u) = g_a(\varphi_5(u))$ yields
   $$\boxed{\ c_M^{(5)} = \frac{1}{\lambda_5^M - \lambda_5} \sum_{k=2}^{M} g_k\,
     \bigl[u^M\bigr]\!\left(\sum_{m\ge 1} c_m^{(5)} u^m\right)^k\ } \qquad (M \ge 2),$$
   well-posed since $0 < \lambda_5 < 1$. In particular, because $g_a''(p_1) < 0$,
   $$c_2^{(5)} = \frac{g_a''(p_1)}{2\lambda_5(\lambda_5 - 1)} > 0$$
   (matching the global strict convexity of $\varphi_5$ implied by $\psi_5'' < 0$, `pentation_concavity.md` Thm. 4.1).
3. **(Two-sided bounds on $R_5$.)** Choose a complex disc $|w| \le r_5$ on which $g_a(p_1 + \cdot)$ is holomorphic
   with $|g_a(p_1 + w) - p_1 - \lambda_5 w| \le K_5 |w|^2$, and fix $\theta_5 \in (\lambda_5, \sqrt{\lambda_5})$
   after shrinking $r_5$ so that $K_5 r_5 \le \theta_5 - \lambda_5$. With
   $K_5^* := \frac{K_5}{\lambda_5}(1 - \theta_5^2/\lambda_5)^{-1}$, one has
   $$\boxed{\ 0 \;<\; \frac{1}{2}\min\!\left(r_5,\ \frac{1}{2K_5^*}\right)
     \;\le\; R_5 \;\le\; \frac{\psi_5(L)}{\lambda_5} \;<\; \infty\ }.$$

*Proof.* (1) Since $g_a(p_1 + w) = \varphi_3(\lambda_3^{p_1 + w}\psi_3(1)) = \varphi_3(\psi_3(p_1)\,e^{w\ln\lambda_3})$,
when $|\psi_3(p_1)| < R_3$ there is $\rho > 0$ such that $|\psi_3(p_1)\,e^{w\ln\lambda_3}| < R_3$ for $|w| \le \rho$,
allowing termwise expansion $g_a(p_1 + w) = L + \sum_{m\ge 1} c_m^{(3)} \psi_3(p_1)^m \sum_{k\ge 0} \frac{(m\ln\lambda_3)^k}{k!} w^k$
and Fubini interchange (absolute convergence on $|w| \le \rho$). At $k = 1$,
$g_1 = (\ln\lambda_3)\psi_3(p_1)\varphi_3'(\psi_3(p_1)) = \ln\lambda_3 \cdot \psi_3(p_1)/\psi_3'(p_1) = V_a(p_1)$.
(2) Identical to `tower_integrals.md` §3.2 with $(f, L, \lambda) \mapsto (g_a, p_1, \lambda_5)$; $c_2^{(5)} > 0$
since $g_2 = g_a''(p_1)/2 < 0$ (`strip45.tex` Lem. `lem:height-map`) and $\lambda_5(\lambda_5 - 1) < 0$.
(3) The lower bound is `tower_integrals.md` Prop. 3.3 verbatim applied to $g_a$ at $p_1$ (holomorphic near $p_1$
by `tetration_derivatives.md` Prop. C.3). For the upper bound, $\psi_5(J_5) = (-\infty, \lambda_5^{-1}\psi_5(L))$
with $0 < \lambda_5^{-1}\psi_5(L) < \infty$, and $\varphi_5(u) \to +\infty$ as $u \uparrow \lambda_5^{-1}\psi_5(L)$;
hence $\varphi_5$ cannot extend holomorphically across $u = \lambda_5^{-1}\psi_5(L)$, forcing
$R_5 \le \lambda_5^{-1}\psi_5(L)$. $\blacksquare$

### 3.3 Convergent Koenigs series and the total upper excess

**Theorem 3.3 (rank-5 Koenigs series for the pentation height integral) [PROVED].** Put $u_0 := \psi_5(1) < 0$
and $u_y := \lambda_5^y \psi_5(1) < 0$.
1. **(Direct form when $|\psi_5(1)| < R_5$.)** Whenever $|\psi_5(1)| < R_5$, for every $y \in \mathbb R$ satisfying
   $|u_y| = \lambda_5^y |\psi_5(1)| < R_5$ (in particular for **all** $y \ge 0$),
   $$\boxed{\ \int_0^y T^{(4)}_q(a, \tau)\,d\tau
     = p_1\,y + \frac{1}{\ln\lambda_5}\left[(u_y - u_0)
       + \sum_{m=2}^{\infty} \frac{c_m^{(5)}}{m}\bigl(u_y^m - u_0^m\bigr)\right]\ }, \tag{3.1}$$
   and letting $y \to +\infty$ (so $u_y \to 0$ geometrically), the **total upper excess** is
   $$\boxed{\ I_+ := \int_0^{\infty} \bigl(T^{(4)}_q(a, \tau) - p_1\bigr)\,d\tau
     = \frac{1}{|\ln\lambda_5|}\left[u_0 + \sum_{m=2}^{\infty} \frac{c_m^{(5)}}{m} u_0^m\right] < 0\ }. \tag{3.2}$$
2. **(Unconditional shifted form for all $1 < a < a_+(q)$.)** Without assuming $|\psi_5(1)| < R_5$, choose any
   $y_0 \ge 0$ with $|u_{y_0}| = \lambda_5^{y_0}|\psi_5(1)| < R_5$ (always possible since $\lambda_5 \in (0, 1)$
   and $R_5 > 0$). Then for all $y \ge y_0$,
   $$\int_{y_0}^{y} T^{(4)}_q(a, \tau)\,d\tau
     = p_1(y - y_0) + \frac{1}{\ln\lambda_5}\left[(u_y - u_{y_0})
       + \sum_{m=2}^{\infty} \frac{c_m^{(5)}}{m}\bigl(u_y^m - u_{y_0}^m\bigr)\right],$$
   and in particular the total upper excess $I_+ = \int_0^\infty (T^{(4)}_q(a, \tau) - p_1)\,d\tau$ is **always**
   convergent and strictly negative, with $T^{(4)}_q(a, \tau) - p_1 = u_0\,\lambda_5^\tau + O(\lambda_5^{2\tau})$
   as $\tau \to +\infty$.

*Proof.* On the closed segment between $u_{y_0}$ and $u_y$ (contained in $\{|u| \le \max(|u_{y_0}|, |u_y|)\} \subset \{|u| < R_5\}$),
the series $\varphi_5(u)/u = p_1/u + 1 + \sum_{m\ge 2} c_m^{(5)} u^{m-1}$ converges uniformly, so Theorem 3.1
integrates term by term; $\ln(u_y/u_{y_0}) = (y - y_0)\ln\lambda_5$ produces $p_1(y - y_0)$. Letting $y \to +\infty$
gives $u_y \to 0$ and $-1/\ln\lambda_5 = 1/|\ln\lambda_5|$, yielding (3.2); $I_+ < 0$ because
$T^{(4)}_q(a, \tau) < p_1$ for all $\tau \in \mathbb R$. $\blacksquare$

### 3.4 Negative-height asymptotic, lower total excess, and global shape of $F^{(4)}$

Unlike rank-3 tetration (which hits a finite singularity at $h_{\min} \le -1$), rank-4 pentation is a sigmoid on
all of $\mathbb R$ approaching the repelling fixed point $p_0 < -1$ as $\tau \to -\infty$ (`pentation_concavity.md`
Thm. 2.1, Lem. 3.1; `strip45.tex` Thm. `thm:pentation-sigmoid`). This gives a symmetric, finite **lower excess**
and completely determines the global geometry of the pentation antiderivative.

**Theorem 3.4 (repelling-end asymptotic, lower excess, and global convexity of $F^{(4)}$) [PROVED].**
Let $q \in (0, 1]$, $1 < a < a_+(q)$, and set $F^{(4)}(y) := \int_0^y T^{(4)}_q(a, \tau)\,d\tau$ ($y \in \mathbb R$).
1. **(Universal zero at $y = -1$.)** For every $q \in (0, 1]$ and $1 < a < a_+(q)$,
   $$T^{(4)}_q(a, -1) = 0, \qquad T^{(4)}_q(a, -2) = h_{\min} \le -1$$
   (with $T^{(4)}_q(a, -2) = -1$ iff $q = 1$).
2. **(Exact negative-height asymptotic.)** Let $\mu := g_a'(p_0) > 1$. There exists a strictly positive,
   real-analytic, **$1$-periodic** function $P : \mathbb R \to (0, \infty)$ such that
   $$\boxed{\ T^{(4)}_q(a, \tau) = p_0 + P(\tau)\,\mu^{\tau} + O(\mu^{2\tau})\ } \qquad (\tau \to -\infty).$$
   In particular, the **total lower excess**
   $$\boxed{\ I_- := \int_{-\infty}^0 \bigl(T^{(4)}_q(a, \tau) - p_0\bigr)\,d\tau \in (0, \infty)\ }$$
   converges absolutely and is strictly positive.
3. **(Global shape and two-sided asymptotes of the antiderivative $F^{(4)}$.)** The function $F^{(4)} : \mathbb R \to \mathbb R$
   is real-analytic and **strictly convex on all of $\mathbb R$** (since $(F^{(4)})'' = \partial_y T^{(4)}_q > 0$),
   attains its **unique global minimum at $y = -1$** with value
   $$F^{(4)}(-1) = -\int_{-1}^0 T^{(4)}_q(a, \tau)\,d\tau < 0,$$
   has exact two-sided linear asymptotes
   $$F^{(4)}(y) = \begin{cases}
     p_1\,y + I_+ + O(\lambda_5^y) & (y \to +\infty), \\[4pt]
     p_0\,y - I_- + O(\mu^y)       & (y \to -\infty),
   \end{cases}$$
   and its third derivative $(F^{(4)})'''(y) = \partial_y^2 T^{(4)}_q(a, y)$ changes sign **exactly once** on
   $\mathbb R$, from $+$ to $-$, at the unique inflection point $y^*$ of `strip45.tex` Theorem `thm:unique-inflection`
   (resolving `pentation_concavity.md` Q. 7.1).

*Proof.* (1) Since $g_a(0) = T_q(a, 0) = 1 = T^{(4)}_q(a, 0)$ and $g_a(h_{\min}) = 0$ (`tetration_derivatives.md`
Lem. C.1), applying $g_a^{-1}$ to $T^{(4)}_q(a, 0) = 1$ gives $T^{(4)}_q(a, -1) = 0$ and applying it once more
gives $T^{(4)}_q(a, -2) = h_{\min}$.

(2) Since $g_a$ is real-analytic and strictly increasing on $\mathfrak D_a$ with $g_a(p_0) = p_0$ and
$g_a'(p_0) = \mu > 1$, its inverse $g_a^{-1}$ is real-analytic on $(-\infty, L)$ with attracting fixed point
$p_0$ of multiplier $\mu^{-1} \in (0, 1)$, and $(p_0, p_1)$ lies in its attracting basin. By Koenigs' linearization
theorem (`third_strip.md` Thm. 2.2) applied to $g_a^{-1}$ at $p_0$, there is a unique real-analytic strictly
increasing $\tilde\psi_0$ on $(p_0, p_1)$ with $\tilde\psi_0(p_0) = 0$, $\tilde\psi_0'(p_0) = 1$, and
$\tilde\psi_0 \circ g_a^{-1} = \mu^{-1}\tilde\psi_0$. Setting
$$P(\tau) := \mu^{-\tau}\,\tilde\psi_0\!\bigl(T^{(4)}_q(a, \tau)\bigr) \qquad (\tau \in \mathbb R),$$
we have $P(\tau) > 0$ (since $T^{(4)}_q(a, \tau) > p_0$ and $\tilde\psi_0' > 0$), $P$ is real-analytic, and
$$P(\tau - 1) = \mu^{-\tau + 1}\,\tilde\psi_0\!\bigl(g_a^{-1}(T^{(4)}_q(a, \tau))\bigr)
  = \mu^{-\tau + 1}\cdot \mu^{-1}\,\tilde\psi_0\!\bigl(T^{(4)}_q(a, \tau)\bigr) = P(\tau),$$
so $P$ is $1$-periodic, hence bounded above and away from $0$ ($0 < m_P \le P \le M_P < \infty$). Because
$\tilde\psi_0^{-1}(w) = p_0 + w + O(w^2)$ near $w = 0$ and $\mu^\tau P(\tau) \to 0$ as $\tau \to -\infty$,
$$T^{(4)}_q(a, \tau) = \tilde\psi_0^{-1}\!\bigl(\mu^\tau P(\tau)\bigr) = p_0 + P(\tau)\,\mu^\tau + O(\mu^{2\tau}).$$
Since $\mu > 1$, $\int_{-\infty}^0 \mu^\tau\,d\tau = 1/\ln\mu < \infty$, so $I_- \in (0, \infty)$ converges.

(3) $(F^{(4)})'(y) = T^{(4)}_q(a, y)$ is strictly increasing and vanishes uniquely at $y = -1$ by (1), while
$(F^{(4)})''(y) = V^{(5)}(T^{(4)}_q(a, y)) > 0$ on all of $\mathbb R$ (`tetration_derivatives.md` Prop. C.5).
Hence $F^{(4)}$ is strictly convex with unique global minimum at $y = -1$, where $F^{(4)}(-1) = -\int_{-1}^0 T^{(4)}_q < 0$
(as $T^{(4)}_q > 0$ on $(-1, 0)$). For the asymptotes:
$$F^{(4)}(y) - p_1 y = \int_0^y \bigl(T^{(4)}_q(a, \tau) - p_1\bigr)\,d\tau
  = I_+ - \int_y^\infty \bigl(T^{(4)}_q(a, \tau) - p_1\bigr)\,d\tau = I_+ + O(\lambda_5^y) \quad (y \to +\infty),$$
and symmetrically for $y < 0$,
$$F^{(4)}(y) - p_0 y = -\int_y^0 \bigl(T^{(4)}_q(a, \tau) - p_0\bigr)\,d\tau
  = -I_- + \int_{-\infty}^y \bigl(T^{(4)}_q(a, \tau) - p_0\bigr)\,d\tau = -I_- + O(\mu^y) \quad (y \to -\infty).$$
Finally, $(F^{(4)})''' = \partial_y^2 T^{(4)}_q$ has a unique sign change (from $+$ to $-$) at $y^*$ by
`strip45.tex` Theorem `thm:unique-inflection`. $\blacksquare$

*(Remark: just as `tower_integrals.md` Rem. 3.5 notes at rank $3$, whether $F^{(4)}(y) = \int_0^y T^{(4)}_q(a, \tau)\,d\tau$
is non-elementary in $y$ is **[OPEN]**, since $\psi_5$ is not a monomial over an elementary differential field.)*

---

## 4. High-precision numerical verification `[NUMERICAL]`

All computations below were carried out in a single batched run of `scratch/verify_pentation_antideriv.py`
(SymPy + mpmath at 42–55 dps, max 4 threads), using exact algebraic recursions for both rank-3 and rank-5
Taylor/Koenigs series (zero numerical differentiation in the series builders) and independent cross-checks for
every reported number.

### 4.1 Asymptotics, cusp, $x = 1$ derivatives, and diagonal derivative identity

1. **Classical $x \to 1^+$ asymptotic expansion (Theorem 1.3, mpmath 55 dps):**

   | $\varepsilon$ | $\dfrac{T_1(1+\varepsilon,1+\varepsilon) - 1 - \varepsilon}{-\varepsilon^3\ln\varepsilon}$ | residual after $\varepsilon^3$ / $(-\frac{1}{2}\varepsilon^4\ln^2\varepsilon)$ | residual after $\varepsilon^4$ / $(\varepsilon^5|\ln\varepsilon|^3)$ |
   |---|---|---|---|
   | $10^{-2}$ | $0.991148174553$ | $0.384430$ | $0.122485$ |
   | $10^{-3}$ | $0.997979128128$ | $0.585102$ | $0.112919$ |
   | $10^{-4}$ | $0.999684153338$ | $0.685852$ | $0.116748$ |
   | $10^{-5}$ | $0.999957002694$ | $0.746940$ | $0.121940$ |
   | $10^{-6}$ | $0.999994556078$ | $0.788088$ | $0.126671$ |

   At $\varepsilon = 10^{-5}$, the residual after the full order-$\varepsilon^5$ expansion of Theorem 1.3(2) is
   $4.728 \times 10^{-28}$ (against $\varepsilon^6|\ln\varepsilon|^4 = 1.757 \times 10^{-26}$).
   *(Note: column 2 approaches $1$ slowly as $1 + 3/\ln\varepsilon$ because the $-\frac{3}{2}\varepsilon^4\ln\varepsilon$
   subleading term is $O(1/\ln\varepsilon)$ relative to $-\frac{1}{2}\varepsilon^4\ln^2\varepsilon$; column 3
   similarly approaches $1/6 = 0.1667$ as $1/6 + O(1/\ln\varepsilon)$.)*

2. **Deformed $x \downarrow e_q^+$ Hölder-$e_q$ cusp (Theorem 1.5(1), $q = 0.5$, $e_{0.5} = 0.5671432904097839\ldots$):**
   The ratio $\bigl(T_{0.5}(e_{0.5}+\delta, e_{0.5}+\delta) - e_{0.5}\bigr) / \bigl((1 - e_{0.5})\delta^{e_{0.5}}\bigr)$
   equals $1.124794$, $1.023296$, $1.003298$, $1.000451$ at $\delta = 10^{-2}, 10^{-4}, 10^{-6}, 10^{-8}$.

3. **Deformed derivatives at $x = 1$ (Theorem 1.4(3), 5-point central differences at $h = 10^{-8}$, 55 dps):**

   | $q$ | $\bigl|T_q'(1, 1) - 1\bigr|$ | $\frac{2(1-q)}{q}\ln\frac{1}{1-q}$ | $\bigl|T_q''(1, 1) - \text{exact}\bigr|$ |
   |---|---|---|---|
   | $0.25$ | $9.3 \times 10^{-33}$ | $1.726092434710686$ | $5.6 \times 10^{-33}$ |
   | $0.50$ | $2.9 \times 10^{-32}$ | $1.386294361119891$ | $6.9 \times 10^{-32}$ |
   | $0.75$ | $1.4 \times 10^{-31}$ | $0.924196240746594$ | $7.3 \times 10^{-31}$ |
   | $0.90$ | $8.7 \times 10^{-31}$ | $0.511685576220899$ | $1.0 \times 10^{-29}$ |

4. **Diagonal derivative identity (Proposition 2.1, central difference $h = 10^{-8}$):**
   - $(q=1, x=1.25)$: $\frac{d}{dx}T_1(x, x) = 1.285609242423167$ ($V_x = +0.091471834$, $\partial_a T_1 = +1.194137408$),
     residual $|(2.1) - \text{fd}| = 3.1 \times 10^{-16}$.
   - $(q=0.5, x=1.10)$: $\frac{d}{dx}T_{0.5}(x, x) = 1.161497355144659$ ($V_x = +0.075159219$, $\partial_a T_{0.5} = +1.086338136$),
     residual $3.5 \times 10^{-17}$.
   - $(q=0.5, x=0.80)$: $\frac{d}{dx}T_{0.5}(x, x) = 0.8195371215094252$ ($V_x = -0.123119612 < 0$, $\partial_a T_{0.5} = +0.942656733$),
     residual $3.5 \times 10^{-16}$.
   - On a 9-point uniform interior grid of $(e_q, 1)$ at $q \in \{0.1, 0.25, 0.5, 0.75\}$, $T_q(x, x)$ is strictly
     increasing across all sampled points (Remark 2.3).

### 4.2 Classical pentation diagonal integral $\int_1^{e^{1/e}} T_1(x, x)\,dx$

**Approach to the parabolic endpoint $x \uparrow e^{1/e} = 1.444667861009766133658339108596\ldots$:**
Evaluating $T_1(e^{1/e} - s, e^{1/e} - s)$ at $s = 10^{-2}, 10^{-3}, 10^{-4}, 10^{-5}, 10^{-6}$ gives
$1.5557592922$, $1.5719945753$, $1.5736347132$, $1.5737988950$, $1.5738153148$, with stable finite-difference
left slope $\approx 1.8244$ and Richardson-extrapolated parabolic limit
$T_1(e^{1/e}, e^{1/e}) \approx 1.57381713889$ (smooth approach to the parabolic Fatou iterate, in sharp contrast
to the $C^2 \setminus C^3$ logarithmic branch point at $x = 1^+$).

**Quadrature cross-check (42 dps):**
- Method 1: composite Gauss–Legendre (36 nodes per panel) with $x = 1 + u^3$ on $[1, 1.05]$ (removing the
  $\varepsilon^3\ln\varepsilon$ singularity) and direct panels $[1.05, 1.25], [1.25, 1.40], [1.40, 1.44], [1.44, e^{1/e}]$:
  $$0.5588531111464110418789618475207441\ldots$$
- Method 2: direct tanh–sinh ($h = 0.05$) on $[1, 1.40]$ plus 32-node Gauss–Legendre with $x = e^{1/e} - u^2$ on
  $[1.40, e^{1/e}]$:
  $$0.5588531111464110418789618475207418\ldots$$
- Agreement between the two independent methods: **$2.3 \times 10^{-33}$** (and GL-24 vs GL-36 agrees to
  $4.3 \times 10^{-29}$). To 30 significant digits:
$$\boxed{\ \int_1^{e^{1/e}} (x \uparrow\uparrow x)\,dx
  = \int_1^{e^{1/e}} T_1(x, x)\,dx
  = 0.558853111146411041878961847521\ }$$
sitting strictly inside the Theorem 1.1(1) sandwich
$\frac{e^{2/e}-1}{2} = 0.543532614317266\ldots < 0.558853111146411\ldots < \int_1^{e^{1/e}} x^x\,dx = 0.579030801232154\ldots$.

### 4.3 Deformed pentation diagonal integrals across $q \in (0, 1)$

Lower integrals $I_{\mathrm{lo}}(q) = \int_{e_q}^1 T_q(x, x)\,dx$ are computed via tanh–sinh quadrature (which
handles the Theorem 1.5(1) $\delta^{e_q}$ endpoint cusp at $x = e_q^+$ exponentially fast) cross-checked at
$h = 0.07$ vs $h = 0.035$; upper integrals $I_{\mathrm{hi}}(q) = \int_1^{a_+(q)} T_q(x, x)\,dx$ are cross-checked
between composite GL-20 on $[1, \frac{1+a_+}{2}] \cup [\frac{1+a_+}{2}, a_+]$ and GL-28 with $x = a_+ - u^2$
(42 dps). Digits printed are all confirmed by both methods (with the last column recording the independent
cross-check discrepancy):

| $q$ | $e_q$ | $a_+(q)$ | $I_{\mathrm{lo}}(q) = \int_{e_q}^1 T_q(x,x)\,dx$ | $I_{\mathrm{hi}}(q) = \int_1^{a_+(q)} T_q(x,x)\,dx$ | cross-check (lo / hi) |
|---|---|---|---|---|---|
| $0^+$ | $0$ | $1$ | $0.7834305107121344070592643865^*$ | $0$ | (sophomore's dream) |
| $0.10$ | $0.1865573802$ | $1.0368542317$ | $0.6052919680157355070421698$ | $0.03754942549939055657465833$ | $2.4\!\cdot\!10^{-26}$ / $1.3\!\cdot\!10^{-36}$ |
| $0.25$ | $0.3499696317$ | $1.0929880537$ | $0.48841889240468827277695457$ | $0.09755449664976917273348683$ | $6.2\!\cdot\!10^{-34}$ / $3.7\!\cdot\!10^{-42}$ |
| $0.50$ | $0.5671432904$ | $1.1921342517$ | $0.34905988563508834931809467$ | $0.21249238196223634624725847$ | $1.7\!\cdot\!10^{-41}$ / $6.4\!\cdot\!10^{-42}$ |
| $0.75$ | $0.7728829591$ | $1.3050088516$ | $0.20212117581234685573084701$ | $0.35796966440018437307102919$ | $6.7\!\cdot\!10^{-44}$ / $1.6\!\cdot\!10^{-31}$ |
| $0.90$ | $0.9043956030$ | $1.3842818173$ | $0.09106245784373846503442234$ | $0.4693240248162308125616$ | $2.2\!\cdot\!10^{-43}$ / $8.4\!\cdot\!10^{-23}$ |
| $0.99$ | $0.9900493403$ | $1.4382862591$ | $0.00990115662857757217920102$ | $0.54921294547060$ | $2.7\!\cdot\!10^{-44}$ / $2.8\!\cdot\!10^{-14}$ |
| $1^-$ | $1$ | $1.4446678610$ | $0$ | $0.55885311114641104187896185$ | $2.3\!\cdot\!10^{-33}$ (§4.2) |

*($^*$The $q = 0^+$ entry $I_{\mathrm{lo}}(0^+) = \int_0^1 x^x\,dx$ is Theorem 1.5(4), conditional on `third_strip.md` Prop. 5.3.)*

Every quantitative prediction of Theorem 1.5(3)–(4) is confirmed:
- $I_{\mathrm{lo}}(q)$ decreases smoothly from $\int_0^1 x^x\,dx = 0.78343\ldots$ toward $0$ at rate $1 - q$
  ($I_{\mathrm{lo}}(0.99) = 0.009901$ against $1 - e_{0.99} = 0.009951$);
- $I_{\mathrm{hi}}(q)$ increases smoothly from $0$ at rate $q/e$ ($I_{\mathrm{hi}}(0.10) = 0.03755$ against
  $0.1/e = 0.03679$) up to the classical value $0.558853111146\ldots$ ($I_{\mathrm{hi}}(0.99) = 0.54921$);
- Remarkably, the total Regime-(A) integral $I_{\mathrm{lo}}(q) + I_{\mathrm{hi}}(q) = \int_{e_q}^{a_+(q)} T_q(x, x)\,dx$
  is nearly flat on $[0.5, 1]$ ($0.56155$, $0.56009$, $0.56039$, $0.55911$, $0.55885$) and is **not** monotone
  in $q$ (dipping slightly around $q \approx 0.75$ before rising slightly at $q = 0.90$ and descending to $q = 1^-$).

### 4.4 Rank-5 pentation height integrals: Koenigs series vs direct quadrature

Computed at 55 dps with $N_3 \in [90, 100]$ rank-3 terms and $N_5 = 55$ rank-5 Koenigs series terms
(Proposition 3.2(1)–(2)), cross-checked against direct 36-node Gauss–Legendre quadrature of $T^{(4)}_q(a, \tau)$
(and for $I_-$, unit-by-unit GL-28 vs GL-36 out to $-M_{\mathrm{cut}}$ with tail $< 10^{-42}$). In all four cases,
$|\psi_5(1)| < R_5 \le \lambda_5^{-1}\psi_5(L)$ holds comfortably, so Theorem 3.3(1) applies directly without
shifting, and $T^{(4)}_q(a, 0) = 1$, $T^{(4)}_q(a, 1) = a$, $T^{(4)}_q(a, 2) = T_q(a, a)$, $T^{(4)}_q(a, -1) = 0$
all hold to $< 10^{-53}$.

**Rank-5 fixed-point and Koenigs data:**

| quantity | $q=1,\ a=1.3$ (classical) | $q=1,\ a=1.2$ (classical) | $q=0.5,\ a=1.1$ | $q=0.75,\ a=1.2$ |
|---|---|---|---|---|
| $p_0$ | $-1.481192521253892785247582$ | $-1.410907117821055895949111$ | $-3.946336149263934613684781$ | $-2.432759503635216945049188$ |
| $p_1$ | $1.349687362706193017071824$ | $1.215796369246176956325889$ | $1.108311547060529745700344$ | $1.229742881239020258701606$ |
| $\lambda_5$ | $0.118505475605936880699425$ | $0.062068152053113846237709$ | $0.074878519122199099693418$ | $0.120021676722192576716305$ |
| $\mu = g_a'(p_0)$ | $5.001625033926208062057365$ | $5.359287583856273374857044$ | $81.56641316589618180953410$ | $8.249630920661470863114920$ |
| $\psi_5(1)$ | $-0.431384061637597756685466$ | $-0.257716515917580441077336$ | $-0.111225200063049142577527$ | $-0.250546942633994423235888$ |
| $\psi_5(L)/\lambda_5$ (upper bound on $R_5$) | $0.95657063$ | $0.65373306$ | $2.26607275$ | $1.52653930$ |
| $|c_{55}^{(5)}|^{-1/55}$ | $1.02795$ | $0.70811$ | $2.39675$ | $1.62546$ |
| $c_2^{(5)} > 0$ | $0.5683551434322389$ | $0.7928761758748060$ | $0.2432566951032234$ | $0.3677499049021795$ |

*(Notice that $|c_{55}^{(5)}|^{-1/55}$ sits just above the proved upper bound $\psi_5(L)/\lambda_5$ in every row,
indicating that the positive-axis pole $u = \psi_5(L)/\lambda_5$ of $\varphi_5$ is the dominant singularity
controlling $R_5$.)*

**Pentation height integrals and total excesses (30 significant digits; series-vs-quadrature agreement in the bottom row):**

| integral | $q=1,\ a=1.3$ | $q=1,\ a=1.2$ | $q=0.5,\ a=1.1$ | $q=0.75,\ a=1.2$ |
|---|---|---|---|---|
| $\int_0^1 T^{(4)}_q\,d\tau$ | $1.19182868468638834290061251774$ | $1.13690120191806039236645505638$ | $1.06917685158181059161560131909$ | $1.13074671122275871160838954475$ |
| $\int_0^2 T^{(4)}_q\,d\tau$ | $2.52072258384993838465174804466$ | $2.34733579007405710334399136562$ | $2.17451898570789569280651791399$ | $2.34808467000584044088286338155$ |
| $\int_0^5 T^{(4)}_q\,d\tau$ | $6.56695379645565211178538112860$ | $5.99436792514220150930010899399$ | $5.49921314293699140390922935452$ | $6.03561500898089591729418121473$ |
| $I_+ = \int_0^\infty (T^{(4)}_q - p_1)\,d\tau$ | $-0.18148774429296366623862689857$ | $-0.08461400650014006606894734877$ | $-0.04234469337769848140890558038$ | $-0.11310234051204424007206845745$ |
| $\int_{-1}^0 T^{(4)}_q\,d\tau$ ($= -F^{(4)}_{\min}$) | $0.555750927022590401298897096327$ | $0.571747550690094339338657114613$ | $0.658668613652562652166454664315$ | $0.600948370032109097356013448069$ |
| $I_- = \int_{-\infty}^0 (T^{(4)}_q - p_0)\,d\tau$ | $3.29142783328733502623661511780$ | $3.09260651977585282429690901558$ | $7.41402065532110021722875226581$ | $5.06197665477814338411449174159$ |
| $|\text{series}_{55} - \text{quad}|$ | $4.7 \times 10^{-24}$ | $1.3 \times 10^{-27}$ | $1.2 \times 10^{-55}$ | $2.5 \times 10^{-48}$ |
| $I_-$ quad check ($|\text{GL}_{36}-\text{GL}_{28}|$) | $1.4 \times 10^{-46}$ | $7.6 \times 10^{-41}$ | $1.2 \times 10^{-31}$ | $1.6 \times 10^{-47}$ |

*(Note: in the first two columns, the $4.7 \times 10^{-24}$ and $1.3 \times 10^{-27}$ series-vs-quadrature differences
are purely the $m > 55$ truncation of $u_0^m$ at $y = 0$, matching the 55th-term sizes $1.5 \times 10^{-23}$ and
$4.7 \times 10^{-27}$; the 30-digit entries reported in the table are the quadrature / shifted-series values, where
the shifted series from $y_0 = 1$ has $|u_1|/R_5 < 0.055$ and converges to $> 50$ digits.)*

---

## 5. Summary and open problems

| # | statement | location | status |
|---|---|---|---|
| 1 | Classical Koenigs $T_1(x, x)$ real-analytic on $(1, e^{1/e})$ with $x < T_1(x, x) < x^x < e$, continuous at $1^+$, strictly non-real on Regime (B) $(e^{-e}, 1)$ (principal branch) | Thm. 1.1 | **[PROVED]** |
| 2 | Rescaled Koenigs functions $H_\lambda(v)$, $G_\lambda(z)$ are jointly holomorphic at $\lambda = 0$ with $H_0(v) = e^v - 1$, $G_0(z) = \ln(1+z)$ | Lem. 1.2 | **[PROVED]** |
| 3 | Exact $x = 1 + \varepsilon \downarrow 1^+$ expansion $T_1(1+\varepsilon, 1+\varepsilon) = 1 + \varepsilon - \varepsilon^3\ln\varepsilon - (\frac{1}{2}\ln^2\varepsilon + \frac{3}{2}\ln\varepsilon + \frac{1}{2})\varepsilon^4 + \cdots$; $T_1(x, x) \in C^2 \setminus C^3$ at $1^+$ ($T_1'(1^+) = 1$, $T_1''(1^+) = 0$, $T_1''' \sim 6\ln(1/\varepsilon)$); $F_1 \in C^3 \setminus C^4$ | Thm. 1.3 | **[PROVED]** |
| 4 | Deformed $T_q(x, x)$ ($q \in (0, 1)$) is real-analytic across $x = 1$ on $(e_q, a_+(q))$; $\partial_a T_q(1, h) = (1 - (1-q)^h)/q$; $T_q'(1, 1) = 1$, $T_q''(1, 1) = \frac{2(1-q)}{q}\ln\frac{1}{1-q}$ | Thm. 1.4 | **[PROVED]** |
| 5 | Left-endpoint Hölder-$e_q$ cusp $T_q(e_q+\delta, e_q+\delta) = e_q + (1-e_q)\delta^{e_q} + \cdots$ (also proves $\lim_{a\downarrow e_q^+} T_q(a, h) = e_q$ for all $h > 0$); limits $I_{\mathrm{lo}}(1^-) = 0$, $I_{\mathrm{hi}}(0^+) = 0$, $I_{\mathrm{hi}}(1^-) = \int_1^{e^{1/e}} T_1(x, x)\,dx$ | Thm. 1.5(1)–(3) | **[PROVED]** |
| 6 | Deformed sophomore's dream limit $\lim_{q\to 0^+} \int_{e_q}^1 T_q(x, x)\,dx = \int_0^1 x^x\,dx$ | Thm. 1.5(4) | **[CONDITIONAL on `third_strip.md` Prop. 5.3; NUMERICAL]** |
| 7 | Diagonal derivative $\frac{d}{dx}T_q(x, x) = V_x(T_q)\bigl[1 + \int_1^{T_q} D_x/V_x^2\,dy\bigr]$ | Prop. 2.1 | **[PROVED]** |
| 8 | $x = 1^+$ singularity does not obstruct $\mathcal E$ or $\mathcal E(W)$; $T_q(x, x) \notin \mathcal C \implies \int T_q(x, x)\,dx \notin \mathcal C$ for $\mathcal C \in \{\mathcal E, \mathcal E(W), \mathcal{DA}\}$; Kneser-regime continuation and its integral lie outside real-elementary Hardy fields $\mathcal H_{\mathrm{elem}}$ | Props. 2.4–2.6 | **[PROVED]** |
| 9 | Rank-5 Koenigs change of variables on all of $\mathbb R$, exact $g_k$ series, $c_2^{(5)} > 0$, radius bounds $0 < R_5 \le \psi_5(L)/\lambda_5$, convergent Koenigs height-integral series, and total upper excess $I_+ < 0$ | Thm. 3.1, Prop. 3.2, Thm. 3.3 | **[PROVED]** |
| 10 | $T^{(4)}_q(a, -1) = 0$; exact negative-height scaling $T^{(4)}_q(a, \tau) = p_0 + P(\tau)\mu^\tau + O(\mu^{2\tau})$; finite lower excess $I_- > 0$; $F^{(4)}$ strictly convex on $\mathbb R$ with unique minimum at $y = -1$, linear asymptotes $p_1 y + I_+$ and $p_0 y - I_-$, and unique sign change of $(F^{(4)})'''$ at $y^*$ | Thm. 3.4 | **[PROVED]** |
| 11 | 30-digit values of $\int_1^{e^{1/e}} T_1(x, x)\,dx$, deformed integrals $I_{\mathrm{lo}}(q), I_{\mathrm{hi}}(q)$, and rank-5 height integrals / excesses | §4 | **[NUMERICAL]** |

**Open problems:**
- **(O1)** Prove unconditionally that $x \mapsto T_q(x, x)$ and $\int T_q(x, x)\,dx$ lie outside $\mathcal E$ (and $\mathcal E(W)$, $\mathcal{DA}$) on the Koenigs window $(e_q, a_+(q))$ ($q \in (0, 1]$) — **§2.2**.
- **(O2)** Prove unconditionally that $y \mapsto \int_0^y T^{(4)}_q(a, \tau)\,d\tau$ is non-elementary — **§3.4** (same Koenigs-monomial obstruction as `tower_integrals.md` Rem. 3.5).
- **(O3)** Prove that $T_q(x, x)$ approaches the parabolic Fatou limit $T_q(a_+(q), a_+(q))$ smoothly ($C^\infty$) as $x \uparrow a_+(q)^-$, and determine the critical threshold $q_{\mathrm{mono}} \in (0, 0.1)$ below which $x \mapsto T_q(x, x)$ ceases to be monotone on $(e_q, 1)$ — **§2.1, §4.2**.
- **(O4)** Determine whether $R_5 = \psi_5(L)/\lambda_5$ holds with equality (as suggested numerically in §4.4), and characterize the exact set of bases $(q, a)$ with $|\psi_5(1)| < R_5$.
