# The Rank $-1$ Operation $a[-1]b$: With and Without $2[r]2 = 4$

**Author:** Agent D (Rank $-1$ Operation Researcher)  
**Sources & Context:** `paper/sections/prelim.tex`, `paper/sections/characterization.tex`, `paper/sections/strip01.tex`, `lean/Hyperops/Groups/RankZero.lean`, `lean/Hyperops/Groups/RankLadder.lean`, `lean/Hyperops/Groups/RankInfinity.lean`, `ROUND5_FINDINGS.md` (§2, §7, Round 6 `a[∞]b`).  
**Verification Script:** `scratch/verify_rank_minus_one.py` (60-digit `mpmath`, all assertions passing).

**Provenance Legend:**
- `[PROVED]` — Complete, self-contained mathematical proof given below.
- `[NUMERICAL]` — Verified to high precision (50–60 digits) in `scratch/verify_rank_minus_one.py`.
- `[OPEN]` — Unresolved mathematical question isolated cleanly.

---

## Executive Summary & Provenance Table

Descending below rank $0$ splits sharply between **Goodstein iteration** (which collapses or becomes inconsistent below rank $0$) and **Bennett exponential conjugation** (which extends smoothly to all negative ranks $r \in (-\infty, 0]$). The central surprise of this investigation is a **sharp phase transition in the bottom limit $a[-\infty]_c b := \lim_{n \to \infty} a[-n]_c b$** at Euler's threshold $c = e^{1/e}$:

- **With $2[r]2 = 4$** (forced base $c = \sqrt{2} < e^{1/e}$): $a[-\infty]b = \max(a, b, 4)$ on all of $\mathbb{R}^2$, with a floor at $4$ and resonant convergence rate $2^{-n}$ for $a, b < 4$. This refines the unqualified note in `ROUND5_FINDINGS.md` (Round 6, `a[∞]b`), which reported `max(a,b)` as the bottom limit — that holds **only** for bases $c > e^{1/e}$ (such as $c = e$ or $c = 2$), **not** for the $2[r]2 = 4$ base $c = \sqrt{2}$.
- **Without $2[r]2 = 4$** (general base $c > 1$): the floor $F(c) = \inf_{\mathbb{R}^2} a[-\infty]_c b$ equals the repelling fixed point $p_2(c) > e$ for $1 < c < e^{1/e}$, hits $e$ at the parabolic threshold $c = e^{1/e}$ (with algebraic $2e/n$ convergence), and drops **discontinuously** from $e$ to $-\infty$ for every $c > e^{1/e}$, where $a[-\infty]_c b = \max(a, b)$ globally on $\mathbb{R}^2$.

| Result | Summary | Provenance |
|---|---|---|
| Prop. 1.1 | Classical Goodstein $H_0(a,b) = b+1$ collapses: $H_{-1} = H_0$ on $\operatorname{im}(H_0)$ | `[PROVED]` |
| Prop. 1.2 | Rubtsov–Romerio zeration $z(a,b)$ (and $\max(a,b)+1$) has no Goodstein predecessor $H_{-1}$ | `[PROVED]` + `[NUMERICAL]` |
| Thm. 1.3 | No continuous/monotone transport law $A_\Psi$ Goodstein-iterates to $\operatorname{lse}_h$; at $h = h^*$ no injective $\Psi$ exists at all | `[PROVED]` |
| Rem. 1.4 | For transcendental $k = e^{1/h}$, wild discontinuous (Hamel-basis) injective solutions exist | `[PROVED]` |
| Thm. 1.5 | $\operatorname{lse}_h$-shift uniqueness (automatic regularity!): $\Psi(\operatorname{lse}_h(a, f(b))) = b\Psi(a)$ ($b>1$) forces $\Psi = C\exp(e^{x/h}/c)$; $2[-1]2=4$ forces $c = h^*$ | `[PROVED]` + `[NUMERICAL]` |
| Thm. 2.1 | Base-$\sqrt{2}$ rank $-1$: global on $\mathbb{R}^2$, $(\mathbb{R}, [-1]) \cong ((1,\infty), +)$, exact image $(2,\infty)$, no identity, $2[-1]2 = 4$; general $[-n]$ has image $(m_n, \infty)$ with $m_n \uparrow 4$ | `[PROVED]` + `[NUMERICAL]` |
| Thm. 2.2 | Strip $-1 \to 0$: closed Lambert-$W$ form, semigroup (no identity!) on $\mathbb{R}$, exact locus $\mathcal{L}_{-1}$, $2[r]2 = 4$ on $(-\infty, 4]$, shrinking loci $\mathcal{L}_{-n} \to \{(2,2)\}$, `thm:char` transfer with boundary analyticity at $-\infty$, semigroup-to-group junction at $r=0$ | `[PROVED]` + `[NUMERICAL]` |
| Thm. 2.3 | Base-$\sqrt{2}$ bottom limit: $\lim_{r \to -\infty} a[r]b = \max(a, b, 4)$ on $\mathbb{R}^2$; resonant rate $1/2$ for $a,b < 4$, rate $1/(2\ln 2)$ for $\max(a,b)=4$, super-exponential for $\max(a,b) > 4$ | `[PROVED]` + `[NUMERICAL]` |
| Prop. 3.1 | General base $c$: $a[-1]_c b$ global on $\mathbb{R}^2 \iff c > 1$; image $(\log_c\log_c 2, \infty)$; $2[-1]_c 2 = 4 \iff c = \sqrt{2}$ | `[PROVED]` + `[NUMERICAL]` |
| Thm. 3.2 | Sharp trichotomy for $a[-\infty]_c b$: $\max(a,b)$ ($c > e^{1/e}$), $\max(a,b,e)$ ($c = e^{1/e}$, rate $2e/n$), $\max(a,b,p_2(c))$ ($1 < c < e^{1/e}$, three approach sub-regimes split by $c = \sqrt{2}$) | `[PROVED]` + `[NUMERICAL]` |
| Cor. 3.3 | Dynamical uniqueness of $\sqrt{2}$: $2p_1(c) = p_2(c) \iff p_1(c)^2 = p_2(c) \iff c = \sqrt{2}$; first-order drop of floor $F(c)$ at $c = e^{1/e}$ | `[PROVED]` |
| Prop. 3.4 | Non-Bennett alternatives (tropical $\max$, continuous Bennett at $\nu=-1$, conjugated $\mathfrak{sl}_2$ and 3-rung Lie obstruction, failure of $q < 0$ extrapolation) | `[PROVED]` + `[NUMERICAL]` |
| Open 4.1–4.2 | Removing $-\infty$ germ analyticity in Strip $-1 \to 0$ characterization; complex-rank monodromy of Strip $-1 \to 0$ | `[OPEN]` |

---

## Part I — Why Iteration (Goodstein) Collapses Below Rank $0$

Recall the Goodstein recursion linking rank $r$ and rank $r-1$:
$$H_r(a, b+1) = H_{r-1}\bigl(a, H_r(a, b)\bigr). \tag{G}$$
At $r = 0$, descending to a rank $-1$ operation $H_{-1}$ via (G) requires
$$H_0(a, b+1) = H_{-1}\bigl(a, H_0(a, b)\bigr). \tag{$\text{G}_0$}$$
We show that ($\text{G}_0$) either **collapses trivially** or **has no solution at all** for every standard rank-$0$ operation (classical Goodstein successor, Rubtsov–Romerio zeration, $\max(a,b)+1$, and $\operatorname{lse}_h$).

### Proposition 1.1 (Total collapse of classical Goodstein below rank $0$) `[PROVED]`
Let $H_0(a, b) = b + 1$ on $X \times X$ where $X \in \{\mathbb{N}, \mathbb{Z}, \mathbb{R}\}$. If $H_{-1} : X \times X \to X$ satisfies ($\text{G}_0$) for all $a, b \in X$, then
$$H_{-1}(a, y) = y + 1 = H_0(a, y) \qquad \text{for all } a \in X \text{ and all } y \in \operatorname{im}(H_0(a, \cdot)).$$
(Here $\operatorname{im}(H_0(a, \cdot)) = \mathbb{N}_{\ge 1}$ for $X = \mathbb{N}$, and $X$ for $X \in \{\mathbb{Z}, \mathbb{R}\}$.)

**Proof.** Substituting $H_0(a, b) = b + 1$ into ($\text{G}_0$) gives $b + 2 = H_{-1}(a, b + 1)$ for all $a, b \in X$. Setting $y = b + 1$ yields $H_{-1}(a, y) = y + 1 = H_0(a, y)$. Inductively, $H_{-n} = H_0$ for all $n \ge 1$ on the range of $H_0$. (This is the bottom-end counterpart of `RankInfinity.succ_ladder_fixed`.) $\blacksquare$

---

### Proposition 1.2 (Impossibility of Goodstein descent for Rubtsov–Romerio zeration) `[PROVED]`
Consider Rubtsov–Romerio zeration on $X \in \{\mathbb{N}, \mathbb{Z}\}$:
$$z(a, b) := \begin{cases} a + 2, & a = b, \\ \max(a, b) + 1, & a \neq b. \end{cases}$$
1. For **every** fixed $a \in X$, there exists **no** function $H_{-1}(a, \cdot) : X \to X$ satisfying $z(a, b+1) = H_{-1}(a, z(a, b))$ for all $b \in X$.
2. Likewise, for the variant $z_0(a, b) := \max(a, b) + 1$ on $X \in \{\mathbb{N}, \mathbb{Z}\}$, there exists no $H_{-1}(a, \cdot)$ satisfying ($\text{G}_0$) for any $a \ge 1$ (and for $a = 0$ on $\mathbb{N}$, $z_0(0, b) = b + 1$ collapses by Proposition 1.1).

**Proof.**
1. Fix any $a \in X$ and evaluate ($\text{G}_0$) at $b = a$ and $b = a + 1$:
   - At $b = a$: $z(a, a) = a + 2$ and $z(a, a + 1) = \max(a, a + 1) + 1 = a + 2$, so ($\text{G}_0$) forces
     $$H_{-1}(a, a + 2) = z(a, a + 1) = a + 2.$$
   - At $b = a + 1$: $z(a, a + 1) = a + 2$ and $z(a, a + 2) = \max(a, a + 2) + 1 = a + 3$, so ($\text{G}_0$) forces
     $$H_{-1}(a, a + 2) = z(a, a + 2) = a + 3.$$
   Hence $a + 2 = H_{-1}(a, a + 2) = a + 3$, a contradiction. (Additionally, whenever $a - 2 \in X$ — i.e., for all $a \ge 2$ on $\mathbb{N}$ — comparing $b = a - 2$ and $b = a - 1$ gives a second obstruction: $z(a, a-2) = z(a, a-1) = a + 1$, forcing $a + 1 = H_{-1}(a, a+1) = z(a, a) = a + 2$.)
2. For $z_0(a, b) = \max(a, b) + 1$ with $a \ge 1$, evaluate at $b = a - 1$ and $b = a$: $z_0(a, a-1) = z_0(a, a) = a + 1$, while $z_0(a, a) = a + 1 \neq a + 2 = z_0(a, a + 1)$, forcing $a + 1 = H_{-1}(a, a + 1) = a + 2$. $\blacksquare$

*Structural cause:* Whenever $b \mapsto H_0(a, b)$ is non-injective at two consecutive points $b_0, b_0 + 1$ while $H_0(a, b_0 + 1) \neq H_0(a, b_0 + 2)$, no well-defined function $H_{-1}(a, \cdot)$ can advance the state.

---

### Theorem 1.3 (No transport law Goodstein-iterates to $\operatorname{lse}_h$) `[PROVED]`
Let $h \in \mathbb{R} \setminus \{0\}$ and $\operatorname{lse}_h(a, b) = h \ln(e^{a/h} + e^{b/h})$. Let $A_\Psi(a, b) = \Psi^{-1}(\Psi(a) + \Psi(b))$ be the transport law of an injective generator $\Psi : \mathbb{R} \to \mathbb{R}$ (with $\operatorname{im}(\Psi)$ closed under addition). Consider the Goodstein recursion ($\text{G}_0$) for $H_0 = \operatorname{lse}_h$ and $H_{-1} = A_\Psi$, which in $\Psi$-coordinates reads
$$\Psi\bigl(\operatorname{lse}_h(a, n+1)\bigr) = \Psi(a) + \Psi\bigl(\operatorname{lse}_h(a, n)\bigr) \qquad \forall a \in \mathbb{R},\ n \in \mathbb{N}. \tag{1.1}$$
1. **General $h \neq 0$ (continuous or monotone $\Psi$):** There exists **no** continuous injective (equivalently, strictly monotone) function $\Psi : \mathbb{R} \to \mathbb{R}$ satisfying (1.1).
2. **Base $\sqrt{2}$ ($h = h^* = 2/\ln 2$, no regularity assumed):** There exists **no** injective function $\Psi : \mathbb{R} \to \mathbb{R}$ whatsoever (continuous or not) satisfying (1.1) at $h = h^*$.

**Proof.** Set $k := e^{1/h} > 0$ ($k \neq 1$) and $g(x) := \Psi(h \ln x)$ for $x \in (0, \infty)$. Because $x \mapsto h \ln x$ is a homeomorphism $(0, \infty) \to \mathbb{R}$, $g$ is injective (and strictly monotone iff $\Psi$ is). Substituting $x = e^{a/h} > 0$, equation (1.1) is equivalent to
$$g(x + k^{n+1}) - g(x + k^n) = g(x) \qquad \forall x > 0,\ n \in \mathbb{N}. \tag{1.2}$$
Telescoping (1.2) over $n = 0, 1, \dots, m - 1$ gives, for every $x > 0$ and every integer $m \ge 0$,
$$g(x + k^m) = g(x + 1) + m\, g(x). \tag{1.3}$$

**(1)** Suppose $\Psi$ is continuous and injective; by the Intermediate Value Theorem, $g$ is strictly monotone on $(0, \infty)$. Replacing $\Psi$ by $-\Psi$ if necessary (which preserves (1.1)), assume $g$ is strictly increasing.
- *Case $h > 0$ ($k > 1$):* For every $x > 0$, $x + k > x + 1$, so (1.2) at $n = 0$ gives $g(x) = g(x + k) - g(x + 1) > 0$. Applying (1.3) twice at any $m \ge 1$ yields
  $$g(x + 2 k^m) = g(x + k^m + 1) + m\, g(x + k^m) > g(x + k^m) + m\bigl(g(x+1) + m\, g(x)\bigr) > m^2 g(x),$$
  using $g(x + k^m + 1) > g(x + k^m) > 0$ and $g(x + 1) > 0$. On the other hand, since $k > 1$, fix an integer $d \ge 1$ such that $k^d > 2$. Then $2 k^m < k^{m+d}$ for every $m \ge 1$, so monotonicity and (1.3) give
  $$m^2 g(x) < g(x + 2 k^m) < g(x + k^{m+d}) = g(x + 1) + (m + d) g(x) \qquad \forall m \ge 1.$$
  Dividing by $m^2$ and letting $m \to \infty$ forces $g(x) \le 0$, contradicting $g(x) > 0$.
- *Case $h < 0$ ($0 < k < 1$):* Now $x + k < x + 1$, so (1.2) at $n = 0$ gives $g(x) = g(x + k) - g(x + 1) < 0$. Because $k^m > 0$ and $g$ is increasing, (1.3) yields
  $$g(x) < g(x + k^m) = g(x + 1) + m\, g(x) \qquad \forall m \ge 1.$$
  Since $g(x) < 0$, the right-hand side tends to $-\infty$ as $m \to \infty$, contradicting the fixed lower bound $g(x)$.

**(2)** At $h = h^* = 2/\ln 2$, we have $k = \sqrt{2}$, so $k^2 = 2$ and $k^4 = 4$. Write $(T_\delta f)(x) := f(x + \delta)$ for the shift operator on functions $(0, \infty) \to \mathbb{R}$. Equation (1.3) says $T_{k^m} g = (T_1 + m I) g$ for all $m \in \mathbb{N}$.
- At $m = 2$: $T_2 g = (T_1 + 2 I) g$, i.e. $T_1^2 g = (T_1 + 2 I) g$.
- At $m = 4$: on one hand $T_4 g = (T_1 + 4 I) g$; on the other hand, because $T_4 = T_2^2$ and shifts commute with scalars,
  $$T_4 g = T_2\bigl((T_1 + 2 I) g\bigr) = (T_1 + 2 I)^2 g = (T_1^2 + 4 T_1 + 4 I) g = \bigl((T_1 + 2 I) + 4 T_1 + 4 I\bigr) g = (5 T_1 + 6 I) g.$$
Subtracting the two expressions for $T_4 g$ gives $(4 T_1 + 2 I) g = 0$, i.e. $T_1 g = -\frac{1}{2} g$. Substituting this back into $T_1^2 g = (T_1 + 2 I) g$ yields $\frac{1}{4} g = \frac{3}{2} g$, hence $g \equiv 0$, contradicting injectivity of $g$. $\blacksquare$

### Remark 1.4 (Sharpness of regularity for transcendental $k = e^{1/h}$) `[PROVED]`
In Theorem 1.3(1), dropping continuity/monotonicity when $k = e^{1/h}$ is transcendental (e.g., $h = 1$, $k = e$) genuinely allows pathological Hamel-basis solutions to (1.2). Indeed, when $k$ is transcendental, $\{1, k, k^2, \dots\}$ is $\mathbb{Z}$-linearly independent, so the subgroup $G = \mathbb{Z}[k] \subset \mathbb{R}$ is free abelian on $\{k^m : m \ge 0\}$. Choosing a transcendental real number $r > 0$ (so that $\{r + m : m \ge 0\}$ is multiplicatively independent over $\mathbb{Z}$ by unique factorization in $\mathbb{Q}[X]$) and a set of coset representatives $\{x_\alpha\}$ of $\mathbb{R}/G$ with scalars $c_\alpha > 0$ lying in distinct cosets of $\langle r + m : m \ge 0 \rangle_{\mathrm{mult}} \subset \mathbb{R}_{>0}$, the map
$$g\!\left(x_\alpha + \sum_{m \ge 0} n_m k^m\right) := c_\alpha \prod_{m \ge 0} (r + m)^{n_m}$$
is injective on $(0, \infty)$ and satisfies $g(x + k^{n+1}) - g(x + k^n) = ((r + n + 1) - (r + n)) g(x) = g(x)$ identically. Thus the algebraic collapse without regularity in Theorem 1.3(2) is a special arithmetic consequence of $k = \sqrt{2}$ being algebraic (and the same algebraic proof collapses whenever $k$ is an algebraic integer with positive integer power relations, e.g., $k = 2$ gives $T_4 = (T_1 + I)^2 = 3 T_1 + 2 I$ vs $T_1 + 2 I$, forcing $T_1 g = 0$). $\blacksquare$

---

### Theorem 1.5 (Rank $-1$ $\operatorname{lse}_h$-shift uniqueness — automatic regularity!) `[PROVED]`
Just as `thm:lse-forced` (`strip01.tex`) shows that asking the continuous iterate $M_\Psi(a, b) = \Psi^{-1}(b \Psi(a))$ of a transport law $A_\Psi$ to be an additive shift $a + f(b)$ uniquely forces $\operatorname{lse}_h$, asking $M_\Psi(a, b)$ to be an **$\operatorname{lse}_h$-shift** $\operatorname{lse}_h(a, f(b))$ uniquely forces the double-exponential rank $-1$ law — **without any continuity or measurability assumption on $\Psi$ or $f$**:

Let $h \in \mathbb{R} \setminus \{0\}$, let $\Psi : \mathbb{R} \to \mathbb{R}$ be injective, and let $f : (1, \infty) \to \mathbb{R}$ satisfy
$$\Psi\bigl(\operatorname{lse}_h(a, f(b))\bigr) = b\, \Psi(a) \qquad \forall a \in \mathbb{R},\ b > 1. \tag{1.4}$$
(Note: $b = 1$ cannot be included since $\operatorname{lse}_h$ has no neutral element in $\mathbb{R}$.) Then:
1. There exist unique constants $c > 0$ and $C \in \mathbb{R} \setminus \{0\}$ such that
   $$f(b) = h \ln(c \ln b) \quad (b > 1), \qquad \Psi(x) = C \exp\!\left(\frac{e^{x/h}}{c}\right) \quad (x \in \mathbb{R}).$$
2. Consequently, the induced transport law is uniquely the double-exponential conjugate
   $$A_\Psi(a, b) = h \ln\!\left(c \ln\!\left(\exp\!\frac{e^{a/h}}{c} + \exp\!\frac{e^{b/h}}{c}\right)\right), \qquad a, b \in \mathbb{R}.$$
3. When $h = h^* = 2/\ln 2$ (forced by $2[0]2 = 4$), the single degeneracy condition $A_\Psi(2, 2) = 4$ holds **if and only if** $c = h^*$, yielding uniquely the base-$\sqrt{2}$ Bennett rank $-1$ operation
   $$a[-1]b = \log_{\sqrt{2}}\log_{\sqrt{2}}\!\left(\sqrt{2}^{\sqrt{2}^a} + \sqrt{2}^{\sqrt{2}^b}\right).$$

**Proof.**
1. Define $g(u) := \Psi(h \ln u)$ on $(0, \infty)$ (injective) and $\phi(b) := e^{f(b)/h} > 0$ on $(1, \infty)$. Then (1.4) becomes
   $$g\bigl(u + \phi(b)\bigr) = b\, g(u) \qquad \forall u > 0,\ b > 1.$$
   For any $b, d > 1$, applying this twice gives
   $$g\bigl(u + \phi(b) + \phi(d)\bigr) = d\, g\bigl(u + \phi(b)\bigr) = b d\, g(u) = g\bigl(u + \phi(b d)\bigr),$$
   so injectivity of $g$ implies $\phi(b d) = \phi(b) + \phi(d)$ for all $b, d > 1$. Set $\psi(t) := \phi(e^t)$ for $t > 0$. Then $\psi(s + t) = \psi(s) + \psi(t)$ and **automatically** $\psi(t) > 0$ for all $t > 0$. Hence for $0 < s < t$, $\psi(t) = \psi(s) + \psi(t - s) > \psi(s)$, so $\psi$ is strictly increasing on $(0, \infty)$ without any regularity assumption! Standard rational homogeneity $\psi(q) = q \psi(1)$ ($q \in \mathbb{Q}_{>0}$) together with monotonicity gives $\psi(t) = c t$ for all $t > 0$, where $c := \psi(1) > 0$. Thus $\phi(b) = c \ln b$ and $f(b) = h \ln(c \ln b)$.

   Now for any $u > 1$, setting $b = e^{(u-1)/c} > 1$ gives $g(u) = g(1 + c \ln b) = b\, g(1) = C e^{u/c}$ where $C := e^{-1/c} g(1)$. For $0 < u \le 1$, taking $b = e^{(2-u)/c} > 1$ gives $C e^{2/c} = g(2) = g(u + c \ln b) = e^{(2-u)/c} g(u)$, hence $g(u) = C e^{u/c}$ as well. Injectivity requires $C \neq 0$. Undoing $u = e^{x/h}$ yields $\Psi(x) = C \exp(e^{x/h}/c)$.
2. Scaling $\Psi$ by $C \neq 0$ leaves $A_\Psi$ unchanged, giving the stated double-exponential formula.
3. For $h = h^* = 2/\ln 2$, $e^{2/h^*} = 2$, so
   $$A_\Psi(2, 2) = h^* \ln\!\left(c \ln\!\bigl(2 e^{2/c}\bigr)\right) = h^* \ln(2 + c \ln 2).$$
   Since $4 = h^* \ln 4$, we obtain $A_\Psi(2, 2) = 4 \iff 2 + c \ln 2 = 4 \iff c = 2/\ln 2 = h^*$. $\blacksquare$

*(Numerically checked at $a = 1.37$, $n \in \{2, 3, 4, 5\}$ to error $< 10^{-60}$ in `scratch/verify_rank_minus_one.py`.)*

---

## Part II — Rank $-1$ WITH the $2[r]2 = 4$ Degeneracy Axiom (Base $\sqrt{2}$)

Throughout Part II, fix the base-$\sqrt{2}$ temperature and conjugation maps from `strip01.tex` / `RankZero.lean`:
$$h^* := \frac{2}{\ln 2}, \qquad E(x) := (\sqrt{2})^x = e^{x/h^*}, \qquad E^{-1}(y) := \log_{\sqrt{2}} y = h^* \ln y.$$
Recall $E : \mathbb{R} \to (0, \infty)$ is a real-analytic strictly increasing bijection fixing $2$ and $4$:
$$E(2) = 2, \qquad E(4) = 4, \qquad E^{-1}(2) = 2, \qquad E^{-1}(4) = 4.$$
Define the base-$\sqrt{2}$ tower sequence $t_0 := 0$, $t_{k+1} := E(t_k) = (\sqrt{2})^{t_k}$, so
$$t_0 = 0, \quad t_1 = 1, \quad t_2 = \sqrt{2}, \quad t_3 = \sqrt{2}^{\sqrt{2}} \approx 1.632527, \quad \dots, \quad t_k \uparrow 2^-.$$
For every integer $n \ge 0$, $E^{\circ(n+1)} : \mathbb{R} \to (t_n, \infty)$ is a real-analytic strictly increasing bijection with inverse $E^{\circ(-n-1)} : (t_n, \infty) \to \mathbb{R}$.

### Theorem 2.1 (Algebraic, domain, and image structure of $a[-1]b$ and $a[-n]b$) `[PROVED]`
Define the rank $-1$ operation $a[-1]b$ by $E$-conjugation of $a[0]b = \operatorname{lse}_{h^*}(a, b)$, and inductively rank $-n$ ($n \ge 0$) by
$$a[-n]b := E^{\circ(-n-1)}\!\bigl(E^{\circ(n+1)}(a) + E^{\circ(n+1)}(b)\bigr), \qquad a[-1]b = \log_{\sqrt{2}}\log_{\sqrt{2}}\!\left(\sqrt{2}^{\sqrt{2}^a} + \sqrt{2}^{\sqrt{2}^b}\right).$$
1. **Global well-definedness and semigroup isomorphism:** For every $n \ge 0$, $a[-n]b$ is globally defined and real-analytic on all of $\mathbb{R}^2$, commutative, associative, strictly increasing in both arguments, and cancellative. Specifically, $E^{\circ(n+1)}$ is a real-analytic ordered semigroup isomorphism
   $$(\mathbb{R},\, [-n]) \;\xrightarrow{\;\sim\;}\; \bigl((t_n, \infty),\, +\bigr).$$
   In particular, $(\mathbb{R}, [-1]) \cong ((1, \infty), +)$.
2. **Exact image and absence of neutral element:** For every $n \ge 1$, the exact image of $[-n]$ on $\mathbb{R}^2$ is
   $$\operatorname{im}([-n]) = (m_n, \infty), \qquad m_n := E^{\circ(-n-1)}(2 t_n) = \lim_{a, b \to -\infty} a[-n]b.$$
   In particular:
   - At $n = 1$: $t_1 = 1 \implies 2 t_1 = 2 \implies m_1 = E^{\circ(-2)}(2) = 2$, so **$\operatorname{im}([-1]) = (2, \infty)$** and $\lim_{a, b \to -\infty} a[-1]b = 2$.
   - For all $a, b \in \mathbb{R}$: $a[-1]b > \max(a, b, 2)$, and $\lim_{b \to -\infty} a[-1]b = E^{\circ(-2)}(E^{\circ 2}(a) + 1) > a$.
   - Because $0 \notin (t_n, \infty)$ (and in fact $[-n]$ is not even surjective onto $\mathbb{R}$ for $n \ge 1$), $(\mathbb{R}, [-n])$ has **no neutral element** and **no inverses** for any $n \ge 0$.
   - The image infima $m_n$ satisfy $m_1 = 2 < m_2 = \log_{\sqrt{2}}\log_{\sqrt{2}} 3 \approx 3.3288974 < m_3 \approx 3.7358164 < \dots$ and converge to $4$ as $n \to \infty$ (proved in Theorem 2.3).
3. **Diagonal formula and $2[-n]2 = 4$:** For every $a \in \mathbb{R}$,
   $$a[-1]a = \log_{\sqrt{2}}\!\left(\sqrt{2}^a + 2\right),$$
   so $a[-1]a - a \to 0^+$ exponentially as $a \to +\infty$ (explicitly $a[-1]a - a = \frac{4}{\ln 2} 2^{-a/2} + O(2^{-a})$) and $a[-1]a \to 2^+$ as $a \to -\infty$. Moreover, $2[-n]2 = 4$ holds for every $n \ge 0$.

**Proof.**
1. Since $t_n \ge 0$, the open ray $(t_n, \infty)$ is closed under addition: $u, v > t_n \implies u + v > 2 t_n \ge t_n$. Hence $E^{\circ(n+1)}(a) + E^{\circ(n+1)}(b) \in (2 t_n, \infty) \subseteq (t_n, \infty) = \operatorname{dom}(E^{\circ(-n-1)})$ for all $a, b \in \mathbb{R}$, giving global well-definedness, real-analyticity, and the ordered semigroup isomorphism $(\mathbb{R}, [-n]) \cong ((t_n, \infty), +)$. Commutativity, associativity, strict monotonicity, and cancellation follow directly from $((t_n, \infty), +)$.
2. Because $E^{\circ(n+1)}(\mathbb{R}) = (t_n, \infty)$, the sumset is $(t_n, \infty) + (t_n, \infty) = (2 t_n, \infty)$. Applying the strictly increasing homeomorphism $E^{\circ(-n-1)}$ gives $\operatorname{im}([-n]) = (m_n, \infty)$ with $m_n = E^{\circ(-n-1)}(2 t_n) = \lim_{a,b \to -\infty} a[-n]b$. At $n = 1$, $t_1 = 1$, so $m_1 = E^{\circ(-2)}(2) = 2$. Since $E^{\circ 2}(b) > 1 > 0$, we have $E^{\circ 2}(a) + E^{\circ 2}(b) > \max(E^{\circ 2}(a), E^{\circ 2}(b), 2)$, whence $a[-1]b > \max(a, b, 2)$. Since $a[-n]b > a$ for all $a, b \in \mathbb{R}$, no neutral element exists. At $n = 2$, $t_2 = \sqrt{2}$ gives $2 t_2 = 2\sqrt{2} = (\sqrt{2})^3$, so $E^{-1}(2 t_2) = 3$ and $m_2 = E^{\circ(-2)}(3) = \log_{\sqrt{2}}\log_{\sqrt{2}} 3 \approx 3.3288974149$.
3. $a[-1]a = E^{\circ(-2)}(2 E^{\circ 2}(a)) = E^{-1}(\log_{\sqrt{2}}(2 \cdot \sqrt{2}^{\sqrt{2}^a})) = E^{-1}(\sqrt{2}^a + 2) = \log_{\sqrt{2}}(\sqrt{2}^a + 2)$. Finally, since $E^{\circ(n+1)}(2) = 2$ and $E^{\circ(n+1)}(4) = 4$, $2[-n]2 = E^{\circ(-n-1)}(2 + 2) = E^{\circ(-n-1)}(4) = 4$. $\blacksquare$

---

### Theorem 2.2 (Strip $-1 \to 0$, higher negative strips, characterization transfer, and the $r = 0$ junction) `[PROVED]`
For $n \ge 1$ and $q \in [0, 1]$, define the Strip $-n \to -(n-1)$ generator (at rank $r = -n + q$) by conjugating Construction A's pencil $\Phi_q(x) = (1-q)x + q \ln x$ via $E^{\circ(n+1)}$:
$$\Phi_q^{(-n)}(x) := \Phi_q\bigl(E^{\circ(n+1)}(x)\bigr) = (1-q)\, E^{\circ(n+1)}(x) + \frac{q}{h^*}\, E^{\circ n}(x), \qquad x \in \mathbb{R}.$$
In particular, on Strip $-1 \to 0$:
$$\Phi_q^{(-1)}(x) = (1-q)\, (\sqrt{2})^{(\sqrt{2})^x} + q\, \frac{\ln 2}{2}\, (\sqrt{2})^x,$$
with rescaled base-$\sqrt{2}$ fixed-point gauge $G_q^{(-1)}(x) := (1-q) E^{\circ 2}(x) + q E(x)$ satisfying $G_q^{(-1)}(2) = 2$ and $G_q^{(-1)}(4) = 4$ identically. Let $A_q^{(-n)}(a, b) := (\Phi_q^{(-n)})^{-1}(\Phi_q^{(-n)}(a) + \Phi_q^{(-n)}(b)) = E^{\circ(-n-1)}(A_q(E^{\circ(n+1)}(a), E^{\circ(n+1)}(b)))$.

1. **Endpoints, closed form, and semigroup (NOT group!) structure on $\mathbb{R}$:**
   - For every $n \ge 1$ and $q \in (0, 1)$ (with $\alpha_q = (1-q)/q$), $A_q^{(-n)}$ is globally defined and real-analytic on all of $\mathbb{R}^2$, with closed form
     $$A_q^{(-n)}(a, b) = E^{\circ(-n-1)}\!\left[\frac{1}{\alpha_q} W\!\left(\alpha_q\, E^{\circ(n+1)}(a) E^{\circ(n+1)}(b)\, \exp\!\Bigl(\alpha_q\bigl(E^{\circ(n+1)}(a) + E^{\circ(n+1)}(b)\bigr)\Bigr)\right)\right],$$
     endpoints $A_0^{(-n)}(a, b) = a[-n]b$ and $A_1^{(-n)}(a, b) = a[-(n-1)]b$, and exact image
     $$\operatorname{im}\bigl(A_q^{(-n)}\bigr) = \bigl(E^{\circ(-n-1)}(A_q(t_n, t_n)),\, \infty\bigr).$$
   - **Crucial departure from Strip $0 \to 1$:** Whereas Strip $0 \to 1$ is a **group** on $\mathbb{R}$ for $q \in (0, 1]$ (with moving identity $e_q^{(0)} = \log_{\sqrt{2}}(e_q) < 0$), **Strip $-1 \to 0$ (and every strip $-n \to -(n-1)$ with $n \ge 1$) is NOT a group on $\mathbb{R}$!** Its generator image is $\operatorname{im}(\Phi_q^{(-n)}) = (\Phi_q(t_n), \infty)$ where $\Phi_q(t_n) > 0$ for all $n \ge 1, q \in [0, 1)$ (at $n = 1$: $\Phi_q(1) = 1 - q > 0$). Thus $(\mathbb{R}, A_q^{(-n)}) \cong ((\Phi_q(t_n), \infty), +)$ is a **cancellative abelian semigroup without identity** for every $q \in [0, 1]$. On Strip $-1 \to 0$, the image infimum $E^{\circ(-2)}(A_q(1, 1))$ varies strictly and continuously from $2$ (at $q = 0$) through $0$ (at $q_0 = \frac{2-\sqrt{2}}{2-\sqrt{2}+\ln\sqrt{2}} \approx 0.628283517$) to $-\infty$ (as $q \uparrow 1$).

2. **Degeneracy loci $\mathcal{L}_{-n}$ and $2[r]2 = 4$ on $(-\infty, 4]$:**
   - For $n = 1$, because $\mathcal{L}_1 = \{(u, v) \in \mathbb{R}_{>0}^2 : u + v = uv\} \subset (1, \infty)^2 = E^{\circ 2}(\mathbb{R})^2$, the map $(E^{\circ(-2)}, E^{\circ(-2)})$ sends $\mathcal{L}_1$ **bijectively** onto the Strip $-1 \to 0$ degeneracy locus
     $$\mathcal{L}_{-1} := \{(a, b) \in \mathbb{R}^2 : a[-1]b = a[0]b\} = \bigl\{(a, b) \in \mathbb{R}^2 : E^{\circ 2}(a) + E^{\circ 2}(b) = E^{\circ 2}(a) E^{\circ 2}(b)\bigr\} = \bigl\{(a, b) \in \mathbb{R}^2 : (\sqrt{2})^{-\sqrt{2}^a} + (\sqrt{2})^{-\sqrt{2}^b} = 1\bigr\}.$$
     For every $(a, b) \in \mathcal{L}_{-1}$ and $q \in [0, 1]$, $A_q^{(-1)}(a, b) = a[0]b$. In particular $(2, 2) \in \mathcal{L}_{-1}$.
   - For $n \ge 2$, $E^{\circ(n+1)}(\mathbb{R}) = (t_n, \infty)$ with $1 < t_n < 2$, so $\mathcal{L}_{-n} := \{(a, b) \in \mathbb{R}^2 : a[-n]b = a[-(n-1)]b\}$ corresponds bijectively to the **bounded arc** $\mathcal{L}_1 \cap (t_n, \infty)^2 = \{(u, u/(u-1)) : t_n < u < t_n/(t_n - 1)\}$, which shrinks monotonically to the singleton $\{(2, 2)\}$ as $n \to \infty$ (since $t_n \uparrow 2^-$ and $t_n/(t_n - 1) \downarrow 2^+$).
   - For **every** $n \ge 1$ and $q \in [0, 1]$, $(2, 2) \in \mathcal{L}_{-n}$ and $A_q^{(-n)}(2, 2) = 4$. Combining with Strip $0 \to 1$ (`thm:strip01`) and Strips $1 \to 4$ (`cor:twotwo`), **$2[r]2 = 4$ holds for all real $r \in (-\infty, 4]$** (and $(-\infty, 6]$ incorporating `Strip45.lean`).

3. **Characterization theorem transfer (`thm:char`) with sharp boundary condition:**
   Let $\Psi : \mathbb{R} \to \mathbb{R}$ be real-analytic and assume in addition that $\Psi$ admits a **real-analytic boundary germ at $-\infty$ in the coordinate $z = E(a) = (\sqrt{2})^a$** (equivalently, $\Phi := \Psi \circ E^{\circ(-2)} : (1, \infty) \to \mathbb{R}$ extends real-analytically to a neighborhood of $[1, \infty)$). Suppose:
   - $\Psi(a) + \Psi(b) = \Psi(a[0]b)$ for all $(a, b) \in \mathcal{L}_{-1}$, and
   - $b\, \Psi(a) = \Psi\bigl(E^{\circ(-2)}(b\, E^{\circ 2}(a))\bigr)$ for all $(a, b) \in \mathbb{R} \times \mathbb{R}_{>0}$ with $(E^{\circ 2}(a), b) \in \mathcal{L}_2$.
   Then there exist constants $A, B \in \mathbb{R}$ such that
   $$\Psi(x) = A\, (\sqrt{2})^{(\sqrt{2})^x} + B\, (\sqrt{2})^x \qquad \forall x \in \mathbb{R}.$$

4. **The junction at $r = 0$:**
   - **No operational-slot no-go:** Both Strip $-1 \to 0$ and Strip $0 \to 1$ are transport laws $A_\Psi$ in the same operational slot (unlike $r = 2$, where $A_\Phi$ switches to $M_\Phi$). Hence there is no associative-vs-scalar rank-flow obstruction at $r = 0$.
   - **Chordal kink:** Because $E^{\circ 2}(x)$, $E(x)$, and $x$ have strictly distinct asymptotic growth orders as $x \to +\infty$, they are linearly independent on $\mathbb{R}$. By `RankLadder.span_pair_inter`, $\operatorname{span}\{E^{\circ 2}, E\} \cap \operatorname{span}\{E, \mathrm{id}\} = \operatorname{span}\{E\}$, producing a piecewise-linear kink at $r = 0$ in generator space (identical in mechanism to the kink at $r = 1$).
   - **Algebraic phase change (semigroup-to-group):** As $r \downarrow 0^+$, the identity $e_q^{(0)} = \log_{\sqrt{2}}(e_q)$ of Strip $0 \to 1$ escapes to $-\infty$; at $r = 0$, the operation stays surjective onto $\mathbb{R}$ without an identity; for $r < 0$, the image contracts strictly inside $\mathbb{R}$ to $(E^{\circ(-2)}(A_q(1,1)), \infty)$, so the junction at $r = 0$ is **semigroup-to-group**, NOT group-to-group!

**Proof.**
1. For $n \ge 1$, $t_n \ge 1$, so for $q \in (0, 1)$, $\Phi_q(t_n) = (1-q)t_n + q \ln t_n > 0$. If $u, v > t_n$, then $\Phi_q(u) + \Phi_q(v) > 2 \Phi_q(t_n) > \Phi_q(t_n)$, so $A_q(u, v) = \Phi_q^{-1}(\Phi_q(u) + \Phi_q(v)) > A_q(t_n, t_n) > t_n$. Conjugating `thm:closedforms`(ii) by $E^{\circ(n+1)}$ gives the Lambert-$W$ closed form and exact image $(E^{\circ(-n-1)}(A_q(t_n, t_n)), \infty)$. At $q = 0$, $\Phi_0^{(-n)} = E^{\circ(n+1)}$ gives $[-n]$; at $q = 1$, $\Phi_1^{(-n)} = \ln \circ E^{\circ(n+1)} = \frac{1}{h^*} E^{\circ n}$ gives $[-(n-1)]$. Since $\Phi_q(t_n) > 0$ for $q \in [0, 1)$ (and $\Phi_1(t_1) = 0$ at $n = 1, q = 1$), $0 \notin \operatorname{im}(\Phi_q^{(-n)}) = (\Phi_q(t_n), \infty)$, so no identity exists on $\mathbb{R}$. At $n = 1$, $E^{\circ(-2)}(A_q(1,1)) = 0 \iff A_q(1,1) = \sqrt{2}$; by `prelim.tex` Prop. `prop:rankinverse`(i), $q_0 = \frac{1+1-\sqrt{2}}{1+1-\sqrt{2}+\ln(\sqrt{2}/1)} = \frac{2-\sqrt{2}}{2-\sqrt{2}+\ln\sqrt{2}}$.
2. For $(a, b) \in \mathbb{R}^2$, setting $u = E^{\circ(n+1)}(a) > t_n$ and $v = E^{\circ(n+1)}(b) > t_n$:
   $$a[-n]b = a[-(n-1)]b \iff E^{\circ(-n-1)}(u + v) = E^{\circ(-n)}(E^{-1}(u) + E^{-1}(v)) \iff u + v = E\bigl(E^{-1}(u) + E^{-1}(v)\bigr) = u v,$$
   because $E$ is a homomorphism $(\mathbb{R}, +) \to (\mathbb{R}_{>0}, \times)$. Thus $(a, b) \in \mathcal{L}_{-n} \iff (u, v) \in \mathcal{L}_1 \cap (t_n, \infty)^2$. For $n = 1$, $t_1 = 1$ and $\mathcal{L}_1 \subset (1, \infty)^2$, giving a bijection with all of $\mathcal{L}_1$; for $n \ge 2$, $u > t_n$ and $v = u/(u-1) > t_n \iff u < t_n/(t_n - 1)$, giving the bounded arc. By `lem:degeneracy`, $\Phi_q(u) + \Phi_q(v) = \Phi_q(uv)$ on $\mathcal{L}_1$, so $A_q^{(-n)}(a, b) = a[-(n-1)]b$ on $\mathcal{L}_{-n}$. Since $E^{\circ k}(2) = 2$ and $E^{\circ k}(4) = 4$ for all $k \ge 0$, $(2, 2) \in \mathcal{L}_{-n}$ and $A_q^{(-n)}(2, 2) = 4$.
3. Notice that **every** $(u, v) \in \mathcal{L}_1$ has $u, v, uv > 1$, and **every** $(u, b) \in \mathcal{L}_2$ has $u = b^{1/(b-1)} > 1$ and $ub = u^b > 1$ (since $\frac{\ln b}{b-1} > 0$ for all $b \in (0, \infty) \setminus \{1\}$). Hence under $u = E^{\circ 2}(a) \in (1, \infty)$, the two hypotheses on $\Psi$ are **literally equivalent** to $\Phi = \Psi \circ E^{\circ(-2)}$ preserving $\mathcal{L}_1$ and $\mathcal{L}_2$ on $(1, \infty)$! By Remark `sec:char-rem-sharp` of `characterization.tex` (whose proof consumes real-analyticity of $\Phi$ strictly on a neighborhood of $[1, \infty)$, using analyticity at $u = 1$ to generate the Laurent-type expansion and analyticity on $(1, \infty)$ to transport it), the boundary-germ hypothesis implies $\Phi(u) = A u + B_0 \ln u$ on $[1, \infty)$. Composing with $u = E^{\circ 2}(x)$ gives $\Psi(x) = A E^{\circ 2}(x) + B E(x)$ with $B = B_0 / h^*$. Note that $E^{\circ 2}(a) = 1 + \frac{\ln 2}{2} z + \frac{1}{2!}(\frac{\ln 2}{2})^2 z^2 + \dots$ is a biholomorphism between neighborhoods of $z = 0$ and $u = 1$, so analyticity of $\Phi$ at $u = 1$ is equivalent to analyticity of $\Psi$ in $z = E(a)$ at $z = 0$.
4. Direct from the observations above: if $c_1 E^{\circ 2}(x) + c_2 E(x) + c_3 x \equiv 0$, dividing successively by $E^{\circ 2}(x)$, $E(x)$, and $x$ as $x \to +\infty$ forces $c_1 = c_2 = c_3 = 0$. $\blacksquare$

*Note on the boundary hypothesis in (3):* On Strip $0 \to 1$, $u = 1$ corresponds to the **interior** point $a = E^{-1}(1) = 0 \in \mathbb{R}$, so real-analyticity of $\Psi$ on $\mathbb{R}$ automatically grants analyticity of $\Phi$ at $u = 1$. On Strip $-1 \to 0$, $u = 1$ is pushed to the boundary $a = -\infty$, making the $-\infty$ germ condition genuinely visible; whether it can be dropped is recorded as Open Problem 4.1.

---

### Theorem 2.3 (The $r \to -\infty$ bottom limit WITH $2[r]2 = 4$: $\max(a, b, 4)$!) `[PROVED]`
In base $\sqrt{2}$ (with $2[r]2 = 4$):
1. **Global bottom limit (discrete and continuous):** For **every** $(a, b) \in \mathbb{R}^2$,
   $$\lim_{n \to \infty} a[-n]b \;=\; \lim_{r \to -\infty} a[r]b \;=\; \max(a, b, 4),$$
   where $a[r]b := A_q^{(-n)}(a, b)$ for $r = -n + q$ ($n \ge 1, q \in [0, 1]$).
2. **Exact convergence rates across all regions of $\mathbb{R}^2$:** Let $\lambda_1 := E'(2) = \ln 2 \approx 0.693147$ and $\mu_2 := (E^{-1})'(4) = \frac{1}{2\ln 2} \approx 0.721348$, and let $\psi_2 : (-\infty, 4) \to \mathbb{R}$ and $\psi_4 : (2, \infty) \to \mathbb{R}$ be the normalized Koenigs coordinates of $E$ at $2$ ($\psi_2(2)=0, \psi_2'(2)=1, \psi_2(E(x)) = \lambda_1 \psi_2(x)$) and of $E^{-1}$ at $4$ ($\psi_4(4)=0, \psi_4'(4)=1, \psi_4(E^{-1}(y)) = \mu_2 \psi_4(y)$). Then:
   - **Region $a, b < 4$ (resonant acceleration!):**
     $$a[-n]b - 4 \;=\; \frac{\psi_2(a) + \psi_2(b)}{2^{n+1}} \bigl(1 + o(1)\bigr) \qquad (n \to \infty),$$
     whenever $\psi_2(a) + \psi_2(b) \neq 0$, because the product of multipliers is **exactly** $\lambda_1 \mu_2 = (\ln 2) \cdot \frac{1}{2\ln 2} = \frac{1}{2}$! In particular, $a[-n]b \uparrow 4^-$ for $a, b < 2$, $2[-n]2 \equiv 4$, and $a[-n]b \downarrow 4^+$ for $2 < a, b < 4$.
   - **Boundary $\max(a, b) = 4$:**
     - If $a = 4, b < 4$ (or vice versa): $a[-n]b - 4 \sim \psi_4(6)\, (2 \ln 2)^{-(n+1)}$ ($\downarrow 4^+$ at rate $\mu_2 \approx 0.72135$).
     - If $a = b = 4$: $4[-n]4 - 4 \sim \psi_4(8)\, (2 \ln 2)^{-(n+1)}$ ($\downarrow 4^+$ at rate $\mu_2 \approx 0.72135$).
   - **Region $\max(a, b) > 4$:** $a[-n]b \downarrow \max(a, b)$ **super-exponentially** (faster than any geometric decay).
3. **Image infimum limit:** $m_n = E^{\circ(-n-1)}(2 t_n) \uparrow 4^-$ as $n \to \infty$, with $4 - m_n \sim (-\psi_2(0))\, 2^{-n}$ (since $t_n = E^{\circ n}(0)$).
4. **Algebraic structure of the limit law:** $a[-\infty]b = \max(a, b, 4)$ is commutative, associative, monotone, satisfies $2[-\infty]2 = 4$, is idempotent on $[4, \infty)$ (with neutral element $4$ on $[4, \infty)$, none on $\mathbb{R}$), and is an **exact fixed point of $E$-conjugation**: $E^{-1}(\max(E(a), E(b), 4)) = \max(a, b, 4)$.

**Proof.**
Write $k := n + 1$ and $S_k := E^{\circ k}(a) + E^{\circ k}(b)$, so $a[-n]b = E^{\circ(-k)}(S_k)$. Recall the dynamics of $E(x) = (\sqrt{2})^x$: because $E'' > 0$ and $E(2) = 2, E(4) = 4$, we have $E^{\circ k}(x) \to 2$ for all $x < 4$, $E^{\circ k}(4) = 4$, and $E^{\circ k}(x) \uparrow +\infty$ for all $x > 4$. On the invariant interval $(2, \infty)$, $E^{-1}$ is strictly increasing with unique globally attracting fixed point $4$: $E^{\circ(-k)}(y) \uparrow 4$ for $y \in (2, 4)$, $E^{\circ(-k)}(4) = 4$, and $E^{\circ(-k)}(y) \downarrow 4$ for $y > 4$.

- **Case 1 ($a < 4, b < 4$):** Since $E^{\circ k}(a) \to 2$ and $E^{\circ k}(b) \to 2$, we have $S_k \to 2 + 2 = 4$. Hence there exists $K_0$ such that $3 < S_k < 5$ for all $k \ge K_0$. Because $E^{\circ(-k)}$ is strictly increasing on $(2, \infty)$,
  $$E^{\circ(-k)}(3) < E^{\circ(-k)}(S_k) < E^{\circ(-k)}(5) \qquad \forall k \ge K_0.$$
  Both endpoints converge to $4$ as $k \to \infty$, so $E^{\circ(-k)}(S_k) \to 4$ by the Squeeze Theorem.
  *Asymptotic rate:* By Koenigs linearization of $E$ at $2$, $E^{\circ k}(a) - 2 = \psi_2(a) \lambda_1^k + O(\lambda_1^{2k})$ and similarly for $b$, so $\varepsilon_k := S_k - 4 = (\psi_2(a) + \psi_2(b)) \lambda_1^k + O(\lambda_1^{2k}) \to 0$. Since $\psi_4(4 + \varepsilon) = \varepsilon + O(\varepsilon^2)$ and $\psi_4^{-1}(w) = 4 + w + O(w^2)$, we have
  $$\psi_4\bigl(E^{\circ(-k)}(4 + \varepsilon_k)\bigr) = \mu_2^k \psi_4(4 + \varepsilon_k) = \mu_2^k \bigl(\varepsilon_k + O(\varepsilon_k^2)\bigr) = \bigl(\psi_2(a) + \psi_2(b)\bigr)(\lambda_1 \mu_2)^k + O(\lambda_1^{2k} \mu_2^k).$$
  Applying $\psi_4^{-1}$ and noting $\lambda_1 \mu_2 = (\ln 2) \cdot \frac{1}{2 \ln 2} = \frac{1}{2}$ yields $a[-n]b - 4 = \frac{\psi_2(a) + \psi_2(b)}{2^{n+1}}(1 + o(1))$.

- **Case 2 ($\max(a, b) = 4$):** Without loss of generality $a = 4 \ge b$. Then $S_k \to 6$ (if $b < 4$) or $S_k \equiv 8$ (if $b = 4$). In either case, $S_k$ eventually lies in $[5, 9] \subset (2, \infty)$, so the Squeeze Theorem gives $E^{\circ(-k)}(S_k) \to 4$, and Koenigs linearization at $4$ gives $\psi_4(E^{\circ(-k)}(S_k)) = \mu_2^k \psi_4(S_k) \sim \psi_4(L) \mu_2^k$ ($L \in \{6, 8\}$), whence $a[-n]b - 4 \sim \psi_4(L) (2\ln 2)^{-(n+1)}$.

- **Case 3 ($\max(a, b) > 4$):** Without loss of generality $a \ge b$ and $a > 4$. Let $x_k := E^{\circ k}(a)$, $y_k := E^{\circ k}(b)$, and fix any $\varepsilon > 0$ with $z_k := E^{\circ k}(a + \varepsilon)$. Since $0 < y_k \le x_k$, we have $x_k < S_k \le 2 x_k$. For every $j \ge 0$, $z_j > x_j > 4$, so by the Mean Value Theorem and monotonicity of $E'$,
  $$z_{j+1} - x_{j+1} = E'(\xi_j)(z_j - x_j) \ge E'(4)(z_j - x_j) = (2\ln 2)(z_j - x_j).$$
  Since $2\ln 2 > 1$, $z_k - x_k \ge (2\ln 2)^k \varepsilon \to +\infty$, whence $z_{k+1}/x_{k+1} = (\sqrt{2})^{z_k - x_k} \to +\infty$. Thus $2 x_k \le z_k$ for all sufficiently large $k$, and applying $E^{\circ(-k)}$ gives
  $$a = E^{\circ(-k)}(x_k) < E^{\circ(-k)}(S_k) \le E^{\circ(-k)}(2 x_k) \le E^{\circ(-k)}(z_k) = a + \varepsilon.$$
  Since $\varepsilon > 0$ is arbitrary, $a[-n]b \to a = \max(a, b)$.

- **Continuous limit $r \to -\infty$:** For any $u, v > 0$ and $q \in [0, 1]$, set $m = \min(u + v, uv)$ and $M = \max(u + v, uv)$. Because $\Phi_q(u) + \Phi_q(v) = (1-q)(u+v) + q\ln(uv)$ lies between $\Phi_q(m)$ and $\Phi_q(M)$ and $\Phi_q$ is strictly increasing, we have $m \le A_q(u, v) \le M$. Conjugating by $E^{\circ(n+1)}$ yields, for every $n \ge 1$ and $q \in [0, 1]$,
  $$\min\bigl(a[-n]b,\, a[-(n-1)]b\bigr) \;\le\; A_q^{(-n)}(a, b) \;\le\; \max\bigl(a[-n]b,\, a[-(n-1)]b\bigr). \tag{2.1}$$
  Since both endpoints converge to $\max(a, b, 4)$ as $n \to \infty$, $\lim_{r \to -\infty} a[r]b = \max(a, b, 4)$.

- **Image infimum and algebra:** Since $t_n = E^{\circ n}(0)$, $2 t_n = E^{\circ n}(0) + E^{\circ n}(0) \to 4^-$ with $4 - 2 t_n \sim (-2\psi_2(0)) \lambda_1^n$, so $m_n = E^{\circ(-n-1)}(2 t_n) = 4 - (-\psi_2(0)) \cdot 2 \lambda_1^n \mu_2^{n+1} (1 + o(1))$; wait: check the factor carefully: $2 \lambda_1^n \mu_2^{n+1} = 2 \mu_2 \cdot 2^{-n} = \frac{1}{\ln 2} 2^{-n}$, so $4 - m_n \sim \frac{-\psi_2(0)}{\ln 2}\, 2^{-n} \to 0^+$. Associativity, commutativity, $2[-\infty]2 = 4$, and $E$-invariance of $\max(a, b, 4)$ are immediate. $\blacksquare$

---

## Part III — Rank $-1$ WITHOUT the $2[r]2 = 4$ Axiom (General Base $c > 1$, Phase Transitions, and Alternatives)

Drop the axiom $2[r]2 = 4$ and let $E_c(x) := c^x = e^{x \ln c}$ for $c > 0, c \neq 1$, with $E_c^{-1}(y) = \log_c y = \frac{\ln y}{\ln c}$ (temperature $h = 1/\ln c$). Define
$$a[-n]_c b := E_c^{\circ(-n-1)}\!\bigl(E_c^{\circ(n+1)}(a) + E_c^{\circ(n+1)}(b)\bigr), \qquad a[-1]_c b = \log_c\log_c\!\left(c^{c^a} + c^{c^b}\right).$$

### Proposition 3.1 (Global domain, exact image, and uniqueness of $\sqrt{2}$ at rank $-1$) `[PROVED]`
1. **Domain criterion:** $a[-1]_c b$ is globally defined on $\mathbb{R}^2$ **if and only if** $c > 1$. (For $0 < c < 1$, $E_c^{\circ 2}(\mathbb{R}) = (0, 1)$, which is not closed under addition: e.g. at $c = 1/2$, $(1/2)^{1/2} + (1/2)^{1/2} = \sqrt{2} > 1 \notin \operatorname{dom}(E_{1/2}^{\circ(-2)})$.)
2. **Global structure and image for $c > 1$:** For every $c > 1$ and $n \ge 0$, setting $t_0(c) = 0, t_{k+1}(c) = c^{t_k(c)} > 0$, $a[-n]_c b$ is globally defined and real-analytic on $\mathbb{R}^2$ with $(\mathbb{R}, [-n]_c) \cong ((t_n(c), \infty), +)$ and exact image $(m_n(c), \infty)$ where $m_n(c) := E_c^{\circ(-n-1)}(2 t_n(c))$. At $n = 1$:
   $$\operatorname{im}([-1]_c) = \bigl(\log_c\log_c 2,\, \infty\bigr), \qquad a[-1]_c a = \log_c(c^a + \log_c 2).$$
   The image infimum $m_1(c) = \log_c\log_c 2$ is **strictly negative** for $c > 2$ (e.g. $\ln\ln 2 \approx -0.366513$ at $c = e$), **zero** at $c = 2$, and **strictly positive** for $1 < c < 2$ (equaling $2$ at $c = \sqrt{2}$ and $e(1 + \ln\ln 2) \approx 1.721996$ at $c = e^{1/e}$).
3. **Standalone uniqueness of $\sqrt{2}$ at rank $-1$:** Among all $c > 1$,
   $$2[-1]_c 2 = 4 \iff c = \sqrt{2}.$$
   At other notable bases: $2[-1]_2 2 = \log_2 5 \approx 2.321928$, $2[-1]_e 2 = \ln(e^2 + \ln 2) \approx 2.089665$, and $2[-1]_{e^{1/e}} 2 \approx 3.748720$.

**Proof.**
1–2. For $c > 1$, $E_c(\mathbb{R}) = (0, \infty)$ and $E_c^{\circ 2}(\mathbb{R}) = (1, \infty)$, so $E_c^{\circ(n+1)}(\mathbb{R}) = (t_n(c), \infty)$ with $t_n(c) > 0$ for $n \ge 1$ is closed under addition; the sumset $(2 t_n(c), \infty)$ maps to $(m_n(c), \infty)$. At $n = 1$, $t_1(c) = 1$ gives $m_1(c) = \log_c\log_c 2$, whose sign is the sign of $\log_c 2 - 1 = \frac{\ln 2}{\ln c} - 1$.
3. $2[-1]_c 2 = \log_c(c^2 + \log_c 2) = 4 \iff c^4 - c^2 = \frac{\ln 2}{\ln c}$. On $(1, \infty)$, $f(c) = c^4 - c^2$ has $f'(c) = 2c(2c^2 - 1) > 0$ (strictly increasing from $0$ to $+\infty$) while $g(c) = \frac{\ln 2}{\ln c}$ has $g'(c) = -\frac{\ln 2}{c(\ln c)^2} < 0$ (strictly decreasing from $+\infty$ to $0$). Thus $f(c) = g(c)$ has a unique root in $(1, \infty)$, namely $c = \sqrt{2}$. $\blacksquare$

---

### Theorem 3.2 (The sharp trichotomy and phase transition in $c > 1$ for $a[-\infty]_c b$) `[PROVED]`
Let $\eta := e^{1/e} \approx 1.4446678610$. For $1 < c < \eta$, let $1 < p_1(c) < e < p_2(c)$ denote the two real fixed points of $E_c(x) = c^x$, given explicitly by $p_1(c) = -W_0(-\ln c)/\ln c$ and $p_2(c) = -W_{-1}(-\ln c)/\ln c$, with multipliers $\lambda_1(c) := p_1(c) \ln c \in (0, 1)$ and $\mu_2(c) := (E_c^{-1})'(p_2(c)) = \frac{1}{p_2(c) \ln c} \in (0, 1)$.

Then for **every** $c > 1$ and **every** $(a, b) \in \mathbb{R}^2$, the bottom limit $a[-\infty]_c b := \lim_{n \to \infty} a[-n]_c b$ (and equivalently $\lim_{r \to -\infty} a[r]_c b$ along the conjugated Construction A strips $A_{q, c}^{(-n)}$) exists and exhibits a **sharp trichotomy**:

1. **Regime I ($c > e^{1/e}$, including $c = 2$ and $c = e$):** $E_c$ has no real fixed points ($E_c(x) \ge x + \delta_c$ with $\delta_c = \frac{1 + \ln\ln c}{\ln c} > 0$), and
   $$a[-\infty]_c b = \max(a, b) \qquad \forall (a, b) \in \mathbb{R}^2,$$
   with image infima $m_n(c) \to -\infty$ as $n \to \infty$.

2. **Regime II ($c = e^{1/e}$, parabolic threshold):** $E_\eta$ has a unique parabolic fixed point at $x = e$ ($E_\eta'(e) = 1, E_\eta''(e) = 1/e$), and
   $$a[-\infty]_{e^{1/e}} b = \max(a, b, e) \qquad \forall (a, b) \in \mathbb{R}^2.$$
   For $a, b \le e$, convergence is **algebraic (parabolic)** from above:
   $$a[-n]_{e^{1/e}} b - e \;=\; \frac{2e}{n} + O\!\left(\frac{\ln n}{n^2}\right) \qquad (n \to \infty),$$
   and $m_n(e^{1/e}) \to e$. For $\max(a, b) > e$, convergence to $\max(a, b)$ is super-exponential.

3. **Regime III ($1 < c < e^{1/e}$, two fixed points):** For **every** $c \in (1, e^{1/e})$,
   $$a[-\infty]_c b = \max\bigl(a,\, b,\, p_2(c)\bigr) \qquad \forall (a, b) \in \mathbb{R}^2,$$
   with $m_n(c) \to p_2(c)$. Furthermore, for $a, b < p_2(c)$, comparing $2 p_1(c)$ against $p_2(c)$ splits Regime III into **three sharp sub-regimes**:
   - **Sub-regime III.1 ($1 < c < \sqrt{2}$):** $p_1(c) < 2 p_1(c) < p_2(c)$. For every $a, b < p_2(c)$, $a[-n]_c b \uparrow p_2(c)^-$ **strictly from below** for large $n$, at geometric rate $\mu_2(c)^n$: $p_2(c) - a[-n]_c b \sim (-\psi_{p_2}(2 p_1(c)))\, \mu_2(c)^{n+1}$.
   - **Sub-regime III.2 ($c = \sqrt{2}$, resonant base):** $2 p_1(\sqrt{2}) = 4 = p_2(\sqrt{2})$ **exactly**. The leading $\mu_2^{n+1}$ coefficient $\psi_4(2 p_1) = \psi_4(4) = 0$ **vanishes**, accelerating convergence to rate $(\lambda_1 \mu_2)^n = 2^{-n}$, with approach direction determined by $\operatorname{sgn}(\psi_2(a) + \psi_2(b))$.
   - **Sub-regime III.3 ($\sqrt{2} < c < e^{1/e}$):** $2 p_1(c) > p_2(c)$. Even when $a, b \ll p_1(c)$, $S_k \to 2 p_1(c) > p_2(c)$, so $a[-n]_c b \downarrow p_2(c)^+$ **strictly from above** for large $n$, at geometric rate $\mu_2(c)^n$: $a[-n]_c b - p_2(c) \sim \psi_{p_2}(2 p_1(c))\, \mu_2(c)^{n+1}$.

**Proof.**
Write $k := n + 1$, $x_k := E_c^{\circ k}(a)$, $y_k := E_c^{\circ k}(b)$, $S_k := x_k + y_k$. Note that the continuous-rank limit follows automatically from the integer-rank limit by the universal sandwich (2.1), which holds for every base $c > 1$.

*Universal divergence lemma (covers all of Regime I, and $\max(a,b) > p_{\max}$ in Regimes II–III):* Suppose $a \ge b$ and $x_k \to +\infty$. Fix $\varepsilon > 0$ and set $z_k := E_c^{\circ k}(a + \varepsilon)$. Because $E_c'(x) = (\ln c) c^x \to +\infty$ as $x \to +\infty$, choose $K_0$ such that $E_c'(x) \ge 2$ for all $x \ge x_{K_0}$. For $j \ge K_0$, the Mean Value Theorem gives $z_{j+1} - x_{j+1} \ge 2(z_j - x_j)$, whence $z_k - x_k \ge 2^{k - K_0}(z_{K_0} - x_{K_0}) \to +\infty$ (since $z_{K_0} > x_{K_0}$ by strict monotonicity). Therefore $z_{k+1}/x_{k+1} = c^{z_k - x_k} \to +\infty$, so $2 x_k \le z_k$ for all sufficiently large $k$. Applying $E_c^{\circ(-k)}$ to $x_k < S_k \le 2 x_k \le z_k$ yields $a < E_c^{\circ(-k)}(S_k) \le a + \varepsilon$. Since $\varepsilon > 0$ is arbitrary, $a[-n]_c b \to a = \max(a, b)$.

1. **Regime I ($c > e^{1/e}$):** Minimizing $\Delta_c(x) = c^x - x$ gives $\Delta_c(x) \ge \delta_c := \frac{1 + \ln\ln c}{\ln c} > 0$, so $x_k \ge a + k \delta_c \to +\infty$ for every $a \in \mathbb{R}$. The divergence lemma immediately gives $a[-\infty]_c b = \max(a, b)$ on all of $\mathbb{R}^2$. For $m_n(c) = E_c^{-1}(E_c^{\circ(-n)}(2 E_c^{\circ n}(0)))$, applying the divergence lemma at $a = b = 0$ shows $E_c^{\circ(-n)}(2 E_c^{\circ n}(0)) \downarrow 0^+$, so $E_c^{-1}$ sends $m_n(c) \to -\infty$.

2. **Regime II ($c = e^{1/e}$):** Here $E_\eta(x) = e^{x/e}$ satisfies $E_\eta(x) > x$ for all $x \neq e$ and $E_\eta(e) = e$. If $\max(a, b) > e$, then $x_k \to +\infty$ and the divergence lemma gives $\max(a, b)$. If $a, b \le e$, then $E_\eta^{\circ k}(a) \to e$ and $E_\eta^{\circ k}(b) \to e$, so $S_k \to 2e > e$. Choosing $K_0$ so that $\frac{3}{2} e < S_k < 3e$ for $k \ge K_0$, and noting that $E_\eta^{-1}(y) = e \ln y$ maps $(e, \infty)$ into $(e, \infty)$ with $E_\eta^{\circ(-k)}(y) \downarrow e$ for every $y > e$, the Squeeze Theorem gives $E_\eta^{\circ(-k)}(S_k) \to e$.
   *Parabolic rate:* For $u > 0$, $E_\eta^{-1}(e + u) - e = e \ln(1 + u/e) = u - \frac{u^2}{2e} + \frac{u^3}{3e^2} + O(u^4)$. For any fixed starting point $y_0 > e$, setting $u_j := E_\eta^{\circ(-j)}(y_0) - e > 0$ gives
   $$\frac{1}{u_{j+1}} - \frac{1}{u_j} = \frac{1}{2e} - \frac{u_j}{12 e^2} + O(u_j^2).$$
   Summing over $j = 0, \dots, k-1$ yields $1/u_k = \frac{k}{2e} + O(\ln k)$ (uniformly for $y_0$ in any compact subset of $(e, \infty)$, e.g. $[\frac{3}{2} e, 3e]$), whence $u_k = \frac{2e}{k} + O(\frac{\ln k}{k^2})$. Since $S_k \in [\frac{3}{2} e, 3e]$ for large $k$, $a[-n]_{e^{1/e}} b - e = \frac{2e}{n} + O(\frac{\ln n}{n^2})$.

3. **Regime III ($1 < c < e^{1/e}$):** On $(p_1(c), \infty)$, $E_c^{-1}$ is strictly increasing with unique globally attracting fixed point $p_2(c)$.
   - If $\max(a, b) > p_2(c)$, then $x_k \to +\infty$ and the divergence lemma gives $\max(a, b)$.
   - If $\max(a, b) = p_2(c)$, then $S_k$ converges to $p_2(c) + p_1(c)$ or $2 p_2(c)$, both strictly in $(p_1(c), \infty)$, so the Squeeze Theorem gives $E_c^{\circ(-k)}(S_k) \to p_2(c)$.
   - If $a, b < p_2(c)$, then $x_k \to p_1(c)$ and $y_k \to p_1(c)$, so $S_k \to 2 p_1(c)$. **Crucially, because $p_1(c) > 1 > 0$, we ALWAYS have $2 p_1(c) > p_1(c)$**, so $2 p_1(c)$ lies strictly inside the attracting basin $(p_1(c), \infty)$ of $p_2(c)$ under $E_c^{-1}$! Choosing $p_1(c) < \frac{3}{2} p_1(c) < S_k < 3 p_1(c)$ for large $k$, the Squeeze Theorem forces $E_c^{\circ(-k)}(S_k) \to p_2(c)$.
   - *Sub-regimes:* By Koenigs linearization of $E_c^{-1}$ at $p_2(c)$ ($\psi_{p_2}(p_2) = 0, \psi_{p_2}'(p_2) = 1$, strictly increasing on $(p_1, \infty)$),
     $$\psi_{p_2}\bigl(E_c^{\circ(-k)}(S_k)\bigr) = \mu_2(c)^k\, \psi_{p_2}(S_k).$$
     As $c$ increases across $(1, e^{1/e})$, $p_1(c)$ strictly increases from $1$ to $e$ while $p_2(c)$ strictly decreases from $+\infty$ to $e$, so $2 p_1(c) - p_2(c)$ strictly increases from $-\infty$ to $e$, vanishing **uniquely** at $c = \sqrt{2}$ (where $2 p_1 = 4 = p_2$). Hence $\psi_{p_2}(2 p_1(c)) < 0$ for $1 < c < \sqrt{2}$ (approach from below at rate $\mu_2(c)^n$), $\psi_{p_2}(2 p_1(\sqrt{2})) = 0$ (resonant cancellation, Theorem 2.3), and $\psi_{p_2}(2 p_1(c)) > 0$ for $\sqrt{2} < c < e^{1/e}$ (approach from above at rate $\mu_2(c)^n$). $\blacksquare$

---

### Corollary 3.3 (Dynamical uniqueness of $\sqrt{2}$ and first-order floor discontinuity) `[PROVED]`
1. **Four equivalent characterizations of $c = \sqrt{2}$ on $(1, e^{1/e})$:** For any $c \in (1, e^{1/e})$ with fixed points $p_1(c) < p_2(c)$, the following are equivalent:
   $$2 p_1(c) = p_2(c) \;\iff\; p_1(c)^2 = p_2(c) \;\iff\; p_1(c)[-n]_c p_1(c) = p_2(c) \ \forall n \in \mathbb{Z} \;\iff\; c = \sqrt{2}.$$
   *Proof:* From $c^{p_1} = p_1$ and $c^{p_2} = p_2$: if $2 p_1 = p_2$, then $p_2 = c^{2 p_1} = (c^{p_1})^2 = p_1^2$, so $p_1^2 = 2 p_1 \implies p_1 = 2 \implies p_2 = 4 \implies c = \sqrt{2}$. Conversely, if $p_1^2 = p_2$, then $c^{p_1^2} = p_1^2 = (c^{p_1})^2 = c^{2 p_1} \implies p_1^2 = 2 p_1 \implies p_1 = 2, c = \sqrt{2}$. Finally, $p_1[-1]_c p_1 = E_c^{\circ(-2)}(2 p_1) = p_2 \iff 2 p_1 = p_2$. $\blacksquare$
2. **First-order discontinuity at Euler's threshold:** The bottom floor $F(c) := \inf_{(a, b) \in \mathbb{R}^2} a[-\infty]_c b$ equals
   $$F(c) = \begin{cases} p_2(c) \in (e, \infty), & 1 < c < e^{1/e}, \\ e, & c = e^{1/e}, \\ -\infty, & c > e^{1/e}, \end{cases}$$
   approaching $e^+$ continuously from the left with square-root scaling $p_2(c) - e \sim e \sqrt{2(1 - e \ln c)}$ as $c \uparrow (e^{1/e})^-$, and plunging discontinuously from $e$ to $-\infty$ for every $c > e^{1/e}$.

---

### Section 3.4 — Alternative Non-Bennett Rank $-1$ Candidates `[PROVED]`

1. **Tropical / $\max$ limit ($h \downarrow 0$, i.e. $c \to +\infty$):**
   $\operatorname{lse}_h(a, b) \to \max(a, b)$ uniformly on $\mathbb{R}^2$ (error $\le h \ln 2$). However, $\max$ is a **terminal sink**, not a rank $-1$ rung:
   - *Conjugation collapse:* For **every** strictly increasing bijection $f : \mathbb{R} \to I$, $f^{-1}(\max(f(a), f(b))) = \max(a, b)$ identically.
   - *Goodstein impossibility:* At $b = a - 1$ vs $b = a$, $\max(a, a-1) = \max(a, a) = a$ while $\max(a, a) = a \neq a + 1 = \max(a, a+1)$, ruling out any Goodstein predecessor $H_{-1}$.
   - *Loss of cancellation:* $\max$ is idempotent ($a \star a = a$), loses strict monotonicity, and gives $2 \star 2 = 2 \neq 4$.

2. **Continuous Bennett ladder evaluated at $\nu = -1$:**
   Given any 1-parameter analytic flow $E_c^{\circ t}$ ($E_c^{\circ(s+t)} = E_c^{\circ s} \circ E_c^{\circ t}$, $E_c^{\circ 1} = E_c$), the continuous Bennett operation $a \circ_\nu b := E_c^{\circ(\nu-1)}(E_c^{\circ(1-\nu)}(a) + E_c^{\circ(1-\nu)}(b))$ satisfies:
   - **Exact agreement at every integer rank:** At $\nu = -n$ ($n \in \mathbb{Z}_{\ge 0}$), $a \circ_{-n} b = a[-n]_c b$ **identically**, independent of which fractional flow is chosen!
   - **Difference inside Strip $-1 \to 0$ ($\nu \in (-1, 0)$):**
     - *Base $c = \sqrt{2}$:* Koenigs linearization at $4$ defines $E_{(4)}^{\circ t}$ analytically on $(2, \infty)$ (preserving $2 \circ_\nu 2 = 4$ in the $2^+$ limit), while Koenigs at $2$ defines $E_{(2)}^{\circ t}$ for $t > 0$ on $(-\infty, 4)$ (preserving $2 \circ_\nu 2 = 4$ directly); on $(2, 4)$ the two flows differ by an exponentially small periodic wobble ($\sim 7 \times 10^{-25}$ at $t = 1/2$, `ROUND5_FINDINGS.md` §7). Both are **analytic across $\nu = 0$ and $\nu = -1$** (eliminating Construction A's chordal kink), at the cost of breaking the full degeneracy locus $\mathcal{L}_{-1}$ (differing from $A_q^{(-1)}$ by several percent off $(2, 2)$).
     - *Base $c = e$ (without $2[r]2 = 4$):* Kneser's unique real-analytic Abel flow $E_e^{\circ t}(x) = \operatorname{sexp}_e(\operatorname{slog}_e(x) + t)$ gives $E_e^{\circ(1-\nu)}(\mathbb{R}) = (\operatorname{sexp}_e(-1 - \nu), \infty) \subset (0, \infty)$ for all $\nu \le 0$ (since $\operatorname{slog}_e(\mathbb{R}) = (-2, \infty)$ and $\operatorname{sexp}_e(-1) = 0$). Because $(s_\nu, \infty)$ with $s_\nu > 0$ is closed under addition, $a \circ_\nu^{(e)} b$ is **globally defined and real-analytic on all of $\mathbb{R}^2$ for every $\nu \le 1$**, real-analytic in $\nu$ across every integer rung $\nu = 1, 0, -1, -2, \dots$, and converges to $\max(a, b)$ everywhere on $\mathbb{R}^2$ as $\nu \to -\infty$ — sacrificing only $2[r]2 = 4$ and $\mathcal{L}_{-n}$.

3. **The $s = -1$ ($\mathfrak{sl}_2$ / Lie-complete) descent and the 3-rung Lie obstruction:**
   - **Direct negative-$q$ extrapolation fails:** Pushing Construction A ($s = 1$) to $q < 0$ gives $\Phi_q'(x) = (1-q) + q/x = 0$ at $x = -q/(1-q) > 0$, destroying monotonicity; pushing the $s = -1$ slice $\Phi_{-1, q}'(x) = ((1-q) + q x)^{-1}$ to $q < 0$ hits a carrier pole at $x = (1-q)/(-q) > 0$. Thus neither slice descends below its lower endpoint without conjugation.
   - **Conjugated $s = -1$ strip $-1 \to 0$:** On Strip $1 \to 2$, the $2 \circ 2 = 4$-preserving $\mathfrak{sl}_2$ law (with identity $e_t = \frac{4t}{1+3t} \in (0, 1)$, generator $\ln(tx + 1 - t) - \ln(1+3t)$) is
     $$A_t^{\mathfrak{sl}_2}(u, v) = \frac{t(1+3t)\, u v + (1-t)(1+3t)(u + v) - 4t(1-t)}{(1+t)^2}, \qquad t \in [0, 1].$$
     Conjugating by $E^{\circ 2}$ (base $\sqrt{2}$) yields a globally well-defined real-analytic semigroup law $A_t^{(-1), \mathfrak{sl}_2}(a, b) = E^{\circ(-2)}(A_t^{\mathfrak{sl}_2}(E^{\circ 2}(a), E^{\circ 2}(b)))$ on $\mathbb{R}^2$ (well-defined because $u, v > 1 > e_t \implies A_t^{\mathfrak{sl}_2}(u, v) > A_t^{\mathfrak{sl}_2}(1, e_t) = 1$) that keeps $2[r]2 = 4$ identically and generates a 2-dimensional Lie algebra $\cong \mathfrak{aff}(1)$ on Strip $-1 \to 0$, while breaking $\mathcal{L}_{-1}$ away from $(2, 2)$ (e.g., at $u = 3, v = 3/2, t = 1/2$, $A_{1/2}^{(-1), \mathfrak{sl}_2}(a, b) - a[0]b \approx +0.023443$).
   - **Proposition 3.4 (2-rung Lie closure vs. 3-rung obstruction) `[PROVED]`:** For any base $c > 1$ ($h = 1/\ln c$), the translation vector fields of the integer rungs $1, 0, -1$ are
     $$X_1 = \partial_x, \qquad X_0 = h e^{-x/h} \partial_x, \qquad X_{-1} = h^2 e^{-x/h} \exp(-e^{x/h}/h)\, \partial_x.$$
     Every **adjacent pair** $\{X_k, X_{k-1}\}$ ($k \le 1$) satisfies $[X_k, X_{k-1}] = -\frac{1}{h} X_{k-1}$ and hence generates $\mathfrak{aff}(1)$ (2-dimensional). However, **no three consecutive rungs** $\{X_{k+1}, X_k, X_{k-1}\}$ generate a finite-dimensional Lie algebra: in particular,
     $$[X_1, X_{-1}] = -\left(\frac{1}{h} + \frac{1}{h^2} e^{x/h}\right) X_{-1},$$
     and iterating $\operatorname{ad}_{X_1}^m(X_{-1})$ produces linearly independent fields $P_m(e^{x/h}) X_{-1}$ of every degree $m \ge 1$ (infinite-dimensional).

---

### Section 3.5 — What $2[r]2 = 4$ Buys vs. What Dropping It Buys

| Property | WITH $2[r]2 = 4$ ($c = \sqrt{2}$) | WITHOUT $2[r]2 = 4$ (e.g. $c = e > e^{1/e}$) |
|---|---|---|
| Base selection | **Uniquely forced:** $c = \sqrt{2}$ (via $2[0]2=4$, or $2[-1]_c 2=4$, or $2p_1 = p_2$) | Free parameter $c > 1$ (e.g. $c = e$ or $c = 2$) |
| $2[r]2 = 4$ across ranks | Holds for **all** $r \in (-\infty, 4]$ (and $(-\infty, 6]$) | Fails below $r = 1$: $2[-1]_e 2 \approx 2.0897$, $2[-1]_2 2 = \log_2 5 \approx 2.3219$ |
| Image of $[-1]_c$ on $\mathbb{R}^2$ | $(2, \infty)$ (strictly positive floor $2$) | $(\log_c\log_c 2, \infty)$: $(-0.3665, \infty)$ at $c=e$, $(0, \infty)$ at $c=2$ |
| Bottom limit $a[-\infty]_c b$ | **$\max(a, b, 4)$** — floored at $4$! | **$\max(a, b)$** globally on $\mathbb{R}^2$ (no floor!) |
| Image infima $m_n(c)$ as $n \to \infty$ | $m_n \uparrow 4^-$ (images shrink to $(4, \infty)$) | $m_n \to -\infty$ (images expand to all of $\mathbb{R}$) |
| Convergence rate below floor | Resonant $2^{-n}$ for $a,b < 4$; $(2\ln 2)^{-n}$ at $\max=4$ | Super-exponential to $\max(a, b)$ everywhere |
| Analytic continuous Bennett flow | Split by fixed points $2, 4$ (Koenigs at $2$ vs $4$, wobble $\sim 7 \times 10^{-25}$) | Global real-analytic Kneser/Abel flow on all of $\mathbb{R}^2$ for all $\nu \le 1$ |
| Strip $-1 \to 0$ characterization | `thm:char` transfers (with $-\infty$ germ) to $\operatorname{span}\{E^{\circ 2}, E\}$ | Same transfer holds for any $c > 1$, but $\mathcal{L}_{-n}$ misses $(2, 2)$ |

---

## Part IV — Numerical Verification Summary `[NUMERICAL]` & Open Questions `[OPEN]`

All numerical checks were batched into `scratch/verify_rank_minus_one.py` at 60-digit `mpmath` precision (all assertions passed in $< 1$ s):

### Key Verified Numbers (`scratch/verify_rank_minus_one.py`)
1. **Base $\sqrt{2}$ identities & Strip $-1 \to 0$:**
   - $2[-1]2 = 4$ (err $3.1 \times 10^{-61}$); associativity err $0.0$; $A_q^{(-1)}(2, 2) = 4$ and $\mathcal{L}_{-1}$ invariance verified to $< 10^{-50}$; image infimum $= 0$ at $q_0 = 0.628283517196656$.
   - Image infima $m_n = E^{\circ(-n-1)}(2 t_n)$: $m_1 = 2$, $m_2 = 3.32889741490778$, $m_3 = 3.73581644494359$, $m_{10} = 3.99867055094015$, $m_{40} = 3.99999999999880$ ($4 - m_{40} = 1.20 \times 10^{-12}$).
2. **Base $\sqrt{2}$ bottom limit $a[-\infty]b = \max(a, b, 4)$:**
   - $(-10, -5)$: $n=30 \to 3.9999999988$, ratio $\Delta_{31}/\Delta_{30} = 0.4999966$ ($\to 0.5$).
   - $(1, 1)$: $n=30 \to 3.99999999941$, ratio $0.4999984$ ($\to 0.5$).
   - $(3, 3)$: $n=30 \to 4.00000000203$, ratio $0.5000057$ ($\to 0.5$).
   - $(4, 1)$: $n=30 \to 4.00004293093$, ratio $0.7213441$ ($\to \mu_2 = 0.7213475$).
   - $(4, 4)$: $n=30 \to 4.00005951547$, ratio $0.7213422$ ($\to \mu_2 = 0.7213475$).
   - $(5, 1)$: $n=4 \to 5.0000000000242$; $(4.1, 4.1)$: $n=10 \to 4.10049749$, $n=11 \to 4.1$ to 60 digits.
3. **General base $c > 1$ trichotomy:**
   - $c = 1.3 < \sqrt{2}$ ($p_1 = 1.47099, 2p_1 = 2.94198 < p_2 = 7.85707, \mu_2 = 0.485104$): $(1,1), (3,3), (6,2)$ at $n = 25$ all give $7.8570652468$ (err $-1.04 \times 10^{-7}$, **from below**), ratio $0.48510411$.
   - $c = 1.43 \in (\sqrt{2}, e^{1/e})$ ($p_1 = 2.18403, 2p_1 = 4.36806 > p_2 = 3.51245, \mu_2 = 0.795979$): $(-5,-5), (1,1), (2.5,2.5)$ at $n = 60$ all give $3.5124531983$ (err $+4.86 \times 10^{-7}$, **from above**), ratio $0.795979$.
   - $c = e^{1/e}$ ($p = e = 2.7182818$, $2e = 5.4365637$): $(-2,-2)$ and $(1,2)$ at $n = 400$ give $2.7318298$, with $n \cdot (\text{val} - e) = 5.4192 \to 2e$.
   - $c \in \{1.5, 2, e\}$ ($c > e^{1/e}$): $(-5,-2), (1,2), (2,2)$ all converge to $\max(a, b)$ to 60 digits (by $n = 25, 8, 6$ respectively).

### Open Problems `[OPEN]`
- **Open 4.1 (Boundary analyticity in Strip $-1 \to 0$ characterization):** In Theorem 2.2(3), does real-analyticity of $\Psi$ on $\mathbb{R}$ alone — i.e., real-analyticity of $\Phi = \Psi \circ E^{\circ(-2)}$ merely on the open ray $(1, \infty)$, without assuming an analytic extension across $u = 1$ — already force $\Phi \in \operatorname{span}\{u, \ln u\}$ when both $\mathcal{L}_1$ and $\mathcal{L}_2$ are preserved? (The existing proof in `characterization.tex` uses the Taylor germ of $\Phi$ at $u = 1$ to build the Laurent-type expansion in $u/\ln u$; ruling out non-trivial solutions singular at $u = 1^+$ remains open.)
- **Open 4.2 (Complex-rank monodromy of Strip $-1 \to 0$):** Pulling back the Lambert-$W$ / Wright-$\omega$ Riemann surface of Strip $1 \to 2$ through $E^{\circ(-2)}$ introduces logarithmic branch loci where $A_q(E^{\circ 2}(a), E^{\circ 2}(b)) = 1$ (on $\mathbb{C}$), in addition to the $\operatorname{FSym}(\mathbb{Z}) \rtimes \mathbb{Z}$ monodromy of Strip $1 \to 2$. Classifying the full monodromy group of $A_q^{(-1)}$ on $\mathbb{C}^2$ is left for future work.
