# Geometry and Analytic Continuation in the Three-Dimensional Space $(s, u, r)$

**Author:** Agent C (`(s, u, r)` Geometry & Analytic Continuation Researcher)  
**Scope:** Rigorous complex-analytic and geometric analysis of the 3-dimensional space $(s, u, r)$ — covering both the $(s, q)$ power-mean generator surface in carrier coordinate $u$ with complex rank $r$, and the smooth elliptic pencil $\Phi_s(u) = (1-s)u - s\zeta(u)$ lifted to complex parameter $s$ — focused on analytic continuation of $a\,[r]\,b$ across complex rank and across integer rungs.  
**Verification script:** [`scratch/verify_sur_geometry.py`](file:///D:/Math/operator_theory/scratch/verify_sur_geometry.py) (30-digit `mpmath` batched run; all checks completed in $10.74\,\mathrm{s}$).

**Provenance tags:**
- **`[PROVED]`**: Complete analytic proof in this file (or directly citing a proved theorem from Papers 2–4).
- **`[NUMERICAL]`**: High-precision numerical verification in `scratch/verify_sur_geometry.py`.
- **`[OPEN]`**: Precisely formulated open geometric/analytic problem.

---

## Summary of Main Results

| Area | Headline Result | Status |
|---|---|---|
| **I. $(s, u, r)$ Generator Surface** | Local critical exponent $\delta(s) = \frac{s}{s+1}$ at $u_\star^s = -\frac{q}{1-q}$ classifies the entire $s$-phase diagram. | `[PROVED]` |
| **I. Universal $s > 0$ Wall** | For every $s > 0$, infinitely many branch points accumulate at $q = 0$ at exact rate $q_k \sim \bigl(\frac{s(a+b)}{2\pi i k}\bigr)^s$ (Strip 1) and $\bigl(\frac{s\,ab}{2\pi i k}\bigr)^s$ (Strip 2). | `[PROVED]` + `[NUMERICAL]` |
| **I. $s = 0$ (Box–Cox)** | Principal germ is **holomorphic** at $q = 1$; branch points are discrete almost-periodic zeros of $a^{1-q}+b^{1-q}=1$ in a vertical strip (accumulating only at $\infty$), each carrying **infinite-order** logarithmic monodromy $e^{2\pi i m/(1-q)}$, making $q = 1$ essential on all non-principal sheets. | `[PROVED]` + `[NUMERICAL]` |
| **I. $s = -1, -2$ Dissolution** | At $s = -1$, Strip 1 $A_{-1,q}^{\mathrm{can}}$ is **entire** in $q$ (rational with $\le 2$ poles in rational gauges), and Strip 2 $M_{-1,q}^{\mathrm{can}}$ has $\le 1$ finite branch point ($q = (1-a)^{-1}$). At $s = -2$, $\Phi_{-2,q}^{-1}$ is entire ($\delta = 2$) and $A_{-2,q}^{(0)}$ is algebraic with $3$ branch points. | `[PROVED]` + `[NUMERICAL]` |
| **II. Elliptic Critical Identity** | Eliminating $s$ via $\alpha = -\wp(y)$ gives $H_{a,b}(y) = \wp(y)(y-a-b) + \zeta(y) - \zeta(a) - \zeta(b) = 0$ with exact cancellation $H'_{a,b}(y) = \wp'(y)(y-a-b)$. | `[PROVED]` + `[NUMERICAL]` |
| **II. Legendre Circle Theorem** | The 2D lattice $\Lambda$ of elliptic branch points accumulates densely on the exact circle $\mathcal{C}_\Lambda = \{\alpha \in \mathbb{C} : |\alpha - G_2^*(\Lambda)| = \pi/\operatorname{Area}(\Lambda)\}$, centered at the canonical CM eigenline $G_2^*(\Lambda)$. Under split-nodal degeneration ($\operatorname{Area}(\Lambda) \to \infty$), $\mathcal{C}_\Lambda$ collapses to a point ($q = 0$ in Construction A). | `[PROVED]` + `[NUMERICAL]` |
| **II. Elliptic Monodromy Dichotomy** | $\mathbf{A}_{a,b}^{\mathrm{ell}}$ has trivial monodromy $\iff (a,b) \in \mathcal{L}_1^{\mathrm{ell}}$ (and $\mathbf{M}_{a,t}^{\mathrm{ell}} \iff (a,t) \in \mathcal{L}_2^{\mathrm{ell}}$), proved pure-hand via $\mathbb{RP}^1$ continuation; holds verbatim at the elliptic $2[r]2 = 4$ point $\wp''(a_0) = 0$. | `[PROVED]` + `[NUMERICAL]` |
| **III. Fixed-$s$ & 2-Variable No-Go** | Paper 2's Stationarity Theorem holds verbatim at every fixed $s$ and along any $C^1$ path $s = s(r)$. In full $\mathbb{C}_s \times \mathbb{C}_r$, Strip 1 and Strip 2 CANNOT continue to each other — neither uniformly (Symmetry & Right-Identity Obstruction) nor at ANY fixed $(a,b)$ off the trivial constant locus (proved via $s = -1$ collapse!). | `[PROVED]` |
| **III. Bennett Comparison** | $f^{\circ \nu}$ is entire in $\nu \in \mathbb{C}$ (since $P'(w) \neq 0$ on $\mathbb{C}$), and $H_\nu^{\mathrm{Ben}}$ is real-analytic on all of $\mathbb{R}_\nu$ (no slot switch), but has off-real singularities in $\mathbb{C}_\nu$ (explicit zero $\nu_0 = -0.679365998791 + 8.54164408923i$ at $(3,5)$). | `[PROVED]` + `[NUMERICAL]` |
| **III. Positive Payoffs** | Global Strip-1 regularization via the branch-free $\{s=-1\}$ slice; pointwise $C^1$-closing slice $s_\star(a,b)$ ($s_\star(2,3) \approx 0.488614$); Bennett–Goodstein homotopy isolating the $r=2$ corner as exact commutativity-breaking. | `[PROVED]` + `[NUMERICAL]` |

---

## Part I — Complex-Rank Geometry Across the $(s, u, r)$ Generator Surface

### 1.1. Parametrization and Canonical Gauges

On the $(s, q)$ generator surface (`paper4/sections/surface.tex`, Definition `def:surface`), the three coordinates are:
- duality exponent $s \in \mathbb{R}$ (or $\mathbb{C}$),
- carrier coordinate $u \in \mathbb{R}_{>0}$ (or $\mathbb{C}$),
- fractional rank $q = r - \lfloor r \rfloor \in \mathbb{C}$, with $r = 1 + q$ on Strip 1 and $r = 2 + q$ on Strip 2.

The generator derivative is the power-mean 1-form density
$$
\Phi'_{s,q}(u) :=
\begin{cases}
\bigl[(1-q) + q u^{-s}\bigr]^{1/s}, & s \neq 0, \\
u^{-q}, & s = 0,
\end{cases}
$$
satisfying $\Phi'_{s,0}(u) = 1$ and $\Phi'_{s,1}(u) = u^{-1}$ for every $s \in \mathbb{C}$.

Because transported operations $A_{s,q}(a,b) = \Phi_{s,q}^{-1}(\Phi_{s,q}(a) + \Phi_{s,q}(b))$ and $M_{s,q}(a,b) = \Phi_{s,q}^{-1}(b\,\Phi_{s,q}(a))$ are invariant under multiplicative rescaling $\Phi \mapsto \lambda\Phi$ ($\lambda \neq 0$) but **depend** on the additive constant $\Phi(1)$, we distinguish four explicit additive gauges:

1. **Canonical $+ \to \times$ gauge ($\Phi_{s,q}^{\mathrm{can}}(1) = 1-q$):**
   $$
   \Phi_{s,q}^{\mathrm{can}}(u) := (1-q) + \int_1^u \Phi'_{s,q}(t)\,dt.
   $$
   This matches Construction A identically at $s = 1$ ($\Phi_{1,q}^{\mathrm{can}}(u) = (1-q)u + q\ln u$), and satisfies $\Phi_{s,0}^{\mathrm{can}}(u) = u$ ($A_{s,0} = +$, $M_{s,0} = \times$) and $\Phi_{s,1}^{\mathrm{can}}(u) = \ln u$ ($A_{s,1} = \times$, $M_{s,1} = \wedge$) for **every** $s \in \mathbb{R}$.
2. **Box–Cox / identity-$1$ gauge ($\Phi_{s,q}^{\mathrm{BC}}(1) = 0$):**
   $\Phi_{s,q}^{\mathrm{BC}}(u) := \int_1^u \Phi'_{s,q}(t)\,dt$. Connects $a + b - 1$ (at $q = 0$) to $ab$ (at $q = 1$), keeping $e = 1$ as identity for all $(s, q)$.
3. **Degeneracy gauge ($\Phi_{s,q}^{\mathrm{deg}}(4) = 2\Phi_{s,q}^{\mathrm{deg}}(2)$):**
   $\Phi_{s,q}^{\mathrm{deg}}(u) := \Phi_{s,q}^{\mathrm{can}}(u) - \bigl(\Phi_{s,q}^{\mathrm{can}}(4) - 2\Phi_{s,q}^{\mathrm{can}}(2)\bigr)$ (`paper4/sections/surface.tex`, Proposition `prop:aff-gauge`). Enforces $A_{s,q}^{\mathrm{deg}}(2,2) = M_{s,q}^{\mathrm{deg}}(2,2) = 4$ for all $(s, q)$ while matching $+$ at $q = 0$ and $\times$ at $q = 1$.
4. **Boundary-zero gauge ($\Phi_{s,q}^{(0)}(0) = 0$, valid for $s \le 0$ and $q \in [0, 1)$):**
   $\Phi_{s,q}^{(0)}(u) := \int_0^u \Phi'_{s,q}(t)\,dt$. Produces globally closed expansive semigroups on $\mathbb{R}_{>0}$ connecting $+$ at $q = 0$, with a divergence at $q \to 1^-$ (reflecting the clopen separation $\mathcal{E}_+ \cap \mathcal{E}_0 = \emptyset$ of `paper4/sections/lie.tex`, Theorem `thm:projective-nogo`).

For the six elementary rational slices $s \in \{2, 1, \frac{1}{2}, 0, -\frac{1}{2}, -1, -2\}$, the canonical generator integrates in closed form (verified against $\Phi'_{s,q}$ to $\le 2.7 \times 10^{-21}$ in `scratch/verify_sur_geometry.py`):
$$
\begin{aligned}
\Phi_{2,q}^{\mathrm{can}}(u) &= (1-q) + \sqrt{(1-q)u^2 + q} - 1 - \sqrt{q}\,\ln\!\left(\frac{\sqrt{q}+\sqrt{(1-q)u^2+q}}{u(\sqrt{q}+1)}\right), \\
\Phi_{1,q}^{\mathrm{can}}(u) &= (1-q)u + q\ln u, \\
\Phi_{1/2,q}^{\mathrm{can}}(u) &= (1-q) + (1-q)^2(u-1) + 4q(1-q)(\sqrt{u}-1) + q^2\ln u, \\
\Phi_{0,q}^{\mathrm{can}}(u) &= (1-q) + \frac{u^{1-q}-1}{1-q}, \\
\Phi_{-1/2,q}^{\mathrm{can}}(u) &= (1-q) + \frac{2}{q^2}\left[\ln\bigl((1-q)+q\sqrt{u}\bigr) + \frac{1-q}{(1-q)+q\sqrt{u}} - (1-q)\right], \\
\Phi_{-1,q}^{\mathrm{can}}(u) &= (1-q) + \frac{1}{q}\ln\bigl((1-q) + q u\bigr), \\
\Phi_{-2,q}^{\mathrm{can}}(u) &= (1-q) + \frac{1}{\sqrt{q}}\left[\operatorname{arsinh}\!\left(\sqrt{\frac{q}{1-q}}\,u\right) - \operatorname{arsinh}\!\left(\sqrt{\frac{q}{1-q}}\right)\right].
\end{aligned}
$$

---

### 1.2. Critical Points, Local Exponent Law, and Global $s$-Phase Diagram

**Theorem I.1 (Critical-point exponent law and $s$-phase diagram).** `[PROVED]`  
Let $s \in \mathbb{R} \setminus \{0\}$ and $q \in \mathbb{C} \setminus \{0, 1\}$, and set $c := q/(1-q)$.

1. The finite singular/critical points of $u \mapsto \Phi'_{s,q}(u) = u^{-1}[(1-q)u^s + q]^{1/s}$ in $\mathbb{C}_u \setminus \{0\}$ lie on the locus
   $$
   u_\star^s = -\frac{q}{1-q} = -c, \qquad u_\star^{(k)}(s,q) = c^{1/s} e^{i\pi(2k+1)/s} \quad (k \in \mathbb{Z}).
   $$
2. Near any $u_\star$ with $u_\star^s = -c$, setting $\gamma(s) := 1 + \frac{1}{s} = \frac{s+1}{s}$ and $\delta(s) := \frac{1}{\gamma(s)} = \frac{s}{s+1}$, the generator and its inverse satisfy:
   - For $s \neq -1$: $\Phi_{s,q}(u) - \Phi_{s,q}(u_\star) = C_{s,q}\,(u - u_\star)^{\gamma(s)}\bigl(1 + O(u - u_\star)\bigr)$ with $C_{s,q} \neq 0$.
   - For $s = -1$: $\Phi_{-1,q}(u) = \frac{1}{q}\ln(u - u_\star) + O(1)$, so $\Phi_{-1,q}(u_\star) = \infty$ and $\Phi_{-1,q}^{-1}$ is **entire**.
3. Consequently, the local singularity type of $\Phi_{s,q}^{-1}$ at the critical value $\Phi_{s,q}(u_\star)$ bifurcates across $s \in \mathbb{R}$ into four regimes:
   - **$s > 0$ ($\gamma > 1$, $\delta \in (0,1)$):** $\Phi_{s,q}(u_\star)$ is finite and $\Phi_{s,q}^{-1}$ has a genuine branch point of exponent $\delta(s) = \frac{s}{s+1}$ (order $p+m$ algebraic branch when $s = p/m \in \mathbb{Q}_{>0}$ in lowest terms; square-root fold $\delta = \frac{1}{2}$ at $s = 1$; cube-root $\delta = \frac{1}{3}$ at $s = \frac{1}{2}$; order-3 $\delta = \frac{2}{3}$ at $s = 2$; infinite-sheeted transcendental branch for $s \notin \mathbb{Q}$).
   - **$-1 < s < 0$ ($\gamma < 0$):** $\Phi_{s,q}(u_\star) = \infty$ (infinite pole/branch); $\Phi_{s,q}(a) + \Phi_{s,q}(b) = \Phi_{s,q}(u_\star)$ has no finite solution away from the carrier hits $a = u_\star$ or $b = u_\star$ (i.e., $q = (1 - a^{-s})^{-1}$ or $(1 - b^{-s})^{-1}$). At $u = 0$, $\Phi_{s,q}(0)$ is finite with weak branch $u^{1+|s|}$.
   - **$s = -1$ ($\gamma = 0$):** $\Phi_{-1,q}(u)$ is holomorphic at $u = 0$ and has only a simple logarithmic pole at $u_\star = -1/c$; its inverse $\Phi_{-1,q}^{-1}$ is entire and $2\pi i/q$-periodic.
   - **$s < -1$ ($0 < \gamma < 1$, $\delta > 1$):** $\Phi_{s,q}(u_\star)$ is finite again, with inverse expansion $u - u_\star \sim \tilde C(\Phi - \Phi(u_\star))^{\delta(s)}$. The inverse $\Phi_{s,q}^{-1}$ is **unbranched (smooth fold)** at $\Phi_{s,q}(u_\star)$ if and only if $\delta(s) = N \in \mathbb{Z}_{\ge 2}$, i.e.,
     $$
     s = -\frac{N}{N-1} \in \left\{-2, -\tfrac{3}{2}, -\tfrac{4}{3}, \dots\right\},
     $$
     and branched otherwise (e.g., $\delta(-3) = \frac{3}{2}$ on the Fermat cubic differential $[(1-q)+qu^3]^{-1/3}\,du$).

*Proof.* Since $f(u) := (1-q)u^s + q$ satisfies $f(u_\star) = 0$ and $f'(u_\star) = (1-q) s u_\star^{s-1} \neq 0$, we have $\Phi'_{s,q}(u) = u^{-1} f(u)^{1/s} = C_1(u - u_\star)^{1/s}(1 + O(u - u_\star))$ with $C_1 = u_\star^{-1}((1-q)s u_\star^{s-1})^{1/s} \neq 0$. Termwise integration yields $\frac{C_1}{\gamma(s)}(u - u_\star)^{\gamma(s)}(1 + O(u - u_\star))$ when $1/s \neq -1$, and $C_1 \ln(u - u_\star) + O(1)$ when $s = -1$. Inverting the Puiseux series gives $u - u_\star = \tilde C (\Phi - \Phi(u_\star))^{1/\gamma(s)}(1 + \cdots)$ whenever $\gamma(s) > 0$, which is holomorphic in $\Phi - \Phi(u_\star)$ iff $\delta(s) = \frac{s}{s+1} \in \mathbb{Z}_{\ge 1}$. For $s > 0$, $\delta(s) \in (0,1)$ is never an integer; for $s < -1$, $\delta(s) = N \in \mathbb{Z}_{\ge 2} \iff s = -N/(N-1)$. For $-1 < s < 0$, $\gamma(s) < 0$ sends $|\Phi_{s,q}(u)| \to \infty$ as $u \to u_\star$, while near $u = 0$, $\Phi'_{s,q}(u) = (1-q)^{1/s}(1 + \frac{q}{s(1-q)}u^{-s} + \cdots)$ integrates to $\Phi(0) + (1-q)^{1/s}u + c_2 u^{1-s} + \cdots$, giving a finite endpoint $\Phi(0)$ with branch exponent $1 + |s| \in (1, 2)$. $\square$

---

### 1.3. Universal $s > 0$ Branch-Point Accumulation at $q = 0$

**Theorem I.2 (Universal $s > 0$ branch-point wall).** `[PROVED]`  
Fix $s > 0$ and $a, b > 0$, and use the canonical gauge $\Phi_{s,q}^{\mathrm{can}}$.

1. In the coordinate $v := u^s$, the generator 1-form is
   $$
   \Phi'_{s,q}(u)\,du = \bigl[(1-q)v + q\bigr]^{1/s}\,\frac{dv}{s\,v},
   $$
   which has a simple pole at $v = 0$ with exact residue $q^{1/s}/s$ for every $q \neq 0$. Hence looping $k$ times around $v = 0$ shifts $\Phi_{s,q}^{\mathrm{can}}$ by the period $\frac{2\pi i k}{s}\,q^{1/s}$.
2. Consequently, the critical-value equation $\Phi_{s,q}^{\mathrm{can}}(a) + \Phi_{s,q}^{\mathrm{can}}(b) = \Phi_{s,q}^{\mathrm{can}}(u_\star) + \frac{2\pi i k}{s} q^{1/s}$ possesses an infinite sequence of branch points $q_k \to 0$ as $|k| \to \infty$, obeying the universal asymptotic law
   $$
   q_k \sim \left(\frac{s(a+b)}{2\pi i k}\right)^{\!s} \qquad (|k| \to \infty),
   $$
   so $|q_k| \sim \bigl(\frac{s(a+b)}{2\pi |k|}\bigr)^s \to 0$ along rays $\arg q_k \to \mp \frac{\pi s}{2}$. On Strip 2, the branch points $q_k^M$ of $M_{s,q}^{\mathrm{can}}(a,b)$ obey the same law with $a + b$ replaced by $ab$:
   $$
   q_k^M \sim \left(\frac{s\,ab}{2\pi i k}\right)^{\!s} \qquad (|k| \to \infty).
   $$
3. At $s = 1$, this recovers Paper 3's exact Lambert-$W$ accumulation rate $q_k \sim \frac{a+b}{2\pi i k}$ (`paper3/sections/complexrank.tex`, Theorem `thm:accumulation`). For every $s > 0$, the principal germ $q \mapsto A_{s,q}^{\mathrm{can}}(a,b)$ remains holomorphic in a neighborhood of $q = 0$ (value $a+b$) and $q = 1$ (value $ab$), so $q = 0$ is a regular point of the principal germ and a non-isolated singular point of the complete analytic function.

*Proof.* Substituting $v = u^s$ ($du/u = dv/(sv)$) gives $\Phi'_{s,q}(u)\,du = [(1-q)v+q]^{1/s} dv/(sv)$, whose residue at $v = 0$ is $q^{1/s}/s$, yielding (1). For (2), set $w := q^{1/s}$ (so $q = w^s$) and scale $t = c^{1/s}\tau$ ($c = q/(1-q)$) in $\Phi_{s,q}^{\mathrm{can}}(u) = (1-q) + \int_1^u [(1-q) + q t^{-s}]^{1/s}\,dt$. As $w \to 0$ (hence $q = w^s \to 0$) with $a, b > 0$ fixed, $\Phi'_{s,q}(t) \to 1$ uniformly on compact subsets of $(0, \infty)$, so $\Phi_{s,q}^{\mathrm{can}}(a) + \Phi_{s,q}^{\mathrm{can}}(b) = (a + b) + o(1)$. Meanwhile, splitting $\int_1^{u_\star} = \int_1^{c^{1/s}} + \int_{c^{1/s}}^{u_\star}$:
- The second integral equals $w \int_1^{e^{i\pi/s}}(1 + \tau^{-s})^{1/s}\,d\tau = C_s w$, where $C_s$ is finite and independent of $q$.
- On $[c^{1/s}, 1]$, $0 \le c t^{-s} \le 1$, so expanding $(1 + c t^{-s})^{1/s}$ gives $\int_{c^{1/s}}^1 [(1-q) + q t^{-s}]^{1/s}\,dt = (1-q)^{1/s}(1 + O(c^{1/s}) + O(c))$ (with an $O(c\ln c)$ term at $s = 1$), whence $\Phi_{s,q}^{\mathrm{can}}(u_\star) = (1-q) - (1-q)^{1/s} + O(w) + O(q\ln q) = o(1)$ as $w \to 0$.

Thus the branch equation on sheet $k$ takes the form
$$
\frac{2\pi i k}{s}\,w = (a + b) + E_s(w), \qquad E_s(w) = o(1) \text{ as } w \to 0,
$$
where $E_s(w)$ is holomorphic in a sectorial neighborhood of $w = 0$ (and $O(|w| + |w|^s|\ln w|)$). Setting $w_k^{(0)} := \frac{s(a+b)}{2\pi i k}$, Rouché's theorem on the disc $|w - w_k^{(0)}| = \varepsilon |w_k^{(0)}|$ yields a unique root $w_k = w_k^{(0)}(1 + o(1))$ for all sufficiently large $|k|$, giving $q_k = w_k^s \sim \bigl(\frac{s(a+b)}{2\pi i k}\bigr)^s$. On Strip 2, $b\Phi_{s,q}^{\mathrm{can}}(a) = ab + o(1)$ as $q \to 0$, replacing $a+b$ by $ab$. Finally, for (3), at $q = 0$ and $q = 1$, $\Phi_{s,q}^{\mathrm{can}}(u)$ is jointly holomorphic in $(q, u)$ on a neighborhood of $\{0, 1\} \times \{a, b, a+b, ab\}$ with $\partial_u \Phi_{s,q}^{\mathrm{can}} \neq 0$ (for $s > 0$, near $q = 0$ and $u > 0$, $(1-q) + q u^{-s} \approx 1 \neq 0$, so $[(1-q)+qu^{-s}]^{1/s}$ is jointly holomorphic!), and the Analytic Implicit Function Theorem gives holomorphy of the principal germ at $q = 0$ and $q = 1$. $\square$

**Numerical verification (`[NUMERICAL]`):** At $(a, b) = (2, 3)$ ($a+b = 5$), solving the exact closed-form branch equations for $s \in \{1, 2, \frac{1}{2}\}$ gives residuals $\le 10^{-30}$ and convergence $q_k / \bigl(\frac{s(a+b)}{2\pi i k}\bigr)^s \to 1$:

| Slice $s$ | $k = 5$ | $k = 20$ | $k = 100$ |
|---|---|---|---|
| $s = 1$ | $0.956400 + 0.009196i$ | $0.987957 - 0.007994i$ | $0.997508 - 0.004162i$ |
| $s = 2$ | $0.917048$ | $0.958560$ | $0.990364$ |
| $s = 1/2$ | $0.960044 - 0.009733i$ | $0.987100 - 0.003551i$ | $0.996324 - 0.000388i$ |

---

### 1.4. The $s = 0$ (Box–Cox / Tsallis) Slice: Holomorphy at $q = 1$ and Infinite-Order Logarithmic Monodromy

At $s = 0$, the critical point $u_\star = (-q/(1-q))^{1/s}$ collides with $u = 0$ (for $\Re q < \frac{1}{2}$) or $u = \infty$ (for $\Re q > \frac{1}{2}$), and the residue $q^{1/s}/s$ at $v = 0$ disappears. The branch wall at $q = 0$ **dissolves completely** (jumping to $q = \infty$) and is replaced by an almost-periodic discrete set of **infinite-sheeted logarithmic branch points**.

In $z := 1 - q \in \mathbb{C}$:
- **Box–Cox gauge ($\Phi_{0,q}^{\mathrm{BC}}(u) = \frac{u^z - 1}{z}$):**
  $$
  A_{0, 1-z}^{\mathrm{BC}}(a,b) = \bigl(a^z + b^z - 1\bigr)^{1/z}, \qquad M_{0, 1-z}^{\mathrm{BC}}(a,b) = \bigl(b a^z - b + 1\bigr)^{1/z}.
  $$
- **Canonical $+ \to \times$ gauge ($\Phi_{0,q}^{\mathrm{can}}(u) = z + \frac{u^z - 1}{z}$):**
  $$
  A_{0, 1-z}^{\mathrm{can}}(a,b) = \bigl(a^z + b^z - 1 + z^2\bigr)^{1/z}, \qquad M_{0, 1-z}^{\mathrm{can}}(a,b) = \bigl(b a^z + (b-1)(z^2 - 1)\bigr)^{1/z}.
  $$

**Theorem I.3 (Complex-rank geometry of the $s = 0$ slice).** `[PROVED]`  
Let $a, b > 0$ and write $z = 1 - q$.

1. **Holomorphy of the principal germ at $q = 1$ ($z = 0$):** Both $A_{0,q}^{\mathrm{BC}}(a,b)$ and $A_{0,q}^{\mathrm{can}}(a,b)$ extend holomorphically across $q = 1$ with value $ab$ and exact first derivatives:
   $$
   \begin{aligned}
   A_{0, 1-z}^{\mathrm{BC}}(a,b) &= ab\bigl(1 - z\ln a\ln b + O(z^2)\bigr), \\
   A_{0, 1-z}^{\mathrm{can}}(a,b) &= ab\bigl(1 + z(1 - \ln a\ln b) + O(z^2)\bigr).
   \end{aligned}
   $$
   Likewise, $M_{0,q}^{\mathrm{BC}}(a,b)$ and $M_{0,q}^{\mathrm{can}}(a,b)$ are holomorphic at $q = 1$ with value $a^b$. Thus $q = 1$ is a **removable singularity (regular point)** of the principal germ.
2. **Exact branch-point locus (no finite accumulation point):**
   - For $A_{0,q}^{\mathrm{BC}}(a,b)$: if $a = 1$ or $b = 1$, the operation is constant ($b$ or $a$) and entire. Otherwise ($a, b \neq 1$), the finite singularities in $\mathbb{C}_q$ are precisely the zeros of the Dirichlet/exponential polynomial $f(z) := a^z + b^z - 1 = 0$ (translated to $q = 1 - z$). All zeros lie in a compact vertical strip $x_{\min} \le \Re z \le x_{\max}$ (for $a = b > 1$, the exact vertical lattice $z_k = -\frac{\ln 2}{\ln a} + \frac{2\pi i k}{\ln a}$; for $a > b > 1$, $a^{x_{\min}} + b^{x_{\min}} = 1$ and $a^{x_{\max}} - b^{x_{\max}} = 1$). They form a discrete, almost-periodic set with **no finite accumulation point** (accumulating only at $q = \infty$), with Wilder–Langer asymptotic counting function $N(T) \sim \frac{L}{\pi} T$ in $|\Im z| \le T$, where $L = \max(0, \ln a, \ln b) - \min(0, \ln a, \ln b)$.
   - For $A_{0,q}^{\mathrm{can}}(a,b)$: the branch points are the zeros of $a^z + b^z - 1 + z^2 = 0$, again discrete in $\mathbb{C}_q$ with no finite accumulation point (accumulating only at $q = \infty$). Moreover, $A_{0,q}^{\mathrm{can}}(a,b)$ is never constant in $q$ for any $a, b > 0$.
   - For $M_{0,q}^{\mathrm{BC}}(a,b)$ ($a, b \neq 1$): the branch points form the exact vertical arithmetic progression
     $$
     q_k^{M, \mathrm{BC}} = 1 - \frac{\ln\bigl|\tfrac{b-1}{b}\bigr| + i\bigl(\arg\tfrac{b-1}{b} + 2\pi k\bigr)}{\ln a} \qquad (k \in \mathbb{Z}).
     $$
3. **Infinite-order logarithmic monodromy and essential non-principal sheets at $q = 1$:** Let $z_0 \neq 0$ be any zero of $f(z) = a^z + b^z - 1$ (or $a^z + b^z - 1 + z^2$) of multiplicity $m \ge 1$. Counterclockwise analytic continuation once around $z_0$ multiplies the germ by the **non-constant** holomorphic factor
   $$
   y(z) \longmapsto y(z)\,\exp\!\left(\frac{2\pi i m}{z}\right).
   $$
   Hence:
   - Every zero $z_0$ is an **infinite-sheeted logarithmic branch point** whose local monodromy has **infinite order** (even if $m \ge 2$ or $m/z_0 \in \mathbb{Z}$).
   - Every non-principal sheet carries a factor $\exp(2\pi i k / (1-q))$ ($k \in \mathbb{Z} \setminus \{0\}$), so $q = 1$ is an **essential singularity on every non-principal sheet** of the complete analytic function $\mathbf{A}_{0,a,b}$ (while remaining holomorphic on the principal sheet!).

*Proof.*
(1) Write $f(z) = a^z + b^z - 1 = 1 + z(\ln a + \ln b) + \frac{z^2}{2}((\ln a)^2 + (\ln b)^2) + O(z^3)$. Since $f(0) = 1$, $\ln f(z)$ is holomorphic near $z = 0$ with $\ln f(0) = 0$ and
$$
\frac{\ln f(z)}{z} = \ln(ab) + \frac{z}{2}\Bigl((\ln a)^2 + (\ln b)^2 - (\ln a + \ln b)^2\Bigr) + O(z^2) = \ln(ab) - z\ln a\ln b + O(z^2).
$$
Exponentiating yields $A_{0, 1-z}^{\mathrm{BC}}(a,b) = ab(1 - z\ln a\ln b + O(z^2))$. Adding $z^2$ to $f(z)$ adds $+z$ to $\frac{\ln(f(z)+z^2)}{z}$, yielding $ab(1 + z(1 - \ln a\ln b) + O(z^2))$. The Strip-2 expansions follow identically from $g(0) = 1$ and $g'(0) = b\ln a$.

(2) Since $f(z)$ is entire, $z \mapsto \exp(\frac{1}{z}\ln f(z))$ can only be singular at $z = 0$ (regular on the principal sheet by (1)) and at zeros of $f$. Writing $z = x + iy$, $a^z + b^z = 1$ implies $|a^x - b^x| \le 1 \le a^x + b^x$. If $a > b > 1$, $a^x + b^x$ increases strictly from $0$ to $\infty$ (fixing unique $x_{\min} < 0$) and $a^x - b^x \to +\infty$ as $x \to +\infty$ (fixing unique $x_{\max} > 0$); the remaining cases ($a = b$, $0 < a, b < 1$, or $a > 1 > b$) similarly confine $\Re z$ to a bounded interval. By Langer's theorem for exponential sums $\sum_{j=0}^2 c_j e^{\lambda_j z}$ with real frequencies $\{0, \ln a, \ln b\}$, the zero count in $|\Im z| \le T$ is $\frac{L}{\pi} T + O(1)$. For $A_{0,q}^{\mathrm{can}}$, constancy $a^z + b^z - 1 + z^2 \equiv C^z$ is impossible by linear independence of $\{z^2, 1, a^z, b^z, C^z\}$ over $\mathbb{C}$. For $M_{0,q}^{\mathrm{BC}}$, $b a^z - b + 1 = 0 \iff a^z = (b-1)/b$ solves explicitly to the stated lattice.

(3) Near a zero $z_0 \neq 0$ of multiplicity $m$, $f(z) = (z - z_0)^m h(z)$ with $h(z_0) \neq 0$. Transporting $\ln f(z)$ once counterclockwise around $z_0$ adds $+2\pi i m$, which multiplies $\exp(\frac{1}{z}\ln f(z))$ by $e^{2\pi i m/z}$. Since $z \mapsto e^{2\pi i k m/z}$ is non-constant for every $k \in \mathbb{Z} \setminus \{0\}$, the monodromy around $z_0$ generates an infinite cyclic group $\mathbb{Z}$. Continuing this non-principal germ along a path avoiding zeros of $f$ to a punctured disc around $z = 0$ produces $y_{\mathrm{prin}}(z)\,e^{2\pi i k m/z}$, which has an essential singularity at $z = 0$ ($q = 1$). $\square$

**Numerical verification (`[NUMERICAL]`):** At $(a, b) = (2, 3)$:
- Derivative at $q = 1$: $-ab\ln a\ln b = -4.569000063\ldots$ matched to $6.26 \times 10^{-10}$.
- Strip bounds for $2^z + 3^z = 1$: $[-0.787884911, 1.0]$.
- Zero $z_0 = 0.638319914746 + 6.49851192137i$ ($|2^{z_0}+3^{z_0}-1| = 4.41 \times 10^{-31}$). Contour continuation around $|z - z_0| = 0.05$ gives ratio $y_{\mathrm{after}}/y_{\mathrm{before}} = 2.588300225 + 0.2630268806i$, matching $\exp(2\pi i / z_{\mathrm{start}})$ to $7.11 \times 10^{-31}$.

---

### 1.5. Complete Dissolution of the Branch Wall at $s = -1$ and $s = -2$

**Theorem I.4 (Singularity structure at $s = -1$ and $s = -2$).** `[PROVED]`  
Fix $a, b > 0$.

1. **The $s = -1$ ($\mathfrak{sl}_2$/affine) slice:**
   - *Canonical $+ \to \times$ gauge ($\Phi_{-1,q}^{\mathrm{can}}(u) = (1-q) + \frac{1}{q}\ln((1-q)+qu)$):*
     $$
     \begin{aligned}
     A_{-1,q}^{\mathrm{can}}(a,b) &= \frac{\bigl((1-q)+qa\bigr)\bigl((1-q)+qb\bigr)e^{q(1-q)} - (1-q)}{q}, \\
     M_{-1,q}^{\mathrm{can}}(a,b) &= \frac{e^{(b-1)q(1-q)}\bigl((1-q)+qa\bigr)^b - (1-q)}{q}.
     \end{aligned}
     $$
     Here $q \mapsto A_{-1,q}^{\mathrm{can}}(a,b)$ is **entire** on $\mathbb{C}_q$ (**zero branch points and zero poles**; $q = 0$ is removable with value $a+b$, and $q = 1$ gives $ab$). On Strip 2, $q \mapsto M_{-1,q}^{\mathrm{can}}(a,b)$ is **entire** whenever $b \in \mathbb{Z}_{\ge 0}$ or $a = 1$; otherwise ($b \notin \mathbb{Z}_{\ge 0}$ and $a \neq 1$) it has **exactly one finite branch point**, located at the carrier-pole hit
     $$
     q_{\mathrm{br}} = \frac{1}{1 - a} \qquad \bigl(\text{monodromy multiplier } e^{2\pi i b}\bigr).
     $$
   - *Moving-identity rational gauges ($D(q) = (1-q) + q e(q)$, $\Phi_{-1,q}^{(e)}(u) = \frac{1}{q}\ln\frac{(1-q)+qu}{D(q)}$):*
     $$
     A_{-1,q}^{(e)}(a,b) = \frac{(1-q)\bigl(a+b-e(q)\bigr) + q ab}{(1-q) + q e(q)}, \qquad
     M_{-1,q}^{(e)}(a,b) = \frac{D(q)^{1-b}\bigl((1-q)+qa\bigr)^b - (1-q)}{q}.
     $$
     In particular:
     - Boundary-zero gauge ($e \equiv 0$): $A_{-1,q}^{(0)}(a,b) = a + b + \frac{q}{1-q}ab$ (rational, single simple pole at $q = 1$, zero branch points); $M_{-1,q}^{(0)}$ has branch points at $q = (1-a)^{-1}$ and $q = 1$ (rational if $b \in \mathbb{Z}_{\ge 1}$).
     - Degeneracy $2\circ 2 = 4$ gauge ($e(q) = \frac{4q}{1+3q}$, `paper4/sections/surface.tex`, Prop. `prop:aff-gauge`): $A_{-1,q}^{\mathrm{deg}}(a,b)$ is **rational** with only a double pole at $q = -1$ (cancelling to the constant $4$ at $(2,2)$), zero branch points; $M_{-1,q}^{\mathrm{deg}}$ has $\le 3$ finite branch points $\{(1-a)^{-1}, -1, -\frac{1}{3}\}$ (rational for $b \in \mathbb{Z}$).
     - Box–Cox gauge ($e \equiv 1$): $A_{-1,q}^{\mathrm{BC}}(a,b) = (1-q)(a+b-1) + qab$ is **linear in $q$**.

2. **The $s = -2$ slice (algebraic slice with entire inverse $\Phi_{-2,q}^{-1}$):**
   - In the boundary-zero gauge $\Phi_{-2,q}^{(0)}(u) = \frac{1}{\sqrt{q}}\operatorname{arsinh}(\sqrt{c}\,u)$ ($c = \frac{q}{1-q}$):
     $$
     A_{-2,q}^{(0)}(a,b) = a\sqrt{1 + \frac{q}{1-q}b^2} + b\sqrt{1 + \frac{q}{1-q}a^2},
     $$
     which is **algebraic** in $q$ with exactly **three** finite branch points: $q \in \{1,\, (1-a^2)^{-1},\, (1-b^2)^{-1}\}$.
   - In the canonical gauge $\Phi_{-2,q}^{\mathrm{can}}$, $\Phi_{-2,q}^{-1}(w) = \frac{1}{\sqrt{c}}\sinh(\sqrt{q}(w-(1-q)) + \operatorname{arsinh}\sqrt{c})$ is **entire** in $w$ (reflecting $\delta(-2) = 2 \in \mathbb{Z}$), so $A_{-2,q}^{\mathrm{can}}(a,b)$ is holomorphic at $q = 0, 1$ on the principal sheet and has finite branch points only at the carrier-pole hits $(1-a^2)^{-1}, (1-b^2)^{-1}$ (plus $q = 1$ on non-principal sheets).

*Proof.* Direct algebraic inversion of $\Phi_{-1,q}$ gives $(1-q)+qy = D(q)^{-1}((1-q)+qa)((1-q)+qb)$ on Strip 1 and $(1-q)+qy = D(q)^{1-b}((1-q)+qa)^b$ on Strip 2, where $D(q) = e^{-q(1-q)}$ in the canonical gauge and $D(q) = (1-q)+qe(q)$ in the $e(q)$-gauge. At $q = 0$, the numerators of $A_{-1,q}^{\mathrm{can}}$ and $M_{-1,q}^{\mathrm{can}}$ vanish to first order with derivatives $a+b$ and $ab$ respectively, so $q = 0$ is removable; since $e^{q(1-q)}$ and $(1-q)+qa$ are entire and only $((1-q)+qa)^b$ branches (at $(1-q)+qa = 0 \iff q = (1-a)^{-1}$ when $b \notin \mathbb{Z}_{\ge 0}$ and $a \neq 1$), all claims for $s = -1$ follow. For $s = -2$, $\sinh(\operatorname{arsinh} X + \operatorname{arsinh} Y) = X\sqrt{1+Y^2} + Y\sqrt{1+X^2}$ yields $A_{-2,q}^{(0)}$ immediately, and its radicals $\sqrt{(1+(b^2-1)q)/(1-q)}$ and $\sqrt{(1+(a^2-1)q)/(1-q)}$ branch solely at $\{1, (1-a^2)^{-1}, (1-b^2)^{-1}\}$. $\square$

*(Remark on degeneracy curves off $s = 1$: `[PROVED]`)* While Construction A ($s = 1$) preserves the entire degeneracy curve $\mathcal{L}_1 = \{a+b = ab\}$ (where $A_{1,q}(a,b) \equiv a+b$ is constant and entire), on the canonical slices $s = 0$ (Theorem I.3(2)) and $s = \frac{1}{2}$ no real positive pair $(a,b)$ makes $q \mapsto A_{s,q}^{\mathrm{can}}(a,b)$ constant (for $s = \frac{1}{2}$, matching the $q^0, q^1, q^2$ coefficients forces $P = \sqrt{ab} = e^{-1}\sqrt{S} = \frac{1}{4}\sqrt{S} + \frac{1}{32}$, giving $\sqrt{S} = (32 e^{-1} - 8)^{-1} \approx 0.2652 < 2 e^{-1} \approx 0.7358$, violating $S \ge 2P$). Only in the **degeneracy gauge** $\Phi_{s,q}^{\mathrm{deg}}$ does the single point $(2,2)$ remain constant ($A_{s,q}^{\mathrm{deg}}(2,2) \equiv 4$) across all $s$.

---

## Part II — The Elliptic $(s, u, r)$ Geometry

Let $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_2\mathbb{Z} \subset \mathbb{C}$ be a lattice invariant under complex conjugation, with least positive real period $2\omega_1 > 0$, $\operatorname{Im}(\omega_2/\omega_1) > 0$, invariants $g_2, g_3 \in \mathbb{R}$, $\Delta = g_2^3 - 27g_3^2 \neq 0$, and Weierstrass functions $\wp, \zeta$ ($\zeta' = -\wp$). Let $\eta : \Lambda \to \mathbb{C}$ be the quasi-period homomorphism ($\zeta(u + \omega) = \zeta(u) + \eta(\omega)$), with $\eta_j = \zeta(\omega_j)$ obeying Legendre's relation
$$
\eta_1\omega_2 - \eta_2\omega_1 = \frac{\pi i}{2}.
$$
Let $I := (0, 2\omega_1)$ be the real identity branch and $e_{\min} := \wp(\omega_1)$. Following `paper4/sections/elliptic.tex`, the **elliptic pencil** is
$$
\Phi_s(u) := (1-s)u - s\zeta(u), \qquad \Phi_s'(u) = (1-s) + s\wp(u) = s\bigl(\alpha(s) + \wp(u)\bigr),
$$
where $\alpha(s) := (1-s)/s$ ($s \in \widehat{\mathbb{C}} \setminus \{0\}$). Under lattice translation $\omega \in \Lambda$,
$$
\Phi_s(u + \omega) = \Phi_s(u) + \Pi_s(\omega), \qquad \Pi_s(\omega) := (1-s)\omega - s\eta(\omega).
$$
Fix $a, b \in I$ with $a + b \in I$ (Strip 1), or $a \in I$ and $t \in \mathbb{R}$ with $ta \in I$ (Strip 2). The defining equations of the elliptic analytic curves $\mathcal{V}_{a,b}^{\mathrm{ell}}, \mathcal{V}_{a,t}^{M, \mathrm{ell}} \subset \mathbb{C}_s \times (\mathbb{C}_y \setminus \Lambda)$ are
$$
\begin{aligned}
F^{\mathrm{ell}}(s, y) &:= (1-s)(y - a - b) - s\bigl(\zeta(y) - \zeta(a) - \zeta(b)\bigr) = 0, \\
G^{\mathrm{ell}}(s, y) &:= (1-s)(y - ta) - s\bigl(\zeta(y) - t\zeta(a)\bigr) = 0.
\end{aligned}
$$
We denote by $\mathbf{A}_{a,b}^{\mathrm{ell}}$ and $\mathbf{M}_{a,t}^{\mathrm{ell}}$ the complete Weierstrass analytic continuations in $s \in \widehat{\mathbb{C}}$ of the principal germs $A_s^{\mathrm{ell}}(a,b)$ and $M_s^{\mathrm{ell}}(a,t)$ defined on the real bijection interval $\alpha > -e_{\min}$.

---

### 2.1. Exact Critical Locus and Derivative Cancellation

**Theorem II.1 (Elliptic critical-locus equation and derivative cancellation).** `[PROVED]`  
Let $a, b \in \mathbb{C} \setminus \Lambda$ with $a + b \notin \Lambda$.

1. At $s = 0$, $F^{\mathrm{ell}}(0, a+b) = 0$ with $\partial_y F^{\mathrm{ell}}(0, a+b) = 1 \neq 0$, so the principal germ $s \mapsto A_s^{\mathrm{ell}}(a,b)$ extends holomorphically to a neighborhood of $s = 0$ with $A_0^{\mathrm{ell}}(a,b) = a+b$ and $\left.\partial_s A_s^{\mathrm{ell}}(a,b)\right|_{s=0} = \zeta(a+b) - \zeta(a) - \zeta(b)$.
2. A point $(s_\bullet, y_\bullet) \in \mathcal{V}_{a,b}^{\mathrm{ell}}$ is a critical point of the projection $(s, y) \mapsto s$ (i.e., $\partial_y F^{\mathrm{ell}}(s_\bullet, y_\bullet) = 0$) if and only if $s_\bullet \neq 0$,
   $$
   \alpha(s_\bullet) = -\wp(y_\bullet) \iff s_\bullet = \frac{1}{1 - \wp(y_\bullet)} \in \widehat{\mathbb{C}} \setminus \{0\},
   $$
   and $y_\bullet \in \mathbb{C} \setminus \Lambda$ is a zero of the quasi-elliptic function
   $$
   H_{a,b}(y) := \wp(y)\bigl(y - (a+b)\bigr) + \zeta(y) - \zeta(a) - \zeta(b) = 0.
   $$
3. $H_{a,b}$ satisfies the exact derivative cancellation identity
   $$
   H'_{a,b}(y) = \wp'(y)\bigl(y - (a+b)\bigr).
   $$
4. On Strip 2, parts (1)–(3) hold verbatim under $(a+b, \zeta(a)+\zeta(b)) \mapsto (ta, t\zeta(a))$, yielding $H_{a,t}^M(y) = \wp(y)(y - ta) + \zeta(y) - t\zeta(a)$ and $(H_{a,t}^M)'(y) = \wp'(y)(y - ta)$.

*Proof.* (1) Immediate from the Analytic Implicit Function Theorem at $(0, a+b)$ and implicit differentiation of $F^{\mathrm{ell}}(s, y(s)) = 0$ at $s = 0$. (2) $\partial_y F^{\mathrm{ell}} = (1-s) + s\wp(y) = 0$ forces $s \neq 0$ and $(1-s)/s = -\wp(y)$. Dividing $F^{\mathrm{ell}} = 0$ by $s$ and substituting $(1-s)/s = -\wp(y)$ gives $-H_{a,b}(y) = 0$. (3) Since $\zeta'(y) = -\wp(y)$, differentiating $H_{a,b}(y)$ gives $\wp'(y)(y - a - b) + \wp(y) - \wp(y) = \wp'(y)(y - a - b)$. (4) Identical. $\square$

---

### 2.2. The Legendre Circle Theorem: 2D Lattice of Elliptic Branch Points

**Lemma II.2a (Exact quasi-period decomposition).** `[PROVED]`  
For every lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_2\mathbb{Z}$ with $\operatorname{Im}(\omega_2/\omega_1) > 0$ and fundamental parallelogram area $\operatorname{Area}(\Lambda) := 4\operatorname{Im}(\overline{\omega_1}\omega_2) > 0$, define the non-holomorphic weight-2 Eisenstein invariant
$$
G_2^*(\Lambda) := \frac{\eta_1\overline{\omega_2} - \eta_2\overline{\omega_1}}{\omega_1\overline{\omega_2} - \omega_2\overline{\omega_1}} = \frac{\eta_1}{\omega_1} - \frac{\pi}{4\omega_1^2\operatorname{Im}(\omega_2/\omega_1)}.
$$
Then for every $\omega \in \Lambda$,
$$
\eta(\omega) = G_2^*(\Lambda)\,\omega + \frac{\pi}{\operatorname{Area}(\Lambda)}\,\overline{\omega},
$$
and consequently for every $\omega \in \Lambda \setminus \{0\}$,
$$
\rho(\omega) := \frac{\eta(\omega)}{\omega} = G_2^*(\Lambda) + \frac{\pi}{\operatorname{Area}(\Lambda)}\,\frac{\overline{\omega}}{\omega}.
$$

*Proof.* Both sides of $\eta(\omega) = A\omega + B\overline{\omega}$ are $\mathbb{R}$-linear in $\omega$, so it suffices to solve $\eta_j = A\omega_j + B\overline{\omega_j}$ for $j = 1, 2$. The determinant is $\omega_1\overline{\omega_2} - \omega_2\overline{\omega_1} = -2i\operatorname{Im}(\overline{\omega_1}\omega_2) = -\frac{i}{2}\operatorname{Area}(\Lambda)$. By Cramer's rule and Legendre's relation $\omega_1\eta_2 - \omega_2\eta_1 = -\frac{\pi i}{2}$, we obtain $A = G_2^*(\Lambda)$ and $B = \frac{-\pi i/2}{-(i/2)\operatorname{Area}(\Lambda)} = \frac{\pi}{\operatorname{Area}(\Lambda)}$. $\square$

**Theorem II.2 (Legendre Circle Theorem for elliptic branch points).** `[PROVED]`  
Let $\Lambda$ be any lattice as above, and fix $a, b \in \mathbb{C} \setminus \Lambda$ with $a + b \notin \Lambda$. Define the **Legendre circle** in the slope plane $\mathbb{C}_\alpha$ and its image in $\widehat{\mathbb{C}}_s$:
$$
\mathcal{C}_\Lambda := \left\{\alpha \in \mathbb{C} : \bigl|\alpha - G_2^*(\Lambda)\bigr| = \frac{\pi}{\operatorname{Area}(\Lambda)}\right\}, \qquad
\mathcal{S}_\Lambda := \left\{\frac{1}{1 + \alpha} : \alpha \in \mathcal{C}_\Lambda\right\} \subset \widehat{\mathbb{C}}_s.
$$
1. For every $\alpha_0 \in \mathcal{C}_\Lambda$ with $-\alpha_0 \notin \{e_1, e_2, e_3\}$ and every $\varepsilon > 0$, there exist infinitely many lattice vectors $\omega \in \Lambda$ and corresponding critical points $y_{\omega, \pm} = \omega + u_{\omega, \pm}$ solving $H_{a,b}(y_{\omega,\pm}) = 0$ whose branch values $\alpha_{\omega, \pm} = -\wp(u_{\omega,\pm})$ satisfy $|\alpha_{\omega,\pm} - \alpha_0| < \varepsilon$ (and $\alpha_{\omega,\pm} = \rho(\omega) + O(|\omega|^{-1})$).
2. Conversely, every accumulation point in $\widehat{\mathbb{C}}_\alpha$ of the set of all branch values $\{\alpha_\bullet = -\wp(y_\bullet) : H_{a,b}(y_\bullet) = 0\}$ lies on $\mathcal{C}_\Lambda$. In particular, the **exact accumulation set** of the 2D lattice of elliptic branch points is the full circle $\mathcal{C}_\Lambda$ (equivalently $\mathcal{S}_\Lambda \subset \widehat{\mathbb{C}}_s$).
3. The canonical CM eigenline $\alpha = G_2^*(\Lambda)$ (`paper4/sections/elliptic.tex`, Remark on CM) is the **exact geometric center** of $\mathcal{C}_\Lambda$, and $s = 0$ ($\alpha = \infty$) lies strictly outside $\mathcal{S}_\Lambda$ — unlike Construction A, $s = 0$ is **not** an accumulation point of elliptic branch points.
4. On the real bijection interval $\alpha \in (-e_{\min}, +\infty)$, any point of $\mathcal{C}_\Lambda \cap (-e_{\min}, +\infty)$ is accumulated by branch points lying strictly on **non-principal sheets** ($\omega \neq 0$, $u_{\omega,\pm} \notin I$), while the principal germ $A_s^{\mathrm{ell}}(a,b)$ remains real-analytic throughout $(-e_{\min}, +\infty)$.

*Proof.*
(1) By Lemma II.2a, $\{\rho(\omega) : \omega \in \Lambda \setminus \{0\}\} = \{G_2^*(\Lambda) + \frac{\pi}{\operatorname{Area}(\Lambda)} e^{-2i\arg\omega}\}$ is dense in $\mathcal{C}_\Lambda$ (since slopes $n/m \in \mathbb{Q} \cup \{\infty\}$ are dense in $\mathbb{RP}^1$). Given $\alpha_0 \in \mathcal{C}_\Lambda$ with $-\alpha_0 \notin \{e_1, e_2, e_3\}$, the equation $\wp(u) = -\alpha_0$ has two distinct simple roots $\pm u_0 \bmod \Lambda$ ($\wp'(\pm u_0) \neq 0$). Choose a small disc $D(u_0, r)$ avoiding $\Lambda$ and containing no other root of $\wp(u) + \alpha_0 = 0$. Writing $y = \omega + u$ with $\omega \in \Lambda \setminus \{0\}$,
$$
\frac{H_{a,b}(\omega + u)}{\omega} = \bigl(\wp(u) + \rho(\omega)\bigr) + \frac{1}{\omega}\Bigl[\wp(u)(u - a - b) + \zeta(u) - \zeta(a) - \zeta(b)\Bigr].
$$
Along any sequence $|\omega_j| \to \infty$ with $\rho(\omega_j) \to \alpha_0$, the right-hand side converges uniformly on $\overline{D(u_0, r)}$ to $\wp(u) + \alpha_0$. By Rouché's theorem, for all sufficiently large $j$ there is a unique zero $u_{\omega_j, +} \in D(u_0, r)$ with $u_{\omega_j, +} \to u_0$, hence $\alpha_{\omega_j, +} = -\wp(u_{\omega_j, +}) = \rho(\omega_j) + O(|\omega_j|^{-1}) \to \alpha_0$ (and symmetrically for $-u_0$).

(2) Suppose $y_j = \omega_j + u_j$ is an infinite sequence of distinct zeros of $H_{a,b}$ with $u_j$ in a fixed compact fundamental domain $\overline{\mathcal{F}}$ of $\mathbb{C}/\Lambda$. Since $H_{a,b}$ is meromorphic on $\mathbb{C}$ with poles only on $\Lambda$, any bounded sequence of zeros would have a cluster point on $\Lambda$; writing $y = \omega + \delta$ ($\delta \to 0$) gives $H_{a,b}(\omega + \delta) = \frac{\omega - (a+b)}{\delta^2} + \frac{2}{\delta} + O(1)$, which cannot vanish as $\delta \to 0$ because $\omega - (a+b) \neq 0$ ($a+b \notin \Lambda$). Hence $|\omega_j| \to \infty$. Passing to a subsequence, $\rho(\omega_j) \to \alpha_0 \in \mathcal{C}_\Lambda$. If $u_j \to 0 \bmod \Lambda$ (i.e. $\delta_j \to 0$), multiplying $H_{a,b}(\omega_j + \delta_j) = 0$ by $\delta_j^2 / \omega_j$ yields $1 + \frac{2\delta_j}{\omega_j} + \rho(\omega_j)\delta_j^2 + O(|\omega_j|^{-1} + \delta_j^4) = 0$, impossible as $\delta_j \to 0$ since $\rho(\omega_j)$ is bounded! Thus $u_j$ stays bounded away from $\Lambda$, so $\wp(u_j) = -\rho(\omega_j) + O(|\omega_j|^{-1}) \to -\alpha_0$, proving $\alpha_j = -\wp(u_j) \to \alpha_0 \in \mathcal{C}_\Lambda$.

(3) Immediate from Lemma II.2a and compactness of $\mathcal{C}_\Lambda \subset \mathbb{C}_\alpha$. (4) By `paper4/sections/elliptic.tex`, Proposition `prop:ell-bijection`, $\Phi_s : I \to \mathbb{R}$ is a real-analytic diffeomorphism for $\alpha > -e_{\min}$, so $A_s^{\mathrm{ell}}(a,b)$ is real-analytic on $(-e_{\min}, \infty)$; for $\alpha > -e_{\min}$, $\wp(u) = -\alpha < e_{\min}$ has no real solutions on $I$, so $u_{\omega,\pm} \notin I$. $\square$

**Numerical verification (`[NUMERICAL]`):** On the rhombic lattice $\Lambda = 2\mathbb{Z} + (1 + 0.5i)\mathbb{Z}$ ($\operatorname{Area}(\Lambda) = 1$, $g_2 \approx 72.6416$, $g_3 \approx -536.6643$, $\Delta < 0$), Legendre's relation checks to $0.00 \times 10^0$, the circle $\mathcal{C}_\Lambda$ has center $G_2^*(\Lambda) = -0.29489885\ldots$ and exact radius $\pi/\operatorname{Area}(\Lambda) = \pi = 3.14159265\ldots$, and the solved lattice branch points $\alpha_{m,n}$ satisfy $\operatorname{dist}(\alpha_{m,n}, \mathcal{C}_\Lambda) \to 0$ as $|(m,n)| \to \infty$ (from $0.220$ at $(3,0)$ to $0.0757$ at $(10,0)$, and from $0.132$ at $(5,7)$ to $0.0460$ at $(15,21)$).

---

### 2.3. Local Singularity Trichotomy and the Elliptic Monodromy Dichotomy

Expanding $F^{\mathrm{ell}}(s, y) = 0$ at any critical point $(s_\bullet, y_\bullet)$ (where $H_{a,b}(y_\bullet) = 0$, $s_\bullet = (1-\wp(y_\bullet))^{-1}$) with $\delta s = s - s_\bullet$ and $\delta y = y - y_\bullet$, the partial derivatives are
$$
\partial_s F^{\mathrm{ell}} = -\frac{y_\bullet - (a+b)}{s_\bullet}, \qquad
\partial_{sy} F^{\mathrm{ell}} = -\frac{1}{s_\bullet} \neq 0, \qquad
\partial_{yy} F^{\mathrm{ell}} = s_\bullet \wp'(y_\bullet), \qquad
\partial_{yyy} F^{\mathrm{ell}} = s_\bullet \wp''(y_\bullet),
$$
yielding the Taylor expansion
$$
-\frac{y_\bullet - (a+b)}{s_\bullet}\,\delta s - \frac{1}{s_\bullet}\,\delta s\,\delta y + \frac{s_\bullet\wp'(y_\bullet)}{2}\,(\delta y)^2 + \frac{s_\bullet\wp''(y_\bullet)}{6}\,(\delta y)^3 + \cdots = 0.
$$

**Theorem II.3 (Local trichotomy and Elliptic Monodromy Dichotomy).** `[PROVED]`  
Let $a, b \in I = (0, 2\omega_1)$ with $a + b \in I$.

1. **Local singularity trichotomy** at any critical point $(s_\bullet, y_\bullet) \in \mathcal{V}_{a,b}^{\mathrm{ell}}$:
   - *(Generic fold)* If $y_\bullet \neq a+b$ and $\wp'(y_\bullet) \neq 0$: simple square-root fold $y_\pm(s) = y_\bullet \pm c\sqrt{s - s_\bullet} + O(s - s_\bullet)$ ($c \neq 0$), carrying an **order-2 transposition** monodromy.
   - *(Elliptic degeneracy node)* $y_\bullet = a+b$ occurs **if and only if** $(a,b) \in \mathcal{L}_1^{\mathrm{ell}}$ (i.e., $\zeta(a+b) = \zeta(a)+\zeta(b)$), with $s^* = (1-\wp(a+b))^{-1}$. Moreover, for $(a,b) \in \mathcal{L}_1^{\mathrm{ell}}$, one always has $\wp'(a+b) \neq 0$ (so $a+b \neq \omega_1$), and $\mathcal{V}_{a,b}^{\mathrm{ell}}$ splits locally at $(s^*, a+b)$ into **two transverse single-valued holomorphic branches**: the constant germ $y_+ \equiv a+b$ and a non-constant germ $y_-(s) = (a+b) + \frac{2}{(s^*)^2\wp'(a+b)}(s-s^*) + O((s-s^*)^2)$, with **trivial local monodromy** on both.
   - *(Smooth-curve half-period cusp $A_2$)* If $y_\bullet \equiv \omega_j \pmod{\Lambda}$ ($j \in \{1,2,3\}$, so $\wp'(y_\bullet) = 0$ and $\wp''(y_\bullet) \neq 0$ since $\Delta \neq 0$) and $y_\bullet \neq a+b$: cube-root branch point $(\delta y)^3 \sim C\,\delta s$ ($C \neq 0$), carrying **order-3 cyclic monodromy**. (This codimension-1 stratum in $(a,b)$ is unique to smooth elliptic curves and vanishes in the split-nodal degeneration.)
2. **Global Elliptic Monodromy Dichotomy:**
   $$
   \mathbf{A}_{a,b}^{\mathrm{ell}} \text{ has trivial monodromy} \iff (a,b) \in \mathcal{L}_1^{\mathrm{ell}},
   $$
   and verbatim on Strip 2 ($a \in I$, $t \in \mathbb{R}$, $ta \in I$):
   $$
   \mathbf{M}_{a,t}^{\mathrm{ell}} \text{ has trivial monodromy} \iff (a,t) \in \mathcal{L}_2^{\mathrm{ell}}.
   $$
3. **Specialization to the elliptic $2+2 = 2\cdot 2 = 2^2$ point:** For every $a_0 \in (0, \omega_1)$ with $\wp''(a_0) = 0$ (existing iff $g_3 < 0$, $j \le 0$; `paper4/sections/elliptic.tex`, Cor. `cor:ell-twotwo`), $(a_0, a_0) \in \mathcal{L}_1^{\mathrm{ell}}$ and $(a_0, 2) \in \mathcal{L}_2^{\mathrm{ell}}$ satisfy $\wp'(2a_0) = -\wp'(a_0) > 0$, $\mathbf{A}_{a_0,a_0}^{\mathrm{ell}} \equiv \mathbf{M}_{a_0,2}^{\mathrm{ell}} \equiv 2a_0$ (entire, trivial monodromy), and the node $s^* = (1-\wp(2a_0))^{-1}$ lies strictly past the bijection threshold $\alpha = -e_{\min}$ (at $j = 0$, $a_0 = \frac{2}{3}\omega_1$, $\wp(2a_0) = 0$, so $s^* = 1$).

*Proof.*
(1) The three cases read directly off the Taylor expansion of $F^{\mathrm{ell}}(s, y) = 0$ above. To see that $\wp'(a+b) \neq 0$ on $\mathcal{L}_1^{\mathrm{ell}}$: put $c := 2\omega_1 - (a+b) \in I$; by collinearity on the Weierstrass curve (`paper4/sections/elliptic.tex`, proof of `thm:ell-f1-nonrigid`), $\wp'(c) = \wp'(a) = \wp'(b)$. Since $a+b = \omega_1$ would force $a, b \in (0, \omega_1)$ (where $\wp' < 0$ strictly) while $c = \omega_1$ gives $\wp'(c) = 0$, a contradiction, we must have $a+b \neq \omega_1$ and hence $\wp'(a+b) \neq 0$.

(2) ($\Leftarrow$) On $\mathcal{L}_1^{\mathrm{ell}}$, $y \equiv a+b$ solves $F^{\mathrm{ell}}(s, a+b) = 0$ identically for all $s \in \mathbb{C}$, so $\mathbf{A}_{a,b}^{\mathrm{ell}} \equiv a+b$ is constant and entire with trivial monodromy.

($\Rightarrow$) Assume $(a, b) \notin \mathcal{L}_1^{\mathrm{ell}}$, so $\zeta(a+b) \neq \zeta(a) + \zeta(b)$. Continue the real principal branch $y(\alpha) = A_s^{\mathrm{ell}}(a,b) \in I$ along the real projective line $\mathbb{RP}^1 = \mathbb{R} \cup \{\infty\} \subset \widehat{\mathbb{C}}_s$ in the direction $\alpha = (1-s)/s : +\infty \to -\infty$ (i.e., $s$ goes from $0^+$ through $+\infty$ to $0^-$). On $(-e_{\min}, +\infty)$, $\Phi_s : I \to \mathbb{R}$ is a diffeomorphism so $y(\alpha)$ continues smoothly to $\alpha = -e_{\min}$.
- If $y(-e_{\min}) = \omega_1$, then $(\alpha = -e_{\min}, y = \omega_1)$ is a half-period cusp $A_2$ (since $y_\bullet = \omega_1 \neq a+b$? Wait: if $a+b = \omega_1$, then since $(a,b) \notin \mathcal{L}_1^{\mathrm{ell}}$, $H_{a,b}(\omega_1) = \zeta(\omega_1) - \zeta(a) - \zeta(b) \neq 0$, so $y(-e_{\min}) \neq \omega_1$!), giving order-3 local monodromy!
- Otherwise $y(-e_{\min}) \neq \omega_1$. Suppose first $y(-e_{\min}) < \omega_1$. For $\alpha < -e_{\min}$, $\Phi_s(u)/s = \alpha u - \zeta(u)$ has a unique local maximum on $(0, \omega_1)$ at $u_-(\alpha) \in (0, \omega_1)$ solving $\wp(u_-(\alpha)) = -\alpha$, with $u_-(\alpha) \to 0^+$ strictly monotonically as $\alpha \to -\infty$.
  - If $y(\alpha)$ meets $u_-(\alpha)$ at some first $\alpha_0 < -e_{\min}$, then $y_\bullet = u_-(\alpha_0) \in (0, \omega_1)$ has $\wp'(y_\bullet) < 0$ and $y_\bullet \neq a+b$ (since $H_{a,b}(a+b) \neq 0$), so $(\alpha_0, y_\bullet)$ is a generic square-root fold point carrying order-2 transposition monodromy!
  - If $y(\alpha)$ never meets $u_-(\alpha)$ on $(-\infty, -e_{\min})$, then $y(\alpha)$ continues real-analytically all the way to $\alpha \to -\infty$ (i.e. $s \to 0^-$) while staying strictly inside $(0, u_-(\alpha))$, forcing $\lim_{s \to 0^-} y(s) = 0$.
- Symmetrically, if $y(-e_{\min}) > \omega_1$, then either $y(\alpha)$ hits the local minimum $u_+(\alpha) = 2\omega_1 - u_-(\alpha) \in (\omega_1, 2\omega_1)$ at a generic order-2 fold point, or $y(\alpha)$ stays in $(u_+(\alpha), 2\omega_1)$ all the way to $\alpha \to -\infty$, forcing $\lim_{s \to 0^-} y(s) = 2\omega_1$.

In the fold-free case, observe that multiplying $F^{\mathrm{ell}}(s, y) = 0$ by $y$ near $(0, 0)$ yields $-(a+b)y - s + O(s^2, sy, y^2) = 0$ (since $y\zeta(y) = 1 + O(y^4)$), which defines a **distinct holomorphic germ** $y_{\mathrm{pole}}(s) = -\frac{s}{a+b} + O(s^2)$ at $s = 0$ with $y_{\mathrm{pole}}(0) = 0 \neq a+b$ (and symmetrically $y_{\mathrm{pole},2}(s) = 2\omega_1 - \frac{s}{2\omega_1 - a - b} + O(s^2)$ at $(0, 2\omega_1)$). Hence analytic continuation of the principal germ along the closed loop $\mathbb{RP}^1 \subset \widehat{\mathbb{C}}_s$ (avoiding $s = 0$ via a small detour into the principal holomorphy disc around $s = 0$) returns to $s = 0$ on a **different sheet** ($y(0) \in \{0, 2\omega_1\} \neq a+b$), proving that the global monodromy of $\mathbf{A}_{a,b}^{\mathrm{ell}}$ is non-trivial! The Strip-2 proof is identical.

(3) At $a_0 \in (0, \omega_1)$ with $\wp''(a_0) = 0$, $c = 2\omega_1 - 2a_0$ satisfies $\wp'(c) = \wp'(a_0) < 0$, so $\wp'(2a_0) = -\wp'(c) = -\wp'(a_0) > 0$. Since $2a_0 \neq \omega_1$, $\wp(2a_0) > e_{\min}$, giving $\alpha^* = -\wp(2a_0) < -e_{\min}$. At $j = 0$ ($g_2 = 0, g_3 < 0$), $a_0 = \frac{2}{3}\omega_1$ and $\wp(2a_0) = \wp(a_0) = 0$, so $s^* = 1$. $\square$

**Numerical verification (`[NUMERICAL]`):**
- On rhombic $T = 0.5$: the elliptic $2[r]2 = 4$ point is $a_0 = 0.560990574338\ldots$ ($|\wp''(a_0)| = 3.72 \times 10^{-29}$, $|\zeta(2a_0) - 2\zeta(a_0)| = 4.71 \times 10^{-31}$), with node $s^* = 0.168897294382\ldots$ and $\wp'(2a_0) = 20.433153\ldots \neq 0$. A loop of radius $0.01$ around $s^*$ on the transverse non-constant sheet returns with $|y_1 - y_0| = 7.90 \times 10^{-31}$ (trivial monodromy).
- On the square lattice $\tau = i$ at $(0.3, 0.3)$ ($\zeta(0.6) - 2\zeta(0.3) \approx -5.032 < 0$, fold-free along $\mathbb{RP}^1$): continuing along $\alpha$ from $+40$ down to $-40$ sends $y$ from $0.6$ down to $0.03414\ldots$ (approaching the distinct second sheet $y \sim \frac{1}{|\alpha|(a+b)} = 0.04167\ldots \to 0^+ \neq 0.6$).

---

### 2.4. Split-Nodal Degeneration: Collapse of the 2D Legendre Circle to Construction A's 1D Chain

**Theorem II.4 (Split-nodal collapse of the Legendre circle).** `[PROVED]`  
Consider the real rectangular lattice family $\Lambda(\omega_1) = 2\omega_1\mathbb{Z} + i\pi\mathbb{Z}$ with fixed imaginary half-period $\omega_2 = \frac{i\pi}{2}$ and real half-period $\omega_1 \to +\infty$ (the hyperbolic/split-nodal degeneration where $\wp(u) \to \operatorname{csch}^2(u) + \frac{1}{3}$ and $\zeta(u) \to \coth(u) - \frac{1}{3}u$).

1. The Legendre circle $\mathcal{C}_{\Lambda(\omega_1)} \subset \mathbb{C}_\alpha$ has exact diameter $[\rho_2(\omega_1), \rho_1(\omega_1)]$ on the real axis, where
   $$
   \rho_1(\omega_1) - \rho_2(\omega_1) = \frac{2\pi}{\operatorname{Area}(\Lambda(\omega_1))} = \frac{1}{\omega_1} \longrightarrow 0,
   \qquad \rho_2(\omega_1) \longrightarrow -\frac{1}{3},
   \qquad G_2^*(\Lambda(\omega_1)) \longrightarrow -\frac{1}{3}.
   $$
   Thus the entire 2D accumulation circle $\mathcal{C}_{\Lambda(\omega_1)}$ shrinks to the single point $\alpha = -\frac{1}{3}$.
2. In the split-nodal generator $\Phi_s(u) \to s\bigl((\alpha + \frac{1}{3})u - \coth u\bigr)$, the collapsed point $\alpha = -\frac{1}{3}$ is precisely where the coefficient of $u = \frac{1}{2}\ln x$ vanishes — corresponding to $q = 0$ in Construction A (`paper4/sections/elliptic.tex`, Prop. `prop:nodal-corner`). The real periods $2m\omega_1 \to \infty$ ($m \neq 0$) decouple, while the surviving imaginary period lattice $2n\omega_2 = i\pi n$ ($n \in \mathbb{Z}$) descends directly to the $2\pi i k$ logarithmic periods of $\ln x$ that generate Construction A's 1D chain $q_k \to 0$.

*Proof.* For $\Lambda(\omega_1) = 2\omega_1\mathbb{Z} + i\pi\mathbb{Z}$, $\operatorname{Area}(\Lambda) = 4\omega_1(\pi/2) = 2\pi\omega_1$. By Lemma II.2a, $\mathcal{C}_\Lambda$ has radius $\frac{\pi}{2\pi\omega_1} = \frac{1}{2\omega_1}$, hence diameter $\frac{1}{\omega_1}$, with real endpoints $\rho_2 = \eta_2/\omega_2$ and $\rho_1 = \eta_1/\omega_1 = \rho_2 + \frac{1}{\omega_1}$. As $\omega_1 \to \infty$, $\zeta(u) \to \coth(u) - \frac{1}{3}u$ uniformly on compact subsets of $\mathbb{C} \setminus i\pi\mathbb{Z}$, so $\rho_2 = \frac{\zeta(i\pi/2)}{i\pi/2} \to \frac{\coth(i\pi/2) - i\pi/6}{i\pi/2} = -\frac{1}{3}$. Therefore $\rho_1, \rho_2, G_2^* \to -\frac{1}{3}$ and $\mathcal{C}_\Lambda$ collapses to $\{-\frac{1}{3}\}$. Under the Picard degeneration `paper4/sections/elliptic.tex` (Prop. `prop:nodal-corner`), $u = \frac{1}{2}\ln x$ maps the $i\pi\mathbb{Z}$-shifts of $u$ to the $2\pi i\mathbb{Z}$-shifts of $\ln x$, and $\alpha + \frac{1}{3} \to 0$ sends the $\ln x$ weight to $0$ (i.e., $q \to 0$). $\square$

**Numerical verification (`[NUMERICAL]`):** Using the modular-rotated theta evaluation in `scratch/verify_sur_geometry.py`:

| $\omega_1$ | $\rho_2$ | $\rho_1$ | Exact diameter $\rho_1 - \rho_2$ | $1/\omega_1$ |
|---|---|---|---|---|
| $2.0$ | $-0.3306469303$ | $+0.1693530697$ | $0.50000000$ | $0.50000000$ |
| $5.0$ | $-0.3333333168$ | $-0.1333333168$ | $0.20000000$ | $0.20000000$ |
| $10.0$ | $-0.3333333333$ | $-0.2333333333$ | $0.10000000$ | $0.10000000$ |
| $20.0$ | $-0.3333333333$ | $-0.2833333333$ | $0.05000000$ | $0.05000000$ |

---

## Part III — Can the Extra Dimension $s$ Resolve or Bypass the $r = 2$ Obstruction?

### 3.1. Exact Fixed-$s$ Tangents and Universal Applicability of Paper 2's Stationarity Theorem

**Theorem III.1 (One-sided rank tangents across $(s, q)$ and universal Stationarity No-Go).** `[PROVED]`  
On the $(s, q)$ generator surface in the canonical $+ \to \times$ gauge $\Phi_{s,q}^{\mathrm{can}}(1) = 1-q$, define the endpoint perturbations $u_s(x) := \partial_q \Phi_{s,q}^{\mathrm{can}}(x)\big|_{q=1^-}$ and $v_s(x) := \partial_q \Phi_{s,q}^{\mathrm{can}}(x)\big|_{q=0^+}$.

1. **Exact endpoint perturbations:**
   $$
   u_s(x) =
   \begin{cases}
   -1 + \dfrac{\ln x}{s} - \dfrac{x^s - 1}{s^2}, & s \neq 0, \\[6pt]
   -1 - \dfrac{1}{2}(\ln x)^2, & s = 0,
   \end{cases}
   \qquad
   v_s(x) =
   \begin{cases}
   -1 - \dfrac{x - 1}{s} + \dfrac{x^{1-s} - 1}{s(1-s)}, & s \neq 0, 1, \\[6pt]
   \ln x - x, & s = 1, \\[6pt]
   -x\ln x + x - 2, & s = 0.
   \end{cases}
   $$
2. **Exact one-sided rank tangents at $r = 2$** ($L_s(a,b) = \partial_r A_{s,r-1}^{\mathrm{can}}|_{r=2^-}$, $R_s(a,b) = \partial_r M_{s,r-2}^{\mathrm{can}}|_{r=2^+}$):
   $$
   L_s(a,b) =
   \begin{cases}
   \dfrac{ab}{s^2}\Bigl[(a^s - 1)(b^s - 1) - s^2\Bigr], & s \neq 0, \\[6pt]
   ab\bigl(\ln a\ln b - 1\bigr), & s = 0,
   \end{cases}
   \qquad
   R_s(a,b) =
   \begin{cases}
   \dfrac{a^{1-s}b(1 - b^{-s}) + s(s-2)(b-1)}{s(1-s)}, & s \neq 0, 1, \\[6pt]
   (b-1)\ln a - \ln b, & s = 1, \\[6pt]
   ab\ln b - 2(b-1), & s = 0.
   \end{cases}
   $$
   In particular, at $s = -1$: $L_{-1}(a,b) = 1 - a - b$ and $R_{-1}(a,b) = \frac{1}{2}(b-1)(a^2 b - 3)$.
3. **Invariance along any $C^1$ path $s = s(r)$ through $(s_0, 2)$:** Because $A_{s,1}^{\mathrm{can}}(a,b) = M_{s,0}^{\mathrm{can}}(a,b) = ab$ is independent of $s$ along $\{r = 2\}$, we have $\partial_s|_{r=2} \equiv 0$, so for **any** $C^1$ curve $r \mapsto (s(r), r)$ with $s(2) = s_0$,
   $$
   \left.\frac{d}{dr} A_{s(r), r-1}^{\mathrm{can}}(a,b)\right|_{r=2^-} = L_{s_0}(a,b), \qquad
   \left.\frac{d}{dr} M_{s(r), r-2}^{\mathrm{can}}(a,b)\right|_{r=2^+} = R_{s_0}(a,b).
   $$
4. **Universal Stationarity No-Go across every slice $s$ and the elliptic pencil:**
   - For **every** fixed $s \in \mathbb{R}$ (and any regular clock $(\lambda, \mu)$ and any additive gauge with $\Phi_{s,0} = \mathrm{id}$, $\Phi_{s,1} = \ln$), the generator family satisfies hypotheses `(G1)`, `(G2)`, `(G3')`, and `(T)` of Paper 2 (`paper2/sections/nogo.tex`, Theorem `thm:stationary`). Hence $\lambda L_s(a,b) = \mu R_s(a,b)$ for all $(a,b) \in \mathbb{R}_{>0}^2$ forces $\lambda L_s \equiv \mu R_s \equiv 0$; since $L_s \not\equiv 0$ and $R_s \not\equiv 0$, no slice $s \in \mathbb{R}$ (and no $C^1$ path $s = s(r)$) can make $r \mapsto H_{s(r), r}$ differentiable at $r = 2$ on $\mathbb{R}_{>0}^2$ with nonzero tangent.
   - For the **smooth elliptic pencil** $\Phi_s(u) = (1-s)u - s\zeta(u)$: first, because $E_\Lambda^\natural$ is non-split (`paper4/sections/elliptic.tex`, Remark `rem:ell-vs-ca-lie`), $\Phi_s$ has no $\mathbb{G}_m$ quotient ($\Phi_s \neq c\ln$ for all $s \in \mathbb{C}$), so $A_s^{\mathrm{ell}}$ never reaches $\times$ on its own. Second, even if one joins any elliptic-based generator family interpolating $\mathrm{id} \to \ln$ on a bounded interval $I = (0, 2\omega_1)$ containing $1$, Steps 1–3 of Paper 2's proof of `thm:stationary` apply verbatim on any open subinterval $J \ni 1$ with $J \cdot J \subseteq I$, forcing $\lambda L_u \equiv \mu R_v \equiv 0$ on $J \times J$.

*Proof.* Differentiating $\Phi'_{s,q}(t) = [(1-q)+qt^{-s}]^{1/s}$ in $q$ yields $\partial_q\Phi'_{s,q}(t)|_{q=1^-} = \frac{t^{-1}-t^{s-1}}{s}$ and $\partial_q\Phi'_{s,q}(t)|_{q=0^+} = \frac{t^{-s}-1}{s}$. Integrating from $1$ to $x$ and adding $\partial_q(1-q) = -1$ gives (1). Substituting into $L_s(a,b) = ab[u_s(a) + u_s(b) - u_s(ab)]$ and $R_s(a,b) = b v_s(a) - v_s(ab)$ (where $\ln x \in \ker L$ and $x \in \ker R$ cancel) yields (2). Part (3) is the chain rule using $\partial_s A_{s,1} = \partial_s M_{s,0} = \partial_s(ab) = 0$. For (4), at every fixed $(a,b) \in \mathbb{R}_{>0}^2$, $A_{s,q}^{\mathrm{can}}(a,b) \to ab > 0$ as $q \to 1^-$ and $M_{s,q}^{\mathrm{can}}(a,b) \to ab > 0$ as $q \to 0^+$, so `(G2)` holds even for $s < 0$, and `(G3')` holds by joint smoothness of $\Phi_{s,q}^{\mathrm{can}}$ on $[0,1] \times \mathbb{R}_{>0}$; thus `thm:stationary` applies verbatim. On a bounded interval $I \ni 1$ with $J \cdot J \subseteq I$, $1 \in J$ allows evaluating $\lambda L_u = \mu R_v$ at $(a, 1)$ and $(1, b)$ for $a, b \in J$, giving $\lambda u(1) = 0$, then $\mu(b v(1) - v(b)) = 0$ on $J$, hence $\mu R_v \equiv \lambda L_u \equiv 0$ on $J \times J$. $\square$

**Numerical verification (`[NUMERICAL]`):** Verified against finite differences of $A_{s,q}^{\mathrm{can}}$ and $M_{s,q}^{\mathrm{can}}$ at $(a, b) = (2, 3)$ across $s \in \{-2, -1, -\frac{1}{2}, 0, \frac{1}{2}, 1, 2\}$ (all agreeing to $10^{-6}$–$10^{-10}$ at $\varepsilon = 10^{-8}$):

| $s$ | $-2$ | $-1$ | $-1/2$ | $0$ | $1/2$ | $1$ | $2$ |
|---|---|---|---|---|---|---|---|
| $L_s(2,3)$ | $-5.0000$ | $-4.0000$ | $-3.0290$ | $-1.4310$ | $+1.2774$ | $+6.0000$ | $+30.0000$ |
| $R_s(2,3)$ | $+29.3333$ | $+9.0000$ | $+4.9489$ | $+2.5917$ | $+1.1726$ | $+0.2877$ | $-0.6667$ |

---

### 3.2. Two-Complex-Variable No-Go in $\mathbb{C}_s \times \mathbb{C}_r$: Both Uniform and Fixed-$(a,b)$

We now answer the central complex-geometric question: **can allowing $s$ to vary into $\mathbb{C}_s$ — taking a complex path in $\mathbb{C}_s \times \mathbb{C}_r$ that detours around $r = 2$ — analytically continue Strip 1 ($A_{s, r-1}$) into Strip 2 ($M_{s, r-2}$)?**

The answer is an **unconditional NO**, both uniformly in $(a, b)$ and at every fixed pair $(a, b)$ outside the trivial constant locus.

**Theorem III.2 (Two-complex-variable irreducibility and disjointness of $\mathcal{S}_1$ and $\mathcal{S}_2$ in $\mathbb{C}_s \times \mathbb{C}_r$).** `[PROVED]`  
Let $\mathbf{A}_{a,b}(s, r)$ and $\mathbf{M}_{a,b}(s, r)$ denote the complete two-variable Weierstrass analytic continuations in $(s, r) \in \mathbb{C}^2$ of the germs $(s, r) \mapsto A_{s, r-1}(a, b)$ (near $\mathbb{R} \times (1, 2)$) and $(s, r) \mapsto M_{s, r-2}(a, b)$ (near $\mathbb{R} \times (2, 3)$), in any of the three standard gauges (canonical, degeneracy, or Box–Cox).

1. **(Uniform-in-$(a,b)$ Symmetry & Right-Identity Obstruction — valid in ANY number of complex parameters $\mathbf{s} \in \mathbb{C}^m$):**  
   No path in $\mathbb{C}_s \times \mathbb{C}_r$ (or in $\mathbb{C}^m \times \mathbb{C}_r$ for any commutative Strip-1 deformation $A_{\mathbf{s}, r}$) can analytically continue the binary operation $(a,b) \mapsto A_{\mathbf{s}, r}(a,b)$ to $(a,b) \mapsto M_{\mathbf{s}, r}(a,b)$. Specifically:
   - *(Symmetry obstruction)* For any fixed $a \neq b$, $\Delta_{a,b}(\mathbf{s}, r) := A_{\mathbf{s}, r}(a,b) - A_{\mathbf{s}, r}(b,a) \equiv 0$ on a real open set, hence vanishes identically along every analytic continuation path in $\mathbb{C}^{m+1}$ by the multidimensional Identity Theorem; whereas $M_{\mathbf{s}, r}(a,b) \neq M_{\mathbf{s}, r}(b,a)$ on Strip 2.
   - *(Right-identity obstruction)* $M_{\mathbf{s}, r}(a, 1) \equiv a$ is constant in $(\mathbf{s}, r)$, whereas $A_{\mathbf{s}, r}(a, 1)$ is non-constant (except in the Box–Cox gauge where $1$ is the additive identity).

2. **(Fixed-$(a,b)$ Disjointness Theorem in $\mathbb{C}_s \times \mathbb{C}_r$ via $s = -1$ Collapse):**  
   Fix a **single** pair $(a, b) \in \mathbb{R}_{>0}^2$ (even on the diagonal $a = b$, where symmetry does not apply!). Then the two-variable analytic surfaces $\mathcal{S}_1(a,b)$ (graph of $\mathbf{A}_{a,b}$) and $\mathcal{S}_2(a,b)$ (graph of $\mathbf{M}_{a,b}$) in $\mathbb{C}_s \times \mathbb{C}_r \times \mathbb{C}_y$ are **distinct irreducible components** — no path in $\mathbb{C}_s \times \mathbb{C}_r$ continues a germ of $\mathbf{A}_{a,b}$ to a germ of $\mathbf{M}_{a,b}$ — except precisely on the trivial constant locus $\mathcal{K}_{\mathrm{gauge}}$ where both functions are identically constant in $(s, r)$:
   $$
   \mathcal{K}_{\mathrm{can}} = \emptyset, \qquad
   \mathcal{K}_{\mathrm{deg}} = \{(2, 2)\} \ (\text{value } 4), \qquad
   \mathcal{K}_{\mathrm{BC}} = \mathbb{R}_{>0} \times \{1\} \ (\text{value } a).
   $$
   Off $\mathcal{K}_{\mathrm{gauge}}$, $\mathcal{S}_1(a,b)$ and $\mathcal{S}_2(a,b)$ meet transversely along the complex line $\{r = 2, y = ab\}$ (with normal jump $L_s(a,b) - R_s(a,b)$).

*Proof.*
(1) Direct consequence of the Identity Theorem in $\mathbb{C}^{m+1}$: if a holomorphic family $(a,b) \mapsto H_{\mathbf{s}, r}(a,b)$ is symmetric in $(a,b)$ on an open set of parameters, then every germ in its analytic continuation is symmetric in $(a,b)$; since $M_{\mathbf{s}, r}$ is asymmetric ($a^b \neq b^a$ at $r = 3$, and $R_s(a,b) \neq R_s(b,a)$ near $r = 2^+$), no continuation can connect them. Likewise, $M_{\mathbf{s}, r}(a,1) \equiv a$ cannot continue to a non-constant function $A_{\mathbf{s}, r}(a,1)$.

(2) Suppose for contradiction that for some fixed $(a, b) \in \mathbb{R}_{>0}^2$ there exists a path in $\mathbb{C}_s \times \mathbb{C}_r$ continuing the principal germ of $\mathbf{A}_{a,b}$ at $(-1, \frac{3}{2})$ to some germ of $\mathbf{M}_{a,b}$ at $(s_1, r_1)$. Concatenating with the reverse of the path defining that germ of $\mathbf{M}_{a,b}$ from its basepoint $(-1, \frac{5}{2})$ produces a continuous path $\gamma : [0,1] \to \mathbb{C}_s \times \mathbb{C}_r$ from $(-1, \frac{3}{2})$ to $(-1, \frac{5}{2})$ along which $\mathbf{A}_{a,b}$ continues analytically to the **principal germ** of $M_{s, r-2}(a,b)$ on a polydisc $U \ni (-1, \frac{5}{2})$.

Let $\widetilde{A}(s, r)$ denote this analytic continuation along $\gamma$. Inside the open tubular neighborhood $\Omega \subset \mathbb{C}^2$ of $\gamma$ on which $\widetilde{A}$ is holomorphic, consider the proper complex-analytic hypersurface (complex codimension 1, hence real codimension 2)
$$
\Sigma := \bigl\{(s, r) \in \Omega : s = 0 \text{ or } r \in \{1, 2\} \text{ or } \widetilde{A}(s, r) = 0 \text{ or } \exists u \in \{a, b, \widetilde{A}(s,r)\}\text{ with } (2-r) + (r-1)u^{-s} = 0\bigr\}.
$$
(None of these equations holds identically on $\Omega$: at $(-1, \frac{5}{2})$, $M_{-1, 1/2}(a,b) > 0$ is non-constant in $r$, so $\widetilde{A} \not\equiv 0$ and $(2-r) + (r-1)\widetilde{A} \not\equiv 0$; and for $u \in \{a,b\}$, $(2-r)+(r-1)u^{-s} = 0$ is a proper analytic hypersurface.) Because a real-codimension-2 closed analytic set never disconnects a connected open set in $\mathbb{C}^2$, we may perturb $\gamma$ inside $\Omega \setminus \Sigma$ (keeping its endpoints fixed at $(-1, \frac{3}{2})$ and $(-1, \frac{5}{2})$, which lie outside $\Sigma$ for generic $\frac{3}{2}, \frac{5}{2}$ — shifting $\frac{3}{2}, \frac{5}{2}$ slightly along $\mathbb{R}$ if $a$ or $b$ happens to satisfy $(2-r)+(r-1)u = 0$).

Along this perturbed path $\tilde\gamma \subset \Omega \setminus \Sigma$:
- The integrand $P(s, q, t) = [(1-q) + q t^{-s}]^{1/s}$ satisfies the global analytic identity $\exp(s\ln P) = (1-q) + q\exp(-s\ln t)$.
- At the endpoint $s = -1$ (on **every** sheet of the universal cover of $\mathbb{C}_t \setminus \{0, t_\star\}$!), $\exp(-(-1)\ln t) = t$ and $\exp((-1)\ln P) = P^{-1}$ are completely independent of integer multiples of $2\pi i$, so **every sheet** of $P(s, q, t)$ collapses at $s = -1$ to the single-valued rational 1-form
  $$
  P(-1, q, t)\,dt = \frac{dt}{(1-q) + q t}!
  $$
- Consequently, every analytic continuation of $\Phi_{s, q}(u) = c(s, q) + \int_1^u P(s, q, t)\,dt$ to $s = -1$ has the exact form
  $$
  \widetilde{\Phi}_{-1, q}(u) = c(-1, q) + \frac{1}{q}\ln\bigl((1-q) + q u\bigr) + \frac{2\pi i k}{q} \qquad (k \in \mathbb{Z}),
  $$
  because the single-valued 1-form $\frac{dt}{(1-q)+qt}$ has only one finite pole (at $t = -(1-q)/q$, residue $1/q$) and is holomorphic at $t = 0$.
- By the Identity Theorem along $\tilde\gamma$, the analytic relation $\widetilde{\Phi}_{s, r-1}(\widetilde{A}(s, r)) = \widetilde{\Phi}_{s, r-1}(a) + \widetilde{\Phi}_{s, r-1}(b)$ holds at the endpoint $(-1, r)$ ($r$ near $\frac{5}{2}$). Multiplying by $q = r - 1$ and exponentiating eliminates all integer periods $2\pi i k$ identically! Thus on an open neighborhood of $r = \frac{5}{2}$ in $\mathbb{C}_r$, we must have the exact identity of 1-variable analytic germs:
  $$
  A_{-1, r-1}(a, b) = M_{-1, r-2}(a, b).
  $$

We now check each gauge directly by the 1-variable Identity Theorem in $\mathbb{C}_r$:
- *Canonical gauge:* By Theorem I.4(1), $A_{-1, r-1}^{\mathrm{can}}(a,b)$ has Gaussian factor $\exp(-(r-1)(r-2)) = \exp(-r^2 + 3r - 2)$, whereas $M_{-1, r-2}^{\mathrm{can}}(a,b)$ has Gaussian factor $\exp(-(b-1)(r-2)(r-3)) = \exp(-(b-1)r^2 + 5(b-1)r - 6(b-1))$ (both with non-identically-vanishing prefactors). Comparing $r \to \infty$ asymptotics forces $-1 = -(b-1) \implies b = 2$, and then comparing the linear exponent gives $3 = 5(2-1) = 5$, contradiction for **every** $(a,b) \in \mathbb{R}_{>0}^2$! Hence $\mathcal{K}_{\mathrm{can}} = \emptyset$.
- *Degeneracy gauge ($D(q) = \frac{(1+q)^2}{1+3q}$):* $A_{-1, r-1}^{\mathrm{deg}}(a,b)$ is rational with poles only at $r = 0$, whereas $M_{-1, r-2}^{\mathrm{deg}}(a,b) = \frac{D(r-2)^{1-b}((3-r)+(r-2)a)^b - (3-r)}{r-2}$ has a branch point at $r = 2 + (1-a)^{-1}$ or $r = 1$ whenever $b \notin \mathbb{Z}$. For $b = 1$, $M \equiv a$ is constant while $A(a,1)$ varies from $a+1$ to $a$. For integer $b \ge 2$, $D(r-2)^{1-b} = (3r-5)^{b-1}/(r-1)^{2(b-1)}$ has a pole at $r = 1$ unless $(3-r)+(r-2)a$ vanishes at $r = 1$ (forcing $a = 2$) AND its $b$-th power cancels $(r-1)^{2(b-1)}$ (forcing $b \ge 2(b-1) \implies b = 2$). Thus $(a,b) = (2,2)$ is the unique exception, giving $\mathcal{K}_{\mathrm{deg}} = \{(2,2)\}$.
- *Box–Cox gauge ($D \equiv 1$):* $A_{-1, r-1}^{\mathrm{BC}}(a,b) = (2-r)(a+b-1) + (r-1)ab$ is linear in $r$, while $M_{-1, r-2}^{\mathrm{BC}}(a,b) = \frac{((3-r)+(r-2)a)^b - (3-r)}{r-2}$. If $a = 1$, $M \equiv 1$ forces $b = 1$. If $a \neq 1$, linearity in $r$ forces $b \in \{1, 2\}$; $b = 1$ gives $A = M \equiv a$ (the line $\mathbb{R}_{>0} \times \{1\}$), while $b = 2$ gives $M = 2a - 1 + (r-2)(a-1)^2 \neq 2a + (r-2)(a-1) = A$ at $r = 2$. Hence $\mathcal{K}_{\mathrm{BC}} = \mathbb{R}_{>0} \times \{1\}$. $\square$

*(Complement at fixed $s = 1$: `[PROVED]`)* Even without using $s = -1$, on the single slice $\{s = 1\}$ (Construction A), any germ $y(r)$ simultaneously solving $(2-r)(y-a-b)+(r-1)(\ln\frac{y}{ab}+2\pi i k_1) = 0$ and $(3-r)(y-ab)+(r-2)(\ln\frac{y}{a^b}+2\pi i k_2) = 0$ eliminates $\ln y$ with coefficient $(r-2)(2-r) - (r-1)(3-r) \equiv -1$, forcing $y(r)$ to be a polynomial of degree $\le 2$, hence constant (by transcendence of $\ln y$), forcing $(a,b) \in \mathcal{L}_1 \cap \mathcal{L}_2 = \{(2,2)\}$. Theorem III.2 lifts this fixed-$s$ obstruction to the **entire** 2-complex-dimensional space $\mathbb{C}_s \times \mathbb{C}_r$.

---

### 3.3. Structural Comparison with the Continuous Bennett Ladder

Why does the **continuous Bennett ladder** (`ROUND5_FINDINGS.md` §7) pass smoothly and analytically through $r = 0, 1, 2, 3$ while Goodstein's ladder (across all of $(s, u, r)$) cannot?

Let $f(x) := (\sqrt{2})^x = \exp(\frac{\ln 2}{2} x)$, which fixes $2$ (attracting, $f'(2) = \ln 2 < 1$) and $4$ (repelling, $\lambda_4 := f'(4) = 2\ln 2 > 1$). By Poincaré's linearization theorem at $4$, there is a unique **entire** function $P : \mathbb{C} \to \mathbb{C}$ satisfying
$$
P(\lambda_4 w) = f(P(w)) = \exp\!\left(\frac{\ln 2}{2}\,P(w)\right), \qquad P(0) = 4, \quad P'(0) = 1.
$$
Its inverse on $P(\mathbb{R}) = (2, \infty)$ is the real-analytic Koenigs coordinate $\Psi_4 : (2, \infty) \xrightarrow{\sim} \mathbb{R}$, yielding the fractional iterates $f^{\circ \nu}(x) := P(\lambda_4^\nu \Psi_4(x))$ and the **continuous Bennett ladder** (for $a, b > 2$):
$$
H_\nu^{\mathrm{Ben}}(a, b) := f^{\circ(\nu - 1)}\!\Bigl(f^{\circ(1-\nu)}(a) + f^{\circ(1-\nu)}(b)\Bigr) = \Phi_{\mathrm{Ben}, \nu}^{-1}\bigl(\Phi_{\mathrm{Ben}, \nu}(a) + \Phi_{\mathrm{Ben}, \nu}(b)\bigr),
$$
with $\Phi_{\mathrm{Ben}, \nu} := f^{\circ(1-\nu)}$. At integer ranks $\nu = 0, 1, 2, 3$:
$$
H_0^{\mathrm{Ben}}(a,b) = \mathrm{LSE}_{\sqrt{2}}(a,b), \quad
H_1^{\mathrm{Ben}}(a,b) = a + b, \quad
H_2^{\mathrm{Ben}}(a,b) = ab, \quad
H_3^{\mathrm{Ben}}(a,b) = a^{\log_{\sqrt{2}} b} = \exp\!\left(\frac{2}{\ln 2}\ln a\ln b\right).
$$

**Theorem III.3 (Analyticity and complex-rank singularity refinement of the Bennett ladder).** `[PROVED]`  
1. **Unramified Poincaré linearization:** $P'(w) \neq 0$ for **every** $w \in \mathbb{C}$. Consequently, for every fixed $x > 2$, $\nu \mapsto f^{\circ \nu}(x) = P(\lambda_4^\nu \Psi_4(x))$ is **entire** on $\mathbb{C}_\nu$, and the Bennett generator differential $\Phi'_{\mathrm{Ben}, \nu}(x)\,dx$ is zero-free on $(2, \infty)$ for all $\nu \in \mathbb{R}$.
2. **Real-analyticity across all integer rungs (no $r = 2$ obstruction):** For every fixed $a, b > 2$, $\nu \mapsto H_\nu^{\mathrm{Ben}}(a,b)$ is **real-analytic on all of $\mathbb{R}_\nu$** (hence holomorphic on an open neighborhood of the entire real rank axis $\mathbb{R} \subset \mathbb{C}_\nu$), passing analytically through $\nu = 0, 1, 2, 3, \dots$ with $H_\nu^{\mathrm{Ben}}(2,2) \equiv 4$ in the limit $a, b \to 2^+$.
3. **Why Bennett bypasses Theorems III.1–III.2:** $H_\nu^{\mathrm{Ben}}$ remains a **commutative, associative Strip-1 group law** at every rank $\nu$, with rank shift acting by exact conjugacy $H_{\nu+1}^{\mathrm{Ben}}(a,b) = f(H_\nu^{\mathrm{Ben}}(f^{-1}(a), f^{-1}(b)))$. It **never switches slots** from binary addition $\Phi^{-1}(\Phi(a)+\Phi(b))$ to asymmetric scalar action $\Phi^{-1}(b\Phi(a))$ — paying the price of replacing Goodstein's asymmetric exponentiation $a^b$ at rank $3$ with commutative Bennett rank-$3$ $a^{\log_{\sqrt{2}} b}$.
4. **Refinement of `ROUND5_FINDINGS.md` §7 (off-real singularities in $\mathbb{C}_\nu$):** Although $\nu \mapsto f^{\circ \nu}(x)$ is entire on $\mathbb{C}_\nu$ and $\nu \mapsto H_\nu^{\mathrm{Ben}}(a,b)$ is real-analytic on all of $\mathbb{R}_\nu$, $H_\nu^{\mathrm{Ben}}(a,b) = P(\lambda_4^{\nu-1}\Psi_4(S(\nu)))$ is **not entire** on $\mathbb{C}_\nu$: the entire function $S(\nu) := f^{\circ(1-\nu)}(a) + f^{\circ(1-\nu)}(b)$ has infinite order and (by Picard's theorem) hits the omitted/branch values $0$ and $2$ of $P$ infinitely often in $\mathbb{C}_\nu \setminus \mathbb{R}$, producing off-real singularities of $\nu \mapsto H_\nu^{\mathrm{Ben}}(a,b)$.

*Proof.*
(1) Differentiating $P(\lambda_4 w) = \exp(\frac{\ln 2}{2} P(w))$ gives $\lambda_4 P'(\lambda_4 w) = \frac{\ln 2}{2} P'(w) \exp(\frac{\ln 2}{2} P(w))$. Since $\exp(\cdot) \neq 0$, $P'(w_0) = 0 \implies P'(\lambda_4^{-n} w_0) = 0$ for all $n \ge 1$; letting $n \to \infty$ gives $P'(0) = 0$, contradicting $P'(0) = 1$. Since $P$ and $\nu \mapsto \lambda_4^\nu = e^{\nu\ln\lambda_4}$ are entire, $\nu \mapsto f^{\circ\nu}(x)$ is entire.
(2) On $\mathbb{R}$, $P$ is strictly increasing with $P(\mathbb{R}) = (2, \infty)$ (since $f^{-n}(x) \to 4$ for all $x > 2$ and $f^n(x) \to 2^+$ for $x \in (2, 4)$). Thus for all real $\nu \in \mathbb{R}$ and $a, b > 2$, $f^{\circ(1-\nu)}(a) > 2$ and $f^{\circ(1-\nu)}(b) > 2$, so $S(\nu) > 4 > 2$ lies strictly inside the real-analytic domain $(2, \infty)$ of $\Psi_4$. Composition of real-analytic maps gives real-analyticity on $\mathbb{R}_\nu$, hence holomorphy on an open neighborhood of $\mathbb{R} \subset \mathbb{C}_\nu$.
(3) Direct from the defining formula.
(4) Since $P$ is entire and $P(\lambda_4 w) = e^{(\frac{1}{2}\ln 2) P(w)}$, $P$ omits $0$ and has infinite growth order, so $S(\nu) = P(\lambda_4^{1-\nu}\Psi_4(a)) + P(\lambda_4^{1-\nu}\Psi_4(b))$ is non-constant entire (as $S(1) = a+b \neq ab = S(2)$ for $a,b > 2$) of infinite order; by Picard's Little Theorem it omits at most one finite value, hence takes at least one of the singularities $\{0, 2\}$ of $\Psi_4$ infinitely often in $\mathbb{C}_\nu \setminus \mathbb{R}$. $\square$

**Numerical verification (`[NUMERICAL]`):** At $(a, b) = (3, 5)$, our 50-term Poincaré series for $P(w)$ reproduces all four integer rungs to $10^{-26}$–$10^{-29}$:
- $\nu = 0$: $6.1699250014423123629\ldots$ (err $2.60 \times 10^{-29}$),
- $\nu = 1$: $8.0$ (err $9.94 \times 10^{-29}$),
- $\nu = 2$: $15.0$ (err $6.78 \times 10^{-28}$),
- $\nu = 3$: $164.316998018302184\ldots = 3^{\log_{\sqrt{2}} 5}$ (err $1.54 \times 10^{-26}$),
- Smooth derivative across $\nu = 2$: $\partial_\nu H_\nu^{\mathrm{Ben}}(3,5)|_{\nu=2} \approx 15.416776\ldots$ (matching from left and right).
- Explicit off-real zero of $S(\nu) = f^{\circ(1-\nu)}(3) + f^{\circ(1-\nu)}(5)$:
  $$
  \nu_0 = -0.679365998791 + 8.54164408923\,i, \qquad |S(\nu_0)| = 2.65 \times 10^{-28},
  $$
  directly confirming Theorem III.3(4).

---

### 3.4. Genuine Positive Geometric Payoffs of $(s, u, r)$

While the extra dimension $s$ cannot bypass the structural $r = 2$ obstruction between Strip 1 and Strip 2, embedding rank into $(s, u, r)$ delivers three concrete positive geometric payoffs:

**Proposition III.4 (Positive geometric payoffs of the $(s, u, r)$ space).** `[PROVED]`  
1. **Strip-1 global regularization via the branch-free $\{s = -1\}$ slice:**  
   Let $\mathcal{D}_1(a,b) \subset \mathbb{C}_s \times \mathbb{C}_q$ be the branch divisor of $\mathbf{A}_{a,b}^{\mathrm{can}}(s, q)$. On $\{s = 1\}$, $\mathcal{D}_1(a,b)$ accumulates at $q = 0$ (infinite wall, monodromy $\mathrm{FSym}(\mathbb{Z}) \rtimes \mathbb{Z}$). Yet on $\{s = -1\}$, $\mathcal{D}_1(a,b) \cap \{s = -1\} = \emptyset$: the fibre over $\{s = -1\} \times \mathbb{C}_q$ is smooth, single-valued, and **entire**. Moreover, on the entire real rectangle $(s, q) \in [-1, 1] \times [0, 1]$, $\Phi'_{s,q}(u) > 0$ on $\mathbb{R}_{>0}$, so the real rectangle is a simply connected, singularity-free real-analytic sheet connecting the Construction A wall ($s = 1$) to the entire affine plane ($s = -1$). Any two points $(1, q_1), (1, q_2)$ on the principal domain of Construction A can be joined by a canonical bypass path $(1, q_1) \to (-1, q_1) \to (-1, q_2) \to (1, q_2)$ executing all complex $q$-motion on the branch-free slice $\{s = -1\}$.
2. **Pointwise $C^1$-closing slice $s_\star(a,b)$:**  
   Although no fixed $s$ closes the $r = 2$ corner globally (Theorem III.1(4)), for fixed $(a, b)$ the function $s \mapsto L_s(a,b) - R_s(a,b)$ can change sign as $s$ varies across $(-1, 1)$, yielding a pointwise slice $s_\star(a,b)$ at which $r \mapsto H_{s_\star, r}^{\mathrm{can}}(a,b)$ is $C^1$ at $r = 2$. At $(a, b) = (2, 3)$, $L_{-1} - R_{-1} = -13 < 0 < 5.7123\ldots = L_1 - R_1$, so by the Intermediate Value Theorem there exists $s_\star(2,3) \in (-1, 1)$ closing the corner (`[NUMERICAL]`: $s_\star(2,3) = 0.488613604844858\ldots$, with common tangent $L = R = 1.19787471281\ldots$).
3. **Bennett–Goodstein homotopy isolating the $r = 2$ corner as symmetry-breaking:**  
   For $a, b > 2$ and $\lambda \in [0, 1]$, the convex homotopy $H_{\lambda, r}(a,b) := (1-\lambda) H_r^{\mathrm{Ben}}(a,b) + \lambda H_r^{\mathrm{Good}}(a,b)$ satisfies $H_{\lambda, 1}(a,b) = a+b$, $H_{\lambda, 2}(a,b) = ab$, and $H_{\lambda, 3}(a,b) = (1-\lambda)a^{\log_{\sqrt{2}} b} + \lambda a^b$, with exact $r = 2$ corner jump
   $$
   \partial_r H_{\lambda, r}\big|_{r=2^-} - \partial_r H_{\lambda, r}\big|_{r=2^+} = \lambda\bigl(L_1(a,b) - R_1(a,b)\bigr).
   $$
   Hence the $r = 2$ corner vanishes identically if and only if $\lambda = 0$ (where $H_{0, 3}$ is commutative), demonstrating quantitatively that the $r = 2$ corner is the exact analytic measure of commutativity-breaking between Bennett's group ladder and Goodstein's iteration ladder.

*Proof.* (1) Immediate from Theorem I.4(1) and positivity of $[(1-q)+qu^{-s}]^{1/s}$ on $[-1, 1] \times (0, 1) \times \mathbb{R}_{>0}$. (2) $s \mapsto L_s(2,3) - R_s(2,3)$ is continuous on $\mathbb{R}$ (with removable singularities at $s = 0, 1$ by Theorem III.1(2)) and takes opposite signs at $s = -1$ and $s = 1$. (3) Follows immediately from real-analyticity of $H_r^{\mathrm{Ben}}$ at $r = 2$ (Theorem III.3(2)), so $\partial_r H_r^{\mathrm{Ben}}|_{2^-} = \partial_r H_r^{\mathrm{Ben}}|_{2^+}$ cancels in the jump. $\square$

---

## Open Geometric Directions (`[OPEN]`)

1. **Natural-boundary status of the Legendre circle $\mathcal{S}_\Lambda$:** `[OPEN]`  
   Theorem II.2 proves that the 2D lattice of elliptic branch points accumulates densely on the full circle $\mathcal{S}_\Lambda = (1 + \mathcal{C}_\Lambda)^{-1} \subset \widehat{\mathbb{C}}_s$, while the principal germ continues holomorphically across $\mathcal{S}_\Lambda \cap (-e_{\min}, \infty)$ on the real bijection axis. Does **every** point of $\mathcal{S}_\Lambda$ carry branch points on sheets reachable from the principal germ $\mathbf{A}_{a,b}^{\mathrm{ell}}$ (making $\mathcal{S}_\Lambda$ a genuine wall of the complete Weierstrass function $\mathbf{A}_{a,b}^{\mathrm{ell}}$ off $\mathcal{L}_1^{\mathrm{ell}}$, analogous to Theorem `thm:regular0(2)` of Paper 3 at $q = 0$), and what is the exact global monodromy group of $\mathbf{A}_{a,b}^{\mathrm{ell}}$ off $\mathcal{L}_1^{\mathrm{ell}}$?
2. **Picard–Lefschetz topology of the 2D branch divisor $\mathcal{D}_1(a,b) \subset \mathbb{C}_s \times \mathbb{C}_q$ across $s = 0$:** `[OPEN]`  
   As $s$ crosses the imaginary axis $\Re s = 0$ in $\mathbb{C}_s$, the branch points $q_k \sim \bigl(\frac{s(a+b)}{2\pi i k}\bigr)^s$ transition from accumulating at $q = 0$ ($\Re s > 0$) to accumulating at $q = \infty$ ($s = 0$, logarithmic monodromy) to vanishing completely at $s = -1$. Compute the exact monodromy representation $\pi_1\bigl((\mathbb{C}_s \times \mathbb{C}_q) \setminus \mathcal{D}_1(a,b)\bigr)$ and trace explicitly how the infinite sheets of Construction A ($s = 1$) escape to $\infty$ or coalesce onto the single sheet of $A_{-1,q}^{\mathrm{can}}$ as $s \to -1$.
3. **Global topology of the $C^1$ corner-free surface $\{L_s(a,b) = R_s(a,b)\} \subset \mathbb{R}_s \times \mathbb{R}_{>0}^2$:** `[OPEN]`  
   Determine the exact region of $(a, b) \in \mathbb{R}_{>0}^2$ admitting a $C^1$-closing slice $s_\star(a,b) \in \mathbb{R}$, and classify the higher-smoothness locus ($C^2$ curve $(s, a_2(s), b_2(s))$ extending Paper 3's computer-assisted $C^2$ point $(a_2, b_2)$ at $s = 1$, and whether any $s \neq 1$ admits a non-constant $C^3$ point at $r = 2$).
