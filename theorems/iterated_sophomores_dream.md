# Iterated and Generalized Sophomore's Dream: General-Height Series, Fractional Integrals, Exact Parity Limits, and Non-Integrability of $M_q(x,x)$

> *Companion to:* `theorems/tower_integrals.md`, `theorems/Wn_transcendence.md`, `paper4/sections/calculus.tex` (`prop:frac-sophomore`), and `theorems/DEFINITIONS.md`.
> *Verification script:* `scratch/verify_iterated_sophomore.py` (mpmath, 45–100 dps).
> *Status legend:* `[PROVED]` = complete, self-contained proof in this file; `[NUMERICAL]` = high-precision numerical verification in `scratch/verify_iterated_sophomore.py`; `[CITED]` = verified theorem from the literature (exact source cited in `tower_integrals.md` §1.1 and `Wn_transcendence.md` §0.2); `[OPEN]` = open mathematical problem.

---

## 0. Executive Summary and Verdict Table

This file establishes four major extensions of Bernoulli's sophomore's dream and resolves three open problems left open in `theorems/tower_integrals.md` — **(O1)**, **(O3)**, and **(O4)** — as well as Open Problem §5.3(3) of `theorems/Wn_transcendence.md`:

| Section & Label | Statement | Status |
|---|---|---|
| **§1 · Thm. 1.2 & Thm. 1.3** | **Closes `tower_integrals.md` (O3):** Explicit absolutely convergent $(n-1)$-fold iterated-Stirling series for $\int_0^1 (x\uparrow\uparrow n)\,dx$ for every $n \ge 2$; exact bijection with $n$-reduced rooted labeled trees $\mathcal{T}_n$ and iterated complete Bell polynomial recursion. Verified at $n = 2, 3, 4, 5$ to $>31$ digits. | `[PROVED]` / `[NUMERICAL]` |
| **§2 · Lem. 2.1, Thm. 2.2, Prop. 2.3** | **Generalizes Paper 4 `prop:frac-sophomore` to all heights $n \ge 2$:** Exact absolutely convergent $(n-1)$-fold series for the Riemann–Liouville fractional integral $I^\alpha[x\uparrow\uparrow n](b)$ and Beta-weighted integral $\frac{1}{\Gamma(\alpha)}\int_0^b (b-x)^{\alpha-1} x^r (x\uparrow\uparrow n)\,dx$ for every $n \ge 2$, $\alpha > 0$, $r > -1$, $b > 0$, with complete Bell/polygamma closed form for the Beta–log moments; exact signed/inverse-tower variants and sharp integrability threshold $r > 0$ for $x^{-x^x}$. | `[PROVED]` / `[NUMERICAL]` |
| **§3 · Thms. 3.2–3.4** | **Closes `tower_integrals.md` (O4):** Rigorous proof of $I_{2k} \downarrow I_{\mathrm{even}}$ and $I_{2k+1} \uparrow I_{\mathrm{odd}}$; exact bifurcation at $x = e^{-e}$; exact identity $I_{\mathrm{conv}} = \int_0^1 (1+w)e^{-we^w}\,dw$ with two rapidly convergent series; exact smooth 1D parametric integrals for $I_{\mathrm{even}}$, $I_{\mathrm{odd}}$, and the parity gap $\Delta_\infty = 2\int_0^\infty (1 - t^2/\sinh^2 t) e^{-A(t)}\,dt > 0$, all computed to $>30$ digits. | `[PROVED]` / `[NUMERICAL]` |
| **§4 · Thms. 4.1, 4.5 & Cor. 4.2** | **Closes `tower_integrals.md` (O1) and `Wn_transcendence.md` §5.3(3):** New **$\theta = 0$ Antiderivative Descent Theorem** for $W$-weighted integrands ($\int f W(g)\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) \implies \exists H \in F$ with $H' = f g$), proving unconditionally that $\int M_q(x, x)\,dx \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ (hence neither elementary nor in $\mathcal{K}_3 = \mathcal{E}(W_1)$) for every $q \in (0, 1)$. | `[PROVED]` |
| **§4.5 (Open)** | Whether $\int M_q(x, x)\,dx \notin \operatorname{ecl}(\mathbb{C}(x))$ (full exponential algebraic closure); whether $\Delta_\infty$ or $I_{\mathrm{conv}}$ has a closed form in classical constants. | `[OPEN]` |

**Standing notation.** Throughout §§1–3, $t_n(x) := x \uparrow\uparrow n$ denotes the right-associative power tower on $(0, \infty)$ defined by $t_1(x) := x$ and $t_{n+1}(x) := x^{t_n(x)} = e^{\ell t_n(x)}$, where $\ell := \ln x$. Put $\varepsilon_n := \frac{1 - (-1)^n}{2} \in \{0, 1\}$ ($n \bmod 2$), and recall from Lemma 2.4 of `tower_integrals.md`:
$$w_n(x) := \begin{cases} t_{n-1}(x)\,\ell & (n \ge 2 \text{ even}), \\ \bigl(t_{n-1}(x) - 1\bigr)\,\ell & (n \ge 3 \text{ odd}), \end{cases} \qquad\text{so that}\qquad t_n(x) = x^{\varepsilon_n}\,e^{w_n(x)} \quad (n \ge 2). \tag{0.1}$$
We adopt the standard combinatorial conventions $0^0 := 1$ and Stirling numbers of the second kind $S_2(m, k) := \left\{\begin{smallmatrix} m \\ k \end{smallmatrix}\right\}$ with $S_2(0, 0) = 1$, $S_2(m, 0) = 0$ ($m \ge 1$), and $S_2(m, k) = 0$ ($0 \le m < k$), so that
$$\frac{(e^z - 1)^k}{k!} = \sum_{m \ge k} S_2(m, k)\,\frac{z^m}{m!} \qquad (k \in \mathbb{Z}_{\ge 0}). \tag{0.2}$$

---

## 1. General-$n$ Closed-Form Series for $\int_0^1 (x\uparrow\uparrow n)\,dx$ (Closing (O3))

### 1.1 Uniform domination of the positive-sign tower $\bar{w}_n$

Define the nonnegative dominating functions $\bar{w}_n : (0, \infty) \to [0, \infty)$ recursively by replacing $\ell$ by $|\ell|$ at every level of (0.1):
$$\bar{w}_2(x) := x|\ell|, \qquad \bar{w}_m(x) := \begin{cases} \bigl(e^{\bar{w}_{m-1}(x)} - 1\bigr)|\ell| & (m \ge 3 \text{ odd}), \\ x|\ell|\,e^{\bar{w}_{m-1}(x)} & (m \ge 4 \text{ even}). \end{cases} \tag{1.1}$$

**Lemma 1.1 (Uniform domination on every bounded interval $(0, b]$) `[PROVED]`.** *Fix any $b > 0$. For every integer $m \ge 2$, $\bar{w}_m$ is continuous and bounded on $(0, b]$, with $\lim_{x \to 0^+} \bar{w}_m(x) = 0$. Explicitly, there exist constants $\bar{C}_m(b) > 0$ such that for all $x \in (0, b]$,*
$$0 \le \bar{w}_m(x) \le \bar{C}_m(b)\,x|\ell| \quad (m \text{ even}), \qquad 0 \le \bar{w}_m(x) \le \bar{C}_m(b)\,x\ell^2 \quad (m \text{ odd}).$$

*Proof.* Put $M_1(b) := \sup_{x \in (0, b]} x|\ell| < \infty$ and $M_2(b) := \sup_{x \in (0, b]} x\ell^2 < \infty$ (finite since $x|\ell|, x\ell^2 \to 0$ as $x \to 0^+$ and both are continuous on $(0, b]$; at $b = 1$, $M_1(1) = e^{-1}$ and $M_2(1) = 4e^{-2}$). We proceed by induction on $m \ge 2$.
- *Base $m = 2$:* $\bar{w}_2(x) = x|\ell|$, so $\bar{C}_2(b) := 1$ works.
- *Even $m \to$ odd $m + 1$:* Since $0 \le \bar{w}_m(x) \le \bar{C}_m(b)\,x|\ell| \le \bar{C}_m(b)\,M_1(b)$ and $e^y - 1 \le y e^y$ for all $y \ge 0$, we obtain
  $$0 \le \bar{w}_{m+1}(x) = \bigl(e^{\bar{w}_m(x)} - 1\bigr)|\ell| \le \bar{w}_m(x)\,e^{\bar{C}_m(b) M_1(b)} |\ell| \le \Bigl(\bar{C}_m(b)\,e^{\bar{C}_m(b) M_1(b)}\Bigr) x\ell^2,$$
  so $\bar{C}_{m+1}(b) := \bar{C}_m(b)\,e^{\bar{C}_m(b) M_1(b)}$ works, and $\bar{w}_{m+1}(x) \le \bar{C}_{m+1}(b) M_2(b)$.
- *Odd $m \to$ even $m + 1$:* Since $0 \le \bar{w}_m(x) \le \bar{C}_m(b) M_2(b)$, we obtain
  $$0 \le \bar{w}_{m+1}(x) = x|\ell|\,e^{\bar{w}_m(x)} \le e^{\bar{C}_m(b) M_2(b)}\,x|\ell|,$$
  so $\bar{C}_{m+1}(b) := e^{\bar{C}_m(b) M_2(b)}$ works.

Continuity on $(0, b]$ and $\lim_{x \to 0^+} \bar{w}_m(x) = 0$ follow immediately from the bounds. $\blacksquare$

### 1.2 The general-$n$ iterated-Stirling multi-series

For every $n \ge 2$, define the $(n-1)$-dimensional index domain
$$\mathcal{D}_n := \Bigl\{\mathbf{k} = (k_2, k_3, \dots, k_n) \in \mathbb{Z}_{\ge 0}^{n-1} \;:\; k_{j-1} \ge k_j \text{ for every odd } j \in [3, n]\Bigr\},$$
the total $x$-exponent $E_n(\mathbf{k})$, total $\ell$-exponent $P_n(\mathbf{k})$, and rational weight $C_n(\mathbf{k})$:
$$E_n(\mathbf{k}) := \varepsilon_n + \sum_{\substack{2 \le j \le n \\ j \text{ even}}} k_j, \qquad P_n(\mathbf{k}) := \sum_{j=2}^n k_j, \qquad C_n(\mathbf{k}) := \frac{\displaystyle \prod_{\substack{4 \le j \le n \\ j \text{ even}}} k_j^{k_{j-1}} \cdot \prod_{\substack{3 \le j \le n \\ j \text{ odd}}} S_2(k_{j-1}, k_j)}{\displaystyle \prod_{\substack{2 \le j \le n \\ j \text{ even}}} k_j!}, \tag{1.2}$$
with empty products equal to $1$ and $0^0 := 1$. (Note that $C_n(\mathbf{k}) = 0$ whenever $k_j = 0$ and $k_{j-1} > 0$, because $0^{k_{j-1}} = 0$ for even $j \ge 4$ and $S_2(k_{j-1}, 0) = 0$ for odd $j \ge 3$.)

**Theorem 1.2 (General-$n$ Sophomore's Dream — closes `tower_integrals.md` (O3)) `[PROVED]`.** *For every integer $n \ge 2$:*
1. *For every $x > 0$, the power tower $t_n(x) = x\uparrow\uparrow n$ has the absolutely convergent $(n-1)$-fold expansion*
   $$t_n(x) = \sum_{\mathbf{k} \in \mathcal{D}_n} C_n(\mathbf{k})\,x^{E_n(\mathbf{k})}\,\ell^{P_n(\mathbf{k})}, \qquad\text{with}\qquad \sum_{\mathbf{k} \in \mathcal{D}_n} C_n(\mathbf{k})\,x^{E_n(\mathbf{k})}\,|\ell|^{P_n(\mathbf{k})} = x^{\varepsilon_n}\,e^{\bar{w}_n(x)}. \tag{1.3}$$
2. *The definite integral $\int_0^1 (x\uparrow\uparrow n)\,dx$ is given by the **unconditionally absolutely convergent** $(n-1)$-fold rational series*
   $$\boxed{\;\int_0^1 (x\uparrow\uparrow n)\,dx = \sum_{\mathbf{k} \in \mathcal{D}_n} (-1)^{P_n(\mathbf{k})}\, C_n(\mathbf{k})\,\frac{P_n(\mathbf{k})!}{\bigl(E_n(\mathbf{k}) + 1\bigr)^{P_n(\mathbf{k}) + 1}},\;} \tag{1.4}$$
   *whose sum of absolute values equals $\int_0^1 x^{\varepsilon_n} e^{\bar{w}_n(x)}\,dx \le \frac{1}{\varepsilon_n + 1} e^{\|\bar{w}_n\|_{L^\infty(0,1]}} < \infty$.*

*Proof.* We first establish by induction on $m \ge 2$ that for every $x > 0$ and every $k_m \in \mathbb{Z}_{\ge 0}$,
$$\frac{w_m(x)^{k_m}}{k_m!} = \sum_{\substack{(k_2, \dots, k_{m-1}) \\ (k_2, \dots, k_m) \in \mathcal{D}_m}} C_m(k_2, \dots, k_m)\,x^{\sum_{2 \le j \le m,\, j \text{ even}} k_j}\,\ell^{\sum_{j=2}^m k_j}, \tag{1.5}$$
and simultaneously the positive-term identity obtained by replacing $(w_m, \ell)$ with $(\bar{w}_m, |\ell|)$:
$$\frac{\bar{w}_m(x)^{k_m}}{k_m!} = \sum_{\substack{(k_2, \dots, k_{m-1}) \\ (k_2, \dots, k_m) \in \mathcal{D}_m}} C_m(k_2, \dots, k_m)\,x^{\sum_{2 \le j \le m,\, j \text{ even}} k_j}\,|\ell|^{\sum_{j=2}^m k_j}. \tag{1.5$^+$}$$

- *Base $m = 2$:* $w_2(x) = x\ell$, $\bar{w}_2(x) = x|\ell|$, $C_2(k_2) = 1/k_2!$, so both (1.5) and (1.5$^+$) are the tautology $(x\ell)^{k_2}/k_2! = (1/k_2!) x^{k_2}\ell^{k_2}$ (and with $|\ell|$).
- *Even-to-odd step ($m \ge 3$ odd, $m - 1$ even):* By (0.1), $w_m = (e^{w_{m-1}} - 1)\ell$ and $\bar{w}_m = (e^{\bar{w}_{m-1}} - 1)|\ell|$. Applying the Stirling generating function (0.2) to $z = w_{m-1}$ (resp. $z = \bar{w}_{m-1}$):
  $$\frac{w_m^{k_m}}{k_m!} = \ell^{k_m}\,\frac{(e^{w_{m-1}} - 1)^{k_m}}{k_m!} = \ell^{k_m} \sum_{k_{m-1} \ge k_m} S_2(k_{m-1}, k_m)\,\frac{w_{m-1}^{k_{m-1}}}{k_{m-1}!},$$
  and identically for $\bar{w}_m$ with $|\ell|$. Since all terms in the $\bar{w}_m$-series are nonnegative, Tonelli's theorem justifies substituting the inductive hypothesis (1.5$^+$) for $\bar{w}_{m-1}^{k_{m-1}}/k_{m-1}!$ into the outer sum, giving (1.5$^+$) at level $m$ (note that $m$ is odd, so $x$-exponents do not change, $\ell$-exponents increase by $k_m$, and $C_m = S_2(k_{m-1}, k_m) C_{m-1}$). Since (1.5$^+$) converges to the finite quantity $\bar{w}_m(x)^{k_m}/k_m!$, the signed substitution into (1.5) is absolutely convergent and Fubini's theorem yields (1.5) at level $m$.
- *Odd-to-even step ($m \ge 4$ even, $m - 1$ odd):* By (0.1), $w_m = x\ell\,e^{w_{m-1}}$ and $\bar{w}_m = x|\ell|\,e^{\bar{w}_{m-1}}$. Expanding the exponential gives
  $$\frac{w_m^{k_m}}{k_m!} = \frac{x^{k_m} \ell^{k_m}}{k_m!}\,e^{k_m w_{m-1}} = \frac{x^{k_m} \ell^{k_m}}{k_m!} \sum_{k_{m-1} \ge 0} k_m^{k_{m-1}}\,\frac{w_{m-1}^{k_{m-1}}}{k_{m-1}!},$$
  and identically for $\bar{w}_m$ with $|\ell|$. Again all terms for $\bar{w}_m$ are nonnegative ($C_m = \frac{k_m^{k_{m-1}}}{k_m!} C_{m-1} \ge 0$, $x$-exponent increases by $k_m$, $\ell$-exponent increases by $k_m$), so Tonelli and Fubini yield (1.5$^+$) and (1.5) at level $m$.

Summing (1.5$^+$) and (1.5) at $m = n$ over $k_n \ge 0$ and multiplying by $x^{\varepsilon_n}$ yields (1.3) by Tonelli/Fubini (since $x^{\varepsilon_n} \sum_{k_n \ge 0} \bar{w}_n(x)^{k_n}/k_n! = x^{\varepsilon_n} e^{\bar{w}_n(x)} < \infty$).

For part (2), recall $\int_0^1 x^m \ell^p\,dx = (-1)^p p!/(m+1)^{p+1}$ ($m > -1$, $p \in \mathbb{Z}_{\ge 0}$; `tower_integrals.md` (2.1)). Integrating the nonnegative expansion in (1.3) over $x \in (0, 1)$ via Tonelli's theorem and Lemma 1.1 (with $b = 1$) gives
$$\sum_{\mathbf{k} \in \mathcal{D}_n} \left| (-1)^{P_n(\mathbf{k})} C_n(\mathbf{k})\,\frac{P_n(\mathbf{k})!}{(E_n(\mathbf{k}) + 1)^{P_n(\mathbf{k}) + 1}} \right| = \sum_{\mathbf{k} \in \mathcal{D}_n} C_n(\mathbf{k}) \int_0^1 x^{E_n(\mathbf{k})} |\ell|^{P_n(\mathbf{k})}\,dx = \int_0^1 x^{\varepsilon_n} e^{\bar{w}_n(x)}\,dx \le \frac{e^{\|\bar{w}_n\|_{L^\infty(0,1]}}}{\varepsilon_n + 1} < \infty.$$
Hence Fubini's theorem licenses term-by-term integration of (1.3) and arbitrary rearrangement of (1.4). $\blacksquare$

### 1.3 Combinatorial interpretation via $n$-reduced rooted labeled trees and iterated Bell polynomials

Rewrite $C_n(\mathbf{k})$ by multiplying and dividing by $\prod_{j \text{ odd}} k_j!$:
$$C_n(\mathbf{k})\,P_n(\mathbf{k})! = \binom{P_n(\mathbf{k})}{k_2, k_3, \dots, k_n} \cdot \prod_{\substack{4 \le j \le n \\ j \text{ even}}} k_j^{k_{j-1}} \cdot \prod_{\substack{3 \le j \le n \\ j \text{ odd}}} \Bigl(k_j!\,S_2(k_{j-1}, k_j)\Bigr) \;\in\; \mathbb{Z}_{\ge 0}. \tag{1.6}$$
Here $k_j^{k_{j-1}} = |\operatorname{Map}(V_{j-1}, V_j)|$ is the number of all maps from a labeled set $V_{j-1}$ of size $k_{j-1}$ to a labeled set $V_j$ of size $k_j$, while $k_j!\,S_2(k_{j-1}, k_j) = |\operatorname{Surj}(V_{j-1}, V_j)|$ is the number of **surjections** $V_{j-1} \twoheadrightarrow V_j$.

**Definition 1.2a ($n$-reduced rooted labeled trees).** Fix $n \ge 2$ and $N \ge 0$. Consider rooted labeled trees $T$ on vertex set $V(T) = \{0, 1, \dots, N\}$ with root $0$ and height $\le n - 1$ (every vertex $v \in V(T)$ has $\operatorname{depth}(v) \in \{0, 1, \dots, n - 1\}$). Assign each vertex its **height-index** $h(v) := n + 1 - \operatorname{depth}(v) \in \{2, 3, \dots, n + 1\}$ (so $h(0) = n + 1$, and vertices at depth $n - 1$ have $h(v) = 2$). Call $T$ **$n$-reduced** if **no non-root vertex $v \in \{1, \dots, N\}$ with odd height-index $h(v) \in \{3, 5, \dots\}$ is a leaf** (equivalently, every non-root vertex at an odd height-index has at least one child). Let $\mathcal{T}_n(N)$ be the set of all $n$-reduced rooted labeled trees on $\{0, 1, \dots, N\}$, and for $T \in \mathcal{T}_n(N)$ define its **even-level vertex count** (including the root when $n + 1$ is even, i.e., when $n$ is odd):
$$E(T) := \bigl|\{v \in V(T) : h(v) \text{ is even}\}\bigr|.$$

**Theorem 1.3 (Rooted-tree sum and iterated complete Bell polynomial form) `[PROVED]`.** *For every integer $n \ge 2$:*
1. *(Rooted-tree representation)* The polynomial $P_n(N; x) := \sum_{T \in \mathcal{T}_n(N)} x^{E(T)} \in \mathbb{Z}_{\ge 0}[x]$ satisfies $t_n(x) = \sum_{N \ge 0} \frac{P_n(N; x)}{N!}\,\ell^N$, and
   $$\boxed{\;\int_0^1 (x\uparrow\uparrow n)\,dx = \sum_{N=0}^\infty (-1)^N \sum_{T \in \mathcal{T}_n(N)} \frac{1}{\bigl(E(T) + 1\bigr)^{N+1}},\;} \tag{1.7}$$
   *with unconditional absolute convergence.*
2. *(Iterated complete Bell polynomial recursion)* Write $B_m(z_1, \dots, z_m)$ for the $m$-th complete exponential Bell polynomial ($B_0 = 1$, $\exp(\sum_{r \ge 1} z_r u^r/r!) = \sum_{m \ge 0} B_m(z_1, \dots, z_m) u^m/m!$). Define polynomial sequences $a_m(r; x) \in \mathbb{Z}_{\ge 0}[x]$ ($m \ge 2$, $r \ge 1$) recursively by
   $$a_2(r; x) := x\,\delta_{r, 1}, \qquad a_m(r; x) := \begin{cases} 0 & (m \ge 3 \text{ odd},\ r = 1), \\ r\,B_{r-1}\bigl(a_{m-1}(1; x), \dots, a_{m-1}(r-1; x)\bigr) & (m \ge 3 \text{ odd},\ r \ge 2), \\ x\,r\,B_{r-1}\bigl(a_{m-1}(1; x), \dots, a_{m-1}(r-1; x)\bigr) & (m \ge 4 \text{ even},\ r \ge 1). \end{cases} \tag{1.8}$$
   *Then for every $n \ge 2$ and every $N \ge 0$,*
   $$P_n(N; x) = x^{\varepsilon_n}\,B_N\bigl(a_n(1; x), \dots, a_n(N; x)\bigr). \tag{1.9}$$

*Proof.* (1) Partitioning the non-root labels $\{1, \dots, N\}$ into level sets $V_j := \{v \in \{1, \dots, N\} : h(v) = j\}$ of sizes $k_j = |V_j|$ ($2 \le j \le n$, $\sum_{j=2}^n k_j = N$) accounts for the multinomial factor $\binom{N}{k_2, \dots, k_n}$ in (1.6). Every vertex in $V_n$ (depth $1$) has parent $0$; for even $j \in [4, n]$ the parent map $V_{j-1} \to V_j$ is unrestricted ($k_j^{k_{j-1}}$ choices); for odd $j \in [3, n]$ the $n$-reduced condition states precisely that the parent map $V_{j-1} \to V_j$ is surjective ($k_j!\,S_2(k_{j-1}, k_j)$ choices). Finally, $h(0) = n + 1$ is even iff $n$ is odd ($\varepsilon_n = 1$), so $E(T) = \varepsilon_n + \sum_{2 \le j \le n,\, j \text{ even}} k_j = E_n(\mathbf{k})$. Summing (1.6) over all $\mathbf{k} \in \mathcal{D}_n$ with $P_n(\mathbf{k}) = N$ gives $\sum_{\mathbf{k} \in \mathcal{D}_n,\, P_n(\mathbf{k}) = N} C_n(\mathbf{k}) N!\, x^{E_n(\mathbf{k})} = \sum_{T \in \mathcal{T}_n(N)} x^{E(T)} = P_n(N; x)$. Substituting into Theorem 1.2(2) cancels $N!$ and gives (1.7), with absolute convergence inherited from Theorem 1.2.

(2) Replace $\ell$ by a formal variable $u$ in (0.1) (treating $x$ as a parameter): $w_2(u) = xu$, $w_m(u) = u(e^{w_{m-1}(u)} - 1)$ ($m \ge 3$ odd), $w_m(u) = x u e^{w_{m-1}(u)}$ ($m \ge 4$ even), and $t_n(u) = x^{\varepsilon_n} e^{w_n(u)}$. Writing $w_m(u) = \sum_{r \ge 1} a_m(r; x) u^r/r!$ gives $e^{w_m(u)} = \sum_{s \ge 0} B_s(a_m(1; x), \dots, a_m(s; x)) u^s/s!$. Multiplying by $u$ (shifting $u^s/s! \mapsto (s+1) u^{s+1}/(s+1)!$, dropping the $s=0$ constant term $1$ in $e^{w_{m-1}} - 1$ for odd $m$, and multiplying by $x$ for even $m \ge 4$) yields (1.8) immediately; multiplying $e^{w_n(u)}$ by $x^{\varepsilon_n}$ yields (1.9). $\blacksquare$

### 1.4 Explicit instances $n = 2, 3, 4, 5$ and 30-digit verification

Reading off Theorem 1.2 for $n = 2, 3, 4, 5$ gives:
- **$n = 2$ (Bernoulli, 1-fold):**
  $$\int_0^1 x^x\,dx = \sum_{k_2 \ge 0} \frac{(-1)^{k_2}}{(k_2 + 1)^{k_2 + 1}}.$$
- **$n = 3$ (2-fold, recovering `tower_integrals.md` Thm. 2.3):**
  $$\int_0^1 x^{x^x}\,dx = \sum_{k_3 \ge 0} \sum_{k_2 \ge k_3} (-1)^{k_2 + k_3}\,\frac{S_2(k_2, k_3)\,(k_2 + k_3)!}{k_2!\,(k_2 + 2)^{k_2 + k_3 + 1}}.$$
- **$n = 4$ (3-fold, recovering `tower_integrals.md` Prop. 2.5):**
  $$\int_0^1 x^{x^{x^x}}\,dx = \sum_{k_4 \ge 0} \sum_{k_3 \ge 0} \sum_{k_2 \ge k_3} (-1)^{k_2 + k_3 + k_4}\,\frac{k_4^{k_3}\,S_2(k_2, k_3)\,(k_2 + k_3 + k_4)!}{k_2!\,k_4!\,(k_2 + k_4 + 1)^{k_2 + k_3 + k_4 + 1}}.$$
- **$n = 5$ (4-fold, new explicit closed form):**
  $$\int_0^1 x^{x^{x^{x^x}}}\,dx = \sum_{k_5 \ge 0} \sum_{k_4 \ge k_5} \sum_{k_3 \ge 0} \sum_{k_2 \ge k_3} (-1)^{k_2 + k_3 + k_4 + k_5}\,\frac{k_4^{k_3}\,S_2(k_2, k_3)\,S_2(k_4, k_5)\,(k_2 + k_3 + k_4 + k_5)!}{k_2!\,k_4!\,(k_2 + k_4 + 2)^{k_2 + k_3 + k_4 + k_5 + 1}}. \tag{1.10}$$

Small tree-counting polynomials $P_n(N; x) = \sum_{T \in \mathcal{T}_n(N)} x^{E(T)}$ computed from (1.8)–(1.9):

| $N$ | $P_2(N; x)$ | $P_3(N; x)$ | $P_4(N; x)$ | $P_5(N; x)$ |
|---|---|---|---|---|
| $0$ | $1$ | $x$ | $1$ | $x$ |
| $1$ | $x$ | $0$ | $x$ | $0$ |
| $2$ | $x^2$ | $2x^2$ | $x^2$ | $2x^2$ |
| $3$ | $x^3$ | $3x^3$ | $6x^2 + x^3$ | $3x^3$ |
| $4$ | $x^4$ | $12x^3 + 4x^4$ | $36x^3 + x^4$ | $36x^3 + 4x^4$ |
| $5$ | $x^5$ | $60x^4 + 5x^5$ | $60x^3 + 140x^4 + x^5$ | $240x^4 + 5x^5$ |
| $6$ | $x^6$ | $120x^4 + 210x^5 + 6x^6$ | $1080x^4 + 450x^5 + x^6$ | $1200x^4 + 1050x^5 + 6x^6$ |

**Numerics `[NUMERICAL]`** (`scratch/verify_iterated_sophomore.py`, mpmath 45 dps):
1. **Exact integer identity check:** The polynomials $P_5(N; x)$ produced by the Bell recursion (1.8)–(1.9) match the explicit 4-fold sum (1.10) grouped by $(E, N)$ **identically as integer polynomials** for every $0 \le N \le 20$.
2. **Direct 4-fold summation for $n = 5$:** Summing (1.10) directly over $k_2 + k_3 + k_4 + k_5 \le 65$ ($181{,}105$ nonzero tuples) agrees with 45-dps tanh–sinh quadrature to $3.33 \times 10^{-10}$.
3. **30-digit verification via Bell-collapsed series (1.7) vs. tanh–sinh quadrature:**

| $n$ | $\int_0^1 (x\uparrow\uparrow n)\,dx$ (30 significant digits) | Truncation $N_{\max}$ | $|\text{series} - \text{quad}|$ |
|---|---|---|---|
| $2$ | $0.783430510712134407059264386527$ | $40$ | $8.76 \times 10^{-47}$ |
| $3$ | $0.573121567043619582758830285084$ | $75$ | $1.87 \times 10^{-43}$ |
| $4$ | $0.731339779891570998493721841652$ | $125$ | $5.11 \times 10^{-37}$ |
| $5$ | $0.597577634945714533825316047772$ | $200$ | $2.24 \times 10^{-32}$ |

---

## 2. Fractional Iterated Sophomore's Dream for All $n \ge 2$ and $\alpha > 0$

### 2.1 Polygamma–Bell closed form of the Beta–log moments

For $b > 0$, $\alpha > 0$, $m > -1$, and $p \in \mathbb{Z}_{\ge 0}$, define the Riemann–Liouville Beta–log moment
$$L_b(m, p; \alpha) := \frac{1}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1}\,x^m\,(\ln x)^p\,dx. \tag{2.1}$$

**Lemma 2.1 (Closed-form evaluation of $L_b(m, p; \alpha)$ via polygamma Bell polynomials) `[PROVED]`.** *For every $b > 0$, $\alpha > 0$, $m > -1$, and $p \in \mathbb{Z}_{\ge 0}$:*
1. *(Derivative form)*
   $$L_b(m, p; \alpha) = \left.\frac{\partial^p}{\partial a^p}\!\left(b^{a + \alpha}\,\frac{\Gamma(a + 1)}{\Gamma(a + 1 + \alpha)}\right)\right|_{a = m}. \tag{2.2}$$
2. *(Complete Bell polynomial / polygamma form)* Define the polygamma differences
   $$\Delta_j(m, \alpha) := \psi^{(j-1)}(m + 1) - \psi^{(j-1)}(m + 1 + \alpha) \qquad (j \ge 1), \tag{2.3}$$
   where $\psi^{(0)} = \psi = \Gamma'/\Gamma$ is the digamma function and $\psi^{(k)}$ ($k \ge 1$) is the polygamma function of order $k$. Then
   $$\boxed{\;L_b(m, p; \alpha) = b^{m + \alpha}\,\frac{\Gamma(m + 1)}{\Gamma(m + 1 + \alpha)}\, B_p\!\bigl(\ln b + \Delta_1(m, \alpha),\,\Delta_2(m, \alpha),\,\dots,\,\Delta_p(m, \alpha)\bigr).\;} \tag{2.4}$$
3. *(Signs and integer-order partial fractions)*
   - For every $j \ge 1$, $(-1)^j \Delta_j(m, \alpha) > 0$; for $b \in (0, 1]$, $(-1)^p L_b(m, p; \alpha) > 0$.
   - For every positive integer $\alpha = d \in \mathbb{Z}_{\ge 1}$ and $b = 1$,
     $$L_1(m, p; d) = \frac{(-1)^p\,p!}{(d - 1)!} \sum_{j=0}^{d-1} \frac{(-1)^j \binom{d - 1}{j}}{(m + 1 + j)^{p + 1}}, \tag{2.5}$$
     reducing to $(-1)^p p!/(m + 1)^{p+1}$ at $d = 1$.

*Proof.* (1) Substituting $x = b u$ ($u \in (0, 1)$) into the Euler Beta integral gives, for every $a > -1$,
$$\frac{1}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1} x^a\,dx = \frac{b^{a+\alpha}}{\Gamma(\alpha)} \int_0^1 (1 - u)^{\alpha - 1} u^a\,du = b^{a+\alpha}\,\frac{\Gamma(a + 1)}{\Gamma(a + 1 + \alpha)}.$$
On any compact interval $[a_0, a_1] \subset (-1, \infty)$ containing $m$, the integrand $(b-x)^{\alpha-1} x^a (\ln x)^k$ ($0 \le k \le p$) is dominated by $C\,(b-x)^{\alpha-1} (x^{a_0} + x^{a_1}) |\ln x|^k \in L^1(0, b)$, justifying $p$-fold differentiation under the integral sign with respect to $a$ and yielding (2.2).

(2) Put $f(a) := b^{a+\alpha} \frac{\Gamma(a+1)}{\Gamma(a+1+\alpha)} > 0$ and $g(a) := \ln f(a) = (a + \alpha)\ln b + \ln\Gamma(a+1) - \ln\Gamma(a+1+\alpha)$. Then $g'(a) = \ln b + \Delta_1(a, \alpha)$ and $g^{(j)}(a) = \Delta_j(a, \alpha)$ for all $j \ge 2$. Applying Faà di Bruno's formula $\frac{d^p}{da^p} e^{g(a)} = e^{g(a)} B_p(g'(a), g''(a), \dots, g^{(p)}(a))$ at $a = m$ gives (2.4).

(3) From the standard polygamma series $\psi(z) = -\gamma + \sum_{k \ge 0} \bigl(\frac{1}{k+1} - \frac{1}{k+z}\bigr)$ and $\psi^{(j-1)}(z) = (-1)^j (j-1)! \sum_{k \ge 0} (k + z)^{-j}$ ($j \ge 2$), we have
$$(-1)^j \Delta_j(m, \alpha) = (j - 1)! \sum_{k=0}^\infty \left(\frac{1}{(k + m + 1)^j} - \frac{1}{(k + m + 1 + \alpha)^j}\right) > 0 \qquad (j \ge 1).$$
For $b \in (0, 1]$, $\ln x \le 0$ on $(0, b]$, so $(-1)^p L_b(m, p; \alpha) = \frac{1}{\Gamma(\alpha)}\int_0^b (b-x)^{\alpha-1} x^m |\ln x|^p\,dx > 0$. Finally, at $\alpha = d \in \mathbb{Z}_{\ge 1}$ and $b = 1$, partial-fraction decomposition gives
$$\frac{\Gamma(a+1)}{\Gamma(a+1+d)} = \frac{1}{\prod_{j=0}^{d-1}(a + 1 + j)} = \frac{1}{(d-1)!} \sum_{j=0}^{d-1} \frac{(-1)^j \binom{d-1}{j}}{a + 1 + j};$$
differentiating $p$ times at $a = m$ produces (2.5). $\blacksquare$

*Numerical remark.* Because $\psi^{(k)}(z+1) - \psi^{(k)}(z) = (-1)^k k!/z^{k+1}$, the differences $\Delta_j(m, \alpha)$ satisfy the exact **downward** recurrence
$$\Delta_j(m, \alpha) = \Delta_j(m + 1, \alpha) + (-1)^j (j - 1)!\left(\frac{1}{(m + 1)^j} - \frac{1}{(m + 1 + \alpha)^j}\right),$$
in which both terms share the exact sign $(-1)^j$. Evaluating $\Delta_j(M_{\max}, \alpha)$ once and shifting downward from $M_{\max}$ to $0$ avoids catastrophic cancellation and computes an entire table $\{L_b(m, p; \alpha)\}_{m \le M_{\max}, p \le P_{\max}}$ in $O(P_{\max})$ polygamma calls.

### 2.2 The general-$n$ fractional, Beta-weighted, and upper-limit theorem

**Theorem 2.2 (Fractional Iterated Sophomore's Dream — all $n \ge 2$, $\alpha > 0$, $r > -1$, $b > 0$) `[PROVED]`.** *For every integer $n \ge 2$, every fractional order $\alpha > 0$, every Beta exponent $r > -1$, and every upper limit $b > 0$,*
$$\boxed{\;J_n(r, \alpha; b) := \frac{1}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1}\,x^r\,(x \uparrow\uparrow n)\,dx = \sum_{\mathbf{k} \in \mathcal{D}_n} C_n(\mathbf{k})\,L_b\!\bigl(r + E_n(\mathbf{k}),\,P_n(\mathbf{k});\,\alpha\bigr),\;} \tag{2.6}$$
*with **unconditional absolute convergence**. Equivalently, in the collapsed rooted-tree/Bell form of Theorem 1.3,*
$$J_n(r, \alpha; b) = \sum_{N=0}^\infty \frac{1}{N!} \sum_{T \in \mathcal{T}_n(N)} L_b\!\bigl(r + E(T),\,N;\,\alpha\bigr). \tag{2.7}$$
*In particular, taking $r = 0$ and $b = 1$ gives the Riemann–Liouville fractional integral of every power tower at $x = 1$:*
$$I^\alpha[x \uparrow\uparrow n](1) = \sum_{\mathbf{k} \in \mathcal{D}_n} C_n(\mathbf{k})\,\left.\frac{\partial^{P_n(\mathbf{k})}}{\partial a^{P_n(\mathbf{k})}}\!\left(\frac{\Gamma(a+1)}{\Gamma(a+1+\alpha)}\right)\right|_{a = E_n(\mathbf{k})}, \tag{2.8}$$
*which recovers Proposition `prop:frac-sophomore` of Paper 4 at $n = 2$ and Theorem 1.2 at $\alpha = 1$.*

*Proof.* By the triangle inequality, for every $\mathbf{k} \in \mathcal{D}_n$,
$$\bigl|C_n(\mathbf{k})\,L_b(r + E_n(\mathbf{k}), P_n(\mathbf{k}); \alpha)\bigr| \le \frac{C_n(\mathbf{k})}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1} x^{r + E_n(\mathbf{k})} |\ln x|^{P_n(\mathbf{k})}\,dx$$
(with equality whenever $b \in (0, 1]$). Summing these nonnegative integrals over $\mathbf{k} \in \mathcal{D}_n$ via Tonelli's theorem, Theorem 1.2(1), and Lemma 1.1 yields
$$\sum_{\mathbf{k} \in \mathcal{D}_n} \bigl|C_n(\mathbf{k})\,L_b(r + E_n(\mathbf{k}), P_n(\mathbf{k}); \alpha)\bigr| \le \frac{1}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1} x^{r + \varepsilon_n} e^{\bar{w}_n(x)}\,dx \le e^{\|\bar{w}_n\|_{L^\infty(0, b]}}\,b^{r + \varepsilon_n + \alpha}\,\frac{\Gamma(r + \varepsilon_n + 1)}{\Gamma(r + \varepsilon_n + 1 + \alpha)} < \infty,$$
since $r + \varepsilon_n > -1$ and $\alpha > 0$. Fubini's theorem therefore justifies term-by-term integration of (1.3) against $\frac{1}{\Gamma(\alpha)}(b-x)^{\alpha-1} x^r$ and arbitrary rearrangement, proving (2.6) and (2.7). $\blacksquare$

### 2.3 Signed and inverse-tower variants (and the sharp $r > 0$ threshold for $x^{-x^x}$)

**Proposition 2.3 (Fractional signed and inverse towers) `[PROVED]`.** *Fix $\alpha > 0$.*
1. *(Inverse height 2)* $I^\alpha[x^{-x}](1) = \sum_{k=0}^\infty \frac{(-1)^k}{k!} L_1(k, k; \alpha) = \sum_{k=0}^\infty \frac{1}{k!} |L_1(k, k; \alpha)|$ (all terms strictly positive, absolutely convergent).
2. *(Alternating height 3, $x^{x^{-x}}$)* $I^\alpha[x^{x^{-x}}](1) = \sum_{k \ge 0} \sum_{M \ge k} (-1)^M \frac{S_2(M, k)}{M!}\,L_1(M + 1, M + k; \alpha)$ (absolutely convergent; at $\alpha = 1$, $\int_0^1 x^{x^{-x}}\,dx = \sum_{k \ge 0}\sum_{M \ge k} (-1)^k \frac{S_2(M,k)(M+k)!}{M!(M+2)^{M+k+1}}$).
3. *(Inverse height 3, $x^{-x^x}$ — sharp Beta threshold)* Because $x^{-x^x} = x^{-1} e^{-\ell(x^x - 1)} \sim x^{-1}$ as $x \to 0^+$, the unweighted integral $I^\alpha[x^{-x^x}](1) = +\infty$ **diverges** for every $\alpha > 0$. However, for **every $r > 0$**,
   $$\frac{1}{\Gamma(\alpha)} \int_0^1 x^r (1 - x)^{\alpha - 1}\,x^{-x^x}\,dx = \sum_{k \ge 0} \sum_{M \ge k} (-1)^k \frac{S_2(M, k)}{M!}\,L_1(r + M - 1, M + k; \alpha) \tag{2.9}$$
   converges **absolutely**.
4. *(General even-signed tower)* For any height $n \ge 2$ and any sign vector $\boldsymbol{\sigma} = (\sigma_2, \sigma_4, \dots) \in \{\pm 1\}^{\lfloor n/2 \rfloor}$, define $t_1^{(\boldsymbol{\sigma})} := x$, $t_j^{(\boldsymbol{\sigma})} := x^{\sigma_j t_{j-1}^{(\boldsymbol{\sigma})}}$ ($j$ even), and $t_j^{(\boldsymbol{\sigma})} := x^{t_{j-1}^{(\boldsymbol{\sigma})}}$ ($j \ge 3$ odd). Then for every $r > -1$ and $b > 0$,
   $$\frac{1}{\Gamma(\alpha)} \int_0^b (b - x)^{\alpha - 1} x^r\,t_n^{(\boldsymbol{\sigma})}(x)\,dx = \sum_{\mathbf{k} \in \mathcal{D}_n} \Biggl(\prod_{\substack{2 \le j \le n \\ j \text{ even}}} \sigma_j^{k_j}\Biggr) C_n(\mathbf{k})\,L_b\!\bigl(r + E_n(\mathbf{k}), P_n(\mathbf{k}); \alpha\bigr), \tag{2.10}$$
   with unconditional absolute convergence.

*Proof.* (1) Expand $x^{-x} = \sum_{k \ge 0} (-1)^k x^k \ell^k / k!$, dominated by $e^{x|\ell|} \le e^{1/e}$. (2) Write $x^{x^{-x}} = x\,e^{(e^{-x\ell}-1)\ell} = x \sum_{k \ge 0} \ell^k \sum_{M \ge k} S_2(M,k)(-1)^M x^M \ell^M / M!$, dominated by $x e^{\bar{w}_3(x)}$. (3) Since $u(x) = \ell(x^x - 1)$ is bounded on $(0, 1]$ with $u(0^+) = 0$, $x^{-x^x} = x^{-1} e^{-u(x)} \ge c_0 x^{-1}$ near $0$ for some $c_0 > 0$, so $\int_0^1 (1-x)^{\alpha-1} x^{-x^x}\,dx = +\infty$. For $r > 0$, $x^r x^{-x^x} = x^{r-1} e^{-u(x)}$ with $r - 1 > -1$ and $|u| \le \bar{w}_3$ bounded, so Tonelli/Fubini yields (2.9). (4) In the proof of Theorem 1.2, replacing $w_j$ by $\sigma_j t_{j-1}^{(\boldsymbol{\sigma})}\ell$ at even $j$ multiplies $\frac{w_j^{k_j}}{k_j!}$ by $\sigma_j^{k_j}$ while leaving the positive-sign dominating tower $\bar{w}_n$ completely unchanged! Hence Lemma 1.1 and Tonelli/Fubini give (2.10) verbatim. $\blacksquare$

### 2.4 Numerical verification `[NUMERICAL]`

Verified in `scratch/verify_iterated_sophomore.py` (mpmath 45 dps; series via Theorem 2.2 / Lemma 2.1 downward polygamma recurrence vs. direct tanh–sinh quadrature). At $\alpha = \frac{1}{2}$, $(1-x)^{-1/2}$ has a square-root endpoint singularity limiting direct quadrature accuracy to $\approx 2.2 \times 10^{-25}$ (24–25 verified digits); at $\alpha = 1, \frac{3}{2}, \frac{5}{2}$, series and quadrature agree to $38$–$47$ digits.

| Integral | Value (verified digits) | $|\text{series} - \text{quad}|$ |
|---|---|---|
| $I^{1/2}[x^x](1)$ | $0.943923028439079900396698$ | $1.50 \times 10^{-25}$ |
| $I^{1/2}[x^{x^x}](1)$ | $0.809335312412972483414233$ | $2.17 \times 10^{-25}$ |
| $I^{1/2}[x^{x^{x^x}}](1)$ | $0.907515405741048876020335$ | $2.17 \times 10^{-25}$ |
| $I^{1}[x^x](1)$ | $0.783430510712134407059264386527$ | $8.76 \times 10^{-47}$ |
| $I^{1}[x^{x^x}](1)$ | $0.573121567043619582758830285084$ | $4.38 \times 10^{-46}$ |
| $I^{1}[x^{x^{x^x}}](1)$ | $0.731339779891570998493721841652$ | $1.31 \times 10^{-38}$ |
| $I^{5/2}[x^x](1)$ | $0.229362986663182698412176699935$ | $2.19 \times 10^{-47}$ |
| $I^{5/2}[x^{x^x}](1)$ | $0.111972711233857205591806736205$ | $4.38 \times 10^{-47}$ |
| $I^{5/2}[x^{x^{x^x}}](1)$ | $0.205987359451223337901826326321$ | $6.96 \times 10^{-39}$ |
| $J_3(\tfrac{1}{2}, \tfrac{3}{2}; 1)$ (Beta-weighted) | $0.258392000802475807165161807306$ | $1.05 \times 10^{-45}$ |
| $I^{1/2}[x^{x^x}](\tfrac{1}{2})$ (upper limit $b=\frac{1}{2}$) | $0.353004744152554699447398$ | $9.40 \times 10^{-26}$ |
| $I^{1/2}[x^{-x}](1)$ (inverse height 2) | $1.371760479412484818828676$ | $2.17 \times 10^{-25}$ |
| $I^{1/2}[x^{x^{-x}}](1)$ (alternating height 3) | $0.693862492477554588869012$ | $2.17 \times 10^{-25}$ |
| $\frac{1}{\Gamma(1/2)}\int_0^1 x(1-x)^{-1/2} x^{-x^x}\,dx$ | $0.998026523915737783105651$ | $2.17 \times 10^{-25}$ |

---

## 3. Exact $n \to \infty$ Parity-Limit Theorem (Closing (O4))

Put $I_n := \int_0^1 (x\uparrow\uparrow n)\,dx = \int_0^1 t_n(x)\,dx$.

### 3.1 Pointwise alternating monotonicity and Monotone Convergence

**Lemma 3.1 (Pointwise alternating sandwich and monotone limits) `[PROVED]`.** *For every $x \in (0, 1)$ and every integer $k \ge 1$,*
$$0 < t_1(x) < t_3(x) < \cdots < t_{2k-1}(x) < t_{2k+1}(x) < t_{2k+2}(x) < t_{2k}(x) < \cdots < t_4(x) < t_2(x) < 1, \tag{3.1}$$
*while $t_n(1) = 1$ for all $n \ge 1$. Consequently, the pointwise limits*
$$L_{\mathrm{odd}}(x) := \lim_{k \to \infty} t_{2k+1}(x), \qquad L_{\mathrm{even}}(x) := \lim_{k \to \infty} t_{2k}(x)$$
*exist on $(0, 1]$, satisfy $0 < x \le L_{\mathrm{odd}}(x) \le L_{\mathrm{even}}(x) \le 1$ and $x^{L_{\mathrm{odd}}(x)} = L_{\mathrm{even}}(x)$, $x^{L_{\mathrm{even}}(x)} = L_{\mathrm{odd}}(x)$, and*
$$I_{2k} \;\downarrow\; I_{\mathrm{even}} := \int_0^1 L_{\mathrm{even}}(x)\,dx, \qquad I_{2k+1} \;\uparrow\; I_{\mathrm{odd}} := \int_0^1 L_{\mathrm{odd}}(x)\,dx \qquad (k \to \infty). \tag{3.2}$$

*Proof.* Fix $x \in (0, 1)$ and define $f_x(y) := x^y = e^{y \ln x}$ on $[0, 1]$. Since $\ln x < 0$, $f_x$ is strictly decreasing on $[0, 1]$, so its second iterate $g_x := f_x \circ f_x$ is strictly increasing on $[0, 1]$. We have $0 < x < 1 \implies \ln x < x \ln x < 0 \implies x < x^x < 1$, i.e., $t_1 < t_2 < 1$. Applying strictly decreasing $f_x$ gives $f_x(1) < f_x(t_2) < f_x(t_1)$, i.e., $t_1 < t_3 < t_2$. Applying strictly increasing $g_x^{k-1}$ to $t_1 < t_3 < t_2$ yields $t_{2k-1} < t_{2k+1} < t_{2k}$, and applying strictly decreasing $f_x$ to that chain yields $t_{2k+1} < t_{2k+2} < t_{2k}$. Combining these for all $k \ge 1$ proves (3.1). Pointwise existence of $L_{\mathrm{odd}}, L_{\mathrm{even}}$, the coupling $f_x(L_{\mathrm{odd}}) = L_{\mathrm{even}}$ and $f_x(L_{\mathrm{even}}) = L_{\mathrm{odd}}$, and the strict monotone convergence (3.2) (by the Monotone Convergence Theorem, or Dominated Convergence since $0 \le t_n \le 1$) follow immediately. $\blacksquare$

### 3.2 Exact bifurcation at $x = e^{-e}$ and explicit $2$-cycle parametrization

**Theorem 3.2 (Exact identification of $L_{\mathrm{odd}}$ and $L_{\mathrm{even}}$) `[PROVED]`.**
1. *On $[e^{-e}, 1]$, the tower converges unconditionally:*
   $$L_{\mathrm{odd}}(x) = L_{\mathrm{even}}(x) = y_*(x) := \frac{W(-\ln x)}{-\ln x} \qquad \bigl(x \in [e^{-e}, 1),\quad y_*(1) := 1\bigr), \tag{3.3}$$
   *where $W$ is the principal Lambert $W$ branch.*
2. *Define on $(1, \infty)$ the smooth functions*
   $$u(r) := r^{-r/(r-1)}, \qquad v(r) := r^{-1/(r-1)}, \qquad a(r) := \frac{\ln r}{r - 1}\,r^{r/(r-1)}, \qquad x(r) := e^{-a(r)}. \tag{3.4}$$
   *Then $a'(r) > 0$ and $x'(r) < 0$ strictly for all $r \in (1, \infty)$, with $a(1^+) = e$, $a(+\infty) = +\infty$, $x(1^+) = e^{-e}$, and $x(+\infty) = 0$. Thus $x : (1, \infty) \xrightarrow{\sim} (0, e^{-e})$ is a strictly decreasing real-analytic bijection, and for every $x = x(r) \in (0, e^{-e})$,*
   $$L_{\mathrm{odd}}\bigl(x(r)\bigr) = u(r) < y_*\bigl(x(r)\bigr) < v(r) = L_{\mathrm{even}}\bigl(x(r)\bigr). \tag{3.5}$$

*Proof.* Fix $x \in (0, 1)$ and set $a := -\ln x > 0$, so $f_x(y) = e^{-ay}$.
- *Unique fixed point of $f_x$:* $y = e^{-ay} \iff ay e^{ay} = a \iff ay = W(a)$, so $y_* = W(a)/a \in (0, 1)$ is the unique fixed point of $f_x$ on $(0, \infty)$.
- *Complete classification of $2$-cycles:* Suppose $0 < u < v < 1$ solve $e^{-au} = v$ and $e^{-av} = u$. Taking logarithms gives $-au = \ln v$ and $-av = \ln u$; dividing yields $v/u = \ln u / \ln v$, i.e., $v\ln v = u\ln u$. Writing $r := v/u \in (1, \infty)$ so $v = r u$ gives $ru(\ln r + \ln u) = u\ln u \implies \ln u = -\frac{r\ln r}{r-1}$, whence $u = u(r)$, $v = r u(r) = v(r)$, and $a = -\frac{\ln v}{u} = \frac{\ln r}{r-1}\,r^{r/(r-1)} = a(r)$. Conversely, for every $r \in (1, \infty)$, direct substitution shows $u(r) < v(r)$, $e^{-a(r) u(r)} = v(r)$, and $e^{-a(r) v(r)} = u(r)$. Thus the $2$-cycles of $f_x$ are in exact bijection with the roots $r \in (1, \infty)$ of $a(r) = -\ln x$.
- *Strict monotonicity of $a(r)$:* Differentiating $\ln a(r) = \ln(\ln r) - \ln(r - 1) + \frac{r\ln r}{r - 1}$ on $(1, \infty)$ gives
  $$\frac{a'(r)}{a(r)} = \frac{1}{r\ln r} - \frac{1}{r-1} + \frac{r - 1 - \ln r}{(r-1)^2} = \frac{1}{r\ln r} - \frac{\ln r}{(r-1)^2} = \frac{(r-1)^2 - r(\ln r)^2}{r(\ln r)(r-1)^2}. \tag{3.6}$$
  Substituting $r = e^{2t}$ ($t > 0$) gives $r - 1 = 2 e^t \sinh t$ and $\ln r = 2t$, so
  $$(r - 1)^2 - r(\ln r)^2 = 4 e^{2t}\bigl(\sinh^2 t - t^2\bigr) > 0 \qquad \forall t > 0,$$
  because $\sinh t = \sum_{m \ge 0} t^{2m+1}/(2m+1)! > t$. Therefore $a'(r) > 0$ and $x'(r) = -a'(r) x(r) < 0$ for all $r > 1$. As $r \to 1^+$, $\frac{\ln r}{r-1} \to 1$ and $\frac{r\ln r}{r-1} \to 1$, so $a(1^+) = e$ and $x(1^+) = e^{-e}$; as $r \to +\infty$, $a(r) = \frac{r\ln r}{r-1}\,r^{1/(r-1)} \sim \ln r \to +\infty$, so $x(+\infty) = 0$.
- *Identification of $(L_{\mathrm{odd}}, L_{\mathrm{even}})$:*
  - If $x \in [e^{-e}, 1)$, then $a = -\ln x \le e < a(r)$ for all $r > 1$, so $f_x$ has **no** $2$-cycle; since $(L_{\mathrm{odd}}(x), L_{\mathrm{even}}(x))$ satisfies $f_x(L_{\mathrm{odd}}) = L_{\mathrm{even}}$, $f_x(L_{\mathrm{even}}) = L_{\mathrm{odd}}$ with $L_{\mathrm{odd}} \le L_{\mathrm{even}}$, we must have $L_{\mathrm{odd}}(x) = L_{\mathrm{even}}(x) = y_*(x)$.
  - If $x \in (0, e^{-e})$, then $a = -\ln x > e$, so there is a **unique** $r \in (1, \infty)$ with $x = x(r)$, and $g_x = f_x \circ f_x$ has **exactly three** fixed points in $(0, 1)$: $u(r) < y_*(x) < v(r)$ (strict order since strictly decreasing $f_x$ fixes $y_*$ and swaps $u \leftrightarrow v$). Since $0 < v(r) < 1$ and $0 < x < 1$, we have $t_1(x) = x = x^1 < x^{v(r)} = u(r)$. Applying strictly increasing $g_x^k$ yields $t_{2k+1}(x) < g_x^k(u(r)) = u(r)$ for every $k \ge 0$, hence $L_{\mathrm{odd}}(x) \le u(r) < y_*(x)$. Because $L_{\mathrm{odd}}(x)$ is a fixed point of $g_x$ in $(0, 1)$, this forces $L_{\mathrm{odd}}(x) = u(r)$ and $L_{\mathrm{even}}(x) = f_x(u(r)) = v(r)$. $\blacksquare$

### 3.3 Exact integral and rapidly convergent series for $I_{\mathrm{conv}}$

**Theorem 3.3 (Convergent-regime integral $I_{\mathrm{conv}}$) `[PROVED]`.** *Put $I_{\mathrm{conv}} := \int_{e^{-e}}^1 \frac{W(-\ln x)}{-\ln x}\,dx$. Then:*
1. *(Exact simplified integral)*
   $$\boxed{\;I_{\mathrm{conv}} = \int_0^1 (1 + w)\,e^{-w e^w}\,dw.\;} \tag{3.7}$$
2. *(Super-exponentially convergent $n$-series)*
   $$I_{\mathrm{conv}} = \frac{3}{2} + \sum_{n=1}^\infty \left[\frac{1}{n^{n+2}} + e^n\!\left(\frac{(-1)^n}{n\cdot n!} - \frac{1}{n^{n+2}} \sum_{j=0}^n \frac{(-n)^j}{j!}\right)\right], \tag{3.8}$$
   *with $n$-th term asymptotic to $\frac{(-1)^n}{\sqrt{2\pi}\,n^{3/2}} \bigl(\frac{e^2}{n}\bigr)^n$ as $n \to \infty$ (yielding $>40$ digits from $50$ terms).*
3. *(Purely rational entire-Taylor series)*
   $$I_{\mathrm{conv}} = \sum_{m=0}^\infty \frac{2m + 3}{(m + 2)!}\,c_m, \qquad c_m := \sum_{n=0}^m (-1)^n \binom{m}{n} n^{m-n} \quad (0^0 := 1), \tag{3.9}$$
   *converging absolutely.*

*Proof.* (1) Substitute $w := W(-\ln x) \in [0, 1]$ on $[e^{-e}, 1]$. Then $-\ln x = w e^w$, $x = e^{-w e^w}$, $dx = -(1+w) e^w e^{-w e^w}\,dw$, and $W(-\ln x)/(-\ln x) = w/(w e^w) = e^{-w}$. The factors $e^{-w}$ and $e^w$ cancel, giving $\frac{W(-\ln x)}{-\ln x}\,dx = -(1+w)e^{-w e^w}\,dw$; reversing limits ($x = e^{-e} \leftrightarrow w = 1$, $x = 1 \leftrightarrow w = 0$) gives (3.7).

(2) Expand $e^{-w e^w} = \sum_{n=0}^\infty \frac{(-1)^n}{n!} w^n e^{nw}$ (uniformly convergent on $[0, 1]$ since $|w e^w| \le e$) and integrate term by term: $I_{\mathrm{conv}} = \sum_{n=0}^\infty \frac{(-1)^n}{n!} J_n$ with $J_n := \int_0^1 (1 + w) w^n e^{nw}\,dw$. For $n = 0$, $J_0 = \int_0^1 (1 + w)\,dw = \frac{3}{2}$. For $n \ge 1$, notice $\frac{d}{dw}(w^{n+1} e^{nw}) = n(1 + w)w^n e^{nw} + w^n e^{nw}$, so
$$J_n = \frac{e^n}{n} - \frac{1}{n} \int_0^1 w^n e^{nw}\,dw.$$
Repeated integration by parts gives $\int_0^1 w^n e^{nw}\,dw = \frac{(-1)^n n!}{n^{n+1}}\bigl(e^n \sum_{j=0}^n \frac{(-n)^j}{j!} - 1\bigr)$. Substituting into $\frac{(-1)^n}{n!} J_n$ cancels $n!$ and $(-1)^{2n} = 1$, yielding (3.8). For the decay rate, $J_n \sim e^n/n$ (Laplace's method at $w = 1$, where $\frac{d}{dw}(w + \ln w)\big|_{w=1} = 2$), and Stirling's formula gives $|J_n|/n! \sim (2\pi)^{-1/2} n^{-3/2} (e^2/n)^n$.

(3) Since $e^{-w e^w}$ is entire, its Maclaurin series $e^{-w e^w} = \sum_{m=0}^\infty c_m w^m/m!$ converges uniformly on $[0, 1]$ (with $|c_m|/m! \le R^{-m} \exp(R e^R)$ for every $R > 1$ by Cauchy's estimate). Expanding $e^{-w e^w} = \sum_{n \ge 0} \frac{(-1)^n}{n!} w^n \sum_{k \ge 0} \frac{n^k w^k}{k!}$ and setting $m = n + k$ gives $c_m = \sum_{n=0}^m (-1)^n \binom{m}{n} n^{m-n}$. Integrating term by term using $\frac{1}{m!}\int_0^1 (1+w)w^m\,dw = \frac{1}{m!}\bigl(\frac{1}{m+1} + \frac{1}{m+2}\bigr) = \frac{2m+3}{(m+2)!}$ yields (3.9). $\blacksquare$

### 3.4 Exact 1D parametric integrals for $I_{\mathrm{even}}$, $I_{\mathrm{odd}}$, and the parity gap $\Delta_\infty$

Splitting $[0, 1] = [0, e^{-e}] \cup [e^{-e}, 1]$ writes
$$I_{\mathrm{even}} = I_{\mathrm{conv}} + I_{\mathrm{even}}^{(0)}, \qquad I_{\mathrm{odd}} = I_{\mathrm{conv}} + I_{\mathrm{odd}}^{(0)}, \qquad \Delta_\infty := I_{\mathrm{even}} - I_{\mathrm{odd}} = I_{\mathrm{even}}^{(0)} - I_{\mathrm{odd}}^{(0)} > 0,$$
where $I_{\mathrm{even}}^{(0)} := \int_0^{e^{-e}} L_{\mathrm{even}}(x)\,dx$ and $I_{\mathrm{odd}}^{(0)} := \int_0^{e^{-e}} L_{\mathrm{odd}}(x)\,dx$.

**Theorem 3.4 (Exact 1D parametric integrals on the $2$-cycle interval) `[PROVED]`.** *Set $A(t) := a(e^{2t}) = \frac{t}{\sinh t}\,e^{t\coth t}$ for $t \in (0, \infty)$ (with $A(0) = e$ and $A(t) \sim 2t$ as $t \to \infty$). Then:*
$$I_{\mathrm{even}}^{(0)} = \int_1^\infty \frac{(r - 1)^2 - r(\ln r)^2}{(r - 1)^3}\,e^{-a(r)}\,dr = \int_0^\infty e^{t}\,\frac{\sinh^2 t - t^2}{\sinh^3 t}\,e^{-A(t)}\,dt, \tag{3.10}$$
$$I_{\mathrm{odd}}^{(0)} = \int_1^\infty \frac{(r - 1)^2 - r(\ln r)^2}{r(r - 1)^3}\,e^{-a(r)}\,dr = \int_0^\infty e^{-t}\,\frac{\sinh^2 t - t^2}{\sinh^3 t}\,e^{-A(t)}\,dt, \tag{3.11}$$
$$\boxed{\;\Delta_\infty = I_{\mathrm{even}} - I_{\mathrm{odd}} = \int_1^\infty \frac{(r - 1)^2 - r(\ln r)^2}{r(r - 1)^2}\,e^{-a(r)}\,dr = 2 \int_0^\infty \left(1 - \frac{t^2}{\sinh^2 t}\right) e^{-A(t)}\,dt > 0.\;} \tag{3.12}$$

*Proof.* By Theorem 3.2, substituting $x = x(r) = e^{-a(r)}$ ($r \in (1, \infty)$) gives $dx = -a'(r) e^{-a(r)}\,dr$. From (3.4) and (3.6), $\ln r$ cancels in $a'(r)$:
$$a'(r) = a(r)\,\frac{(r - 1)^2 - r(\ln r)^2}{r(\ln r)(r - 1)^2} = \frac{(r - 1)^2 - r(\ln r)^2}{(r - 1)^3}\,r^{1/(r-1)} = \frac{(r - 1)^2 - r(\ln r)^2}{(r - 1)^3}\,\frac{1}{v(r)}.$$
Thus $v(r)\,a'(r) = \frac{(r-1)^2 - r(\ln r)^2}{(r-1)^3}$, $u(r)\,a'(r) = \frac{1}{r} v(r) a'(r)$, and $(v(r) - u(r)) a'(r) = \frac{r-1}{r} v(r) a'(r)$, establishing the $r$-integrals in (3.10)–(3.12). Now set $r = e^{2t}$ ($t \in (0, \infty)$, $dr = 2 e^{2t}\,dt$). Using $r - 1 = 2 e^t \sinh t$, $\ln r = 2t$, and
$$\frac{r\ln r}{r - 1} - t = \frac{2t e^{2t}}{e^{2t} - 1} - t = t\coth t \implies a(e^{2t}) = \frac{2t}{2 e^t \sinh t}\,e^{t + t\coth t} = \frac{t}{\sinh t}\,e^{t\coth t} = A(t),$$
we obtain
$$\frac{(r - 1)^2 - r(\ln r)^2}{(r - 1)^3}\,dr = \frac{4 e^{2t}(\sinh^2 t - t^2)}{8 e^{3t}\sinh^3 t}\cdot 2 e^{2t}\,dt = e^t\,\frac{\sinh^2 t - t^2}{\sinh^3 t}\,dt,$$
while dividing by $r = e^{2t}$ turns $e^t$ into $e^{-t}$, and subtracting gives $(e^t - e^{-t}) \frac{\sinh^2 t - t^2}{\sinh^3 t} = 2\bigl(1 - \frac{t^2}{\sinh^2 t}\bigr)$. Note that as $t \to 0^+$, $\frac{\sinh^2 t - t^2}{\sinh^3 t} = \frac{1}{3} t + O(t^3)$ (smooth at $0$), and as $t \to +\infty$, $A(t) = \frac{2t}{1 - e^{-2t}} \exp\!\bigl(\frac{2t e^{-2t}}{1 - e^{-2t}}\bigr) \sim 2t$, so all three integrands decay exponentially at $+\infty$ ($O(e^{-2t})$, $O(e^{-4t})$, $O(e^{-2t})$). Strict positivity $\Delta_\infty > 0$ follows from $\sinh t > t$ on $(0, \infty)$. $\blacksquare$

### 3.5 High-precision constants and convergence table `[NUMERICAL]`

All constants below were computed to 45 dps in `scratch/verify_iterated_sophomore.py` and verified across independent representations ($|I_{\mathrm{conv}}^{(w)} - I_{\mathrm{conv}}^{(x)}| = 0$, $n$-series error $3.99 \times 10^{-47}$, $m$-series error $3.08 \times 10^{-45}$, $t$-integral vs. $r$-integral error $\le 1.11 \times 10^{-31}$, direct $\Delta_\infty$ vs. $I_{\mathrm{even}}^{(0)} - I_{\mathrm{odd}}^{(0)}$ error $8.16 \times 10^{-40}$):

| Constant | 32-digit value |
|---|---|
| $e^{-e}$ (bifurcation threshold) | $0.065988035845312537076790187596846$ |
| $I_{\mathrm{conv}} = \int_{e^{-e}}^1 \frac{W(-\ln x)}{-\ln x}\,dx$ | $0.62544581058878807147051100876178$ |
| $I_{\mathrm{even}}^{(0)} = \int_0^{e^{-e}} L_{\mathrm{even}}(x)\,dx$ | $0.05126846318302472370693997711052$ |
| $I_{\mathrm{odd}}^{(0)} = \int_0^{e^{-e}} L_{\mathrm{odd}}(x)\,dx$ | $0.00586356021320012392198785743596$ |
| **$I_{\mathrm{even}} = \lim_{k\to\infty} I_{2k}$** | **$0.67671427377181279517745098587230$** |
| **$I_{\mathrm{odd}} = \lim_{k\to\infty} I_{2k+1}$** | **$0.63130937080198819539249886619774$** |
| **$\Delta_\infty = I_{\mathrm{even}} - I_{\mathrm{odd}}$** | **$0.04540490296982459978495211967456$** |

Direct quadrature of $I_n = \int_0^1 (x\uparrow\uparrow n)\,dx$ (split at $e^{-e}$, 18 dps) confirms monotone convergence $I_{2k} \downarrow I_{\mathrm{even}}$ and $I_{2k+1} \uparrow I_{\mathrm{odd}}$:

| $2k$ | $I_{2k}$ | $I_{2k} - I_{\mathrm{even}}$ | $2k + 1$ | $I_{2k+1}$ | $I_{2k+1} - I_{\mathrm{odd}}$ |
|---|---|---|---|---|---|
| $2$ | $0.7834305107121344$ | $+1.0672 \times 10^{-1}$ | $3$ | $0.5731215670436196$ | $-5.8188 \times 10^{-2}$ |
| $4$ | $0.7313397798915710$ | $+5.4626 \times 10^{-2}$ | $5$ | $0.5975776349457145$ | $-3.3732 \times 10^{-2}$ |
| $6$ | $0.7106589413983667$ | $+3.3945 \times 10^{-2}$ | $7$ | $0.6088236674897090$ | $-2.2486 \times 10^{-2}$ |
| $10$ | $0.6941860893836225$ | $+1.7472 \times 10^{-2}$ | $11$ | $0.6187864418352215$ | $-1.2523 \times 10^{-2}$ |
| $20$ | $0.6833270197086150$ | $+6.6128 \times 10^{-3}$ | $21$ | $0.6261384249938184$ | $-5.1710 \times 10^{-3}$ |
| $50$ | $0.6784437826689167$ | $+1.7295 \times 10^{-3}$ | $51$ | $0.6298364519004949$ | $-1.4729 \times 10^{-3}$ |
| $200$ | $0.6769323569340701$ | $+2.1808 \times 10^{-4}$ | $201$ | $0.6311081251297248$ | $-2.0125 \times 10^{-4}$ |
| $1000$ | $0.6767336839457511$ | $+1.9410 \times 10^{-5}$ | $1001$ | $0.6312906310427812$ | $-1.8740 \times 10^{-5}$ |

---

## 4. Non-Integrability of $M_q(x, x)$ in $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ (Closing (O1))

Throughout §4 we work in the differential field $\mathcal{M}$ of meromorphic germs on a connected domain meeting $(0, \infty)$ (constant field $\mathbb{C}$), with the classes $\mathcal{E}(W_S)$ ($S \subseteq \mathbb{Z}_{\ge 1}$) defined exactly as in `Wn_transcendence.md` §0.1.

### 4.1 The $\theta = 0$ Antiderivative Descent Theorem for $W$-weighted integrands

In `tower_integrals.md` §1.5, the obstacle to proving $\int M_q(x, x)\,dx \notin \mathcal{E}$ via partial fractions in $F[\theta]$ was that monic irreducibles $R \in F[\theta]$ can satisfy $R \mid R'$. We bypass partial fractions altogether by expanding the Liouville identity in the formal Laurent series field **$F((\theta))$ at the fixed point $\theta = 0$** of the derivation $D(\theta) = \frac{c\theta}{1+\theta}$.

**Theorem 4.1 ($\theta = 0$ Antiderivative Descent for $W$-weighted integrands) `[PROVED]`.** *Let $F \subseteq \mathcal{M}$ be any differential field with constant field $\mathbb{C}$, let $g \in F^\times$ be nonconstant with $c := g'/g \in F^\times$, and let $\theta \in \mathcal{M}$ satisfy $\theta' = \frac{c\theta}{1+\theta}$ (a $W_1$-step with datum $g$) with $\theta$ **transcendental** over $F$. Let $f \in F$. If $f\,\theta$ admits a Liouville representation in $F(\theta)$:*
$$f\,\theta = v' + \sum_{j=1}^r c_j\,\frac{u_j'}{u_j} \qquad \bigl(v \in F(\theta),\ u_1, \dots, u_r \in F(\theta)^\times,\ c_1, \dots, c_r \in \mathbb{C}\bigr), \tag{4.1}$$
*then there exists $H \in F$ such that*
$$\boxed{\;H' = f\,g\;}$$
*(in particular, $f\,g$ already has a rational antiderivative inside the base field $F$).*

*Proof.* Because $\theta$ is transcendental over $F$, $F(\theta)$ embeds into the formal Laurent series field $F((\theta))$. The derivation $D = '$ on $F(\theta)$ maps $\theta^k$ into $\theta^k F[[\theta]]$ for every $k \ge 0$ via
$$D(\theta) = \frac{c\theta}{1+\theta} = c\theta \sum_{s=0}^\infty (-1)^s \theta^s \;\in\; \theta F[[\theta]],$$
so $D$ extends uniquely to a $\theta$-adically continuous derivation on $F((\theta))$ given on any $v = \sum_{k \ge -N} b_k \theta^k$ ($b_k \in F$, $N \ge 0$) by
$$D(v) = \sum_{k \ge -N} \left(b_k' \theta^k + k c b_k \sum_{s=0}^\infty (-1)^s \theta^{k+s}\right) = \sum_{m \ge -N} \left(b_m' + m c b_m + c \sum_{k=-N}^{m-1} (-1)^{m-k} k\,b_k\right) \theta^m. \tag{4.2}$$

*Step 1: Expansion of the logarithmic derivatives at $\theta = 0$.* Every $u_j \in F(\theta)^\times \subset F((\theta))^\times$ factors uniquely as
$$u_j = \theta^{m_j}\,\beta_{j,0}\,\bigl(1 + \rho_j \theta + O(\theta^2)\bigr) \qquad \bigl(m_j \in \mathbb{Z},\ \beta_{j,0} \in F^\times,\ \rho_j \in F\bigr).$$
Using $D(\theta)/\theta = c/(1+\theta) = c - c\theta + O(\theta^2)$ and $D(1 + \rho_j\theta + O(\theta^2)) = (\rho_j' + c\rho_j)\theta + O(\theta^2)$ (note $D(\rho_{j,k}\theta^k) = O(\theta^k)$ for $k \ge 2$), we obtain
$$\frac{D(u_j)}{u_j} = m_j \frac{D(\theta)}{\theta} + \frac{\beta_{j,0}'}{\beta_{j,0}} + \frac{D(1 + \rho_j\theta + O(\theta^2))}{1 + \rho_j\theta + O(\theta^2)} = \left(m_j c + \frac{\beta_{j,0}'}{\beta_{j,0}}\right) + \bigl(\rho_j' + c\rho_j - m_j c\bigr)\theta + O(\theta^2). \tag{4.3}$$
In particular, $\sum_{j=1}^r c_j u_j'/u_j \in F[[\theta]]$ has **no negative powers of $\theta$**, and since $m_j' = 0$ its $\theta^1$-coefficient is
$$[\theta^1]\!\left(\sum_{j=1}^r c_j \frac{u_j'}{u_j}\right) = \sum_{j=1}^r c_j \Bigl((\rho_j - m_j)' + c(\rho_j - m_j)\Bigr). \tag{4.4}$$

*Step 2: Polar coefficients of $v$ lie in $g^{|k|}\mathbb{C}[g]$.* Write $v = \sum_{k \ge -N} b_k \theta^k \in F((\theta))$ with $N \ge 0$. Comparing negative powers $\theta^m$ ($-N \le m \le -1$) in (4.1) gives $[\theta^m](D(v)) = 0$ for all $-N \le m \le -1$ (as neither $f\theta$ nor $\sum c_j u_j'/u_j$ has negative powers of $\theta$). We prove by induction on $m = -N, -N+1, \dots, -1$ that
$$b_m \in g^{|m|}\,\mathbb{C}[g] \qquad (-N \le m \le -1). \tag{4.5}$$
(If $N = 0$, this is vacuous.)
- *Base $m = -N$:* By (4.2), $b_{-N}' - N c b_{-N} = 0$. Since $c = g'/g$, we have $(g^{-N} b_{-N})' = g^{-N}(b_{-N}' - N c b_{-N}) = 0$. Because the constant field of $F$ is $\mathbb{C}$, $g^{-N} b_{-N} = \gamma_{-N} \in \mathbb{C}$, so $b_{-N} = \gamma_{-N} g^N \in g^N \mathbb{C}[g]$.
- *Inductive step ($-N < m \le -1$):* Assume $b_k \in g^{|k|} \mathbb{C}[g]$ for every $-N \le k \le m - 1$. Since $k \le m - 1$ implies $|k| \ge |m| + 1$, every ratio $b_k / g^{|m|+1}$ lies in $\mathbb{C}[g]$. By (4.2), $[\theta^m](D(v)) = 0$ reads
  $$b_m' + m c b_m = -c \sum_{k=-N}^{m-1} (-1)^{m-k} k\,b_k.$$
  Multiplying by $g^m = g^{-|m|}$ and using $c = g'/g$ yields
  $$(g^m b_m)' = -g' \sum_{k=-N}^{m-1} (-1)^{m-k} k\,\frac{b_k}{g^{|m|+1}} = -g'\,P_m(g)$$
  for a polynomial $P_m(T) \in \mathbb{C}[T]$. Choosing a formal antiderivative $\widetilde{P}_m(T) \in \mathbb{C}[T]$ ($\widetilde{P}_m' = P_m$), we get $(g^m b_m + \widetilde{P}_m(g))' = 0$, so $g^m b_m = -\widetilde{P}_m(g) + \gamma_m \in \mathbb{C}[g]$ for some $\gamma_m \in \mathbb{C}$. Hence $b_m = g^{|m|}(-\widetilde{P}_m(g) + \gamma_m) \in g^{|m|}\mathbb{C}[g]$, completing the induction.

*Step 3: Extracting $H' = f g$ from the $\theta^1$-coefficient.* Compare $[\theta^1]$ on both sides of (4.1) using (4.2) and (4.4). Crucially, the $k = 0$ term in (4.2) carries the factor $k = 0$, so $b_0$ **drops out completely**:
$$f = (b_1' + c b_1) + c \sum_{k=-N}^{-1} (-1)^{1-k} k\,b_k + \sum_{j=1}^r c_j \Bigl((\rho_j - m_j)' + c(\rho_j - m_j)\Bigr).$$
Put $A := b_1 + \sum_{j=1}^r c_j (\rho_j - m_j) \in F$. Then
$$A' + c A + c \sum_{k=-N}^{-1} (-1)^{1-k} k\,b_k = f.$$
Multiply both sides by $g$ (using $g c = g'$):
$$(g A)' + g' \sum_{k=-N}^{-1} (-1)^{1-k} k\,b_k = f\,g.$$
By (4.5), every $b_k$ ($-N \le k \le -1$) lies in $g\mathbb{C}[g] \subset \mathbb{C}[g]$, so $Q(g) := \sum_{k=-N}^{-1} (-1)^{1-k} k\,b_k$ is a polynomial in $g$ over $\mathbb{C}$. Choosing a formal antiderivative $\widetilde{Q}(T) \in \mathbb{C}[T]$ ($\widetilde{Q}' = Q$), we have $g' Q(g) = (\widetilde{Q}(g))'$, and therefore
$$H := g A + \widetilde{Q}(g) \in F \qquad\text{satisfies}\qquad H' = (g A)' + g' Q(g) = f\,g. \qquad \blacksquare$$

**Corollary 4.2 (Necessary condition in $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ and immediate applications) `[PROVED]`.** *Let $T \subseteq \mathbb{Z}_{\ge 1}$, let $F \subseteq \mathcal{M}$ be a $W_T$-elementary field over $\mathbb{C}(x)$, let $g \in F^\times$ be nonconstant such that $\theta := W(g) \notin \overline{F}$, and let $f \in F$. Then*
$$\int f\,W(g)\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) \;\Longrightarrow\; \exists H \in F \text{ with } H' = f\,g.$$
*In particular, none of $\int W(1/x)\,dx$, $\int W(e^{x^2})\,dx$, $\int W(x^x)\,dx$, $\int W(e^x/x)\,dx$, or $\int W(1/\ln x)\,dx$ lies in $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ — contrasting with $\int W(x)\,dx = x(W(x)-1+W(x)^{-1})$, $\int W(e^x)\,dx = \frac{1}{2}W(e^x)^2 + W(e^x)$, and $\int \frac{g'}{g}W(g)\,dx = \frac{1}{2}W(g)^2 + W(g)$ in $\mathcal{E}(W_1)$, where $fg = x, e^x, g'$ all possess antiderivatives in $F$.*

*Proof.* Since $F$ is $W_T$-elementary and $\theta = W(g)$ is a $W_1$-step over $F$, the field $F_0 := F(\theta)$ is $W_{T \cup \{1\}}$-elementary over $\mathbb{C}(x)$. If $\int f\theta\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$, then Theorem 4.1 of `Wn_transcendence.md` (Liouville Descent Past $W_m$-Steps) yields a Liouville representation (4.1) in $F_0 = F(\theta)$. Since $\theta \notin \overline{F}$ is transcendental over $F$, Theorem 4.1 above produces $H \in F$ with $H' = f g$. For the examples: $\int (1/x)\,dx \notin \mathbb{C}(x)$ (nonzero residue at $0$), and $\int e^{x^2}\,dx, \int x^x\,dx, \int (e^x/x)\,dx, \int (1/\ln x)\,dx \notin \mathcal{E}$ (while $\theta \notin \overline{F}$ in each case by Ax's theorem, as in Lemma 4.3 below). $\blacksquare$

### 4.2 Transcendence and non-integrability of $M_q(x, x)$

Fix $q \in (0, 1)$, put $\alpha := (1 - q)/q > 0$, and recall (`tower_integrals.md` Prop. 1.14):
$$E_1 := x^x = e^{x\ell}, \qquad P := e^{\alpha x^2}, \qquad g := E_1 P = x^x e^{\alpha x^2}, \qquad F := \mathbb{C}(x, \ell, E_1, P), \qquad \theta := \alpha M_q(x, x) = W(\alpha g).$$
Here $c := g'/g = (\alpha g)'/(\alpha g) = \ell + 1 + 2\alpha x \in \mathbb{C}(x, \ell) \subset F^\times$, and $\theta' = \frac{c\theta}{1+\theta}$.

**Lemma 4.3 (Algebraic independence of $x, \ell, E_1, P$ and transcendence of $\theta$) `[PROVED]`.** *For every $q \in (0, 1)$:*
1. *$x, \ell, E_1, P$ are algebraically independent over $\mathbb{C}$, so $\operatorname{trdeg}_{\mathbb{C}} F = 4$.*
2. *$\theta = W(\alpha g) \notin \overline{F}$, so $\theta$ is transcendental over $F$.*

*Proof.* (1) For germs as $x \to +\infty$ along $\mathbb{R}$, order $\ell \prec x \prec E_1 \prec P$. For any exponent vector $a = (a_{-1}, a_0, a_1, a_2) \in \mathbb{Z}^4$ with $\mu_a := \ell^{a_{-1}} x^{a_0} E_1^{a_1} P^{a_2}$, we have $\ln \mu_a = a_2 \alpha x^2 + a_1 x\ell + a_0 \ln x + a_{-1} \ln\ell$. Because $\alpha > 0$ and $x^2 \gg x\ln x \gg \ln x \gg \ln\ln x$ as $x \to +\infty$, any nonzero polynomial $Q(\ell, x, E_1, P)$ is strictly dominated by its lexicographically maximal monomial and cannot vanish identically. Thus $\operatorname{trdeg}_{\mathbb{C}} F = 4$.

(2) In $F(\theta)$ we have the four differential exponential pairs $(\ell, x)$, $(x\ell, E_1)$, $(\alpha x^2, P)$, and $(\theta, g/\theta)$ (since $(g/\theta)'/(g/\theta) = c - c/(1+\theta) = c\theta/(1+\theta) = \theta'$). Suppose for contradiction that $\theta \in \overline{F}$, so $\operatorname{trdeg}_{\mathbb{C}} F(\theta) = \operatorname{trdeg}_{\mathbb{C}} F = 4$. By Ax's Theorem (1971, Theorem 3, `[CITED]` in `Wn_transcendence.md` §0.2), the four additive slots $\ell, x\ell, \alpha x^2, \theta$ must be $\mathbb{Q}$-linearly dependent modulo $\mathbb{C}$. Since $\ell, x\ell, \alpha x^2$ are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$ (as $\ell$ is transcendental over $\mathbb{C}(x)$ and $1, x, x^2$ are $\mathbb{C}$-independent), there exist $q_1, q_2, q_3 \in \mathbb{Q}$ and $C \in \mathbb{C}$ with
$$\theta = q_1 \ell + q_2 x\ell + q_3 \alpha x^2 + C \;\in\; \mathbb{C}[x, \ell].$$
Pick $D \in \mathbb{Z}_{\ge 1}$ clearing all denominators of $q_1, q_2, q_3$. Differentiating $D\theta = D q_1 \ell + D q_2 x\ell + D q_3 \alpha x^2 + D C$ shows that $(g/\theta)^D x^{-D q_1} E_1^{-D q_2} P^{-D q_3}$ has zero logarithmic derivative, hence equals a nonzero constant $\gamma \in \mathbb{C}^\times$. Recalling $g = E_1 P$, this yields
$$\theta^D = \gamma^{-1}\,x^{-D q_1}\,E_1^{D(1 - q_2)}\,P^{D(1 - q_3)}.$$
Since $\theta \in \mathbb{C}[x, \ell]$ and $x, \ell, E_1, P$ are algebraically independent over $\mathbb{C}$ by (1), the exponents of $E_1$ and $P$ must vanish: $q_2 = 1$ and $q_3 = 1$, forcing $\theta^D = \gamma^{-1} x^{-D q_1} \in \mathbb{C}(x)$. Yet with $q_2 = 1$, $\theta = (x + q_1)\ell + \alpha x^2 + C$ has $\deg_\ell \theta = 1$, so $\deg_\ell(\theta^D) = D \ge 1$, contradicting $\theta^D \in \mathbb{C}(x)$. $\blacksquare$

**Lemma 4.4 (Non-integrability of $g = x^x e^{\alpha x^2}$ in $F$ and in $\mathcal{E}$) `[PROVED]`.** *For every $\alpha \in \mathbb{C}^\times$, there is no $H \in F = \mathbb{C}(x, \ell, E_1, P)$ with $H' = g = E_1 P$; in fact $\int x^x e^{\alpha x^2}\,dx \notin \mathcal{E}$.*

*Proof.* Put $k := \mathbb{C}(x, \ell)$ and $F_1 := k(P)$, so $F = F_1(E_1)$. By Lemma 4.3(1), $E_1$ is transcendental over $F_1$ with $E_1'/E_1 = \ell + 1 \in F_1$, $P$ is transcendental over $k$ with $P'/P = 2\alpha x \in k$, and $\ell$ is transcendental over $\mathbb{C}(x)$ with $\ell' = 1/x \in \mathbb{C}(x)$; all fields have constant field $\mathbb{C}$.

Suppose $\int E_1 P\,dx \in \mathcal{E}$ (in particular, if some $H \in F$ satisfies $H' = E_1 P$). By Proposition 1.4 and Lemma 1.4a of `tower_integrals.md` applied over $F = F_1(E_1)$ to $f E_1$ with $f = P \in F_1^\times$, there exists $a \in F_1 = k(P)$ satisfying $a' + (\ell + 1)a = P$. Setting $b := a/P \in k(P)$ (so $a' = (b' + 2\alpha x b)P$) and dividing by $P$ gives
$$b' + (\ell + 1 + 2\alpha x)\,b = 1, \qquad b \in k(P). \tag{4.6}$$
- If $b \notin k[P, P^{-1}]$, choose a monic irreducible $p \in k[P]$, $p \ne P$, with $v_p(b) = -m \le -1$. By Corollary 1.3 of `tower_integrals.md`, $v_p(b') = -(m + 1) \le -2$, while $v_p((\ell + 1 + 2\alpha x)b) \ge -m$, forcing $v_p(\text{LHS}) = -(m+1) \le -2 \ne 0 = v_p(1)$, contradiction.
- Thus $b = \sum_j b_j P^j \in k[P, P^{-1}]$ ($b_j \in k$). By Rosenlicht's Lemma (`tower_integrals.md` Lemma 1.2), $b' = \sum_j (b_j' + 2\alpha x j b_j) P^j$. Comparing the $P^0$-coefficient in (4.6) gives
  $$b_0' + (\ell + 1 + 2\alpha x)\,b_0 = 1, \qquad b_0 \in \mathbb{C}(x)(\ell). \tag{4.7}$$
- If $b_0 \notin \mathbb{C}(x)[\ell]$, some monic irreducible $p \in \mathbb{C}(x)[\ell]$ has $v_p(b_0) = -m \le -1$; Corollary 1.3 gives $v_p(b_0') = -(m+1) < -m \le v_p((\ell + 1 + 2\alpha x) b_0)$, contradicting $v_p(1) = 0$.
- Thus $b_0 \in \mathbb{C}(x)[\ell]$, and clearly $b_0 \ne 0$. Let $d := \deg_\ell(b_0) \ge 0$. By Lemma 1.2 (`tower_integrals.md`), $\deg_\ell(b_0') \le d$, whereas $\deg_\ell((\ell + 1 + 2\alpha x) b_0) = d + 1 \ge 1$, contradicting $\deg_\ell(1) = 0$. $\blacksquare$

**Theorem 4.5 (Resolution of `tower_integrals.md` (O1) and `Wn_transcendence.md` §5.3(3)) `[PROVED]`.** *For every $q \in (0, 1)$,*
$$\boxed{\;\int M_q(x, x)\,dx \;\notin\; \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}).\;}$$
*In particular, for every $q \in (0, 1)$, $\int M_q(x, x)\,dx$ is neither elementary ($\notin \mathcal{E}$) nor $W$-elementary ($\notin \mathcal{E}(W_1) = \mathcal{K}_3$).*

*Proof.* Fix $q \in (0, 1)$ and $\alpha = (1-q)/q > 0$, so $M_q(x, x) = \theta/\alpha$ with $\theta = W(\alpha g)$. Since $F = \mathbb{C}(x, \ell, E_1, P)$ is an elementary ($W_\varnothing$-elementary) field over $\mathbb{C}(x)$ and $\theta \notin \overline{F}$ by Lemma 4.3(2), Corollary 4.2 (with $f = 1/\alpha \in F$) shows that $\int M_q(x, x)\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ implies the existence of $H \in F$ with $H' = \frac{1}{\alpha}(\alpha g) = g = E_1 P$, contradicting Lemma 4.4. $\blacksquare$

### 4.3 Structural remarks and remaining open problems

1. **Resolution of the endpoint tension (`tower_integrals.md` Remark 1.16):** In the limit $q \to 1^-$ ($\alpha \to 0^+$), $M_q(x, x) \to x^x$ and (4.7) reduces continuously to $b_0' + (\ell + 1)b_0 = 1$ (`tower_integrals.md` (1.1)). At $q = 0$ ($\alpha \to +\infty$), $M_0(x, x) = x^2$ has elementary antiderivative $x^3/3$, yet for **every** finite $\alpha > 0$ the $W$-step $\theta = W(\alpha x^x e^{\alpha x^2})$ remains transcendental over $F$ (Lemma 4.3) and the $\ell$-degree jump in (4.7) is unaffected by the $+2\alpha x$ term. The degeneration to an elementary integral occurs strictly at the boundary $q = 0$, where the $W$-step itself collapses.
2. **Numerical identity cross-check `[NUMERICAL]`:** In `scratch/verify_iterated_sophomore.py`, the auxiliary identity $\theta = (x\theta - B(x))' + \frac{cx}{1+\theta}$ with $B(x) := \frac{1}{2}x^2\ell + \frac{1}{4}x^2 + \frac{2}{3}\alpha x^3$ (which shifts the $\theta = \infty$ pole to $\theta = -1$) and the ODE $\theta' = \frac{c\theta}{1+\theta}$ were checked at $q = \frac{1}{2}$, $x \in \{0.3, 0.7, 1.5\}$ to $< 5 \times 10^{-47}$.
3. **Remaining open questions `[OPEN]`:**
   - **(O1$'$) Full exponential algebraic closure:** Theorem 4.5 proves $\int M_q(x, x)\,dx \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for every $q \in (0, 1)$. Does $\int M_q(x, x)\,dx$ also lie outside the full exponentially algebraic closure $\operatorname{ecl}(\mathbb{C}(x))$ (cf. `Wn_transcendence.md` §5.3(2))?
   - **(O4$'$) Arithmetic nature of the parity limits:** Do $I_{\mathrm{conv}}$, $I_{\mathrm{even}}$, $I_{\mathrm{odd}}$, or the parity gap $\Delta_\infty$ admit closed forms in terms of classical constants, or are they transcendental?
