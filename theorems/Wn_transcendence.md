# Differential Order, Complete Independence, and Non-Integrability of the Iterated Lambert $W_n$ Hierarchy

> *Companion to:* `theorems/third_superroot_transcendence.md`, `theorems/W2_in_EW.md`, `theorems/tower_integrals.md`, and `paper3/sections/ladder.tex`.
> *Status legend:* `[PROVED]` = complete proof in this file; `[CITED]` = verified statement from the literature (exact source and theorem number recorded in §0.2); `[OPEN]` = open mathematical problem.

---

## 0. Setup, Verdict Table, and Verified Literature

### 0.1 Standing conventions and definitions

Fix a connected open domain $\Omega \subset \mathbb{C}$ meeting $(0,\infty)$, and let $\mathcal{M}$ be the differential field of germs of meromorphic functions at a basepoint $x_0 \in \Omega \cap (0,\infty)$ (equivalently, for any finitely generated differential subfield, functions meromorphic on a connected open disc $U \subseteq \Omega$ on which all finitely many generators are holomorphic and nonvanishing where required), equipped with the derivation $' = d/dx$ (or $\dot{} = d/dt$ in the forward variable $t$). Because $\Omega$ is connected, every differential subfield $K \subseteq \mathcal{M}$ containing $\mathbb{C}$ has field of constants exactly $\mathbb{C}$. For any subfield $K \subseteq \mathcal{M}$, $\overline{K}$ denotes the relative algebraic closure of $K$ inside $\mathcal{M}$.

**Definition 0.1 (Nested exponentials and iterated Lambert functions).** Define entire functions $N_n, E_n : \mathbb{C} \to \mathbb{C}$ recursively by
$$N_0(t) := t, \qquad E_0(t) := 1, \qquad E_k(t) := e^{N_{k-1}(t)}, \qquad N_k(t) := t\,E_k(t) = t\,e^{N_{k-1}(t)} \qquad (k \ge 1).$$
Thus $N_1(t) = t e^t$, $N_2(t) = t e^{t e^t}$, $N_3(t) = t e^{t e^{t e^t}}$, and so on. Define polynomials $R_k \in \mathbb{Z}[t, E_1, \dots, E_{k-1}]$ by
$$R_0 := 1, \qquad R_k := 1 + t\,E_{k-1} R_{k-1} \qquad (k \ge 1),$$
so $R_1 = 1 + t$, $R_2 = 1 + t E_1(1 + t)$, etc. By immediate induction,
$$\dot{N}_k = E_k R_k \qquad (k \ge 0), \qquad \dot{E}_k = E_k \dot{N}_{k-1} = E_k E_{k-1} R_{k-1} \qquad (k \ge 1).$$
On $(0,\infty)$, each $N_n$ is real-analytic with $\dot{N}_n(t) > 0$, $N_n(0^+) = 0$, and $N_n(+\infty) = +\infty$, so $N_n : (0,\infty) \to (0,\infty)$ is a strictly increasing real-analytic bijection. Its inverse is the **$n$-th iterated Lambert function** $W_n := N_n^{-1}$ ($n \ge 1$). Thus $W_1 = W$ is the principal Lambert $W$ function, and the $(n+1)$-th super-root $\mathrm{sroot}_{n+1}$ (the inverse of $y \mapsto y \uparrow\uparrow (n+1)$ on $(1,\infty)$) satisfies $\mathrm{sroot}_{n+1} = \exp \circ W_n \circ \ln$.

For $y = W_n(x)$, we abbreviate $E_k := E_k(y)$ ($0 \le k \le n$), so $x = N_n(y) = y E_n$, hence $E_n = x/y$ and $N_{n-1}(y) = \ln x - \ln y$. Differentiating $x = N_n(y)$ gives the exact rational first-order system
$$y' = \frac{1}{E_n R_n} = \frac{y}{x\,R_n}, \qquad E_k' = E_k E_{k-1} R_{k-1}\,y' \quad (1 \le k \le n-1). \tag{0.1}$$

**Definition 0.2 ($W_S$-elementary towers and the classes $\mathcal{E}(W_S)$).** Let $S \subseteq \mathbb{Z}_{\ge 1}$ be any subset, and let $K \subseteq G \subseteq \mathcal{M}$ be differential fields containing $\mathbb{C}(x)$ (hence with constant field $\mathbb{C}$). We say that $G$ is a **$W_S$-elementary tower over $K$** if there is a finite chain of differential subfields $K = F_0 \subseteq F_1 \subseteq \dots \subseteq F_L = G$ such that each step $F_i / F_{i-1}$ is one of:
- **(a) algebraic:** $F_i = F_{i-1}(\theta)$ with $\theta \in \overline{F_{i-1}}$;
- **(b) exponential:** $F_i = F_{i-1}(\theta)$ with $\theta \in \mathcal{M}^\times$ and $\theta'/\theta = g'$ for some $g \in F_{i-1}$;
- **(c) logarithmic:** $F_i = F_{i-1}(\theta)$ with $\theta' = g'/g$ for some $g \in F_{i-1}^\times$;
- **(d$_k$) $W_k$-step ($k \in S$):** there exist $g \in F_{i-1}^\times$ and a germ $\theta \in \mathcal{M}$ with $N_k(\theta) = g$, and
  $$F_i = F_{i-1}\bigl(\theta, E_1(\theta), \dots, E_{k-1}(\theta)\bigr).$$

Let $\mathcal{E}(W_S) \subseteq \mathcal{M}$ be the union of all $W_S$-elementary towers over $\mathbb{C}(x)$. Special cases:
- $\mathcal{E} := \mathcal{E}(W_\varnothing)$ is the classical differential field of **elementary functions** (Liouville–Ritt–Rosenlicht);
- $\mathcal{E}(W_1) = \mathcal{E}(W)$ is the class of $W$-elementary functions (for $k = 1$, $N_1(\theta) = g \in F_{i-1}^\times$ is equivalent in $\mathcal{M}$ to the differential $W$-step $\theta' = \theta g'/(g(1+\theta))$, $\theta \notin \{0,-1\}$, after absorbing the nonzero constant $c = \theta e^\theta / g \in \mathbb{C}^\times$ into $g \in F_{i-1}^\times$);
- $\mathcal{E}(W_1, \dots, W_M) := \mathcal{E}(W_{\{1,\dots,M\}})$ and $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) := \bigcup_{S \subseteq \mathbb{Z}_{\ge 1}} \mathcal{E}(W_S)$.

*Check that $F_i$ in (d$_k$) is a differential field and that $\mathcal{E}(W_S)$ is closed under composition:*
If $g \in \mathbb{C}^\times$ then $\theta \in \mathbb{C}$ (since $N_k$ is nonconstant entire) and $F_i = F_{i-1}$. If $g$ is nonconstant, then $\theta$ is nonconstant, so $\dot{N}_k(\theta) = E_k(\theta) R_k(\theta)$ does not vanish identically (as $\dot{N}_k$ is a nonzero entire function); since $E_k(\theta) = g/\theta \in F_i$, differentiating $N_k(\theta) = g$ yields $\theta' = \frac{\theta g'}{g R_k(\theta, E_1(\theta), \dots, E_{k-1}(\theta))} \in F_i$ and $E_j(\theta)' = E_j(\theta) E_{j-1}(\theta) R_{j-1}(\theta)\theta' \in F_i$, so $F_i$ is a differential field. Every step type (a)–(d$_k$) is preserved under precomposition with any nonconstant germ $h \in \mathcal{E}(W_S)$ (replacing $x$ by $h$ and every datum $g$ by $g \circ h$), so $\mathcal{E}(W_S)$ is a differential field closed under composition, algebraic operations, $\exp$, $\log$, and every branch of $W_k$ ($k \in S$).

*Exponential algebraicity:* Each $W_k$-step is defined by the nonsingular exponential-polynomial system $u_j - e^{\theta u_{j-1}} = 0$ ($1 \le j \le k$, $u_0 = 1$) and $\theta u_k - g = 0$, whose Jacobian determinant with respect to $(\theta, u_1, \dots, u_k)$ is $\pm u_k R_k(\theta) \ne 0$. Hence $\mathcal{E}(W_S) \subseteq \operatorname{ecl}(\mathbb{C}(x))$ for every $S \subseteq \mathbb{Z}_{\ge 1}$, where $\operatorname{ecl}$ is the exponential algebraic closure pregeometry of Kirby (2010).

---

### 0.2 Verified literature and provenance

| Reference | Exact result used | Provenance |
|---|---|---|
| **J. Ax**, *On Schanuel's conjectures*, Ann. of Math. (2) **93** (1971), 252–268 | **Theorem 3** (differential-field form, pp. 253–257): if $K$ is a differential field of char $0$ with derivation $D$ and constant field $C$, and $x_1,\dots,x_n, y_1,\dots,y_n \in K$ satisfy $Dy_i/y_i = Dx_i$ ($y_i \ne 0$) with $Dx_1,\dots,Dx_n$ $\mathbb{Q}$-linearly independent (equivalently $x_1,\dots,x_n$ $\mathbb{Q}$-linearly independent mod $C$, $n \ge 1$), then $\operatorname{trdeg}_C C(x_1,\dots,x_n, y_1,\dots,y_n) \ge n + 1$. | `[CITED]` (cross-verified via Kirby 2009 Thm. 1.1 and secondary literature) |
| **J. Kirby**, *The theory of the exponential differential equations of semiabelian varieties*, Selecta Math. (N.S.) **15** (2009), no. 3, 445–486 (`arXiv:0708.1352`) | **Theorem 1.1** (verbatim quotation of Ax 1971 for a single derivation $D$). | `[CITED]` |
| **J. Kirby**, *Exponential algebraicity in exponential fields*, Bull. London Math. Soc. **42** (2010), no. 5, 879–890 (`arXiv:0810.4285`) | $\operatorname{ecl}$ pregeometry and Jacobian characterization (used only for the inclusion $\mathcal{E}(W_S) \subseteq \operatorname{ecl}(\mathbb{C}(x))$). | `[CITED]` |
| **M. Rosenlicht**, *On the explicit solvability of certain transcendental equations*, Publ. Math. IHÉS **36** (1969), 15–22 | **Proposition** (p. 21): if $y_i'/y_i = z_i'$ ($1 \le i \le n$) lie in a Liouvillian extension of $k$ (same constants) and $k(y_*, z_*)$ is algebraic over both $k(y_*)$ and $k(z_*)$, then all $y_i, z_i$ are algebraic over $k$. | `[CITED]` (read at source in `third_superroot_transcendence.md` §2.4 and `W2_in_EW.md` §1.1) |
| **M. Rosenlicht**, *Integration in finite terms*, Amer. Math. Monthly **79** (1972), no. 9, 963–972 | **Theorem** (p. 968, Liouville's Theorem) and **Lemma** (pp. 966–967). | `[CITED]` (read at source in `tower_integrals.md` §1.1) |
| **J. F. Ritt**, *Elementary functions and their inverses*, Trans. Amer. Math. Soc. **27** (1925), no. 1, 68–90 | Theorem (p. 68, §23 p. 89): $f, f^{-1} \in \mathcal{E} \Rightarrow f$ is a Ritt chain. | `[CITED]` (read at source in `third_superroot_transcendence.md` §1.1) |
| **M. Bronstein, R. M. Corless, J. H. Davenport, D. J. Jeffrey**, *Algebraic properties of the Lambert $W$ function from a result of Rosenlicht and of Liouville*, Integral Transforms Spec. Funct. **19** (2008), no. 10, 709–712 | Context for the $n = 1$ case ($W_1$ non-Liouvillian). | `[CITED]` (context only; $n \ge 1$ is reproved directly from Rosenlicht 1969) |
| **R. Jaoui, J. Kirby**, *Integration in finite terms and exponentially algebraic functions*, `arXiv:2510.26248` (2025) | Context for integration in finite terms in $\operatorname{ecl}(\mathbb{C}(x))$ (indefinite integrals involving $W_1$, error function, Bessel functions). Not used in any proof here. | `[CITED]` (context only) |

---

### 0.3 Audit fixes recorded from `W2_in_EW.md`

Two minor technical slips from `W2_in_EW.md` are explicitly repaired here (without editing `W2_in_EW.md`):
1. **Lemma 1.4 (constant-normalization fix):** For a differential $W$-step $\theta' = \theta g'/(g(1+\theta))$ over $F$, Proposition 3.2 of `third_superroot_transcendence.md` gives $\theta e^\theta = c g$ for some $c \in \mathbb{C}^\times$, so $e^\theta = c g/\theta$ (not necessarily $g/\theta$ unless $g$ is rescaled by $c$). However, Ax's theorem requires only the *differential* relation $y_\ast'/y_\ast = z'$, and $(g/\theta)'/(g/\theta) = g'/g - \theta'/\theta = \theta'$ holds identically without invoking $e^\theta$ or normalizing $c = 1$. Lemma 2.1 below states and proves the pair property purely differentially.
2. **Theorem 2.8 (degenerate-clause fix):** For a rational function $G(Y) = (aY+b)/(cY+d) \in F(Y)$, vanishing of the determinant $ad - bc = 0$ implies $G \in F$ (constant in $Y$), not $G \in \mathbb{C}$. The conclusion $e^{W_2} \ne G(W_2)$ still holds in the degenerate case because $G = b \in F$ is already covered by the $c = 0, a = 0$ branch of the proof (which forces $b' = 0$ and then $b = 0$, impossible). Moreover, Lemma 2.2 below completely supersedes Theorem 2.8 with a uniform, case-free polynomial-degree proof valid for all $n \ge 2$.

---

### 0.4 Verdict table

| Label | Statement | Status |
|---|---|---|
| **Thm. 1.2 (Thm. A)** | Exact autonomous and differential order: $\operatorname{trdeg}_{\mathbb{C}} \mathbb{C}\langle N_n \rangle = \operatorname{trdeg}_{\mathbb{C}} \mathbb{C}(x)\langle W_n \rangle = n + 1$ for all $n \ge 1$; $W_n$ has differential order exactly $n$ over $\mathbb{C}(x)$. | `[PROVED]` |
| **Cor. 1.3** | Ritt chain-length floor: $N_n, W_n \notin \mathfrak{C}_{n-1}$ for all $n \ge 1$ (independent of Rosenlicht 1969). | `[PROVED]` |
| **Lem. 2.1** | Every non-algebraic step supplies exact differential exponential pairs (1 for exp/log, $k$ for $W_k$), with no constant-normalization gap. | `[PROVED]` |
| **Lem. 2.2** | No $\mathbb{Q}$-linear relation mod $F$ among $N_0(\theta),\dots,N_{k-1}(\theta)$ for any $k \ge 2$ and $\theta = W_k(g) \notin \overline{F}$ over any minimal-pair base $F$. | `[PROVED]` |
| **Thm. 2.3** | Exact minimal-pair representation: every $W_S$-elementary field $F$ admits a presentation with $r = \operatorname{trdeg}_{\mathbb{C}(x)} F$ pairs whose additive slots are $\mathbb{Q}$-linearly independent mod $\mathbb{C}$. | `[PROVED]` |
| **Thm. 2.4** | **All-or-Nothing Order Dichotomy:** for every $S \subseteq \mathbb{Z}_{\ge 1}$, every $W_S$-elementary field $F$, and every $n \ge 2$, either $W_n \in \overline{F}$ or $\operatorname{trdeg}_F F\langle W_n \rangle = n$. | `[PROVED]` |
| **Thm. 3.1 (Thms. B–D)** | **Complete Independence:** for every $S \subseteq \mathbb{Z}_{\ge 1}$ and every $k \in \mathbb{Z}_{\ge 1} \setminus S$, $W_k \notin \mathcal{E}(W_S)$; indeed $W_k$ lies in no Liouvillian extension of $\mathcal{E}(W_S)$. | `[PROVED]` |
| **Cor. 3.2 (Q1)** | **Full Differential Order Persistence:** for every $k \notin S$ and every $W_S$-elementary field $F$, $\operatorname{trdeg}_F F\langle W_k \rangle = k$ (in particular, $\operatorname{trdeg}_F F\langle W_n \rangle = n$ over every $W$-elementary field $F$ for all $n \ge 2$). | `[PROVED]` |
| **Cor. 3.3 (Q2)** | **Boolean Lattice Embedding:** $\mathcal{E}(W_S) \subseteq \mathcal{E}(W_T) \iff S \subseteq T$; in particular $\mathcal{E} \subsetneq \mathcal{E}(W_1) \subsetneq \mathcal{E}(W_1, W_2) \subsetneq \cdots \subsetneq \operatorname{ecl}(\mathbb{C}(x))$, and $\mathrm{sroot}_h \notin \mathcal{E}(\{\mathrm{sroot}_m : m \ne h\})$ for all $h \ge 2$ ($\ell(h) \ge 2$ for all $h \ge 3$). | `[PROVED]` |
| **Thm. 4.1 (Thm. E)** | **Liouville Descent Past $W_m$-Steps:** if $G$ is a $W_S$-elementary extension of a $W_T$-elementary field $F_0$ ($T \subseteq S$) and $f \in F_0$ has an antiderivative in $G$, then $f = v' + \sum c_j u_j'/u_j$ in $F_0$. | `[PROVED]` |
| **Cor. 4.2** | For every $f \in \mathcal{E}$, $\int f\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) \iff \int f\,dx \in \mathcal{E}$. | `[PROVED]` |
| **Thm. 4.3 & Cor. 4.4 (Q3)** | For every $n \ge 2$: $\int (x\uparrow\uparrow n)\,dx$, $\int N_n(t)\,dt$, and $\int W_n(x)\,dx$ all lie outside $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ (contrasting with $\int W_1(x)\,dx \in \mathcal{E}(W_1)$). | `[PROVED]` |
| **§5.3 (Open)** | $\bigcup_S \mathcal{E}(W_S) \stackrel{?}{\subsetneq} \operatorname{ecl}(\mathbb{C}(x))$; $\int W_n\,dx \stackrel{?}{\notin} \operatorname{ecl}(\mathbb{C}(x))$ ($n \ge 2$); $\int M_q(x,x)\,dx \stackrel{?}{\in} \mathcal{E}(W)$; $\mathrm{sroot}_3 \stackrel{?}{\in} \mathcal{K}_4$; $[\mathbb{C}(t,E_1,\dots,E_n) : \mathbb{C}\langle N_n\rangle] \stackrel{?}{=} 1$. | `[OPEN]` |

---

## 1. Exact Differential Order for All $n \ge 1$ (Theorem A)

Work first in the forward variable $t$ with derivation $D = d/dt$ (also denoted $\dot{}$). Set $B_0 := \mathbb{C}(t)$ and $B_k := \mathbb{C}(t, E_1, \dots, E_k)$ for $k \ge 1$. By Theorem 2.1 of `third_superroot_transcendence.md` (monomial dominance as $t \to +\infty$), $t, E_1, \dots, E_n$ are algebraically independent over $\mathbb{C}$, so $\operatorname{trdeg}_{\mathbb{C}} B_k = k + 1$ and $B_k = B_{k-1}(E_k)$ is purely transcendental of degree $1$ over $B_{k-1}$. Moreover, since $N_k$ and $E_k$ are entire functions of $t$, the identity theorem implies that $t, E_1, \dots, E_n$ remain algebraically independent over $\mathbb{C}$ on every nonempty open subset of $\mathbb{C}$.

We first record a self-contained five-line case of Abhyankar's inequality.

**Lemma 1.1 (Discrete valuation transcendence bound) `[PROVED]`.** *Let $K / \mathbb{C}$ be a field extension equipped with a discrete valuation $v : K^\times \to \mathbb{Z}$ trivial on $\mathbb{C}$, with valuation ring $\mathcal{O}_v$, maximal ideal $\mathfrak{m}_v$, and residue field $\kappa(v) = \mathcal{O}_v/\mathfrak{m}_v$. If $v(K^\times) = \mathbb{Z}$, then*
$$\operatorname{trdeg}_{\mathbb{C}} K \;\ge\; \operatorname{trdeg}_{\mathbb{C}} \kappa(v) + 1.$$

*Proof.* Let $a_1, \dots, a_d \in \mathcal{O}_v$ have images $\bar{a}_1, \dots, \bar{a}_d \in \kappa(v)$ algebraically independent over $\mathbb{C}$, and choose $\pi \in K^\times$ with $v(\pi) = -1$. Suppose $\sum_{j=0}^M P_j(a_1,\dots,a_d)\,\pi^j = 0$ is a polynomial relation over $\mathbb{C}$ with not all $P_j \in \mathbb{C}[X_1,\dots,X_d]$ zero. For every $j$ with $P_j \ne 0$, the residue $P_j(\bar{a}_1,\dots,\bar{a}_d) \ne 0$ in $\kappa(v)$, so $v(P_j(a_1,\dots,a_d)) = 0$ and hence $v(P_j(a_1,\dots,a_d)\,\pi^j) = -j$. The nonzero terms therefore have strictly distinct valuations, contradicting the ultrametric triangle inequality. Thus $a_1, \dots, a_d, \pi$ are algebraically independent over $\mathbb{C}$. $\blacksquare$

**Theorem 1.2 (Theorem A — exact autonomous and differential order) `[PROVED]`.** *For every integer $n \ge 1$:*
1. *$\operatorname{trdeg}_{\mathbb{C}} \mathbb{C}\langle N_n \rangle = n + 1$ (with respect to $D = d/dt$); equivalently, $\mathbb{C}(t, E_1, \dots, E_n)$ is algebraic over $\mathbb{C}\langle N_n \rangle$.*
2. *$\operatorname{trdeg}_{\mathbb{C}} \mathbb{C}(x)\langle W_n \rangle = n + 1$ and $\operatorname{trdeg}_{\mathbb{C}(x)} \mathbb{C}(x)\langle W_n \rangle = n$ (with respect to $d/dx$); equivalently, $E_1(W_n), \dots, E_{n-1}(W_n)$ are algebraic over $\mathbb{C}(x)\langle W_n \rangle$, and the minimal order of a nontrivial algebraic differential equation satisfied by $W_n$ over $\mathbb{C}(x)$ is **exactly $n$**.*

*Proof.* (1) For each $k \ge 1$, since $\dot{N}_k = E_k R_k$ is strictly positive on $(0,\infty)$, we may define
$$\alpha_k := \frac{\ddot{N}_k}{\dot{N}_k} = \frac{\dot{E}_k}{E_k} + \frac{\dot{R}_k}{R_k} = \dot{N}_{k-1} + \frac{\dot{R}_k}{R_k} \;\in\; \mathbb{C}\langle N_k \rangle.$$
Note that on $(0,\infty)$, $\dot{N}_0 = 1$, $\ddot{N}_0 = 0$, and for every $k \ge 1$ both $E_k, R_k$ and their derivatives $\dot{E}_k, \dot{R}_k$ are strictly positive, so $\ddot{N}_k > 0$ and $\alpha_k \ne 0$. Put $K_k := \mathbb{C}\langle \alpha_k \rangle \subseteq \mathbb{C}\langle N_k \rangle$.

*Base case $k = 1$:* $\dot{N}_0 = 1$ and $R_1 = 1 + t$, so $\alpha_1 = 1 + \frac{1}{1+t}$, whence $t = \frac{1}{\alpha_1 - 1} - 1 \in K_1$. Thus $K_1 = \mathbb{C}(t) = B_0$ has $\operatorname{trdeg}_{\mathbb{C}} K_1 = 1$.

*Inductive step ($k \ge 2$):* Recall $R_{k-1} \in \mathbb{Z}[t, E_1, \dots, E_{k-2}] \subset B_{k-2}^\times$, $R_k = 1 + t R_{k-1} E_{k-1}$, and $\dot{E}_{k-1} = \dot{N}_{k-2} E_{k-1}$ with $\dot{N}_{k-2} = E_{k-2} R_{k-2} \in B_{k-2}^\times$. Differentiating $R_k$ gives $\dot{R}_k = A_k E_{k-1}$ with $A_k := (t R_{k-1})\dot{} + t R_{k-1} \dot{N}_{k-2} \in B_{k-2}$. Hence
$$\alpha_k = R_{k-1} E_{k-1} + \frac{A_k E_{k-1}}{1 + t R_{k-1} E_{k-1}} \;\in\; B_{k-2}(E_{k-1}) = B_{k-1}.$$
Because $B_{k-1}$ is a differential field ($D(t) = 1$, $D(E_j) = E_j \dot{N}_{j-1} \in B_j$), we have $K_k \subseteq B_{k-1}$.

Let $v : B_{k-1}^\times \to \mathbb{Z}$ be the $u$-adic discrete valuation on $B_{k-1} = B_{k-2}(u)$ where $u := E_{k-1}^{-1}$ (so $v(B_{k-2}^\times) = 0$ and $v(u) = 1$, $v(E_{k-1}) = -1$), with valuation ring $\mathcal{O}_v$, maximal ideal $\mathfrak{m}_v$, and residue map $\pi_v : \mathcal{O}_v \to \mathcal{O}_v/\mathfrak{m}_v = B_{k-2}$. Since $D(u) = -\dot{N}_{k-2} u \in u B_{k-2}[u]$ and $D(B_{k-2}) \subseteq B_{k-2}$, the ring $B_{k-2}[u]$ is $D$-invariant, and for any $f = u^m p(u)/q(u)$ with $p, q \in B_{k-2}[u]$ and $p(0), q(0) \in B_{k-2}^\times$ we compute
$$D(f) = u^m\,\frac{-m\dot{N}_{k-2}\,p q + D(p) q - p\,D(q)}{q^2}. \tag{1.1}$$
In particular, $D(\mathcal{O}_v) \subseteq \mathcal{O}_v$ and $D(\mathfrak{m}_v) \subseteq \mathfrak{m}_v$ (taking $m = 0$ and $m \ge 1$). Moreover, since $D(c_0 + u h) = \dot{c}_0 + u(-\dot{N}_{k-2} h + D(h))$, we have $(D(p))(0) = (p(0))\dot{}$ and $(D(q))(0) = (q(0))\dot{}$. Taking $m = 0$ in (1.1) shows that $\pi_v(D(f)) = D(\pi_v(f))$ for all $f \in \mathcal{O}_v$, i.e., **$\pi_v : \mathcal{O}_v \to B_{k-2}$ is a differential ring homomorphism**.

Now write $\alpha_k = R_{k-1} u^{-1} + \frac{A_k}{t R_{k-1} + u}$. Since $t R_{k-1} \in B_{k-2}^\times$, we have $v(\alpha_k) = -1$ with leading term $c_{-1} = R_{k-1}$. By (1.1) with $m = -1$, the coefficient of $u^{-1}$ in $D(\alpha_k)$ is
$$\dot{R}_{k-1} + \dot{N}_{k-2} R_{k-1} = R_{k-1}\left(\frac{\dot{R}_{k-1}}{R_{k-1}} + \dot{N}_{k-2}\right) = R_{k-1}\,\alpha_{k-1} \;\in\; B_{k-2}^\times.$$
Hence $v(D(\alpha_k)) = -1 = v(\alpha_k)$, so $\beta_k := D(\alpha_k)/\alpha_k \in K_k \cap \mathcal{O}_v$ has residue
$$\pi_v(\beta_k) = \frac{R_{k-1}\,\alpha_{k-1}}{R_{k-1}} = \alpha_{k-1}.$$

Restrict $v$ to $w := v|_{K_k}$. Since $v(\alpha_k) = -1$, we have $w(K_k^\times) = \mathbb{Z}$. Since $K_k$, $\mathcal{O}_v$, and $\mathfrak{m}_v$ are all $D$-invariant, $\kappa(w) = (K_k \cap \mathcal{O}_v)/(K_k \cap \mathfrak{m}_v) \hookrightarrow B_{k-2}$ is a **differential subfield** of $B_{k-2}$ containing $\mathbb{C}$ and $\pi_v(\beta_k) = \alpha_{k-1}$. Therefore $K_{k-1} = \mathbb{C}\langle \alpha_{k-1} \rangle \subseteq \kappa(w)$. By Lemma 1.1,
$$\operatorname{trdeg}_{\mathbb{C}} K_k \;\ge\; \operatorname{trdeg}_{\mathbb{C}} \kappa(w) + 1 \;\ge\; \operatorname{trdeg}_{\mathbb{C}} K_{k-1} + 1.$$
By induction, $\operatorname{trdeg}_{\mathbb{C}} K_k \ge k$ for all $k \ge 1$; since $K_k \subseteq B_{k-1}$ and $\operatorname{trdeg}_{\mathbb{C}} B_{k-1} = k$, we obtain $\operatorname{trdeg}_{\mathbb{C}} K_k = k$ and $B_{k-1}$ is algebraic over $K_k$.

Finally, $K_n \subseteq \mathbb{C}\langle N_n \rangle \subseteq B_n = B_{n-1}(E_n)$. Because $t \in B_{n-1}^\times$ and $E_n$ is transcendental over $B_{n-1}$, $N_n = t E_n$ is transcendental over $B_{n-1}$ and hence over $K_n$. Thus
$$n + 1 = \operatorname{trdeg}_{\mathbb{C}} K_n + 1 = \operatorname{trdeg}_{\mathbb{C}} K_n(N_n) \;\le\; \operatorname{trdeg}_{\mathbb{C}} \mathbb{C}\langle N_n \rangle \;\le\; \operatorname{trdeg}_{\mathbb{C}} B_n = n + 1,$$
proving (1).

(2) Put $y = W_n(x)$ and $L := \mathbb{C}(x)\langle y \rangle$. By (0.1), $L \subseteq \mathbb{C}(x, y, E_1(y), \dots, E_{n-1}(y)) = \mathbb{C}(y, E_1(y), \dots, E_n(y))$, which has transcendence degree $n + 1$ over $\mathbb{C}$. Conversely, since $y' \in L^\times$, the derivation $\delta := \frac{1}{y'}\frac{d}{dx}$ preserves $L$ and satisfies $\delta(f(y)) = \dot{f}(y)$ for every analytic germ $f$. Since $N_n(y) = x \in L$, all $\delta^j(x) = N_n^{(j)}(y)$ lie in $L$. Precomposition with the nonconstant germ $y$ embeds $(\mathbb{C}\langle N_n \rangle, D) \hookrightarrow (L, \delta)$, so $\operatorname{trdeg}_{\mathbb{C}} L \ge \operatorname{trdeg}_{\mathbb{C}} \mathbb{C}\langle N_n \rangle = n + 1$. Hence $\operatorname{trdeg}_{\mathbb{C}} L = n + 1$, $\operatorname{trdeg}_{\mathbb{C}(x)} L = n$, and $E_1(y), \dots, E_{n-1}(y)$ are algebraic over $L$.

For the minimal ADE order $d$ of $y$ over $\mathbb{C}(x)$: since $y, y', \dots, y^{(n)}$ are $n+1$ elements in $L$ of transcendence degree $n$ over $\mathbb{C}(x)$, they are algebraically dependent over $\mathbb{C}(x)$, so $d \le n$. Conversely, if $P(Y_0, \dots, Y_d) \in \mathbb{C}(x)[Y_0, \dots, Y_d]$ is an irreducible polynomial of minimal $Y_d$-degree with $P(y, \dots, y^{(d)}) = 0$ and $d$ minimal, then $\frac{\partial P}{\partial Y_d}(y, \dots, y^{(d)}) \ne 0$ (characteristic $0$), so differentiating expresses $y^{(d+1)}$ — and inductively all $y^{(m)}$ ($m > d$) — rationally in $\mathbb{C}(x, y, \dots, y^{(d)})$, yielding $n = \operatorname{trdeg}_{\mathbb{C}(x)} L = \operatorname{trdeg}_{\mathbb{C}(x)} \mathbb{C}(x, y, \dots, y^{(d-1)}) \le d$. Thus $d = n$. $\blacksquare$

**Corollary 1.3 (Ritt chain-length floor) `[PROVED]`.** *For every $n \ge 1$, neither $N_n$ nor $W_n$ is a Ritt chain of length $\le n - 1$ (i.e., $N_n, W_n \notin \mathfrak{C}_{n-1}$).*

*Proof.* By Theorem 1.6 of `third_superroot_transcendence.md`, every $F \in \mathfrak{C}_{n-1}$ satisfies $\operatorname{trdeg}_{\mathbb{C}} \mathbb{C}\langle F \rangle \le n$, contradicting Theorem 1.2(1); transfer to $W_n$ is by Lemma 1.3 there. $\blacksquare$

---

## 2. Minimal-Pair Presentations and the All-or-Nothing Order Dichotomy

**Lemma 2.1 (Exponential pairs of every step type; constant-normalization fix) `[PROVED]`.** *Let $F_i / F_{i-1}$ be a non-algebraic step of a $W_S$-elementary tower inside $\mathcal{M}$ (Definition 0.2), with datum $g \in F_{i-1}$ (nonzero for log and $W_k$ steps). Then $F_i$ contains the following differential exponential pairs $(z, y_\ast)$ with $y_\ast \in F_i^\times$ and $y_\ast'/y_\ast = z'$:*
1. *exponential step ($\theta'/\theta = g'$): the single pair $(g, \theta)$ ($1$ pair, $\operatorname{trdeg}_{F_{i-1}} F_i \le 1$);*
2. *logarithmic step ($\theta' = g'/g$): the single pair $(\theta, g)$ ($1$ pair, $\operatorname{trdeg}_{F_{i-1}} F_i \le 1$);*
3. *$W_k$-step ($N_k(\theta) = g$, $k \in S$, $\eta_0 := 1$, $\eta_j := E_j(\theta)$ for $1 \le j \le k-1$): the $k$ pairs*
   $$(N_0(\theta), \eta_1),\ (N_1(\theta), \eta_2),\ \dots,\ (N_{k-2}(\theta), \eta_{k-1}),\ (N_{k-1}(\theta), g/\theta)$$
   *($k$ pairs, $\operatorname{trdeg}_{F_{i-1}} F_i \le k$). For $k = 1$, this is the single pair $(\theta, g/\theta)$, which satisfies $(g/\theta)'/(g/\theta) = \theta'$ purely differentially even for the unnormalized ODE $\theta' = \theta g'/(g(1+\theta))$.*

*Proof.* Immediate: for $1 \le j \le k - 1$, $\eta_j = e^{N_{j-1}(\theta)}$ gives $\eta_j'/\eta_j = N_{j-1}(\theta)'$; for $j = k$, $N_k(\theta) = \theta e^{N_{k-1}(\theta)} = g$ gives $g/\theta = e^{N_{k-1}(\theta)}$, so $(g/\theta)'/(g/\theta) = N_{k-1}(\theta)'$ (and for $k = 1$, $(g/\theta)'/(g/\theta) = g'/g - \theta'/\theta = g'/g - g'/(g(1+\theta)) = \theta'$ directly). All entries lie in $F_i$, and every multiplicative entry is nonzero. $\blacksquare$

Define the **pair count** of a $W_S$-elementary tower $F_0 \subseteq F_1 \subseteq \dots \subseteq F_L$ over $F_0$ to be the sum over $i = 1, \dots, L$ of $0$ (algebraic step), $1$ (exp/log step), or $k$ ($W_k$-step). Call a differential field $F \subseteq \mathcal{M}$ containing $\mathbb{C}(x)$ **pair-saturated** if there exist $r := \operatorname{trdeg}_{\mathbb{C}(x)} F$ exponential pairs $(z_1, y_1), \dots, (z_r, y_r)$ in $F$ ($y_s \in F^\times$, $y_s'/y_s = z_s'$) such that $z_1, \dots, z_r$ are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$.

The next lemma is the technical engine of the entire paper. Notice that it applies to **any** nonconstant datum $g \in F^\times$, not only $g = x$.

**Lemma 2.2 (Elimination of linear relations for $W_k(g)$, all $k \ge 2$) `[PROVED]`.** *Let $F \subseteq \mathcal{M}$ be a pair-saturated differential field containing $\mathbb{C}(x)$ (with $r = \operatorname{trdeg}_{\mathbb{C}(x)} F$ pairs $(z_s, y_s)$ whose additive slots are $\mathbb{Q}$-linearly independent mod $\mathbb{C}$). Let $k \ge 2$, let $g \in F^\times$ be nonconstant, and let $\theta \in \mathcal{M}$ satisfy $N_k(\theta) = g$ with $\theta \notin \overline{F}$. Put $\eta_0 := 1$, $\eta_j := E_j(\theta)$ ($1 \le j \le k-1$), and $\eta_k := g/\theta = E_k(\theta)$. Then $N_0(\theta), N_1(\theta), \dots, N_{k-1}(\theta)$ are **$\mathbb{Q}$-linearly independent modulo $F$**.*

*Proof.* Suppose for contradiction that $N_0(\theta), \dots, N_{k-1}(\theta)$ are $\mathbb{Q}$-linearly dependent modulo $F$. Let $m \in \{0, 1, \dots, k-1\}$ be minimal such that $N_0(\theta), \dots, N_m(\theta)$ are $\mathbb{Q}$-linearly dependent modulo $F$. Since $N_0(\theta) = \theta \notin \overline{F}$, we have $m \ge 1$, $N_0(\theta), \dots, N_{m-1}(\theta)$ are $\mathbb{Q}$-linearly independent modulo $F$, and there exist $q_0, \dots, q_{m-1} \in \mathbb{Q}$ and $a \in F$ such that
$$N_m(\theta) = \sum_{j=0}^{m-1} q_j N_j(\theta) + a, \qquad \text{equivalently} \qquad \eta_m = \sum_{j=0}^{m-1} q_j \eta_j + \frac{a}{\theta}. \tag{2.1}$$

*Step 1: $\theta, \eta_1, \dots, \eta_{m-1}$ are algebraically independent over $F$.*
Put $K_m := F(\theta, \eta_1, \dots, \eta_{m-1})$. By (2.1), $\eta_m \in K_m$, so all $r + m$ exponential pairs $(z_1, y_1), \dots, (z_r, y_r)$ and $(N_0(\theta), \eta_1), \dots, (N_{m-1}(\theta), \eta_m)$ lie in $K_m$. Their additive slots $z_1, \dots, z_r, N_0(\theta), \dots, N_{m-1}(\theta)$ are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$: if $\sum_{s=1}^r \lambda_s z_s + \sum_{j=0}^{m-1} \mu_j N_j(\theta) \in \mathbb{C}$, then $\sum_{j=0}^{m-1} \mu_j N_j(\theta) \in F$, forcing all $\mu_j = 0$ (by minimality of $m$) and hence all $\lambda_s = 0$ (by pair-saturation of $F$). Since $r + m \ge 1$, Ax's Theorem (1971, Theorem 3) gives
$$\operatorname{trdeg}_{\mathbb{C}} K_m \;\ge\; (r + m) + 1 = \operatorname{trdeg}_{\mathbb{C}} F + m,$$
so $\operatorname{trdeg}_F K_m = m$, and $\theta, \eta_1, \dots, \eta_{m-1}$ are algebraically independent over $F$.

*Step 2: $K_m$ is a differential field, and every $N_j(\theta)$ ($m \le j \le k-1$) lies in $\operatorname{span}_{\mathbb{Q}}(N_0(\theta),\dots,N_{m-1}(\theta)) + F$.*
Using $\eta_j' = \eta_j \eta_{j-1} R_{j-1}(\theta)\,\theta'$ ($j \ge 1$, with $R_0 = 1$, $\eta_0' = 0$), differentiate (2.1) in two ways and multiply by $\theta^2$:
$$P_m \cdot \theta' = a'\,\theta, \qquad P_m := a - \theta^2 \sum_{j=1}^{m-1} q_j \eta_j \eta_{j-1} R_{j-1} + \theta\left(a + \theta \sum_{j=0}^{m-1} q_j \eta_j\right) \eta_{m-1} R_{m-1} \in F[\theta, \eta_1, \dots, \eta_{m-1}]. \tag{2.2}$$
We verify $P_m \ne 0$ in $F[\theta, \eta_1, \dots, \eta_{m-1}]$:
- If $m = 1$: $P_1 = q_0 \theta^2 + a \theta + a$. If $P_1 = 0$, then $a = q_0 = 0$, giving $\eta_1 = 0$, impossible.
- If $m \ge 2$: view $P_m$ as a polynomial in $\eta_{m-1}$ over $F[\theta, \eta_1, \dots, \eta_{m-2}]$, noting $R_{m-1} \in \mathbb{Z}[\theta, \eta_1, \dots, \eta_{m-2}] \setminus \{0\}$. Its $\eta_{m-1}^2$-coefficient is $\theta^2 q_{m-1} R_{m-1}$; if $P_m = 0$, then $q_{m-1} = 0$, and then its $\eta_{m-1}^1$-coefficient is $\theta(a + \theta \sum_{j=0}^{m-2} q_j \eta_j) R_{m-1} = 0$, forcing $a = 0$ and $q_0 = \dots = q_{m-2} = 0$, giving $\eta_m = 0$, impossible.

By Step 1, $P_m$ does not vanish as a function, so $\theta' = a' \theta / P_m \in K_m$ (with $a' \ne 0$ since $\theta$ is nonconstant). Hence $\eta_j' = \eta_j \eta_{j-1} R_{j-1}\theta' \in K_m$ for $1 \le j \le m - 1$, so **$K_m$ is a differential field**.

Now $\theta' \in K_m^\times$, so $K_m$ is closed under $\tilde{\delta} := \frac{1}{\theta'}\frac{d}{dx}$. Since $N_k(\theta) = g \in F \subseteq K_m$, all $\tilde{\delta}^\ell(g) = N_k^{(\ell)}(\theta)$ lie in $K_m$, i.e., $\mathbb{C}\langle N_k \rangle \circ \theta \subseteq K_m$. By Theorem 1.2(1), every $\eta_1, \dots, \eta_{k-1}$ is algebraic over $\mathbb{C}\langle N_k \rangle \circ \theta \subseteq K_m$. Setting $L := F(\theta, \eta_1, \dots, \eta_{k-1}) \subseteq \overline{K_m}$, we obtain
$$\operatorname{trdeg}_{\mathbb{C}} L = \operatorname{trdeg}_{\mathbb{C}} K_m = r + m + 1.$$
Applying Ax's Theorem (1971, Theorem 3) to the $r + k$ pairs $(z_1, y_1), \dots, (z_r, y_r)$ and $(N_0(\theta), \eta_1), \dots, (N_{k-1}(\theta), \eta_k)$ inside $L$ implies that the $\mathbb{Q}$-span of their additive slots modulo $\mathbb{C}$ has dimension at most $\operatorname{trdeg}_{\mathbb{C}} L - 1 = r + m$. Since $z_1, \dots, z_r, N_0(\theta), \dots, N_{m-1}(\theta)$ are already $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$, they span the entire space, so for every $\ell \in \{m, \dots, k-1\}$,
$$N_\ell(\theta) \in \operatorname{span}_{\mathbb{Q}}\bigl(N_0(\theta), \dots, N_{m-1}(\theta)\bigr) + F.$$

*Step 3: Comparing (2.2) with the outermost identity $\eta_k = g/\theta$.*
By Step 2, write
$$N_{k-1}(\theta) = \sum_{j=0}^{m-1} \tilde{q}_j N_j(\theta) + \tilde{a} \qquad (\tilde{q}_j \in \mathbb{Q},\ \tilde{a} \in F),$$
where $\tilde{q}_j = q_j$ and $\tilde{a} = a$ if $m = k - 1$. Using $\eta_k'/\eta_k = N_{k-1}(\theta)'$, $\eta_k = g/\theta$, and $N_j(\theta)' = \eta_j R_j \theta'$, we obtain
$$\frac{g'}{g} - \frac{\theta'}{\theta} = \left(\sum_{j=0}^{m-1} \tilde{q}_j \eta_j R_j\right)\theta' + \tilde{a}' \implies \left(1 + \theta \sum_{j=0}^{m-1} \tilde{q}_j \eta_j R_j\right)\theta' = \tilde{b}\,\theta, \qquad \tilde{b} := \frac{g'}{g} - \tilde{a}' \in F.$$
Because the factor $1 + \theta \sum_{j=0}^{m-1} \tilde{q}_j \eta_j R_j$ has constant term $1$ at $\theta = 0$, it is nonzero in $F[\theta, \eta_1, \dots, \eta_{m-1}]$, and $\theta' \ne 0$ forces $\tilde{b} \ne 0$. Equating $\theta'$ with (2.2) and cancelling $\theta$ yields the polynomial identity in $F[\theta, \eta_1, \dots, \eta_{m-1}]$:
$$a'\left(1 + \theta \sum_{j=0}^{m-1} \tilde{q}_j \eta_j R_j\right) \;=\; \tilde{b}\,P_m. \tag{2.3}$$

We analyze (2.3) in two cases:
- *Case $m = 1$:* (2.3) reads $a'(1 + \tilde{q}_0 \theta) = \tilde{b}(q_0 \theta^2 + a \theta + a)$ in $F[\theta]$. Comparing $\theta^2, \theta^0, \theta^1$ gives $q_0 = 0$, $a' = \tilde{b} a$ (hence $a \ne 0$ since $a' \ne 0$), and $a' \tilde{q}_0 = \tilde{b} a \implies \tilde{q}_0 = 1$.
- *Case $m \ge 2$:* Compare powers of $\eta_{m-1}$ in (2.3). The LHS has degree $\le 1$ in $\eta_{m-1}$ (only $j = m-1$ contains $\eta_{m-1}$), while the RHS has $\eta_{m-1}^2$-coefficient $\tilde{b}\theta^2 q_{m-1} R_{m-1}$, forcing $q_{m-1} = 0$. Comparing $\eta_{m-1}^1$ then gives
  $$a'\tilde{q}_{m-1} = \tilde{b}\left(a + \theta \sum_{j=0}^{m-2} q_j \eta_j\right) \qquad \text{in } F[\theta, \eta_1, \dots, \eta_{m-2}].$$
  By Step 1, $1, \theta, \theta\eta_1, \dots, \theta\eta_{m-2}$ are $F$-linearly independent, so $q_0 = \dots = q_{m-2} = 0$ and $a'\tilde{q}_{m-1} = \tilde{b} a$. Thus $P_m = a(1 + \theta \eta_{m-1} R_{m-1}) = a R_m$, and comparing $\eta_{m-1}^0$ in (2.3) gives
  $$a'\left(1 + \theta \sum_{j=0}^{m-2} \tilde{q}_j \eta_j R_j\right) = \tilde{b} a.$$
  If some $\tilde{q}_j \ne 0$ ($0 \le j \le m-2$), taking the largest such $j_0$ gives a nonzero $\eta_{j_0}^1$-term $a' \theta \tilde{q}_{j_0} R_{j_0}$ (or $a'\tilde{q}_0 \theta$ if $j_0 = 0$), impossible since $\tilde{b} a \in F$. Hence $\tilde{q}_0 = \dots = \tilde{q}_{m-2} = 0$, so $a' = \tilde{b} a$ and comparing with $a'\tilde{q}_{m-1} = \tilde{b} a$ forces $\tilde{q}_{m-1} = 1$.

If $m = k - 1$, then $0 = q_{m-1} = \tilde{q}_{m-1} = 1$, a **contradiction**.

*Step 4: Final contradiction for $1 \le m < k - 1$.*
In both cases ($m = 1$ and $m \ge 2$), Step 3 has forced
$$N_m(\theta) = a \in F \quad (a' \ne 0), \qquad N_{k-1}(\theta) = N_{m-1}(\theta) + \tilde{a}, \qquad \theta' = \frac{\tilde{b}\,\theta}{R_m} \quad (\tilde{b} \ne 0).$$
Since $m + 1 \le k - 1$, Step 2 supplies a relation $N_{m+1}(\theta) = \sum_{j=0}^{m-1} \hat{q}_j N_j(\theta) + \hat{a}$ ($\hat{q}_j \in \mathbb{Q}$, $\hat{a} \in F$), i.e., $\eta_{m+1} = \sum_{j=0}^{m-1} \hat{q}_j \eta_j + \hat{a}/\theta$. Differentiate using $\eta_{m+1}' = \eta_{m+1} N_m(\theta)' = a' \eta_{m+1}$, multiply by $\theta^2$, substitute $\theta' = \tilde{b}\theta/R_m$, cancel $\theta$, and multiply by $R_m = 1 + \theta \eta_{m-1} R_{m-1}$:
$$\tilde{b}\left(\hat{a} - \theta^2 \sum_{j=1}^{m-1} \hat{q}_j \eta_j \eta_{j-1} R_{j-1}\right) \;=\; \bigl(1 + \theta \eta_{m-1} R_{m-1}\bigr)\left(\hat{a}' - a'\hat{a} - a'\theta \sum_{j=0}^{m-1} \hat{q}_j \eta_j\right) \tag{2.4}$$
in $F[\theta, \eta_1, \dots, \eta_{m-1}]$.
- If $m = 1$, (2.4) reads $\tilde{b}\hat{a} = (1 + \theta)(\hat{a}' - a'\hat{a} - a'\hat{q}_0 \theta)$ in $F[\theta]$. Evaluating at $\theta = -1$ gives $\tilde{b}\hat{a} = 0 \implies \hat{a} = 0$, and then $0 = -a'\hat{q}_0\theta \implies \hat{q}_0 = 0$, forcing $\eta_2 = 0$, contradiction.
- If $m \ge 2$, the LHS of (2.4) has degree $\le 1$ in $\eta_{m-1}$, while the RHS has $\eta_{m-1}^2$-coefficient $-a'\theta^2 \hat{q}_{m-1} R_{m-1}$, forcing $\hat{q}_{m-1} = 0$. The LHS then has degree $0$ in $\eta_{m-1}$, so the $\eta_{m-1}^1$-coefficient of the RHS vanishes: $\hat{a}' - a'\hat{a} - a'\theta \sum_{j=0}^{m-2} \hat{q}_j \eta_j = 0$ in $F[\theta, \eta_1, \dots, \eta_{m-2}]$. Since $a' \ne 0$, this forces $\hat{q}_0 = \dots = \hat{q}_{m-2} = 0$, making the RHS identically $0$, whence the LHS gives $\tilde{b}\hat{a} = 0 \implies \hat{a} = 0$, forcing $\eta_{m+1} = 0$, contradiction. $\blacksquare$

**Theorem 2.3 (Exact minimal-pair representation of $W_S$-elementary towers) `[PROVED]`.** *Let $S \subseteq \mathbb{Z}_{\ge 1}$, let $F_0 \subseteq \mathcal{M}$ be a pair-saturated differential field containing $\mathbb{C}(x)$ (in particular, $F_0 = \mathbb{C}(x)$ with $0$ pairs), and let $G$ be a $W_S$-elementary tower over $F_0$. Among all $W_S$-elementary towers $F_0 \subset F_1 \subset \dots \subset F_L = G$ over $F_0$ presenting $G$, choose one minimizing the pair count $r_{\mathrm{rel}}$ above $F_0$. Then:*
1. *The $r_0$ pairs of $F_0$ together with all $r_{\mathrm{rel}}$ pairs of the steps $F_i / F_{i-1}$ ($1 \le i \le L$) have $\mathbb{Q}$-linearly independent additive slots modulo $\mathbb{C}$.*
2. *Consequently, $r_{\mathrm{rel}} = \operatorname{trdeg}_{F_0} G$, $G$ is pair-saturated, and at every $W_k$-step $F_i = F_{i-1}(\theta, \eta_1, \dots, \eta_{k-1})$ ($1 \le i \le L$), the generators $\theta, \eta_1, \dots, \eta_{k-1}$ are algebraically independent over $F_{i-1}$.*

*Proof.* Let $(z_1, y_1), \dots, (z_{r_0}, y_{r_0})$ be the pairs of $F_0$ (with $r_0 = \operatorname{trdeg}_{\mathbb{C}(x)} F_0$), and append the pairs supplied by Lemma 2.1 at each step $i = 1, \dots, L$. Suppose the combined list of $r_0 + r_{\mathrm{rel}}$ additive slots is $\mathbb{Q}$-linearly dependent modulo $\mathbb{C}$, and let $i \in \{1, \dots, L\}$ be the **first** step whose pairs introduce a dependence modulo $\mathbb{C}$.

Then the $r_{i-1}$ pairs accumulated in $F_{i-1}$ have $\mathbb{Q}$-linearly independent additive slots modulo $\mathbb{C}$. If $r_{i-1} \ge 1$, Ax's Theorem (1971, Theorem 3) gives $\operatorname{trdeg}_{\mathbb{C}} F_{i-1} \ge r_{i-1} + 1$, while by Lemma 2.1 $\operatorname{trdeg}_{\mathbb{C}} F_{i-1} \le (r_0 + 1) + (r_{i-1} - r_0) = r_{i-1} + 1$; hence $\operatorname{trdeg}_{\mathbb{C}(x)} F_{i-1} = r_{i-1}$ (also trivially true if $r_{i-1} = 0$), so **$F_{i-1}$ is pair-saturated**.

Now examine step $i$:
- *Exponential step ($\theta'/\theta = g'$):* the new pair is $(g, \theta)$. A dependence $m g + \sum_{s \le r_{i-1}} m_s z_s = c \in \mathbb{C}$ ($m \in \mathbb{Z} \setminus \{0\}$) yields $(\theta^m \prod_{s \le r_{i-1}} y_s^{m_s})' = 0$, so $\theta^m \in F_{i-1}$ and $\theta \in \overline{F_{i-1}}$. Replacing step $i$ by an algebraic step keeps $F_i, \dots, F_L$ unchanged and lowers $r_{\mathrm{rel}}$ by $1$, contradicting minimality.
- *Logarithmic or $W_1$-step:* the new pair is $(\theta, g)$ or $(\theta, g/\theta)$. A dependence with $m \ne 0$ yields $\theta \in F_{i-1}$, so deleting step $i$ keeps all fields unchanged and lowers $r_{\mathrm{rel}}$ by $1$, contradicting minimality.
- *$W_k$-step ($k \ge 2$, $N_k(\theta) = g \in F_{i-1}^\times$):* since the $r_{i-1}$ additive slots of $F_{i-1}$ are $\mathbb{Q}$-linearly independent mod $\mathbb{C}$, the new dependence forces a nontrivial $\mathbb{Q}$-linear relation among $N_0(\theta), \dots, N_{k-1}(\theta)$ modulo $F_{i-1}$.
  - If $g \in \mathbb{C}^\times$, then $\theta, \eta_1, \dots, \eta_{k-1} \in \mathbb{C} \subseteq F_{i-1}$ and deleting step $i$ lowers $r_{\mathrm{rel}}$ by $k$, contradiction.
  - If $g$ is nonconstant and $\theta \in \overline{F_{i-1}}$, then $\overline{F_{i-1}}$ is a differential field containing $\theta$ (with $\theta' \ne 0$) and $N_k(\theta) = g$, hence is closed under $\tilde{\delta} = \frac{1}{\theta'}\frac{d}{dx}$ and contains $\mathbb{C}\langle N_k \rangle \circ \theta$. By Theorem 1.2(1), $\eta_1, \dots, \eta_{k-1} \in \overline{F_{i-1}}$, so $F_i / F_{i-1}$ is algebraic; replacing step $i$ by $k$ algebraic steps lowers $r_{\mathrm{rel}}$ by $k$, contradiction.
  - If $g$ is nonconstant and $\theta \notin \overline{F_{i-1}}$, then **Lemma 2.2** forbids any $\mathbb{Q}$-linear relation among $N_0(\theta), \dots, N_{k-1}(\theta)$ modulo $F_{i-1}$, contradiction.

This proves (1). For (2), applying Ax's Theorem (1971, Theorem 3) to all $r_0 + r_{\mathrm{rel}}$ pairs in $G$ (when $r_0 + r_{\mathrm{rel}} \ge 1$) yields $\operatorname{trdeg}_{\mathbb{C}} G \ge r_0 + r_{\mathrm{rel}} + 1$, whereas Lemma 2.1 gives $\operatorname{trdeg}_{\mathbb{C}} G \le \operatorname{trdeg}_{\mathbb{C}} F_0 + r_{\mathrm{rel}} = r_0 + r_{\mathrm{rel}} + 1$. Thus equality holds at every step $i = 1, \dots, L$: $r_{\mathrm{rel}} = \operatorname{trdeg}_{F_0} G$, $G$ is pair-saturated, and every $W_k$-step achieves its maximum transcendence degree $\operatorname{trdeg}_{F_{i-1}} F_i = k$. $\blacksquare$

**Theorem 2.4 (All-or-Nothing Differential Order Dichotomy) `[PROVED]`.** *Let $S \subseteq \mathbb{Z}_{\ge 1}$, let $F \subseteq \mathcal{M}$ be any $W_S$-elementary field over $\mathbb{C}(x)$, and let $n \ge 2$. Then **either** $W_n \in \overline{F}$, **or** $\operatorname{trdeg}_F F\langle W_n \rangle = n$. In particular, $W_n$ can never drop to an intermediate differential order $1 \le t \le n - 1$ over any $W_S$-elementary field $F$.*

*Proof.* Put $y = W_n(x)$ and assume $y \notin \overline{F}$. By Theorem 2.3 (applied with $F_0 = \mathbb{C}(x)$), $F$ is pair-saturated with $r := \operatorname{trdeg}_{\mathbb{C}(x)} F$ pairs. Set $K := F(y, E_1(y), \dots, E_{n-1}(y))$. By (0.1) and Theorem 1.2(2), $F\langle y \rangle \subseteq K \subseteq \overline{F\langle y \rangle}$, so $t := \operatorname{trdeg}_F F\langle y \rangle = \operatorname{trdeg}_F K$ and $\operatorname{trdeg}_{\mathbb{C}} K = r + t + 1$.

Consider the $r + n$ exponential pairs in $K$ obtained by combining the $r$ pairs of $F$ with $(N_0(y), E_1(y)), \dots, (N_{n-1}(y), x/y)$. By Lemma 2.2 (with $g = x$), $N_0(y), \dots, N_{n-1}(y)$ are $\mathbb{Q}$-linearly independent modulo $F$, so all $r + n$ additive slots are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$. Ax's Theorem (1971, Theorem 3) therefore yields
$$r + t + 1 = \operatorname{trdeg}_{\mathbb{C}} K \;\ge\; (r + n) + 1 \implies t \ge n.$$
Since $t \le n$ always, $t = n$. $\blacksquare$

---

## 3. Complete Independence and Boolean Lattice Stratification (Theorems B–D)

**Theorem 3.1 (Complete Independence of the Iterated Lambert Hierarchy) `[PROVED]`.** *Let $S \subseteq \mathbb{Z}_{\ge 1}$ and let $k \in \mathbb{Z}_{\ge 1} \setminus S$. Then:*
1. *$W_k \notin \mathcal{E}(W_S)$.*
2. *More strongly, $W_k$ lies in **no Liouvillian extension** of any $W_S$-elementary field $F \subseteq \mathcal{M}$ (with constant field $\mathbb{C}$).*

*Proof.* We first prove (1). Suppose for contradiction that $y := W_k(x) \in \mathcal{E}(W_S)$. Among all $W_S$-elementary towers $G$ over $\mathbb{C}(x)$ containing $y$, choose one with the **minimal number $d \ge 0$ of $W$-type steps** (steps of type (d$_m$) with $m \in S$).

If $d = 0$, then $G$ is an elementary extension of $\mathbb{C}(x)$, contradicting Theorem 2.7 of `third_superroot_transcendence.md` (Rosenlicht 1969: $W_k$ is not Liouvillian over $\mathbb{C}(x)$). Thus $d \ge 1$. Let the last $W$-type step of $G$ be a $W_m$-step ($m \in S$, hence $m \ne k$):
$$F_{i_d} = F(\theta, \eta_1, \dots, \eta_{m-1}), \qquad N_m(\theta) = g \in F^\times,$$
where $F := F_{i_d - 1}$ is a $W_S$-elementary tower with $d - 1$ $W$-type steps.

Since every step of $G$ above $F_{i_d}$ is algebraic, exponential, or logarithmic, $G$ is a Liouvillian extension of $F_{i_d}$ with constant field $\mathbb{C}$, and so is $G(E_1(y), \dots, E_k(y)) \subseteq \mathcal{M}$. Applying Rosenlicht's Proposition (1969, p. 21) over $F_{i_d}$ to the $k$ exponential pairs $(E_i(y), N_{i-1}(y))$ ($1 \le i \le k$, with $E_k(y) = x/y$ and $x \in F_{i_d}$, so $F_{i_d}(z_*) = F_{i_d}(y_*) = F_{i_d}(y, E_1(y), \dots, E_k(y))$) gives **$y \in \overline{F_{i_d}}$**.

By minimality of $d$, **$y \notin \overline{F}$** (otherwise $F(y)$ would be a $W_S$-elementary tower containing $y$ with $d - 1$ $W$-type steps). By Theorem 2.3, $F$ is pair-saturated with $r := \operatorname{trdeg}_{\mathbb{C}(x)} F$ pairs $(z_1, y_1), \dots, (z_r, y_r)$. Moreover, $\theta \notin \overline{F}$ (otherwise $F_{i_d} \subseteq \overline{F}$ by Theorem 1.2(1), contradicting $y \notin \overline{F}$), so $g$ is nonconstant. Combining the $r$ pairs of $F$ with the $m$ pairs $(N_j(\theta), \eta_{j+1})$ ($0 \le j \le m - 1$, $\eta_m := g/\theta$) gives $r + m$ pairs in $F_{i_d}$ whose additive slots are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$ (for $m = 1$, because $\theta \notin F$; for $m \ge 2$, by Lemma 2.2). By Ax's Theorem, $\operatorname{trdeg}_{\mathbb{C}} F_{i_d} = r + m + 1$, so **$\theta, \eta_1, \dots, \eta_{m-1}$ are algebraically independent over $F$**.

We now split on the sign of $k - m \ne 0$:

*Case 1: $k > m$.* Then $k \ge 2$, so by Theorem 2.4 ($y \notin \overline{F}$) we have $\operatorname{trdeg}_F F\langle y \rangle = k$. On the other hand, $F_{i_d}$ is a differential field and $y \in \overline{F_{i_d}}$, so $F\langle y \rangle \subseteq \overline{F_{i_d}}$ and $\operatorname{trdeg}_F F\langle y \rangle \le \operatorname{trdeg}_F F_{i_d} = m < k$, contradiction.

*Case 2: $k < m$ (so $m \ge 2$).* Since $F\langle y \rangle \subseteq \overline{F_{i_d}}$, Theorem 1.2(2) gives $E_1(y), \dots, E_{k-1}(y) \in \overline{F_{i_d}}$, and $E_k(y) = x/y \in \overline{F_{i_d}}$. Put $L := F_{i_d}(y, E_1(y), \dots, E_{k-1}(y)) \subseteq \overline{F_{i_d}}$, so $\operatorname{trdeg}_{\mathbb{C}} L = r + m + 1$. Consider the $r + m + k$ exponential pairs in $L$: the $r + m$ pairs of $F_{i_d}$ together with $(N_i(y), E_{i+1}(y))$ ($0 \le i \le k - 1$). By Ax's Theorem (1971, Theorem 3), the $\mathbb{Q}$-span of all $r + m + k$ additive slots modulo $\mathbb{C}$ has dimension at most $\operatorname{trdeg}_{\mathbb{C}} L - 1 = r + m$. Since the first $r + m$ slots are already $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$, each $N_i(y)$ ($0 \le i \le k - 1$) is a $\mathbb{Q}$-linear combination of them modulo $\mathbb{C}$:
$$N_i(y) = \sum_{j=0}^{m-1} q_{i,j} N_j(\theta) + \sum_{s=1}^r \lambda_{i,s} z_s + c_i = a_i + \sum_{j=0}^{m-1} q_{i,j}\,\theta\eta_j \qquad (0 \le i \le k - 1), \tag{3.1}$$
where $q_{i,j}, \lambda_{i,s} \in \mathbb{Q}$, $c_i \in \mathbb{C}$, and $a_i := \sum_{s=1}^r \lambda_{i,s} z_s + c_i \in F$ (with $\eta_0 := 1$).

Choose a positive integer $D$ clearing all denominators of $q_{i,j}$ and $\lambda_{i,s}$. Differentiating $D \cdot (3.1)$ shows that $E_{i+1}(y)^D \cdot \prod_{j=0}^{m-1} \eta_{j+1}^{-D q_{i,j}} \cdot \prod_{s=1}^r y_s^{-D \lambda_{i,s}}$ has zero logarithmic derivative, hence equals a nonzero constant $\gamma_i \in \mathbb{C}^\times$. Putting $\beta_i := \gamma_i \prod_{s=1}^r y_s^{D \lambda_{i,s}} \in F^\times$ and recalling $\eta_m = g/\theta$, we obtain the exact identities in the Laurent polynomial ring $R := F[\theta^{\pm 1}, \eta_1^{\pm 1}, \dots, \eta_{m-1}^{\pm 1}]$:
$$E_{i+1}(y)^D \;=\; \beta_i \cdot \left(\frac{g}{\theta}\right)^{D q_{i, m-1}} \cdot \prod_{j=0}^{m-2} \eta_{j+1}^{D q_{i,j}} \qquad (0 \le i \le k - 1). \tag{3.2}$$
Since $\theta, \eta_1, \dots, \eta_{m-1}$ are algebraically independent over $F$, the group of units of $R$ is $R^\times = \{c\,\theta^{e_0}\eta_1^{e_1}\cdots\eta_{m-1}^{e_{m-1}} : c \in F^\times,\ e_j \in \mathbb{Z}\}$, and a polynomial in $F[\theta, \eta_1, \dots, \eta_{m-1}]$ lies in $R^\times$ if and only if it is a single monomial.

Take $i = k - 1$ in (3.2), where $E_k(y) = x/y$ ($x \in F^\times$):
$$y^D \;=\; x^D \beta_{k-1}^{-1} g^{-D q_{k-1, m-1}} \cdot \theta^{D q_{k-1, m-1}} \cdot \prod_{j=0}^{m-2} \eta_{j+1}^{-D q_{k-1,j}} \;\in\; R^\times. \tag{3.3}$$
Since $y = N_0(y) = a_0 + \sum_{j=0}^{m-1} q_{0,j} \theta\eta_j \in F[\theta, \eta_1, \dots, \eta_{m-1}]$ has $y^D \in R^\times$ and $y \notin F$, $y$ must be a single nonconstant monomial: there is a **unique** $p \in \{0, \dots, m-1\}$ with $q_{0,p} \ne 0$, $a_0 = 0$, $q_{0,j} = 0$ ($j \ne p$), and $y = q_{0,p}\,\theta\eta_p$. Comparing the $\theta$-exponent in (3.3) yields $D = D q_{k-1, m-1}$, i.e., $q_{k-1, m-1} = 1$.

- *Subcase $k = 1$:* Then $q_{0, m-1} = q_{k-1, m-1} = 1$, forcing $p = m - 1$ and $y = \theta\eta_{m-1}$. The $\eta_{m-1}$-exponent of $y^D$ on the LHS of (3.3) is $D > 0$, whereas on the RHS it is $-D q_{0, m-2} = 0$ (since $m \ge 2$ implies $m - 2 \ne m - 1 = p$), contradiction.
- *Subcase $k \ge 2$:* Take $i = 0$ in (3.2), where $E_1(y) = N_1(y)/y$, and multiply by $y^D = q_{0,p}^D \theta^D \eta_p^D$:
  $$N_1(y)^D \;=\; q_{0,p}^D \beta_0 \cdot \theta^D \eta_p^D \cdot \begin{cases} \eta_{p+1}^{D q_{0,p}} & \text{if } p < m - 1, \\ (g/\theta)^{D q_{0, m-1}} & \text{if } p = m - 1 \end{cases} \;\in\; R^\times. \tag{3.4}$$
  Hence $N_1(y) = a_1 + \sum_{j=0}^{m-1} q_{1,j} \theta\eta_j$ is also a single monomial (either $a_1 \in F^\times$ or $q_{1,r}\theta\eta_r$ for a unique $r$).
  - If $p = m - 1$: the RHS of (3.4) has $\eta_{m-1}$-exponent $D \ne 0$, forcing $N_1(y) = q_{1,m-1}\theta\eta_{m-1}$, whose $D$-th power has $\theta$-exponent $D$; comparing $\theta$-exponents gives $D = D(1 - q_{0,m-1}) \implies q_{0,m-1} = 0$, contradicting $q_{0,p} \ne 0$.
  - If $1 \le p \le m - 2$: the RHS of (3.4) involves two distinct $\eta$-variables ($\eta_p$ with exponent $D \ne 0$ and $\eta_{p+1}$ with exponent $D q_{0,p} \ne 0$), impossible because every monomial in $N_1(y)$ involves at most one $\eta$-variable.
  - If $p = 0$: then $\eta_0 = 1$, $p + 1 = 1 \le m - 1$, and the RHS of (3.4) is $q_{0,0}^D \beta_0\,\theta^D \eta_1^{D q_{0,0}}$ ($q_{0,0} \ne 0$). The unique monomial in $N_1(y)$ involving $\eta_1$ is $q_{1,1}\theta\eta_1$, whose $D$-th power has $\eta_1$-exponent $D$; hence $D q_{0,0} = D$, i.e., $q_{0,0} = 1$, so $y = \theta$. Therefore $x = N_k(y) = N_k(\theta) = \theta\eta_k$, and since $1 \le k \le m - 1$, this gives a nontrivial algebraic relation $\theta\eta_k = x \in F^\times$ among $\theta, \eta_1, \dots, \eta_{m-1}$ over $F$, contradiction!

This proves (1): $W_k \notin \mathcal{E}(W_S)$, and hence $W_k \notin \overline{F}$ for every $W_S$-elementary field $F$ (since algebraic steps are allowed in $W_S$-towers).

For (2), if $W_k$ lay in a Liouvillian extension $L$ of a $W_S$-elementary field $F$ with constant field $\mathbb{C}$, then Rosenlicht's Proposition (1969, p. 21) applied over $F$ to the $k$ pairs $(E_i(W_k), N_{i-1}(W_k))$ in $L(E_1(W_k), \dots, E_k(W_k))$ would give $W_k \in \overline{F}$, contradicting (1). $\blacksquare$

**Corollary 3.2 (Full Differential Order Persistence — answers Q1) `[PROVED]`.** *For every $S \subseteq \mathbb{Z}_{\ge 1}$, every $k \in \mathbb{Z}_{\ge 1} \setminus S$, and every $W_S$-elementary field $F \subseteq \mathcal{M}$ over $\mathbb{C}(x)$,*
$$\operatorname{trdeg}_F F\langle W_k \rangle = k.$$
*In particular, over every $W$-elementary field $F \subset \mathcal{E}(W)$ and for every $n \ge 2$, $W_n$ satisfies no nontrivial algebraic differential equation of order $\le n - 1$ over $F$.*

*Proof.* By Theorem 3.1(1), $W_k \notin \overline{F}$. For $k \ge 2$, Theorem 2.4 gives $\operatorname{trdeg}_F F\langle W_k \rangle = k$. For $k = 1$, $W_1 \notin \overline{F}$ and $W_1' = W_1/(x(1+W_1)) \in F(W_1)$ give $\operatorname{trdeg}_F F\langle W_1 \rangle = 1$. $\blacksquare$

**Corollary 3.3 (Boolean Lattice Stratification & Super-Root Hierarchy — answers Q2) `[PROVED]`.**
1. *For any two subsets $S, T \subseteq \mathbb{Z}_{\ge 1}$,*
   $$\mathcal{E}(W_S) \subseteq \mathcal{E}(W_T) \;\Longleftrightarrow\; S \subseteq T.$$
   *Thus $S \mapsto \mathcal{E}(W_S)$ embeds the full power set $\mathcal{P}(\mathbb{Z}_{\ge 1})$ order-isomorphically into the lattice of differential subfields between $\mathcal{E}$ and $\operatorname{ecl}(\mathbb{C}(x))$.*
2. *In particular, the cumulative hierarchy is strictly ascending at every step:*
   $$\mathcal{E} \;\subsetneq\; \mathcal{E}(W_1) \;\subsetneq\; \mathcal{E}(W_1, W_2) \;\subsetneq\; \mathcal{E}(W_1, W_2, W_3) \;\subsetneq\; \cdots \;\subsetneq\; \operatorname{ecl}(\mathbb{C}(x)),$$
   *and the single-generator classes $\mathcal{E}(W_k)$ ($k \ge 1$) are mutually incomparable.*
3. *For the super-roots $\mathrm{sroot}_h = \exp \circ W_{h-1} \circ \ln$ ($h \ge 2$): $\mathrm{sroot}_h \notin \mathcal{E}(\{\mathrm{sroot}_m : m \ge 2,\ m \ne h\})$. In particular, $\mathrm{sroot}_h \notin \mathcal{E}(W_1)$ (so $\ell(h) \ge 2$) for every finite $h \ge 3$.*

*Proof.* (1) If $S \subseteq T$, then $\mathcal{E}(W_S) \subseteq \mathcal{E}(W_T)$ by definition. Conversely, if $k \in S \setminus T$, then $W_k \in \mathcal{E}(W_S) \setminus \mathcal{E}(W_T)$ by Theorem 3.1(1). (2) Immediate from (1) and $\mathcal{E}(W_S) \subseteq \operatorname{ecl}(\mathbb{C}(x))$ (§0.1). (3) Since $\exp, \ln \in \mathcal{E}$ are mutual inverses, $\mathrm{sroot}_h \in \mathcal{E}(W_S) \iff W_{h-1} \in \mathcal{E}(W_S)$ for every $S$. $\blacksquare$

---

## 4. Liouville Descent Past $W_m$-Steps and Non-Integrability (Theorem E — answers Q3)

**Theorem 4.1 (Liouville Descent Past $W_m$-Steps) `[PROVED]`.** *Let $T \subseteq S \subseteq \mathbb{Z}_{\ge 1}$, let $F_0 \subseteq \mathcal{M}$ be a $W_T$-elementary field over $\mathbb{C}(x)$, and let $f \in F_0$. If there exists $I \in \mathcal{E}(W_S)$ with $I' = f$, then $f$ already has an elementary antiderivative over $F_0$; explicitly, there exist $v \in F_0$, $u_1, \dots, u_q \in F_0^\times$, and $c_1, \dots, c_q \in \mathbb{C}$ such that*
$$f = v' + \sum_{j=1}^q c_j \frac{u_j'}{u_j}. \tag{4.1}$$

*Proof.* Let $G_1$ be a $W_S$-elementary tower over $\mathbb{C}(x)$ containing $I$. By ascent (each generator of $G_1$ satisfies the same algebraic, exp, log, or $W_m$ relation over the compositum), $G := F_0 \cdot G_1$ is a $W_S$-elementary tower over $F_0$ containing $I$. By Theorem 2.3 (applied first to $F_0$ over $\mathbb{C}(x)$, showing $F_0$ is pair-saturated, and then to $G$ over $F_0$), $G$ admits a $W_S$-elementary presentation $F_0 \subset F_1 \subset \dots \subset F_L = G$ over $F_0$ such that at every $W_m$-step $F_i = F_{i-1}(\theta, \eta_1, \dots, \eta_{m-1})$, the generators $\theta, \eta_1, \dots, \eta_{m-1}$ are **algebraically independent over $F_{i-1}$**.

We prove by backward induction on $i = L, L-1, \dots, 0$ that $f$ satisfies a Liouville representation (4.1) with $v \in F_i$ and $u_1, \dots, u_q \in F_i^\times$. The base case $i = L$ holds with $v = I \in F_L$ and $q = 0$.

Assume (4.1) holds in $F_i$ ($i \ge 1$), and put $K := F_{i-1}$. We descend (4.1) to $K$ according to the type of step $F_i / K$:

- *Algebraic step ($[F_i : K] = d < \infty$):* Apply $\frac{1}{d}\operatorname{Tr}_{F_i/K}$ to (4.1). Since $f \in K$, $\operatorname{Tr}(f) = d f$, $\operatorname{Tr}(v') = (\operatorname{Tr}(v))'$, and $\operatorname{Tr}(u_j'/u_j) = (\operatorname{Nm}_{F_i/K}(u_j))'/\operatorname{Nm}_{F_i/K}(u_j)$, giving (4.1) in $K$.
- *Exponential or logarithmic step ($F_i = K(\theta)$):* Inside $\mathcal{M}$, the element $J := v + \sum_{j=1}^q c_j \ln u_j$ lies in the elementary extension $K(\theta, \ln u_1, \dots, \ln u_q)$ of $K$ (with constant field $\mathbb{C}$) and satisfies $J' = f \in K$. By Liouville's Theorem (Rosenlicht 1972, p. 968), $f$ admits a representation (4.1) in $K$.
- *$W_m$-step ($F_i = K(\theta, \eta_1, \dots, \eta_{m-1})$, $N_m(\theta) = g \in K^\times$, $m \in S$):* By construction, $\theta, \eta_1, \dots, \eta_{m-1}$ are algebraically independent over $K$; in particular $g$ is nonconstant, so $c := g'/g \in K^\times$. Put
  $$K' := \begin{cases} K & (m = 1), \\ K(\theta, \eta_1, \dots, \eta_{m-2}) & (m \ge 2), \end{cases} \qquad \mathbb{C}' := \begin{cases} \mathbb{C} & (m = 1), \\ \mathbb{C}(\theta, \eta_1, \dots, \eta_{m-2}) & (m \ge 2), \end{cases} \qquad s := \begin{cases} \theta^{-1} & (m = 1), \\ \eta_{m-1}^{-1} & (m \ge 2), \end{cases}$$
  so $F_i = K'(s) \subset K'((s))$. Let $\partial_K : K' \to K'$ denote the derivation differentiating only the $K$-coefficients of rational functions in $\theta, \eta_1, \dots, \eta_{m-2}$ (so $\partial_K = '$ when $m = 1$, and $\partial_K(\theta) = \partial_K(\eta_j) = 0$ for $1 \le j \le m - 2$). We verify $\ker(\partial_K) = \mathbb{C}'$: if $P/Q \in K'$ ($P, Q \in K[\theta, \dots, \eta_{m-2}]$ coprime, $Q$ monic in lexicographic order) has $\partial_K(P/Q) = 0$, then $P^D Q = P Q^D$, so $Q \mid Q^D$; since $Q$ is monic, $Q^D$ has strictly smaller leading monomial, forcing $Q^D = 0$ and $P^D = 0$, hence $P/Q \in \mathbb{C}'$.

  Compute the $s$-adic expansion of $D = '$ on $K'((s))$:
  - When $m = 1$: $D(s) = -c s^2/(1 + s) = c \sum_{r=2}^\infty (-1)^{r-1} s^r$ ($\psi_r := (-1)^{r-1} \in \mathbb{C}'$, and $\Delta_r := 0$).
  - When $m \ge 2$: $R_m = 1 + \theta R_{m-1} s^{-1} = s^{-1}(\theta R_{m-1} + s)$ with $R_{m-1} \in \mathbb{Z}[\theta, \eta_1, \dots, \eta_{m-2}] \setminus \{0\} \subset \mathbb{C}'$. Hence
    $$\theta' = \frac{c\theta s}{\theta R_{m-1} + s} = c \sum_{r=1}^\infty \phi_{0,r} s^r, \qquad \eta_j' = \eta_j \eta_{j-1} R_{j-1} \theta' = c \sum_{r=1}^\infty \phi_{j,r} s^r \quad (1 \le j \le m - 2),$$
    $$s' = -s \eta_{m-2} R_{m-2} \theta' = c \sum_{r=2}^\infty \psi_r s^r,$$
    where every $\phi_{j,r}, \psi_r \in \mathbb{Q}(\theta, \eta_1, \dots, \eta_{m-2}) \subset \mathbb{C}'$.

  Thus for every $a \in K'$, $D(a) = \partial_K(a) + c \sum_{r=1}^\infty \Delta_r(a) s^r$, where each $\Delta_r := \phi_{0,r}\frac{\partial}{\partial \theta} + \sum_{j=1}^{m-2} \phi_{j,r}\frac{\partial}{\partial \eta_j}$ is a $K$-linear derivation on $K'$ mapping $\mathbb{C}' \to \mathbb{C}'$, and $D(s^k) = k c \sum_{r=2}^\infty \psi_r s^{k+r-1}$.

  Now expand (4.1) in $K'((s))$. Each $u_j \in K'(s)^\times$ writes $u_j = s^{n_j}(\alpha_{j,0} + O(s))$ with $\alpha_{j,0} \in (K')^\times$, so
  $$\frac{D(u_j)}{u_j} = n_j \frac{D(s)}{s} + \frac{D(\alpha_{j,0} + O(s))}{\alpha_{j,0} + O(s)} = \frac{\partial_K(\alpha_{j,0})}{\alpha_{j,0}} + O(s) \;\in\; K'[[s]].$$
  Since $f \in K \subset K'[[s]]$, (4.1) forces $v' \in K'[[s]]$. Write $v = \sum_{k \ge -N} a_k s^k \in K'((s))$ ($N \ge 0$, $a_k \in K'$). For every $j \in \{-N, \dots, 0\}$, the $s^j$-coefficient of $v'$ is
  $$[s^j](v') = \partial_K(a_j) + c \sum_{k=-N}^{j-1} \Bigl(\Delta_{j-k}(a_k) + k\,\psi_{j-k+1}\,a_k\Bigr), \tag{4.2}$$
  and $[s^j](v') = 0$ for all $-N \le j \le -1$. Split into two cases on $K$:
  - *Case I: there exists $L \in K$ with $L' = c$.* We show by induction on $j = -N, \dots, -1$ that $a_j \in \mathbb{C}'[L]$. For $j = -N$, (4.2) gives $\partial_K(a_{-N}) = 0 \implies a_{-N} \in \mathbb{C}' \subset \mathbb{C}'[L]$. If $a_k \in \mathbb{C}'[L]$ for all $k < j$ ($j \le -1$), then because $\Delta_r$ is $K$-linear (so $\Delta_r(L) = 0$) and preserves $\mathbb{C}'$, the sum in (4.2) equals $Q_j(L)$ for some $Q_j(T) \in \mathbb{C}'[T]$. Choosing a formal antiderivative $\widetilde{Q}_j(T) \in \mathbb{C}'[T]$ gives $\partial_K(a_j + \widetilde{Q}_j(L)) = \partial_K(a_j) + c Q_j(L) = 0$, so $a_j \in \mathbb{C}'[L]$. At $j = 0$, the sum in (4.2) likewise equals $H(L)$ for some $H(T) \in \mathbb{C}'[T]$, so $[s^0](v') = \partial_K(a_0 + \widetilde{H}(L))$ with $w_0 := a_0 + \widetilde{H}(L) \in K'$. Thus comparing $s^0$-coefficients in (4.1) yields
    $$f = \partial_K(w_0) + \sum_{j=1}^q c_j \frac{\partial_K(\alpha_{j,0})}{\alpha_{j,0}} \qquad \text{in } K'. \tag{4.3a}$$
  - *Case II: no $L \in K$ satisfies $L' = c$.* We show by induction on $j = -N, \dots, -1$ that $a_j \in \mathbb{C}'$. Base $j = -N$ is immediate. Assuming $a_k \in \mathbb{C}'$ for all $k < j$ ($j \le -1$), the sum in (4.2) is an element $h_j \in \mathbb{C}'$, and $\partial_K(a_j) = -c\,h_j$. If $h_j \ne 0$, pick $p_0 \in \mathbb{C}^{m-1}$ (empty tuple if $m = 1$) at which the denominators of $a_j, h_j$ and the numerator of $h_j$ do not vanish (possible since $\mathbb{C}$ is infinite); because $p_0$ has constant coordinates, evaluation at $p_0$ commutes with $\partial_K$ and gives $\bigl(a_j(p_0)\bigr)' = -c\,h_j(p_0)$, so $L := -a_j(p_0)/h_j(p_0) \in K$ satisfies $L' = c$, contradicting Case II! Hence $h_j = 0$, so $\partial_K(a_j) = 0$ and $a_j \in \mathbb{C}'$. At $j = 0$, the sum in (4.2) is $h_0 \in \mathbb{C}'$, and comparing $s^0$-coefficients in (4.1) yields
    $$f = \partial_K(a_0) + h_0\,\frac{g'}{g} + \sum_{j=1}^q c_j \frac{\partial_K(\alpha_{j,0})}{\alpha_{j,0}} \qquad \text{in } K'. \tag{4.3b}$$

  Finally, pick a single point $p_0 \in \mathbb{C}^{m-1}$ avoiding the finitely many denominators of $w_0$ (or $a_0$), $h_0$, and the numerators and denominators of $\alpha_{1,0}, \dots, \alpha_{q,0}$. Evaluating (4.3a) or (4.3b) at $p_0$ commutes with $\partial_K$ (turning $\partial_K$ into $'$ on $K$) and produces a valid Liouville representation (4.1) of $f$ over $K$ (with $h_0(p_0) \in \mathbb{C}$ and $g \in K^\times$ in Case II).

This completes the backward induction down to $i = 0$, proving (4.1) in $F_0$. $\blacksquare$

**Corollary 4.2 (No new elementary integrals in $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$) `[PROVED]`.** *For every elementary function $f \in \mathcal{E}$,*
$$\int f\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) \;\Longleftrightarrow\; \int f\,dx \in \mathcal{E}.$$
*In particular, classical non-elementary integrals such as $\int e^{x^2}\,dx$, $\int \frac{e^x}{x}\,dx$, and $\int \frac{dx}{\ln x}$ lie outside $\mathcal{E}(W_S)$ for every $S \subseteq \mathbb{Z}_{\ge 1}$.*

*Proof.* Apply Theorem 4.1 with $T = \varnothing$ and $F_0 \subset \mathcal{E}$ an elementary tower containing $f$: if $f = v' + \sum c_j u_j'/u_j$ in $F_0$, then $v + \sum c_j \ln u_j \in \mathcal{E}$ is an elementary antiderivative of $f$. $\blacksquare$

**Theorem 4.3 (Non-integrability of $N_n$ for all $n \ge 2$) `[PROVED]`.** *For every integer $n \ge 2$, $\int N_n(t)\,dt \notin \mathcal{E}$, and hence $\int N_n(t)\,dt \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$.*

*Proof.* Fix $n \ge 2$. Recall $N_n(t) = t E_n(t)$, where $E_n$ is transcendental over $B_{n-1} = \mathbb{C}(t, E_1, \dots, E_{n-1})$ with $E_n'/E_n = \dot{N}_{n-1} = E_{n-1} R_{n-1} \in B_{n-1}^\times$. If $\int N_n(t)\,dt \in \mathcal{E}$, then by Proposition 1.4 and Lemma 1.4a of `tower_integrals.md` (Liouville's criterion for an exponential monomial over $B_{n-1}$), there exists $a \in B_{n-1} = B_{n-2}(s)$ (where $s := E_{n-1}$, transcendental over $B_{n-2}$ with $s'/s = \dot{N}_{n-2} \in B_{n-2}^\times$, and $\gamma := R_{n-1} \in B_{n-2}^\times$) such that
$$a' + \gamma s a = t. \tag{4.4}$$
- *Case 1: $a \in B_{n-2}[s, s^{-1}]$.* Clearly $a \ne 0$. Write $a = \sum_{j=\mu}^d a_j s^j$ with $a_\mu \ne 0 \ne a_d$, $\mu \le d$. By Rosenlicht's Lemma (1972, pp. 966–967), $a' = \sum_j (a_j' + j\dot{N}_{n-2} a_j) s^j$ has $s$-degree $\le d$ and $s$-order $\ge \mu$, while $\gamma s a$ has $s$-degree $d + 1$ (leading coeff $\gamma a_d \ne 0$) and $s$-order $\mu + 1$. Comparing $s^{d+1}$ in (4.4) forces $d + 1 = 0$, i.e., $d = -1$, so $\mu \le -1 < 0$. Comparing $s^\mu$ then gives $(a_\mu s^\mu)' = 0$, contradicting Rosenlicht's Lemma ($a_\mu \ne 0$, $\mu \ne 0$, constants $\mathbb{C}$).
- *Case 2: $a \notin B_{n-2}[s, s^{-1}]$.* Choose a monic irreducible $p \in B_{n-2}[s]$ ($p \ne s$) with $v_p(a) = -m \le -1$. By Corollary 1.3 of `tower_integrals.md`, $v_p(a') = -(m+1) < -m \le v_p(\gamma s a)$, so $v_p(a' + \gamma s a) = -(m+1) \le -2 \ne 0 = v_p(t)$, contradiction.

Thus $\int N_n(t)\,dt \notin \mathcal{E}$. Corollary 4.2 then gives $\int N_n(t)\,dt \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$. $\blacksquare$

**Corollary 4.4 (Power-tower and $W_n$ antiderivatives — answers Q3) `[PROVED]`.** *For every integer $n \ge 2$ and every subset $S \subseteq \mathbb{Z}_{\ge 1}$:*
1. *$\int (x \uparrow\uparrow n)\,dx \notin \mathcal{E}(W_S)$ (in particular, $\int x^x\,dx, \int x^{x^x}\,dx, \dots \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$).*
2. *$\int W_n(x)\,dx \notin \mathcal{E}(W_S)$ — in sharp contrast to $n = 1$, where $\int W_1(x)\,dx = x\bigl(W_1(x) - 1 + W_1(x)^{-1}\bigr) \in \mathcal{E}(W_1)$.*

*Proof.* (1) By Theorem 1.10 of `tower_integrals.md`, $\int (x \uparrow\uparrow n)\,dx \notin \mathcal{E}$ for every $n \ge 2$; since $x \uparrow\uparrow n \in \mathcal{E}$, Corollary 4.2 yields $\int (x \uparrow\uparrow n)\,dx \notin \mathcal{E}(W_S)$.

(2) Suppose $I \in \mathcal{E}(W_S)$ satisfies $I'(x) = W_n(x)$. Put $T := S \cup \{n\}$; then $I, W_n \in \mathcal{E}(W_T)$, so $F(x) := x W_n(x) - I(x) \in \mathcal{E}(W_T)$ satisfies $F'(x) = x W_n'(x)$. Because $\mathcal{E}(W_T)$ is closed under precomposition with the elementary function $N_n(t)$ (§0.1), the germ $H(t) := F(N_n(t))$ lies in $\mathcal{E}(W_T)$ and satisfies
$$H'(t) = F'(N_n(t))\,\dot{N}_n(t) = N_n(t)\,W_n'(N_n(t))\,\dot{N}_n(t) = N_n(t),$$
contradicting Theorem 4.3. $\blacksquare$

---

## 5. Bridges to Construction A, Pointwise Transcendence, and Open Problems (Q4)

### 5.1 Bridge to Construction A's transcendence ladder (`paper3/sections/ladder.tex`)

For the rank-interpolating hyperoperation family $a[r]b$ of Construction A, `paper3/sections/ladder.tex` (Theorem `thm:ladder`, Definition `def:rankclosed`) proves that the class $\mathcal{K}_r$ of rank-$r$ closed forms satisfies
$$\mathcal{K}_1 = \mathcal{E}, \qquad \mathcal{K}_r = \mathcal{E}(W_1) \quad \text{for every } r \in (1, 3].$$
Combined with Corollary 3.3 and Corollary 4.4:
- Every finite super-root $\mathrm{sroot}_h$ ($h \ge 3$) lies strictly outside $\mathcal{K}_3 = \mathcal{E}(W_1)$, and retains full differential order $h - 1$ over every subfield of $\mathcal{K}_3$.
- Any positive resolution of the open problem $\mathrm{sroot}_3 \in \mathcal{K}_4$ (where $\mathcal{K}_4$ adjoins the Koenigs/Abel linearization coordinates of rank $4$) immediately establishes the strict separation $\mathcal{K}_3 \subsetneq \mathcal{K}_4$.
- Every non-elementary power-tower integral $\int (x\uparrow\uparrow n)\,dx$ ($n \ge 2$) and every higher super-root integral $\int W_n(x)\,dx$ ($n \ge 2$) lies outside $\mathcal{K}_3 = \mathcal{E}(W_1)$ (and indeed outside the entire hierarchy $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$).

### 5.2 Functional vs. pointwise/arithmetic transcendence

| Setting | Engine | Status | Representative results in this program |
|---|---|---|---|
| **Functional (differential fields)** | **Ax (1971)** Thm. 3 + **Rosenlicht (1969, 1972)** | **Unconditional** | Exact order $n$ of $W_n$ (Thm. 1.2); all-or-nothing order dichotomy (Thm. 2.4); $W_k \notin \mathcal{E}(W_S)$ for $k \notin S$ and Boolean lattice embedding $\mathcal{P}(\mathbb{Z}_{\ge 1}) \hookrightarrow [\mathcal{E}, \operatorname{ecl}(\mathbb{C}(x))]$ (Thm. 3.1, Cor. 3.3); Liouville descent past $W_m$-steps and $\int (x\uparrow\uparrow n)\,dx, \int W_n\,dx \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for $n \ge 2$ (Thm. 4.1, Cor. 4.4). |
| **Pointwise (unconditional, single values)** | **Hermite–Lindemann** (1873/1882) & **Baker** (1966) (`Transcendence.lean`) | **Unconditional** (formalized modulo HL/Baker hypotheses) | $W_0(a)$, $e_q = W(\alpha_q)/\alpha_q$, $A_q(a,b)$ off $a+b=ab$, $M_q(a,c)$ off $M = ca = a^c$ (including $T_q(2,3) = M_q(2,4)$), $q^*(a)$, and fixed points $L$ of $b \mapsto M_q(a,b)$ ($a \ne 1$) are transcendental at algebraic data. |
| **Pointwise (unconditional, disjunctions)** | **Roy's Strong Six Exponentials** (1992) (`GSRoute.lean`) | **Unconditional** (formalized modulo Roy hypothesis) | Three-base and two-base transcendence disjunctions for $M_q(a_i, t)$; the $\pi$-tower disjunction ($\pi^\pi, \pi^{\pi^\pi}, M_q(a, \ln\pi)$); uniqueness of any algebraic exception on $q_-(a)$. |
| **Pointwise (conditional)** | **Schanuel's Conjecture** (`SchanuelRoute.lean`, `PiTower.lean`) | **Conditional on Schanuel** | $\pi^\pi$, $e^{-1}-\ln a$, $q_-(a)$, $a_+(q)$, Koenigs multiplier $\lambda$, and $T_q(a,3)$ for all algebraic $a \ne 1$. The counting engine `schanuel_bound` ($n$ $\mathbb{Q}$-independent exponents algebraic over $\mathbb{Q}[S] \implies n \le |S|$) is the exact arithmetic analogue of the Ax transcendence-degree count powering Theorems 2.3–3.1. |

### 5.3 Open problems `[OPEN]`

1. **Strictness inside $\operatorname{ecl}(\mathbb{C}(x))$:** Is $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) = \bigcup_{S \subseteq \mathbb{Z}_{\ge 1}} \mathcal{E}(W_S)$ strictly contained in $\operatorname{ecl}(\mathbb{C}(x))$? For instance, does the germ $y(x)$ solving $e^{e^y} + y = x$ lie outside $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$?
2. **Exponential transcendence of $\int (x\uparrow\uparrow n)\,dx$ and $\int W_n(x)\,dx$:** Corollary 4.4 proves these antiderivatives lie outside $\mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ for all $n \ge 2$. Do they also lie outside the full exponentially algebraic closure $\operatorname{ecl}(\mathbb{C}(x))$? (Compare Jaoui–Kirby 2025, `arXiv:2510.26248`, which establishes exponential transcendence results for indefinite integrals involving $W_1$.)
3. **The deformed sophomore's dream integrand:** For $q \in (0,1)$, is $\int M_q(x,x)\,dx$ elementary, or in $\mathcal{E}(W)$? By Theorem 4.1 applied to $F_0 = \mathbb{C}(x, \ln x, x^x, e^{\alpha x^2}, \theta)$ ($\theta = \alpha M_q(x,x)$), $\int M_q(x,x)\,dx \in \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$ holds if and only if $M_q(x,x)$ admits a Liouville representation $v' + \sum c_j u_j'/u_j$ inside $F_0$ itself; deciding the latter remains open (`tower_integrals.md` §1.5).
4. **Degree of the extension $[\mathbb{C}(t, E_1, \dots, E_n) : \mathbb{C}\langle N_n \rangle]$:** Theorem 1.2 proves this degree is finite for all $n \ge 1$ (and equals $1$ at $n = 1$). Is $\mathbb{C}\langle N_n \rangle = \mathbb{C}(t, E_1, \dots, E_n)$ for all $n \ge 2$, or is it a proper subfield of finite degree?
5. **Super-roots and rank $4$:** Does $\mathrm{sroot}_3$ lie in $\mathcal{K}_4$ (the rank-$4$ closed forms of Construction A)? By Corollary 3.3, an affirmative answer implies $\mathcal{K}_3 \subsetneq \mathcal{K}_4$.
