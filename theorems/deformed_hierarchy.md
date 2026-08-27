# The deformed factorial hierarchy $\mathfrak F^{[k]}_q$: at level $k$, order $k$ fails and order $k+1$ selects

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** e7b9c425 · **Date:** 2026-08-26 · **Sources:** `theorems/deformed_factorial.md`
(§0 conventions, §3 Theorem F and the verbatim Marichal–Zenaïdi Theorem 1.4, §4 Prop. G, §5
Prop. H), `research/prior_art_round2.md` Part A, `paper2/sections/main.tex`, `paper2/refs.bib`
· **Numerics:** `tests/test_deformed_hierarchy.py` (mpmath/sympy, 30 digits) · **Status
legend:** **[PROVED]** = proved in full here; **[CITED]** = reduced to a named external theorem
quoted verbatim and available in the repository; **[CITED-unverified]** = attributed to a source
whose page I could **not** open, and on which nothing below depends; **[NUMERICAL]** = test file
only; **[OPEN]**.

**Referee round 1 (2026-08-26).** `theorems/deformed_hierarchy_REFEREE.md` (adversarial pass,
with independent re-derivations in `scratch/ref_hier_1..11.py`): **"sound; ready for paper 2
after fixes 1–5"; no false statement found**, the Sign Lemma and the whole order count confirmed
independently. One real logical gap — the $q=1$ minimality (Theorem D(b)) was proved only for
order $k-1$, not for every order $\le k-1$ — is repaired here by Lemma 5.1; one misapplied
logarithm in Lemma 2.1 is repaired; the wrong-order trap (Remark 3.2), the non-globality of the
impostor's lower-order convexity for $j<k$ (Remark B.2), the $q=0$ non-strictness (§5.2) and the
$\zeta$-identity proof of Lemma 2.3(d) are all now in the text. This revision addresses referee
items 1–8, 10, 11.

**A note on labels, for the merge into paper 2.** This file and `theorems/deformed_factorial.md`
independently use the labels "Definition 0.4", "Lemma 1.1", "Lemma 2.1", "Proposition 6.1".
Every cross-reference here is file-qualified (`deformed_factorial.md` Lemma 2.1, etc.), but a
merge into `paper2/sections/` **must renumber**, or the collisions become silent errors. The
level-$k$ statements of this file map onto the level-$1$ statements of that one as: Thm. A
$\leftrightarrow$ Thm. F, Thm. B $\leftrightarrow$ Prop. G, Cor. B.1 $\leftrightarrow$ Cor. G.1,
Rem. B.2 $\leftrightarrow$ Rem. G.2, Prop. C $\leftrightarrow$ Prop. H, Prop. C.1
$\leftrightarrow$ Prop. H.4, Rem. 3.2 $\leftrightarrow$ Rem. 3.4, Lem. 1.1 $\leftrightarrow$
Lem. 2.1, Cor. 2.4 $\leftrightarrow$ Lem. 2.2, Props. 6.1–6.2 $\leftrightarrow$ Props. 1.3–1.4.

**Status in one paragraph.** The hierarchy is defined (§0), the two closed forms $P_k$ and $L_k$
are derived and proved (§0.4–§0.6), the order count is exact at every level (§1), the sign of
every high derivative of the iterated log-gamma is determined (§2, the technical core), and the
two halves of the phenomenon are proved: **Theorem A** (order $k+1$ selects $\mathfrak F^{[k]}_q$,
by Marichal–Zenaïdi at $p=k+1$) and **Theorem B** (order $k$ does not, with an explicit impostor
and the window $\varepsilon\le(1-q)/(2\pi)^{k+1}$). §5 proves the classical endpoint $q=1$ from
the same engine at $p=k$, which gives the **order-shift theorem**: the deformation raises the
least selecting order by exactly one, at every level of the hierarchy. §6 is numerics only.

**One correction to the card, stated up front.** Card e7b9c425's *title* is right and its
*body* is off by one. Writing $f_{k+1}$ for the coordinate of the level-$(k+1)$ object, the card
asserts "(a) $f_{k+1}$ is the unique eventually $(k+1)$-convex-or-concave solution of $\Delta
f=G^{[k]}$" while simultaneously computing, correctly, that "$\Delta^{k+1}$ of the polynomial
part is a nonzero constant $(1-q)$ and $\Delta^{k+2}\to0$". Those two are incompatible:
Marichal–Zenaïdi need $\Delta^p g\to\mathbf0$, and $\Delta^{k+1}G^{[k]}\to1-q\neq0$, so the
selecting order for $\Delta f=G^{[k]}$ is $k+2$, not $k+1$. Everything below is therefore
indexed by the **level** $k\ge1$ of the object $\mathfrak F^{[k]}_q$, whose Krull equation is
$\Delta f_k=G^{[k-1]}$ and whose least selecting order is $k+1$ — which is exactly what the
card's title says. At $k=1$ every statement below degenerates to the corresponding statement of
`theorems/deformed_factorial.md`; that is the standing consistency check.

**Honesty about novelty.** The uniqueness engine is again *not* ours: it is Marichal–Zenaïdi's
Theorem 1.4 [marichal2024] at order $p=k+1$, quoted verbatim in `theorems/deformed_factorial.md`
§3.1 and in `paper2/sections/main.tex`. The *classical* hierarchy — iterated sums of $\ln$,
Barnes' $G$, the Barnes/Vignéras multiple gamma functions, and their characterization at
successive orders of convexity — is classical; Rassias–Trif [rassias2007] is the order-$2$
multiplicative case for Barnes' $G$. What is new here is (i) the deformed hierarchy
$\mathfrak F^{[k]}_q$ itself, (ii) the exact order count at every level with the deficiency
$1-q$ appearing at exactly one order lower than in the classical case, (iii) the Sign Lemma
§2.2 with its explicit series, and (iv) the impostor family with the window
$(1-q)/(2\pi)^{k+1}$ and hence the **order-shift theorem** §5.3. As at level $1$, the
phenomenon "order $p$ fails, order $p+1$ selects" is itself precedented (Moak 1980
**[CITED]** — Thms 1 and 2, conditions verified at theorem-number granularity via
El-Guindy–Mansour, arXiv:1309.4585, p. 2; the *Aequationes* full text was not obtained, see
`literature/citation_verification.md` §3; MZ book
Remark 10.3, verbatim there — see `theorems/deformed_factorial.md` Remark G.3); what is new is the family in
which it happens at every level of a ladder, and the fact that the shift is *uniform in $k$*.

---

## 0. The hierarchy, its two closed forms, and the unit shift

Throughout $q\in(0,1)$ is fixed; $q=0$ and $q=1$ occur only as endpoints and are always flagged.
All notation of `theorems/deformed_factorial.md` §0 is in force:
$$\alpha=\tfrac{1-q}q,\quad\Phi_q(x)=(1-q)x+q\ln x,\quad
A_q(a,b)=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr),\quad e_q=\Phi_q^{-1}(0)=\tfrac{W(\alpha)}\alpha,$$
$\Delta u(x)=u(x+1)-u(x)$, and $p$-convexity is Definition 0.4 there: for $u\in C^{p+1}$ on an
open interval, $u$ is $p$-convex iff $u^{(p+1)}\ge0$, $p$-concave iff $u^{(p+1)}\le0$;
*eventually* $p$-convex means $p$-convex on some $[B,\infty)$.

**Definition 0.1 (the hierarchy).** Put $\mathfrak F^{[0]}_q(x):=x$ on $(-1,\infty)$ — the
identity level — and, for $k\ge1$ and integers $n\ge1$,
$$\mathfrak F^{[k]}_q(n):=\operatorname{Fold}_{A_q}\bigl(\mathfrak F^{[k-1]}_q(1),\dots,
\mathfrak F^{[k-1]}_q(n)\bigr),\qquad \mathfrak F^{[k]}_q(0):=e_q\ \text{(empty fold)}.$$
So $\mathfrak F^{[1]}_q=\mathfrak F_q$ is the deformed factorial of `deformed_factorial.md`,
$\mathfrak F^{[2]}_q$ is its deformed superfactorial, and so on. Applying the isomorphism
$\Phi_q$ of Lemma 0.1 there turns the fold into a sum: with
$$G^{[k]}:=\Phi_q\circ\mathfrak F^{[k]}_q\quad\text{(\emph{generator coordinates})},\qquad
G^{[0]}=\Phi_q,$$
the definition reads $G^{[k]}(n)=\sum_{j=1}^nG^{[k-1]}(j)$, and the recurrence reads
$$\textbf{(R}_k\textbf{)}\qquad
\mathfrak F^{[k]}_q(x+1)=A_q\bigl(\mathfrak F^{[k]}_q(x),\ \mathfrak F^{[k-1]}_q(x+1)\bigr),
\qquad\textbf{(N)}\quad\mathfrak F^{[k]}_q(0)=e_q .$$
At $k=1$, $(\mathrm R_1)$ is literally $(\mathrm R)$ of Theorem F, since $\mathfrak
F^{[0]}_q(x+1)=x+1$.

**Definition 0.2 (the two halves).** The interpolant is *defined* by splitting $G^{[k]}$ into a
polynomial half and a log-gamma half, each of which is iterated separately:
$$\boxed{\ G^{[k]}(x)=(1-q)\,P_k(x)+q\,L_k(x),\qquad P_0(x)=x,\quad L_0(x)=\ln x,\ }$$
$$P_k(n)=\sum_{j\le n}P_{k-1}(j),\qquad L_k(n)=\sum_{j\le n}L_{k-1}(j)\qquad(n\in\mathbb N).$$
The point of §0.4–§0.6 is that both halves have closed forms valid for real $x$, so
$$\mathfrak F^{[k]}_q=\Phi_q^{-1}\circ G^{[k]}
=\tfrac1\alpha W\bigl(\alpha\,e^{L_k}e^{\alpha P_k}\bigr)$$
is a real-analytic function on $(-1,\infty)$, not merely a sequence. At $q=0$ it degenerates to
$P_k$ (the iterated triangular numbers), at $q=1$ to $e^{L_k}$ (the Barnes/multiple-gamma
hierarchy); the deformation interpolates them, level by level.

**Definition 0.3 (Krull's equation at level $k$; the unit shift).** Following Definition 0.3 of
`deformed_factorial.md` — *mind the shift, once and for all* — the coordinate of a solution
$\mathfrak F$ of $(\mathrm R_k)$ is
$$f:=\Phi_q\circ\mathfrak F(\cdot-1):(0,\infty)\to\mathbb R,\qquad\text{so}\qquad
f_k(x):=G^{[k]}(x-1)$$
is the coordinate of $\mathfrak F^{[k]}_q$. Transport (Lemma 1.1 there, verbatim, with
$\Phi_q(\mathfrak F^{[k-1]}_q(x))=G^{[k-1]}(x)$ in place of $\Phi_q(x)$) turns $(\mathrm R_k)$,
$(\mathrm N)$ into
$$\boxed{\ \textbf{(K}_k\textbf{)}\qquad\Delta f=G^{[k-1]}\ \text{ on }(0,\infty),\qquad f(1)=0.\ }$$
At $k=1$ this is $\Delta f=\Phi_q$, $f(1)=0$: equation (K) of `deformed_factorial.md`. Write
$$f_k=(1-q)\mathcal P_k+q\,\ell_k,\qquad \mathcal P_k(x):=P_k(x-1),\quad\ell_k(x):=L_k(x-1).$$

### 0.4 The polynomial half

**Lemma 0.4 (iterated triangular numbers).** **[PROVED; checked symbolically for $k\le3$,
numerics group 1]** For every $k\ge0$,
$$P_k(x)=\binom{x+k}{k+1}=\frac{x(x+1)\cdots(x+k)}{(k+1)!},\qquad
\mathcal P_k(x)=P_k(x-1)=\binom{x+k-1}{k+1},$$
a polynomial of degree $k+1$ with leading coefficient $1/(k+1)!$, and
$$\Delta P_k(x)=P_{k-1}(x+1)\ (k\ge1),\qquad \Delta^{j}P_k(x)=P_{k-j}(x+j)\ (0\le j\le k),$$
$$\Delta^{k+1}P_k\equiv1,\qquad\Delta^{k+2}P_k\equiv0,\qquad
\mathcal P_k^{(k+1)}\equiv1,\qquad\mathcal P_k^{(k+2)}\equiv0,\qquad P_k(0)=0 .$$
$P_1=T$ is the triangular numbers, $P_2(n)=\binom{n+2}3$ the tetrahedral numbers.

*Proof.* Induction on $k$; $P_0(x)=x=\binom x1$. Pascal's rule for the polynomial binomial
coefficient reads $\binom{y+1}{k+1}-\binom{y}{k+1}=\binom{y}{k}$ for all real $y$, so with $y=x+k$,
$\Delta\binom{x+k}{k+1}=\binom{x+k}{k}=P_{k-1}(x+1)$. Summing from $1$ to $n$ telescopes to
$\binom{n+k}{k+1}-\binom{k}{k+1}=\binom{n+k}{k+1}$, since $\binom k{k+1}=0$; so the closed form
satisfies the defining summation and $P_k(0)=\binom k{k+1}=0$. Iterating the difference rule $j$
times gives $\Delta^jP_k=P_{k-j}(\cdot+j)$ for $j\le k$, so $\Delta^{k+1}P_k=\Delta
P_0(\cdot+k)\equiv1$ and one more difference kills it. For the derivatives: $\mathcal P_k$ has
degree $k+1$ and leading coefficient $1/(k+1)!$, so $\mathcal
P_k^{(k+1)}=(k+1)!/(k+1)!=1$. $\blacksquare$

### 0.5 The log half: the $\lambda$-family

The iterated $\ln$ needs a real-variable interpolant. The right building blocks are the
*principal indefinite sums of $x^m\ln x$*, which are derivatives of the Hurwitz zeta function.

**Definition 0.5.** For an integer $m\ge0$ put $\ \lambda_m(x):=\zeta'(-m,x)-\zeta'(-m)$, where
$\zeta(s,x)$ is the Hurwitz zeta function and $'=\partial_s$.

**Lemma 0.6 ($\lambda$-calculus).** **[PROVED, modulo the standard analytic continuation of
$\zeta(s,x)$, CITED: DLMF §25.11; numerics group 2]** For $m\ge0$ and $x>0$:

1. $\Delta\lambda_m(x)=x^m\ln x$ and $\lambda_m(1)=0$; hence
   $\lambda_m(n+1)=\sum_{j=1}^nj^m\ln j$.
2. $\lambda_0=\ln\Gamma$ (Lerch: $\zeta'(0,x)=\ln\Gamma(x)-\frac12\ln2\pi$).
3. $\lambda_m$ is real-analytic on $(0,\infty)$, and for **$j\ge m+2$**
   $$\boxed{\ \lambda_m^{(j)}(x)=(-1)^{j+m}\,m!\,(j-m-1)!\ \zeta(j-m,x)\ }$$
   — in particular $\lambda_m^{(j)}$ has the constant sign $(-1)^{j+m}$ on $(0,\infty)$, is
   monotone, and $\lambda_m^{(j)}(x)=O\bigl(x^{m+1-j}\bigr)\to0$. For $0\le j\le m+1$ the
   formula fails (at $j=m+1$ its right side is the divergent $\zeta(1,x)$) and instead
   $\lambda_m^{(j)}(x)=O\bigl(x^{m+1-j}\ln^2(ex)\bigr)$, which is all that is ever used.
4. $\lambda_1(x)=(x-1)\ln\Gamma(x)-\ln G(x)$, $G$ Barnes' function. **[CITED + NUMERICAL]**
   (equivalent to Marichal–Zenaïdi, `mzbook2022`, eq. (10.12), p. 183, read at source;
   classically the Lerch–Barnes relation $\zeta'(-1,x)=\zeta'(-1)-\ln G(x)+(x-1)\ln\Gamma(x)$)
   **Verified numerically to $40$ digits, group 2.** Nothing below
   depends on it: it is used only to name $\ell_2$ and for the $q=1$ test.

*Proof.* (1) $\zeta(s,x)=x^{-s}+\zeta(s,x+1)$ gives, on differentiating in $s$ and setting
$s=-m$, $\ \zeta'(-m,x+1)-\zeta'(-m,x)=x^{m}\ln x$; and $\lambda_m(1)=0$ by construction.
(3) From $\partial_x\zeta(s,x)=-s\,\zeta(s+1,x)$ one gets
$\partial_x^{\,j}\zeta(s,x)=(-1)^j(s)_j\,\zeta(s+j,x)$ with $(s)_j=s(s+1)\cdots(s+j-1)$. Hence
$\partial_x^{\,j}\zeta'(s,x)=(-1)^j\bigl[\tfrac{d}{ds}(s)_j\cdot\zeta(s+j,x)+(s)_j\,
\zeta'(s+j,x)\bigr]$. For $j\ge m+1$ the factor $(s+m)$ occurs in $(s)_j$, so $(s)_j$
*vanishes* at $s=-m$ and only the first term survives:
$\lambda_m^{(j)}(x)=(-1)^j\prod_{0\le i\le j-1,\,i\ne m}(i-m)\cdot\zeta(j-m,x)
=(-1)^{j+m}m!\,(j-m-1)!\,\zeta(j-m,x)$, valid for $j\ge m+2$ where $\zeta(j-m,x)=\sum_{n\ge0}
(x+n)^{-(j-m)}$ converges. Positivity is termwise; the $O(x^{m+1-j})$ bound is the integral
comparison $\zeta(r,x)\le\int_{x-1}^\infty t^{-r}dt=\frac{(x-1)^{1-r}}{r-1}$ with $r=j-m\ge2$,
valid for $x>1$ — all that is needed, since only $x\to\infty$ is used. The
$O\bigl(x^{m+1-j}\ln^2(ex)\bigr)$ bound for $j\le m+1$ follows from (1) and the summation bound
of Lemma 2.1 below, applied to $u=\lambda_m^{(j)}$, $w=(x^m\ln x)^{(j)}=O(x^{m-j}\ln(ex))$.
*(Forward reference, flagged: Lemma 2.1 is elementary and self-contained — its proof uses
nothing from §0–§2 — so there is no circularity.)* (2) is Lerch's
formula, and $\Delta\ln\Gamma=\ln x$ confirms it against (1). $\blacksquare$

### 0.6 The log half: the iterated log-gamma $L_k$

**Theorem 0.7 (closed form for the iterated log-gamma).** **[PROVED; checked symbolically and
numerically for $k\le3$, numerics group 3]** For $k\ge1$ let
$$Q_k(x,t):=\binom{x-t+k-1}{k-1}=\frac{(x-t+1)(x-t+2)\cdots(x-t+k-1)}{(k-1)!}
=\sum_{m=0}^{k-1}c_{k,m}(x)\,t^m ,$$
so $c_{k,m}$ is a polynomial of degree $\le k-1-m$ (and $Q_1\equiv1$), and define
$$\boxed{\ L_k(x):=\sum_{m=0}^{k-1}c_{k,m}(x)\,\lambda_m(x+1)\ }\qquad(x>-1).$$
Then $L_k$ is real-analytic on $(-1,\infty)$ and
$$\Delta L_k(x)=L_{k-1}(x+1)\quad(k\ge1),\qquad L_k(0)=0,\qquad
L_k(n)=\sum_{j=1}^nL_{k-1}(j)\quad(n\in\mathbb N),$$
$$\Delta^jL_k(x)=L_{k-j}(x+j)\ \ (0\le j\le k),\qquad
\Delta^{k}L_k(x)=\ln(x+k),\qquad\Delta^{k+1}L_k(x)=\ln\Bigl(1+\tfrac1{x+k}\Bigr).$$
Explicitly
$$L_1(x)=\ln\Gamma(x+1),\qquad L_2(x)=(x+1)\lambda_0(x+1)-\lambda_1(x+1)=\ln G(x+2),$$
$$L_3(x)=\tfrac{(x+1)(x+2)}2\lambda_0(x+1)-\tfrac{2x+3}2\lambda_1(x+1)+\tfrac12\lambda_2(x+1),$$
$G$ Barnes' function (the $L_2$ identification uses Lemma 0.6(4), hence is
**[CITED + NUMERICAL]**; the rest is **[PROVED]**). Correspondingly
$\ell_1=\ln\Gamma$, $\ \ell_2(x)=x\lambda_0(x)-\lambda_1(x)=\ln G(x+1)$.

*Proof.* Real-analyticity is Lemma 0.6(3) and polynomiality of $c_{k,m}$. For the difference
equation, Pascal's rule at $y=x-t+k-1$ gives the *kernel identity*
$$Q_k(x+1,t)-Q_k(x,t)=\binom{x-t+k-1}{k-2}=Q_{k-1}(x+1,t),\tag{$*$}$$
i.e. $c_{k,m}(x+1)-c_{k,m}(x)=c_{k-1,m}(x+1)$ coefficientwise. Hence, using
$\lambda_m(x+2)-\lambda_m(x+1)=(x+1)^m\ln(x+1)$ (Lemma 0.6(1)),
$$\Delta L_k(x)=\sum_m c_{k,m}(x+1)\bigl[\lambda_m(x+2)-\lambda_m(x+1)\bigr]
+\sum_m\bigl[c_{k,m}(x+1)-c_{k,m}(x)\bigr]\lambda_m(x+1)$$
$$=Q_k(x+1,x+1)\ln(x+1)+\sum_mc_{k-1,m}(x+1)\lambda_m(x+1).$$
Now $Q_k(y,y)=\binom{k-1}{k-1}=1$ for every $y$, and, running the same expansion backwards one
level, $\sum_mc_{k-1,m}(x+1)\lambda_m(x+1)=L_{k-1}(x+1)-Q_{k-1}(x+1,x+1)\ln(x+1)
=L_{k-1}(x+1)-\ln(x+1)$. The two $\ln(x+1)$ terms cancel and $\Delta L_k(x)=L_{k-1}(x+1)$. (For
$k=1$ read $L_0(x+1)=\ln(x+1)$ and the second sum as empty: $\Delta L_1(x)=\ln(x+1)$, correct
for $\ln\Gamma(x+1)$.) Next, $L_k(0)=\sum_mc_{k,m}(0)\lambda_m(1)=0$ by Lemma 0.6(1); summing
$\Delta L_k(j-1)=L_{k-1}(j)$ over $j=1,\dots,n$ telescopes to $L_k(n)=\sum_{j\le n}L_{k-1}(j)$,
so this $L_k$ *is* the interpolant demanded by Definition 0.2. Iterating $\Delta
L_k=L_{k-1}(\cdot+1)$ gives $\Delta^jL_k=L_{k-j}(\cdot+j)$ for $j\le k$, hence
$\Delta^kL_k(x)=L_0(x+k)=\ln(x+k)$ and $\Delta^{k+1}L_k(x)=\ln\frac{x+k+1}{x+k}$. Finally
$L_1(x)=c_{1,0}\lambda_0(x+1)=\ln\Gamma(x+1)$, and $Q_2(x,t)=x-t+1$ gives the stated $L_2$,
$Q_3(x,t)=\frac{(x-t+1)(x-t+2)}2$ the stated $L_3$; the Barnes identification is Lemma
0.6(4). $\blacksquare$

**Remark 0.8 (relation to the multiple gamma functions).** **[CITED]** The functions
$e^{L_k}$ are, up to normalization and inversion conventions, the Barnes/Vignéras multiple gamma
functions: $e^{L_1}=\Gamma(\cdot+1)$, $e^{L_2}=G(\cdot+2)$ with Barnes' $G$, and in general
$e^{L_k}$ is the $k$-th member of the ladder generated by $\Gamma_{k+1}(z+1)=\Gamma_{k+1}(z)/
\Gamma_k(z)$, $\Gamma_1=\Gamma$ — the Barnes/Marichal–Zenaïdi normalization (`mzbook2022`
§5.2, p. 43, verbatim). Vignéras' own display is $G_n(z+1)=G_{n-1}(z)G_n(z)$, $G_n(1)=1$,
$G_0(z)=z$, with $\Gamma_n=G_n^{(-1)^n}$: M.-F. Vignéras, *L'équation fonctionnelle de la
fonction zêta de Selberg du groupe modulaire $\mathrm{PSL}(2,\mathbb Z)$*, Astérisque **61**
(1979) 235–249, Prop. 2.8, p. 239. Both were read at source (see
`literature/citation_verification.md` §6); the identification of conventions past $k=2$
**is used nowhere below**:
Theorem 0.7 constructs $L_k$ from scratch and proves everything needed about it.

---

## 1. The order count at level $k$

**Lemma 1.1 (the inhomogeneity of $(\mathrm K_k)$).** **[PROVED; numerics group 4]** Let
$q\in(0,1)$, $k\ge1$ and $g_k:=G^{[k-1]}=(1-q)P_{k-1}+qL_{k-1}$, the inhomogeneity of
$(\mathrm K_k)$. Then, **exactly**, for $x>0$:
$$\Delta^{k-1}g_k(x)=(1-q)\,P_0(x+k-1)+q\ln(x+k-1)\ \longrightarrow\ \infty,$$
$$\Delta^{k}g_k(x)=(1-q)+q\ln\Bigl(1+\frac1{x+k-1}\Bigr)\ \longrightarrow\ 1-q\ \neq0,$$
$$\Delta^{k+1}g_k(x)=q\ln\Bigl(1-\frac1{(x+k)^2}\Bigr)\ \longrightarrow\ 0,\qquad
\bigl|\Delta^{k+1}g_k(x)\bigr|\le\frac q{(x+k-1)(x+k+1)}\le\frac q{x^2}.$$
Consequently $p=k+1$ is the **least** integer $p\ge0$ with $\Delta^pg_k(n)\to0$, for every
$q\in(0,1)$ and every $k\ge1$. At $q=1$ (where $g_k=L_{k-1}$) the least such $p$ is $k$; at
$q=0$ (where $g_k=P_{k-1}$) it is again $k+1$.

*Proof.* Add Lemma 0.4 and Theorem 0.7: $\Delta^jg_k=(1-q)P_{k-1-j}(\cdot+j)+qL_{k-1-j}(\cdot+j)$
for $j\le k-1$, which at $j=k-1$ is $(1-q)(x+k-1)+q\ln(x+k-1)=\Phi_q(x+k-1)\to\infty$; one more
difference gives $(1-q)\Delta P_0+q\Delta L_0(x+k-1)=(1-q)+q\ln(1+\frac1{x+k-1})$, and one more
kills the constant and leaves $q\Delta^2L_0(x+k-1)=q\ln\frac{(x+k-1)(x+k+1)}{(x+k)^2}$. For the
bound use $|\ln(1-t)|\le\frac t{1-t}$ at $t=(x+k)^{-2}$. Monotonicity in $p$ is not assumed:
$p\le k-1$ fails because $\Delta^pg_k\to\infty$ (each $\Delta^pg_k$ dominates the polynomial part
$(1-q)P_{k-1-p}\to\infty$), $p=k$ fails because $1-q\neq0$, $p=k+1$ holds. At $q=1$ the constant
$(1-q)$ is absent, so $\Delta^kL_{k-1}(x)=\ln(1+\frac1{x+k-1})\to0$ and $p=k$ works while
$p=k-1$ gives $\ln(x+k-1)\to\infty$. At $q=0$, $\Delta^kP_{k-1}\equiv1$ and
$\Delta^{k+1}P_{k-1}\equiv0$. $\blacksquare$

**The mechanism, in one line, at every level.** The classical Krull hypothesis at level $k$ is
$\Delta^kg_k(n)\to0$; the deformation adds to $g_k$ the polynomial $(1-q)P_{k-1}$ of degree $k$,
whose $k$-th difference is the constant $1$, and so **misses the classical hypothesis by exactly
$1-q$, at every level**. That same $1-q$ reappears in §4 as the admissible amplitude of an
order-$k$ impostor. At $k=1$ this is Lemma 2.1 of `deformed_factorial.md` verbatim.

---

## 2. The Sign Lemma: every high derivative of $\ell_k$, with its sign

This section is the technical core, and the honest answer to the question the card flags as
open ("determine the sign of the $(k+1)$-th derivative of the log-gamma iterate — do not assume
it"). The answer is that **$\ell_k^{(k+1)}>0$ on all of $(0,\infty)$**, for every $k\ge1$, with
no domain restriction; and that the sign of $\ell_k^{(j)}$ for $j\ge k+1$ is $(-1)^{k+j+1}$,
so it alternates in $j$ — but the two orders that matter, $j=k+1$ and $j=k+2$, move up with $k$
in step, and their signs are therefore the *same* $(+,-)$ at every level.

**Lemma 2.1 (summation bound).** **[PROVED; restated after referee item 2 — the induction of
Corollary 2.2 feeds it a $\ln^2$, so the exponent $s$ must be carried]** Let $u\in
C((0,\infty))$ satisfy $\Delta u=w$ on $(0,\infty)$, and suppose $|w(x)|\le Cx^a\ln^s(ex)$ for
$x\ge1$, where $a\ge-1$ and $s\ge0$. Then there is $C'$ with
$$|u(x)|\le C'x^{a+1}\ln^s(ex)\quad(a\ge0),\qquad |u(x)|\le C'\ln^{s+1}(ex)\quad(a=-1),$$
for all $x\ge1$.

*Proof.* For $x\ge1$ write $x=x_1+N$, $x_1\in[1,2)$, $N\in\mathbb N$. Then
$u(x)=u(x_1)+\sum_{n=0}^{N-1}w(x_1+n)$, and $|u(x_1)|\le\max_{[1,2]}|u|$ by continuity, while
$\sum_{n<N}|w(x_1+n)|\le C\sum_{n<N}(x_1+n)^a\ln^s(e(x_1+n))\le CN\,x^a\ln^s(ex)\le Cx^{a+1}
\ln^s(ex)$ if $a\ge0$, and $\le C\ln^s(ex)\sum_{n<N}(x_1+n)^{-1}\le C\ln^s(ex)(1+\ln x)\le
2C\ln^{s+1}(ex)$ if $a=-1$. The monotonicity of $t\mapsto t^a\ln^s(et)$ for $a\ge0$ is what makes
the first chain legitimate. $\blacksquare$

**Corollary 2.2 (growth of the iterates).** **[PROVED]** For $0\le i\le k$,
$\ \ell_k^{(i)}(x)=O\bigl(x^{k-i}\ln^2(ex)\bigr)$ as $x\to\infty$; in particular
$\ell_k(x)=O(x^k\ln^2x)=o\bigl(\mathcal P_k(x)\bigr)$, and for $i\le k$,
$\ell_k^{(i)}=o\bigl(\mathcal P_k^{(i)}\bigr)$, the polynomial half dominating the log half in
every derivative of order $\le k$.

*Proof.* Induction on $k$, applying Lemma 2.1 to $u=\ell_k^{(i)}$, whose difference is
$\Delta\ell_k^{(i)}=L_{k-1}^{(i)}=\ell_{k-1}^{(i)}(\cdot+1)$. Base $k=1$: $\Delta\ell_1=\ln x$
gives $\ln\Gamma(x)=O(x\ln x)$ (Lemma 2.1 with $a=0$, $s=1$), and $\Delta\ell_1'=1/x$ gives
$\psi(x)=O(\ln^2(ex))$ ($a=-1$, $s=1$) — crude but sufficient. Step: for $i\le k-1$ the induction hypothesis bounds the difference by
$O(x^{k-1-i}\ln^2(ex))$, so Lemma 2.1 with $a=k-1-i\ge0$ gives the claim; for the top index
$i=k$ the difference is $\ell_{k-1}^{(k)}(\cdot+1)$, covered not by the induction hypothesis but
by the Sign Lemma 2.3 below (at level $k-1$ and order $j=k\ge(k-1)+1$), which gives
$O(x^{-1})$, so Lemma 2.1 with $a=-1$ applies. There is no circularity: the proof of Lemma 2.3
uses Lemma 0.6(3) and Lemma 2.1, not this corollary. Finally $\mathcal P_k^{(i)}$ is a
polynomial of exact degree $k+1-i\ge1$ with positive leading coefficient. $\blacksquare$

**Lemma 2.3 (Sign Lemma).** **[PROVED; verified to $30$ digits for $k\le3$ and
$j\in\{k+1,k+2,k+3\}$, numerics group 5]** Let $k\ge1$ and $j\ge k+1$. Then, on $(0,\infty)$,
$$\boxed{\ \ell_k^{(j)}(x)=(-1)^{k+j+1}\,(j-1)!\sum_{N\ge0}\binom N{k-1}\,(x+N)^{-j}\ }$$
the series converging absolutely and locally uniformly (its terms are $O(N^{k-1-j})$ with
$j-k+1\ge2$). Consequently, for $j\ge k+1$: $\ \operatorname{sign}\ell_k^{(j)}=(-1)^{k+j+1}$
on all of $(0,\infty)$, $|\ell_k^{(j)}|$ is strictly decreasing, and
$$\ell_k^{(j)}(x)=(-1)^{k+j+1}(j-k-1)!\;x^{k-j}\bigl(1+o(1)\bigr)\qquad(x\to\infty).$$
In particular
$$\ell_k^{(k+1)}(x)>0\quad\text{and}\quad\ell_k^{(k+1)}(x)\sim\frac1x,\qquad
\ell_k^{(k+2)}(x)<0\quad\text{and}\quad\ell_k^{(k+2)}(x)\sim-\frac1{x^2},$$
**for every $k\ge1$ and every $x>0$.** At $k=1$ this is
$\ell_1^{(2)}=\psi'=\zeta(2,x)>0$ and $\ell_1^{(3)}=\psi''=-2\zeta(3,x)<0$: Lemma 2.2(2),(3),(4)
of `deformed_factorial.md`.

*Proof.* **(a) Decay.** Fix $j\ge k+1$. Differentiating $\ell_k(x)=\sum_{m<k}c_{k,m}(x-1)
\lambda_m(x)$ by Leibniz, every surviving term is $\binom jr c_{k,m}^{(r)}(x-1)\lambda_m^{(j-r)}
(x)$ with $r\le\deg c_{k,m}\le k-1-m$, whence $j-r\ge j-(k-1-m)\ge m+2$ and Lemma 0.6(3)
applies: $|\lambda_m^{(j-r)}(x)|=O(x^{m+1-j+r})$ while $|c_{k,m}^{(r)}(x-1)|=O(x^{k-1-m-r})$.
Each product is $O(x^{k-j})=O(x^{-1})\to0$. So $\ell_k^{(j)}(x)\to0$ as $x\to\infty$.

**(b) Telescoping.** Differentiating $\Delta\ell_k=L_{k-1}=\ell_{k-1}(\cdot+1)$ $j$ times,
$\Delta\ell_k^{(j)}(x)=\ell_{k-1}^{(j)}(x+1)$, so for every $N$,
$\ \ell_k^{(j)}(x+N)-\ell_k^{(j)}(x)=\sum_{n=1}^{N}\ell_{k-1}^{(j)}(x+n)$. By (a) the left side
tends to $-\ell_k^{(j)}(x)$; hence the series on the right converges and
$$\ell_k^{(j)}(x)=-\sum_{n\ge1}\ell_{k-1}^{(j)}(x+n).\tag{T}$$

**(c) Induction.** For $k=1$, $\ell_1=\ln\Gamma=\lambda_0$ and Lemma 0.6(3) with $m=0$ gives
$\ell_1^{(j)}(x)=(-1)^j(j-1)!\,\zeta(j,x)=(-1)^{1+j+1}(j-1)!\sum_{N\ge0}\binom N0(x+N)^{-j}$,
as claimed (note $\binom N0=1$). Assume the formula at $k-1$ (valid for all $j\ge k\ $, so in
particular for our $j\ge k+1$) and insert it into (T):
$$\ell_k^{(j)}(x)=(-1)^{k+j+1}(j-1)!\sum_{n\ge1}\sum_{M\ge0}\binom M{k-2}(x+n+M)^{-j}
=(-1)^{k+j+1}(j-1)!\sum_{N\ge1}\Bigl[\sum_{M=0}^{N-1}\binom M{k-2}\Bigr](x+N)^{-j},$$
by absolute convergence and the substitution $N=n+M$; and the hockey-stick identity
$\sum_{M=0}^{N-1}\binom M{k-2}=\binom N{k-1}$ closes the induction (the term $N=0$ may be added
freely, $\binom0{k-1}=0$ for $k\ge2$).

**(d) Asymptotics, by a finite $\zeta$-identity.** *(This replaces an earlier
dominated-convergence/Riemann-sum sentence — referee item 6. Nothing analytic is needed.)*
Since $\binom N{k-1}=\frac1{(k-1)!}\prod_{i=0}^{k-2}\bigl((x+N)-(x+i)\bigr)$ is a polynomial of
degree $k-1$ in $u=x+N$,
$$\sum_{N\ge0}\binom N{k-1}(x+N)^{-j}=\sum_{r=0}^{k-1}a_r(x)\,\zeta(j-r,x),\qquad
a_r(x)=\frac{(-1)^{k-1-r}}{(k-1)!}\,e_{k-1-r}(x,x+1,\dots,x+k-2),\tag{H}$$
a **finite** combination of Hurwitz zetas, every argument satisfying $j-r\ge j-k+1\ge2$; so the
series is convergent for the trivial reason, and $|\ell_k^{(j)}|$ is strictly decreasing in $x$
because each $\zeta(j-r,x)$ is (the coefficients $a_r$ being handled by the equivalent termwise
statement, all terms of the original series being nonnegative and decreasing). For the
asymptotics insert $\zeta(s,x)=\frac{x^{1-s}}{s-1}+O(x^{-s})$ $(s\ge2)$ and
$e_m(x,\dots,x+k-2)=\binom{k-1}m x^m+O(x^{m-1})$ into (H): every $r$ contributes at the *same*
order $x^{k-j}$, with total coefficient
$$\frac1{(k-1)!}\sum_{i=0}^{k-1}\frac{(-1)^i\binom{k-1}i}{(j-k)+i}
=\frac1{(k-1)!}\cdot\frac{(k-1)!}{(j-k)(j-k+1)\cdots(j-1)}=\frac{(j-k-1)!}{(j-1)!},$$
by the elementary partial-fraction identity $\sum_{i=0}^m(-1)^i\binom mi(z+i)^{-1}
=m!\big/\bigl(z(z+1)\cdots(z+m)\bigr)$ at $m=k-1$, $z=j-k$. Multiplying by $(j-1)!$ gives the
stated $(-1)^{k+j+1}(j-k-1)!\,x^{k-j}(1+o(1))$. $\blacksquare$

**Corollary 2.4 (the two derivatives that decide everything).** **[PROVED]** For $q\in(0,1)$,
$k\ge1$ and all $x>0$:
$$f_k^{(k+1)}(x)=(1-q)+q\,\ell_k^{(k+1)}(x)\ >\ 1-q\ >\ 0,\qquad
f_k^{(k+2)}(x)=q\,\ell_k^{(k+2)}(x)\ <\ 0 ,$$
so $f_k$ is **globally $k$-convex** and **globally $(k+1)$-concave** on $(0,\infty)$; moreover
$$\delta_k(x):=-f_k^{(k+2)}(x)=q\,(k+1)!\sum_{N\ge0}\binom N{k-1}(x+N)^{-(k+2)}>0$$
is strictly decreasing with $\delta_k(x)\sim q/x^{2}$ — the same rate $q/x^2$ at every level,
matching Lemma 2.2(4) of `deformed_factorial.md` at $k=1$.

*Proof.* $f_k=(1-q)\mathcal P_k+q\ell_k$ with $\mathcal P_k^{(k+1)}\equiv1$ and $\mathcal
P_k^{(k+2)}\equiv0$ (Lemma 0.4); apply Lemma 2.3 at $j=k+1$ and $j=k+2$. $\blacksquare$

---

## 3. Theorem A: order $k+1$ selects $\mathfrak F^{[k]}_q$

### 3.1 The cited engine, at order $p=k+1$

The uniqueness engine is Theorem 1.4 of [marichal2024] (Marichal–Zenaïdi, *Aequationes Math.*
**98** (2024) 455–481; proofs in the book [mzbook2022]), quoted **verbatim** in
`theorems/deformed_factorial.md` §3.1 and in `paper2/sections/main.tex` — I do not re-quote it
here, and I use it only in the form: *if $\Delta^pg(n)\to0$ and $\Delta f=g$ with $f$ eventually
$p$-convex or eventually $p$-concave, then $f$ is determined by $g$ up to an additive constant,
through $f(x)=f(1)+\lim_nf^p_n[g](x)$ with
$f^p_n[g](x)=\sum_{i=1}^{n-1}g(i)-\sum_{i=0}^{n-1}g(x+i)+\sum_{j=1}^p\binom xj\Delta^{j-1}g(n)$.*

**Theorem A (deformed Bohr–Mollerup at level $k$).** **[PROVED, modulo the CITED
Marichal–Zenaïdi theorem]** Let $q\in(0,1)$ and $k\ge1$. Among **all** functions $\mathfrak
F:(-1,\infty)\to(0,\infty)$ satisfying
$$\textbf{(R}_k\textbf{)}\quad\mathfrak F(x+1)=A_q\bigl(\mathfrak F(x),\mathfrak
F^{[k-1]}_q(x+1)\bigr)\ \ (x>-1),\qquad\textbf{(N)}\quad\mathfrak F(0)=e_q,$$
there is **exactly one** for which $\Phi_q\circ\mathfrak F$ is eventually $(k+1)$-convex or
eventually $(k+1)$-concave, namely
$$\mathfrak F^{[k]}_q=\Phi_q^{-1}\circ G^{[k]},\qquad
G^{[k]}=(1-q)\binom{\cdot+k}{k+1}+q\,L_k,$$
and it is in fact **globally** $\Phi_q$-$(k+1)$-concave and globally $\Phi_q$-$k$-convex. No
continuity, measurability, monotonicity or growth hypothesis is imposed on $\mathfrak F$: the
selection axiom is the order-$(k+1)$ dichotomy alone. Moreover the **deformed Gauss limit**
holds at level $k$, uniformly on bounded subsets of $(0,\infty)$:
$$f_k(x)=\lim_{n\to\infty}\Bigl[\sum_{i=1}^{n-1}g_k(i)-\sum_{i=0}^{n-1}g_k(x+i)
+\sum_{j=1}^{k+1}\binom xj\Delta^{j-1}g_k(n)\Bigr],\qquad g_k=G^{[k-1]} .$$
At $k=1$ this is Theorem F of `theorems/deformed_factorial.md`, word for word.

*Proof.* Let $\mathfrak F$ satisfy $(\mathrm R_k)$, $(\mathrm N)$ and put $f:=\Phi_q\circ\mathfrak
F(\cdot-1):(0,\infty)\to\mathbb R$ (real-valued since $\Phi_q$ is onto $\mathbb R$). By transport
(Definition 0.3), $\Delta f=g_k:=G^{[k-1]}$ and $f(1)=0$. The hypotheses of the cited theorem at
$p=k+1$ hold line by line:

| MZ Theorem 1.4 asks | here | reference |
|---|---|---|
| $g:\mathbb R_+\to\mathbb R$ | $g_k=(1-q)P_{k-1}+qL_{k-1}$, finite and real-analytic on $(0,\infty)$ | Lem. 0.4, Thm 0.7 |
| $\Delta^pg(n)\to0$ with $p=k+1$ | $\Delta^{k+1}g_k(n)=q\ln\bigl(1-(n+k)^{-2}\bigr)\to0$, $|\cdot|\le q/n^2$ | Lemma 1.1 |
| $f:\mathbb R_+\to\mathbb R$ with $\Delta f=g$ | $\Delta f=g_k$ | Def. 0.3, from $(\mathrm R_k)$ |
| $f$ eventually $p$-convex **or** eventually $p$-concave, $p=k+1$ | the selection axiom | hypothesis |
| a solution exists at all | $f_k=(1-q)\mathcal P_k+q\ell_k$, $\Delta f_k=g_k$, $f_k(1)=0$ | Lem. 0.4, Thm 0.7 |
| the exhibited solution satisfies the axiom | $f_k^{(k+2)}=q\ell_k^{(k+2)}<0$: globally $(k+1)$-concave | Cor. 2.4 |

The theorem therefore applies to **both** $f$ and $f_k$, giving
$f(x)=f(1)+\lim_nf^{k+1}_n[g_k](x)$ and $f_k(x)=f_k(1)+\lim_nf^{k+1}_n[g_k](x)$; subtracting,
$f-f_k\equiv f(1)-f_k(1)=0$. Hence $f=f_k$ and, applying $\Phi_q^{-1}$, $\mathfrak F=\mathfrak
F^{[k]}_q$. Existence needs no appeal to the book's existence theorem: the closed form *is* the
solution, and Corollary 2.4 verifies the axiom for it — indeed in the stronger global form, and
together with global $k$-convexity ($f_k^{(k+1)}>0$). The Gauss limit is the displayed formula
with $f=f_k$, $f_k(1)=0$. $\blacksquare$

**Remark 3.1 (which branch of the dichotomy occurs).** **[PROVED]** Never the convex one. By
Corollary 2.4 the selected $f_k$ is globally $(k+1)$-concave, and by Proposition C(a) below
*no* $C^{k+2}$ solution of $(\mathrm K_k)$ is $(k+1)$-convex on any interval of length $>1$. So
the disjunction in Theorem A is not a genuine alternative: the axiom may be replaced by the
single-signed "$f$ is eventually $(k+1)$-concave", or by the global version, without changing
the theorem. Note also the pleasing coincidence of two independent facts: the least $p$ with
$\Delta^pg_k\to0$ is $k+1$ (Lemma 1.1), and the least $j$ for which the series of Lemma 2.3
converges is $j=k+1$ (its terms are $O(N^{k-1-j})$). Both are "the polynomial half has degree
$k$".

**Remark 3.2 (the wrong order converges — to the wrong function).** **[PROVED; numerics group
11]** *(Added after referee item 4: at higher levels this trap is easier to fall into than at
level $1$, because the naive reader will run Marichal–Zenaïdi at $p=\deg$ of the log half.)* A
reader who applies the cited theorem at order $p=k$ — the classical order of the hierarchy, §5.1
— gets an answer; it is simply not an answer to this question. From the definition of
$f^p_n[g]$, $\ f^{k}_n[g_k](x)-f^{k+1}_n[g_k](x)=-\binom x{k+1}\Delta^kg_k(n)$, and
$\Delta^kg_k(n)\to1-q$ (Lemma 1.1), so by Theorem A
$$\lim_{n\to\infty}f^{k}_n[g_k](x)=f_k(x)-(1-q)\binom x{k+1}.$$
The limit **exists**, is real-analytic, and is **not a solution of $(\mathrm K_k)$**: its
difference is $g_k-(1-q)\binom xk\ne g_k$ for every $q<1$. At $k=1$ it collapses to
$f_q-(1-q)\binom x2=q\ln\Gamma(x)$ — Remark 3.4 of `theorems/deformed_factorial.md`, which sees
only the $\ln\Gamma$ half and discards the triangular half. At $k=2$, $q=\frac12$, $x=\frac32$:
the $p=2$ limit is $0.160575\ldots=f_2(\tfrac32)+\tfrac1{32}$ against $f_2(\tfrac32)
=0.1293248\ldots$ (the $p=3$ limit) — a convergent, real-analytic, wrong answer. This belongs in
the abstract, exactly as at level $1$.

### 3.2 A self-contained proof in $C^{k+2}$, and what a bounded window can do

**Lemma 3.3 (the defect is periodic).** **[PROVED]** Let $r\in\{0,1,\dots,\infty\}$ and let
$f\in C^r((0,\infty))$ satisfy $\Delta f=g_k$. Then $\pi:=f-f_k$ is $1$-periodic on $(0,\infty)$
and extends uniquely to a $1$-periodic $\pi\in C^r(\mathbb R)$, with every $\pi^{(i)}$,
$i\le r$, again $1$-periodic; and $f(1)=0$ gives $\pi(1)=0$. *(Proof: Lemma 5.1 of
`deformed_factorial.md` verbatim, with $g_k$ in place of $\Phi_q$.)*

**Proposition C (self-contained uniqueness at level $k$).** **[PROVED — no citation used]** Let
$q\in(0,1)$, $k\ge1$, and let $f\in C^{k+2}((0,\infty))$ satisfy $\Delta f=g_k$ and $f(1)=0$.
Put $\pi:=f-f_k$ and $\delta_k:=-f_k^{(k+2)}>0$ (Corollary 2.4). Then:
**(a)** $f$ is $(k+1)$-convex on **no** interval $J\subseteq(0,\infty)$ with $|J|>1$;
**(b)** if $f$ is $(k+1)$-concave on some $[T,T+1]\subset(0,\infty)$ then
$\operatorname{osc}_{\mathbb R}\pi^{(k+1)}\le\delta_k(T)\le qk(k+1)/\bigl(2(T-1)^2\bigr)$ for
$T>1$, the last bound being the one proved in Theorem B(6) below;
**(c)** if $f$ is eventually $(k+1)$-convex **or** eventually $(k+1)$-concave then $f=f_k$.

*Proof.* By Lemma 3.3, $\pi\in C^{k+2}(\mathbb R)$ is $1$-periodic with $\pi(1)=0$ and
$\pi^{(k+2)}=f^{(k+2)}+\delta_k$. For $C^{k+2}$ functions, $(k+1)$-convex on an interval means
$f^{(k+2)}\ge0$ there, $(k+1)$-concave means $f^{(k+2)}\le0$ (Definition 0.4 of
`deformed_factorial.md`).
**(a)** If $f^{(k+2)}\ge0$ on $J\supseteq[c,c+1]$ then $\pi^{(k+2)}\ge\delta_k>0$ there, so
$\pi^{(k+1)}(c+1)-\pi^{(k+1)}(c)=\int_c^{c+1}\pi^{(k+2)}>0$, contradicting the $1$-periodicity of
$\pi^{(k+1)}$.
**(b)** If $f^{(k+2)}\le0$ on $[T,T+1]$ then $\pi^{(k+2)}\le\delta_k\le\delta_k(T)=:d$ there
($\delta_k$ decreasing), while $\int_T^{T+1}\pi^{(k+2)}=0$ by periodicity. For $T\le
x\le y\le T+1$, $\pi^{(k+1)}(y)-\pi^{(k+1)}(x)=\int_x^y\pi^{(k+2)}\le d$, and splitting the
vanishing integral, $\pi^{(k+1)}(x)-\pi^{(k+1)}(y)=\int_T^x+\int_y^{T+1}\le
d[(x-T)+(T+1-y)]\le d$. As $[T,T+1]$ is a full period, this bounds
$\operatorname{osc}_{\mathbb R}\pi^{(k+1)}$.
**(c)** Eventual $(k+1)$-convexity means $(k+1)$-convexity on some $[B,\infty)$, excluded by
(a). So $f$ is $(k+1)$-concave on some $[B,\infty)$, and (b) gives
$\operatorname{osc}_{\mathbb R}\pi^{(k+1)}\le\delta_k(T)$ for every $T\ge B$; letting
$T\to\infty$ and using $\delta_k\to0$ (Corollary 2.4) gives $\pi^{(k+1)}\equiv c$. Periodicity
of $\pi^{(k)}$ forces $c=\int_0^1\pi^{(k+1)}=\pi^{(k)}(1)-\pi^{(k)}(0)=0$, so $\pi$ is a
polynomial of degree $\le k$; a $1$-periodic polynomial is constant, and the constant is
$\pi(1)=0$. $\blacksquare$

**Proposition C.1 (one bounded window never suffices, at any level).** **[PROVED]** Let
$q\in(0,1)$, $k\ge1$, $T>0$ and $\varepsilon_T:=\delta_k(T+1)/(2\pi)^{k+2}>0$. Then
$f:=f_k+\varepsilon_T(\cos2\pi x-1)$ is a $C^\infty$ solution of $(\mathrm K_k)$, is
$\ne f_k$, and is $(k+1)$-**concave on $[T,T+1]$**. Its defect has
$$\operatorname{osc}_{\mathbb R}\pi^{(k+1)}=2\varepsilon_T(2\pi)^{k+1}=\frac{2\,\delta_k(T+1)}{2\pi},$$
which pairs with C(b) exactly as H.4(ii) pairs with H(b) of `deformed_factorial.md`. Hence the
axiom "$f$ is $(k+1)$-convex or $(k+1)$-concave on one prescribed interval of length $1$" does
**not** select $\mathfrak F^{[k]}_q$, for any $T$ — the passage to $+\infty$ in Proposition C(c)
is essential. *(At $k=1$, $\delta_1(T+1)=-q\psi''(T+1)\ge q/(T+1)^2$, so $\varepsilon_T$ here is
at least the $q/(8\pi^3(T+1)^2)$ of Proposition H.4: C.1 recovers **H.4(i)**, the "one window
never selects" half, with a marginally stronger witness. Without the displayed oscillation
identity it would recover only that half — referee item 7 — and with it, the H.4(ii) half as
well, up to the constant $\pi(T+1)^2/T^2$ of that statement.)*

*Proof.* $\varepsilon_T(\cos2\pi x-1)$ is $1$-periodic and vanishes at integers, so
$\Delta f=g_k$ and $f(1)=0$; $f\ne f_k$ since it differs at $x=\frac32$. Its defect is
$\pi=\varepsilon_T(\cos2\pi x-1)$, so $\pi^{(k+1)}=\varepsilon_T(2\pi)^{k+1}
\cos\bigl(2\pi x+\frac{(k+1)\pi}2\bigr)$ has range
$[-\varepsilon_T(2\pi)^{k+1},\varepsilon_T(2\pi)^{k+1}]$, giving the stated oscillation. On
$[T,T+1]$,
$f^{(k+2)}(x)=-\delta_k(x)+\varepsilon_T(2\pi)^{k+2}\cos\bigl(2\pi x+\tfrac{(k+2)\pi}2\bigr)
\le-\delta_k(T+1)+\varepsilon_T(2\pi)^{k+2}=0$, using that $\delta_k$ is decreasing. $\blacksquare$

---

## 4. Theorem B: order $k$ genuinely fails, with an explicit window

**Theorem B (the $k$-convex impostor).** **[PROVED; numerics groups 7–8]** Let $q\in(0,1)$,
$k\ge1$, and
$$0<\varepsilon\le\frac{1-q}{(2\pi)^{k+1}},\qquad p_\varepsilon(x):=\varepsilon(\cos2\pi x-1),
\qquad \mathfrak F_\varepsilon:=\Phi_q^{-1}\bigl[f_k(\cdot+1)+p_\varepsilon(\cdot+1)\bigr]
\ \text{ on }(-1,\infty).$$
Then, writing $F:=f_k+p_\varepsilon$:

1. $\mathfrak F_\varepsilon$ satisfies $(\mathrm R_k)$ and $(\mathrm N)$;
2. $\mathfrak F_\varepsilon(n)=\mathfrak F^{[k]}_q(n)=\operatorname{Fold}_{A_q}\bigl(\mathfrak
   F^{[k-1]}_q(1),\dots,\mathfrak F^{[k-1]}_q(n)\bigr)$ for every integer $n\ge0$: **the whole
   discrete hierarchy cannot see the difference**;
3. $F^{(k+1)}>0$ on $(0,\infty)$, i.e. $\Phi_q\circ\mathfrak F_\varepsilon$ is **globally
   $k$-convex** — the literal order-$k$ axiom holds;
4. for every $0\le j\le k$, $\Phi_q\circ\mathfrak F_\varepsilon$ is **eventually $j$-convex**
   (for $j=0$: eventually nondecreasing) — *eventually only*, for $j<k$: see Remark B.2;
5. yet $\mathfrak F_\varepsilon\ne\mathfrak F^{[k]}_q$, since
   $p_\varepsilon(\tfrac32)=-2\varepsilon$;
6. and, as Theorem A requires, $\Phi_q\circ\mathfrak F_\varepsilon$ is neither eventually
   $(k+1)$-convex nor eventually $(k+1)$-concave: $F^{(k+2)}$ changes sign in every interval
   $[T,T+1]$ with $T>1+\bigl(k(k+1)q/(2\varepsilon(2\pi)^{k+2})\bigr)^{1/2}$.

*Proof.* (1) $p_\varepsilon$ is $1$-periodic, so $\Delta F=\Delta f_k=g_k$, and
$F(1)=f_k(1)+\varepsilon(\cos2\pi-1)=0$; transport (Definition 0.3). (2) $p_\varepsilon$
vanishes at every integer, so $F(n+1)=f_k(n+1)$; apply $\Phi_q^{-1}$ and Definition 0.1.
(Indeed *every* $1$-periodic $p$ with $p(1)=0$ leaves the discrete data intact.)
(3) $\ \bigl(p_\varepsilon\bigr)^{(k+1)}(x)=\varepsilon(2\pi)^{k+1}
\cos\bigl(2\pi x+\tfrac{(k+1)\pi}2\bigr)\ge-\varepsilon(2\pi)^{k+1}\ge-(1-q)$, so by Corollary
2.4
$$F^{(k+1)}(x)\ \ge\ (1-q)+q\,\ell_k^{(k+1)}(x)-(1-q)\ =\ q\,\ell_k^{(k+1)}(x)\ >\ 0 ,$$
the last inequality being the Sign Lemma 2.3 — **this is the step the card asked not to be
assumed**, and it is also why the endpoint $\varepsilon=(1-q)/(2\pi)^{k+1}$ is admissible.
*(Independently confirmed without the Sign Lemma, by direct mpmath differentiation of
$F=f_k+\varepsilon(\cos2\pi x-1)$ — referee addendum: at $q=\frac12$ and
$\varepsilon=\varepsilon^{\max}_k$ the minimum of $F^{(k+1)}$ over the last period of $(0,20]$ is
$+0.02564$, $+0.02531$, $+0.02498$ for $k=1,2,3$, decaying like $q\,\ell_k^{(k+1)}\approx q/x$;
at $1.5\,\varepsilon^{\max}_k$ it is $-0.2244$, $-0.2247$, $-0.2250$ — so the window endpoint is
exactly the edge for this profile.)*
(4) For $j\le k$, $\ F^{(j+1)}=(1-q)\mathcal P_k^{(j+1)}+q\ell_k^{(j+1)}
+O\bigl(\varepsilon(2\pi)^{j+1}\bigr)$ where $\mathcal P_k^{(j+1)}$ is a polynomial of exact
degree $k-j\ge0$ with positive leading coefficient $1/(k-j)!$ and $\ell_k^{(j+1)}=
o\bigl(\mathcal P_k^{(j+1)}\bigr)$ (Corollary 2.2, whose range $j+1\le k$ is exactly what is used
here). For $j<k$ the first term $\to+\infty$ and dominates the other two, so $F^{(j+1)}>0$
**eventually** — and only eventually, Remark B.2; for $j=k$ this is (3), globally.
(5) $\Phi_q^{-1}$ is injective. (6) By Corollary 2.4 and $\binom N{k-1}\le N^{k-1}/(k-1)!\le
(x+N)^{k-1}/(k-1)!$,
$$0<\delta_k(x)\le q\frac{(k+1)!}{(k-1)!}\sum_{N\ge0}(x+N)^{-3}=qk(k+1)\zeta(3,x)
\le\frac{qk(k+1)}{2(x-1)^2}\quad(x>1),$$
so the stated $T$ makes $\delta_k(T)<\varepsilon(2\pi)^{k+2}$. Since $[T,T+1]$ is a full period
of $\cos(2\pi x+\frac{(k+2)\pi}2)$, it contains $x_\pm$ where that cosine is $\pm1$, and
$\delta_k$ is decreasing, so
$$F^{(k+2)}(x_+)\ge-\delta_k(T)+\varepsilon(2\pi)^{k+2}>0>-\delta_k(x_-)-\varepsilon(2\pi)^{k+2}
\ge F^{(k+2)}(x_-).$$
A function whose $(k+2)$-nd derivative changes sign in every unit interval beyond a point is
$(k+1)$-convex on no such interval and $(k+1)$-concave on none. $\blacksquare$

**Corollary B.1 (the least selecting order at level $k$).** **[PROVED]** For every $q\in(0,1)$
and every $k\ge1$, the axiom "$\Phi_q\circ\mathfrak F$ is eventually $j$-convex or eventually
$j$-concave" fails to select $\mathfrak F^{[k]}_q$ among the solutions of $(\mathrm R_k)$,
$(\mathrm N)$ for **every** $j\le k$ — with a continuum of counterexamples
$\{\mathfrak F_\varepsilon\}_{0<\varepsilon\le(1-q)(2\pi)^{-(k+1)}}$ — and succeeds for
$j=k+1$ (Theorem A). Hence **$p=k+1$ is the least selecting order at level $k$**: a statement
about the object, not about the method.

**Remark B.2 (the window is the deformation, level by level).** The admissible amplitude
$$\varepsilon^{\max}_k(q)=\frac{1-q}{(2\pi)^{k+1}}$$
is proportional to the deficiency $1-q$ of Lemma 1.1 — the failure of the classical hypothesis
and the failure of the classical conclusion are again quantitatively the *same* failure — and it
closes as $q\to1^-$ at every level. Its $k$-dependence is the geometric factor $(2\pi)^{-1}$
per level: the "budget" $1-q$ is level-independent, but the cost of a unit-amplitude $1$-periodic
wobble in the $(k+1)$-st derivative is $(2\pi)^{k+1}$. At $k=1$, $\varepsilon^{\max}_1=(1-q)/
4\pi^2$: Proposition G of `theorems/deformed_factorial.md`, including the admissibility of the
endpoint (Remark G.2). The window is *sufficient*, not necessary, and $(2\pi)^{k+1}$ is optimal
for the profile $\cos2\pi x$ only; what is sharp is Corollary B.1.

**Remark B.3 (globality is special to $j=k$ — do not over-read B(4)).** **[NUMERICAL; referee
item 5]** For $j<k$ the impostor is $j$-convex only *eventually*, and genuinely fails to be so
near the origin: at $q=\frac12$ and $\varepsilon=\varepsilon^{\max}_k$,
$$k=2:\quad F'(0.2)=-0.0048,\ F'(0.3)=-0.0388,\ F'(0.5)=-0.0522,\ F''(0.1)=-0.655,\
F''(0.2)=-0.4424,\ F''(0.3)=-0.2399,$$
$$k=3:\quad F'(0.2)=-0.0188,\ F''(0.2)=-0.0762,$$
while $F'(1)=+0.0875$ and $F''(0.6)=+0.185$ at $k=2$, both increasing thereafter. The reason is
structural: at $k=1$, $\mathcal P_1''\equiv1$ and $\ell_1''=\psi'>0$, so global convexity comes
for free (Prop. G(3) of `deformed_factorial.md`); at $k\ge2$ the polynomial $\mathcal
P_k^{(j+1)}$ is small near $0$ and $\ell_k^{(j+1)}$ is negative there. **So Corollary B.1 must
not be paraphrased as "the impostor satisfies the literal Bohr–Mollerup axiom at every lower
order"** — it satisfies the *eventual* axiom at every $j\le k$, and the global one at $j=k$.
(Even at $k=1$ the global statements need the unit shift read correctly: $F'(1)=-0.0386<0$ at
$q=\frac12$, $\varepsilon=\varepsilon^{\max}_1$, because Prop. G(4) asserts monotonicity of
$\Phi_q\circ\mathfrak F_\varepsilon=F(\cdot+1)$ on $[1,\infty)$, i.e. $F'>0$ on $[2,\infty)$ —
Definition 0.5 of `deformed_factorial.md`. Also $F'(0.2)=-2.87$, $F'(0.5)=-0.982$ there.)

---

## 5. The endpoints, and the order-shift theorem

### 5.1 $q=1$: the classical hierarchy, one order lower

At $q=1$ one has $\Phi_1=\ln$, $A_1=$ product, $e_1=1$, and $(\mathrm K_k)$ becomes $\Delta
f=L_{k-1}$, $f(1)=0$ — the equation of the multiple-gamma ladder, whose solution is $\ell_k$
($\ell_1=\ln\Gamma$, $\ell_2=\ln G(\cdot+1)$ with Barnes' $G$).

**Lemma D.0 (the low derivatives of $\ell_k$ blow up).** **[PROVED; numerics group 12. Added
after referee item 1 — without it the $q=1$ minimality below is established only for $k\le2$.]**
For every $k\ge1$ and every $1\le i\le k$, $\ \ell_k^{(i)}(x)\to+\infty$ as $x\to\infty$.

*Proof.* Induction on $k$. **Base** $k=1$, $i=1$: $\ell_1'=\psi\to+\infty$. **Step**, assuming
the statement at level $k-1$ and using $\Delta\ell_k^{(i)}(x)=\ell_{k-1}^{(i)}(x+1)$
(differentiate $\Delta\ell_k=L_{k-1}=\ell_{k-1}(\cdot+1)$):

*If $i\le k-1$*, the induction hypothesis gives $\ell_{k-1}^{(i)}\to+\infty$, so for every $M$
there is $B$ with $\Delta\ell_k^{(i)}\ge M$ on $[B,\infty)$; writing $x=x_1+N$, $x_1\in[B,B+1)$,
$$\ell_k^{(i)}(x)=\ell_k^{(i)}(x_1)+\sum_{n=0}^{N-1}\ell_{k-1}^{(i)}(x_1+n+1)\ \ge\
\ell_k^{(i)}(x_1)+NM\ \longrightarrow\ \infty$$
($\ell_k^{(i)}$ being continuous, hence bounded below on $[B,B+1]$): a function whose unit
difference tends to $+\infty$ tends to $+\infty$.

*If $i=k$* (so $k\ge2$), the Sign Lemma 2.3 at level $k-1$ and order $j=k\ge(k-1)+1$ gives
$\ell_{k-1}^{(k)}>0$ with $\ell_{k-1}^{(k)}(x)=x^{-1}(1+o(1))$ by 2.3(d), hence
$\ell_{k-1}^{(k)}(x)\ge c/x$ for $x\ge B$; summing the difference as above,
$\ell_k^{(k)}(x)\ge\ell_k^{(k)}(x_1)+c\sum_{n=1}^{N}(x_1+n)^{-1}\ge c'\ln x\to\infty$.
$\blacksquare$

**Theorem D (classical selection at order $k$).** **[PROVED, modulo the CITED Marichal–Zenaïdi
theorem]** Let $k\ge1$. (a) $\ell_k$ is the unique eventually $k$-convex or eventually
$k$-concave solution of $\Delta f=L_{k-1}$, $f(1)=0$; equivalently $e^{L_k}$ is the unique
solution of $\mathfrak F(x+1)=\mathfrak F(x)\cdot e^{L_{k-1}(x+1)}$, $\mathfrak F(0)=1$, whose
logarithm is eventually $k$-convex-or-concave. (b) **No** order $j\le k-1$ selects: for every
$\varepsilon>0$ and every $0\le j\le k-1$, $\ \ell_k+\varepsilon(\cos2\pi x-1)$ is another
solution and is eventually $j$-convex. So $p=k$ is the least selecting order at $q=1$. *(That
the full range $j\le k-1$ is needed — eventual $(k-1)$-convexity does not imply eventual
$j$-convexity for $j<k-1$ — is referee item 1; Lemma D.0 supplies it.)*

*Proof.* (a) Hypotheses of MZ Theorem 1.4 at $p=k$, $g=L_{k-1}$: $\Delta^kL_{k-1}(x)=
\ln\bigl(1+\frac1{x+k-1}\bigr)\to0$ (Theorem 0.7); $\Delta\ell_k=L_{k-1}$ and $\ell_k(1)=
L_k(0)=0$ (Theorem 0.7); and $\ell_k^{(k+1)}>0$ by the Sign Lemma 2.3, so $\ell_k$ is *globally*
$k$-convex — the existence half. Uniqueness then follows as in Theorem A. (b) The perturbation
is $1$-periodic and vanishes at integers, so the equation and normalization survive. Fix
$j\le k-1$; eventual $j$-convexity is the eventual positivity of
$$F^{(j+1)}(x)=\ell_k^{(j+1)}(x)+\varepsilon(2\pi)^{j+1}\cos\bigl(2\pi x+\tfrac{(j+1)\pi}2\bigr)
\ \ge\ \ell_k^{(j+1)}(x)-\varepsilon(2\pi)^{j+1},$$
and $1\le j+1\le k$, so $\ell_k^{(j+1)}\to+\infty$ by Lemma D.0 and the bounded oscillation is
eventually dominated. (At $j=k-1$ and $k=1$ this is the familiar $\psi\to\infty$.) Since this
holds for every $j\le k-1$ and $\ell_k+\varepsilon(\cos2\pi x-1)\ne\ell_k$, no order $\le k-1$
selects; with (a), $p^{\min}=k$. $\blacksquare$

**Remark D.1 (prior art at $q=1$).** **[CITED]** The $k=2$ case of Theorem D(a) is
the classical order-$2$ characterization of Barnes' $G$; Rassias–Trif [rassias2007] is its
multiplicative form, and the Marichal–Zenaïdi book has Barnes' $G$ and the multiple gamma
functions among its worked examples (see `research/prior_art_round2.md`, Part A, for the
verified list of book examples; the order-$2$ reading for Barnes' $G$ is `mzbook2022`
Example 1.6, p. 12, and §10.5, pp. 183–184, both read at source — and Theorem D(a) is proved
here from the verbatim Theorem 1.4, so nothing rests on it). The classical statement in the
same direction is the characterization of the multiple gamma functions by signed higher
convexity, $(-1)^{p+1}D^{p+1}\ln\Gamma_p\ge0$ (`mzbook2022` §5.2); Vignéras states the
unsigned form $D^{n+1}\log G_n\ge0$ on the $G$-normalization (Prop. 2.8).

### 5.2 $q=0$: the polynomial endpoint

At $q=0$, $\Phi_0=\mathrm{id}$, $A_0=+$, $e_0=0$, and $(\mathrm K_k)$ is $\Delta f=P_{k-1}$,
$f(1)=0$, solved by $\mathcal P_k=\binom{\cdot+k-1}{k+1}$ — a Bernoulli-type example of the
Marichal–Zenaïdi book (§12.7 for $g=nx^{n-1}$; see `research/prior_art_round2.md`). Since
$\Delta^kP_{k-1}\equiv1\ne0$ and $\Delta^{k+1}P_{k-1}\equiv0$, Lemma 1.1 gives least order
$k+1$ here too, and Theorem B applies with $\varepsilon\le(2\pi)^{-(k+1)}$ — **with $\ge$ in
place of $>$ in B(3)**, since at $q=0$ the chain there ends at $F^{(k+1)}\ge q\,\ell_k^{(k+1)}=0$
(referee item 3); non-strict $(k+1)$-st positivity is still $k$-convexity, so Corollary B.1 and
the conclusion below survive intact: **the
order is $k+1$ on the whole interval $q\in[0,1)$ and drops to $k$ only at the single point
$q=1$.** (Proposition C degenerates at $q=0$, where $\delta_k\equiv0$ and every $1$-periodic
$C^{k+2}$ defect is $(k+1)$-affine; uniqueness there is MZ's, not the self-contained argument's.)

### 5.3 The order-shift theorem

**Theorem E (the deformation shifts the least selecting order by exactly one, at every
level).** **[PROVED, modulo the CITED Marichal–Zenaïdi theorem]** For $k\ge1$ let
$$p^{\min}(k,q):=\min\{p\ge0:\ \text{eventual $p$-convexity-or-concavity of }\Phi_q\circ\mathfrak
F\ \text{selects }\mathfrak F^{[k]}_q\ \text{among solutions of }(\mathrm R_k),(\mathrm N)\}.$$
Then
$$p^{\min}(k,q)=k+1\ \ \text{for every }q\in[0,1),\qquad p^{\min}(k,1)=k .$$
Equivalently: at every level of the hierarchy the deformation costs exactly one order of
convexity, and the cost is paid abruptly at $q=1$, the size of the order-$k$ counterexample
window $\varepsilon^{\max}_k(q)=(1-q)(2\pi)^{-(k+1)}$ measuring the distance to the classical
regime. At $k=1$: order $2$ deformed versus order $1$ classical (Bohr–Mollerup) — Theorem F and
Proposition G of `theorems/deformed_factorial.md`. At $k=2$: order $3$ deformed versus order $2$
classical (Barnes' $G$).

*Proof.* Theorem A gives $p^{\min}\le k+1$ and Corollary B.1 gives $p^{\min}>k$ for
$q\in(0,1)$ — B(4) excluding *every* $j\le k$, not merely $j=k$; §5.2 for $q=0$ (with the
non-strict reading of B(3)); and for $q=1$, Theorem D(a) gives $p^{\min}\le k$ while D(b),
through Lemma D.0, excludes **every** $j\le k-1$. There is no circularity: A rests on the cited
Marichal–Zenaïdi theorem plus Corollary 2.4, B on Corollary 2.4 and the Sign Lemma alone, so
"least" is not self-referential. $\blacksquare$

**Remark E.1 (why the shift is exactly one, and not more).** The deformation adds to the
inhomogeneity the polynomial $(1-q)P_{k-1}$ of degree exactly $k$, one degree *below* the
$k+1$ of the solution's polynomial half. A degree-$k$ perturbation of $g$ raises $\deg g$ (in
Marichal–Zenaïdi's sense: the least $p$ with $\Delta^pg\to0$) from $k$ to $k+1$ and no further,
because $\Delta^{k+1}$ annihilates it exactly. Adding instead a polynomial of degree $d>k$ would
shift the order to $d+1$; the deformation is the *minimal* perturbation that shifts it at all.
That is the structural reason the answer is uniform in $k$.

---

## 6. The sandwich, the invariant sets, and a table of values

**Proposition 6.1 (sandwich and $q$-invariance at every level).** **[PROVED]** Fix $k\ge1$ and
$x>0$, and write $y=\mathfrak F^{[k]}_q(x)$, $\Pi:=P_k(x)>0$, $E:=e^{L_k(x)}>0$. Subtracting
$(1-q)\Pi+qL_k(x)$ from $\Phi_q(y)=G^{[k]}(x)$ gives the level-$k$ form of equation (E) of
`deformed_factorial.md`, **affine in $q$**:
$$(1-q)\bigl(y-\Pi\bigr)+q\bigl(\ln y-\ln E\bigr)=0 .$$
Hence (1) $\min(\Pi,E)\le\mathfrak F^{[k]}_q(x)\le\max(\Pi,E)$, with equality on either side
only if $\Pi=E$; and (2) $q\mapsto\mathfrak F^{[k]}_q(x)$ is constant on $(0,1)$ **iff**
$P_k(x)=e^{L_k(x)}$, and then $\mathfrak F^{[k]}_q(x)=P_k(x)$. In particular $x=1$ is invariant
at every level, with $\mathfrak F^{[k]}_q(1)=1$.

*Proof.* Verbatim Propositions 1.3 and 1.4 of `deformed_factorial.md` with $(T,\Gamma(x+1))$
replaced by $(\Pi,E)$: if $y>\max(\Pi,E)$ both bracketed terms are $>0$, if $y<\min$ both are
$<0$; and an affine-in-$q$ function vanishing on $(0,1)$ vanishes identically, so its value at
$q=0$ gives $y=\Pi$ and its slope then gives $\ln y=\ln E$. At $x=1$: $P_k(1)=\binom{1+k}{k+1}=1$
and $L_k(1)=L_{k-1}(1)=\dots=L_0(1)=0$. $\blacksquare$

**Proposition 6.2 (the level-$2$ invariant set has exactly two points).** **[PROVED for the
count; the second point is NUMERICAL]** Let $\varphi_2:=L_2-\ln P_2$ on $(0,\infty)$, i.e.
$\varphi_2(x)=\ln G(x+2)-\ln\binom{x+2}3$. Then $\varphi_2$ is **strictly convex** on
$(0,\infty)$, hence has at most two zeros; it has the two zeros
$$x=1\qquad\text{and}\qquad x_2^\star=2.88364808456867103\ldots\ \in(2,3),$$
so the level-$2$ rank-invariant set is exactly $\{1,x_2^\star\}$, with $\mathfrak
F^{[2]}_q(1)=1$ and $\mathfrak F^{[2]}_q(x_2^\star)=9.11538967469307\ldots$ for every $q$; and
$\varphi_2<0$ exactly on $(1,x_2^\star)$. **Unlike the level-$1$ set $\{1,3\}$, the second point
is not an integer** — the coincidence $\mathfrak F_q(3)=6$ of `deformed_factorial.md` Prop. 1.4
does not propagate up the hierarchy.

*Proof.* From $\zeta(0,x)=\frac12-x$ and Lerch's $\zeta'(0,x)=\ln\Gamma(x)-\frac12\ln2\pi$
(both **[CITED**, DLMF §25.11**]**) one gets $\lambda_1'(x)=-\zeta(0,x)+\zeta'(0,x)
=x-\frac12+\ln\Gamma(x)-\frac12\ln2\pi$, so $\lambda_1''=1+\psi$, and therefore
$$\ell_2''=(x\lambda_0-\lambda_1)''=2\psi+x\psi'-1-\psi=\psi(x)+x\psi'(x)-1,\qquad
L_2''(x)=\psi(x+1)+(x+1)\psi'(x+1)-1$$
*(verified numerically, group 10)*. Since $\ln P_2(x)=\ln x+\ln(x+1)+\ln(x+2)
-\ln6$,
$$\varphi_2''(x)=\psi(x+1)+(x+1)\psi'(x+1)-1+\frac1{x^2}+\frac1{(x+1)^2}+\frac1{(x+2)^2}.$$
Now $\psi'(y)=\sum_{n\ge0}(y+n)^{-2}>\int_y^\infty t^{-2}dt=1/y$, so $(x+1)\psi'(x+1)>1$; for
$x\ge1$, $\psi(x+1)\ge\psi(2)=1-\gamma>0$ and the claim follows; for $0<x<1$, $\psi(x+1)\ge
\psi(1)=-\gamma>-1$ and $1/x^2>1$, so $\varphi_2''>-\gamma+1-1+1>0$. Strict convexity gives at
most two zeros. $\varphi_2(1)=\ln G(3)-\ln\binom33=0$; $\varphi_2(2)=\ln2-\ln4<0$ and
$\varphi_2(3)=\ln12-\ln10>0$ give the second zero in $(2,3)$, located numerically. $\blacksquare$

**6.3 Values of the deformed superfactorial.** **[NUMERICAL — group 10]** $\mathfrak
F^{[2]}_q(n)=\Phi_q^{-1}\bigl[(1-q)\binom{n+2}3+q\ln\prod_{j\le n}j!\bigr]$:

| $n$ | $P_2(n)=\binom{n+2}3$ | $q=0.25$ | $q=0.5$ | $q=0.9$ | $e^{L_2(n)}=\prod_{j\le n}j!$ |
|---|---|---|---|---|---|
| 1 | 1 | 1 | 1 | 1 | 1 |
| 2 | 4 | 3.787175558 | 3.453700822 | 2.391402920 | 2 |
| 3 | 10 | 10.05881896 | 10.16587056 | 10.88099809 | 12 |
| 4 | 20 | 20.87480584 | 22.54734324 | 38.18472437 | 288 |
| 5 | 35 | 37.27735539 | 41.71948396 | 88.68795340 | 34560 |

Every row obeys the sandwich of Proposition 6.1 (note the order of the endpoints *reverses*
between $n=2$, where $e^{L_2}<P_2$, and $n\ge3$, where $P_2<e^{L_2}$ — the crossing is
$x_2^\star$), and row $n=1$ is the invariant point. The deformed superfactorial stays close to
the *polynomial* endpoint far longer than $\mathfrak F_q$ does: at $q=0.9$ and $n=5$ it is
$88.7$, a factor of nearly $400$ below the superfactorial $34560$, and only $2.5\times$ above
the tetrahedral number $35$.

**6.4 Higher invariant points.** **[NUMERICAL]** The second invariant point at level $k$,
i.e. the root $\ne1$ of $L_k=\ln P_k$, is
$$x_1^\star=3,\qquad x_2^\star=2.88364808456867103,\qquad x_3^\star=2.81705908509870138 .$$
The sequence is decreasing; whether it converges (to $\approx2.7$? to $e$? to $2$?) is
**[OPEN]** — see §7.

---

## 7. Summary of what is proved, and under what hypotheses

| Statement | Hypotheses used | Status |
|---|---|---|
| **Lem. 0.4**: $P_k=\binom{\cdot+k}{k+1}$; $\Delta^{k+1}P_k\equiv1$, $\Delta^{k+2}P_k\equiv0$; $\mathcal P_k^{(k+1)}\equiv1$ | Pascal's rule; nothing else | **PROVED** (symbolic $k\le3$) |
| **Lem. 0.6**: $\Delta\lambda_m=x^m\ln x$; $\lambda_m^{(j)}=(-1)^{j+m}m!(j-m-1)!\zeta(j-m,\cdot)$, $j\ge m+2$ | analytic continuation of $\zeta(s,x)$ and $\partial_x\zeta=-s\zeta(s+1,\cdot)$ | **PROVED** (modulo **CITED** DLMF §25.11) |
| **Lem. 0.6(4)**: $\lambda_1=(x-1)\ln\Gamma-\ln G$ | `mzbook2022` eq. (10.12) | **CITED** + **NUMERICAL**; used nowhere essential |
| **Thm. 0.7**: closed form $L_k=\sum_mc_{k,m}\lambda_m(\cdot+1)$; $\Delta^jL_k=L_{k-j}(\cdot+j)$ | kernel identity $(*)$; Lem. 0.6(1) | **PROVED** (checked $k\le3$) |
| **Rem. 0.8**: $e^{L_k}$ = Barnes/Vignéras multiple gamma | `mzbook2022` §5.2 (Barnes normalization); Vignéras Prop. 2.8 ($G$-normalization) | **CITED**; used nowhere |
| **Lem. 1.1**: $\Delta^kg_k\to1-q\ne0$, $\Delta^{k+1}g_k\to0$ with $|\cdot|\le q/x^2$; least $p$ is $k+1$ | $q\in(0,1)$; Lem. 0.4 + Thm. 0.7 | **PROVED** |
| **Lem. 2.3 (Sign Lemma)**: $\ell_k^{(j)}=(-1)^{k+j+1}(j-1)!\sum_N\binom N{k-1}(x+N)^{-j}$, $j\ge k+1$ | Lem. 0.6(3) for decay; telescoping; hockey stick | **PROVED** ($30$ digits, $k\le3$) |
| **Cor. 2.4**: $f_k^{(k+1)}>1-q>0$ and $f_k^{(k+2)}<0$; $\delta_k\sim q/x^2$ | Sign Lemma at $j=k+1,k+2$ | **PROVED** |
| **Thm. A**: order $k+1$ selects $\mathfrak F^{[k]}_q$; deformed Gauss limit | **no regularity on $\mathfrak F$**; MZ Thm 1.4 at $p=k+1$ | **PROVED**, modulo **CITED** |
| **Rem. 3.2**: the MZ limit at the wrong order $p=k$ converges, to $f_k-(1-q)\binom x{k+1}$ — not a solution | Thm. A + Lem. 1.1 | **PROVED** (checked $k=1,2$) |
| **Prop. C**: same conclusion for $f\in C^{k+2}$, quantitative | $C^{k+2}$; $\delta_k>0$ decreasing $\to0$ | **PROVED** (no citation) |
| **Prop. C.1**: one bounded window never suffices, any level | $\delta_k$ decreasing | **PROVED** |
| **Thm. B**: impostor, globally $k$-convex, window $\varepsilon\le(1-q)(2\pi)^{-(k+1)}$ | $\ell_k^{(k+1)}>0$ (Sign Lemma) — *not assumed* | **PROVED** |
| **Rem. B.3**: for $j<k$ the impostor is only *eventually* $j$-convex | samples at $q=\frac12$, $\varepsilon=\varepsilon^{\max}_k$, $k=2,3$ | **NUMERICAL** |
| **Cor. B.1**: every order $j\le k$ fails (eventual sense); $p=k+1$ least | Thm. A + Thm. B | **PROVED** |
| **Lem. D.0**: $\ell_k^{(i)}\to+\infty$ for $1\le i\le k$ | induction; Sign Lemma at level $k-1$ for $i=k$ | **PROVED** |
| **Thm. D**: at $q=1$, order $k$ selects and **every** order $j\le k-1$ fails | MZ Thm 1.4 at $p=k$; $\ell_k^{(k+1)}>0$; Lem. D.0 | **PROVED**, modulo **CITED** |
| **Rem. D.1**: attribution of the classical order to MZ book / Vignéras | `mzbook2022` Ex. 1.6, §10.5 (order $2$ for Barnes' $G$); §5.2 (signed convexity) | **CITED** |
| **Thm. E**: $p^{\min}(k,q)=k+1$ on $[0,1)$, $=k$ at $q=1$ | Thms. A, B, D + §5.2 | **PROVED**, modulo **CITED** |
| **Prop. 6.1**: sandwich; $q$-invariance $\iff P_k=e^{L_k}$ | affineness in $q$ of (E); $x>0$ | **PROVED** |
| **Prop. 6.2**: level-$2$ invariant set is $\{1,x_2^\star\}$, exactly two points | $\varphi_2''>0$ via $\psi'(y)>1/y$ | **PROVED** (count); $x_2^\star$ **NUMERICAL** |
| **§6.3–6.4**: values of $\mathfrak F^{[2]}_q$; $x_3^\star$ | — | **NUMERICAL** |

**The main theorem, in one sentence.** *For every $q\in(0,1)$ and every level $k\ge1$, the
deformed iterated factorial $\mathfrak F^{[k]}_q$ is the unique solution of its fold recurrence
and normalization whose generator coordinate is eventually $(k+1)$-convex or eventually
$(k+1)$-concave, and eventual $k$-convexity does not suffice — there is a continuum of
$1$-periodic impostors with amplitude up to $(1-q)/(2\pi)^{k+1}$, all agreeing with it on the
integers — whereas at $q=1$ order $k$ does suffice: the deformation raises the least selecting
order by exactly one, at every level of the hierarchy.*

## 8. Open questions

1. **[OPEN]** *Sharpness of the window over all profiles.* $(1-q)/(2\pi)^{k+1}$ is optimal for
   the profile $\cos2\pi x$; the exact supremum of $\|p\|$ over all $1$-periodic $C^{k+1}$
   defects $p$ with $p(1)=0$ that preserve $k$-convexity is not determined here. (At level $1$
   the same gap is open — `deformed_factorial.md` Remark G.2.)
2. **[OPEN]** *The invariant points.* Is $(x_k^\star)_{k\ge1}$ — $3$, $2.8836\ldots$,
   $2.8171\ldots$ — decreasing for all $k$, and what is its limit? Equivalently, where does
   $\binom{x+k}{k+1}=e^{L_k(x)}$ cross for large $k$? A generalized-Stirling expansion of $L_k$
   should settle it.
3. **[OPEN]** *A level-$k$ Stirling formula.* Theorem S of `deformed_factorial.md` has no
   analogue here: the polynomial half is exact, but the log half needs the asymptotics of
   $\zeta'(-m,x)$ for $m\le k-1$, i.e. the generalized Stirling expansion for the multiple gamma
   functions. Routine but not done.
4. **[OPEN]** *Lower regularity in Proposition C.* Proposition H.3 of `deformed_factorial.md`
   runs the level-$1$ argument in $C^2$ instead of $C^3$, with the exact constant $q/T^2$. The
   level-$k$ analogue in $C^{k+1}$ (with "$f^{(k+1)}$ nonincreasing" for $(k+1)$-concavity)
   should go through verbatim, with the exact period decrement $f_k^{(k+1)}(T)-f_k^{(k+1)}(T+1)
   =-q\,\ell_{k-1}^{(k+1)}(T)$ in place of $q/T^2$; not written out.
5. **[OPEN]** *Other generators.* Conjecture: for a generator whose inhomogeneity is
   $g=\text{(polynomial of degree }d)+\text{(log-type)}$, the least selecting order at level $k$
   is $k+d$. Our case is $d=1$. The proof of Lemma 1.1 suggests this is routine; the impostor
   window would be $(\text{leading coefficient})\cdot(2\pi)^{-(k+d)}$.
6. **[OPEN]** *Non-integer levels.* The hierarchy is defined for integer $k$ by iterating
   $\Sigma$. A fractional-iteration family $\mathfrak F^{[s]}_q$, $s>0$, would connect this
   ladder to the rank-continuity programme of `theorems/third_strip.md`; the $\lambda$-closed
   form (Theorem 0.7) is a natural starting point, since $\binom{x-t+k-1}{k-1}$ is already
   defined for real $k$.
7. **[OPEN]** *Formalization.* Lemma 0.4 and the kernel identity $(*)$ are elementary enough for
   Lean; the Sign Lemma would need Hurwitz-zeta derivatives, which Mathlib does not yet have in
   the required form.

---

## 9. Numerical verification

`tests/test_deformed_hierarchy.py` (mpmath at $30$ digits, sympy for the symbolic group; run
with `.venv/bin/python`, $\approx56$ s). Twelve groups, **all passing**:

| group | what it checks | reference |
|---|---|---|
| 1 | $P_k=\binom{\cdot+k}{k+1}$; $\Delta P_k=P_{k-1}(\cdot+1)$; $\Delta^{k+1}P_k=1$; $\Delta^{k+2}P_k=0$; $\mathcal P_k^{(k+1)}=1$ — **symbolically**, $k\le4$ | Lemma 0.4 |
| 2 | $\Delta\lambda_m=x^m\ln x$, $\lambda_m(1)=0$, $\lambda_0=\ln\Gamma$, $\lambda_1=(x-1)\ln\Gamma-\ln G$, and $\lambda_m^{(j)}=(-1)^{j+m}m!(j-m-1)!\zeta(j-m,x)$ with its sign | Lemma 0.6 |
| 3 | $\Delta L_k(x)=L_{k-1}(x+1)$, $L_k(n)=\sum_{j\le n}L_{k-1}(j)$, $L_k(0)=0$, $\Delta^jL_k=L_{k-j}(\cdot+j)$, $\Delta^{k+1}L_k=\ln(1+\frac1{x+k})$, $L_2=\ln G(\cdot+2)$; $k\le4$ | Theorem 0.7 |
| 4 | $\Delta^kg_k\to1-q\ne0$ and $\Delta^{k+1}g_k=q\ln(1-(n+k)^{-2})\to0$ with $|\cdot|\le q/n^2$; $k=1,2,3$, $q\in\{0.25,0.5,0.9\}$ | Lemma 1.1 |
| 5 | the Sign Lemma series against numerical $j$-th derivatives, $k\le3$, $j\in\{k+1,k+2,k+3\}$; the signs $\ell_k^{(k+1)}>0>\ell_k^{(k+2)}$; the asymptotics $(j-k-1)!\,x^{k-j}$ | Lemma 2.3 |
| 6 | the fold identity $\mathfrak F^{[k]}_q(n)=\operatorname{Fold}_{A_q}(\mathfrak F^{[k-1]}_q(1),\dots)$ for $k=2,3$, $n\le7$, $q\in\{0.25,0.5,0.9\}$; $\mathfrak F^{[k]}_q(0)=e_q$, $\mathfrak F^{[k]}_q(1)=1$ | Definition 0.1 |
| 7 | Krull residuals $\Delta f_k-g_k$ and $f_k(1)=0$ for $k=1,2,3$; the impostor solves the same equation and matches $\mathfrak F^{[k]}_q$ at every integer | $(\mathrm K_k)$, Thm. B(1),(2) |
| 8 | at the window **endpoint** $\varepsilon=(1-q)/(2\pi)^{k+1}$: sampled $F^{(k+1)}>0$ over full periods near $1$, $10$, $100$, $1000$ (global $k$-convexity); $\varepsilon\cdot1.5$ destroys it; $F^{(k+2)}$ changes sign past the stated threshold | Theorem B(3),(6) |
| 9 | $e^{L_2(n)}=\prod_{j\le n}j!=G(n+2)$ (mpmath `barnesg`); the two-sided (E)-bounds for $q\to1$ and $q\to0$; convergence to Barnes $G$ at $q=0.99999$; monotonicity in $q$ | §5.1, Prop. 1.5 analogue |
| 10 | the sandwich $\min(P_k,e^{L_k})\le\mathfrak F^{[k]}_q\le\max$; $\varphi_2''>0$ on a fine grid via the closed form; the invariant point $x_2^\star$ to $15$ digits and its $q$-independence; the table of §6.3 | Props. 6.1, 6.2 |
| 11 | the MZ limit at the **wrong** order $p=k$ converges to $f_k-(1-q)\binom x{k+1}\ne f_k$ ($k=1,2$; at $k=1$ it is $q\ln\Gamma$) | Remark 3.2 |
| 12 | $\ell_k^{(i)}$ increases to $+\infty$ for $1\le i\le k$, $k\le3$, and the induction step $\Delta\ell_k^{(i)}=\ell_{k-1}^{(i)}(\cdot+1)$ | Lemma D.0 |

```
$ .venv/bin/python tests/test_deformed_hierarchy.py
mpmath precision: 30 decimal digits
  ok   test_polynomial_half ... ok   test_low_derivative_blowup
12/12 test groups passed.
```
