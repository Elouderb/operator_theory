# Integrals of power towers: non-elementary antiderivatives, the sophomore's dream at every height, and height integrals in the Koenigs coordinate

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses no $\mathcal L_2$ convention
> (no degeneracy locus appears). Construction-A objects ($\Phi_q$, $\alpha$, $M_q$, $T_q$, $\psi$, $L$,
> $\lambda$) are exactly DEFINITIONS.md §2 and §7; $\mathcal E$, $\mathcal E(W)$ and the $W$-step are
> DEFINITIONS-adjacent, from `theorems/third_superroot_transcendence.md` §3.1 (= `inverse_structure.md` §5).

**Card:** 64c03129 · **Date:** 2026-08-27 · **Tests:** `tests/test_tower_integrals.py`,
9 groups, **9/9 passing** (`.venv/bin/python`) · **Sources:** `theorems/third_superroot_transcendence.md`
§2.1 (Thm 2.1, algebraic independence of tower exponentials; the differential-field setup) and §3.1
($\mathcal E(W)$, the $W$-step), `theorems/inverse_structure.md` §5 (the transcendence ladder),
`theorems/self_root.md` §3 (the implicit-function template for $\partial_q$), `theorems/third_strip.md`
§2 (Koenigs linearization, the basin, the exact $h$-domain), `literature/citation_verification.md`
(record style) · **Numerics:** `tests/test_tower_integrals.py` (mpmath, 30 dps) ·
**Referee round 1 (2026-08-27):** `theorems/tower_integrals_REFEREE.md` — nothing BROKEN, every
numeric claim independently reproduced, the Rosenlicht 1972 quotations re-verified at source. Eight
must-fixes applied below and flagged in place: the **ascent lemma** (Lemma 1.4a, blocking for
Thm 1.10 as stated), the $j=1$ step of Lemma 1.5, the $q\to1^-$ limit in Cor. 2.7, the disc in
Prop. 3.3, the segment argument in Thm 3.1, the starting index in §2.2, the Rosenlicht URL, and
cosmetics. No theorem statement changed · **Status legend:** DEFINITIONS.md §1.

**Standing notation for §1–§2.** $\ell:=\ln x$ (in §3 the letter $\ell$ is *not* used; there $L$ is
the Koenigs fixed point and $\lambda$ the multiplier, as in `third_strip.md`. DEFINITIONS.md §12 flags
the $L$/$\ell$ family of clashes; here $\ell=\ln x$ only in §1–§2, and $L$ only in §3).
Power towers in the *base* variable:
$$E_0:=x,\qquad E_k:=x^{E_{k-1}}=e^{E_{k-1}\ell}\quad(k\ge1),\qquad\text{so } x\uparrow\uparrow n=E_{n-1}.$$
Thus $E_1=x^x$, $E_2=x^{x^x}$. All of $x,\ell,E_1,E_2,\dots$ are holomorphic on the right half-plane
$\Omega:=\{\operatorname{Re}x>0\}$ ($\ell=\operatorname{Log}$ principal), so they lie in the differential
field $\mathcal M(\Omega)$ of functions meromorphic on $\Omega$, whose field of constants is $\mathbb C$
($\Omega$ is connected). "$\int f\,dx$ is elementary" always means: **some elementary
differential extension of $\mathbb C(x)$ with constant field $\mathbb C$ contains a $y$ with $y'=f$**
(Convention 1.0 fixes the ambient field in which that extension is realised). Converting this into the
$K_n$-relative statement that the Liouville machinery consumes is exactly Lemma 1.4a, and nothing in
§1 may skip it.

---

## 1. Part A — no power tower has an elementary antiderivative

### 1.1 Liouville's theorem, at source

**Theorem 1.1 (Liouville–Ostrowski–Rosenlicht) [CITED].** *Quoted verbatim from* M. Rosenlicht,
"Integration in finite terms", **Amer. Math. Monthly 79** (1972), no. 9, 963–972, the **THEOREM** on
p. 968 (PDF retrieved and text-extracted 2026-08-27):

> "**THEOREM.** *Let $F$ be a differential field of characteristic zero and $a\in F$. If the equation
> $y'=a$ has a solution in some elementary differential extension field of $F$ having the same subfield
> of constants, then there are constants $c_1,\dots,c_n\in F$ and elements $u_1,\dots,u_n,v\in F$ such
> that*"
> $$a=\sum_{i=1}^{n}c_i\frac{u_i'}{u_i}+v' .$$

*(The displayed formula is set as an image in the scanned PDF and is quoted from the running text of
the same paper, p. 970, where it is used in exactly this form: "with $c_1,\dots,c_n\in\mathbb C$ and
$u_1,\dots,u_n,v\in\mathbb C(z,t)$ … we have $f\,t=(b_1'+b_1g')t$". No algebraic closedness of the
constants is required.)* Rosenlicht's definition of *elementary extension* is quoted verbatim on the
same page: a differential extension $F(t_1,\dots,t_N)$ where each $t_i$ is "algebraic over the field
$F(t_1,\dots,t_{i-1})$, or the logarithm or exponential of an element of $F(t_1,\dots,t_{i-1})$".
Immediately after the THEOREM, on the same page, Rosenlicht adds the remark that licenses the
$\mathcal M(\Omega)$ framing used throughout this file **[CITED, verbatim, p. 968]**:

> "First, in the case of greatest interest, in which our fields are fields of meromorphic functions on
> some subregion of $\mathbb R$ or $\mathbb C$, the condition that $F$ and its elementary extension
> field have the same constants will be automatically satisfied as long as $\mathbb C\subset F$."

**Convention 1.0 (ambient field; Rosenlicht §6).** Rosenlicht's §6 opens "An elementary function is a
meromorphic function on some region … contained in an elementary extension field of $\mathbb C(z)$".
We adopt that convention: every differential field below — the tower fields, and every elementary
extension witnessing an antiderivative — is realised inside $\mathcal M(\Omega')$ for one connected
region $\Omega'\subseteq\Omega$ on which all functions in play are meromorphic. Shrinking $\Omega'$ is
harmless: $x,\ell,E_1,E_2,\dots$ are holomorphic on all of $\Omega$, and by the quoted remark every
such field has constant field exactly $\mathbb C$. Two hypotheses are consumed by this convention, and
they are used **only** in Lemma 1.4a: **(a)** the constant field $\mathbb C$ is algebraically closed,
and **(b)** the witnessing elementary extension shares the ambient field with the tower field.

**Lemma 1.2 (Rosenlicht's Lemma) [CITED].** *Verbatim, same paper, pp. 966–967:*

> "**LEMMA.** *Let $F$ be a differential field, $F(t)$ a differential extension field of $F$ having the
> same subfield of constants, with $t$ transcendental over $F$, and with either $t'\in F$ or $t'/t\in F$.
> If $t'\in F$, then for any polynomial $f(t)\in F[t]$ of positive degree, $(f(t))'$ is a polynomial in
> $F[t]$ of the same degree as $f(t)$, or degree one less, according as the highest coefficient of $f(t)$
> is not, or is, a constant. If $t'/t\in F$, then for any nonzero $a\in F$ and any nonzero integer $n$ we
> have $(at^n)'=ht^n$ for some nonzero $h\in F$, and furthermore, for any polynomial $f(t)\in F[t]$ of
> positive degree, $(f(t))'$ is a polynomial in $F[t]$ of the same degree, and is a multiple of $f(t)$
> only if $f(t)$ is a monomial.*"

**Corollary 1.3 (no $p$ divides $p'$) [PROVED].** Let $F(t)$ be as in Lemma 1.2 and let $p\in F[t]$ be
monic irreducible of degree $e\ge1$, and $p\ne t$ in the case $t'/t\in F$. Then $p\nmid p'$; consequently
for $y\in F(t)$ with $v_p(y)=-m<0$ one has $v_p(y')=-(m+1)$, where $v_p$ is the $p$-adic valuation of
$F(t)$.

*Proof.* If $t'\in F$: $p$ is monic, so its highest coefficient is the constant $1$ and Lemma 1.2 gives
$\deg p'=e-1<e$, and $p'\ne0$ (a polynomial of degree $e-1\ge0$); hence $p\nmid p'$. If $t'/t\in F$:
Lemma 1.2 gives $\deg p'=e$, and if $p\mid p'$ then $p'$ is a multiple of $p$, so $p$ is a monomial
$a t^{e}$; being monic irreducible this forces $p=t$, excluded. For the consequence write $y=c/p^{m}$
with $c\in F[t]_{(p)}$, $p\nmid c$; then $y'=(c'p-mcp')/p^{m+1}$ and $p\nmid mcp'$ (char $0$, $m\ne0$,
$p$ irreducible, $p\nmid c$, $p\nmid p'$), so $v_p(y')=-(m+1)$. $\blacksquare$

**Proposition 1.4 (Liouville's criterion for an exponential monomial, general base) [PROVED].** Let $F$
be a differential field of characteristic $0$, let $F(t)$ be a differential extension with the **same**
constants, $t$ transcendental over $F$, $t'/t=\beta\in F$. Let $f\in F^\times$. Then $f\,t$ has an
elementary antiderivative (over $F(t)$, same constants) **iff** there is $a\in F$ with
$$\boxed{\;a'+a\beta=f\;}$$
in which case $\int f t\,dx=a\,t$.

*Proof.* ($\Leftarrow$) $(at)'=(a'+a\beta)t=ft$. ($\Rightarrow$) By Theorem 1.1 applied to the field
$F(t)$, $ft=v'+\sum_ic_iu_i'/u_i$ with $c_i$ constants and $u_i,v\in F(t)^\times$. Since $F[t]$ is a UFD
with fraction field $F(t)$ and $u\mapsto u'/u$ is additive on products, we may factor each $u_i$ and
assume that every $u_i$ is either in $F^\times$ or a monic irreducible of $F[t]$, the latter pairwise
distinct. Expand $v$ in partial fractions over $F[t]$. If some monic irreducible $p\ne t$ has
$v_p(v)=-m<0$, then $v_p(v')=-(m+1)\le-2$ by Corollary 1.3, whereas $v_p\bigl(\sum c_iu_i'/u_i\bigr)\ge-1$
(each $u_i'/u_i$ has at worst a simple pole at $p$, by Cor. 1.3 again) and $v_p(ft)\ge0$; the orders
cannot balance. Hence $v\in F[t,t^{-1}]$. If some $u_i$ is a monic irreducible $p\ne t$, then
$c_iu_i'/u_i$ contributes a pole at $p$ of order exactly $1$ (as $p\nmid p'$) which nothing else on
either side has, so $c_i=0$. Therefore $\sum_ic_iu_i'/u_i\in F$ (using $t'/t=\beta\in F$ for the $u_i=t$
terms, and $u_i\in F$ for the rest). Writing $v=\sum_jb_jt^j$ (finite, $b_j\in F$), Lemma 1.2 gives
$v'=\sum_j(b_j'+j\beta b_j)t^j$. Comparing coefficients of $t^1$ in $ft=v'+(\text{element of }F)$ yields
$f=b_1'+b_1\beta$; take $a=b_1$. $\blacksquare$

**Lemma 1.4a (ascent: from $\mathbb C(x)$-elementary to $K$-elementary) [PROVED].** *(Referee round 1,
must-fix 1: this step is what connects the wording of Theorems 1.8 and 1.10 to the hypothesis of
Proposition 1.4, and it was missing.)* Let $K$ be **any** differential subfield of $\mathcal M(\Omega')$
with $\mathbb C(x)\subseteq K$ — below, $K=K_n$ of §1.2 or $K=F(\theta)$ of §1.5 — and let $f\in K$.
Suppose $\int f\,dx$ is elementary in the sense of the standing convention: some elementary
differential extension $\mathcal L=\mathbb C(x)(t_1,\dots,t_M)$ of $\mathbb C(x)$ with constant field
$\mathbb C$, realised inside the same ambient $\mathcal M(\Omega')$ (Convention 1.0(b)), contains a $y$
with $y'=f$. Then the compositum
$$K\cdot\mathcal L=K(t_1,\dots,t_M)$$
is an **elementary differential extension of $K$**, its constant field is still $\mathbb C$, and it
contains $y$. Consequently Theorem 1.1 applies over $K$, and Proposition 1.4 may be used.

*Proof.* Each $t_i$ is algebraic over, or a logarithm or an exponential of an element of,
$\mathbb C(x)(t_1,\dots,t_{i-1})\subseteq K(t_1,\dots,t_{i-1})$; the very same relation therefore
exhibits $t_i$ as an algebraic, logarithmic or exponential step over $K(t_1,\dots,t_{i-1})$. So
$K(t_1,\dots,t_M)$ is an elementary extension of $K$ in Rosenlicht's sense, and it contains $y\in
\mathcal L$. Constants: by Convention 1.0(b) the whole tower sits inside $\mathcal M(\Omega')$ with
$\Omega'$ connected, so a member with vanishing derivative is a complex constant — this is exactly
Rosenlicht's p.-968 remark quoted in §1.1. (In a purely abstract setting one argues step by step
instead: an algebraic step adjoins only constants algebraic over $\mathbb C$, hence none, because
Convention 1.0(a) $\mathbb C$ is algebraically closed; a transcendental exponential or logarithmic step
adjoins no constants. Hypotheses (a) and (b) are used nowhere else in this file.) $\blacksquare$

### 1.2 The tower field: algebraic independence and the exponents

**Lemma 1.5 (dominance) [PROVED].** Work with germs as $x\to+\infty$ along $\mathbb R$. Order the
symbols $\ell\prec x\prec E_1\prec\cdots\prec E_n$ and, for exponent vectors
$a=(a_{-1},a_0,a_1,\dots,a_n)\in\mathbb Z^{n+2}$, write
$\mu_a:=\ell^{a_{-1}}x^{a_0}E_1^{a_1}\cdots E_n^{a_n}$. If $a\ne b$ and $j$ is the largest index at
which they differ with $a_j>b_j$, then $\mu_a/\mu_b\to+\infty$.

*Proof.* $\ln(\mu_a/\mu_b)=c_n\ln E_n+\cdots+c_1\ln E_1+c_0\ln x+c_{-1}\ln\ell$ with $c=a-b$,
$c_j\ge1$, $c_i=0$ for $i>j$, and $\ln E_k=E_{k-1}\ell$. If $j\ge1$ the leading term is
$c_jE_{j-1}\ell$ with $c_j\ge1$, while all remaining terms are bounded in absolute value by
$C(E_{j-2}\ell+\ln x+\ln\ell)$ (with $E_{-1}:=0$, so at $j=1$ the bound is $C(\ln x+\ln\ell)$).
Now split (referee round 1, must-fix 2 — the identity $E_{j-1}=e^{E_{j-2}\ell}$ is **false at $j=1$**
under the convention $E_{-1}:=0$, since $E_0=x\ne1$): for $j=1$ the ratio is
$E_0\ell/(C\ln x+C\ln\ell)=x\ell/(C\ln x+C\ln\ell)\to\infty$ directly; for $j\ge2$ we have
$E_{j-1}=e^{E_{j-2}\ell}$, so $E_{j-1}\ell/(CE_{j-2}\ell+C\ln x+C\ln\ell)\to\infty$. If $j=0$
the expression is $c_0\ln x+c_{-1}\ln\ell$ with $c_0\ge1$, and $\ln x/\ln\ell\to\infty$. If $j=-1$ it is
$c_{-1}\ln\ell\to+\infty$. $\blacksquare$

**Theorem 1.6 (algebraic independence of the $x$-towers) [PROVED].** For every $n\ge0$ the functions
$\ell,x,E_1,\dots,E_n$ are algebraically independent over $\mathbb C$. Hence
$$k_n:=\mathbb C(x,\ell,E_1,\dots,E_{n-1}),\qquad K_n:=k_n(E_n)=k_{n-1}(E_{n-1})(E_n)$$
(for $n\ge1$; set $k_0:=k_1=\mathbb C(x,\ell)$, only ever used as a base field)
are rational function fields in $n+1$, resp. $n+2$, independent generators, $E_n$ is transcendental
over $k_n$, and $\operatorname{trdeg}_{\mathbb C}K_n=n+2$.

*Proof.* Verbatim the argument of `third_superroot_transcendence.md` Thm 2.1 with Lemma 1.5 in place of
its Lemma 2.0: let $P\ne0$ be a polynomial, let $\mu$ be its monomial maximal for the (total) order of
Lemma 1.5, with coefficient $c\ne0$; every other monomial is $o(\mu)$, and there are finitely many, so
$P(\ell,x,E_1,\dots,E_n)=c\mu(1+o(1))\ne0$ for large $x$. A polynomial relation would have to hold on
all of $\Omega$, hence on $(1,\infty)$. $\blacksquare$

**Lemma 1.7 (the exponents) [PROVED].** Put $\eta_n:=E_{n-1}\ell$, so $E_n=e^{\eta_n}$ and
$E_n'/E_n=\eta_n'$. Then
$$\eta_1'=\ell+1,\qquad \eta_n'=\gamma_{n-1}E_{n-1}\ (n\ge2),\qquad
\gamma_{k}:=\eta_{k}'\,\ell+\frac1x\in k_{k}\setminus\{0\},$$
and $\gamma_k\ne0$ for every $k\ge1$. In particular $E_n$ is an exponential monomial over $k_n$ in the
sense of Lemma 1.2, and $k_n$, $K_n$ have constant field $\mathbb C$.

*Proof.* $\eta_1=x\ell$ gives $\eta_1'=\ell+1$. For $n\ge2$,
$\eta_n'=(E_{n-1}\ell)'=E_{n-1}'\ell+E_{n-1}/x=E_{n-1}\eta_{n-1}'\ell+E_{n-1}/x=\gamma_{n-1}E_{n-1}$.
$\gamma_1=(\ell+1)\ell+1/x\ne0$ (a nonzero polynomial in the independent $x,\ell$); for $k\ge2$,
$\gamma_k=\gamma_{k-1}E_{k-1}\ell+1/x$ is a degree-$1$ polynomial in $E_{k-1}$ over $k_{k-1}$ with
nonzero leading coefficient $\gamma_{k-1}\ell$ (induction), hence nonzero by Theorem 1.6. Constants:
$k_n,K_n\subset\mathcal M(\Omega)$ and $\Omega$ is connected. $\blacksquare$

### 1.3 $\int x^x\,dx$ is not elementary — the case $n=2$ in full

**Theorem 1.8 [PROVED].** $\int x^x\,dx$ is not elementary.

*Proof.* Take $F:=k_1=\mathbb C(x,\ell)$ and $t:=E_1=x^x=e^{x\ell}$; by Theorem 1.6, $t$ is transcendental
over $F$; by Lemma 1.7, $t'/t=\beta:=\ell+1\in F$; the constants of $F(t)=K_1$ are $\mathbb C$
(Lemma 1.7). Suppose $\int x^x\,dx$ is elementary, i.e. (standing convention) some elementary
extension of $\mathbb C(x)$ with constants $\mathbb C$ contains an antiderivative. By **Lemma 1.4a**
with $K=K_1=F(t)$ that antiderivative lies in an elementary extension **of $K_1$** with constants
$\mathbb C$, so Proposition 1.4 applies with $f=1$ and there is
$a\in\mathbb C(x,\ell)$ with
$$a'+(\ell+1)a=1 .\tag{1.1}$$
It remains to prove (1.1) has no solution in $\mathbb C(x,\ell)$. Note $\ell$ is transcendental over
$\mathbb C(x)$ with $\ell'=1/x\in\mathbb C(x)$ (Theorem 1.6 with $n=0$; or directly: if $\ell$ were
algebraic, the leading coefficient of the minimal polynomial would give $r\in\mathbb C(x)$ with
$r'=-n/x$, impossible since the derivative of a rational function has zero residue at every pole while
$1/x$ has residue $1$). So Lemma 1.2 applies to $\mathbb C(x)\subset\mathbb C(x)(\ell)$ in its
"$t'\in F$" form.

*Case 1: $a\in\mathbb C(x)[\ell]$.* Write $a=\sum_{i=0}^{d}c_i\ell^i$, $c_d\ne0$, $d\ge0$. By Lemma 1.2
(or directly, $a'=\sum_i(c_i'\ell^i+ic_i\ell^{i-1}/x)$) we have $\deg_\ell a'\le d$, whereas
$\deg_\ell\bigl((\ell+1)a\bigr)=d+1$ with leading coefficient $c_d\ne0$. Hence
$\deg_\ell\bigl(a'+(\ell+1)a\bigr)=d+1\ge1$, contradicting $\deg_\ell 1=0$. (For $a=0$, (1.1) reads
$0=1$.)

*Case 2: $a\notin\mathbb C(x)[\ell]$.* Some monic irreducible $p\in\mathbb C(x)[\ell]$ has
$m:=-v_p(a)\ge1$. By Corollary 1.3, $v_p(a')=-(m+1)$, while $v_p\bigl((\ell+1)a\bigr)\ge v_p(a)=-m$.
Hence $v_p\bigl(a'+(\ell+1)a\bigr)=-(m+1)\le-2$, contradicting $v_p(1)=0$. $\blacksquare$

**Remark 1.9.** The two cases are the exact analogue of Rosenlicht's own worked examples
($\int e^{z^2}dz$, $\int(e^z/z)dz$, p. 970), where the corresponding equations are $1=a'+2za$ and
$1/z=a'+a$ over $\mathbb C(z)$. The extra work here is only that the base field is
$\mathbb C(x,\ell)$ rather than $\mathbb C(x)$: hence the two-case ($\ell$-degree / $\ell$-pole) split.

### 1.4 The general tower

**Theorem 1.10 (main, Part A) [PROVED].** For every $n\ge2$ the power tower
$x\uparrow\uparrow n=E_{n-1}$ has **no** elementary antiderivative: there is no elementary differential
extension of $\mathbb C(x)$ with constant field $\mathbb C$ containing a $y$ with $y'=x\uparrow\uparrow n$.

*Proof.* Write $N:=n-1\ge1$, so $x\uparrow\uparrow n=E_N$. Take $F:=k_N$, $t:=E_N$; by Theorem 1.6 $t$ is
transcendental over $F$, by Lemma 1.7 $t'/t=\beta:=\eta_N'\in F$ and the constants are $\mathbb C$.
By **Lemma 1.4a** (applied with $K=K_N$) an elementary antiderivative of $E_N$ is an
antiderivative in an elementary extension of $K_N$ with constants $\mathbb C$, so Proposition 1.4
applies with $f=1$ and forces some $a\in k_N$ with
$$a'+\eta_N'\,a=1 .\tag{1.2}$$
For $N=1$ this is (1.1), settled by Theorem 1.8. Let $N\ge2$ and put $s:=E_{N-1}$,
$\beta_-:=\eta_{N-1}'\in k_{N-1}$, $\gamma:=\gamma_{N-1}\in k_{N-1}^\times$ (Lemma 1.7), so that
$k_N=k_{N-1}(s)$, $s'/s=\beta_-\in k_{N-1}$, $s$ transcendental over $k_{N-1}$, and by Lemma 1.7
$\eta_N'=\gamma\,s$. Equation (1.2) becomes
$$a'+\gamma\,s\,a=1,\qquad a\in k_{N-1}(s).\tag{1.3}$$

*Case 1: $a\in k_{N-1}[s,s^{-1}]$,* say $a=\sum_{j=\mu}^{d}a_js^j$ with $a_d\ne0\ne a_\mu$, $\mu\le d$
(and $a\ne0$, else $0=1$; the letter $\mu$ is used for the lower index because $p$ is reserved for
monic irreducibles in Case 2). By Lemma 1.2, $a'=\sum_j(a_j'+j\beta_-a_j)s^j$ has $s$-degree $\le d$ and
$s$-order $\ge\mu$, while $\gamma sa=\sum_j\gamma a_js^{j+1}$ has degree exactly $d+1$ with leading
coefficient $\gamma a_d\ne0$ and order $\mu+1$. Comparing the coefficient of $s^{d+1}$ in (1.3): if
$d+1\ne0$ the right side contributes nothing there, so $\gamma a_d=0$ — false. Hence $d=-1$, so
$\mu\le d=-1<0$; now compare the coefficient of $s^{\mu}$: $\gamma sa$ contributes nothing at $s^\mu$
(its order is $\mu+1$) and the right side contributes nothing ($\mu\ne0$), so
$a_\mu'+\mu\beta_-a_\mu=0$, i.e. $(a_\mu s^\mu)'=0$ — contradicting
Lemma 1.2, which says $(a_\mu s^\mu)'=hs^\mu$ with $h\in k_{N-1}$ **nonzero** for $a_\mu\ne0$,
$\mu\ne0$. (In the degenerate sub-case $\mu=d=-1$ the same bottom coefficient does the work; the
top comparison then only yields the consistency relation $\gamma a_{-1}=1$ at $s^0$, which is not
itself a contradiction.)

*Case 2: $a\notin k_{N-1}[s,s^{-1}]$,* i.e. some monic irreducible $p\in k_{N-1}[s]$, $p\ne s$, has
$m:=-v_p(a)\ge1$. Corollary 1.3 gives $v_p(a')=-(m+1)$, while $v_p(\gamma sa)\ge-m$; so
$v_p(a'+\gamma sa)=-(m+1)\le-2\ne0=v_p(1)$. Contradiction. $\blacksquare$

**Remark 1.11 (what makes it work uniformly).** Only two features of the tower are used: (i) each
$E_k$ is an *exponential monomial* over the field generated by its predecessors (Lemma 1.7), and
(ii) the exponent derivative $\eta_N'$ is **not** in $k_{N-1}$ but is $\gamma\cdot E_{N-1}$, of
$E_{N-1}$-degree exactly $1$ with nonzero coefficient. It is (ii) that kills the Laurent case in one
line: multiplication by $\eta_N'$ strictly raises the $E_{N-1}$-degree, so no cancellation against
$a'$ (which cannot raise it) is possible. The same proof shows more:

**Corollary 1.12 [PROVED].** Let $n\ge3$, $N=n-1$, and let $f\in k_{N-1}^\times$ (so $f$ involves
none of $E_{N-1},E_N$; e.g. any $f\in\mathbb C(x,\ell)^\times$). Then $\int f\cdot(x\uparrow\uparrow n)\,dx$ is not
elementary. *Proof.* Identical to Theorem 1.10 with (1.3) replaced by $a'+\gamma sa=f$: since
$\deg_sf=\operatorname{ord}_sf=0$, comparing the coefficient of $s^{d+1}$ still forces $d=-1$ (for
**every** $d\ne-1$ — whether $d\ge0$ or $d\le-2$ — the right-hand side has no $s^{d+1}$ term), and
then $\mu\le-1$ still gives $a_\mu'+\mu\beta_-a_\mu=0$, impossible by Lemma 1.2; Case 2 is verbatim,
$v_p(f)=0$. Lemma 1.4a supplies the ascent, exactly as in Theorem 1.10. $\blacksquare$

**Corollary 1.13 (height 2, weighted) [PROVED].** $\int x^{-x}dx$ and $\int x^{x}\ln x\,dx$ are not
elementary — while $\int x^{x}(\ln x+1)dx=x^{x}$ **is**. *Proof.* For $x^{-x}=E_1^{-1}$ apply
Proposition 1.4 with $t=E_1^{-1}$ (an exponential monomial, $t'/t=-(\ell+1)$) and $f=1$: the equation is
$a'-(\ell+1)a=1$, and both cases of Theorem 1.8 apply unchanged (the $\ell$-degree still jumps by $1$;
$v_p$ still drops by $1$). For $f=\ell$ the equation is $a'+(\ell+1)a=\ell$: Case 2 is unchanged, and in
Case 1 the degree count now forces $d+1=1$, i.e. $a=c_0\in\mathbb C(x)$, whence
$c_0'+c_0\ell+c_0=\ell$: the $\ell^1$ coefficient gives $c_0=1$, and the $\ell^0$ coefficient must
then **vanish**, i.e. $c_0'+c_0=0$, whereas $c_0=1$ gives $c_0'+c_0=1$ — contradiction. (Lemma 1.4a
again supplies the ascent.) The positive statement is $(x^x)'=x^x(\ell+1)$. $\blacksquare$

**Remark 1.13a.** Corollary 1.13 gives a second proof of Theorem 1.8: $\int x^x(\ell+1)dx$ is elementary
and $\int x^x\ell\,dx$ is not, so $\int x^x dx$ cannot be. It also shows the weight matters at height
$2$ — unlike height $\ge3$ (Corollary 1.12), where no weight from the lower field can help.

### 1.5 The deformed integrand $\int M_q(x,x)\,dx$

Fix $q\in(0,1)$, $\alpha=(1-q)/q>0$, and recall (DEFINITIONS.md §2)
$M_q(x,x)=\Phi_q^{-1}\bigl(x\Phi_q(x)\bigr)=\frac1\alpha W\bigl(\alpha x^xe^{\alpha x^2}\bigr)$.

**Proposition 1.14 (the integrand is one $W$-step over an elementary tower) [PROVED].** Put
$$P:=e^{\alpha x^{2}},\qquad g:=x^{x}P=E_1P\in F^\times,\qquad
F:=\mathbb C\bigl(x,\ell,E_1,P\bigr),\qquad \theta:=\alpha M_q(x,x).$$
Then $F$ is an elementary (indeed exponential–logarithmic) tower over $\mathbb C(x)$ with constants
$\mathbb C$, $\theta=W(\alpha g)$, and
$$\boxed{\;\theta'=\frac{\theta\,g'}{g\,(1+\theta)}\;}$$
i.e. $\theta$ is exactly a **$W$-step** over $F$ with datum $g$ (equivalently $\alpha g$: only
$g'/g=(\alpha g)'/(\alpha g)$ enters the step, while Prop. 3.2's normalisation $\theta e^{\theta}=
\alpha g$ fixes the constant) in the sense of
`third_superroot_transcendence.md` Def. 3.1(d) (= `inverse_structure.md` §5). Hence
$M_q(x,x)=\theta/\alpha\in\mathcal E(W)$ with $W$-depth $\le1$, for every $q\in(0,1)$.

*Proof.* $m:=M_q(x,x)$ satisfies $(1-q)m+q\ln m=x\bigl[(1-q)x+q\ln x\bigr]$; dividing by $q$,
$$\alpha m+\ln m=\alpha x^{2}+x\ell=\ln\bigl(e^{\alpha x^2}x^x\bigr)=\ln g .$$
Adding $\ln\alpha$: $\theta+\ln\theta=\ln(\alpha g)$, i.e. $\theta e^{\theta}=\alpha g$ with
$\theta>0<\alpha g$, so $\theta=W(\alpha g)$ on the principal branch (DEFINITIONS.md §2).
Differentiating $\theta e^\theta=\alpha g$: $\theta'e^{\theta}(1+\theta)=\alpha g'$, and
$e^{\theta}=\alpha g/\theta$, so $\theta'\alpha g(1+\theta)/\theta=\alpha g'$, which is the display.
$F$ is a tower $\mathbb C(x)\subset\mathbb C(x,\ell)\subset\mathbb C(x,\ell,E_1)\subset F$ of a
logarithm and two exponentials ($P'/P=2\alpha x$); its constants are $\mathbb C$ as a subfield of
$\mathcal M(\Omega)$. $\blacksquare$

**Proposition 1.15 (the precise reduction) [PROVED].** If $\int M_q(x,x)\,dx$ is elementary, then in
$K:=F(\theta)$ there are $c_1,\dots,c_r\in\mathbb C$ and $u_1,\dots,u_r,v\in K^\times$ with
$$\frac\theta\alpha=v'+\sum_{i=1}^{r}c_i\frac{u_i'}{u_i}.$$
*Proof.* Lemma 1.4a with this $K$ (a differential subfield of $\mathcal M(\Omega')$ containing
$\mathbb C(x)$) turns the hypothesis into: an antiderivative of $\theta/\alpha$ lies in an elementary
extension of $K$ with constants $\mathbb C$. Now apply Theorem 1.1 over $K$ with
$a=\theta/\alpha\in K$. $\blacksquare$

**Status: [OPEN].** Whether such $v,u_i$ exist is **not** decided here. The obstruction is precise and
is exactly the gap named in `third_superroot_transcendence.md` §3.3: a $W$-step is neither an
exponential nor a logarithmic monomial, so Lemma 1.2 — the engine of every argument in §§1.3–1.4 — is
unavailable over $F(\theta)$. Concretely: $F[\theta]$ is **not** closed under $'$ (only
$F[\theta,(1+\theta)^{-1}]$ is), and for a monic irreducible $R\in F[\theta]$ of degree $e$ with
$R\notin\{\theta,1+\theta\}$ the analogue of Corollary 1.3 fails to be automatic — writing
$R=\theta^e+r_{e-1}\theta^{e-1}+\cdots$, $R\mid R'$ forces
$(1+\theta)R'=\bigl(r_{e-1}'+e\,g'/g\bigr)R$, whose constant term reads $r_0'=(r_{e-1}'+eg'/g)r_0$,
i.e. $r_0=C\,g^{e}e^{r_{e-1}}$ — a condition that is *consistent* (e.g. $r_{e-1}=0$, $r_0=Cg^e$)
rather than absurd. Ruling those out is the missing structure theorem, not a computation.

**Remark 1.16 (the two endpoints).** $\alpha\to0$ ($q\to1$) gives $M_1(x,x)=x^x$, whose integral is
**not** elementary (Theorem 1.8); $\alpha\to\infty$ ($q\to0$) gives $M_0(x,x)=x^{2}$, whose integral
$x^3/3$ **is**. So the deformed family runs between the two possible answers, and no soft argument can
settle the interior: the answer, if uniform in $q\in(0,1)$, must be "not elementary", and a proof must
survive the $q\to0$ degeneration, where $g=x^xe^{\alpha x^2}$ has its exponential part blowing up.

---

## 2. Part B — the sophomore's dream at every height, and its deformation

### 2.1 Height 2 (Bernoulli)

**Theorem 2.1 [PROVED; attribution CITED].**
$$\int_0^1x^{x}dx=\sum_{n\ge1}\frac{(-1)^{n+1}}{n^{n}},\qquad
\int_0^1x^{-x}dx=\sum_{n\ge1}\frac1{n^{n}} .$$

*Proof.* $x^{\pm x}=e^{\pm x\ell}=\sum_{k\ge0}(\pm x\ell)^k/k!$; on $(0,1]$, $|x\ell|\le1/e$, so the
series converges uniformly there and may be integrated term by term. With
$$\int_0^1x^{m}\ell^{p}dx=\frac{(-1)^pp!}{(m+1)^{p+1}}\qquad(m>-1,\ p\in\mathbb Z_{\ge0})\tag{2.1}$$
(substitute $x=e^{-s}$: $\int_0^\infty s^pe^{-(m+1)s}ds=p!/(m+1)^{p+1}$), the $k$-th term is
$(\pm1)^k(-1)^kk!/\bigl(k!(k+1)^{k+1}\bigr)$, giving $\sum_{k\ge0}(\mp1)^{k}(k+1)^{-(k+1)}$. $\blacksquare$

*Attribution.* The pair is the "sophomore's dream", attributed to **Johann Bernoulli, 1697**; the name
and the attribution are recorded in J. M. Borwein, D. H. Bailey, R. Girgensohn, *Experimentation in
Mathematics: Computational Paths to Discovery*, A K Peters (2004), pp. 4 and 44. **[CITED-unverified]**
— neither Bernoulli's *Opera* nor the Borwein–Bailey–Girgensohn pages were opened in this session; the
bibliographic record is from secondary sources (Wikipedia, *Sophomore's dream*, retrieved 2026-08-27).
Nothing here is load-bearing on the attribution: Theorem 2.1 is proved above.

**Numerics [NUMERICAL], 30 significant digits** (`tests/test_tower_integrals.py`, mpmath 50 dps,
Gauss–Legendre *and* tanh–sinh quadrature; series and both quadratures agree to $>30$ digits):
$$\int_0^1x^xdx=0.783430510712134407059264386527,\qquad
\int_0^1x^{-x}dx=1.29128599706266354040728259060 .$$

### 2.2 Height 3: the naive expansion **diverges**

The obvious route — expand the outer exponential of $x^{x^x}=e^{x^x\ell}$, then $x^{xk}=e^{kx\ell}$, then
integrate with (2.1) — produces the double family
$$a_{k,j}:=\frac{(-1)^{k+j}k^{j}(k+j)!}{k!\,j!\,(j+1)^{k+j+1}}\qquad(k,j\ge0,\ 0^0:=1).$$

**Proposition 2.2 [PROVED].** $\sum_{k,j}a_{k,j}$ is **not** summable, and neither iterated order works
naively: $a_{k,0}=(-1)^k$ for every $k$ (so the $j=0$ row diverges and
$\sum_{k,j}|a_{k,j}|=\infty$), and the $k$-th row sum
$c_k:=\sum_{j\ge0}a_{k,j}=\frac1{k!}\int_0^1(x^x\ell)^kdx=(-1)^kd_k$ satisfies
$$0\le 1-d_k\le\frac{k(k+1)}{2^{\,k+2}}\longrightarrow0,$$
so $c_k\not\to0$ and $\sum_kc_k$ diverges as well.

*Proof.* $a_{k,0}=k^0(k)!/(k!\,0!\,1^{k+1})=(-1)^k$. For the rows, $x=e^{-t}$ turns
$d_k=\frac1{k!}\int_0^1e^{kx\ell}|\ell|^kdx$ into
$d_k=\frac1{k!}\int_0^\infty e^{-kte^{-t}}t^ke^{-t}dt=\mathbb E\bigl[e^{-kTe^{-T}}\bigr]$ with
$T\sim\Gamma(k+1,1)$; hence $0\le1-d_k\le\mathbb E[kTe^{-T}]=\frac k{k!}\int_0^\infty t^{k+1}e^{-2t}dt
=\frac{k(k+1)!}{k!\,2^{k+2}}=\frac{k(k+1)}{2^{k+2}}$. $\blacksquare$

Numerically, **starting at $k=2$**, $d_k=0.7069,0.7216,0.7705,0.8253,0.8741,0.9131,0.9422,0.9626,
\dots\to1$ — the divergence is visible, not marginal. The two missing entries are $d_0=1$ and
$$d_1=\int_0^1x^{x}|\ln x|\,dx=\int_0^1x^{x}dx=0.7834305107\ldots,$$
the last equality being a cross-check of §2.1: expanding
$x^{x}|\ln x|=-\sum_{k\ge0}x^{k}\ell^{k+1}/k!$ and using (2.1) gives
$\sum_{k\ge0}(-1)^{k}(k+1)!/\bigl(k!\,(k+1)^{k+2}\bigr)=\sum_{k\ge0}(-1)^{k}(k+1)^{-(k+1)}
=\sum_{n\ge1}(-1)^{n+1}n^{-n}$ again.
(Consistently, $1-d_1=0.2166\le1\cdot2/2^{3}=0.25$.) The cause is structural: at height $2$ the expansion of $e^{x\ell}$ carries a factor
$x^k$ which supplies the $(k+1)^{-(k+1)}$ decay, whereas at height $3$ the outer expansion carries
$(x^x)^k\to1$ as $x\to0^+$ and supplies **no** decay against $\int_0^1|\ell|^kdx=k!$.

### 2.3 Height 3: a convergent double series

**Theorem 2.3 [PROVED].** With $S_2(M,k)$ the Stirling numbers of the second kind,
$$\boxed{\;\int_0^1x^{x^{x}}dx=\sum_{k\ge0}\ \sum_{M\ge k}(-1)^{k+M}\,
\frac{S_2(M,k)\,(k+M)!}{M!\,(M+2)^{\,k+M+1}}\;}$$
and the double series converges **absolutely**.

*Proof.* Write $u(x):=\ell\,(x^x-1)$, so that
$$x^{x^{x}}=e^{\ell x^{x}}=e^{\ell}\,e^{\ell(x^x-1)}=x\,e^{u(x)} .$$
$u$ is continuous on $(0,1]$ with $u(1)=0$ and $u(0^+)=0$ (since $|x^x-1|=|e^{x\ell}-1|\le
x|\ell|e^{1/e}$ and $x\ell^2\to0$), hence bounded; numerically $\|u\|_\infty=0.4763332870\ldots$.
Now $u=\sum_{m\ge1}x^m\ell^{m+1}/m!$, so for $k\ge0$
$$u^{k}=\sum_{M\ge k}\Bigl(\sum_{\substack{m_1+\cdots+m_k=M\\ m_i\ge1}}\prod_i\frac1{m_i!}\Bigr)
x^{M}\ell^{M+k}=\sum_{M\ge k}\frac{k!\,S_2(M,k)}{M!}\,x^{M}\ell^{M+k},$$
because $\sum_{m_i\ge1,\sum m_i=M}\prod1/m_i!=[z^M](e^z-1)^k=k!S_2(M,k)/M!$. Hence, using (2.1) with
the extra factor $x$,
$$\int_0^1x\,\frac{u^k}{k!}dx=\sum_{M\ge k}\frac{S_2(M,k)}{M!}\,(-1)^{M+k}\frac{(M+k)!}{(M+2)^{M+k+1}} .$$
*Absolute convergence and the interchange.* Replacing $\ell$ by $|\ell|$ everywhere replaces $u$ by
$\bar u(x):=|\ell|\bigl(e^{x|\ell|}-1\bigr)\ge|u(x)|$, which is again continuous on $(0,1]$ with limits
$0$ at both ends (at $x=e^{-t}$: $\bar u=t(e^{te^{-t}}-1)\le t^2e^{-t}e^{1/e}$), hence bounded; and the
sum of the absolute values of all terms is exactly $\int_0^1xe^{\bar u(x)}dx<\infty$ by monotone
convergence. So Fubini–Tonelli licenses both the term-by-term integration and any rearrangement.
$\blacksquare$

**Numerics [NUMERICAL], 30 significant digits.** Series (truncated $k\le60$, $M\le140$) versus
Gauss–Legendre and tanh–sinh quadrature at 50 dps — all three agree to $5\times10^{-51}$:
$$\int_0^1x^{x^{x}}dx=0.573121567043619582758830285084 .$$
Row sizes decay geometrically-plus: $|{\rm row}_k|=0.5,\,6.35\cdot10^{-2},\,8.53\cdot10^{-3},\,
9.58\cdot10^{-4},\dots,\,4.0\cdot10^{-104}$ at $k=60$.

### 2.4 General height: the multiple series

Write $t_n:=x\uparrow\uparrow n$ ($t_1=x$, $t_{n+1}=x^{t_n}$ on $(0,1]$).

**Lemma 2.4 (uniform bounds on $(0,1]$) [PROVED].** There are constants $C_n$ with, for all $x\in(0,1]$,
$$t_n\le C_nx\ (n\text{ odd}),\qquad |t_n-1|\le C_nx|\ell|\ (n\text{ even}).$$
Consequently the functions
$$w_n:=t_{n-1}\,\ell\ (n\text{ even}),\qquad w_n:=(t_{n-1}-1)\,\ell\ (n\text{ odd}),$$
are **bounded** on $(0,1]$ (indeed $|w_n|\le C_{n-1}/e$, resp. $|w_n|\le4C_{n-1}/e^2$), and
$$t_n=e^{w_n}\ (n\text{ even}),\qquad t_n=x\,e^{w_n}\ (n\text{ odd}).$$

*Proof.* Induction, using $\sup_{(0,1]}x|\ell|=1/e$ and $\sup_{(0,1]}x\ell^2=4/e^2$. Base $t_1=x$
($C_1=1$). Odd $\to$ even: $t_{n+1}-1=e^{t_n\ell}-1$ with $|t_n\ell|\le C_nx|\ell|\le C_n/e$, and
$|e^y-1|\le|y|e^{|y|}$, so $|t_{n+1}-1|\le C_ne^{C_n/e}x|\ell|$. Even $\to$ odd:
$t_{n+1}=x^{t_n}=xe^{(t_n-1)\ell}$ with $|(t_n-1)\ell|\le C_nx\ell^2\le4C_n/e^2$, so
$t_{n+1}\le xe^{4C_n/e^2}$. The identities $t_n=x^{t_{n-1}}=e^{t_{n-1}\ell}=x\,e^{(t_{n-1}-1)\ell}$ are
trivial. $\blacksquare$

**Proposition 2.5 (structure) [PROVED].** For every $n\ge2$,
$$\int_0^1t_n\,dx=\sum_{k\ge0}\frac1{k!}\int_0^1x^{\varepsilon}w_n^{k}\,dx,
\qquad\varepsilon:=\tfrac{1-(-1)^n}2\in\{0,1\},$$
with **absolute** convergence, and expanding $w_n$ recursively by Lemma 2.4 (each level contributing one
summation index, and $\int_0^1x^m\ell^pdx$ evaluated by (2.1)) turns this into an absolutely convergent
$n$-fold series in $\mathbb Q$. Absolute convergence at every stage follows, as in Theorem 2.3, from the
fact that replacing $\ell$ by $|\ell|$ throughout replaces $w_n$ by a bounded $\bar w_n$ and the sum of
absolute values by $\int_0^1x^\varepsilon e^{\bar w_n}dx<\infty$.

Explicitly, at $n=4$ ($w_4=x\ell\,e^{u}$, $u=\ell(x^x-1)$ as in Theorem 2.3) the same computation gives
the absolutely convergent **triple** series
$$\int_0^1x^{x^{x^{x}}}dx=\sum_{k\ge0}\sum_{r\ge0}\sum_{M\ge r}(-1)^{k+r+M}\,
\frac{k^{r}\,S_2(M,r)\,(k+M+r)!}{k!\,M!\,(k+M+1)^{\,k+M+r+1}}\qquad(0^0:=1),$$
verified against quadrature to $4\times10^{-40}$ (`tests/test_tower_integrals.py`):
$$\int_0^1x^{x^{x^{x}}}dx=0.731339779891570998493721841652 .$$
So the pattern is: **height $n$ costs $n-1$ summation indices**, and the naive one-index-per-level
expansion of §2.2 must be replaced at every *odd* level by the factorization $t_n=x\,e^{w_n}$, which is
exactly what restores convergence.

### 2.5 The deformed sophomore's dream

**Theorem 2.6 (exact $q$-derivative, sandwich, monotonicity) [PROVED].** Fix $x>0$ and let
$m=m(q):=M_q(x,x)$, $q\in(0,1)$. Then $m$ is real-analytic in $q$ and
$$\boxed{\ \frac{d}{dq}M_q(x,x)=\frac{m-x^{2}}{q\,\Phi_q'(m)}=\frac{x\ln x-\ln m}{(1-q)\,\Phi_q'(m)},
\qquad\Phi_q'(m)=(1-q)+\frac qm>0 .\ }$$
Moreover, for every $q\in(0,1)$,
$$\operatorname{sign}\bigl(m-x^{2}\bigr)=\operatorname{sign}\bigl((x-2)\ln x\bigr)
=-\operatorname{sign}\bigl(m-x^{x}\bigr),\qquad
\bigl|m-x^{2}\bigr|\le\frac q{1-q}\,\bigl|(x-2)\ln x\bigr| ,$$
$m$ lies strictly between $x^{2}$ and $x^{x}$ whenever those differ, and $q\mapsto M_q(x,x)$ is
strictly increasing for $x\in(0,1)\cup(2,\infty)$, strictly decreasing for $x\in(1,2)$, and constant
for $x\in\{1,2\}$ (values $1$ and $4$ — the universal self-root $2[r]2=4$, `self_root.md` §5).

*Proof.* The implicit-function template of `self_root.md` §3: $\Psi(q,m):=\Phi_q(m)-x\Phi_q(x)$ is
real-analytic with $\partial_m\Psi=\Phi_q'(m)>0$ and $\Psi(q,\cdot)$ a bijection onto $\mathbb R$, so
$$\frac{dm}{dq}=-\frac{\partial_q\Psi}{\partial_m\Psi}
=\frac{\bigl(x\ln x-x^2\bigr)-\bigl(\ln m-m\bigr)}{\Phi_q'(m)}=:\frac N{\Phi_q'(m)}$$
(using $\partial_q\Phi_q(y)=\ln y-y$). Substituting the defining identity in the form
$(1-q)(m-x^2)=q\,(x\ln x-\ln m)$ into $N=(m-x^2)+(x\ln x-\ln m)$ eliminates either part and gives the
two boxed forms, exactly as in `self_root.md` Thm 3.1. For the sign, divide the identity
$(1-q)m+q\ln m=(1-q)x^2+qx\ln x$ by $q$ and set $\xi(y):=\alpha y+\ln y$ (strictly increasing on
$(0,\infty)$, $\xi'\ge\alpha$), $\alpha=(1-q)/q$:
$$\xi(m)=\alpha x^{2}+x\ln x,\qquad \xi(x^{2})=\alpha x^{2}+2\ln x
\ \Longrightarrow\ \xi(m)-\xi(x^{2})=(x-2)\ln x,$$
so $\operatorname{sign}(m-x^2)=\operatorname{sign}((x-2)\ln x)$ and $|m-x^2|\le|(x-2)\ln x|/\alpha$.
Likewise $\xi(m)-\xi(x^{x})=\alpha(x^{2}-x^{x})$, so
$\operatorname{sign}(m-x^{x})=\operatorname{sign}(x^{2}-x^{x})=-\operatorname{sign}((x-2)\ln x)$: $m$ is
strictly between $x^2$ and $x^x$. Monotonicity now transfers from the first boxed form, whose sign is
that of $m-x^2$, constant in $q$. $\blacksquare$

**Corollary 2.7 (the deformed sophomore's dream is strictly increasing in $q$) [PROVED].**
$q\mapsto D(q):=\int_0^1M_q(x,x)\,dx$ is strictly increasing on $(0,1)$, with
$$D(0^+)=\int_0^1x^{2}dx=\tfrac13,\qquad D(1^-)=\int_0^1x^{x}dx=0.78343051071213440705926438652698\ldots$$
*Proof.* For $x\in(0,1)$ one has $(x-2)\ln x>0$, so the integrand is strictly increasing in $q$ at every
such $x$ (Theorem 2.6); integrating a strictly pointwise-increasing family of continuous functions over
a set of positive measure is strictly increasing. The endpoints: $x^{2}\le M_q(x,x)\le x^{x}\le1$ on
$(0,1)$ and $|M_q(x,x)-x^2|\le\frac q{1-q}|(x-2)\ln x|\to0$ pointwise, so dominated convergence gives
$D(0^+)=1/3$. For $D(1^-)$ the sandwich alone gives only $M_q\le x^x$ and hence *some* limit
$\le\int_0^1x^xdx$ (referee round 1, must-fix 3); the limit is identified as follows. On $(0,1)$ both
$m$ and $x^{x}$ lie in $(0,1]$, so on the interval between them $\xi'(y)=\alpha+1/y\ge\alpha+1$, and
$|\xi(m)-\xi(x^{x})|=\alpha|x^{2}-x^{x}|$ (Theorem 2.6) gives
$$\bigl|M_q(x,x)-x^{x}\bigr|\le\frac{\alpha}{\alpha+1}\bigl|x^{2}-x^{x}\bigr|\le\alpha\bigl|x^{2}-x^{x}\bigr|
\xrightarrow[\ q\to1^-\ ]{}0$$
pointwise ($\alpha=(1-q)/q\to0$); with the bound $M_q\le1$, dominated convergence gives
$D(1^-)=\int_0^1x^xdx$. $\blacksquare$

**Table [NUMERICAL]** (30 dps; Gauss–Legendre and tanh–sinh agree to all digits shown;
`tests/test_tower_integrals.py`):

| $q$ | $\int_0^1M_q(x,x)\,dx$ |
|---|---|
| $0$ | $0.333333333333333333333333333333$ |
| $0.25$ | $0.502925562475024156773510924072$ |
| $0.5$ | $0.608067918487909970346892663176$ |
| $0.75$ | $0.697897002735965618732791083841$ |
| $1$ | $0.783430510712134407059264386527$ |

The $q$-derivative formula of Theorem 2.6 was checked against numerical differentiation at
$(x,q)\in\{0.2,0.5,0.9,1.5,3\}\times\{0.3,0.7\}$, agreeing to $12$ digits in both forms.

---

## 3. Part C — height integrals in the Koenigs coordinate

Throughout §3 the notation is that of `third_strip.md` §2 and DEFINITIONS.md §7: $q\in(0,1]$,
$a$ in regime **(A)** ($e_q<a<a_+(q)$, $a\ne1$), $f=f_{q,a}$, $L$ the attracting fixed point,
$\lambda=f'(L)\in(0,1)$, $J$ the immediate basin, $\psi$ the Koenigs function ($\psi(L)=0$,
$\psi'(L)=1$, $\psi\circ f=\lambda\psi$), and
$$T_q(a,h)=\psi^{-1}\bigl(\lambda^{h}\psi(1)\bigr)\qquad(\text{Def. 2.4 of `third_strip.md`}).$$
$\ell$ is **not** used in this section. At $q=1$ this is regular tetration, $T_1(a,n)={}^na$, and the
regime is the classical window $1<a<e^{1/e}$ (`super_root_path.md` §0).

### 3.1 The change of variables

**Theorem 3.1 [PROVED].** For $a\ne1$ in regime (A) and any $h$ in the domain of $T_q(a,\cdot)$
(Prop. 2.5 of `third_strip.md`),
$$\boxed{\ \int_0^hT_q(a,\tau)\,d\tau=\frac1{\ln\lambda}\int_{\psi(1)}^{\lambda^{h}\psi(1)}
\psi^{-1}(u)\,\frac{du}u\ }$$
both integrals being of continuous functions on compact intervals.

*Proof.* Put $u(\tau):=\lambda^{\tau}\psi(1)$. Since $0<\lambda<1$ and $\psi(1)\ne0$ (Prop. 2.3(v) of
`third_strip.md`, using $a\ne1$), $u$ is real-analytic and strictly monotone on $[0,h]$ (or $[h,0]$),
with $u'(\tau)=\ln\lambda\cdot u(\tau)$ and $u(\tau)$ of constant sign $\sigma=\operatorname{sign}\psi(1)$;
in particular $u$ never vanishes, the image is the closed segment between $\psi(1)$ and
$\lambda^h\psi(1)$, and that segment lies in $\psi(J)$: indeed $\lambda^{h}\psi(1)\in\psi(J)$ **is**
the hypothesis that $h$ lies in the domain of $T_q(a,\cdot)$ (`third_strip.md` Prop. 2.5), $\psi(1)\in
\psi(J)$, and $\psi(J)$ is an interval (Prop. 2.3(iv)), hence contains the whole segment between them.
(This replaces a vacuous parenthetical flagged in referee round 1: for $h<0$ the segment extends away
from $0$, so an appeal to $0\in\psi(J)$ alone would not suffice.) On it
$\psi^{-1}$ is continuous. The substitution rule for a $C^1$ monotone change of variable gives
$$\int_0^hT_q(a,\tau)d\tau=\int_0^h\psi^{-1}(u(\tau))\,d\tau
=\int_{u(0)}^{u(h)}\psi^{-1}(u)\,\frac{du}{\ln\lambda\cdot u},$$
which is the claim, since $u(0)=\psi(1)$ and $u(h)=\lambda^h\psi(1)$. $\blacksquare$

**Remark 3.2 (Abel form).** Differentiating $T=\psi^{-1}(\lambda^h\psi(1))$ gives the autonomous flow
$$\frac{dT}{dh}=V(T),\qquad V(y):=\ln\lambda\cdot\frac{\psi(y)}{\psi'(y)}\quad(<0\ \text{above }L,\
>0\ \text{below}),$$
so $h=\int dy/V(y)$ is the Abel function of $f$ and Theorem 3.1 is literally
$\int T\,dh=\int y\,dy/V(y)$. This is the sense in which strip $3$ adjoins the Koenigs function and
rank $4$ the Abel function (`inverse_structure.md` §5.4).

### 3.2 The Koenigs series and its radius

Let $\varphi:=\psi^{-1}$. By Theorem 2.2 of `third_strip.md` $\psi$ is holomorphic near $L$ with
$\psi(L)=0,\psi'(L)=1$, so $\varphi$ is holomorphic near $0$ with
$$\varphi(u)=L+\sum_{m\ge1}c_mu^{m},\qquad c_1=1,\qquad R:=\text{radius of convergence}>0 .$$
The coefficients are computed from $\varphi(\lambda u)=f(\varphi(u))$: writing
$f(L+w)=L+\sum_{k\ge1}f_kw^k$ (so $f_1=\lambda$), comparison of the coefficient of $u^{M}$ gives the
**triangular recursion**
$$\boxed{\ c_M=\frac1{\lambda^{M}-\lambda}\sum_{k=2}^{M}f_k\,
\bigl[u^{M}\bigr]\Bigl(\sum_{m\ge1}c_mu^{m}\Bigr)^{k}\ }\qquad(M\ge2),$$
well posed because $\lambda^{M}\ne\lambda$ for $M\ge2$ and $0<\lambda<1$, and involving only
$c_1,\dots,c_{M-1}$ on the right. (The $f_k$ themselves obey a triangular recursion coming from
$\Phi_q(f(y))=y\Phi_q(a)$: with $G:=f(L+w)-L$, $(1-q)G+q\ln(1+G/L)=\Phi_q(a)\,w$, whose order-$1$ part
returns $f_1=\Phi_q(a)/\Phi_q'(L)=\lambda$ as in DEFINITIONS.md §7.1.)

**Proposition 3.3 (a positive lower bound for $R$) [PROVED].** Let $r,K,\theta$ be as in the
convergence estimate of `third_strip.md` §2.2 — $\theta\in(\lambda,\sqrt\lambda)$, $Kr\le\theta-\lambda$,
$|f(L+w)-L-\lambda w|\le K|w|^2$ for $|w|\le r$ — but **after shrinking $r$** so that $f$ is
holomorphic on the closed disc $|w|\le r$ and the Taylor remainder bound
$|f(L+w)-L-\lambda w|\le K|w|^{2}$ holds *there* (possible because $f$ extends holomorphically near
$L$, `third_strip.md` §2.2; the estimate as stated in that file is for real $w$ only — referee round 1,
must-fix 4). Then $|f(L+w)-L|\le(\lambda+Kr)|w|\le\theta|w|$ on that disc, the geometric argument of
`third_strip.md` §2.2 runs verbatim in the complex disc, and with
$K^\ast:=\frac K\lambda\bigl(1-\frac{\theta^2}\lambda\bigr)^{-1}$ one gets
$|\psi(L+w)-w|\le K^\ast|w|^{2}$ for $|w|\le r$. Then
$$R\ \ge\ \tfrac12\min\bigl(r,\ \tfrac1{2K^\ast}\bigr).$$

*Proof.* Let $\rho:=\min(r,1/(2K^\ast))$ and $|v|<\rho/2$. On the circle $|w|=\rho$,
$$\bigl|\bigl(\psi(L+w)-v\bigr)-\bigl(w-v\bigr)\bigr|=|\psi(L+w)-w|\le K^\ast\rho^{2}\le\rho/2
<\rho-|v|\le|w-v| ,$$
so by Rouché $\psi(L+\cdot)-v$ and $w-v$ have the same number of zeros in $|w|<\rho$, namely one.
Hence $\psi(L+\cdot)$ is a bijection from an open subset of $|w|<\rho$ onto $|v|<\rho/2$, and its
inverse $\varphi$ is holomorphic there; so $R\ge\rho/2$. $\blacksquare$

**Theorem 3.4 (the height integral as a Koenigs series) [PROVED].** Assume $|\psi(1)|<R$. Put
$u_0:=\psi(1)$ and $u_h:=\lambda^{h}\psi(1)$. Then for every $h\ge0$
$$\boxed{\ \int_0^hT_q(a,\tau)\,d\tau
= L\,h+\frac1{\ln\lambda}\Bigl[(u_h-u_0)+\sum_{m\ge2}\frac{c_m}m\bigl(u_h^{m}-u_0^{m}\bigr)\Bigr]\ }$$
and, letting $h\to\infty$ (so $u_h\to0$ and $T_q(a,h)\to L$ geometrically),
$$\int_0^{\infty}\bigl(T_q(a,\tau)-L\bigr)d\tau=\frac1{|\ln\lambda|}
\Bigl[u_0+\sum_{m\ge2}\frac{c_m}mu_0^{m}\Bigr]\qquad\text{(the total excess).}$$
For $h<0$ (possible when $e_q<a<1$, where the domain is all of $\mathbb R$, Prop. 2.5(3) of
`third_strip.md`) the same formula holds as long as $|u_h|=\lambda^{h}|\psi(1)|<R$.

*Proof.* On the segment from $u_0$ to $u_h$ — which is contained in $\{|u|\le\max(|u_0|,|u_h|)\}$, a
compact subset of the disc of convergence — the series $\varphi(u)/u=L/u+1+\sum_{m\ge2}c_mu^{m-1}$
converges uniformly, so it may be integrated term by term against $du$. By Theorem 3.1,
$$\int_0^hT_qd\tau=\frac1{\ln\lambda}\Bigl[L\ln\frac{u_h}{u_0}+(u_h-u_0)
+\sum_{m\ge2}\frac{c_m}m\bigl(u_h^m-u_0^m\bigr)\Bigr],$$
and $\ln(u_h/u_0)=\ln\lambda^{h}=h\ln\lambda$ (the ratio is positive), which produces the term $Lh$.
$\blacksquare$

**Remark 3.5 (no closed form).** The right-hand side is not elementary in $h$ in any known sense: it is
built from $\psi$, which is exactly the transcendental object strip $3$ adjoins (`inverse_structure.md`
§5.4, `third_superroot_transcendence.md` §4.4). We do **not** claim a non-elementarity theorem for
$\int_0^hT_q(a,\tau)d\tau$ — that would need a Liouville argument over a differential field containing
$\psi$, which is [OPEN] for the same reason as §1.5.

### 3.3 Numerics at three bases [NUMERICAL]

`tests/test_tower_integrals.py` group 8. The table below was produced at 60 dps with the Koenigs
series truncated at $m\le60$, and is re-derived independently in the test at 80 dps with $m\le50$,
agreeing to $>28$ digits. The
coefficients $c_m$ from the recursion of §3.2, and $\psi(1)$ from the *definition*
$\psi=\lim_n\lambda^{-n}(f^{\circ n}-L)$ (iterated until $|f^{\circ n}(1)-L|<10^{-30}$), so the series
and the value $\psi(1)$ come from independent computations. **Reproduction warning** (referee
round 1): that limit divides by $\lambda^{n}$, a quantity of the size of the stopping tolerance, so it
loses $n\log_{10}(1/\lambda)$ digits to cancellation — the *working* precision, not the iteration
count, must exceed $n\log_{10}(1/\lambda)$ plus the digits wanted (at 90 dps with $n=200$,
$\lambda=0.386$, only about $9$ digits survive). The test therefore runs at 80 dps with stopping
tolerance $10^{-40}$. Checks performed: $T_q(a,0)=1$ and
$T_q(a,1)=a$ to $>30$ digits; $T_q(a,\tau)$ from the $\varphi$-series against $\tau$-inversion of the
Koenigs *limit* at $\tau=0.5,1.7$ (agreement $<10^{-31}$); and Theorem 3.4's closed series against
direct quadrature of $\tau\mapsto T_q(a,\tau)$.

| | **(A)** $q=\tfrac12,\ a=\tfrac{11}{10}$ | **(B)** $q=\tfrac12,\ a=\tfrac9{10}$ | **(C)** $q=1,\ a=\tfrac{13}{10}$ (tetration) |
|---|---|---|---|
| $L$ | $1.285368680521002932204281$ | $0.8413266593834277521635891$ | $1.470988960090154267887675$ |
| $\lambda$ | $0.672282893225852055334946$ | $0.3630813573294140707677497$ | $0.385934936553852874625955$ |
| $\psi(1)$ | $-0.2585548025565125524446418$ | $0.1633488546334001463166216$ | $-0.4273567630883134266777489$ |
| $R$ (est. $|c_{60}|^{-1/60}$) | $\approx1.336$ | $\approx2.108$ | $\approx3.004$ |
| $\int_0^1T_q\,d\tau$ | $1.05388942864570643337039041204$ | $0.941989152768482636924648153037$ | $1.17643857242484993361198507419$ |
| $\int_0^2T_q\,d\tau$ | $2.18794454969874602849459732213$ | $1.82032763253034749187042137765$ | $2.53837419022088292804237630168$ |
| $\int_0^5T_q\,d\tau$ | $5.83349217802566771835509297223$ | $4.36450335676808191609654696170$ | $6.88787004399030911240162346160$ |
| $\int_0^\infty(T_q-L)d\tau$ | $-0.6833330003637563309331219$ | $0.1588873157246044619125714$ | $-0.4709193856642029910791018$ |

In all three cases $|\psi(1)|<R$ comfortably, so Theorem 3.4 applies; the series and the quadrature
agree to every digit printed ($\ge30$). The sign of the total excess is $\sigma=\operatorname{sign}\psi(1)$,
i.e. $\operatorname{sign}(1-L)$ (`third_strip.md` Prop. 2.3(v)) — the orbit approaches $L$ from below
when $a>1$ and from above when $a<1$, exactly as the regime map predicts.

---

## 4. Summary and open points

**Proved here.**

1. **Theorem 1.10.** For every $n\ge2$, $\int x\uparrow\uparrow n\,dx$ is **not elementary**. The proof
   is uniform in $n$: Lemma 1.4a (ascent) turns "elementary over $\mathbb C(x)$" into "elementary
   over $K_n$", Liouville's theorem (Rosenlicht 1972, quoted at source) then reduces the question to
   $a'+\eta_n'a=1$ over $k_n$, and $\eta_n'=\gamma E_{n-1}$ raises the $E_{n-1}$-degree by exactly one.
   Height $2$ is Theorem 1.8 (equation $a'+(\ln x+1)a=1$ over $\mathbb C(x,\ln x)$).
2. **Theorem 1.6.** $\ln x,x,x^x,x^{x^x},\dots$ are algebraically independent over $\mathbb C$
   (the $x$-variable analogue of `third_superroot_transcendence.md` Thm 2.1).
3. **Corollary 1.13.** $\int x^x\ln x\,dx$ is not elementary although $\int x^x(\ln x+1)dx=x^x$ is;
   at height $\ge3$ no weight from the lower field can help (Corollary 1.12).
4. **Proposition 1.14.** $\alpha M_q(x,x)=W\bigl(\alpha x^{x}e^{\alpha x^{2}}\bigr)$ is exactly **one
   $W$-step** over the elementary tower $\mathbb C(x,\ln x,x^x,e^{\alpha x^2})$; so
   $M_q(x,x)\in\mathcal E(W)$ with $W$-depth $\le1$.
5. **Proposition 2.2.** The naive double expansion of $\int_0^1x^{x^x}dx$ **diverges** —
   $a_{k,0}=(-1)^k$, and the row sums $c_k$ satisfy $|c_k|\ge1-k(k+1)2^{-(k+2)}\to1$.
6. **Theorem 2.3 / Proposition 2.5.** The correct height-$3$ series (absolutely convergent, Stirling
   numbers of the second kind), and the general-$n$ scheme: height $n$ costs $n-1$ indices, with the
   factorization $t_n=x\,e^{w_n}$ at every odd level; the explicit height-$4$ triple series.
7. **Theorem 2.6 / Corollary 2.7.** $\frac d{dq}M_q(x,x)=\frac{m-x^2}{q\Phi_q'(m)}$ with
   $\operatorname{sign}=\operatorname{sign}((x-2)\ln x)$ for **every** $q$ (from
   $\xi(m)-\xi(x^2)=(x-2)\ln x$, $\xi(y)=\alpha y+\ln y$); hence the deformed sophomore's dream
   $q\mapsto\int_0^1M_q(x,x)dx$ is **strictly increasing** from $1/3$ to $0.7834305107\ldots$.
8. **Theorems 3.1, 3.4, Proposition 3.3.** The Koenigs change of variables, the closed Koenigs-series
   form $\int_0^hT_q\,d\tau=Lh+\frac1{\ln\lambda}\bigl[(u_h-u_0)+\sum_{m\ge2}\frac{c_m}m(u_h^m-u_0^m)\bigr]$
   with the total-excess corollary, and a positive lower bound for the radius $R$.

**Open.**

* **(O1)** Is $\int M_q(x,x)\,dx$ elementary for $q\in(0,1)$? Reduced to a Liouville identity over
  $F(\theta)$ (Prop. 1.15); the missing input is the normal-form/structure theorem for $W$-steps
  (`third_superroot_transcendence.md` §3.3, Problem 3.6). Remark 1.16 shows the answer cannot be
  obtained by degeneration from either endpoint.
* **(O2)** Is $\int_0^hT_q(a,\tau)d\tau$ non-elementary (Remark 3.5)? Same obstruction, now for the
  Koenigs function.
* **(O3)** A closed form (or a hypergeometric-type normal form) for the general-$n$ multiple series of
  Proposition 2.5; in particular whether the height-$n$ coefficients have a Stirling-like closed form
  for every $n$, as they do for $n=3,4$.
* **(O4)** The asymptotics of $\int_0^1x\uparrow\uparrow n\,dx$ as $n\to\infty$. Quadrature
  (`tests/test_tower_integrals.py` group 9) gives, for $n=2,\dots,7$:
  $$0.783430510712134,\ 0.573121567043620,\ 0.731339779891571,\ 0.597577634945715,\
  0.710658941398367,\ 0.608823667489709 ,$$
  so the even parity decreases and the odd parity increases — each apparently to its own limit, not to
  a common one. The expected explanation: on $[e^{-e},1]$ the tower converges to
  $x\uparrow\uparrow\infty=W(-\ln x)/(-\ln x)$, while on $(0,e^{-e})$ it splits into the attracting
  $2$-cycle of $y\mapsto x^{y}$, so the two limits should differ exactly by the integral of the cycle
  gap over $(0,e^{-e})$. Proving this (and evaluating either limit) is not pursued here.

## 5. References and citation status

**Read at source in this file.**

* M. Rosenlicht, *Integration in finite terms*, **Amer. Math. Monthly 79** (1972), no. 9, 963–972.
  PDF retrieved and text-extracted 2026-08-27 from the Radboud University course mirror; the working
  URL is the full filename
  `https://www.cs.ru.nl/~freek/courses/mfocs-2012/risch/Integration%20in%20Finite%20Terms--Maxwell%20Rosenlicht.pdf`
  (the bare directory `.../risch/` returns 403 — recorded so the extraction is reproducible). The
  **THEOREM** (p. 968), the definition of *elementary extension* (p. 968), the remark on fields of
  meromorphic functions (p. 968) and the **LEMMA** (pp. 966–967, straddling the page break at
  "$(at^n)'=ht^n$, for some nonzero | $h\in F$") are quoted verbatim in §1.1; the worked examples
  $\int e^{z^2}dz$, $\int(e^z/z)dz$, $\int(\sin z/z)dz$, the derivation of the $\int fe^g$ criterion and
  the sentence "Since $\sum c_iu_i'/u_i\in F$, we have $f\,t=(b_1'+b_1g')t$" are on p. 970, where §6
  (elementary functions as meromorphic functions on a region) also opens. **[CITED]** — all quotations
  were re-verified at source, independently, in referee round 1
  (`theorems/tower_integrals_REFEREE.md` §B.0).

**Records verified, text not read here.**

* E. A. Marchisotto, G.-A. Zakeri, *An invitation to integration in finite terms*, **College Math. J.
  25** (1994), no. 4, 295–308, doi:`10.2307/2687614`. Record verified 2026-08-27 (publisher metadata);
  a free PDF exists (`rangevoting.org/MarchisottoZint.pdf`) but did not text-extract in this session.
  Not load-bearing: everything it would supply is proved in §1 from Rosenlicht. **[CITED-unverified]**
* J. Bernoulli (1697) for the sophomore's dream; name and attribution recorded in J. M. Borwein,
  D. H. Bailey, R. Girgensohn, *Experimentation in Mathematics: Computational Paths to Discovery*,
  A K Peters (2004), pp. 4, 44 — bibliographic data from secondary sources only.
  **[CITED-unverified]**; the identities themselves are proved in Theorem 2.1.
* G. Koenigs, *Ann. Sci. Éc. Norm. Sup.* (3) **1** (1884), suppl. 3–41; J. Milnor, *Dynamics in One
  Complex Variable*, 3rd ed., Thm 8.2. Used only through `third_strip.md` Thm 2.2, whose citation
  status (numbering **to verify at source**) is inherited unchanged. **[CITED-unverified]**

**Internal sources.** `theorems/third_superroot_transcendence.md` §2.1 (Thm 2.1, Lem. 2.0), §2.4
(Rosenlicht 1969, read at source there), §3.1 (Def. 3.1, $\mathcal E(W)$, the $W$-step), §3.3, §4.4;
`theorems/inverse_structure.md` §5.1–§5.6; `theorems/self_root.md` §3 (Thm 3.1–3.2 template), §5;
`theorems/third_strip.md` §1–§2 (Lem. 1.1, Cor. 1.4, Thm 2.2, Prop. 2.3, Def. 2.4, Prop. 2.5);
`theorems/DEFINITIONS.md` §1, §2, §7, §12.
