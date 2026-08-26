# Feasibility: the deformed factorial $\mathfrak F_q$ and a Krull–Marichal–Zenaïdi selection theorem

Card 7009b0b2. Status legend: **[PROVED]** here, **[CITED]** reduced to a verified
reference, **[OPEN]**. Numerics: `tests/test_deformed_factorial.py` — 9 groups, mpmath at 30 dps, all passing.

## 1. Set-up, closed form, numerics

Fix $q\in(0,1)$, $\alpha=\alpha_q:=(1-q)/q>0$. Construction A (Lean: `Hyperops.Φ`, `A`, `e`,
`Φ_inv` in `lean/Hyperops/ConstructionA.lean`):

$$\Phi_q(x)=(1-q)x+q\ln x,\qquad \Phi_q^{-1}(s)=\tfrac1\alpha W\!\bigl(\alpha e^{s/q}\bigr),
\qquad A_q(a,b)=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr),$$

$\Phi_q:(0,\infty)\to\mathbb R$ is an increasing bijection, $e_q:=\Phi_q^{-1}(0)=W(\alpha)/\alpha$
is the $A_q$-identity. **Definition (checkpoint §64–§67).**

$$\boxed{\;\mathfrak F_q(x):=\Phi_q^{-1}\bigl[G_q(x)\bigr],\qquad
G_q(x):=(1-q)\tfrac{x(x+1)}2+q\ln\Gamma(x+1)\;}$$

equivalently $\mathfrak F_q(x)=\tfrac1\alpha W\bigl(\alpha\,\Gamma(x+1)e^{\alpha x(x+1)/2}\bigr)$,
since $e^{G_q/q}=\Gamma(x+1)e^{\alpha x(x+1)/2}$ — the §65 Lambert form, now for all $x>-1$.

**Key normalisation.** With $f(x):=G_q(x-1)$ on $(0,\infty)$, the recurrence $\mathfrak F_q(x+1)=A_q(\mathfrak F_q(x),x+1)$ is, in generator coordinates,
exactly **Krull's equation with the generator itself as inhomogeneity**:

$$\boxed{\;\Delta f(x)=f(x+1)-f(x)=\Phi_q(x)\;=\;(1-q)x+q\ln x,\qquad f(1)=G_q(0)=0.\;}$$

At $q=1$: $\Delta f=\ln x$, $f=\ln\Gamma$; at $q=0$: $\Delta f=x$, $f=x(x-1)/2$. The
normalisation $f(1)=0$ is exactly Marichal–Zenaïdi's, and says $\mathfrak F_q(0)=e_q$.

### 1.1 Numerical verification (30 dps; `tests/test_deformed_factorial.py`)

For $q\in\{0.1,0.25,0.5,0.75,0.9\}$:

| claim | result |
|---|---|
| $\mathfrak F_q(x+1)=A_q(\mathfrak F_q(x),x+1)$, $x\in\{0.3,1.7,2.5,5.25,12.125\}$ | max err $2.5\cdot10^{-29}$ |
| $\mathfrak F_q(0)=e_q$ | exact (0.0) |
| $\mathfrak F_q(n)=\operatorname{Fold}_{A_q}(1,\dots,n)$, $n\le7$ | max err $3.2\cdot10^{-30}$ |
| $\mathfrak F_q(1)=1$, $\mathfrak F_q(3)=6$ | exact for all $q$ |
| $q\to0^+$: $\mathfrak F_q(4.5)\to 12.375=\tfrac{4.5\cdot5.5}2$ | $12.3750000001$ at $q=10^{-10}$ |
| $q\to1^-$: $\mathfrak F_q(4.5)\to\Gamma(5.5)=52.34277778$ | $52.3427775754$ at $q=1-10^{-10}$ |

Differences of $G_q$ ($q=0.25$, so $1-q=0.75$): $\Delta G_q(x)-\Phi_q(x+1)=O(10^{-28})$
(machine zero), $\Delta^2G_q(x)=0.77175,\,0.75246,\,0.7500250$ at $x=10,10^2,10^4$
$\to 1-q$, and $\Delta^3G_q(x)=-1.7\cdot10^{-3},-2.4\cdot10^{-5},-2.5\cdot10^{-9}\to0$.

**This is the whole mechanism in one line:** with $g=\Phi_q$,

$$\Delta g(x)=(1-q)+q\ln(1+\tfrac1x)\ \longrightarrow\ 1-q\neq0 \quad(q<1),\qquad
\Delta^2 g(x)=q\ln\tfrac{x(x+2)}{(x+1)^2}\ \longrightarrow\ 0 .$$

So the classical Krull hypothesis $\Delta g\to0$ **fails** for every $q<1$ and holds only in
the Gamma limit $q=1$; the order-$2$ hypothesis $\Delta^2g\to0$ holds for every $q$. That is
the exact reason a higher-order (Marichal–Zenaïdi) Bohr–Mollerup theorem is the right tool,
and it is a genuinely $q$-dependent phenomenon rather than a technicality.

### 1.2 Rank-invariant set **[PROVED]**

$\mathfrak F_q(x)$ is independent of $q$ iff $y:=\mathfrak F_q(x)$ solves
$(1-q)(y-T(x))+q(\ln y-\ln\Gamma(x+1))=0$ for all $q$, i.e. iff $y=T(x)=\tfrac{x(x+1)}2$
**and** $y=\Gamma(x+1)$. So the invariant set is $\{x>0:\Gamma(x+1)=x(x+1)/2\}$
("triangular $=$ factorial"). $h(x)=\Gamma(x+1)-x(x+1)/2$ has $h>0$ on $(0,1)$, $h(1)=0$,
$h<0$ on $(1,3)$, $h(3)=0$, $h>0$ on $(3,\infty)$; a $0.01$-grid sign scan on $(0,20]$ finds
**exactly** the two roots $x=1$ and $x=3$, and $h>0$ increasingly past $3$. So the rank-invariant set is
$\{1,3\}$: the $\mathfrak F_q(3)=6$ coincidence of §65 is one of exactly two.

## 2. Literature (all bibliographic data verified)

* **[marichal2022]** J.-L. Marichal, N. Zenaïdi, *A generalization of Bohr–Mollerup's theorem
  for higher order convex functions: a tutorial*. arXiv:2207.12694 — **published**:
  *Aequationes Math.* **98** (2), 2024, 455–481, doi:10.1007/s00010-023-00968-9. The bibtex
  entry in `paper/refs.bib` is a bare `@misc` and **should be upgraded** to the journal
  version. Read in full; statements quoted verbatim in §3.1.
* **[mz-book]** Same authors, *A Generalization of Bohr–Mollerup's Theorem for Higher Order
  Convex Functions*, Developments in Mathematics **70**, Springer, 2022, **open access**
  (arXiv:2009.14742) — ref. [12] of the tutorial; holds the proofs (Ch. 3 existence, §2.2
  higher-order convexity). **New bibtex key needed.**
* **[krull1948] / [krull1949]** W. Krull, *Bemerkungen zur Differenzengleichung
  $g(x+1)-g(x)=\varphi(x)$*, Math. Nachr. **1** (1948) 365–376; **II**, Math. Nachr. **2**
  (1949) 251–262. Confirmed against the tutorial's reference list [10,11] — this **settles
  open question 8.6(iii) of `theorems/wobble_selection.md`** (the flagged "to verify" on
  Krull's volume/pages). Add `krull1949`.
* **[webster1997]** R. Webster, *Log-convex solutions to the functional equation
  $f(x+1)=g(x)f(x)$: $\Gamma$-type functions*, J. Math. Anal. Appl. **209** (1997) 605–623.
  (Also R. Webster, *On the Bohr–Mollerup–Artin characterization of the gamma function*,
  Rev. Anal. Numér. Théor. Approx. **26** (1–2) (1997) 249–258.) Per Marichal–Zenaïdi,
  Webster is the **multiplicative form of the $p=1$ (Krull) case**. Full text not retrieved;
  cite only at $q=1$, where our equation literally is $f(x+1)=x\,f(x)$ — for $q<1$, $A_q$ is not
  multiplication, so Webster does not apply. **[john1939]** F. John, Acta Math. **71** (1939)
  175–189, is the $p=0$ case (optional).

## 3. The theorem

### 3.1 What Marichal–Zenaïdi actually says (verbatim conventions)

Their **$p$-convex** means: all divided differences of order $p+1$ are $\ge0$; for $C^p$
functions on an open interval, *$f$ is $p$-convex iff $f^{(p)}$ is increasing*. So
$0$-convex $=$ nondecreasing, $1$-convex $=$ ordinary convex, $2$-convex $=$ "$f''$
increasing" ($f'''\ge0$ when smooth). **Eventually $p$-convex** $=$ $p$-convex on a
neighbourhood of $+\infty$. For $p\ge0$, $n\ge1$ they set

$$f^p_n[g](x)=\sum_{k=1}^{n-1}g(k)-\sum_{k=0}^{n-1}g(x+k)+\sum_{j=1}^{p}\binom xj\Delta^{j-1}g(n).$$

> **Theorem 1.4 (Uniqueness).** Let $p\ge0$ be an integer and let $g:\mathbb R_+\to\mathbb R$
> have the property that the sequence $n\mapsto\Delta^pg(n)$ converges to zero. Suppose that
> $f:\mathbb R_+\to\mathbb R$ is an eventually $p$-convex or eventually $p$-concave function
> satisfying $\Delta f=g$. Then $f$ is uniquely determined (up to an additive constant) by
> $g$ through $f(x)=f(1)+\lim_{n\to\infty}f^p_n[g](x)$, uniformly on bounded subsets.

> **Theorem 1.6 (Existence).** … $g$ eventually $p$-convex or $p$-concave with
> $\Delta^pg(n)\to0$ ⟹ there exists a unique (up to an additive constant) eventually
> $p$-convex or $p$-concave solution $f$ of $\Delta f=g$; it is given by the same limit, and
> $f$ is $p$-convex (resp. $p$-concave) on any unbounded subinterval on which $g$ is
> $p$-concave (resp. $p$-convex).

$p=1$, $g=\ln x$ recovers Bohr–Mollerup and Gauss' limit; $p=0$ is John 1939, $p=1$ Krull.

### 3.2 Our data

$g:=\Phi_q$ on $\mathbb R_+$, $q\in(0,1)$, and $f_q(x):=G_q(x-1)=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$.

1. $\Delta f_q=\Phi_q$ and $f_q(1)=0$. **[PROVED]** — $\Delta\bigl[(1-q)\frac{x(x-1)}2\bigr]=(1-q)x$ and $\Delta[q\ln\Gamma]=q\ln x$.
2. $g'''(x)=2q/x^3>0$, so $g''$ is increasing: **$g$ is $2$-convex on all of $\mathbb R_+$**
   (and $1$-concave, since $g''=-q/x^2<0$). **[PROVED]**
3. $\Delta^2g(n)=q\ln\frac{n(n+2)}{(n+1)^2}\to0$, while $\Delta g(n)\to1-q\neq0$ and
   $g(n)\to\infty$: $p=2$ is the **smallest** $p$ with "$\Delta^pg(n)\to0$" — and by §3.4 that
   is not an artefact. **[PROVED]**
4. $f_q''=(1-q)+q\psi'>0$, $f_q'''=q\psi''<0$ (since $\psi''(x)=-2\sum_{n\ge0}(x+n)^{-3}$):
   **$f_q$ is strictly convex and $2$-concave on $\mathbb R_+$**, matching Thm 1.6's sign rule
   ($g$ $2$-convex ⟹ $f$ $2$-concave). **[PROVED]**

### 3.3 Theorem (deformed Bohr–Mollerup) **[PROVED, modulo the cited Thm 1.4]**

> **Theorem F.** Let $q\in(0,1)$. Among all $\mathfrak F:(-1,\infty)\to(0,\infty)$ with
> $$\mathfrak F(x+1)=A_q\bigl(\mathfrak F(x),\,x+1\bigr)\quad(x>-1),\qquad \mathfrak F(0)=e_q,$$
> there is exactly one for which $\Phi_q\circ\mathfrak F$ is eventually $2$-convex or
> eventually $2$-concave, namely
> $\mathfrak F_q(x)=\Phi_q^{-1}\bigl[(1-q)\frac{x(x+1)}2+q\ln\Gamma(x+1)\bigr]
> =\frac1\alpha W\bigl(\alpha\,\Gamma(x+1)e^{\alpha x(x+1)/2}\bigr)$; and it is in fact
> eventually (indeed globally) $\Phi_q$-$2$-concave and $\Phi_q$-convex. Moreover
> $\Phi_q\circ\mathfrak F_q(x-1)=\lim_n f^2_n[\Phi_q](x)$ (deformed Gauss limit).
>
> At $q=1$ the statement degenerates to Bohr–Mollerup for $\Gamma$ with $p=1$ (ordinary
> convexity); at $q=0$ to $\mathfrak F_0(x)=x(x+1)/2$, where $\Phi_0=\mathrm{id}$ and the
> solution is a polynomial.

*Proof.* Put $f=\Phi_q\circ\mathfrak F(\cdot-1)$; the recurrence is $\Delta f=\Phi_q$ (apply
the increasing bijection $\Phi_q$ to the recurrence and use $\Phi_q(A_q(a,b))=\Phi_q(a)+\Phi_q(b)$,
Lean `Hyperops.Φ_A`), and $\mathfrak F(0)=e_q\iff f(1)=0$ (Lean `Hyperops.Φ_e`). By §3.2(2,3),
$g=\Phi_q$ satisfies the hypotheses of Theorem 1.4 with $p=2$; by §3.2(1,4), $f_q$ is such a
solution. Theorem 1.4 gives $f=f_q+c$ and $f(1)=f_q(1)=0$ gives $c=0$. Conversely $f_q$ *is*
eventually $2$-concave, so the class is nonempty (no need for Theorem 1.6: existence is the
closed form). Undo $\Phi_q$. $\square$

Numerics: $f^2_n[\Phi_q]\to f_q$, error $\approx10^{-5},10^{-7},10^{-9}$ at $n=50,500,5000$
($q=0.4$, $x=0.5$): $O(n^{-2})$.

**A warning worth putting in the abstract.** The $p=1$ (Krull/Gauss) limit *does* converge, but
to the **wrong** function: $f^1_n-f^2_n=-\binom x2\Delta g(n)\to-(1-q)\frac{x(x-1)}2$, so
$f^1_n[\Phi_q]\to q\ln\Gamma(x)$ (confirmed numerically). The classical Krull limit sees only
the Gamma half of the deformation and discards the triangular half entirely. **[PROVED]**

### 3.4 Order $1$ genuinely fails: an explicit convex impostor **[PROVED]**

> **Proposition G.** Let $q\in(0,1)$, $\varepsilon\in\bigl(0,\frac{1-q}{4\pi^2}\bigr)$ and
> $p_\varepsilon(x):=\varepsilon(\cos2\pi x-1)$. Then
> $\mathfrak F_\varepsilon:=\Phi_q^{-1}\bigl[f_q(\cdot+1)+p_\varepsilon(\cdot+1)\bigr]$
> satisfies the deformed factorial recurrence, $\mathfrak F_\varepsilon(0)=e_q$,
> $\mathfrak F_\varepsilon(n)=\operatorname{Fold}_{A_q}(1,\dots,n)$ for all $n$, and
> $\Phi_q\circ\mathfrak F_\varepsilon$ is **strictly convex on all of $(-1,\infty)$** — yet
> $\mathfrak F_\varepsilon\neq\mathfrak F_q$.

*Proof.* $p_\varepsilon$ is $1$-periodic and $p_\varepsilon(1)=0$, so the recurrence and the
normalisation are untouched. $(f_q+p_\varepsilon)''=(1-q)+q\psi'(x)-4\pi^2\varepsilon\cos2\pi x
\ge(1-q)-4\pi^2\varepsilon>0$ since $\psi'>0$. $\square$

Numerically at $q=0.4$, $\varepsilon=(1-q)/8\pi^2=0.0076$: $\min_{(0,100)}(f_q+p_\varepsilon)''=0.304>0$.

Consequences. (i) **The literal analogue of Bohr–Mollerup — "the unique $\Phi_q$-convex
solution" — is FALSE for every $q<1$.** (ii) The window $\varepsilon<\frac{1-q}{4\pi^2}$ closes
as $q\to1^-$, where $f_1''=\psi'(x)\to0$ leaves no room and the classical theorem returns.
(iii) $\mathfrak F_\varepsilon$ is also *eventually increasing*, so $p=0$ fails too: **$p=2$ is
the least selecting order**, a theorem about the object, not a limit of the method.
(iv) Consistency check: $(f_q+p_\varepsilon)'''=q\psi''(x)+8\pi^3\varepsilon\sin2\pi x$
oscillates with amplitude $\to8\pi^3\varepsilon$ ($\pm1.885$ at $x=10,100,1000$ in the numerics)
while $q\psi''\to0$, so $\mathfrak F_\varepsilon$ is neither eventually $2$-convex nor
eventually $2$-concave — exactly as Theorem F requires.

### 3.5 A self-contained proof in the smooth category **[PROVED — new, no citation used]**

> **Proposition H.** Let $q\in(0,1)$ and let $f\in C^3(\mathbb R_+)$ solve $\Delta f=\Phi_q$
> with $f(1)=0$. (a) $f$ cannot be $2$-convex on any interval of length $>1$. (b) If $f$ is
> $2$-concave on $[T,T+1]$ then $\operatorname{osc}_{\mathbb R}(f-f_q)''\le q/(T-1)^2$.
> (c) Hence if $f$ is eventually $2$-convex or $2$-concave then $f=f_q$.

*Proof.* $p:=f-f_q$ is $1$-periodic, $C^3$, $p(1)=0$, and $p'''=f'''-q\psi''=f'''+\delta$ with
$\delta(x):=-q\psi''(x)=2q\sum_{n\ge0}(x+n)^{-3}\in(0,\,q/(x-1)^2]$ for $x>1$.
(a) $f'''\ge0$ on $J$, $|J|>1$, forces $p'''\ge\delta>0$, so $p''$ is strictly increasing on
some $[c,c+1]\subseteq J$, contradicting $p''(c)=p''(c+1)$.
(b) $f'''\le0$ on $[T,T+1]$ gives $p'''\le\delta(T)=:d$ there. For $T\le x<y\le T+1$:
$p''(y)-p''(x)=\int_x^yp'''\le d(y-x)\le d$; and using $p''(T)=p''(T+1)$,
$p''(x)-p''(y)=\int_T^xp'''+\int_y^{T+1}p'''\le d\bigl((x-T)+(T+1-y)\bigr)\le d$. So
$\operatorname{osc}p''\le d$ on a full period, hence on $\mathbb R$.
(c) Let $T\to\infty$ in (b): $d\to0$, so $p''$ is constant; $\int_0^1p''=p'(1)-p'(0)=0$ makes
it $0$; so $p$ is affine and periodic, hence constant, hence $\equiv p(1)=0$. $\square$

This is Theorem F for $C^3$ solutions with no citation; it says which half of the dichotomy
occurs (always $2$-concave); and (b) is a quantitative bounded-interval statement in the spirit
of `wobble_selection.md` Thm A(1) — though a bounded interval provably cannot suffice here
($\delta>0$ strictly), unlike Thm A, where the particular solution is affine.

## 4. Extras, ranked by strength

**(a) Deformed Stirling formula **[PROVED]**, worth including.** From $\Phi_q(y)=s\Rightarrow
y=\frac{s-q\ln y}{1-q}$ with $s=G_q(x)$, $\ln y=2\ln x-\ln2+O(\tfrac{\ln x}x)$, and
$\ln\Gamma(x+1)=(x+\frac12)\ln x-x+\frac12\ln2\pi+O(x^{-1})$:
$$\boxed{\ \mathfrak F_q(x)=\frac{x(x+1)}2+\frac q{1-q}\Bigl[\bigl(x-\tfrac32\bigr)\ln x-x+\tfrac12\ln(8\pi)\Bigr]+O\!\Bigl(\frac{\ln x}x\Bigr).}$$
Numerics ($q=0.25$): residual $-3.4\cdot10^{-2},-6.2\cdot10^{-3},-8.8\cdot10^{-4}$ at
$x=20,200,2000$, decaying like $\ln x/x$. **Non-uniform in $q$**: the coefficient
$q/(1-q)$ blows up as $q\to1$, so this expansion and classical Stirling are different regimes
glued at the endpoint. (MZ Theorem 7.1 would give the same with Gregory-coefficient
corrections; unnecessary here since $G_q$ is explicit.)

**(b) Rank-invariant set $=\{1,3\}$ **[PROVED]**, §1.2** — keep as a remark.

**(c) Infinite fold / moving convergence identity (§68–§69).** The term test $a_n\to e_q$
interpolating $0\to\Omega\to1$ is **generic transport**: for *any* generator the necessary
condition is $\Phi(a_n)\to0$. No theorem beyond a change of variables — one motivating
paragraph, labelled as such.

**(d) Exponential series (§70).** As written it is definitions plus the classical Cauchy
product; nothing is deformed ($n!$, not $\mathfrak F_q(n)$). A deformed $E_q$ would need its own
analysis (convergence of $\sum_n\Phi_q(x^n/\mathfrak F_q(n))$; what replaces $E(x+y)=E(x)E(y)$).
**[OPEN]** — exclude from the note.

**(e) Fork Lemma 1 **[PROVED]**.** With $B_q(a,b)=\Phi_q^{-1}(\Phi_q(a)\Phi_q(b))$ (§30) and
$M_q(a,b)=\Phi_q^{-1}(b\Phi_q(a))$: $B_q\equiv M_q$ iff $\Phi_q(a)\Phi_q(b)=b\Phi_q(a)$ for all
$a,b$; choosing any $a\neq e_q$ (so $\Phi_q(a)\neq0$) this says $\Phi_q=\mathrm{id}$, i.e.
$q\ln b=qb$ for all $b$, i.e. $q=0$. Sharper: since $\ln b=b$ has **no** real solution, for
$q\in(0,1)$ the two branches agree at *no* pair $(a,b)$ with $a\neq e_q$ — the transported-field
and scalar-action forks are pointwise disjoint, not merely different. $\square$

**(f) Fork Lemma 2 **[PROVED]**.** For a generator $\Phi$, $M^\Phi(a,b)=\Phi^{-1}(b\Phi(a))$ is
associative on $(0,\infty)^3$ iff $\Phi=k\cdot\mathrm{id}$, in which case $M^\Phi(a,b)=ab$.
*Proof.* Associativity reads $cb\,\Phi(a)=\Phi(a)\,\Phi^{-1}(c\Phi(b))$; divide by $\Phi(a)\neq0$
to get $\Phi(bc)=c\Phi(b)$ for all $b,c>0$, and by symmetry $c\Phi(b)=b\Phi(c)$, so $\Phi(b)/b$
is constant. Conversely $\Phi=k\,\mathrm{id}$ gives ordinary multiplication. $\square$ So the
ladder forks: one step **down** ($A^\Phi$, conjugated addition) is always associative, one step
**up** ($M^\Phi$) never is except in the degenerate linear case. Good as a two-line remark in the
existing paper (`theorems/no_go.md` has no such statement); too thin to headline.

## 5. Lean formalizability

Mathlib has `Real.eq_Gamma_of_log_convex` (Bohr–Mollerup), `Real.convexOn_log_Gamma`,
`Real.BohrMollerup.tendsto_logGammaSeq`, `Real.Gamma_add_one`; `Hyperops.Φ_A`, `Φ_e`, `Φ_inv`,
`lambertW_div_inv` are certified locally.

| piece | effort | notes |
|---|---|---|
| $\mathfrak F_q$ def. + closed form + recurrence + $\mathfrak F_q(0)=e_q,\mathfrak F_q(3)=6$ | **low** (~1 day) | `Φ_inv`, `Φ_A`, `Φ_e`, `Real.Gamma_add_one`, `Gamma_nat_eq_factorial` |
| Proposition G (convex impostor) | **medium** (~3 days) | needs $\psi'>0$: Mathlib has `Real.deriv_digamma`?—**check**; else bound $\psi'$ by its series |
| Proposition H (self-contained uniqueness) | **high** (~2–3 weeks) | needs $\psi''<0$, periodic-$C^3$ oscillation argument, `MeanValue`/FTC glue. No Mathlib `iteratedDeriv` support for $\Gamma$ beyond order 2 that I found — **the real cost** |
| Marichal–Zenaïdi Thm 1.4 in general | **out of scope** | divided differences of order $p+1$; Mathlib has no higher-order-convexity API |

Recommendation: certify the definitional/recurrence layer and Prop. G; cite H in prose.

## 6. Verdict

**Novelty, honestly.** The uniqueness engine is entirely Marichal–Zenaïdi (Thm 1.4, 2022/2024),
itself a generalization of Krull 1948/49. What is *not* in the literature, as far as this pass
can tell: (i) the family $\mathfrak F_q$ and its Lambert-$W$ closed form; (ii) that
$\mathfrak F_q$ is Krull's equation **with the generator as its own inhomogeneity**,
$\Delta f=\Phi_q$ — which is what makes the $q$-dependence of the *order* visible;
(iii) Proposition G — the literal
Bohr–Mollerup analogue is **false** for every $q<1$, with an explicit convex impostor whose
admissible window is exactly $\propto(1-q)$; (iv) Proposition H — a short self-contained proof
that does not need the general machinery, plus the fact that only the $2$-concave half of the
dichotomy occurs; (v) the degeneration triangular $\leftrightarrow$ factorial with $\{1,3\}$
invariant and the deformed Stirling formula. Items (iii)–(iv) are the mathematical content;
(i)–(ii),(v) are the framing. This is a **solid short note, not a research paper**: MZ carry
the hard theorem, and one must say so in the second sentence of the abstract.

**Recommendation: GO** — a ~10–12 pp note framed as *an application and a sharpening in one
worked family*. Outline:

1. Introduction: factorial as $A_q$-fold; the two endpoints; the question (1½ pp).
2. $\mathfrak F_q$: closed form, recurrence, $e_q$, $\{1,3\}$, endpoint limits (2 pp).
3. Krull's equation with the generator as inhomogeneity; $\Delta g\to1-q$, $\Delta^2g\to0$ (1 p).
4. **Theorem F** via MZ; deformed Gauss limit; the "$p=1$ limit converges to the wrong
   function" warning (2 pp).
5. **Proposition G**: the convex impostor; Bohr–Mollerup fails for $q<1$ (1½ pp).
6. **Proposition H**: self-contained $C^3$ proof, quantitative form (2 pp).
7. Deformed Stirling; remarks (fork lemmas, infinite fold) (1½ pp).

**Risks.** (1) *"Corollary of MZ".* Mitigation: lead with G and H, not F. (2) *Prior art:* the
targeted pass of checkpoint §64 is not enough — a real search of the $q$-deformed / Tsallis
factorial literature is **required before writing** (different deformation, but collision risk
is unassessed). (3) *Venue:* Aequationes Math. published the MZ tutorial, so a referee will know
it. (4) *Scope creep:* §70's deformed exponential is open and must stay out.
