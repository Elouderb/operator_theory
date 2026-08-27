# Adversarial referee report on `theorems/W2_in_EW.md`

**Referee:** referee-w2ew (differential algebra / transcendence) · **Card:** a6e801c7 · **Date:** 2026-08-27
**Object:** `theorems/W2_in_EW.md`, 591 lines, author `opus-w2ew`, dated 2026-08-27.
**Sources read at source by the referee** (independently of the file):
* M. Rosenlicht, *On the explicit solvability of certain transcendental equations*, Publ. Math. IHÉS **36**
  (1969), 15–22 — Numdam `PMIHES_1969__36__15_0.pdf` downloaded and text-extracted by the referee;
  the **Theorem** (p. 18) and the **Proposition + its proof** (p. 21) compared word-by-word with the file's
  quotations. **[CITED]**
* J. Kirby, *The theory of the exponential differential equations of semiabelian varieties*,
  `arXiv:0708.1352` (Selecta Math. 15 (2009)), **Theorem 1.1**, which states Ax 1971's differential
  Ax–Schanuel theorem verbatim. Downloaded and text-extracted by the referee. **[CITED at a secondary
  source]** — Ax 1971 itself is still not read at source, by the file or by me.
* Wikipedia's *Schanuel's conjecture* article, for Ax's formal-power-series form (relative over
  $\mathbb C(t)$, conclusion $\ge n$). Corroborative only.

**Independent recomputation:** all `sympy` coefficient systems of $(\spadesuit)$ used in Thm 2.8 were
re-derived from scratch (not by re-running the author's scripts); the Prop. 2.4 asymptotics were
recomputed in `mpmath` at 60 dps out to $x=10^{10^{6}}$.

---

## 0. Verdict in one paragraph

The file is **mathematically sound**: I found **no false theorem**. Every [PROVED] label in §1 and §2
survives scrutiny, the Rosenlicht quotations are faithful to the source, the Thm 2.8 `sympy` computation
reproduces exactly on an independent derivation, and the Cor. 2.4.1 asymptotics are confirmed
numerically. The defects are (i) a handful of small presentational/labelling overclaims, and (ii) one
**large missed opportunity**: the file's headline result, Theorem 3.3, is stated as conditional on an
unverified "Lemma AX-rel", but **it is not: Theorem 3.3 is unconditionally true, and provable with the
material already in the file plus the *absolute* Ax theorem.** The missing observation is that the file's
own Lemma 1.4 supplies an exponential pair for *every* step of the ambient tower, so the pair count can be
made to beat the transcendence degree over $\mathbb C$ without ever relativising Ax. §F below gives the
complete argument. This also upgrades Theorem 2.3 from *rational* data to *arbitrary elementary* data,
which closes the "smallest open case" flagged in `third_superroot_transcendence.md` Rem. 3.7.1.

**Bottom line:** accept after revision; the revision should *strengthen* the file, not weaken it.

---

## A. Rosenlicht 1969: transcription audit — the file is faithful

I extracted the Numdam PDF myself. The OCR is noisy (`^ero` for *zero*, `A:` for $k$, `j^` for $y_n$), but
the mathematical content is unambiguous.

**Theorem (p. 18).** The source reads: "*Let $k\subset K$ be differential fields of characteristic zero
having the same field of constants, with $k$ algebraically closed in $K$ and $K$ a finite algebraic
extension of $k(t)$, $t\in K$ being transcendental over $k$ and such that either $t'\in k$ or $t'/t\in k$.
Suppose that $c_1,\dots,c_n$ are constants of $k$ that are linearly independent over the rational numbers
$\mathbb Q$, that $u_1,\dots,u_n$ are nonzero elements of $K$ and that $v\in K$. Then if
$\sum c_i u_i'/u_i+v'\in k$ we have $u_1'/u_1,\dots,u_n'/u_n,v'\in k$; furthermore, in the case $t'\in k$
we have $u_1,\dots,u_n\in k$ and $v=ct+d$ …, while in the case $t'/t\in k$ we have $v\in k$ and there exist
integers $\nu_0,\nu_1,\dots,\nu_n$, with $\nu_0$ nonzero, such that $u_i^{\nu_0}t^{\nu_i}\in k$*."
**This is character-for-character what the file quotes.** ✔

**Proposition (p. 21).** The source reads: "*Let $k$ be a differential field of characteristic zero and let
$y_1,\dots,y_n$, $z_1,\dots,z_n$ be elements of a liouvillian extension field of $k$ having the same
subfield of constants as $k$. Suppose that $y_i'/y_i=z_i'$, $i=1,\dots,n$, and that
$k(y_1,\dots,y_n,z_1,\dots,z_n)$ is algebraic over each of its subfields $k(y_1,\dots,y_n)$ and
$k(z_1,\dots,z_n)$. Then $y_1,\dots,y_n,z_1,\dots,z_n$ are all algebraic over $k$.*"
The file's decomposition into (H0)–(H3) is a **correct** re-labelling:
(H0) = "$k$ a differential field of char. 0"; (H1) = "elements of a liouvillian extension field of $k$
having the same subfield of constants as $k$"; (H2) = "$y_i'/y_i=z_i'$"; (H3) = the double-algebraicity
condition. Conclusion as stated. ✔ **No transcription error anywhere in §1.1.**

The quoted **proof** of the Proposition also matches; the file's `[…]` elides only the sentence "Thus each
field $K_{i-1}$ is algebraically closed in $K_i$, which has the same subfield of constants as $K_{i-1}$
and is a finite algebraic extension of $K_{i-1}(t_i)$ …", which is bookkeeping for the induction and does
not affect Reading 1.1.1. ✔

**Reading 1.1.1** ("(H1) is consumed twice: to build the chain, and to invoke the p.-18 Theorem at each
link") is a correct reading of that proof. The p.-18 Theorem does have exactly the two branches $t'\in k$
and $t'/t\in k$ and no third, and a $W$-step has $\theta'\notin F$ and $\theta'/\theta\notin F$. ✔

---

## B. Theorem 1.7 — is it really a counterexample? **Yes. Is it worth much? Only barely.**

*Verification.* $k=\mathbb C(x)$, $g=x$, $\theta=W(x)$, $z_1=\theta$, $y_1=x/\theta$.
* (H0) ✔ trivially.
* (H2): $\theta'=\theta/\bigl(x(1+\theta)\bigr)$, and
  $(x/\theta)'/(x/\theta)=1/x-\theta'/\theta=1/x-1/\bigl(x(1+\theta)\bigr)=\theta/\bigl(x(1+\theta)\bigr)=\theta'$. ✔
  ($y_1\ne0$ since $x\ne0,\theta\ne0$.) Note $y_1=x/\theta=e^{\theta}$, so this is a genuine exponential pair.
* (H3): $k(y_1)=k(x/\theta)=k(\theta)=k(z_1)=k(y_1,z_1)$, the strongest possible form. ✔
* Constants: everything sits in $\mathcal M$, constants $\mathbb C$. ✔
* Conclusion of the Proposition, specialised to $n=1$, reads "*$y_1,z_1$ algebraic over $k$*", i.e.
  $W(x)\in\overline{\mathbb C(x)}$. **False**, and by an elementary argument (Thm 2.1 with $n=1$:
  $\theta,e^{\theta}$ algebraically independent, so $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,\theta)=2$).

So the referee's own check confirms: **the hypotheses other than (H1) genuinely hold and the conclusion
genuinely fails.** With one pair the conclusion does concern algebraic dependence of $z_1$ over $k$ — i.e.
literally "$\theta$ algebraic over $\mathbb C(x)$" — so the counterexample is exactly on target. ✔ **[PROVED]
confirmed.** And **(H1) is indeed the hypothesis that fails**: $\mathbb C(x)(W)$ is not contained in any
liouvillian extension of $\mathbb C(x)$, by Thm 2.7 of `third_superroot_transcendence.md` (Rosenlicht/BCDJ).

*No circularity.* One might worry that Thm 1.7 uses Thm 2.7 which uses the Proposition. It does not: the
*counterexample* needs only $W\notin\overline{\mathbb C(x)}$, which is elementary. Thm 2.7 is used only for
the side remark that it is (H1) rather than something else that fails. ✔

*Criticism (severity: low, but the framing overstates).* The logical content of Thm 1.7 is thin: it says
"the Proposition is false without (H1)", which is immediate for *any* non-liouvillian solution of an
exponential pair, and would be equally proved by $\theta=$ Wright $\omega$ or any $W_n$. The claim in the
verdict tables — "**R1 fails, and provably so** … Hypothesis (H1) is load-bearing and cannot be relaxed" —
is true only for the *naive* relaxation "replace liouvillian by $W$-elementary, other hypotheses
unchanged". It does **not** show that no Rosenlicht-style theorem covers $W$-towers, and the file's own
Cor. 1.8(1) says so. But §0's row 1.7 and §5's row 1.7 both drop that qualification. **Fix:** restate as
"the *pair-wise* relaxation of (H1) is false; a *count*-based extension is not excluded — and §F below
shows one is in fact true."

Lemma 1.4 ✔ (checked: the three step types, log-derivative identities, and $F(z)=F(y_\ast)=F(\theta)$).
Lemma 1.5 ✔ (checked: a logarithmic step is an antiderivative step, so each inter-$W$ block is elementary,
hence liouvillian; constants are $\mathbb C$ throughout by Convention 1.0). Both are correct and are the
genuinely reusable output of §1 — indeed Lemma 1.4 is the key to §F.

---

## C. §2.1 descent, and attempts to break Theorem 2.3

**Lemma 2.1 (sandwich descent).** Verified line by line. The Rosenlicht application over $k=F_0(\theta)$
uses pairs $(u,y),(v,s)$; I re-checked (H2) ($u'/u=y'$, $v'/v=1/x-y'/y=s'$ using $s=\ln x-\ln y$) and (H3)
($k(z_1,z_2)=k(y,s)=k(y,u)$ since $u=s/y$; $k(y_1,y_2)=k(u,x/y)\ni y=x/v$, $s=yu$, so also $=k(y,u)$). ✔
*One technical blemish (severity: low).* The proof writes $L':=\overline{F(\theta)}(u)$ and calls it
liouvillian over $k$; the full algebraic closure is not finitely generated, so it is not a liouvillian
extension in Rosenlicht's sense (Def. p. 21: $K=k(t_1,\dots,t_\nu)$). **Fix:** take $L':=F(\theta)(y,u)$ —
$y$ algebraic over $F(\theta)$, $u$ exponential over $F(\theta)(y)$ — which is finitely generated and
contains $y,s,u,v$. Conclusion unchanged.

**Theorem 2.2** ✔. **Theorem 2.3** ✔ — the mechanism is: (i) Thm 2.2 strips the ambient elementary field
down to the differential field generated by the datum; (ii) Cor. 4.4 of
`third_superroot_transcendence.md` (an order count: $W_2$ satisfies no first-order ADE over
$\mathbb C(x)$, Thm 2.4 there, while an algebraic function of $\theta=W(h)$ does) finishes. So the
mechanism is **order count + Rosenlicht descent**, not a valuation argument. Both inputs check out.

*Gap (severity: low, harmless).* Thm 2.3's proof asserts "$h$ nonconstant $\Rightarrow$
$\mathbb C(x)\langle h\rangle=\mathbb C(x)$" without proof. The statement is **true** (if
$\mathbb C(x)\langle h\rangle=\mathbb C(f)\subsetneq\mathbb C(x)$ by Lüroth with $f'=b(f)$, then at every
ramification point of $f$ the local orders force $(e\pm1)/e\in\mathbb Z$, impossible for $e\ge2$, while
$\deg R_f=2\deg f-2\ge2$ forces ramification) — but it is **not needed**: $\mathbb C(x)\langle h\rangle
\subseteq\mathbb C(x)$ always, so Thm 2.2 already gives $W_2$ algebraic over a subfield of
$\mathbb C(x)(\theta)$, a fortiori over $\mathbb C(x)(\theta)$. Replace the assertion by the inclusion.

**Attempts to break Thm 2.3 (the referee's job).**
1. *Is $W_2$ itself of the form $W(\text{something})$?* Yes: $s:=W_2e^{W_2}$ satisfies $W_2e^{s}=x$ and
   $s=\ln x-\ln W_2$, so $W_2=W(\ln x-\ln W_2)$ — the datum involves $W_2$, i.e. is **not** elementary.
   Also $s\,e^{s}=x\,e^{W_2}=x\,s/W_2$, so $s=W(xe^{W_2})$, again self-referential. No elementary datum
   is produced. Consistent with Thm 3.4 of `third_superroot_transcendence.md`. **No break.**
2. *Can a $W$-step with a non-rational datum imitate an elementary object?* Yes, and this is worth
   recording: $W(x\ln x)=\ln x$, so a $W$-step can collapse to an elementary field. That is why
   "datum non-rational" is genuinely the hard case — and it is why Thm 2.3's restriction to
   $h\in\mathbb C(x)$ was not a cosmetic one. §F removes the restriction entirely.
3. *Is there any $h$ with $W_2$ algebraic over $\mathbb C(x,W(h))$?* By §F, **no**, for any elementary
   $F$ and any $h\in F$ — unconditionally. **No break; the theorem is true and in fact under-stated.**

---

## D. Theorem 2.5 (order drop) — correct

The derivation checks out. From $y'=y/\bigl(x(1+s+sy)\bigr)$: $xy'(1+s(1+y))=y$, so
$s=(y-xy')/\bigl(xy'(1+y)\bigr)$ and $u=s/y=(y-xy')/\bigl(xy'y(1+y)\bigr)$, both in
$\mathbb C(x,y,y')\subseteq F\langle y\rangle$. ✔ Prop. 3.7 of `third_superroot_transcendence.md` (which I
read: it applies Rosenlicht's Proposition over $k=F_{i_d}$ with the liouvillian top block) does give
$W_2\in\overline{F(\theta)}$. ✔ Hence $\operatorname{trdeg}_FF\langle y\rangle\le\operatorname{trdeg}_F
F(\theta)\le1$, so if $y\notin\overline F$ then $F\langle y\rangle$ is algebraic over $F(y)$ and in
particular $u=e^{W_2}$ is. ✔ **[PROVED] confirmed.** The indexing ($F=A_{d+1}$ for a tower of $W$-depth
$d+1$) is consistent with Lemma 1.5 despite looking off at first reading.

---

## E. Theorems 2.7 and 2.8 — independent recomputation

**$(\spadesuit)$ re-derived from scratch.** With $u=G(y)$: $s=yu=yG(y)$, so $1+s+sy=1+Y(1+Y)G$;
differentiating $u=G(y)$ gives $uy'=G^{D}+G_Yy'$, i.e. $y'(G-G_Y)=G^{D}$; substituting
$y'=y/\bigl(x(1+Y(1+Y)G)\bigr)$ and using transcendence of $y$ over $F$ gives
$x\bigl(1+Y(1+Y)G\bigr)G^{D}=Y(G-G_Y)$. **Identical to the file's $(\spadesuit)$.** ✔

**Prop. 2.7 re-derived.** $(\spadesuit\spadesuit)$ ✔. RHS degree exactly $p+2q+1$, leading coeff $a_p$ ✔.
$\deg(P^{D}Q-PQ^{D})\le p+q$ with $Y^{p+q}$-coefficient $a_p'$ ✔ ($Q$ monic $\Rightarrow\deg Q^{D}\le q-1$).
(1) $q\le p+1$ ✔. (3) $2p+q+2=p+2q+1\Rightarrow q=p+1$ and $xa_pa_p'=a_p\Rightarrow a_p'=1/x$ ✔.
(4) the $Y^{p+q-1}$-coefficient of $P^{D}Q-PQ^{D}$ is $a_{p-1}'-a_pb_{q-1}'$ ✔, giving $p=q$ and
$(a_{p-1}-a_pb_{q-1})'=1/x$ ✔. (2) ✔.
*Overclaim (severity: medium — labelling).* Item (4) ends "*unless that combination also vanishes, in which
case $p\ge q+1$ and the same analysis repeats one coefficient lower*". That repetition is **not carried
out**, so the conclusion "$\ln x\in F$" is **not** established unconditionally. Yet §0's row 2.7 says "the
leading coefficient is **forced** to be $\ln x+\mathrm{const}$" and §5's row 2.7 lists "$\ln x\in F$" among
the [PROVED] consequences. **Fix:** qualify both rows ("$q\le p+1$ and $G(0)\in\mathbb C$ unconditionally;
$\ln x\in F$ in the two leading branches, the degenerate cascade [OPEN]"). Nothing downstream uses
"$\ln x\in F$", so no theorem is affected.

**Theorem 2.8 — rerun independently.** I re-derived the numerator polynomials of $(\spadesuit)$ in `sympy`
without looking at the author's scripts (`scratch/w2_in_ew_referee_spade.py`).
* Case $c=0$, $G=aY+b$: my coefficients of $Y^4,\dots,Y^0$ are
  $xaa'$; $x(aa'+ab'+ba')$; $xab'+xba'+xbb'-a$; $xbb'+xa'+a-b$; $xb'$ —
  **exactly the file's five expressions.** The deductions ($b'=0$; $a=0$ or $a'=0$; both give $a=0$,
  contradicting $ad-bc=a\ne0$) are correct. ✔
* Case $c=1$, $G=(aY+b)/(Y+d)$: my $Y^5$-coefficient is $xaa'$ ✔ and my $Y^0$-coefficient is
  $xd(db'-bd')$ ✔ — the file's two entry points. Branch checks, all recomputed symbolically by hand from
  my own coefficient list:
  * $a=0$, $d\ne0$: $Y^3$-coefficient $=b(xb'-1)$ ✔; $d=\lambda b$; $Y^2$-coefficient collapses to
    $1-2\lambda b^{2}$ ✔ — impossible for constant $\lambda$ and $b=\ln x+c$. ✔
  * $a\ne0$ (so $a'=0$), $d\ne0$: $Y^4$-coefficient $=-a\bigl(x(a-\mu)d'+1\bigr)$ ✔ with $b=\mu d$;
    then $Y^3$-coefficient reduces, using $xd'(a-\mu)=-1$, to $a(1-2d)$ ✔ — the file's $-a(2d-1)$ —
    forcing $d=\tfrac12$, contradicting $d'\ne0$. ✔
  * $d=0$ sub-cases: **the file's quoted coefficients here are NOT specialisations of the generic-$d$
    polynomial** (setting $d\equiv0$ makes the $Y^1$ and $Y^0$ coefficients vanish identically). They are
    the coefficients of the *directly recomputed* degenerate identity, which is legitimate but should be
    said. I recomputed both: for $G=b/Y$, $(\spadesuit)\cdot Y$ reads $xb'(1+b+bY)=bY+b$, whose $Y^1$
    relation gives $b'=1/x$ and whose **constant** term then equals $1$ — contradiction. The file says
    "*the $Y^{1}$-coefficient is $1$*"; it is the $Y^{0}$-coefficient. **Typo, severity: cosmetic.**
    For $G=a+b/Y$: $xb'(1+b+(a+b)Y+aY^{2})=aY^{2}+bY+b$ gives $xb'a=a\Rightarrow b'=1/x$ and then
    $a+b=b\Rightarrow a=0$ ✔ — matching the file's two quoted coefficients exactly.

**Verdict on Thm 2.8: [PROVED] confirmed, every branch, independently.** It is the strongest unconditional
result in the file and it is the load-bearing half of §3.

---

## F. The main finding: **Theorem 3.3 does not need AX-rel. It is unconditionally true.**

### F.1 What AX-rel is, and whether the file states it honestly

The file states **AX-rel** as: *$k\subseteq K$ differential fields with the same constants; $y_i'/y_i=z_i'$
($i=1,2$); if $\operatorname{trdeg}_kk(y_1,y_2,z_1,z_2)\le1$ then some $(m_1,m_2)\ne0$ in $\mathbb Z^2$ has
$m_1z_1+m_2z_2\in k$.* Equivalently: no $\mathbb Q$-relation mod $k$ $\Rightarrow\operatorname{trdeg}_k\ge n$.

* It is **not** the false "$\ge n+1$" version. The file says so and exhibits the right witness; I verified
  it: $k=\mathbb C(x)$, $z_1=W$, $y_1=x/W=e^{W}$, $\operatorname{trdeg}_k k(z_1,y_1)=1=n$ and no
  $m_1W\in\mathbb C(x)$. So the relative "$\ge n+1$" is genuinely false. ✔ **The file's honesty here is
  exemplary and the witness is correct.**
* **Absolute Ax is correctly stated.** I read Kirby's Thm 1.1 (which quotes Ax 1971): "*Let $F$ be a field
  of characteristic zero, $D$ a derivation, $C$ the constant subfield. Suppose $n\ge1$ and
  $x_1,y_1,\dots,x_n,y_n\in F$ are such that $Dx_i=Dy_i/y_i$ for each $i$, and the $Dx_i$ are
  $\mathbb Q$-linearly independent. Then $\operatorname{td}(x_1,y_1,\dots,x_n,y_n/C)\ge n+1$.*"
  "$Dx_i$ $\mathbb Q$-linearly independent" $\iff$ "$x_i$ $\mathbb Q$-linearly independent modulo $C$" ✔.
  So the file's rendering of absolute Ax is correct; its label can be raised from **[CITED-unverified]** to
  **[CITED at a secondary source]** (Ax 1971 still unread by anyone here).
* **Does absolute Ax already suffice, as literally applied in §3.3?** No — and the file is right about
  that. In Case 2 the two $z$'s are $y=W_2$ and $s=W_2e^{W_2}$, which *are* $\mathbb Q$-independent mod
  $\mathbb C$ (Thm 2.1), and $\operatorname{trdeg}_{\mathbb C}\mathbb C(y,s,u,v)=3=n+1$ exactly. Absolute
  Ax is satisfied with equality and yields nothing. ✔ **The file's diagnosis is correct as far as it goes.**
* **AX-rel over an arbitrary $k$ remains unverified.** Ax's formal-power-series form (Wikipedia, and
  Ax 1971) *is* relative with conclusion "$\ge n$", but only over the base $\mathbb C(t)$; that is not the
  general $k$ the file needs. I did not find AX-rel in the literature either, and I did not find a
  counterexample. It stays [OPEN] — but, as follows, **it is unnecessary.**

### F.2 The unconditional proof (referee's construction)

The point the file misses is its **own Lemma 1.4**: *every* non-algebraic step of a $W$-elementary tower —
exponential, logarithmic **or $W$** — is an exponential pair. So the ambient tower is not just a base
field, it is a *supply of pairs*, and they may be fed into **absolute** Ax alongside the two $W_2$-pairs.
Counting them makes $n$ exceed the transcendence degree over $\mathbb C$, which is exactly what
relativisation was being asked to do.

> **Theorem F (referee) [PROVED, unconditional].** $W_2\notin\mathcal E(W)$; hence $\ell(3)\ge2$.

*Proof.* Suppose $W_2\in\mathcal E(W)$. Among all $W$-elementary towers $G$ over $\mathbb C(x)$ with
$W_2\in\overline G$, choose one for which the number $N$ of **non-algebraic** steps is minimal.

*(0) There is a $W$-step, and we may take the last one transcendental.* If $G$ has no $W$-step it is
elementary and $W_2\in\mathcal E$, contradicting Cor. 2.8. If the last $W$-step $\theta$ is algebraic over
the field $F$ below it, then $\overline{F(\theta)}=\overline F$ and, by Prop. 3.7, $W_2\in\overline F$ —
and $F$ is a tower with fewer non-algebraic steps, contradicting minimality. So $\theta$ is transcendental
over $F$, $F$ has $N-1$ or fewer non-algebraic steps, and by Prop. 3.7 $W_2\in\overline{F(\theta)}$.

*(1) Order drop.* By Thm 2.5, either $W_2\in\overline F$ — which again contradicts minimality, as $F$ is a
shorter tower — or $y:=W_2\notin\overline F$, $\operatorname{trdeg}_FF(y)=1$, and $u:=e^{y}$ is algebraic
over $F(y)$. Assume the latter and put $K:=F(y,u)$, so $\operatorname{trdeg}_{\mathbb C}K
=\operatorname{trdeg}_{\mathbb C}F+1$.

*(2) The pair list.* Let $\theta_1,\dots,\theta_{r'}$ be the non-algebraic steps of $F$, with data
$g_1,\dots,g_{r'}$, and let $r$ be the number of them that raise transcendence degree, so
$\operatorname{trdeg}_{\mathbb C}F=1+r$ and $r\le r'$. By **Lemma 1.4** each supplies a pair
$$(z_i,y_i)=\begin{cases}(g_i,\theta_i)&\text{exponential},\\ (\theta_i,g_i)&\text{logarithmic},\\
(\theta_i,\ g_i/\theta_i)&\ W\text{-step},\end{cases}\qquad y_i\ne0,\quad y_i'/y_i=z_i',$$
with $z_i,y_i\in F$. Append the two $W_2$-pairs $(z_{r'+1},y_{r'+1})=(y,u)$ and
$(z_{r'+2},y_{r'+2})=(s,v)=(yu,\,x/y)$, all four elements lying in $K$. Set $n:=r'+2$.

*(3) The count.* $\mathbb C(z_\ast,y_\ast)\subseteq K$, so
$$\operatorname{trdeg}_{\mathbb C}\mathbb C(z_1,\dots,z_n,y_1,\dots,y_n)\ \le\ \operatorname{trdeg}_{\mathbb C}K
\ =\ (1+r)+1\ =\ r+2\ \le\ r'+2\ =\ n\ <\ n+1 .$$
By **absolute Ax** (Kirby Thm 1.1 = Ax 1971), the $z_i$ are therefore **$\mathbb Q$-linearly dependent
modulo $\mathbb C$**: there are integers $m_1,\dots,m_n$, not all zero, with $\sum m_iz_i=c\in\mathbb C$.
Note also $\bigl(\prod y_i^{m_i}\bigr)'/\prod y_i^{m_i}=\sum m_iz_i'=0$, so $\prod y_i^{m_i}\in\mathbb C^{\times}$.

*(4) Case B: some $m_i\ne0$ with $i\in\{r'+1,r'+2\}$.* Since $z_1,\dots,z_{r'}\in F$, we get
$m_{r'+1}\,y+m_{r'+2}\,s\in F$, say $=a$. If $m_{r'+2}=0$ then $y\in F$, contradicting $y\notin\overline F$.
So $m_{r'+2}\ne0$ and
$$e^{y}=u=\frac{s}{y}=\frac{a-m_{r'+1}y}{m_{r'+2}\,y}=G(y),\qquad G(Y)=\frac{-m_{r'+1}Y+a}{m_{r'+2}Y}\in F(Y),$$
a Möbius function of $y$ over $F$ — **impossible by Theorem 2.8** (which is unconditional, and which I
re-verified branch by branch in §E; this is its $a=0$-in-the-numerator-slot, $d=0$ branch).

*(5) Case A: $m_{r'+1}=m_{r'+2}=0$.* Let $j$ be the largest index with $m_j\ne0$; then $j\le r'$ and all
$z_i,y_i$ with $i<j$ lie in $F_{j-1}$, the field below step $j$ (for an exponential step $z_i=g_i\in
F_{i-1}$; for a logarithmic or $W$-step $z_i=\theta_i\in F_i$; likewise for the $y_i$).
 * If step $j$ is **logarithmic or a $W$-step**, $z_j=\theta_j$ and $m_j\theta_j=c-\sum_{i<j}m_iz_i\in
   F_{j-1}$, so $\theta_j\in F_{j-1}$: delete the step.
 * If step $j$ is **exponential**, $y_j=\theta_j$ and $\theta_j^{m_j}=c\cdot\prod_{i<j}y_i^{-m_i}\in
   F_{j-1}$, so $\theta_j$ is algebraic over $F_{j-1}$: replace the step by an algebraic step.

Either way we obtain a $W$-elementary tower with the same algebraic closure — hence still containing $W_2$
in its closure — and with $N-1$ non-algebraic steps. This contradicts minimality.

Both cases are contradictory, so $W_2\notin\mathcal E(W)$. $\blacksquare$

*Sanity checks that the argument does not prove too much.*
* Applied to $W$ itself (which **is** in $\mathcal E(W)$): $W$ furnishes only **one** pair $(W,\,x/W)$, so
  $n=r'+1$ and the count gives $\operatorname{trdeg}\le r+2\le n+1$ — no contradiction. ✔ The argument
  correctly fails for $W$. The whole force comes from $W_2$ carrying **two** exponentials, $e^{W_2}$ and
  $e^{W_2e^{W_2}}=x/W_2$, in a $\operatorname{trdeg}$-$1$ extension.
* Applied to a redundant tower ($\theta_1=\ln x$, $\theta_2=\ln x^{2}$): step (5) correctly identifies
  $2z_1-z_2=0$ and deletes $\theta_2$, rather than producing a bogus contradiction. ✔

### F.3 Corollaries the file can claim immediately

1. **Theorem 3.3 becomes [PROVED, unconditional]**; the §0/§5 rows and §4.1/§4.2 all lose the word
   "conditional". `super_root_path.md` gets $\boxed{\ell(3)\ge2}$ outright, and `inverse_structure.md`
   §5.6 gets "(O1) $\Rightarrow\mathcal K_3\subsetneq\mathcal K_4$" outright.
2. **Theorem 2.3 strengthens to arbitrary elementary data, unconditionally:** *$W_2$ is not algebraic over
   $F(W(g))$ for any elementary $F$ and any $g\in F^{\times}$.* (Run F.2 with $F$ elementary; step (5)'s
   minimality is over elementary towers.) This settles the case that
   `third_superroot_transcendence.md` Rem. 3.7.1 and §4.3 call **"the smallest open case"** — $A(x,W(g))$
   with $g$ elementary but not rational — which Cor. 4.3 and Cor. 4.4 there could not reach.
3. **Lemma AX-rel is a theorem in the case actually used** — $k$ a $W$-elementary tower — by the same
   count. It should be demoted from "the one named gap" to a remark.
4. §5.1's ranked attack list is superseded: route 1 (read Ax 1971) is no longer needed for the main
   theorem (though still worth doing to upgrade the [CITED] label), and route 2 (finish
   $(\spadesuit\spadesuit)$ beyond Möbius) is no longer needed at all — only the Möbius case ever arises.
5. **Theorem 3.4 ($W_n$, $n\ge3$)** loses ingredient (i) (AX-rel) but keeps (ii) (the exact-order
   statement, [OPEN] for $n\ge3$) and (iii) (a Möbius analogue). It remains conditional, on two
   ingredients instead of three.

---

## G. Cor. 2.4.1 asymptotics — confirmed, with the next term supplied

Write $L=\ln x$, $LL=\ln\ln x$, $LLL=\ln\ln\ln x$. Independently:
$$W_2=LL-LLL+\frac{LLL}{LL}-\frac{LLL}{L}+\cdots,\qquad
W(\ln x)=LL-LLL+\frac{LLL}{LL}+\cdots,$$
obtained from $W(z)=\ln z-\ln\ln z+\ln\ln z/\ln z+\cdots$ at $z=L-\ln W_2$ with $\ln W_2=LLL+O(LLL/LL)$.
Hence the first difference is $-LLL/L$, **exactly as the file claims**. ✔ Sharpening the constant:
$W_2-W(L)=-\ln W_2\cdot W'(\xi)$ with $\ln W_2=LLL(1-1/LL+\cdots)$ and $W'(L)=L^{-1}(1-1/LL+\cdots)$, so
$$W_2-W(\ln x)=-\frac{LLL}{L}\Bigl(1-\frac{2}{LL}+O\bigl(LL^{-2}\bigr)\Bigr).$$
Numerically (`mpmath`, 60 dps, $y$ as the fixed point of $y=W(\ln x-\ln y)$, residual
$|ye^{ye^{y}}/x-1|<10^{-54}$ throughout; `scratch/w2_in_ew_referee_asym.py`):

| $\log_{10}x$ | $W_2$ | $W(\ln x)$ | $W_2-W(\ln x)$ | $-LLL/L$ | ratio | $1-2/LL$ |
|---|---|---|---|---|---|---|
| $6$ | 1.923268589 | 1.955265781 | $-3.19972\!\cdot\!10^{-2}$ | $-6.98767\!\cdot\!10^{-2}$ | 0.4579 | 0.2383 |
| $200$ | 4.602442272 | 4.605170186 | $-2.72791\!\cdot\!10^{-3}$ | $-3.93813\!\cdot\!10^{-3}$ | 0.6927 | 0.6739 |
| $10^{4}$ | 7.968754471 | 7.968834563 | $-8.00924\!\cdot\!10^{-5}$ | $-1.00192\!\cdot\!10^{-4}$ | 0.7994 | 0.8009 |
| $10^{6}$ | 12.15204449 | 12.15204549 | $-1.00218\!\cdot\!10^{-6}$ | $-1.16582\!\cdot\!10^{-6}$ | 0.8596 | 0.8635 |

The ratio tracks $1-2/LL$ to three digits from $\log_{10}x=10^{4}$ on. The file's first four rows reproduce
exactly. ✔ **Prop. 2.4 and Cor. 2.4.1 [PROVED] confirmed**, and the file's caution that the slow
convergence makes this "a consistency check only" is right. The substantive conclusion — that growth on the
leading scale cannot separate $W_2$ from $W(\ln x)$ at depth 1 — stands, and remains a useful negative even
after Theorem F, since it explains why the transseries route (`inverse_structure.md` §5.3 item 3) was hard.

---

## H. The consequences paragraphs — one real misstatement

**§4.1, bullet 2 is wrong as stated.** It reads: "*If $\ell(3)=1$ — i.e. $\mathrm{sroot}_3\in\mathcal E(W)$
at $W$-depth $1$ — then …*". Per `super_root_path.md` line 486, $\ell(h)=1$ means
"$\mathrm{sroot}_h\in\mathcal E(W)\setminus\mathcal E$" at **any** $W$-depth, not depth 1. The conclusions
drawn in that bullet (non-rational datum, ambient field irrelevant) come from Thms 2.2/2.3, which are
depth-1 statements. **Fix:** "if $\mathrm{sroot}_3\in\mathcal E(W)$ at $W$-depth 1, then …". Severity:
medium (it is a statement of what is proved, and it currently claims more than Thms 2.2–2.3 give).
It also quotes `super_root_path.md` §5.2 as reading "$\ell(3)$ [OPEN], narrowed to $\ell(3)\in\{1\}\cup\{\ge2\}$";
the actual text at line 492 is just "$\ell(3)$ is **[OPEN]**". Quote it as it stands.

**§4.1 bullets 1, 3, 4 ✔.** **§4.2 ✔** — I checked `inverse_structure.md`: Thm 5.5 does say
$\mathcal K_r=\mathcal E(W)$ for every $r\in(1,3]$, and Rem. 5.6 does pose (O1) and (O2) as described. The
logical claim "(O1) affirmative $\Rightarrow\mathcal K_3\subsetneq\mathcal K_4$; $\mathcal K_4=\mathcal K_3
\Rightarrow$ (O1) negative" is correct given Thm 3.3, and becomes unconditional under Theorem F. ✔
Item (2)'s claim that §5.3's wish-list item (2) is "reduced to a single explicit statement" is correct as a
reduction; after Theorem F it should read "**discharged**". Item (3)'s rewrite of the §5.3 closing sentence
is accurate and should become "*the ladder is now proved to rise twice*".

---

## I. Label audit

| location | current | referee | note |
|---|---|---|---|
| Rosenlicht 1969 Thm p.18 / Prop p.21 / its proof | **[CITED]** | **[CITED]** ✔ | independently read at source and compared verbatim |
| absolute Ax (§3.2) | **[CITED-unverified]** | **[CITED at secondary source]** | Kirby, `arXiv:0708.1352` Thm 1.1, read at source by me; statement in the file is correct. Ax 1971 primary still unread |
| Lemma AX-rel | **[CITED-unverified]/[OPEN]** | **[OPEN]**, and now **unnecessary** | see §F |
| Bronstein et al. 2008 | **[CITED]** *(record)* | **[CITED-unverified]** | the file's own §3.1 says "record verified, content not read"; the [CITED] tag contradicts that |
| Rosenlicht 1976, Singer 1992, Rosenlicht–Singer 1977 | **[CITED-unverified]** | ✔ | honest |
| "Negative finding **[PROVED by exhaustion of the searches performed]**" | [PROVED] | **not a proof** | a literature search cannot be [PROVED]. Relabel [OPEN] / "search log, negative" |
| Prop. 2.7 row in §0 and §5 ("$\ln x\in F$" forced) | **[PROVED]** | **partly** | item (4)'s degenerate cascade is not discharged; see §E |
| Thm 1.7 rows in §0 and §5 | **[PROVED]** | ✔ **but** overstated in words | it refutes the naive relaxation only; see §B |
| Thm 3.3 | **[PROVED, conditional]** | **[PROVED, unconditional]** after §F | |
| Thm 3.4 | conditional on 3 ingredients | conditional on **2** | AX-rel drops out |

Everything else labelled [PROVED] in §§1–2 I verified and confirm.

---

## J. Verdict

**(a) Errors with counterexamples.** *None.* I could not falsify a single theorem. The two things I tried
hardest to break — Thm 2.3 (by hunting for an $h$ with $W(h)$ related to $W_2$) and Thm 2.8 (by an
independent `sympy` derivation of $(\spadesuit)$) — both came out in the file's favour. The nearest thing
to an error is §4.1's conflation of $\ell(3)=1$ with $W$-depth 1 (§H), plus the Prop. 2.7 and Thm 1.7
overclaims in the two verdict tables (§E, §B) and one degenerate-branch mislabel in Thm 2.8's proof (§E).

**(b) What survives, with which label.**
* **[PROVED], confirmed independently:** Lemmas 1.4, 1.5; Thm 1.7 (as a refutation of the *naive*
  relaxation of (H1)); Lemma 2.1 (after the $L'$ repair); Thms 2.2, 2.3; Prop. 2.4 + Cor. 2.4.1;
  Thm 2.5; Prop. 2.7 items (1),(2),(3); **Thm 2.8, every branch.**
* **[PROVED] but partially:** Prop. 2.7 item (4) — the "$\ln x\in F$" conclusion has an undischarged
  degenerate cascade. Nothing depends on it.
* **[PROVED, unconditional] after the referee's §F:** Thm 3.3 ($W_2\notin\mathcal E(W)$, $\ell(3)\ge2$),
  and a strengthened Thm 2.3 (arbitrary elementary datum).
* **[OPEN]:** Lemma AX-rel in general (no longer needed); Thm 3.4 for $n\ge3$ (now conditional on the
  exact-order statement and a Möbius analogue only); the general degenerate cascade of $(\spadesuit)$.
* **[CITED]:** Rosenlicht 1969, as quoted. **[CITED at secondary source]:** absolute Ax.
  **[CITED-unverified]:** everything else in §3.1, Bronstein et al. included.

**(c) Ranked fix list.**
1. **Replace §3.3's AX-rel step by the absolute-Ax count of §F.2** and restate Thm 3.3 as unconditional.
   This is the single highest-value change in the file and requires no new input beyond its own Lemma 1.4,
   Prop. 3.7, Thm 2.5, Thm 2.8 and Ax 1971. Recast §3.2 and §5.1 accordingly.
2. **Add the strengthened Thm 2.3** (elementary datum, unconditional) as a corollary of §F.2, and update
   `third_superroot_transcendence.md` Rem. 3.7.1 / §4.3, which currently call that case "the smallest open
   case", and `inverse_structure.md` §5.3.
3. **Fix §4.1 bullet 2** ($\ell(3)=1$ vs $W$-depth 1) and the mis-quotation of `super_root_path.md` §5.2.
4. **Qualify the Prop. 2.7 rows** in §0 and §5: "$\ln x\in F$" is proved only in the two leading branches.
5. **Qualify the Thm 1.7 rows** in §0 and §5: the naive relaxation of (H1) is refuted; a count-based
   extension is not — indeed §F now supplies one.
6. **Repair Lemma 2.1's $L'$**: use $F(\theta)(y,u)$, a finitely generated liouvillian extension, in place
   of $\overline{F(\theta)}(u)$.
7. **Thm 2.8, $d=0$ sub-cases:** say explicitly that the quoted coefficients come from a direct
   recomputation of the degenerate identity (the generic-$d$ polynomial degenerates), and correct
   "$Y^{1}$-coefficient is $1$" to "$Y^{0}$-coefficient".
8. **Thm 2.3's proof:** replace "$\mathbb C(x)\langle h\rangle=\mathbb C(x)$" by the inclusion
   $\subseteq\mathbb C(x)$, which is all the argument needs (the equality is true but unproved there).
9. **Relabel** per §I: Bronstein et al. to [CITED-unverified]; the literature "negative finding" to a
   search log rather than [PROVED]; absolute Ax to [CITED at a secondary source] with Kirby Thm 1.1 cited.
10. *(Optional, now purely bibliographic)* read Ax 1971 Theorem 3 at source to upgrade the last label.
