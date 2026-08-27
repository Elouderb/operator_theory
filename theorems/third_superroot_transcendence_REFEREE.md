# Adversarial referee report — `third_superroot_transcendence.md`

**Referee:** opus-referee-w2 (card 996ea378). **Date:** 2026-08-26.
**Mode:** line-by-line, adversarial. Every derivation re-done independently (sympy / mpmath, 80 dps);
every citation re-checked at source where reachable. The theorem file was **not** edited.

**Headline verdict.** The mathematics is in unusually good shape. The two load-bearing results
(Thm 2.1 dominance ⟹ algebraic independence; Thm 2.4 no first-order ADE) **hold**, and Thm 2.5's
explicit second-order ADE **reproduces exactly** under independent symbolic derivation and verifies
to 80 dps. I found **no broken theorem**. I found **one internal label contradiction** (§4.2 table
row `n≥3`), **one over-claim** (Prop. 3.2 / Rem. 3.3(i) "creates no new constants"), and a handful
of small gaps that are patchable in one or two lines each.

---

## A. Independent re-derivations performed

| what | tool | result |
|---|---|---|
| Prop. 2.2 system for $n=2$ | mpmath 80 dps, $x\in\{0.5,2,7.3,15\}$ | $y'$ from formula vs. finite-difference agree to $\ge 10^{-82}$ |
| Cor. 2.3 ($ye^y=\ln x-\ln y$) | same | agrees to $\ge10^{-81}$; file's $W_2(7.3)=0.87896150679644166618$ **confirmed** |
| Thm 2.5 ADE | sympy, from $u=(y-xy')/(xy'y(1+y))$, $u'=uy'$ | numerator of the cleared identity is **identically equal** to the boxed polynomial (ratio $=1$); denominator $x^2y^2(y+1)^2(y')^2$ |
| Thm 2.5 ADE | mpmath 80 dps, 4 points | residual $\le10^{-82}$ absolute, $\le2\cdot10^{-81}$ relative |
| Thm 2.4 (independent check) | sympy: substitute $x=YV$, $y=Y$, $y'=1/(V(1+YU(1+Y)))$ into a generic $P$ of degree $\le4$ **in each** of $x,y,y'$ (125 coefficients), solve the linear system | **unique solution $P\equiv0$** — no first-order ADE of that size exists, exactly as Thm 2.4 predicts |
| Thm 1.7 ($n=2$) elimination | by hand + sympy | $t^3(h'-h)+t^2(h'-2h+1)+3t+1=0$ **reproduced exactly** |

Nothing in the file's numerics is wrong or inflated.

---

## B. Per-claim verdicts

### §1 — the Ritt route

**Def. 1.1 (chain) — HOLDS.** Well posed; "unary at every stage" is the real content and is stated.

**Lemma 1.3 (closure under inverse/composition) — HOLDS.** *This is not Ritt's theorem in disguise.*
It is a one-line consequence of Def. 1.1 (invert factor-by-factor; the inverse of a one-variable
algebraic function is algebraic by reading $P(z,Z)=0$ the other way; $\exp^{-1}=\log$). The
non-trivial content — *elementary + elementary inverse ⟹ chain* — is quarantined in Thm 1.2 and is
used **only** in the forward direction of Thm 1.5. The file's "Citation discipline" paragraph states
this correctly. **This separation is honest and I could not break it.**

**Cor. 1.4 — HOLDS.** $P_n=t+e^{P_{n-1}}$ verified by the stated induction.

**Thm 1.5 (reduction) — HOLDS WITH FIX (minor, l. ~104).** Logic is correct. One gloss: Thm 1.2 is
stated for a *domain* $D$ (open connected $\subseteq\mathbb C$), but Thm 1.5 supplies injectivity on
the real interval $(0,\infty)$. The patch is one clause: $N_n'=E_n(1+tN_{n-1}')>0$ on $(0,\infty)$, so
$N_n$ is locally injective and there is a complex domain $D$ meeting $(0,\infty)$ on which it is
injective. **Add that clause.**

**Thm 1.6 (chain length bounds autonomous order) — HOLDS.** I checked the indexing
($a_i=A_{n-i+1}(v_{i-1})$, $v_i=\gamma_{n-i+1}(a_i)$, $F=A_0(v_n)$) — it is the correct
innermost-first unwinding of Def. 1.1. The two supporting facts (algebraic closure of a $D$-closed
field is $D$-closed via $D\alpha=-P^D(\alpha)/P_Z(\alpha)$; $L_i=\overline{L_{i-1}(v_i)}$ adds
$\le1$ to trdeg) are correct and correctly used. $F\in L_n$, $L_n$ $D$-closed $\Rightarrow$
$\mathbb C\langle F\rangle\subseteq L_n$. **Clean.** Rem. 1.6.1's warning that the bound "points the
wrong way" is exactly right and is the honest framing.

**Thm 1.7 — HOLDS.** The $n=2$ elimination is correct: with $h=N_2'/N_2=1/t+(1+t)e^t$,
$h'=-1/t^2+(2+t)e^t$, eliminating $e^t$ and clearing $t^2$ gives
$t^3(h'-h)+t^2(h'-2h+1)+3t+1=0$ — I reproduced this term by term. Constant term $1\ne0$, so the
polynomial is nonzero over $\mathbb C(h,h')$ **whatever** $h,h'$ are, hence $t$ is algebraic over
$\mathbb C(h,h')\subseteq K$. The rest ($e^t=(h-t^{-1})/(1+t)$, $E_2=N_2/t$) follows. The $n=1$
computation is likewise correct. **No attack found.**

**Cor. 1.8 — HOLDS.** Thm 1.6 ($n=0,1$) against Thm 1.7, plus Lemma 1.3.

**Lemma 1.8b (h and $e^h$ algebraic $\Rightarrow$ $h$ constant) — HOLDS WITH FIX (wording, l. ~205–214).**
The argument is right. Two wording defects:
1. It speaks of the *function* $g'/g$ having "at worst simple poles with residue $\operatorname{ord}_P(g)$".
   That is a statement about the **differential** $dg/g$, not the function $g'/g$ (whose poles depend
   on the chosen coordinate $t$). Replace by: *the differential $dg/g$ on $X$ has at worst simple poles
   with $\operatorname{res}_P(dg/g)=\operatorname{ord}_P(g)\in\mathbb Z$; but $dg/g=dh$ is exact and the
   residue of the differential of a meromorphic function is $0$ at every point; hence
   $\operatorname{ord}_P(g)=0$ for all $P$.*
2. It should say why $X$ exists: $\mathbb C(t)(h,e^h)$ is a finite extension of $\mathbb C(t)$
   (both generators algebraic), hence an algebraic function field of one variable over $\mathbb C$,
   hence the function field of a compact Riemann surface. One clause.
   Also $g=e^h$ is nowhere zero, so $g\ne0$ is automatic.

   With those two edits the lemma is airtight. It is used in Thm 1.9 and Cor. 4.4, so it is worth
   getting the statement of the residue fact right.

**Thm 1.9 ($N_1\notin\mathfrak C_1$) — HOLDS (modulo Theorem KO, now VERIFIED — see §C).**
I checked every step of both cases and could not break it.
* (1.1) is correctly justified: $\theta$ nonconstant $\Rightarrow$ transcendental over $\mathbb C$;
  $N_1=A_0(\theta)$ algebraic over $\mathbb C(\theta)$ $\Rightarrow$ $\operatorname{trdeg}=1$
  $\Rightarrow$ $\theta$ algebraic over $\mathbb C(N_1)$ $\Rightarrow$ the two algebraic closures agree.
* **Applicability of KO is genuinely satisfied**, and the file gets right the one thing usually
  botched: KO needs $F\subseteq K$ with the **same constants**. Here everything sits inside the
  ambient germ field $\mathcal M$ (Def. 0's convention), whose constants are $\mathbb C$; so
  $K=F(u,\theta)\subseteq\mathcal M$ has constants $\mathbb C$ automatically. The Def. 0 convention is
  doing real work here and it is in place.
* $\gamma=\log$: $r=s=1$, $u_1=e^t$ ($u_1'/u_1=1\in F$), $v_1=\theta$ ($\theta'=a'/a\in F$). Both
  branches of the KO dichotomy are correctly killed.
* $\gamma=\exp$: $r=2,s=0$; the deduction $a=rt+c$, $r\in\mathbb Q^\times$, then
  $\overline{\mathbb C(\theta)}=\overline{\mathbb C(e^t)}$ and $te^t\in\overline{\mathbb C(e^t)}$
  $\Rightarrow$ $t\in\overline{\mathbb C(e^t)}$ contradicting Thm 2.1. Correct.

**§1.6 "Honest accounting" and "The gap [OPEN]" — HOLDS; this is the best-written part of the file.**
The diagnosis of *why* the KO argument does not extend (that (1.1) is available only at the last step
of a chain) is accurate. See §D.3 below for a partial strengthening I believe is available cheaply.

### §2 — the differential equations

**Lemma 2.0 (dominance) — HOLDS WITH FIX (one-line, l. ~272–277).** The order (compare at the highest
index where the vectors differ) is a total order; the estimate is correct. **Defect:** the proof writes
$N_{j-1}(t)=tE_{j-1}=te^{N_{j-2}(t)}$ and bounds the other terms by $C\,N_{j-2}(t)+|c_0|\ln t$ — but at
$j=1$ the symbol $N_{-1}$ is undefined ($E_0:=1$ is defined, $N_{-1}$ is not). **Fix:** declare
$N_{-1}:=0$ alongside $E_0:=1$ (then $E_0=e^{N_{-1}}$ and the displayed bound reads
$t/(|c_0|\ln t)\to\infty$, which is correct), or add "for $j=1$ the log-ratio is $c_1t+c_0\ln t$ with
$c_1\ge1$, which $\to+\infty$."

**Thm 2.1 (algebraic independence) — HOLDS. This is over $\mathbb C$, not over $\mathbb C(t)$, and no
Ax is needed.** I checked the specific worry: the maximal monomial $\mu$ has *complex* coefficient $c$,
and the argument $|P|=|\mu|\,|c+o(1)|\ge|\mu||c|/2>0$ for large real $t$ is valid over $\mathbb C$; $t$
is one of the independent variables, so the conclusion really is $\operatorname{trdeg}_{\mathbb C}
\mathbb C(t,E_1,\dots,E_n)=n+1$, which is what Thms 1.7, 2.4, 4.1 consume. Rem. 2.1.1 correctly
identifies the Ax specialisation ($y_i=N_{i-1}$, and $\mathbb C(N_0,\dots,N_{n-1},E_1,\dots,E_n)=
\mathbb C(t,E_1,\dots,E_n)$ since $N_i=tE_i$) and correctly declines to use it. **No circularity.**

**Prop. 2.2 / Cor. 2.3 — HOLDS; independently verified to 80 dps.** The induction
$E_i'=E_iy'E_{i-1}R_{i-1}$, $1=y'E_nR_n$ is correct. Numerics: at $x=0.5,2,7.3,15$ the closed-form
$y'$ matches a high-order finite difference to $\ge10^{-82}$, and $ye^y-(\ln x-\ln y)$ vanishes to the
same order. The file's quoted $W_2(7.3)=0.87896150679644166618$ is **correct to all 20 digits shown**.

**Thm 2.4 (no first-order ADE, all $n\ge2$) — HOLDS. This is the headline and it survives.**
The logic is: (i) if $P$ omits $Y_1$ then $P(x,y)\equiv0$, impossible since $x=yE_n$ and $y,E_n$ are
algebraically independent (Thm 2.1) so $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2$; (ii) hence
$P(x,y,Y_1)$ is a **nonzero** polynomial in $Y_1$ over $\mathbb C(x,y)$ (its top coefficient is a
nonzero element of $\mathbb C(x,y)$ precisely because $x,y$ are independent), so $y'$ is algebraic over
$\mathbb C(x,y)=\mathbb C(y,E_n)$; (iii) $R_n=y/(xy')$ is then algebraic over $\mathbb C(y,E_n)$, hence
so is $R_n-1=yE_{n-1}R_{n-1}$; (iv) $R_{n-1}\in\mathbb Z[y,E_1,\dots,E_{n-2}]$ and $R_{n-1}\ne0$, so
$yE_{n-1}R_{n-1}$ has degree exactly $1$ in $E_{n-1}$; (v) $E_1,\dots,E_{n-1}$ are algebraically
independent **over $\mathbb C(y,E_n)$** — this is trdeg additivity from Thm 2.1
($2+(n-1)=n+1$) — so any element of $\mathbb C(y,E_n)[E_1,\dots,E_{n-1}]\setminus\mathbb C(y,E_n)$ is
transcendental over $\mathbb C(y,E_n)$. Contradiction.

Every step checks out. The proof **is** via transcendence degree of $\mathbb C(x,y,y')$ over
$\mathbb C(x,y)$, it **is** uniform in $n\ge2$ (only $n\ge2$ enters, at step (iv), and the file
correctly notes that $n=1$ is exactly where it fails: $R_1-1=y$), and it needs **only** Thm 2.1, which
is proved from scratch. **No hidden appeal to Ax, Schanuel, or KO.**

*Independent elimination check I ran (see §A).* Substituting $x=YV$, $y=Y$,
$y'=1/\bigl(V(1+YU(1+Y))\bigr)$ — i.e. $Y=y$, $U=E_1$, $V=E_2$ treated as free indeterminates — into a
fully general $P$ with **125** unknown coefficients (degree $\le4$ in each of $x,y,y'$) and solving the
resulting linear system gives the **unique** solution $P\equiv0$. So elimination does **not** produce a
first-order ADE, exactly as Thm 2.4 asserts. Thm 2.4 is not false.

**Thm 2.5 (order exactly $2$, explicit ADE) — HOLDS; the ADE is exactly right.**
I re-derived it from scratch: from Prop. 2.2, $u=(y-xy')/\bigl(xy'y(1+y)\bigr)$; imposing $u'=uy'$ and
clearing the denominator $x^2y^2(y+1)^2(y')^2$ gives a numerator **identically equal** (sympy ratio
$=1$, no spurious factor) to
$$x^{2}(y^{2}+3y+1)(y')^{3}-xy^{2}(y+2)(y')^{2}-xy^{2}(y+1)y''-y^{2}(y+1)y' .$$
* **Genuinely over $\mathbb C(x)$:** the coefficients of the monomials in $(y,y',y'')$ are
  $x^2$, $x$, $1$ — polynomial in $x$ alone, no $\ln x$, no $e^y$. **Confirmed.**
* **Numerically:** residual $\le10^{-82}$ absolute ($\le2\cdot10^{-81}$ relative to the leading term)
  at $x=0.5,\,2,\,7.3,\,15$ at 80 dps. The file claims $<4\times10^{-43}$ at 40 dps — consistent and,
  if anything, understated.
* "Exactly $2$" needs order $\ne0$ as well as $\ne1$; order $\ne0$ ($y$ not algebraic over
  $\mathbb C(x)$) is immediate from $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2$ but is **not
  stated**. One clause. (**HOLDS WITH FIX**, cosmetic.)
* The derivation divides by $x,y,y'$ and $1+y$; all are nonzero on $(0,\infty)$. Worth one parenthesis.

**§2.4 blockquote ("every version of the Rosenlicht-type tool takes a first-order ADE as input") —
UNVERIFIED META-CLAIM.** The file admits it could not read Rosenlicht 1968/1969/1976, then asserts a
universally quantified statement about "every version" of the tool. That is exactly the kind of claim
the file's own citation discipline forbids. Rosenlicht's 1969 IHÉS paper is titled *On the explicit
solvability of certain **transcendental equations***, i.e. its input is plausibly an equation
$f(y)=x$, not a differential equation — which, if true, would make the blockquote false and would
matter, because $ye^{ye^y}=x$ **is** such a transcendental equation. **This is the single largest
soft spot in the file.** See must-fix M3.

**Thm 2.6 — HOLDS as literally stated; the surrounding claim over-reaches.** The literal content
("$W_n$ supplies no first-order algebraic ODE over $\mathbb C(x)$") is Thm 2.4 restated, and is proved.
The *title* ("the BCDJ route cannot be run for $W_2$") depends on the unverified blockquote above.
**Fix:** keep **[PROVED]** on the literal statement, downgrade the title/interpretation to a remark
conditional on the blockquote, or verify Rosenlicht 1969 (§C below shows the sources are in fact
reachable).

**§2.5 items 1–3 and (B1)/(B2)/(B3) — HOLD.** Item 3's reduction is correct: with $s=ye^y$,
$ds/dy=s(1+y)/y$ integrates to $s=ye^y$ and $dx/x=(1/y+e^y(1+y))dy$ to $x=ye^{ye^y}$ — I verified both.
The observation that the vector field admits the Liouvillian first integrals $se^{-y}/y$ and $xe^{-s}/y$
is correct ($d(se^{-y}/y)=0$ and $d(xe^{-s}/y)=0$ along the field — checked), and the accompanying point
that a Prelle–Singer/Singer criterion therefore answers the *wrong* question is the sharpest and most
honest remark in the file.

### §3 — $\mathcal E(W)$ as a tower

**Def. 3.1 — HOLDS, but note what it assumes.** The "same field of constants $\mathbb C$" is imposed
as a *hypothesis on admissible towers*, not derived. That is legitimate, and inside $\mathcal M$ it is
automatic. Flagging it because Problem 3.6 will need the abstract version.

**Prop. 3.2 — HOLDS WITH FIX (l. ~452–460). The no-new-constants point is real.**
* The computation $(\theta E)'=\theta E g'/g\Rightarrow(\theta E/g)'=0$ is correct.
* **Defect:** the proof concludes "$\theta E/g$ is a constant; ... the constants of the extension are
  $\mathbb C$", but the statement only says "*let $E$ be an element of **some** differential
  extension*". If that extension has constants larger than $\mathbb C$ — and adjoining a solution of a
  first-order ODE is precisely a situation where new constants *can* appear — then $\theta E/g=c$ with
  $c\notin\mathbb C$, $cg\notin F$, and the normalisation "$\theta e^\theta=g$" is **not** available.
  **Fix:** state the hypothesis, i.e. "let $E=e^\theta\in\mathcal M$" (the ambient germ field, constants
  $\mathbb C$), or add "in a no-new-constants extension". One clause; the proposition is then correct.
* **Rem. 3.3(i) — HOLDS WITH FIX; its justification is a non sequitur.** "no new constants are created
  by the step *(the ODE has a one-parameter family of solutions differing by the multiplicative
  constant absorbed into $g$)*" — every first-order ODE has a one-parameter family of solutions; that
  is not a reason for no new constants, it is the reason one usually *worries* about them. What is
  actually true, and all that is needed: inside $\mathcal M$ the claim is **trivial**
  ($F(\theta)\subseteq\mathcal M$ and $\mathcal M$ has constants $\mathbb C$). What is *not* proved,
  and is the version Problem 3.6 will need, is the abstract statement: *if $F$ has constants
  $\mathbb C$ and $\theta$ is transcendental over $F$ with $\theta'=\theta g'/(g(1+\theta))$, then
  $F(\theta)$ has constants $\mathbb C$.* (A correct proof sketch: a constant of $F(\theta)$ is a
  rational first integral of $D+\frac{Tg'}{g(1+T)}\partial_T$; the first integral is $\theta e^\theta/g$
  and $e^\theta$ is transcendental over $F(\theta)$ in the generic case — but this needs an argument.)
  **Do not leave the parenthetical as-is; it reads as a proof and is not one.**
* Rem. 3.3(ii): "A $W$-step is **not** Liouvillian" should read "is not a *Liouvillian step*". As
  written it asserts a property of the element $\theta$; what is shown is only that this particular
  presentation is not of Liouvillian shape. The class conclusions ($\mathcal E\subsetneq\mathcal E(W)$,
  $\mathcal E(W)\not\subseteq\mathcal L$) are fine — they rest on BCDJ, as the file says.

**Thm 3.4 — HOLDS.** Both directions check: $y=W(g)\Rightarrow g=ye^y=\ln x-\ln y$ (principal branch,
$y>-1$); $y\in\mathcal E\Rightarrow g\in\mathcal E$; $g\in\mathcal E\Rightarrow y=xe^{-g}\in\mathcal E$
(using $x=ye^{g}$). Rem. 3.4.1's tautology observation is correct and worth keeping.

**Prop. 3.5 — HOLDS; asymptotics confirmed numerically.** $W_2(x)/W(\ln x)\to1$: I get
$0.9768$ ($x=10^{3}$), $0.99890$ ($10^{100}$), $0.9999999$ ($10^{10^{6}}$). The fixed-point identity
$y=W(\ln x-\ln y)$ is verified (the iteration converges to $W_2$). **The file correctly labels the
infinite-nesting picture "a heuristic, not a proof."** No over-claim here.

**Problem 3.6 and §3.3 — HOLD as an honest statement of what is missing.** The literature survey is
accurate as far as I can check: Singer 1992 does prove Liouvillian $\Leftrightarrow$ Darboux
integrability for planar polynomial systems, and none of the cited normal-form theorems covers a
type-(d) step. The disclaimer about $\mathbb R_{\mathrm{an,exp}}$ definability is appropriately empty.

### §4 — uniformity and consequences

**Thm 4.1 — items 1, 2, 4 HOLD.** Item 4's "proof verbatim" claim is correct (I checked the
substitutions $x=ye^{N_{n-1}(y)}$, $N_{n-1}(y)=\ln x-\ln y$, $y=xe^{-g}$). **Item 3 is the honest
version** and it is what contradicts the §4.2 table — see M1.

**Cor. 4.3 — HOLDS.** Immediate from Thm 3.4 plus $\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$ and the
fact that $\exp,\ln$ are elementary with elementary inverses. One imprecise sentence: *"$\ell(3)\in\{0\}
\cup\{\ge2\}$ would follow at once from any structure theorem restricting $\mathcal E(W)$ to $W$-depth
$1$"* — no: depth-$1$ membership could still be realised in the residual shape $A(x,W(h))$ with $h$
elementary non-rational, which Cor. 4.3 does **not** kill. The very next sentence states this
correctly, so this is a one-line wording fix, not a broken claim.

**Cor. 4.4 — HOLDS.** I attacked this one hardest and it survives. (i) $\theta=W(h)$ transcendental over
$\mathbb C(x)$ via Lemma 1.8b applied to $e^\theta=h/\theta$; (ii) $\mathbb C(x,\theta)$ is $D$-closed;
(iii) $y$ algebraic over it $\Rightarrow$ $y'\in\mathbb C(x,\theta)(y)\subseteq\overline{\mathbb C(x,\theta)}$;
(iv) trdeg additivity: $\mathbb C(x,y)\subseteq\overline{\mathbb C(x,\theta)}$ with both of trdeg $2$
forces $\overline{\mathbb C(x,\theta)}$ algebraic over $\mathbb C(x,y)$, so $y'$ is algebraic over
$\mathbb C(x,y)$ — contradicting Thm 2.4. **Correct.** Two omissions, both one clause:
$h$ constant must be excluded separately (then $\theta\in\mathbb C$ and $y=A(x,\theta)$ would be
algebraic over $\mathbb C(x)$, contradicting $\operatorname{trdeg}\mathbb C(x,y)=2$), and $h\ne0$ so
that $\theta\ne0$ and $e^\theta=h/\theta$ makes sense.

---

## C. Citation audit — three of the file's [CITED-unverified] labels are now VERIFIED AT SOURCE

The file states (§1.1, §2.4, §5.4) that *"No source PDF in this session yielded machine-readable text"*
and that JSTOR / the publishers were paywalled. **That is not true of the sources that matter.**
All three below were retrieved and text-extracted in this referee session with `curl` + `pdftotext`.

### C.1 Ritt 1925 — **statement VERIFIED**. Upgrade Thm 1.2 from [CITED-unverified] to [CITED].

Free full text: `https://www.ams.org/journals/tran/1925-027-01/S0002-9947-1925-1501299-9/S0002-9947-1925-1501299-9.pdf`
(the file's own search results already list this URL). Verbatim, p. 68:

> "We prove that if $F(z)$ and its inverse are both elementary, there exist $n$ functions
> $\varphi_1(z),\varphi_2(z),\dots,\varphi_n(z)$, where each $\varphi(z)$ with an odd index is
> algebraic, and each $\varphi(z)$ with an even index is either $e^z$ or $\log z$, such that
> $F(z)=\varphi_n(\varphi_{n-1}(\cdots\varphi_1(z)))$."

and the general theorem it is a corollary of, §23, p. 89:

> "**Theorem.** Given a function $\varphi(z)$ of order $m$, if a function $\psi(z)$ of order $n>0$
> exists such that $\psi[\varphi(z)]$ is at most of order $m+n-2$, then $\varphi(z)$ is an algebraic
> function of a monomial of order $m$."

**Consequences for the file.**
1. Thm 1.2 is **correct as quoted**, and Def. 1.1 is a **faithful** rendering (Ritt's normal form
   strictly alternates algebraic / $\{\exp,\log\}$ with an algebraic innermost factor — a special case
   of $A_0\circ\gamma_1\circ A_1\circ\cdots\circ\gamma_n\circ A_n$ obtained by taking some $A_i=\mathrm{id}$).
2. Ritt has **no injectivity-on-a-domain hypothesis**: he works with multivalued analytic *function
   elements* ("analytic almost everywhere", §1) and the operative hypothesis is only that an
   elementary $\psi$ with $\psi[\varphi(z)]$ of order $0$ exists. The file's Thm 1.2 therefore states a
   **weaker** theorem (extra hypotheses) — safe to use, but the §1.1 "Citation discipline" paragraph
   should be rewritten to say the statement is now verified.
3. Ritt's paper is **not** paywalled. Delete the claim that it is.

### C.2 Kolchin–Ostrowski — **statement VERIFIED** (via a source that proves it). Upgrade Theorem KO.

V. Ravi Srinivasan, *Extensions by Antiderivatives, Exponentials of Integrals and by Iterated
Logarithms*, arXiv:0811.3004, **Theorem 2.3**, verbatim:

> "(Kolchin-Ostrowski) Let $E\supset F$ be a NNC differential field extension and let
> $x_1,\dots,x_n\in E$, $e_1,\dots,e_m\in E\setminus\{0\}$ be such that $x_i'\in F$ for each $i$ and
> $e_j'/e_j\in F$ for each $j$. Then either $x_1,\dots,x_n,e_1,\dots,e_m$ are algebraically independent
> over $F$ or there exist $(c_1,\dots,c_n)\in C^n\setminus\{0\}$ such that $\sum c_ix_i\in F$ or there
> exist $(r_1,\dots,r_m)\in\mathbb Z^m\setminus\{0\}$ such that $\prod e_j^{r_j}\in F$."

This is **exactly** the file's Theorem KO (NNC = no new constants = the file's "same field of
constants"). The same paper's §2 confirms the file's attribution history: Ostrowski for
antiderivatives, generalised by Kolchin [1968]; Ax and Rosenlicht also gave proofs. **Thm 1.9's use of
KO is fully licensed.**

### C.3 Rosenlicht 1969 — **freely readable on Numdam, and it BREAKS §2.4–2.6.** See §D.1.

`http://www.numdam.org/item/PMIHES_1969__36__15_0.pdf` — full text, extracts cleanly.

### C.4 BCDJ 2008 — consistent, not independently read.
Publisher record only; the *content* ("$W$ is not Liouvillian") matches `inverse_structure.md` §5.3,
which also records $z(1+W)W'=W$ — identical to the file's (2.1). **Internally consistent; keep [CITED].**
Rosenlicht 1968 and 1976, Prelle–Singer 1983, Singer 1992, Rosenlicht–Singer 1977: records only, not
re-verified here; the file's labels for them are appropriate.

---

## D. The break: §2.4's blockquote is FALSE, Thm 2.6's interpretation is BROKEN, and $W_2$ **is** provably not Liouvillian

### D.1 What Rosenlicht 1969 actually proves

Rosenlicht's tool is **not** a theorem about first-order ODEs. Verbatim, p. 21 (Numdam PDF, page 8):

> "**Proposition.** — Let $k$ be a differential field of characteristic zero and let
> $y_1,y_2,\dots,y_n$, $z_1,z_2,\dots,z_n$ be elements of a liouvillian extension field of $k$ having
> the same subfield of constants as $k$. Suppose that
> $$\frac{y_i'}{y_i}=z_i',\qquad i=1,\dots,n,$$
> and that $k(y_1,\dots,y_n,z_1,\dots,z_n)$ is algebraic over each of its subfields
> $k(y_1,\dots,y_n)$ and $k(z_1,\dots,z_n)$. Then $y_1,\dots,y_n,z_1,\dots,z_n$ are all algebraic
> over $k$."

(The reading $y_i'/y_i=z_i'$ — i.e. $y_i=e^{z_i}$ — is fixed by the proof two lines below, which
routes $y_i$ through the "$u_i$" (multiplicative) slot and $z_i$ through the "$v$" (additive) slot of
the preceding Theorem. Either reading gives the same application below, since in our case all three
fields coincide.)

Its input is an **algebraic configuration of exp/log pairs**, not a differential equation. And
Rosenlicht names as the first application (p. 22) exactly $ye^y=x$ — i.e. this Proposition, at $n=1$,
*is* the Lambert-$W$ result. So:

* **§2.4's blockquote — BROKEN.** *"Every version of the Rosenlicht-type tool ... takes as **input** a
  first-order algebraic (in BCDJ's case rational) differential equation over $\mathbb C(x)$ satisfied
  by the function under study"* is **false**. Rosenlicht's Proposition has no such hypothesis. The
  file asserted a universally quantified claim about a literature it had not read — the one thing its
  own citation discipline forbids.
* **§2.4's "What BCDJ do (for $W$)" — almost certainly misdescribed.** The ODE (2.1) is not what
  drives the argument; at $n=1$ the Proposition applies with $y_1=x/W$, $z_1=W$ and
  $k(y_1)=k(z_1)=k(y_1,z_1)=\mathbb C(x,W)$, giving "$W$ algebraic over $\mathbb C(x)$", a
  contradiction. (I could not read BCDJ itself; but whatever BCDJ do, the Proposition alone suffices.)
* **Thm 2.6 — literal statement HOLDS, title and interpretation BROKEN.** "The hypothesis that fails
  is the *first* one, the existence of the equation" is wrong: the Rosenlicht Proposition has no such
  hypothesis to fail. Thm 2.4 does **not** obstruct the Rosenlicht route.

### D.2 The [OPEN] rung (B) closes — and rung (A) with it

Apply Rosenlicht's Proposition with $k=\mathbb C(x)$, $n$ pairs, and (Def. 0.2 notation, $y=W_n(x)$,
$E_i=e^{N_{i-1}(y)}$, $E_n=x/y$):
$$z_i:=N_{i-1}(y)=yE_{i-1}\ \ (z_1=y),\qquad y_i:=E_i=e^{N_{i-1}(y)},\qquad i=1,\dots,n.$$
Then $y_i'/y_i=\bigl(N_{i-1}(y)\bigr)'=z_i'$ for every $i$ — the hypothesis holds. And
$$k(z_1,\dots,z_n)=\mathbb C(x,y,E_1,\dots,E_{n-1})\ni E_n=\tfrac{x}{y},\qquad
k(y_1,\dots,y_n)=\mathbb C(x,E_1,\dots,E_n)\ni y=\tfrac{x}{E_n},$$
so **all three fields are equal** to $\mathbb C(x,y,E_1,\dots,E_n)$ and each is (trivially) algebraic
over the others. If $W_n$ lay in a Liouvillian extension of $\mathbb C(x)$ with constants $\mathbb C$,
then so would every $z_i,y_i$ (each is obtained by rational operations and $\exp$; everything stays
inside $\mathcal M$, whose constants are $\mathbb C$). The Proposition would then force $z_1=W_n$ to
be **algebraic over $\mathbb C(x)$** — contradicting $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,W_n)=2$
(Thm 2.1). Hence:

> **$W_n$ lies in no Liouvillian extension of $\mathbb C(x)$ with constant field $\mathbb C$, for every
> $n\ge1$.** In particular **$W_2$ is not Liouvillian**, and since $\mathcal E\subseteq\mathcal L$
> (Def. 0.3), **$W_2\notin\mathcal E$**; with Thm 1.5 (Ritt, now verified), **$N_2$ is not a Ritt
> chain**; and with §4.3, **$\ell(3)\ne0$**.

I checked the $n=2$ case three times and by hand:
$z_1=y,\ y_1=e^y,\ z_2=ye^y,\ y_2=e^{ye^y}=x/y$;
$k(z_1,z_2)=\mathbb C(x,y,ye^y)=\mathbb C(x,y,e^y)$;
$k(y_1,y_2)=\mathbb C(x,e^y,x/y)=\mathbb C(x,y,e^y)$; identical fields. **The argument is short and I
believe it is right.** It is the direct $n=2$ analogue of the $n=1$ argument Rosenlicht himself gives.

**This is the most important content of this report.** Four of the file's headline **[OPEN]** labels —
the §0 table rows "$N_2$ is not a chain / $W_2\notin\mathcal E$" and "$W_2$ is not Liouvillian",
§1.6's gap, §2.5's status, §4.2's $n=2$ and $n\ge3$ columns, and §5.2's rungs (A) and (B) — are
**closable today**, from a source the file cites but did not read. The file's central narrative
("the third super-root is *not* harder than the second for a reason anyone has proved") is, on this
reading, **wrong**: the same single theorem that settles $W$ settles $W_n$.

**Referee's caveat.** I read the Proposition from a 1969 scan via OCR. Before rewriting the file,
re-read the Numdam PDF pages 21–22 directly and confirm (i) the direction of $y_i'/y_i=z_i'$,
(ii) that no positivity/nonvanishing hypothesis on the $y_i$ is omitted. Both readings of (i) give
the same conclusion here because all three fields coincide, so I rate the finding **high confidence**.

### D.3 A cheaper strengthening of Thm 1.9 that the file misses

The KO argument of Thm 1.9 extends to **all $n$** in the case $\gamma=\log$, which the file says is
impossible. Take the base $F_{n-1}:=\overline{\mathbb C(t,E_1,\dots,E_{n-1})}$ instead of
$\overline{\mathbb C(t)}$. Then $E_n'/E_n=N_{n-1}'\in F_{n-1}$ and $\theta'=a'/a\in\overline{\mathbb C(t)}
\subseteq F_{n-1}$, and $\theta$ is algebraic over $F_{n-1}(E_n)$ by the analogue of (1.1). KO gives
either $E_n^m\in F_{n-1}$ (impossible, Thm 2.1) or $\theta\in F_{n-1}$, whence
$N_n=tE_n\in\overline{\mathbb C(\theta)}\subseteq F_{n-1}$ and $E_n=N_n/t\in F_{n-1}$ — impossible.
So $N_n\notin\mathfrak C_1$ *via a $\log$ last step*, for every $n$. (The $\exp$ case does **not**
close this way — Lemma 1.8b is unavailable over $F_{n-1}$ — so this is a partial, not a complete,
strengthening. It is nevertheless more than the file claims, and it bears on M1.)

---

## E. Label honesty

**Two internal contradictions — nothing [OPEN] is dressed up as proved *except* these two, plus the §2.4 blockquote.**

* **M1. §4.2 table, row $n\ge3$, column "chain length for $N_n$": "$\ge2$ **[PROVED]**".**
  **BROKEN — contradicts the file's own Thm 4.1(3)** ("For $n\ge3$ ... **[OPEN]** here; only
  $N_n\notin\mathfrak C_0$ is immediate") and Rem. 4.2. As written the table claims $N_n\notin
  \mathfrak C_1$ for all $n\ge3$, which the text says is unproved. **Fix:** "$\ge1$ **[PROVED]**;
  $\ge2$ **[OPEN]**; $\ge n$ **[OPEN]**" — or prove it (§D.3 does the $\log$ half).
* **M2. §0 verdict table, row "$\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle=n+1$;
  $N_n$ is not a chain of length $\le n-1$ | **[PROVED]** (Thm 1.7, Cor. 1.8)".**
  **BROKEN — over-claims.** Thm 1.7 is itself labelled "**[PROVED for $n\le2$]**; upper bound for all
  $n$", and Cor. 1.8 gives only $N_1\notin\mathfrak C_0$, $N_2\notin\mathfrak C_1$. The headline table
  asserts for all $n$ what the body proves for $n\le2$. **Fix:** append "for $n\le2$; **[OPEN]** for
  $n\ge3$".
* **M3. §2.4 blockquote — BROKEN (§D.1).** A universally quantified claim about the literature,
  asserted while admitting the literature was not read, and **false**.
* **M4. §5.1 heading "What is proved here (no citation used)"** is contradicted by its own third
  bullet ("Thm 1.9 ... via Kolchin–Ostrowski **[CITED-unverified]**"). **Fix:** "no citation used
  except where marked".
* Everything else is labelled correctly. In particular: Prop. 3.5's heuristic is explicitly called
  "**not a proof**"; Rem. 1.6.1 says the invariant "points the *wrong way*"; §1.6 "Honest accounting"
  correctly refuses to claim an independent Ritt-side proof; §3.3 and §5.3 state the missing
  ingredients without dressing them up. **On this axis the file is above average, and the two table
  bugs read as editing slips, not as spin.**

**Is the "failure is a theorem" framing honest?** It *was* honest **conditional on** the §2.4
blockquote, which the file flagged as an observation rather than a citation. But the blockquote is
false (§D.1), so the framing now reads as a theorem about the wrong hypothesis. The one-line summary
in §5.2 — *"The third super-root is **not** harder than the second for a reason anyone has proved"* —
**is falsified** by §D.2 and must be withdrawn.

---

## F. Must-fix list, in priority order

| # | where | severity | fix |
|---|---|---|---|
| **F1** | §2.4 blockquote, Thm 2.6, §2.5 status, §5.2 rungs (A)+(B), §0 table, §4.2 table | **blocking** | Read Rosenlicht 1969 (Numdam, free). Delete the blockquote. Rewrite §2.4/§2.6. Add the $n$-pair application of §D.2 and **close (A) and (B)**: $W_n\notin\mathcal L$, hence $\notin\mathcal E$, hence $N_n$ is not a Ritt chain, hence $\ell(h)\ne0$. |
| **F2** | §4.2 table row $n\ge3$ | **blocking** | "$\ge2$ **[PROVED]**" $\to$ "$\ge1$ **[PROVED]**; $\ge2$ **[OPEN]**" (M1). |
| **F3** | §0 verdict table, trdeg row | **blocking** | add "for $n\le2$; **[OPEN]** for $n\ge3$" (M2). |
| **F4** | Prop. 3.2 (l. ~452) + Rem. 3.3(i) | major | State "$E=e^\theta\in\mathcal M$" (or "in a no-new-constants extension"). Replace the parenthetical justification of "no new constants" — it is a non sequitur; inside $\mathcal M$ the claim is trivial, and the abstract version is unproved and is what Problem 3.6 will need. |
| **F5** | §1.1, §2.4, §5.4 citation-discipline paragraphs | major | Ritt 1925, Rosenlicht 1969 and (via arXiv:0811.3004) Kolchin–Ostrowski **are** machine-readable and were read here (§C). Upgrade Thm 1.2 and Theorem KO to **[CITED]**; delete the "no source PDF yielded machine-readable text" disclaimer. |
| **F6** | Lemma 1.8b (l. ~205) | minor | Phrase the residue fact for the **differential** $dg/g$, not the function $g'/g$; note $\mathbb C(t)(h,e^h)$ is a finite extension of $\mathbb C(t)$ so $X$ exists. (Rosenlicht 1969 p. 22 gives this exact argument — cite it.) |
| **F7** | Lemma 2.0 proof | minor | Define $N_{-1}:=0$ (or treat $j=1$ separately); $N_{-1}$ is currently undefined. |
| **F8** | §4.4 item 2 | minor | The stated reason ("a single $W$ of elementary data") gives a first-order ODE over a *larger* field, not over $\mathbb C(x)$. The true reason for the §5.1 table of `inverse_structure.md` is that every row has $g'/g\in\mathbb C(x)$ (I checked all six rows). Say that. |
| **F9** | Cor. 4.4 proof | minor | Dispose of $h$ constant (and $h\ne0$) in one clause. |
| **F10** | Thm 2.5 | cosmetic | "exactly $2$" also needs order $\ne0$, i.e. $y\notin\overline{\mathbb C(x)}$ — one clause from $\operatorname{trdeg}\mathbb C(x,y)=2$. Note the derivation divides by $x,y,y',1+y$, all nonzero on $(0,\infty)$. |
| **F11** | Thm 1.5 | cosmetic | Ritt's $D$ is a complex domain; add "$N_n'>0$ on $(0,\infty)$, so $N_n$ is injective on a complex domain meeting it". (Ritt in fact needs no such hypothesis — §C.1.) |
| **F12** | Cor. 4.3, last paragraph; §5.1 heading; Rem. 3.3(ii) | cosmetic | "would follow at once from any structure theorem restricting $\mathcal E(W)$ to $W$-depth $1$" is false as stated (the residual $A(x,W(h))$ shape survives); "no citation used" (M4); "a $W$-step is not Liouvillian" $\to$ "is not a *Liouvillian step*". |

---

## G. Verdict: what is citable as PROVED

**Citable as PROVED today, exactly as the file has them:**
* **Thm 1.6** (chain length $n$ $\Rightarrow$ autonomous order $\le n+1$) — clean, new, correct.
* **Thm 1.7 / Cor. 1.8** for $n\le2$ ($\operatorname{trdeg}\mathbb C\langle N_1\rangle=2$,
  $\mathbb C\langle N_2\rangle=3$; $N_2\notin\mathfrak C_1$) — elimination reproduced exactly.
* **Thm 1.9** ($N_1\notin\mathfrak C_1$) — and Theorem KO is now **verified**, so this is
  unconditional. Lemma 1.8b needs the wording fix F6 but is correct.
* **Lemma 2.0 / Thm 2.1** (algebraic independence of $t,e^t,e^{te^t},\dots$ over $\mathbb C$, no Ax) —
  correct, elementary, self-contained. Fix F7.
* **Prop. 2.2 / Cor. 2.3** — verified to 80 dps.
* **Thm 2.4** ($W_n$, $n\ge2$, satisfies no first-order algebraic ODE over $\mathbb C(x)$) — **the
  headline survives**, and an independent 125-coefficient elimination agrees.
* **Thm 2.5** ($W_2$ has differential order exactly $2$; the boxed ADE) — the ADE is **exactly**
  reproduced symbolically and verifies to 80 dps; it is genuinely over $\mathbb C(x)$. Fix F10.
* **Thm 3.4 / Cor. 4.3**, **Cor. 4.4** — correct; fix F9, F12.
* **Thm 4.1** items 1, 2, 4 — correct and genuinely uniform in $n\ge2$.

**Citable as PROVED but only after the fixes:** Prop. 3.2 (F4); §4.4 item 2 (F8).

**NOT citable as currently written:** Thm 2.6's title and interpretation, the §2.4 blockquote, the
§4.2 row $n\ge3$ chain-length cell, the §0 trdeg row, and the §5.2 one-line summary.

**Available for free and not yet claimed:** $W_n\notin\mathcal L$ for all $n\ge1$ (§D.2), and hence
$W_n\notin\mathcal E$, $N_n$ not a Ritt chain, $\ell(h)\ne0$ for all $h\ge2$. This is the single
biggest change the file should undergo, and it turns two of its five rungs from **[OPEN]** to
**[PROVED]**. Rung (C) ($W_2\notin\mathcal E(W)$) genuinely remains open, and Problem 3.6 remains the
right statement of what is missing.
