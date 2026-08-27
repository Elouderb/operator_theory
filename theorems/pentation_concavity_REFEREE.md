# Referee report — `theorems/pentation_concavity.md`

**Card:** 87e2dad6 **Referee:** referee-pentconcave **Date:** 2026-08-27
**Target:** `theorems/pentation_concavity.md` (421 lines, §§1–9), with
`tests/test_pentation_concavity.py` (5 groups).
**Context read:** `theorems/tetration_derivatives.md` Part C (Lem. C.0–Thm. C.7, Rem. C.4a,
Rem. C.5a, §C.6), `theorems/third_strip_order.md` §§2–3, `theorems/DEFINITIONS.md` §§2, 7.

## Verdict in one paragraph

**The headline stands.** The card's target — "$\partial_y^2T^{(4)}_q(a,y)<0$ on all of $\mathbb R$" — is
**false**, and the file's refutation is correct, elementary and airtight: Thm. 2.1's soft argument is valid as
stated, its hypotheses are all supplied by results already proved in Part C (domain $\mathbb R$: Prop. C.4(3);
strictly increasing: Prop. C.5; range bounded below by $p_0$: Prop. C.4(3) with $p_0\in\mathfrak D_a$ by
Thm. C.2). The sigmoid picture (Thm. 4.4) is correct, the closed-form counterexample of §5 is correct and I
re-verified it symbolically, and the test suite reruns to the reported output. I found **no error that
threatens any headline claim**. I did find **one real gap in a proof** (Thm. 4.1's *strictness*), **one
misattributed hypothesis** (Thm. 4.4 vs. §5), **several numerical claims in §6 that the committed test does
not actually compute** (I recomputed them independently — all correct), and a handful of labelling and
wording defects. Details and a ranked fix list below.

---
## 1. §§1–2 — the setting and the soft obstruction

**All of §1 checks out.** I re-derived every displayed identity independently:

* (1.1) $T'=V(T)$, $T''=\ln^2\!\lambda\,(\eta\eta')(T)$ — correct (differentiate $\psi(T)=\lambda^y\psi(1)$
  twice; agrees with Prop. C.5 and with `third_strip_order.md` (2.1)–(2.2)).
* (1.2) $\eta'(g(x))=\eta'(x)+g''(x)\eta(x)/g'(x)$ — correct, and consistent with Rem. C.5a's telescoped
  form $\eta_5'=1-\sum_n\delta_n$ (the same identity summed forward against $\eta'(p_1)=1$). The sign
  discussion ($g''<0$, $\eta<0$, $g'>0\Rightarrow$ the correction is $>0$, so $\eta'$ increases forward and
  $\eta'<1$ throughout) is correct.
* (1.3)/(1.4) — correct, including the strictness: from $T''(y)=g''(T(y{-}1))T'(y{-}1)^2+g'(T(y{-}1))T''(y{-}1)$,
  $T''(y)\ge0$ forces $T''(y-1)>0$ because $-g''T'^2>0$. The "mirror of Lem. 3.3" reading is right.

**Theorem 2.1 — correct as stated and correctly used.** The proof is the tangent-line bound
$S(y)\le S(y_0)+S'(y_0)(y-y_0)$ for concave differentiable $S$; letting $y\to-\infty$ with $S'(y_0)>0$ gives
$S\to-\infty$. Valid. Three remarks:

1. *The file states the weaker true fact.* It concludes "a concave function bounded below on $\mathbb R$ has
   $S'\le0$, i.e. is non-increasing". The sharp classical statement is **constant** (run the same tangent
   bound at a point with $S'(y_0)<0$ and let $y\to+\infty$). Not an error — the weak form is what the
   theorem needs — but the sharp form costs one clause and is what the reader expects. **[cosmetic]**
2. *Hypotheses are genuinely discharged, not assumed.* I checked each against Part C:
   * domain $=\mathbb R$: Prop. C.4(3), **proved** there from $\{\lambda_5^y\psi_5(1)\}=(-\infty,0)\subset\psi_5(J_5)$;
   * strictly increasing: Prop. C.4(3)/Prop. C.5;
   * range bounded below: Prop. C.4(3) gives range $=(p_0,p_1)$ exactly (not merely "bounded"), and
   * $p_0$ **is** an interior point of $\mathfrak D_a=(h_{\min}-1,\infty)$: Thm. C.2 places
     $p_0\in(h_{\min}-1,h_{\min})$ for **every** $q\in(0,1]$, $1<a<a_+(q)$, with $g_a'(p_0)>1$ proved from
     strict concavity of $g_a-\mathrm{id}$. So "$p_0$ repelling and inside the domain" is proved, not assumed.
   * $T(y)\downarrow p_0$ as $y\to-\infty$ is **proved** (Prop. C.4(3), via $\psi_5(J_5)=(-\infty,\lambda_5^{-1}\psi_5(L))$
     in Prop. C.3), not assumed. Thm. 2.1 does not even need it; Lem. 3.0 and Prop. 3.2 do, and they cite it correctly.
3. *Rem. 2.3 overreaches twice.* (a) "for any base in **regime (A)**" — regime (A) is $e_q<a<a_+(q)$
   (`DEFINITIONS.md` §7), but Part C and this file assume $1<a<a_+(q)$; for $e_q<a<1$ Rem. C.8a records
   $\lambda_5<0$ and the whole construction is out of scope, so nothing is proved there. Should read
   "$1<a<a_+(q)$". (b) "Every rank $\ge4$ regular strip … has these three properties" is an extrapolation:
   no rank-$5$ construction exists in the repository (Rem. C.7a only *proposes* one). Say "rank $4$, and any
   higher rank built the same way, *if* the construction closes". **[minor]**

---
## 2. §3 — the two ends and the inflection

**Lemma 3.0 (generator vanishes at $p_0$) — correct.** The backward-Julia estimate is right:
$V\circ g=g'V$ gives $V(g^{\circ-n}(u))=V(u)/(g^{\circ n})'(g^{\circ-n}(u))$, the fundamental-domain
decomposition $(p_0,x_\*]=\bigsqcup_{n\ge1}g^{\circ-n}([x_\*,g(x_\*)))$ is legitimate ($g>\mathrm{id}$ on
$(p_0,p_1)$, $g^{\circ-n}(x_\*)\downarrow p_0$, both from Thm. C.2), and $g'\ge\nu>1$ on $(p_0,p_0+\delta]$
follows from $g'(p_0)=\mu>1$ and continuity. One slip:

> *"the remaining $n-N$ factors are each $\ge\nu$, while the first $N$ factors are $\ge c>0$ … Hence
> $(g^{\circ n})'(x)\ge c\,\nu^{\,n-N}$."*

If each of the first $N$ factors is $\ge c$ their **product** is $\ge c^N$, not $\ge c$. Since $N$ is fixed
(uniform over the compact $F$), the conclusion is unaffected: write $c_0:=\min(1,c)^N>0$ and
$(g^{\circ n})'\ge c_0\nu^{\,n-N}\to\infty$. **[cosmetic, fix in place]**

**Proposition 3.1 (concave half-line) — correct, and the derivation of "$T''<0$ on a half-line" from
$\eta'(p_1)=1$ is legitimate.** $\eta'=1-\psi\psi''/\psi'^2$ with $\psi(p_1)=0$, $\psi'(p_1)=1$ and
$\psi''(p_1)$ finite gives $\eta'(p_1)=1$; $\eta'$ is continuous at $p_1$ **because $\psi_5$ is real-analytic
there** (Prop. C.3), so $\eta'>0$ on a left neighbourhood and, since $T(y)\uparrow p_1$, $T''<0$ for $y>B$ by
(1.1) (using $\eta<0$). The rest is right and I checked each step: $\{T''\ge0\}$ is closed (continuity),
non-empty (Thm. 2.1) and bounded above (by $B$), so $y^\*=\sup$ is **attained**, giving $T''(y^\*)\ge0$;
$T''<0$ on $(y^\*,\infty)$ by definition of the sup, and right-continuity gives $T''(y^\*)\le0$; hence
$T''(y^\*)=0$. And $T''(y^\*)=0\ge0$ feeds (1.4) to give $T''(y^\*-n)>0$ for every $n\ge1$ by induction.
**No gap.** This is the exact rank-4 mirror of `third_strip_order.md` Prop. 3.2(2), as claimed.

**Proposition 3.2 ($\eta'<0$ arbitrarily close to $p_0$) — correct.** The MVT is applied to $\eta$ on
$[p_0,x]$, which is legitimate exactly because Lem. 3.0 supplies the continuous extension $\eta(p_0)=0$;
$\eta<0$ on $(p_0,p_1)$ then forces $\eta'(\xi)=\eta(x)/(x-p_0)<0$. The translation to "$T''>0$ at
arbitrarily negative heights" uses $T(\mathbb R)=(p_0,p_1)$ **onto**, which Prop. C.4(3) supplies. Note the
sign of $\eta_5$ on $(p_0,p_1)$ is used in three places (1.1), (1.2), 3.2 and is correct throughout:
$\psi_5<0$, $\psi_5'>0$ (Prop. C.3) $\Rightarrow\eta_5<0$, matching `DEFINITIONS.md` §7.3's convention
$\eta<0$ on $J\cap(0,L)$ one rank down.

**Corollary 3.3 — correct, but §7 over-uses it.** $T'>0$ continuous with $T'\to0$ at both ends attains an
interior global maximum, where $T''=0$: an inflection exists. **However**, that maximiser need not be
$y^\*$: all we know is that it lies in $(-\infty,y^\*]$ and, absent uniqueness (Q. 7.1), $T'$ could have a
larger local maximum at an earlier inflection. Q. 7.2 asserts "*In general $T(y^\*)=\arg\max V^{(5)}$
(Cor. 3.3)*" — that identification is **conditional on Q. 7.1** and must be flagged as such.
**[minor logical slip]**

---
## 3. §4 — the general lemmas

### 3.1 Theorem 4.1 (Koenigs function of an increasing concave map is concave)

**Weak concavity: correct.** Each $g^{\circ n}$ is increasing concave ($(g\circ h)''=g''(h)h'^2+g'(h)h''\le0$
when $g'',h''\le0<g',h'$ — verified); $\lambda^{-n}>0$ so the **normalisation preserves concavity** (this is
the sign question the brief raises: with $p$ attracting and $x<p$ one has $g^{\circ n}(x)-p<0$ and
$\psi<0$, but multiplying by the *positive* constant $\lambda^{-n}$ leaves concavity and increase intact);
a pointwise limit of concave functions is concave. The extension step
($\psi=\lambda^{-m}\psi\circ g^{\circ m}$ upgrades Koenigs' local convergence to the whole basin) is correct.
The tangent bound $\psi(x)\le x-p$ and the corollary $\eta'\le1$ where $\psi<0$, $\eta'\ge1$ where $\psi>0$
are both correct (I re-derived $\eta'=1-\psi\psi''/\psi'^2$).

**Strictness: THIS IS A REAL GAP — the one substantive proof error in the file.** The statement claims
"*if $g$ is strictly concave and $J\ne\{p\}$, $\psi$ is strictly concave*", and the proof offers only the
limit argument. **A pointwise limit of strictly concave functions need not be strictly concave** (e.g.
$f_n(x)=-x^2/n$ on $[0,1]$ are strictly concave with limit $0$, affine). So the strict clause is *not proved*.

It is, however, **true**, and repairable in two lines from the Schröder equation rather than the limit.
Differentiate $\psi\circ g=\lambda\psi$ twice:
$$\psi''(g(x))\,g'(x)^2+\psi'(g(x))\,g''(x)=\lambda\,\psi''(x).$$
Suppose $\psi''(x)=0$ for some $x\in J$. Then $\psi''(g(x))\,g'(x)^2=-\psi'(g(x))g''(x)>0$ (as $\psi'>0$,
$g''<0$), so $\psi''(g(x))>0$ — contradicting the weak concavity already proved. Hence $\psi''<0$ on all of
$J$: $\psi$ is strictly concave. **Insert this; delete the appeal to the limit for strictness.**

*(Cross-check: `tests/test_pentation_concavity.py` group 2 confirms $\psi_5''<0$ numerically at $5$ heights
on $5$ of the $7$ pairs — but only at points of $(p_0,p_1)$; Thm. 4.1 asserts concavity on all of
$J_5=(p_0,\infty)$, which is untested. Cheap to add one sample at $x>p_1$.)*

**Citation hygiene: good, with one loose end.** The file honestly says it could not verify the
Kuczma–Choczewski–Ger statement and therefore proves the result instead — exactly the right call. But it
then still cites the monograph "as the general reference for regularity of solutions of $\psi\circ g=\lambda\psi$
**[CITED, generic]**". A citation the author could not check should either be verified or dropped; the
Koenigs regularity actually used comes from `third_strip.md` Thm. 2.2 / Prop. C.3 anyway. **[minor]**

### 3.2 Remark 4.2 — correct

$x_0<p\Rightarrow\psi(x_0)<0$; $u(y)=\lambda^y\psi(x_0)$ has $u'=\ln\lambda\cdot u>0$ and
$u''=\ln^2\!\lambda\cdot u<0$, so $u$ is **increasing concave**; $\psi$ increasing concave makes $\psi^{-1}$
increasing **convex**. Convex $\circ$ concave carries no sign. The diagnosis — "this is the structural reason
no three-line proof exists" — is sound, and §5 makes it concrete.

### 3.3 Proposition 4.3 — the equivalence is right; the asymptotics inside it are not [PROVED]

I derived it independently. $\Lambda=\ln(-\psi)$ on $(p_0,p_1)$: $\Lambda\circ g=\ln\lambda+\Lambda$;
$\Lambda'=\psi'/\psi=1/\eta<0$; $\Lambda''=(\psi''\psi-\psi'^2)/\psi^2=-\eta'/\eta^2$, so
$\operatorname{sign}\Lambda''=-\operatorname{sign}\eta'=\operatorname{sign}T''$ by (1.1). **Correct**, and
"$T''<0$ exactly where $-\psi_5$ is log-concave" follows.

**But the two asymptotic sentences sitting inside this [PROVED] proposition are not proved.** "At the
repelling end $-\psi(x)\asymp(x-p_0)^{-\beta}$ with $\beta=\ln(1/\lambda)/\ln\mu$ … a power law, which is
log-**convex**" — the exponent is right (I checked: $-\psi\circ g=\lambda\cdot(-\psi)$ and
$g(x)-p_0\approx\mu(x-p_0)$ force $\mu^{-\beta}=\lambda$), but the true asymptotic is
$-\psi(x)=(x-p_0)^{-\beta}\,\Pi(\ln(x-p_0))$ with $\Pi$ periodic — the file's own Rem. 5.1 and §6 say so —
and **log-convexity of a power law times a periodic factor does not follow**. Indeed the failure of
log-convexity near $p_0$ *is* open question Q. 7.1. What is proved near $p_0$ is Prop. 3.2's weaker
"$\Lambda''>0$ at points arbitrarily close to $p_0$". **Fix:** split Prop. 4.3 into the equivalence
**[PROVED]** and the end behaviour **[NUMERICAL / heuristic]**, and correct summary-table item 8 the same
way. **[moderate — a label error, not a math error]**

### 3.4 Theorem 4.4 (the corrected general lemma) — true, but the hypothesis list needs three repairs

The conclusion is right and it is the honest replacement for the card's target. The proof ("§2 and §3
verbatim") is *almost* right; three things must be fixed for the statement to be self-contained.

1. **"concave" must be "strictly concave" ($g''<0$).** With $g''\le0$ only, (1.4) degrades to
   $T''(y)\le0\Rightarrow T''(y+1)\le0$ and $T''(y)\ge0\Rightarrow T''(y-1)\ge0$; the conclusion
   "$T''>0$ on $\{y^\*-n:n\ge1\}$" is then false as stated (take $g$ affine on a subinterval). Thm. 4.1's own
   strict clause already says "strictly concave"; make Thm. 4.4 match. **[real, easy]**
2. **The step "$T$ is a bijection $\mathbb R\to(p_0,p_1)$" is not in §2–§3 — it is imported from Prop. C.4(3),
   which is specific to the fourth strip.** In the general setting it needs proof, and Thm. 2.1's hypothesis
   "domain $=\mathbb R$" depends on it. It is two lines: for $u\in(p_0,p_1)$, $\psi(g^{\circ-n}(u))=\lambda^{-n}\psi(u)\to-\infty$
   while $g^{\circ-n}(u)\downarrow p_0$ (the hypothesis $g'\ge\nu>1$ near $p_0$ gives the backward orbit's
   convergence), and $\psi$ is increasing, so $\psi((p_0,p_1))=(-\infty,0)$ and
   $y\mapsto\lambda^y\psi(x_0)$ sweeps it exactly once. **Add it. [real, easy]**
3. **Regularity.** "Nothing used $q$, $a$, or analyticity beyond $C^2$" is too quick: Prop. 3.1 needs $\eta'$
   *continuous at $p_1$*, i.e. $\psi\in C^2$ up to $p_1$, which for a merely $C^2$ map $g$ is a Sternberg-type
   smooth-linearization question, not a free consequence of Koenigs' theorem (Koenigs' limit gives $\psi$
   $C^1$ with $\psi'(p)=1$). Since the only application is to the real-analytic $g_a$, the clean fix is to
   hypothesise "$g$ real-analytic near $p_1$ (or $C^2$ with $\psi\in C^2$)". §7 item 3 additionally uses
   real-analyticity of $\eta_5'$. **[minor, hypothesis hygiene]**

**Applied to $g_a$: correct.** Lem. C.1 (strictly increasing, strictly concave, real-analytic on
$\mathfrak D_a$) and Thm. C.2 ($p_0<p_1$, $\mu>1$ hence $g_a'\ge\nu>1$ near $p_0$ by continuity,
$0<\lambda_5<1$, basin $J_5=(p_0,\infty)$) supply every hypothesis. The claim that this **is** the statement
about classical pentation at $q=1$, $1<a<e^{1/e}$, is right.

---
## 4. §5 — the closed-form counterexample: verified symbolically, and it is a legitimate instance

I re-derived §5 from scratch with `sympy` (`.venv/bin/python`, script in the scratchpad):

* `simplify(diff(x0**(2**-y), y, 2) - log(2)**2*log(T)*(1+log(T))*T)` $\;=\;\mathbf 0$ — the boxed formula
  $\partial_y^2x_0^{2^{-y}}=\ln^2\!2\,\ln T\,(1+\ln T)\,T$ is **exact**.
* $\psi=\ln$ solves $\psi(\sqrt x)=\tfrac12\psi(x)$ with $\psi(1)=0,\psi'(1)=1$; $\eta=x\ln x$,
  $\eta'=1+\ln x$; $T(y)=x_0^{2^{-y}}$ — all confirmed.
* Sign pattern: with $u=\ln T<0$, $u(1+u)>0\iff u<-1\iff T<1/e$, so $T''>0$ below $1/e$ and $T''<0$ above —
  **as claimed**. $T(\log_2|\ln x_0|)=e^{-1}$ **exactly** (sympy). $T'/T=-\ln2\cdot u$, so
  $T'=-\ln2\,u\,e^u$ is maximised at $u=-1$: the growth peak really is at the inflection here.
* The four sample values for $x_0=\tfrac12$ ($T''(-3)=+4.73\cdot10^{-2}$, $T''(-1)=+6.43\cdot10^{-2}$,
  $T''(0)=-5.11\cdot10^{-2}$, $T''(2)=-5.79\cdot10^{-2}$) reproduce to the printed digits, as does
  $y^\*=\log_2(\ln2)=-0.5287663729$.

**Is it a valid instance of Thm. 4.4?** Yes. $g=\sqrt{\,\cdot\,}$ is $C^\omega$, strictly increasing and
strictly concave on $(0,1)$, $g>\mathrm{id}$ there, $p_0=0$, $p_1=1$, $\lambda=g'(1)=\tfrac12\in(0,1)$, and
$g'(x)=1/(2\sqrt x)\ge\nu>1$ for $x<1/4$ — the hypothesis "$g'\ge\nu>1$ near $p_0$" holds precisely because
$g'\to\infty$. Note that $p_0$ here is **not** hyperbolic ($\mu=+\infty$), so §5 satisfies Thm. 4.4 but
**not** §1's standing setting; the file says so explicitly ("degenerately", "$\beta\downarrow0$ limit"),
which is the right way to handle it — and it is a point in Thm. 4.4's favour that it does not require
$\mu<\infty$. The degenerate reading $\beta=\ln2/\ln(+\infty)=0$, $\eta'(p_0^+)=-1/\beta=-\infty$ is
consistent with $\eta'(x)=1+\ln x\to-\infty$.

**Remark 5.1** is correct as a heuristic and correctly labelled **[NUMERICAL]**: the solutions of
$W(\mu z)=\mu W(z)$ are $W(z)=zQ(\ln z)$ with $Q$ of period $\ln\mu$ (I checked), and one step of the flow
multiplies $x-p_0$ by $\approx\mu$, so period $\ln\mu$ in $\ln(x-p_0)$ is period $1$ in $y$. A cleaner
justification is available from the file's own (1.2): $\eta'(g(x))-\eta'(x)=g''\eta/g'\to0$ as $x\downarrow p_0$
(Lem. 3.0 gives $\eta\to0$), so $\eta'\circ T$ is asymptotically $1$-periodic — *and strictly increasing along
each integer step*, which is why the two sampled windows ($y\approx-6$ and $y\approx-12$) must agree only
asymptotically, never exactly. Worth adding: it explains the residual drift in §6's wobble table.

---
## 5. §7 — the open points

**Q. 7.1 (uniqueness of the inflection) is correctly left [OPEN]**, and the four supporting items are
correct with two exceptions:

* Item 1 ($\eta'$ strictly increasing along forward orbits $\Rightarrow$ at most one zero per orbit,
  $Z\cap g(Z)=\emptyset$) — correct.
* Item 2 — correct.
* Item 3 — "*on every half-line $[y_1,\infty)$ the inflections are finitely many; **their number is odd***".
  For a real-analytic $T''$ the zeros are isolated, so finiteness is right, but the parity statement holds
  for the number of **sign changes**, not the number of zeros: an even-order zero contributes no sign change.
  Reword. **[cosmetic]**
* Item 4 — correct and useful; I verified $\eta'(T(y))=T''/(\ln\lambda\,T')=(\ln T')'/\ln\lambda$, so
  "$\eta_5'<0$ on $(-\infty,y^\*)$" $\iff$ "$\ln T'$ strictly increasing there" (the inequality flips because
  $\ln\lambda<0$).
* Item 5 — "*Differentiating (1.2) **twice** gives $\eta''(g)g'=\eta''+(g''\eta/g')'$*". That is
  differentiating (1.2) **once**. The identity itself is right. **[typo]**

**Q. 7.2** — see §2 above: the identification $T(y^\*)=\arg\max V^{(5)}$ is conditional on Q. 7.1, not a
corollary of Cor. 3.3.

**Q. 7.3** — the "wobble" answer is well posed and the labelling **[NUMERICAL]** is right. The mechanism is
sound: $\eta_5'\circ T$ is asymptotically $1$-periodic in $y$ and strictly increasing along integer steps
(by (1.2), whose increment $g''\eta/g'>0$ tends to $0$), so the asymptotic wobble is a genuine limit cycle
and $\eta_5'(p_0^+)$ has no limit whenever the cycle is non-constant. §6's control at $y\approx-12$ against
$y\approx-6$ is the right check. Numbers verified below.

---
## 6. §6 and §9 — numerics

**The test suite reruns exactly.** `.venv/bin/python tests/test_pentation_concavity.py` reproduces §9's
transcript verbatim, ending `ALL GROUPS PASS (5 groups, 7 pairs (q,a), mp.dps=40)`. No failures.

**The admissible window: every pair is inside it, including the three near-boundary ones.** I recomputed
$a_+(q)$ two ways — from the closed form in `tests/test_third_strip.py` and by root-finding
$C_q(a)=\alpha_q(a-1)+\ln a=1/e$ (`DEFINITIONS.md` §7.1) — and they agree to $40$ digits:

| $q$ | $a_+(q)$ | tested $a$ | margin $a_+-a$ |
|---|---|---|---|
| $0.5$ | $1.19213425165$ | $1.10$, **$1.19$** | $0.0921$, **$0.00213$** |
| $0.75$ | $1.30500885195$ | $1.20$, **$1.30$** | $0.105$, **$0.00501$** |
| $1$ | $1.44466786101=e^{1/e}$ | $1.20$, $1.30$, **$1.44$** | $0.245$, $0.145$, **$0.00467$** |

So §6's quoted $a_+(0.5)=1.192134$, $a_+(0.75)=1.305009$, $a_+(1)=1.444668$ are right, and **$a=1.19$ at
$q=0.5$ is genuinely below $a_+(0.5)$** — the near-boundary coverage the card asked for is real, not an
overshoot. (Contrast §C.6, which had to *drop* $a\in\{1.2,1.3\}$ at $q=0.5$ for exactly this reason.)

**I recomputed every number in §6 independently for all seven pairs** (scripts in the scratchpad; the
committed test only exercises some of them — see §7 below).

* **Fixed-point / multiplier table: reproduced**, and the three rows shared with §C.6 agree with
  `tetration_derivatives.md` to all printed digits. **Three last-digit errors in $\lambda_5$**:

  | $(q,a)$ | file | recomputed |
  |---|---|---|
  | $(0.5,1.19)$ | $0.1542850$ | $0.154285228\ldots\Rightarrow\mathbf{0.1542852}$ |
  | $(0.75,1.30)$ | $0.2057030$ | $0.205703143\ldots\Rightarrow\mathbf{0.2057031}$ |
  | $(1,1.44)$ | $0.2348710$ | $0.234870543\ldots\Rightarrow\mathbf{0.2348705}$ |

  $\mu$, $p_0$, $p_1$, $\eta_5'(-6)$, $\ln\mu/\ln\lambda_5$, $\eta_5'(3)$ all match exactly. **[trivial]**
* **The $\partial_y^2T^{(4)}$ table ($7\times12=84$ entries): every entry reproduced to the printed
  $4$ decimals.** One sign change per row, always between $y=-2$ and $y=0$, exactly as claimed.
* **The inflection table: reproduced for all seven pairs**, and cross-checked *independently of* (1.1) by
  `mpmath.diff(T4, y, 2)` at $y^\*$, which returns $\le10^{-11}$ on every pair. Positions
  $0.4175$–$0.5566$ of the way up $(p_0,p_1)$ — §6's "$42\%$ to $56\%$" is right.
  *Caveat:* the $y^\*$ digits are quoted past the resolution of the bisection that produced them. Group 4
  runs $25$ bisections on $[-6,3]$, i.e. a final bracket of $\approx2.7\cdot10^{-7}$; with $40$ bisections I
  get $y^\*=-1.57319337$ at $(0.5,1.10)$ against the file's $-1.57319333$, and $-0.96060300$ at $(1,1.20)$
  against the card comment's $-0.96060307$. **Quote $6$ digits, or bisect further.** **[minor]**

### The wobble control (§6, Rem. 5.1, Q. 7.3): amplitudes right, control statement wrong

§6 states that the two sampled windows ($y=-6\ldots-5.2$ and $y=-12\ldots-11.2$) agree "to $6$–$7$ digits",
and offers that as the evidence for $1$-periodicity. I measured
$\max_j\bigl|\eta_5'(T(y_j))-\eta_5'(T(y_j-6))\bigr|$ over the five phases:

| $(q,a)$ | $\mu$ | drift between the two windows | rel. amplitude at $y\approx-6$ | at $y\approx-12$ |
|---|---|---|---|---|
| $(0.5,1.10)$ | $81.6$ | $3.0\cdot10^{-6}$ | $4.50\cdot10^{-2}$ | $4.50\cdot10^{-2}$ |
| $(0.5,1.19)$ | $66.8$ | $9.5\cdot10^{-6}$ | $3.75\cdot10^{-2}$ | $3.75\cdot10^{-2}$ |
| $(0.75,1.20)$ | $8.25$ | $9.4\cdot10^{-4}$ | $8.7\cdot10^{-4}$ | $1.70\cdot10^{-4}$ |
| $(0.75,1.30)$ | $8.27$ | $1.6\cdot10^{-3}$ | $1.6\cdot10^{-3}$ | — |
| $(1,1.20)$ | $5.36$ | $7.9\cdot10^{-4}$ | $6.5\cdot10^{-3}$ | — |
| $(1,1.30)$ | $5.00$ | $1.6\cdot10^{-3}$ | $1.9\cdot10^{-3}$ | — |
| $(1,1.44)$ | $4.81$ | $3.6\cdot10^{-3}$ | $2.4\cdot10^{-3}$ | $2.72\cdot10^{-5}$ |

**"Agree to $6$–$7$ digits" is false for five of the seven pairs** — it holds only for the two $q=0.5$ rows,
where $\mu\approx70$–$80$ kills the transient fast; at small $\mu$ the two windows agree to about **three**
digits, because the $y\approx-6$ window is **not yet asymptotic**. As stated, §6's control does not support
the periodicity claim on most of its own rows.

**But the quoted amplitudes are right.** I pushed the sampling deeper (mp.dps $=50$, windows at
$y_0=-6,-12,-18,-24,-30$):

* $(1,1.44)$: rel. amplitude $2.37\cdot10^{-3}$, $2.717\cdot10^{-5}$, $2.734\cdot10^{-5}$,
  $2.734\cdot10^{-5}$, $2.734\cdot10^{-5}$ — **converged from $y_0=-12$ on**, and the five phase values agree
  across $y_0=-18,-24,-30$ to $9$–$10$ digits.
* $(0.75,1.20)$: $8.69\cdot10^{-4}$, $1.703\cdot10^{-4}$, $1.703\cdot10^{-4}$, $1.703\cdot10^{-4}$,
  $1.703\cdot10^{-4}$ — same picture.

So §6's "$3\cdot10^{-5}$" at $(1,1.44)$ and "$0.02\%$" at $(0.75,1.20)$ are the **correct asymptotic**
amplitudes, and the claimed range "$3\cdot10^{-5}$ to $4.5\%$" **is reproducible**. The wobble is genuinely
non-zero at every tested pair, so **Q. 7.3's negative answer stands, and is in fact better supported than
§6 shows** ($1$-periodicity holds to $9$–$10$ digits once $y\le-12$).

Two presentational defects remain: (i) the "$6$–$7$ digits" control statement must be replaced by the deep
comparison above (or the shallow window dropped); (ii) rows 1–2 of §6's wobble table quote the $y\approx-6$
window and rows 3–4 the $y\approx-12$ window, undeclared — with the added trap that at small $\mu$ the
$y\approx-6$ window is transient-dominated, so a reader who repeats row 3's recipe at $y=-6$ gets
$8.7\cdot10^{-4}$, not the tabulated $1.7\cdot10^{-4}$. **[minor — presentation, not result]**

---
## 7. `tests/test_pentation_concavity.py` — what it actually covers

The suite passes and its assertions are meaningful (not vacuous). But **§6 claims considerably more than the
committed test computes**, and §9's closing line "*5 groups, 7 pairs*" is true only of group 3:

| group | pairs exercised | covers |
|---|---|---|
| t01 sqrt | $x_0\in\{0.5,0.1,0.9\}$ | §5 closed form, sign pattern, $y^\*$ — **good** |
| t02 $\psi_5$ concave | $5$ of $7$ (misses $(0.75,1.30)$, $(1,1.44)$) | Thm. 4.1, but only at $x\in(p_0,p_1)$ |
| t03 $\eta_5'$ scan | **all $7$** | §6 table 1 |
| t04 inflection | **$3$ of $7$** ($(0.5,1.10),(1,1.20),(1,1.30)$) | §6 tables 2–3 |
| t05 propagation | **$2$ of $7$** | (1.3)/(1.4) |

So four of the seven rows of §6's inflection table, and **all** of the $84$-entry $\partial_y^2T^{(4)}$ table
and the entire wobble table, are unbacked by the committed test. I recomputed them (§6 above) — they are
**correct** — but they should be in the test, or §6 should say they were computed off-suite.

Three smaller test remarks:

1. §5 says the closed form was "verified symbolically (`sympy.simplify` of the difference is $0$)", but the
   committed test uses `mpmath` at six points, not `sympy`. I ran the symbolic check myself and it passes;
   either add it to t01 or reword.
2. t02 tests $\psi_5''<0$ only at $T^{(4)}(y)\in(p_0,p_1)$; Thm. 4.1 claims concavity on all of
   $J_5=(p_0,\infty)$. One sample at $x>p_1$ would close that.
3. t04's uniqueness check is a **grid** scan of step $0.5$ on $[-5,1]$; it cannot exclude a close pair of
   extra sign changes. The file is honest about this (Q. 7.1 stays [OPEN]) — keep it that way, and do not
   let the summary table's item 11 drift toward "[NUMERICAL] unique".

---
## 8. Labels, cross-references, and `DEFINITIONS.md`

* **Label collision.** The file's own **Lem. 3.0** (generator vanishes at $p_0$) collides with
  `third_strip_order.md` **Lem. 3.0** (telescoping for $\eta'$), which §1 cites two paragraphs earlier. Its
  **Prop. 3.1/3.2**, **Lem. 3.3**, **Thm. 3.1**, **Thm. 4.1** likewise shadow statements of the same names in
  `third_strip_order.md`. Renumber this file's §3 as 3.1–3.4 (or prefix, e.g. "Lem. P.1"), and keep every
  cross-file citation explicitly qualified.
* **Misattribution in §1.** The Julia/transport identity $\eta\circ g=g'\cdot\eta$ is
  `third_strip_order.md` **Prop. 2.1** (final sentence); its differentiated form (1.2) appears inside the
  proof of Lem. 3.0 there. Cite "Prop. 2.1 + the proof of Lem. 3.0".
* **`DEFINITIONS.md` is consistent with the file, but does not yet know about rank 4.** §7's conventions
  ($\psi(L)=0$, $\psi'(L)=1$, $\eta=\psi/\psi'$, $\eta<0$ on $J\cap(0,L)$, $V=\ln\lambda\cdot\psi/\psi'$,
  $\ell=\ln\lambda<0$) are respected verbatim one rank up, and the file's header pointer is accurate for what
  it points at. But `DEFINITIONS.md` contains **no occurrence** of "pentation", $p_0$, $p_1$, $\psi_5$,
  $\lambda_5$, $J_5$, $T^{(4)}$ or $a[5]y$ — every rank-4 symbol lives only in `tetration_derivatives.md`
  Part C. **Recommend a `DEFINITIONS.md` §7.5 "The fourth strip"** registering
  $g_a,p_0,p_1,\mu,\lambda_5,\psi_5,\eta_5,J_5,V^{(5)},T^{(4)}_q,a[4{+}q]y$, plus a row in the notation table.
* **A genuine notation clash to record there:** `DEFINITIONS.md` §7.3 reserves $p$ for the $1$-periodic
  **defect**, and Thm. C.7(1) uses $p$ in exactly that sense **at rank 4** — in the same file where
  $p_0,p_1$ are the fixed points. Not this file's doing, but it should be flagged when §7.5 is written.
* **Status labels** ([PROVED]/[NUMERICAL]/[CITED]/[OPEN]) are used consistently and honestly throughout,
  with the two exceptions already noted (Prop. 4.3's embedded asymptotics; the "[CITED, generic]"
  Kuczma–Choczewski–Ger pointer the author states he could not verify).
* **Two factual slips in §8's classical paragraph.**
  1. "*what circulates on tetration forums concerns $a>e^{1/e}$, where $g_a$ has no real fixed point at all*"
     — **wrong map**. For $a>e^{1/e}$ it is $f_{q,a}:x\mapsto a^x$ that has no real fixed point (Rem. C.8),
     which is why the *regular* third strip, hence $g_a$ itself, does not exist there. (Kneser tetration
     $a\uparrow\uparrow x$ for $a>e^{1/e}$ does have real fixed points — e.g. one in $(-2,-1)$ at $a=2$ —
     so the sentence is false as written.) Replace with: "…concerns $a>e^{1/e}$, where $x\mapsto a^x$ has no
     real fixed point and the regular height map $g_a$ does not exist (Rem. C.8)".
  2. "*at $q=1$ it sits just above the height $y=-1$*" — true at $a=1.20,1.30$, **false at $a=1.44$**, where
     the file's own table gives $y^\*=-1.00578$ and $T^{(4)}(y^\*)=-0.0068<0$. Say "within $0.05$ of $y=-1$".
  3. Minor: $p_1$ is the **unique** $h>a$ with $a\uparrow\uparrow h=h$ (Thm. C.2), not merely the smallest.

---
## 9. The retraction: is it stated precisely, and exact replacement text

**What `tetration_derivatives.md` actually claimed.** Three places:

1. **Rem. C.5a**, final two sentences: "*whether $T^{(4)}_q(a,\cdot)$ is concave is* **[OPEN]**.
   **[NUMERICAL]:** $\partial_y^2T^{(4)}<0$ at every one of the $25$ sample points of §C.6 (5 pairs $\times$
   5 heights), i.e. pentation looks strictly concave, exactly as tetration is; group 7 of the tests."
2. **§C.6**, the caption of the $T^{(4)}$ table: "*(all rows strictly increasing in $y$, all $<p_1$, all with
   $\partial_y^2T^{(4)}<0$)*", over $y\in\{0.5,1,1.5,2,3\}$ — I confirmed the sample grid.
3. **Summary table, item 15**: "*sign of $\partial_y^2T^{(4)}$ (concavity of pentation) | Rem. C.5a |
   **[OPEN]**; **[NUMERICAL]** $<0$ at 25 sample points*".

**What survives:** all $25$ numbers (they lie in $y\in[0.5,3]$, and $y^\*<-0.96$ on every pair, so they are
inside the now-**proved** concave half-line), the telescoping bound $\eta_5'<1$, and the diagnosis that the
rank-3 sign machinery flips. **What must go:** the extrapolation to $\mathbb R$, and the phrase "exactly as
tetration is" — tetration *is* concave on its entire domain (`third_strip_order.md` Thm. 3.1), pentation is
not, and that contrast is the point of the whole file. `pentation_concavity.md` §8 states the correction
accurately but slightly under-specifies it (it does not name §C.6's caption or item 15). Proposed text for
the lead to paste:

> **In Rem. C.5a**, replace the last two sentences by:
> *So $\partial_y^2T^{(4)}=\ln^2\!\lambda_5(\eta_5\eta_5')(T^{(4)})$ has the sign of $-\eta_5'$.*
> ***Resolved (2026-08-27), negatively*** *— `theorems/pentation_concavity.md`, card 87e2dad6.
> $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$: it is a strictly increasing bijection
> $\mathbb R\to(p_0,p_1)$, and no increasing function with range bounded below is concave on all of
> $\mathbb R$ (op. cit. Thm. 2.1). It is an **S-curve**: strictly concave on a half-line $(y^\*,\infty)$
> with $T''(y^\*)=0$ (op. cit. Prop. 3.1), strictly convex at $\{y^\*-n:n\ge1\}$ and at points arbitrarily
> close to $-\infty$ (op. cit. Prop. 3.2), with $\partial_yT^{(4)}\to0$ at both ends and its growth-rate
> peak at an inflection (op. cit. Cor. 3.3) — all* **[PROVED]**. *Uniqueness of the inflection is*
> **[OPEN]** *(op. cit. Q. 7.1). The* **[NUMERICAL]** *observation below stands but does not extrapolate:
> the $25$ sample points of §C.6 all have $y\in[0.5,3]$, whereas $y^\*\in[-1.63,-0.96]$ on every pair
> tested, so the sampled window lies entirely inside the concave half-line. The comparison "exactly as
> tetration is" is withdrawn: tetration is concave on its whole domain
> (`third_strip_order.md` Thm. 3.1), pentation is not.*
>
> **In §C.6**, amend the table caption to:
> *(all rows strictly increasing in $y$, all $<p_1$; $\partial_y^2T^{(4)}<0$ at every tabulated height —
> but only because every tabulated height lies **above** the inflection $y^\*\approx-1$; see
> `pentation_concavity.md` §6 and Rem. C.5a.)*
>
> **In the summary table**, replace item 15 by:
> *| 15 | $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$; strictly concave exactly on a half-line
> $(y^\*,\infty)$, convex arbitrarily far to the left | Rem. C.5a $\to$ `pentation_concavity.md`
> Thm. 2.1, Prop. 3.1–3.2, Thm. 4.4 | **[PROVED]** (uniqueness of $y^\*$: **[OPEN]**, Q. 7.1) |*
>
> **Optionally, in Rem. C.4a**, after "*it has become the repelling fixed point $p_0$*", add:
> *— and that trade is exactly what forbids concavity at rank 4 (`pentation_concavity.md` Thm. 2.1).*

`Thm. C.7 is unaffected` — **I verified this**: C.7 selects on convexity of the Koenigs coordinate
$u_5=\ln|\psi_5(S)|$, never on the sign of $\partial_y^2T^{(4)}$, and its five stated inputs (i)–(v) are
untouched. The file's observation that $u_5=\Lambda\circ T^{(4)}$ is affine while $\Lambda$ itself has an
inflection is correct and is a genuinely illuminating remark.

---
## 10. Verdict

### (a) Errors found, with counterexamples

| # | where | what is wrong | counterexample / evidence | severity |
|---|---|---|---|---|
| E1 | Thm. 4.1, strict clause | strict concavity of $\psi$ is deduced from a limit of strictly concave functions | $f_n(x)=-x^2/n$ on $[0,1]$: strictly concave, limit $\equiv0$ is affine. The **claim is true**; the **proof is not** — repair via $\psi''(g)g'^2=\lambda\psi''-\psi'(g)g''$, §3.1 above | **real, must fix** |
| E2 | Thm. 4.4 | hypothesis says "concave"; the conclusion "$T''>0$ on $\{y^\*-n\}$" needs $g''<0$ | any admissible $g$ that is affine on a subinterval met by the backward orbit of $y^\*$: there $T''(y^\*-1)=T''(y^\*)/g'=0$, not $>0$ | **real, easy** |
| E3 | Thm. 4.4 proof | "§2 and §3 verbatim" silently imports Prop. C.4(3) (that $T:\mathbb R\to(p_0,p_1)$ is onto), which is what puts Thm. 2.1's hypothesis "domain $=\mathbb R$" in place | in the abstract setting it needs the two-line backward-orbit argument of §3.4 above | **gap, easy** |
| E4 | Prop. 4.3, labelled [PROVED] | "$-\psi\asymp(x-p_0)^{-\beta}$, a power law, which is log-**convex**" is asserted inside a proved proposition | the true asymptotic is power law $\times$ a periodic factor (file's own Rem. 5.1/§6); log-convexity **on a neighbourhood** of $p_0$ is exactly Q. 7.1, i.e. open. Only Prop. 3.2's "log-convex at points arbitrarily close to $p_0$" is proved | **label error, moderate** |
| E5 | §6 wobble | "the two windows agree to $6$–$7$ digits" | false at $5$ of $7$ pairs: drifts $7.9\cdot10^{-4}$ to $3.6\cdot10^{-3}$, i.e. $\approx3$ digits (table in §6 above). The *conclusion* survives — at $y_0\le-12$ the phases repeat to $9$–$10$ digits | **minor** |
| E6 | §8 classical paragraph | "$a>e^{1/e}$, where $g_a$ has no real fixed point at all" | wrong map: it is $x\mapsto a^x$ that has none (Rem. C.8). Kneser tetration at $a=2$ **does** have a fixed point: $2\uparrow\uparrow h=h$ for some $h\in(-2,-1)$ | **minor, factual** |
| E7 | Rem. 2.3 | "for any base in **regime (A)**" | regime (A) is $e_q<a<a_+(q)$; for $e_q<a<1$ Rem. C.8a gives $\lambda_5<0$ and no real fourth strip, so nothing is proved there. Should be $1<a<a_+(q)$ | **minor** |
| E8 | Q. 7.2 | "$T(y^\*)=\arg\max V^{(5)}$ (Cor. 3.3)" | Cor. 3.3 gives only that the maximiser is *an* inflection in $(-\infty,y^\*]$; with several inflections it can be an earlier one. Conditional on Q. 7.1 | **minor** |
| E9 | §6 table 1 | $\lambda_5$ last digit at $(0.5,1.19)$, $(0.75,1.30)$, $(1,1.44)$ | recomputed $0.1542852$, $0.2057031$, $0.2348705$ vs. printed $0.1542850$, $0.2057030$, $0.2348710$ | **trivial** |
| E10 | §6 / §9 | $y^\*$ quoted to $8$–$10$ digits from a $25$-step bisection on $[-6,3]$ (bracket $2.7\cdot10^{-7}$) | $40$ steps give $-1.57319337$ vs. printed $-1.57319333$; card comment's $-0.96060307$ vs. $-0.96060300$ | **trivial** |
| E11 | §7 item 5 | "differentiating (1.2) **twice**" | it is differentiated **once**; the identity shown is right | **typo** |
| E12 | §7 item 3 | "the [inflections] number is odd" | odd parity holds for **sign changes**; an even-order zero of the analytic $T''$ contributes none | **typo** |
| E13 | Lem. 3.0 proof | "the first $N$ factors are $\ge c>0$ … hence $(g^{\circ n})'\ge c\nu^{n-N}$" | a product of $N$ factors each $\ge c$ is $\ge c^N$; harmless since $N$ is fixed | **typo** |
| E14 | §6 | "at $q=1$ it sits just above the height $y=-1$" | false at $a=1.44$: the file's own table gives $y^\*=-1.00578$, $T^{(4)}(y^\*)=-0.0068$ | **trivial** |
| E15 | §9 / test | "ALL GROUPS PASS (… 7 pairs)"; §5's "verified symbolically (`sympy`)" | only group 3 uses all $7$ pairs (t04: $3$, t05: $2$, t02: $5$); the committed test uses `mpmath`, not `sympy` | **minor** |

**No error in the list touches the headline.** E1–E3 are repairs to the *general* lemmas of §4, not to §2–§3;
E4–E15 are labels, wording, numerics presentation and coverage.

### (b) Does the sigmoid theorem stand?

**Yes.** Specifically:

* **The card's target is false** — and Thm. 2.1's refutation is unconditional, needing only three facts all
  proved in Part C (domain $\mathbb R$; strictly increasing; range bounded below). I checked each against its
  source. The card can be closed as *resolved negatively*, not as *failed*.
* **$T^{(4)}$ is strictly concave on a half-line $(y^\*,\infty)$ with $T''(y^\*)=0$** — Prop. 3.1, **proved**,
  no gap; it does follow from $\eta_5'(p_1)=1>0$ plus continuity of $\eta_5'$ at $p_1$ (which needs
  real-analyticity of $\psi_5$ there, supplied by Prop. C.3), and the transport identity (1.4) is applied
  correctly, with the right sign of $\eta_5$ ($<0$ on $(p_0,p_1)$) and the right hypothesis near $p_0$
  ($g'\ge\nu>1$, from $\mu>1$ and continuity).
* **$T''>0$ arbitrarily far to the left** — Prop. 3.2, **proved** (MVT on $\eta$ with $\eta(p_0)=0$, which
  Lem. 3.0 earns).
* **Thm. 4.4** is true once E2/E3 are patched; **§5 is a valid, fully verified instance** of it.
* **Q. 7.1 (uniqueness of the inflection) is correctly left open**, and the file resists the temptation to
  claim it.
* **The retraction of Rem. C.5a is correct and, with §9's text above, precisely stateable.** Thm. C.7 and
  everything else in Part C are genuinely unaffected — verified.

### (c) Ranked fix list

1. **[blocking]** Replace Thm. 4.1's strictness argument with the two-line Schröder argument (E1).
2. **[blocking]** Thm. 4.4: hypothesis $g''<0$; insert the surjectivity step $\psi((p_0,p_1))=(-\infty,0)$;
   state the regularity honestly ($g$ real-analytic near $p_1$, or "$C^2$ with $\psi\in C^2$") (E2, E3).
3. **[high]** Split Prop. 4.3 into the **[PROVED]** equivalence and the **[NUMERICAL]** end behaviour; fix
   summary item 8 to match, and say plainly that log-convexity of $-\psi_5$ *near* $p_0$ is Q. 7.1 (E4).
4. **[high]** §6: replace the "$6$–$7$ digits" wobble control with the $y_0=-12/-18/-24$ comparison, and
   declare per row which window is quoted (E5). Add the four missing inflection rows and the $84$-entry
   $T''$ table to the test, or state that they were computed off-suite (E15).
5. **[medium]** Fix E6 (wrong map), E7 (regime (A) $\to1<a<a_+(q)$), E8 (Q. 7.2 conditional on Q. 7.1),
   E14.
6. **[medium]** Extend `tests/test_pentation_concavity.py`: t04 and t05 to all seven pairs; one $x>p_1$
   sample in t02; the `sympy` identity in t01; correct §9's closing line.
7. **[low]** E9 ($\lambda_5$ digits), E10 (quote $y^\*$ to $6$ digits or bisect further), E11, E12, E13.
8. **[low]** Renumber §3 (Lem. 3.0 collides with `third_strip_order.md` Lem. 3.0) and re-attribute (1.2) to
   `third_strip_order.md` Prop. 2.1 + the proof of Lem. 3.0.
9. **[low]** State Thm. 2.1 in its sharp form ("a concave function bounded below on $\mathbb R$ is
   **constant**"), and drop or verify the "[CITED, generic]" Kuczma–Choczewski–Ger pointer.
10. **[separate card]** Add `DEFINITIONS.md` §7.5 registering the rank-4 notation, and record the
    $p$ (periodic defect) vs. $p_0,p_1$ (fixed points) clash.

**Recommendation:** accept the file's result and its retraction of Rem. C.5a; require fixes 1–4 before the
card is marked Complete; 5–10 may follow as cleanup.
