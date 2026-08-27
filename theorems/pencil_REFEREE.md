# Referee report — `theorems/pencil.md` (round 1)

**Referee:** opus-referee-pencil · **Date:** 2026-08-26 · **Card:** 67506f2a
**Target:** `theorems/pencil.md`, 761 lines. **Mandate:** adversarial; try hard to break
Theorem 3.1 ("$\mathcal Z_t=\operatorname{Agr}(A)$ for every $t$, no hypotheses").
**Context read:** `DEFINITIONS.md` §2–§3, `rank_velocity.md` §1–§2 (Thm 1.2, Thm 2.1, Lem 2.5),
`stationary_rigidity.md` §0–§2 + §4 (Thm 1.1, Thm 1.5, Lem 2.0, Thm 2.1, Lem 2.3, Thm 2.4, Rem 2.7,
Thm 4.1/4.4, Lem 4.2), `characterization.md` §1 (Cor 1.2) and §6 (Thm 4, Cor 4.2).
**Numerics:** `scratch/ref_pencil_1..4.py`, mpmath 30–40 dps, `.venv/bin/python`.
**No edits made to `pencil.md`.**

## Verdict up front

**The headline survives.** Theorem 2.5 and Theorems 3.1/3.2 are correct, and the proof is
independently reproducible in six lines. I could not construct any counterexample, and the two
plausible attack surfaces (undefined endpoint operations; the degenerate $t\in\{0,1\}$ identities)
both close cleanly and for a reason, not by luck. **Theorem 3.1 is citable as PROVED**, under the
standing hypotheses listed in §"Standing hypotheses" below — which are *not* literally "no
hypotheses", but are exactly (P1)–(P3) plus the pointwise restriction $(a,b)\in\operatorname{dom}A_t$.

**Three defects were found that must be fixed**, none of them in §1–§3:

1. **§6.2, "the second strip is genuinely new" — BROKEN.** Inversion *does* conjugate $M_t$;
   verified analytically and to 20 dps. Pencil 2's strip 2 is Construction A's strip 2 in the
   half-inversion chart. The section's conclusion survives; its stated reason does not.
2. **Thm 5.3 — the junction hypothesis $A_1=M_0$ must move from a parenthesis into the statement.**
   Without it the boxed biconditional is false, and §6.2 is itself the counterexample.
3. **Rem 7.2 — $(\mathrm{id},\Theta)$ is not a pencil.** `characterization.md` Cor 1.2's $\Theta$
   vanishes identically on $(0,2.5]$, so $\Theta'\not>0$ and (P1) fails.

Plus one numerical misprint ($a^*$), several fine-print gaps in §4, and three label/reference slips.

---

## 1. Core: Theorem 2.5 and Theorem 3.1 — **HOLDS** (with one citation fix at Thm 2.1)

### 1.1 Independent re-derivation (agrees with the file)

With $y=A_t(a,b)$ and $D_i(y)=\Phi_i(a)+\Phi_i(b)-\Phi_i(y)$:

* $(1-t)D_0(y)+tD_1(y)=\Phi_t(a)+\Phi_t(b)-\Phi_t(y)=0$ — this is *only* the defining equation of
  $y$, rewritten. **(2.1) ✓** (line 149).
* $N_t=u(a)+u(b)-u(y)$ with $u=\Phi_1-\Phi_0$ is termwise $D_1(y)-D_0(y)$. **(2.2) ✓** (line 150).
* Eliminating: $N_t=D_1/(1-t)=-D_0/t$ for $t\in(0,1)$; $N_0=D_1$, $N_1=-D_0$. **(2.3) ✓** (lines 151–153).

So $N_t=0\Rightarrow D_0(y)=D_1(y)=0$ at every $t\in[0,1]$, and $D_i(y)=0$ with $y\in X$ says
$\Phi_i(y)=\Phi_i(a)+\Phi_i(b)$, i.e. $(a,b)\in\operatorname{dom}A_i$ **and** $A_i(a,b)=y$ (injectivity
of $\Phi_i$, delivered by (P1)). Hence $A_0(a,b)=y=A_1(a,b)$. Converse is Lemma 1.1. ∎

Strip 2 is genuinely verbatim: $D^{(2)}_i(z)=b\Phi_i(a)-\Phi_i(z)$ gives
$(1-t)D^{(2)}_0+tD^{(2)}_1=b\Phi_t(a)-\Phi_t(z)=0$ and
$D^{(2)}_1-D^{(2)}_0=b\,u(a)-u(z)=N^{(2)}_t$ — matching `rank_velocity.md`/`stationary_rigidity.md`
Thm 4.1's numerator exactly. **Thm 3.2 HOLDS.**

### 1.2 The two attacks the task named, and why they fail

**(a) "What if an endpoint operation is undefined at $(a,b)$?"** This cannot break the theorem, and
the file's claim of "no domain hypothesis" (line 171) is *literally correct* — but the reason
deserves one explicit sentence in the file, because it is the only non-obvious step:

> $D_0(y)=0$ **cannot** hold vacuously. It asserts that the specific point $y\in X$ satisfies
> $\Phi_0(y)=\Phi_0(a)+\Phi_0(b)$, which *by itself* certifies $\Phi_0(a)+\Phi_0(b)\in I_0$, i.e.
> $(a,b)\in\operatorname{dom}A_0$. Membership in $\operatorname{dom}A_0$ is a *conclusion*, never a
> hypothesis.

Adversarial test (`scratch/ref_pencil_4.py`): I built a pencil whose $I_0$ is *bounded* —
$\Phi_0=\arctan(\ln x)$ on $X=(0,\infty)$, $I_0=(-\pi/2,\pi/2)$; $\Phi_1=\ln x$, $I_1=\mathbb R$ —
and took $(a,b)=(30,40)$, for which $\Phi_0(a)+\Phi_0(b)=2.5909>\pi/2$, so **$A_0(a,b)$ is
undefined** while $A_t(a,b)$ exists for every $t\in(0,1]$. Thm 3.1 predicts such a point is never
stationary. Measured $N_t$: $-21.14$ ($t=.05$), $-3.742$ ($t=.3$), $-1.645$ ($t=.7$), $-1.160$
($t=1$). No zero. ✓ Consistent — and by (2.3) it *could not* have been otherwise.

**(b) The endpoints $t=0,1$.** The file is right and the file's own proof already covers them
(line 176–178): at $t=0$, $D_0(y)=0$ holds by construction and $N_0=D_1(y)$, so $N_0=0$ still
delivers $A_1(a,b)=y=A_0(a,b)$; mirror at $t=1$. **$\mathcal Z_0=\mathcal Z_1=\operatorname{Agr}(A)$
✓.** The identity (2.3) degenerating at the ends is a *notational* degeneration only.

**(c) M-strip velocity numerator** — checked against `stationary_rigidity.md` Thm 1.1/Thm 4.1 and
against central differences on a generic pencil ($\Phi_0=\sqrt x$, $\Phi_1=\ln x$), $t\in\{0.15,0.5,0.85\}$,
two base points, both strips: worst relative error $2.6\times10^{-31}$ at 30 dps; (2.1)/(2.2)/(2.3)
residuals $\le1.6\times10^{-30}$. ✓ (`scratch/ref_pencil_3.py`.)

**(d) Contradiction with `stationary_rigidity.md`?** None, and the file says so correctly.
`stationary_rigidity.md` §3's families are $\Phi_t=(1-t)x+t\ln x+\lambda(t)\Theta$ with
$\lambda_A(t)=0.09(1-t)\sin2\pi t$ (line 350 there) — non-affine in $t$, hence **not** pencils, and
$u_t=\ln-\mathrm{id}+\lambda'(t)\Theta$ genuinely moves. `pencil.md` Cor 3.4's parenthetical
(lines 199–203) states exactly this and is **correct**. Note the sharp point the file could make
even more loudly: those families have the *same endpoints* as Construction A, so their
$\operatorname{Agr}(A)$ *is* $\mathcal L_1$ — but $\mathcal Z_t\supsetneq\mathcal L_1$ for them.
Agreement-set $=$ stationary-set is precisely what non-pencils may violate.

### 1.3 The one real gap in §2: Theorem 2.1 is **not** cited "verbatim" — HOLDS WITH FIX

**Line 111–116.** Thm 2.1 says `stationary_rigidity.md` Thm 1.1 "applies verbatim". It does not,
for two reasons, both of which bite on statements the file actually uses:

1. **Codomain.** `stationary_rigidity.md` §0 (line 63) *defines* a generator as a bijection
   $\Phi:X\to\mathbb R$ — "(bijectivity onto all of $\mathbb R$ is used)" — and Thm 1.1's proof leans
   on it ("$\Psi_1(t,\cdot)$ is a strictly increasing bijection $X\to\mathbb R$, so it has exactly
   one zero"). `pencil.md` (P1) deliberately allows $I_i=\Phi_i(X)\subsetneq\mathbb R$. This is not
   hypothetical: **Construction A at $t=0$ has $I_0=(0,\infty)$**, and §4.2/Cor 4.8/§6.1 all compute
   at $t=0$. Pencil 2 has $I_0=(-\infty,0)$.
2. **Parameter range.** Thm 1.1 there concludes "$C^1$ on $(0,1)$" — the *open* interval — while
   `pencil.md` Def 0.2 quantifies $\mathcal Z_t$ over the closed $[0,1]$ "(one-sided at the ends)",
   and Thm 3.1's headline is "for every $t\in[0,1]$".

**Fix (easy, no mathematics changes).** Cite `stationary_rigidity.md` **Rem. 2.7** — which grants
exactly the $J=\Phi(X)$ generalisation — and add two clauses to the proof of Thm 2.1:

> Apply the $C^1$ implicit function theorem to $\Psi_1(t,y)=\Phi_t(y)-\Phi_t(a)-\Phi_t(b)$ at
> $(t_0,y_0)$ with $y_0=A_{t_0}(a,b)$ and $\partial_y\Psi_1=\Phi_{t_0}'(y_0)>0$. This yields
> (i) $\{(t,a,b):(a,b)\in\operatorname{dom}A_t\}$ is relatively open in $[0,1]\times X^2$, so
> $\partial_tA_t$ makes sense (one-sidedly at $t=0,1$), and (ii) the local solution is $A_t(a,b)$
> itself, by uniqueness of the zero of the strictly increasing $\Psi_1(t,\cdot)$ *when a zero exists*.
> Surjectivity onto $\mathbb R$ is used nowhere.

Note the one-sidedness is genuinely necessary: a pencil need **not** extend past $[0,1]$ as a family
of generators (e.g. $\Phi_0=\mathrm{id},\Phi_1=\ln$: $\Phi_t'=(1-t)+t/x$ is negative near $0$ for
$t<0$). **Severity: must-fix (citation correctness), not a mathematical error.**

**Related nit, Lemma 1.1 line 66:** "for **every** $t\in\mathbb R$ for which $\Phi_t$ is defined".
$\Phi_t$ is defined as a *function* for all real $t$; what the conclusion $A_t(a,b)=c$ needs is that
$\Phi_t$ is *injective*. Say "for which $\Phi_t$ is a generator" (the identity
$\Phi_t(c)=\Phi_t(a)+\Phi_t(b)$ itself does hold for all real $t$, and that is worth keeping).

### 1.4 Standing hypotheses under which Thm 3.1 is citable as PROVED

> **(P1)** $X\subseteq(0,\infty)$ open interval; $\Phi_0,\Phi_1\in C^1(X)$ with $\Phi_i'>0$
> (so each is a strictly increasing bijection onto the open interval $I_i=\Phi_i(X)$).
> **(P2)** $\Phi_t=(1-t)\Phi_0+t\Phi_1$, $t\in[0,1]$; $A_t,M_t$ on their natural domains.
> **(P3)** $u=\Phi_1-\Phi_0$; $\partial_t\Phi_t=u$ is $t$-independent.
> **Pointwise:** $\mathcal Z_t$ is a subset of $\operatorname{dom}A_t$ by definition; $\partial_tA_t$
> is a one-sided derivative at $t\in\{0,1\}$.
> Then $\mathcal Z_t=\operatorname{Agr}(A)$ and $\mathcal Z^{(2)}_t=\operatorname{Agr}(M)$ for every
> $t\in[0,1]$, and $A_t,M_t$ are $t$-constant there.

Two observations the file could add and should not lose:

* **$C^2$ is not needed for §1–§3.** (P1) asks for $C^2$; §1–§3 use only $C^1$ (for the IFT) and, if
  one defines $\mathcal Z_t:=\{N_t=0\}$ directly, only continuity + strict monotonicity. $C^2$ is a
  §4 hypothesis (the Wronskian). Worth stating, because it widens Lean feasibility (§8.4) further.
* The scorecard row (line 730) reads "**every $t$, no hypotheses**". That is rhetoric, not a
  statement: (P1)–(P3) *are* hypotheses. Recommend "no hypotheses beyond (P1)–(P3) — no concavity,
  analyticity, end conditions, or domain conditions". The §0 one-sentence summary (line 15) already
  words this correctly.

**Prop. 1.4, Cor. 3.3, Cor. 3.4 — HOLDS.** Cor 3.4's monotonicity argument (continuity of
$t\mapsto\partial_tA_t$ on the compact $[0,1]$, nonvanishing off $\operatorname{Agr}(A)$, hence one
sign) is correct given $(a,b)\in\bigcap_t\operatorname{dom}A_t$, which is assumed. ✓

**Cor. 2.3, Prop. 4.3 — HOLDS.** The restriction of $w_t$ to $I_t$ and of $F_t$ to
$\{s,\sigma,s+\sigma\in I_t\}$ is done correctly here (unlike the Thm 2.1 citation), and
$w_t=w_0\circ(\Phi_0\circ\Phi_t^{-1})$ is right. The $t=0$ reduction for Construction A is
verified below.

---

## 2. §4 — the structure theory. **HOLDS WITH FIXES** (four items of fine print)

### 2.1 Prop. 4.1 (the $t$-independent Wronskian) — **HOLDS**

Re-derived: $\mathcal W_t$ is affine in $\Phi_t$, and
$\mathcal W_1-\mathcal W_0=u'(\Phi_1''-\Phi_0'')-u''(\Phi_1'-\Phi_0')=u'u''-u''u'=0$, so
$\mathcal W_t\equiv\mathcal W_0=\Phi_1'\Phi_0''-\Phi_1''\Phi_0'=-\mathbb W$. ✓
Both worked $\mathbb W$'s recomputed: Construction A $\mathbb W=-x^{-2}<0$ ✓;
pencil 2 $\mathbb W=x^{-2}(-x^{-2})+2x^{-3}\cdot x^{-1}=+x^{-4}>0$ ✓.
Rem. 4.2's antisymmetry $\mathbb W(\Phi_1,\Phi_0)=-\mathbb W(\Phi_0,\Phi_1)$ ✓.
**Nit (line 260):** "$\Phi_1=c\Phi_0+d$ for constants $c\neq0$" — under (P1) ($\Phi_0',\Phi_1'>0$)
the constant is forced $c>0$. Say so.

### 2.2 Thm. 4.4 — **HOLDS WITH FIX** (three items)

* **Missing conventions.** `stationary_rigidity.md` Thm 2.1 explicitly carries
  "$E_+\equiv+\infty$ on $\sigma>0$ if $\kappa_+=-\infty$" and the mirror. `pencil.md` Thm 4.4 (line
  283) defines $\kappa_\pm$ as limits without allowing $\pm\infty$ and drops the conventions. **They
  are needed:** Construction A at $t=1$ has $w_1(s)=s-e^s$, $\kappa_+=-\infty$, and the correct
  answer $\sigma^*=0$ comes out only via the convention. Restate them.
* **Over-claimed generality.** Line 282: "for a general $I_t=(m,M)$ replace $0$ below by the
  relevant finite endpoint and mirror", and the proof then argues on a general $(m,M)$. For
  $\sigma>0$ and **finite $M$**, $\lim_{s\to(M-\sigma)^-}h(s)=w(M-\sigma)+w(\sigma)-w(M^-)$, which is
  *not* $E_+(\sigma)=w(\sigma)-\kappa_+\sigma$. The theorem's own hypothesis
  $I_t\in\{\mathbb R,(0,\infty),(-\infty,0)\}$ makes this vacuous (a $\sigma>0$ requires $M=+\infty$,
  a $\sigma<0$ requires $m=-\infty$), so nothing downstream breaks — but delete or repair the offer.
* **Confusing bracket.** Line 287, "(and $m>-\infty$ requires additionally $\ell_0<0$, which is the
  hypothesis)". $\ell_0<0$ is used in **both** cases: for finite $m$ it *is* $h(m^+)$; for
  $m=-\infty$ it is what forces $E_-(\sigma)<E_-(0)=\ell_0<0$ for $\sigma>0$. Reword.

### 2.3 Thm. 4.6, Lem. 4.7, Cor. 4.8

**Thm. 4.6 — HOLDS.** The reduction to `stationary_rigidity.md` Thm 2.4 with $\mathcal L_1\to L$ and
$\Phi_t(1)\to\sigma_L$ is faithful; the "for one $t$ iff for all $t$" clause is legitimate precisely
because Thm 3.1 makes both sides $t$-independent sets. ✓

**Lem. 4.7 (pencil end identity) — HOLDS.** The Cauchy-MVT step is correct: on
$\operatorname{Agr}(A)$ *both* $\Phi_t$ and $u$ are additive at $(a_n,b_n)$ (this is the pencil's
"two linear conditions" again), and dividing the two increments gives $\omega_t(\xi_n)$. Both
worked checks recomputed independently:
Construction A, $\beta=\infty$: $\omega_q(x)=(1-x)/((1-q)x+q)\to-1/(1-q)=\kappa_+$ and
$u(1)=-1=\kappa_+\Phi_q(1)$ ✓. Pencil 2, $\beta=0^+$: $\omega_t(x)=(x-1)/(tx+1-t)\to-1/(1-t)=\kappa_-$
and $u(1)=1=\kappa_-\Phi_t(1)=(-1/(1-t))\cdot(-(1-t))$ ✓.
*Two clauses to add (both one-liners, no gap in substance):*
(i) the justification of hypothesis (2)'s parenthetical: $\Phi_t(c_n)=\Phi_t(a_n)+\Phi_t(b_n)$ with
$\Phi_t(a_n)\to\Phi_t(a_0)$ finite forces $\Phi_t(c_n)\to\pm\infty$, hence $c_n\to\beta$;
(ii) the "if moreover $w_t$ is strictly concave" clause silently reuses **$\ell_0<0$** (from Thm 4.4)
— it is what makes $E_\pm(0)<0$ and therefore places the unique zero of $E_+$ (resp. $E_-$) on the
correct side of $0$, which is what identifies it with $\sigma^*$ (resp. $\sigma^{**}$). State it.

**Cor. 4.8 — HOLDS.** Recomputed in full: $\Phi_0=\mathrm{id}$, $I_0=(0,\infty)$ so the $\sigma<0$
side is *empty as a set*, not merely killed by (E0) — the argument is sound and is the honest
"(E0) is vacuous". $w_0=\ln x-x$, $w_0''=-x^{-2}<0$, $w_0(0^+)=-\infty<0$, $\kappa_+=-1$,
$E_+(\sigma)=\ln\sigma-(-1)\sigma-\sigma=\ln\sigma$, unique zero $\sigma^*=1$, branch over
$b\in(1,\infty)$, and $(\Phi_0\times\Phi_0)^{-1}$ is the identity, giving $\{a+b=ab\}=\mathcal L_1$ ✓.
This genuinely does replace `stationary_rigidity.md` Cor 2.6's Lambert computation. Excellent.
*Nit:* add "if $E_+$ has a zero at all (else $\sigma^*=+\infty$ and $\operatorname{Agr}(A)=\varnothing$)".
*Cosmetic:* the corollary is titled "the **two-line** proof" but says "**four lines**" at line 407
and in §0; pick one.

### 2.4 §5 — Thm. 5.1, Rem. 5.2, **Thm. 5.3 (must-fix)**, Cor. 5.4

**Thm. 5.1 — HOLDS WITH NIT.** Faithful to `stationary_rigidity.md` Thm 4.4, *except* that it drops
that theorem's explicit "multiplicity caveat is not vacuous" (at the single $s=r^*$ the second root
*coincides with* $b=1$, so the slice is $\{1\}$ even though $E_+(r^*)>0$; for Construction A this is
$a=e$). As written, "present iff $E_+(s)>0$" reads as "a *second, distinct* point exists iff", which
is false at that one $s$. Also: $T(r)$ is defined and then never used in the statement; and $w(0)<0$
should be $\ell_0<0$ for consistency with Thm 4.4 (needed: pencil 2 at $t=0$ has $0\notin I_0$).
Sanity-checked at $t=0$ for Construction A: $\Lambda_0(s,b)=(b-1)\ln s-\ln b$, zero set
$\{b=1\}\cup\{ab=a^b\}$ with the second branch present iff $\ln s>0$ iff $a>1$, matching
$E_+(s)=\ln s>0$ ✓.

**Rem. 5.2 — HOLDS, and is a nice observation.** $\{b=1\}\subseteq\operatorname{Agr}(M)$ always ✓;
and $\{(a,e)\}\subseteq\operatorname{Agr}(A)\iff\Phi_0(e)=\Phi_1(e)=0$ ✓ (from $A_t(a,b)=a\iff\Phi_t(b)=0$).

**Thm. 5.3 — HOLDS WITH FIX; as boxed it is FALSE.** The rank curve $H$ on $[1,3]$ is *defined* by
gluing $H_{1+t}=A_t$ to $H_{2+t}=M_t$, which requires $A_1=M_0$. The file relegates this to a
parenthesis at line 452 ("the junction is consistent iff $A_1=M_0$") and then boxes an unconditional
biconditional whose "⟸" direction ("on that set $a[r]b$ is **constant** in $r$") is exactly what the
junction hypothesis buys. **The file's own §6.2 is the counterexample:** there $A_1(a,b)=ab$ but
$M_0(a,b)=a/b$, and at the both-strips point
$A_t(a^*,b^*)\equiv0.2114502616\ldots\neq0.4360782755\ldots\equiv M_t(a^*,b^*)$ — so a pair in
$\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$ has a rank "curve" that jumps at $r=2$.
§6.2 states this honestly at lines 545–550, so this is a statement-hygiene defect, not a belief
error. **Fix:** add "*Assume the junction is consistent: $A_1=M_0$ on $\operatorname{dom}A_1\cap
\operatorname{dom}M_0$ (true for Construction A, where both equal $ab$).*" to the hypotheses of 5.3,
and keep the surviving unconditional statement — "$(a,b)$ is stationary on **both** strips at every
$t$ iff $(a,b)\in\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$" — as a separate display. The
scorecard row for 5.3 (line 738) needs the same qualifier.

**Cor. 5.4 — HOLDS.** `rank_velocity.md` Lem 2.5 does prove $\mathcal L_1\cap\mathcal
L_2^{\mathrm{full}}=\{(2,2)\}$ against the *full* locus (it explicitly disposes of $\{b=1\}$ and
$\{(1,1)\}$, and $\mathcal L_1\subset(1,\infty)^2$ automatically misses the $b<1$ branch), and it is
flagged "citable as PROVED" by that file's own round-1 referee. Construction A satisfies the junction
hypothesis ($A_1=M_0=ab$) ✓, so Cor 5.4's "$2[r]2=4$ for all $r\in[1,3]$" is safe.

---

## 3. §6 — the worked examples

### 3.1 §6.1 Construction A — **HOLDS** (all recomputed above)

### 3.2 §6.2, pencil $(-1/x,\ \ln x)$ — **one BROKEN claim, everything else HOLDS**

Verified analytically and numerically:
$A_0=ab/(a+b)$, $A_1=ab$, so $\operatorname{Agr}(A)=\{a+b=1\}$ ✓;
$M_0=a/b$, $M_1=a^b$, so $\operatorname{Agr}(M)=\{b=1\}\cup\{a=b^{1/(1-b)}\}$ ✓;
$\mathbb W=+x^{-4}>0$ ✓; the Lambert inverse
$\Phi_t^{-1}(s)=\frac{1-t}{t\,W((1-t)e^{-s/t}/t)}$ — worst residual $3.9\times10^{-31}$ at 30 dps over
$t\in\{0.2,0.5,0.9\}\times s\in\{-3,0.4,2.5\}$ ✓ (`scratch/ref_pencil_3.py`);
the two exact end functions $\widehat E_+(\sigma)=-1/(tx)$ and $\widehat E_-(\sigma)=-\ln x/(1-t)$
— I re-derived both symbolically and they are exactly right ✓ (note both displays need $t\in(0,1)$;
at $t=0$, $\kappa_+=+\infty$ and $I_0=(-\infty,0)$ has no $\sigma>0$ anyway — add the scope word).
$\Phi_t(x)=-\Phi^A_t(1/x)$ with the *same* $t$ ✓ (checked to 0 residual).

**BROKEN (lines 528–532).** > "*The second strip is genuinely new:* $M$'s second slot is a scalar,
> not a carrier point, so inversion does **not** conjugate $M_t$, and $\operatorname{Agr}(M)$ is not
> the image of $\mathcal L_2^{\mathrm{full}}$."

This is false, and the scalar slot is precisely the reason it is false. If $\Phi=-\Psi\circ\iota$
with $\iota(x)=1/x$, then $\Phi^{-1}(s)=1/\Psi^{-1}(-s)$ and
$$M_\Phi(a,b)=\Phi^{-1}\bigl(b\Phi(a)\bigr)=\Phi^{-1}\bigl(-b\Psi(1/a)\bigr)
=\frac1{\Psi^{-1}\bigl(b\,\Psi(1/a)\bigr)}=\frac1{M_\Psi(1/a,\;b)} .$$
$b$ rides through untouched *because* it is a scalar. Numerically at $t=0.42,(a,b)=(1.9,2.6)$:
$M^{B}_t=1.7584369090977753119$ and $1/M^{A}_t(1/a,b)=1.7584369090977753119$ — agreement to all 20
printed digits (`scratch/ref_pencil_4.py`). Correspondingly $\operatorname{Agr}(M)$ here **is** the
image of $\mathcal L_2^{\mathrm{full}}$ under the *half*-inversion $(a,b)\mapsto(1/a,b)$: the file's
own display shows it, since $b^{1/(1-b)}=1/b^{1/(b-1)}$.

**Correct replacement (and it is a better remark than the wrong one):** inversion conjugates *both*
strips, but by **different maps** — strip 1 by the full inversion $(a,b)\mapsto(1/a,1/b)$, strip 2 by
the half inversion $(a,b)\mapsto(1/a,b)$. Because the two conjugating maps differ, the *intersection*
is not the image of $\mathcal L_1\cap\mathcal L_2^{\mathrm{full}}=\{(2,2)\}$ under either one
($(1/2,1/2)$ vs $(1/2,2)$), which is exactly why $(a^*,b^*)\neq(1/2,1/2)$ and why the junction fails.
**Consequence for the file's rhetoric:** pencil 2 is *not* an independent second example — it is
Construction A read in two different inversion charts. Either say so (it is a clean structural
point) or replace §6.2 with a pencil not conjugate to Construction A, e.g. $(\sqrt x,\ln x)$.

**Numerical misprint (line 542).** The uniqueness proof for $a+a^a=1$ is **correct**:
$\varphi(a)=a\ln a-\ln(1-a)$, $\varphi''=1/a+1/(1-a)^2>0$, $\varphi(0^+)=0$, $\varphi'(0^+)=-\infty$,
$\varphi(1^-)=+\infty$, so exactly one zero in $(0,1)$ ✓ (verified: $\varphi(a^*)=-5.7\times10^{-42}$).
But the printed value is truncated, not rounded, and is inconsistent with the printed $b^*$:
$$a^*=0.3036591270299660512450\ldots\ \Rightarrow\ a^*=\mathbf{0.30365912702996605125}\ (20\,\text{dp}),$$
whereas the file prints $\ldots605124$ and $b^*=0.69634087297003394875$; those two do **not** sum to
$1$. `tests/test_pencil.py` group 5 (line 690) prints the *correct* $\ldots605125$, so the prose and
the test log disagree. Fix the prose. ($a^*b^*=0.21145026160136\ldots$ and
$a^*/b^*=0.43607827547850\ldots$ both check out ✓.)

### 3.3 §6.3 sharpness example — **HOLDS**; every number reproduced

$\omega=\pi/\ln2=4.5323601418272$, $\varepsilon=0.9/\omega=0.19857204013739$, $\varepsilon\omega=0.9<1$
so $G'=(1+\varepsilon\omega\cos(\omega\ln x))/x>0$ ✓ and $G$ is a $C^\infty$ generator onto $\mathbb R$
(the sine is bounded) ✓. $\varepsilon\omega^2=4.0791241$ ✓.
$G''(0.3)=-51.2205$, $G''(0.6)=+7.24958$, $G''(3)=+0.299699$, $G''(5)=-0.197397$ — all four match the
file to every printed digit ✓, so $\mathbb W=G''$ changes sign and Thm 4.4 is genuinely unavailable ✓.

Diagonal reduction re-derived: with $v=\ln a$ and $\omega\ln2=\pi$,
$G(2a)=\ln2+v-\varepsilon\sin(\omega v)$, so $2G(a)-G(2a)=v-\ln2+3\varepsilon\sin(\omega v)=\rho(v)$ ✓,
and $\rho(\ln2+h)=h-3\varepsilon\sin(\omega h)$ is odd in $h$ ✓. Zeros: $\theta=3\varepsilon\omega\sin\theta
=2.7\sin\theta$ ✓. **Uniqueness of $\theta^*>0$** (the file asserts it; here is the proof it omits):
$g(\theta)=2.7\sin\theta-\theta$ has $g(0)=0$, $g'=2.7\cos\theta-1$ vanishing once on $(0,\pi)$ at
$\arccos(1/2.7)$, so $g$ rises then falls on $(0,2.7]$ and has exactly one positive zero there; for
$\theta>2.7$, $2.7\sin\theta\le2.7<\theta$. ✓ *Recommend adding these two lines — it is the only
"unique root" claim in §6.3 not backed by an argument.*
$\theta^*=2.193392138216696306210367$ ✓ (file: $\ldots210\ldots$);
$2^{1\mp\theta^*/\pi}=1.232699881906187,\ 3.244909859011745$ ✓.
Slice $b=2$: roots $1.171285273173379,\ 2,\ 3.718672963184923$ ✓ (and a grid sweep over
$a\in(0.01,60)$ finds exactly 3 sign changes). Slice $b=1.2326998819062$: roots
$1.232699881906187,\ 2.126607029228531,\ 4.365036022901353$ ✓. All match the file's digits.

The logical reading is also right: these extra roots are extra points of
$\operatorname{Agr}(A)=\{G(a)+G(b)=G(a+b)\}$ (the $u=G-\mathrm{id}$ reduction is correct: the linear
parts cancel), so they are stationary for *every* $t$ by Thm 3.1, and what fails is Thm 4.4(1), whose
proof needs $h'(s)=w'(s)-w'(s+\sigma)>0$. **No conflict with Thm 3.1; the example is exactly as
advertised.** ✓

### 3.4 Rem. 6.4 — **HOLDS, with one mis-attached example**

(i) All three empty-locus computations verified: $(x,x^3)$ gives $a+b>(a^3+b^3)^{1/3}$ ✓;
$(x,-1/x)$ gives $(a+b)^2=ab$, empty since $(a+b)^2\ge4ab$ ✓; $(x,\sqrt x)$ gives
$A_1=a+b+2\sqrt{ab}$, so the condition is $\sqrt{ab}=0$ ✓.
(ii) $\Phi_1=c\Phi_0$ ⟹ $\operatorname{Agr}(A)=X^2$ ✓; $\Phi_1=c\Phi_0+d$, $d\ne0$ ⟹
$A_1=a+b+d/c\ne A_0$, so $\operatorname{Agr}(A)=\varnothing$ ✓.
**Slip (line 623):** the "e.g." after that sentence is $\Phi_0=x,\ \Phi_1=\ln x+d$, which is **not**
of the form $c\Phi_0+d$ — it is a different phenomenon (and it has $\operatorname{Agr}(A)$
*nonempty*, contradicting the sentence it is offered as an example of). The computation itself is
right: $A_1=abe^{d}$, so $\operatorname{Agr}(A)=\{1/a+1/b=e^d\}$ ✓, a single curve deforming
$\mathcal L_1$ at $d=0$ ✓, and $\Phi\mapsto\Phi+d$ is indeed not a gauge ✓. **Fix:** split into two
sentences and drop the "e.g.".

---

## 4. §7 — relation to `characterization.md` / `stationary_rigidity.md`

### 4.1 The §7 opening paragraph — **HOLDS**

The three-way reading is accurate: `characterization.md` Thm 4 (analytic + both loci ⟹
$Ax+B\ln x$), `stationary_rigidity.md` Thm 3.3/6.2′ (hypothesis (R) does **not** force the pencil
without analyticity), and this file's contribution ((R) is vacuous *for* a pencil). The sentence
"(R) carries no information whatsoever about a family already known to be a pencil" is exactly
Thm 3.1 and is correct. ✓

### 4.2 Cor. 7.1 — **HOLDS.** The Thm 4 hypotheses *are* delivered.

Checked against `characterization.md` line 352: Thm 4 needs (a) real-analyticity on a neighbourhood
of $[1,\infty)$ for the conclusion on $[1,\infty)$, and real-analyticity on all of $(0,\infty)$ for
the conclusion on $(0,\infty)$; (b) both (F1) and (F2).

* **Which generator?** Thm 4 is applied to **$\Phi_1$**, the *endpoint*, not to $\Phi_t$ — and
  Cor 7.1 hypothesises real-analyticity of $\Phi_1$ on $(0,\infty)$. So the stronger version is
  hypothesised and the stronger conclusion (identity on all of $(0,\infty)$) is legitimately drawn. ✓
  *(This is the right choice: $\Phi_t$ for $t\in(0,1)$ is analytic iff $\Phi_1$ is, given
  $\Phi_0=c\,\mathrm{id}$, so nothing is lost — but the file should say "applied to $\Phi_1$".)*
* **(F1) delivered:** Thm 3.1 turns the one-$t$ hypothesis into $\mathcal L_1\subseteq
  \operatorname{Agr}(A)$; with $\Phi_0=c\,\mathrm{id}$, $A_0=a+b=ab$ on $\mathcal L_1$, so
  $A_1=ab$ there, and $\mathcal L_1=\{(a,\tfrac a{a-1}):a>1\}$ makes this literally (F1). ✓
* **(F2) delivered:** likewise $M_0=ab$ and $ab=a^b$ on $\mathcal L_2^{\mathrm{full}}$, whose $b>1$
  half is $(b^{1/(b-1)},b)$ — literally (F2). ✓ (The appeal to `stationary_rigidity.md` Lem 4.2 is
  not even needed: the hypothesis is on the *full* locus, so the $b>1$ subset is available for free.
  Harmless, but the citation over-works.)
* **Sign analysis:** $\Phi_1'=A+B/x>0$ on $(0,\infty)$ forces $A\ge0$ ($x\to\infty$) and $B\ge0$
  ($x\to0^+$), not both $0$, and $B\ne0$ else pure gauge — so $B>0$ ✓. *Nit:* "after gauge" (line
  656) is spurious — a gauge with $c<0$ would destroy monotonicity, so the signs are forced without
  it.

**What "up to gauge and reparametrisation" means, precisely** (the file gets this right but under-
states it; recommend spelling it out):
$\Phi_t=\mu_tx+tB\ln x$ with $\mu_t:=c(1-t)+tA$. The gauge is **$t$-dependent**:
$\Phi_t/\mu_t=x+\frac{tB}{\mu_t}\ln x=\Phi_{q(t)}/(1-q(t))$ with
$$q(t)=\frac{tB}{tB+\mu_t},\qquad q'(t)=\frac{Bc}{(tB+\mu_t)^2}>0,$$
so $q:[0,1]\to[0,q_1]$ is a strictly increasing homeomorphism onto $[0,q_1]$, $q_1=B/(A+B)$. Hence
$\{A_t\}_{t\in[0,1]}=\{A_q\}_{q\in[0,q_1]}$ **as families of operations** — a *sub-arc* of
Construction A, proper whenever $A>0$. The file says exactly this ✓. *Nit:* the display divides by
$\mu_t$, which vanishes at $t=1$ when $A=0$; add "for $t<1$; when $A=0$, $q_1=1$ and
$\Phi_1=B\ln$ is a gauge of $\ln$". Also note the gauge cannot be made $t$-independent, so
$(\Phi_t)$ is *not* a reparametrised Construction A as a family of **generators** — only as a family
of operations. Worth one sentence, since §0's "Gauge" paragraph already warns that a pencil is not
gauge-invariant as a parametrised family.

### 4.3 Rem. 7.2 — **BROKEN as written; the [OPEN] status is unaffected**

Line 668: "the pencil $(\mathrm{id},\Theta)$". `characterization.md` Cor 1.2's $\Theta$ is built
from a nonnegative compactly-supported seed and satisfies (item 4, line 155 there)
"$\Theta\equiv0$ on $(0,2.5]$" and $\Theta=0$ off $\bigcup_k C^{\circ k}([2.5,3.5])$. So $\Theta$ is
**not strictly increasing and not injective** — it fails (P1), and $(\mathrm{id},\Theta)$ is not a
pencil of generators at all. (That file's "strictly increasing" refers to the *family*
$(1-t)x+t\ln x+\lambda(t)\Theta$, not to $\Theta$.)
**Fix:** use $\Phi_1:=\mathrm{id}+c\,\Theta$ with $0<c<1/(M\|\varphi'\|_\infty)$ (so
$\Phi_1'=1+c\Theta'>0$, and $\Phi_t'=1+tc\Theta'>0$ for all $t\in[0,1]$). Then $\Phi_1\in\mathcal S_1
\setminus\operatorname{span}\{x,\ln x\}$, $u=c\Theta$, and $\mathcal L_1\subseteq
\operatorname{Agr}(A)=\mathcal Z_t$ for every $t$, with the pencil no reparametrisation of
Construction A — which is all Rem 7.2 claims. **Caveat worth adding:** for this $\Phi_1$,
$\operatorname{Agr}(A)=\{\Theta(a)+\Theta(b)=\Theta(a+b)\}$ contains the whole open set
$\{a,b>0,\ a+b\le2.5\}$, so it is $2$-dimensional and very far from $\mathcal L_1$ — which is
consistent with, and sharpens, the [OPEN] question 1. Note also that $\Phi_1=\ln+c\Theta$ would
*not* work ($1/x+c\Theta'$ goes negative for large $x$ on the support), so the choice of base point
matters.

**Open questions 1–4 (§8.3) — all correctly labelled [OPEN].** Q4 (linear families of $k\ge3$
generators) is the interesting one and Rem 1.3 already gives "⊇"; the "⊆" would follow from the same
elimination iff the $k$ defect functionals are independent, which is a clean finite-dimensional
question.

---

## 5. Labels, cross-references, scorecard

* **Broken internal references.** §4.5(b) line 391 ("if $\operatorname{Agr}(A)=\varnothing$ (§6.4)")
  and §8.3 Q2 line 754 ("§6.4 shows $S=\varnothing$ and $S=X^2$ occur") point at a **§6.4 that does
  not exist** — the content is **Remark 6.4**, which lives inside §6.3. Retarget both.
* §6 is titled "Three worked examples" and contains 6.1–6.3 ✓ (Rem 6.4 is a remark, not a fourth).
* Scorecard row for **Thm 3.1/3.2** says "no hypotheses" — see §1.4 above; recommend
  "no hypotheses beyond (P1)–(P3)".
* Scorecard row for **Thm 5.3** must carry the junction qualifier.
* Scorecard is otherwise faithful; **Thm 4.6 and Thm 5.1 are not listed separately** (4.6 is folded
  into the 4.4 row, 5.1 is absent). Add a 5.1 row.
* §8.1 group 5 and §6.2 disagree on $a^*$'s last digit (see §3.2). Group 5 is right.
* Label audit of the **[PROVED]** claims: I accept all of them **except** that Thm 5.3's
  [PROVED] is conditional on the junction hypothesis, and Rem 7.2's illustrative pencil (not itself
  labelled) must be repaired. The two [NUMERICAL] labels (§6.2 value of $a^*$, §6.3 root counts)
  are correctly conservative — I independently reproduced every printed digit.
* §8.4 (Lean feasibility) is **accurate and, if anything, understated**: Lem 1.1, Thm 2.5 and
  Thm 3.1 need only linearity, `StrictMono.injective`, and division by $t,1-t$ — and per §1.4 they
  do not even need $C^2$. The only analytic prerequisite really is Thm 2.1's IFT.

---

## 6. Must-fix list (ordered)

1. **§6.2 lines 528–532** — remove the false claim that inversion does not conjugate $M_t$; replace
   with the *full vs half inversion* explanation. (Also decide whether to keep pencil 2 as the
   "second example" given that it is Construction A in two charts.)
2. **Thm 5.3 line 452** — promote "$A_1=M_0$" from parenthesis to hypothesis; restate the
   unconditional both-strips fact separately. Mirror in the scorecard.
3. **Rem 7.2 line 668** — replace $\Theta$ by $\mathrm{id}+c\Theta$; $\Theta$ is not a generator.
4. **Thm 2.1 lines 111–116** — drop "verbatim"; cite `stationary_rigidity.md` **Rem 2.7** and add
   the two IFT clauses (non-surjective $\Phi_t$; one-sided at $t=0,1$).
5. **§6.2 line 542** — $a^*=0.30365912702996605125$ (rounded), to agree with $b^*$ and with group 5.
6. **Thm 4.4 lines 282–287** — restore the $\kappa_\pm=\mp\infty$ conventions; delete or repair the
   "general $I_t=(m,M)$" offer; reword the $\ell_0<0$ bracket.
7. **Thm 5.1** — restore `stationary_rigidity.md` Thm 4.4's multiplicity caveat; use $\ell_0$ not $w(0)$.
8. **Lem 4.7** — add the one-line justification of hypothesis (2)'s parenthetical, and the standing
   $\ell_0<0$ in the "moreover" clause.
9. **Rem 6.4(ii) line 623** — the "e.g. $\Phi_0=x,\Phi_1=\ln x+d$" does not instantiate the
   preceding sentence; split it out.
10. **References** — "§6.4" → "Rem. 6.4" in §4.5(b) and §8.3 Q2.
11. Minor: Prop 4.1's $c\ne0$ → $c>0$; Cor 4.8's "two-line"/"four lines"; Cor 4.8 needs "if $E_+$
    has a zero"; Cor 7.1's "after gauge" and the $\mu_1=0$ corner; §6.3 add the two-line uniqueness
    proof for $\theta^*$; scorecard "no hypotheses".

---

## 7. Verdict on the headline

> **Theorem 3.1 (and 3.2) is citable as PROVED**, exactly as stated, under (P1)–(P3) with
> $\mathcal Z_t$ taken inside $\operatorname{dom}A_t$ and $\partial_t$ one-sided at $t\in\{0,1\}$.
> The only dependency that needs repair is the *citation* at Thm 2.1, not the theorem. Nothing in
> §4–§7 is needed for it, and none of the defects found above touch it.

The result is, in my judgement, correct, genuinely new to this project, and considerably cleaner
than the arguments it replaces: it removes strict concavity, $w_t(0)<0$, $\Phi_t(1)>0$, (E∞) and
(E0) from the exactness statement, and it explains `rank_velocity.md` §1.2's "collapse" as
elimination between two linear defects. Corollary 4.8's four-line re-derivation of Construction A's
exactness (no Lambert $W$, no $\Phi_q^{-1}$) is the best single downstream payoff in the file, and
it checks out.

Two suggestions beyond the fix list, both cheap:
* State Thm 3.1 in its "two linear conditions on a plane" form as the *primary* statement (the
  file's own one-line remark at lines 180–182 is the clearest sentence in the document); the defect
  bookkeeping then becomes a corollary rather than the route.
* Rem 1.3 already notes the extension to $\Phi_\theta=\sum\theta_i\Phi_i$; combined with §8.3 Q4 it
  suggests the right general statement is about the *affine span* of $\{\Phi_i\}$, and that the
  pencil is just the $2$-dimensional case. That framing would also answer Q4's "⊆" direction or
  show precisely where it fails.

*(Referee scripts: `scratch/ref_pencil_1.py` … `ref_pencil_4.py`. No file in `theorems/` other than
this report was modified.)*
