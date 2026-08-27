# Adversarial referee report — `theorems/tetration_derivatives.md`

**Referee:** opus-referee-tetderiv · **Card:** d5b36f1a · **Date:** 2026-08-26
**Target:** `theorems/tetration_derivatives.md` (705 lines). **Priority:** break Part C.
**Method.** Every cited hypothesis re-read at source (`third_strip.md` §0–§3, `third_strip_order.md` §0–§3,
`base_monotonicity_round2.md` §3, `DEFINITIONS.md` §7); every numeric recomputed **independently** of
`tests/test_tetration_derivatives.py` (own mpmath harness at 50 dps, own Koenigs series, `scratch/ref_td_*.py`);
every symbolic claim recomputed in sympy.

**Bottom line.** Part C survives. Thm. C.2 and Def./Prop. C.4 are **citable as PROVED**, subject to three
cosmetic-to-small fixes (C-1, C-2, C-3 below), none of which touches the argument. Part A survives intact
(all symbolic claims machine-confirmed) with one over-reaching asymptotic sentence. **Part B contains one
genuine error that must be fixed: the classical-base row of the B.2.2 table and the "19 bases" count
misreport `base_monotonicity_round2.md`, reinstating precisely the claim that file retracted as its own
"referee round 1, must-fix 1".**

---

## 0. Verdict table

| # | claim | verdict |
|---|---|---|
| A.1 | tower recursion (A1), instances | **HOLDS** |
| A.2 | Bell form (A2), (A2a), (A2b), $c_2..c_5$, $(x^x)^{(n)}$ $n\le4$ | **HOLDS** (sympy, independent) |
| A.2.1 | Lehmer–Comtet values $a_0..a_{11}$ | **HOLDS**; attribution stays **[CITED-unverified]** (oeis.org 403 here too) |
| A.3 | structure theorem, degree $m(n-1)$, leading coeff | **HOLDS** (verified $n\le4$); one asymptotic sentence **HOLDS WITH FIX** (A-1) |
| A.4 | explicit $t_3',t_3'',t_3'''$ | **HOLDS** (sympy) |
| A.5 | deformed recursion (A4), positivity, limit, $q=1$ collapse | **HOLDS** |
| B.1 | height derivative = flow, higher orders, wobble | **HOLDS** (citations exact) |
| B.2.2 | positivity table, classical-base row | **BROKEN** (B-1) |
| B.3 | "19 explicit bases" | **BROKEN** (B-1) |
| C.1 | extension of $g_a$ to $(h_{\min}-1,\infty)$, monotone, concave | **HOLDS WITH FIX** (C-1, C-2) |
| C.2 | two fixed points, $0<\lambda_5<1$, $g_a'(p_0)>1$, $J_5=(p_0,\infty)$ | **HOLDS** |
| C.2.1 | $\lambda_5=V_a(p_1)$, Taylor coefficients | **HOLDS** (numerically to 40+ digits) |
| C.3 | six Koenigs hypotheses, $\psi_5(J_5)=(-\infty,\lambda_5^{-1}\psi_5(L))$ | **HOLDS** |
| C.4 | $T^{(4)}$: normalisation, recurrence, domain $\mathbb R$, range $(p_0,p_1)$ | **HOLDS** |
| C.5 | $\partial_yT^{(4)}=V^{(5)}(T^{(4)})>0$ | **HOLDS** |
| C.5a | $\partial_y^2T^{(4)}$ [OPEN], numerically $<0$ | **HOLDS** |
| C.6 | numerics table | **HOLDS** (all 45 entries reproduced independently) |
| C.7 | transferred selection theorem, five inputs, "no excluded base" | **HOLDS** |
| C.8 | $a_+(q)<2$; $a_+$ values; grid substitution | **HOLDS** |
| — | $h_{\min}=h_e-1<-1$ asserted for $q\in(0,1]$ | **BROKEN at $q=1$** (C-1), harmless to the proofs |
| — | $q\in(0,1]$ vs sources' standing $q\in(0,1)$ | **HOLDS WITH FIX** (C-3) |

---

## 1. Part C — the attack, item by item

### C.2 fixed-point structure — **HOLDS**

*Where does the extension come from?* Lem. C.1 defines $g_a$ on $(h_{\min}-1,\infty)$ by
$g_a(x)=\Phi_q(g_a(x+1))/\Phi_q(a)$. For $x\in(h_{\min}-1,h_{\min}]$ one has $x+1\in(h_{\min},h_e]$, so
$g_a(x+1)\in(0,e_q]\subset X$, where $\Phi_q$ is real-analytic — the formula is therefore genuinely analytic
there, the two definitions agree on the overlap, and (by the identity theorem) this *is* the real-analytic
continuation. **The substance is correct.**

> **[C-2] HOLDS WITH FIX — line 373, the "$=f_{q,a}^{-1}$" in (C1) is out of its stated domain.**
> `third_strip.md` Lem. 1.1 and `DEFINITIONS.md` §7.1 both define $f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)$
> **only for $z>e_q$**, because $f_{q,a}$ is viewed as $X\to X$ and $f_{q,a}(X)=(e_q,\infty)$. On the new piece
> $g_a(x+1)\in(0,e_q]$, which is *outside* the range of $f_{q,a}$ — so "$f_{q,a}^{-1}$" there denotes nothing
> yet defined. **Fix (one sentence, no change to the argument):** note that the *formula*
> $f_{q,a}(y)=\Phi_q^{-1}(y\Phi_q(a))$ makes sense for every real $y$ and defines a real-analytic **bijection
> $\mathbb R\to X$** (because $\Phi_q:X\to\mathbb R$ is a bijection and $\Phi_q(a)>0$), whose inverse is
> $z\mapsto\Phi_q(z)/\Phi_q(a)$ on **all** of $X$; (C1) uses that inverse. This also explains cleanly why
> $\mathfrak D_a$ stops at $h_{\min}-1$: one more backward step would need $\Phi_q$ at an argument $\le0$.
> *(Bonus: with this reading, $g_a(x+1)=f_{q,a}(g_a(x))$ holds on **all** of $\mathfrak D_a$, including where
> $g_a\le0$ — worth stating, since Prop. C.4(4) and Thm. C.7 quietly use the recursion on that range.)*

*Monotonicity and concavity.* On $(h_{\min},\infty)$ these are exactly `third_strip.md` Prop. 2.6(3) and
`third_strip_order.md` **Thm. 3.1**, whose statement I re-read at source: *"Let $1<a<a_+(q)$. Then
$\eta'(y)\ge1+\frac{f''}{f'}|\eta|>1$ for all $y\in(0,L)$, and the range of $T_q(a,\cdot)$ is exactly $(0,L)$;
hence $T_q''=\ell^2\eta\eta'<0$ on all of $(h_{\min},\infty)$"* — **global on the whole domain, hypotheses
$q\in(0,1)$ + regime (A) + $a>1$, exactly what Part C assumes** (modulo C-3). Its proof needs only
$\sigma=-1$, $f''>0$, $f'>0$ and $y_n\to L$; nothing is stretched. On the *new* piece the file re-derives
$g_a''<0$ from (C1) directly ($\Phi_q'>0$, $\Phi_q''<0$, $\Phi_q(a)>0$) — this is `third_strip_order.md`
Lem. 3.3's "concavity propagates backward", correctly applied, and it is self-contained. **HOLDS.**

*Existence of both fixed points.* $\varphi=g_a-\mathrm{id}$ is strictly concave (concave minus affine), so it
has **at most two** zeros — correct, and no third fixed point can hide anywhere in $\mathfrak D_a$.

- $\varphi(1)=g_a(1)-1=a-1>0$ ✓.
- $\varphi(a)=T_q(a,a)-T_q(a,1)>0$: **the file proves this properly inside the deformed setting** — it does
  *not* import the classical fact $a\uparrow\uparrow a>a$. It is $T_q(a,\cdot)$ strictly increasing
  (`third_strip.md` Prop. 2.6(3)) plus $a>1$, and $T_q(a,1)=a$. Clean. Hence $p_1>a$.
- $\varphi(L)<0$ is *not* what the file uses (and $L$ need not be where the sign flips); it uses
  $\varphi(x)<L-x\to-\infty$, valid because $g_a<L$ **everywhere** on $\mathfrak D_a$ (Lem. C.1). Then
  $p_1=g_a(p_1)\in(0,L)$ forces $p_1<L$. ✓ Both steps correct.
- Left end: $\varphi(h_{\min})=g_a(h_{\min})-h_{\min}=0-h_{\min}>0$ (needs only $h_{\min}<0$), and
  $\varphi\to-\infty$ as $x\downarrow h_{\min}-1$ because $g_a\to-\infty$ there. Hence
  $p_0\in(h_{\min}-1,h_{\min})$. ✓ Classically $g_a(-1)=0>-1$ and $g_a\to-\infty$ at $-2$: matches.

*Verified numerically at all five pairs (my own harness, 50 dps): $g_a(h_{\min})=0$ to $<5\cdot10^{-47}$,
$g_a(0)=1$, $g_a(1)=a$ to the same order; $a<p_1<L$ and $h_{\min}-1<p_0<h_{\min}$ on every row.*

### $\lambda_5\in(0,1)$ — **HOLDS**, and the strictness argument is sound

$\varphi'$ strictly decreasing gives $\varphi'(p_0)\ge0\ge\varphi'(p_1)$ (from $\varphi>0$ on $(p_0,p_1)$ and
$\varphi(p_i)=0$). Strictness: if $\varphi'(p_1)=0$ then the strictly concave $\varphi$ attains its **global**
maximum $\varphi(p_1)=0$ at $p_1$, so $\varphi\le0$ everywhere, contradicting $\varphi(1)=a-1>0$ — and
$1<p_1$ has already been established independently ($p_1>a>1$), so this is not circular. Symmetrically at
$p_0$ (using $\varphi(1)>0$ again with $1>p_0$). Hence $\lambda_5=1+\varphi'(p_1)<1$ and $g_a'(p_0)>1$.
**Positivity is the easy half and the file gets it right twice:** directly from $g_a'>0$ on $\mathfrak D_a$
(Lem. C.1), and independently as $\lambda_5=V_a(p_1)>0$ with $V_a>0$ on $(0,L)$ for $a>1$ — the second route
needs $p_1\in(0,L)$, which Thm. C.2 has just proved. No circularity. **HOLDS.**
*Numerically: $\lambda_5\in\{0.0748785,0.1172826,0.1200217,0.0620682,0.1185055\}$ and
$g_a'(p_0)\in\{81.57,69.70,8.250,5.359,5.002\}$ — all five rows confirm $0<\lambda_5<1<g_a'(p_0)$.*

### C.3 the six Koenigs hypotheses — **HOLDS**

Checked one by one against `third_strip.md` Thm. 2.2 + Prop. 2.3 **as actually written there**:

1. *Holomorphic near the fixed point.* $g_a$ is real-analytic on $\mathfrak D_a$ (Prop. 2.6(2) on the old part,
   Lem. C.1 on the new); real-analytic ⟹ extends holomorphically to a complex neighbourhood of $p_1$. ✓
2. *Fixed point exists.* Thm. C.2. ✓
3. *$0<|\lambda|<1$.* Thm. C.2. ✓ (and $\lambda_5>0$, needed later for $\lambda_5^y$ and for $\ln|\cdot|$.)
4. *Strictly increasing on the basin.* Prop. 2.3(ii)'s proof uses exactly this ("this step uses precisely that
   $f$ is strictly monotone"); $g_a'>0$ on $\mathfrak D_a\supseteq J_5$. ✓
5. *Immediate basin an open interval containing the marked point.* $J_5=(p_0,\infty)\ni1$ (since
   $p_0<h_{\min}<0<1$). ✓ **This is the hypothesis that makes $T^{(4)}(a,0)=1$ legitimate**: $\psi_5(1)$ is
   defined by the extension formula, with no orbit correction, exactly as `third_strip.md` Lem. 2.1 arranges
   at rank 3.
6. *Marked point ≠ fixed point.* $\psi_5(1)\ne0$ because $1<a<p_1$ and $\psi_5$ is injective with its only
   zero at $p_1$. ✓

**Invertibility and range.** Prop. 2.3 gives $\psi_5:J_5\to\psi_5(J_5)$ an increasing real-analytic bijection
onto an **open interval** — so $\psi_5^{-1}$ exists, is increasing and analytic. The two endpoints:

- *Left:* backward orbits in $(p_0,p_1)$ decrease to $p_0$ (monotone, bounded below, the only available limit
  is the fixed point $p_0$), and $\psi_5(g_a^{-n}(y))=\lambda_5^{-n}\psi_5(y)\to-\infty$. So
  $\psi_5((p_0,p_1))=(-\infty,0)$. **The Koenigs range does stop at the repelling point — but it stops by going
  to $-\infty$ there, not by being truncated.** The file's claim is right and the mechanism is the standard one.
- *Right:* $\psi_5(x)=\lambda_5^{-1}\psi_5(g_a(x))$ with $g_a(x)\uparrow L$ and $L\in J_5$ gives
  $\psi_5(x)\uparrow\lambda_5^{-1}\psi_5(L)$, **finite**. So $\psi_5(J_5)=(-\infty,\lambda_5^{-1}\psi_5(L))$,
  bounded above. Correct, and correctly proved.

*Therefore the domain claim of Def. C.4 is exact, not optimistic:* $\lambda_5^y\psi_5(1)$ has $\psi_5(1)<0$ and
$\lambda_5^y>0$, so it sweeps **exactly $(-\infty,0)$** as $y$ runs over $\mathbb R$ — it goes to $-\infty$ as
$y\to-\infty$, and $(-\infty,0)$ is entirely inside $\psi_5(J_5)$ because $\psi_5(L)>0$. Nothing escapes.
The upper end never binds (this mirrors Prop. 2.5(4)'s "the upper end never binds"). **HOLDS.**
*Numerically confirmed: $\psi_5(1)<0$ and $\psi_5(L)>0$ on all five rows.*

### C.4 Definition consistency — **HOLDS**, and verified two ways

- $T^{(4)}(a,0)=\psi_5^{-1}(\psi_5(1))=1$ ✓ (needs $1\in J_5$, item 5 above).
- $T^{(4)}(a,1)=a\iff\psi_5(a)=\lambda_5\psi_5(1)\iff\psi_5(g_a(1))=\lambda_5\psi_5(1)$ — true by (S5) since
  $g_a(1)=T_q(a,1)=a$. ✓ The file's own route (via the recurrence) is the same identity.
- $T^{(4)}(a,2)=g_a(a)=T_q(a,a)$ ✓ — the fold identity $a[5]2=a[4]a$.
- Recurrence: $\psi_5(T^{(4)}(y+1))=\lambda_5^{y+1}\psi_5(1)=\lambda_5\psi_5(T^{(4)}(y))=\psi_5(g_a(T^{(4)}(y)))$,
  then injectivity. ✓ Note this needs $g_a(T^{(4)}(y))\in J_5$, which holds since $T^{(4)}\in(p_0,p_1)$ and
  $g_a((p_0,p_1))\subset(p_0,p_1)$.

**Independent numerical confirmation (my harness, 50 dps, all five pairs, $y\in\{0.5,1,1.5,2,3\}$):**
$|T^{(4)}(y{+}1)-g_a(T^{(4)}(y))|\le2.1\cdot10^{-47}$; $|T^{(4)}(a,1)-a|\le7.3\cdot10^{-45}$;
$|T^{(4)}(a,2)-g_a(a)|\le8.5\cdot10^{-46}$; flow-formula residual $\le2.6\cdot10^{-44}$.
**All 25 tabulated $T^{(4)}$ values in §C.6 reproduce digit-for-digit.**

### C.5 / C.5a the height derivatives — **HOLDS**

$\partial_yT^{(4)}=\ln\lambda_5\cdot\eta_5(T^{(4)})$ with $\ln\lambda_5<0$, $\eta_5=\psi_5/\psi_5'<0$ on
$(p_0,p_1)$, $\psi_5'>0$ ⟹ $>0$. ✓ **Confirmed at all 25 points ($\partial_yT^{(4)}>0$ everywhere).**
Rem. C.5a's sign bookkeeping is right: on $(p_0,p_1)$, $\eta_5<0$, $g_a''<0$, $g_a'>0$, so
$\delta_n=\frac{g_a''}{g_a'}\eta_5>0$ and the telescoping yields only $\eta_5'<1$ — the exact mirror image of
`third_strip_order.md` Thm. 3.1, which needed $\delta_n<0$. The [OPEN] label is **honest and correct**: the
rank-3 machinery genuinely gives nothing here. **Confirmed numerically: $\partial_y^2T^{(4)}<0$ at all 25
points** (values from $-0.49$ down to $-3.1\cdot10^{-4}$, decaying toward $0^-$ as $y$ grows, as expected near
the attracting $p_1$). The [NUMERICAL] claim is accurate.

### C.7 the transferred selection theorem — **HOLDS**

I re-read `third_strip.md` Thm. 3.1's proof line by line and confirm it consumes **only** the five inputs the
file itemises: (S), injectivity + unique zero, $\lambda>0$, $\psi(\text{marked point})\ne0$, and
`wobble_selection.md` Lem. 1.1. The two other ingredients used there — "$I+1\subseteq I$ with $0\in I$ forces
$I\supseteq[0,\infty)$" and the endpoint-derivative sandwich of item (3) — are pure real analysis, independent
of the strip. Items 1–4 of Thm. C.7 correspond one-for-one to items 1–4 of Thm. 3.1. **The transfer is valid.**

Two observations the file could add (neither is an error):

- In C.7(1) the converse clause carries the proviso "$\lambda_5^ye^{p(y)}\psi_5(1)\in\psi_5(J_5)$". At rank 4
  that proviso is **automatically satisfied**, since the left side is always negative and
  $(-\infty,0)\subset\psi_5(J_5)$. So the rank-4 wobble family is *unconstrained on all of $\mathbb R$* —
  strictly better than rank 3, where the domain condition binds at $h_{\min}$. Worth one sentence.
- **[C-4] "no excluded base" is a rhetorical overstatement.** Item (iv) and Rem. C.7a(iii) are literally true
  ($\psi_5(1)\ne0$ automatically, whereas rank 3 must exclude $a=1$), but Part C already assumes
  $1<a<a_+(q)$, so $a=1$ is outside the window anyway. The honest form: *"the marked point is never the fixed
  point, so no non-degeneracy hypothesis on the base is needed — unlike rank 3, where $a=1$ must be excluded
  by hand."* Suggest softening the phrase "**and with no excluded base**" in the C.3 table accordingly.

---

## 2. The must-fix list

### **[B-1] BROKEN — line 299 (B.2.2 table), line 314 (B.3 table), line 639 (D-table row 8): the classical-base row misreports its own source, reinstating a retracted claim.**

The file writes:

> `| same at 4 classical bases q=1, but only for h≥h_♭ (T_1(a,h_♭)=1.05) | **[PROVED (computer-assisted)]** | base_monotonicity_round2.md Thm. 3.4 |`

`base_monotonicity_round2.md` **Thm. 3.4** says, in its own boxed statement and the sentence immediately after:

> *"$D\ge0.7$ on $[1.05,\,a^{1.05}]$, hence $D\ge\min(0.7,-\ln\lambda)>0$ on the sub-orbit $y\in[1.05,L)$."*
> **"This is a statement about $D$, and nothing about $\partial_aT_1$ follows from it unconditionally."**

and base-monotonicity at those four bases is **Cor. 3.5, labelled CONDITIONAL** — conditional on $D\ge0$ over
the uncertified segment $y\in(1,1.05]$. Its *"Why the conclusion is conditional (referee round 1, must-fix 1)"*
paragraph explains that restricting to $h\ge h_\flat$ **does not help**: the representation
$R(h)=\int_0^hD\,E\,d\tau$ of `super_root_path.md` Prop. 2.6 is anchored at $\tau=0$, so
$R(h)=R(h_\flat)E(h_\flat,h)+\int_{h_\flat}^hD\,E$ and the certificate bounds only the second term — *"vacuous
without a sign for $R(h_\flat)$"*. **The clause "but only for $h\ge h_\flat$" is exactly the rescue that file
says is unavailable**, and `base_monotonicity_round2.md` line 15 records that the earlier version of *itself*
made this mistake and had it flagged as round-1 must-fix 1. Reproducing it here reintroduces a known-false
claim into a file whose stated purpose (§B preamble) is *"the positivity status of $\partial_aT_q$ is reported
exactly as it stands"*.

**Fix (three places):**
1. **Line 299** → status **[CONDITIONAL]**; source **`base_monotonicity_round2.md` Cor. 3.5** (with Thm. 3.4
   cited as the $D$-certificate); statement text → *"$D\ge0.7$ on $y\in[1.05,a^{1.05}]$ at 4 classical bases
   $q=1$; base-monotonicity there is **conditional** on $D\ge0$ over the uncertified $y\in(1,1.05]$."*
   Drop "but only for $h\ge h_\flat$" — it is not a valid weakening.
2. **Line 314** (B.3) → "at **15** explicit bases (plus 4 classical bases **conditionally**)".
3. **Line 639** (D-table row 8) → "computer-assisted at **15** bases; 4 classical bases **conditional**".

*(The other seven rows of B.2.2 I checked against source and they are accurate; in particular the four
sub-cases, the unit-window reduction, the (O1) [OPEN] row and the **FALSE** row for $h<0$ are correctly
attributed. Only the classical-base row and the two "19" counts derived from it are wrong.)*

### **[C-1] BROKEN at $q=1$ (harmless) — line 325: "$h_{\min}=h_e-1<-1$" contradicts the same paragraph.**

Part C stands on $q\in(0,1]$ and asserts $h_{\min}=h_e-1<-1$, then two lines later states the $q=1$ values
$h_e=0$, $h_{\min}=-1$. Both cannot hold. The source, `third_strip.md` Prop. 2.5(4), derives $h_e<0$ from
$e_q<1<L$ — an inequality that is **strict only for $q<1$**; at $q=1$, $e_1=1$ exactly, so
$\psi(e_1)=\psi(1)$, $h_e=\ln(1)/\ln\lambda=0$ and $h_{\min}=-1$. (Prop. 2.5(4)'s *conclusion* survives: at
$q=1$ the domain condition reduces to $\lambda^h<\lambda^{-1}$, i.e. $h>-1$ — the classical domain of
$a\uparrow\uparrow h$.) **Confirmed numerically:** $h_{\min}=-2.956625676,\ -2.629463101,\ -1.630788355,\ -1,\ -1$
on the five rows (all five match the §C.6 table exactly).

**Fix:** line 325 → "$h_{\min}=h_e-1\le-1$, with equality **iff** $q=1$". Nothing else changes: Thm. C.2 uses
only $h_{\min}<0$ (for $\varphi(h_{\min})=-h_{\min}>0$ and for $p_0<h_{\min}<0<1<p_1$), which holds in both
cases. Also correct the proof's parenthetical "using $h_{\min}<-1<0$" → "using $h_{\min}\le-1<0$".

### **[C-3] HOLDS WITH FIX — the whole of Part C runs at $q\in(0,1]$ on sources whose standing hypothesis is $q\in(0,1)$.**

`third_strip.md` §0 ("Throughout $X:=\mathbb R_{>0}$ and $q\in(0,1)$ unless stated otherwise"), Lem. 1.1, §2
preamble, Thm. 3.1 and `third_strip_order.md` §0 all fix $q\in(0,1)$. Part C, Part A §A.5 and the §0
conventions of this file all say $q\in(0,1]$. The extension is **legitimate** — at $q=1$, $\Phi_1=\ln$
satisfies every standing elementary fact used ($\Phi'>0$, $\Phi''<0$, real-analytic bijection $X\to\mathbb R$),
so Lem. 1.1, Lem. 2.1, Thm. 2.2, Prop. 2.3, Props. 2.5–2.6, Thm. 3.1 and `third_strip_order.md` Lem. 3.0/
Thm. 3.1/Lem. 3.3 all go through verbatim — but **it is nowhere stated**, and it has exactly one consequence
(C-1). **Fix:** add one sentence to §0 of this file: *"All statements quoted from `third_strip.md` and
`third_strip_order.md` are stated there for $q\in(0,1)$; every proof used below depends on $q$ only through
$\Phi_q'>0$, $\Phi_q''<0$ and $\Phi_q:X\to\mathbb R$ bijective, all of which hold at $q=1$ with
$\Phi_1=\ln$, $e_1=1$. The only degeneration is $e_1=1$, whence $h_e=0$ and $h_{\min}=-1$ rather than
$h_{\min}<-1$."*

### **[A-1] HOLDS WITH FIX — line 132: the $(1+o(1))$ asymptotic in Thm. A.3(3) is not implied by the degree statement, and its hedge is undefined.**

> *"So $t_n^{(m)}=t_n(t_2\cdots t_{n-1})^m(\ln x)^{m(n-1)}(1+o(1))$ as $x\to\infty$ **along any region where the
> lower towers stay comparable**, and in particular $t_n^{(m)}>0$ for all large $x$."*

The $\ln x$-degree statement alone cannot give this: the coefficients of $P_{n,m}$ are **unbounded functions of
$x$** ($t_2,\dots,t_{n-1}$ grow far faster than any power of $\ln x$), so a lower-$\ell$-degree monomial with a
larger $t$-degree would swamp the leading one. The quoted hedge is not a definition and cannot repair it.

**The conclusion is nevertheless true, and the missing lemma is one line of the same induction:**
$$\deg_{t_k}P_{n,m}\le m\quad\text{for every }k,\qquad\text{with equality only in the }\ell\text{-leading monomial }(t_2\cdots t_{n-1})^m\ell_x^{m(n-1)} .$$
I verified this symbolically for $2\le n\le4$, $1\le m\le4$ (per-generator maxima exactly $m$ in every case),
and checked the ratio $P_{n,m}/[(t_2\cdots t_{n-1})^m\ell_x^{m(n-1)}]$ numerically: it is $>0$ at every tested
$x>1$ for $2\le n\le4$, $m\le3$, and decreases monotonically toward $1$ (e.g. $n=2,m=1$: $6.485,3.466,2.443,
1.910,1.621,1.434$ at $x=1.2,1.5,2,3,5,10$ — exactly $1+1/\ln x$, as it must be). **Fix:** add the $t$-degree
clause to Thm. A.3(3) and delete the hedge, or demote the asymptotic sentence to a labelled remark.

### **[C-2] see §1 above** — the "$=f_{q,a}^{-1}$" of (C1), line 335, used outside the domain $z>e_q$ its two sources give it.

### **[C-4] see §1 above** — "and with no excluded base", line 419: true but overstated; $a=1$ is outside Part C's window regardless.

### Minor / typo level

- **Line 522, §C.6 table:** $\lambda_5$ at $(q,a)=(0.75,1.20)$ is printed **$0.12002167670$**; the value is
  $0.12002167672219\ldots$, i.e. **$0.12002167672$** to the 11 digits shown. (The other four $\lambda_5$
  entries, and every $p_0,p_1,L,\lambda,h_{\min},g_a'(p_0)$ entry, are correct truncations of my independent
  values.) Recomputed two ways — Schröder-series multiplier of $g_a$ at $p_1$, and `mpmath.diff` — which agree
  to full working precision.
- **Thm. C.2, *Basin* paragraph:** *"the orbit ... leaves $\mathfrak D_a$ ... (it cannot converge, having no
  fixed point below $p_0$)"* does not by itself exclude the limit $x_n\downarrow h_{\min}-1$, the endpoint of
  $\mathfrak D_a$, which is not a point of $\mathfrak D_a$ and so is not covered by "no fixed point below
  $p_0$". One clause fixes it: *if* $x_n\downarrow h_{\min}-1$ then $x_{n+1}=g_a(x_n)\to-\infty$ by Lem. C.1,
  contradicting $x_{n+1}\to h_{\min}-1$. (Everything needed is already in Lem. C.1.)
- **Cor. A.2.1 / D-table row 3:** OEIS access re-tested independently in this session — `oeis.org/A005727`
  and `oeis.org/search?q=id:A005727` both return **HTTP 403**. The **[CITED-unverified]** label and the
  "not load-bearing" disclaimer stand as written; **no upgrade to [CITED] is possible from here.** The twelve
  values $1,1,2,3,8,10,54,-42,944,-5112,47160,-419760$ are independently reproduced from
  $\partial_x^nx^x|_{x=1}$ in sympy, so the mathematics is unaffected. The signed-sequence warning is correct.

---

## 3. What I could **not** break

- **The two-fixed-point structure.** Strict concavity of $\varphi=g_a-\mathrm{id}$ on the *whole* of
  $\mathfrak D_a$ is genuinely established (old part: `third_strip_order.md` Thm. 3.1, a global statement with
  matching hypotheses; new part: a direct two-line computation from (C1)), and it caps the fixed-point count
  at two. The four boundary/interior sign evaluations are each independently justified inside the deformed
  setting — in particular $\varphi(a)>0$ is *not* smuggled in from the classical $a\uparrow\uparrow a>a$.
- **$\lambda_5\in(0,1)$.** Both halves are proved, and the strictness argument is non-circular because
  $p_1>a>1$ is established before it is used.
- **The Koenigs range.** The one place I expected the file to over-claim — "domain all of $\mathbb R$" — is
  correct *because* $\psi_5(1)<0$: the orbit $\lambda_5^y\psi_5(1)$ runs over $(-\infty,0)$, and $\psi_5$ is
  onto $(-\infty,0)$ on $(p_0,p_1)$ precisely because the backward orbit reaches the repelling $p_0$. The file
  proves the finite right endpoint $\lambda_5^{-1}\psi_5(L)$ correctly too.
- **The selection transfer.** All five itemised inputs check out against `third_strip.md` Thm. 3.1's proof as
  written, and no sixth input is smuggled in.
- **Every number in §C.6.** All 45 entries of the two tables (and the residual columns) reproduce on an
  independent 50-dps harness. $\partial_yT^{(4)}>0$ and $\partial_y^2T^{(4)}<0$ at all 25 points.
- **$a_+(q)<2$ and the grid substitution.** $a_+(0.25),a_+(0.5),a_+(0.75),a_+(1)=1.09298805,\ 1.19213425,\
  1.30500885,\ 1.44466786$ — all four confirmed, so $a=1.2$ and $a=1.3$ really are outside regime (A) at
  $q=0.5$ and the substitution in §C.6 is the right call, honestly flagged.

---

## 4. Verdict on citability

> **Theorem C.2 — citable as PROVED.** Apply fix **C-1** (the $h_{\min}<-1$ / $q=1$ contradiction) and add the
> $q=1$ sentence **C-3**. Neither touches the argument: the proof consumes only $h_{\min}<0$, $g_a<L$,
> $g_a(h_{\min})=0$, $g_a\to-\infty$ at $h_{\min}-1$, $g_a(1)=a$, $T_q(a,\cdot)$ strictly increasing, and
> strict concavity on $\mathfrak D_a$ — all of which are established. Optionally tighten the one clause in the
> *Basin* paragraph. **The fixed-point structure, the multiplier bounds and $J_5=(p_0,\infty)$ stand.**
>
> **Definition C.4 and Proposition C.4 — citable as PROVED.** Apply fix **C-2** (say once that $f_{q,a}$
> extends to a bijection $\mathbb R\to X$, so its inverse is $\Phi_q/\Phi_q(a)$ on all of $X$) so that
> (C1) — which Def./Prop. C.4 depend on through $\mathfrak D_a$ — cites a defined object. With that, the
> normalisation, the recurrence, the domain $\mathbb R$ and the range $(p_0,p_1)$ are all correctly proved,
> and independently confirmed to 45+ digits at five $(q,a)$ pairs.
>
> **Prop. C.3, Cor. C.2.1, Prop. C.5, Thm. C.7 and Cor. C.7.1 — citable as PROVED** as written (C-4 is a
> wording softening, not a correction).
>
> **Rem. C.5a's [OPEN]** is correctly labelled: the rank-3 telescoping really does give the wrong inequality,
> and the numerical concavity really does hold at all 25 sample points. Do **not** upgrade it.
>
> **Part B must not be cited in its present form.** Fix **B-1** at all three places (lines 299, 314, 639)
> before this file is used as the collection point for the positivity status of $\partial_aT_q$.

**Priority order for the author:** B-1 (correctness of a reported status; reintroduces a retracted claim) →
C-1 (internal contradiction) → C-2 (undefined object in a load-bearing identity) → C-3 (unstated hypothesis
extension) → A-1 (unjustified asymptotic) → C-4, §C.6 $\lambda_5$ typo, Thm. C.2 basin clause.

---

## 5. Reproduction

Independent of `tests/test_tetration_derivatives.py` throughout.

| script | what it checks |
|---|---|
| `scratch/ref_td_A.py` | (A2a), (A2), (A2b) with $c_0..c_5$, $(x^x)^{(n)}$ for $n\le4$, the twelve $a_n$ |
| `scratch/ref_td_A3.py` | §A.4's $t_3',t_3'',t_3'''$, the second-summand closed form, $\pi'$ |
| `scratch/ref_td_A3b.py` | Thm. A.3: $P_{n,m}$ in the differential ring, $\deg_\ell=m(n-1)$, leading coeff, vs `sympy.diff`, $n\le4$ |
| `scratch/ref_td_A6.py` | the missing $t$-degree bound $\deg_{t_k}P_{n,m}\le m$; leading-term ratios |
| `scratch/ref_td_A7.py` | (A4) vs `mpmath.diff` at three pairs, $n\le7$; $A_n>0$; $A_1=1$ |
| `scratch/ref_td_C.py` | $a_+(q)$ at $q=0.25,0.5,0.75,1$ |
| `scratch/ref_td_C2.py` | full Part C at 50 dps: own Koenigs harness, $L,\lambda,h_e,h_{\min}$; $g_a$ and $g_a^{-1}$ across the extension; $p_0,p_1,\lambda_5,g_a'(p_0)$; $\psi_5$; the 25 $T^{(4)}$ values; recurrence, flow, $\partial_yT^{(4)}>0$, $\partial_y^2T^{(4)}<0$ |
