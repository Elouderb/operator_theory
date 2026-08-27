# Referee report — `theorems/complex_rank.md`

**Card:** 97c1d019 · **Referee:** opus-referee-complexrank · **Date:** 2026-08-26
**Target:** `theorems/complex_rank.md` (807 lines), statements (a)–(d) + sharpenings (S1)–(S3).
**Method:** every statement re-derived from scratch from the definitions in §1; numerics written fresh in
`scratch/ref_cr_*.py` (mpmath, `mp.dps = 30/40`), reusing only `lambertw`. Context read:
`research/feasibility_complex_rank.md` §0/§7, `theorems/rank_velocity.md` §0–§2, `theorems/no_go.md` §3.
The theorem file was **not** edited.

**Legend.** HOLDS / HOLDS WITH FIX / BROKEN.

---

## 0. Verdict (details in §§1–9)

**Verdict.** The two headline results — the monodromy dichotomy (Thm. 4.4) and the corner theorem
($C^3\iff C^\omega\iff(2,2)$, Thm. 5.6) — survive. **One statement is BROKEN** (Thm. 2.8(1), with an
explicit counterexample at $(a,b)=(10,10)$), **one imported definition is BROKEN and propagates to four
places** (Def. 1.3's $\mathcal L_2$ is too narrow — `rank_velocity.md` Rem. 0.2 warned about exactly this),
and there are two wrong numerics, one over-broad corollary, and one circular connectivity step. All are
repairable without touching the main theorems; three of the repairs make the results *stronger*.
Full list in §8, PROVED-list in §9.

---
## 1. (a) Branch points, accumulation, and the "wall" (§2)

**Thm. 2.1 (BP-A), L108–133 — HOLDS.** Re-derived independently: $z_A=-1/e\iff \tfrac ps ue^u=-\tfrac1e$
with $u=\alpha s$, i.e. $ue^u=-s/(ep)$, i.e. $u\in\{W_k(-s/(ep))\}$, and $q=s/(s+u)$ — (BP-A) confirmed.
Numerically $\max_k\max_{(a,b)}|z_A(q_k)+1/e|=2.9\cdot10^{-15}$ over 10 pairs $\times$ 7 indices (the
residual is cancellation in $e^{\alpha s}$ at $(10,10)$, not an error); the $M$-side gives $1.4\cdot10^{-31}$.
Distinctness, $\ne 0$, $\ne1$: confirmed. *Finiteness* is correct and the referee prompt's paraphrase
"needs $p<e^{s-1}$" is exactly what the file proves, via the sharper $\ln p\le s-2$ (checked on 10 pairs).
Essential singularity at $q=0$ and the simple zero at $q=1$: correct as argued ($\alpha$ has a simple pole
at $0$ / simple zero at $1$; $e^{\alpha s}$ is unbounded on $(0,\varepsilon)$ and $\to0$ on
$(-\varepsilon,0)$, so no limit exists at $0$, hence not a pole/removable).

**Cor. 2.2 / Rem. 2.3 (the $M$-exception), L135–150 — HOLDS.** $q^M_k=\infty\iff a^b=e^{ab-1}$; the two
$b=\tfrac12$ roots reproduce ($a=0.158594339563$, $a=3.14619322062$, both giving $a^b-e^{ab-1}=0$ to
40 dps). $b\ln a\le ab-b$ gives $b\ln a-ab+1\le 1-b<0$ for $b>1$ — correct. The exceptional set meets
the *full* locus $\{a^b=ab\}$ only at $(1,1)$: $ab=e^{ab-1}\Rightarrow ab=1\Rightarrow a=1$ — I verified
this survives the widening of $\mathcal L_2$ discussed in §7 below.

**Prop. 2.4, L152–160 — HOLDS.** Checked at 7 pairs: on $\mathcal L_1$, $\zeta=-1/e$ exactly and
$q_0=q_{-1}=s/(s-1)$ to 30 dps ($(2,2)\to4/3$, $(3,\tfrac32)\to9/7$, $(5,\tfrac54)\to25/21$); strictly
inside, $q_0<q^\*<q_{-1}$, both real $>1$ (e.g. $(10,10)$: $1.003999843<1.05263<1.249555498$); outside
($(0.7,0.4)$) the pair is $0.33370\mp0.49124i$. *Gap (cosmetic):* "both $>1$" needs
$W_{-1}(\zeta)>-s$, which is exactly the $p<e^{s-1}$ of Thm. 2.1 (otherwise $q_{-1}<0$); worth one clause.

**Thm. 2.5 (accumulation), L164–187 — HOLDS.** Table reproduced digit-for-digit at $(2,2)$
($k=1,2,5,10,50,200$: $0.532133,0.288120,0.121749,0.062176,0.012669,0.003179$), extended to
$k=\pm1000$ (ratio $0.99975$, $\arg/\pi=\mp0.50029$), confirming $|q_k|\sim s/(2\pi|k|)$ and
$\arg q_k\to\mp\pi/2$ with the file's sign convention ($k\to+\infty$ gives $-\pi/2$).
**Citation flag:** the *content* of the quoted $W_k$ asymptotic is standard and correct, but I could not
verify offline that it is Corless et al. **eq. (4.20)** specifically; the file also renames
$L_1=\ln\zeta$, $L_2=\ln(L_1+2\pi ik)$, whereas the paper's $L_1$ *is* $\ln_k z=\ln z+2\pi ik$. Either
verify the number against the paper or cite it as "Corless et al. 1996 §4 (the large-$|k|$ expansion)".

**Thm. 2.6 (the germ is regular at $q=0$), L191–220 — HOLDS (one line owed).** The fixed-point equation
is right: dividing $(\mathrm E_A)$ by $\alpha$ with $w:=1/\alpha=q/(1-q)$ gives $y+w\ln y=s+w\ln p$, i.e.
$y=s+w\ln(p/y)$. Contraction estimates all check: on $\overline D(s,s/2)$, $\tfrac s2\le|y|\le\tfrac{3s}2$,
$\Re y>0$, $|\ln(s/y)|\le\ln2$, so $|T_w(y)-s|\le|w|M\le\delta$ and $|T_w'|\le2|w|/s\le\tfrac12$;
$r_0=\min\{s/(2M),s/4\}$. Iterating $T_w$ 400 times at 12 points of $|w|=r_0$ for 7 pairs converges to a
fixed point in $K$ every time. **Owed:** the last step ("$A_q(a,b)$ is a positive solution in $K$, hence
$=y(w(q))$") assumes $A_q\in K$; supply it by noting $T_w$ preserves $K\cap\mathbb R=[\tfrac s2,\tfrac{3s}2]$
for real $w>0$, so the fixed point is real positive and therefore *is* the unique positive solution.
Also note $r_0\le s/4$ always, so the `min` in Thm. 2.8(1) below is vacuous.

**Rem. 2.7 (index swing), L222–234 — HOLDS WITH FIX (three wrong entries).** The loop test reproduces:
five loops $|q|=\rho\in[0.05,0.15]$, $(a,b)\in\{(2,3),(2,2),(1.5,4),(0.7,0.4),(5,\tfrac54)\}$, Newton
continuation at 40 dps, $\max|\Delta|=1.1\cdot10^{-43}$ (the file's $2.33\cdot10^{-32}$ at 30 dps is the
same statement). **But the index sequence is wrong.** Independently, at $(2,3)$, $|q|=0.15$, twelve equally
spaced arguments (verified with $N=1200$ fine steps; the winning index has residual $\sim10^{-41}$, the
runner-up $\sim1$, so it is unambiguous):

$$0,\,-3,\,-5,\,\mathbf{-6},\,-5,\,-3,\,\mathbf{-1},\,3,\,5,\,\mathbf{6},\,5,\,3$$

not the file's $0,-3,-5,-5,-5,-3,0,3,5,5,5,3$. Consequently **§0 (S1)'s "the Lambert index … swings
$0\to-5\to0\to+5\to0$" is also wrong**; it is $0\to-6\to-1\to+6\to0$. The correction *strengthens* the
point (the index never returns to $0$ in mid-loop). Fix both places.

**Thm. 2.8(1), L236–260 — BROKEN.** *Statement:* "if $|q_k|<\min\{r_0(a,b)/2,\ s/8\}$ then $q_k$ is not a
singularity of that germ."

*Counterexample:* $(a,b)=(10,10)$. Then $M=|\ln5|+\ln2$, $r_0=s/(2M)=4.3429448$, $s/4=5$, so
$\min\{r_0/2,s/8\}=2.1714724$. The real branch point $q_0=1.00399984303$ satisfies
$|q_0|=1.004<2.1715$. Yet $q_0$ **is** a singularity of the germ of Thm. 2.6: continuing that germ along
the real axis ($q=0.5\to0.9\to1\to1.00399\ldots$) gives
$21.535\to30.644\to100\to235.09\to246.16\to249.90$, converging to the collision value
$-1/\alpha(q_0)=251.009810864$, i.e. the square-root branch point. (`scratch/ref_cr_2.py`.)

*Where the proof fails:* the step "$|w_k|=|q_k|/|1-q_k|\le2|q_k|$ **once $|q_k|\le\tfrac12$**" — the
hypothesis does not deliver $|q_k|\le\tfrac12$. Here $|w(q_0)|=251.01\gg r_0$, so Thm. 2.6 says nothing
at $q_0$. Since $r_0\le s/4$ the `min` is redundant and the true threshold is $s/8$, which exceeds
$\tfrac12$ whenever $s>4$.

*Fix (safe and shorter):* state it in $w$. **If $|w_k|\le r_0(a,b)$ — in particular if
$|q_k|\le\min\{r_0/2,\tfrac12\}$ — then $q_k$ lies in the disc of Thm. 2.6 and is not a singularity of that
germ.** No collision argument is needed. Because $q_k\to0$ (Thm. 2.5) and $w$ is continuous with $w(0)=0$,
all but finitely many $k$ still qualify, so **Thm. 2.8(2),(3) and Cor. 2.9 are unaffected**.

**Thm. 2.8(2)(3), Cor. 2.9 — HOLD WITH A FIX to the connectivity step.** (2) is Thm. 2.5 plus "each $q_k$,
$k\ne0,-1$, is a genuine branch point of $\mathbf A$", and the latter needs the *local* $W_0/W_{-1}$ pair at
$q_k$ to lie on the **same** complete analytic function as the germ at $q=\tfrac12$. The file's argument
(3)(i) asserts this from the transposition itself, which is circular: on $\mathcal L_1$, for instance, the
principal sheet near $q_k$ is labelled $W_k$ (its $u=C\alpha(q)$ sits in $\mathcal R_k$), *not* $W_0$, and
Prop. 3.1 says the principal sheet is unbranched there. **Fix:** get the connectivity from the cut instead —
$\partial D$ maps into $(-\infty,-1/e)$ (Thm. 3.3), and crossing that cut continues $W_0$ into $W_{\mp1}$,
so the $W_{\pm1}$ sheets are on $\mathbf A$; then (ii)'s $z=0$ shift at $q=1$ generates all $W_k$, and
each $q_k$ is a branch point of one of them. Note that (3)(ii) alone cannot start the chain: $W_0$ is
*regular* at $z=0$, so the loop about $q=1$ does not move the principal sheet — as the file's own
measurement (from the $W_{-1}$ sheet) implicitly concedes. Cor. 2.9's "not a natural boundary" and
"$0$ is a non-isolated singular point of the complete analytic function" are correct and are now stated
consistently; I found **no leftover "wall = natural boundary" language** in the theorem file (the memo's
§7 sentence "rank $r=1$ is a natural boundary of the complex-rank plane" is the thing being corrected,
and §6.0's T7 row says so).

**Citation audit against the actual paper** (fetched Corless–Gonnet–Hare–Jeffrey–Knuth 1996, `W-adv-cm.pdf`):

| file's citation | paper | verdict |
|---|---|---|
| Thm. 2.5: "$W_k$ asymptotic is eq. (4.20)" | (4.20) is exactly $W_k(z)=\log z+2\pi ik-\log(\log z+2\pi ik)+\sum\sum c_{km}\ldots$ | **correct**, incl. the file's $L_1=\ln\zeta$, $L_2=\ln(L_1+2\pi ik)$ naming (which is (4.20)'s, not (4.19)'s) |
| Lem. 4.1: "equivalent to eq. (4.22)"; $W=-1+p-\tfrac13p^2+\tfrac{11}{72}p^3-\cdots$, $|p|<\sqrt2$ | (4.22) with $p=+\sqrt{2(ez+1)}$; "This series converges for $\lvert p\rvert<\sqrt2$" | **correct**, including the radius and hence $\lvert z+\tfrac1e\rvert<\tfrac1e$ |
| Thm. 3.3: $\mathcal R_0$, "§4 and Fig. 4" | (4.4) is the separating curve $\{-\eta\cot\eta+\eta i:-\pi<\eta<\pi\}$ "together with $-1$"; Figure 4 is "The ranges of the branches of $W(z)$" | **correct** |
| Thm. 2.8(3): $W_{-1}\leftrightarrow W_1$ at $z=0$ | "The curve separating $W_1$ and $W_{-1}$ is simply $(-\infty,-1]$" | **correct** |

---

## 2. (b) $D(a,b)$, the Möbius picture and $2[r]2=4$ (§3)

**Prop. 3.1 (the germ is the constant $C$), L273–286 — HOLDS.** $\Phi_q$ is affine in $q$, the identity
$\Phi_q(C)=\Phi_q(a)+\Phi_q(b)$ is linear in $\Phi_q$, so it holds for all $q$ once $p=s=C$. Verified:
$\max|W_0(z_A)/\alpha-4|=1.5\cdot10^{-38}$ over 300 random $q\in D(2,2)$ at 40 dps. The parenthetical
warning that Prop. 3.1 is about *one sheet only* is correct and important.

**Thm. 3.3, L288–307 — HOLDS.** $W_0(ue^u)/\alpha=C\iff u=C\alpha\in\mathcal R_0$; $\mathcal R_0$ open,
connected, simply connected; Möbius maps preserve all three; $C+u\ne0$ because $-C\le-4\notin\mathcal
R_0\cap\mathbb R=(-1,\infty)$, so $D$ is a bounded domain. Verified membership on $q\in\{0.001,\ldots\}$.

**Thm. 3.4, L309–332 — HOLDS.** (1) tip $\to q^\*=C/(C-1)$; (2) cusp at $0$; (3) $\mathcal R_0\subset
\{\Re u>-1\}$ since $-\eta\cot\eta\ge-1$, and $\zeta\mapsto C/\zeta$ maps $\{\Re\zeta>C-1\}$ onto
$|q-\tfrac{C}{2(C-1)}|<\tfrac C{2(C-1)}$ — diameter exactly $[0,q^\*]$; (4) real trace $(0,q^\*)$, with
$q<0$ excluded because then $u=C\alpha<-C\le-4$. All confirmed at $C=4$ on a $2\cdot10^5$-point boundary
sweep: $\max|\Im q|=0.34860945$ at $\Re q=0.9559761$ (file: $0.3486094$ at $\approx0.9560$),
$\max\Re q=4/3$, and $\min\bigl(\tfrac23-|q-\tfrac23|\bigr)=0$ — the boundary touches the circle and never
leaves it, as claimed.

**Thm. 3.5, L334–352 — HOLDS WITH FIX (one wrong numeral).** (1) and (3) are right; the real trace
$(0,4/3)$ gives $r\in(1,7/3)$; the germ/labelling split is stated correctly, and the "strip-1 only" clause
(3) is the right guard. **(2) verified exactly:** $\Phi_{3/2}(4)=0.07944154167983593=2\Phi_{3/2}(2)$ (to
40 dps), and $-1/\alpha(3/2)=3<4$, so at $q=3/2$ the value $4$ sits **above** the critical point of
$\Phi_q$ and is the $W_{-1}$ root — I confirm $W_{-1}(z_A(3/2))/\alpha=4.000000000$ exactly, while the
principal root is the other one. **So the $r=7/3$ failure is a relabelling, not a change of value.**
**FIX:** the file's "$A_{1.5}(2,2)=2.18239\ldots$" is **wrong**; the principal value is
$$A_{1.5}(2,2)=2.182420066243\ldots$$
(Newton on $\alpha y+\ln y=\alpha s+\ln p$ and $W_0(z_A)/\alpha$ agree to 15 digits; the residual at
$2.18239$ is $-3.8\cdot10^{-6}$, at $2.18242$ it is $-8\cdot10^{-9}$.) The memo's own table
(`research/feasibility_complex_rank.md` L138) already says $2.1824$, so this is a transcription slip.

**Rem. 3.6 — HOLDS.** The $q>1$ non-injectivity picture, $x^\*=q/(q-1)$, $C<x^\*\iff q<q^\*$: all correct.

**On (S2), "$D$ is the domain of the labelling" — HONEST, with one caveat.** On $\mathcal L_1$ the germ is
the constant $C$ (Prop. 3.1) and the file says so in both Thm. 3.5(2) and §6.0's T1 row, so calling $D$
"the domain of the labelling" is exactly right. **But the theorem must not be read as "the VALUE $4$ is
constant on the whole principal sheet"** and it does not say that: on $\mathcal L_1$ the constant-$C$ germ
**is** the whole sheet (it is entire, Prop. 3.1), so the value is $4$ on all of $\mathbb C\setminus\{0\}$,
not just on $D$; what changes outside $D$ is which $W_k$ you must write to name it. That is stated
correctly in Thm. 3.5(2). Off $\mathcal L_1$ (Rem. 3.7) nothing of the kind is claimed. No overclaim found.

---

## 3. (c) The monodromy dichotomy (§4)

**Lem. 4.1 (fold normal form), L358–378 — HOLDS.** $g'(w)=(1+w)e^w$, $g''(w)=(2+w)e^w$, so
$g'(-1)=0$, $g''(-1)=e^{-1}\ne0$ — a *simple* critical point; the Weierstrass square-root
$\chi(w)=(w+1)\sqrt{e^{-1}(1+h(w))/2}$, $\chi'(-1)=(2e)^{-1/2}$, $\psi'(0)=\sqrt{2e}$: all correct.
The Corless normalisation $\sigma_{\mathrm C}=\sqrt{2e}\,\sigma$ and the radius
$|\sigma_{\mathrm C}|<\sqrt2\iff|z+\tfrac1e|<\tfrac1e$ check against eq. (4.22) verbatim (see the citation
table above). **Cor. 4.2** (local transposition of order 2) follows.

**Lem. 4.3, L382–406 — HOLDS.** $\partial_\alpha z_A=pe^{\alpha s}(1+\alpha s)=0\iff\alpha=-1/s$, and
there $z_A=-p/(es)$, which is $-1/e$ **iff $p=s$**; $\alpha'(q)=-1/q^2\ne0$, so $z_A'(q)=0$ at the same
points. Order exactly 2 on $\mathcal L_1$ (from $\tfrac{d^2}{du^2}(ue^u)|_{-1}=e^{-1}$); simple off it.
Measured $|dz_A/dq|$ at $q_0,q_{-1}$: on $\mathcal L_1$ — $(2,2)\,2.5\cdot10^{-16}$,
$(3,\tfrac32)\,3.0\cdot10^{-16}$, $(5,\tfrac54)\,9.7\cdot10^{-16}$, $(\tfrac65,6)\,1.5\cdot10^{-8}$
(numerically zero at working precision); off — $(2,3)\,1.418/0.332$, $(2,5)\,3.853/0.661$,
$(1.5,4)\,0.894/0.350$, $(10,10)\,84.3/3.53$. Matches the file's table.

**Thm. 4.4 (local dichotomy), L410–447 — HOLDS.** The $m=1$/$m=2$ split, the double winding, and the
"two single-valued germs, glued $C^0$ not $C^1$" description are all correct; the identification of
$y_+$ with the constant $C$ uses $-1/\alpha(q^\*)=C$, which I verify ($\alpha(q^\*)=-1/C$).
**Numerics, written fresh (Newton continuation, $N=1600$–$3000$, 30 dps):**

| loop | result |
|---|---|
| $\mathcal L_1$: $(2,2),(3,\tfrac32),(5,\tfrac54),(\tfrac65,6)$, $|q-q^\*|=0.10$, **both** sheets $k=0,-1$ | RETURNS, $|\Delta|\le2.8\cdot10^{-30}$ (8/8) |
| off: $(2,3),(2,5),(1.5,4),(1.7,4.1)$ about each simple $q_0,q_{-1}$, $\rho=0.05$ | SWAPS every time (e.g. $(2,3)$/$q_0$: $6.4986-3.5589i\to6.4986+3.5589i$; $/q_{-1}$: $1.9844\to3.6315$) |
| off: same four pairs, loop about **both** (rectangle avoiding $q=1$) | RETURNS, $|\Delta|\le1.1\cdot10^{-30}$ |
| $M$ on the full locus $\{a^b=ab\}$: $b=4,3,1.5$ **and $(4,\tfrac12)$, $(7.4767\ldots,0.2)$** | RETURNS, $|\Delta|\le4.7\cdot10^{-30}$ |
| $M$ off locus: $(2,3),(2,5),(1.7,4.1)$, each $q^M_k$ | SWAPS every time |

The file's own table entries for $(2,3)$ are **reproducible but under-specified**: $5.490927-3.47447i$ and
$1.75705\to3.779871$ are the values at radius $\rho=0.08$ (I get $5.0129$ at $0.10$, $6.4986$ at $0.05$).
State the radius in the table.

**Thm. 4.5 (winding-number form), L449–470 — HOLDS ON ITS HYPOTHESES; item (3) OVERREACHES.**
The proof is correct *given* $\Omega$: $\sigma$ is single-valued on $\Omega\setminus B$ iff the enclosed
zero divisor has even multiplicity, which the argument principle identifies with
$n(z_A\circ\gamma,-\tfrac1e)$ — and the parity statement is about the pair $\{y_+,y_-\}$ only. The answer
to "is this proved for arbitrary loops?" is **no, and the file does not claim it is** — the hypotheses
$0,1\notin\Omega$ and $|z_A+\tfrac1e|<\tfrac1e$ *on all of* $\Omega$ are exactly what confines the
discussion to the two branches $W_0,W_{-1}$ (past $|z+\tfrac1e|=1/e$ the pair can be shuffled with
$W_{\pm1}$ through $z=0$). Loops enclosing several $q_\bullet$ *inside such an $\Omega$* are covered,
including mixed orders.

**But "In particular … 3. a loop about both simple branch points of a pair ($N=2$) returns" is not a
corollary of Thm. 4.5 in general.** If $\Omega$ is simply connected and $\gamma\subset\Omega$ encloses
both $q_0,q_{-1}$, then $\Omega$ contains the segment $[q_0,q_{-1}]$; so an admissible $\Omega$ exists only
if $\max_{[q_0,q_{-1}]}|z_A+\tfrac1e|<1/e$. Measured:

| $(a,b)$ | $q_0$ | $q_{-1}$ | $\max_{[q_0,q_{-1}]}|z_A+1/e|$ | admissible $\Omega$? |
|---|---|---|---|---|
| $(2,3)$ | 1.113850 | 1.529543 | 0.0736 | yes |
| $(2,5)$ | 1.056523 | 1.427799 | 0.1577 | yes |
| $(1.5,4)$ | 1.131388 | 1.367165 | 0.0334 | yes |
| $(1.7,4.1)$ | 1.096319 | 1.426619 | 0.0742 | yes |
| **$(10,10)$** | **1.003999843** | **1.249555498** | **1.4715** $>1/e$ | **no** |

So at $(10,10)$ **no** $\Omega$ satisfying the hypotheses contains such a loop, and Thm. 4.5 says nothing.
(The conclusion is still true there: my rectangle $[1.0015,1.35]\times[-0.05,0.05]$, which excludes $q=1$,
gives $|\Delta|=2.4\cdot10^{-30}$ with measured winding $n(z_A\circ\gamma,-1/e)=2$.) **Fix:** either mark
item (3) as holding *when such an $\Omega$ exists* (with the criterion above), or replace the hypothesis
by the weaker and sufficient one "$\gamma$ does not enclose $q=1$", i.e. $n(z_A\circ\gamma,0)=0$, which is
what actually keeps the pair $\{W_0,W_{-1}\}$ invariant — and which holds in all five rows above.

**Cor. 4.6 ($M$-analogue) — BROKEN AS STATED, because of the imported $\mathcal L_2$.** See §7: the
"trivial $\iff(a,b)\in\mathcal L_2$" is false for the $\mathcal L_2$ of Def. 1.3, and true for the full
zero set $\{a^b=ab\}$. Two witnesses with $b<1$: $(4,\tfrac12)$ and $(7.476743906,0.2)$ both have
$a^b=ab$, both give trivial monodromy about $q^{M\*}$ ($|\Delta|=2.5\cdot10^{-30}$, $4.7\cdot10^{-30}$),
and neither is in Def. 1.3's $\mathcal L_2$.

**Rem. 4.7–4.8 — HOLD.** The two independent proofs of the slogan are genuinely independent, and the
$q=1$ logarithmic-branch-point discussion is right ($W_0(0)=0$ regular, $W_k(0)=\infty$ for $k\ne0$).

**Rem. 4.8 / Thm. 2.8(3) measurement — HOLDS, but the description of the $z=0$ action is wrong.**
Tracking $W=\alpha y$ directly (well conditioned near $q=1$, where $y\to\infty$ on non-principal sheets),
$(a,b)=(2,3)$, $|q-1|=0.05$ — a **pure** $q=1$ loop, since $q_0=1.113850$ lies outside — 8000 steps:

$$k_0:\ 0\mapsto0,\quad -1\mapsto+1,\quad +1\mapsto+2,\quad +2\mapsto+3,\quad -2\mapsto-1,\quad
+3\mapsto+4,\quad -3\mapsto-2 .$$

So the file's quoted measurement ("from the $W_{-1}$ sheet … ends on $k=+1$") is **right**, and the
principal sheet is indeed fixed. But "$k\mapsto k+2$" describes only the one row $-1\mapsto+1$; the actual
action is the **shift by one along the chain $\cdots,W_{-2},W_{-1},W_1,W_2,\cdots$** (with $W_0$ fixed),
which is why the orbits are infinite. The file's "sends $W_k\mapsto W_{k\mp1}$ for $k\ge1$ resp. $k\le-1$"
is not a permutation as written ($+1\mapsto0$ and $-1\mapsto0$ collide); replace by the chain shift.
Conclusion (infinite monodromy group) is unaffected. *(For contrast, $|q-1|=0.20$ encircles $q_0$ too and
gives $0\mapsto+1$, $-1\mapsto0$ — a composite, not the $z=0$ generator; the file should say which radius
isolates $q=1$.)*

---

## 4. (d) The corner at $r=2$ (§5)

**Thm. 5.1 — HOLDS.** $F=\Phi_q(y)-\Phi_q(a)-\Phi_q(b)$ and $G=\Phi_q(y)-b\Phi_q(a)$ expand exactly as
written; $F(1,p)=G(0,p)=0$, $\partial_yF(1,p)=1/p$, $\partial_yG(0,p)=1$; IFT applies. The "$q$ times the
$\alpha$-form" remark is right. **Rem. 5.2** — the $\ln\alpha$ cancellation is exactly as displayed
($L_1=\alpha ab+\ln\alpha+b\ln a$, $L_2=\ln\alpha+\ln(ab)+O(1/\alpha)$), giving $M_q=ab+\lambda/\alpha+\cdots$,
i.e. $d_1=\lambda$. Consistent.

**Thm. 5.3 (Taylor coefficients) — HOLDS; re-derived and re-measured.** I redid the order-by-order
substitution independently and obtained (5.1)–(5.3) verbatim, including the intermediate displays. Then I
computed the germs' Cauchy–Taylor coefficients ($240$-point circles, 40 dps) at four pairs:

| $(a,b)$ | $c_1$ | $c_2$ | $c_3$ | $d_1$ | $d_2$ | $d_3$ |
|---|---|---|---|---|---|---|
| $(2,3)$ | 6 | 33 | 199 | 0.287682072452 | 0.239735060376 | 0.200928674964 |
| $(1.7,4.1)$ | 8.1549 | 53.4553695 | 382.72087386 | 0.233960604582 | 0.200393803351 | 0.172206264069 |
| $(0.7,0.4)$ | $-0.2296$ | 0.259448 | $-0.253952906667$ | 1.13029569824 | $-2.90647465261$ | 15.6215493966 |
| $(a_2,b_2)$ | $-0.559825901336$ | 0.6289357535 | $-0.483947919102$ | $-0.559825901329$ | 0.628935753498 | $\approx0$ |

closed forms and measured coefficients agree to all printed digits. Hence
$A''|_{2^-}=2c_2=2c_1(p-1)+c_1^2/p$ and $M''|_{2^+}=2d_2=2\lambda(p-1)/p$ — the prompt's forms — are
correct, with $c_1=L_u=ab(ab-a-b)$ and $\lambda=R_v=(b-1)\ln a-\ln b$ (I checked these are the
`no_go.md` §2 tangent maps at $u=v=\ln-\mathrm{id}$: $L_u=ab[u(a)+u(b)-u(ab)]=p(p-s)$,
$R_v=b\,v(a)-v(ab)=b\ln a-\ln(ab)$). The file's spot checks $(2,3)$: $c_1=6,2c_2=66,d_1=0.2876820725,
2d_2=0.4794701208$ and $(1.7,4.1)$: $2c_2=106.910739$, $2d_2=0.4007876067$ all reproduce.

**Thm. 5.4 ($\Gamma$) — HOLDS.** Every tabulated point reproduces to the printed digits (I re-solved
$L_u=R_v$ for $b$ at each listed $a$): $0.1\to1.03232213,\,25.8814143$; $0.2\to1.09124870$;
$0.3\to1.19121945$; $0.45\to1.62021415$; $0.47\to1.88014988,\,2.22465063$; $1.025\to38.2182380$;
$1.2\to5.30600515$; $2\to2$; $3\to1.51660214$; $6\to1.20500230$; $20\to1.05289882$. The gap is real:
counting sign changes of $L_u-R_v$ over $b\in[10^{-3},10^3]$ gives $2$ for $a\le0.472$, **$0$ for
$a\in[0.4725,1.02)$**, $1$ for $a\ge1.02$ — the lens/fold and the unbounded branch as described.
"Strictly contains $\mathcal L_1\cap\mathcal L_2$": $(1.5,\,2.86183508892)$ has
$L_u=R_v=-0.2965538929\ne0$ and $ab-a-b=-0.0691\ne0$ — **[PROVED]** as claimed. *Minor:* "$\Gamma$ is a
real-analytic curve" needs $\nabla(L_u-R_v)\ne0$ on $\Gamma$; true at $(2,2)$ ($\partial_a=3.5$) but not
argued in general — say "real-analytic variety", or add the gradient check.

**Thm. 5.5 ($C^2$) — criterion HOLDS; the point count is NUMERICAL and the file says so, but Cor. 5.12
does not.** The algebra is right: $c_1=d_1=\lambda$ and $c_2=d_2$ give
$\tfrac{\lambda}{2p}[2(p-1)^2+\lambda]=0$. I reproduce
$(a_2,b_2)=(0.363248758185884207,\ 1.29644489472669865)$, $p=0.470931998065903$,
$L_u=R_v=-0.559825901341076$ — all matching the file. **Note the pretty structural fact the file misses:**
the $C^2$ condition $\lambda(2(p-1)^2+\lambda)=0$ is *literally* $d_3=0$ (compare (5.3)), i.e. the corner is
$C^2$ exactly where the strip-2 germ's cubic coefficient vanishes.

**A much stronger check of "exactly two", offered as a route to closing §6.1's [OPEN].** The first
equation $L_u=-2(p-1)^2$ is **algebraic**: $3p^2-ps-4p+2=0$, i.e.
$$b^2(3a^2-a)-b(a^2+4a)+2=0,$$
a *quadratic in $b$* for each $a$. So the second $C^2$ branch is cut out by **one** transcendental equation
in **one** variable, $h(a):=(b_\pm(a)-1)\ln a-\ln b_\pm(a)+2(a b_\pm(a)-1)^2=0$, along two explicit
algebraic branches. Scanning $a\in[10^{-8},10^{8}]$ on 8001 log-spaced points: branch $b_-$ has
**exactly one** sign change (at $a=0.3632487581858842$, $b=1.296444894726699$ — the file's point) and
branch $b_+$ (which exists only for $a\gtrsim0.3342$) has **none**, with $h>0$ throughout. This is far
better evidence than a grid scan of $(0,60]^2$ and reduces the open problem to a one-variable monotonicity
argument of exactly the kind `rank_velocity.md` Lem. 2.5 already does.

**Thm. 5.6 ($C^3\iff C^\omega\iff(2,2)$) — HOLDS, and the logic is sound.** I re-derived
$c_3$ on the branch $c_1=\lambda=-2v^2$, $c_2=-2v^3/p$ ($v=p-1$):
$c_3=-\tfrac{2v^4}p+\tfrac{4v^5}{p^2}+\tfrac{8v^6}{3p^2}+\tfrac{2v^4}p=\tfrac{4v^5}{p^2}\bigl(1+\tfrac23v\bigr)
=\tfrac{4(p-1)^5(2p+1)}{3p^2}$ — the file's closed form, confirmed numerically at $(a_2,b_2)$:
$c_3=-0.483947919104457687$ from both the closed form and the Cauchy coefficient, versus
$d_3=-2.9\cdot10^{-41}$. $c_3=0$ needs $p=1$ (excluded: then $\lambda=0$) or $p=-\tfrac12$ (impossible),
so **no numerical input is used** — correctly labelled. *"Does $C^\omega$ follow, and from what?"* — yes:
$\lambda=0$ forces $c_1=0$, and the triangular recursions then give $c_n=d_n=0$ for **all** $n$, so both
germs are the constant $p=4$; equivalently Prop. 3.1 and its (1.2)-analogue, since
$(2,2)\in\mathcal L_1\cap\mathcal L_2$. Verified: $z_M(q)=z_A(q)$ at $(2,2)$, so $M_q(2,2)\equiv4$ too.

**Thm. 5.7 / Rem. 5.8 — HOLDS; consistent with `rank_velocity.md` Lem. 2.5.** The two reductions agree:
$\tfrac a{a-1}\ln a=2\ln a-\ln(a-1)$ (Lem. 2.5) and $\tfrac{\ln a}{a-1}=\ln\tfrac a{a-1}$ (Rem. 5.8) are
the same equation, both $=g(a-1)$ with $g(t)=(\tfrac1t-1)\ln(1+t)+\ln t$. I re-ran the shape:
$g(0.25)=-0.717$, $g(0.5)=-0.288$, $g(0.9)=-0.034$, $g(1)=0$, $g(1.1)=+0.028$, $g(2)=0.144$,
$g(5)=0.176$, $g(20)=0.103$, $g(200)=0.0215$ — increasing then decreasing to $0^+$, unique zero $t=1$.
`rank_velocity.md` Lem. 2.5 is flagged there as referee-survived and citable; the citation is legitimate.
**Rem. 5.9** (the $(2,4)$ vs $(2,2)$ coordinate clash with `self_root.md` §5) is correct and worth keeping.

**Cor. 5.10 — HOLDS.** `no_go.md` Thm. 1 is quoted accurately (differentiability at $r=2$ **for all**
$(a,b)$ $\Rightarrow$ tangent $\equiv0$), and the pointwise refinement $\{L_u=R_v\}\supsetneq\{L_u=R_v=0\}
=\mathcal L_1\cap\mathcal L_2$ is right — *given* the $\mathcal L_2$ correction of §7 below
($\{R_v=0\}$ is the **full** zero set $\{a^b=ab\}$, not Def. 1.3's).

**Thm. 5.11 — HOLDS.** The identity-theorem argument is airtight and does not depend on the numerical
point count. (A cleaner version of its second half: a germ of $\mathbf A$ solves $(\mathrm E_A)$ and a germ
of $\mathbf M$ solves $(\mathrm E_M)$; the two equations coincide for all $\alpha$ iff $s=ab$ and $p=a^b$,
i.e. iff $(a,b)\in\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$.) **Cor. 5.12** — the clock/ratio argument is
correct ($L_u/R_v=20.85635698$ at $(2,3)$, $34.85586821$ at $(1.7,4.1)$, reproduced), **but its label
`[PROVED]` is wrong**: it repeats "$C^2$ at exactly $(2,2)$ and $(a_2,b_2)$", which inherits Thm. 5.5's
**[NUMERICAL]** point count.

---

## 5. $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ and the cross-file consistency

Verified above (Thm. 5.7). The reduction, the cited Lem. 2.5 proof, and Rem. 5.8's alternative form all
agree, and `rank_velocity.md`'s own referee round marks Lem. 2.5 **citable as PROVED**. Rem. 5.9 correctly
disposes of the apparent clash with `self_root.md` §5's $\{(2,4)\}$.

---

## 6. The one systematic error: the imported $\mathcal L_2$ is too narrow

**Def. 1.3, L96–100 — BROKEN, and it propagates.** The file imports
$\mathcal L_2=\{a^{b-1}=b,\ b>1\}\cup\{b=1\}$ from `characterization.md` §1. But
`theorems/rank_velocity.md` **Rem. 0.2** flags this *exact* import as a cross-file discrepancy and warns:
"A reader importing the symbol from `characterization.md` must widen it first." The full zero set of
$R_v$ — equivalently of $\{a^b=ab\}$ — also has a $b<1$ branch: $(4,\tfrac12)$, $(7.47674390611,0.2)$,
$(3.0517578125,0.8)$, $(2.78950981752,0.95)$.

Every $M$-side "iff" in this file is therefore false as written:

| line | statement | status under Def. 1.3's $\mathcal L_2$ |
|---|---|---|
| L104 (Lem. 1.4) | "$z_M(q)=ue^u$ identically iff $a^b=ab$ iff $(a,b)\in\mathcal L_2$" | **false**: $(4,\tfrac12)$ has $a^b=ab=2$ |
| L390–393 (Lem. 4.3) | "$z_M=-1/e$ at the critical point iff $a^b=ab$ iff $(a,b)\in\mathcal L_2$" | **false**, same witness |
| L472–476 (Cor. 4.6) | "monodromy of $\mathbf M$ about $q^{M\*}$ trivial **iff** $(a,b)\in\mathcal L_2$" | **false**: measured trivial at $(4,\tfrac12)$, $q^{M\*}=2$, $|\Delta|=2.5\cdot10^{-30}$, and at $(7.4767\ldots,0.2)$, $q^{M\*}=3.0188$, $|\Delta|=4.7\cdot10^{-30}$ |
| L145–147 (Rem. 2.3) | "Since $\mathcal L_2$ lives in $b>1$ (plus $b=1$), the exception is invisible …" | premise false (conclusion survives: $a^b=ab=e^{ab-1}\Rightarrow ab=1\Rightarrow(1,1)$) |
| L735 (Cor. 5.10) | $\{L_u=R_v=0\}=\mathcal L_1\cap\mathcal L_2$ | happens to stay true only because $L_u=0$ forces $a,b>1$ |

**Fix (one paragraph in Def. 1.3):** define $\mathcal L_2:=\{(a,b)\in(0,\infty)^2: a^b=ab\}$ — the full
zero set, which already contains $\{b=1\}$ and $\{(1,1)\}$ — and cite `rank_velocity.md` Rem. 0.1–0.2 for
the branch decomposition and for the warning. Nothing else in the file changes: Thm. 5.7
($\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$) is unaffected because $\mathcal L_1$ forces $b=a/(a-1)>1$
(`rank_velocity.md` says so explicitly), and Rem. 2.3's conclusion survives as computed above. With the
widening, Cor. 4.6 and Cor. 5.10 become **true and sharper** ($\{R_v=0\}=\mathcal L_2$ exactly).

---

## 7. Labels and citations

* **Corless citations: all four verified against the paper** (see the table in §1). No fix needed.
* **Cor. 5.12 is labelled [PROVED]** but restates Thm. 5.5's **[NUMERICAL]** point count. Add the caveat.
* **§0 (S3), L46–48** states "$C^2$ at **exactly two** points" with no label, inside a paragraph headed
  "Everything the memo asked for is proved". Add "(point count **[NUMERICAL]**; see §6.1)".
* **§0 vs summary table:** $a_2=0.3632487581\ldots$ (L48, truncated) vs $0.3632487582\ldots$ (L766,
  rounded). True value $0.3632487581858842$. Pick one convention.
* **Thm. 2.5** is labelled "[PROVED; the $W_k$ asymptotic is CITED, the rate is confirmed NUMERICALLY]" —
  accurate.
* **Thm. 5.3's [CITED] on $c_1,d_1$** (to `rank_velocity.md` Prop. 3.1) is honest; the file re-derives them
  anyway, so it could be upgraded to [PROVED] with the citation kept as a cross-check.
* **Thm. 3.4 "extent NUMERICAL"** — correct labelling; the shape facts (1)–(4) are genuinely proved.
* No leftover "natural boundary"/"wall" inconsistency: L25–33, L107, L225, L255–260, L757, L782 all state
  (S1) the same way.

---

## 8. Must-fix list (in priority order)

1. **Thm. 2.8(1) is false as stated** (L237–239, proof L246–252). Counterexample $(10,10)$, $q_0=1.004$.
   Replace the hypothesis by $|w_k|\le r_0$ (equivalently $|q_k|\le\min\{r_0/2,\tfrac12\}$) and delete the
   collision argument; note $r_0\le s/4$ makes the current `min` vacuous. §2 of this report.
2. **Def. 1.3's $\mathcal L_2$ is too narrow**, breaking Lem. 1.4, Lem. 4.3 ($M$), Cor. 4.6 and the premise
   of Rem. 2.3. Use the full zero set $\{a^b=ab\}$ and cite `rank_velocity.md` Rem. 0.2. §6 above.
3. **$A_{1.5}(2,2)=2.182420066\ldots$, not $2.18239\ldots$** (L337). The memo's own table says $2.1824$.
4. **Rem. 2.7's index sequence is wrong in three places** (L225–227) and so is §0's summary (L29–30):
   it is $0,-3,-5,-6,-5,-3,-1,3,5,6,5,3$, i.e. $0\to-6\to-1\to+6\to0$.
5. **Thm. 4.5's item (3)** is not implied by the theorem for all $(a,b)$: no admissible $\Omega$ exists at
   $(10,10)$. Either qualify item (3) or weaken the hypothesis to "$\gamma$ does not enclose $q=1$".
6. **Thm. 2.8(3)(i) is circular as an argument for connectivity**; route it through the cut on $\partial D$
   instead. Also (ii) alone cannot start the chain, since the pure $q=1$ loop **fixes** $W_0$ (measured).
7. **The $z=0$ action is mis-described** ("$W_k\mapsto W_{k\mp1}$ for $k\ge1$ resp. $k\le-1$" is not a
   permutation): it is the shift along the chain $\cdots W_{-2},W_{-1},W_1,W_2\cdots$. State the radius
   ($|q-1|=0.05$ isolates $q=1$ for $(2,3)$; $0.20$ does not).
8. **Cor. 5.12's [PROVED]** must not swallow the [NUMERICAL] point count; same for §0 (S3).
9. **Cosmetic:** Thm. 2.6's last line owes one sentence (why $A_q\in K$); Prop. 2.4's "both $>1$" owes the
   $p<e^{s-1}$ clause; Thm. 5.4's "real-analytic curve" owes a gradient non-vanishing remark; the §4
   monodromy table should state the loop radius $\rho=0.08$ for the $(2,3)$ rows.

---

## 9. Verdict: what is citable as PROVED

**Citable as PROVED, as they stand:** Thm. 2.1, Cor. 2.2, Rem. 2.3, Prop. 2.4, Thm. 2.5, Thm. 2.6
(modulo one sentence), Cor. 2.9, Prop. 3.1, Thm. 3.3, Thm. 3.4(1)–(4), Thm. 3.5(1)(2)(3) (after the
numeral fix), Rem. 3.6, Lem. 4.1, Cor. 4.2, Lem. 4.3, **Thm. 4.4** (the dichotomy proper — the headline
result), Thm. 4.5 on its stated hypotheses, Rem. 4.7, Thm. 5.1, Rem. 5.2, **Thm. 5.3**, Thm. 5.4 (the
criterion and "strictly contains"), Thm. 5.5's **criterion**, **Thm. 5.6** ($C^3\iff C^\omega\iff(2,2)$,
genuinely numeric-free), Thm. 5.7 (cited), Rem. 5.9, Cor. 5.10, **Thm. 5.11**.

**Citable only after the fix:** Thm. 2.8(1) (fix 1), Thm. 2.8(2)(3) (fix 6–7 — the *conclusions* stand),
Cor. 4.6 and Lem. 1.4/Lem. 4.3's $M$-halves (fix 2), Thm. 4.5 item (3) (fix 5).

**Not PROVED (correctly labelled, and I could not break them either):** the count "exactly two $C^2$
points"; the two-component structure of $\Gamma$; the extent numbers of $D$; the full monodromy group.
My independent reduction of the second $C^2$ branch to a **quadratic in $b$** plus one 1-variable
transcendental equation (§4) is offered as the way to close the first of these.

**Headline assessment.** The two claims the file is actually selling — *(c)* "rank-monodromy is trivial
exactly on the degeneracy locus" and *(d)* "$C^3$ at the corner $\iff(2,2)$" — **survive the attack
intact**, with proofs that are correct and (for (d)) genuinely free of numerical input. The sharpenings
(S1) and (S2) are right and are real improvements on the memo. (S3) is right. The damage is confined to
one false auxiliary bound (Thm. 2.8(1)), one imported definition (fix 2, which makes (c) *stronger* once
repaired), one wrong numeral, one wrong index table, and two over-broad "in particular"s.
