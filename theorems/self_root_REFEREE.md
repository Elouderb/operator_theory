# Adversarial referee report — `theorems/self_root.md`

**Referee:** opus-referee-selfroot · **Card:** 13cfdf65 · **Date:** 2026-08-26 ·
**Target:** `theorems/self_root.md` (708 lines) ·
**Context read:** `theorems/deformed_factorial.md` §0 + Prop. 1.6 (the IFT template).
**Method:** re-derivation by hand of every displayed identity, plus independent
numerics at 40–60 digits (`scratch/ref_sr_1.py` … `ref_sr_6.py`) that never reuse the
paper's own `tests/test_self_root.py`.

Verdicts: **HOLDS** / **HOLDS WITH FIX** (statement true, text needs a correction) /
**BROKEN**.

---

## 1. Strip 1 — Thm 1.1, Prop 1.3, Cor 1.4

**Thm 1.1 (closed form, bijectivity) — HOLDS.** (lines 96–110)
Re-derivation: $s=\tfrac12\Phi_q(n)\Rightarrow s/q=\tfrac{\alpha n}2+\tfrac12\ln n
\Rightarrow \alpha e^{s/q}=\alpha\sqrt n e^{\alpha n/2}$ — the boxed (1.1) is correct.
Bijectivity is genuine, not asserted: $D_q=\Phi_q^{-1}\circ(2\Phi_q)$ is a composite of
increasing bijections $(0,\infty)\to\mathbb R\to\mathbb R\to(0,\infty)$; the middle map
$s\mapsto 2s$ is onto $\mathbb R$, which is the only step that could fail and does not.
Numerics: closed form vs. an independent `findroot` solve of $A_q(a,a)=n$, and vs. the
$W$-form, at $q\in\{0.05,0.2,0.5,0.8,0.95\}\times n\in\{10^{-2},0.3,1,2,3.9,4,4.1,10,10^2,10^6\}$
(50 pairs): **0 mismatches at $10^{-30}$**. Endpoints (4) confirmed
($q=10^{-8}$: $\rho\to n/2$; $q=1-10^{-10}$: $\rho\to\sqrt n$).

**Prop 1.3 (sandwich) — HOLDS.** (lines 117–129)
$h(n/2)=q\ln(n/4)$ and $h(\sqrt n)=(1-q)\sqrt n(2-\sqrt n)$ both re-derived by hand and
correct. The logic ("$h$ strictly increasing with unique zero $a$") is sound because
$h=2\Phi_q-\Phi_q(n)$ is increasing in $a$. Verified at the same 50 $(q,n)$ points,
including the reversed regime $n<4$ and the exact fibre $n=4$ ($a=2$ to $10^{-35}$).

**Cor 1.4 — HOLDS.** Both forms of (1.2) re-derived; the $n\to\infty$ expansion follows
from $\ln a=\ln n-\ln2+o(1)$, which the sandwich supplies. Numerics below (§4 of this report).

---

## 2. Strip 2 — Prop 2.2, Thm 2.3, Cor 2.4

**Prop 2.2 — HOLDS.** (lines 155–186)
$S_q'=\Phi_q+a\Phi_q'=2(1-q)a+q\ln a+q$ ✓; $S_q''=2(1-q)+q/a>0$ on $(0,\infty)$ ✓ —
strict convexity is *global* on $(0,\infty)$ as claimed (note $S_q''\to+\infty$ at $0^+$,
$\to2(1-q)>0$ at $\infty$, so no degeneracy). The minimiser: $S_q'=0\iff 2\alpha a+\ln a=-1
\iff (2\alpha a)e^{2\alpha a}=2\alpha/e$, principal branch since $2\alpha a>0$ — so
$a^\ast=W(2\alpha/e)/(2\alpha)$ ✓, and $a^\ast<1/e$ from $W(x)<x$ ✓.
$m_q=-(1-q)(a^\ast)^2-qa^\ast=-(a^\ast)^2\Phi_q'(a^\ast)$ ✓ (both boxed forms agree).
Numerics at $q\in\{0.05,\dots,0.999\}$: $|S_q'(a^\ast)|<10^{-41}$, $S_q(a^\ast)=m_q$ to
$10^{-42}$, $a^\ast<1/e$ and $a^\ast<e_q$ everywhere; limits $a^\ast\to0,m_q\to0^-$
($q\to0^+$) and $a^\ast\to1/e=0.3678794411\ldots$, $m_q\to-1/e$ ($q\to1^-$) confirmed.

**Thm 2.3 (0/1/2/1 solution count, exact domain) — HOLDS.** (lines 188–214)
The proof's bookkeeping is right, including the subtle point that $0$ is the *missing*
endpoint of $S_q((0,a^\ast])=[m_q,0)$, which is exactly what makes $n\ge e_q$ give one
root and not two. Independent bisection root-count on both monotone pieces at
$q\in\{0.2,0.5,0.8\}$ and $n\in\{\tfrac12 n^{\min},0.999n^{\min},n^{\min},1.0001n^{\min},
\tfrac12(n^{\min}+e_q),0.999e_q,e_q,1.001e_q,1,4,100\}$ reproduces the table **exactly**
(0,0,1,2,2,2,1,1,1,1,1), each root verified by $\Phi_q^{-1}(S_q(a))=n$ to $\le10^{-39}$.

**Cor 2.4 — HOLDS.** (lines 216–239)
Envelope-theorem step is legitimate ($\partial_aS_q(A)=0$). Re-derived the collapse:
$A(\ln A-A)=-A(1+(1+2\alpha)A)$ and $\ln N-N=-\alpha A^2-A-(1+\alpha)N$ give
$-\partial_q\Psi=(1+\alpha)(N-A^2)$ ✓. The positivity chain
$\Phi_q(A^2)-m_q=2(1-q)A^2-A(4-5q)-2q$ ✓, and the two-case bound
($q\le(4-2/e)/5$; else $A(5q-4+2/e)<e^{-1}(1+2/e)=0.6386<2q$) is valid.
Numerics: the closed-form $dN/dq$ matches `mpmath.diff` to relative $10^{-51}$ at
8 values of $q$ (including $q=0.653$, just across the case split); $N-A^2>0$ throughout;
$N$ strictly increasing; $N(10^{-8})=1.57\cdot10^{-7}$, $N(1-10^{-10})=0.69220062752$ vs
$e^{-1/e}=0.69220062756$; $N<e^{-1/e}$ at every sampled $q$ (needed by Thm 3.2's $Q(n)$).

---

## 3. Monotonicity in $q$ — Thm 3.1, Thm 3.2

**Thm 3.1 (strip 1) — HOLDS.** (lines 324–357)
The Prop.-1.6 lesson is applied correctly: the raw numerator $N=2(a-\ln a)-(n-\ln n)$ is
*not* sign-definite, and (3.2) is substituted **before** any sign analysis, collapsing it
to $(2a-n)/q$ resp. $(\ln n-2\ln a)/(1-q)$. Both re-derived. Sign transfer via Prop 1.3 ✓.
Numerics at $n\in\{0.01,0.5,1,2,3.99,4,4.01,9,16,100,10^4\}\times q\in\{0.3,0.7\}$ (22 points):
both closed forms match `diff` to $<10^{-20}$ absolute, and
$\operatorname{sign}=\operatorname{sign}(4-n)$ at every point, with
$d\rho/dq=0$ to $10^{-60}$ at $n=4$.

**Thm 3.2 (strip 2) — HOLDS.** (lines 359–420)
The two collapses of $N$ via (3.4) re-derived ✓. The barrier computations
$\Psi(q,\sqrt n)=\tfrac q2\ln n(\sqrt n-2)$ and $\Psi(q,a_1)=(1-q)(a_1^2-n)$ ✓.
The step most likely to hide an error — that *both* barriers lie above $a_q^\ast$, so that
"$\Psi(q,b)>0\Rightarrow a<b$" is legal on the principal branch — is handled explicitly and
correctly, and it is what lets the $\sqrt n$ barrier work below $e^{-1/e}$ (it reuses
$n^{\min}_q>(a_q^\ast)^2$ from Cor 2.4, which is a genuine dependency, correctly flagged).
The equivalence of the two barrier tests via monotonicity of $t\ln t$ on $[1/e,\infty)$ ✓.
Numerics: $n\in\{0.3,0.5,0.69,0.8,0.999,1,1.001,2,3.99,4,4.01,9,100,10^6\}\times q\in\{0.3,0.7\}$
(26 in-domain points, 2 correctly reported out of domain): both closed forms match `diff`
to $\le10^{-47}$, $\operatorname{sign}=\operatorname{sign}(\ln n\,(2-\sqrt n))$ at every point
(exactly $0$ at $n\in\{1,4\}$), and the sandwich column holds at every point. Separately,
for $n\in\{0.5,0.6,0.65\}<e^{-1/e}$ the threshold $q_\ast(n)$ was located
($0.5580,0.7733,0.8931$) and $a^\ast_{q_\ast(n)}<\rho_{2+q}(n)<\sqrt n$ verified at three
$q$ per $n$, including $q=0.999q_\ast$.

---

## 4. Asymptotics — Thm 4.1, Ref 4.1$'$, Thm 4.2

**Thm 4.1 — HOLDS, and the error order is sharp.** (lines 424–450)
Proof re-checked line by line: the a-priori bound $\delta\in[-\tfrac\kappa2L,0]$ uses
$\sqrt{1-x}\ge1-x$ correctly; with $\delta=O(L)$ the right side of the substituted (4.2) is
$O(L^2)$ and division by $2\sqrt n$ gives $\delta=-\tfrac\kappa4L+O(L^2/\sqrt n)$ ✓.
Numerics ($q\in\{0.3,0.6\}$, $n=10^4,10^6,10^8,10^{10},10^{12},10^{16}$):
$(\rho-\sqrt n)/L\to-\kappa/4$ ($-0.10714286$ at $q=0.3$, $-0.375$ at $q=0.6$; matching to
$4\cdot10^{-8}$ at $n=10^{16}$). The residual after two terms, divided by $L^2/\sqrt n$, stays
in $[0.012,0.18]$ — bounded, so the $O$ **holds**, and it tends to $\kappa^2/32>0$, so the
$O$ is also **sharp** (not an over-estimate).

**Refinement 4.1$'$ — HOLDS (and is better than [NUMERICAL] suggests).** (lines 453–461)
Independently confirmed: $\mathrm{res}_2/(L^2/\sqrt n)$ converges to
$\kappa^2/32+\tfrac{\kappa}{2}(1+\tfrac\kappa4)/L$ to **6 significant digits** at $n=10^{16}$
($0.012179$ vs $0.012179$ at $q=0.3$; $0.098304$ vs $0.098304$ at $q=0.6$). The residual after
three terms is $o(L^3/n)$, i.e. the stated $O(L^3/n)$ holds with room to spare. The
[NUMERICAL] label is honest but conservative; the derivation is the same one iterated and
could be upgraded to [PROVED] with two extra lines.

**Thm 4.2 — HOLDS.** (lines 463–500)
(0) is Thm 2.3 ✓. (1): with $C=\sqrt{2\Phi_q'(n^{\min})/S_q''(a^\ast)}$, the ratios
$(\rho^+-a^\ast)/(C\sqrt{n-n^{\min}})$ and $(a^\ast-\rho^-)/(C\sqrt{n-n^{\min}})$ equal
$1.0000000005$ resp. $0.9999999995$ at $n-n^{\min}=10^{-18}$, for $q\in\{0.3,0.7\}$ — both
sign choices and the constant are right. (2): $\rho^-/e^{W_{-1}(\Phi_q(n)/q)}\to1$ to full
precision as $e_q-n\downarrow0$ ($1.0000000000$ at $10^{-10}$ and $10^{-14}$, $q\in\{0.3,0.7\}$).
The branch choice $W_{-1}$ (not $W_0$) is correct: $w\to-\infty$.

---

## 5. Thm 5.1 / 5.4 — the universal self-root

**Thm 5.1 — HOLDS; the "$\mathcal L_2$" line has a one-line gap. (HOLDS WITH FIX)** (lines 508–535)

*What is right.* ($\Leftarrow$) is the single $q$-free linear identity
$2\Phi_q(2)=4(1-q)+q\ln4=\Phi_q(4)$ ✓ — verified to $0$ (exactly, in 30-digit arithmetic) at
$q\in\{0.001,0.2,0.5,0.8,0.999\}$, with $A_q(2,2)=M_q(2,2)=4.000\ldots0$ to 30 digits.
The referee's specific question — *does ($\Rightarrow$) use only $r\in\{1,2\}$?* — **yes**, and
that is legitimate: Def 5.0 explicitly admits $q=0,1$ as limits, and Def 0.2's table defines
the endpoint operations ($a+b$ at $r=1$, $ab$ at $r=2$). $2a=a^2$ with $a>0$ gives $a=2$
uniquely; $a=0$ is excluded by the standing $a\in(0,\infty)$, and the degenerate
$a=1$ is *not* a counterexample ($1+1=2\ne1$), which the "Intersecting removes $(1,1)$"
clause records correctly.

*The gap.* "**The sets**" argues $(a,n)\in\mathcal L_2\Rightarrow q\mapsto\rho_{2+q}(n)$
constant, then invokes Thm 3.2(2). But Thm 3.2 is stated **only for the principal branch**
$a\ge a_q^\ast$, and $\mathcal L_2$ as defined (Def 5.0) allows $a$ to be *any* positive
solution — including the secondary branch $\rho^-_{2+q}$, which Thm 3.2 says nothing about.
So as written the deduction $\mathcal L_2=\{(1,1),(2,4)\}$ is not closed.

*Fix (one line, two independent options).*
(i) *Endpoints only:* $(a,n)\in\mathcal L_2$ forces $a^2=n$ (at $r=2$) and $a^a=n$ (at $r=3$),
so $a\ln a=2\ln a$, i.e. $\ln a\,(a-2)=0$, i.e. $a\in\{1,2\}$ — no branch analysis needed.
(ii) *Stay interior:* $n=a^2$ and $n^{\min}_q>(a_q^\ast)^2$ (proved inside Cor 2.4) give
$a<a_q^\ast\Rightarrow n<n^{\min}_q\Rightarrow$ no solution; hence $a\ge a_q^\ast$ automatically
and Thm 3.2 does apply.
Either way the **conclusion $\mathcal L_2=\{(1,1),(2,4)\}$ is correct**; only the route needs
patching. Verdict: **HOLDS WITH FIX** (editorial, no change to the theorem).

**Thm 5.4 — HOLDS.** (lines 542–553)
Exact two-step computation, verified: Def 0.2 gives $T_q(a,0)=1$ and
$T_q(a,1)=M_q(a,1)=\Phi_q^{-1}(1\cdot\Phi_q(a))=a$ (checked to $10^{-40}$ at three $a$),
so $T_q(2,2)=M_q(2,T_q(2,1))=M_q(2,2)=\Phi_q^{-1}(2\Phi_q(2))=\Phi_q^{-1}(\Phi_q(4))=4$,
confirmed $=4.0$ exactly at $q\in\{0.2,0.7\}$. The theorem's hypothesis is stated as
$T_q(a,1)=a$ (not $T_q(a,0)=1$), which is the weaker and therefore better hypothesis, and it
is the one actually used — so "**any** function satisfying the defining data" is justified,
and the Koenigs machinery really is not invoked. Remark 5.5's honesty about the divergence of
the Koenigs series at $a=2$ is correct and welcome.

**Cor 5.3 provenance — VERIFIED.** `lean/Hyperops/ConstructionA.lean:141`
(`A_two_two {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : A q 2 2 = 4`) and `:194` (`M_two_two`, same
signature) exist as claimed; `lean/STATUS.md:319–320,364,370,395–396,409` records them with
the clean-axiom audit. The citation is accurate.

---

## 6. Cor 6.3 / Prop 6.4

**Prop 6.1, 6.2, Cor 6.3 — HOLD.** (lines 570–595)
The power law $M_q(M_q(a,b),c)=M_q(a,bc)$ verified to $10^{-42}$ (including a negative $b$);
$A_q(a,a)=M_q(a,2)$ and $\rho_{1+q}=M_q(\cdot,\tfrac12)$ verified exactly at three $n$.
Cor 6.3's derivation — invert $M_q(\cdot,2)$ in its first slot, Prop 6.2(2) with $1/b=\tfrac12$
— is airtight.

**Prop 6.4 — three defects; the *structural* half holds, the "$\ne$" clause is mislabelled.**
(lines 597–615)

1. **"For every strip the diagonal is the next rank at the constant 2" — overstated.**
   Only two of the three strips are covered, because there is no rank-$4$ operation in this
   note: $A_q(a,a)=M_q(a,2)$ (strip 1) and $M_q(a,a)=T_q(a,2)$ (strip 2) are both correct —
   and the second **is** the file's own normalization, since Def 0.2 gives $T_q(a,1)=a$ and
   $T_q(a,2)=M_q(a,T_q(a,1))=M_q(a,a)$ — but the strip-3 instance $T_q(a,a)=P_q(a,2)$ has no
   defined right-hand side. Fix: "for both strips carrying a defined next rank".
2. **"$\rho_{2+q}(n)\ne T_q(n,\tfrac12)$" is labelled [PROVED] but is not proved.** The
   argument given is *"$T_q$ satisfies no power law, therefore the first-slot inverse of
   $T_q(\cdot,2)$ is not $T_q(\cdot,\tfrac12)$"*. Absence of a **general** law
   $T_q(T_q(a,b),c)=T_q(a,bc)$ does not imply failure of the **particular** identity
   $T_q\bigl(T_q(n,\tfrac12),2\bigr)=n$; the inference is a non sequitur. The parenthetical
   at line 613 is candid that the actual evidence is test group 10. Fix: relabel this clause
   **[NUMERICAL]** (or [OPEN]), keeping [PROVED] for the power-law contrast itself. The
   summary table (line 690) inherits the same mislabel.
3. **The clause is also false at the endpoint $q=0$.** Classically $\rho_2(n)=\sqrt
   n=n^{1/2}$ **is** the rank-3 operation at $\tfrac12$ — the file says so itself two lines
   earlier in Cor 6.3's "classical shadows". So $\rho_{2+q}\ne T_q(\cdot,\tfrac12)$ can only
   be asserted for $q\in(0,1)$ (which is the standing convention, but the sentence
   "this is not a coincidence of the two endpoints" invites exactly the wrong reading).
   Additionally $T_q(n,\tfrac12)$ is not even *defined* without choosing a height
   interpolation, and the note's only construction (Koenigs) exists solely for
   $n<a_+(q)$ — so the inequality is interpolation-dependent and locally scoped.
   Fix: state it as "for $q\in(0,1)$ and the Koenigs interpolation on $(1,a_+(q))$".

*Numerical audit of the supporting datum.* At $q=0.8$, $n=1.2642$ I get
$\rho_{2+q}(n)=1.184028$, so the paper's "$1.18400$" should read $1.18403$ (trivial rounding
typo), and against $T_q(n,\tfrac12)=1.15294$ the two disagree in the **second** decimal, not
the third as line 613 claims — the paper *understates* its own gap.

*Section 7 table — VERIFIED independently.* Re-deriving the tangency condition from scratch
($\Phi_q(L)=L\Phi_q(a)$ and $\Phi_q(a)=\Phi_q'(L)$ force $\ln L=1$, hence
$a_+(q)=\Phi_q^{-1}\bigl((1-q)+q/e\bigr)$) reproduces $a_+(0.2)=1.074099$,
$a_+(0.5)=1.192134$, $a_+(0.8)=1.330200$ and $e_q=0.30054,0.56714,0.81555$ — every published
digit correct. The midpoints $1.03705,1.09607,1.16510$ also check out.

---

## 7. §2.6 — the $W$-expressibility discussion

**Prop 2.6.1 (the reduction) — HOLDS.** (lines 261–270)
Re-derived: divide (2.4) by $qa$, add $\ln\alpha$, use $\alpha/q\cdot\Phi_q(n)/u=\lambda/u$,
exponentiate; every step reversible on $a>0$ ✓. Verified numerically: $ue^{u-\lambda/u}-\alpha$
is $\le10^{-39}$ at $q\in\{0.25,0.75\}\times n\in\{1.5,4,50\}$.

**The "not $r$-Lambert / not rational-multiplier generalized $W$" verdict —
HOLDS WITH TWO FIXES.** (lines 285–296)

1. **The essential-singularity argument silently assumes $\lambda\ne0$.**
   $\lambda=\tfrac{(1-q)}{q^2}\Phi_q(n)$ vanishes exactly at $n=e_q$, and there (2.5)
   *degenerates to* $ue^u=\alpha$ — a **plain Lambert equation**, whose solution is
   $a=W(\alpha)/\alpha=e_q$. Verified: at $q=0.25$, $\lambda(e_q)=0$ and the self-root equals
   $e_q=0.34996963165467998014$ to 20 digits; same at $q=0.75$. So there is a genuine fibre
   $n=e_q$ on which $\rho_{2+q}$ **is** $W$-expressible, and the phrase "which has an
   essential singularity at $u=0$" needs "(for $n\ne e_q$)". This does not damage the verdict
   — one fibre does not make a function $W$-expressible — but it is a hole in a
   proof-by-inspection that is explicitly labelled [PROVED].
2. **"Membership in those two classes is settled negatively" overstates what was shown.**
   What is shown is that *equation (2.5), as written*, is not literally an $r$-Lambert or
   rational-multiplier defining equation. That is a statement about **the equation**, not
   about **the function**: a function can satisfy several inequivalent equations, and nothing
   here rules out a change of variable carrying $\rho_{2+q}$ into one of those families. Fix:
   say "equation (2.5) is not an instance of the defining equations of families (1)–(2)", and
   let the [OPEN] paragraph carry the function-level claim — which it already does correctly
   ("we do not claim that no closed form exists"), so this is a scoping repair of one sentence,
   not a retraction.

Otherwise §2.6 is unusually well-behaved: the three citations are all marked
**[CITED-unverified]** with an explicit note about which bibliographic field was not checked,
the general non-expressibility question is **[OPEN]** and is *not* smuggled into a theorem,
and Rem 2.6.2 is explicitly "an expansion, not a closed form". Its coefficient
$\Phi_q'(4)/S_q'(2)$ matches `diff` to $15$ digits at $q\in\{0.001,0.4,0.999\}$, with the
stated endpoint limits $1/4$ and $1/(4(1+\ln2))=0.147654\ldots$ ✓ (I independently confirmed
$\tfrac{d}{dn}e^{W(\ln n)}|_{n=4}=0.1476540\ldots$).

**Cor 1.4 numerics** (deferred from §1): the $n\to\infty$ form has residual
$4.8\cdot10^{-12}$ at $q=0.3,n=10^{12}$ and $4.2\cdot10^{-10}$ at $q=0.8,n=10^{12}$
(consistent with $o(1)$, in fact $O(\ln n/n)$); the $n\to0^+$ form has relative residual
$9.3\cdot10^{-10}$ at $q=0.3,n=10^{-10}$ — both confirmed.

---

## 8. Labels, provenance, minor defects

* **Test suite.** `.venv/bin/python tests/test_self_root.py` → **12/12 groups pass** (431
  lines). The group titles map one-to-one onto the theorem numbers they claim to check; group
  10 does check the $\ne$ claim, confirming it is numerical evidence, not a proof.
* **Lean citation (Cor 5.3)** — verified against source, see §5 above. Accurate.
* **Sources line** (lines 3–8) — `deformed_factorial.md` §0 and Prop 1.6 are used exactly as
  advertised: the "substitute the defining identity into the numerator *before* sign analysis"
  discipline is followed in both Thm 3.1 and Thm 3.2, and both reproduce Prop 1.6's own
  "one delicate point" paragraph verbatim in structure. Good provenance hygiene.
* **Minor: Thm 2.3, secondary branch** (line 213). The domain is given as the open interval
  $(n^{\min}_q,e_q)$ and then a value $\rho^-_{2+q}(n^{\min}_q)=a_q^\ast$ is assigned at a
  point outside it. Read as "extends continuously to $[n^{\min}_q,e_q)$" it is right; as
  written it is inconsistent. One-word fix.
* **Minor: Thm 3.2 table**, last row: "$a^\ast_{q_\ast(n)}<\rho_{2+q}(n)<\sqrt n$" is a
  *range* statement over $q\in(0,q_\ast(n))$, unlike the other rows which are pointwise
  sandwiches between $q$-free barriers. True (verified), but the column heading "sandwich"
  is doing two different jobs.
* **Minor: abstract**, line 20, "the numerator collapsing to $(2a-n)/q$ resp. $(a^2-n)/q$" —
  correct, matches (3.1)/(3.3).
* **Label audit.** Every [PROVED] in the summary table (lines 674–694) is warranted **except**
  the `Cor. 6.3 / Prop. 6.4` row, whose second half ("$\rho_{2+q}\ne T_q(\cdot,\tfrac12)$")
  should be [NUMERICAL]. The [NUMERICAL] on Ref. 4.1$'$ is *over*-cautious (see §4).
  The [OPEN]s in §2.6, §7 and Open Questions 1–5 are all genuinely open and correctly scoped;
  none of them is a proved statement in disguise, and none of the [PROVED]s leans on one.
* **No circularity found.** Cor 2.4's by-product $n^{\min}_q>(a_q^\ast)^2$ is used in Thm
  3.2(2); Thm 3.2 is used in Thm 4.1 and Thm 5.1; Thm 2.3 is used in Thm 3.2(1) and Thm 4.2.
  The dependency graph is a DAG — checked by hand.

---

## 9. Must-fix list

| # | severity | location | issue | fix |
|---|---|---|---|---|
| **1** | **medium (label)** | Prop 6.4, line ~610; summary table line 690 | "$\rho_{2+q}(n)\ne T_q(n,\tfrac12)$" is labelled [PROVED]; the given argument (no general power law for $T_q$) does not imply failure of the particular identity | relabel that clause **[NUMERICAL]**; keep [PROVED] for the power-law contrast |
| **2** | **medium (scope)** | Prop 6.4, same clause | false at $q=0$ ($\sqrt n=n^{1/2}$ *is* rank 3 at $\tfrac12$), and $T_q(\cdot,\tfrac12)$ is undefined outside the Koenigs window | restrict to $q\in(0,1)$ and $n\in(1,a_+(q))$ with the Koenigs interpolation |
| **3** | **medium (gap)** | Thm 5.1, "The sets" paragraph, line ~531 | deduces $\mathcal L_2$ from Thm 3.2(2), which is a **principal-branch** statement, while $\mathcal L_2$ admits secondary-branch solutions | insert one line: at $r=2,3$, $n=a^2$ and $a^a=n$ give $\ln a\,(a-2)=0$; **or** note $n=a^2<(a_q^\ast)^2<n^{\min}_q$ is impossible, so $a\ge a_q^\ast$ |
| **4** | **low (gap)** | §2.6, "essential singularity" sentence, line ~289 | the argument needs $\lambda\ne0$; at $n=e_q$, $\lambda=0$ and (2.5) *is* a plain Lambert equation with root $e_q$ | add "(for $n\ne e_q$; at $n=e_q$ the equation degenerates to $ue^u=\alpha$, root $a=e_q$)" |
| **5** | **low (scope)** | §2.6, "membership in those two classes is settled negatively" | proves non-membership of the **equation**, asserts it of the **class of functions** | reword to "equation (2.5) is not an instance of the defining equations of (1)–(2)" |
| **6** | **low** | Prop 6.4, opening sentence | "For every strip" — only strips 1–2 have a defined next rank | "for both strips carrying a defined next rank" |
| **7** | **trivial** | Prop 6.4 parenthetical, line 613 | $\rho_{2+q}(1.2642)=1.184028$, printed as $1.18400$; and the disagreement is in the **second** decimal, not the third | print $1.18403$; say "second decimal" |
| **8** | **trivial** | Thm 2.3, line 213 | $\rho^-$ domain given open, value assigned at the closed endpoint | "extends continuously to $[n^{\min}_q,e_q)$" |

Nothing on this list changes a theorem statement. **No result was broken.**

---

## 10. Verdict — what is citable as PROVED

**Citable as PROVED, unconditionally** (re-derived here *and* independently reproduced at
40–60 digits):

* **Thm 1.1** — $\rho_{1+q}=\Phi_q^{-1}(\tfrac12\Phi_q)=M_q(\cdot,\tfrac12)=
  \tfrac1\alpha W(\alpha\sqrt n e^{\alpha n/2})$, a bijection $(0,\infty)\to(0,\infty)$.
* **Prop 1.3** (sandwich, both orientations, invariant fibre $n=4$) and **Cor 1.4**.
* **Prop 2.2** ($S_q$ strictly convex on all of $(0,\infty)$; $a_q^\ast=W(2\alpha/e)/(2\alpha)
  \in(0,1/e)$; $m_q=-(a_q^\ast)^2\Phi_q'(a_q^\ast)$) — this is the load-bearing result of §2
  and it is clean.
* **Thm 2.3** — exact domain $[n_q^{\min},\infty)$ and the $0/1/2/1$ count. Reproduced by
  brute-force root counting; the delicate half-open-interval bookkeeping at $n=e_q$ is right.
* **Cor 2.4** — the derivative formula, strict monotonicity, and the limits $0\nearrow e^{-1/e}$,
  including the two-case positivity bound. Its by-product $n^{\min}_q>(a_q^\ast)^2$ is used
  downstream and is itself sound.
* **Thm 3.1, Thm 3.2** — both exact $q$-derivatives and both sign trichotomies
  ($\operatorname{sign}(4-n)$; $\operatorname{sign}(\ln n\,(2-\sqrt n))$), with the correct
  Prop.-1.6 discipline. The $\sqrt n$ / $e^{W(\ln n)}$ sandwich is right, including its
  extension below $e^{-1/e}$.
* **Thm 4.1** ($\sqrt n-\tfrac\kappa4\ln n+O(L^2/\sqrt n)$, error order **sharp**) and
  **Thm 4.2** (no $n\to0^+$ regime; the square-root fold with its exact constant; the
  $e^{W_{-1}}$ secondary branch).
* **Thm 5.1** — the headline. Both directions are correct; only the $\mathcal L_2$ *route*
  needs the one-line patch of must-fix #3, and the conclusion is unaffected.
  This is publishable as stated.
* **Thm 5.4** — $T_q(2,2)=4$ for *every* interpolation obeying $T_q(a,1)=a$,
  $T_q(a,h{+}1)=M_q(a,T_q(a,h))$. Genuinely interpolation-free, correctly not [NUMERICAL].
* **Cor 5.3** — the Lean citation is accurate.
* **Prop 2.6.1** — the reduction $ue^{u-\lambda/u}=\alpha$.
* **Prop 6.1, Prop 6.2, Cor 6.3** — the power law, the two partial inverses, and
  $\rho_{1+q}=M_q(\cdot,\tfrac12)$ as its first-slot inverse.

**Citable as PROVED only after the stated repair:**

* §2.6's non-membership verdict — repair #4 and #5; then it is a correct statement *about
  equation (2.5)*.
* Prop 6.4's structural half (strips 1–2 diagonal $=$ next rank at $2$) — repair #6.

**Not citable as PROVED:**

* **$\rho_{2+q}(n)\ne T_q(n,\tfrac12)$** (Prop 6.4). Numerical evidence only, and endpoint-false
  at $q=0$. Cite as [NUMERICAL].

**Correctly labelled non-proved:** Refinement 4.1$'$ [NUMERICAL] (in fact provable), the §7
strip-3 table [NUMERICAL], and Open Questions 1–5 [OPEN].

*Scripts: `scratch/ref_sr_1.py` … `ref_sr_7.py` (independent of `tests/test_self_root.py`).*
