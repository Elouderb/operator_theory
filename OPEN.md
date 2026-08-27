# OPEN — consolidated open problems

*Last updated: 2026-08-27.*

The deduplicated open-problem list across the 21 theorem files, grouped by the themes of
`RESULTS.md`. Each item gives its source file(s), a one-line statement, and **what would close
it**. Where two files ask the same question in different coordinates, it appears once, under the
theme where it is sharpest, with both sources named.

Definitions: `theorems/DEFINITIONS.md`. Provenance of everything *proved*: `RESULTS.md`.
Two further sections follow the themes: **Known dead ends** (routes that are closed, so they are
not re-attempted) and **Verify-at-source items** (every `[CITED-unverified]` occurrence).

---

## 1. Characterization and the no-go

**(1.1) Reading C — the one-strip characterization under full analyticity.**
*Sources:* `characterization.md` §7.1; `reading_c*.md` (all four); `stationary_rigidity.md` (O1$'$);
`characterization_entire*.md`. Is the solution space of (F1) among functions real-analytic on all
of $(0,\infty)$ exactly $\operatorname{span}\{x,\ln x\}$? Readings A and B are refuted
(`characterization.md` Cor. 1.2, Thm. 2); Reading C is untouched, and `stationary_rigidity.md`
Thm. 6.2$'$ shows the locus-derivative condition (R) does not reach it either.
*What would close it:* the three gaps below — (C0), (C1b), (C2) — since (RC-span) $\Leftarrow$
(C0) $\wedge$ (C1b) $\wedge$ (C2) (`reading_c_round2.md` S5). See 3.1–3.3.

**(1.2) The scale-free gap in the no-go.**
*Source:* `no_go.md` §9(1). Is there a generator-strip rank curve, differentiable at $r=2$ with
**nonzero** tangent, whose junction paths admit no leading-order profile in any scale?
*What would close it:* either such an example (it must have $T\equiv0$ on
$X\times\{1\}\cup\{1\}\times X$ and match second-order data on one strip against first-order data
on the other), or an argument that Prop. 4.6's profile hypothesis is automatic.

**(1.3) Is the Osgood condition (F4) structural?**
*Source:* `no_go.md` §9(2). Is there a reason from the algebra of hyperoperations, rather than
from analysis, why a rank flow's generator field must satisfy an Osgood condition near $H_2$?
*What would close it:* either a realization of Rem. 5.7's $(x^{1/3}+s)^3$ pathology by an actual
rank flow on $H_2+E_w$ (which would be a genuinely surprising flow), or a proof that no such
realization exists — removing (F4) from Theorem 2.

**(1.4) A selection axiom weaker than the scalar-action law.**
*Source:* `no_go.md` §9(3), superseded in part by `wobble_selection.md`. Is there a strictly
weaker, more primitive axiom than the full law $N(a,b+b')=A(N(a,b),N(a,b'))$ that still rules out
the $1$-periodic wobble? *Status:* monotonicity in $b$, real-analyticity in $b$, and real growth
conditions all **fail** (see Known dead ends); **convexity succeeds** (`wobble_selection.md`
Thm. A). What remains open is 2.1 below.

**(1.5) Is the stationary-set equality a characterization of Construction A?**
*Sources:* `rank_velocity.md` §7.2(3); `stationary_rigidity.md` Thm. 3.3. `characterization.md` §2
gives non-Construction-A families preserving $\mathcal L_1$, and `stationary_rigidity.md` Thm. 3.3
shows even the *exact* equality $\{\partial_t=0\}=\mathcal L_1$ for all $t$ does **not** force the
pencil ($C^\infty$ counterexample). *What remains:* the same question under Reading-C regularity.
*What would close it:* settling 1.1; the two are the same question.

---

## 2. Wobble and the selection axioms

**(2.1) A real-variable axiom weaker than convexity on an interval of length $>1$.**
*Source:* `wobble_selection.md` §8(1). E.g. "$F_a'$ has finitely many local extrema per period",
"at most one inflection per period", total positivity, complete monotonicity.
*What would close it:* any such condition must fail for $p_K$ of Prop. A.4 for every $K$ and for
$\varepsilon(\{b\}^2-\{b\})$; exhibit one that does, or prove the family is universal.

**(2.2) Joint convexity, or convexity in $a$ alone.**
*Source:* `wobble_selection.md` §8(2). Does convexity of $(a,b)\mapsto\Phi(N(a,b))$ in the pair, or
in $a$ alone, force $p\equiv0$? (Convexity in $b$ at a single $a$ already suffices.)
*What would close it:* an $a$-only argument, or a counterexample convex in $a$ with $p\not\equiv0$.

**(2.3) A quasi-analytic analogue of (L) $+$ $C^\omega$.**
*Source:* `wobble_selection.md` §8(3). Prop. C.3 uses the identity theorem. Is there a
Denjoy–Carleman class in which the accumulating locus zeros still force $p\equiv0$? Where between
$C^\infty$ and $C^\omega$ does the bump construction die?
*What would close it:* a quasi-analyticity argument at the accumulation point $\ell(b+n)\downarrow1$.

**(2.4) Uniform-in-$t$ selection.**
*Source:* `wobble_selection.md` §8(4). Theorem A is pointwise in $t$ and $a$; for the rank-flow
application one wants a wobble field $t\mapsto p_t$ with $\dot p_0\not\equiv0$. Does imposing
$\Phi_t$-convexity only for $t$ in a set of positive measure still kill $\dot p_0$?

**(2.5) Rank 3: a real-variable axiom selecting *Kneser's* solution.**
*Sources:* `wobble_selection.md` §8(5); `third_strip_order.md` §10(Q3); `third_strip.md` §10(Q5).
Hooshmand's unit-interval convexity selects the non-analytic $\mathrm{uxp}$, **not** Kneser, so the
question is sharper than "is tetration determined by convexity?". Sub-questions: (i) a
higher-order convexity or a different coordinate excluding $\mathrm{uxp}$; (ii) the analogue for
the intermediate generators $\Phi_t$, $0<t<1$; (iii) an analogue of Thm. D.3 — a *single algebraic
identity* at rank 3 replacing the missing exponent law.
*What would close it:* see 5.4 — in the Koenigs coordinate the least order is exactly $1$, so a
positive answer must be a statement about which coordinate is canonical.

---

## 3. Reading C and entire solutions

**(3.1) (C0) $=$ (C1a): $\Lambda\equiv$ const.**
*Sources:* `reading_c.md` L5.6; `reading_c_round2.md` S5. Equivalently: $\mathrm{even}(R)$ bounded
on $\partial\mathbb D$; equivalently $\lim_N R(\zeta^N z)$ bounded.
*What would close it:* proved under tempered boundary growth (Q10), so it suffices to rule out
growth at the scale $\exp(c/|1-z|)$ near $z=\pm1$ for solutions of $(E)$. **Not** obtainable from
the ray (Q11).

**(3.2) (C1b): $\mathcal S(\mathcal B_R)=0$.**
*Source:* `reading_c_round2.md` S2–S3, S5. The Stokes obstruction of the germ at $z=-1$ vanishes.
Not implied by ray-analyticity as such (Q7 exhibits $\mathcal S(\mathcal B_0)\ne0$ for the Fatou
cocycle), though no realisable counterexample is known.
*What would close it:* **not** a theorem about the germ $f$ — the classical local theory computes
the obstruction and it is nonzero on the nearest relative of $\mathcal B_R$. It needs a theorem
about the *disc*: that the germ of an $(E)$-solution at $z=-1$ lies in $\ker\mathcal S$.

**(3.3) (C2): a solution of $(E)$ holomorphic on $\mathbb D$ and analytic at both $z=\pm1$ vanishes.**
*Source:* `reading_c.md` L5.6. True for **entire** solutions (P13, and
`characterization_entire_round2.md` §3.4); open in general. (C1) is *necessary* for (RC-span);
(C2) is the half not known to be.

**(3.4) Which cocycles $\mathcal B$ arise from disc solutions?**
*Source:* `reading_c_round2.md` S3.6. $R\mapsto\mathcal B_R$ is injective; the image is
uncharacterised. *What would close it:* a characterisation would decide 3.2 directly.

**(3.5) Entire solutions of order $1$ with type $\ge\tau^\*$, and of order $>1$.**
*Sources:* `characterization_entire.md` §0 H, §7; `characterization_entire_round2.md` §1.4, §3.5.
Conjecture: every entire solution of (F1) is $Ax$.
*What would close it:* three named routes. **(R1)** is closed as stated (Theorem J — see Known
dead ends); the surviving form is the **uniform kernel bound (K)**: $\sup_M\max_n r^{(M)}(n)<\infty$
for the exact rational kernel, which yields type $<2\pi$. The certified scan shows a slowly rising
envelope ($706\to1098$ over $M\le599$), so (K) is exactly what must be established. **(R2)** —
the imaginary-axis estimate $\log|\Phi(iy)|=o(|y|)$ — has its translation model obstructed
(Prop. 2.2); what survives is the genuine content, the $x^{-1}$ term in $\alpha$. **(R3)** — the
resurgent route — is 3.2 plus an Écalle–Voronin gluing across the repelling petal.

**(3.6) Why does $2\pi$ appear three times?**
*Source:* `characterization_entire_round2.md` §1.4 (M), §3.1. The same constant arises as
$\operatorname{dist}(0,\{s:\lambda(s)=1\})$ (Prop. 1.1), as the extrapolated $\tau_c$
(**NUMERICAL**), and as the first Stokes frequency (§3.1). *What would close it:* an explanation,
i.e. a derivation of one from another; currently a coincidence of three computations.

---

## 4. The deformed factorial and the hierarchy

**(4.1) A deformed exponential, reformulated.**
*Source:* `deformed_factorial.md` §9(1). The naive forms are **dead** (see Known dead ends). Is
there an $E_q$ built neither as a fold of classically-shaped terms nor linearly from
$1/\mathfrak F_q(n)$ — e.g. from a rank-$(2+q)$ operation, or from a Krull-type functional
equation for $E_q$ itself — with $E_q\to\exp$ as $q\to1^-$ and an addition law
$E_q(x+y)=\mathcal C_q(E_q(x),E_q(y))$?
*What would close it:* any answer must evade `deformed_factorial.md` (7.6.1), so it cannot have
$1/\mathfrak F_q(n)$ as its coefficient sequence.

**(4.2) Joint convexity of $(q,x)\mapsto\mathfrak F_q(x)$.**
*Sources:* `deformed_factorial.md` §9(2b); `self_root.md` open (3). Monotonicity in $q$ is proved
(Prop. 1.6) and needed no convexity. *What would close it:* the sign of
$\partial_q^2\mathfrak F_q(x)$, obtainable by differentiating (M) once more; $G_q$ is affine in $q$,
so the whole question is about $\Phi_q^{-1}$ (i.e. about $\alpha$ and the Lambert branch).

**(4.3) An axiom strictly between (C$_2^{[T]}$) and (C$_2$).**
*Source:* `deformed_factorial.md` §9(3). Prop. H.4 kills one bounded interval; Theorem F uses a
half-line; the proof of H(c) needs only $2$-concavity on a sequence $[T_k,T_k+1]$, $T_k\to\infty$.
Is there a selecting condition *not* of that eventual shape — finitely many inflections per
period, total positivity, complete monotonicity? Any such must fail for the Prop. H.4 family.
(Same shape as 2.1; kept separate because the object is $\mathfrak F_q$, not the wobble.)

**(4.4) Sharpness of the impostor window over all profiles.**
*Sources:* `deformed_hierarchy.md` §8(1); `deformed_factorial.md` Rem. G.2;
`third_strip_order.md` §10(Q2). $(1-q)(2\pi)^{-(k+1)}$ is optimal for the profile $\cos2\pi x$; the
exact supremum of $\|p\|$ over all $1$-periodic $C^{k+1}$ defects with $p(1)=0$ preserving
$k$-convexity is not determined. *What would close it:* a closed-form admissible set for a general
profile — the third-strip version is harder because $\eta'$ varies log-periodically along the orbit.

**(4.5) The invariant points $x_k^\star$.**
*Source:* `deformed_hierarchy.md` §8(2). Is $(x_k^\star)_{k\ge1}=3,\,2.8836\ldots,\,2.8171\ldots$
decreasing for all $k$, and what is its limit? *What would close it:* a generalized-Stirling
expansion of $L_k$, i.e. 4.6.

**(4.6) A level-$k$ Stirling formula.**
*Source:* `deformed_hierarchy.md` §8(3). Theorem S has no analogue at level $k$: the polynomial
half is exact, the log half needs the asymptotics of $\zeta'(-m,x)$ for $m\le k-1$. "Routine but
not done."

**(4.7) Lower regularity in Proposition C.**
*Source:* `deformed_hierarchy.md` §8(4). The $C^{k+1}$ analogue of Prop. H.3, with period decrement
$f_k^{(k+1)}(T)-f_k^{(k+1)}(T+1)=-q\,\ell_{k-1}^{(k+1)}(T)$ in place of $q/T^2$; "should go through
verbatim", not written out.

**(4.8) Other generators; the conjectured least order $k+d$.**
*Source:* `deformed_hierarchy.md` §8(5). For a generator with inhomogeneity
$g=$ (polynomial of degree $d$) $+$ (log-type), is the least selecting order at level $k$ equal to
$k+d$? Our case is $d=1$; the impostor window would be (leading coefficient)$\cdot(2\pi)^{-(k+d)}$.

**(4.9) Non-integer levels $\mathfrak F^{[s]}_q$.**
*Source:* `deformed_hierarchy.md` §8(6). A fractional-iteration family would connect this ladder to
the rank-continuity programme. *What would close it:* the $\lambda$-closed form (Thm. 0.7) is the
natural starting point, since $\binom{x-t+k-1}{k-1}$ is already defined for real $k$.

**(4.10) Formalization of the hierarchy.**
*Source:* `deformed_hierarchy.md` §8(7). Lem. 0.4 and the kernel identity $(*)$ are within reach;
the Sign Lemma needs Hurwitz-zeta derivatives, which Mathlib lacks in the required form.

---

## 5. The third strip

**(5.1) (O1) Base-monotonicity: $D=\partial_aV_a>0$ on the forward orbit.**
*Sources:* `super_root_path.md` (O1), Thm. 2.8; `base_monotonicity.md` Thm. 4.2, §5.
This is the single largest conditional in the third-strip block: `super_root_path.md` Cor. 3.2,
Thm. 3.4, Rem. 4.7(1) and Rem. 6.1 all read "PROVED **given** Thm. 2.8", and Thm. 2.8 is
**NUMERICAL** for real $h\in(0,1)$.
*Status:* integer $h$ is proved (Prop. 2.2, no Koenigs needed); $h<0$ is **false** (Prop. 2.5);
$D>0$ on the whole basin is **false** (Rem. 2.6a), so the hypothesis must stay confined to the
forward orbit; a genuine unconditional sub-window $|a-1|<\epsilon_q$ exists
(`base_monotonicity.md` Thm. 4.1, with $\epsilon_q$ **non-effective**, collapsing as $q\uparrow1$).
*What would close it:* the scalar inequality (M) of `base_monotonicity.md` Thm. 4.2 on the upper
half $a>1$ (numerically $\min_{\mathcal O_+}D\ge0.866$ out to $t=10^{-6}$, $t=1-10^{-5}$), plus the
lower half $a<1$ where Thm. 2.6 shows the surviving inhomogeneous term changes sign — the problem
is genuinely one-sided. Equivalently: show the regular iterate of the translation family
$H_\gamma=\gamma+Q$ increases in $\gamma$ for every positive time. Prop. 2.8's Abel-cocycle
criterion is an *equivalence* and is strictly weaker than $D>0$, so it is the better target.

**(5.2) (Q1) The $q\to0$ gap: prove `third_strip.md` Prop. 5.3.**
*Source:* `third_strip.md` §10(Q1), Rem. 5.4. $T_q(a,h)\to a^h$ for $0<a<1$ is PARTIAL.
*What would close it:* a Koenigs estimate uniform under $L(q)\to0$, e.g. after the rescaling
$y\mapsto y/L(q)$ — this would also yield the right rank-tangent of §6, turning the rank-3 kink
from **NUMERICAL** into **PROVED**.

**(5.3) (Q2) Uniformity in $a$ up to the parabolic boundary $a_+(q)$.**
*Sources:* `third_strip.md` §10(Q2); `third_strip_order.md` §10(Q4); `super_root_path.md` (O4).
All $q\to1$ estimates are on compacta of regime (A); as $a\uparrow a_+(q)$ the Schröder
denominators $\lambda-\lambda^n$ degenerate. Related: identify
$\Theta^+_q(h)=\lim_{a\uparrow a_+(q)}T_q(a,h)$ with the **parabolic (Fatou) regular iterate** at
$\lambda=1$, where Koenigs is unavailable (the limit exists, monotone and bounded by $e$).
*What would close it:* a statement matched to a Fatou coordinate rather than a Koenigs one.

**(5.4) (Q3) Does complete monotonicity select in the natural coordinate?**
*Source:* `third_strip_order.md` §10(Q3). Thm. 5.1 kills every *finite* order; numerically the
order-$k$ window shrinks like $(|\ln\lambda|/2\pi)^{k+1}$ for the profile $\cos2\pi h$. Does
"$\operatorname{sign}T^{(k+1)}=\sigma(-1)^{k+1}$ on $[B,\infty)$ for every $k$" select $T_q$?
*What would close it:* a proof quantifying over **all** defects $p$, where no geometric decay has
been shown. It would be the first positive selection theorem in the natural coordinate.

**(5.5) (Q1 of `third_strip_order.md`) The Koenigs wobble at infinity for $a<1$.**
Three questions in increasing difficulty: (a) prove $\eta'(y)-R(\ln y)\to0$ with $R$
$|\ln\kappa|$-periodic; (b) prove $\operatorname{mean}R=\ln\kappa/\ln\lambda$ (verified to 10
digits at every pair tested — a clean new conjecture); (c) characterise
$\{(q,a)\in(\mathrm A):\min R>0\}$, i.e. the sub-region where Thm. 4.1 applies for $a<1$.
Numerically $\min R$ crosses $0$ between $q=0.9$ and $q=0.99$. **This replaced a first-version Q1
that asked for a proof of a false statement** (see Known dead ends).

**(5.6) $m=\inf\eta'>0$ for $e_q<a<1$.**
*Source:* `third_strip_order.md` §9. **OPEN, and false somewhere in regime (A)** — the exact
sub-region is uncharacterised. Thm. 4.1's lower half is conditional on it.

**(5.7) (Q3 of `third_strip.md`) Minimal-winding uniqueness in regime (B).**
Close the holomorphy gap in Prop. 7.4 (it needs holomorphy of the competitors and single-valuedness
of $\psi^{-1}$ along the spiral), or find a real-variable substitute. Theorem 3.1 provably has none
in regime (B) (Prop. 7.2: no real solution).

**(5.8) (Q5) Regime (C): a canonical odd half-step.**
*Source:* `third_strip.md` §10(Q5). Is there a canonical odd half-step joining the two branches of
the $2$-cycle? Checkpoint Candidate 7's swap-matrix derivation is "a formal object", and that
judgement stands.

**(5.9) (Q6) Lean: Koenigs/Schröder.**
*Source:* `third_strip.md` §10(Q6). Not in Mathlib. A *real* Koenigs theorem on an interval via the
uniform limit $\lambda^{-n}(f^{\circ n}-L)$ is a plausible 400–800-line development; the file's own
recommendation is to **formalize Theorem 3.1 conditionally on a `Koenigs` hypothesis bundle**, not
the existence theorem (then Thm. 3.1 is ~30 lines reusing `Hyperops.periodic_convexOn_const`).

---

## 6. Rank as a variable

**(6.1) The unified sign law for $k\ge3$.**
*Source:* `rank_velocity.md` §7.2(1) — this subsumes the file's old questions 1 and 4.
Does $\operatorname{sign}\partial_q(a[k+q]b)=\operatorname{sign}(a[k+q]b-a[k]b)$ hold for every $k$?
**PROVED** for $k=1,2$; **NUMERICAL** for $k=3$.
*What would close it:* the numerator of (V3) is not visibly sign-definite because $\psi_{q,a}$ has
no affine-in-$q$ decomposition. Proposed route: solve (5.1) by the telescoping series
$\partial_q\psi=\sum_{k\ge0}\lambda^{-k-1}[\cdots]$ and show every term carries the sign of the
strip-2 velocity $\operatorname{sign}(a^{f^{\circ k}(y)}-af^{\circ k}(y))$ — constant in $k$ on
regime (A)? Not checked.

**(6.2) Beyond regime (A) — and why the only interesting test is out of scope.**
*Source:* `rank_velocity.md` §7.2(2), Lem. 5.6. **Every** nontrivial integer-$h$ branch of
$\mathcal L_3$ has $a_h>e^{1/e}>a_+(q)$, so regime (A) sees none of them. Does a $T_q$ exist at
$a=2$ (no attracting real fixed point) for which $2[3+q]2$ is still $q$-independent? Since
$2[3]2=4=2[2]2$, $(2,2)$ *should* be stationary on strip 3, extending Cor. 2.3 to $r\in[1,4]$.

**(6.3) Higher strips, constructively.**
*Source:* `rank_velocity.md` §7.2(4). Each strip is built by Koenigs linearization of the previous
one, so the domain shrinks (Obs. 5.0 already costs strip 3 all of $a\ge e^{1/e}$). Is there a
construction whose regime survives to every $k$, and on which 6.1 can even be posed?

**(6.4) A closed form for $\rho_{2+q}$, or a proof there is none.**
*Sources:* `self_root.md` §2.6 and open (1). Is (2.5) solvable by a named special function? Is
$\rho_{2+q}$ Liouvillian over $\mathbb C(n,q)$ with $W$ adjoined? *Status:* §2.6 rules out two
specific families ($r$-Lambert and rational-multiplier generalized-$W$) — the equation has an
essential singularity at $u=0$. *What would close it:* a differential-Galois argument, not attempted.

**(6.5) Joint regularity of $(q,n)\mapsto\rho_{2+q}(n)$ at the fold curve.**
*Source:* `self_root.md` open (2). The IFT gives joint analyticity on $n>n_q^{\min}$; the boundary
behaviour at $n=n_q^{\min}(q)$, where the two branches meet, is described only to leading order.
Is the fold curve the only singularity?

**(6.6) Concavity of $n\mapsto\rho_{2+q}(n)$.**
*Source:* `self_root.md` open (3). Numerically yes on the principal branch away from the fold; not
proved. Same family as 4.2.

**(6.7) Strip-3 self-roots and rank inverses.**
*Sources:* `self_root.md` open (4) and §7; `rank_velocity.md`. Existence / uniqueness / domain of
$\rho_{3+q}$ once a strip-3 interpolation is selected **beyond** $a_+(q)$; and whether the
invariant fibre set is again $\{1,4\}$ or grows. `self_root.md` §7 is **NUMERICAL / OPEN**.

**(6.8) Is $\{(2,4)\}$ characterised by a deformation-free principle?**
*Source:* `self_root.md` open (5). Thm. 5.1's sufficiency reduces to $\Phi_q(4)/\Phi_q(2)\equiv2$.
For which generators $g$ does $g(a^2)=a\,g(a)$ hold at some $a\ne1$? ($a=2$ works for the whole
family because it works for both $\mathrm{id}$ and $\ln$.)

**(6.9) Rank-$r$ operations for $r\in[0,1)$.**
*Source:* `inverse_structure.md` (O3), Prop. 3.3. No rank-$0$ operation of either strip form exists
(proved); whether **any** generator-type family defines ranks in $[0,1)$ at all is open.

**(6.10) $\mathcal K_4$ and the class filtration above rank 3.**
*Sources:* `inverse_structure.md` (O1), (O2), (O6); `super_root_path.md` (O2). Is
$\mathcal K_4=\mathcal K_3(\psi_a,\psi_a^{-1})$? Is the third super-root in $\mathcal E(W)$ or in
$\mathcal K_4$? The "ranks that contain it" column of §5.5 is proved minimal only in its first two
rows; every other minimality claim on the rank line is open. See 7.1.

**(6.11) A common **affine** linearizing coordinate for the base maps.**
*Source:* `inverse_structure.md` (O5), Rem. 4.3. Theorem 4.1 does **not** settle it; the file's own
argument there is labelled **[ARGUED]**, not proved.

**(6.12) Theorem 4.5 outside its window.**
*Source:* `inverse_structure.md` (O4). No exponent law at rank $3+q$ is proved for the stated
window; the cases $e_q<a<1$ and heights $b<1$ are open.

**(6.13) Complex-rank monodromy and germ radius.**
*Source:* `complex_rank.md` §6.1. Five items: the full monodromy group of $\mathbf A$ (believed to
be $W$'s branch structure transported by a Möbius map, with no extra hyperoperation content); the
**exact** radius of holomorphy of the germ at $q=0$ (Thm. 2.6 gives a lower bound only) and the
nearest genuine singularity; off-locus $D(a,b)$ in closed form (Rem. 3.7 — "probably does not
exist"); Thm. 4.5 under the weaker hypothesis "$\gamma$ does not enclose $q=1$", which would make
Rem. 4.5a unconditional; and the step size of the $z=0$ chain shift at $q=1$ (one step vs two —
only the *infiniteness* of the orbit is used anywhere, so nothing downstream depends on it).

**(6.14) ~~The second $C^2$ point~~ (**CLOSED**), and the structure of $\Gamma$.**
*Source:* `complex_rank.md` §6.1, Prop. 5.6a, §5.4′. The first half is **closed**: `complex_rank.md`
§5.4′ (Thm. 5.6g, 2026-08-26) proves $(a_2,b_2)=(0.363248758185884206674\ldots,
1.296444894726698647287\ldots)$ is the only non-$(2,2)$ solution — $g_+>0$ on all of
$(\tfrac13,\infty)$ and $g_-$ has exactly one zero — by analytic tails with explicit thresholds
(Lem. 5.6e) plus a $256$-bit `arb` interval certificate on the two compact middles
(Prop. 5.6f; `scratch/complex_rank_c2_certificate.py`, test group 9). **[PROVED (computer-assisted)]**
*Still open:* the two-component structure of $\Gamma$ (Thm. 5.4) and whether $\Gamma$ is everywhere
smooth ($\nabla(L_u-R_v)\ne0$), checked only at $(2,2)$. **That component count is now the only
remaining numerical input in `complex_rank.md` §5**; Thms. 5.6, 5.6g and 5.11 do **not** depend on it.

**(6.15) Sharpening the wobble mechanism (O2) and dropping strict concavity (O3), (O4).**
*Source:* `stationary_rigidity.md` §6.3. (O2): if $\Theta\in\mathcal S_1$ is $C^2$ with
$\limsup x^2|\Theta''(x)|=\infty$, must every admissible path through $\Theta$ have extra
stationary points for a.e. $t$? — the missing step is a lower bound on the oscillation of
$s\mapsto\int_s^{s+\sigma}w_t'$, a non-cancellation statement for the $C$-orbit generations.
(O3): a weaker checkable condition (total positivity, a Chebyshev-system condition on $\{1,w_t\}$)
under which $\mathcal E(w_t)$ is still a single curve. (O4): the unclassified stratum
$\mathcal W_t\ge0$ with interior zeros, between pure gauge and strict concavity.

---

## 7. The transcendence ladder

**(7.1) Rung (C): $W_2\notin\mathcal E(W)$, i.e. $\ell(3)\ge2$.**
*Sources:* `third_superroot_transcendence.md` §5.2, Problem 3.6; `super_root_path.md` (O2);
`inverse_structure.md` (O1). **The only open rung.** Every $W_n$ is non-Liouvillian (Thm. 2.7,
Rosenlicht read at source), so $\ell(h)\ne0$ for every finite $h\ge2$ — but $\mathcal E(W)$ is not
a Liouvillian class, so nothing in Liouville–Rosenlicht theory decides membership in it.
*What would close it:* **Problem 3.6** — a Rosenlicht/Singer-type normal form for $W$-elementary
towers. Prop. 3.7 reduces it to towers *ending* in a $W$-step; Cor. 4.3 kills $W\circ g$ for
elementary $g$ and Cor. 4.4 kills rational $g$, so the residual case is: is $W_2$ algebraic over
$F(W(g))$ with $F$ elementary and $g\in F$ non-rational?

**(7.2) A Hardy-field closure statement for $\mathbb L_W$.**
*Source:* `third_superroot_transcendence.md` §5.3(5), §3.3(3). Would settle 7.1 by the transseries
route, and would upgrade Prop. 3.5's infinite $W$-nesting from a construction to a proof.

**(7.3) The $n$-dependent floors: $\operatorname{trdeg}\mathbb C\langle N_n\rangle=n+1$ and $\operatorname{ord}W_n=n$ for $n\ge3$.**
*Source:* `third_superroot_transcendence.md` Rem. 4.2, §5.3(3). Proved for $n\le2$; only upper
bounds for all $n$. *What would close it:* elimination computations, "likely mechanisable"; they
would give an $n$-graded refinement of the (now uniform) non-elementarity.

**(7.4) A Ritt-side proof of $N_n\notin\mathfrak C$.**
*Source:* `third_superroot_transcendence.md` §5.3(4), §1.6. The conclusion is no longer in doubt;
only a proof that never leaves the compositional picture is missing.

**(7.5) The deformed column $N^{(q)}_n$, and $\rho_{2+q}\notin\mathcal E(W)$?**
*Sources:* `third_superroot_transcendence.md` §5.3(6), §4.4(4); `super_root_path.md` (O3), Rem. 5.3.
Theorem 2.1's dominance lemma and the exponential pairs of Theorem 2.7 both have to be redone with
$\Phi_q^{-1}$ in place of $\exp$. Only this would make `super_root_path.md` Thm. 5.2's
non-monotonicity of transcendence a statement about the **deformed** column too — as it stands it
is proved at $q=1$ only, for $h\in\{1,2,\infty\}$.

---

## Known dead ends

Routes that are **closed**, together with the statement that closes them. Recorded so that they
are not re-derived. Several were live conjectures in a round-1 draft and were retracted.

**(D1) Majorant descent cannot pass $\tau^\*$.**
`characterization_entire_round2.md` §1.2, Scorecard J — **[PROVED]**. The constraint pair
(i) triangle inequality on the descent (1.1) or any of its iterates, (ii) the type-$\sigma$ a
priori bound, has a non-zero non-negative solution whenever $\sigma>\tau^\*=1.2564\ldots$. So no
deduction using only (i)+(ii) — in particular no bound $\||T|^p\|_w<1$ for the **majorant**
operator $|T|$ — can prove $c\equiv0$ beyond $\tau^\*$. Round 1's route (R1) is impossible **in
that form**; $\tau^\*$ is the exact ceiling of the method class, not an artefact of a crude
estimate. What survives is the *exact-kernel* bound (K) — see 3.5.

**(D2) The transfer-operator route to the entire question.**
`characterization_entire.md` §0 E, §7.5 — **[PROVED]**. On $H^\infty(D(0,R))$, $R>(1+\sqrt2)/2$,
the unweighted transfer operator of $q(w)=w^2+\tfrac14$ has $\operatorname{spec}=\{2,0\}$ and
eigenvalue-$1$ eigenspace $\{0\}$ — trivial for a trivial reason. Settled **negatively as a route**,
not as a counterexample.

**(D3) The $\Leftarrow$ direction of the Stokes equivalence.**
`characterization_entire_round2.md` Thm. 3.1, §3.4.1 — **[withdrawn]**. Forward direction only:
$\Phi=Ax\Rightarrow\mathcal S(\mathcal B_R)=0$ is proved (trivially); the converse is **not**, and
round 1's monodromy argument for it is withdrawn — it required an object which
`reading_c_round2.md` S2.3 proves does not exist for this germ. §3.4.1 ("why the converse does not
follow from entirety alone") is itself labelled a withdrawn claim. The converse is exactly (C1b)
plus an Écalle–Voronin gluing across the repelling side.

**(D4) No classical theorem closes (C1b), and the repelling solution is $\Lambda$-blind.**
`reading_c_round2.md` §S4.1 (Q11), "Which classical theorem would close (C1)?" — **[PROVED]** for
the route. The classical local theory (Leau–Fatou, resurgence of the Fatou coordinate,
Écalle–Voronin via resurgence) *computes* the obstruction, and for the nearest relative of
$\mathcal B_R$ it can reach — the Fatou cocycle $\mathcal B_0$ — it makes the obstruction
**nonzero** (Q7). The route "$\mathcal D_{\rm rep}$ bounded $+$ $\Phi$ periodic $\Rightarrow$
(C0$'$)" is **empty**: every object it sees is blind to $\Lambda$. (The stronger claim "no local
datum can give (C0)" is **[HEURISTIC]**, not proved.) What is needed is a theorem about the *disc*,
not about the germ.

**(D5) Additive $1$-periodic freedom, and the multiplicative freedom, in Reading C.**
`reading_c.md` P5 (L3.3) and P7 (L4.4–Cor. L4.5) — **[PROVED]**. $D+\Pi\circ\alpha$ solves $(E)$
iff $\Pi\circ\alpha\equiv0$ (because $\alpha$ is *even*, P3); and the genuine homogeneous freedom
$T\circ\zeta=2T$ is killed outright by analyticity at $z=-1$. All the "soft" freedom one might
expect is therefore gone; the difficulty is not a moduli count.

**(D6) Locus-based rigidity hypotheses.**
`stationary_rigidity.md` Obs. 3.1, Thm. 3.3, Thm. 6.1, Thm. 6.2, Thm. 6.2$'$ — **[PROVED]**.
Every $\Theta\in C_c^\infty((0,1))$ solves (F1) **and** (F2) exactly, and there is an explicit
$C^\infty$ non-pencil family with $\mathcal Z_t=\mathcal L_1$ **exactly**, for every $t$ — so the
rigidity conjecture is FALSE. Adding the locus-derivative condition (R) changes nothing
(Thm. 6.1), and the counterexample can be taken real-analytic on $(1,\infty)$ on all of $X^2$
(Thm. 6.2$'$, Whitney–Seeley), i.e. it survives at Reading B. Only **Reading C** survives, and it
is untouched by (R). Related trap: with the *default* weight $\lambda(t)=\varepsilon t(1-t)^2$ the
construction fails for a recorded reason (Rem. 3.6).

**(D7) The second-strip conjecture, outright.**
`characterization.md` Thm. 3, Cor. 3.2, Cor. 3.3 — **[PROVED]**. (F2) is solved completely by
$\Phi(x)=\ln x\cdot h(x/\ln x)$ with $h$ arbitrary, and $\Phi(x)=x-(\ln x)^2/x$ is a real-analytic
counterexample **on all of $(0,\infty)$**. There is no Reading-C escape on the second strip.

**(D8) Fold-based infinite series: the naive deformed exponential and zeta.**
`deformed_factorial.md` Rem. 7.6, §9(1) — **[PROVED]**. The $A_q$-fold
$E_q(x)=\Phi_q^{-1}(\sum_n\Phi_q(x^n/\mathfrak F_q(n)))$ **diverges for every $x>0$ and every
$q\in(0,1)$** (the convergence set is empty): the $A_q$ term test demands $t_n\to e_q$, while
$\mathfrak F_q(n)$ grows only quadratically and $\mathfrak F_q(n)^{1/n}\to1$. The linear substitute
converges but has radius exactly $1$ for every $q<1$; so does the renormalized fold. The
obstruction is **structural**, not a matter of normalization, and the $q\to1^-$ limit of Prop. 1.5
is not uniform in $x$. (Checkpoint §70 deforms nothing — it uses $n!$, not $\mathfrak F_q(n)$.)
Any surviving construction must evade (7.6.1).

**(D9) Order-$k$ convexity selection on the third strip, in the natural coordinates.**
`third_strip_order.md` Thm. 5.1, Cor. 5.2, Thm. 4.1 — **[PROVED]**. In $h\mapsto T_q(a,h)$ (and in
$\Phi_q\circ T_q$, the same coordinate up to a unit shift, Lem. 1.2) **no finite convexity order
selects** the Koenigs iterate: every $k$-convexity axiom admits an open set of **real-analytic**
impostors, window $\asymp(|\ln\lambda|/2\pi)^{k+1}$. Regularity does not help. The "order shifts by
one under deformation" phenomenon of the factorial is a rank-$\le2$ phenomenon only. In the
**Koenigs** coordinate the least selecting order is exactly $1$ (Prop. 6.1) — so the content is
about which coordinate is canonical, not about the order.

**(D10) "$T_q$ is convex on all of $\mathbb R$ for $e_q<a<1$", and "$\eta'\to\ln\kappa/\ln\lambda$".**
`third_strip_order.md` Rem. 3.5, Rem. 3.6 — **FALSE**, retracted from the first version. At
$(q,a)=(0.99,0.999)$, inside regime (A), $m=\inf\eta'<0$ (**NUMERICAL**, reproduced
independently), and the limit does not exist — $\eta'$ is log-periodic, not convergent. The first
version's Q1 asked for a proof of a false statement; the replacement is 5.5.

**(D11) Base-monotonicity for $h<0$, and $D>0$ on the whole basin.**
`super_root_path.md` Prop. 2.5 and Rem. 2.6a — **[PROVED]** (negative) resp. **[PROVED at $q=1$]**.
$T_q(a,-1)=(1-q)/\Phi_q(a)$ is explicitly *decreasing* in $a$; and $D=\partial_aV_a$ is **not**
positive on the whole basin $J$. So the (O1) hypothesis must be confined to the **forward orbit**,
and no basin-wide positivity statement can be the route.

**(D12) Wobble-selection axioms that fail.**
`no_go.md` §9(3) lead note; `wobble_selection.md` Rem. C.5, Prop. B, Prop. A.8, Cor. B.1 —
**[PROVED]** (negative), each with an explicit witness. **Monotonicity in $b$** fails (the §7(a)
counterexample is already monotone wherever $\Phi_t(a)>2\pi\epsilon t(1-t)a$; and $\Phi_t$ vanishes
at the moving identity $e_t$, below which $b\mapsto N_t(a,b)$ is monotone for *no* continuation at
all). **Real-analyticity in $b$** and **real growth conditions** fail. **Untransformed convexity**
(convexity of $N$ itself) is strictly weaker and does not select — $\Phi=\ln$ is a counterexample
convex for *every* $a>0$. **Midpoint convexity alone** fails (Hamel). **Boundedness on $\mathbb R$**
is useless — only boundedness on a *strip* bites.

**(D13) Locus preservation (L) alone.**
`wobble_selection.md` Prop. C.2 — **[PROVED]**, conditional on $(\Lambda)$. An explicit $C^\infty$
counterexample satisfies (L), (M), (A) **and** (B) simultaneously. Real-analyticity in $a$ repairs
it only if imposed on **all** of $(0,\infty)$ — analyticity near $a=1$ alone does not (Prop. C.3).

**(D14) Correcting the second slot at rank $2+q$.**
`inverse_structure.md` Thm. 2.7, Rem. 2.8 — **[PROVED]**. **No correction whatsoever** repairs the
second-slot pattern; the failure is Corollary 2.2 in disguise (the second slot is a monoid, not a
group: $m_0$ is the constant map $e_q$). Likewise `inverse_structure.md` Thm. 4.1/4.2: there is no
common Koenigs coordinate for the base maps — though the **affine** variant is only **[ARGUED]**
(Rem. 4.3), i.e. it is *not* a dead end yet, it is 6.11.

**(D15) $\rho_{2+q}$ is not an $r$-Lambert or rational-multiplier generalized-$W$.**
`self_root.md` §2.6 — **[PROVED + CITED]**. Equation (2.5) has an essential singularity at $u=0$
and is not the defining equation of either family. This rules out two specific closed forms, not
all of them (6.4).

**(D16) `no_go.md` Theorem 1 without the scalar-action axiom.**
`no_go.md` §7(a) — **[PROVED]**. An explicit counterexample (one family, identity clock, $C^1$ at
$r=2$, tangent $-\epsilon$ at $(1/2,1/2)$) shows Theorem 1 is **false** for arbitrary
continuations. The full law restores it (`wobble_selection.md` Cor. D.4). Related: `no_go.md`
Cor. 3.6's rank-3 hypotheses are **not** satisfied by raw-clock or external-clock Construction A
(Rem. 3.7) — do not quote Cor. 3.6 without it. And `no_go.md` Prop. 4.5: there is no clock, hence
no reparametrization freedom to exploit.

**(D17) Retracted "open" question.**
`inverse_structure.md` §6 — "is $r\in(1,2)$ enough for $W$?" was listed as open in the first draft
and is **not** open: Theorem 5.2 answers it **yes**.

**(D18) Retracted one-line summary of the transcendence file.**
`third_superroot_transcendence.md` §5.2 — **[withdrawn]**. "The third super-root is not harder than
the second for a reason anyone has proved" is **false**; it rested on a claim about Rosenlicht's
theorem made without reading it. The correct summary is the opposite: one theorem settles every
$W_n$ at once, and what is genuinely harder at $h=3$ is that $\mathcal E(W)$ is not a Liouvillian
class, so Liouville–Rosenlicht theory cannot decide membership in it.

**(D19) Superseded internal arguments (kept so they are not reintroduced).**
`reading_c.md` L5.3/P11's original argument was **circular** and was replaced by a review repair,
which is itself **superseded** by `reading_c_round2.md` Q1's uniform petal bound.
`characterization_entire_round2.md` §1.3: round 1's "profile $\le933$, no trend" is **false** — the
certified envelope rises ($706\to1098$). `complex_rank.md` Thm. 2.8: the old $q$-form of (1) fails
at $(10,10)$ and was restated in $w$. `deformed_hierarchy.md` Lem. 2.1 was restated after referee
item 2 (the original induction did not close).

---

## Verify-at-source items

Every `[CITED-unverified]` occurrence in `theorems/*.md` (excluding `DEFINITIONS.md`'s legend and
its own summary of these items) and in `paper*/refs.bib`, plus the statements flagged *to verify*
without that tag. Workstream **B** of card `9458edd4` owns the verification and produces
`literature/citation_verification.md` with a patch list; **nothing here may be relabelled until
that memo lands.**

| # | Location (file:line) | What is unverified | Load-bearing? |
|---|---|---|---|
| V1 | `theorems/deformed_hierarchy.md:64` | The Moak 1980 content ("order-1 convexity fails, a third-order condition selects" for Jackson's $\Gamma_q$, base $q>1$) is taken from a **publisher/secondary summary**, not the paper | No — attribution only; the phenomenon is reproved here |
| V2 | `theorems/deformed_hierarchy.md:162` (Lem. 0.6(4)), `:796` | $\lambda_1(x)=(x-1)\ln\Gamma(x)-\ln G(x)$, the classical Lerch–Barnes identity, with Barnes' $G$ | No — "used nowhere essential"; also **NUMERICAL** |
| V3 | `theorems/deformed_hierarchy.md:202` | The Barnes-$G$ identification in the same paragraph | No — CITED-unverified **+ NUMERICAL**; the rest of the paragraph is PROVED |
| V4 | `theorems/deformed_hierarchy.md:226` (Rem. 0.8), `:798` | $e^{L_k}$ = the Barnes / Vignéras multiple gamma functions, in Vignéras' or the MZ book's conventions | No — "used nowhere" |
| V5 | `theorems/deformed_hierarchy.md:665` (Rem. D.1), `:811` | Attribution of the classical least selecting order at $q=1$ ($k=2$ case of Thm. D(a)) to the MZ book / Vignéras — **page not opened** | No — attribution only; Thm. D is proved modulo MZ Thm. 1.4 |
| V6 | `theorems/self_root.md:280` | The $r$-Lambert function $x\mapsto xe^x+rx$ — **bibliographic data unverified** | No — used only to *exclude* a family |
| V7 | `theorems/self_root.md:287` | Mező et al. (J. Phys. A **50** (2017) 065802, arXiv:1505.01555) and Scott–Mann–Martinez (2006) | No — same |
| V8 | `theorems/self_root.md:291` | The "generalized $W$ deforms the *exponent*" attribution | No — same |
| V9 | `theorems/super_root_path.md:14` | Classical attribution for Euler's tower | No — attribution only |
| V10 | `theorems/super_root_path.md:103`, `:109` | The convergence range of $a\uparrow\uparrow\infty$ — **the attribution, not the mathematics**, is tagged | No — the mathematics needed is proved in-file |
| V11 | `theorems/third_superroot_transcendence.md:658`, `:926` | M. Rosenlicht, *On Liouville's theory of elementary functions* / the *Contributions to Algebra* (Academic Press, 1977) 329–342 extension | No — the load-bearing Rosenlicht 1969 (Publ. Math. IHÉS **36**, 15–22) **was** read at source and is **[CITED]** |
| V12 | `theorems/third_superroot_transcendence.md:921` | Records verified, **content** unverified, for the nearest-relative reference listed in §3.3 | No — listed as nearest relative only |
| V13 | `paper2/refs.bib:232` | The comment recording that $e^{L_k}$ = Barnes/Vignéras is `[CITED-unverified]` — mirrors V4 | No |
| V14 | `theorems/third_strip.md:155`, `:672` | Koenigs (Thm. 2.2): **exact theorem numbers** in Milnor, *Dynamics in One Complex Variable*, and in Kuczma–Choczewski–Ger, *Iterative Functional Equations* | Yes for citation hygiene — the theorem itself is classical and PROVED |
| V15 | `theorems/third_strip.md:342`, `:718` (Q4) | **Kuczma 1968, pp. 163–174 could not be accessed.** Does it contain a *hyperbolic* ($0<f'(0)<1$) convex-solution theorem for Schröder's equation? | **YES — if one exists it is the real competitor for Thm. 3.1 and must be checked before submission.** (Kuczma 1965 is settled: parabolic, Rem. 3.4) |
| V16 | `theorems/wobble_selection.md:212` | Krull's original papers are 1948–49 — exact volume/pages **to verify** | No — bibliographic |
| V17 | `theorems/wobble_selection.md:815`, `:900` | The exact wording of **Hooshmand's** hypotheses at source (the statement used in §6.3 is taken from a secondary source) | Yes for Rem. E / `rem:rank3` in paper 1 |
| V18 | `theorems/wobble_selection.md:831`, `:900` | The exact hypotheses of the **Paulsen–Cowgill** uniqueness theorem — full text not accessible | Yes for §6.3's prior-art claim |
| V19 | `theorems/deformed_factorial.md` Thm. 3.1, Rem. G.3 | Marichal–Zenaïdi Thm. 1.4 **wording**, and the MZ book's Remark 10.3 / Barnes-$G$ order. Tagged **[CITED]**, not unverified — but Theorems F, A, D and E are all "PROVED **modulo** the CITED Thm. 1.4", so it is the single most load-bearing citation in the repository | **YES** |
| V20 | `theorems/complex_rank.md` Lem. 4.1, Thm. 5.3 | Corless et al. 1996 eqs. (4.20)/(4.22) (fold normal form; $c_1,d_1$) — tagged **[CITED]** | Moderate — Lem. 4.1 is also proved in-file |

**Cited and already verified at source** (do not re-open): Rosenlicht 1969 Publ. Math. IHÉS **36**,
15–22 (Numdam, retrieved and text-extracted 2026-08-27; Proposition p. 21, liouvillian extension
p. 21, residue argument p. 22 quoted verbatim); Ritt 1925 Trans. AMS **27**, 68–90 (AMS full text;
p. 68 and §23 p. 89 quoted verbatim; **Ritt imposes no injectivity hypothesis**); V. Ravi
Srinivasan arXiv:0811.3004 Thm. 2.3 for Kolchin–Ostrowski; Bronstein–Corless–Davenport–Jeffrey
(2008), "$W$ is not Liouvillian" — the single external input that makes
$\mathcal E\subsetneq\mathcal E(W)$ a theorem (`inverse_structure.md` §6).


## Addendum 2026-08-27

**Closed this round.** Rung (C) of the transcendence ladder ($W_2\notin\mathcal E(W)$) — `W2_in_EW.md` Thm. 3.3, unconditional. Pentation concavity in the height — false as posed (`pentation_concavity.md`). Third-strip sign law at integer heights and the sandwich half at all real heights (`higher_strip_locus.md`).

**Opened / sharpened.**
- (A.10) `higher_strip_locus.md`: $\partial_q\Upsilon_q$ has a single sign change $+\to-$ on $(0,L)$ — would give the full real-height stationary-set theorem on strip 3. Lower-window hump bound (A.5′).
- Conjecture B.6: at every rank $k$ the stationary set of the rank velocity is $\mathcal L_k\cap\mathcal W_k$.
- Q7.1 `pentation_concavity.md`: uniqueness of the inflection of $T^{(4)}$ (reduces to bounding a 1-periodic wobble of $\eta_5'$ near $p_0$).
- Kneser-type extension of the third strip to $a>a_+(q)$ on $\{r(q,a)<1\}$ (`research/feasibility_parabolic.md` §6, GO); parabolic bullet of `third_strip.md` §8 dischargeable now; the region $r\ge1$ is a no-go for the candidate selection.
- Ax 1971 Theorem 3 at source (bibliographic; `W2_in_EW.md` relies on Kirby's rendering).
- Analytic-in-rank families: any family real-analytic in the rank cannot keep the loci stationary on a rank interval nor be commutative on the first strip (identity theorem, lead note 2026-08-27, not yet a file); the analytic general solution is an Abel equation for the iteration operator — formulate as a card.
- Base-monotonicity region: referee pass still owed for `base_monotonicity_region.md`; then extend to $L\in(1.85,e)$, $q\in(0,0.3)$ (cost only), $q\in(0.96,1)$ (cheap), $L\in(1,1.02)$ (needs round 2's Thm 4.1 made effective); $q=1$ not reachable by this method.
