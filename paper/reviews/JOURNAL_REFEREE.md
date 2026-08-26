# Referee report

**Manuscript.** *A Lambert-W deformation of adjacent hyperoperations: characterization by
degeneracy preservation and a no-go theorem for rank flows*, by Ethan Louderback (43 pp.).

**Journal.** *Aequationes Mathematicae* (report written with that readership in mind; remarks on
*JMAA* and *Results in Mathematics* appear under §7 below).

**Recommendation.** Major revision.

---

## 1. Summary

The paper studies the one-parameter family of generators `Φ_q(x) = (1−q)x + q ln x` on `ℝ_{>0}`,
`q ∈ [0,1]` — a *linear* interpolation, in function space, between the identity and the logarithm —
and the two conjugated binary operations it induces, `A_q(a,b) = Φ_q^{-1}(Φ_q(a)+Φ_q(b))` and
`M_q(a,b) = Φ_q^{-1}(bΦ_q(a))`. These interpolate `+ → ×` and `× → ∧` respectively, so they furnish
a candidate continuous-rank hyperoperation family on the ranks `[1,3]` (and, by one further
iteration, `[3,4]`). Section 2 records that linearity buys closed forms through Lambert `W`
(`A_{1/2}(a,b) = W(ab e^{a+b})`), a moving identity `e_q = W(α)/α` with `α = (1−q)/q` passing
through the omega constant at `q = 1/2`, and a rational-in-`(a,b,n)` inverse for the rank
parameter. The structural observation of the paper is Lemma 2.8: because `Φ_q` is an affine
combination of `x` and `ln x`, each defining relation is affine in the generator, so any triple
degenerate at both integer endpoints of a strip stays degenerate throughout — whence `2[r]2 = 4`
for all real `r ∈ [1,4]`, and more, on the whole first-strip locus `ℒ₁ = {a+b = ab}` and the whole
second-strip locus `ℒ₂ = {a^b = ab}`. The main theorem (Theorem 3.3) is the converse: a generator
real-analytic on `ℝ_{>0}` whose two induced operations preserve `ℒ₁` and `ℒ₂` must lie in
`span{x, ln x}`, so that after a gauge normalisation the family *is* the pencil `{Φ_q}`
(Corollary 3.5). Sharpness occupies §3.4–3.5: one strip alone is far weaker — the `ℒ₁` equation
alone has a free function's worth of solutions with no regularity (Theorem 3.8) and, even for
functions holomorphic on the half-plane the locus occupies, a solution space in linear bijection
with `ℓ^∞` (Theorem 3.10) — while the `ℒ₂` equation alone is solved outright (Theorem 3.1). The
fully analytic one-strip case is left open and reduced to a parabolic-dynamics question
(Prop. 3.15). Section 4 proves that the rank curve of any generator-strip architecture, if
differentiable at rank 2 at all, has vanishing tangent there (Theorem 4.8), and converts this into
the statement that hypotheses (F1)–(F5) defining a "rank flow" are contradictory (Theorem 4.12);
Proposition 4.14 shows the first of these is false without a *scalar-action axiom*, by exhibiting a
`C^1` rank curve with non-zero tangent built from a 1-periodic wobble. Section 5 asks which axioms
exclude that wobble and gives a Bohr–Mollerup-type answer (convexity on an interval of length > 1),
with a sharpness battery and a Carlson-type entire-function alternative. Section 6 computes
Lambert-`W` closed forms for the bifurcation thresholds of the third-strip iteration, deforming
`e^{1/e}` and `e^{−e}`. Section 7 compares Construction A with Tsallis–Borges, Kaniadakis, Naudts,
Urban, Nixon, Crespo–Montáns and Bennett. Section 8 reports a Lean 4/Mathlib formalisation of the
core results; §9 lists four open problems. The novelty claimed is narrow and stated as such: the
linear generator path and its normalisation constant, the closed forms and rational rank inverse
that linearity buys, locus preservation *as a theorem on the whole locus* rather than as an axiom
at a point, and the two structural theorems with their sharpness statements.

## 2. Assessment of significance

**Is the two-strip characterization interesting enough for this journal?** Yes. Stripped of the
hyperoperation packaging, Theorem 3.3 says: the only functions real-analytic on `ℝ_{>0}` satisfying
*simultaneously* the conditional Cauchy equation
`Φ(a) + Φ(a/(a−1)) = Φ(a²/(a−1))` on `(1,∞)` and the conditional homogeneity equation
`bΦ(b^{1/(b−1)}) = Φ(b^{b/(b−1)})` on `(1,∞)` are the members of `span{x, ln x}`. That is a
rigidity theorem for a pair of functional equations restricted to curves, which is squarely
*Aequationes* material, and the proof is genuinely good. Theorem 3.1 solves the second equation
completely — `Φ(x) = ln x · h(x/ln x)` for arbitrary `h` on `[e,∞)` — by observing that the
equation says exactly that `Φ(x)/ln x` is constant on the fibres of `x ↦ x/ln x`; and the
characterization then turns on a real transport idea: those same fibres pair a punctured
neighbourhood of `x = 1` with a neighbourhood of `x = ∞`, so analyticity *at the single point*
`x = 1` forces a convergent Laurent-type expansion `Φ(x) = Σ_{k≥−1} h_k (ln x)^{k+1} x^{−k}` valid
out to infinity, after which the first equation annihilates every coefficient with `k ≥ 1`. That the
survivors are exactly `k = −1` and `k = 0` — i.e. `x` and `ln x` — because the leading coefficient
of the residual is `k`, is a satisfying ending. I checked this argument line by line (§4 below) and
believe it.

**Is the "no-go" theorem a real result or a formality?** Mostly a formality, honestly presented.
Theorem 4.8 is proved in nine lines by substituting `b = 1` and then `a = 1` into the two tangent
forms `L_u(a,b) = ab[u(a)+u(b)−u(ab)]` and `R_v(a,b) = b v(a) − v(ab)`: the first gives
`λ u(1) = 0`, the second `μ[b v(1) − v(b)] = 0`, and a two-line case split finishes. Nothing about
hyperoperations, associativity or the Cauchy equation is used; the load-bearing work is Lemma 4.5,
which produces the two tangent forms in the first place, and that is a standard
implicit-function/difference-quotient computation. Theorem 4.12 then adds Grönwall uniqueness for
an ODE with a zero at an equilibrium. A skeptical expert will say, correctly, that Definition 4.11
is longer than the proof of the theorem it supports, and that hypothesis (F5) does not constrain
the flow so much as import the whole generator-strip structure into the definition of one. I would
not call the section worthless — the *statement* "the smooth clock that repairs the kink at rank 2
is exactly the clock that kills the tangent" (Remark 4.10) is a genuine and slightly surprising
structural observation, and it is correctly proved — but the section is dressed several sizes too
large for its content, and the abstract's flat "no generator-strip architecture is the orbit of a
rank flow with a Lipschitz generator field" understates how much (F4)–(F5) are doing.

The best result in §4 is **Proposition 4.14**, which is not the no-go theorem but its
counterexample: an explicit `C^1` rank curve, built from a 1-periodic wobble
`p_t(a,b) = εt(1−t)a sin(2πb)`, that agrees with the hyperoperation recursion at every integer
height and has non-zero tangent `T(a,b) = ε[b s(a) + a s(b) − s(ab)]`, `T(½,½) = −ε`. I verified
this construction completely (§4 below): the endpoint perturbations, the tangent identity, and the
positivity `Φ'_t > 0` for `ε < 1/(4π)`. It is the proposition that makes §4 worth publishing,
because it converts "we assume a scalar-action axiom" from an apology into a theorem about what the
recursion does and does not determine. It deserves to be a co-headline of the section, not a
postscript.

**Is the Bohr–Mollerup-type selection theorem a genuine contribution or folklore?** Closer to
folklore than the section's framing admits, though the author does concede the main point in
Remark 5.4. The engine is Lemma 5.1: a 1-periodic function convex on an interval of length `> 1` is
constant. That is a standard exercise (right derivative is nondecreasing and periodic, hence
constant on a chain of unit intervals covering the interval, hence the function is affine, hence
constant), and it is presented with no attribution. Theorem 5.2(1) is then immediate, and — as
Remark 5.4 correctly says — the case at hand is the *easiest* case of Krull's theorem, because the
inhomogeneity of the difference equation is the constant `Φ(a)`, so the canonical solution is affine
rather than merely convex. Calling the result "a Bohr–Mollerup theorem" oversells: Bohr–Mollerup
concerns `Δf = ln x` with *log*-convexity, where the convexity is a real hypothesis about a
genuinely convex object; here it is a hypothesis about a wobble that is already known to be
periodic. What *is* a contribution, modestly: Theorem 5.2(2), which closes the gap at length
exactly 1 under a single point of one-sided differentiability, and the sharpness battery
Proposition 5.5 showing that each of the four weakenings fails — in particular 5.5(4), which shows
that convexity of the continuation `N` itself is the wrong axiom because the nonlinearity of
`Φ^{-1}` lets `F'^2` absorb a negative `F''`. That last point is the one a functional-equations
expert will find worth the page.

**Ranking by contribution.**

*Headline (the reason to publish).*
1. **Theorem 3.3 + Theorem 3.1** — the two-strip characterization and the complete solution of the
   second-strip equation. Theorem 3.1 is currently presented as a step; in the *Aequationes* idiom
   it is a result in its own right and should be foregrounded.
2. **Theorem 3.10** — the `ℓ^∞`-dimensional solution space of the first-strip equation among
   functions holomorphic on `{Re x > 1}`. This is the paper's hardest technical work (Neumann
   series in `ℓ^∞` and in a weighted `ℓ^1`, binomial-moment estimates) and the sharpest evidence
   that the two-strip hypothesis is not decoration. I reconstructed `Φ_*` numerically from the
   Neumann system and confirmed it satisfies the first-strip equation to 12 digits while lying
   outside `span{x, ln x}`.

*Supporting (keep, compress).*
3. **Theorem 3.8** — one strip with no regularity: the clean well-founded recursion via
   `κ(x) = ½(x+√(x²−4x))`, plus the `C^∞` counterexample family. Elementary but exactly right.
4. **Proposition 4.14** — the wobble counterexample (see above).
5. **Proposition 5.9** — locus preservation alone does not force `p ≡ 0`, but locus preservation
   plus real-analyticity in the base does. The `C^∞`/`C^ω` dichotomy driven by an accumulating
   sequence of zeros is a genuinely nice observation and is under-advertised.
6. **Lemma 2.8 / Corollary 2.9** — the degeneracy lemma. Trivial to prove but it is the paper's
   organising idea and it upgrades Crespo–Montáns' Condition 11 from an axiom at a point to a
   theorem on a curve. Correctly credited.
7. **Theorem 5.2 + Proposition 5.5 + Theorem 5.7** — the selection package. Theorem 5.7 (the
   diagonal scalar action plus boundedness forces `p ≡ 0`, by `p(a,2^k b) = 2^k p(a,b)`) is the
   cheapest and cleanest of the four axioms and should lead the section.

*Could be cut.*
8. **Theorem 4.8 / 4.12** — keep, but at a third of the current length, and state plainly in the
   abstract that the tangent vanishes by evaluation on the two axes.
9. **Theorem 5.6** — parts (1)–(2) are Liouville and half-strip standards; (3)–(4) are a
   Carlson-type theorem the author already identifies as such. Compress to a remark with a
   reference, keeping only the sharpness observation about `sin(2πz)`.
10. **§3.5 and Proposition 3.15** — two pages of Fatou coordinates, Écalle–Voronin invariants and a
    Stokes obstruction, delivered as a *proof sketch*, supporting only a reformulation of an open
    problem. This is the weakest structural decision in the paper (see §5 below).
11. **§6 (fixed points and bifurcation surfaces)** — four pages of Lambert-`W` bookkeeping. The
    algebra is correct and the numbers check out, but the content is an exercise, and the section
    is explicitly flagged as held to a lower standard than the rest (p. 32). Cut it or move it to
    a short appendix.
12. **§7** — the comparison is valuable but Table 2 does nine tenths of the work in ten lines while
    the prose takes three pages.

## 3. Novelty and placement in the literature

**The paper positions itself unusually honestly.** §1.4 ("What is not new") and §7 concede the
conjugacy representation to Aczél, the deformed-logarithm calculus to Tsallis/Borges/Kaniadakis/
Naudts, exact interpolation of `+` and `×` to Urban and Nixon, the moving identity as forced rather
than discovered, the scalar action to Borges and Kaniadakis, and `2[r]2 = 4` as a design criterion
to Crespo–Montáns' Condition 11. Equation (7.1) even locates `Φ_q` inside Naudts' `φ`-logarithm
framework as an *un-normalised* `φ`-logarithm violating (B2), and identifies the entire difference
with one additive constant. I do not often see this done, and it should be preserved in revision.
Lemma 7.1 (a family with additive endpoint `a+b−1` admits no non-trivial invariant triple) is a
small, correct, and genuinely clarifying obstruction that makes the comparison a theorem rather
than a table.

**But the placement misses the tradition this journal actually owns.** The two objects of study are
*conditional* functional equations: (3.1) is the Cauchy equation `Φ(a)+Φ(b) = Φ(a+b)` restricted to
the hyperbola `(a−1)(b−1) = 1`, and (3.2) is a homogeneity relation restricted to `a^b = ab`. There
is a large literature on Cauchy-type equations on restricted domains and on curves — Kuczma,
*Functional equations on restricted domains*, Aequationes Math. **18** (1978) 1–34; the surveys of
Dhombres and of Ger; and the standard "extension versus free choice" dichotomy there — and none of
it is cited. Theorem 3.8(i) (free data on `(0,4)`, determined on `[4,∞)` by a well-founded
recursion) is *precisely* the free-choice phenomenon of that literature, and stating it in those
terms would both shorten the proof and place it. Similarly, §4.5 and §5 revolve around the
1-periodic wobble in a fractional-iteration problem, which is the classical Abel–Schröder
non-uniqueness; the canonical references are Kuczma, *Functional Equations in a Single Variable*
(1968) and Kuczma–Choczewski–Ger, *Iterative Functional Equations* (1990), neither cited — the
paper reaches for Trappmann–Kouznetsov and (via them) Szekeres instead. Finally, the "Aczél normal
form" for continuous associative monotone operations with a cancellation property is usually
attributed jointly with Ling's representation theorem (Publ. Math. Debrecen **12** (1965)) and is
treated at book length in Alsina–Frank–Schweizer, *Associative Functions* (2006); citing Aczél
alone (as [1, 21]) is thin for this readership.

**Uncited results invoked by name.** Carlson's theorem (p. 30) has no bibliography entry — add one
(e.g. Boas, *Entire Functions*, Thm 9.2.1). Bernstein–Doetsch (p. 28) has none. Grönwall's
inequality and the Osgood uniqueness condition (§4.4, Remark 4.13) have none. Whitney/Seeley
extension (Remark 3.12) has none. Hamel's construction is cited via Aczél, which is acceptable.
Pringsheim–Vivanti via Remmert and Koenigs–Schröder via Milnor are handled correctly.

**Anything claimed as new that I believe is known.** Lemma 5.1 is folklore and should say so.
Theorem 5.6(1)–(2) are standard Liouville/half-strip arguments. Theorem 5.6(3)–(4) are a Carlson
statement, which the text acknowledges in prose (p. 30) but the theorem environment does not. The
`W`-closed forms of §6 for `q → 1` reduce to Euler's `[e^{−e}, e^{1/e}]`, correctly credited to
Corless–Jeffrey–Joby. I did not find anything in §§2–3 that I believe is known, and my own reading
agrees with the author that the linear path `(1−q)x + q ln x` does not appear as an arithmetic
deformation in the nonextensive literature (which travels power-law or `sinh` paths) — though "a
separate search found no use of…" (p. 38) is not a form of words a journal can print; say what was
searched, or drop the sentence and let §7 speak.

**Anything conceded as known that is actually new.** Two items are under-claimed. First,
**Theorem 3.1** is a complete solution, with an explicit free-function parametrisation, of a
conditional functional equation; it is written as a lemma-in-passing. Second, **Corollary 2.9**
proves the invariant on the entire loci `ℒ₁` and `ℒ₂`, not at the single point `(2,2)` that
Crespo–Montáns impose; the paper says this once (p. 10) and then keeps deferring credit for the
observation. Both should be stated as results.

## 4. Correctness spot-checks

I checked five items line by line, with numerics in 40–60 digit arithmetic where useful. I found
one definite error (harmless), two typographical slips in displayed formulas, and several places
where a missing clause would stop a careful reader.

**(A) Corollary 3.2 (p. 12) — the `ℒ₂` counterexample.** Correct. `Φ(x) = x − (ln x)²/x` is of the
form `ln x · h(x/ln x)` with `h(v) = v − 1/v`, hence preserves `ℒ₂` by Theorem 3.1; I confirmed
`bΦ(a) = Φ(ab)` on the locus to 12 digits at `b = 1.3, 2, 3.7, 9`. The derivative computation is
right: `d/dx[(ln x)²/x] = (2σ−σ²)e^{−2σ} =: f(σ)` with `σ = ln x`, `f'(σ) = 2e^{−2σ}(σ²−3σ+1)`, and
`f((3−√5)/2) = 0.2878994915…`, matching the paper's `0.287899` exactly; so `Φ' ≥ 0.71210 > 0`. The
family bound is also right: `Φ'_t ≥ 1 − 1.152565t + 0.2879t²` on `1 < x < e²`, vertex at
`t = 2.0016`, minimum on `[0,1]` equal to `e^{−2} = 0.13534`. *Nit:* the sentence "vanishes at
`σ = (3±√5)/2`, the global maximum being at `σ_* = (3−√5)/2`" does not say that the other root is a
local *minimum*; one clause would prevent a misreading.

**(B) Theorem 3.3, Steps 1–4 (pp. 13–14) — the main proof.** Correct, and the transport idea is
sound. Step 1: `x ↦ x/ln x` is a real-analytic diffeomorphism of `(e,∞)` onto `(e,∞)` — verified.
Step 2: `w(s) = se^{−s}` inverts as `s(w) = −W(−w) = w + w² + (3/2)w³ + ⋯` (the tree function;
coefficients `n^{n−1}/n!` — correct); `G(w) = F(s(w))/s(w)` has Laurent coefficient
`h_{−1} = Φ(1)`; and the identity theorem applies on `{v > max(e,1/r)}` because as `x ↓ 1` the
variable `v = x/ln x` tends to `+∞`, so the germ at `x = 1` and the germ at `x = ∞` share an
interval of `v`. That is the crux and it is right. Step 4 is right too, and I verified the
bookkeeping: `Φ̃'(u) = u^{-1}Σ_{k≥K}h_kσ^k[(k+1)−kσ]e^{−kσ}`, `c − a = b ∈ (1,2]` so
`[a,c] ⊂ [x,x+2]`, and after multiplying by `x^{K+1}/s^{K+1}` the limit is `K h_K = 0`, which is
exactly why `k = 0` and `k = −1` survive.
*Two gaps.* (i) **Typo, p. 13, Step 4(a):** "`Φ̃(b) = O(b^{−(K+1)})` as `x → ∞`" is vacuous, since
`b → 1`; the intended (and used) bound is `Φ̃(b) = O((b−1)^{K+1}) = O(x^{−(K+1)})`. (ii) The
normalising factor `x^{K+1}/s^{K+1}` applied before the display on p. 14 is never written down;
add the line. (iii) "a simple pole at `w = 0` of residue `F(0)`" should read "a pole of order at
most one"; if `Φ(1) = 0` it is removable.

**(C) Theorem 3.10 (pp. 16–17) — the half-plane counterexample.** The structure is correct and I
verified it end to end. The change of variables `z ↦ 2/(1−z)` conjugates `a ↦ a/(a−1)` to `z ↦ −z`
and `a ↦ a²/(a−1)` to `ζ(z) = (1+z²)/2` — checked. The coefficient identity (3.9) follows from the
legitimate rearrangement, and the row sums `Σ_j K_{m,j} = 1 + (−1)^m 3^{−m−1}` and odd sums
`1 − (−1)^m 3^{−m−1}` are both correct (checked numerically for `m = 0,…,3`), giving `‖K‖ = 4/3 < 2`
and `‖(2I−K)^{-1}‖ ≤ 3/2`. Part (iii)'s weighted-`ℓ¹` estimate is correct:
`R_p(j) = E[(1+2(N−j)/c)^p] ≤ cosh(p/c)^{2j} ≤ e^{p²/(2c)} ≤ e^{1/2} < 2`, using `(1+u)^p ≤ e^{pu}`
(legitimate here since `N ≥ 0 > j − c/2`), `cosh v ≤ e^{v²/2}` and `j ≤ c/2`. Part (iv): solving the
truncated system at `M = 260` and `M = 400` I get `c₀ = 0.5892836537`, `c₂ = 0.3429835769`,
`c₄ = 0.0542483836` — the paper's three decimals, to all digits quoted; all `c_n ≥ 0`; and, as an
independent check that the whole construction is real, the resulting `Φ_*(x) = D(1−2/x)` satisfies
`Φ_*(a) + Φ_*(b) = Φ_*(a+b)` on the locus to 12 digits at `a = 2.5, 3, 5`. The algebraic exclusion
`c₅ = −1/5 ≠ 0` for `Ax + B ln x` is correct (`c_n = 2A + B/n`, `c₁ = 1`, `c₃ = 0` give
`A = −1/4, B = 3/2`). Remark 3.11's `D(−1) = 0` is confirmed: `Σ c_n(−1)^n = −2.2·10^{−16}`.
Proposition 3.13's numerical input also reproduces: fitting `log c_n ≈ a − b√n` on `n ∈ [200,418]`
gives `−1.088 − 2.484√n` against the paper's `−1.08 − 2.485√n`.
*One definite error.* **p. 17, proof of (ii):** "`|r_m| ≤ (1/3)‖y‖_∞`" is false. The correct bound
is `sup_m |1 − (−1)^m 3^{−m−1}| = 10/9`, attained at `m = 1`. The manuscript's own part (iv)
contradicts the stated bound: for `y = e₁` it gives `r = (½, ½, 0, …)` with `‖y‖_∞ = 1`. The error
is harmless — only `r ∈ ℓ^∞` is used — but it must be corrected.

**(D) Theorem 4.8 and Proposition 4.14 (pp. 22, 25–26) — stationarity and its counterexample.**
Theorem 4.8 is correct. With `L_u(a,b) = ab[u(a)+u(b)−u(ab)]` and `R_v(a,b) = b v(a) − v(ab)`:
`L_u(a,1) = a u(1)` and `R_v(a,1) = 0`, so (4.2) forces `λ u(1) = 0`; then `L_u(1,b) = b u(1) = 0`
and `R_v(1,b) = b v(1) − v(b)`, so `μ[b v(1) − v(b)] = 0`; the case split on `μ` closes it. I also
checked that the two tangent forms are the right ones by differentiating
`Φ_t(A_t(a,b)) = Φ_t(a)+Φ_t(b)` at `t = 1` (giving `L_{u_1}`) and `Ψ_t(M_t(a,b)) = bΨ_t(a)` at
`t = 0` (giving `R_{v_0}`) — both reproduce (4.1). Proposition 4.14 is fully correct and is the
strongest thing in the section: with `q = 3t²−2t³`, `m = εt²(t−1)`, `n = εt(1−t)²` one has
`q(0)=q'(0)=q'(1)=0`, `q(1)=1`, `m'(1) = ε`, `n'(0) = ε` and the rest vanishing, so
`u₁ = εs(x)/x`, `v₀ = εs(x)`; then `L_{u_1}(a,b) = ε[b s(a)+a s(b)−s(ab)] = R̃(a,b)` and
`T(½,½) = ε[0 + 0 − sin(π/2)] = −ε`. Positivity is right too:
`Φ'_t ≥ (1−t)²[(1+2t)−2πεt] + (t²/x)[(3−2t)−4πε(1−t)] > 0` for `ε < 1/(4π)` (using
`|(s/x)'| ≤ 4π/x`, which needs `|sin u| ≤ |u|` near `0` — worth one clause). And the failure mode is
exactly as the paper says: `R̃(1,b) ≡ 0`, so Step 2 of Theorem 4.8 yields nothing.
*Comment, not error:* Theorem 4.8's proof uses no property of hyperoperations, no associativity and
no Cauchy equation — only the two evaluations. Present it that way; the current build-up
(Definitions 4.1, 4.3, Remark 4.4, Hypothesis (T), Lemmas 4.5–4.7 over three pages) makes the
reader expect something else.

**(E) Theorem 5.2 with Lemma 5.1, and §6's closed forms (pp. 27, 32–35).** Lemma 5.1 and
Theorem 5.2 are both correct; the sandwich argument in part (2) (`p'_+(c) ≤ p'_+(x) ≤ p'_-(c+1)`,
periodicity `p'_+(c) = p'_+(c+1)`, differentiability at `c+1`) is valid, and the reduction of (1) to
Lemma 5.1 via `p(a,·) = F_a − Φ(a)·id` is right. Proposition 5.5(2) and (4) check out symbolically
(`g'' = gπ²(4K²tan² − 2K sec²)`, non-negative iff `2K sin²(πb) ≥ 1`; and
`(|L|−2πε)² ≥ 4π²ε` under `ε(a) = (ln a)²/(100(1+(ln a)²))`, with the two sides bounded by
`0.878L²` and `0.395L²`). In §6, Propositions 6.2 and 6.4 and Theorems 6.3 and 6.5 are algebraically
correct (`ln L/L = C_q(a)`, `λ = ((1−q)L+q ln L)/((1−q)L+q)`, `a_+ = W(αe^{α+1/e})/α`,
`L_- = W(2α/e)/(2α)`), and every number I sampled reproduces: `a_+(0.99) = 1.438286259`,
`a_-(0.99) = 0.063981788` against `e^{1/e} = 1.444667861`, `e^{−e} = 0.065988036`; and in
Remark 6.7 at `q = 0.6, a = 1.15` the closed forms give `λ = 0.655967814`, `c₂ = 0.352857354`,
`c₃ = 0.083734980`, which I reproduced from independently computed Taylor coefficients of `f_{q,a}`
via `c₂ = a₂/(λ−λ²)`, `c₃ = (a₃+2λa₂c₂)/(λ−λ³)` to 12 digits. Proposition 6.6's orbit claim also
reproduces: at `q = 0.7`, `a = 1.02 a_-` converges to `0.28826…` and `a = 0.98 a_-` to the 2-cycle
`{0.2396503, 0.3376357}`.
*One typo.* **p. 29, Theorem 5.6(4) proof:** "`|c_n| ≤ Ce^{−2πy}e^{2πny} = Ce^{2πn(n−1)y}`" — the
exponent should be `2π(n−1)y`.

**Overclaims to soften.** (i) Remark 3.9 (p. 16) calls the weight condition `|λ(t)| ≤ εt(1−t)`
"sharp and cannot be relaxed", on the evidence of one numerical evaluation
(`Φ'_{0.9}(47.1955) = −0.0587`). That is a counterexample to one alternative weight, not sharpness;
either prove a threshold or reword. (ii) The abstract's "no generator-strip architecture … is the
orbit of a rank flow with a Lipschitz generator field" should carry the qualification the body
states plainly: the clock must be regular at the junction and the second-strip continuation must
obey the scalar-action axiom. (iii) Proposition 3.15 is delivered by "Proof sketch"; a five-part
proposition invoking Leau–Fatou, Denjoy–Wolff, Liouville on `ℂ^*`, resurgence and Écalle–Voronin
invariants cannot be sketched in a journal paper. Either prove it or restate its content as a
remark plus an explicit conjecture.

## 5. Presentation

**Introduction.** It does not earn the first page. Page 1 is the abstract; page 2 is a survey of
prior hyperoperation families; the paper's actual subject — two conditional functional equations on
curves — is not written down until (3.1)–(3.2) on pages 10–11. The best sentence in the manuscript
is the displayed question on page 3 ("Can (1.2) be promoted from an imposed axiom to a selection
principle?"); it should be on page 1, immediately followed by the two equations and a one-line
statement of Theorem 3.3. As it stands, an *Aequationes* reader who opens the paper cold reaches
page 5 having been told at length what is *not* new (§1.4 is a full page of concessions placed
*before* any result), and may not reach §3 at all. Move the bulk of §1.4 into §7, keep five lines
and a pointer.

**Length.** 43 pages is roughly 40% more than the content supports; *Aequationes* papers of this
type run 15–25. A concrete route to ~30 pp, in descending order of confidence:
- cut **§6** entirely (4 pp), or reduce to a half-page remark stating `a_±(q)` in closed form with
  Figure 2 — the section is a Lambert-`W` exercise, is partly numerical, and is the one section the
  author declares was not held to the paper's own standard;
- move **§3.5 + Proposition 3.15** (2.5 pp) to an appendix, or excise them and state Open
  Problem 9.1 in the disc coordinates alone with a two-sentence indication of the obstruction;
- compress **§7** from 4 pp to 1.5 pp: keep Table 2, Lemma 7.1, and one paragraph each on
  Tsallis–Borges/Naudts (the normalisation point, (7.1)) and Urban/Nixon (the endpoint point);
- compress **§4.1–4.3** (3 pp of definitions before a 9-line theorem) to ~1.5 pp;
- halve **§9** (2.5 pp): 9.1 and 9.3 are sharp questions worth keeping; 9.2 and 9.4 are speculation
  and would read better as two paragraphs;
- trim **Table 3** in §8 to the theorem-level rows (0.5 pp saved).
That is roughly 12–13 pages without touching §§2, 3.1–3.4, 5.

**Two sentences that must be deleted.** (a) p. 32: "Unlike the rest of the paper, the statements of
this section are drawn from the working checkpoint (§§34–41) rather than from a refereed note or
from Lean." A published paper may not tell its readers that one section was checked less carefully
than the others, and it may not cite an artefact the reader cannot see. Either §6 meets the
paper's standard or it goes. (b) p. 35: "the quoted orbits and their limits were computed with
`verify_construction_A.py` at 80 digits." Naming a private script inside a proof is not citable;
write "computed in 80-digit arithmetic" or deposit the code. Related: Remark 4.13's "not the form we
first wrote" and the §8 paragraph "Formalization changed two things in the paper" say the same
thing twice; keep the §8 version only.

**Notation.** Heavy but mostly disciplined; the author is right to insist that `q` is not rank and
to reserve `r`. Three collisions remain: `s` is `ln x` in §3, the flow time in §4 and the
nonextensive index in §7; `t` is both the family parameter and Naudts' integration variable; and
`λ, μ` are clock speeds in §4 but a multiplier in §6. A half-page notation table would repay itself.

**Proofs.** Generally readable and well-signposted; the Step 1–5 structure of Theorem 3.3 is a
model of how to present that kind of argument. The weakest writing is §4.1–4.2, where five
definitions and two remarks precede the hypothesis that does the work.

**Figures and tables.** Figure 1 (the two loci) is genuinely useful — keep, and mark the asymptotes.
Figure 2 is decorative and could go with §6. **Table 1 is the best object in the paper**: it tells
the reader in ten rows exactly which axioms select the canonical continuation and which do not, and
it should be moved to the *start* of §5 rather than its end. Table 2 likewise should carry §7.
Table 3 is useful but over-long.

**The formal-verification section.** For *Aequationes* this is unusual but, at its current weight,
helpful rather than distracting. The footnotes naming Lean declarations are unobtrusive; the
"Scope note" column of Table 3 is the valuable part, because it says honestly what was *not*
formalized (the parabolic-dynamics material, §6, the limit `a_+(1) = e^{1/e}`, the `W_{−1}` branch).
Keep §8 at about one page. Do not, however, let the formalization stand in for refereeing: the one
error I found (§4(C) above) is in a part of a proof the Lean development does not cover, which is
exactly the pattern one should expect.

**Abstract.** Dense, and ordered backwards. Five of its twelve lines describe the construction
before the theorem appears; `2[r]2 = 4` is used before `[r]` is defined and cannot be parsed by a
reader who has not seen §2. Rewrite so that sentence two is the characterization.

**Title.** Three lines and two independent claims. Something like "Degeneracy-locus preservation
characterises a linear pencil of hyperoperation generators" would serve the paper better.

## 6. Specific comments, by page

1. **p. 1, title.** Too long; two independent claims joined by a colon and a conjunction. Shorten.
2. **p. 1, abstract.** Lead with Theorem 3.3, not with `Φ_q`. Do not use `2[r]2 = 4` before `[r]`
   exists. "The core theorems are machine-checked" should say *which* (the abstract implies more
   coverage than Table 3 delivers).
3. **p. 2, (1.2).** "since (1.1) gives `H_{r+1}(a,2) = H_r(a,a)` for suitable initial values" — this
   needs `H_{r+1}(a,1) = a`, which holds only for `r ≥ 2`. State the induction or cite Goodstein
   precisely.
4. **p. 2, refs [24], [28].** A pseudonymous forum attachment and a forum manuscript. The paper
   correctly flags [28] as non-peer-reviewed on p. 37; do the same for [24] where it is first used
   to support "the correct summary of the situation".
5. **p. 3.** The displayed selection-principle question is the paper's thesis and belongs on p. 1.
6. **p. 4, §1.4.** One page of concessions before any result. Move most of it to §7.
7. **p. 5, §1.5.** The `A_q(3,5)` numbers are right (I get 8.1524, 8.3875, 8.7999, 9.7310, 14.897).
   Add the one-line reason (`α = (1−q)/q → ∞`), which is what makes the point.
8. **p. 4 and p. 6.** "the pairing of `A_Φ` with `M_Φ` carries no information / that one parameter
   drives both strips is a tautology" appears twice in near-identical words. Deduplicate.
9. **p. 7, Remark 2.3.** The Wright-`ω` form `Φ_q^{-1}(s) = α^{-1}ω(s/q + ln α)` is cleaner than the
   `W` form and the remark says so; either adopt it in §2 or demote the remark to a footnote.
10. **p. 8, §2.4 opening.** "The `0/0` of Proposition 2.7(iii) is not a defect" presupposes the
    reader suspected one. Delete the framing, keep the content.
11. **p. 9, Figure 1.** Good. Label the asymptotes `a = 1`, `b = 1` and put `(2,2)` in the legend.
12. **p. 10, footnote 1.** Nine Lean declaration names in a running footnote; move them into
    Table 3 and leave a pointer.
13. **p. 11, Theorem 3.1 proof.** "`0 < y < 1 < Y`" — `Y > 1` needs the one-line argument
    `μe^μ > e^μ − 1` (differentiate `μe^μ − e^μ + 1`). Add it.
14. **p. 11, last paragraph.** "A single further term already produces a counterexample that no
    regularity hypothesis removes" reads as a claim about the two-strip problem; it is a claim about
    the second strip alone. Rephrase.
15. **p. 12, Corollary 3.2 proof.** Say that `(3+√5)/2` is a local minimum. Value verified:
    `f(σ_*) = 0.2878994915…`.
16. **p. 13, Step 2.** "a simple pole … of residue `F(0) = Φ(1)`" → "a pole of order at most one,
    with Laurent coefficient `h_{−1} = Φ(1)`".
17. **p. 13, Step 4(a).** `Φ̃(b) = O(b^{−(K+1)})` is vacuous (`b → 1`); should be
    `O((b−1)^{K+1}) = O(x^{−(K+1)})`, which is what the next display uses. **Fix.**
18. **p. 14, display.** Insert the missing normalisation step "multiply by `x^{K+1}/s^{K+1}`".
19. **p. 14, Corollary 3.5.** `det((e,1),(e²,2)) = e(2−e) ≠ 0` is right, but the two evaluations
    determine `(A,B)` only *given* Theorem 3.3; say so.
20. **p. 15, Theorem 3.8(ii).** "`κ` is real-analytic on `(4,∞)`, so `Θ ∈ C^∞(ℝ_{>0})`" — `κ` has a
    square-root branch point at `x = 4`; smoothness there rests entirely on `Θ ≡ 0` on
    `[4, C(5/2)]`. Make that dependence explicit.
21. **p. 16, top.** `Σ_{j≥0}((5/2+j)(1/2+j))^{-1} = 4/3` and `e^{4/3} = 3.7937…` — verified by
    telescoping. Good.
22. **p. 16, Remark 3.9.** "sharp and cannot be relaxed" on the evidence of one numerical
    evaluation. Downgrade or prove.
23. **p. 17, Theorem 3.10(ii) proof.** `|r_m| ≤ (1/3)‖y‖_∞` is **false**; the bound is `10/9`, and
    the manuscript's own `r = (½,½,0,…)` in part (iv) contradicts `1/3`. Harmless but must be fixed.
24. **p. 17, Theorem 3.10(iii).** `(1+u)^p ≤ e^{pu}` needs `1 + u > 0`; true here since
    `N ≥ 0 > j − c/2`. One clause.
25. **p. 18, Proposition 3.13.** The disclosure of the numerical input is exemplary. Put the fit
    data in a small table and say what a proof would need (a saddle-point analysis of the Neumann
    series). I reproduced the fit: `−1.088 − 2.484√n` on `n ∈ [200,418]`.
26. **pp. 18–20, Proposition 3.15.** A five-part proposition with a "Proof sketch". Not acceptable
    as is; prove, or restate as remark plus conjecture, or move to a companion note.
27. **p. 20, §4 preamble.** "Both statements are conditional" — good; carry that qualification into
    the abstract with the same force.
28. **p. 21, Remark 4.4.** The locality/regularity point about compact rectangles is important and
    easy to miss; consider promoting it to a numbered lemma, since Theorem 4.12's model space
    depends on it.
29. **p. 22, Theorem 4.8.** Nine lines of substitution. Present it as such; the load-bearing result
    is Lemma 4.5.
30. **p. 23, Remark 4.9.** `L(2,3) = 6`, `R(2,3) = 2ln2 − ln3 = 0.28768207` — verified.
31. **p. 23, Remark 4.10.** `½ln3 − ln(3/2) = 0.14384104` — verified. This remark (the clock that
    repairs the kink is the clock that kills the tangent) is the section's real insight; give it a
    number and a sentence in the introduction.
32. **p. 24, Definition 4.11 (F5).** Not a regularity hypothesis: it imports the entire
    generator-strip structure into the definition of a rank flow. Say so where (F5) is introduced,
    not only in the summary.
33. **p. 25, Remark 4.13 ¶2 and p. 40 §8 ¶2.** The same drafting history is recorded twice. Keep the
    §8 version; "the form we first wrote" does not belong in a proof.
34. **p. 25, Proposition 4.14.** Verified completely. Promote: this is the result that makes §4
    worth its pages.
35. **p. 26, l. 10.** "the two sides differ by `0.0236…`" — give both values, not just the gap.
36. **p. 27, Lemma 5.1.** Folklore; attribute, or add "we include the short proof for completeness".
37. **p. 27, Theorem 5.2.** Correct. But move Remark 5.4's concession (this is the constant-
    inhomogeneity case of Krull) to *before* the theorem, so the reader calibrates correctly; and
    consider retitling §5.2, since "Bohr–Mollerup" implies log-convexity selecting `Γ`.
38. **p. 28, Proposition 5.5(4).** The most interesting of the four; give it its own numbered
    statement ("convexity must be imposed in the generator coordinate").
39. **p. 29, Theorem 5.6(4) proof.** `Ce^{−2πy}e^{2πny} = Ce^{2π(n−1)y}`, not `Ce^{2πn(n−1)y}`.
40. **p. 30.** Carlson's theorem is invoked by name and is absent from the bibliography. Add it.
    Likewise Bernstein–Doetsch (p. 28), Grönwall/Osgood (§4.4, Remark 4.13), Whitney–Seeley
    (Remark 3.12).
41. **p. 30, Theorem 5.7 / Corollary 5.8.** Correct and elegantly short (`p(a,2^k b) = 2^k p(a,b)`
    against boundedness). Lead §5 with this, not with convexity.
42. **p. 31, Table 1.** Excellent. Move to the start of §5.
43. **p. 32, §6 preamble.** Delete the "working checkpoint (§§34–41)" sentence. See §5 above.
44. **p. 34–35, Proposition 6.6.** Delete the reference to `verify_construction_A.py`. Orbits
    verified independently (fixed point `0.288262`; 2-cycle `{0.2396503, 0.3376357}`).
45. **pp. 33–34, Theorems 6.3, 6.5.** Algebra correct; `a_+(0.99) = 1.4382863`,
    `a_-(0.99) = 0.0639818` verified. Still the most cuttable section.
46. **p. 35, Remark 6.7.** `c₂ = 0.3528574`, `c₃ = 0.0837350` verified against independently
    computed Koenigs coefficients. Good.
47. **pp. 36–38, §7.** Numbers verified: Tsallis `3.343145751`, Kaniadakis `2+√3 = 3.732050808`,
    Naudts-normalised `3.217644722`. Compress the prose; Table 2 carries the argument.
48. **p. 37, Crespo–Montáns paragraph.** "measured error `1.78 × 10^{−2}`" — say at which triple.
49. **p. 38.** "A separate search found no use of the generator `(1−q)x + q ln x`" — either say what
    was searched, or drop the sentence.
50. **p. 39, §8.** Right length, honest scope notes. Keep.
51. **p. 42, refs [4] and [20].** Both end with the editorial marker "**to verify**". Remove.
52. **p. 42, ref [23].** Milnor is cited for both Leau–Fatou and Koenigs–Schröder; fine, but give
    section numbers, since the reader is being sent there for two different theorems.
53. **Throughout.** `s` = `ln x` (§3) / flow time (§4) / nonextensive index (§7); `t` = family
    parameter / Naudts' variable; `λ, μ` = clock speeds (§4) / multiplier (§6). Add a notation table.

## 7. Recommendation

**Major revision.**

There is a real paper here, and it is the right kind of paper for *Aequationes Mathematicae*. The
core — Theorem 3.1's complete solution of the second-strip equation, Theorem 3.3's rigidity
theorem, and the two sharpness theorems 3.8 and 3.10 that show why the two-strip hypothesis is not
decoration — is a genuine contribution to the theory of conditional functional equations, and the
transport argument at the heart of Theorem 3.3 (analyticity at `x = 1` propagating to `x = ∞` along
the fibres of `x/ln x`) is the sort of idea a referee is pleased to read. The numerics I could
check all reproduce exactly, including a full independent reconstruction of the Theorem 3.10
counterexample, and the author's candour about what is not new is well above the norm. Against
that: the manuscript is about 40% longer than its content; one section is explicitly declared to
have been held to a lower standard than the rest and must either be brought up or removed; a
five-part proposition is delivered by proof sketch; the literature placement misses the
restricted-domain/conditional-Cauchy and iterative-functional-equation traditions that this
journal's readership owns, and which would both shorten and better situate §3.4 and §5; two of the
paper's three advertised results — the "no-go theorem" and the "Bohr–Mollerup theorem" — are framed
considerably larger than their proofs (a substitution at `b = 1` and `a = 1`, and a folklore lemma
about periodic convex functions); and there is one false constant in the proof of Theorem 3.10(ii),
plus two typographical errors in displayed estimates and an editorial marker left in two
bibliography entries. None of this is fatal, and none of it touches the main theorem. A revision
that cuts to ~30 pages along the lines of §5 above, repairs the items in §4 and §6, adds the
missing references, and rebalances the introduction and abstract around Theorems 3.1 and 3.3 would
in my judgement be publishable here.

**Estimated acceptance probability after revision:** ~65–70% at *Aequationes Mathematicae*, rising
to ~75–80% if the author takes the reframing seriously — that is, if the paper is presented as a
study of two conditional functional equations on curves (with hyperoperations as the motivation
rather than the subject), cuts §6 and Proposition 3.15, and states Theorem 3.1 as a result. My main
residual risk is not correctness but fit: an editor may reasonably ask whether the hyperoperation
framing places the paper outside the journal's centre of gravity, and the current introduction does
nothing to answer that.

**Alternative venues, if the editor declines.** In rough order of fit:
- *Journal of Difference Equations and Applications* — the wobble/fractional-iteration material
  (§4.5, §5) and the third-strip discussion sit naturally there;
- *Publicationes Mathematicae Debrecen* or *Annales Mathematicae Silesianae* — both routinely take
  conditional functional equations of exactly this shape;
- *Results in Mathematics* — a good fit for the §3 rigidity + sharpness package as a self-contained
  25-page paper, with §§4, 6, 7 removed;
- *Journal of Mathematical Analysis and Applications* — would most likely take the manuscript close
  to its current form and length with minor revision, but the paper would be read by fewer of the
  people equipped to appreciate Theorem 3.3, and JMAA is the least likely of these to push back on
  the §6 disclosure sentence, which is exactly the pushback the paper needs.

A last suggestion the author may or may not want. The material naturally splits. §§2–3 (with §7's
Lemma 7.1 and Table 2) is a tight, strong, ~25-page functional-equations paper with one theorem and
two sharpness results. §§4–5 (with §6 as an appendix) is a second, shorter paper on what determines
the fractional-repetition continuation — the wobble, the axioms that exclude it, and the
stationarity obstruction — which would be perfectly at home in an iteration-theory venue. Split
that way, both halves would be stronger than the union, and neither would be 43 pages.
