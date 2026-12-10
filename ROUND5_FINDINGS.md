# Round 5 findings: inverses, rank 0, the 0→3 ladder, and the structure around it (2026-12-10)

This is a summary of one exploratory session, done with AI assistance (Claude and subagents). The longer
derivations, scripts and numerics are in a separate working notebook that is not part of this repository.
The verified core is the Lean files in `lean/Hyperops/Groups/` listed at the end. They are all new, compile
with 0 `sorry`, and use only the standard axioms. They are not yet imported by `Hyperops.lean`.

Labels: **PROVED** (full proof, or a Lean theorem), **NUMERICAL** (high-precision evidence, 30–110 digits),
**CONJECTURE**, **NULL** (true but only a relabelling, or the idea turned out to be empty).

## The one-paragraph version

The framework's algebra lives at the integer rungs, and its analysis lives between them. Several independent
results find this. Distributivity, integrality of the formal group law, and finite-dimensional Lie algebras
occur only at integer ranks. No analytic family passes through any rung, there is no canonical midpoint
between + and ×, and q behaves like a unit of measurement. A single cause explains most of this: for
0<q<1, the translation field of A_q has a pole off the carrier, at x = −q/(1−q). Operation 0 is
log-sum-exp in base √2, and the degeneracy rule 2[r]2 = 4 forces that base. There is a second, analytic ladder
through the same rungs, the continuous Bennett ladder. There is also a Lie-complete (sl₂) system that drops
the degeneracy curve, keeps a finite Lie algebra, and is capped at rank 2. Zero tetration lives in the
elliptic (non-split torus) branch of that sl₂ system.

---

## 1. Inverses in the rank (a[x]b = c)

- The rank inverse on strips 1–2 was already in `rank_velocity.md` §6. Its singular set is the degeneracy loci.
- **Rank of a relation (PROVED, Lean).** Any relation Σξ_x[x] that is not identically satisfied holds at
  exactly one q ∈ ℝ∪{∞}, q = P/(P−Q), with generator Q·x − P·ln x. The "empty fibre" cases have rank ∞.
- **Harmonic composition (PROVED, Lean).** (P₁+P₂)/q = P₁/q₁ + P₂/q₂.
- **Window edges in closed form (PROVED).** q*(a) = a/(a − ln a) and q₋(a) = (a−1)/(a−1+1/e−ln a).
- **The rank inverse is two-valued at odd heights above rank 3 (NUMERICAL, with proved endpoint sign).** This
  happens outside regime A, so it does not contradict the sign law. Do not call ρ a "hyperlogarithm"; that
  name already means iterated integrals.

## 2. Operation 0 and the strip 0→1

- **Operation 0 is log-sum-exp, with the base forced to √2 (PROVED).**
  a[0]b = log_{√2}(√2^a + √2^b). 2[r]2 = 4 holds on the whole strip only for h* = 2/ln 2, because x ↦ √2^x
  fixes both 2 and 4. As a result, the base-√2 Bennett ladder has 2∘ₙ2 = 4 at every integer n.
- **The strip 0→1 is strip 1 conjugated by exp.** The pencil theorem and Theorem 4 carry over. Unlike rank 2,
  there is no no-go at rank 1.
- **The two ways of building ranks split at both ends.** Conjugation (Bennett) and iteration (Goodstein)
  agree at ranks 1 and 2 and split at 0 and 3.
- **Ruled out:** the successor, zeration (not associative), and max (only a dequantization limit).
- **Information-theoretic reading.** The locus LSE = + is the Kraft equality, and h* is "half-bits" (NULL as physics).

## 3. Algebraic structure, and why algebra lives at the rungs

- **What A_q and M_q are.** (X, A_q, M_q) is a real vector space (NULL). The only law that distributes over
  A_q is Pap's g-semiring (known).
- **Distributivity only between adjacent rungs (PROVED).** It occurs only in the (r, r+1, r) pattern.
  Two group laws never distribute over each other.
- **Formal group laws (PROVED).**
  - The normalized log is (1−μ)t + μ ln(1+t), with μ = 1/(1+W(α)).
  - It is ℤ_p-integral iff μ ∈ {0} ∪ (1+pℤ_p). It is never ℤ-integral for 0<q<1.
  - It is rational iff q = 1/(1+we^w), w ∈ ℚ>0. Its heights are 1 or ∞.
- **Lie algebra (PROVED).** The translation fields of A_q and A_q′ generate a finite-dimensional algebra
  iff {q,q′} = {0,1}. Otherwise they generate Witt-type algebras that are dense in all vector fields.
- **Unifying cause (PROVED).** The pole of the translation field at x = −q/(1−q) explains finite Lie
  algebras, rationality (Coleman–McGuinness 1991) and distributivity. Two ranks are algebraic iff their
  transition map has Schwarzian A·k′²+B; that is, their lines in the space of projective structures meet.
  The p-adic discs are *not* explained by this (open; agent running).
- **Projective no-go (PROVED).** No continuous path of laws from + to × stays in one finite-dimensional algebra.

## 4. Calculus

- **The derivative that drops rank is δ_q f = (Φ_q∘f)′ (PROVED, Lean).** It drops rank by exactly q. One
  deformed Leibniz rule covers both the product rule and the f^g rule.
- **Fractional order is a different axis from rank.** Transported operators of any order preserve rank.
  𝔉_q gives the A_q-compatible fractional coefficients exactly, but no linear semigroup has them.
- **Interpolated limit definition.** Every honest limit is a change of variables (NULL). The cases that
  survive are finite steps (conjugated Jackson calculi) and the tropical limit.
- **ε–δ.** Topology does not change (NULL). There are exactly three Lipschitz classes: q = 0, 0<q<1, q = 1.
  Completeness switches on for q > 0.
- **Fractional sophomore's dream (PROVED; spot-checked at α = ½, 1, 2.5).**
  I^α[x^x](1) = Σₙ (1/n!) ∂ₐⁿ[Γ(a+1)/Γ(a+1+α)] at a = n. α = 1 recovers Bernoulli's identity.
  Novelty is not yet checked properly.

## 5. Modulo, periodicity, zero tetration

- **Rank-q modulo is canonical with strip-2 = M_q (PROVED, Lean).** It runs from the remainder (q=0) to the
  mantissa (q=1). For n<1 the circle collapses on the identity curve (§9).
- **The elliptic "1-D shadow" holds only at the ends.** At q=1 it is the real Tate curve, and at the n→∞
  corner it matches the moduli family. In between it fails: the deck map is transcendental. Rank and moduli
  are different coordinates.
- **The zero-tetration branch selection (checkpoint open question) is now PROVED.** Minimal winding ⇔
  faithful circle ⇔ least period 2 ⇔ minimal exponential type π (Carlson). So π is the minimal growth type of
  any entire interpolant of 1,0,1,0,…
- **Rank-q Benford.** It holds for a.e. q (PROVED, Koksma). The first-digit law is a mixture of uniform and Benford.

## 6. Midpoints between operations and inverses

- **No real half-inverse exists, and the complex one is forced (PROVED, Lean).** The half-inverse is the
  scalar i: a ⊕_{1/2} b = a[1+q](b[2+q]i). It is the same mechanism as the zero-tetration swap lift. The twists
  ⊕_t form a U(1) family of medial quasigroups.
- **The complex inverse of Φ_q is the Wright ω function.** The rotation is a circle action inside an explicit radius.
- **No canonical midpoint between + and × (PROVED).** Four natural notions disagree, and 2[r]2 = 4 cannot select one.

## 7. The 0→3 ladder

- **Stack-of-strips theorem (PROVED).** No analytic family passes through any rung 0–3, under any
  parametrization of rank. Gluing is always C^∞ and never analytic.
- **The continuous Bennett ladder (NUMERICAL construction).** It is built from Koenigs iteration of √2^x at its
  fixed point 4. It hits LSE_{√2}, +, × and Bennett's law exactly at ν = 0,1,2,3, is entire in rank, and makes
  rank additive. It differs from Construction A by 4–7% between rungs. Construction A is the *chordal*
  interpolation, and Bennett is the one-parameter-group curve through the same vertices. The ladders built at
  the fixed points 2 and 4 differ by 7·10⁻²⁵.
- **Rung 3.** There is a closed form for the right velocity. Left and right velocities have opposite signs for
  all h>0, h≠1.
- **Continuation.** Strips 0→1, 1→2 and 2→3 are single-valued on explicit Lambert-type curves. The monodromy
  is FSym(ℤ)⋊ℤ (closing an item in `complex_rank.md`). The Koenigs strip has a new branch point on the identity curve.
- **Elliptic hypothesis refuted as a single path.** Tate tropicalizes to rank 1, not 0. Elliptic curves sit
  transverse to the ladder. Strip 2→3 is the endomorphism action, with End = ℝ.

## 8. Abel functions and recursions

- **Abel → Schröder → Böttcher as the ladder is REFUTED in the iteration slot.** In the left slot it holds but is NULL.
- **Universal chart (PROVED, Lean).** σ_q = x·e^{αx} and Φ_q = q ln σ_q. The pencil x + ρ ln x is exactly
  the set of formal parabolic normal forms. q moves the generator's pole from 0 to ∞.
- **Wobble.** Szekeres/Kopell differentiability at 0 and Fatou asymptotics at ∞ are new wobble-killing axioms.
- **Mixed-rank recursions.** They have an explicit stabilized fixed point, then period-doubling into chaos
  (NUMERICAL). Two translations of different ranks never compose to a translation of any rank (PROVED).
- **Lambert-W asymptotics for slow parabolic iteration (NUMERICAL).** For ln(1+x), xₙ ≈ 6/W(3e^{3(n+C)}).

## 9. The identity curve q*(a) = a/(a − ln a)

- **It is the curve a = e_q (PROVED, Lean).** It governs three phenomena: the modulo collapse, the rank-3
  window edge, and the Koenigs branch point. All three are the zero of ε = Φ_q(a), the speed of b ↦ M_q(a,b).
- **The branch is a power branch (q−q*)^h.** Integer heights do not branch.
- **Phase diagram.** Every distinguished curve has the form a = M_q(L, 1/L), with L ∈ {e_q, e, 1, …}.
  Regime A is exactly e_q < L < e.
- **Natural boundary at |λ| = 1: CONJECTURE.** It must be proved at non-integer heights (cf. Marmi–Sauzin).

## 10. Growth rank for counting sequences: NULL

- **At fixed fractional rank, the operation is the lower rung with a renormalized base** c = a + κ ln a
  (PROVED). The fixed-base growth rank only sees the exponential growth constant: 3ⁿ ↦ 3.59 and Catalan ↦ 3.74
  (base 2), and all super-exponential sequences map to 4.
- The canonical continuous growth scale is Abel-function exponentiality (Écalle, Boshernitzan). That is prior art.

## 11. Statistics and probability

- **Interaction scale.** The useful parameter is the crossover c = q/(1−q), not q, because q carries units.
  c/R₀₀ = −RERI / ln MIR, with Fieller confidence sets (coverage 94–95%). Closest prior art: Breslow–Storer
  1985 and Thomas 1981. What this family adds is linearity in the parameter, which gives closed forms. It is
  a candidate short methods letter.
- **Φ_q is the integrated Michaelis–Menten equation (K = 1/α).**
- **Φ_q-normal laws.** Their entropy is q·Shannon + (1−q)/2·Gini–Simpson. They are the inverse of Goerg's
  Lambert W × F, and close to Box–Cox-normal.

## 12. The sl₂ (Lie-complete) system and the tradeoff

- **Lie's theorem forces generators ∫dx/(a+bx+cx²).** There are three types: parabolic (G_a), hyperbolic
  (G_m) and elliptic (non-split torus, tangent addition).
- **Degeneracy and Lie structure are compatible only at (2,2).** A normalization (identity 4t/(1+3t)) keeps
  2∘2 = 4 *and* a finite Lie algebra, but not the whole agreement curve.
- **Zero tetration is the elliptic type, via a Cayley transform.** (1+e^{iπh})/2 = 1/(1 − i·tan(πh/2)).
- **Ceiling (PROVED).** No Lie-preserving system containing + and × has a law with a∘2 = a·a. So Lie
  structure caps out at rank 2.

---

## Common threads

1. **Algebra at the rungs, analysis between them.** This has one cause, the off-carrier pole of the A_q
   translation field.
2. **The founding invariant is √2^x dynamics.** 2 and 4 are the fixed points of x ↦ √2^x.
3. **Half-steps are complex.** i, e^{iπh} and π appear in the half-inverse, zero tetration, monodromy, and the
   Bennett ladder's imaginary period.
4. **The identity e_q = e^{−W(α)} and the chart σ_q = x e^{αx} organize the strips.** q itself is a unit
   choice: it is canonical only up to scale.
5. **x + c ln x is the universal linear-to-log crossover.** It appears as Michaelis–Menten, the interaction
   scale, mixed noise, and mean interpolation.
6. **A tradeoff.** Degeneracy plus climbing (Construction A) versus Lie structure plus analyticity (sl₂, Bennett).

## Still in progress at time of writing

- the 3→4 strip in the Kneser regime;
- the (s,q) power-mean surface (s=1 Construction A, s=0 Box–Cox, s=−1 sl₂);
- quaternion means and the Weyl phase;
- p-adic integrality;
- the ambient structure: the classification of 1-D group laws, with Weierstrass cubics as the algebraic locus.

## Lean files (new, `lean/Hyperops/Groups/`)

| File | Content |
|---|---|
| `RankInverse.lean` | rank of a relation, uniqueness, harmonic composition, rank inverses of A_q, M_q |
| `RankAlgebra.lean` | vector-space identities, non-distributivity of group laws, Eckmann–Hilton across ranks |
| `RankZero.lean` | key steps of the LSE characterization |
| `RankModulo.lean` | floor form = transported form; floor ignores wobble |
| `RankMidpoint.lean` | no real half-inverse; twist algebra; self-dual point |
| `RankCalculus.lean` | δ_q rank drop, chain/product rules, Lipschitz classes |
| `RankLadder.lean` | strips as chords fixing 2 and 4 in base √2 |
| `RankAbel.lean` | universal chart identities; composition of different-rank translations |
| `RankProjective.lean` | projective/Lie criterion lemmas |
| `IdentityCurve.lean` | e_q = a ⇔ q = q*(a); M_q(a,·) constant on the curve |
