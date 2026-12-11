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

## 13. The ambient structure: where everything lives

- **Construction A is algebraic one dimension up (PROVED).** It is the pencil of invariant differentials of
  the 2-dim group G_a×G_m. The algebraic members of such a pencil are its 1-dim quotients (Rosenlicht/Serre).
  G_a×G_m is split, so there are exactly two: + and ×. That is *why* the rungs are where they are. The
  space of all analytic laws has no moduli (Aczél), so it is the wrong ambient space.
- **One family holds all three systems.** It is ω = (x−p)dx/√(4x³−g₂x−g₃), a Weierstrass type plus the zero p of ω.
  - The elliptic version is the generic fibre.
  - The sl₂ system is the zero-free section over singular cubics.
  - Construction A is the exceptional curve of the blow-up where the zero of ω, the identity and the split
    node collide (PROVED; law-level error O(ε)).
  - Rank is the cross-ratio p_q/e_q = −1/W(α).
- **Properties as incidences.** A rung is where the zero of ω hits a pole. Bijectivity means the zero is off
  the carrier; that zero is the off-carrier pole of §3. The degeneracy locus is {AJ(a)+AJ(b) ∈ AJ(C)}, the
  same for every member of a fibre.
- **Ghost rung (NUMERICAL; bijectivity CONJECTURE).** On smooth curves the weight line W₀ survives as a
  transcendental third distinguished member, α = η₃/ω₃.
- **Chromatic height is orthogonal to rank (CITED + NULL).** Height lives on the base, and rank lives in the fibre.

## 14. p-adic integrality explained

- **The framework supplies its own isomorphism to Ĝ_m (PROVED; 200/200 checks).**
  ψ_μ(t) = (1+t)e^{wt} − 1, via σ_q = x e^{αx}. The obstruction is the factor e^{wt}. The true criterion is
  v(1−μ) ≥ 1/(p−1), the integrality disc of exp; 1+pℤ_p is what that disc looks like inside ℚ_p. Over
  ramified extensions there are integral laws that are not strictly ≅ Ĝ_m, e.g. μ = 1+√3 at p = 3.
- **Reachable ranks are automatically integral (PROVED, via Mező's p-adic Lambert W).** Rational q = a/b lives
  at the odd p | b−a, and at p = 2 when 4 | b−a. The product formula then gives "never ℤ-integral" adelically.
- **p-adic Construction A (PROVED).** It is a group iff q ∈ 1+pℤ_p, and then A_q(a,b) ≡ ab mod p^{v(1−q)}.
  p-adic rank is continuous but does not interpolate hyperoperations (NULL).
- **Pole criterion (PROVED).** Integral ⇔ the pole −q/(1−q) lies p-adically outside the closed unit disc.
  So all the rigidity results, archimedean and p-adic, trace to the one pole (the zero of ω).

## 15. The (s,q) generator surface

- **1/Φ′_{s,q} = M_{−s}(1, x) (PROVED).** s is form/field duality.
  - s = 1 interpolates the 1-forms linearly: Construction A.
  - s = −1 interpolates the vector fields linearly: the sl₂/aff(1) line.
  - s = 0 is the self-dual Box–Cox/Tsallis midpoint.
- **2∘2 = 4 at a single point is a gauge choice (PROVED, Lean).** Whole-locus degeneracy holds only on s = 1.
  Lie-finiteness with both + and × holds only on s = −1.
- **Tradeoff theorem (PROVED, Lean core).** A generator that is Lie-compatible with + and × *and* preserves
  the whole degeneracy locus is + or ×.
- **s = 0 slice.** The pair (q,q′) is Lie-finite iff q′ = 1 or q+q′ = 2. The triple {0,1,2} gives sl₂ as
  (sum, product, parallel sum).
- **FGL integrality.** It holds for s = −2, −1, 0, never for s = 1/m. For s = −n it holds at p ≡ 1 mod n
  (NUMERICAL; Fermat-curve pattern CONJECTURE).
- **The Bennett ladder is off the surface (NUMERICAL).**
- **Self-similarity (s as a rank one level up): hand calculation only, not yet confirmed numerically.**
- **Prior art.** Two-parameter deformed logs (Kaniadakis–Lissia–Scarfone, Borges–Roditi) contain s = 0 but not s = ±1.

## 16. Strip 3→4 in the Kneser regime

- **Paulsen–Cowgill adapted to rank q (NUMERICAL).** It reproduces Kneser tetration to 33 digits at base e
  and 30 at base 2, and reaches 22–24 digits for q < 1. As q → 1 it tends to Kneser linearly.
- **Branch points (PROVED, given one numerically verified orbit fact).** For every q < 1, the critical point
  at x = −q/(1−q) creates square-root branch points reaching +i∞. Rank 4 alone has none.
- **A second canonical solution T^Ξ (PROVED selection theorem).** It is built by Koenigs linearization at ∞
  and joins up with rank 3. It differs from the Kneser-type solution by an exponentially small wobble.
- **Parabolic wall.** The strip is numerically C² across it.
- **Correction to `third_strip.md` §6.** For a < 1 the rank-3 right tangent does not strictly exist: the
  difference oscillates at size ~e^{−2π²/|ln a|}. The tabulated values are accurate "apparent tangents".
- **Prop 7.4 (regime B) gap closed (PROVED).** Solutions of exponential type < 3π form exactly the cos/sin pencil.

## 17. Weyl and quaternions

- **Rank q is the quantization ordering parameter τ = q/2 (PROVED, Lean).** With the identity-normalized
  generator, Heisenberg ab = Ã_q(a,b)·exp(c_q E₁₃), where c_q = xy′ − (q/2)(xy′+x′y). q = 0 is standard
  ordering and q = 1 is Weyl ordering. q changes the cocycle only by a coboundary.
- **Quaternions have no central phase (H²(su(2)) = 0) (Lean).** Rank-q means of rotations are sound, but they are
  variants of known power-Euclidean families (NULL). Markley's eigenvector mean wins under outliers.
- The midpoint twist ⊕_t is not a Weyl twist: it twists by an automorphism, not a cocycle.

## Recurring patterns (updated)

- **The pole at −q/(1−q), i.e. the zero of ω,** governs Lie finiteness, rationality, distributivity, p-adic
  integrality, the branch points of the 3→4 strip, and the rung count.
- **Two fixed points disagree by an exponentially small periodic function:** √2^x at 2 vs 4, mixed-rank flows,
  and Kneser vs T^Ξ.
- **Carlson/π selection:** zero tetration, and regime B of strip 3→4.

## 18. The (s,q) surface: curves, integrality, and a probabilistic meaning

- **Torus, not Fermat Jacobian (PROVED).** For s = −n the differential descends to dv/(1 − q vⁿ) on ℙ¹.
  - For every s ≠ 0, Φ is an incomplete beta function.
  - The surface is the real moduli of pointed twisted differentials on ℙ¹ (the identification is PROVED; that this is
    the right ambient space is CONJECTURE).
- **Theorem F (PROVED; 1031/1031 numerical checks).** For odd p ∤ ab, the FGL is ℤ_p-integral iff s = −1 or s = −a/b
  with a > b and p ≡ 1 mod a. It then has height 1, with a Kummer-character unit root.
  - ℤ-integrality (up to scaling) holds exactly on s ∈ {−2, −1, 0}.
  - The involution (s,w) ↦ (−s/(1+s), 1/w) preserves all of this.
- **Rungs (PROVED).** Each slice is algebraic for all q or for none: all q on s ∈ {−1, −2}, and s = 0 at rational q.
  Every other slice has rungs only at q = 0, 1.
- **Self-similarity (NUMERICAL).** The fixed point of G(G′(x)) = q·G(1/x) exists globally. It is tangent to
  s = 1 − q and transcendental at q = ½ and ⅓.
- **Mixture theorem (PROVED).** For |s| ≤ 1, Φ′_{s,q}(x) = E_B[1/((1−B)+Bx)], with B a random rank of mean q and
  variance (1+s)q(1−q)/2. So every generator is a random mixture of sl₂ generators:
  - s = 1 (Construction A): B ~ Bernoulli(q);
  - s = 0 (Box–Cox): B ~ Beta(q, 1−q);
  - s = −1 (sl₂): B = q, deterministic.
  - For −1 ≤ s ≤ 0, B is a Poisson–Dirichlet mean: s is the Chinese-restaurant discount.
  - The band |s| ≤ 1 is exactly where this mixture exists (Stieltjes/Thorin). The same band is the
    operator-monotone region and the quantum data-processing region.
- **Exponential-family face (PROVED).** Φ is a cumulant function for every s, with an explicit variance function:
  Gamma (s = −1), Tweedie (s = 0), shifted Gamma (s = 1).
- **Trees (PROVED).** Inverting σ_q gives Abel polynomials. The Poisson Galton–Watson total-progeny pgf is the
  rank-1 → rank-q transition, with q = 1/(1−λ), and −c is the tree function's branch value. Abel's binomial identity
  is NOT rank-q convolution.

## 19. Ladder, geometry, Minkowski, Clifford

- **Not a tower (PROVED).** Strips 1→2→3→4 use one generator Φ_q three ways: law A_q, scalar action M_q, iteration
  T_q. Chart non-gluing does not explain the stack-of-strips theorem; the switch of slot does.
  - Every interior chord member has exactly one ω-zero; Bennett's ω_ν is zero-free.
  - p_q = crit(g) is the only finite branch point of every strip's inverse, up to rank 4.
- **Geometry.**
  - **Self-measuring cubes (PROVED, Lean):** 2 and 4 are the dimensions where the √2-cube's volume equals its
    dimension. The stable self-measuring dimension is < e, and a₊(q) always meets it at dimension e.
  - **A_q is a projection** of (a+b, ab) onto the curve (t, ln t).
  - **The unit-invariant rank metric is |d logit q|** (the Hilbert metric).
  - **The (s,q) surface is Amari's α-integration.**
  - **The sl₂ branch is κ-stereographic addition.** Its curvature floor is −1/(4φ⁵).
- **Minkowski (PROVED, Lean).** Q(α,β) = αβ is the unique form whose null lines are the rungs.
  - Q(ω_q) = q(1−q), so the window 0<q<1 is the timelike cone.
  - Rapidity is ½ ln c and velocity is 2q−1; unit changes are boosts.
  - Mostly a relabelling of ℙ¹ with two marked points.
- **Clifford / Cayley–Klein (PROVED, Lean).** Construction A is the invariant-differential pencil of the dual-number
  units. Deforming ε² = 0 to j² = −τ keeps the ω-zero at −q/(1−q) for every τ:
  - for τ < 0 there are dense extra rungs;
  - for τ > 0 the interior dies, and only the circle rung, the zero-tetration phase, survives.
  - Dual-quaternion blending: NULL.

## 20. Hilbert space, Hermitian operators, quantum mechanics

- **Hilbert (PROVED).** F_q is the warped Fourier transform (Baraniuk–Jones).
  - **The ω-zero is the self-adjointness boundary.** The deficiency indices of −iD_q are (0,0) exactly on (0,1].
  - **Exponential type acts as a band limit:** type < π gives zero tetration (Carlson), and type < 3π gives regime B.
  - **Schwarz–Pick:** no Hardy space holds both fixed points 2 and 4.
  - **Abel-gap law (NUMERICAL):** |c₁| ≈ 0.088·e^{−2π²/|ln λ|}.
- **The q↔2−q flip (PROVED, Lean).** Inversion maps rank q to rank 2−q. On the operator side the flip is τ ↦ 1−τ,
  i.e. the adjoint / Fourier conjugation.
  - **q = 1 (Weyl) is its fixed point,** and it is also:
    - the Hermitian rank;
    - the centre of a PT-type real-spectrum window with an exceptional point (clock/shift matrices);
    - the self-dual matrix mean;
    - the only rank where Ando–Hiai holds;
    - the rank with the unitary half-inverse;
    - the only completely monotone copula.
  - **Born–Jordan** is the average over q ∈ [0,2]. Averaging the cocycles gives Weyl.
- **Löwner (PROVED).** Φ_q is operator monotone and concave iff q ∈ [0,1]. 1/Φ_q′ is a weighted harmonic mean whose
  Kubo–Ando measure is an atom at c. The (s,q) surface is the Lim–Pálfia power means.
  - **Matrix trilemma (Lean core):** on matrix cones no smooth law is associative, commutative, with linear left
    translations, and extends ×.
- **The xp family (PROVED).** H_q = ½(a_q p + p a_q), with a_q = (1+c)x/(x+c), runs from momentum to Berry–Keating xp.
  - It is unitarily free momentum.
  - Rank acts as a regulator with an energy ceiling 1+c.
  - Below the ceiling there is a Rydberg series (NUMERICAL).
  - No Riemann claims.
- **Quantum divergences (PROVED).** DPI holds for |s| ≤ 1, with the boundary at the ω-zero.
  - The s = 1 slice gives the Vincze–Le Cam extreme divergences. Integrating over dq/q gives Umegaki and
    Belavkin–Staszewski.
  - The family is known as a class.

## 21. Logic, copulas, and prior art for the framework itself

- **t-norms (CITED/PROVED).** Construction A recentred at 1 is a Ling-type Archimedean t-norm (a sum of generators);
  no named family matches, Frank is closest.
  - Box–Cox = Schweizer–Sklar.
  - Op 0 = Aczél–Alsina.
  - The elliptic comparator = Sugeno–Weber.
  - **Papers should cite Ling 1965, Schweizer–Sklar and Klement–Mesiar–Pap.**
- **Copulas.** Construction A is an Archimedean copula family with negative dependence only.
  - Kendall's τ is a dilogarithm (PROVED). On Clayton, the τ log-odds equals the logit/rapidity coordinate.
  - **Strict ⇔ unitary region.** Only q = 1 is completely monotone.
  - Mostert–Shields atoms = the + rung, the × rung and op 0; this explains only the q = 0 rung.
  - Applied value: low.
- **Interpolated Boolean / paradox clock.**
  - The zero-tetration clock is the fractional NOT X^h; its phase rate π is the Nyquist frequency.
  - **Carlson axiom M** (the integer ticks determine the amplitude) selects the minimal generator for every Z_N.
- **Logic generator.**
  - The term algebra 𝓔_∞ cannot contain "A = not A"; the re-entrant solution lives in the final coalgebra νF.
  - NOT is the unique fixed-point-free Bool → Bool.
  - **By Lawvere, a paradox clock requires incomplete self-representation.**
- **Gödel / diagonal.** The diagonal x = f(Ax) reads:
  - statically with memory (Gödel/GL: ¬□⊥);
  - statically without delay (Tarski, Kripke, ½);
  - dynamically with delay and no memory (the revision clock).
  - Guarded recursion makes "paradox ⇒ transition" a typing theorem: the liar has no static type (Lean).
- **GKS (PROVED, Lean).** Goyal–Knuth–Skilling's three pair algebras are the Cayley–Klein triad (complex / dual / split).
  Rank-q quantum theory is exactly their excluded case C2, and consistency forces the complex type.

## 22. Pentation and rank 5

- **Degeneracy (PROVED, Lean).** 2[1+q]2 = 2[2+q]2 = 2[3+q]2 = 2[4+q]2 = Φ⁻¹(2Φ(2)) for every generator.
  - It equals 4 in the degeneracy gauge on every (s,q).
  - Only on s = 1 does it hold without a gauge choice, because Φ(4) = 2Φ(2) identically.
  - This corrects tetration_derivatives Rem. C.8.
- **Kneser-regime pentation (NUMERICAL).** It is built by regular iteration at the lowest fixed point and validated at
  q = 1 against published values (pent_e(½) = 1.632324740436…, 19–24 digits).
  - **Rank-5 phase diagram:** three real fixed points below the merger a₅(s,q), with a₅(1,1) = 1.6353…
    (the enigma base). a₅ falls as s rises.
  - Base-e tetration has ONE negative real fixed point, not two.
- **Analyticity (PROVED).**
  - No analytic family passes through any rung, by a one-line negative-height argument (needs only Φ(1) > 0; every slice).
  - Regular fourth strips have log-singularity lattices.
  - At rank 5 the first obstruction is the carrier pole, not the ω-zero.
  - On s = −1 the 3→4 strip is exactly conjugated classical Kneser tetration.
- **Q7.1.** There is an exact reduction D(y) > R(w(y)) (PROVED, Lean), and a numerical certificate on 28 (s,q,a)
  points. A proof still needs a C³ wobble bound and a slope bound.

## Synthesis

**Interpolating arithmetic has a forced geometry.**
- **One family:** the invariant-differential pencil of the dual-number units G_a × G_m.
- **One obstruction:** the zero of ω at −q/(1−q). It governs:
  - Lie finiteness, rationality, distributivity and integrality;
  - self-adjointness, operator monotonicity, DPI and strictness;
  - the branch points up to rank 4.
- **One symmetry:** q ↔ 2−q, whose fixed point q = 1 is the Weyl/Hermitian/self-dual rank.
- **What sits between the rungs:** in-between ranks are random mixtures of Lie-complete ranks (|s| ≤ 1). The rungs
  are the deterministic extremes. Consistency of quantum composition picks the complex member of the same Cayley–Klein
  triad, which is where zero tetration lives.

> **Superseded: see the referee pass below.** The "one family / one obstruction / one symmetry" framing is
> overstated. The family and the mixture are known, the symmetry is mostly tautological, and the obstruction is
> mostly "q is not a rung".

## Referee pass (adversarial check of the headline claims)

Full report: `claudes_corner/notes/opgroups2/referee_headline.md`.

| Claim | Verdict |
|---|---|
| Ambient pencil (§13) | **TRUE + KNOWN.** Serre's generalized Jacobian of (ℙ¹, [0]+2[∞]) = k[ε]^×. Two algebraic members: Rosenlicht–Serre + Weierstrass–Phragmén. "Why the rungs are where they are" is circular: the pencil is spanned by dx and dx/x. |
| ω-zero as the single cause | **OVERSTATED.** On ℙ¹, ω always has exactly one zero, so "zero exists" ⇔ "q is not a rung". |
| q ↔ 2−q flip (§17, §20) | **TRUE but TAUTOLOGICAL.** x ↦ 1/x sends the 2-jet q to 2−q for every identity-normalized generator, and Weyl-type dictionaries only see the 2-jet. The adjoint/Fourier statements are textbook (Shubin; Boggiatto–De Donno–Oliaro 2010). |
| Mixture theorem (§18) | **TRUE + KNOWN.** It is the Kubo–Ando/Hansen representation of weighted power means. For −1<s<0 it is James 2010 (AAP 20), eq. (46) and Prop. 5.1 (Tsilevich's Markov–Krein identity). New: only the "random rank" reading. |

**What the ω-zero really does:**
- **Tautological:** Lie finiteness, distributivity, operator monotonicity of Φ_q.
- **Genuine:**
  - bijectivity;
  - self-adjointness, which also depends on the x = 0 end;
  - branch points up to rank 4, as an instance of the generic "inverses branch at critical points".
- **Corrections:**
  - **Rationality:** the cuspidal pencil has an ω-zero for every q, and every member is algebraic.
  - **p-adic integrality (§14):** the pole criterion is **false beyond ℚ_p**. Exact counterexamples:
    - p = 3, v(λ) = ¼: the x³y³ coefficient has valuation −¼;
    - p = 2, v(λ) = ½: the x⁴y⁴ coefficient has valuation −1.

    The true criterion is v(1−μ) ≥ 1/(p−1) (Thm 1′ of padic_integrality).
  - **DPI boundary (§20):** its position in s does not depend on q. It is the classical [−1,1] window for
    operator-monotone power means; at s = −1 the relevant zero is −1/c.
  - **t-norm strictness:** decided by the x = 0 end (∫₀Φ′ = ∞), not by the ω-zero. Remove it from the list.

**Other corrections:**
- **§20, "q = 1 is the self-dual mean":** under Kubo–Ando duality f ↦ 1/f(1/x), the self-dual means are s = 0 for
  every q. Name which duality is meant.
- **§20, "only rank where Ando–Hiai holds":** this depends on the convention; in the ≥ form, q = 0 holds by Jensen.
- **§20, "only completely monotone copula":** that is the × rung, not a consequence of the flip.
- **§18:** the variance formula and the Poisson–Dirichlet identification are CITED, not PROVED.
- **Synthesis:** "one obstruction" holds only up to rank 4 (§22).

**Not yet refereed, so still candidates for novelty:**
- Theorem F (Fermat-slice integrality);
- the degeneracy and rank-5 phase results;
- the Kneser-regime pentation numerics;
- the Q7.1 reduction;
- the organizing synthesis itself, as a map of known pieces.

**Must-cite:**
- Rosenlicht; Serre, *Algebraic Groups and Class Fields*; Phragmén 1884; Aczél 1948.
- Hazewinkel; Ravenel App. A2; Koblitz GTM 58.
- Bhatia, *Matrix Analysis* Ch. V; Chernoff 1973; Ling 1965; Klement–Mesiar–Pap.
- Shubin §23; Folland; Boggiatto–De Donno–Oliaro 2010; Cohen 1966; de Gosson 2016.
- Kubo–Ando 1980; Hansen 2013; Lim–Pálfia 2012.
- James 2010; Tsilevich; Kerov 1998; Tsilevich–Vershik–Yor; Cifarelli–Regazzini 1990; Pitman 2006; Bondesson 1992;
  Jørgensen 1997.

## Round 6 (2026-12-10/11): proofs, limits, transcendence

**Q7.1 (unique inflection of the bounded fourth strip): PROVED.** (q71_proof.md, q71_surface.md)
- **The proof.** At every zero of η5′, η5″ = −η·κ′ with κ = (ln ψ5′)′. ψ5′ is log-convex, from the recursion
  ℓ(x+1) = ℓ(x) + F(g(x)), F = ln f′. So every zero is an up-crossing, and there is exactly one.
- **No wobble bound is needed.**
- **Region:** every slice with s ≥ −1, wherever p₀ exists. This covers all 21 rank5_surface points.
  - The key identity: F″ = −(1+s)q(1−q)f′²f^{−s−2}/A². So (H3) holds iff s ≥ −1.
  - (H1) and (H2) now have slice-free proofs.
  - The wall a_c is now exactly Δ = 0.
- **s < −1:** the proof fails, but Q7.1 held at 6/6 points, 2 of them interval-certified.
- **Kneser regime:** the statement is false (two inflections).
- **Lean:** Q71, Q71Surface. Several analytic facts are paper-only; see the notes.

**a[∞]b.** (rank_infinity.md)
- **Trichotomy (PROVED, Lean, all generators):** a[n]2 falls, stays constant or rises in n as a <, =, > 2. Hence η_n ≤ 2.
  - This proves one half of the Tetration Forum's folk conjecture η_n → 2.
- **Limit:** a[∞]b = min(b+1, a) for 1 < a ≤ 2, a tropical left-zero band. It is an exact fixed point of the rank map,
  and it is not analytic.
- **Values:** η₆ = 1.737355925151688. Empirically 2 − η_n ≈ 2.49/(n ln n) in the linear scheme.
- **Bottom end:** the ladder bottoms out at max(a,b).
- **Universal across (s,q).**

**Strips 4→5 and 5→6.** (strip_4_5_6.md)
- **Validation at q=1:** 20-digit agreement with the forum's base-e pentation.
- **4→5 strip:**
  - Degeneracy 2[5+q]2 = 4 (Lean).
  - Log lattices as before; on s = 0 they become algebraic.
  - The wobble law holds, with a multiplier switch near q ≈ 0.65.
- **5→6 strip:**
  - Parity rule (PROVED).
  - a₆(s,q) table; a₆(1,1) = 1.73736 = η₆, computed independently.
  - A new lower-pair wall a_low.
  - Left-end dichotomy (PROVED).
- **Stacking rules:**
  - A: merger wall at rank k = entry wall at rank k+1.
  - B: left ends alternate.
  - C: lattice placement (Lean).
- **Self-similarity:** approximate only.

**Larger structure.** (larger_structure.md) The (s,q) surface is the cusp edge β = 0 of the incomplete-beta /
Euclidean Schwarz–Christoffel family:
- Φ′ = ((1−q) + q x^{−s})^{1/s−β}, with α = −1/s.
- The two normalisations (+ at q=0, × at q=1) cut out exactly this edge (Lean).
- Off the edge there are 13 elliptic CM rung points.
- The mixture theorem extends to the wedge |s| ≤ 1, 0 ≤ 1−sβ ≤ 1.
- Classical structure; only the dictionary is new.

**Cross-interpolation of the three slices.** (cross_interpolation.md)
- The surface is not closed under it: a 3-jet triangle obstruction (PROVED).
- AHM → Box–Cox holds only at q = ½. The correct statement is the dual pairing (s,q)·(−s,1−q) → G_{0,½} (Lean).
- AGM limits are elliptic-K generators.
- Nothing beats the tradeoff.

**Transcendence.** (transcendence_rules.md, schanuel_route.md, gs_route.md, pi_tower.md)
- **Unconditional (HL / Baker / GS):**
  - A_q(a,b) at algebraic data is algebraic **iff (a−1)(b−1) = 1**, the degeneracy locus.
  - e_q, q*(a) and fixed points are transcendental.
  - Ranks on strips 1–2 are transcendental except at rungs.
  - Every **rational slice** is elementary (Chebyshev) and decided by Baker; prime-power numerators are fully
    classified.
  - Consecutive algebraic tetration heights force a^{r−1} = r.
- **Under Schanuel:**
  - T_q(a,n), n ≥ 3, are transcendental and jointly independent with e_q, q*, q₋, a₊ and the multipliers. The
    induction was refereed CORRECT; n = 3 is in Lean.
  - Non-integer heights: at most one algebraic value per orbit h+ℤ.
  - η₅, η₆ and a₅ are out of reach even under Schanuel.
- **π tower:**
  - Schanuel ⇒ π^^n is transcendental (Lean).
  - Unconditional disjunctions, e.g. one of {π^π, π^^3, M_q(a, ln π)} is transcendental (Lean). These are probably
    folklore.
  - π^^3 = 1340164183006357435.2974… is not an integer. Integrality of π^^4 is infeasible to decide.
  - The framework's π is only the circle period: NULL link.
- **Corrections:**
  - transcendence_rules G2's example A_{1/√2}(2,4) is not proved.
  - G3: rational s is elementary.
  - e^{1/e}'s transcendence is OPEN unconditionally.

**Nulls:**
- **RH crossover:** NONE. Alpöge's route is Stepanov/Landau, not spectral.
- **FLT crossover:** NONE. The framework only reaches the trivial points; Theorem F's unit roots are not Jacobi sums.
- **Optimization:** no gain over baselines. ψ_q is the reverse hypentropy. Round 2 was cut off by a rate limit, and
  its section in optimization.md is incomplete.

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
| `Strip34.lean` | normal-form lemmas for the 3→4 strip |
| `WeylPhase.lean` | Heisenberg ordering cocycle c_q; traceless commutator of principal logs; swap-lift relation |
| `PadicIntegrality.lean` | 2-adic condition, Tate criterion, dominance, 2∘2=4 on ℤ_p^× |
| `GeneratorSurface.lean` | degeneracy gauge; form-and-field-linear tradeoff core |
| `WeylOrdering.lean` | q ↔ 2−q flip under inversion; τ-ordering dictionary lemmas |
| `LadderTower.lean` | crit(g) = p_q; strip/chart lemmas |
| `Geometry.lean` | self-measuring dimensions; e = τ(4−e)(2−e)² curvature identity |
| `HilbertRank.lean` | deficiency-index core for −iD_q |
| `Minkowski.lean` | rung light cone Q(ω_q) = q(1−q); Einstein addition of c; Cayley–Klein deformation |
| `Hermitian.lean` | scalar Löwner core; matrix degeneracy forces commutation; trilemma core |
| `ParadoxClock.lean` | no real/stochastic √NOT; flip signs; odd-gap lemma; AND = carry |
| `TNorm.lean` | strict ⇔ q>0; rank-constancy functional equation |
| `Pentation.lean` | Φ_q(4) = 2Φ_q(2) degeneracy; Q7.1 reduction |
| `GeneratorChain.lean` | term algebra has no self-referential element; NOT unique fixed-point-free |
| `ClockQM.lean` | GKS dual-algebra character along Abel–Jacobi; Thales identities |
| `Diagonal.lean` | GL Gödel sentence ¬□⊥; no static type for the guarded liar |
| `StatThread.lean` | mixture-theorem lemmas |
| `Rank5Surface.lean` | degeneracy for all ranks/generators; slot obstruction; s=−1 Kneser conjugacy |
| `QuantumRank.lean` | −ln x = ∫₀¹(1 − a_q)dq/q; xp/divergence lemmas |
| `FermatLink.lean` | e.s.e.p. fibre ≅ Fermat cubic; no positive triple |
| `Q71.lean` | up-crossing uniqueness; compact reduction; tail lemma |
| `Q71Surface.lean` | (H3) ⇔ s ≥ −1; slice-free (H1) pieces |
| `Optimization.lean` | ψ_q Legendre/Bregman = q·KL + (1−q)/2·ℓ² |
| `AmbientFamily.lean` | beta-family embedding core; q=1 end is × iff β=0 |
| `RankInfinity.lean` | trichotomy at base 2; min(b+1,a) fixed point; left-zero band |
| `CrossInterpolation.lean` | dual pairing; AHM limit; equal-weight identities; 3-jet lemma |
| `Strip45.lean` | degeneracy at rank 6; rung-6 witness; lattice placement |
| `PiTower.lean` | Schanuel ⇒ π^π transcendental |
| `Transcendence.lean` | HL/Baker-hypothesis rules: A_q algebraic iff (a−1)(b−1)=1; e_q, q*, fixed points |
| `SchanuelRoute.lean` | Schanuel ⇒ q₋, a₊, λ, T_q(a,3) transcendental |
| `GSRoute.lean` | Roy/Baker disjunctions incl. 3-member π tower; consecutive heights; slice core |
