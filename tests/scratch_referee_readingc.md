# Referee scratch — Reading C deliverable (card 035e899b)

## Item 1 — part1 Lemma 3 (equivalence) : CONFIRMED (but essentially tautological)
- G := D∘ζ − D = D(−·) on 𝔻 by (E). So (ii) "G extends to N ⊇ 𝔻∪[1,∞)" is literally
  "D(−·) extends", i.e. (i) with Ω = −N. The equivalence is the reflection z↦−z; no
  analytic content. Both directions check out; the §3 computation
  D̂(w)=G(−w)=D(ζ(−w))−D(−w)=D(ζw)−D(−w)=D(w) is correct (uses ζ even + (E)).
- Gluing at −1: correctly avoided (𝔻 ⊆ Ω already). Remark 3.1's weaker variant
  ("G extends to a connected nbhd W of [1,∞)", set N:=𝔻∪W) is sloppy: if W∩𝔻 is
  disconnected the two definitions need not agree on every component and 𝔻∪W is not
  a legitimate domain for a single-valued glue. Fix: require W∩𝔻 connected (or W
  simply connected), which is harmless. MINOR.
- Realness: the hypothesis "extension real on [1,∞)" in (ii) is REDUNDANT. N∩ℝ ⊇
  (−1,∞) is an interval, H is real on (−1,1), and Im H restricted to an interval is
  real-analytic, so it vanishes on the whole interval. Realness in (i) then also
  follows on (−∞,−1]. Not an error, but the file presents it as an assumption.
- "domain containing 𝔻∪[1,∞)" is the right statement: an open set containing the
  CLOSED ray is exactly "nbhd of −1 + continuation along the open ray" after
  reflection, and 𝔻∪(−∞,−1] is contractible so a simply connected nbhd exists and
  single-valuedness is automatic. Nothing weaker (nbhd of open ray only) would give
  a nbhd of ±1, which is the crux point. OK.

## Item 1b — Lemma 2 : CONFIRMED except one boundary case
- ζ^{-1}(y)=√(2y−1) correct; the file's correction of the task statement is right;
  principal branch holomorphic off (−∞,1/2] ✓.
- Lemma 2(3) "trace = (1,∞) **iff** β ≥ ζ(α)" is FALSE at equality. If β=ζ(α) the
  open intervals I_n=(ζⁿα,ζⁿβ) only abut, and ∪I_n = (1,∞)∖{ζⁿ(β):n∈ℤ} ≠ (1,∞).
  Their own second formulation ("(α,β) contains a closed fundamental interval
  [x,ζ(x)]") is equivalent to the STRICT inequality β > ζ(α) (x>α and ζ(x)<β force
  β>ζ(α)). So the two stated criteria are inequivalent and the "sharp iff" is off by
  the boundary case. Fix: β > ζ(α) everywhere in 2(3). MINOR but the claim is
  labelled "sharp". Lemma 2(4) (closed fundamental interval ⇒ all of (1,∞)) is fine.
- Lemma 2(2) tacitly needs V ⊆ N for H to be defined; U in 2(3) should be replaced by
  U∩N. Harmless.

## Item 2 — L1 Fatou coordinate : CONFIRMED
- 1/f = 1/u+1/2+u/4+…, 2/f = 2/u+1+u/2+…; with α=2/u+c₁ln u+h, order-u balance
  u/2 − c₁u/2 = 0 ⇒ c₁=+1 ✓; constant term is 1=1 automatically; h(0) free ⇔ additive
  normalisation of α ✓ (α is unique up to a constant on a petal).
- Extension to 𝔻 (L1.6): ζⁿ→1 loc. unif. on 𝔻 (Denjoy–Wolff, only fixed point on
  ∂𝔻) and Leau–Fatou (basin = ∪f^{-n}(petal)) give entry into P_δ, uniformly on
  compacts ⇒ α(z):=α(1−ζⁿz)−n holomorphic on 𝔻, independent of n ✓.
- Evenness is immediate and correctly proved: ζⁿ(−z)=ζⁿ(z) for n≥1 ⇒ α(−z)=α(z).
  No appeal to uniqueness of the Fatou coordinate is needed (the file does not
  wrongly rely on one). ✓

## Item 3 — L2/L3 : CONFIRMED
- "D+Π∘α solves (E) iff Π∘α≡0": correct. Direct check: D♯(z)+D♯(−z)=D(ζz)+2Π(α(z))
  while D♯(ζz)=D(ζz)+Π(α+1)=D(ζz)+Π(α) ⇒ Π∘α≡0. Uses evenness of α (P3) ✓.
- T⋆=2^α: holomorphic on 𝔻 (α is), even, real on (−1,1) (α real there), T⋆∘ζ=2T⋆ ✓.
  So P6 (solution set strictly bigger than Thm 2's ℓ^∞ space) is correct.
- L4.4 rigidity: RESULT TRUE, PROOF HAS A GAP. The step "ζ(U∩𝔻) contains a truncated
  sector {|1−w|<δ′, |arg(1−w)|<π/2−η} ⊃ {1−w ∈ P_δ}" is false as written: the petal
  P_δ=D(δ,δ) is tangent to the imaginary axis and is contained in NO sector of
  half-angle <π/2. Correct route (same length): in s=1+z, 𝔻 near −1 is
  {Re(2/s)>1}, which already contains P_δ; and in the coordinate w=2/u the map is
  w↦w+1+O(1/w), so f(P_δ) ⊇ P_{δ′} with 1/δ′=1/δ+2. Then |T|≤2M on P_{δ′} and the
  orbit argument closes. α(x)→+∞ as x→−1⁺ ✓; Q bounded on ℝ ✓ (Q is holomorphic on
  ℂ^* in q=e^{2πiα}, |q|=1 compact). L4.5 fine.

## Item 4 — L4 representation : CONFIRMED, with a correction to the numerics file
- D=½D∘ζ+O is (E) rearranged ✓. Tail: 2^{-N}D(ζ^N z)→0 needs only D(ζ^N z)=O(N),
  which L4.2 gets from |G(y)−g₀|≤C|1−y| near y=1, i.e. from analyticity at −1 ALONE
  (not from the ray half of RC, and not from boundedness of D near 1). Correct.
- The apparent paradox is resolved correctly: D₁=2/(1−z) is unbounded at 1 but
  D₁(ζ^N z)≈N, so 2^{-N}D₁(ζ^N z)→0 geometrically; ∑2^{-n}O₁(ζ^n z) converges
  locally uniformly on 𝔻 (terms are O(2^{-n}n)) but NOT uniformly on 𝔻̄.
- reading_c_numerics.md §0 says (CF) "converges geometrically on the closed disc"
  for *every* bounded solution: that is true only when P is bounded on 𝔻̄ (e.g. the
  polynomial odd data used, P=z, z³). For bounded-coefficient P with P unbounded at
  ±1 (e.g. P=artanh z, giving D₂) convergence is locally uniform on 𝔻 only. MINOR
  overstatement; harmless for the tests actually run.

## Item 5 / 5b — L5.2 crux : **FLAWED as stated** (and internally inconsistent)
- The formula itself is right on the span (checked): O₁=2z/((1−z)(1+z)) = −1/s+anal.,
  g₀=1,g₁=½; O₂=artanh z = ½ln s − ½ln(2−s), g₀=0,g₁=½ ⇒ +½ln s ✓. The chain
  α(z)=α(−z)=2/s+ln s+O(1), α(ζz)=α(z)+1, ½D∘ζ = ½[g₀α+2g₁lnα]+O(1)
  = g₀/s+(g₀/2−g₁)ln s+O(1) is algebraically correct.
- **But "+ analytic at s=0" is exactly gap (C1).** From (L5.2), D(−z)=D(z)−2O(z), so
  near w=+1, u=1−w: D(w)=2g₀/u+(g₀−2g₁)ln u+analytic, i.e. R:=D−g₀D₁−(2g₁−g₀)D₂
  extends holomorphically ACROSS the parabolic point. That is (C1), which L5.6 lists
  as an open gap. So L5.2 cannot be "PROVED" by an asymptotic argument; the file
  proves (C1) in L5.2 and then declares it open in L5.6.
- The hidden step is the coordinator's: L3.2/L3.3 only give D̃ = D̃_p + Π on the
  petal with Π 1-periodic on α(P) ⊃ half-plane. Π is bounded on the real α-axis but
  can be as large as e^{2π|Im α|} off it, i.e. e^{±4πi/s} near s=0; and "analytic at
  s=0" is a germ statement requiring control in a FULL complex neighbourhood of s=0
  inside 𝔻. Nothing in L3.3 supplies it.
- **Repair I can supply (gives the bounded version, hence L5.4/L5.5).** Backward
  iteration, using only: R analytic at −1 with R(−1)=R′(−1)=0 (elementary from
  λ₁=D(−1), λ₂=2D′(−1)−D(−1); no need of L5.2), so |R(−1+s)|≤C|s|² for |s|≤r.
  For w in a tangent-disc region {Re(2/(1−w))>c}⊂𝔻 put w_k=ζ^{−k}(w) (branch
  √(2w−1), stays near +1), u_k=1−w_k, 2/u_k = 2/u − k + O(log). Then (E) gives
  R(w)=R(w_N)+Σ_{k=1}^{N}R(−w_k), stop at the first N with |u_N|∈[r/2,r]. Every
  −w_k=−1+u_k lies in B(−1,r), so Σ|R(−w_k)| ≤ CΣ_k 4/|2/u−k|² ≤ C′ uniformly, and
  w_N lies in a fixed compact subset of 𝔻. Hence **R is bounded on the petal**, with
  no circularity. Consequently O_R = R − ½R∘ζ is bounded (not: analytic) on 𝔻 near
  ±1, which is what L5.4 actually needs.
- **The file's own proof of L5.4 is circular**: it needs |O_R|≤M near z=1, and
  O_R=½(R(z)−R(−z)) is bounded near +1 iff R is — the conclusion. It escapes only
  via L5.3's "O_R analytic at ±1", i.e. via L5.2, i.e. via (C1).
- L5.3: "R solves (E), satisfies RC, R(−1)=R′(−1)=0" ✓ elementary (I checked
  D₁(−1)=1, D₂(−1)=0, D₁′(−1)=D₂′(−1)=½). "O_R analytic at z=±1" ✗ (=(C1)).
  The equivalence "Reading C ⟺ every such R ≡ 0" is genuine in both directions
  (⟸ by definition; ⟹ because R∈span with R(−1)=R′(−1)=0 forces R=0) ✓.
- L5.5 ✓ correct and independent of L5.2 except for the boundedness input (supplied
  by my repair): ζ-invariance, absolute convergence O(n^{-2}) uniformly on P_δ, and
  bounded 1-periodic on a right half-plane ⇒ constant via q=e^{2πiα} on ℂ^*. The
  identification c = 2O_R(1) presupposes the boundary limit exists (from R=O_R+½R∘ζ
  at z→1); state it as c = lim_{u→0+}R(1−u).

## Item 6 — (C1)/(C2)
- (C2) is precisely stated and attackable. (C1) is not a statement but three
  informal statements glued by unproved "equivalently"s: "R extends across z=1",
  "the unique formal solution converges", "the horn maps act trivially on R". The
  triangularity/uniqueness of the formal solution ✓ (𝒟↦𝒟∘f−𝒟 is a bijection
  uℂ[[u]]→u²ℂ[[u]]) but its identification with R's asymptotic expansion is not
  proved, and "horn maps act trivially" is undefined here.
- "(C1)+(C2) ⇒ span" ✓. The converse ("no loss") is NOT established: Reading C gives
  the ray hypothesis, whereas (C2) quantifies over solutions merely analytic at ±1,
  a class not known to satisfy RC (the equation gives no propagation onto (−∞,−1)).
  So (C1)+(C2) is a sufficient, possibly strictly stronger, pair. Reword.
- Note the second half of RC (the ray) is used nowhere in L1–L5 except in the
  restatement L5.1 and as motivation for (C1).

## Item 7 — numerics : CONFIRMED (independently reproduced)
- Reran `tests/test_reading_c_numerics.py --full`: **24/24 pass**; every table in
  reading_c_numerics.md matches the log.
- My independent implementation (numpy, w=z² polynomial iteration A_{j+1}=(1+A_j²)/2,
  J=220, degrees to n=3200; tests/scratch_referee_readingc.py):
  * D = P + Σ_{j≥1}2^{-j}P(ζ^j) with P=z reproduces c₀=0.5892836537,
    c₂=0.3429835769, c₄=0.0542483836, c₆=0.0085406970, c₈=0.0032694622 — i.e. it IS
    the y=e₁ solution of Thm 2 (odd part exactly z); Σ_{even}c_n = 1, D(1)=2 ✓.
  * fits ln c_n = A+B√n+C ln n reproduce their table exactly (−2.353761/−1.1228 on
    [200,1400]; −2.354276/−1.1151 on [600,2000]; −2.354388/−1.1130 on [1000,2000]).
    Adding a 1/√n term: B = −2.354819 vs −2√(2ln2) = −2.3548200 ✓ (1e-6). So the
    −2√(2ln2) claim is solid. The power is then C = −1.0967 (stable, 4- and
    5-parameter fits, B fixed or free), not −1.11; quote −1.10±0.02. Note the
    branching-saddle heuristic actually predicts prefactor n^{-3/4} (Laplace:
    (4/j*²)·√(2π/φ″) ∝ n^{-1}·n^{1/4}), so the heuristic supports only the
    exponential factor; the file is right not to claim more, but "c_n ≍ n^{-1.11}e^…"
    in the summary should be flagged as a fitted, not derived, exponent.
  * λ = c_n(e1)/c_n(e3) = 0.0929556569064387(7), constant over n=1000..2000 to
    3.6e-16 in float64 ✓ (their 2.1e-34 at 80 dps is consistent).
  * radius at z₀=−1+δ, my own K=100 jets at 50 dps + their estimator:
    δ=0.2→0.1999052 (R/δ=0.9995), 0.1→0.0997473 (0.9975), 0.05→0.0496261 (0.9925),
    0.02→0.0195801 (0.9790) — reproduces their table and its finite-K drift ✓.
    Independent of numerics, R(δ)=δ is FORCED once Prop 2.5 gives −1 singular
    (radius ≥ 1−|z₀| = δ, ≤ dist to the singularity −1 = δ); the table is therefore
    a calibration of the estimator, not new evidence. Worth saying so.
  * Fatou series: symbolically solving α∘f=α+1 gives c₁=+1 and
    α = 2/u+ln u+u/4+u²/12+13u³/288+113u⁴/3840+… — the file's series is exact ✓;
    α∘ζ−α−1 ≈ 4e-23 with 7 terms/40 dps, α(−z)=α(z) exactly ✓.
  * g_k = Σ_n C(n,k)c_n: g₂=1.000000, g₈^{1/8}=1.9800, g₁₄^{1/14}=3.3985,
    g₃₈^{1/38}=9.4524, slope 0.2535 vs 1/(2e ln2)=0.2654 ✓ ⇒ radius 0 at z=1,
    consistent with Prop 2.5 (Pringsheim ⇒ +1 singular) and Cor 2.2 (C^∞).
    g_k/k! = 5e-1, 5.9e-3, …, 2.5e-9 (k=44) ⇒ g_k ≈ k!·(0.72)^k: **Gevrey-1**, not
    Gevrey-½. The md's §4 text says "Gevrey-½"; reading_c.md L5.6 says "Gevrey-1"
    (correct). Inconsistent — fix the numerics file.
  * The md's g_k list "1.00,1.98,2.92,…,9.45 at k=2,8,14,…,38" mis-transcribes: the
    script's k=14 entry is 3.40 (mine 3.3985); 2.92 is the k=12 entry.

## Item 8 — overclaims / consistency
- "PROVED" labels on L5.2 and the analyticity half of L5.3, and rows P10/P11 of the
  scorecard, are not earned (item 5). P11's *statement* is true (my repair); P10's
  is (C1). The "Honest final statement" inherits this: "its behaviour at the
  parabolic point is g₀α+2g₁lnα+O(1)" is exactly the repairable part; "reduces with
  no loss to (C1)+(C2)" is not established (item 6).
- part1 Lemma 2(3) "iff β ≥ ζ(α)" should be strict (item 1b).
- L5.6(i): the iteration r_{n+1}=(r_n²−1)/2 needs r₀ > 1+√2 = 2.414, not r₀ > 2
  (at r₀=2 it decreases: 1.5). The rest of P13 is correct.
- Notation: α = Fatou coordinate (reading_c, numerics) collides with α = logistic
  variable in characterization.md Prop 1(2) and with the interval endpoint α in
  part1 Lemma 2(3). "c₁" means the ln-coefficient of the Fatou coordinate
  (reading_c L1.4), the Taylor coefficient of D (characterization, numerics code),
  and a Fourier coefficient (numerics §3). Worth one harmonising sentence.
- Cross-file: part1 defines G := D∘ζ − D; reading_c L3.1 the same ✓; numerics §0 the
  same ✓. Normalisation h(0)=0 for α is stated in reading_c and used implicitly by
  the numerics series ✓ consistent.
