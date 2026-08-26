# Referee round 2 — reading_c.md (revised L4.4, L5.3–L5.6, L6)

## Item 1 — L4.4 (rigidity) : CONFIRMED with one repairable constant

Verified symbolically + numerically (tests/scratch_referee_readingc2.py):

* s = 1+z:  |z|<1 ⟺ |s-1|<1 ⟺ |s|² < 2Re s ⟺ Re(1/s) > ½ ⟺ **Re(2/s) > 1** ✓
  (the file's line is correct, and it is used correctly).
* P_δ = {|s-δ|<δ} = {Re(1/s) > 1/(2δ)} = {Re(2/s) > 1/δ} ✓.
* P_{δ0} ⊂ {|s|<r0} needs δ0 < r0/2 ✓; P_{δ0} ⊂ 𝔻 needs 1/δ0 ≥ 1, i.e. δ0 ≤ 1 ✓.
* 1-ζ(-1+s) = s - s²/2 = f(s) ✓ (exact).
* In ω = 2/u the germ is **exactly** F(ω) = ω²/(ω-1) = ω + 1 + 1/(ω-1)
  (the file's "ω+1+O(1/ω)" is right; the exact form is cleaner and is what the
  L5.3 estimates really need).
* **f(P_{δ0}) ⊇ P_{δ1}, 1/δ1 = 1/δ0 + 2 is TRUE iff 1/δ0 ≥ 2, i.e. δ0 ≤ ½.**
  Proof: with a = 1/δ0, Re F(ω) = Re ω + 1 + Re 1/(ω-1) and on the line Re ω = a
  the last term ranges over (0, 1/(a-1)]; the image line stays left of Re = a+2
  iff 1/(a-1) ≤ 1 iff a ≥ 2. Then Φ(ω) = ω'-1-1/(ω-1) maps {Re ≥ a} into itself
  and is a contraction (|Φ'| ≤ (a-1)^{-2} ≤ 1), giving the preimage.
  **It is FALSE for a < 2**: on ℝ, F has a minimum F(2)=4, so for a=1.5 the real
  points of (a+2, 4) = (3.5,4) have NO preimage with Re ω > 1.5. Numerics
  confirm (Newton/fixed point fails exactly there).
  The file allows δ0 < min(r0/2, **1**), which admits δ0 ∈ (½,1) where the claimed
  inclusion is false. FIX: `min(r0/2, 1/2)` (free — δ0 may always be shrunk).
  So the O(1/ω) term does *not* spoil the inclusion, and +2 is the sharp safe
  constant, but only once δ0 ≤ ½.
* Rest of L4.4 ✓: |T| ≤ 2M on ζ(U∩𝔻) ⊇ f(P_{δ0}) ⊇ P_{δ1}; P_{δ1} forward
  invariant (Re F > Re ω); Leau–Fatou entry; |T(z)| = 2^{-n}|T(ζⁿz)| ≤ 2^{1-n}M → 0
  ⇒ T ≡ 0. **Conclusion follows.** The round-1 "truncated sector" flaw is gone.
* L4.5 unchanged and correct.

## Item 2 — L5.3 (backward iteration) : FLAWED in the constants/dictionary, statement SURVIVES

**(a) Factor-of-2 error in the ω-dictionary — 3 places.** With ω = 2/u, u = 1-w:
1-|w|² = 2Re u - |u|² = **4(Re ω - 1)/|ω|²**  (verified numerically to 8 digits).
Hence
  * 𝔻 near z=1 is **{Re ω > 1}**, not {Re ω > ½};
  * D(½,½) is **{Re ω > 2}**, not {Re ω > 1}  (checked: ω=2.0001 ⇒ |z-½|=0.49995,
    ω=1.9999 ⇒ 0.50005);
  * the file's "1-|w|² = (2Re ω - 1)/|ω|²" and the distance bound
    "≥ (2θ-1)/(θ²+M²)" are both wrong.
  Correct: on K_{θ,M}, 1-|w|² ≥ 4(θ-2)/(θ²+M²), so
  **dist(K_{θ,M}, ∂𝔻) ≥ 2(θ-2)/(θ²+M²) > 0 only if θ > 2.**
  With the file's θ ≥ max(2,6/r), θ = 2 gives K containing Re ω = 1 = ∂𝔻:
  **K_{θ,M} is then NOT compact in 𝔻.** FIX: θ ≥ max(3, 6/r) (everything else
  goes through: the branch condition "w_{k-1} ∈ D(½,½)" is Re ω_{k-1} > 2, and
  Re ω_{k-1} > θ ≥ 3 gives it with room).

**(b) "Re ω drops by exactly 1 per backward step" is FALSE.** Exactly:
ω_k = ω_{k-1} - 1 - 1/(ω_k - 1), so Re ω_k = Re ω_{k-1} - 1 - Re 1/(ω_k-1)
< Re ω_{k-1} - 1. Numerically the drop is 1.005 → 1.18 along a run from Re=200
to Re≈6.5 (never 1). The parenthetical numerical claim in L5.3 is only "1 to 3-4
digits" at ω ≈ 2000. Harmless for the proof but must be reworded.
The proof then needs a *lower* bound on Re ω_k, and the file's "up to the O(log),
absorbed by enlarging θ" is not legitimate (the log deficit grows with Re ω_0,
which is unbounded on Ω_{θ,M}). CLEAN FIX, no log needed: the Re ω_k strictly
decrease with gaps ≥ 1 and stop in [θ-1,θ], hence Re ω_{N-j} ≥ θ-1+j, so
Σ_{k≤N} (Re ω_k)^{-2} ≤ Σ_{j≥0}(θ-1+j)^{-2} ≤ (θ-1)^{-2} + (θ-1)^{-1}.

**(c) Arithmetic slip in the stated constant.** |R(-w_k)| ≤ C_R|u_k|² ≤
4C_R(Re ω_k)^{-2}; the file correctly writes the 4 and then drops it, quoting
C_R(4/θ²+4/θ) for the sum. With (b): Σ ≤ 4C_R[(θ-1)^{-2}+(θ-1)^{-1}]
≤ C_R(16/θ² + 8/θ) for θ ≥ 3. Uniform in M ✓ — the *qualitative* claim is intact.

**(d) The Im-drift justification is wrong; the conclusion is right (better).**
File: "the imaginary part moves by O(|ω|^{-1}) per step and Σ|ω_k|^{-1}=O(log) —
enlarge M to 2M once and for all." Σ|ω_k|^{-1} ≈ log(Re ω_0/θ) is **unbounded**
on Ω_{θ,M}, so as written the exit set is not confined to K_{θ,2M}.
But the true relation is *multiplicative*: Im ω_{k-1} = Im ω_k (1 - |ω_k-1|^{-2}),
so |Im ω_N| = |Im ω_0| ∏_{k≤N}(1-|ω_k-1|^{-2})^{-1} ≤ M exp(2Σ(Re ω_k-1)^{-2}),
and that sum is bounded by (b) uniformly in Re ω_0 and M. Numerics: starting at
Re ω_0 = 200 down to Re ≈ 6.5, |Im| grows by a factor 1.19 (Im_0=1), 1.097
(Im_0=10), 1.010 (Im_0=100), 1.0002 (Im_0=1000) — bounded, → 1 for large M.
So **"enlarge M to 2M" is correct for a reason the file does not give**; supply it.

**Net:** after (a)-(d) the *statement* of L5.3 (and hence P11) is true; the proof
as printed has a false dictionary, a non-compact K at θ=2, a false "exactly 1",
an illegitimate O(log) absorption, and a constant off by ~4. All repairable
without changing the architecture.

## Item 2b — is (C0) genuine? : **CONFIRMED, (C0) IS REAL** (cannot be closed cheaply)

Where the exit points go. K_{θ,M} = {Re ω ∈ [θ-1,θ], |Im ω| ≤ M} in z-coordinates
(numerics, θ=3.5): |z-1| = 2/|ω| ≈ 2/M and 1-|z| ≈ 2(θ-1)/M².
  M=10 : |z-1|=0.189, 1-|z|=4.6e-2
  M=1e3: |z-1|=2.0e-3, 1-|z|=5.0e-6
  M=1e4: |z-1|=2.0e-4, 1-|z|=5.0e-8
So as M→∞ the exit points **converge to the parabolic point z=1 itself**, tangentially,
at distance ≍ M^{-2} from ∂𝔻 (the file's own description in the (C0) bullet is right).
R = D - λ₁D₁ - λ₂D₂ is holomorphic on 𝔻 **only**, and its germ at z=1 is exactly the
unknown (that is (C1)); there is no a priori bound there. So max_{K_{θ,M}}|R| is
genuinely uncontrolled in M.

Can a different exit criterion help? **No.** Backward iteration forces
|Im ω_k| to be non-decreasing (Im ω_{k-1} = Im ω_k(1-|ω_k-1|^{-2})) with total
multiplicative drift bounded by exp(2Σ(Re ω_k-1)^{-2}) = 1+O(1/θ); and Re ω must
fall by >1 per step, with the branch dying once Re ω ≤ 2. Hence *every* backward
orbit starting at Fatou height ≈ M exits through {1 < Re ω ≲ 3, |Im ω| ≈ M},
i.e. arbitrarily close to z=1 for large M. There is no exit into a fixed compact.
Equivalently (and this is worth saying in the file): with L as in L5.5,
L(z) = lim_N R(ζ^N z), and boundedness of R on the petal ⟺ boundedness of L
⟺ Λ bounded on ℂ*. The forward orbit of a height-M point stays at height ≈ M
forever, so it never enters a compact where R is controlled.

**One cheapening is available and should be stated:** Liouville does not need
(C0) in full. If |L| ≤ C e^{2πε|Im α|} on the petal for some ε<1, then
|Λ(q)| ≤ C(|q|^{ε}+|q|^{-ε}) and the Laurent coefficients a_n (|n|≥1) vanish by
letting r→∞ / r→0 in |a_n| ≤ C r^{ε∓n}; so Λ is constant. I.e. (C0) may be
replaced by **(C0′) R = o(e^{2π|Im α|}) on the petal.** Still not a priori
available (the enemy is exactly Λ(q)=exp(q)-type behaviour), but strictly weaker.

## Item 3 — L5.4 (bounded form) and the Retraction box : CONFIRMED

* O_R = odd(R) = R - ½R∘ζ ✓ (from R∘ζ = R + R∘(-id)).
* At z = -1+s: O_R(z) needs R at z (bounded: |R| ≤ C_R|s|² near -1) and R at ζz,
  whose ω-coordinate at +1 is 2/f(s) = 2/s + 1 + O(s). So "s→0 in 𝔻 with
  |Im(2/s)| bounded" is exactly Ω_{θ,M} up to the shift, and L5.3 applies ✓.
  (Also |Im α| ≍ |Im ω| + O(1) since |arg ω| < π/2 — so "bounded-Im α" and
  "bounded Im(2/s)" agree ✓.)
* O₁ = 2z/((1-z)(1+z)) = -1/s + O(1) ✓; O₂ = artanh z = ½ln s - ½ln(2-s) ✓.
  λ₁O₁+λ₂O₂ = -g₀/s + (g₁-g₀/2)ln s + O(1) ✓ = the boxed formula ✓.
  Span checks reproduce (g₀,g₁) = (1,½) and (0,½) ✓ (D₁'(-1)=D₂'(-1)=½).
* **So the bounded form of L5.4 is now genuinely proved from L5.3** (modulo the
  Item-2 repairs) and is no longer circular: the round-1 objection (deducing
  boundedness of R near +1 from boundedness of O_R near +1) is resolved, because
  L5.3 gets R directly by backward iteration from the second-order vanishing at -1.
* Retraction box: **accurate.** D(-z) = D(z) - 2O(z) ✓; the analytic version of
  (L5.4) is literally "R = D - λ₁D₁ - λ₂D₂ extends holomorphically across z=1",
  since 2g₀/s = g₀D₁(1-s) and -(2g₁-g₀)ln s = λ₂D₂(1-s) + const ✓ — i.e. exactly
  (C1) ✓. The Π-size claim e^{2π|Im α|} ~ e^{±4πi/s} ✓ (α ≈ 2/s at the reflected
  point). The retraction correctly names L3.3 as the invalid source. PARTIAL label ✓.

## Item 4 — L5.5 "PROVED modulo (C0)" : CONFIRMED (labelling is right)

* Σ|R(-ζⁿz)| = O(Σ n^{-2}) loc. unif. ✓ (L5.2 + L1.5); L∘ζ = L ✓ (uses
  R∘ζ = R + R(-·)); L = Λ∘α on the petal, Λ 1-periodic ✓.
* {Re α > R₀} is invariant under α↦α+1 and q = e^{2πiα} identifies its quotient
  with **all of ℂ***, so Λ is holomorphic on ℂ* with possible essential
  singularities at 0,∞ ✓. Liouville therefore needs a bound over the whole
  q-plane, i.e. over a **full half-plane in α**; boundedness on a strip
  |Im α| ≤ M gives boundedness on an annulus e^{-2πM}≤|q|≤e^{2πM}, which is
  automatic for every holomorphic function on ℂ* and yields nothing ✓.
  The file says exactly this ✓. **"PROVED modulo (C0)" is the correct label.**
* No cheap alternative: realness only makes the Laurent coefficients real;
  1-periodicity is already used. The only genuine weakening is (C0′) above.

## Item 5 — L5.6 / L6 tables

* **P10 CONFIRMED.** L5.2 is now purely elementary (D₁(-1)=1, D₂(-1)=0,
  D₁'(-1)=D₂'(-1)=½ ⇒ R(-1)=R'(-1)=0) and no longer asserts "O_R analytic at ±1"
  (the round-1 (C1)-in-disguise). The equivalence "Reading C ⟺ every such R ≡ 0"
  is a genuine restatement ✓ — but note that here "Reading C" means the *conclusion*
  (D ∈ span), while line 9 of the file defines "Reading C" as the *hypothesis*.
  That double use should be disambiguated once (e.g. (RC) vs (RC-conclusion)).
* **P11 CONFIRMED as a statement**, with the Item-2 defects inherited verbatim
  (the constant C_R(4/θ²+4/θ) should be C_R(16/θ²+8/θ); θ ≥ 2 must become θ ≥ 3
  for K compact in 𝔻). The "on bounded-Im α sub-petals" qualifier and the
  explicit "the analytic-germ version is not proved (it is (C1))" are accurate.
* **P12 ROW IS WRONG.** Last sentence: "Unconditionally it is constant on each
  strip |Im α| ≤ M only." Unconditionally L is only **bounded** on each strip;
  bounded ⇏ constant there (a 1-periodic Λ is bounded on every annulus without
  being constant). This directly contradicts L5.5's own correct sentence
  ("Λ bounded on an annulus around |q|=1 yields nothing"). MUST FIX.
* **P13 CONFIRMED.** (ρ²-1)/2 > ρ ⟺ ρ²-2ρ-1>0 ⟺ ρ > 1+√2 = 2.41421 ✓, and at
  ρ=2 the iteration gives 1.5 < 2 ✓. The rest of (C2)(i) checks: |E| ≤ M(ρ) on
  |z|=ρ, ζ({|z|=ρ}) = {|w-½|=ρ²/2} ⊇ closed disc |w| ≤ (ρ²-1)/2 by the maximum
  principle ⇒ M((ρ²-1)/2) ≤ 2M(ρ); log ρ_n ≍ 2ⁿ ⇒ M(ρ)=O(log ρ) ⇒ R const ⇒ R≡0 ✓.
  The closing remark that M((1+ρ²)/2) ≤ 2M(ρ) permits exp(c/(1-ρ)) is also right
  (1-ρ_n ≈ 2/n parabolically, so ~2/(1-ρ) doublings) and correctly matches the
  2^α scale ✓.
* **"(C1)+(C2) is a sufficient pair, not known to be necessary" — CORRECT**, but
  the reason can be sharpened: (C1) *is* necessary (if every Reading-C solution
  is in the span then R ≡ 0, which is trivially holomorphic across z=1). It is
  (C2) alone that is not known to be necessary, precisely because it quantifies
  over the larger class "analytic at ±1, no ray hypothesis". Reword the paragraph
  to attribute the non-necessity to (C2).
* **"Where the ray hypothesis is used" — CONFIRMED, matches the proofs.**
  Audited L1–L5: L4.2 uses |G(y)-g₀| ≤ C|1-y| near y=1 (analyticity at -1 only);
  L4.4 uses only *boundedness* near -1 (even weaker — worth saying); L5.2 uses
  D(-1),D'(-1); L5.3/L5.5 use only |R(-1+s)| ≤ C_R|s|² on B(-1,r). Nothing uses
  continuation along (-∞,-1] outside L5.1. ✓
* L5.6 (C0) bullet: "the shallow part of the petal, {Re(2/u) ≍ 1, |Im(2/u)|→∞}"
  — with the corrected dictionary Re ω ≍ 1 *is* ∂𝔻; it should read Re(2/u) ≍ θ
  (i.e. bounded). The "distance ≍ M^{-2} from ∂𝔻" is right ✓ (numerics above).
* Numeric parenthetical in L5.3 re-verified independently: backward telescoping
  residual for D₁,D₂ at w=0.999 and w=0.99+0.005i, N=12, is 2e-35 / 5e-37 ✓
  (matches "<10^{-35}"). But the same parenthetical's "Re ω drops by **exactly**
  1 per backward step" is false: the measured drops are 1.000500…, 1.005037…
  (= 1 + Re 1/(ω-1)). Reword to "by 1 + O(1/Re ω)".

## Item 6 — cross-file notation notes : ONE CONTRADICTION + 2 nits

* reading_c.md L11 (α = Fatou coordinate; clashes with characterization.md
  Prop 1(2) logistic α and part1 Lemma 2(3) interval endpoint α; c₁ vs Taylor c_n
  vs Fourier coefficients) and part1 §0 note and numerics §3 note agree on the
  substance (D, G := D∘ζ-D, ζ, D₁, D₂, (E), (RC), h(0)=0).
* **Contradiction:** part1's note says "**no Fatou coordinate is used here**",
  while numerics §3 says "This α is the Fatou coordinate of reading_c.md L1.4
  **and reading_c_part1.md**". Confirmed: part1 has no Fatou coordinate (grep:
  its α,β are interval endpoints, parabolic coordinate η). Delete "and
  reading_c_part1.md" from the numerics note.
* Nit: reading_c.md's note calls the numerics Fourier coefficients "c_k in §3";
  the numerics file actually writes them **ĉ_h** (ĉ₁). Align the names.
* Nit: reading_c.md writes the Möbius variable as **x** = 2/(1-z) (lines 7, L5.1)
  where part1 §0 writes **a**. No note mentions this; add one clause.
* Internal nit (not cross-file): reading_c.md uses **R** for a right half-plane
  bound in L1.4 ("{Re α > R}") and for the remainder function from L5.2 on
  (with C_R, R₀). Rename the L1.4 constant.
