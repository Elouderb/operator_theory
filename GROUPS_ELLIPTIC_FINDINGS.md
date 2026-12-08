# Groups, elliptic curves and dequantization: findings (2026-12-07 → 12-08)

Summary of exploratory work by Claude and its subagents. The full write-ups, scripts and numerics are in
`D:\claudes_corner\notes\operator_theory_groups.md` and `D:\claudes_corner\notes\opgroups\*.md`
(with the scripts in `D:\claudes_corner\experiments\opgroups\`).

Labels:
- **PROVED**: full proof in the linked note, or a Lean theorem.
- **NUM**: checked numerically (30–100 digits where stated).
- **CONJ**: conjecture.

These are research notes, not refereed results. The novelty assessment rests on a shallow literature pass (`prior_art.md`).

## Lean files (`lean/Hyperops/Groups/`)

The files are not imported by `Hyperops.lean`. Check each one with `lake env lean Hyperops/Groups/<File>.lean`.
All compile with 0 `sorry`, and `#print axioms` gives only `propext, Classical.choice, Quot.sound`.

| File | Content |
|---|---|
| `Transport.lean` | Any law conjugate to addition, Φ⁻¹(Φa+Φb), is associative and commutative. So transport can never produce a non-abelian law (`transport_assoc`, `not_forall_eq_transport`, `perm_fin3_not_transport`). |
| `QuandlePath.lean` | x ▷_t y = y^{−t} x y^t is a quandle for every t. It is a Mathlib `Quandle` instance (`PhiConj.quandle`), with morphism lemmas. |
| `HomGmGa.lean` | There is no polynomial logarithm or exponential between G_m and G_a (`poly_log_eq_zero`, `poly_exp_trivial`). |
| `DeqBoxplus.lean` | The dequantized endpoint u ⊞ v (max if max>0, else u+v) is a commutative monoid (`boxplus_assoc`, `smul_boxplus`, `zero_boxplus`). |
| `BoxplusSpectral.lean` | The leaky-ReLU scalar action w⋆u = u⁺ + w·u⁻ makes (ℝ, ⊞) a semimodule over (ℝ≥0, +, ·). Lemmas: `star_mul`, `star_boxplus`, `star_add`, `star_mono`. |
| `EllipticStrip2.lean` | Corner order count, cube-root-factor lemmas (6∤n; value −1 at n=6q), bracket inequality, real-ratio lemma for the strip-2 rigidity proof. |
| `EllipticChar.lean` | The Vieta identities on a horizontal-chord fibre: x+y+z=0 and x²+y²+z²=g₂/2. These give the trace kernel used by the elliptic F1 analysis. |

## 1. Construction A in group terms (`operator_theory_groups.md`, `algebraic_track.md`)

- **The ladder as endomorphism actions.** Each rung acts by endomorphisms of the group on the rung below. x^y is not a group law, which is a structural reason for the rank-3 break. In a non-abelian group, rung 3 is the conjugation quandle.
- **Non-algebraicity (PROVED).** A_q is not an algebraic group law for any q ∈ (0,1), and every translation a ↦ A_q(a,b) is transcendental (by a residue lemma).
- **Geometric origin.** Φ_q is the integral of a blend of the invariant differentials dx and dx/x of G_a × G_m. Only the subgroup directions, q = 0 and q = 1, are algebraic.
- **Slogan.** Construction-A-type interpolation moves coordinates, not structure: type changes only at degenerate endpoints, or along a genuine moduli family. This holds for the bracket contraction, the quandle path, SPD matrices (log-Euclidean at q=1, not Loewner-monotone) and t-norms.

## 2. The elliptic pencil (`elliptic_track.md`, `elliptic_characterization.md`, `elliptic_rung3_cm.md`)

The pencil is Φ_s(u) = (1−s)u − sζ(u) on the real identity branch of a real Weierstrass curve. It blends du with the second-kind differential, i.e. a line in the universal vector extension E♮.

- **Bijection (PROVED).** Φ_s is a bijection onto ℝ iff α = (1−s)/s > −e_min.
- **Your machinery transfers.** The pencil theorem and the rank-velocity formula hold verbatim: the stationary set is the agreement set of any two members, and it is independent of s.
- **Strip 1 (PROVED).** L₁^ell = {℘′(a) = ℘′(b)}, the pairs with a horizontal chord, together with diagonal points where ℘″ = 0. The off-diagonal part is nonempty iff Δ<0, g₂>0, g₃<0. The diagonal point already exists at g₂ = 0, g₃ < 0.
- **Strip 2 (PROVED/NUM).** M_s(a,t) = Φ_s⁻¹(tΦ_s(a)). Its stationary set is {ζ(ta) = tζ(a)}, independent of s. On the rhombic family it is nontrivial exactly for T < 0.70946, so the L₂ chamber strictly contains the L₁ chamber.
- **The elliptic 2+2 = 2·2 = 2² (PROVED).** By ζ(2a) − 2ζ(a) = ℘″(a)/(2℘′(a)), the points ℘″(a) = 0 form both the diagonal of L₁ and the t=2 slice of L₂. There A_s(a,a) = M_s(a,2) = 2a for every s.
  - A real meeting point exists iff g₃ < 0 and j ≤ 0.
  - At j = 0 it is the real 3-torsion point.
  - The loci depend on the twist (sign of g₃), not just on j.
- **Characterization (the analogue of Thm 4 / Cor 4.2).**
  - **F1 alone is not rigid (PROVED).** Φ = ℘′[℘·q₁(℘′²) + (℘² − g₂/6)·q₂(℘′²)] satisfies F1 for arbitrary analytic q₁, q₂, by the Vieta/trace identities. Monotone bijective off-pencil generators exist.
  - **F1+F2, numerics (NUM).** The null space is span{u, ζ} in every basis tested.
  - **F1+F2, proof (PROVED in the class ℝ[℘,℘′] ⊕ ℝu ⊕ ℝζ, conditional on one irreducibility lemma for {k(u) = k(v)}, k = ζ/u).** In that class F2 alone suffices. The general analytic case is **open**.
  - **The wall.** Exact rigidity switches on discontinuously at the g₂ = 0 wall. Numerically it softens near the wall, with clean power laws.
  - **Nodal limit.** It does not recover Thm 4. The loci stay compact, and Thm 4's engines (asymptotics at ∞, Laurent at x=1) have no counterpart. Elliptic rigidity has to come from strip 2.
- **CM / rung 3.** "Rung 3 = End(E)" is a relabelling at s = 0.
  - What does survive is the exponent ring for which M_s(·,t) descends to the torus: O at s=0, only ℤ for s>0, and conjugate-O on the second eigenline (PROVED).
  - CM makes s = 0 and α = G₂* canonical O-eigenlines.
  - L₁ is unit-symmetric, and there are no extra stationary loci.

## 3. Lambert W as an elliptic limit (`identity_degeneration.md`, `moduli_family.md`)

- **The nodal law.** In the split-nodal limit, with the base point slid into the node, the exact law is Φ = ln x + αx/(1−εx), where ε = e^{−λ} and α = 2λe^{−λ} (PROVED).
- **Identity limit (NUM to 60 digits; first correction PROVED).** The elliptic identity converges to **e^{−W(α)}**. Along this slice α ≤ 2/e, so q ≥ 0.576.
- **The family.** J_{τ,p} = Pic⁰(E_τ, O+P) is an extension of E by G_m. Its line-pullbacks are Φ = (1−s)u + (s/p)·ln[σ(u−p)/σ(u)] + c.
  - p → 0 gives E♮ and Φ_s.
  - The split-nodal corner gives G_a × G_m and Construction A exactly.
- **q at the corner (PROVED).** q is the base-point position, not a pencil parameter: (P¹, [0]+2[∞], ω) has no moduli. In corner form Φ = ln x′ + α′(x′−1), with α′ = W(α).
- **Reaching every α.** A free base point does it, or P at a fine-tuned position. Natural slices are capped at 2/e.
- **An elliptic deformation of W (first order NUM).** On the full curve the law gains a third term, ln x + αx − β/x with β ≈ 2λe^{λ}Q. Higher orders are open.

## 4. Linear algebra over the ladder (`dequantization_track.md`, `boxplus_spectral.md`)

- **Interior.** Inside the family, matrix maps are transported linear algebra: same spectrum as W, for every q.
- **No new tower.** (×, ^) is not a near-semiring, and every higher rung dequantizes to max-plus.
- **The new endpoint ⊞.** It is an ordinal-sum monoid, the limit h ln A_q(e^{u/h}, e^{v/h}).
  - Its matrix maps compose functorially (F_V ∘ F_W = F_{VW}).
  - **Orbits (PROVED).** Closed form; the negative cone is invariant.
  - **Growth rate (PROVED in outline, NUM: 0 / 891 failures).** It is a Boolean max-plus bit combined with the Perron radius on the part never reached from the positive support.
  - **Eigenvalues.** On positive vectors every λ is an eigenvalue.

## 5. Open targets

1. **Elliptic rigidity for merely real-analytic generators.** For meromorphic Φ it is now PROVED (§6). Open: Φ only real-analytic on I (the proofs need the germ at the lattice point 1+iT).
2. A compactified moduli space of (curve, differential, base point) in which Construction A is a regular point.
3. Higher-order terms of the elliptic deformation of Lambert W, and the double-scaling regime β ~ α.
4. Before any novelty claim: read Buchstaber–Bunkova (arXiv 1010.0944) and the Klement–Mesiar–Pap ordinal-sum chapter.

## 6. Later results (2026-12-08)

**Elliptic analogue of Thm 4 (`elliptic_strip2_rigidity.md`).**
- **Main theorem (PROVED).** Let 0 < T < 1/√3, with Φ real-analytic on (0,2) and meromorphic near the rectangle [0,2]×[0,2T]. Then F1 + F2 ⇒ Φ = αu + βζ.
- **The method.** A corner lemma continues the k-fibre to c → ∞, where b₁ → 0 and b₂ → 1+iT. This replaces the earlier irreducibility conjecture. Laurent coefficients are then killed by cube-root-of-unity factors, with a next-order argument when 6 | n.
- **F2 alone, for Φ′ elliptic (PROVED).** It forces the pencil on the whole L₂ chamber, including 1/√3 ≤ T < 0.709, where L₁ = ∅.
- **Sharpness (PROVED).** F1 alone and F2 alone are each non-rigid, even among meromorphic generators. For F2 alone the counterexample is Φ_s + εu/(1+k²), which is also monotone and bijective (checked numerically).
- **Open.** Generators that are only real-analytic on the interval.

**Solvability with Lambert W (`solvability_rung4.md`).**
- **Main result (PROVED, via Ax 1971 + Chow–Richardson).** Radicals + exp + log + W solve no polynomial equation beyond radicals. So the Bring radical and the general quintic stay unsolvable. The obstruction is transcendence, not monodromy: W's monodromy contains every Sₙ.
- **What one W-step solves.** Exactly the relations (pθ+q)^m e^{cθ} = d. Construction A's identity equation is one of them: x = W(αe^{α+c})/α.
- **The trinomial limit.** The trinomials x^{n+1} − x^n = z/n satisfy n(x_n − 1) → W(z). The n = 4 member is Bring–Jerrard.

**Rank-q rationals (`rank_q_rationals.md`).**
- **Definition and type (PROVED).** ℚ_q is the closure of ℚ_{>0} under A_q. Its image is G_q = (1−q)ℚ + q·ln ℚ_{>0} ≅ ℚ ⊕ ℤ^(ℵ₀), the same abstract type for every q ∈ (0,1).
- **Exceptional q.** These are α = (1−q)/q in the ℚ-span of {ln p}, a countable dense set. They change the embedding (extra identities), not the type.
- **Ordered type (PROVED).** It varies: G_q and G_q′ are isomorphic as ordered groups iff α′/α ∈ ℚ.
- **Rational and algebraic elements (PROVED).** ℚ_q ∩ ℚ = ℚ_{>0} always. ℚ_q ∩ ℚ̄ = ℚ_{>0} for algebraic q. It fails on an explicit countable dense set of transcendental q.
- **Uniform identities (PROVED).** An identity holds for every q iff the inputs have equal sums and equal products, e.g. A_q(2+√2, 2−√2) = A_q(2,1,1). The 2[q]2 = 4 fact is the simplest case.
- **Conditional (Schanuel).** For algebraic q, e, π, ln 2 ∉ ℚ_q.
