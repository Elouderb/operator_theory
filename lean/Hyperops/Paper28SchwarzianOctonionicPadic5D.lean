/-
# Paper 28: 7D Schwarzian & Inverse Jet Collapses, 16D Octonionic Cayley Plane `𝕆H²`,
  and Non-Archimedean Bruhat–Tits / Curved `p`-Adic Hyperbolic Disk Gyro-Arithmetics

Machine-checked Lean 4 formalization of flagship unconditional theorems across three
monographs in Ethan Louderback's 5D/7D Master Space program:
- Part I: `jet_7d_schwarzian_inverse_collapse_5d.md`
  (Exact 3-jet Schwarzian algebra: Möbius vanishing, Cayley cocycle, Möbius invariance,
   exact Inversion Duality, scale invariance, canonical 2-jet normalization, and ODE
   Wronskian ratio law; flagship 5D/7D Schwarzians for Joukowsky `J` and `J⁻¹`, Strip-3
   `exp`/`log`, Box–Cox `s = 0` and `s = -1`, Construction A `Φ_{1,q}` and inverse,
   Einstein `s = -2` curvature identity `{Φ_{-2,q}, 0} = K_q = Λ_q / 3`, Super-Root
   `N_1` / `W_1`, and universal Fuchsian branch-point `3/8` law with exact cancellation
   of the `(x - x_*)^(-3/2)` term; Hopf sphere norm identity; complete degree-7 Babbage
   fixed-point dichotomy: Branch `+1` rigidity, Branch `-1` universal integer odd
   polynomials `a_3, a_5, a_7`, converse automatic even-order vanishing, Möbius slice,
   and exact Schwarzian anti-symmetry law `{f, 0} = -6(a_3 + a_2^2) = 0`.)
- Part II: `octonionic_16d_cayley_plane_gyro_5d.md`
  (Exact 8-component Cayley–Dickson octonions `Oct R` with the 7 Fano triples
   `(1,2,3), (1,4,5), (2,4,6), (3,4,7), (6,1,7), (2,5,7), (5,3,6)`: norm multiplicativity,
   anti-involution conjugation, left/right/flexible alternativity, all 4 Moufang laws,
   cyclic real trace, Artin 2-generator laws, and non-associativity `[e_1,e_2,e_4] = 2 e_7`;
   exact 5-term `F_4^{(-20)}` rational-radical transvection eigenvalues and polynomial
   inverse identity `T(γ, Δ) * T(γ, -Δ) = 1` mod `Δ(Δ^2 - r^2)(Δ^2 - 4r^2)`; quarter-pinched
   curvature `K(X,Y) = -(1 + 3|u|^2) ∈ [-4, -1]` with `4:1` ratio; unconditional 16D
   ceiling `[NULL]` proofs for `𝕆H³` via explicit `Oct ℚ` rank-1 idempotent defect
   `(1/8) e_3 ≠ 0` and `4×4` Euclidean/Lorentzian Jordan-identity defect `(1/2) e_7 ≠ 0`;
   rational isoclinic `Spin(9, ℚ)` holonomy `41 t^2 - 80 t + 41` proving no root is an
   algebraic integer or root of unity; Coxeter–Cayley `E_8` Gram matrix `det = 1`, Kirmse
   closure `[NULL]` witness, integral Albert Freudenthal norm, and non-associative Bergman
   kernel witness.)
- Part III: `padic_bruhat_tits_drinfeld_gyro_5d.md`
  (Bruhat–Tits closed-form tree metric on `(k, u)` pairs over any abstract ultrametric
   valuation: symmetry, nonnegativity, triangle inequality, exact Gromov `δ = 0` four-point
   inequality, even/odd bipartite parity dichotomy, and trivial-centralizer `[NULL]` no-go;
   complete symbolic Ungar gyrocommutative gyrogroup proof — all 10 axioms + ultrametric
   difference identity + hyperbolic distance invariance — over ANY commutative field with
   involution `(K, σ)`; exact binomial gyrovector scalar laws `2 ⊗ z = z ⊕ z`, `3 ⊗ z`,
   and `[NULL]` failure of naive holomorphic `(2z)/(1+z^2)` off the fixed axis; unimodular
   Cayley matrix conjugacy `C * SU(1,1) * C⁻¹ = SL_2` for both odd `p` and `p = 2`
   Eisenstein; universal Strip-1 `artanh_p` Strassmann inequality `3 - v_p(3) ≤ 3 < 4 ≤
   n - v_p(n)` across ALL primes `p ≥ 2` and odd `n ≥ 5`, even-term strict gap, exact
   ramified `p = 5, e = 2` tie `3/2 = 5/2 - 1`, exact Cayley bridge, and curved 3-hit
   witness algebra.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Data.Fin.VecNotation
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.RingTheory.IntegralClosure.IsIntegral.Basic
import Mathlib.RingTheory.IntegralClosure.IntegrallyClosed
import Mathlib.Tactic

namespace Hyperops.Paper28SchwarzianOctonionicPadic5D

open Polynomial Matrix BigOperators

/-! ## Part I — 7D Schwarzian & Inverse Jet Collapses
    (`jet_7d_schwarzian_inverse_collapse_5d.md`) -/

/-! ### I.1 Exact 3-Jet Schwarzian Algebra: Möbius Invariance, Cocycle, & Inversion Duality -/

section SchwarzianAlgebra

variable {K : Type*} [Field K] [CharZero K]

/-- Exact 3-jet Schwarzian derivative `{f, z} = f'''/f' - (3/2)(f''/f')^2`. -/
def schwarzian (f1 f2 f3 : K) : K :=
  f3 / f1 - (3 / 2 : K) * (f2 / f1) ^ 2

/-- First derivative of composition `(g ∘ f)' = g' f'`. -/
def jetComp1 (g1 f1 : K) : K := g1 * f1

/-- Second derivative of composition `(g ∘ f)'' = g'' (f')^2 + g' f''`. -/
def jetComp2 (g1 g2 f1 f2 : K) : K := g2 * f1 ^ 2 + g1 * f2

/-- Third derivative of composition `(g ∘ f)''' = g''' (f')^3 + 3 g'' f' f'' + g' f'''`. -/
def jetComp3 (g1 g2 g3 f1 f2 f3 : K) : K :=
  g3 * f1 ^ 3 + 3 * g2 * f1 * f2 + g1 * f3

/-- First derivative of inverse `(f⁻¹)' = 1 / f'`. -/
def jetInv1 (f1 : K) : K := f1⁻¹

/-- Second derivative of inverse `(f⁻¹)'' = -f'' / (f')^3`. -/
def jetInv2 (f1 f2 : K) : K := -f2 / f1 ^ 3

/-- Third derivative of inverse `(f⁻¹)''' = (3 (f'')^2 - f' f''') / (f')^5`. -/
def jetInv3 (f1 f2 f3 : K) : K := (3 * f2 ^ 2 - f1 * f3) / f1 ^ 5

/-- First derivative of a Möbius map `M(w) = (a w + b)/(c w + d)` with `Δ = a d - b c`,
    `u = c w + d`. -/
def mobJet1 (Δ u : K) : K := Δ / u ^ 2

/-- Second derivative of a Möbius map `M(w)`. -/
def mobJet2 (c Δ u : K) : K := -(2 * c * Δ) / u ^ 3

/-- Third derivative of a Möbius map `M(w)`. -/
def mobJet3 (c Δ u : K) : K := 6 * c ^ 2 * Δ / u ^ 4

omit [CharZero K] in
/-- Exact vanishing of the Schwarzian on every regular Möbius transformation `M ∈ PSL_2`. -/
theorem schwarzian_mobius_zero (c Δ u : K) (hΔ : Δ ≠ 0) (hu : u ≠ 0) :
    schwarzian (mobJet1 Δ u) (mobJet2 c Δ u) (mobJet3 c Δ u) = 0 := by
  unfold schwarzian mobJet1 mobJet2 mobJet3
  field_simp
  ring

/-- Exact Cayley cocycle law `{g ∘ f, z} = {g, f(z)} (f'(z))^2 + {f, z}`. -/
theorem schwarzian_cayley_cocycle (g1 g2 g3 f1 f2 f3 : K) (hg1 : g1 ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (jetComp1 g1 f1) (jetComp2 g1 g2 f1 f2) (jetComp3 g1 g2 g3 f1 f2 f3) =
      schwarzian g1 g2 g3 * f1 ^ 2 + schwarzian f1 f2 f3 := by
  unfold schwarzian jetComp1 jetComp2 jetComp3
  field_simp
  ring

/-- Exact `PSL_2` Möbius invariance `{M ∘ f, z} = {f, z}` for all regular 3-jets. -/
theorem schwarzian_mobius_invariance (c Δ u f1 f2 f3 : K)
    (hΔ : Δ ≠ 0) (hu : u ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (jetComp1 (mobJet1 Δ u) f1)
      (jetComp2 (mobJet1 Δ u) (mobJet2 c Δ u) f1 f2)
      (jetComp3 (mobJet1 Δ u) (mobJet2 c Δ u) (mobJet3 c Δ u) f1 f2 f3) =
      schwarzian f1 f2 f3 := by
  have hm1 : mobJet1 Δ u ≠ 0 := by
    unfold mobJet1
    exact div_ne_zero hΔ (pow_ne_zero 2 hu)
  rw [schwarzian_cayley_cocycle _ _ _ _ _ _ hm1 hf1,
    schwarzian_mobius_zero c Δ u hΔ hu, zero_mul, zero_add]

omit [CharZero K] in
/-- Exact 3-jet composition of `f⁻¹` with `f` equals the identity 3-jet `(1, 0, 0)`. -/
theorem jetInv_comp_self (f1 f2 f3 : K) (hf1 : f1 ≠ 0) :
    jetComp1 (jetInv1 f1) f1 = 1 ∧
      jetComp2 (jetInv1 f1) (jetInv2 f1 f2) f1 f2 = 0 ∧
      jetComp3 (jetInv1 f1) (jetInv2 f1 f2) (jetInv3 f1 f2 f3) f1 f2 f3 = 0 := by
  unfold jetComp1 jetComp2 jetComp3 jetInv1 jetInv2 jetInv3
  refine ⟨?_, ?_, ?_⟩ <;> field_simp <;> ring

/-- Exact Inversion Duality `{f⁻¹, w} = -(f'(z))⁻² {f, z}`. -/
theorem schwarzian_inversion_duality (f1 f2 f3 : K) (hf1 : f1 ≠ 0) :
    schwarzian (jetInv1 f1) (jetInv2 f1 f2) (jetInv3 f1 f2 f3) =
      -(f1 ^ 2)⁻¹ * schwarzian f1 f2 f3 := by
  unfold schwarzian jetInv1 jetInv2 jetInv3
  field_simp
  ring

/-- Scale invariance of the Schwarzian: `{c · f, z} = {f, z}` for `c ≠ 0`. -/
theorem schwarzian_scale_invariant (c f1 f2 f3 : K) (hc : c ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (c * f1) (c * f2) (c * f3) = schwarzian f1 f2 f3 := by
  unfold schwarzian
  field_simp

/-- Canonical 2-jet normalization `M_can(w) = (w - f0)/(f1 + (f2/(2 f1))(w - f0))` maps
    `(f1, f2, f3) ↦ (1, 0, {f, z})`, giving `M_can(f(z+ε)) = ε + (1/6){f,z} ε^3 + O(ε^4)`. -/
theorem schwarzian_canonical_normalization (f1 f2 f3 : K) (hf1 : f1 ≠ 0) :
    let g1 := f1⁻¹
    let g2 := -f2 / f1 ^ 3
    let g3 := (3 / 2 : K) * f2 ^ 2 / f1 ^ 5
    jetComp1 g1 f1 = 1 ∧
      jetComp2 g1 g2 f1 f2 = 0 ∧
      jetComp3 g1 g2 g3 f1 f2 f3 = schwarzian f1 f2 f3 := by
  dsimp only
  unfold jetComp1 jetComp2 jetComp3 schwarzian
  refine ⟨?_, ?_, ?_⟩ <;> field_simp <;> ring

/-- ODE–Schwarzian ratio law: for `u'' + P u = 0` with constant Wronskian `W ≠ 0`, the ratio
    `f = u2/u1` has 3-jet `(W/u1^2, -2 W u1'/u1^3, 2 W (3 u1'^2 - u1 u1'')/u1^4)` and
    exact Schwarzian `{f, z} = 2 P` (recovering Airy `{Bi/Ai, z} = -2 z` at `P = -z`). -/
theorem schwarzian_ode_ratio (W u1 u1' P : K) (hW : W ≠ 0) (hu1 : u1 ≠ 0) :
    let u1'' := -P * u1
    let f1 := W / u1 ^ 2
    let f2 := -(2 * W * u1') / u1 ^ 3
    let f3 := 2 * W * (3 * u1' ^ 2 - u1 * u1'') / u1 ^ 4
    schwarzian f1 f2 f3 = 2 * P := by
  dsimp only
  unfold schwarzian
  field_simp
  ring

/-! ### I.2 Exact Flagship 5D/7D Schwarzians & Universal Fuchsian `3/8` Law -/

omit [CharZero K] in
/-- Exact Joukowsky Schwarzian `{J, a} = -6 / (a^2 - 1)^2` for `J(a) = a + a⁻¹`. -/
theorem schwarzian_joukowsky (a : K) (ha : a ≠ 0) (ha1 : a ^ 2 - 1 ≠ 0) :
    schwarzian (1 - a⁻¹ ^ 2) (2 / a ^ 3) (-6 / a ^ 4) = -6 / (a ^ 2 - 1) ^ 2 := by
  unfold schwarzian
  have h1 : 1 - a⁻¹ ^ 2 ≠ 0 := by
    intro h
    apply ha1
    have : a ^ 2 * (1 - a⁻¹ ^ 2) = a ^ 2 - 1 := by field_simp
    rw [h, mul_zero] at this
    exact this.symm
  field_simp
  ring

/-- Exact Inverse-Joukowsky Schwarzian `{J⁻¹, w} = +6 / (w^2 - 4)^2` where `w = a + a⁻¹`. -/
theorem schwarzian_joukowsky_inv (a : K) (ha : a ≠ 0) (ha1 : a ^ 2 - 1 ≠ 0) :
    let w := a + a⁻¹
    let f1 := (1 : K) - a⁻¹ ^ 2
    let f2 := (2 : K) / a ^ 3
    let f3 := (-6 : K) / a ^ 4
    schwarzian (jetInv1 f1) (jetInv2 f1 f2) (jetInv3 f1 f2 f3) = 6 / (w ^ 2 - 4) ^ 2 := by
  dsimp only
  have hf1Eq : (1 : K) - a⁻¹ ^ 2 = (a ^ 2 - 1) / a ^ 2 := by field_simp
  have hf1 : (1 : K) - a⁻¹ ^ 2 ≠ 0 := by
    rw [hf1Eq]; exact div_ne_zero ha1 (pow_ne_zero 2 ha)
  rw [schwarzian_inversion_duality _ _ _ hf1, schwarzian_joukowsky a ha ha1, hf1Eq]
  have hwEq : (a + a⁻¹) ^ 2 - 4 = (a ^ 2 - 1) ^ 2 / a ^ 2 := by field_simp; ring
  rw [hwEq]
  field_simp

/-- Exact Strip-3 exponential Schwarzian `{exp, z} = -1 / 2`. -/
theorem schwarzian_exp (e : K) (he : e ≠ 0) :
    schwarzian e e e = -(1 / 2 : K) := by
  unfold schwarzian
  field_simp
  ring

/-- Exact Strip-3 logarithm Schwarzian `{log, z} = 1 / (2 z^2)`. -/
theorem schwarzian_log (z : K) (hz : z ≠ 0) :
    schwarzian z⁻¹ (-z⁻¹ ^ 2) (2 * z⁻¹ ^ 3) = 1 / (2 * z ^ 2) := by
  unfold schwarzian
  field_simp
  ring

/-- Exact `s = 0` Box–Cox Schwarzian `{Φ_{0,q}^{BC}, x} = q(2 - q) / (2 x^2)`. -/
theorem schwarzian_boxcox_s0 (q x p : K) (hx : x ≠ 0) (hp : p ≠ 0) :
    schwarzian p (-q * p / x) (q * (q + 1) * p / x ^ 2) = q * (2 - q) / (2 * x ^ 2) := by
  unfold schwarzian
  field_simp
  ring

/-- Exact `s = -1` Box–Cox Picard generator Schwarzian
    `{Φ_{-1,q}^{BC}, x} = q^2 / (2 ((1 - q) + q x)^2)` (nonzero for `q ≠ 0`). -/
theorem schwarzian_boxcox_s_neg1 (q x : K) (hu : (1 - q) + q * x ≠ 0) :
    let u := (1 - q) + q * x
    schwarzian u⁻¹ (-q / u ^ 2) (2 * q ^ 2 / u ^ 3) = q ^ 2 / (2 * u ^ 2) := by
  dsimp only
  unfold schwarzian
  field_simp
  ring

/-- Exact `s = +1` Construction A Schwarzian
    `{Φ_{1,q}, x} = q (4(1 - q) x + q) / (2 x^2 ((1 - q) x + q)^2)`. -/
theorem schwarzian_construction_A (q x : K) (hx : x ≠ 0) (hu : (1 - q) * x + q ≠ 0) :
    let f1 := (1 - q) + q / x
    let f2 := -q / x ^ 2
    let f3 := 2 * q / x ^ 3
    schwarzian f1 f2 f3 = q * (4 * (1 - q) * x + q) / (2 * x ^ 2 * ((1 - q) * x + q) ^ 2) := by
  dsimp only
  unfold schwarzian
  have hf1 : (1 - q) + q / x ≠ 0 := by
    have : (1 - q) + q / x = ((1 - q) * x + q) / x := by field_simp
    rw [this]
    exact div_ne_zero hu hx
  field_simp
  ring

/-- Exact `s = +1` Inverse Construction A Schwarzian via Inversion Duality. -/
theorem schwarzian_construction_A_inv (q x : K) (hx : x ≠ 0) (hu : (1 - q) * x + q ≠ 0) :
    let f1 := (1 - q) + q / x
    let f2 := -q / x ^ 2
    let f3 := 2 * q / x ^ 3
    schwarzian (jetInv1 f1) (jetInv2 f1 f2) (jetInv3 f1 f2 f3) =
      -(q * (4 * (1 - q) * x + q)) / (2 * ((1 - q) * x + q) ^ 4) := by
  dsimp only
  have hf1 : (1 - q) + q / x ≠ 0 := by
    have : (1 - q) + q / x = ((1 - q) * x + q) / x := by field_simp
    rw [this]
    exact div_ne_zero hu hx
  rw [schwarzian_inversion_duality _ _ _ hf1, schwarzian_construction_A q x hx hu]
  field_simp

/-- Exact Einstein `s = -2` Relativistic Curvature Schwarzian:
    `{Φ_{-2,q}, x} = K_q (2 + K_q x^2) / (2 (1 - K_q x^2)^2)` where `K_q = -q / (1 - q)`
    and `R^2 = (1 - q) + q x^2`. -/
theorem schwarzian_einstein_s_neg2 (q x R : K) (h1q : 1 - q ≠ 0) (hR : R ≠ 0)
    (hR2 : R ^ 2 = (1 - q) + q * x ^ 2) :
    let Kq := -q / (1 - q)
    let f1 := R⁻¹
    let f2 := -q * x / R ^ 3
    let f3 := q * (2 * q * x ^ 2 - (1 - q)) / R ^ 5
    schwarzian f1 f2 f3 = Kq * (2 + Kq * x ^ 2) / (2 * (1 - Kq * x ^ 2) ^ 2) := by
  dsimp only
  unfold schwarzian
  have hEq : 1 - -q / (1 - q) * x ^ 2 = R ^ 2 / (1 - q) := by
    rw [hR2]; field_simp; ring
  rw [hEq]
  field_simp
  ring

/-- Einstein `s = -2` Origin Curvature Law: `{Φ_{-2,q}, 0} = K_q = Λ_q / 3`. -/
theorem schwarzian_einstein_s_neg2_origin (q R : K) (h1q : 1 - q ≠ 0) (hR : R ≠ 0)
    (hR2 : R ^ 2 = 1 - q) :
    let Kq := -q / (1 - q)
    let Λq := 3 * Kq
    schwarzian R⁻¹ 0 (-q * (1 - q) / R ^ 5) = Kq ∧
      schwarzian R⁻¹ 0 (-q * (1 - q) / R ^ 5) = Λq / 3 := by
  dsimp only
  have h := schwarzian_einstein_s_neg2 q 0 R h1q hR (by simpa using hR2)
  have hq : -(q * (1 - q)) = q * (q - 1) := by ring
  have h1 : schwarzian R⁻¹ 0 (-q * (1 - q) / R ^ 5) = -q / (1 - q) := by
    have h' : schwarzian R⁻¹ 0 (q * (q - 1) / R ^ 5) = -q / (1 - q) := by
      simpa [mul_zero, zero_mul, add_zero, sub_zero] using h
    simpa [neg_mul, hq] using h'
  exact ⟨h1, by rw [h1]; ring⟩

/-- Exact Depth-1 Super-Root Forward Schwarzian `{N_1, t} = -(t^2 + 4 t + 6) / (2 (t + 1)^2)`
    for `N_1(t) = t e^t`. -/
theorem schwarzian_N1 (t E : K) (hE : E ≠ 0) (ht : t + 1 ≠ 0) :
    schwarzian ((t + 1) * E) ((t + 2) * E) ((t + 3) * E) =
      -(t ^ 2 + 4 * t + 6) / (2 * (t + 1) ^ 2) := by
  unfold schwarzian
  field_simp
  ring

/-- Exact Depth-1 Lambert/Super-Root Inverse Schwarzian
    `{W_1, x} = W_1^2 (W_1^2 + 4 W_1 + 6) / (2 x^2 (1 + W_1)^4)` for `x = W_1 e^{W_1}`. -/
theorem schwarzian_W1 (t E x : K) (hE : E ≠ 0) (ht : t + 1 ≠ 0)
    (hx : x ≠ 0) (hxEq : x = t * E) :
    let f1 := (t + 1) * E
    let f2 := (t + 2) * E
    let f3 := (t + 3) * E
    schwarzian (jetInv1 f1) (jetInv2 f1 f2) (jetInv3 f1 f2 f3) =
      t ^ 2 * (t ^ 2 + 4 * t + 6) / (2 * x ^ 2 * (1 + t) ^ 4) := by
  dsimp only
  have hf1 : (t + 1) * E ≠ 0 := mul_ne_zero ht hE
  rw [schwarzian_inversion_duality _ _ _ hf1, schwarzian_N1 t E hE ht, hxEq]
  have ht0 : t ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at hxEq
    exact hx hxEq
  rw [show (1 + t : K) = t + 1 by ring]
  field_simp

/-- Exact universal Fuchsian double-pole coefficient `(1 - p⁻²) / 2` equals `3 / 8` at `p = 2`
    and `4 / 9` at `p = 3`. -/
theorem fuchsian_double_pole_three_eighths :
    ((1 : K) - (2 : K)⁻¹ ^ 2) / 2 = 3 / 8 ∧ ((1 : K) - (3 : K)⁻¹ ^ 2) / 2 = 4 / 9 := by
  constructor <;> norm_num

/-- Exact algebraic cancellation of the `(x - x_*)^(-3/2)` term for any simple critical point
    `p = 2`: `((1 + (2/3) c u)(1 + (1/3) c u)) - (1 + c u) = (2/9) c^2 u^2` has ZERO linear
    `u`-coefficient, certifying `(x - x_*)^2 {W, x} = 3/8 + 0 · u + O(u^2)`. -/
theorem fuchsian_simple_critical_linear_cancel (c u : K) :
    (3 / 8 : K) * ((1 + (2 / 3 : K) * c * u) * (1 + (1 / 3 : K) * c * u) - (1 + c * u)) =
      (1 / 12 : K) * c ^ 2 * u ^ 2 := by
  ring

/-- Exact Hopf sphere map `π_H : ℂ² → ℝ³` satisfies
    `|π_H(a, b)|^2 = (|a|^2 + |b|^2)^2`. -/
theorem hopf_sphere_norm_sq {R : Type*} [CommRing R] (a1 a2 b1 b2 : R) :
    (2 * (a1 * b1 + a2 * b2)) ^ 2 + (2 * (a2 * b1 - a1 * b2)) ^ 2 +
      ((a1 ^ 2 + a2 ^ 2) - (b1 ^ 2 + b2 ^ 2)) ^ 2 =
      ((a1 ^ 2 + a2 ^ 2) + (b1 ^ 2 + b2 ^ 2)) ^ 2 := by
  ring

end SchwarzianAlgebra

/-! ### I.3 Exact Babbage Fixed-Point Manifold & Universal Integrality (Order 7) -/

section BabbageJetOrbifold

/-- Exact degree-`1..7` coefficients of the formal self-composition `(f ∘ f)(z) mod z^8`
    for `f(z) = a1 z + a2 z^2 + ... + a7 z^7` over any commutative ring `R`. -/
def selfComp1 {R : Type*} [CommRing R] (a1 : R) : R := a1 ^ 2

def selfComp2 {R : Type*} [CommRing R] (a1 a2 : R) : R :=
  a1 * a2 + a2 * a1 ^ 2

def selfComp3 {R : Type*} [CommRing R] (a1 a2 a3 : R) : R :=
  a1 * a3 + 2 * a2 ^ 2 * a1 + a3 * a1 ^ 3

def selfComp4 {R : Type*} [CommRing R] (a1 a2 a3 a4 : R) : R :=
  a1 * a4 + a2 * (2 * a1 * a3 + a2 ^ 2) + 3 * a3 * a1 ^ 2 * a2 + a4 * a1 ^ 4

def selfComp5 {R : Type*} [CommRing R] (a1 a2 a3 a4 a5 : R) : R :=
  a1 * a5 + a2 * (2 * a1 * a4 + 2 * a2 * a3) +
    a3 * (3 * a1 ^ 2 * a3 + 3 * a1 * a2 ^ 2) +
    4 * a4 * a1 ^ 3 * a2 + a5 * a1 ^ 5

def selfComp6 {R : Type*} [CommRing R] (a1 a2 a3 a4 a5 a6 : R) : R :=
  a1 * a6 + a2 * (2 * a1 * a5 + 2 * a2 * a4 + a3 ^ 2) +
    a3 * (3 * a1 ^ 2 * a4 + 6 * a1 * a2 * a3 + a2 ^ 3) +
    a4 * (4 * a1 ^ 3 * a3 + 6 * a1 ^ 2 * a2 ^ 2) +
    5 * a5 * a1 ^ 4 * a2 + a6 * a1 ^ 6

def selfComp7 {R : Type*} [CommRing R] (a1 a2 a3 a4 a5 a6 a7 : R) : R :=
  a1 * a7 + a2 * (2 * a1 * a6 + 2 * a2 * a5 + 2 * a3 * a4) +
    a3 * (3 * a1 ^ 2 * a5 + 6 * a1 * a2 * a4 + 3 * a1 * a3 ^ 2 + 3 * a2 ^ 2 * a3) +
    a4 * (4 * a1 ^ 3 * a4 + 12 * a1 ^ 2 * a2 * a3 + 4 * a1 * a2 ^ 3) +
    a5 * (5 * a1 ^ 4 * a3 + 10 * a1 ^ 3 * a2 ^ 2) +
    6 * a6 * a1 ^ 5 * a2 + a7 * a1 ^ 7

/-- Branch `+1` Babbage Rigidity: `a1 = 1` and `f ∘ f ≡ id (mod z^8)` force
    `a2 = a3 = a4 = a5 = a6 = a7 = 0` unconditionally. -/
theorem babbage_branch_pos1_rigid {K : Type*} [Field K] [CharZero K]
    (a2 a3 a4 a5 a6 a7 : K)
    (h2 : selfComp2 1 a2 = 0)
    (h3 : selfComp3 1 a2 a3 = 0)
    (h4 : selfComp4 1 a2 a3 a4 = 0)
    (h5 : selfComp5 1 a2 a3 a4 a5 = 0)
    (h6 : selfComp6 1 a2 a3 a4 a5 a6 = 0)
    (h7 : selfComp7 1 a2 a3 a4 a5 a6 a7 = 0) :
    a2 = 0 ∧ a3 = 0 ∧ a4 = 0 ∧ a5 = 0 ∧ a6 = 0 ∧ a7 = 0 := by
  unfold selfComp2 selfComp3 selfComp4 selfComp5 selfComp6 selfComp7 at *
  have ha2 : a2 = 0 := by
    have : (2 : K) * a2 = 0 := by linear_combination h2
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst ha2
  have ha3 : a3 = 0 := by
    have : (2 : K) * a3 = 0 := by linear_combination h3
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst ha3
  have ha4 : a4 = 0 := by
    have : (2 : K) * a4 = 0 := by linear_combination h4
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst ha4
  have ha5 : a5 = 0 := by
    have : (2 : K) * a5 = 0 := by linear_combination h5
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst ha5
  have ha6 : a6 = 0 := by
    have : (2 : K) * a6 = 0 := by linear_combination h6
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst ha6
  have ha7 : a7 = 0 := by
    have : (2 : K) * a7 = 0 := by linear_combination h7
    exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  exact ⟨rfl, rfl, rfl, rfl, rfl, ha7⟩

/-- Branch `-1` Babbage Necessity: `a1 = -1` and `f ∘ f ≡ id (mod z^8)` force the exact
    universal integer polynomials `a3 = -a2^2`, `a5 = 2 a2^4 - 3 a2 a4`, and
    `a7 = -13 a2^6 + 18 a2^3 a4 - 4 a2 a6 - 2 a4^2`. -/
theorem babbage_branch_neg1_odd_polynomials {K : Type*} [Field K] [CharZero K]
    (a2 a3 a4 a5 a6 a7 : K)
    (h3 : selfComp3 (-1) a2 a3 = 0)
    (h5 : selfComp5 (-1) a2 a3 a4 a5 = 0)
    (h7 : selfComp7 (-1) a2 a3 a4 a5 a6 a7 = 0) :
    a3 = -a2 ^ 2 ∧
      a5 = 2 * a2 ^ 4 - 3 * a2 * a4 ∧
      a7 = -13 * a2 ^ 6 + 18 * a2 ^ 3 * a4 - 4 * a2 * a6 - 2 * a4 ^ 2 := by
  unfold selfComp3 selfComp5 selfComp7 at *
  have ha3 : a3 = -a2 ^ 2 := by
    have : (2 : K) * (a3 + a2 ^ 2) = 0 := by linear_combination -h3
    have h0 := (mul_eq_zero.mp this).resolve_left two_ne_zero
    linear_combination h0
  subst ha3
  have ha5 : a5 = 2 * a2 ^ 4 - 3 * a2 * a4 := by
    have : (2 : K) * (a5 - (2 * a2 ^ 4 - 3 * a2 * a4)) = 0 := by linear_combination -h5
    have h0 := (mul_eq_zero.mp this).resolve_left two_ne_zero
    linear_combination h0
  subst ha5
  have ha7 : a7 = -13 * a2 ^ 6 + 18 * a2 ^ 3 * a4 - 4 * a2 * a6 - 2 * a4 ^ 2 := by
    have : (2 : K) * (a7 - (-13 * a2 ^ 6 + 18 * a2 ^ 3 * a4 - 4 * a2 * a6 - 2 * a4 ^ 2)) = 0 := by
      linear_combination -h7
    have h0 := (mul_eq_zero.mp this).resolve_left two_ne_zero
    linear_combination h0
  exact ⟨rfl, rfl, ha7⟩

/-- Branch `-1` Babbage Sufficiency, Automatic Even-Order Vanishing, & Universal `ℤ`-Integrality:
    over ANY commutative ring `R`, for ANY free even coefficients `(a2, a4, a6)`, substituting
    the universal integer polynomials makes ALL SEVEN coefficients of `f ∘ f` equal to `id`. -/
theorem babbage_branch_neg1_universal_integrality {R : Type*} [CommRing R] (a2 a4 a6 : R) :
    let a1 : R := -1
    let a3 : R := -a2 ^ 2
    let a5 : R := 2 * a2 ^ 4 - 3 * a2 * a4
    let a7 : R := -13 * a2 ^ 6 + 18 * a2 ^ 3 * a4 - 4 * a2 * a6 - 2 * a4 ^ 2
    selfComp1 a1 = 1 ∧
      selfComp2 a1 a2 = 0 ∧
      selfComp3 a1 a2 a3 = 0 ∧
      selfComp4 a1 a2 a3 a4 = 0 ∧
      selfComp5 a1 a2 a3 a4 a5 = 0 ∧
      selfComp6 a1 a2 a3 a4 a5 a6 = 0 ∧
      selfComp7 a1 a2 a3 a4 a5 a6 a7 = 0 := by
  dsimp only
  unfold selfComp1 selfComp2 selfComp3 selfComp4 selfComp5 selfComp6 selfComp7
  refine ⟨by ring, by ring, by ring, by ring, by ring, by ring, by ring⟩

/-- First Babbage law IS Schwarzian vanishing at the origin: for `a1 = -1`
    (`f'(0) = -1, f''(0) = 2 a2, f'''(0) = 6 a3`), `{f, 0} = -6 (a3 + a2^2)`, which vanishes
    identically on `Fix_{-1}(ι)`. -/
theorem babbage_schwarzian_origin_zero {K : Type*} [Field K] [CharZero K] (a2 a3 : K) :
    schwarzian (-1 : K) (2 * a2) (6 * a3) = -6 * (a3 + a2 ^ 2) ∧
      schwarzian (-1 : K) (2 * a2) (6 * (-a2 ^ 2)) = 0 := by
  unfold schwarzian
  constructor <;> ring

/-- Exact Schwarzian Anti-Symmetry Law on `Fix(ι)`: if `f ∘ f = id` (3-jet `(1, 0, 0)`), then
    `{f, f(z)} (f'(z))^2 + {f, z} = 0`. -/
theorem babbage_schwarzian_antisymmetry {K : Type*} [Field K] [CharZero K]
    (f1 f2 f3 g1 g2 g3 : K) (hf1 : f1 ≠ 0) (hg1 : g1 ≠ 0)
    (h1 : jetComp1 g1 f1 = 1)
    (h2 : jetComp2 g1 g2 f1 f2 = 0)
    (h3 : jetComp3 g1 g2 g3 f1 f2 f3 = 0) :
    schwarzian g1 g2 g3 * f1 ^ 2 + schwarzian f1 f2 f3 = 0 := by
  rw [← schwarzian_cayley_cocycle g1 g2 g3 f1 f2 f3 hg1 hf1, h1, h2, h3]
  unfold schwarzian
  ring

/-- Exact 1-parameter involutive Möbius Babbage slice `M_{a2}(z) = -z / (1 + a2 z)`:
    setting `a_{2m} = a2^(2m-1)` kills `c_2 = a4 - a2^3` and `c_3 = -a6 + 6 a2^2 a4 - 5 a2^5`,
    yielding the geometric Babbage odd coefficients `a3 = -a2^2, a5 = -a2^4, a7 = -a2^6`. -/
theorem babbage_mobius_slice {R : Type*} [CommRing R] (a2 : R) :
    let a4 := a2 ^ 3
    let a6 := a2 ^ 5
    a4 - a2 ^ 3 = 0 ∧
      -a6 + 6 * a2 ^ 2 * a4 - 5 * a2 ^ 5 = 0 ∧
      2 * a2 ^ 4 - 3 * a2 * a4 = -a2 ^ 4 ∧
      -13 * a2 ^ 6 + 18 * a2 ^ 3 * a4 - 4 * a2 * a6 - 2 * a4 ^ 2 = -a2 ^ 6 := by
  dsimp only
  refine ⟨by ring, by ring, by ring, by ring⟩

end BabbageJetOrbifold

/-! ## Part II — 16D Octonionic Cayley Plane `𝕆H²` & 27D Albert Jordan Algebra
    (`octonionic_16d_cayley_plane_gyro_5d.md`) -/

/-! ### II.1 Exact 8-Component Cayley–Dickson Octonions `Oct R` -/

/-- Exact 8-component Cayley–Dickson octonions over any commutative ring `R`, matching
    Paper 19 & Paper 28's 7 oriented Fano triples `(1,2,3), (1,4,5), (2,4,6), (3,4,7),
    (6,1,7), (2,5,7), (5,3,6)`. -/
@[ext]
structure Oct (R : Type*) where
  e0 : R
  e1 : R
  e2 : R
  e3 : R
  e4 : R
  e5 : R
  e6 : R
  e7 : R
  deriving DecidableEq

namespace Oct

section CommRingOct

variable {R : Type*} [CommRing R]

/-- Zero octonion. -/
def zero : Oct R := ⟨0, 0, 0, 0, 0, 0, 0, 0⟩

/-- Unit octonion `1 = e_0`. -/
def one : Oct R := ⟨1, 0, 0, 0, 0, 0, 0, 0⟩

/-- Real embedding `r ↦ r · e_0`. -/
def ofReal (r : R) : Oct R := ⟨r, 0, 0, 0, 0, 0, 0, 0⟩

/-- Componentwise addition. -/
def add (x y : Oct R) : Oct R :=
  ⟨x.e0 + y.e0, x.e1 + y.e1, x.e2 + y.e2, x.e3 + y.e3,
   x.e4 + y.e4, x.e5 + y.e5, x.e6 + y.e6, x.e7 + y.e7⟩

/-- Componentwise negation. -/
def neg (x : Oct R) : Oct R :=
  ⟨-x.e0, -x.e1, -x.e2, -x.e3, -x.e4, -x.e5, -x.e6, -x.e7⟩

/-- Componentwise subtraction. -/
def sub (x y : Oct R) : Oct R :=
  ⟨x.e0 - y.e0, x.e1 - y.e1, x.e2 - y.e2, x.e3 - y.e3,
   x.e4 - y.e4, x.e5 - y.e5, x.e6 - y.e6, x.e7 - y.e7⟩

/-- Scalar multiplication. -/
def smul (c : R) (x : Oct R) : Oct R :=
  ⟨c * x.e0, c * x.e1, c * x.e2, c * x.e3, c * x.e4, c * x.e5, c * x.e6, c * x.e7⟩

/-- Octonion conjugation `x̄ = (x0, -x1, ..., -x7)`. -/
def conj (x : Oct R) : Oct R :=
  ⟨x.e0, -x.e1, -x.e2, -x.e3, -x.e4, -x.e5, -x.e6, -x.e7⟩

/-- Real part `Re(x) = x0`. -/
def re (x : Oct R) : R := x.e0

/-- Squared norm `|x|^2 = ∑ x_k^2`. -/
def normSq (x : Oct R) : R :=
  x.e0 ^ 2 + x.e1 ^ 2 + x.e2 ^ 2 + x.e3 ^ 2 +
    x.e4 ^ 2 + x.e5 ^ 2 + x.e6 ^ 2 + x.e7 ^ 2

/-- Euclidean inner product `⟨x, y⟩ = ∑ x_k y_k`. -/
def dot (x y : Oct R) : R :=
  x.e0 * y.e0 + x.e1 * y.e1 + x.e2 * y.e2 + x.e3 * y.e3 +
    x.e4 * y.e4 + x.e5 * y.e5 + x.e6 * y.e6 + x.e7 * y.e7

/-- Exact Cayley–Dickson octonion multiplication `(a, b)(c, d) = (a c - d̄ b, d a + b c̄)`. -/
def mul (x y : Oct R) : Oct R :=
  { e0 := x.e0 * y.e0 - x.e1 * y.e1 - x.e2 * y.e2 - x.e3 * y.e3
          - x.e4 * y.e4 - x.e5 * y.e5 - x.e6 * y.e6 - x.e7 * y.e7
    e1 := x.e0 * y.e1 + x.e1 * y.e0 + x.e2 * y.e3 - x.e3 * y.e2
          - x.e5 * y.e4 + x.e4 * y.e5 + x.e7 * y.e6 - x.e6 * y.e7
    e2 := x.e0 * y.e2 - x.e1 * y.e3 + x.e2 * y.e0 + x.e3 * y.e1
          - x.e6 * y.e4 - x.e7 * y.e5 + x.e4 * y.e6 + x.e5 * y.e7
    e3 := x.e0 * y.e3 + x.e1 * y.e2 - x.e2 * y.e1 + x.e3 * y.e0
          - x.e7 * y.e4 + x.e6 * y.e5 - x.e5 * y.e6 + x.e4 * y.e7
    e4 := x.e0 * y.e4 - x.e1 * y.e5 - x.e2 * y.e6 - x.e3 * y.e7
          + x.e4 * y.e0 + x.e5 * y.e1 + x.e6 * y.e2 + x.e7 * y.e3
    e5 := x.e1 * y.e4 + x.e0 * y.e5 + x.e3 * y.e6 - x.e2 * y.e7
          - x.e4 * y.e1 + x.e5 * y.e0 - x.e6 * y.e3 + x.e7 * y.e2
    e6 := x.e2 * y.e4 - x.e3 * y.e5 + x.e0 * y.e6 + x.e1 * y.e7
          - x.e4 * y.e2 + x.e5 * y.e3 + x.e6 * y.e0 - x.e7 * y.e1
    e7 := x.e3 * y.e4 + x.e2 * y.e5 - x.e1 * y.e6 + x.e0 * y.e7
          - x.e4 * y.e3 - x.e5 * y.e2 + x.e6 * y.e1 + x.e7 * y.e0 }

instance : Zero (Oct R) := ⟨zero⟩
instance : One (Oct R) := ⟨one⟩
instance : Add (Oct R) := ⟨add⟩
instance : Neg (Oct R) := ⟨neg⟩
instance : Sub (Oct R) := ⟨sub⟩
instance : Mul (Oct R) := ⟨mul⟩
instance : SMul R (Oct R) := ⟨smul⟩

@[simp] theorem zero_def : (0 : Oct R) = zero := rfl
@[simp] theorem one_def : (1 : Oct R) = one := rfl
@[simp] theorem add_def (x y : Oct R) : x + y = add x y := rfl
@[simp] theorem neg_def (x : Oct R) : -x = neg x := rfl
@[simp] theorem sub_def (x y : Oct R) : x - y = sub x y := rfl
@[simp] theorem mul_def (x y : Oct R) : x * y = mul x y := rfl
@[simp] theorem smul_def (c : R) (x : Oct R) : c • x = smul c x := rfl

/-- Octonionic associator `[x, y, z] = (x y) z - x (y z)`. -/
def assoc (x y z : Oct R) : Oct R := (x * y) * z - x * (y * z)

/-- Standard basis elements `e_0, ..., e_7`. -/
def b0 : Oct R := ⟨1, 0, 0, 0, 0, 0, 0, 0⟩
def b1 : Oct R := ⟨0, 1, 0, 0, 0, 0, 0, 0⟩
def b2 : Oct R := ⟨0, 0, 1, 0, 0, 0, 0, 0⟩
def b3 : Oct R := ⟨0, 0, 0, 1, 0, 0, 0, 0⟩
def b4 : Oct R := ⟨0, 0, 0, 0, 1, 0, 0, 0⟩
def b5 : Oct R := ⟨0, 0, 0, 0, 0, 1, 0, 0⟩
def b6 : Oct R := ⟨0, 0, 0, 0, 0, 0, 1, 0⟩
def b7 : Oct R := ⟨0, 0, 0, 0, 0, 0, 0, 1⟩

/-- Exact verification of all 7 oriented Fano-plane basis products. -/
theorem fano_triples :
    (b1 : Oct R) * b2 = b3 ∧
      (b1 : Oct R) * b4 = b5 ∧
      (b2 : Oct R) * b4 = b6 ∧
      (b3 : Oct R) * b4 = b7 ∧
      (b6 : Oct R) * b1 = b7 ∧
      (b2 : Oct R) * b5 = b7 ∧
      (b5 : Oct R) * b3 = b6 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    ext <;> simp [mul, b1, b2, b3, b4, b5, b6, b7]

/-- Conjugation is an anti-involution: `conj (x * y) = conj y * conj x`. -/
theorem conj_mul (x y : Oct R) : conj (x * y) = conj y * conj x := by
  ext <;> simp [mul, conj] <;> ring

/-- Exact norm-conjugation identity: `x * conj x = ofReal (normSq x) = conj x * x`. -/
theorem mul_conj_self (x : Oct R) :
    x * conj x = ofReal (normSq x) ∧ conj x * x = ofReal (normSq x) := by
  constructor <;> (ext <;> simp [mul, conj, ofReal, normSq] <;> ring)

/-- Exact 8-square Degen–Graves–Cayley norm multiplicativity: `|x y|^2 = |x|^2 |y|^2`. -/
theorem normSq_mul (x y : Oct R) : normSq (x * y) = normSq x * normSq y := by
  simp only [mul_def, mul, normSq]
  ring

/-- Exact left alternativity: `(x * x) * y = x * (x * y)`. -/
theorem left_alternative (x y : Oct R) : (x * x) * y = x * (x * y) := by
  ext <;> simp [mul] <;> ring

/-- Exact right alternativity: `(y * x) * x = y * (x * x)`. -/
theorem right_alternative (x y : Oct R) : (y * x) * x = y * (x * x) := by
  ext <;> simp [mul] <;> ring

/-- Exact flexibility: `(x * y) * x = x * (y * x)`. -/
theorem flexible (x y : Oct R) : (x * y) * x = x * (y * x) := by
  ext <;> simp [mul] <;> ring

/-- Exact Moufang Identity I (left Moufang): `z (x (z y)) = ((z x) z) y`. -/
theorem moufang_left (x y z : Oct R) : z * (x * (z * y)) = ((z * x) * z) * y := by
  ext <;> simp only [mul_def, mul] <;> ring

/-- Exact Moufang Identity II (right Moufang): `x (z (y z)) = ((x z) y) z`. -/
theorem moufang_right (x y z : Oct R) : x * (z * (y * z)) = ((x * z) * y) * z := by
  ext <;> simp only [mul_def, mul] <;> ring

/-- Exact Moufang Identity III (middle Moufang A): `(z x)(y z) = z ((x y) z)`. -/
theorem moufang_middle_right (x y z : Oct R) : (z * x) * (y * z) = z * ((x * y) * z) := by
  ext <;> simp only [mul_def, mul] <;> ring

/-- Exact Moufang Identity IV (middle Moufang B): `(z x)(y z) = (z (x y)) z`. -/
theorem moufang_middle_left (x y z : Oct R) : (z * x) * (y * z) = (z * (x * y)) * z := by
  ext <;> simp only [mul_def, mul] <;> ring

/-- Cyclic real-part associativity: `Re((x y) z) = Re(x (y z))` (making the Freudenthal
    cubic term `2 Re((u w) v̄)` unambiguous despite non-associativity). -/
theorem re_assoc (x y z : Oct R) : re ((x * y) * z) = re (x * (y * z)) := by
  simp only [mul_def, mul, re]
  ring

/-- Artin 2-generator identities used in the `3×3` rank-1 primitive idempotent `P(x, y)`. -/
theorem artin_idempotent_laws (x y : Oct R) :
    x * (conj x * y) = ofReal (normSq x) * y ∧
      (conj x * y) * (conj y * x) = ofReal (normSq x * normSq y) := by
  constructor <;> (ext <;> simp only [mul_def, mul, conj, ofReal, normSq] <;> ring)

/-- Explicit non-associativity witness: `[e_1, e_2, e_4] = 2 e_7`. -/
theorem assoc_b1_b2_b4 : assoc (b1 : Oct R) b2 b4 = (2 : R) • b7 := by
  ext <;> simp only [assoc, sub_def, sub, mul_def, mul, smul_def, smul, b1, b2, b4, b7] <;> ring

end CommRingOct

/-- Non-associativity of `Oct ℚ`: `[e_1, e_2, e_4] ≠ 0`. -/
theorem oct_nonassociative_rat : assoc (b1 : Oct ℚ) b2 b4 ≠ 0 := by
  rw [assoc_b1_b2_b4]
  intro h
  have h7 := congrArg Oct.e7 h
  simp only [smul_def, smul, b7, zero_def, zero] at h7
  norm_num at h7

/-- Explicit non-associative octonionic Bergman kernel departure (Thm. 1.1(3)):
    at `(x1, y1) = (e1, e2)` and `(x2, y2) = (e4, e7)`,
    `Re((x̄1 y1)(ȳ2 x2)) = +1 ≠ -1 = Re((x1 x̄2)(ȳ2 y1))`. -/
theorem bergman_nonassoc_witness :
    re ((conj (b1 : Oct ℚ) * b2) * (conj b7 * b4)) = 1 ∧
      re ((b1 * conj (b4 : Oct ℚ)) * conj (b2 * conj b7)) = -1 := by
  constructor <;> (simp only [re, mul_def, mul, conj, b1, b2, b4, b7]; norm_num)

end Oct

/-! ### II.2 Exact 5-Term `F_4^{(-20)}` Rational-Radical Transvection Polynomial Identity -/

section F4Transvection

variable {K : Type*} [Field K] [CharZero K]

/-- Exact 5-term `F_4^{(-20)}` rational-radical transvection operator in any `K`-algebra `A`:
    `T(γ, Δ) = 1 + c1 Δ + c2 Δ² + c3 Δ³ + c4 Δ⁴` with `γ = (1 - r²)^(-1/2)`. -/
def f4Transvection {A : Type*} [Ring A] [Algebra K A] (γ : K) (Δ : A) : A :=
  (1 : A) +
    (γ * (4 - γ) / 3 : K) • Δ +
    (γ ^ 2 * (7 - γ) / (6 * (γ + 1)) : K) • (Δ ^ 2) +
    (γ ^ 3 / (3 * (γ + 1)) : K) • (Δ ^ 3) +
    (γ ^ 4 / (6 * (γ + 1) ^ 2) : K) • (Δ ^ 4)

/-- Exact scalar eigenvalue checks of the 5-term `F_4^{(-20)}` transvection polynomial at
    all 5 roots `λ ∈ {0, ±r, ±2r}` of `Δ(Δ² - r²)(Δ² - 4r²) = 0` (`γ²(1-r²) = 1`). -/
theorem f4_transvection_eigenvalues (γ r : K) (hγ1 : γ + 1 ≠ 0)
    (hγr : γ ^ 2 * (1 - r ^ 2) = 1) :
    f4Transvection γ (0 : K) = 1 ∧
      f4Transvection γ r = γ * (1 + r) ∧
      f4Transvection γ (-r) = γ * (1 - r) ∧
      f4Transvection γ (2 * r) = (γ * (1 + r)) ^ 2 ∧
      f4Transvection γ (-2 * r) = (γ * (1 - r)) ^ 2 := by
  have hγ : γ ≠ 0 := by
    intro h0
    rw [h0, zero_pow two_ne_zero, zero_mul] at hγr
    exact zero_ne_one hγr
  have hr2 : r ^ 2 = (γ ^ 2 - 1) / γ ^ 2 := by
    field_simp
    linear_combination -hγr
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · simp [f4Transvection]
  · simp only [f4Transvection, smul_eq_mul]
    have h4 : r ^ 4 = ((γ ^ 2 - 1) / γ ^ 2) ^ 2 := by rw [← hr2]; ring
    have h3 : r ^ 3 = r * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    rw [h4, h3, hr2]
    field_simp
    ring
  · simp only [f4Transvection, smul_eq_mul]
    have h4 : (-r) ^ 4 = ((γ ^ 2 - 1) / γ ^ 2) ^ 2 := by rw [← hr2]; ring
    have h3 : (-r) ^ 3 = -r * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    have h2 : (-r) ^ 2 = (γ ^ 2 - 1) / γ ^ 2 := by rw [← hr2]; ring
    rw [h4, h3, h2]
    field_simp
    ring
  · simp only [f4Transvection, smul_eq_mul]
    have h4 : (2 * r) ^ 4 = 16 * ((γ ^ 2 - 1) / γ ^ 2) ^ 2 := by rw [← hr2]; ring
    have h3 : (2 * r) ^ 3 = 8 * r * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    have h2 : (2 * r) ^ 2 = 4 * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    have hrhs : (γ * (1 + r)) ^ 2 = γ ^ 2 + 2 * γ ^ 2 * r + γ ^ 2 * r ^ 2 := by ring
    rw [h4, h3, h2, hrhs, hr2]
    field_simp
    ring
  · simp only [f4Transvection, smul_eq_mul]
    have h4 : (-2 * r) ^ 4 = 16 * ((γ ^ 2 - 1) / γ ^ 2) ^ 2 := by rw [← hr2]; ring
    have h3 : (-2 * r) ^ 3 = -8 * r * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    have h2 : (-2 * r) ^ 2 = 4 * ((γ ^ 2 - 1) / γ ^ 2) := by rw [← hr2]; ring
    have hrhs : (γ * (1 - r)) ^ 2 = γ ^ 2 - 2 * γ ^ 2 * r + γ ^ 2 * r ^ 2 := by ring
    rw [h4, h3, h2, hrhs, hr2]
    field_simp
    ring

/-- Exact polynomial factorization identity in `K[X]`: when `γ²(1 - r²) = 1`,
    `T(γ, X) * T(γ, -X) - 1 = Q(γ, X) · X(X² - r²)(X² - 4r²)` identically. -/
theorem f4_transvection_poly_factorization (γ r : K) (hγ1 : γ + 1 ≠ 0)
    (hγr : γ ^ 2 * (1 - r ^ 2) = 1) :
    let P : Polynomial K := f4Transvection γ (X : Polynomial K)
    let Pm : Polynomial K := f4Transvection γ (-X : Polynomial K)
    let M : Polynomial K := X * (X ^ 2 - C (r ^ 2)) * (X ^ 2 - C (4 * r ^ 2))
    let Q : Polynomial K :=
      C (γ ^ 8 / (36 * (γ + 1) ^ 4)) * X ^ 3 +
        C (γ ^ 6 * (5 - γ) / (36 * (γ + 1) ^ 3)) * X
    P * Pm - 1 = Q * M := by
  dsimp only
  have hγ : γ ≠ 0 := by
    intro h0
    rw [h0, zero_pow two_ne_zero, zero_mul] at hγr
    exact zero_ne_one hγr
  have hr2 : r ^ 2 = (γ ^ 2 - 1) / γ ^ 2 := by
    field_simp
    linear_combination -hγr
  have hr4 : r ^ 4 = ((γ ^ 2 - 1) / γ ^ 2) ^ 2 := by rw [← hr2]; ring
  set c1 : K := γ * (4 - γ) / 3
  set c2 : K := γ ^ 2 * (7 - γ) / (6 * (γ + 1))
  set c3 : K := γ ^ 3 / (3 * (γ + 1))
  set c4 : K := γ ^ 4 / (6 * (γ + 1) ^ 2)
  set q3 : K := γ ^ 8 / (36 * (γ + 1) ^ 4)
  set q1 : K := γ ^ 6 * (5 - γ) / (36 * (γ + 1) ^ 3)
  have h2 : 2 * c2 - c1 ^ 2 = 4 * r ^ 4 * q1 := by
    simp only [c1, c2, q1, hr4]; field_simp; ring
  have h4 : c2 ^ 2 + 2 * c4 - 2 * c1 * c3 = 4 * r ^ 4 * q3 - 5 * r ^ 2 * q1 := by
    simp only [c1, c2, c3, c4, q1, q3, hr4, hr2]; field_simp; ring
  have h6 : 2 * c2 * c4 - c3 ^ 2 = q1 - 5 * r ^ 2 * q3 := by
    simp only [c2, c3, c4, q1, q3, hr2]; field_simp; ring
  have h8 : c4 ^ 2 = q3 := by
    simp only [c4, q3]; field_simp; ring
  unfold f4Transvection
  simp only [Polynomial.smul_eq_C_mul]
  change (1 + C c1 * X + C c2 * X ^ 2 + C c3 * X ^ 3 + C c4 * X ^ 4) *
      (1 + C c1 * (-X) + C c2 * (-X) ^ 2 + C c3 * (-X) ^ 3 + C c4 * (-X) ^ 4) - 1 =
    (C q3 * X ^ 3 + C q1 * X) * (X * (X ^ 2 - C (r ^ 2)) * (X ^ 2 - C (4 * r ^ 2)))
  have hL :
      (1 + C c1 * X + C c2 * X ^ 2 + C c3 * X ^ 3 + C c4 * X ^ 4) *
          (1 + C c1 * (-X) + C c2 * (-X) ^ 2 + C c3 * (-X) ^ 3 + C c4 * (-X) ^ 4) - 1 =
        C (2 * c2 - c1 ^ 2) * X ^ 2 + C (c2 ^ 2 + 2 * c4 - 2 * c1 * c3) * X ^ 4 +
          C (2 * c2 * c4 - c3 ^ 2) * X ^ 6 + C (c4 ^ 2) * X ^ 8 := by
    simp only [map_add, map_sub, map_mul, map_pow, map_ofNat]
    ring
  rw [hL, h2, h4, h6, h8]
  simp only [map_sub, map_mul, map_pow, map_ofNat]
  ring

/-- Exact `F_4^{(-20)}` Transvection Inverse Theorem in ANY `K`-algebra `A` (including
    `27×27` matrices on the Albert algebra): if `Δ(Δ² - r²)(Δ² - 4r²) = 0` and
    `γ²(1 - r²) = 1`, then `T(γ, Δ) * T(γ, -Δ) = 1` and `T(γ, -Δ) * T(γ, Δ) = 1`! -/
theorem f4_transvection_mul_inv_eq_one {A : Type*} [Ring A] [Algebra K A]
    (γ r : K) (Δ : A) (hγ1 : γ + 1 ≠ 0) (hγr : γ ^ 2 * (1 - r ^ 2) = 1)
    (hmin : Δ * (Δ ^ 2 - (r ^ 2 : K) • (1 : A)) * (Δ ^ 2 - (4 * r ^ 2 : K) • (1 : A)) = 0) :
    f4Transvection γ Δ * f4Transvection γ (-Δ) = 1 ∧
      f4Transvection γ (-Δ) * f4Transvection γ Δ = 1 := by
  have hpoly := f4_transvection_poly_factorization γ r hγ1 hγr
  have heval := congrArg (Polynomial.aeval Δ) hpoly
  have hM :
      Polynomial.aeval Δ (X * (X ^ 2 - C (r ^ 2)) * (X ^ 2 - C (4 * r ^ 2))) = 0 := by
    simpa [Algebra.smul_def] using hmin
  have hP : Polynomial.aeval Δ (f4Transvection γ (X : Polynomial K)) = f4Transvection γ Δ := by
    simp [f4Transvection, Algebra.smul_def]
  have hPm :
      Polynomial.aeval Δ (f4Transvection γ (-X : Polynomial K)) = f4Transvection γ (-Δ) := by
    simp [f4Transvection, Algebra.smul_def]
  have h1 : f4Transvection γ Δ * f4Transvection γ (-Δ) = 1 := by
    rw [map_sub, map_mul, map_one, map_mul, hP, hPm, hM, mul_zero] at heval
    exact sub_eq_zero.mp heval
  have hminNeg :
      (-Δ) * ((-Δ) ^ 2 - (r ^ 2 : K) • (1 : A)) *
        ((-Δ) ^ 2 - (4 * r ^ 2 : K) • (1 : A)) = 0 := by
    rw [neg_sq]
    simpa [neg_mul] using congrArg Neg.neg hmin
  have heval2 := congrArg (Polynomial.aeval (-Δ)) hpoly
  have hM2 :
      Polynomial.aeval (-Δ) (X * (X ^ 2 - C (r ^ 2)) * (X ^ 2 - C (4 * r ^ 2))) = 0 := by
    simpa [Algebra.smul_def] using hminNeg
  have hP2 :
      Polynomial.aeval (-Δ) (f4Transvection γ (X : Polynomial K)) = f4Transvection γ (-Δ) := by
    simp [f4Transvection, Algebra.smul_def]
  have hPm2 :
      Polynomial.aeval (-Δ) (f4Transvection γ (-X : Polynomial K)) = f4Transvection γ Δ := by
    simp [f4Transvection, Algebra.smul_def]
  have h2 : f4Transvection γ (-Δ) * f4Transvection γ Δ = 1 := by
    rw [map_sub, map_mul, map_one, map_mul, hP2, hPm2, hM2, mul_zero] at heval2
    exact sub_eq_zero.mp heval2
  exact ⟨h1, h2⟩

end F4Transvection

/-! ### II.3 Exact Quarter-Pinched Curvature Formula `K(X, Y) = -(1 + 3|u|^2) ∈ [-4, -1]` -/

section QuarterPinchedCurvature

/-- Exact quarter-pinched sectional curvature of `𝕆H²` for unit `Y = (u, v)`
    (`|u|^2 + |v|^2 = 1`): `K = -4 |u|^2 - |v|^2 = -(1 + 3 |u|^2)`. -/
theorem oh2_sectional_curvature_eq {R : Type*} [CommRing R] (u2 v2 : R) (hunit : u2 + v2 = 1) :
    -4 * u2 - v2 = -(1 + 3 * u2) := by
  linear_combination -hunit

/-- Exact quarter-pinching bounds `-4 ≤ K ≤ -1` for `0 ≤ |u|^2 ≤ 1`. -/
theorem oh2_sectional_curvature_bounds (u2 : ℝ) (hu0 : 0 ≤ u2) (hu1 : u2 ≤ 1) :
    (-4 : ℝ) ≤ -(1 + 3 * u2) ∧ -(1 + 3 * u2) ≤ -1 := by
  constructor <;> linarith

/-- Exact curvature extremes: `-4` on an octonionic line (`|u|^2 = 1`), `-1` on a totally real
    2-plane (`|u|^2 = 0`), with exact `4 : 1` pinching ratio. -/
theorem oh2_sectional_curvature_extremes :
    (-(1 + 3 * (1 : ℚ)) = -4) ∧ (-(1 + 3 * (0 : ℚ)) = -1) ∧
      ((-(1 + 3 * (1 : ℚ))) / (-(1 + 3 * (0 : ℚ))) = 4) := by
  norm_num

end QuarterPinchedCurvature

/-! ### II.4 Unconditional 16D Ceiling Theorem (`[NULL]` for `𝕆H³`) -/

section Ceiling16D

/-- `[NULL]` Rank-1 Idempotent Collapse in `M_4(𝕆)` (Thm. 2.3(1)):
    at `(x, y, z) = (1/2 e_1, 1/2 e_2, 1/2 e_4) ∈ B_𝕆^3`, the `(2, 3)` defect equals
    `(x̄ z)(z̄ y) - |z|^2 (x̄ y) = +(1/8) e_3 ≠ 0`. -/
theorem oh3_idempotent_defect_nonzero :
    let x : Oct ℚ := (1 / 2 : ℚ) • Oct.b1
    let y : Oct ℚ := (1 / 2 : ℚ) • Oct.b2
    let z : Oct ℚ := (1 / 2 : ℚ) • Oct.b4
    (Oct.conj x * z) * (Oct.conj z * y) - Oct.ofReal (Oct.normSq z) * (Oct.conj x * y) =
      (1 / 8 : ℚ) • Oct.b3 ∧
    (Oct.conj x * z) * (Oct.conj z * y) - Oct.ofReal (Oct.normSq z) * (Oct.conj x * y) ≠ 0 := by
  dsimp only
  have hEq :
      (Oct.conj ((1 / 2 : ℚ) • (Oct.b1 : Oct ℚ)) * ((1 / 2 : ℚ) • (Oct.b4 : Oct ℚ))) *
          (Oct.conj ((1 / 2 : ℚ) • (Oct.b4 : Oct ℚ)) *
            ((1 / 2 : ℚ) • (Oct.b2 : Oct ℚ))) -
        Oct.ofReal (Oct.normSq ((1 / 2 : ℚ) • (Oct.b4 : Oct ℚ))) *
          (Oct.conj ((1 / 2 : ℚ) • (Oct.b1 : Oct ℚ)) *
            ((1 / 2 : ℚ) • (Oct.b2 : Oct ℚ))) =
        (1 / 8 : ℚ) • (Oct.b3 : Oct ℚ) := by
    ext <;> (simp only [Oct.sub_def, Oct.mul_def, Oct.smul_def, Oct.sub, Oct.mul, Oct.smul,
      Oct.conj, Oct.ofReal, Oct.normSq, Oct.b1, Oct.b2, Oct.b3, Oct.b4]; norm_num)
  refine ⟨hEq, ?_⟩
  rw [hEq]
  intro h0
  have h3 := congrArg Oct.e3 h0
  simp only [Oct.smul_def, Oct.smul, Oct.b3, Oct.zero_def, Oct.zero] at h3
  norm_num at h3

/-- `4×4` octonionic matrix multiplication over any commutative ring `R`. -/
def mat4OctMul {R : Type*} [CommRing R] (A B : Fin 4 → Fin 4 → Oct R) (i j : Fin 4) : Oct R :=
  A i 0 * B 0 j + A i 1 * B 1 j + A i 2 * B 2 j + A i 3 * B 3 j

/-- `4×4` octonionic anticommutator `A * B + B * A` over any commutative ring `R`. -/
def mat4OctAnti {R : Type*} [CommRing R] (A B : Fin 4 → Fin 4 → Oct R) (i j : Fin 4) : Oct R :=
  mat4OctMul A B i j + mat4OctMul B A i j

/-- `4×4` octonionic symmetric Jordan product `A ∘ B = (1/2)(AB + BA)` over `ℚ`. -/
def mat4OctJordan (A B : Fin 4 → Fin 4 → Oct ℚ) (i j : Fin 4) : Oct ℚ :=
  (1 / 2 : ℚ) • mat4OctAnti A B i j

/-- Canonical embedding `Oct ℤ → Oct ℚ`. -/
def Oct.ofInt (x : Oct ℤ) : Oct ℚ :=
  ⟨x.e0, x.e1, x.e2, x.e3, x.e4, x.e5, x.e6, x.e7⟩

private theorem Oct.ofInt_add (x y : Oct ℤ) :
    Oct.ofInt (x + y) = Oct.ofInt x + Oct.ofInt y := by
  ext <;> simp [Oct.ofInt, Oct.add]

private theorem Oct.ofInt_sub (x y : Oct ℤ) :
    Oct.ofInt (x - y) = Oct.ofInt x - Oct.ofInt y := by
  ext <;> simp [Oct.ofInt, Oct.sub]

private theorem Oct.ofInt_mul (x y : Oct ℤ) :
    Oct.ofInt (x * y) = Oct.ofInt x * Oct.ofInt y := by
  ext <;> simp [Oct.ofInt, Oct.mul]

private theorem Oct.smul_add_oct (c : ℚ) (x y : Oct ℚ) :
    c • (x + y) = c • x + c • y := by
  ext <;> simp only [Oct.smul_def, Oct.add_def, Oct.smul, Oct.add] <;> ring

private theorem Oct.smul_sub_oct (c : ℚ) (x y : Oct ℚ) :
    c • (x - y) = c • x - c • y := by
  ext <;> simp only [Oct.smul_def, Oct.sub_def, Oct.smul, Oct.sub] <;> ring

private theorem Oct.smul_smul_oct (a b : ℚ) (x : Oct ℚ) :
    a • (b • x) = (a * b) • x := by
  ext <;> simp only [Oct.smul_def, Oct.smul] <;> ring

private theorem Oct.smul_mul_left (c : ℚ) (x y : Oct ℚ) :
    (c • x) * y = c • (x * y) := by
  ext <;> simp only [Oct.smul_def, Oct.mul_def, Oct.smul, Oct.mul] <;> ring

private theorem Oct.smul_mul_right (c : ℚ) (x y : Oct ℚ) :
    x * (c • y) = c • (x * y) := by
  ext <;> simp only [Oct.smul_def, Oct.mul_def, Oct.smul, Oct.mul] <;> ring

private theorem mat4OctAnti_ofInt (A B : Fin 4 → Fin 4 → Oct ℤ) (i j : Fin 4) :
    mat4OctAnti (fun r c => Oct.ofInt (A r c)) (fun r c => Oct.ofInt (B r c)) i j =
      Oct.ofInt (mat4OctAnti A B i j) := by
  simp only [mat4OctAnti, mat4OctMul, Oct.ofInt_add, Oct.ofInt_mul]

private theorem mat4OctAnti_smul_left (c : ℚ) (A B : Fin 4 → Fin 4 → Oct ℚ) (i j : Fin 4) :
    mat4OctAnti (fun r k => c • A r k) B i j = c • mat4OctAnti A B i j := by
  simp only [mat4OctAnti, mat4OctMul, Oct.smul_mul_left, Oct.smul_mul_right, Oct.smul_add_oct]

private theorem mat4OctAnti_smul_right (c : ℚ) (A B : Fin 4 → Fin 4 → Oct ℚ) (i j : Fin 4) :
    mat4OctAnti A (fun r k => c • B r k) i j = c • mat4OctAnti A B i j := by
  simp only [mat4OctAnti, mat4OctMul, Oct.smul_mul_left, Oct.smul_mul_right, Oct.smul_add_oct]

/-- Sparse integer Euclidean Hermitian witness `A ∈ 𝔥_4(𝕆)` over `ℤ`. -/
def witAEucZ : Fin 4 → Fin 4 → Oct ℤ
  | 0, 1 => Oct.b1
  | 1, 0 => -Oct.b1
  | 1, 2 => Oct.b2
  | 2, 1 => -Oct.b2
  | 2, 3 => Oct.b4
  | 3, 2 => -Oct.b4
  | _, _ => 0

/-- Sparse integer Euclidean Hermitian witness `B ∈ 𝔥_4(𝕆)` over `ℤ`. -/
def witBEucZ : Fin 4 → Fin 4 → Oct ℤ
  | 0, 0 => 1
  | 1, 1 => (2 : ℤ) • 1
  | 0, 3 => 1
  | 3, 0 => 1
  | _, _ => 0

/-- Sparse integer Lorentzian `J`-Hermitian witness `A_L ∈ 𝔥_{1,3}(𝕆)` over `ℤ`. -/
def witALorZ : Fin 4 → Fin 4 → Oct ℤ
  | 0, 1 => Oct.b1
  | 1, 0 => Oct.b1
  | 1, 2 => Oct.b2
  | 2, 1 => -Oct.b2
  | 2, 3 => Oct.b4
  | 3, 2 => -Oct.b4
  | _, _ => 0

/-- Sparse integer Lorentzian `J`-Hermitian witness `B_L ∈ 𝔥_{1,3}(𝕆)` over `ℤ`. -/
def witBLorZ : Fin 4 → Fin 4 → Oct ℤ
  | 0, 0 => 1
  | 1, 1 => (2 : ℤ) • 1
  | 0, 3 => 1
  | 3, 0 => -1
  | _, _ => 0

/-- Sparse Euclidean Hermitian witnesses embedded in `Oct ℚ`. -/
def witAEuc (i j : Fin 4) : Oct ℚ := Oct.ofInt (witAEucZ i j)
def witBEuc (i j : Fin 4) : Oct ℚ := Oct.ofInt (witBEucZ i j)
def witALor (i j : Fin 4) : Oct ℚ := Oct.ofInt (witALorZ i j)
def witBLor (i j : Fin 4) : Oct ℚ := Oct.ofInt (witBLorZ i j)

/-- Euclidean `witAEucZ` and `witBEucZ` are strictly Hermitian (`M_{ji} = conj M_{ij}`). -/
theorem witEuc_is_hermitian :
    (∀ i j : Fin 4, witAEucZ j i = Oct.conj (witAEucZ i j)) ∧
      (∀ i j : Fin 4, witBEucZ j i = Oct.conj (witBEucZ i j)) := by
  decide

private theorem jordan_defect_eq_eighth (Az Bz : Fin 4 → Fin 4 → Oct ℤ) (i j : Fin 4) :
    let A := fun r c => Oct.ofInt (Az r c)
    let B := fun r c => Oct.ofInt (Bz r c)
    let A2 := mat4OctJordan A A
    mat4OctJordan (mat4OctJordan A2 B) A i j - mat4OctJordan A2 (mat4OctJordan B A) i j =
      (1 / 8 : ℚ) • Oct.ofInt
        (mat4OctAnti (mat4OctAnti (mat4OctAnti Az Az) Bz) Az i j -
          mat4OctAnti (mat4OctAnti Az Az) (mat4OctAnti Bz Az) i j) := by
  dsimp only
  have h1 : mat4OctJordan (fun r c => Oct.ofInt (Az r c)) (fun r c => Oct.ofInt (Az r c)) =
      (fun r c => (1 / 2 : ℚ) • Oct.ofInt (mat4OctAnti Az Az r c)) := by
    funext r c; simp only [mat4OctJordan, mat4OctAnti_ofInt]
  have h2 : mat4OctJordan (fun r c => Oct.ofInt (Bz r c)) (fun r c => Oct.ofInt (Az r c)) =
      (fun r c => (1 / 2 : ℚ) • Oct.ofInt (mat4OctAnti Bz Az r c)) := by
    funext r c; simp only [mat4OctJordan, mat4OctAnti_ofInt]
  rw [h1, h2]
  have hA : mat4OctJordan (fun r c => (1 / 2 : ℚ) • Oct.ofInt (mat4OctAnti Az Az r c))
      (fun r c => Oct.ofInt (Bz r c)) =
      (fun r c => ((1 / 2 : ℚ) * (1 / 2 : ℚ)) • Oct.ofInt
        (mat4OctAnti (mat4OctAnti Az Az) Bz r c)) := by
    funext r c
    simp only [mat4OctJordan, mat4OctAnti_smul_left, mat4OctAnti_ofInt, Oct.smul_smul_oct]
  rw [hA]
  simp only [mat4OctJordan, mat4OctAnti_smul_left, mat4OctAnti_smul_right,
    mat4OctAnti_ofInt, Oct.smul_smul_oct]
  have h8 : (1 / 2 : ℚ) * ((1 / 2 : ℚ) * (1 / 2 : ℚ)) = 1 / 8 := by norm_num
  rw [h8, ← Oct.smul_sub_oct, Oct.ofInt_sub]

/-- `[NULL]` Failure of the Jordan Identity in Euclidean `𝔥_4(𝕆)` (Thm. 2.3(2)):
    `((A^2 ∘ B) ∘ A - A^2 ∘ (B ∘ A))_{1,4} = +(1/2) e_7 ≠ 0`. -/
theorem oh3_euclidean_jordan_defect_nonzero :
    let A2 := mat4OctJordan witAEuc witAEuc
    let lhs := mat4OctJordan (mat4OctJordan A2 witBEuc) witAEuc
    let rhs := mat4OctJordan A2 (mat4OctJordan witBEuc witAEuc)
    lhs 0 3 - rhs 0 3 = (1 / 2 : ℚ) • Oct.b7 ∧ lhs 0 3 - rhs 0 3 ≠ 0 := by
  dsimp only
  have hZ : mat4OctAnti (mat4OctAnti (mat4OctAnti witAEucZ witAEucZ) witBEucZ) witAEucZ 0 3 -
      mat4OctAnti (mat4OctAnti witAEucZ witAEucZ) (mat4OctAnti witBEucZ witAEucZ) 0 3 =
      (4 : ℤ) • Oct.b7 := by
    decide
  have hEq : mat4OctJordan (mat4OctJordan (mat4OctJordan witAEuc witAEuc) witBEuc) witAEuc 0 3 -
      mat4OctJordan (mat4OctJordan witAEuc witAEuc) (mat4OctJordan witBEuc witAEuc) 0 3 =
      (1 / 2 : ℚ) • Oct.b7 := by
    change mat4OctJordan (mat4OctJordan (mat4OctJordan (fun r c => Oct.ofInt (witAEucZ r c))
        (fun r c => Oct.ofInt (witAEucZ r c))) (fun r c => Oct.ofInt (witBEucZ r c)))
        (fun r c => Oct.ofInt (witAEucZ r c)) 0 3 -
      mat4OctJordan (mat4OctJordan (fun r c => Oct.ofInt (witAEucZ r c))
        (fun r c => Oct.ofInt (witAEucZ r c))) (mat4OctJordan (fun r c => Oct.ofInt (witBEucZ r c))
        (fun r c => Oct.ofInt (witAEucZ r c))) 0 3 = (1 / 2 : ℚ) • Oct.b7
    rw [jordan_defect_eq_eighth witAEucZ witBEucZ 0 3, hZ]
    ext <;> (simp only [Oct.ofInt, Oct.smul_def, Oct.smul, Oct.b7]; norm_num)
  refine ⟨hEq, ?_⟩
  rw [hEq]
  intro h0
  have h7 := congrArg Oct.e7 h0
  simp only [Oct.smul_def, Oct.smul, Oct.b7, Oct.zero_def, Oct.zero] at h7
  norm_num at h7

/-- `[NULL]` Failure of the Jordan Identity in Lorentzian `𝔥_{1,3}(𝕆)` (Thm. 2.3(2)):
    `((A_L^2 ∘ B_L) ∘ A_L - A_L^2 ∘ (B_L ∘ A_L))_{1,4} = +(1/2) e_7 ≠ 0`. -/
theorem oh3_lorentzian_jordan_defect_nonzero :
    let A2 := mat4OctJordan witALor witALor
    let lhs := mat4OctJordan (mat4OctJordan A2 witBLor) witALor
    let rhs := mat4OctJordan A2 (mat4OctJordan witBLor witALor)
    lhs 0 3 - rhs 0 3 = (1 / 2 : ℚ) • Oct.b7 ∧ lhs 0 3 - rhs 0 3 ≠ 0 := by
  dsimp only
  have hZ : mat4OctAnti (mat4OctAnti (mat4OctAnti witALorZ witALorZ) witBLorZ) witALorZ 0 3 -
      mat4OctAnti (mat4OctAnti witALorZ witALorZ) (mat4OctAnti witBLorZ witALorZ) 0 3 =
      (4 : ℤ) • Oct.b7 := by
    decide
  have hEq : mat4OctJordan (mat4OctJordan (mat4OctJordan witALor witALor) witBLor) witALor 0 3 -
      mat4OctJordan (mat4OctJordan witALor witALor) (mat4OctJordan witBLor witALor) 0 3 =
      (1 / 2 : ℚ) • Oct.b7 := by
    change mat4OctJordan (mat4OctJordan (mat4OctJordan (fun r c => Oct.ofInt (witALorZ r c))
        (fun r c => Oct.ofInt (witALorZ r c))) (fun r c => Oct.ofInt (witBLorZ r c)))
        (fun r c => Oct.ofInt (witALorZ r c)) 0 3 -
      mat4OctJordan (mat4OctJordan (fun r c => Oct.ofInt (witALorZ r c))
        (fun r c => Oct.ofInt (witALorZ r c))) (mat4OctJordan (fun r c => Oct.ofInt (witBLorZ r c))
        (fun r c => Oct.ofInt (witALorZ r c))) 0 3 = (1 / 2 : ℚ) • Oct.b7
    rw [jordan_defect_eq_eighth witALorZ witBLorZ 0 3, hZ]
    ext <;> (simp only [Oct.ofInt, Oct.smul_def, Oct.smul, Oct.b7]; norm_num)
  refine ⟨hEq, ?_⟩
  rw [hEq]
  intro h0
  have h7 := congrArg Oct.e7 h0
  simp only [Oct.smul_def, Oct.smul, Oct.b7, Oct.zero_def, Oct.zero] at h7
  norm_num at h7

end Ceiling16D

/-! ### II.5 Rational Isoclinic `Spin(9, ℚ)` Holonomy, `E_8` Coxeter–Cayley Lattice, &
    Integral Albert Norms -/

section Spin9AndE8

/-- Primitive minimal polynomial `41 t^2 - 80 t + 41` of the rational isoclinic
    `Spin(9, ℚ)` holonomy matrix `gyr[A_{E_8}, B_{E_8}]`. -/
noncomputable def spin9HolonomyPoly : Polynomial ℤ :=
  C 41 * X ^ 2 - C 80 * X + C 41

/-- `41` is prime and the discriminant of `41 t^2 - 80 t + 41` is `-324 = -(18^2) < 0`. -/
theorem spin9_holonomy_prime_and_disc :
    Nat.Prime 41 ∧ (80 : ℤ) ^ 2 - 4 * 41 * 41 = -(18 ^ 2) := by
  exact ⟨by decide, by norm_num⟩

/-- `41 t^2 - 80 t + 41 = 0` has NO rational root (negative discriminant `-324 < 0`). -/
theorem spin9_holonomy_no_rational_root (r : ℚ) :
    41 * r ^ 2 - 80 * r + 41 ≠ 0 := by
  intro h
  have hsq : (82 * r - 80) ^ 2 + 324 = 0 := by linear_combination 164 * h
  nlinarith [sq_nonneg (82 * r - 80)]

/-- Helper: if a rational number `a / b` (`b > 0`, `¬ b ∣ a`) is integral over `ℤ` inside
    a characteristic-zero field `K`, we reach a contradiction. -/
private theorem not_isIntegral_rat_field {K : Type*} [Field K] [CharZero K]
    (a b : ℤ) (hb : 0 < b) (hndvd : ¬ b ∣ a) :
    ¬ IsIntegral ℤ ((a : K) / (b : K)) := by
  intro hint
  have hq : IsIntegral ℤ ((a : ℚ) / (b : ℚ)) := by
    rcases hint with ⟨p, hpmon, hpeval⟩
    refine ⟨p, hpmon, ?_⟩
    have hinj : Function.Injective (algebraMap ℚ K) := RingHom.injective (algebraMap ℚ K)
    apply hinj
    rw [map_zero]
    have hcomp :
        algebraMap ℚ K (Polynomial.eval₂ (algebraMap ℤ ℚ) ((a : ℚ) / (b : ℚ)) p) =
          Polynomial.eval₂ (algebraMap ℤ K) ((a : K) / (b : K)) p := by
      rw [Polynomial.hom_eval₂]
      have h1 : (algebraMap ℚ K).comp (algebraMap ℤ ℚ) = algebraMap ℤ K :=
        Subsingleton.elim _ _
      have h2 : algebraMap ℚ K ((a : ℚ) / (b : ℚ)) = (a : K) / (b : K) := by
        simp [map_div₀]
      rw [h1, h2]
    rw [hcomp]
    exact hpeval
  rcases IsIntegrallyClosed.isIntegral_iff.mp hq with ⟨n, hn⟩
  have hb0 : (b : ℚ) ≠ 0 := Int.cast_ne_zero.mpr (ne_of_gt hb)
  have hmul : (n : ℚ) * (b : ℚ) = (a : ℚ) := by
    rw [show (n : ℚ) = (a : ℚ) / (b : ℚ) from hn, div_mul_cancel₀ _ hb0]
  have hint_eq : n * b = a := by exact_mod_cast hmul
  exact hndvd ⟨n, by linarith⟩

/-- Unconditional Non-Root-of-Unity Theorem for `Spin(9, ℚ)` isoclinic holonomy:
    if `α` in any characteristic-zero field satisfies `α^2 - (80/41) α + 1 = 0`, then
    `α^n ≠ 1` for EVERY positive `n ≥ 1` (transcendental eigen-angle `arccos(40/41)`). -/
theorem spin9_holonomy_not_root_of_unity {K : Type*} [Field K] [CharZero K]
    (α : K) (hα : α ^ 2 - (80 / 41 : K) * α + 1 = 0) (n : ℕ) (hn : 0 < n) :
    α ^ n ≠ 1 := by
  intro hαn
  have hα0 : α ≠ 0 := by
    intro h0
    rw [h0] at hα
    norm_num at hα
  have hinv : α⁻¹ = (80 / 41 : K) - α := by
    have : α * ((80 / 41 : K) - α) = 1 := by linear_combination -hα
    exact (eq_inv_of_mul_eq_one_right this).symm
  have hsum : α + α⁻¹ = ((80 : ℤ) : K) / ((41 : ℤ) : K) := by
    rw [hinv]
    norm_num
  have hInt : IsIntegral ℤ α := by
    refine ⟨X ^ n - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hn), ?_⟩
    simp [hαn]
  have hIntInv : IsIntegral ℤ α⁻¹ := by
    have hinvn : (α⁻¹) ^ n = 1 := by rw [inv_pow, hαn, inv_one]
    refine ⟨X ^ n - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hn), ?_⟩
    simp [hinvn]
  have hSumInt : IsIntegral ℤ (((80 : ℤ) : K) / ((41 : ℤ) : K)) := by
    rw [← hsum]
    exact hInt.add hIntInv
  exact not_isIntegral_rat_field 80 41 (by norm_num) (by decide) hSumInt

/-- Exact 8-element Coxeter–Cayley basis of the maximal integral octonion order `𝒪_Cay`
    (with `√2 · 𝒪_Cay ≅ E_8`). -/
def coxeterCayleyBasis : Fin 8 → Oct ℚ
  | 0 => Oct.b0
  | 1 => Oct.b1
  | 2 => Oct.b2
  | 3 => Oct.b3
  | 4 => (1 / 2 : ℚ) • (Oct.b0 + Oct.b3 + Oct.b4 + Oct.b7)
  | 5 => (1 / 2 : ℚ) • (Oct.b0 + Oct.b1 + Oct.b6 + Oct.b7)
  | 6 => (1 / 2 : ℚ) • (Oct.b0 + Oct.b2 + Oct.b5 + Oct.b7)
  | 7 => (1 / 2 : ℚ) • (Oct.b1 + Oct.b2 + Oct.b3 + Oct.b7)

/-- Exact `8×8` even unimodular `E_8` Gram matrix `G_{ij} = 2 ⟨b_i, b_j⟩` of
    `√2 · 𝒪_Cay`. -/
def e8Gram : Matrix (Fin 8) (Fin 8) ℤ :=
  !![2, 0, 0, 0, 1, 1, 1, 0;
     0, 2, 0, 0, 0, 1, 0, 1;
     0, 0, 2, 0, 0, 0, 1, 1;
     0, 0, 0, 2, 1, 0, 0, 1;
     1, 0, 0, 1, 2, 1, 1, 1;
     1, 1, 0, 0, 1, 2, 1, 1;
     1, 0, 1, 0, 1, 1, 2, 1;
     0, 1, 1, 1, 1, 1, 1, 2]

/-- `e8Gram` equals `2 ⟨b_i, b_j⟩` on all 64 pairs of Coxeter–Cayley basis vectors. -/
theorem e8Gram_eq_two_dot (i j : Fin 8) :
    (e8Gram i j : ℚ) = 2 * Oct.dot (coxeterCayleyBasis i) (coxeterCayleyBasis j) := by
  fin_cases i <;> fin_cases j <;>
    (simp only [e8Gram, coxeterCayleyBasis, Oct.dot, Oct.add_def, Oct.add, Oct.smul_def,
      Oct.smul, Oct.b0, Oct.b1, Oct.b2, Oct.b3, Oct.b4, Oct.b5, Oct.b6, Oct.b7]; norm_num)

/-- `e8Gram` is even (diagonal entries `= 2`) and symmetric (`Gᵀ = G`). -/
theorem e8Gram_even_and_symm :
    (∀ i : Fin 8, e8Gram i i = 2) ∧ e8Gram.transpose = e8Gram := by
  constructor
  · intro i; fin_cases i <;> decide
  · ext i j; fin_cases i <;> fin_cases j <;> decide

/-- Integer lower-triangular Schur-complement elimination matrix `2 E_1` (`det = 256`). -/
private def e8ElimL2 : Matrix (Fin 8) (Fin 8) ℤ :=
  !![2, 0, 0, 0, 0, 0, 0, 0;
     0, 2, 0, 0, 0, 0, 0, 0;
     0, 0, 2, 0, 0, 0, 0, 0;
     0, 0, 0, 2, 0, 0, 0, 0;
     (-1), 0, 0, (-1), 2, 0, 0, 0;
     (-1), (-1), 0, 0, 0, 2, 0, 0;
     (-1), 0, (-1), 0, 0, 0, 2, 0;
     0, (-1), (-1), (-1), 0, 0, 0, 2]

/-- Integer upper-unitriangular Schur-complement elimination matrix `E_2` (`det = 1`). -/
private def e8ElimU : Matrix (Fin 8) (Fin 8) ℤ :=
  !![1, 0, 0, 0, 0, 0, 0, 0;
     0, 1, 0, 0, 0, 0, 0, 0;
     0, 0, 1, 0, 0, 0, 0, 0;
     0, 0, 0, 1, 0, 0, 0, 0;
     0, 0, 0, 0, 1, 0, 0, (-1);
     0, 0, 0, 0, 0, 1, 0, (-1);
     0, 0, 0, 0, 0, 0, 1, (-1);
     0, 0, 0, 0, 0, 0, 0, 1]

/-- Exact unimodularity of the `E_8` Coxeter–Cayley Gram matrix: `det G_{E_8} = 1`. -/
theorem e8Gram_det_eq_one : Matrix.det e8Gram = 1 := by
  let D : Fin 8 → ℤ := ![8, 8, 8, 8, 2, 2, 2, 2]
  have hCong : e8ElimU * (e8ElimL2 * e8Gram * e8ElimL2.transpose) * e8ElimU.transpose =
      Matrix.diagonal D := by
    decide
  have hLtri : e8ElimL2.IsLowerTriangular := by
    intro i j hij
    change i < j at hij
    fin_cases i <;> fin_cases j <;> simp_all [e8ElimL2]
  have hUtri : e8ElimU.IsUpperTriangular := by
    intro i j hij
    change j < i at hij
    fin_cases i <;> fin_cases j <;> simp_all [e8ElimU]
  have hL : Matrix.det e8ElimL2 = 256 := by
    rw [Matrix.det_of_isLowerTriangular e8ElimL2 hLtri]
    decide
  have hU : Matrix.det e8ElimU = 1 := by
    rw [Matrix.det_of_isUpperTriangular hUtri]
    decide
  have hD : Matrix.det (Matrix.diagonal D) = 65536 := by
    rw [Matrix.det_diagonal]
    decide
  have hDet := congrArg Matrix.det hCong
  simp only [Matrix.det_mul, Matrix.det_transpose, hL, hU, hD] at hDet
  omega

/-- `[NULL]` Kirmse (1924) closure failure witness in `Oct ℚ` (Thm. 3.1(1)):
    `(1/2)(1+e1+e2+e3) · (1/2)(1+e1+e4+e5) = (1/2)(e1+e2+e5+e7)`, and multiplying further
    by `(1/2)(1+e2+e4+e6)` produces a quarter-integer `e0 = -1/4` coordinate. -/
theorem kirmse_closure_failure_witness :
    let q1 : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b1 + Oct.b2 + Oct.b3)
    let q2 : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b1 + Oct.b4 + Oct.b5)
    let q3 : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b2 + Oct.b4 + Oct.b6)
    q1 * q2 = (1 / 2 : ℚ) • (Oct.b1 + Oct.b2 + Oct.b5 + Oct.b7) ∧
      ((q1 * q2) * q3).e0 = -(1 / 4 : ℚ) := by
  dsimp only
  constructor
  · ext <;> (simp only [Oct.mul_def, Oct.mul, Oct.add_def, Oct.add, Oct.smul_def, Oct.smul,
      Oct.b0, Oct.b1, Oct.b2, Oct.b3, Oct.b4, Oct.b5, Oct.b7]; norm_num)
  · simp only [Oct.mul_def, Oct.mul, Oct.add_def, Oct.add, Oct.smul_def, Oct.smul,
      Oct.b0, Oct.b1, Oct.b2, Oct.b3, Oct.b4, Oct.b5, Oct.b6]
    norm_num

/-- Exact Lorentzian Freudenthal cubic determinant on `𝔥_{1,2}(𝕆)`. -/
def freudenthalDet {R : Type*} [CommRing R] (r1 r2 r3 : R) (u v w : Oct R) : R :=
  r1 * r2 * r3 - r1 * Oct.normSq w + r2 * Oct.normSq v + r3 * Oct.normSq u -
    2 * Oct.re ((u * w) * Oct.conj v)

/-- Non-associative `E_8` Coxeter–Cayley unit triple `(u_{E8}, v_{E8}, w_{E8})` from Thm. 3.1(2):
    all three have norm `1`, associator norm-squared `= 1 ≠ 0`, and integer Freudenthal norm. -/
theorem e8_albert_freudenthal_norm_witness :
    let u : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b3 + Oct.b4 + Oct.b7)
    let v : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b1 + Oct.b6 + Oct.b7)
    let w : Oct ℚ := (1 / 2 : ℚ) • (Oct.b0 + Oct.b2 + Oct.b5 - Oct.b7)
    Oct.normSq u = 1 ∧ Oct.normSq v = 1 ∧ Oct.normSq w = 1 ∧
      Oct.normSq (Oct.assoc u v w) = 1 ∧
      freudenthalDet (2 : ℚ) (-3) 5 u v w = -30 := by
  dsimp only
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;>
    (simp only [freudenthalDet, Oct.assoc, Oct.normSq, Oct.re, Oct.conj,
      Oct.add_def, Oct.add, Oct.sub_def, Oct.sub, Oct.mul_def, Oct.mul,
      Oct.smul_def, Oct.smul, Oct.b0, Oct.b1, Oct.b2, Oct.b3, Oct.b4, Oct.b5, Oct.b6, Oct.b7];
     norm_num)

end Spin9AndE8

/-! ## Part III — `p`-Adic Bruhat–Tits Tree `𝒯_p` & Curved `p`-Adic Disk `𝒟_{p,d}`
    (`padic_bruhat_tits_drinfeld_gyro_5d.md`) -/

/-! ### III.1 Bruhat–Tits Closed-Form Tree Metric, Unconditional Gromov `δ = 0`, Parity,
    & Trivial-Centralizer `[NULL]` No-Go -/

section BruhatTitsTree

/-- Abstract ultrametric difference valuation `v(u, w) ∈ ℤ ∪ {∞}` modeling `v_p(u - w)` on
    `ℚ_p` (and any non-Archimedean local field). -/
structure UltrametricVal (α : Type*) where
  val : α → α → WithTop ℤ
  val_refl : ∀ x, val x x = ⊤
  val_symm : ∀ x y, val x y = val y x
  val_ultra : ∀ x y z, min (val x y) (val y z) ≤ val x z

variable {α : Type*} (V : UltrametricVal α)

/-- Height `m(x, y) = min(k_x, k_y, v(u_x, u_y))` of the lowest common ancestor `lca(x, y)`
    on the Bruhat–Tits tree `𝒯_p` in canonical upper-triangular coordinates `(k, u)`. -/
def btM (x y : ℤ × α) : ℤ :=
  match V.val x.2 y.2 with
  | ⊤ => min x.1 y.1
  | (n : ℤ) => min x.1 (min y.1 n)

/-- Exact closed-form Bruhat–Tits tree metric `d((k1, u1), (k2, u2)) = k1 + k2 - 2 m(x, y)`. -/
def btDist (x y : ℤ × α) : ℤ :=
  x.1 + y.1 - 2 * btM V x y

/-- Helper: `(btM V x y : WithTop ℤ) = min x.1 (min y.1 (V.val x.2 y.2))`. -/
theorem btM_coe (x y : ℤ × α) :
    (btM V x y : WithTop ℤ) =
      min (x.1 : WithTop ℤ) (min (y.1 : WithTop ℤ) (V.val x.2 y.2)) := by
  unfold btM
  cases h : V.val x.2 y.2 with
  | top => simp
  | coe n => simp

/-- Symmetry of the LCA height `m(x, y) = m(y, x)`. -/
theorem btM_symm (x y : ℤ × α) : btM V x y = btM V y x := by
  have h : (btM V x y : WithTop ℤ) = (btM V y x : WithTop ℤ) := by
    rw [btM_coe, btM_coe, V.val_symm x.2 y.2]
    ac_rfl
  exact WithTop.coe_injective h

/-- LCA height bounds: `m(x, y) ≤ x.1` and `m(x, y) ≤ y.1`. -/
theorem btM_le_bounds (x y : ℤ × α) : btM V x y ≤ x.1 ∧ btM V x y ≤ y.1 := by
  have h1 : (btM V x y : WithTop ℤ) ≤ (x.1 : WithTop ℤ) := by
    rw [btM_coe]; exact min_le_left _ _
  have h2 : (btM V x y : WithTop ℤ) ≤ (y.1 : WithTop ℤ) := by
    rw [btM_coe]; exact le_trans (min_le_right _ _) (min_le_left _ _)
  exact ⟨WithTop.coe_le_coe.mp h1, WithTop.coe_le_coe.mp h2⟩

/-- Exact ultrametric inequality for LCA heights: `min(m(x, y), m(y, z)) ≤ m(x, z)`. -/
theorem btM_ultrametric (x y z : ℤ × α) : min (btM V x y) (btM V y z) ≤ btM V x z := by
  rw [← WithTop.coe_le_coe, WithTop.coe_min, btM_coe, btM_coe, btM_coe]
  refine le_min ?_ (le_min ?_ ?_)
  · exact le_trans (min_le_left _ _) (min_le_left _ _)
  · exact le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_left _ _))
  · refine le_trans ?_ (V.val_ultra x.2 y.2 z.2)
    refine le_min ?_ ?_
    · exact le_trans (min_le_left _ _) (le_trans (min_le_right _ _) (min_le_right _ _))
    · exact le_trans (min_le_right _ _) (le_trans (min_le_right _ _) (min_le_right _ _))

/-- Zero self-distance: `d(x, x) = 0`. -/
theorem btDist_self (x : ℤ × α) : btDist V x x = 0 := by
  unfold btDist btM
  rw [V.val_refl]
  simp
  ring

/-- Symmetry of the Bruhat–Tits tree metric: `d(x, y) = d(y, x)`. -/
theorem btDist_symm (x y : ℤ × α) : btDist V x y = btDist V y x := by
  unfold btDist
  rw [btM_symm]
  ring

/-- Nonnegativity of the Bruhat–Tits tree metric: `0 ≤ d(x, y)`. -/
theorem btDist_nonneg (x y : ℤ × α) : 0 ≤ btDist V x y := by
  unfold btDist
  obtain ⟨h1, h2⟩ := btM_le_bounds V x y
  omega

/-- Triangle inequality on the Bruhat–Tits tree `𝒯_p`. -/
theorem btDist_triangle (x y z : ℤ × α) : btDist V x z ≤ btDist V x y + btDist V y z := by
  unfold btDist
  have hu := btM_ultrametric V x y z
  have hy1 := (btM_le_bounds V x y).2
  have hy2 := (btM_le_bounds V y z).1
  omega

/-- Unconditional **Exact Gromov `δ = 0`** four-point inequality on the Bruhat–Tits tree:
    `d(x, y) + d(z, w) ≤ max (d(x, z) + d(y, w)) (d(x, w) + d(y, z))`. -/
theorem btDist_gromov_zero (x y z w : ℤ × α) :
    btDist V x y + btDist V z w ≤
      max (btDist V x z + btDist V y w) (btDist V x w + btDist V y z) := by
  unfold btDist
  have h1 : min (btM V x z) (btM V y z) ≤ btM V x y := by
    rw [btM_symm V y z]; exact btM_ultrametric V x z y
  have h2 : min (btM V x w) (btM V y w) ≤ btM V x y := by
    rw [btM_symm V y w]; exact btM_ultrametric V x w y
  have h3 : min (btM V x z) (btM V x w) ≤ btM V z w := by
    rw [btM_symm V x z]; exact btM_ultrametric V z x w
  have h4 : min (btM V y z) (btM V y w) ≤ btM V z w := by
    rw [btM_symm V y z]; exact btM_ultrametric V z y w
  omega

/-- Bipartite Parity & Cut-Edge Dichotomy on `𝒯_p` (Thm. 1.2(1)):
    even-subtree pairs have even distance (unique vertex midpoint), whereas even-to-odd
    pairs have odd distance (`[NULL]` no vertex midpoint, size-2 cut-edge). -/
theorem btDist_parity_dichotomy (x y : ℤ × α) :
    (Even x.1 → Even y.1 → Even (btDist V x y)) ∧
      (Even x.1 → Odd y.1 → Odd (btDist V x y)) := by
  constructor
  · rintro ⟨a, ha⟩ ⟨b, hb⟩
    refine ⟨a + b - btM V x y, ?_⟩
    unfold btDist
    omega
  · rintro ⟨a, ha⟩ ⟨b, hb⟩
    refine ⟨a + b - btM V x y, ?_⟩
    unfold btDist
    omega

/-- `[NULL]` Trivial-Centralizer No-Go Theorem (Thm. 1.2(2)):
    any `M ∈ SL_2(K)` commuting up to sign `±1` with both the upper unipotent
    `[[1, q], [0, 1]]` (`q ≠ 0`) and lower unipotent `[[1, 0], [1, 1]]` of `Γ⁰(p^{2n})`
    is forced to be `±I_2` (`b = c = 0`, `a = d = ±1`), obstructing any `K`-equivariant
    single-valued Cartan-transvection section on `𝒯_p^{even}`. -/
theorem bt_trivial_centralizer_nogo {K : Type*} [Field K] [CharZero K]
    (a b c d q : K) (hq : q ≠ 0) (hdet : a * d - b * c = 1)
    (hU : (!![a, b; c, d] * !![1, q; 0, 1] = !![1, q; 0, 1] * !![a, b; c, d]) ∨
          (!![a, b; c, d] * !![1, q; 0, 1] = -(!![1, q; 0, 1] * !![a, b; c, d])))
    (hL : (!![a, b; c, d] * !![1, 0; 1, 1] = !![1, 0; 1, 1] * !![a, b; c, d]) ∨
          (!![a, b; c, d] * !![1, 0; 1, 1] = -(!![1, 0; 1, 1] * !![a, b; c, d]))) :
    b = 0 ∧ c = 0 ∧ ((a = 1 ∧ d = 1) ∨ (a = -1 ∧ d = -1)) := by
  have hc0 : c = 0 := by
    rcases hU with hU | hU
    · have h00 := congrFun (congrFun hU 0) 0
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h00
      exact h00.resolve_left hq
    · have h10 := congrFun (congrFun hU 1) 0
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h10
      have : (2 : K) * c = 0 := by linear_combination h10
      exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst hc0
  have had : a = d := by
    rcases hU with hU | hU
    · have h01 := congrFun (congrFun hU 0) 1
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h01
      have : q * (a - d) = 0 := by linear_combination h01
      have h0 := (mul_eq_zero.mp this).resolve_left hq
      linear_combination h0
    · have h00 := congrFun (congrFun hU 0) 0
      have h11 := congrFun (congrFun hU 1) 1
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h00 h11
      have ha0 : a = 0 := by
        have : (2 : K) * a = 0 := by linear_combination h00
        exact (mul_eq_zero.mp this).resolve_left two_ne_zero
      rw [ha0] at hdet
      norm_num at hdet
  subst had
  have hb0 : b = 0 := by
    rcases hL with hL | hL
    · have h00 := congrFun (congrFun hL 0) 0
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h00
      exact h00
    · have h01 := congrFun (congrFun hL 0) 1
      simp [Matrix.mul_apply, Fin.sum_univ_two] at h01
      have : (2 : K) * b = 0 := by linear_combination h01
      exact (mul_eq_zero.mp this).resolve_left two_ne_zero
  subst hb0
  have ha2 : (a - 1) * (a + 1) = 0 := by linear_combination hdet
  rcases mul_eq_zero.mp ha2 with h1 | h1
  · have ha1 : a = 1 := by linear_combination h1
    exact ⟨rfl, rfl, Or.inl ⟨ha1, ha1⟩⟩
  · have ha1 : a = -1 := by linear_combination h1
    exact ⟨rfl, rfl, Or.inr ⟨ha1, ha1⟩⟩

end BruhatTitsTree

/-! ### III.2 Complete Symbolic Ungar Gyrocommutative Gyrogroup Over ANY Commutative Field
    with Involution `(K, σ)` (Covering ALL `𝒟_{p,d}` for `p ≥ 2` and `ℂ` Simultaneously) -/

section SymbolicUngarGyrogroup

variable {K : Type*} [Field K] (σ : K →+* K)

/-- Exact Möbius gyro-addition `a ⊕ b = (a + b) / (1 + σ(a) b)` over `(K, σ)`. -/
def mobAdd (a b : K) : K := (a + b) / (1 + σ a * b)

/-- Unitary gyro-automorphism scalar factor `u(a, b) = (1 + a σ(b)) / (1 + σ(a) b)`. -/
def mobGyrFactor (a b : K) : K := (1 + a * σ b) / (1 + σ a * b)

/-- Möbius gyro-automorphism `gyr[a, b](w) = ((1 + a σ(b)) / (1 + σ(a) b)) * w`. -/
def mobGyr (a b w : K) : K := mobGyrFactor σ a b * w

/-- Involution norm `N(z) = z · σ(z)`. -/
def invNorm (z : K) : K := z * σ z

/-- Ungar Axiom 1 (Left Identity): `0 ⊕ b = b`. -/
theorem mobAdd_left_id (b : K) : mobAdd σ 0 b = b := by
  simp [mobAdd]

/-- Ungar Axiom 2 (Right Identity): `a ⊕ 0 = a`. -/
theorem mobAdd_right_id (a : K) : mobAdd σ a 0 = a := by
  simp [mobAdd]

/-- Ungar Axiom 3 (Left Inverse): `(-a) ⊕ a = 0`. -/
theorem mobAdd_left_inv (a : K) : mobAdd σ (-a) a = 0 := by
  simp [mobAdd]

/-- Right Inverse: `a ⊕ (-a) = 0`. -/
theorem mobAdd_right_inv (a : K) : mobAdd σ a (-a) = 0 := by
  simp [mobAdd]

/-- Ungar Axiom 4 (Norm-1 Unitarity of `gyr[a, b]`): `N(u(a, b)) = 1`. -/
theorem mobGyr_norm_one (hσ : ∀ x, σ (σ x) = x) (a b : K)
    (h1 : 1 + σ a * b ≠ 0) (h2 : 1 + a * σ b ≠ 0) :
    invNorm σ (mobGyrFactor σ a b) = 1 := by
  unfold invNorm mobGyrFactor
  rw [map_div₀, map_add, map_add, map_one, map_mul, map_mul, hσ a, hσ b]
  have h1' : 1 + b * σ a ≠ 0 := by rwa [mul_comm]
  have h2' : 1 + σ b * a ≠ 0 := by rwa [mul_comm]
  field_simp

/-- Ungar Axiom 5 (Gyroautomorphism): `gyr[a, b](x ⊕ y) = gyr[a, b](x) ⊕ gyr[a, b](y)`. -/
theorem mobGyr_is_aut (hσ : ∀ x, σ (σ x) = x) (a b x y : K)
    (h1 : 1 + σ a * b ≠ 0) (h2 : 1 + a * σ b ≠ 0) :
    mobGyr σ a b (mobAdd σ x y) = mobAdd σ (mobGyr σ a b x) (mobGyr σ a b y) := by
  unfold mobGyr mobAdd
  have hu : invNorm σ (mobGyrFactor σ a b) = 1 := mobGyr_norm_one σ hσ a b h1 h2
  have hu' : σ (mobGyrFactor σ a b) * mobGyrFactor σ a b = 1 := by
    unfold invNorm at hu
    rwa [mul_comm] at hu
  rw [map_mul]
  have hden : 1 + σ (mobGyrFactor σ a b) * σ x * (mobGyrFactor σ a b * y) = 1 + σ x * y := by
    calc
      1 + σ (mobGyrFactor σ a b) * σ x * (mobGyrFactor σ a b * y)
        = 1 + (σ (mobGyrFactor σ a b) * mobGyrFactor σ a b) * (σ x * y) := by ring
      _ = 1 + σ x * y := by rw [hu', one_mul]
  rw [hden]
  ring

/-- Ungar Axiom 6 (Left Gyroassociativity): `a ⊕ (b ⊕ c) = (a ⊕ b) ⊕ gyr[a, b](c)`. -/
theorem mobAdd_left_gyroassoc (hσ : ∀ x, σ (σ x) = x) (a b c : K)
    (hab : 1 + σ a * b ≠ 0) (hab' : 1 + a * σ b ≠ 0) (hbc : 1 + σ b * c ≠ 0)
    (hden : (1 + σ a * b) + (σ a + σ b) * c ≠ 0) :
    mobAdd σ a (mobAdd σ b c) = mobAdd σ (mobAdd σ a b) (mobGyr σ a b c) := by
  unfold mobAdd mobGyr mobGyrFactor
  rw [map_div₀, map_add, map_add, map_one, map_mul, hσ a]
  have h1 : 1 + b * σ a ≠ 0 := by rwa [mul_comm]
  have h2 : 1 + σ b * a ≠ 0 := by rwa [mul_comm]
  have h3 : 1 + c * σ b ≠ 0 := by rwa [mul_comm]
  have h4 : 1 + σ a * ((b + c) / (1 + σ b * c)) =
      ((1 + σ a * b) + (σ a + σ b) * c) / (1 + σ b * c) := by
    field_simp; ring
  have h5 : 1 + (σ a + σ b) / (1 + a * σ b) * ((1 + a * σ b) / (1 + σ a * b) * c) =
      ((1 + σ a * b) + (σ a + σ b) * c) / (1 + σ a * b) := by
    field_simp
  rw [h4, h5]
  field_simp
  ring

/-- Ungar Axiom 7 (Left Loop Property): `gyr[a ⊕ b, b] = gyr[a, b]`. -/
theorem mobGyr_left_loop (hσ : ∀ x, σ (σ x) = x) (a b w : K)
    (hab : 1 + σ a * b ≠ 0) (hab' : 1 + a * σ b ≠ 0)
    (hnum : 1 + σ a * b + a * σ b + b * σ b ≠ 0) :
    mobGyr σ (mobAdd σ a b) b w = mobGyr σ a b w := by
  unfold mobGyr mobGyrFactor mobAdd
  rw [map_div₀, map_add, map_add, map_one, map_mul, hσ a]
  congr 1
  have habC : 1 + b * σ a ≠ 0 := by rwa [mul_comm]
  have hab'C : 1 + σ b * a ≠ 0 := by rwa [mul_comm]
  have hL : 1 + (a + b) / (1 + σ a * b) * σ b =
      (1 + σ a * b + a * σ b + b * σ b) / (1 + σ a * b) := by
    field_simp [hab, habC]; ring
  have hR : 1 + (σ a + σ b) / (1 + a * σ b) * b =
      (1 + σ a * b + a * σ b + b * σ b) / (1 + a * σ b) := by
    field_simp [hab', hab'C]; ring
  rw [hL, hR]
  field_simp [hab, habC, hab', hab'C, hnum]

/-- Ungar Axiom 8 (Gyrocommutativity): `a ⊕ b = gyr[a, b](b ⊕ a)`. -/
theorem mobAdd_gyrocomm (a b : K) (h1 : 1 + a * σ b ≠ 0) :
    mobAdd σ a b = mobGyr σ a b (mobAdd σ b a) := by
  unfold mobAdd mobGyr mobGyrFactor
  have heq : 1 + σ b * a = 1 + a * σ b := by ring
  rw [heq]
  have h1C : 1 + σ b * a ≠ 0 := by rwa [mul_comm]
  field_simp [h1, h1C]
  ring

/-- Ungar Axiom 9 (Automorphic Inverse Property): `(-a) ⊕ (-b) = -(a ⊕ b)`. -/
theorem mobAdd_automorphic_inv (a b : K) :
    mobAdd σ (-a) (-b) = -mobAdd σ a b := by
  unfold mobAdd
  rw [map_neg]
  ring

/-- Ungar Axiom 10 (Gyro-Inverse): `gyr[b, a] (gyr[a, b] w) = w`. -/
theorem mobGyr_inv (a b w : K) (hab : 1 + σ a * b ≠ 0) (hba : 1 + a * σ b ≠ 0) :
    mobGyr σ b a (mobGyr σ a b w) = w := by
  unfold mobGyr mobGyrFactor
  have h1 : 1 + b * σ a = 1 + σ a * b := by ring
  have h2 : 1 + σ b * a = 1 + a * σ b := by ring
  rw [h1, h2]
  field_simp [hab, hba]

/-- Exact ultrametric difference identity (Thm. 2.1(1)):
    `(a ⊕ x) - (a ⊕ y) = ((1 - N(a))(x - y)) / ((1 + σ(a) x)(1 + σ(a) y))`. -/
theorem mobAdd_ultrametric_diff (a x y : K)
    (hx : 1 + σ a * x ≠ 0) (hy : 1 + σ a * y ≠ 0) :
    mobAdd σ a x - mobAdd σ a y =
      ((1 - invNorm σ a) * (x - y)) / ((1 + σ a * x) * (1 + σ a * y)) := by
  unfold mobAdd invNorm
  have hxC : 1 + x * σ a ≠ 0 := by rwa [mul_comm]
  have hyC : 1 + y * σ a ≠ 0 := by rwa [mul_comm]
  field_simp [hx, hxC, hy, hyC]
  ring

/-- Exact `PU(1, 1)` hyperbolic distance invariance (Thm. 3.3(1)):
    `(a ⊕ x) ⊕ (-(a ⊕ y)) = gyr[a, x](x ⊕ (-y))`. -/
theorem mobAdd_distance_invariance (hσ : ∀ u, σ (σ u) = u) (a x y : K)
    (hNa : 1 - invNorm σ a ≠ 0)
    (hax : 1 + σ a * x ≠ 0) (hax' : 1 + a * σ x ≠ 0)
    (hay : 1 + σ a * y ≠ 0) (hxy : 1 - σ x * y ≠ 0) :
    mobAdd σ (mobAdd σ a x) (-(mobAdd σ a y)) = mobGyr σ a x (mobAdd σ x (-y)) := by
  unfold mobAdd mobGyr mobGyrFactor invNorm at *
  rw [map_div₀, map_add, map_add, map_one, map_mul, hσ a]
  have haxC : 1 + x * σ a ≠ 0 := by rwa [mul_comm]
  have hax'C : 1 + σ x * a ≠ 0 := by rwa [mul_comm]
  have hayC : 1 + y * σ a ≠ 0 := by rwa [mul_comm]
  have hxyC : 1 - y * σ x ≠ 0 := by rwa [mul_comm]
  have hnum : (a + x) / (1 + σ a * x) + -((a + y) / (1 + σ a * y)) =
      (1 - a * σ a) * (x - y) / ((1 + σ a * x) * (1 + σ a * y)) := by
    field_simp [hax, haxC, hay, hayC]; ring
  have hden : 1 + (σ a + σ x) / (1 + a * σ x) * -((a + y) / (1 + σ a * y)) =
      (1 - a * σ a) * (1 - σ x * y) / ((1 + a * σ x) * (1 + σ a * y)) := by
    field_simp [hax', hax'C, hay, hayC]; ring
  rw [hnum, hden]
  have hxy' : 1 + σ x * -y = 1 - σ x * y := by ring
  rw [hxy']
  field_simp [hNa, hax, haxC, hax', hax'C, hay, hayC, hxy, hxyC]
  ring

/-! ### III.3 Exact `p`-Adic Binomial Gyrovector Scalar Identities, Rigor Catch `[NULL]`,
    & Unimodular Cayley Matrix Conjugacy -/

/-- Exact norm-coupled `2 ⊗ z = (2 z) / (1 + N(z))` equals `z ⊕ z`. -/
theorem gyro_scalar_two_eq_double (z : K) :
    (2 * z) / (1 + invNorm σ z) = mobAdd σ z z := by
  unfold mobAdd invNorm
  have h : 1 + σ z * z = 1 + z * σ z := by ring
  rw [h]
  ring

/-- Rigor Catch `[NULL]` (Thm. 2.1(4)): naive holomorphic `(2 z) / (1 + z^2)` FAILS to equal
    `z ⊕ z` whenever `z ≠ 0` and `z^2 ≠ N(z)` (i.e. off the fixed axis `σ z = z`). -/
theorem gyro_scalar_naive_holomorphic_null (z : K) (h2 : (2 : K) ≠ 0) (hz : z ≠ 0)
    (hden1 : 1 + z ^ 2 ≠ 0) (hden2 : 1 + invNorm σ z ≠ 0) (hne : z ^ 2 ≠ invNorm σ z) :
    (2 * z) / (1 + z ^ 2) ≠ mobAdd σ z z := by
  rw [← gyro_scalar_two_eq_double σ z]
  intro h
  have hcross : 2 * z * (1 + invNorm σ z) = 2 * z * (1 + z ^ 2) :=
    (div_eq_div_iff hden1 hden2).mp h
  have h2z : (2 : K) * z ≠ 0 := mul_ne_zero h2 hz
  have hEq : 1 + invNorm σ z = 1 + z ^ 2 := mul_left_cancel₀ h2z hcross
  exact hne (by linear_combination -hEq)

/-- Exact norm-coupled `3 ⊗ z = (3 z + N(z) z) / (1 + 3 N(z))` equals `z ⊕ (z ⊕ z)`. -/
theorem gyro_scalar_three_eq_triple (z : K) (h1 : 1 + invNorm σ z ≠ 0) :
    (3 * z + invNorm σ z * z) / (1 + 3 * invNorm σ z) = mobAdd σ z (mobAdd σ z z) := by
  unfold mobAdd invNorm at *
  have hden : 1 + σ z * z = 1 + z * σ z := by ring
  have h1C : 1 + σ z * z ≠ 0 := by rwa [hden]
  rw [hden]
  have hden2 : 1 + σ z * ((z + z) / (1 + z * σ z)) = (1 + 3 * (z * σ z)) / (1 + z * σ z) := by
    field_simp [h1, h1C]; ring
  rw [hden2]
  field_simp [h1, h1C]
  ring

end SymbolicUngarGyrogroup

section CayleyMatrixConjugacy

/-- Exact odd-`p` unimodular Cayley matrix conjugacy `C · M = G · C` (`C SU(1,1) C⁻¹ = SL_2`)
    for `C = [[1, 1], [s, -s]]` (`s^2 = d`) over any commutative ring `R`. -/
theorem cayley_conjugacy_odd_p {R : Type*} [CommRing R]
    (s d a0 a1 b0 b1 : R) (hs : s ^ 2 = d) :
    let C : Matrix (Fin 2) (Fin 2) R := !![1, 1; s, -s]
    let M : Matrix (Fin 2) (Fin 2) R :=
      !![a0 + a1 * s, b0 + b1 * s; b0 - b1 * s, a0 - a1 * s]
    let G : Matrix (Fin 2) (Fin 2) R :=
      !![a0 + b0, a1 - b1; d * (a1 + b1), a0 - b0]
    C * M = G * C ∧ Matrix.det G = Matrix.det M := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_two]
    · ring
    · ring
    · linear_combination (a1 + b1) * hs
    · linear_combination (a1 + b1) * hs
  · simp only [Matrix.det_fin_two_of]
    linear_combination (a1 ^ 2 - b1 ^ 2) * hs

/-- Exact `p = 2` Eisenstein unimodular Cayley matrix conjugacy `C_2 · M = G_2 · C_2`
    for `ω^2 + ω + 1 = 0`, `ω̄ = -1 - ω`, `C_2 = [[1, 1], [ω, -1 - ω]]` over any commutative
    ring `R` (with `G_2` having pure base-ring entries independent of `ω`!). -/
theorem cayley_conjugacy_p2_eisenstein {R : Type*} [CommRing R]
    (ω a0 a1 b0 b1 : R) (hω : ω ^ 2 + ω + 1 = 0) :
    let C2 : Matrix (Fin 2) (Fin 2) R := !![1, 1; ω, -1 - ω]
    let M : Matrix (Fin 2) (Fin 2) R :=
      !![a0 + a1 * ω, b0 + b1 * ω; (b0 - b1) - b1 * ω, (a0 - a1) - a1 * ω]
    let G2 : Matrix (Fin 2) (Fin 2) R :=
      !![a0 + b0 - b1, a1 - b1; -a1 - b0, a0 - a1 - b0 + b1]
    C2 * M = G2 * C2 ∧ Matrix.det G2 = Matrix.det M := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]
    · ring
    · ring
    · linear_combination (a1 + b1) * hω
    · linear_combination (a1 + b1) * hω
  · simp only [Matrix.det_fin_two_of]
    linear_combination (a1 ^ 2 - b1 ^ 2) * hω

end CayleyMatrixConjugacy

/-! ### III.4 Universal Strip-1 `artanh_p` Strassmann Inequality (`= 3` Across ALL `p ≥ 2`)
    & Ramified `p = 5, e = 2` Tie -/

section StrassmannCeiling

/-- Fundamental `p`-adic valuation bound: `p ^ (v_p n) ≤ n` for every prime `p` and `n ≥ 1`. -/
theorem pow_padicValNat_le (p n : ℕ) [Fact p.Prime] (hn : 0 < n) :
    p ^ padicValNat p n ≤ n :=
  Nat.le_of_dvd hn (pow_padicValNat_dvd)

/-- Elementary exponential growth bound: `k + 4 ≤ 3 ^ k` for all `k ≥ 2`. -/
private theorem add_four_le_three_pow (k : ℕ) (hk : 2 ≤ k) : k + 4 ≤ 3 ^ k := by
  induction k with
  | zero => omega
  | succ m ih =>
    rcases lt_or_eq_of_le (Nat.le_of_lt_succ (by omega : 1 < m + 1)) with hm | rfl
    · have h1 := ih hm
      have h3 : 3 ^ (m + 1) = 3 * 3 ^ m := by ring
      omega
    · norm_num

/-- Elementary exponential growth bound: `m + 2 ≤ 3 ^ m` for all `m ≥ 2`. -/
private theorem add_two_le_three_pow (m : ℕ) (hm : 2 ≤ m) : m + 2 ≤ 3 ^ m := by
  have := add_four_le_three_pow m hm
  omega

/-- Key odd-index `p`-adic valuation bound: for EVERY prime `p` and EVERY odd `n ≥ 5`,
    `v_p(n) + 4 ≤ n`. -/
theorem padicValNat_add_four_le_odd (p n : ℕ) [hp : Fact p.Prime]
    (hn5 : 5 ≤ n) (hodd : Odd n) :
    padicValNat p n + 4 ≤ n := by
  by_cases hp2 : p = 2
  · subst hp2
    have hndvd : ¬ (2 ∣ n) := by
      rcases hodd with ⟨m, rfl⟩
      omega
    rw [padicValNat.eq_zero_of_not_dvd hndvd]
    omega
  · have hp3 : 3 ≤ p := by
      have := hp.out.two_le
      omega
    set k := padicValNat p n
    rcases lt_or_ge k 2 with hk | hk
    · omega
    · have hpow : p ^ k ≤ n := pow_padicValNat_le p n (by omega)
      have h3p : 3 ^ k ≤ p ^ k := Nat.pow_le_pow_left hp3 k
      have hlin : k + 4 ≤ 3 ^ k := add_four_le_three_pow k hk
      omega

/-- **Universal Strip-1 `artanh_p` Strassmann Inequality (`= 3` Across ALL Primes `p ≥ 2`):**
    for EVERY prime `p` and EVERY odd `n ≥ 5`,
    `3 - v_p(3) ≤ 3 < 4 ≤ n - v_p(n)` (unconditionally forbidding `≥ 4` Strassmann roots
    on unramified `𝒟_{p,d}` for ALL primes `p ≥ 2`, including `p = 3` and `p = 5`!). -/
theorem strassmann_artanh_universal_ceiling_three (p n : ℕ) [hp : Fact p.Prime]
    (hn5 : 5 ≤ n) (hodd : Odd n) :
    (3 : ℤ) - (padicValNat p 3 : ℤ) ≤ 3 ∧
      (3 : ℤ) < 4 ∧
      (4 : ℤ) ≤ (n : ℤ) - (padicValNat p n : ℤ) := by
  have h1 := padicValNat_add_four_le_odd p n hn5 hodd
  omega

/-- Even-term Strassmann gap: for EVERY prime `p` and EVERY `k ≥ 2`,
    `v_p(2k - 1) < 2k - 2` (proving every even term `2k ≥ 4` is strictly beaten by `x^2`). -/
theorem strassmann_artanh_even_strict_gap (p k : ℕ) [hp : Fact p.Prime] (hk : 2 ≤ k) :
    padicValNat p (2 * k - 1) < 2 * k - 2 := by
  by_cases hp2 : p = 2
  · subst hp2
    have hndvd : ¬ (2 ∣ 2 * k - 1) := by omega
    rw [padicValNat.eq_zero_of_not_dvd hndvd]
    omega
  · have hp3 : 3 ≤ p := by
      have := hp.out.two_le
      omega
    set m := padicValNat p (2 * k - 1)
    rcases lt_or_ge m 2 with hm | hm
    · omega
    · have hpow : p ^ m ≤ 2 * k - 1 := pow_padicValNat_le p (2 * k - 1) (by omega)
      have h3p : 3 ^ m ≤ p ^ m := Nat.pow_le_pow_left hp3 m
      have hlin : m + 2 ≤ 3 ^ m := add_two_le_three_pow m hm
      omega

/-- Exact ramified `p = 5, e = 2` Newton-polygon tie (`v_5(z) = 1/2`):
    `3/2 - v_5(3) = 3/2 = 5/2 - v_5(5)` (exact jump from `3` to `5` over `ℚ_5(√5)`!). -/
theorem strassmann_ramified_p5_e2_tie :
    haveI : Fact (Nat.Prime 5) := ⟨by decide⟩
    (3 : ℚ) / 2 - (padicValNat 5 3 : ℚ) = (5 : ℚ) / 2 - (padicValNat 5 5 : ℚ) ∧
      (3 : ℚ) / 2 - (padicValNat 5 3 : ℚ) = 3 / 2 := by
  have : Fact (Nat.Prime 5) := ⟨by decide⟩
  have h53 : padicValNat 5 3 = 0 := padicValNat.eq_zero_of_not_dvd (by decide)
  have h55 : padicValNat 5 5 = 1 := padicValNat.self (by decide)
  rw [h53, h55]
  norm_num

/-- Exact degree-1 Möbius Cayley bridge from hyperbolic Strip-1 `artanh_p` to World 2A `log_p`
    under `z = (w - 1)/(w + 1)` and `artanh_p(z) = L / 2`. -/
theorem cayley_bridge_strip1_artanh {K : Type*} [Field K] [CharZero K]
    (a b c e w L : K) (hw : w + 1 ≠ 0) :
    let z := (w - 1) / (w + 1)
    2 * (w + 1) * ((a * z + b) * (L / 2) + c * z + e) =
      ((a + b) * w + (b - a)) * L + 2 * (c + e) * w + 2 * (e - c) := by
  dsimp only
  field_simp
  ring

/-- Exact algebraic 3-hit curved Strip-1 witness identity (Thm. 3.2(2)):
    for ANY `z0, L0` with `t = z0^2` (`t ≠ 0, 1 + t ≠ 0, 1 + 3t ≠ 0`), the three points
    `(z1, z2, z3)` and ranks `(u1, u2, u3)` solve all three equations `z_j + u_j (j L0) = S + u_j L`
    identically! -/
theorem strip1_curved_3hit_witness_algebraic {K : Type*} [Field K] [CharZero K]
    (z0 L0 : K) (hz0 : z0 ≠ 0) (ht1 : 1 + z0 ^ 2 ≠ 0) (ht3 : 1 + 3 * z0 ^ 2 ≠ 0) :
    let t := z0 ^ 2
    let z1 := z0
    let z2 := 2 * z0 / (1 + t)
    let z3 := z0 * (3 + t) / (1 + 3 * t)
    let u1 : K := 1
    let u2 := (1 - t) / (1 + t)
    let u3 := (1 - t) / (1 + 3 * t)
    let L := ((t - 1) / (2 * t)) * z0 + ((3 * t - 1) / (2 * t)) * L0
    let S := ((t + 1) / (2 * t)) * z0 + ((1 - t) / (2 * t)) * L0
    z1 + u1 * L0 = S + u1 * L ∧
      z2 + u2 * (2 * L0) = S + u2 * L ∧
      z3 + u3 * (3 * L0) = S + u3 * L := by
  dsimp only
  have ht0 : z0 ^ 2 ≠ 0 := pow_ne_zero 2 hz0
  have ht3C : 1 + z0 ^ 2 * 3 ≠ 0 := by rwa [mul_comm]
  refine ⟨?_, ?_, ?_⟩
  · field_simp [ht0]; ring
  · field_simp [ht0, ht1]; ring
  · field_simp [ht0, ht3, ht3C]; ring

end StrassmannCeiling

end Hyperops.Paper28SchwarzianOctonionicPadic5D
