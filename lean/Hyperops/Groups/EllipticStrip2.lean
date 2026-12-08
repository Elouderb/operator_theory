/-
# Elementary lemmas behind the elliptic strip-2 rigidity theorem

Informal source: `claudes_corner/notes/opgroups/elliptic_strip2_rigidity.md`.

The analytic proof (corner expansions of the first- and second-strip identities at the lattice
point `μ = 1 + iT`) reduces to five elementary facts, formalised here:

* `order_corner`   : the order count at a second-strip corner, `m - 1 = 2m → m = -1`;
* `cube_factor_ne` : for a primitive cube root of unity `ω` (`ω² + ω + 1 = 0`) and `6 ∤ n`,
                     `ω^n ≠ (1 + ω)^n` (leading order of the first-strip corner);
* `cube_factor_six`: for `n = 6q`, `ω^(n+1) - (1+ω)^(n+1) = -1` (next order is never degenerate);
* `bracket_neg`    : `1 + n - n·π(1+T²)/(2T) < 0` for `n ≥ 1`, `T > 0`
                     (the Eisenstein–Kronecker bracket is never zero, so `X_n` is never real);
* `real_ratio_zero`: real `g, g'` with `g' = -g·X`, `Im X ≠ 0` force `g = 0`.
-/
import Mathlib

namespace Hyperops.Groups.EllipticStrip2

open Complex

/-- Order count at a second-strip corner: `ord(Φ/u) = m - 1` must equal `ord(Φ(W)/(λ+W)) = 2m`. -/
theorem order_corner (m : ℤ) (h : m - 1 = 2 * m) : m = -1 := by omega

lemma cube_one {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) : ω ^ 3 = 1 := by
  have : ω ^ 3 - 1 = (ω - 1) * (ω ^ 2 + ω + 1) := by ring
  rw [h, mul_zero] at this
  exact sub_eq_zero.mp this

lemma one_add_eq {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) : 1 + ω = -ω ^ 2 := by
  linear_combination h

lemma neg_pow_six {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) : (-ω) ^ 6 = 1 := by
  have h3 := cube_one h
  have : (-ω) ^ 6 = (ω ^ 3) ^ 2 := by ring
  rw [this, h3]; norm_num

lemma ne_zero_of {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) : ω ≠ 0 := by
  intro h0; rw [h0] at h; norm_num at h

/-- `(1+ω)^n = ω^n` forces `(-ω)^n = 1`. -/
lemma key {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) (n : ℕ) (he : ω ^ n = (1 + ω) ^ n) : (-ω) ^ n = 1 := by
  have h0 := ne_zero_of h
  have h3 := cube_one h
  rw [one_add_eq h] at he
  -- (-ω^2)^n = (-ω)^n * ω^n
  have hsplit : (-ω ^ 2) ^ n = (-ω) ^ n * ω ^ n := by
    rw [← mul_pow]; ring_nf
  rw [hsplit] at he
  have hn : ω ^ n ≠ 0 := pow_ne_zero _ h0
  have : (1 - (-ω) ^ n) * ω ^ n = 0 := by linear_combination he
  rcases mul_eq_zero.mp this with h1 | h1
  · exact (sub_eq_zero.mp h1).symm
  · exact absurd h1 hn

/-- Leading order of the first-strip corner: for `6 ∤ n` the factor `ω^n - (1+ω)^n` is nonzero. -/
theorem cube_factor_ne {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) (n : ℕ) (hn : ¬ 6 ∣ n) :
    ω ^ n ≠ (1 + ω) ^ n := by
  intro he
  have hk := key h n he
  have h6 := neg_pow_six h
  have h3 := cube_one h
  have hdecomp : n = 6 * (n / 6) + n % 6 := (Nat.div_add_mod n 6).symm
  have hr : (-ω) ^ (n % 6) = 1 := by
    rw [hdecomp, pow_add, pow_mul, h6, one_pow, one_mul] at hk
    simpa using hk
  have hlt : n % 6 < 6 := Nat.mod_lt _ (by norm_num)
  have hne : n % 6 ≠ 0 := fun h0 => hn (Nat.dvd_of_mod_eq_zero h0)
  interval_cases hm : n % 6
  · exact hne rfl
  · -- -ω = 1
    have : ω = -1 := by linear_combination -hr
    rw [this] at h; norm_num at h
  · -- ω^2 = 1  ⇒ ω = -2 ⇒ 4 = 1
    have hw2 : ω ^ 2 = 1 := by linear_combination hr
    have hw : ω = -2 := by linear_combination h - hw2
    rw [hw] at hw2; norm_num at hw2
  · -- -ω^3 = 1
    have : (-ω) ^ 3 = -(ω ^ 3) := by ring
    rw [this, h3] at hr; norm_num at hr
  · -- ω^4 = 1 ⇒ ω = 1 ⇒ 3 = 0
    have : (-ω) ^ 4 = ω ^ 3 * ω := by ring
    rw [this, h3, one_mul] at hr
    rw [hr] at h; norm_num at h
  · -- -ω^5 = 1 ⇒ -ω^2 = 1
    have : (-ω) ^ 5 = -(ω ^ 3 * ω ^ 2) := by ring
    rw [this, h3, one_mul] at hr
    have hw : ω = 0 := by linear_combination h + hr
    exact ne_zero_of h hw

/-- Next order at `n = 6q`: the factor `ω^(n+1) - (1+ω)^(n+1)` equals `-1`. -/
theorem cube_factor_six {ω : ℂ} (h : ω ^ 2 + ω + 1 = 0) (q : ℕ) :
    ω ^ (6 * q + 1) - (1 + ω) ^ (6 * q + 1) = -1 := by
  have h3 := cube_one h
  rw [one_add_eq h]
  have e1 : ω ^ (6 * q + 1) = (ω ^ 3) ^ (2 * q) * ω := by
    rw [← pow_mul, ← pow_succ]; ring_nf
  have e2 : (-ω ^ 2) ^ (6 * q + 1) = -((ω ^ 3) ^ (4 * q) * ω ^ 2) := by
    rw [← pow_mul]
    have : (-ω ^ 2) ^ (6 * q + 1) = (-ω ^ 2) ^ (6 * q) * (-ω ^ 2) := pow_succ _ _
    rw [this]
    have : (-ω ^ 2) ^ (6 * q) = (ω ^ 2) ^ (6 * q) := by
      rw [show 6 * q = 2 * (3 * q) by ring, pow_mul, pow_mul]; ring
    rw [this, ← pow_mul, show 2 * (6 * q) = 3 * (4 * q) by ring]; ring
  rw [e1, e2, h3, one_pow, one_pow, one_mul, one_mul]
  linear_combination h

/-- The Eisenstein–Kronecker bracket `1 + n - n·(π/A)|μ|²` with `A = 2T`, `|μ|² = 1 + T²`
is negative for every `n ≥ 1`. -/
theorem bracket_neg (n : ℕ) (hn : 1 ≤ n) (T : ℝ) (hT : 0 < T) :
    (1 + n : ℝ) - n * (Real.pi * (1 + T ^ 2) / (2 * T)) < 0 := by
  have hpi : 3 < Real.pi := Real.pi_gt_three
  have hq : 1 ≤ (1 + T ^ 2) / (2 * T) := by
    rw [le_div_iff₀ (by positivity)]; nlinarith [sq_nonneg (T - 1)]
  have hn' : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have : Real.pi * (1 + T ^ 2) / (2 * T) = Real.pi * ((1 + T ^ 2) / (2 * T)) := by ring
  rw [this]
  have h3 : 3 ≤ Real.pi * ((1 + T ^ 2) / (2 * T)) := by nlinarith
  nlinarith

/-- Real coefficients `g, g'` related by `g' = -g·X` with `X` non-real force `g = 0`. -/
theorem real_ratio_zero (g g' : ℝ) (X : ℂ) (hX : X.im ≠ 0) (h : (g' : ℂ) = -(g : ℂ) * X) :
    g = 0 := by
  have him := congrArg Complex.im h
  simp at him
  rcases him with h1 | h1
  · exact h1
  · exact absurd h1 hX

end Hyperops.Groups.EllipticStrip2

#print axioms Hyperops.Groups.EllipticStrip2.order_corner
#print axioms Hyperops.Groups.EllipticStrip2.cube_factor_ne
#print axioms Hyperops.Groups.EllipticStrip2.cube_factor_six
#print axioms Hyperops.Groups.EllipticStrip2.bracket_neg
#print axioms Hyperops.Groups.EllipticStrip2.real_ratio_zero
