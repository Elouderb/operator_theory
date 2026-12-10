/-
# The paradox clock: clean lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\rog_paradox_clock.md`.

* `no_real_sqrt_not`  : NOT = !![0,1;1,0] has no real square root (det NOT = -1, det (S*S) = (det S)^2).
* `no_stochastic_sqrt_not` : in particular no real (e.g. stochastic) matrix squares to NOT.
* `thales_normSq`     : the zero-tetration amplitude w = (1 + e^{iθ})/2 has |w|^2 = Re w
                        (persistence probability = real part of the return amplitude).
* `flip_sign_Z`, `flip_sign_ZX` : (C T)^2 = C * conj C is +1 for C = Z and -1 for C = Z X (T = complex conjugation):
                        the time-flip sign is the parity of the tick content of the clock flip.
* `odd_gap_minimal`   : an odd level gap d has bandwidth π|d| < 2π iff d = ±1 (Carlson regime, N = 2).
* `and_is_carry`      : for bits, a + b = (a xor b) + 2 (a and b).
-/
import Mathlib

namespace Hyperops.ParadoxClock

open Matrix Complex

/-- NOT, the bit flip. -/
def notR : Matrix (Fin 2) (Fin 2) ℝ := !![0, 1; 1, 0]

theorem det_notR : notR.det = -1 := by
  simp [notR, Matrix.det_fin_two_of]

theorem no_real_sqrt_not (S : Matrix (Fin 2) (Fin 2) ℝ) : S * S ≠ notR := by
  intro h
  have h1 := congrArg Matrix.det h
  rw [Matrix.det_mul, det_notR] at h1
  nlinarith [sq_nonneg S.det]

theorem no_stochastic_sqrt_not (p q : ℝ) :
    !![1 - p, q; p, 1 - q] * !![1 - p, q; p, 1 - q] ≠ notR :=
  no_real_sqrt_not _

theorem thales_normSq (θ : ℝ) :
    Complex.normSq ((1 + Complex.exp (θ * I)) / 2) = ((1 + Complex.exp (θ * I)) / 2).re := by
  rw [Complex.exp_mul_I]
  have hc : (Complex.cos θ).re = Real.cos θ := Complex.cos_ofReal_re θ
  have hs : (Complex.sin θ).re = Real.sin θ := Complex.sin_ofReal_re θ
  have hc' : (Complex.cos θ).im = 0 := by rw [← Complex.ofReal_cos]; simp
  have hs' : (Complex.sin θ).im = 0 := by rw [← Complex.ofReal_sin]; simp
  simp [Complex.normSq_apply, hc, hs, hc', hs']
  nlinarith [Real.cos_sq_add_sin_sq θ]

/-- Pauli Z and X over ℂ. -/
def pZ : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]
def pX : Matrix (Fin 2) (Fin 2) ℂ := !![0, 1; 1, 0]

theorem flip_sign_Z : pZ * pZ.map (starRingEnd ℂ) = 1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [pZ, Matrix.mul_apply, Fin.sum_univ_two]

theorem flip_sign_ZX : (pZ * pX) * (pZ * pX).map (starRingEnd ℂ) = -1 := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [pZ, pX, Matrix.mul_apply, Fin.sum_univ_two]

theorem odd_gap_minimal (d : ℤ) (hd : Odd d) : |d| < 2 ↔ d = 1 ∨ d = -1 := by
  obtain ⟨k, rfl⟩ := hd
  constructor
  · intro h; rw [abs_lt] at h; omega
  · rintro (h | h) <;> rw [h] <;> norm_num

theorem and_is_carry (a b : Bool) :
    a.toNat + b.toNat = (xor a b).toNat + 2 * (a && b).toNat := by
  cases a <;> cases b <;> rfl

end Hyperops.ParadoxClock

