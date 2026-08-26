# Part A working notes — derivative-free proof of Lemma 1.1

Informal Lemma 1.1 uses right derivatives.  The Lean route below uses only the
secant-slope characterisation of convexity (`ConvexOn.slope_mono_adjacent`), so no
differentiability theory is needed.

## Step 0. Two elementary facts about a convex `f` on a convex set `s ⊆ ℝ`

**(F1) Flat chord bound.** If `x, z ∈ s`, `x < z`, `f x = f z`, then `f w ≤ f x` for all
`w ∈ [x, z]`.
*Proof.* For `x < w < z`, `slope_mono_adjacent` gives
`(f w − f x)/(w − x) ≤ (f z − f w)/(z − w) = (f x − f w)/(z − w)`.
If `f w > f x` the left side is `> 0` and the right side is `< 0`. Contradiction.

**(F2) Three equal values ⟹ constant in between.** If `x < y < z` all lie in `s` and
`f x = f y = f z`, then `f ≡ f y` on `[x, z]`.
*Proof.* `≤` is (F1).  For `≥`: if `w ∈ [x, y)` then `slope_mono_adjacent w y z` gives
`(f y − f w)/(y − w) ≤ (f z − f y)/(z − y) = 0`, so `f y ≤ f w`; if `w ∈ (y, z]` then
`slope_mono_adjacent x y w` gives `0 = (f y − f x)/(y − x) ≤ (f w − f y)/(w − y)`, so
`f y ≤ f w`.

## Step 1. Choice of points

`J = (c, c + ℓ)`, `ℓ > 1`.  Put `δ := (ℓ − 1)/4 > 0` and `x := c + δ`.  Then all four of
`x`, `x + δ`, `x + 1`, `x + 1 + δ` lie in `J`:

| point      | offset from `c` | needed        | holds because |
|------------|-----------------|---------------|---------------|
| `x`        | `δ`             | `0 < δ < ℓ`   | `ℓ > 1`       |
| `x + δ`    | `2δ`            | `2δ < ℓ`      | `2δ = (ℓ−1)/2 < ℓ` |
| `x + 1`    | `1 + δ`         | `1 + δ < ℓ`   | `1 + (ℓ−1)/4 = (ℓ+3)/4 < ℓ ⟺ ℓ > 1` |
| `x + 1 + δ`| `1 + 2δ`        | `1 + 2δ < ℓ`  | `(ℓ+1)/2 < ℓ ⟺ ℓ > 1` |

Note `0 < δ < 1` as well (`δ = (ℓ−1)/4`, and we only need `δ < 1` when `ℓ < 5`; in general
we use `min`-free reasoning: for the strict inequalities `x < x + δ < x + 1` we need
`δ < 1`, so take `δ := min ((ℓ−1)/4) (1/2)`).

## Step 2. `p (x + δ) = p x`

* Periodicity: `p (x + 1) = p x` and `p (x + 1 + δ) = p (x + δ)`.
* `slope_mono_adjacent` at `x < x+1 < x+1+δ`:
  `(p(x+1) − p x)/1 ≤ (p(x+1+δ) − p(x+1))/δ`.  The left side is `0`, hence
  `p(x + δ) = p(x+1+δ) ≥ p(x+1) = p x`.
* (F1) applied to the flat chord `x, x+1` gives `p (x + δ) ≤ p x`.

So `p x = p (x + δ) = p (x + 1)` — three equal values at `x < x + δ < x + 1`.

## Step 3. Conclusion

(F2) gives `p ≡ p x` on `[x, x + 1]`, an interval of length `1`.  For an arbitrary `y`
take `n := ⌈x − y⌉ : ℤ`; then `x ≤ y + n` and `y + n < x + 1` (`Int.le_ceil`,
`Int.ceil_lt_add_one`), and `p (y + n·1) = p y` by `Function.Periodic.int_mul`.
Hence `p y = p x` for every `y`, i.e. `p` is constant.

## Theorem A (T3)

`F b = b * Φa + p b` with `p` 1-periodic, `p 1 = 0`.  `p = F − (· * Φa)` is convex on `J`
because subtracting a linear function preserves convexity (`ConvexOn.sub` with the
concave — indeed affine — map `b ↦ b * Φa`).  Lemma 1.1 makes `p` constant, and `p 1 = 0`
pins the constant at `0`.
