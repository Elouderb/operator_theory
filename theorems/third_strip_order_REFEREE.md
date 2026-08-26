# Adversarial referee report — `theorems/third_strip_order.md`

**Referee:** opus-referee-strip3order · **Card:** 4561ae2f · **Date:** 2026-08-26
**Mandate:** try to break the results. Nothing below is written to praise the file.
**Numerics:** `scratch/ref_s3o_*.py`, mpmath at 40 dps, reusing the `Koenigs` harness of
`tests/test_third_strip.py` (`psi'` computed analytically as in `tests/test_third_strip_order.py`).

Verdicts: **HOLDS** / **HOLDS WITH FIX** (statement true, proof or wording defective) / **BROKEN**.

---

## 1. Lemma 1.2 and Corollary 1.3 (lines 67–86) — HOLDS WITH FIX (minor)

**Re-derivation.** By definition `f_{q,a}(y)=Phi_q^{-1}(y Phi_q(a))`, i.e. `Phi_q(f(y)) = y Phi_q(a)`.
Put `y = T(h-1)`; (R3) gives `f(T(h-1)) = T(h)`, hence `Phi_q(T(h)) = Phi_q(a) T(h-1)`. **The shift
direction in (1.2) is correct**, and it is the only one available: `Phi_q(T(h)) = Phi_q(a) T(h+1)` is
false. Numerical control (`ref_s3o_1.py`): the stated identity and its twice-differentiated form hold
to `1e-42` at three `(q,a,h)` points, while the reversed shift gives residuals `0.24`, `0.044`, `0.064`.

**Domain.** The guard "for every `h` with `h-1 in I`" (line 70) is present and necessary; `I+1 ⊆ I`
does *not* give `I-1 ⊆ I`. Two consequences the file glosses:

1. For `1<a<a_+(q)` the domain of `T_q` is `(h_min, ∞)`, so (1.2) transports information only on
   `(h_min+1, ∞)`. On the leftmost unit interval `(h_min, h_min+1]` Lemma 1.2 says **nothing**, yet
   Thm. 4.1(3) (line 236) and Thm. 3.1 (line 165) both assert the conclusion for `Phi_q∘T` "on the
   whole domain".
   *Fix (one line, no loss):* on that interval argue directly —
   `(Phi_q∘T)'' = Phi_q''(T) T'^2 + Phi_q'(T) T''` with `Phi_q''<0`, `Phi_q'>0`, so `T''<0 ⇒
   (Phi_q∘T)''<0`. (For `a<1` nothing is needed: the domain is all of `R`.) Note the *converse*
   composition is not free — `Phi_q` is concave, so `T` convex does **not** give `Phi_q∘T` convex
   pointwise; there Lemma 1.2 is doing real work and the unit shift is unavoidable.
2. Cor. 1.3's slogan "*every* question of this file has the same answer in coordinate (i) and (ii)"
   (line 82) is true for shift-invariant axioms (whole domain, eventual, "some interval of length
   `>1`"), and false for an axiom pinned to a *named* interval — e.g. Hooshmand's "`T'` monotone on
   `(-1,0)`" (`third_strip.md` §7.1) becomes an axiom on `(0,1)` in the other coordinate. No result of
   this file rests on that, but the word "every" should read "every *shift-invariant*".

**Verdict: HOLDS WITH FIX.** The identity, the shift direction and the `p`-convexity transfer are correct.

---

## 2. Prop. 2.1 (flow) and Prop. 2.2 (transport identity), lines 88–110 — HOLDS

**Independent derivation.** `psi(T)=sigma e^u` (Lemma 1.1) `=> psi'(T)T' = u' sigma e^u = u' psi(T)`, so
`T' = u' eta(T)`; differentiating once more, `T'' = u'' eta(T) + u' eta'(T) T' = eta(T)[u'^2 eta'(T) + u'']`.
Exactly the boxed (2.3). With `p ≡ 0`, `u' = l`, `u'' = 0`: `T_q' = l eta(T_q)`, `T_q'' = l^2 (eta eta')(T_q)` —
(2.1)–(2.2). The generator equation follows from differentiating (S): `psi'(f)f' = lam psi'`, hence
`eta(f) = lam psi /(lam psi'/f') = f' eta`. **`T_q` really is the flow of the autonomous field `V = l psi/psi'`.**

**Numerics** (`ref_s3o_1.py`, mpmath 40 dps, three points `(q,a,h) = (0.5,0.8,0.37), (0.75,1.2,1.3),
(0.25,0.9,-1.1)`, the last two with a perturbed `T_[p]`, `p = eps(cos 2 pi h - 1)`):

| residual | (0.5,0.8,0.37) | (0.75,1.2,1.3) | (0.25,0.9,-1.1) |
|---|---|---|---|
| `T_q' - l eta(T_q)` | `3e-39` | `7e-39` | `3e-41` |
| `T_q'' - l^2 eta eta'` | `4e-39` | `5e-39` | `4e-40` |
| `T' - u' eta(T)` (perturbed) | `6e-40` | `5e-39` | `3e-39` |
| **`T'' - eta(T)[u'^2 eta'(T)+u'']`** | **`1e-39`** | **`4e-39`** | **`3e-39`** |
| `eta(f) - f' eta` | `7e-43` | `0` | `0` |
| `u'-(l+p')`, `u''-p''` | `0`,`0` | `0`,`9e-42` | `6e-42`,`2e-41` |

All far inside the requested `1e-12`. **Verdict: HOLDS** (both propositions, and the sign conventions).

---

## 3. Corollary 2.3(1) (line 116) — BROKEN (sub-claim "strictly"; conclusion unaffected downstream)

The proof asserts: *"The set `{u'=0}` has empty interior: on an interval where `u' ≡ 0` one would have
`p' ≡ -l ≠ 0`, contradicting `∫_0^1 p' = 0` for the 1-periodic `p`."* (lines 125–127)

**This is a non sequitur.** `∫_0^1 p' = p(1)-p(0) = 0` forbids `p' ≡ -l` on an interval of length **1**, not on
a short one. Explicit counterexample: pick any 1-periodic `C^2` `p` with `p(0)=0` and `p' ≡ -l` on `[0,1/10]`
(compensate on `[1/10,1]` so that `∫_0^1 p' = 0`). Then on `J' = [0,1/10]`: `u' ≡ 0`, `u'' ≡ 0`, `u` is
convex (affine) there, and (2.3) gives `T'' ≡ 0` — `T` is **affine** on `J'`, not strictly convex. The
hypotheses of Cor. 2.3(1) are all met.

**Fix.** State it as: `u` convex on `J'` `=>` `sigma T'' ≥ 0` on `J'` (i.e. `T` convex/concave), *strictly*
at every `h` with `u'(h) ≠ 0` or `u''(h) > 0`; and *strictly convex on `J'`* whenever `|J'| ≥ 1`, since then
`u' ≡ 0` on `J'` is genuinely excluded by `∫_0^1 p' = 0`. Nothing downstream uses the false step: Thm. 4.1
proves strictness directly from `Q > 0` for `eps < eps_*`.

---

## 4. Theorem 3.1 (lines 156–172, the case `a > 1`) — HOLDS

`eta(f) = f' eta` differentiated gives `eta'(f)f' = f'' eta + f' eta'`, i.e. `eta'(y_{n+1}) - eta'(y_n) =
(f''/f')(y_n) eta(y_n)` — Lemma 3.0, correct, and `eta'(L)=1` (from `psi(L)=0`, `psi'(L)=1`, `psi''(L)` finite).
For `a>1` the orbit stays in `(0,L)` (`f` increasing, `f(y)>y` there), `eta<0`, `f'>0`, `f''>0` on **all** of
`X` (`third_strip.md` Lemma 1.1 — so "is `f''` of definite sign on `(0,L)`?" **yes**, on the whole half-line,
no extra hypothesis needed), so every `delta_n < 0` and `eta' = 1 - sum delta_n ≥ 1 + |delta_0| > 1`. `L` is
the *attracting* fixed point, `(0,L) ⊂ J = (0,L_2)`, and the range of `T_q` is exactly `(0,L)` by Prop. 2.5(4)
of `third_strip.md`. Hence `T_q'' = l^2 eta eta' < 0` on the whole domain. **The telescoping, the signs and
the domain are all correct.**

*Independent numerics* (`ref_s3o_7.py`, series-free backward recursion `eta'(f^{-1}z) = eta'(z) -
(f''/f')(f^{-1}z) eta(f^{-1}z)` started at `L - 1e-12`, 60 dps): at `(0.5,1.15), (0.75,1.2), (0.25,1.05),
(0.5,1.18)`, `eta'` increases monotonically from `1` at `L` to `3.10, 2.27, 3.66, 7.87` as `y ↓ 0`;
`min eta' = 1`, attained only in the limit `y → L`. So `m = 1` in the table of §8 is right, and it is an
infimum, not a minimum.

**Verdict: HOLDS.** This is the strongest result in the file and the "upgrade to PROVED" of
`third_strip.md` §7.1 is legitimate.

---

## 5. Prop. 3.4(2) / Prop. 3.2(3) / Rem. 3.5 / Q1 (lines 199–213, 233, 519–526) — **BROKEN**

This is the central defect of the file, and it is not a labelling issue: the [NUMERICAL] statement is **false**,
not merely unproved.

**Claim under attack (line 202–205).** *"`lim_{y→∞} eta'(y) = 1/gamma = ln kappa/ln lam ∈ (0,1)`, and `eta'` is
strictly decreasing on `(L,∞)` from `eta'(L)=1` to `1/gamma`; hence `m = inf eta' = 1/gamma > 0` and `T_q` is
strictly convex on all of `R`."*

**What is actually true.** Two facts, both from the file's own Lemma 3.0 read backwards:
`eta'(f^{-1}z) = eta'(z) - (f''/f')(f^{-1}z) eta(f^{-1}z)`, so for `a<1` (`eta>0`, `f''>0`) **`eta'` is strictly
decreasing along every backward orbit** and converges (the increments decay like `kappa^n`). But the limit
**depends on the orbit**: `eta'` is asymptotically *periodic in `ln y` with period `|ln kappa|`*, i.e.
`eta'(y) = R(ln y) + o(1)` with `R` non-constant. `lim_{y→∞} eta'(y)` **does not exist**.

*Why, structurally.* Rem. 3.5's own expansion `f(y) = kappa y - (q/(1-q)) ln y + O(1)` has a linearizer at
infinity `sigma(y) = y + A ln y + B + o(1)`, `A = (q/(1-q))/(1-kappa)`, `sigma(f) = kappa sigma`. Then
`Psi := psi ∘ sigma^{-1}` obeys `Psi(kappa w) = lam Psi(w)`, whose general solution is
`Psi(w) = w^gamma Pi(ln w)` with `kappa^gamma = lam` **and `Pi` an arbitrary `|ln kappa|`-periodic factor**.
Regular variation `psi ~ C y^gamma` — the hypothesis Rem. 3.5 says is "the missing ingredient" — is precisely
the assertion `Pi ≡ const`, and **it is false here**: `psi` at infinity carries a Koenigs wobble, exactly the
phenomenon this file documents in `h`. So Q1 as posed ("identify `inf eta' = ln kappa/ln lam`") asks for a
proof of a false statement.

**Numerics** (`ref_s3o_9.py`–`ref_s3o_12.py`; two mutually independent methods agreeing to `1e-30`:
(i) the series-free backward recursion above, started at `L+x_0` with `eta = x_0 + O(x_0^2)`, `eta' = 1 + O(x_0)`,
and never evaluating `f` at a large argument; (ii) the `Koenigs` harness of `tests/test_third_strip.py`
(Schröder series + forward orbit) with `eta' = d/dy (psi/psi')`. Stable under `dps ∈ {60,120}`,
`x_0 ∈ {1e-20,…,1e-40}`, `y_max ∈ {1e30,1e60,1e100}`.)

Sweeping the starting phase over one period of `ln y`:

| `(q,a)` | `ln kappa/ln lam` | `min R` | `max R` | mean of `R` | amplitude/mean |
|---|---|---|---|---|---|
| `(0.25,0.9)` | `0.280909378728` | `0.280909378728` | `0.280909378728` | `= m` | `< 1e-14` |
| `(0.5,0.8)` | `0.390066935106` | `0.39005248` | `0.39008139` | `= m` (10 digits) | `3.7e-5` |
| `(0.75,0.9)` | `0.266639735987` | `0.26600851` | `0.26727101` | `= m` (10 digits) | `2.4e-3` |
| `(0.9,0.95)` | `0.233613409389` | `0.22303266` | `0.24423207` | `= m` (10 digits) | `4.5e-2` |
| `(0.95,0.98)` | `0.14641861` | `0.12935469` | `0.16367803` | `= m` | `1.2e-1` |
| `(0.99,0.995)` | `0.13110836` | `0.07280603` | `0.19444144` | `= m` | `4.6e-1` |
| **`(0.99,0.999)`** | `0.022373691` | **`-0.004875`** | `0.051147` | `= m` | `1.25` |
| `(0.999,0.9995)` | `0.091216623` | `0.0098644` | `0.19886124` | `= m` | `1.04` |

So: `ln kappa/ln lam` is the **mean** of the asymptotic wobble, not its limit and not its infimum;
`m = inf eta' < ln kappa/ln lam` strictly whenever the wobble is non-trivial; and **`m` can be negative.**

**Hard counterexample.** At `(q,a) = (0.99, 0.999)` (in regime (A): `e_q = 0.990049 < a < 1`):
`eta'(6686.7) = -7.39e-4 < 0`, and on the deeper orbit `eta'(5.4e11) = -4.268782013e-3`; the backward
recursion and the `Koenigs` harness agree there to `2.6e-30` relative (`ref_s3o_12.py`). Feeding this through
(2.2), `T_q'' = l^2 eta eta'` with `eta > 0`, and computing `T_q''` **directly** by numerical differentiation
of `psi^{-1}(lam^h psi(1))` (`ref_s3o_13.py`):

| `h` | `-4.061` | `-1.939` | `-8.8447` | `-10.685` | `-172.815` |
|---|---|---|---|---|---|
| `T_q(h)` | `1e3` | `10` | `6686.7` | `1e4` | `5.4e11` |
| `T_q''(h)` | `+138.6` | `+177.0` | **`-5.635`** | `+143.4` | **`-7.63e8`** |

**`T_q(a,·)` is not convex on `R` for `e_q < a < 1`.** The sign of `T_q''` oscillates at large negative `h`.

**Consequences that must be written into the file.**
1. Prop. 3.4(2) (line 202) is **false as stated** — not "NUMERICAL". Replace by: *`eta'` is strictly
   decreasing along each backward orbit; `eta'(y) - R(ln y) → 0` with `R` `|ln kappa|`-periodic whose mean is
   `ln kappa/ln lam`; `m = inf eta' = min R < ln kappa/ln lam`, and `m > 0` is **open** (numerically true for
   `q ≤ 0.9`, numerically **false** at `(0.99,0.999)`).*
2. The §9 table row "`T_q` convex on **all** of `R` for `e_q<a<1` — NUMERICAL" (line 496) must become
   **FALSE in general**; true on `[B,∞)` (Prop. 3.2(2), which is proved and untouched), and true globally
   only on the sub-region of regime (A) where `min R > 0`.
3. **Theorem 4.1 for `a<1` is worse off than the file says.** It is not "PROVED modulo `m>0`" with `m`
   identified; the standing hypothesis `m > 0` **fails somewhere in regime (A)**, so the impostor family is
   genuinely empty there (`eps_* ≤ 0`). The honest statement: *for every `(q,a)` with `inf eta' > 0` — a
   non-empty, numerically verified but uncharacterised sub-region — the window is
   `eps_* = m l^2/(4 pi sqrt(pi^2+m^2 l^2))` with `m = inf eta'`, which is **strictly smaller** than the value
   `ln kappa/ln lam` used in `tests/test_third_strip_order.py` and in the §8 table.*
   (The test's `m = log(Phi(q,a)/(1-q))/l` at line 57 of the test file is therefore an over-estimate of `m`;
   at the eight tested pairs the over-estimate is `≤ 2.4e-3` relative, which is why group 6 still passes.)
4. Rem. 3.5 and Q1 must be rewritten: regular variation of `psi` at `∞` is **false**, so it cannot be the
   missing ingredient. The real open question is the *amplitude of the periodic factor `Pi`*, and the right
   target theorem is `min R > 0` on a specified sub-region — plus the observation that `mean R = ln kappa/ln lam`
   (verified to 10 digits at every pair tested), which is a clean new conjecture in its own right.
5. §7.3 ("the constant `m` for `a<1` equals `ln kappa/ln lam`", line 424) inherits the same correction.

**Verdict: BROKEN.** Everything the file marks PROVED survives; what breaks is the identification of `m`, the
global-convexity claim for `a<1`, the unconditional-looking use of `m = ln kappa/ln lam` in §4/§8, and Q1.

---

## 6. Theorem 4.1, the impostor (lines 227–258)

### 6.1 Does `T_eps` solve (R3)? — HOLDS

Yes, and for the reason the file gives, though the file never states it as the mechanism: multiplying the
*Koenigs image* by a 1-periodic positive factor commutes with (S)-conjugated translation. Explicitly
`psi(T_eps(h)) = lam^h e^{p(h)} psi(1)`, so `psi(T_eps(h+1)) = lam^{h+1} e^{p(h+1)} psi(1) =
lam · psi(T_eps(h)) = psi(f(T_eps(h)))` **because `p(h+1)=p(h)`**, and `psi` is injective on `J`.
`T_eps(0)=1` needs `p(0)=0` (true: `cos 0 - 1 = 0`), and then `T_eps(1) = psi^{-1}(lam psi(1)) =
psi^{-1}(psi(f(1))) = a`. Note what does **not** work: multiplying `psi` itself by a periodic factor of `y`
(that changes `f`); the periodic factor must sit in `h`. The file's phrasing is correct.
Integer agreement (2) and `T_eps ≠ T_q` (4) are immediate. The domain claim in (1) is right: `p_eps ≤ 0` so
`|lam^h e^{p} psi(1)| ≤ lam^h |psi(1)|`, and the `a>1` constraint of Prop. 2.5(4) is an upper bound on that
modulus. *Numerics:* `ref_s3o_1.py` recovers the defect `p` to `1e-40` and verifies (R3) for `T_eps`.

### 6.2 The derivation of `eps_*` (lines 248–256) — HOLDS (every inequality checked)

Line by line, with `sigma T'' > 0 <=> Q := u'' + u'^2 eta'(T) > 0` from (2.3) and `sign eta(T) = sigma`:

1. `eta'(T_eps(h)) ≥ m > 0` on the range — legitimate **provided** `m` is the infimum over the component of
   `J\{L}` in which `T_eps` lives, which is the file's definition (line 222–224); the range of `T_eps` is in
   the same component as that of `T_q` because `sign psi(T) = sigma` (Lemma 1.1). Correct.
2. `(l+p')^2 ≥ 0`, so `(l+p')^2 eta' ≥ m (l+p')^2 = m l^2 + 2 m l p' + m p'^2`. Correct (multiplying a
   *nonnegative* quantity by `eta' ≥ m`).
3. Dropping `m p'^2 ≥ 0`. Correct, and this is the only slack besides step 1.
4. `p' = -2 pi eps sin θ`, `p'' = -4 pi^2 eps cos θ` with `θ = 2 pi h`. Correct.
   `Q ≥ m l^2 - 4 pi^2 eps cos θ - 4 pi m l eps sin θ`. Matches line 252.
5. `A cos θ + B sin θ ≤ sqrt(A^2+B^2)` with `A = 4 pi^2 eps`, `B = 4 pi m l eps`:
   `A^2+B^2 = 16 pi^2 eps^2 (pi^2 + m^2 l^2)`, so the subtracted term is at most
   `4 pi eps sqrt(pi^2+m^2 l^2)` (`eps>0`). Hence `Q ≥ m l^2 - 4 pi eps sqrt(pi^2+m^2 l^2) ≥ 0` exactly when
   `eps ≤ eps_* = m l^2 / (4 pi sqrt(pi^2+m^2 l^2))`. **Correct, including that `B<0` is harmless.**

Ancillary checks: `eps_*` is strictly **increasing** in `m` (`d/dm [m/sqrt(pi^2+m^2l^2)] = pi^2/(...)^{3/2} > 0`),
so using the lower bound `m ≥ 1` for `a>1` (and `m ≥ 1` at `q=1`, §7.2) is the conservative direction — right.
Cor. 4.2: `m|l| ≤ pi sqrt3 => sqrt(pi^2+m^2l^2) ≤ 2 pi => eps_* ≥ m l^2/(8 pi^2)`. Correct.
Cor. 4.3: `a ↑ a_+ => l → 0 => sqrt(pi^2+m^2l^2) → pi => eps_* ~ m l^2/(4 pi^2)`. Correct (and only `a>1`
is relevant to that limit, where `m=1`).

### 6.3 `m > 0`: what is proved and what is not (lines 222–227) — labelling HOLDS for `a>1`, **fails for `a<1`**

For `1<a<a_+(q)`, `m ≥ 1` is Theorem 3.1 — genuinely PROVED, so Thm. 4.1 is unconditional there. **Correct.**
For `e_q<a<1` the file writes "PROVED modulo `m>0`, i.e. NUMERICAL as stated" (lines 8, 227, 497) — the
*conditional labelling is right*, but as §5 above shows the condition is not merely unproved, it is **false at
`(0.99,0.999)`**. The file must say so; "NUMERICAL" reads as "true, just not proved", and here that is wrong.

---

## 7. Theorem 5.1 (lines 271–302) — HOLDS; Remark 5.3 (line 313) — BROKEN

**The flow claim is correct** (§2 above): differentiating `psi(T_q(h)) = lam^h psi(1)` gives
`T_q' = l psi(T_q)/psi'(T_q) = V(T_q)`, an autonomous ODE, so `T_q` is a flow. Verified symbolically and to
`1e-39` numerically.

**The rigid sign pattern does *not* need sign information on all derivatives of `eta`, and the proof does not
use any.** The statement is *eventual* — `for all h ≥ B_k` — and the proof runs entirely through the local
expansion `G = psi^{-1}(w) = L + sum_j g_j w^j` near `w=0`, i.e. near `h = +∞`. Re-checked line by line:

* `T_eps - L = sum_j g_j sigma^j e^{ju}` valid once `e^{u(h)} ≤ e^{l h + c} ≤ r/2` — correct, using `p_eps ≤ 0`.
* Faà di Bruno: `(d/dh)^{k+1} e^{ju} = e^{ju} B_{k+1}(ju',…,ju^{(k+1)})`, and the unique term free of
  `u^{(i)}, i ≥ 2`, is `(ju')^{k+1}` — correct. With `u' = l + p'`, `|p^{(i)}| ≤ (2 pi)^i eps`, the remainder
  is `eps R_{j,k}` with `|R_{j,k}| ≤ C_k j^{k+1}` for `eps ≤ 1` — correct (in fact `j^k` suffices, since the
  all-singleton term is the only one of `j`-degree `k+1`).
* The tail bound `|E(h)| ≤ e^{u} sum_{j≥2}|g_j|(r/2)^{j-2}(|j l|^{k+1}+C_k j^{k+1})`, finite because
  multiplying by `j^{k+1}` does not change the radius of convergence — correct.
* `B_k` chosen from `e^{l B_k + c} D_k ≤ |l|^{k+1}/4`, independent of `eps` because `D_k` is uniform in
  `eps ∈ (0,1]` — correct; then `eps_k ≤ min{1, |l|^{k+1}/(4 C_k)}` handles the `j=1` remainder. The bracket
  stays within `|l|^{k+1}/2` of `l^{k+1}`. **Sound.**
* `eps = 0` recovers `T_q`, so the two really do have the same eventual sign pattern. Sound.

**Numerics for the window scaling** (`ref_s3o_16.py`, `mpmath.diff` at order `k+1`, six heights
`h ∈ {3, 3.3, 3.7, 4.15, 5, 6.5}`; the test file's own `dn` central differences with `h=1/8` are only
`O(h^2)`-accurate at order 4, so I re-did it with exact-arithmetic differentiation):

| `(q,a)` | `k` | base `(|l|/2 pi)^{k+1}` | `0.25x` | `1x` | `2x` | `4x` |
|---|---|---|---|---|---|---|
| `(0.5,0.8)` | 1 / **2** / 3 | `5.04e-2` / **`1.13e-2`** / `2.54e-3` | KEEP | LOST | LOST | LOST |
| `(0.75,0.9)` | 1 / **2** / 3 | `1.03e-1` / **`3.31e-2`** / `1.06e-2` | KEEP | LOST | LOST | LOST |
| `(0.5,1.15)` | 1 / **2** / 3 | `1.41e-3` / **`5.27e-5`** / `1.98e-6` | KEEP | KEEP | LOST | LOST |
| `(0.75,1.2)` | 1 / **2** / 3 | `8.36e-3` / **`7.65e-4`** / `6.99e-5` | KEEP | KEEP | LOST | LOST |

The threshold sits at the same multiple of `(|l|/2pi)^{k+1}` (between `0.25x` and `2x`) for `k = 1,2,3` at each
pair: **the `(|ln lam|/2 pi)^{k+1}` scaling claim (line 484) is confirmed at `k=2`** and at `k=1,3`. Note the
file's own bracket ("keeps at `1/4`, loses at `4x`", line 484, and `16 eps_k` in `t07`) is *loose*: the sign is
already lost at `1x` for `a<1`. Not an error, but the tests' `dn(...)` at order 4 with step `1/8` is a weak
instrument and should be replaced by `mpmath.diff`.

**Remark 5.3 (line 313) is false as written:** *"By Prop. 2.1 the regular strip is the flow of a vector field,
so `T_q^{(k+1)}` is a fixed **nonvanishing** function of the phase point."* It is a fixed function of the phase
point — `T_q^{(k+1)} = W_k(T_q)` with `W_k = (V d/dy)^k V` — but **nonvanishing is exactly what is not known**.
Already `W_1 = l^2 eta eta'` vanishes wherever `eta' = 0`, which by §5 above **does happen** for `e_q<a<1`
(at `(0.99,0.999)`, `eta'` has zeros around `y ≈ 6.7e3`). The correct statement is the local one the proof
actually uses: *near `L`, `T_q^{(k+1)} ~ sigma l^{k+1} e^{u}` is nonvanishing with the rigid sign.*
Same overstatement in the §5 preamble (line 268) — there it is hedged by "near `L`" and is fine.

**Verdict: Theorem 5.1 HOLDS** (and its `a<1` half does **not** inherit the `m>0` problem, since it never
uses `m`). **Remark 5.3 BROKEN** (one word: delete "nonvanishing", or restrict to a neighbourhood of `L`).

---

## 8. Cor. 5.2, Prop. 6.1, Prop. 3.4(1), §7.2 — spot-checks

* **Cor. 5.2 (line 304) — HOLDS.** Trivially: `eps < min_{k≤K} eps_k` and `B ≥ max_{k≤K} B_k`. The honest
  admission that only `K=∞` with a uniform threshold could bite is correct, and Q3 is the right question.
  (My `ref_s3o_16.py` data show the thresholds shrink geometrically, so `∩_k (0,eps_k) = ∅` is plausible —
  but *the windows are for the single profile `cos 2 pi h`*; Q3 as posed quantifies over all defects, where
  no such geometric decay has been shown. Worth stating.)
* **Prop. 6.1 (line 369) — HOLDS.** `u' = l - 2 pi eps sin 2 pi h < 0` for all `h` iff `2 pi eps < |l|`, which
  is the stated `0 < eps < |l|/2 pi`. `T_eps ≠ T_q` and `u` is `0`-concave, so order `0` does not select in the
  Koenigs coordinate; with `third_strip.md` Thm. 3.1 (order `1` does select, on one interval of length `>1`)
  the "exactly `1`" claim is right. §6.2's degree computation (`Δ^0 g ≡ ln lam ≠ 0`, `Δ^1 g ≡ 0`) is correct
  under `deformed_factorial.md` Def. 0.4.
* **Prop. 3.4(1) (line 207) — HOLDS WITH FIX (one line missing).** `f' = Phi_q(a)/Phi_q'(f) < Phi_q(a)/(1-q)
  = kappa` since `Phi_q' > 1-q`; `kappa < 1` iff `Phi_q(a) < Phi_q(1) = 1-q` iff `a<1`; `kappa>0` iff `a>e_q`.
  `|eta(f)| = f'|eta| < kappa|eta|` and `eta(f^{-n}y) > kappa^{-n} eta(y)` follow. **But** "hence
  `eta(y) → +∞` as `y → ∞`" is stated for the *continuum* and proved only along one backward orbit. Fix:
  for `y ∈ [f^{-n}(y_0), f^{-(n+1)}(y_0))` write `eta(y) = eta(f^n y)/(f^n)'(y) > kappa^{-n} min_{[y_0,
  f^{-1}y_0]} eta`, and that minimum is positive by compactness. One line, no new ingredient.
* **§7.2, `q=1` (lines 405–415) — HOLDS.** `f(y)=a^y` is real-analytic, increasing, `f''=a^y (ln a)^2>0`
  everywhere; `a^L=L` gives `lam = L ln a = ln L ∈ (0,1)` for `L ∈ (1,e)`; `sigma=-1` since `1<L`. So Thm. 3.1
  transfers verbatim (concavity on the whole domain, which here is `(-2,∞)`: `psi(y) → psi(0)/lam` as
  `y → -∞`, so `h_min = h_0 - 1 = -2`), and Thm. 4.1 applies with `m ≥ 1`, giving the quoted window
  `(ln lam)^2/(4 pi sqrt(pi^2+(ln lam)^2))` — correct, since `eps_*` increases in `m` so `m=1` is the safe
  substitution. `§7.2` is **unaffected by the `m` defect of §5 above**, which is an `a<1` phenomenon and
  `a<1` is empty at `q=1` (as the file itself notes in §7.3).

---

## 9. Label audit (§ status block lines 3–11 and the §9 table, lines 486–503)

| statement | file's tag | referee |
|---|---|---|
| Lemma 1.1 | PROVED | **PROVED** |
| Lemma 1.2 / Cor. 1.3 | PROVED | **PROVED**, with the two domain caveats of §1 above (wording) |
| Prop. 2.1, Prop. 2.2 | PROVED | **PROVED** |
| Cor. 2.3 | PROVED | **PROVED except the word "strictly"** in (1) (§3 above); also delete the parenthetical "conjecturally always" on line 114 — it is now refuted |
| Lemma 3.0 | PROVED | **PROVED** |
| **Thm. 3.1** (`a>1`, global concavity) | PROVED | **PROVED** — the strongest claim in the file, and correctly labelled |
| Prop. 3.2(1),(2) | PROVED | **PROVED** |
| Prop. 3.2(3)+3.4(2): `T_q` convex on all of `R`, `eta' → ln kappa/ln lam` | NUMERICAL | **FALSE** (counterexample `(0.99,0.999)`); the limit does not exist, and global convexity fails |
| Lemma 3.3 | PROVED | **PROVED** (differentiate (R3) twice; note it needs `T ∈ C^2`, which is stated) |
| Prop. 3.4(1) | PROVED | **PROVED** modulo the one-line gap in "`eta → ∞`" (§8) |
| **Thm. 4.1**, `1<a<a_+(q)` | PROVED | **PROVED** |
| Thm. 4.1, `e_q<a<1` | "PROVED modulo `m>0`, i.e. NUMERICAL" | **CONDITIONAL, and the condition is known to fail somewhere in regime (A)** — must be restated as "on the sub-region where `inf eta' > 0`", with `m` = that infimum, *not* `ln kappa/ln lam` |
| Cor. 4.2, Cor. 4.3 | PROVED | **PROVED** |
| **Thm. 5.1** + Cor. 5.2 | PROVED | **PROVED** |
| Prop. 6.1 | PROVED | **PROVED** |
| §7.2 (Szekeres, `q=1`) | PROVED | **PROVED** |
| window scaling `(|ln lam|/2 pi)^{k+1}`; `eps_*` sharp within `4` | NUMERICAL | scaling **confirmed** at `k=1,2,3`; sharpness claim **see §10 below** |

**Propagation rule violated in exactly one place.** The NUMERICAL Prop. 3.4(2) sits upstream of: Thm. 4.1 for
`a<1` (correctly flagged), §7.3 (correctly flagged), *and* the §8 group-6 table + `tests/test_third_strip_order.py`
line 57, where `m = ln kappa/ln lam` is used as if it were `inf eta'` **without any flag**. Since that value is
now known to *exceed* `inf eta'`, the tabulated `eps_*` for the four `a<1` pairs are **upper** estimates of the
window the theorem actually licenses. That must be marked.

---

## 10. Sharpness of the window (§8 group 6, lines 462–480) — HOLDS WITH FIX (the evidence is drawn from the wrong part of the domain)

**What the file does.** `tests/test_third_strip_order.py` `setup()` builds the grid `base = [i/6 : i = -12..30]`,
i.e. `h ∈ [-2,5]`, and `t06` maximises `-sigma T_eps''` over it at `eps_*` and `4 eps_*`. From "OK at `eps_*`,
fails at `4 eps_*`" the file concludes (line 479) *"the true global threshold lies in `[eps_*, 4 eps_*]`: the
window of Theorem 4.1 is sharp within a factor 4."*

**Why the evidence is misplaced.** The estimate of Thm. 4.1 is saturated where `eta'(T_eps(h)) ≈ m`, i.e. at
the far end of the range: `h → -∞` for `a<1` (`T → ∞`) and `h → +∞` for `a>1` (`T → L`). For `a<1` the grid
stops at `h = -2`, where `eta'` is still far above `m` — so the `a<1` rows measure a *local*, not a global,
threshold. (For `a>1` the grid does reach the saturating end, `h = 5`, so those rows are fair.)

**Re-run over the saturating region** (`ref_s3o_15.py`; the sign of `sigma T''` is the sign of
`Q(h) = p'' + (l+p')^2 eta'(T_eps(h))`; windows `h ∈ [-13,-12]` and `[-2,5]` for `a<1`, `h ∈ [4,5]` and
`[h_min+0.05, 3]` for `a>1`; step `1/40`):

| `(q,a)` | `eps_*` | `min Q` at `eps_*` | at `1.05 eps_*` | at `1.2 eps_*` | at `4 eps_*` | worst `h` |
|---|---|---|---|---|---|---|
| `(0.5,0.8)` | `1.936e-2` | `+9.77e-4` OK | `-3.78e-2` **fails** | `-1.54e-1` | `-2.32` | `-12.03` |
| `(0.75,0.9)` | `2.710e-2` | `+1.83e-3` OK | `-5.24e-2` **fails** | `-2.15e-1` | `-3.25` | `-12.03` |
| `(0.5,1.15)` | `1.402e-3` | `+8.22e-3` OK | `+5.45e-3` OK | `-2.86e-3` **fails** | `-1.58e-1` | `+4.98` |
| `(0.75,1.2)` | `8.225e-3` | `+4.44e-3` OK | `-1.21e-2` **fails** | `-6.16e-2` | `-0.985` | `+4.98` |

**The true global threshold is in `[eps_*, 1.05 eps_*]` (three pairs) or `[1.05 eps_*, 1.2 eps_*]` (one).** So
the window is not "sharp within a factor 4" — it is sharp within **5%**, essentially saturated, exactly as the
derivation predicts (the only slack is the discarded `m p'^2` term, which is `O(eps^2)`). The file's
conclusion is *true but far too weak*, and the stated reason for it is not supported by the grid used.
**Fix:** extend the `a<1` grid to `h ≈ -13` (or state the bracket as a local one), and upgrade the claim to
"sharp within 5%". Q2 of §10 should be re-aimed accordingly: the interesting question is no longer "is the
factor 4 improvable" but "is `eps_*` exactly the threshold in the limit `h → ∓∞`".

*Caveat carried from §5:* the `eps_*` used above is the file's, computed with `m = ln kappa/ln lam`, which
**over-estimates** `inf eta'`. At `(0.75,0.9)` the over-estimate is `6.3e-4`, worth `Δm·l^2 ≈ 2.6e-3` in `Q`,
against a margin of only `+1.8e-3` at `h ≈ -12` — see §11.

---

## 11. Does the `m` over-estimate actually break the tabulated windows? — No, but only just

`eta'(T(h))` is asymptotically **1-periodic in `h`** (one wobble period `|ln kappa|` in `ln y` corresponds to
`Δh = 1`, since `ln T(h) ≈ h ln kappa + const`), so it phase-locks with `p_eps = eps(cos 2 pi h - 1)` and
`min_h Q` converges to a constant as `h → -∞`. Pushing the scan out (`ref_s3o_17.py`, `eps = eps_*` as the file
computes it):

| `(q,a)` | `min Q` on `[-3,-2]` | `[-13,-12]` | `[-25,-24]` | `[-40,-39]` | `[-70,-69]` |
|---|---|---|---|---|---|
| `(0.75,0.9)` | `0.4898` | `1.83e-3` | `5.70e-4` | `5.68e-4` | `5.68e-4` |
| `(0.5,0.8)` | `0.2200` | `9.77e-4` | `2.27e-4` | `2.26e-4` | `2.26e-4` |
| `(0.5,0.72)` | `0.1789` | `4.92e-3` | `4.90e-3` | `4.90e-3` | `4.90e-3` |
| `(0.25,0.9)` | `0.1007` | `1.02e-2` | `1.33e-3` | `2.10e-4` | `8.16e-5` |

All limits positive: **at the four `a<1` pairs the group-6 conclusion survives on the whole domain**, with
margins `1e-4`–`5e-3` against a scale `m l^2 ≈ 0.8–1.7`, i.e. `10^{-4}` relative. The `1e-4`–`1e-3` margins
are *smaller than the `m` over-estimate at some pairs*, so this is luck, not a proof; the file should quote the
window with `m = inf eta'` and not with `ln kappa/ln lam`.

---

## 12. Must-fix list

1. **Prop. 3.4(2) / Rem. 3.5 / Q1 / §7.3 / §9 table (lines 202–213, 424, 496, 519–526).** `eta'` does **not**
   converge at `∞`; `psi` is **not** regularly varying there; `ln kappa/ln lam` is the **mean** of a periodic
   asymptotic profile, and `inf eta'` is strictly smaller and **can be negative** (`(0.99,0.999)`). Rewrite;
   downgrade "convex on all of `R` for `a<1`" from NUMERICAL to **FALSE in general**; restate Thm. 4.1's `a<1`
   half as conditional on `inf eta' > 0` over an *uncharacterised* sub-region.
2. **Cor. 2.3(1) (lines 116–127).** Delete the false "empty interior" argument or add `|J'| ≥ 1`; keep only
   "`sigma T'' ≥ 0`, strict where `u' ≠ 0` or `u'' > 0`". Delete "conjecturally always" on line 114.
3. **Rem. 5.3 (line 313).** "`T_q^{(k+1)}` is a fixed **nonvanishing** function of the phase point" is false
   (`W_1 = l^2 eta eta'` vanishes where `eta' = 0`, which occurs). Restrict to a neighbourhood of `L`.
4. **§8 group 6 / `tests/test_third_strip_order.py`.** (a) the `a<1` grid `h ∈ [-2,5]` never reaches the
   saturating region — extend to `h ≈ -13`; (b) with that, the window is sharp within **5%**, not a factor 4
   (line 479) — restate; (c) `m` at test line 57 is `ln kappa/ln lam`, which is an upper bound for `inf eta'`,
   not its value — flag it; (d) `dn(...)` (order-4 central differences, step `1/8`) is too crude for `t07`;
   use `mpmath.diff`.
5. **Lemma 1.2 / Cor. 1.3 (lines 67–86).** Add the `(h_min, h_min+1]` argument for `a>1` and restrict "every
   question" to *shift-invariant* axioms.
6. **Prop. 3.4(1) (line 207).** Add the one line taking `eta → ∞` from the orbit to the continuum.

## 13. Verdict — what may be cited as PROVED

The file's spine is sound and, in the `a>1` half, genuinely new and correct. **Citable as PROVED, without
qualification:** Lemma 1.1; Lemma 1.2 and Cor. 1.3 (with the domain wording fixed); Prop. 2.1 (the regular
strip is the flow of `V = ln lam · psi/psi'`, and `eta ∘ f = f' eta`); Prop. 2.2, the transport identity
`T'' = eta(T)[u'^2 eta'(T) + u'']`, verified to `1e-39`; Cor. 2.3 minus the word "strictly"; Lemma 3.0;
**Theorem 3.1** — `eta' ≥ 1 + (f''/f')|eta| > 1` on `(0,L)` and hence strict concavity of `T_q` on its entire
domain for `1<a<a_+(q)`, which does upgrade the numerics of `third_strip.md` §7.1 to a theorem; Prop. 3.2(1),(2)
and Lemma 3.3; Prop. 3.4(1); **Theorem 4.1 in the `a>1` half**, with `eps_* = m l^2/(4 pi sqrt(pi^2+m^2l^2))`,
`m=1` — the derivation is airtight and, per §10, essentially saturated rather than merely "within a factor 4";
Cors. 4.2–4.3; **Theorem 5.1 and Cor. 5.2** (no finite selecting order in the natural coordinates), whose proof
is local at `L` and touches none of the defective material; Prop. 6.1 and the §6 degree computation; and the
whole of §7.2 at `q=1` (Szekeres tetration is strictly concave, admits analytic concave impostors, and is
characterised by no finite-order convexity axiom). **Not citable:** the identification `inf eta' = ln kappa/ln lam`,
global convexity of `T_q` for `e_q<a<1`, Theorem 4.1 for `e_q<a<1` as an unconditional or even
"numerically-true" statement, Rem. 5.3's "nonvanishing", and the "sharp within a factor 4" phrasing. The
headline claim of the file — *no finite convexity order selects the third strip in its natural coordinates,
while order 1 in the Koenigs coordinate does* — **survives intact**, in both halves of the regime, because
Theorem 5.1's proof is purely local at the fixed point.
