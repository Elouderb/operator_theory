# Adversarial referee report — `theorems/inverse_structure.md` + `lean/Hyperops/Inverse.lean`

**Referee:** opus-referee-inverse · **Card:** be34ac36 · **Date:** 2026-08-26
**Method:** re-derivation of every displayed identity; independent numerics
(`scratch/ref_inv_*.py`, mpmath 30–40 dps, Koenigs harness imported from
`tests/test_third_strip.py`); Lean statement-vs-informal audit with `#print axioms`;
citation check by web search.
**Scoring:** HOLDS / HOLDS WITH FIX (statement true after a stated repair) / BROKEN.

---

## 0. Executive verdict

No theorem in the file is mathematically false as an *implication*. Five defects were found,
two of them substantive:

* **M1 (substantive, Thm 2.5).** The two endpoint limits `T_q(b,-1)→1/b` (q→0⁺) and
  `T_q(b,-1)→0` (q→1⁻) are asserted for one fixed `b`, but the regime-A window
  `(e_q, a_+(q))` shrinks to `(0,1)` as q→0⁺ and to `(1, e^{1/e})` as q→1⁻. **No single `b`
  admits both limits.** The "single closed form interpolates" sentence is true of the *formula*
  `(1-q)/Φ_q(b)` and false of `T_q(b,-1)` along a fixed `b`.
* **M2 (substantive, §5.5/§5.6/Cor 5.2).** The **[OPEN]** status of "does `r∈(1,2)` alone suffice
  to express `W`?" is **not open**: it is answered YES by an explicit two-line construction
  (§6 of this report). The parenthetical reason given ("`A_q` offers only sums `Φ_q a + Φ_q b`
  of generator values of elementary data") is a non-argument — that set of sums is all of `E`.
  Consequences: the first two rows of the §5.5 table understate the containment; `K_2 = K_3 =
  E(W)`, so `K_r` does not stratify below r=3 at all.
* **m3 (Thm 1.1).** The displayed closed forms for `e_q` and `ι_q` are `0/0` at `q=1`, yet the
  theorem is stated for `q∈(0,1]`.
* **m4 (Prop 3.3).** Labelled **[PROVED]** for all `r∈[0,1)`; what is proved concerns `r=0` only.
* **m5 (Lean).** Two silent hypothesis mismatches: `Hyperops.Inverse` proves everything over
  `0 < q ∧ q < 1` where the informal Thm 1.1 claims `q ∈ (0,1]`, and `M_zero` is stated only at
  the point `a`, not as the constancy of `m_0` (Cor 2.2's actual content). Neither is an error;
  both are weakenings that the summary §6 bullet "Formalized" does not disclose.

Everything else — Thms 1.2, 1.4, 2.1, 2.4, 2.6, 2.7, 3.2, 4.1, 4.2, 4.5, 5.1, 5.4, Cor 2.2,
Prop 2.3, Lemma 4.4, the rank-inverse rational formula, and the Bronstein et al. citation —
**HOLDS**, and the honesty labels in Rem. 4.3 / 4.8 are accurate.

---

## 1. §1 — group structure

**Thm 1.1 (group).** *HOLDS WITH FIX (m3).* Transport of a group along a bijection; correct.
The closed forms in the display, `e_q = W(α)/α` and `ι_q(b) = W(α b⁻¹e^{-αb})/α`, are
`0/0` at `q=1` (`α=0`) — and `Lemma 0.1` of `deformed_factorial.md`, the cited source for the
bijection, is stated for `q∈(0,1)` only. **Fix:** state the closed forms for `q∈(0,1)` and give
`q=1` its own line (`Φ₁=ln`, `e₁=1`, `ι₁(b)=1/b`), as the proof already does in its last
sentence. Verified numerically: `A_q(b,ι_q(b))=e_q` and both closed forms agree with
`Φ_q^{-1}(-Φ_q b)` to <1e-25 on 12 q-values × 12 b-values (`scratch/ref_inv_1.py`).

**Thm 1.2 (ι_q = M_q(b,−1)).** *HOLDS.* One line, correct, verified on the same 144-point grid.

**Def 1.3 / Thm 1.4 (endpoints).** *HOLDS.* The `q→0⁺` analysis is right, including the two
cases. The `a>b` expansion is legitimate (`s_q/(qα)=s_q/(1-q)→a-b`, error `O(q ln(1/q))`);
the `a<b` case has `αe^{s_q/q}→0` because `e^{-c/q}` beats `α∼1/q`, and `W(z)∼z` gives
`Φ_q^{-1}(s_q)∼e^{s_q/q}→0`. **The limit statement is the right one**, and I could not break it:

| q | S_q(3,1) → 2 | S_q(1,3) → 0 | S_q(2,2)=e_q → 0 |
|---|---|---|---|
| 0.5 | 2.276134 | 4.32e-02 | 5.671e-01 |
| 0.1 | 2.042704 | 5.08e-09 | 1.866e-01 |
| 0.01 | 2.004075 | 3.41e-87 | 3.412e-02 |
| 1e-6 | 2.0000004 | 0 (underflow) | 1.138e-05 |

Two honest caveats worth one sentence in the file, not defects: (i) the convergence for `a<b`
is to `0 ∉ X`, so `∸` is not an operation on the carrier — the limit is an operation on
`[0,∞)`, and the "group at every `q>0`, semigroup at `q=0`" contrast in (3) is precisely the
statement that the limit escapes `X`; (ii) the convergence is pointwise, not uniform (it cannot
be: the `a<b` branch is `e^{-c/q}` and the `a>b` branch is `O(q ln(1/q))`).

**Thm 1.4(3) ("no group at q=0").** *HOLDS.* `Φ₀=id` has range `(0,∞)`, not a group under `+`;
`(X,+)` is cancellative, commutative, neutral-free. Correct and correctly attributed to the
single term `q ln x`.

**Rem 1.5.** *HOLDS.* `S_q(a,b)<e_q ⟺ a<b` is immediate from monotonicity of `Φ_q`.

---

## 2. §2 — cancellation, scalar monoid, the two inverses

All of §2.1–§2.2 was re-derived and re-checked on a **12 × 12 grid**
(`q ∈ {0.05,0.1,0.2,…,0.9,0.95,0.99}` × 12 pairs `(a,b)` spanning `10⁻²…10`, including
`a=b`, `b=1`, `a<e_q<b`), 40 dps, `scratch/ref_inv_1.py`. **0 failures**, all residuals
`< 10⁻²⁵`.

**Thm 2.1 (four cancellation laws).** *HOLDS.* (1),(2),(4) verified at all 144 points;
(3) verified wherever `|Φ_q a| > 10⁻⁸`. The hypothesis bookkeeping is right: (2) needs `b≠0`,
(3) needs `a≠e_q`, (4) needs nothing.

**Cor 2.2 (scalar monoid, `m_0 ≡ e_q`).** *HOLDS.* `m_s∘m_t=m_{st}`, `m_1=id`, `m_0(a)=e_q`
for all `a>0` verified at all 144 points. Injectivity of `s ↦ m_s` and the `s≠0` bijection
statement are correct as written. Note the proof of injectivity silently uses that `X∖{e_q}≠∅`
— true, but the one-line proof "at any `x≠e_q`" is where it enters.

**Prop 2.3 (both rank-(2+q) inverses).** *HOLDS.* `M_q(M_q(y,1/b),b)=y` and
`M_q(b,Φ_q y/Φ_q b)=y` verified at all 144 points; the degenerate cases (`b=0`, `a=e_q`) are
correctly enumerated. The closed form `⊘_L = W(α y^{1/b} e^{αy/b})/α` re-derived and confirmed.
*One pedantic blemish:* item (3) says "for every `q∈(0,1]` they are **different functions**".
They have different **types** — `⊘_L : X×ℝ^× → X`, `⊘_R : X×X → ℝ` — so this comparison is not
well-posed as stated; what is meant (and true) is that the two *formulas* `Φ_q^{-1}(Φ_q y/b)`
and `Φ_q y/Φ_q b` coincide identically only at `q=0`. Reword.

**Thm 2.4 (the pattern at n=1+q).** *HOLDS.* It is Def 1.3 + Thm 1.2; the uniqueness clause
("for one — equivalently every — `a`") is right because `A_q(a,·)` is a bijection.

### 2.5 Theorem 2.5 — the correction term. **HOLDS WITH FIX (M1).**

*The identity itself is correct and I re-derived it independently from the `T_q` normalisation.*
`third_strip.md` Def. 2.4 fixes `T_q(a,h)=ψ_a^{-1}(λ_a^h ψ_a(1))`, hence **`T(0)=1`** and
`T(1)=f_a(1)=Φ_q^{-1}(Φ_q a)=a` (Prop. 2.6(1) there) — that is the normalisation in force.
Therefore `T(-1)=f_a^{-1}(T(0))=f_a^{-1}(1)`, and `f_a^{-1}(z)=Φ_q(z)/Φ_q(a)` on `z>e_q`
(Lemma 1.1 there; `1>e_q` always), giving `T_q(b,-1)=Φ_q(1)/Φ_q(b)=(1-q)/Φ_q(b)`. The
admissibility of `h=-1` is genuine: for `e_q<b<1` the domain is all of `ℝ`, and for `1<b<a_+(q)`
it is `(h_min,∞)` with `h_min=h_e-1<-1`. **Verified against the Koenigs harness of
`tests/test_third_strip.py` at 30 points** (q ∈ {0.2,0.4,0.5,0.6,0.8} × 6 bases straddling
`b=1` inside `(e_q,a_+(q))`): worst `|T_q(b,-1)-(1-q)/Φ_q(b)| = 1.0e-27` at 30 dps
(`scratch/ref_inv_3.py`). Does *not* require any orbit correction beyond regime (A).

**The defect is in the "Consequently" clause.** The regime-A window is
`(e_q, a_+(q))`, and (`scratch/ref_inv_2.py`)

| q | 0.01 | 0.1 | 0.5 | 0.9 | 0.99 |
|---|---|---|---|---|---|
| `e_q` | 0.03412 | 0.18656 | 0.56714 | 0.90440 | 0.99005 |
| `a₊(q)` | 1.00368 | 1.03685 | 1.19213 | 1.38428 | 1.43829 |

so `(e_q,a_+(q)) ↓ (0,1)` as `q→0⁺` and `↑ (1,e^{1/e})` as `q→1⁻`. Hence:

* `T_q(b,-1)→1/b` as `q→0⁺` requires `b<a_+(q)→1`: **valid only for `b∈(0,1)`.** For any
  fixed `b>1`, `b ≥ a_+(q)` for all small `q` and `T_q(b,·)` is not defined at all.
* `T_q(b,-1)→0` as `q→1⁻` requires `b>e_q→1`: **valid only for `b∈(1,e^{1/e})`.**

**The two limits are taken over disjoint sets of `b`; no single base admits both.** The
sentence that follows the proof — "*the single closed form `(1-q)/Φ_q(b)` interpolates between
the value that makes the pattern true at rank 2 and the value that makes it vacuous at rank 3*"
— is therefore true of the **formula** `(1-q)/Φ_q(b)` (which is defined for every `b>e_q`) and
**false of `T_q(b,-1)` along a fixed `b`**. **Fix:** state the two limits with their own
hypotheses ("for `b∈(0,1)` fixed and `q` small enough that `b>e_q`…"; "for `b∈(1,e^{1/e})` fixed
and `q` near 1…"), and rewrite the interpolation sentence as a statement about the closed form,
with a footnote that the *identification* with `T_q(b,-1)` holds only inside the moving window.
The same caveat applies verbatim to the abstract bullet 2 and to the §6 summary line
"`T_q(b,-1)=(1-q)/Φ_q(b)`, interpolating `1/b ↝ 0`".

**Thm 2.6 (exact failure at n=2+q).** *HOLDS.* The identity
`P_q(a,b)=M_q(1, a⊘_R b)` re-derived and verified against the Koenigs harness at 24 points
(3 q × 2 bases × 4 values of `a`), worst residual `8.0e-28`. Items (1)–(3) are correct;
`M_q(1,·)=Φ_q^{-1}((1-q)·)` is a bijection `ℝ→X` for `q<1` and constant `1` at `q=1`, exactly
as claimed. The `q=0` and `q=1` entries of item (3) are computed *from the formulas*
(`M_1(1,t)=1^t`, `M_0(1,t)=t`), not as limits of the deformed `T_q`, so M1 does **not**
contaminate them. This theorem — the exact defect `M_q(1,·)` — is the strongest result in the
file and I could not dent it.

**Thm 2.7 (no correction β repairs it).** *HOLDS.* The quantified class is stated precisely:
*any* function `β:X→ℝ` whatsoever (no regularity), required to satisfy the identity for **all**
`y>0` and **all** `a∈X∖{e_q}`. Both obstructions are valid and independent: the range
obstruction (`M_q(a,β(y))>0` always, while `Φ_q y/Φ_q a<0` for `y<e_q<a`) and the boundedness
obstruction (`a→e_q` forces the left side to `e_q` and the right side to `∞`). Note the range
obstruction alone already settles it, and the boundedness one survives even if one restricts to
`y>e_q` — so the theorem is robust to the obvious weakenings. *Small precision point:* the
displayed identity's quantifier order should be written "for all `y>0` and all `a≠e_q`" inside
the display (it currently sits after it), since a `β` depending on `a` would of course exist.

---

## 3. §3 — the identity profile

**Thm 3.2(1),(3),(4).** *HOLDS.* (1) and (3) are one-liners in `Φ_q`, verified at all 144 grid
points. (4) is correct: `T_q(a,x)=a ⟹ λ^xψ_a(1)=ψ_a(a)=λψ_a(1)`, and `ψ_a(1)≠0` for `a≠1`
(Prop. 2.3(v) there) with `λ∈(0,1)` forces `x=1`. The hypothesis `a≠1` is necessary and is
present (`T_q(1,·)≡1`, so `I_{3+q}(1)` is the whole domain).

**Thm 3.2(2) — the arc `q↦e_q`.** *HOLDS, and the endpoint limits are proved.*
`e_q=e^{-W(α)}` follows from `W(α)e^{W(α)}=α`; `α=(1-q)/q` is a real-analytic strictly
decreasing bijection `(0,1)→(0,∞)`; `W` is real-analytic and strictly increasing on `(0,∞)`
with `W(0⁺)=0`, `W(∞)=∞`. Hence `q↦e^{-W(α(q))}` is real-analytic, strictly increasing, onto
`(0,1)`, with `e_{0⁺}=0` and `e_{1⁻}=1`. Both limits **are** proved (they are `W(0⁺)=0` and
`W(∞)=∞`, quoted correctly), contrary to what a sceptical reading might expect. Monotonicity
confirmed numerically on a 13-point q-grid. So the headline "`2[-(1+q)]2=e_q`, an analytic arc
from 0 to 1, constant 1 beyond" is accurate.

**Thm 3.2(5) — integer specialisations.** *HOLDS WITH FIX (cosmetic).* The values
`I_1={0}, I_2={1}, I_3={1}, I_4={1}` are correct classically, but the proof derives them by
"`q→0` in (1) with (2)" and "`q→1` in (1) with (2)" — a limit of solution *sets*, which is not
a proof that the solution set at the endpoint is the limit. The endpoint statements are each
one line directly (`a+x=a`, `ax=a`, `a^x=a`, `a↑↑x=a`). **Fix:** compute them directly and use
the limit only as the consistency remark it is.

**Prop 3.3 — the rank-`[0,1)` gap.** *HOLDS WITH FIX (m4).* Both parts of item 1 are correct
(symmetry for `A^Φ`; `b=1 ⟹ a=2` for `M^Φ`), and item 2 is correctly labelled a convention.
But the proposition's *claim* is "Construction A defines no operation of rank `r∈[0,1)`", and
what is **proved** is only the two statements at `r=0`; the sentence "both strip forms are
anchored at `r=1` and neither continues below it" is a definitional observation, not a theorem,
and it is doing the work for the whole interval `[0,1)`. **Fix:** retitle to "no rank-0
operation of either strip form" and demote the `[0,1)` sentence to the (already present, and
correct) **[OPEN]** paragraph. The label **[PROVED]** on the interval statement is the only
over-claimed status label I found in the file. The remark that the entry `2` is base-dependent
whereas everything from rank 1 up is base-independent is correct and is a good observation.

---

## 4. §4 — no exponent law

**Thm 4.1 (base maps never commute).** *HOLDS — and for **all** pairs `a≠b` in `X`, not only in
regime (A).* The proof needs only `f_b(y)=Φ_q^{-1}(yΦ_q b) → Φ_q^{-1}(0)=e_q` as `y→0⁺`, which
holds for every `b>0` including `b<e_q` (where `Φ_q b<0`) and `b=e_q`. So the scope claim in
Rem. 4.8 ("*all* pairs `a≠b`") is honest. Numerical witness reproduced **exactly**: at
`(q,a,b,y)=(0.4,1.7,1.6,1.3)`, `f_a(f_b(y))-f_b(f_a(y)) = 0.01564808077…` vs the file's
`1.564808…×10⁻²` (`scratch/ref_inv_4.py`).

**Thm 4.2 (no common Koenigs coordinate).** *HOLDS.* The statement is properly quantified
(`χ` merely injective — no continuity, no monotonicity — and `c:S→ℝ` arbitrary), and the proof
is a two-line consequence of Thm 4.1. I tried to break it by letting `χ` be defined only on a
subset or allowing `c` to depend on the point: the first is blocked because the hypothesis says
"on `X`", the second changes the statement. Correct as written.

**Rem 4.3 (affine variant).** *Label **[ARGUED]** is honest and, if anything, over-cautious.*
I checked the displayed algebra: with `χ∘f_a=c(a)χ+d(a)`,
`χ(f_af_b(y))-χ(f_bf_a(y)) = c(a)d(b)+d(a)-c(b)d(a)-d(b)`, and substituting
`d(a)=(1-c(a))χ(L_a)` gives `(1-c(a))(1-c(b))[χ(L_b)-χ(L_a)]`. **Correct.** The conclusion drawn
("non-commutation is *consistent* with a common affine linearizer; Thm 4.1 does not exclude
one") is exactly right, and the file explicitly declines to claim more. Good practice.

**Lemma 4.4.** *HOLDS.* `Ξ(L)=Φ_q(L)/L=(1-q)+q ln L/L`, `Ξ'(L)=q(1-ln L)/L²>0` on `(1,e)`,
`Ξ(1)=1-q=Φ_q(1)`, `Ξ(e⁻)=(1-q)+q/e`. Correct.

**Thm 4.5 (no exponent law at rank 3+q).** *HOLDS — and the proof is rigorous for an
**arbitrary** function `g`.* This is the strongest theorem in §4 and it survives every attack I
could mount. What is excluded is precisely: *there is no function `g` (no regularity, no
continuity, not even measurability; `g` may be any map into `ℝ`) such that
`T_q(T_q(a,b),c)=T_q(a,g(b,c))` for all `c≥0`.* The argument is a range separation, not an
identity manipulation: `ran T_q(a,·)=(0,L_a)` on the whole domain, so `T_q(a,g(b,c))<L_a` for
**every** value `g` could take (and if `g(b,c)` falls outside the domain the identity fails
outright), while `T_q(a_b,c)↑L_{a_b}>L_a`. No quantifier slip; no hidden class restriction.
Both auxiliary facts (`a<a_b<L_a`; `L` strictly increasing in the base) are proved.

*Two honesty checks on the hypotheses, both passed but worth a line in the file.*
(i) The hypothesis `L_a<a_+(q)` is a **real** restriction, not a technicality: the admissible
window is `a∈(1,a*(q))` with `Ξ(L_{a*})=Φ_q(a_+)`, and

| q | 0.1 | 0.3 | 0.5 | 0.7 | 0.9 |
|---|---|---|---|---|---|
| `a₊(q)` | 1.03685 | 1.11212 | 1.19213 | 1.28084 | 1.38428 |
| `a*(q)` | 1.00349 | 1.02879 | 1.07505 | 1.14170 | 1.23253 |

i.e. only the lowest 9%–61% of `(1,a_+(q))` qualifies. Rem. 4.8(iii) does flag "bases `a` near
1 from above", so this is disclosed — but the numbers make it sharper.
(ii) **Cor. 4.6's second data point is outside Thm 4.5's hypothesis.** At `q=0.4`,
`a*(0.4)=1.0494277`, so `a=1.05` has `L_a=1.1534881 > a_+(0.4)=1.1513159`. The `a`-dependence
argument does not *need* Thm 4.5 (it only needs `a_b=1.0833073<a_+`, which holds), so nothing is
wrong — but a reader will assume both illustrations satisfy the theorem's hypothesis. **Fix:**
add "(the second base is outside the hypothesis of Thm 4.5; the `a`-dependence argument does not
use it)". All of Cor. 4.6's numbers reproduce exactly: `a_b=1.0325266`, `L_a=1.0538882`,
`L_{a_b}=1.0922651`, `T(a_b,3)=1.0669683>L_a`, `g(2,2)=10.42293227` at `a=1.02` and
`6.871042432` at `a=1.05`.

**Cor 4.6's structural claim** ("any `g` would be associative with two-sided unit 1") is
correct: `c=1` gives `g(b,1)=b`, `b=1` gives `g(1,c)=c`, and double composition plus injectivity
of `T_q(a,·)` gives `g(g(b,c),d)=g(b,g(c,d))`.

**Rem 4.7.** *HOLDS, with one wording caution.* The height flow and the super-logarithm formula
are correct. But "**the super-logarithm inverts in closed form**" is closed form *in `ψ_a`*, and
`ψ_a` is a Koenigs limit, not an elementary or Lambert-type object — §5.4(a) says exactly this
two pages later. **Fix:** say "in closed form *once `ψ_a` is adjoined*", so §5.5's fourth table
row ("`r=3+q` (adjoins `ψ_a`)", already correctly worded) and Rem. 4.7 do not appear to disagree.

**Rem 4.8 (what is proved / not proved).** *Labels verified honest.* Every "PROVED" item in the
list is proved; the three "NOT proved" items are exactly the three gaps I independently
identified (no affine exclusion; the linearization⇒no-law implication is a motivation; the
`e_q<a<1` and `b<1` regimes are open). This remark is the best-calibrated paragraph in the file.

---

## 5. §5 — the transcendence ladder

**§5.1 (everything is one `W` on elementary data).** *HOLDS.* Every row of the table
re-derived: `A_q=W(αab e^{α(a+b)})/α`, `M_q=W(α a^b e^{αab})/α`, `S_q=W(α(a/b)e^{α(a-b)})/α`,
`ι_q=W(α b^{-1}e^{-αb})/α`, `⊘_L=W(α a^{1/b}e^{αa/b})/α`, `e_q=e^{-W(α)}`,
`T_q(b,-1)=(1-q)/Φ_q(b)`. Closed forms for `S_q`, `ι_q`, `⊘_L` checked numerically at 144
points against `Φ_q^{-1}` (`scratch/ref_inv_1.py`), residuals `<10⁻²⁵`.

**§5.2 (second super-root).** *HOLDS.* `x^x=y ⟺ ln x=W(ln y) ⟺ x=e^{W(ln y)}=ln y/W(ln y)`.

**§5.3 (third super-root).** *HOLDS as an [OPEN].* The reduction is right:
`t=ln x ⟹ x^x=e^{te^t} ⟹ x^{x^x}=e^{t e^{te^t}}`, so the equation is `t e^{t e^t}=ln y`. The
four-ingredient list of what a Rosenlicht-type proof would need is accurate and appropriately
non-committal; nothing is claimed that is not delivered.

**Bronstein–Corless–Davenport–Jeffrey (2008) — [CITED].** *VERIFIED.* Publisher record
(Taylor & Francis) and the University of Bath research portal both confirm: M. Bronstein,
R. M. Corless, J. H. Davenport, D. J. Jeffrey, *Algebraic properties of the Lambert W function
from a result of Rosenlicht and of Liouville*, **Integral Transforms and Special Functions 19
(2008), no. 10, 709–712**, doi `10.1080/10652460802332342`. The content claim is also correct:
the paper shows `W` is not Liouvillian, via Rosenlicht's theorem, and shows the same for the
Wright `ω` function. Volume, issue, page range, year, author order and DOI all check out.

**§5.4 (Koenigs / Abel).** *HOLDS.* Warnings (a) and (b) are correctly attributed and correctly
labelled ((b) is **[NUMERICAL]** and says so).

**Thm 5.1 (`W` as a single second-strip operation).** *HOLDS.* Re-derived: with
`t:=q ln(z/α)` one has `αe^{t/q}=z`, so `Φ_q^{-1}(t)=W(z)/α`, and `M_q(a,t/Φ_q a)=Φ_q^{-1}(t)`.
Verified at **100 points** (5 q × 4 bases `a` × 5 values `z∈[10⁻²,10⁶]`): worst
`|α·M_q(a,s)-W(z)| = 1.6e-30` at 60 dps (`scratch/ref_inv_5.py`). The hypothesis `a≠e_q` is
necessary and present.

### 5.6 **M2 — the `r∈(1,2)` question marked [OPEN] is not open**

Cor. 5.2 and the §5.5 parenthetical say: *"Whether `r∈(1,2)` alone suffices is **[OPEN]**: the
second slot of `M_q` is a free real scalar and can absorb an arbitrary elementary target `t`,
which is exactly what Theorem 5.1 exploits, whereas `A_q` offers only sums `Φ_q a + Φ_q b` of
generator values of elementary data."* **That reason is not an obstruction — the set of such
sums is all of `E`** — and the question has a two-line answer.

> **Proposition (referee).** Fix `q∈(0,1)`, `α=(1-q)/q`. For `z>0` set
> `c := 2√(z/α)+1`, `P := (z/α)e^{-αc}`, `D := √(c²-4P)`, and
> `a(z) := (c+D)/2`, `b(z) := P/a(z) = (c-D)/2`.
> Then `a,b` are **elementary** (algebraic-over-elementary: one square root and one `exp`),
> strictly positive for every `z>0`, and
> $$W(z) \;=\; \alpha\cdot A_q\bigl(a(z),\,b(z)\bigr)\;=\;\alpha\cdot\bigl(a(z)\,[1{+}q]\,b(z)\bigr).$$
>
> *Proof.* `D` is real because `e^{-αc}<1` gives `4P<4z/α<c²`; `a+b=c>0` and `ab=P>0` give
> `a,b>0`. Then
> `Φ_q a+Φ_q b=(1-q)(a+b)+q\ln(ab)=(1-q)c+q\ln(z/α)-qαc=q\ln(z/α)` — the `(1-q)c` cancels
> against `qαc` identically — so `A_q(a,b)=Φ_q^{-1}(q\ln(z/α))=W(αe^{\ln(z/α)})/α=W(z)/α`. ∎

*Verified numerically* at 35 points (5 q × 7 values `z∈[10⁻³,10⁵]`), worst
`|α·A_q(a,b)-W(z)| = 4.2e-59` at 60 dps (`scratch/ref_inv_5.py`); e.g. at `q=0.5`, `z=1`:
`a=2.9833114749`, `b=0.0166885251`, `α·A_q(a,b)=0.567143290409784=W(1)`.

Note the cancellation is *identical in `c`*: **any** elementary `c(z)>0` with
`c²≥4(z/α)e^{-αc}` works; the choice `c=2√(z/α)+1` merely makes the discriminant condition
automatic. So the freedom the file thought was absent (one equation, two unknowns) is exactly
what supplies it, via Vieta.

**Consequences that must be propagated.**

1. **Cor. 5.2**, last sentence: `r∈(1,2)` **suffices**; delete the **[OPEN]**.
2. **§5.5 table**, rows 1 and 2, column "ranks whose closed forms contain it": read *"every
   non-integer `r∈(1,2)∪(2,3)`; no integer rank"*. The exclusion at integer ranks is untouched
   (at `r∈{1,2,3}` the operations are `+,×,↑`, all elementary, and `W∉E` [CITED]).
3. **§5.5 parenthetical**: the stated reason ("`A_q` offers only sums…") should be struck, not
   softened.
4. **Def. 5.3 / Thm. 5.4**: the same construction gives `W∈K_r` for **every** `r>1` (take
   `s≡1+q` constant with `q=(r-1)/2`), while `K_1=E` (rank 1 is `+`). Hence
   `**K_r = E(W) for every r>1**, and `K_2=K_3`. `K_r` therefore does not stratify anywhere
   inside `(1,3]` — it jumps once, immediately above `r=1`, and is constant thereafter. Thm 5.4
   is *true* but is a special case of a sharper statement, and the framing "`K_3` is the first
   rung" should become "`K_{1+ε}` already is".
5. **§6 already contains the corrected claim** and thus currently **contradicts §5.5**: its last
   line reads "`W` appears at every non-integer rank of `[1,3]` and at no integer rank", which
   asserts precisely the `(1,2)` case that Cor. 5.2 calls **[OPEN]**. After the fix the two
   agree — as it stands, one of them is wrong. This internal inconsistency is independent of my
   construction and should be caught regardless.

**Thm 5.4 (`K_3=E(W)`) — both inclusions.** *HOLDS (with a definitional repair).*
(`⊆`) correct: every generating step is one of the two `W`-closed forms with elementary data,
or elementary at `s∈{1,2,3}`, and `E(W)` is closed under composition by definition.
(`⊇`) correct: `E⊆K_3` by definition and `W∈K_3` by Thm 5.1. Both directions genuinely check.

*But Def. 5.3 is not well-formed as written*, and the question "an elementary function **of
which data**?" is a real one:
* "`s∈E` takes values in `[1,r]∖[0,1)`" — the set difference is **vacuous**: `[1,r]∩[0,1)=∅`
  for every `r≥1`. Delete `∖[0,1)`, or state the intended `[1,r]` with the `[0,1)` gap
  mentioned in prose.
* `K_r` is described as a class of *functions* but the generating clause `(a,b,s)↦a[s]b` gives
  no arity discipline. It needs: *fix `n`; `K_r^{(n)}` is the smallest class of partial
  functions `U⊆ℝⁿ→ℝ` containing the elementary ones and closed under composition and under
  `x↦a(x)[s(x)]b(x)` whenever `a,b∈K_r^{(n)}`, `s∈E^{(n)}` with `s(U)⊆[1,r]`.* Without "of the
  same `n` variables" the phrase "elementary function of the data" is undefined.
* **The slot types are dropped.** The file's own "Standing warning about slots" says the second
  argument of `A_q` is a carrier point (`>0`) and the second argument of `M_q` is a *real
  scalar*. Def. 5.3 writes both as `a[s]b` with `a,b∈K_r`, which silently requires `b>0` in the
  first strip and permits `b≤0` in the second. Add the domain conditions `a>0` (both strips),
  `b>0` (first strip only).
None of these break Thm 5.4; all three make it statable.

**Rem 5.5 — the rank-inverse rational formula.** *HOLDS; re-derived and verified.*
`Φ_q(x)=x+q(\ln x-x)` is affine in `q`, so `a[1{+}q]b=y` reads
`(a+b-y)+q[\ln(ab/y)-(a+b-y)]=0`, i.e. `P+q(Q-P)=0` with `(P,Q)=(a+b-y,\ln(ab/y))`, giving
`q=P/(P-Q)`; and `a[2{+}q]b=y` reads `(ba-y)+q[(b\ln a-\ln y)-(ba-y)]=0` with
`(P,Q)=(ba-y, b\ln a-\ln y)`, same formula. Verified at 20 points each (5 q × 4 pairs), worst
error `1.3e-60` (first strip) and `1.1e-59` (second) at 60 dps. **Fix:** add the
non-degeneracy hypothesis `P≠Q` (equivalently: `Φ_q` is genuinely `q`-dependent at the data;
`P=Q` is exactly the locus where the equation holds for all `q` or for none).

The closure claims of Rem. 5.5 are correct: `⊘_L`, `⊘_R`, `S_q` and the rank inverse are all in
`K_3`, and the failure to invert *compositions* is correctly identified as the open part.

---

## 6. Lean audit — `lean/Hyperops/Inverse.lean`

`lake env lean Hyperops/Inverse.lean` compiles clean (exit 0, no warnings, no `sorry`).
`#print axioms` on **all 13** declarations returns exactly `[propext, Classical.choice,
Quot.sound]` — the file's claim is accurate, and I checked every one individually, not the
sample the note lists.

Underlying definitions in `Hyperops/ConstructionA.lean` match the informal ones exactly:
`Φ q x = (1-q)x + q log x`, `α q = (1-q)/q`, `A q a b = W(α·ab·e^{α(a+b)})/α`,
`M q a b = W(α·a^b·e^{α·ab})/α` (`rpow`), `e q = W(α)/α`, and `Φinv q s = W(α e^{s/q})/α`.

| Informal | Lean | Hypotheses in Lean | Verdict |
|---|---|---|---|
| Thm 1.1, `ι_q b = Φ_q^{-1}(-Φ_q b)` | `ι`, `ι_pos`, `Φ_ι` | `0<q<1` | matches (see W1) |
| Thm 1.1, inverse axiom | `A_ι` | `0<q<1`, `0<a` | matches |
| Thm 1.2 | `ι_eq_M_neg_one` | `0<q<1`, `0<b` | matches exactly |
| Def 1.3 | `S`, `S_pos`, `Φ_S` | `0<q<1` | matches |
| Thm 2.4 | `S_eq_A_M_neg_one` | `0<q<1`, `0<a`, `0<b` | matches exactly |
| Thm 2.1(1) | `S_A_cancel`, `A_S_cancel` | `0<q<1`, `0<a`, `0<b` | matches exactly |
| Thm 2.1(2) | `M_M_inv_cancel` | `0<q<1`, `0<a`, `b≠0` | matches exactly |
| Thm 2.1(4) | `M_scalar_action` | `0<q<1`, `0<a`; `s,t : ℝ` free | matches exactly (scalars are genuinely real, incl. negative — the `s∈ℝ` of the informal statement is honoured) |
| Thm 3.2(1) | `S_self_eq_e` | `0<q<1`; **no `0<a`** | **stronger** than informal (holds for every real `a`, since `Φ q a - Φ q a = 0` regardless) |
| Cor 2.2 / "Thm 2.6(3)" | `M_zero` | `0<q<1`, `0<a` | matches, **mislabelled** (see W2) |

**No silent weakening of any formalized statement was found.** The only place a Lean statement
is weaker than an informal one is the `q`-domain, and it is disclosed in `lean/STATUS.md`:

* **W1 — `q∈(0,1)` vs `q∈(0,1]`.** Informal **Thm 1.1** claims the group for `q∈(0,1]`; every
  Lean declaration carries `hq1 : q < 1`. `q=1` is genuinely outside the development
  (`α 1 = 0`, and `Φinv`, `e`, `ι` all divide by `α`). This is the Lean side of defect **m3**:
  the informal statement should not extend the *closed forms* to `q=1` either. `STATUS.md`
  discloses "`q∈(0,1)` open"; the note's §6 "Formalized" bullet does not — add four words.
* **W2 — `M_zero` is Cor. 2.2, not Thm 2.6(3).** `M q a 0 = e q` is exactly the statement
  "`m_0 ≡ e_q` is the constant map" (Cor. 2.2) / Rem. 2.8. **Thm 2.6(3)** is a different claim
  (bijectivity of `M_q(1,·)` for `q<1`, and its `q=1` collapse), and is **not** formalized. The
  mislabel appears in the Lean docstring, in `STATUS.md`, and in §6 of the note. Fix all three.
* **W3 (credit, not a defect).** §6 attributes only `A_ι` to Thm 1.1, which reads as if the
  group is not machine-checked. It **is**: `A_comm`, `A_assoc`, `A_e` are in
  `ConstructionA.lean` and together with `A_ι` give the full abelian-group statement for
  `q∈(0,1)`. Say so — it is a stronger formalization claim than the note currently makes.
* **W4.** `Φ_ι`, `ι_pos`, `S_pos`, `Φ_S`, `S_self_eq_e` carry no positivity hypothesis on the
  carrier arguments. This is harmless (Lean's `Real.log` is junk-valued at `x≤0` and the
  statements remain true), but it means those five lemmas are *not* faithful transcriptions of
  the informal statements — they are true statements about a larger domain that happen to
  specialize correctly. No action needed; noted for completeness.

`Hyperops.Inverse` formalizes nothing from §2.5–§2.7, §3.2(2)–(5), §4 or §5, and `STATUS.md`
says so explicitly in three scope notes. That disclosure is accurate.

---

## 7. Must-fix list

**Substantive (block publication of the affected sentence):**

1. **Thm 2.5, "Consequently" clause.** Split the two endpoint limits and give each its own
   admissibility hypothesis: `q→0⁺` needs `b∈(0,1)` (since `a_+(q)→1`), `q→1⁻` needs
   `b∈(1,e^{1/e})` (since `e_q→1`). Note explicitly that **no single `b` admits both**, and
   restate the "interpolates" sentence as a property of the closed form `(1-q)/Φ_q(b)`, not of
   `T_q(b,-1)` along a fixed base. Propagate to the abstract (bullet 2) and §6.
2. **Cor 5.2 / §5.5 / Def 5.3 / Thm 5.4 — `r∈(1,2)` is not open.** Insert the referee
   Proposition of §5.6 above (or an equivalent), delete the **[OPEN]**, strike the "`A_q` offers
   only sums" parenthetical, correct rows 1–2 of the §5.5 table to `r∈(1,2)∪(2,3)`, and record
   `K_r=E(W)` for every `r>1` (so `K_2=K_3`, and `K_r` does not stratify inside `(1,3]`).
   This also removes the standing contradiction between §5.5/Cor 5.2 and the last line of §6.

**Statement-level (must be corrected, do not change any conclusion):**

3. **Thm 1.1.** Restrict the displayed closed forms for `e_q` and `ι_q` to `q∈(0,1)`; give `q=1`
   its own line (`Φ₁=ln`, `e₁=1`, `ι₁(b)=1/b`). Cite `deformed_factorial.md` Lemma 0.1 only for
   `q∈(0,1)`, which is its actual scope.
4. **Prop 3.3.** Demote the `r∈[0,1)` interval claim from **[PROVED]** to the **[OPEN]**
   paragraph; keep **[PROVED]** for the two `r=0` statements, which are proved.
5. **Def 5.3.** Delete the vacuous `∖[0,1)`; fix the arity ("of the same `n` variables"); add
   the slot-type conditions (`a,b>0` in the first strip, `a>0` and `b∈ℝ` in the second).
6. **Rem 5.5.** Add the non-degeneracy hypothesis `P≠Q` to the rank-inverse formula.
7. **Lean labelling.** Rename/relabel `M_zero` as Cor. 2.2 (three places: docstring,
   `STATUS.md`, note §6); add "`q∈(0,1)`" to the note's Formalized bullet; credit the full group
   (`A_comm`/`A_assoc`/`A_e`/`A_ι`) rather than `A_ι` alone.

**Cosmetic (one sentence each):**

8. Thm 1.4: say the `a<b` limit is `0∉X`, so `∸` is an operation on `[0,∞)`, and that the
   convergence is pointwise, not uniform.
9. Prop 2.3(3): `⊘_L` and `⊘_R` have different *types*; compare the formulas, not the functions.
10. Thm 2.7: move the quantifiers "for all `y>0`, all `a≠e_q`" inside the display.
11. Thm 3.2(5): prove the integer values directly rather than as limits of solution sets.
12. Cor 4.6: flag that the second base (`a=1.05`, `q=0.4`) lies outside Thm 4.5's hypothesis
    (`a*(0.4)=1.04943`), and that the `a`-dependence argument does not need it.
13. Rem 4.7: "closed form" for the super-logarithm means "once `ψ_a` is adjoined" — align with
    §5.4(a) and the §5.5 table's fourth row, which already say this.

---

## 8. Verdict

**Accept with revisions.** The mathematics is sound: every theorem in the file is true as
stated *modulo* the hypotheses it should have carried, and two of the results — **Thm 2.6**
(the exact defect `M_q(1,·)`) and **Thm 4.5** (no exponent law, for an arbitrary `g`, by range
separation) — are genuinely robust and survived every attack I could construct. The status
labels are unusually well calibrated: Rem. 4.3 and Rem. 4.8 are honest to the letter, and
Rem. 4.8's own list of three gaps coincides with the three gaps I found independently.

Two things must change before this is quotable. **Thm 2.5's endpoint narrative** is the one
place where a true formula is attached to a limit that its own hypotheses forbid, on disjoint
`b`-ranges — a reviewer will find this. And the **`r∈(1,2)` [OPEN]** is not open: the file
already asserts the answer in its final line while calling it open two sections earlier, and the
construction that settles it is four lines of Vieta. Fixing the second *strengthens* the memo's
thesis — `W` really does live at every non-integer rank of `[1,3]` and at no integer rank — at
the price of retiring `K_r` as a graded object below `r=3`.

Numerics: **0 failures** across ~450 independent checks at 30–60 dps
(`scratch/ref_inv_1.py` … `ref_inv_6.py`); every numerical value quoted in the file
(`1.564808e-2`, `1.0325266`, `1.0538882`, `1.0922651`, `10.42293`, `6.87104`) reproduces
exactly. Lean: compiles, no `sorry`, axioms clean on all 13 declarations, no silent weakening
beyond the disclosed `q<1`. Citation: fully verified.
