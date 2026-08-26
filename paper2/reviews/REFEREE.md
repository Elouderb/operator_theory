# Referee report — paper2, "A deformed factorial between the triangular numbers and Γ"

Card 57629160. Two hats: (A) fidelity vs. `theorems/deformed_factorial.md`; (B) journal referee
for *Aequationes Math.* / *JMAA* short-note standards.

**Build.** `pdflatex ×3 + bibtex` from `paper2/` succeeds, exit 0. **18 pages.** 0 overfull
hboxes; 8 underfull hboxes (badness 10000), all in the Lean table of `sections/formal.tex`
(narrow `p{}` columns). No LaTeX warnings, no undefined references, no BibTeX warnings.
13 of 21 bib entries used.

---

## 1. Fidelity: every numbered statement vs. the source theorem file

Verdict per item: **=** identical hypotheses & conclusion; **Δ** deliberate deviation
(justified below); **!** problem.

| Paper label | Source | Verdict | Note |
|---|---|---|---|
| `def:Fq` (2.1) | Def. 0.2 | **=** | Both forms, same domain `x > -1`, same `G_q`. |
| `lem:transport` (2.2) | Lemma 1.1 | **=** | Same iff-chain, same `C^k` clause for `k ∈ {0,…,∞,ω}`. |
| `prop:closedform` (2.3) | Prop. 1.2 | **=** | (1)–(4) verbatim in content. (4) drops the source's four numerical zero locations of `G_q'`; the *claim* ("always has an interior zero") is retained unproved in both. See §3.6. |
| `thm:F` (3.4) | Thm F | **=** | Statement, Gauss limit, "no regularity/measurability/monotonicity/growth" all match. |
| `tab:hyp` (Table 1) | §3.2 table | **=** | All six rows preserved; row-1 reference retargeted from "Lemma 0.1" to §2 (the paper folded Lemma 0.1 into prose). |
| `thm:F-selfcontained` (3.8) | Prop. H | **Δ** | Content identical (a)(b)(c). Promoted from *Proposition H* to *Theorem*. Defensible (it is the paper's only self-owned uniqueness proof) but see §4.2 — the source insists it is "an elementary re-proof, not a strengthening". |
| `prop:G` (4.1) | Prop. G + Rem. G.2 | **Δ** | Window **closed**: paper states `0 < ε ≤ (1-q)/4π²`, source Prop. G states strict `<` and only Rem. G.2 notes the endpoint is admissible. The paper's own proof of (3) is rewritten to cover the endpoint and is correct (§3.2). This is a *strengthening*, but one the source licenses. Flag only so the author knows it is not a transcription. |
| `cor:least-order` (4.2) | Cor. G.1 | **Δ** | Same, with the closed window inherited from `prop:G`. Consistent internally. |
| `prop:H4` (4.4) | Prop. H.4 | **=** | `ε_T`, the 2-concavity on `[T,T+1]`, `osc = q/(π(T+1)²)`, and both consequences (i),(ii) match. |
| `prop:sandwich` (5.1) | Prop. 1.3 | **=** | Identical, including the `(-1,0]` clause. |
| `prop:invariant` (5.2) | Prop. 1.4 | **=** | Identical; the source's `φ` is renamed `χ` (good: `φ` would collide with `Φ_q`). |
| `prop:degen` (5.3) | Prop. 1.5 | **=** | All three parts, including the `(-1,0)` caveat and the `∼ Γ(x+1)e^{T(x)/κ}` asymptotic. |
| `thm:stirling` (5.4) | Thm S | **=** | (1)–(4) identical, same constants, same `x ≥ 3` range. |
| `prop:fork1` (6.1) | Prop. 7.1 | **=** | Identical. |
| `prop:fork2` (6.2) | Prop. 7.2 | **=** | Identical, incl. the everywhere-defined proviso. |
| `prop:fold` (6.3) | Prop. 7.4 | **=** | Identical; the source's "[PROVED; **generic**]" honesty is carried in the surrounding prose ("a change of variables and nothing more"). |

### 1.1 No PARTIAL / NUMERICAL item is stated as proved
Every numbered statement in the paper carries **[PROVED]** in the source. The two source items
marked otherwise are handled correctly:
- **Rem. G.3 [CITED — Moak half NOT verified at source]** → `sec:rem-moak`, which states the
  non-retrieval explicitly (see §2.2).
- **Prop. 7.4 [PROVED; generic]** → `prop:fold`, flagged as contentless transport in prose.
- The source's `[NUMERICAL]` material (test groups 1–15) appears in the paper **only** as
  illustration after `thm:stirling` (three numbers at `q=1/4`), never as a claim. Correct.
- §9 `[OPEN]` items 1, 2, 3 and the Niven–Suyari bibliographic question appear only inside
  `openproblem` environments. Correct.

### 1.2 The one substantive fidelity/correctness defect
**`sections/forks.tex` line 74–76 asserts something the source does not, and it is false.**
> "This is why the fold that defines `\Fq` has no analogue one rank higher: the recursion …
> folds an associative operation, and there is nothing associative to fold above it."

`B_q(a,b) = Φ_q^{-1}(Φ_q(a)Φ_q(b))` — defined two paragraphs earlier as one of the two rank-`2+q`
candidates — **is** associative (it is multiplication on ℝ transported by a bijection):
`B_q(B_q(a,b),c) = Φ_q^{-1}(Φ_q(a)Φ_q(b)Φ_q(c))` symmetrically. The source says only that
`M^Φ` is non-associative; it never claims nothing associative exists above `A_q`. Related, the
same file's line 13 weakens the source's "only one of them can even be associative" to "at most
one of them can be associative", which is a true-but-vacuous statement in a place where the
sharp fact (exactly one: `B_q` yes, `M_q` no) is available. **Fix:** replace the final clause
with "…and the operation with the right rank recurrence, `M_q`, is not associative" (or state
that `B_q` is associative but fails the rank recurrence `M_q(a,b+1) = A_q(a,M_q(a,b))`, which is
the actual reason it is not the successor operation — that recurrence is in `lean/STATUS.md`
as `M_succ`). Severity: **medium** — it is a one-sentence overclaim in a supporting section,
but it is the only place where the paper asserts more than it has.

---

## 2. Honesty rules (`NOTATION.md`) — all four satisfied

**2.1 MZ named in the abstract's second sentence.** ✅ Sentence 2 reads "…the engine being
Marichal and Zenaïdi's generalization of Bohr–Mollerup to higher order convex functions, used
at order `p = 2`". Cited in §1.4 as `\cite{marichal2024,mzbook2022}` with "Theorem 1.4 … at
order p = 2", and in §3.2 as a *verbatim* block quote correctly attributed to
`\cite{marichal2024}` Thm 1.4 with proofs in `\cite{mzbook2022}`. The verbatim quote matches the
source file character-for-character. Abstract is **143 words** (limit 150). ✅

**2.2 Moak: phenomenon not claimed as new; "full text not retrieved" carried.** ✅ Two places.
§1.4: "The phenomenon is not ours either: that order-one convexity fails and an order-two
condition restores uniqueness was proved by Moak in 1980 …". `sec:rem-moak` (Rem. 4.6) carries
the caveat in an italicized clause: "*Honesty about the reference:* we were unable to obtain the
full text of [moak1980], and the account above is taken from [mzbook2022, Rem. 10.3] and from
secondary summaries; nothing here is quoted from Moak's paper, and the attribution should be
checked at source." The paper is in fact **more** cautious than the source: where the source
memo states Moak's condition explicitly (`D³ ln f ≤ 0`, or `D² ln f ≥ ln q`), the paper says only
"a third-order condition", which is the right call for an unverified reference. The `q`-letter
clash is flagged once, in `sec:rem-qclash` (Rem. 1.1), as `NOTATION.md` requires. ✅

**2.3 Suyari / Niven–Suyari cited and distinguished.** ✅ §1.4 cites `suyari2006` and
`niven2009`, names the architecture as theirs, and distinguishes on all four points the source
lists: their generator is `ln_q x = (x^{1-q}-1)/(1-q)`; their identity is fixed at 1; their
endpoints are `a+b-1` and `ab`; their factorial is defined on the integers before interpolation.
The source's fifth distinguishing point ("no Krull-type derivation") is implicit rather than
stated — worth one clause. The §9 "open action" (obtain Niven–Suyari, check the third axiom) is
carried into §8 as the closing paragraph, with the conditional consequence stated correctly.

**2.4 §7 claims only what `lean/STATUS.md` certifies now.** ✅ (near-perfect). Every one of the
19 declarations named in Table 2 exists in `lean/STATUS.md` (the Greek forms `Φ_inv`, `Φ_A`,
`Φ_e`, `Φ_M`, `Φ_strictMonoOn`, `Φ_injOn`, `Φ_inv_pos` all present; the footnote correctly
explains the transliteration). Every scope note is a faithful compression of a STATUS.md scope
note — including the `W_{-1}`/`W_0` absence, the `q ∈ [0,1]` vs `q ∈ (0,1)` split, `Real.rpow`,
`Ω` unevaluated, and "the sharpness witness has length exactly 1 on a closed interval. No
order-2 analogue is formalized". The Mathlib pin `v4.34.0-rc2` matches both STATUS.md line 3 and
`lean/lake-manifest.json` (`inputRev`). The "what is *not* formalized" paragraph is candid and
correct: STATUS.md has **no** "Deformed factorial" section, and the paper says so.
- **Minor over-claim.** "Every declaration named was checked with `#print axioms`". STATUS.md
  claims `#print axioms` for a *named subset* (`lambertW_spec, eq_lambertW,
  lambertW_strictMonoOn, Φ_strictMonoOn, Φ_inv, Φ_A, A_assoc, A_two_two, A_e, Φ_M, M_succ,
  M_two_two, C_a_plus`) plus "each headline result" in Part A. Nine of the paper's names
  (`lambertW, Φ_injOn, Φ_inv_pos, A, A_comm, e, Φ_e, M, M_one`) are outside that explicit list,
  and four of them are *definitions*, for which `#print axioms` is not the natural check.
  **Fix:** weaken to "the headline declarations were checked with `#print axioms` …; none of the
  files listed contains a `sorry`" — which is exactly what STATUS.md supports.

---

## 3. Correctness spot-checks (mpmath, 30 dps; `scratch/ref_checks*.py`)

**3.1 The self-contained proof's oscillation bound — `thm:F-selfcontained`(b).** Sound. The
telescoping argument is right: `∫_T^{T+1} p''' = 0` by periodicity of `p''`, so both
`p''(y)-p''(x) ≤ d(y-x) ≤ d` and its reverse via the complementary intervals; the sup is over an
interval of full period, so it transfers to ℝ. The two ingredients — `δ` decreasing and
`δ(x) ≤ q/(x-1)²` on `x>1` — check numerically: at `q=0.7`, `δ(2)=0.2829 ≤ 0.7`,
`δ(5)=0.03415 ≤ 0.04375`, `δ(50)=2.8566e-4 ≤ 2.9155e-4`; and the companion lower bound
`q/x² ≤ δ(x)` holds at all four test points. Cross-consistency with `prop:H4`: the witness's
`osc = q/(π(T+1)²)` is below `δ(T)` and below `q/T²` at `(q,T) ∈ {0.5,0.9}×{2,5,20}`, so the
sharpness claim ("sharp up to `π(T+1)²/T² → π`") is not self-contradictory. The `p''≡c ⇒ c=0`
step (`c = ∫_0^1 p'' = p'(1)-p'(0) = 0`) is correct and needs only `p' ∈ C^1` 1-periodic.

**3.2 `prop:G`'s window and the endpoint case.** Correct, and the paper's rewritten proof is
what makes the closed window legitimate. Case split: if `cos 2πx ≤ 0`, `F'' ≥ (1-q)+qψ' > 0`;
if `cos 2πx > 0`, then `4π²ε ≤ 1-q` gives `F'' ≥ (1-q)(1-cos 2πx)+qψ' > 0` — strict because
`qψ' > 0`, so **no** appeal to `ε` strictly below the endpoint is needed. Numerically at the
endpoint `ε=(1-q)/4π²`: `min_{(0,20)} F'' = 5.13e-3, 2.56e-2, 4.61e-2, 5.08e-2` at
`q = 0.1, 0.5, 0.9, 0.99` — positive throughout, and the minimum is bounded below by `qψ'` as
the proof predicts. (4) also survives the endpoint: `2πε = (1-q)/2π ≈ 0.159(1-q) < 1.5(1-q)`.

**3.3 `thm:stirling` at two points (and six).** Both the exact identity (1) and the two-sided
bound (2) verified. Identity (1): residual `|R - κ[μ - ln(2𝔉_q/x²)]| < 3e-26` at every test
point. Bound (2) at `q=1/4` (`κ=1/3`): `R(3)=-0.08667 ∈ [-0.19249,-0.08333]`;
`R(200)=-6.208e-3 ∈ [-7.554e-3,-1.524e-3]`; also verified at `x=20, 2000` and at
`q=0.5` (`x=3,50`) and `q=0.9` (`x=3,20,200`) — the bound holds at all ten points, always with
`R<0` ("the approximation always overshoots"). The illustrative numbers quoted after the theorem
reproduce exactly: exact `-3.39e-2, -6.21e-3, -8.84e-4` vs. asymptotic `-3.75e-2, -6.30e-3,
-8.86e-4`. Note the upper bound is loose at `q=0.9, x=3` (`-2.34` vs. `-2.25`) but never
violated, consistent with part (4)'s non-uniformity warning.

**3.4 The `{1,3}` convexity argument — `prop:invariant`.** Correct. `χ(x) = lnΓ(x+1) - ln x -
ln(x+1) + ln 2`, so `χ'' = ψ'(x+1) + 1/x² + 1/(x+1)²` (the `+` signs are right: `-ln x` has
second derivative `+1/x²`). Verified symbolically against a numerical second derivative:
`χ''(2) = 0.756045178` both ways; `min χ''` on `(0,40)` is `2.59e-2 > 0`. `χ(1)=χ(3)=0` to 30
digits, and the sign pattern is `+ + + | − − − | + + +` across `x = 0.1,…,10`, i.e. `χ<0`
exactly on `(1,3)`. Strict convexity ⇒ at most two zeros is the only real step and it is stated
correctly. This is the paper's cleanest upgrade over the source memo's grid scan and it holds.
*One presentational gap:* the paper says "has at most two zeros there" without the one-clause
reason (a strictly convex function's zero set on an interval has at most two points). Add it.

**3.5 The transport lemma's unit shift — `lem:transport` + `sec:rem-shift`.** Correct, and the
shift really is load-bearing. Transport: `f(x) = Φ_q(𝔉(x-1))`, so (R) at `x` reads
`f(x+2) = f(x+1) + Φ_q(x+1)`, i.e. `Δf(y) = Φ_q(y)` for `y = x+1` ranging over `(0,∞)` — the
domains match exactly (`x > -1 ⟺ y > 0`), and (N) is `f(1) = Φ_q(𝔉(0)) = Φ_q(e_q) = 0`. ✓
The warning in Rem. 2.5 is confirmed numerically: `1/(1+2γ) = 0.4641596`, and `f_q'(1) =
(1-q)/2 - qγ` is `+4.48e-3` at `q=0.46` but `-4.35e-5` at `q=0.4642` and `-0.4695` at `q=0.9`.
For the impostor at `q = 0.9, ε = (1-q)/4π²`: `(Φ_q∘𝔉_ε)' > 0` at all 500 sample points of
`[1,6]`, but is `≤ 0` at 37 of 99 sample points of `(0,1)` — exactly the failure the remark
predicts if one forgets the shift. **Nit:** the remark rounds `1/(1+2γ)` down; `≈ 0.4641`
should be `≈ 0.4642`.

**3.6 (extra) `prop:closedform`(4) leaves a bald claim.** "The restriction to `[1,∞)` is
necessary for every `q ∈ (0,1)`: `G_q'` always has an interior zero, only its location moving."
The source at least exhibits four zero locations; the paper drops them and gives no argument.
The proof is one clause — `G_q'(x) = (1-q)(x+½) + qψ(x+1) → -∞` as `x → -1⁺` while
`G_q'(1) > 0`, so IVT — and should be added, or the sentence deleted.

**Nothing else failed.** Every displayed constant I recomputed (`ε_T = q/(8π³(T+1)²)`,
`osc = 8π²ε_T = q/(π(T+1)²)`, `f_q''(T)-f_q''(T+1) = q/T²`, `Δ²Φ_q(n) = q ln(1-(n+1)^{-2})`,
`|Δ²Φ_q(n)| ≤ q/n(n+2)`, `𝔉_q(1)=1`, `𝔉_q(3)=6` at `q = 0.1, 0.5, 0.9`) is right, and the
`prop:H4` witness is verified 2-concave on `[T,T+1]` (max `f'''` strictly negative) at six
`(q,T)` pairs.

---

## 4. As a journal referee (*Aequationes Math.* / *JMAA* short note)

### 4.1 Significance and scope — honestly framed, and that is the paper's strength
The note does exactly what §1.4 says: it applies MZ's order-2 theorem to one new worked family
and sharpens the surrounding picture. For *Aequationes* this is a natural fit — MZ's tutorial
appeared there (98 (2024) 455–481) and Moak's `Γ_q` paper before it (20 (1980) 278–285), so the
journal's readership owns both halves of the context. The self-scoping sentence — "It is an
application and a sharpening in one worked family, not a new uniqueness theorem and not a new
phenomenon" (§1.4, closing) — is the right register and I would not soften it. This level of
prior-art candour is unusual and should be preserved verbatim through revision.

**What actually carries the paper** (and should be foregrounded):
- **`prop:G` + `cor:least-order`** — the explicit convex impostor with an amplitude window
  proportional to `1-q`, tying the failure of the classical *hypothesis* to the failure of the
  classical *conclusion*. This is the one genuinely new mathematical mechanism.
- **`thm:F-selfcontained` + `prop:H4`** — the elementary quantitative proof, its `osc` bound,
  and the matching witness showing no bounded window suffices (sharp to a factor `π`).
- **`thm:F`** — headline by *statement*, but its proof is a hypothesis check; it earns its
  place as the organizing result, not as a contribution.

**Supporting:** `prop:sandwich`, `prop:invariant` (the `{1,3}` count is a pretty observation
and the figure sells it), `prop:degen`, `thm:stirling`.

**Cuttable / demotable** (see §5 for the mechanics):
- **§6 (fork lemmas) is the weakest section** and the one a referee will question. `prop:fold`
  is, by the paper's own admission, "a change of variables and nothing more"; `prop:fork1` is a
  two-line computation; `prop:fork2` is a nice but off-topic characterization; and the section
  ends with the one false sentence in the paper (§1.2 above). None of it is used anywhere else
  except a single sentence in Open problem 8.1. **Recommendation: compress §6 to one remark**
  (roughly: `M_q` is non-associative for every `q ∈ (0,1)`, because `M^Φ` is associative only
  for `Φ = k·id`; hence the fold has no successor with the rank recurrence) and move
  `prop:fold`'s content into the Open problem 8.1 paragraph where it is actually used.

### 4.2 Does the introduction earn its first page?
Mostly yes, but it runs to **2.3 pages** (pp. 2–4) against a 1.5-page target.
- **§1.1–§1.3 earn it.** The mechanism paragraph in §1.2 ("`Δ Φ_q(n) → 1-q`, which vanishes only
  at `q=1`, whereas `Δ²Φ_q(n) → 0` for every `q`") is the best paragraph in the paper: it states
  the whole thesis in four lines. Keep intact.
- **§1.4 "What is not new" is necessary but ~25% redundant.** It restates the Moak attribution
  that Rem. 4.6 gives again at full length, and restates the MZ attribution the abstract already
  carries. Keep the section — it is the paper's ethical core — but cut the Moak sentences to a
  pointer ("see Rem. 4.6") and let Rem. 4.6 carry the detail once.
- **§1.5 "Plan" does not earn its space** in a note this short, especially with a table of
  contents on p. 1 and a "Results" subsection above it. Delete (≈12 lines).
- The promotion of Prop. H to **Theorem 3.8** slightly undercuts §1.4's disclaimer. Either keep
  it a Proposition (source's choice) or add half a sentence at 3.8 recalling that it re-proves,
  in a smaller category, what 3.4 already gives.

### 4.3 Notation clashes — two are real
1. **`T` is overloaded (serious).** `\Tri` prints as `T` for the triangular polynomial (69 uses)
   while `T` is also the bare interval endpoint in `[T,T+1]`, in `(C_2^{[T]})`, in 3.8(b), in
   4.4 and in Rem. 4.5 (17+ uses). They are two pages apart in §4 and one page apart in §5.
   **Fix:** rename the triangular polynomial `τ(x) = x(x+1)/2` (one macro edit; `\Tri` already
   abstracts it), or rename the interval endpoint to `c` — which the proof of 3.8(a) already
   uses for exactly that role.
2. **`p` is overloaded (serious).** `p` is the order of convexity (`p`-convex, `p = 2`,
   `f^p_n[g]`) *and* the periodic defect `p := f - f_q` (Lem. 3.7, Thm. 3.8, `p_ε` in Prop. 4.1,
   `osc_ℝ p''` in Prop. 4.4). They collide inside the proof of 3.8, which says "For `C^3`
   functions, `2`-convexity means `f''' ≥ 0`" two lines after `p := f-f_q`. Worse, **Prop. 4.4's
   statement writes `osc_ℝ p''` without ever defining `p` in that statement** — the reader must
   reach into the proof. **Fix:** rename the defect `w` (the companion paper's "wobble"), and
   define it in 4.4's statement.
3. **`χ` vs `φ`: correctly handled.** Renaming the source's `φ` to `χ` avoids shadowing `Φ_q`;
   `\varphi`/`\phi` occur zero times. No action.
4. **`κ` vs `α`.** Reciprocals, both earn their keep (`α` in the Lambert closed forms, `κ` in the
   Stirling and degeneration statements), but `κ = q/(1-q)` is **defined four times** (§2.1,
   §5 opening, Prop. 5.3, Thm. 5.4). Define once; delete three.
5. Minor: `𝔉` (generic solution), `𝔉_q` (the object) and `𝔉_ε` (the impostor) differ only by
   subscript, and `ε` vs `q` is a thin distinction at subscript size. Consider `𝔊_ε` for the
   impostor.

### 4.4 The figure
`fig:Fq` **earns its place** — arguably the most persuasive object in the paper. The two-panel
design is the right call: log axis on the left to show the whole family against `Γ(x+1)` and the
negative-`T` region, linear zoom on `[0.8,3.4]` on the right to show the envelope reversal and
make the two marked crossings `(1,1)`, `(3,6)` visible. Caption is self-contained and states the
`T ≤ 0` drawing convention. Keep. Only shrink from `\linewidth` to `0.88\linewidth` (saves ~1/5
page, still legible at 10pt).

### 4.5 The 8 uncited bibliography entries
`aczel1966, borges2004, corless1996, grossman1972, kcg1990, kuczma1968, nivanen2003, tsallis1988`
— copied from paper 1's `refs.bib` per `NOTATION.md` and then not used. `amsplain` silently
drops them, so the PDF is unaffected, but they should not ship. Triage:
- **`corless1996` — cite it.** The principal Lambert `W` is used in the abstract, §1.1, §2.1,
  Def. 2.1, Thm. 3.4 and §7, and the paper currently gives it **no reference at all**. This is
  the one real bibliographic gap.
- **`tsallis1988`, `borges2004`, `nivanen2003` — cite in §1.4.** That paragraph already argues
  about `ln_q`, `⊗_q` and the Tsallis lineage; one citation each costs nothing and makes the
  prior-art positioning that the paper depends on verifiable.
- **`aczel1966`, `kuczma1968`, `kcg1990` — cite once or drop.** The natural home is §1.2, at
  "composing any solution with a 1-periodic perturbation … gives another", which is the standard
  functional-equations fact.
- **`grossman1972` — drop.** Non-Newtonian calculus is not touched anywhere in this note.

### 4.6 Typesetting
- **0 overfull hboxes.** Good.
- **8 underfull hboxes (badness 10000), all in Table 2** (`sections/formal.tex`, the Lean table).
  Visible on p. 17 as ragged gaps inside the "Lean declaration" column. **Fix:** add
  `\raggedright` (or `\RaggedRight`) to the `p{}` column specs.
- **Table 2 floats out of its section.** It is referenced in §7 (p. 16) but lands at the top of
  **p. 17, inside §8**, wedged between Open problem 8.1 and Open problem 8.2. Ugly and confusing.
  **Fix:** `\begin{table}[H]` (the `float` package is already loaded) or place it immediately
  after the referencing sentence.
- **The table of contents spills two lines onto p. 2** ("8. Open problems", "References"), above
  the start of §1. For a note of this length neither *Aequationes* nor *JMAA* prints a TOC.
  **Delete `\tableofcontents`** — it fixes the spill and saves ~0.8 page.
- **References begin at the foot of p. 17** with a single entry, then continue on p. 18. This
  resolves itself once the TOC goes and §6 is compressed.
- `\date{\today}` prints "August 25, 2026". Fix or remove before submission.
- **16 dead macros** in `main.tex` inherited from paper 1 (`\C \N \Z \Q \Tq \wright \lociA
  \lociB \Ltan \Rtan \disc \ev \aplus \aminus \fatou \slog`). Strip before arXiv.
- The MSC comment in `main.tex` still says "author's provisional choice — confirm before
  submission". The printed set (39B22; 33B15, 26A51, 39A06, 68V20) is appropriate; resolve the
  comment.

---

## 5. Trimming plan: 18 pp → ≈14 pp, content-preserving

Current allocation (from `build/main.toc` and `main.aux`): title/TOC 1.0 · intro 2.3 · prelim 2.0
· main 3.2 · sharpness 2.4 · properties 3.7 · forks 1.3 · formal 1.0 · open 0.9 · refs 1.3.
Targets in `NOTATION.md` were 1.5/1.5/3/2/2.5/1/0.75/0.5. Nothing below deletes a proved
statement; everything is compression or relocation.

| # | Section | Action | Saves |
|---|---|---|---|
| 1 | front matter | **Delete `\tableofcontents`.** Fixes the 2-line spill onto p. 2; no short-note venue prints one. | **0.8** |
| 2 | §1.5 | **Delete "Plan"** entirely — redundant with §1.3 and (formerly) the TOC. | 0.15 |
| 3 | §1.4 | Cut the three Moak sentences to "the phenomenon is Moak's (Rem. 4.6)"; let Rem. 4.6 carry it once. Keep the Suyari/Niven–Suyari and MZ attributions in full. | 0.15 |
| 4 | §2.1 | Merge with §1.1: §1.1 keeps the narrative setup, §2.1 keeps only the derivative signs, the inverse formula and the isomorphism sentence. Currently the two restate `Φ_q, Φ_q', A_q, e_q` almost verbatim one page apart. Delete the duplicate `κ` definition. | 0.35 |
| 5 | §3.4 | **Rem. 3.10 (the `C²` refinement)** carries a 10-line proof sketch inside a remark. Keep the two statements (`f''` nondecreasing on no interval of length `≥1`; `osc ≤ q/T²` with the exact period decrement) and cut the sketch to its two inequalities, citing Lem. 3.2(5). | 0.2 |
| 6 | §4 | Merge the closing clauses of Rem. 4.3 and Rem. 4.5 (both end on "what is sharp / what is essential"); keep "What is sharp is Cor. 4.2" in 4.3 only. | 0.2 |
| 7 | §5 | (a) Figure to `0.88\linewidth` (0.2). (b) **Delete the closing paragraph** (`properties.tex` 206–213): it restates Thm. 5.4(4) in words immediately after 5.4(4) states it, and re-derives the `κ→∞` point already made in Prop. 5.3 — pure duplication; keep only the three illustrative numbers (0.3). (c) Compress Prop. 5.3's proof of (2)–(3): the bootstrapping in (3) is six lines for a `y→0` claim (0.2). (d) Halve the three connective paragraphs (lines 38–39, 76–79, 94–97) — each currently re-explains the sandwich (0.2). (e) Fold Thm. 5.4(3)–(4) into a **remark** after the theorem, leaving (1)–(2) — the exact identity and the two-sided bound — as the theorem (0.2). | **1.1** |
| 8 | §6 | **The big one.** Reduce to a single **remark** in §5 or a half-page §6: keep Prop. 6.2 (`M^Φ` associative iff `Φ = k·id`) as the one numbered statement — it is the only result of independent interest — and demote Prop. 6.1 and Prop. 6.3 to two sentences each, with 6.3's content moved into the Open problem 8.1 paragraph, which is the only place it is used. Fix the false sentence (§1.2 above) while doing it. | **0.9** |
| 9 | §7 | Keep the content; fix the float (`[H]`) and add `\raggedright` to Table 2's columns. Trim the "Scope note" column prose by ~15%. | 0.1 |
| | | **Total** | **≈ 3.95 pp → 14 pp** |

Two things I would **not** cut, against the page pressure: the §1.4 "What is not new" subsection
(minus the Moak duplication) and the honesty clause in Rem. 4.6. They are why this note is
publishable rather than merely correct.

---

## 6. Verdict

**Needs one author pass — then it is ready.** The mathematics is sound: I re-derived or
numerically verified every constant and every non-trivial inequality in the fifteen numbered
statements and found no error. Transcription fidelity from `theorems/deformed_factorial.md` is
excellent — fourteen of fifteen items are identical in hypotheses and conclusion, the two
deviations (`prop:G`'s closed window, Prop. H → Theorem) are deliberate and defensible, no
`[NUMERICAL]`, `[CITED]`-only or `[OPEN]` item is presented as proved, and all four honesty rules
in `NOTATION.md` are met.

**Blocking before submission (must fix):**
1. `sections/forks.tex` "there is nothing associative to fold above it" is **false** (`B_q` is
   associative) and is not in the source. §1.2 above has the one-sentence fix.
2. §7's "Every declaration named was checked with `#print axioms`" overstates `lean/STATUS.md`;
   weaken to the headline declarations (§2.4).
3. Verify **Moak 1980** at source. It appeared in *Aequationes Math.* 20 (1980) 278–285 — a
   referee for that journal is likely to know the paper, so an unverified second-hand
   attribution is the single highest-risk item in the submission. Same for Niven–Suyari's third
   axiom (§8's closing paragraph).
4. Add `corless1996` for the Lambert `W`, which is currently used throughout with no reference.

**Should fix (revision quality):** the `T` and `p` notation collisions (§4.3); `p` undefined in
Prop. 4.4's statement; Table 2's float landing inside §8; the TOC spill; `≈0.4641` → `≈0.4642`;
the bald `G_q'` interior-zero claim in Prop. 2.3(4); the "at most two zeros" clause in Prop. 5.2;
the 7 remaining uncited bib entries; 16 dead macros; `\today`.

**Acceptance estimate, short-note venue.**
- ***Aequationes Mathematicae*** — good fit and the right home: MZ's tutorial (98 (2024)
  455–481) and Moak's `Γ_q` paper (20 (1980) 278–285) both appeared there, so the readership
  owns both halves of the context, and the journal publishes exactly this kind of worked
  Bohr–Mollerup family. After the pass above I would estimate **≈ 55–65%**, most likely reached
  through one "minor revision" round. The risk is not correctness but weight: because the paper
  itself declares the engine and the phenomenon to be prior art, the referee's decision turns
  entirely on whether Prop. 4.1 + Cor. 4.2 + Thm. 3.8 + Prop. 4.4 are enough. They are, in my
  judgement — but they must be foregrounded (§4.1), not buried behind Thm. 3.4 whose proof is a
  hypothesis check.
- ***JMAA*** — weaker fit (JMAA favours more machinery or greater generality than one worked
  family). **≈ 35–45%**.
- If *Aequationes* declines, *Journal of Difference Equations and Applications* or
  *Publicationes Mathematicae Debrecen* are natural second choices for a Krull-equation note.
