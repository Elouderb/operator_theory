# Paper 2 — style guide and label registry

Inherits everything from `../paper/NOTATION.md` (engine, packages, macros, prose rules, "no new
mathematics"). Additions and the registry for this note only.

## Source of truth
`../theorems/deformed_factorial.md` (refereed) and, for section `sec:hier`,
`../theorems/deformed_hierarchy.md` (refereed; report `deformed_hierarchy_REFEREE.md`) — every
numbered statement in this note is one of their statements, with the same hypotheses. Prior-art positioning: `../research/prior_art_round2.md`
Part A and `../literature/deformed_arithmetic_prior_art.md`. Construction A facts may be cited
to paper 1 (key `louderback2026` — the arXiv preprint; fill the arXiv id as `to appear`) or to
`../lean/STATUS.md` for certified items.

## Extra macros (defined in main.tex)
| macro | renders | meaning |
|---|---|---|
| `\Fq` | `\mathfrak{F}_q` | the deformed factorial |
| `\Gimp` | `\mathfrak{G}_\varepsilon` | the convex impostor of Prop. `prop:G` |
| `\Tri` | `\tau` | the triangular polynomial `\tau(x) = x(x+1)/2` (the letter `T` is reserved for the interval endpoint in `[T,T+1]`; the Lean name is `Hyperops.T`) |
| `\osc` | `osc` | oscillation |
| `\Fhier{k}` | `\mathfrak{F}^{[k]}_q` | level-`k` member of the hierarchy; `\Fhier{1}` is `\Fq` |
| `\Gimpk` | `\mathfrak{G}^{[k]}_\varepsilon` | the level-`k` impostor of `thm:hierB` (at `k=1`: `\Gimp`) |
Paper-1 macros available: `\Phiq \Aq \Mq \alq \W \Om \eq \lean{}` etc. `\kappa = q/(1-q)` is
defined **exactly once**, in the opening display of section `sec:prelim`; never redefine it.
The periodic defect `f - f_q` is `w` (not `p`, which is reserved for the order of convexity);
it must be defined in the statement of every result that mentions it.

## Fixed notation
- `\Fq(x) = \Phiq^{-1}[(1-q)\,\Tri(x) + q\ln\Gamma(x+1)]`, `x > -1`; recurrence `(R)`:
  `\Fq(x+1) = \Aq(\Fq(x), x+1)`, normalization `\Fq(0) = \eq`.
- Generator coordinates: `f(x) := \Phiq(\Fq(x-1))`, `x > 0`; Krull's equation `(K)`:
  `f(x+1) - f(x) = \Phiq(x)` with `f(1) = 0`. **State the unit shift once, prominently.**
- `p`-convexity in the Marichal–Zenaïdi sense (all divided differences of order `p+1`
  nonnegative; for `C^p` functions: `f^{(p)}` nondecreasing). "Eventually" = on a neighbourhood
  of `+\infty`.
- `\psi = \Gamma'/\Gamma` (digamma), `\psi'`, `\psi''`.
- Hierarchy (`sec:hier`, from `deformed_hierarchy.md` Defs. 0.1–0.3): generator coordinates
  `G^{[k]} = (1-q)P_k + q L_k` with `P_k(x) = \binom{x+k}{k+1}` (**`P_1 = \Tri`**; never write
  `\Tri` at a level `> 1`) and `L_k = \sum_m c_{k,m}(x)\lambda_m(x+1)`,
  `\lambda_m(x) = \zeta'(-m,x) - \zeta'(-m)`; recurrence `(R_k)` = `eq:Rk`, Krull equation
  `(K_k)` = `eq:Kk` with inhomogeneity `g_k = G^{[k-1]}`; unit-shifted coordinates
  `f_k(x) = G^{[k]}(x-1) = (1-q)\mathcal P_k + q\ell_k`; `\delta_k = -f_k^{(k+2)} > 0`. The
  perturbation is again `w_\varepsilon`, with window
  `\varepsilon^{\max}_k(q) = (1-q)(2\pi)^{-(k+1)}`.

## Label registry (use exactly these; auxiliary labels `sec:`-prefixed)
Sections: `sec:intro sec:prelim sec:main sec:sharp sec:hier sec:prop sec:forks sec:formal sec:open`
(`sec:hier` sits between `sec:sharp` and `sec:prop`; keep that `\input` order in `main.tex`.
The subsection `What is not new` of `sec:intro` now carries the label `sec:intro-notnew`,
referenced from `sec:intro` itself and from `sec:hier`.)
Statements: `def:Fq lem:transport prop:closedform thm:F thm:F-selfcontained prop:G cor:least-order
prop:H4 prop:sandwich prop:monoq prop:invariant prop:degen thm:stirling prop:fork2 rem:fold`
Hierarchy statements (2026-08 addition): `def:Fk lem:sign thm:hierA thm:hierB thm:hierD thm:hierE
rem:wrongorder rem:invariant2`
(retired in the 2026-08 revision: `prop:fork1` and `prop:fold`, whose content is now unnumbered
prose in `sec:forks`; do not reintroduce the labels.)
Tables/figures: `tab:hyp fig:Fq`
(retired 2026-08-27: `tab:hypk`. The `p = 2` and `p = k+1` hypothesis tables are now one
three-column table, `tab:hyp`, sited in `sec:main` — columns "Theorem 3.3 asks | at `p = 2`,
`g = \Phiq` | at `p = k+1`, `g = g_k`" — and `sec:hier` refers to its right-hand column from
`thm:hierA` and to it "one order lower" from `thm:hierD`. Do not reintroduce `tab:hypk`.)
Equations: `eq:Fq eq:R eq:K eq:Rk eq:Kk` (the displays `(E)` in `sec:prop` and `(M)` in
`prop:monoq` carry a `\tag` only, no label)

## Citation keys (bib agent fills; all others already in ../paper/refs.bib may be copied)
New: `marichal2024 mzbook2022 moak1980 niven2009 suyari2006 rassias2007 webster1997 krull1949
louderback2026`; added 2026-08 for `sec:hier`: `barnes1900 vigneras1979` (**neither verified at
source**; see the `% LEAD:` comment in `refs.bib` and the honesty rules below). Copied from ../paper/refs.bib: `krull1948 artin1964 kuczma1968 kcg1990
borges2004 nivanen2003 tsallis1988 corless1996 mathlib2020 lean4 aczel1966`. All 22 entries are
cited; `grossman1972` was removed. Cite `corless1996` at every first use of the Lambert `W`.

## Length targets (pages)
abstract ≤ 185 words; intro 2.5; prelim 1.5; main 4; sharpness 2; hierarchy 5; properties 4;
forks 1; formal 1.5; open 1.5. Total ≈ 24. (Revised 2026-08: the note was 17 pp before the
hierarchy section, `prop:monoq` and `rem:fold` were added. The hierarchy section overshoots the
3–3.5 pp it was scoped at, because it carries five numbered statements with proofs, the MZ
hypothesis table and two remarks; trim there first if length must come down.)

**trimmed 2026-08-27 (consolidation).** Actual, from `build/main.aux` after the clean rebuild —
first page of each section, so a section's length is the gap to the next entry:

| section | before | after |
|---|---|---|
| front matter + `sec:intro` | 1–3 (3.0) | 1–3 (3.0) |
| `sec:prelim` | 4 (1.0) | 4 (1.0) |
| `sec:main` | 5–8 (4.0) | 5–8 (4.0) |
| `sec:sharp` | 9–10 (2.0) | 9–10 (2.0) |
| `sec:hier` | 11–15 (5.0) | 11–15 (5.0) |
| `sec:prop` | 16–19 (4.0) | 16–18 (3.0) |
| `sec:forks` | 20 (1.0) | 19 (1.0) |
| `sec:formal` | 21–22 (2.0) | 20–21 (2.0) |
| `sec:open` | 23 (1.0) | 22 (1.0) |
| references | 24 (1.0) | 23 (1.0) |
| **total** | **24** | **23** |

The trim was compression only: no numbered statement was deleted and no hypothesis or conclusion
was reworded. The proofs of `thm:hierA`, `thm:hierB`, `thm:hierD` and `prop:H4` are now
`\begin{proof}[Proof sketch]`, each preceded by a `%` comment naming the full argument in
`../theorems/` (Thm. A, Thm. B, Lem. D.0 + Thm. D of `deformed_hierarchy.md`; Prop. 4.4 of
`deformed_factorial.md`) — a source comment, not a printed citation, because this note may not
cite the `theorems/` files and `refs.bib` has no entry for them. `≤ 20 pp` was **not** reached:
the remaining body is at the compression floor, and closing the last 3 pp would require either
deleting numbered statements or shortening the sketches past the point where the paper still
carries its own arguments. See the card 9458edd4 log (author `opus-consol-C`) for the options.

## Page-fit note (2026-08)
`rem:fold` in `sec:forks` carries a `\looseness=-1` with an explanatory comment: it is what
keeps the first page of `sec:formal` (which has a four-line footnote) from going Overfull by
~1.7pt. Re-check `Overfull`/`Underfull \vbox` in `build/main.log` after editing `sec:forks`,
`sec:formal`, or anything upstream that shifts the page breaks.

## Honesty rules specific to this note
- The uniqueness engine is Marichal–Zenaïdi's order-2 theorem; say so in the abstract's second
  sentence and cite it. The self-contained proof is a bonus, not the claim.
- The "order 1 fails / order 2 selects" phenomenon is Moak 1980 / MZ Remark 10.3 — new family, not
  new phenomenon. The Moak full text was not retrieved: cite via MZ and mark nothing as verbatim.
- The fold-then-interpolate architecture is Suyari / Niven–Suyari; cite and distinguish (their
  generator `ln_q`, fixed identity, endpoints `a+b-1`/`ab`).
- **Hierarchy (`sec:hier`), added 2026-08.** Everything numbered there is a statement of
  `../theorems/deformed_hierarchy.md` (refereed, round 1 clean) with identical hypotheses, under
  the level-`k` ↔ level-1 map of that file's header: `thm:hierA` ↔ Thm. A ↔ `thm:F`,
  `thm:hierB` ↔ Thm. B ↔ `prop:G`, `thm:hierD` ↔ Thm. D, `thm:hierE` ↔ Thm. E,
  `lem:sign` ↔ Lem. 2.3, `def:Fk` ↔ Defs. 0.1–0.3 + Lem. 0.4 + Thm. 0.7,
  `rem:wrongorder` ↔ Rem. 3.2 ↔ `sec:rem-p1`, `rem:invariant2` ↔ Prop. 6.2 + §6.4. Props. C and
  C.1 of that file (the self-contained `C^{k+2}` argument) are **deliberately omitted**; do not
  assert their conclusions in the paper without importing their proofs, since the paper may not
  cite the `theorems/` files. Three claims must not be softened or strengthened: the impostor is
  `j`-convex **eventually only** for `j < k` (globally only at `j = k`); the window endpoint
  `\varepsilon = (1-q)(2\pi)^{-(k+1)}` **is** admissible; and `\ell_k^{(k+1)} > 0` holds on
  **all** of `(0,\infty)`, with no domain restriction.
- **Prior art at `q = 1`.** The classical hierarchy (Barnes' `G`, the Vignéras multiple gamma
  functions, and their characterization at successive orders) is prior art and is flagged as
  such in `sec:intro`. `barnes1900` and `vigneras1979` were **not verified at source**; the
  identification of `e^{L_k}` with the multiple gamma functions past `k = 2` and the
  Lerch–Barnes identity `\lambda_1 = (x-1)\ln\Gamma - \ln G` are [CITED-unverified] and are
  said to be so in `sec:intro`. Nothing in `sec:hier` depends on either: `def:Fk` constructs
  `L_k` from scratch. `thm:hierD` is proved from `sec:thm-mz` at `p = k`, not from the
  attribution.
- Lean: cite only declarations that exist in `../lean/STATUS.md` at the time of writing. §formal
  now reports `Hyperops/DeformedFactorial.lean`. Two claims there are load-bearing and must not
  be softened: `#print axioms` is asserted for the *headline* declarations generally and for
  *every theorem* of `DeformedFactorial.lean`; and `thm:F-selfcontained` is **not**
  machine-checked --- only its abstract argument (`krull_unique`) is, the instantiation at
  `u = f_q` being blocked by the absence of a real digamma/polygamma in Mathlib. §formal must
  also keep the sentence that **nothing at level `k >= 2` is machine-checked**.
