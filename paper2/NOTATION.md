# Paper 2 — style guide and label registry

Inherits everything from `../paper/NOTATION.md` (engine, packages, macros, prose rules, "no new
mathematics"). Additions and the registry for this note only.

## Source of truth
`../theorems/deformed_factorial.md` (refereed) — every numbered statement in this note is one of
its statements, with the same hypotheses. Prior-art positioning: `../research/prior_art_round2.md`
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

## Label registry (use exactly these; auxiliary labels `sec:`-prefixed)
Sections: `sec:intro sec:prelim sec:main sec:sharp sec:prop sec:forks sec:formal sec:open`
Statements: `def:Fq lem:transport prop:closedform thm:F thm:F-selfcontained prop:G cor:least-order
prop:H4 prop:sandwich prop:invariant prop:degen thm:stirling prop:fork2`
(retired in the 2026-08 revision: `prop:fork1` and `prop:fold`, whose content is now unnumbered
prose in `sec:forks`; do not reintroduce the labels.)
Tables/figures: `tab:hyp fig:Fq`
Equations: `eq:Fq eq:R eq:K`

## Citation keys (bib agent fills; all others already in ../paper/refs.bib may be copied)
New: `marichal2024 mzbook2022 moak1980 niven2009 suyari2006 rassias2007 webster1997 krull1949
louderback2026`. Copied from ../paper/refs.bib: `krull1948 artin1964 kuczma1968 kcg1990
borges2004 nivanen2003 tsallis1988 corless1996 mathlib2020 lean4 aczel1966`. All 20 entries are
cited; `grossman1972` was removed. Cite `corless1996` at every first use of the Lambert `W`.

## Length targets (pages)
abstract ≤ 150 words; intro 1.5; prelim 1.5; main 3; sharpness 2; properties 2.5; forks 1;
formal 0.75; open 0.5. Total ≈ 12–14.

## Honesty rules specific to this note
- The uniqueness engine is Marichal–Zenaïdi's order-2 theorem; say so in the abstract's second
  sentence and cite it. The self-contained proof is a bonus, not the claim.
- The "order 1 fails / order 2 selects" phenomenon is Moak 1980 / MZ Remark 10.3 — new family, not
  new phenomenon. The Moak full text was not retrieved: cite via MZ and mark nothing as verbatim.
- The fold-then-interpolate architecture is Suyari / Niven–Suyari; cite and distinguish (their
  generator `ln_q`, fixed identity, endpoints `a+b-1`/`ab`).
- Lean: cite only declarations that exist in `../lean/STATUS.md` at the time of writing. §formal
  now reports `Hyperops/DeformedFactorial.lean`. Two claims there are load-bearing and must not
  be softened: `#print axioms` is asserted for the *headline* declarations generally and for
  *every theorem* of `DeformedFactorial.lean`; and `thm:F-selfcontained` is **not**
  machine-checked --- only its abstract argument (`krull_unique`) is, the instantiation at
  `u = f_q` being blocked by the absence of a real digamma/polygamma in Mathlib.
