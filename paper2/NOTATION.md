# Paper 2 — style guide and label registry

Unified manuscript: *Selection, wobbles, and obstructions in Construction A: rank flows, the
deformed factorial hierarchy, and sharp extremal windows*.

## Structure
- Front matter (`sections/abstract.tex`)
- Section 1: Introduction (`sections/intro.tex`)
- Section 2: Preliminaries (`sections/prelim.tex`)
- **Part I — Obstructions and selection on the multiplicative strip**
  - Section 3: Stationarity at multiplication and a no-go theorem for rank flows (`sections/nogo.tex`)
  - Section 4: Selecting the fractional-repetition continuation (`sections/selection.tex`)
- **Part II — The deformed factorial, higher-order hierarchy, and sharp extremal windows**
  - Section 5: The deformed factorial and the deformed Bohr--Mollerup theorem (`sections/main.tex`)
  - Section 6: Sharpness: why order one does not suffice (`sections/sharpness.tex`)
  - Section 7: The hierarchy: at level $k$, order $k$ fails and order $k+1$ selects (`sections/hierarchy.tex`)
  - Section 8: Sharp extremal windows over all periodic profiles (`sections/extremal.tex`)
  - Section 9: Properties of the deformed factorial (`sections/properties.tex`)
  - Section 10: The fork above the additive strip (`sections/forks.tex`)
- **Part III — Formal verification and open problems**
  - Section 11: Formal verification (`sections/formal.tex`)
  - Section 12: Open problems (`sections/open.tex`)

## Sources of truth
- Part I: `../theorems/no_go.md`, `../theorems/wobble_selection.md`; Lean: `Hyperops/NoGo.lean`,
  `Hyperops/RankFlow.lean`, `Hyperops/Wobble.lean`.
- Part II: `../theorems/deformed_factorial.md`, `../theorems/deformed_hierarchy.md`,
  `../theorems/window_sharpness.md` (§§1–5); Lean: `Hyperops/DeformedFactorial.lean`.
- Citations: `../literature/citation_verification.md`, `../research/prior_art_round2.md`.
- Companion paper: `louderback2026` (Construction A closed forms, degeneracy-locus
  characterization, and strips from rank 0 to pentation).

## Macros (defined in main.tex)
| macro | renders | meaning |
|---|---|---|
| `\R, \C, \N, \Z, \Q` | blackboard bold | standard number sets |
| `\Rpos` | `\mathbb{R}_{>0}` | positive reals (never alias `X := \Rpos`; `X` is the rank-flow vector field) |
| `\Phiq, \Aq, \Mq, \alq, \W, \Om, \eq` | Construction A objects | generator, addition, scalar action, `(1-q)/q`, Lambert `W`, `W(1)`, moving identity |
| `\lociA, \lociB` | `\mathcal{L}_1, \mathcal{L}_2` | degeneracy loci `{a+b=ab}` and `{a^b=ab}` |
| `\Ltan, \Rtan, \ev` | `L_u, R_v, \mathrm{ev}` | left/right strip tangents and point evaluation |
| `\lean{...}` | `\texttt{...}` | Lean identifier |
| `\Fq, \Tri, \Gimp` | `\mathfrak{F}_q, \tau, \mathfrak{G}_\varepsilon` | deformed factorial, triangular polynomial, level-1 impostor |
| `\Fhier{k}, \Gimpk` | `\mathfrak{F}^{[k]}_q, \mathfrak{G}^{[k]}_\varepsilon` | level-`k` hierarchy member and impostor |
| `\osc` | `\mathrm{osc}` | oscillation (`\max - \min`) |

Conventions:
- Rank-flow axioms are `(RF1)`–`(RF5)` (never `(F1)`–`(F5)`, reserved for Paper 1's locus equations).
- `\kappa = q/(1-q)` is defined once in Section 2 (`sec:prelim`).
- Periodic defect in Part I is `p(a,b)` (wobble); in Part II it is `w` (`p` is reserved for convexity order).
- Bernoulli oscillation in Section 8 is `\mathcal{B}_r := \osc_{[0,1]} B_r` (distinct from `\Om = W(1)`).

## Label registry
- Sections: `sec:intro sec:intro-notnew sec:prelim sec:nogo sec:selection sec:main sec:sharp sec:hier sec:extremal sec:prop sec:forks sec:formal sec:open`
- Part I statements: `def:nogo-generator lem:nogo-tangent rem:nogo-kernels thm:stationary rem:nogo-kink def:nogo-flow thm:nogo rem:F4 prop:wobble-counterexample lem:sel-periodic thm:bohr-mollerup cor:sel-selection prop:sharpness thm:kneser thm:doubling prop:locus-analytic rem:rank3`
- Part II statements: `sec:def-pconvex def:Fq lem:transport prop:closedform sec:rem-shift sec:lem-inhomog sec:lem-fq sec:thm-mz thm:F sec:rem-existence sec:rem-p1 sec:lem-defect thm:F-selfcontained sec:rem-division sec:rem-c2 prop:G cor:least-order sec:rem-window prop:H4 sec:rem-essential sec:rem-moak def:Fk lem:sign thm:hierA rem:wrongorder thm:hierB thm:hierD thm:hierE rem:invariant2 lem:reduction lem:green-kernel lem:bernoulli-extrema thm:sharp-window prop:smooth-approx prop:parabola cor:closed-forms cor:unrepairable prop:invariant prop:sandwich prop:degen prop:monoq thm:stirling sec:rem-stirling prop:fork2 rem:fold`
- Tables/figures: `tab:selection tab:hyp tab:windows fig:Fq sec:tab-lean`
- Equations: `eq:nogo-tangents eq:nogo-star eq:nogo-rawtangents eq:nogo-wobble eq:nogo-scalaraction eq:sel-recursion eq:sel-wobble eq:Fq eq:R eq:K eq:Rk eq:Kk eq:conv-rep`

## Honesty rules
- Marichal–Zenaïdi Theorem 1.4 (`sec:thm-mz`) is the cited uniqueness engine for `thm:F` and `thm:hierA`; never claim it as ours.
- Barnes (`barnes1900`) and Vignéras (`vigneras1979`) are verified at source (`literature/citation_verification.md` §§5–6); the Lerch–Barnes identity is proved in 3 lines in Section 7 from `thm:hierD`(a) + `mzbook2022` Ex. 1.6.
- Popoviciu's regularity theorem is NOT invoked: `prop:smooth-approx` is unconditional in `C^{k+1}`/`W^{k+1,\infty}`, `thm:sharp-window` is unconditional in the measure class `BV^k`, and `prop:parabola`(2) refutes `(C_2)` via elementary third divided differences.
- Bernoulli zero counts in `lem:bernoulli-extrema` are proved self-containedly via induction and Rolle's theorem.
- Lean scope notes in `sec:formal` must state exact theorem scope: `krull_unique` is abstract, uninstantiated at `f_q`, and assumes global `Differentiable ℝ u`; `invariant_set` certifies the positive root count only; `F_sandwich` certifies the non-strict bound only; `Fimp_convexOn` certifies non-strict `ConvexOn` in generator coordinates; `Wobble.lean` certifies `thm:bohr-mollerup`(1) and `prop:sharpness`(1) only; `tangent_of_strips` bridges an `E`-derivative + assumed one-sided derivatives to `(RF5)`; nothing in `sec:hier` ($k \ge 2$) or `sec:extremal` is machine-checked.
