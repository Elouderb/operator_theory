# Paper 9 -- style guide, macro table, and label registry

Manuscript: *Elliptic, Modular, p-Adic, Differential, and Transcendence Structures on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--8 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex` and `.bib` bodies, unified BibTeX keys `louderback-paper1` through `louderback-paper10`, full self-contained proofs with explicit epistemic provenance markers `[PROVED]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## 5D Master Space Framing
All results are formulated natively on the collapsed 5D elliptic master space
`M_5(tau) = {(s, u, r, a, b)}` (with `r = floor(r) + q`, `q = {r} in [0, 1)`)
established in Paper 8, lifting to the 6D modular bundle `M_6^{mod} -> M_{1,1}`
when `tau in H` varies. Fixed-strip slices `floor(r) = n` have strip weight `q = r - n`
(and analytically continued `q in R, C`), and fixed-phase discrete-rung towers embed
along `r_n = n + q_0` via Paper 8's Fixed-Phase Embedding Lemma.

## Files
- `main.tex` -- preamble, macros, theorem environments, section includes.
- `sections/abstract.tex` -- unified abstract.
- `sections/intro.tex` -- Section 1: Introduction, 10-paper series placement, roadmap, provenance, Lean 4 summary.
- `sections/modular_pf.tex` -- Section 2: Modular forms, cusp inflection, Picard--Fuchs equations, logistic Belyi map, Hecke action, and 2-torsion walls.
- `sections/padic_unified.tex` -- Section 3: p-adic formal groups, mod-p reductions, and the unified elliptic thread.
- `sections/lie_differential.tex` -- Section 4: Krichever--Novikov Lie algebroids, finite-gap Lame operators, and 5D differential constructions.
- `sections/boundaries_infinities.tex` -- Section 5: Complex directional infinities and boundary asymptotics on `M_5(tau)`.
- `sections/transcendence_frontier.tex` -- Section 6: Next-frontier pi^pi measures and Elliptic Ax--Schanuel transcendence.
- `sections/formal_open.tex` -- Section 7: Machine-checked Lean 4 ledger (67 public theorems in `EllipticModular5D.lean`) and consolidated open problems.
- `refs.bib` -- BibTeX bibliography.

## Primary mathematical sources
- `../theorems/modular_picard_fuchs.md` (Section 2)
- `../theorems/padic_elliptic_suq.md` (Section 3)
- `../theorems/unified_elliptic_thread.md` (Section 3)
- `../theorems/lie_algebroid_6d_kn.md` (Section 4)
- `../theorems/differential_constructions_6d.md` (Section 4)
- `../theorems/directional_infinities_6d.md` (Section 5)
- `../theorems/pi_elliptic_transcendence_frontier.md` (Section 6)
- `../lean/Hyperops/Groups/EllipticModular5D.lean` (Section 7: 67 verified public theorems)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper9
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Label registry
- Sections: `sec:intro`, `sec:modular-pf`, `sec:padic-unified`, `sec:lie-differential`, `sec:boundaries`, `sec:transcendence`, `sec:formal-open`.
- Section 2 (`modular_pf.tex`): `thm:cusp-e2`, `thm:cusp-poly`, `thm:pf-odes`, `thm:belyi-companion`, `thm:maass-legendre`, `thm:hecke-closure`, `thm:twotorsion-walls`.
- Section 3 (`padic_unified.tex`): `thm:kummer-cyclotomic`, `thm:rat-nonneg-s`, `tab:rat-zp`, `thm:ell-origin-dichotomy`, `thm:cartier-2x2`, `thm:bzero-miracle`, `thm:cm-matched-fgl`, `thm:padic-lambert`, `thm:padic-constr-a`, `thm:fp-s-neg1`, `thm:fp-constr-a-jets`, `thm:beta-gamma-duality`, `thm:fourfold-cm`, `thm:twistfree-companion`, `thm:j3456-four-regime`, `tab:j3456-traces`, `thm:fixed-twist`, `thm:modp-cusp`, `thm:seven-layer`, `tab:seven-layer`, `thm:chebyshev-dynamics`.
- Section 4 (`lie_differential.tex`): `thm:kn-codim0`, `thm:virasoro-h2`, `thm:kn-s-plus1`, `thm:expfam-curvature`, `thm:algebroid-strips`, `thm:cm-conic-witt`, `thm:extended-lie-nogo`, `thm:ambient-beta-sl2`, `thm:rank-calc-5d`, `thm:cartan-covariant`, `thm:strip12-pdes`, `thm:sl2-lax-triple`, `thm:modular-heat-burgers`, `thm:darboux-susy`, `thm:master-lame`, `tab:lame-atlas`, `thm:b-poisson-strip2`, `thm:contact-5d-vertical`.
- Section 5 (`boundaries_infinities.tex`): `lem:wright-sheets`, `thm:cardinal-rays`, `thm:conjugate-log`, `thm:five-region-sq`, `thm:strip2-complex-inf`, `thm:tropical-elliptic`, `thm:antipodal-q`, `thm:ell-r-bounded`, `tab:rank-asymmetry`, `prop:corner-audit`, `tab:boundary-faces`, `tab:corner-audit`.
- Section 6 (`transcendence_frontier.tex`): `lem:lipschitz-bridge`, `thm:hermite-pade`, `thm:waldschmidt-alg`, `lem:nvq-subgroup`, `thm:ell-ax-schanuel-s1`, `thm:ell-ax-schanuel-sm1`, `prop:cm-torsion-zeta`, `thm:nesterenko-torsion`, `thm:a0-uncond`, `thm:ell-schanuel-ww`, `thm:a0-cond`, `thm:tcusp-transcendence`, `tab:frontier-constants`.
- Section 7 (`formal_open.tex`): `tab:lean-part1`, `tab:lean-part2`, `openp:modular-pf`, `openp:padic-arith`, `openp:lie-diff`, `openp:boundaries`, `openp:transcendence`.
