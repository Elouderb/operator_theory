# Paper 11 -- style guide, macro table, and label registry

Manuscript: *Arithmetic, Primes, pi^pi Transcendence, and Complex-Dual 7D CR Geometry on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--10 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex`, `.bib`, and `.md` files, unified BibTeX keys `louderback-paper1` through `louderback-paper10` plus companion `louderback-paper12`, full self-contained proofs with explicit epistemic provenance markers `[PROVED]`, `[PROVED (unconditional)]`, `[PROVED (computer-assisted)]`, `[PROVED (conditional)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## 5D Master Space Framing
All results are formulated natively on the collapsed 5D elliptic master space
`M_5(tau) = {(s, u, r, a, b)}` (with `r = floor(r) + q`, `q = {r} in [0, 1)`)
established in Paper 8, lifting to the 6D modular bundle `M_6^{mod} -> M_{1,1}`
when `tau in H` varies.

## Files
- `main.tex` -- preamble, macros, theorem environments, section includes.
- `sections/abstract.tex` -- cohesive two-part abstract.
- `sections/intro.tex` -- Section 1: Introduction, 12-paper program placement, two-part narrative, roadmap, provenance.
- `sections/modulo_arithmetic.tex` -- Section 2 (Part I): Modulo-m arithmetic, master modulus m=12, periodic mod-sawtooths, companion graphs.
- `sections/primes.tex` -- Section 3 (Part I): Prime numbers, Euler--Hadamard fold duality, Primality Triad, Kummer/SS sieves, primorial Borel-k gap-skipping, rank profiles.
- `sections/pi_arithmetic_synthesis.tex` -- Section 4 (Part I): Complex-Euler transcendence, rational-Taylor pi^pi, Pad\'e barrier, four-pillar Archimedean and p-adic synthesis.
- `sections/complex_sphere.tex` -- Section 5 (Part II): Complex unit n-sphere hierarchy S^3 < S^5 < S^7 < S^9, L_1^C transverse unknot, pinch ladder, Sigma_5^{(-1)}, elliptic S^9.
- `sections/cr_geometry_7d.tex` -- Section 6 (Part II): Intrinsic 7D Tanaka--Webster geometry, closed Reeb orbits, 3D Legendrians, Fubini--Study projection.
- `sections/dual_numbers.tex` -- Section 7 (Part II): Dual, hyperdual, complex-dual numbers on 5D and Universal A_kappa contraction.
- `sections/verification_open.tex` -- Section 8: Computational verification ledger (all 7 scripts) and consolidated open problems.
- `refs.bib` -- ASCII BibTeX bibliography.

## Primary mathematical sources
- `../theorems/modulo_arithmetic_5d.md` (Section 2)
- `../theorems/primes_5d.md` (Section 3)
- `../theorems/pi_pi_taylor_euler_5d.md` (Section 4)
- `../theorems/arithmetic_elliptic_pi_synthesis_5d.md` (Section 4)
- `../theorems/complex_sphere_5d.md` (Section 5)
- `../theorems/cr_geometry_7d_5d.md` (Section 6)
- `../theorems/dual_numbers_5d.md` (Section 7)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper11
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Label registry
- Sections: `sec:intro`, `sec:mod-arith`, `sec:primes`, `sec:pi-synthesis`, `sec:complex-sphere`, `sec:cr-geometry`, `sec:dual-numbers`, `sec:verif-open`.
- Section 2 (`modulo_arithmetic.tex`): `thm:mod-crt`, `rem:niso`, `thm:mod-periods`, `thm:small-moduli`, `thm:mod12-master`, `tab:mod12-monoids`, `tab:mod12-primes`, `thm:sawtooth-sieve`, `thm:mod-companion-graphs`.
- Section 3 (`primes.tex`): `thm:euler-hadamard-fold`, `thm:primality-triad`, `thm:kummer-sieve`, `thm:ss-filtration`, `thm:prime-growth-atlas`, `thm:zeta-li-rank`.
- Section 4 (`pi_arithmetic_synthesis.tex`): `thm:complex-euler-trans`, `thm:pipi-disjunctions`, `thm:pi-taylor-rank`, `thm:rational-taylor-rigidity`, `thm:pade-barrier`, `thm:four-pillar-bridge`, `thm:four-pillar-nesterenko`, `thm:four-pillar-pipi`, `thm:padic-pipi-trichotomy`, `tab:padic-msd`.
- Section 5 (`complex_sphere.tex`): `thm:cs-cr-transversality`, `thm:u1-breaking`, `thm:l1-unknot`, `thm:pinch-ladder`, `thm:sneg1-sphere`, `thm:elliptic-s9`.
- Section 6 (`cr_geometry_7d.tex`): `thm:tw-master`, `thm:tw-sneg1`, `tab:tw-eval`, `thm:reeb-dynamics`, `thm:legendrians-7d`, `thm:fubini-study`.
- Section 7 (`dual_numbers.tex`): `thm:dual-transport`, `thm:dual-l1`, `thm:dual-sphere`, `thm:modular-dual`, `thm:hyperdual-curvature`, `thm:complex-dual-akappa`, `tab:akappa-phases`.
- Section 8 (`verification_open.tex`): `tab:verif-ledger`, `openp:mod-cycles`, `openp:rh-primorial`, `openp:pipi-padic`, `openp:sphere-knots`, `openp:cr-yamabe-reeb`, `openp:dual-akappa`.
