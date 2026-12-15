# Paper 14 -- style guide, macro table, and label registry

Manuscript: *Transcendence Forcing, Model-Theoretic Disjunction Independence, Archimedean Zero-Estimate Barriers, and Modular/p-Adic pi^pi Theory on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--13 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex`, `.bib`, and `.md` files, unified BibTeX keys `louderback-paper1` through `louderback-paper13`, full self-contained proofs with explicit epistemic provenance markers `[PROVED (unconditional)]`, `[PROVED (conditional)]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## 5D Master Space Framing
All results are formulated natively on the collapsed 5D elliptic master space
`M_5(tau) = {(s, u, r, a, b)}` (with `r = floor(r) + q`, `q = {r} in [0, 1)`)
established in Paper 8, lifting to the 6D modular bundle `M_6^{mod} -> M_{1,1}`
when `tau in H` varies.

## Files
- `main.tex` -- preamble, macros, theorem environments, two-part section includes.
- `sections/abstract.tex` -- cohesive two-part abstract.
- `sections/intro.tex` -- Section 1: Introduction, 14-paper program placement alongside Paper 13, 5D conventions, epistemic provenance legend.
- `sections/transcendental_forcing.tex` -- Section 2 (Part I): General transcendental operations, 1-rank avoidance vs. 2-rank anatomy, Global 2-vs-3-vs-4 Collapsed-Line Sharpness Theorem, 3-tier s-axis conservation, q-free dual leakage wall, C/H conjugate cancellation, universal (a,b)-free HL fold-partner theorem & exact (e,e) landmark.
- `sections/pi_pi_collapse_jets_groups.tex` -- Section 3 (Part I): Exact 60-digit (pi,pi) fold landmarks and Strip-2 partner, 5 new unconditional disjunctions, iterated Picard--Vessiot towers and [NULL] finite-PV obstruction, 5D jet defects and 7D Tanaka--Webster curvatures, minimal group-theoretic & motivic axiom hierarchy.
- `sections/model_independence.tex` -- Section 4 (Part I): Formal theory T_class (A1--A6), Master UFD Strong-Six/Strong-Four Ratio-Intersection Criterion, Total Surjective Free Exponential Extension Theorem, 14 verified flipping models, automorphism blindness, and Three-Tier Independence-Breaking Dichotomy.
- `sections/zero_tetration_poly_breakdown.tex` -- Section 5 (Part II): 0^^x Euler-trig encodings, Carlson/Bernstein uniqueness, q_max = 1/(1+pi), Genus-0 double Weierstrass fold, 57-digit Psi^{(m)}_{1,q} series for pi^pi, pure-rational Mobius breakdown G(w), E1--E4 decomposition, Wilson--Fermat cancellation and universal prime birth p*g_{p+1} = 4 (mod p), non-holonomic Diophantine barrier.
- `sections/archimedean_measures.tex` -- Section 6 (Part II): Zero-black-box Laurent--Schneider proof & Sylvester resultant measure for {pi^pi, pi^{i*pi}}, Barnes-G cancellation & q_bal, Exact Archimedean Parameter-Balance Deficit Theorem (Theta = 4/3 vs 2/3, kappa_min = 357.01 vs Zeilberger--Zudilin), universal polynomial-to-root bridge, and all four explicit effective measures + 125-dps LLL/PSLQ census.
- `sections/modular_nesterenko_padic.tex` -- Section 7 (Part II): Unconditional Nesterenko rank-3 at tau_{pi^pi} = i*ln(pi)/2 and S-dual tau_inv, modular dichotomy and 1-slot [NULL] barrier, complete Heegner-9 analytic-rank-0 CM curve atlas, universal unconditional p-adic self-power transcendence across all 9 curves, 9-fold simultaneous Brumer independence at p_{all9} = 15073, and p-adic 5D Strip-1/Strip-2 Construction-A theorems.
- `sections/formal_open.tex` -- Section 8 (Part II): Machine-checked Lean 4 ledger (verbatim declarations from TranscendenceModels5D.lean, OperatorCollapse5D.lean, ModuloPrimes5D.lean), 8-script computational verification audit, and consolidated open problems.
- `refs.bib` -- 7-bit ASCII BibTeX bibliography.

## Primary mathematical sources
- `../theorems/transcendental_operations_forcing_5d.md` (Section 2)
- `../theorems/pi_pi_unified_group_jets_5d7d.md` (Section 3)
- `../theorems/disjunction_independence_models_5d.md` (Section 4)
- `../theorems/zero_tetration_euler_trig_5d.md` (Section 5)
- `../theorems/pi_pi_polynomial_breakdown_5d.md` (Section 5)
- `../theorems/pi_pi_archimedean_interpolant_5d.md` (Section 6)
- `../theorems/pi_pi_effective_measures_5d.md` (Section 6)
- `../theorems/pi_pi_modular_nesterenko_padic_5d.md` (Section 7)
- `../lean/Hyperops/Groups/TranscendenceModels5D.lean` (Section 8)
- `../lean/Hyperops/Groups/OperatorCollapse5D.lean` (Section 8)
- `../lean/Hyperops/Groups/ModuloPrimes5D.lean` (Section 8)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper14
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Label registry
- Sections: `sec:intro`, `sec:trans-forcing`, `sec:pi-pi-jets-groups`, `sec:model-indep`, `sec:zero-tet-poly`, `sec:arch-measures`, `sec:mod-padic`, `sec:formal-open`.
- Section 2 (`transcendental_forcing.tex`): `thm:one-two-rank`, `thm:global-234`, `tab:three-rank-witnesses`, `thm:s-tier-trdeg`, `thm:dual-leakage`, `thm:ab-free-fold`, `tab:five-pair-census`.
- Section 3 (`pi_pi_collapse_jets_groups.tex`): `thm:pipi-fold-atlas`, `tab:pipi-fold-atlas`, `thm:pipi-five-disj`, `thm:pipi-pv-galois`, `thm:pipi-jets-tw`, `tab:pipi-tw`, `thm:group-motivic-hierarchy`.
- Section 4 (`model_independence.tex`): `def:tclass`, `lem:ufd-s6e`, `thm:total-ext`, `rem:zfc-boundary`, `thm:bm1-epi`, `thm:bm2-pipi`, `thm:bm3-dirichlet`, `thm:bm4-5d`, `thm:auto-blindness`, `tab:14-models`, `thm:three-tier-dichotomy`.
- Section 5 (`zero_tetration_poly_breakdown.tex`): `thm:zero-tet-limit`, `thm:zero-tet-psi`, `thm:zero-tet-weierstrass`, `thm:zero-tet-rank`, `thm:zero-tet-pipi-bridge`, `thm:base1-obstruction`, `thm:mobius-G`, `thm:x0-3-bridge`, `thm:E1-E2-G`, `thm:E3-E4-G`, `thm:prime-birth-barrier`, `tab:four-enc-G`.
- Section 6 (`archimedean_measures.tex`): `lem:bezout-zero-est`, `thm:laurent-schneider`, `thm:psi-det-laws`, `thm:arch-deficit`, `lem:poly-root-bridge`, `thm:hp-waldschmidt-conj`, `thm:gs-pair-measures`, `thm:dirichlet-measure`, `thm:bw-four-rank`, `tab:lll-census`.
- Section 7 (`modular_nesterenko_padic.tex`): `thm:nesterenko-pipi`, `tab:mod-pipi`, `tab:heegner9-atlas`, `thm:heegner9-padic`, `thm:padic-5d-towers`, `tab:heegner9-modp6`, `tab:heegner9-15073`.
- Section 8 (`formal_open.tex`): `tab:lean-ledger`, `tab:verif-scripts`, `openp:sch3-pipi`, `openp:arch-nesterenko`, `openp:padic-heegner`, `openp:elliptic-collapsed`.
