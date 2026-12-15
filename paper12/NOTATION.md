# Paper 12 -- style guide, macro table, and label registry

Manuscript: *Universal Function Encodings, Boolean Circuits, Iterated Combinatorial Growth, and Algebraic Complexity on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--10 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex`, `.bib`, and `.md` files, unified BibTeX keys `louderback-paper1` through `louderback-paper11`, full self-contained proofs with explicit epistemic provenance tags `[PROVED]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## Files
- `main.tex` -- preamble, macros, theorem environments, Part I / Part II structure, section includes.
- `sections/abstract.tex` -- unified abstract spanning Part I and Part II.
- `sections/intro.tex` -- Section 1: Introduction (series completion alongside Paper 11, standing 5D conventions, two-part roadmap, epistemic provenance standards).
- `sections/poly_unification.tex` -- Section 2 (Part I): Continuous unification of the four polynomial encodings (E1--E4) and the $s = \pm 1$ mirror wall.
- `sections/universal_encoding.tex` -- Section 3 (Part I): Universal function encodings (global diffeomorphisms, meromorphic compression, Wiener algebra and bilateral $\ell^2(\mathbb{Z})$ operator, multivariate $C(K)$ and zero-$\sigma$ Construction-A ridge networks, rational derivative transport, Schwartz distributions).
- `sections/boolean_circuits.tex` -- Section 4 (Part II): 5D Boolean algebra, De Morgan/Sugeno--Weber duality, Schaefer Fourier flow, tropical limits, DAG/ABP/formula-to-nilpotent-rank compilation, and reliability rank profiles with Russo--Margulis velocity and the $S_n$-histogram `[NULL]` obstruction.
- `sections/iterated_boolean_combinatorics.tex` -- Section 5 (Part II): Higher-order iterated calculus on Boolean circuits, universal self-dual curvature $-2/3$, Shapley--Shubik Beta-moment tower and Hilbert-matrix Hankel PSD sandwich, threshold gates from $\partial_q^m F_{n,q}|_{q=-1}$, Stirling--Mobius duality, and the flagship Bonami--Beckner Mobius rank flow.
- `sections/iterated_growth_complexity.tex` -- Section 6 (Part II): Iterated measured-growth calculus ($\Psi^{(m)}_{1,q}$ ETH phase transition and integer forbidden gap, eigenfunction kernel collapse, iterated Borel-EGF ladder, polygamma stratification, $s = -1/3$ concavity wall, Laguerre--Bessel complete monotonicity, dilogarithm slope, multiplicative integration) and the unified combinatorial complexity atlas (canonical benchmarks plus 8 enumerative circuit/Boolean classes).
- `sections/det_perm_barriers.tex` -- Section 7 (Part II): Continuous $\det_n \leadsto \mathrm{perm}_n$ deformation ($q$-exterior algebra, isolated $\det_n$ LR-symmetry spike, $n=3$ Eisenstein DFT revival and generalized Polya no-go, Mignon--Ressayre Hessian identities and $7\times 7$ Grenet matrices, $q=1/2$ monotonicity transition and monotone ABP exponential lower bounds, and the Four-Barrier Complexity Audit vs. three barrier-free regimes).
- `sections/verification_open.tex` -- Section 8 (Part II): Consolidated verification ledger across all 6 Python verification scripts and open problems.
- `refs.bib` -- BibTeX bibliography.

## Primary mathematical sources
- `../theorems/poly_encoding_unification_5d.md` (Section 2)
- `../theorems/universal_function_encoding_5d.md` (Section 3)
- `../theorems/boolean_circuits_5d.md` (Section 4)
- `../theorems/iterated_combinatorics_boolean_5d.md` (Sections 5 and 6)
- `../theorems/iterated_growth_complexity_5d.md` (Section 6)
- `../theorems/det_perm_deformation_5d.md` (Section 7)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper12
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Symbol-clash discipline
- `r`: collapsed 5D continuous rank coordinate $r = \lfloor r \rfloor + q$ throughout; negative-$s$ magnitudes in Section 6 use $\rho_s := -s > 0$ or explicit $s = -\sigma < 0$ so as not to collide with either $r$ or $\rho(q) = q/(1-q)$.
- `\alpha`: Construction-A scale ratio $\alpha(q) := (1-q)/q$ in Sections 2, 3, and 6; clause density $\alpha = m/n$ in Section 4.3; linear sign-interpolation weight $\alpha(q) := 2q - 1$ in Section 7. Each section declares its local convention explicitly.
- `\rho`: Construction-A ratio $\rho(q) := q/(1-q)$ in Sections 2 and 6; Bonami--Beckner noise correlation $\rho \in [-1, 1]$ in Section 5; generating-function dominant singularity $\rho_{\mathrm{SP}}, \rho_{\mathrm{lab}}$ in Section 6. Each theorem states its local meaning explicitly.

## Label registry
- Sections: `sec:intro`, `sec:poly-unification`, `sec:universal-encoding`, `sec:boolean-circuits`, `sec:iterated-boolean`, `sec:iterated-growth`, `sec:det-perm`, `sec:verification-open`.
- Section 2: `thm:nilp-diag-homotopy`, `thm:fredholm-vieta`, `lem:bc-monotonicity`, `thm:sgamma-homotopy`, `tab:sgamma-num`, `thm:borel-lax`, `thm:mirror-wall`, `thm:unified-moduli`.
- Section 3: `thm:sneg-global`, `thm:spos-global`, `tab:weierstrass`, `thm:mero-compression`, `tab:mero-num`, `thm:wiener-shift-gibbs`, `tab:gibbs`, `thm:multivariate-uap`, `tab:multivariate-2d`, `thm:rank-calculus`, `thm:distributions`, `tab:dist-num`, `tab:func-atlas`.
- Section 4: `thm:boolean-demorgan`, `thm:schaefer-fourier`, `thm:tropical-limits`, `thm:dag-abp-compiler`, `thm:canonical-dims`, `tab:canonical-dims`, `thm:rank-russo-margulis`, `thm:pinch-radii`, `tab:pinch-table`, `thm:sn-obstruction`, `tab:sat-ensembles`.
- Section 5: `thm:higher-rm-curvature`, `tab:selfdual-curv`, `thm:shapley-hankel`, `thm:schaefer-threshold`, `thm:stirling-mobius`, `thm:bonami-beckner-flow`.
- Section 6: `thm:psi-phase-transition`, `prop:eigenfunction-kernel`, `thm:borel-ladder-reg1`, `thm:polygamma-hyperfact`, `thm:delta-concavity-cm`, `thm:three-level-int`, `thm:complexity-atlas`, `tab:canon-atlas`, `thm:eight-class-atlas`, `tab:eight-class-atlas`.
- Section 7: `thm:q-exterior`, `thm:lie-eisenstein`, `lem:mr-bounds`, `thm:hessian-grenet`, `tab:n4-jumps`, `thm:monotone-abp`, `thm:four-barriers`, `tab:barrier-audit`, `thm:barrier-free`.
- Section 8: `tab:verification-ledger`, `openp:inf-homotopy`, `openp:elliptic-meromorphic`, `openp:multivar-rank-tensor`, `openp:noise-rg-flow`, `openp:ltf-graphic-borel`, `openp:perm-stolarsky-multiplicity`.
