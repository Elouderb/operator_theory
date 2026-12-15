# Paper 10 -- style guide, macro table, and label registry

Manuscript: *Measured Growth, Iterative Calculus, Polynomial and Taylor Encodings, and Quintic Galois Geometry on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--9 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex` and `.bib` bodies, unified BibTeX keys `louderback-paper1` through `louderback-paper9`, full self-contained proofs with explicit separation of null obstructions, computer-assisted symbolic/exhaustive steps, numerical remarks/tables, and open problems).

## Files
- `main.tex` -- preamble, macros, theorem environments, section includes.
- `sections/abstract.tex` -- unified abstract.
- `sections/intro.tex` -- Section 1: Introduction (completion of the ten-paper series on $\mathcal{M}_5(\tau)$).
- `sections/measured_growth.tex` -- Section 2: The 5D measured-growth function ($\Gamma$, Barnes $G$, hyperfactorial $H$, Kneser $\operatorname{slog}_e$, elliptic pole-growth ruler and inversion, 3-slice deformed factorial calibration).
- `sections/iterative_calculus.tex` -- Section 3: Iterative calculus on the 5D master space ($\Psi^{(m)}_{1,q}$, Strip-1/Strip-2 $m$-fold antiderivatives, elliptic Bell/Julia calculus, saddle-node and Whitney cusp blowup, Bernoulli-CGF $s$-derivatives, Beta-weighted Stolarsky averages).
- `sections/polynomial_encoding.tex` -- Section 4: Universal polynomial encodings across number systems and elliptic curves (scalar rigidity, matrix-rank / Hausdorff PSD / nilpotent $Q_P$, $\mathbb{C}/\mathbb{H}/\mathbb{O}$ root-folds, $\mathbb{J}_d$ jet algebras, $\Psi^{(m)}_{1,q}$ Stirling-1 inverse, elliptic division/Chebyshev, Abel pseudo-elliptic exception, Rosenlicht recovery).
- `sections/taylor_encoding.tex` -- Section 5: General Taylor series, exponential-type entirety rigidity, and analytic closure (rank-profile bijections, Two-Tier Convergence Law for $\Psi^{(m)}_{1,q}$, Hausdorff-to-Bernstein--Widder limit, Weierstrass infinite folds, infinite shift operator $Q_f$, Lambert-$W$ pinch radii and branch-point annihilation jump).
- `sections/quintic_galois.tex` -- Section 6: Quintic inverses, elliptic modular $T_5$-Hecke solutions, and $S_5 / A_5$ Galois geometry (Bring--Jerrard generator, Tschirnhaus reduction, 2-torsion wall $T_5$-Hecke solver, $S_n$ monodromy ladder, 4-pillar dictionary, Paper 5 hierarchy, $I^m[\operatorname{BR}]$ polynomial tower, numeric transcendence).
- `sections/formal_open.tex` -- Section 7: Machine-checked Lean 4 ledger (133 public theorems across `Quintic5D`, `TaylorPoly5D`, and `Collapse5D` Part 6) and open problems (including 5D Boolean/circuit complexity).
- `refs.bib` -- BibTeX bibliography.

## Primary mathematical sources
- `../theorems/measured_growth_6d.md` (Section 2)
- `../theorems/iterative_calculus_6d.md` (Section 3)
- `../theorems/polynomial_encoding_6d.md` (Section 4)
- `../theorems/taylor_encoding_5d.md` (Section 5)
- `../theorems/quintic_inverses_5d.md` (Section 6)
- `../lean/Hyperops/Groups/Quintic5D.lean` (41 public theorems)
- `../lean/Hyperops/Groups/TaylorPoly5D.lean` (66 public theorems)
- `../lean/Hyperops/Groups/Collapse5D.lean` Part 6 (26 public theorems)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper10
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Symbol-clash discipline
- `r`: collapsed 5D continuous rank coordinate $r = \lfloor r \rfloor + q$ throughout the paper; negative-$s$ magnitudes in Sections 2 and 4 use `\rho := -s > 0` to avoid colliding with $r$.
- `s`: power-mean duality exponent on the $(s, r)$ surface; auxiliary elliptic modulus parameter $s = k - k^{-1}$ inside Theorem `thm:hermite-t5-quintic` (declared locally).
- `\tau`: elliptic modular parameter in $\mathbb{H}$ in elliptic sections; exponential type $\tau$ of an entire function in Section 5.2--5.3; transcendental target number in Theorem `thm:br-numeric-galois`. Each theorem states its local meaning explicitly.

## Label registry
- Sections: `sec:intro`, `sec:measured-growth`, `sec:iterative-calculus`, `sec:polynomial-encoding`, `sec:taylor-encoding`, `sec:quintic-galois`, `sec:formal-open`.
- Section 2: `thm:spos-collapse`, `thm:s0-ruler`, `thm:sneg-stirling`, `tab:qgamma-curve`, `thm:harmonic-ladder`, `lem:kneser-diff`, `thm:kneser-tower`, `thm:three-tier-ruler`, `tab:three-tier`, `thm:ell-pole-ruler`, `thm:ell-inversion`, `thm:modular-limits`, `thm:deformed-factorial-3slice`.
- Section 3: `lem:psi-cauchy`, `thm:psi-poly-tower`, `thm:iterated-strips`, `tab:vm-volumes`, `thm:ell-psi-tower`, `tab:ell-sophomore`, `thm:bell-v-derivs`, `thm:ell-julia-bell`, `tab:bistable-derivs`, `thm:ell-tet-antideriv`, `thm:fold-cusp-blowup`, `thm:bernoulli-cgf`, `thm:beta-stolarsky`.
- Section 4: `thm:scalar-poly-rigidity`, `thm:matrix-rank-encoding`, `thm:hypercomplex-root-folds`, `thm:jet-diffeo`, `thm:psi-stirling-basis`, `thm:ell-div-chebyshev`, `thm:ell-transcendence-pseudo`, `thm:rosenlicht-recovery`, `tab:poly-comparison`.
- Section 5: `thm:rank-profile-bijection`, `tab:taylor-profiles`, `thm:ell-rank-profile`, `thm:two-tier-psi`, `tab:two-tier-num`, `thm:laplace-borel`, `thm:weierstrass-folds`, `prop:inf-shift-op`, `thm:rat-radius-closure`, `tab:pinch-jump`, `thm:ell-radius-closure`, `tab:taylor-comparison`.
- Section 6: `thm:bring-generator`, `thm:tschirnhaus-rank`, `thm:hermite-t5-quintic`, `tab:quintic-cert`, `thm:sn-monodromy`, `thm:four-pillar-quintic`, `tab:lie-galois`, `thm:br-hierarchy`, `thm:br-antideriv-tower`, `thm:br-numeric-galois`.
- Section 7: `tab:lean-quintic`, `tab:lean-taylor`, `tab:lean-growth`, `openp:bohr-mollerup-s`, `openp:psi-borel-ell`, `openp:pseudo-elliptic-annih`, `openp:sextic-padic-br`, `openp:circuit-complexity`.
