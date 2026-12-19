# Paper 13 -- style guide, macro table, and label registry

Manuscript: *Higher-Order 5D and 7D Jet Self-Encodings, Operator Collapse Dynamics, and Heterogeneous Coordinate Systems on the 5D Master Space* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--12 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex`, `.bib`, and `.md` files, unified BibTeX keys `louderback-paper1` through `louderback-paper14`, full self-contained proofs with explicit epistemic provenance tags `[PROVED]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## Files
- `main.tex` -- preamble, macros, theorem environments, Part I / Part II structure, section includes.
- `sections/abstract.tex` -- unified abstract spanning Part I, Part II, and the Lean 4 formalization ledger.
- `sections/intro.tex` -- Section 1: Introduction (series context alongside Paper 14, standing 5D conventions, two-part roadmap, epistemic provenance tags, and summary of the four newly kernel-verified Lean 4 modules).
- `sections/jet_5d.tex` -- Section 2 (Part I): Higher-order 5D $n$-jet bundles $J^n\mathcal{H}_4$, $n$-osculating collapse $\mathcal{H}_4(\mathbb{D}_{(n)}) \cong T\mathcal{H}_4$, Faa di Bruno obstruction $\mathcal{B}_n$, Brouwer dimension rigidity vs. lossless curve/Vandermonde embedding, Map 1 rank-absorption $\mathcal{R}_n^{(h)}$ with logarithm-free rational expansion and odd/even parity horizon $h_{\mathrm{crit}}$, Map 2 Taylor-resummation $\mathcal{E}_h$ with exact $O(h^{n+1})$ jet-commutation defect, composition cocycle and Lie--Trotter renormalization, intrinsic 5D contact pullback and shifted Martinet walls, and continuous-$n$ fractional-$D^\nu$ Mittag--Leffler self-similarity.
- `sections/jet_7d_cr.tex` -- Section 3 (Part I): Complex 7D CR $n$-jet prolongations $J^n\Sigma_7^{\mathrm{tr}}$ and $J^n\Sigma_5^{(-1)}$, coupled sphere Leibniz and holomorphic Faa di Bruno towers, Webster-torsion horizontal acceleration law, 14D/10D $n$-osculating collapse, Method A weighted algebraic projection ($\lambda_\pm^2$, exact $4AB \le 1$ equatorial Sasakian wall $|q| = 1/\sqrt{2}$) vs. globally smooth Method B orthogonal retraction $\Pi_n^{\mathrm{orth}, h}$, Cartan contact pullback, exact Webster-torsion CR-obstruction $\mathcal{L}_{R_\Sigma} J = 2J\tau_{\mathbb{R}}$, exact weighted-$U(1)$ orbit preservation, and action on the super-Hopf hyperbolic closed Reeb orbit, 3-sphere fold skeleton $\mathcal{F}_3$, silver-ratio unknot $\mathcal{L}_1^{\mathbb{C}} \cap S^3$, and real/conjugate 3D Legendrians.
- `sections/operator_collapse.tex` -- Section 4 (Part II): Complete 3-regime phase diagram of Strip-1 operator collapse, exact Lambert-$W$ fold peaks $2 + (y_{\mathrm{fold}}^\pm - 1)^{-1}$, forbidden rank gap, exact 2-to-1 hyperoperation pairing involution $\sigma_{a,b}$, universal Strip-$k$ self-similarity ($k \le 2$), Strip-2 pole-free bounded S-wave phase, strip-transfer groupoid cocycle and $\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy, corner-tangent transfer and fold-induced $C^1$ smoothing, cross-$s$ KL-divergence flow, rank-space binary algebra $\star_{s,r_0}$ and Goodstein collapse defect, and elliptic strip-collapse with universal $\wp$-peak, 2-torsion wall unification, compact tower bands, and Whitney-cusp hysteresis separation.
- `sections/heterogeneous_domains.tex` -- Section 5 (Part II): 5D heterogeneous type functor $\mathcal{U}_\nu(S_s, S_r, S_a, S_b)$, tensor-hull upper bound, 4-type algebra-collapse atlas and 3-tier $s$-axis stratification ($s = -1, 0, +1$ Hermite--Lindemann exceptions), Strip-2 operand asymmetry, 14-signature matrix, emergent hyperdual synthesis in $(s, r)$ and $(a, b)$ (elliptic Whitney inflection detector), flagship hyperdual/jet multi-threshold Boolean logic computer natively over $\mathbb{F}_2[\varepsilon]/(\varepsilon^n)$, complex-operand x hyperdual-rank universal residue-$-1$ pinch radar, complex-rank x natural-operand circle roots and $\mathbb{Z}[i]$ closure vs. $s = +1$ branch points, and mixed-domain `[NULL]` obstructions with 9-persona Hasse architecture.
- `sections/formal_open.tex` -- Section 6 (Part II): Machine-checked Lean 4 verification ledger indexing verbatim declarations across `OperatorCollapse5D.lean`, `BooleanComplexity5D.lean`, `ModuloPrimes5D.lean`, and `TranscendenceModels5D.lean` (Part 3), companion Python verification script ledger, and consolidated open problems.
- `refs.bib` -- BibTeX bibliography.

## Primary mathematical sources
- `../theorems/jet_self_encoding_5d.md` (Section 2)
- `../theorems/jet_self_encoding_7d_cr.md` (Section 3)
- `../theorems/operator_collapse_structure_5d.md` (Section 4)
- `../theorems/heterogeneous_domains_5d.md` (Section 5)
- `../lean/Hyperops/Groups/OperatorCollapse5D.lean`, `BooleanComplexity5D.lean`, `ModuloPrimes5D.lean`, `TranscendenceModels5D.lean` (Section 6)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper13
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Symbol-clash discipline
- `r`: collapsed 5D continuous rank coordinate $r = \lfloor r \rfloor + q$ throughout.
- `A, B`: in Section 3, $A := |w_u|^2 + |w_a|^2 + |w_b|^2$, $B := |w_q|^2$ are the quadratic weights of the $4AB \le 1$ algebraic projection (while $A(V, W)$ denotes the Tanaka--Webster torsion tensor); in Section 4, $A_k, B_k$ (and $A := a+b, B := ab$ on Strip 1) denote the Strip-$k$ endpoints. Each section declares its local convention explicitly.
- `\alpha`: in Section 3, real radial normal coordinate $\alpha_k \in \mathbb{R}$; in Section 5, Construction-A scale ratio $\alpha(q) := (1-q)/q$. Declared locally in each theorem.

## Label registry
- Sections: `sec:intro`, `sec:jet-5d`, `sec:jet-7d-cr`, `sec:operator-collapse`, `sec:heterogeneous-domains`, `sec:formal-open`.
- Section 2: `thm:jet-5d-arch`, `thm:brouwer-map3`, `thm:map1-rank-abs`, `thm:map2-taylor-resum`, `tab:delta-n`, `thm:cocycle-trotter`, `thm:contact-5d-pullback`, `thm:fractional-ml`, `tab:fractional-ml`.
- Section 3: `thm:jet-7d-arch`, `thm:retract-7d`, `tab:cr-slopes`, `thm:cr-pullback-torsion`, `thm:cr-flagship-objects`, `tab:super-hopf`.
- Section 4: `thm:collapse-3regime`, `tab:collapse-landmarks`, `tab:pairing-involution`, `tab:strip-1-5`, `thm:strip-k-groupoid`, `tab:strip-k-params`, `thm:cross-s-kl`, `thm:rank-space-star`, `tab:tropical-star`, `thm:goodstein-defect`, `thm:elliptic-collapse`, `tab:elliptic-collapse`.
- Section 5: `thm:type-functor`, `tab:14-signatures`, `thm:emergent-hyperdual`, `thm:hyperdual-threshold`, `thm:pinch-radar`, `thm:complex-rank-nat`, `tab:branch-23`, `thm:mixed-obstructions`, `tab:9-personas`.
- Section 6: `tab:lean-ledger`, `tab:python-ledger`, `openp:elliptic-jets`, `openp:cr-integrators-cut`, `openp:strip3-monodromy`, `openp:transcendence-s-ltf`.
