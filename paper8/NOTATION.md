# Paper 8 — style guide, macro table, and label registry

Manuscript: *The 5D Elliptic Master Space and Non-Commutative, Hypercomplex, and Operator Ranks* (Author: Ethan Louderback).

Inherits the house conventions of Papers 1--5 (`amsart` 10pt, pdfLaTeX, ASCII-only `.tex` bodies, unified BibTeX keys `louderback-paper1` through `louderback-paper7`, full self-contained proofs with explicit separation of `[NULL]` obstructions, computer-assisted exact symbolic steps, numerical remarks, and `[OPEN]` problems).

## Files
- `main.tex` — preamble, macros, theorem environments, section includes.
- `sections/abstract.tex` — unified abstract.
- `sections/intro.tex` — Section 1: Introduction (culmination of the 8-paper series).
- `sections/master_bundle.tex` — Section 2: The 5D elliptic master space $(s,u,r,a,b)$ and its 6D decoupled lift $(s,u,q,\nu,a,b)$.
- `sections/hypercomplex_eisenstein.tex` — Section 3: Hypercomplex ranks, cross-algebra interactions, and Eisenstein/$E_8$ arithmetic.
- `sections/algebra_interpolation.tex` — Section 4: Interpolating between algebraic systems ($\mathbb{H} \leadsto \mathbb{O}$).
- `sections/weyl_operators.tex` — Section 5: Weyl--Heisenberg operators and operator-valued rank $Q$.
- `sections/formal_open.tex` — Section 6: Machine-checked Lean 4 certificate ledger (36 declarations) and consolidated open problems.
- `refs.bib` — BibTeX bibliography.

## Primary mathematical sources
- `../theorems/suqrab_master_space.md` (Section 2)
- `../theorems/rq_collapse_5d.md` (Section 2: 5D collapse, $r = 1, 3$ corners, Whitney dichotomy, smooth clocks, 6D separation)
- `../theorems/differential_constructions_6d.md` (Section 2.4–2.5: 5D contact manifold, folded/$b$-symplectic seam)
- `../theorems/hypercomplex_rank.md` (Section 3)
- `../theorems/cross_algebra_eisenstein.md` (Section 3)
- `../theorems/algebra_interpolation.md` (Section 4)
- `../theorems/weyl_operator_rank.md` (Section 5)
- `../lean/Hyperops/Groups/NonCommDegeneracy.lean` (22 certified theorems)
- `../lean/Hyperops/Groups/StolarskyPsi.lean` (4 KL-divergence certified theorems)
- `../lean/Hyperops/Groups/Collapse5D.lean` (10 indexed 5D-collapse certified theorems)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Macros (defined in `main.tex`)
- Inherited: `\R`, `\C`, `\N`, `\Z`, `\Q`, `\Qbar`, `\Rpos`, `\Rnn`, `\Phiq`, `\Aq`, `\Mq`, `\Tq`, `\alq`, `\W`, `\Om`, `\eq`, `\iq`, `\lociA`, `\lociB`, `\loci`, `\Ga`, `\Gm`, `\Enat`, `\lociAell`, `\lociBell`, `\Phis`, `\Phisq`, `\As`, `\Ms`, `\emin`, `\sltwo`, `\affone`, `\Tr`, `\Pic`, `\E`, `\lean`.
- New: `\Dbb`, `\Hbb`, `\Obb`, `\Sbb`, `\Ftwo`, `\Fp`, `\Zp`, `\Mcal`, `\Hcal`, `\Ocal`, `\Ucal`, `\Acal`, `\Bcal`, `\Dcal`, `\SPD`, `\Herm`, `\Der`, `\End`, `\Aut`, `\Alg`, `\Hom`, `\diag`, `\sgn`, `\sinc`, `\sinhc`, `\lse`, `\DKL`, `\Bern`, `\re`, `\im`, `\bi`, `\bj`, `\bk`, `\bn`, `\bv`, `\bw`.

## Symbol-clash discipline
- `s`: power-mean duality exponent on the elliptic $(s,u,q)$ surface (Section 2) and rational $(s,q)$ surface (Sections 3.1, 3.4, 5.4); elliptic pencil parameter in $\Phis(u) = (1-s)u - s\zeta(u)$ in Sections 3.1(i), 3.4 ($j=0$), and 5.4 (Lam\'e); auxiliary square-root parameter $s^2 = -\gamma$ in Theorem `thm:complex-bypass`. Each subsection declares its local role explicitly.
- `\zeta`: Weierstrass zeta function in elliptic sections; unit hypercomplex/complex twist parameter in Sections 3.2 and 3.4.
- `W`: Lambert $W$ function (`\W`); $4$-dimensional real subspace in Theorem `thm:s4-threshold`; biquaternionic sum $W(q) = \Phiq(a)+\Phiq(b)$ in Theorem `thm:biq-jordan`.

## Label registry
- Sections: `sec:intro`, `sec:master-bundle`, `subsec:ell-strip3`, `subsec:decoupled-6d`, `sec:hypercomplex`, `sec:algebra-interp`, `subsec:oct-pencil`, `subsec:cd-gamma`, `subsec:am-cocycle`, `sec:weyl`, `sec:formal-open`.
- Section 2: `def:master-bundle`, `thm:collapse-bijection`, `prop:degen-tower`, `tab:degen-tower`, `prop:rat-c0-gluing`, `thm:corner-tangents`, `thm:r3-obstruction`, `rem:volume-slices`, `thm:smooth-clock`, `thm:whitney-dichotomy`, `thm:whitney-cusp`, `thm:rhombic-cusp`, `rem:Tcusp-num`, `thm:ell-pd`, `thm:ell-tetration`, `thm:compact-s1`, `thm:kl-tangent`, `thm:frobenius-holonomy`, `thm:contact-5d`, `thm:modular-cov`, `thm:ell-neg`, `thm:s1-nogo`, `thm:symplectic-seam`, `thm:decoupled-6d-sep`, `tab:dim-arch`.
- Section 3: `thm:dual-module`, `thm:dual-lax`, `thm:quat-twist`, `thm:su2-berry`, `thm:quat-real-q`, `thm:quat-rank`, `thm:oct-strip1`, `thm:oct-strip2`, `thm:s4-threshold`, `thm:oct-rank`, `thm:quat-ell-nogo`, `rem:so3-null`, `tab:cross-matrix`, `thm:noncomm-locus`, `thm:biq-xray`, `thm:biq-jordan`, `prop:vice-versa`, `thm:eis-triad`, `thm:eis-ranks`, `thm:eis-rational`, `thm:j0-z3`, `thm:s-minus-3`, `rem:fermat-null`, `thm:hurwitz`, `thm:coxeter-e8`.
- Section 4: `thm:cohom-rigid`, `thm:univ-pencil`, `thm:oct-pencil-laws`, `thm:div-transition`, `thm:cd-gamma`, `thm:der-jump`, `thm:am-cocycle`, `thm:complex-bypass`, `thm:oct-param-pencil`, `prop:external-null`.
- Section 5: `rem:weyl-null`, `thm:spd-diffeo`, `prop:weyl-bch`, `thm:op-velocity`, `thm:op-collapse`, `rem:harper-flow`, `tab:harper-flow`, `thm:ordering-velocity`, `thm:rank-uncertainty`, `thm:weyl-global-diffeo`, `rem:weyl-num`, `thm:lame-rectification`, `thm:op-mono-band`, `rem:op-mono-witnesses`.
- Section 6: `tab:lean-all`, `openp:master-ell`, `openp:beta-seam`, `openp:hypercomplex`, `openp:div-alg`, `openp:weyl-open`.
