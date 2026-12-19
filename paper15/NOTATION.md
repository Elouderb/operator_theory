# Paper 15 -- style guide, macro table, and label registry

Manuscript: *Schanuel Hierarchies, Universal Archimedean Zero-Estimate Barriers, Adelic p-Curvature, and the Three-World Transcendence Rosetta Stone on the 5D Master Space* (Author: Ethan Louderback).

Companion volume to Paper 16 (*Unconditional Transcendence, Polylogarithm Rodrigues Engines, Modular and Elliptic 5D Peaks, and Hypergeometric Period Groups on the 5D Master Space*). Together, Papers 15 and 16 synthesize all 15 post-Paper-14 frontier transcendence monographs (`477/477` verified checks; `294/294` in Paper 15 and `183/183` in Paper 16) and all 77 public machine-checked Lean 4 theorems (`80` total including 3 private helpers) in `FrontierTranscendence5D.lean`.

Inherits the house conventions of Papers 1--14 (`amsart` 10pt, pdfLaTeX, strictly 7-bit ASCII `.tex`, `.bib`, and `.md` files, unified BibTeX keys `louderback-paper1` through `louderback-paper16`, explicit epistemic provenance markers `[PROVED (unconditional)]`, `[PROVED (conditional)]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]`, and `[OPEN]`).

## 5D Master Space Framing
All results are formulated natively on the collapsed 5D elliptic master space
`M_5(tau) = {(s, u, r, a, b)}` (with `r = floor(r) + q`, `q = {r} in [0, 1)`)
established in Paper 8, lifting to the 6D modular bundle `M_6^{mod} -> M_{1,1}`
and its non-Archimedean / Carlitz counterparts `M_5^{(p)}` and `M_5^{(C)}`.

## Files
- `main.tex` -- preamble, macros, theorem environments, two-part section includes.
- `sections/abstract.tex` -- cohesive two-part abstract.
- `sections/intro.tex` -- Section 1: Introduction, 16-paper series placement alongside Paper 14 and companion Paper 16, 5D conventions, epistemic provenance legend.
- `sections/schanuel_3point.tex` -- Section 2 (Part I): 3-Point Schanuel predimension lattice on z_pi, minimally non-rotund V_alpha and Ax--Schanuel isolation, Zilber-Axiom Separation (EC + SEC + CCP vs. SP), 5-step strict sub-axiom hierarchy below Sch_3, AIL/Roy-SRC insufficiency, Brownawell--Waldschmidt/Diaz higher-tower growth, Sch_3 island census, birational transport Psi : V_alg -> D_3 subset M_5, and Sch_3 -> Sch_4 step-up to y*(pi, pi).
- `sections/classical_zoo_atlas.tex` -- Section 3 (Part I): Classical transcendence zoo Z_7 = {e+pi, e*pi, ln(pi), e^e, e^{pi^2}, pi^pi, pi^e}, zero-black-box 3x3 Hermite Pade Vieta measure for {e+pi, e*pi}, universal Strip-2 lower fold y_fold^{(2),-}(e, b) = e, kappa_e transcendence and measure, higher-tower disjunctions and optimal Diaz towers, strict partition Sch_2 / Sch_3 / Sch_4 (proving pi^e survives full Sch_3!), and complete 4-tier 7x7 pairwise independence matrix (25 verified models).
- `sections/height2_archimedean_barriers.tex` -- Section 4 (Part II): Height-2 exponential periods and 7 explicit 134--137 dps integrals for ln(pi) and pi^pi, non-E/non-G/non-D-finite/non-PV proof via monodromy, Systems II--V height-2 Archimedean zero-estimate audit (D-invariant primes, 19/19 perfect HP, Ramanujan--Log with Delta=0 catch, 2D bilinear Heisenberg PDE, Mahler/q-diff obstruction), Architectures A--C on holonomic {e+pi, e*pi, ln(pi)} (mixed E+G Cramer blowup, AM-GM zero-order duality, Borel--Laplace obstruction, Supergolden Ratio ceiling 2 ln(psi) = 0.76449 on Malmsten--Binet ln(pi), 4-Parameter Universal Barrier Law Theta_max(m, d_tr, delta; r), genus-g Siegel ceiling (5g+3)/(7(g+1)) < 5/7), and Refined 4-Axiom Target-Spec.
- `sections/entire_ode_ee_pie.tex` -- Section 5 (Part II): Entire height-2 Z-ODEs E1a/E1b for e^e (D-invariant primes, 45/45 perfect HP, Bell rigidity, W_0(M_0/D) radius, ln(ln(D))/sqrt(ln(D))-kill), Mobius-E1 (Laguerre closed form, Wilson--Fermat p e_p = -2 (mod p), exact global LCM D_n(E) = odd(n!), (L-1) zero-order trap), System E2a/E2b for pi^e, Simultaneous Two-Strip (e, e) Fixed-Point Theorem, 3-Branch Extended Barrier Law, Exact Critical-Line Law, and strict hierarchy e^pi < e^e < pi^pi < pi^e.
- `sections/rosetta_stone.tex` -- Section 6 (Part II): 3-World Transcendence Rosetta Stone (C vs. C_p vs. C_inf), Carlitz zeta_C(1) = log_C(1), sharp q=2 torsion vs. q>=3 independence, universal P-adic pole independence, ABP/Papanikolas Frobenius t-motives, Carlitz 5D Strip-1 collapse vs. Strip-2 single-rank transcendence and (r+1)-fold independence, p-adic Heegner-9 7-of-9 (pi_p^{MSD})^{e_p} theorem at p_all9 = 15073, Leopoldt Pell--Wieferich witness p=13 and inert-prime GS disjunction, mirror duality, and two Universal Cross-World Walls.
- `sections/adelic_bost_ominimal.tex` -- Section 7 (Part II): Bost Arakelov slope calibration on (z, e^z) and multi-place arctan(9/11) certificate Theta_{inf,3} = 1.375 > 1, NEW exact global p-adic LCM D_n(G) and enlarged radius R_p(G) = p^{-p/(p^2-1)} with closed-form adelic gain (2/3)ln 2 - zeta'(2)/zeta(2), Adelic Bost Equivalence Theorem, exact closed-form mod-p p-curvature across all five 5D height-2 ODEs (exact psi_2 = 0 on Mobius-E1/II), C_p/C_inf -> C transfer obstruction and Ax_adelic, and Pila--Wilkie/Binyamini Q-Pfaffian complexity + 1-to-0 Galois-Orbit Chasm.
- `sections/group_mvt_synthesis.tex` -- Section 8 (Part II): 4-Group Anatomy across all 12 constants, Analytic--Algebraic Duality of Loopholes A & B, Universal Critical Scaling Law (e^{w/2}-1)e^{sqrt(w)} = 1 and exact half-scaling for gamma vs. ln(pi), MVT-1..MVT-5 catalog, 5-Axiom Master Closure Meta-Theorem (C1--C5), and Dual-Axis Distance-to-Proof Scorecard & Pareto Inversion Theorem (cross-recalibrated with Paper 16's pure-zeta(5) and Catalan-G findings).
- `sections/formal_open.tex` -- Section 9 (Part II): Machine-checked Lean 4 ledger of all 77 public theorems (`80` total) in `FrontierTranscendence5D.lean`, 8-script verification audit (`294/294` checks), and consolidated open frontier problems.
- `refs.bib` -- 7-bit ASCII BibTeX bibliography.

## Primary mathematical sources
- `../theorems/schanuel_3point_frontier_5d.md` (Section 2)
- `../theorems/classical_constants_sch2_m5_atlas.md` (Section 3)
- `../theorems/height2_zero_estimate_engine_5d.md` (Section 4)
- `../theorems/target_spec_archimedean_epi_lnpi.md` (Section 4)
- `../theorems/entire_height2_ode_lab_ee_pie.md` (Section 5)
- `../theorems/carlitz_padic_rosetta_stone_5d.md` (Section 6)
- `../theorems/adelic_bost_slope_transfer_5d.md` (Section 7)
- `../theorems/group_theory_mvt_synthesis_5d.md` (Section 8)
- `../lean/Hyperops/Groups/FrontierTranscendence5D.lean` (Section 9)

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
Set-Location D:\Math\operator_theory\paper15
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Label registry
- Sections: `sec:intro`, `sec:schanuel-3pt`, `sec:classical-zoo`, `sec:height2-arch`, `sec:entire-ode`, `sec:rosetta-stone`, `sec:adelic-bost`, `sec:group-mvt`, `sec:formal-open`.
- Section 2: `thm:zpi-lattice`, `tab:11-profiles`, `thm:valpha-rotundity`, `tab:slicing-tower`, `lem:strong-preserv`, `thm:zilber-sep`, `tab:zilber-sep`, `thm:subaxiom-hierarchy`, `thm:pipi-higher-tower`, `thm:m5-birational`.
- Section 3: `thm:hermite-vieta`, `thm:m5-ee-folds`, `thm:zoo-measures`, `tab:5d-triples`, `thm:zoo-towers`, `thm:sch4-pie`, `tab:7-varieties`, `thm:21-pairs`, `tab:7x7-matrix`.
- Section 4: `thm:ht2-integrals`, `thm:sys2-primes`, `thm:sys2-lp`, `thm:sys3-ramlog`, `thm:sys4-heisenberg`, `thm:sys5-mahler`, `thm:archA-mixed`, `thm:archB-coupled`, `thm:supergolden`, `thm:4param-barrier`, `tab:9-engines`, `thm:refined-spec`.
- Section 5: `thm:e1ab-entire`, `thm:mobius-e1`, `thm:e2ab-pie`, `thm:two-strip-ee`, `thm:3branch-crit`, `tab:ode-hierarchy`.
- Section 6: `thm:carlitz-zeta1`, `thm:carlitz-motives`, `thm:carlitz-5d`, `thm:padic-msd-7of9`, `thm:padic-leopoldt`, `tab:rosetta-stone`, `thm:cross-world-walls`.
- Section 7: `thm:bost-calib`, `thm:G-padic-lcm`, `thm:bost-equiv`, `thm:p-curvature`, `thm:adelic-transfer`, `thm:ominimal-chasm`, `tab:pfaffian-bounds`.
- Section 8: `tab:4group-atlas`, `thm:loophole-duality`, `thm:crit-scaling`, `thm:mvt-catalog`, `thm:master-closure`, `tab:scorecard`, `thm:pareto-inversion`.
- Section 9: `tab:lean-ledger-15`, `tab:verif-scripts-15`, `openp:sch-frontier`, `openp:target-spec-15`, `openp:adelic-transfer`, `openp:rosetta-walls`.
