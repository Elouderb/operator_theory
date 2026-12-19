# Paper 4 — style guide, label registry, and provenance ledger

Inherits the house conventions of `../paper/NOTATION.md` and `../paper3/NOTATION.md` (pdfLaTeX,
`amsart` 10pt, theorem environments, ASCII-only `.tex` bodies, plain declarative prose using "we",
no hype words, `\lean{...}` only in `tab:lean` or footnotes). Where this file and an earlier
`NOTATION.md` disagree, this file wins for Paper 4.

## Files
- `main.tex` — preamble, macros, theorem environments, `\input{sections/...}`.
- `sections/<name>.tex` — modular section files (`abstract`, `intro`, `prelim`, `elliptic`,
  `surface`, `lie`, `calculus`, `formal`, `open`).
- `refs.bib` — BibTeX bibliography.
- `.gitignore` — ignores LaTeX build artifacts.

Build (Windows PowerShell, max 4 threads):
```powershell
$env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4'; $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Sources of truth in this repository

| Source | Scope in Paper 4 |
|---|---|
| `../GROUPS_ELLIPTIC_FINDINGS.md` | §§1–4, §6 (`prelim`, `elliptic`, `calculus`, `formal`, `open`) |
| `../ROUND5_FINDINGS.md` | §§3–4, §6, §12–13, §15, §18, §20, Referee pass, Round 6 (`surface`, `calculus`, `formal`, `open`) |
| `../theorems/lie_algebra_structure.md` | §§1–10 (`elliptic`, `lie`, `formal`, `open`) |
| `../lean/Hyperops/Groups/Transport.lean`, `QuandlePath.lean`, `HomGmGa.lean`, `RankAlgebra.lean` | `sec:prelim`, `sec:formal` |
| `../lean/Hyperops/Groups/EllipticChar.lean`, `EllipticStrip2.lean` | `sec:elliptic`, `sec:formal` |
| `../lean/Hyperops/Groups/GeneratorSurface.lean`, `RankProjective.lean`, `AmbientFamily.lean`, `CrossInterpolation.lean`, `StatThread.lean`, `WeylPhase.lean`, `WeylOrdering.lean`, `Minkowski.lean` | `sec:surface`, `sec:lie`, `sec:formal` |
| `../lean/Hyperops/Groups/RankCalculus.lean`, `RankMidpoint.lean`, `DeqBoxplus.lean`, `BoxplusSpectral.lean`, `HilbertRank.lean` | `sec:calculus`, `sec:formal` |

**Referee-pass compliance (`ROUND5_FINDINGS.md`, lines 399–453):**
Paper 4 incorporates every correction from the adversarial referee pass:
1. The ambient pencil of $\Ga \times \Gm$ is attributed to Serre's generalized Jacobian
   \cite{serre1988} (not claimed as new).
2. The zero of $\omega_q$ at $x = -q/(1-q)$ is not overstated as a single universal cause:
   we separate genuine consequences (bijectivity/carrier fold, self-adjointness boundary together
   with $x=0$, branch point of inverses) from facts where "zero exists" merely restates
   $q \notin \{0,1\}$.
3. The Stieltjes/Thorin mixture representation on $|s| \le 1$ is attributed to the
   Kubo--Ando/Hansen representation of operator-monotone power means \cite{kuboando1980} and
   James \cite{james2010} for $-1 < s < 0$; only the "random rank" dictionary is highlighted.
4. No $p$-adic pole-criterion overclaim is made (the referee showed it fails beyond $\Q_p$).

## Macros (defined in `main.tex`)

| macro | renders | meaning |
|---|---|---|
| `\R` `\C` `\N` `\Z` `\Q` | blackboard | number sets |
| `\Rpos` `\Rnn` | `\mathbb{R}_{>0}`, `\mathbb{R}_{\ge 0}` | positive and nonnegative reals |
| `\Phiq` `\Aq` `\Mq` | `\Phi_q`, `A_q`, `M_q` | Construction A generator and strip operations |
| `\alq` `\W` `\Om` `\eq` `\iq` | `\alpha`, `W`, `\Omega`, `e_q`, `\iota_q` | Construction A parameter `(1-q)/q`, Lambert `W`, `W(1)`, moving identity, group inverse |
| `\lociA` `\lociB` `\loci` | `\mathcal{L}_1`, `\mathcal{L}_2`, `\mathcal{L}` | Construction A degeneracy loci |
| `\Ga` `\Gm` `\Enat` | `\mathbb{G}_{\mathrm{a}}`, `\mathbb{G}_{\mathrm{m}}`, `E^\natural` | additive/multiplicative algebraic groups, universal vector extension |
| `\Phis` `\As` `\Ms` `\emin` | `\Phi_s`, `A_s`, `M_s`, `e_{\min}` | elliptic pencil generator, operations, minimum of `\wp` on the real branch |
| `\lociAell` `\lociBell` | `\mathcal{L}_1^{\mathrm{ell}}`, `\mathcal{L}_2^{\mathrm{ell}}` | elliptic strip-1 and strip-2 degeneracy loci |
| `\Phisq` | `\Phi_{s,q}` | `(s,q)` generator surface |
| `\sltwo` `\affone` | `\mathfrak{sl}_2`, `\mathfrak{aff}(1)` | projective and affine Lie algebras on the line |
| `\dq` | `\delta_q` | Maurer--Cartan rank-dropping derivative |
| `\boxp` | `\boxplus` | dequantized Construction A monoid |
| `\qtr` | `\triangleright` | conjugation quandle operation |
| `\Tr` `\Pic` `\E` | `\operatorname{Tr}`, `\operatorname{Pic}^0`, `\mathbb{E}` | fibre trace, Picard variety, expectation |
| `\lean{...}` | typewriter | Lean 4 declaration names |

## Symbol-clash resolutions

- **`s`:** In `sec:elliptic`, `s` is the elliptic pencil parameter in `\Phis(u) = (1-s)u - s\zeta(u)`
  and `\alpha = (1-s)/s`. In `sec:surface`, `s` is the form/field duality exponent in
  `\Phisq'(x) = [(1-q) + q x^{-s}]^{1/s}` (and `\alpha = -1/s` inside the incomplete-beta
  substitution only). Each section declares its local meaning of `s` and `\alpha` at the top.
- **`\zeta`:** In `sec:elliptic`, `\zeta` is the Weierstrass zeta function. In `sec:calculus`
  (midpoints), `\zeta = e^{i\pi t}` denotes a unit complex twist parameter; these live in
  disjoint sections and are introduced explicitly in each.
- **`W`:** `\W` is the principal Lambert `W` function (`sec:prelim`, `sec:elliptic`, `sec:calculus`);
  inside the incomplete-beta theorem of `sec:surface`, the rational change of variable is
  denoted `W_{s,q}(x) = q/(q + (1-q)x^s)` (matching `AmbientFamily.W`) and explicitly distinguished
  from Lambert `W`.

## Label registry

**Sections:** `sec:intro`, `sec:prelim`, `sec:elliptic`, `sec:surface`, `sec:lie`, `sec:calculus`,
`sec:formal`, `sec:open`.

| Section | Numbered statements |
|---|---|
| `sec:prelim` | `prop:transport`, `prop:quandle`, `prop:hom-gm-ga`, `prop:rank-algebra`, `thm:distrib-classification` |
| `sec:elliptic` | `prop:ell-bijection`, `prop:ell-pencil`, `thm:ell-loci`, `cor:ell-twotwo`, `prop:vieta-trace`, `thm:ell-f1-nonrigid`, `lem:strip2-cores`, `thm:ell-strip2-rigid`, `prop:nodal-corner`, `thm:ell-lie-inf` |
| `sec:surface` | `def:surface`, `thm:tradeoff`, `prop:aff-gauge`, `prop:sl2-ceiling`, `prop:boxcox-triple`, `thm:ambient-beta`, `prop:cross-interp`, `prop:mixture-cores`, `thm:mixture-rep` |
| `sec:lie` | `thm:lie-1d`, `cor:sl2-unique`, `thm:schwarzian-criterion`, `thm:projective-nogo`, `lem:ca-bracket`, `thm:lie-construction-a`, `thm:lie-surface-global`, `prop:kubo-ando-witt`, `thm:cross-rank-aff`, `prop:lax-deformation`, `thm:cohom-transversality`, `thm:strip3-julia` |
| `sec:calculus` | `thm:rank-calc`, `thm:bilipschitz`, `cor:three-classes`, `prop:no-half-inv`, `prop:twist-quasigroup`, `thm:boxplus-limit`, `thm:boxplus-semimodule`, `prop:hilbert-pick`, `prop:frac-sophomore` |
| `sec:formal` | `tab:lean`, `tab:lean-calc` |
| `sec:open` | `openp:elliptic-analytic`, `openp:compact-moduli`, `openp:elliptic-W`, `openp:boxplus-spectral`, `openp:lie-two-pole`, `openp:lie-bennett`, `openp:lie-beta`, `openp:lie-kneser`, `openp:prior-art` |

## Provenance & External-Notebook Audit Ledger

Every statement in Paper 4 falls into one of four explicit categories:

1. **Proved in full here by pure hand (and Lean-backed where noted):**
   - `prop:transport`, `prop:quandle`, `prop:hom-gm-ga`, `prop:rank-algebra`, `thm:distrib-classification`
   - `prop:ell-bijection`, `prop:ell-pencil`, `thm:ell-loci`, `cor:ell-twotwo`, `prop:vieta-trace`, `thm:ell-f1-nonrigid`, `lem:strip2-cores`, `thm:ell-lie-inf`
   - `thm:tradeoff`, `prop:aff-gauge`, `prop:sl2-ceiling`, `prop:boxcox-triple`, `thm:ambient-beta`, `prop:cross-interp`, `prop:mixture-cores`
   - `thm:lie-1d`, `cor:sl2-unique`, `thm:schwarzian-criterion`, `thm:projective-nogo`, `lem:ca-bracket`, `thm:lie-construction-a`(i)--(iii),(iv)(a), `thm:lie-surface-global`, `prop:kubo-ando-witt`, `thm:cross-rank-aff`, `prop:lax-deformation`, `thm:cohom-transversality`, `thm:strip3-julia`
   - `thm:rank-calc`, `thm:bilipschitz`, `cor:three-classes`, `prop:no-half-inv`, `prop:twist-quasigroup`, `thm:boxplus-limit`, `thm:boxplus-semimodule`, `prop:hilbert-pick`, `prop:frac-sophomore`
2. **Proved in full here (computer-assisted exact symbolic determinant):**
   - `thm:lie-construction-a`(iv)(b)--(c): finite base case certified by an exact $17 \times 17$ polynomial determinant over $\Q(r)$ via SymPy `DomainMatrix`; inductive step and density are pure-hand.
3. **Stated with explicit `% TODO: import full proof from external notebook` markers** (complete proofs live in the external working notebook outside this repo; elementary algebraic/analytic cores that are in Lean are proved here):
   - `thm:ell-strip2-rigid`: full complex-analytic corner continuation of the $k$-fibre to $c \to \infty$ and Laurent elimination (the 5 algebraic/inequality cores are proved in `lem:strip2-cores` and Lean `EllipticStrip2.lean`).
   - `prop:nodal-corner`: full split-nodal degeneration asymptotics from $J_{\tau,p}$ to $\Phi(x) = \ln x + \alpha x/(1-\varepsilon x)$ and the identity convergence to $e^{-\W(\alpha)}$ (the corner equation and Lambert-$W$ identity value are verified directly; the full theta/sigma nodal expansion lives in the external notebook).
   - `thm:mixture-rep`: Stieltjes/Thorin measure representation on $|s| \le 1$ (cited to Kubo--Ando/Hansen and James; algebraic moment/variance/half-mixture cores proved in `prop:mixture-cores` and Lean `StatThread.lean`).
   - Boxplus matrix spectral growth-rate formula (`rem:boxplus-growth`, `openp:boxplus-spectral`): outline + 891 numerical checks in external notebook.
   - Deficiency indices $(0,0)$ of $-iD_q$ on $q \in (0,1]$ (`rem:hilbert-deficiency`): algebraic Pick/fold/slit-tip cores proved in `prop:hilbert-pick` and Lean `HilbertRank.lean`; full self-adjointness functional analysis lives in the external notebook.
4. **Numerical observations (remarks only, never numbered theorems):**
   - Rhombic $L_2$ chamber threshold $T < 0.70946$; 60-digit nodal identity check; first-order elliptic $W$ deformation $\ln x + \alpha x - \beta/x$; 891 checks of $\boxplus$ spectral growth rate.
