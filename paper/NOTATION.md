# Paper 1 style guide and label registry (restructured: Strips 0->1 through 4->5)

Every section in `paper/` MUST follow this file.

## Files
- `main.tex` — preamble, macros, theorem environments, `\input{sections/...}`.
- `sections/<name>.tex` — one file per section, **no preamble, no `\section` numbering tricks**;
  start with `\section{...}\label{sec:<name>}`.
  Active sections in Paper 1:
  1. `sections/intro.tex` (`sec:intro`)
  2. `sections/prelim.tex` (`sec:prelim`)
  3. `sections/characterization.tex` (`sec:char`)
  4. `sections/strip01.tex` (`sec:strip01`)
  5. `sections/strip34.tex` (`sec:strip34`, alias `sec:bifurcation`)
  6. `sections/strip45.tex` (`sec:strip45`)
  7. `sections/comparison.tex` (`sec:comparison`)
  8. `sections/formal.tex` (`sec:formal`)
  9. `sections/open.tex` (`sec:open`)
  Appendix A: `sections/appendix-readingc.tex` (`sec:app-readingc`)
  *(Note: legacy `sections/nogo.tex`, `sections/selection.tex`, and `sections/bifurcation.tex`
  have been retired and removed from `paper/sections/`; `nogo.tex` and `selection.tex` moved to
  companion Paper 2, and `bifurcation.tex` was integrated into `sections/strip34.tex`.)*
- `refs.bib` — BibTeX; ASCII only.
- `figures/*.pdf` — `locus.pdf`, `bifurcation.pdf`.

## Engine and packages (nothing else)
pdfLaTeX, `amsart` (10pt), `amsmath, amssymb, amsthm, mathtools, graphicx, booktabs, enumitem,
xcolor, hyperref, url, microtype, caption, float`. No TikZ, no unicode in math, no `\usepackage`
in section files. ASCII only in `.tex` files except inside comments.

## Theorem environments (defined in main.tex, numbered `section.n`)
`theorem, proposition, lemma, corollary, conjecture` (plain) · `definition, example, remark,
openproblem` (definition/remark style). Proofs in `\begin{proof} ... \end{proof}`.

## Macros (defined in main.tex — use these, do not redefine)
| macro | renders | meaning |
|---|---|---|
| `\R` `\C` `\N` `\Z` `\Q` | blackboard | number sets |
| `\Rpos` | `\mathbb{R}_{>0}` | positive reals |
| `\Phiq` | `\Phi_q` | the generator `(1-q)x + q\ln x` |
| `\Aq` `\Mq` `\Tq` | `A_q` `M_q` `T_q` | strip operations (ranks 1+q, 2+q, 3+q) |
| `\alq` | `\alpha` | `(1-q)/q` |
| `\W` | `W` | principal Lambert W (real branch on `[0,\infty)`; note where other branches appear) |
| `\wright` | `\omega` | Wright omega |
| `\Om` | `\Omega` | the omega constant `W(1)` |
| `\lociA` `\lociB` | `\mathcal{L}_1` `\mathcal{L}_2` | first/second-strip degeneracy loci |
| `\disc` | `\mathbb{D}` | unit disc |
| `\eq` | `e_q` | moving identity |
| `\aplus` `\aminus` | `a_+(q)` `a_-(q)` | bifurcation curves |
| `\fatou` | `\vartheta` | Fatou coordinate of the parabolic germ (`\widetilde{\fatou}` on `\disc`) |
| `\lean{...}` | typewriter | Lean declaration names |

## Fixed notation (paper-wide)
- Rank convention: `H_1 = +`, `H_2 = \times`, `H_3 = {}^{\wedge}`, `H_4` = tetration, `H_5` = pentation.
  Strips: `A_q^{(0)}` at rank `q` (`0->1`), `\Aq` at rank `1+q`, `\Mq` at rank `2+q`, `\Tq` at rank `3+q`,
  `T^{(4)}_q` at rank `4+q`, `q \in [0,1]`.
- `\Phiq(x) = (1-q)x + q\ln x` on `\Rpos`; `\alq = (1-q)/q` for `q\in(0,1)`.
- Strip `0->1`: `\operatorname{lse}_h(a,b) = h\ln(e^{a/h}+e^{b/h})`, `h^* = 2/\ln 2`, `E(x) = (\sqrt{2})^x`,
  `\Phi_q^{(0)}(x) = \Phiq(E(x))`, `\mathcal{L}_0 = \{\operatorname{lse}_{h^*}(a,b) = a+b\}`.
- Strip `3->4`: `f_{q,a} = \Mq(a,\cdot)`, `C_q(a) = \alq(a-1)+\ln a`, principal fixed point `L`,
  multiplier `\lambda = f_{q,a}'(L)`, Koenigs function `\psi`, immediate basin `J`, `\ell = \ln\lambda`,
  `\eta = \psi/\psi'`, `V_a = \ell\eta`, `\Upsilon = V_a(z)/z`.
- Strip `4->5`: height map `g_a = \Tq(a,\cdot)` on `\mathfrak{D}_a = (h_{\min}-1,\infty)`,
  fixed points `p_0 < p_1`, multipliers `\mu = g_a'(p_0) > 1` and `\lambda_5 = g_a'(p_1) \in (0,1)`,
  basin `J_5 = (p_0,\infty)`, Koenigs function `\psi_5`, `\eta_5 = \psi_5/\psi_5'`,
  `V^{(5)} = (\ln\lambda_5)\eta_5`, `T^{(4)}_q(a,y) = \psi_5^{-1}(\lambda_5^y\psi_5(1))`.
- Comparison (§7): Tsallis index `\varsigma`, Naudts deformation function `\varphi`, integration variable `v`.

## Label registry
Sections: `sec:intro sec:prelim sec:char sec:strip01 sec:strip34 (sec:bifurcation) sec:strip45 sec:comparison sec:formal sec:open sec:app-readingc`
Statements:
- §2 (`prelim`): `def:constructionA thm:closedforms prop:identity prop:recurrence prop:rankinverse lem:degeneracy cor:twotwo tab:notation`
- §3 (`characterization`): `thm:strip2 thm:char sec:char-rem-sharp cor:constructionA-selected thm:cinf-fails thm:analytic-fails sec:char-rem-family prop:singular-at-one rem:singular-numerics`
- §4 (`strip01`): `prop:rank0-obstructions thm:lse-forced thm:strip01 rem:junction-r1`
- §5 (`strip34`): `prop:fixedpoint thm:aplus prop:multiplier thm:aminus prop:period-doubling prop:regime-map lem:strip34-basin def:strip34 prop:strip34-domain thm:kbm34 thm:q-to-1 rem:strip34-open thm:strip34-concave rem:strip34-lower thm:strip34-no-order thm:strip34-signlaw`
- §6 (`strip45`): `lem:height-map thm:pentation-fixedpoints def:strip45 prop:strip45-props rem:strip45-trade thm:pentation-sigmoid thm:koenigs-concave thm:unique-inflection rem:strip45-numerics`
- §7 (`comparison`): `lem:endpoint-obstruction tab:comparison`
- §8 (`formal`): `tab:lean`
- §9 (`open`): `openp:onestrip openp:readingC openp:rank3 openp:strip34-signs openp:higher-strips`
- App. A (`appendix-readingc`): `prop:readingC-reduction`
Figures: `fig:locus fig:bifurcation`

## Citation keys
`goodstein1947 bennett1915 crespo2016 urban2018 urban2015 galidakis2007 mezo2017 corless2024
corless1996 corless2002 bashirov2008 grossman1972 borges2004 nivanen2003 kaniadakis2002 naudts2002
naudts2011 tsallis1988 kneser1950 kouznetsov2009 paulsen2017 trappmann2011 hooshmand2006
dudko2013fatou dudko2013ev milnor2006 aczel1966 marichal2022 nixon2022 mphlee artin1964
mathlib2020 lean4 krull1948 pringsheim kuczma1978 dhombresger1978 kuczma1968 kcg1990 boas1954
bernsteindoetsch1915 gronwall1919 osgood1898 seeley1964 koenigs1884 szekeres1958 kuczma1965
louderback-paper2`
