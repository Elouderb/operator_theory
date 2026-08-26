# Paper style guide and label registry

Every section agent MUST follow this file. The lead integrates; deviations break the build.

## Files
- `main.tex` — preamble, macros, theorem environments, `\input{sections/...}`. Do not edit.
- `sections/<name>.tex` — one file per section, **no preamble, no `\section` numbering tricks**;
  start with `\section{...}\label{sec:<name>}`.
- `refs.bib` — BibTeX; keys fixed below. Cite only keys in the registry (the bib agent fills them).
- `figures/*.pdf` — produced by `figures/make_figures.py` (matplotlib, run with `../.venv/bin/python`).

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
| `\Rpos` | `(0,\infty)` written as `\mathbb{R}_{>0}` | positive reals |
| `\Phiq` | `\Phi_q` | the generator `(1-q)x + q\ln x` |
| `\Aq` `\Mq` `\Tq` | `A_q` `M_q` `T_q` | strip operations (ranks 1+q, 2+q, 3+q) |
| `\alq` | `\alpha` | `(1-q)/q` (write `\alq = (1-q)/q` once in §2) |
| `\W` | `W` | principal Lambert W (real branch on `[0,\infty)`; note where the other branch appears) |
| `\wright` | `\omega` | Wright omega |
| `\Om` | `\Omega` | the omega constant `W(1)` |
| `\lociA` `\lociB` | `\mathcal{L}_1` `\mathcal{L}_2` | first/second-strip degeneracy loci |
| `\Ltan` `\Rtan` | `L_u` `R_v` | one-sided tangent forms `ab[u(a)+u(b)-u(ab)]`, `b\,v(a)-v(ab)` |
| `\disc` | `\mathbb{D}` | unit disc |
| `\zeta` | Greek zeta | `\zeta(z) = (1+z^2)/2` (use `\zeta` directly) |
| `\ev` | `\operatorname{ev}` | point evaluations |
| `\eq` | `e_q` | moving identity |
| `\aplus` `\aminus` | `a_+(q)` `a_-(q)` | bifurcation curves |
| `\fatou` | `\vartheta` | the Fatou coordinate of the parabolic germ (§3, §9) |
| `\lean{...}` | typewriter | Lean declaration names |

## Fixed notation (paper-wide)
- Rank convention: `H_1 = +`, `H_2 = \times`, `H_3 = {}^{\wedge}`, `H_4` = tetration. Strips: `\Aq` at rank `1+q`,
  `\Mq` at rank `2+q`, `\Tq` at rank `3+q`, `q \in [0,1]`. Never use `t` for the strip parameter in
  Construction A; use `t` only for a general generator family `\Phi_t` in §4.
- `\Phiq(x) = (1-q)x + q\ln x` on `\Rpos`; `\alq = (1-q)/q` for `q\in(0,1)`.
- `\Aq(a,b) = \Phiq^{-1}(\Phiq(a)+\Phiq(b)) = \alq^{-1}\W(\alq\,ab\,e^{\alq(a+b)})`,
  `\Mq(a,b) = \Phiq^{-1}(b\,\Phiq(a)) = \alq^{-1}\W(\alq\,a^b e^{\alq ab})`.
- Degeneracy loci: `\lociA = \{(a,b)\in\Rpos^2 : a+b = ab\}`, `\lociB = \{(a,b)\in\Rpos^2 : a^b = ab\}`.
  "`\Phi` preserves `\lociA`" means `\Phi(a)+\Phi(b) = \Phi(ab)` on `\lociA`; "preserves `\lociB`" means
  `b\,\Phi(a) = \Phi(ab)` on `\lociB`. (These are the Lean predicates `L1`, `L2`.)
- The invariant: write `2[r]2 = 4` in text as `$2\,[r]\,2 = 4$`.
- Disc coordinates (§3): `D(z) = \Phi(2/(1-z))`, equation `(E)`: `D(z)+D(-z) = D(\zeta(z))`, `u = 1-z`,
  `f(u) = u - u^2/2`, Fatou coordinate `\fatou(u) = 2/u + \ln u + O(u)`, rendered `\vartheta`.
  Use `\fatou`, never `\alpha` and never `\varphi`: `\alpha` is `\alq` paper-wide and `\varphi` is
  Naudts' deformation function (§1, §2, §7). The 1-periodic defect attached to the Fatou coordinate
  is `\Lambda` (§3, §9); the standing hypothesis of §5 is written `(H)`, not `(\Lambda)`.
  The Grönwall norm `t \mapsto \|f(t)\|` in §4 is `\nu(t)` (`\rho` there is the generator gauge).
- §5: the Hamel-additive solution of Cauchy's equation in the sharpness proposition is `\eta`,
  never `\alpha` (which is `\alq`). `\eta` in §4 is the orbit curve `t \mapsto \mathcal S_t(H_2)`.
- Generator strips (§4): a family `\Phi_t`, `t\in[0,1]`, `\Phi_0 = \mathrm{id}`, `\Phi_1 = \ln`; rank clock
  `\theta`; wobble `p(a,b)` with `\Phi(N(a,b)) = b\,\Phi(a) + p(a,b)`, `p(a,\cdot)` 1-periodic, `p(a,1)=0`.
- Real power: `a^b` for `a>0`.

## Label registry (use EXACTLY these; add new ones only with a `sec:`-prefixed unique name)
Sections: `sec:intro sec:prelim sec:char sec:nogo sec:selection sec:bifurcation sec:comparison sec:formal sec:open`
Statements:
- §2: `def:constructionA thm:closedforms prop:identity prop:rankinverse prop:recurrence lem:degeneracy cor:twotwo`
- §3: `thm:char thm:strip2 thm:cinf-fails thm:analytic-fails prop:singular-at-one cor:constructionA-selected openp:readingC prop:readingC-reduction`
- §4: `thm:stationary thm:nogo prop:wobble-counterexample rem:F4`
- §5: `thm:bohr-mollerup prop:sharpness thm:kneser thm:doubling prop:locus-analytic rem:rank3`
- §6: `prop:fixedpoint thm:aplus thm:aminus prop:multiplier prop:period-doubling`
- §7: `lem:endpoint-obstruction tab:comparison`
- §8: `tab:lean`
- §9: `openp:onestrip openp:wobble openp:rank3 openp:flow`
Figures: `fig:bifurcation fig:locus`

## Citation keys (bib agent fills; others cite only these)
`goodstein1947 bennett1915 crespo2016 urban2018 urban2015 galidakis2007 mezo2017 corless2024
corless1996 corless2002 bashirov2008 grossman1972 borges2004 nivanen2003 kaniadakis2002 naudts2002
naudts2011 tsallis1988 kneser1950 kouznetsov2009 paulsen2017 trappmann2011 hooshmand2006
dudko2013fatou dudko2013ev milnor2006 aczel1966 marichal2022 nixon2022 mphlee artin1964
mathlib2020 lean4 krull1948 pringsheim`

## Writing rules
1. **No new mathematics.** Every theorem/proposition must be a statement already proved in
   `theorems/*.md` (refereed) or certified in `lean/`; cite the source file in a `%` comment
   above the statement. If the informal file has a hypothesis, the paper has it too.
2. **Provenance honesty.** Known results are attributed; the "not new" list (§1 and §7) is
   drawn from `literature/deformed_arithmetic_prior_art.md` §4 and checkpoint §111.
3. **Reading C is open.** Never write that the one-strip characterization holds under full
   analyticity; §3 states it as an open problem with the reduction.
4. **Lean.** Where a statement is certified, add `\lean{Hyperops.Foo}` in a footnote or in §8's
   table — not in the theorem statement itself.
5. Prose: plain, declarative, no hype. Avoid "novel", "remarkable", "elegant". Use "we".
6. Each section file compiles inside main.tex: balanced environments, labels from the registry,
   `\cite` keys from the registry, `\eqref` for numbered equations (`\begin{equation}\label{eq:...}`).
7. Length targets (pages): intro 3, prelim 4, char 7, nogo 5, selection 4, bifurcation 3,
   comparison 3, formal 1.5, open 1.5.

## Round-2 additions (see REVISION_PLAN.md)
- Appendices: `sec:bifurcation` is Appendix A (after `\appendix`); `sec:app-readingc` is Appendix B
  (file `sections/appendix-readingc.tex`). `openp:readingC` now lives in `sections/open.tex`.
- New citation keys: `kuczma1978 dhombresger1978 kuczma1968 kcg1990 boas1954 bernsteindoetsch1915
  gronwall1919 osgood1898 seeley1964`.
- Notation: flow time `\tau` (§4); Tsallis index `\varsigma` (§7); Naudts' integration variable `v`;
  multipliers `\lambda` in Appendix A are unrelated to the clock speeds of §4 (say so once).
