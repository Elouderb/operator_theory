# Paper 7 — Style Guide, Notation Registry, and Provenance Ledger

Manuscript: *Below Rank Zero and Multi-Parameter Hyperoperation Geometry: $(s, q, r)$, the Elliptic $(s, u, q)$ Surface, and Integration* (Ethan Louderback).

Inherits the house style of Papers 1--5 (`amsart` 10pt, theorem environments, ASCII-only `.tex` and `.bib` files, plain declarative prose, full self-contained proofs with zero `[Proof sketch]` blocks, clear separation of `[PROVED]`, `[NULL]` obstructions, `[NUMERICAL]` remarks, and `[OPEN]` problems).

## Files
- `main.tex` — preamble, macros, theorem environments, `\input{sections/...}`.
- `refs.bib` — unified series keys (`louderback-paper1` through `louderback-paper8`) and classical references.
- `NOTATION.md` — this guide.
- `sections/abstract.tex` — manuscript abstract.
- `sections/intro.tex` — Section 1: Introduction and series positioning.
- `sections/rank_minus_one.tex` — Section 2: Below rank zero: rank $-1$, Strip $-1 \to 0$, and the $\max(a,b,4)$ resonant floor.
- `sections/sqr_complex.tex` — Section 3: Complex-rank geometry of $(s, q, r)$, the Legendre Circle Theorem, and the $\C_s \times \C_r$ no-go.
- `sections/elliptic_suq.tex` — Section 4: The elliptic $(s, u, q)$ power-mean surface and 4D $(s, u, q, r)$ geometry.
- `sections/integration.tex` — Section 5: Integration, Stolarsky duality, $\Psi/\Omega$-potentials, volumes, and Cauchy moments across $(s, q, r, a, b)$ and $(s, u, q, a, b)$.
- `sections/formal_open.tex` — Section 6: Machine-checked Lean 4 certificate ledger (`RankMinusOne.lean`, 11 theorems; `StolarskyPsi.lean`, 31 theorems) and consolidated open problems.

## Build (Windows PowerShell, max 4 threads)
```powershell
$env:OMP_NUM_THREADS='4'
pdflatex -interaction=nonstopmode main.tex
bibtex main
pdflatex -interaction=nonstopmode main.tex
pdflatex -interaction=nonstopmode main.tex
```

## Sources of Truth
- `../theorems/rank_minus_one.md` -> Section 2 (`sec:rank-minus-one`)
- `../theorems/sur_geometry_continuation.md` -> Section 3 (`sec:sqr-complex`)
- `../theorems/elliptic_suq_surface.md` -> Section 4 (`sec:elliptic-suq`)
- `../theorems/suqr_geometry.md` -> Section 4 (`sec:elliptic-suq`)
- `../theorems/sqr_geometry_integration.md` -> Section 5 (`sec:integration`)
- `../theorems/suqab_geometry.md` -> Section 5 (`sec:integration`)
- `../lean/Hyperops/Groups/RankMinusOne.lean` (11 certified theorems) -> Section 2 & Section 6 (`sec:formal-open`)
- `../lean/Hyperops/Groups/StolarskyPsi.lean` (31 certified theorems) -> Section 5 & Section 6 (`sec:formal-open`)

## Notation Reconciliation Across Paper 4 and Paper 7
- Throughout Paper 7 (except briefly in Section 3.3 where Paper 4's elliptic pencil parameter is written $q$ via $\Phi_{1,q;\tau}(u) = (1-q)u - q\zeta(u)$ so that $s$ never clashes!), we maintain the **unified global convention**:
  - $s \in \R$ (or $\C$): power-mean form/field duality exponent ($s = 1$ linear $1$-forms / Construction A / $\Enat$; $s = 0$ Box--Cox / $\wp^q$; $s = -1$ linear vector fields / $\sltwo$ / Rosenlicht $J_{\tau,p}$).
  - $q \in [0, 1]$ (or $\C$): rank weight ($c_q = q/(1-q)$, $\alq = (1-q)/q = c_q^{-1}$).
  - $r \in \R$ (or $\C$): hyperoperation rank ($r = -n + q$ on Strip $-n \to -(n-1)$, $r = 1+q$ on Strip 1, $r = 2+q$ on Strip 2).
  - $u$: carrier coordinate ($u \in \Rpos$ in rational geometry; $u \in I = (0, 2\omega_1)$ on $E_\tau = \C/\Lambda$ in elliptic geometry).
  - $\Lambda = 2\omega_1\Z + 2\omega_3\Z$ (with $\omega_2 = \omega_1 + \omega_3$, $\tau = \omega_3/\omega_1 \in \Hup$, $\eta_k = \zeta(\omega_k)$, $\eta_1\omega_3 - \eta_3\omega_1 = \pi i / 2$, $e_k = \wp(\omega_k)$, $\emin = e_1 = \wp(\omega_1)$). Note: Section 3.3 matches this exact $\omega_1, \omega_3$ basis cleanly throughout!
- Note on symbol clashes:
  - $W$ (`\W`) denotes the principal Lambert function (branches $\W_k$). The rational Beta coordinate in the Arrow--Pratt derivative is written $W_{s,q}(x)$ (rational) or $W_{s,q;\tau}^{\mathrm{ell}}(u)$ (elliptic) and always distinguished by subscripts.
  - $p$ denotes either the moving Picard pole $\wp(p) = -c_q$ (Sections 4--5), or the fixed points $p_1(c) < p_2(c)$ of $c^x$ (Section 2), always clearly scoped to its section.
  - $\zeta$ denotes the Weierstrass zeta function in elliptic contexts, and Riemann's $\zeta(3)$ strictly with argument $3$ in Theorem~\ref{thm:unit-square-volumes}.

## Macros (defined in `main.tex`)
| Macro | Meaning |
|---|---|
| `\R, \C, \N, \Z, \Q, \Rpos, \Rnn` | standard number sets |
| `\Chat, \Hup, \Sone` | Riemann sphere `\widehat{\C}`, upper half-plane, unit circle |
| `\Phiq, \Phis, \Phisq, \Aq, \Mq` | Construction A and $(s,q)$ generators/operations |
| `\alq, \W, \Om, \eq, \emin` | `(1-q)/q`, Lambert `W`, `\Omega`, moving identity `e_q`, minimum of `\wp` |
| `\lociA, \lociB, \loci, \lociAell, \lociBell` | rational and elliptic degeneracy loci |
| `\Ga, \Gm, \Enat, \Pic, \E` | algebraic groups, universal vector extension, Picard variety, expectation |
| `\sltwo, \affone, \dq, \lean{...}` | Lie algebras, Maurer--Cartan derivative, Lean identifier |
| `\lse, \zer, \Area, \sgn, \Res, \Li, \Ein, \arsinh, \arcosh, \atan, \erf, \im, \SL, \Aut, \Jac, \Elem` | standard math operators |
