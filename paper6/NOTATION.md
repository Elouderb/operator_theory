# Paper 6 — Style Guide, Notation, and Label Registry

Manuscript: *Higher-Order Calculus of Tetration, Pentation, and the Iterated Sophomore's Dream* (Ethan Louderback).

## Structure
- Front matter: `sections/abstract.tex`
- Section 1 (`sec:intro`): Introduction (`sections/intro.tex`)
- Section 2 (`sec:sophomore`): Iterated and Generalized Sophomore's Dream (`sections/sophomore.tex`)
- Section 3 (`sec:kneser`): Iterated Derivatives and Antiderivatives of Kneser $e\uparrow\uparrow x$ and Regular Tetration (`sections/kneser_calculus.tex`)
- Section 4 (`sec:towers`): Iterated Calculus of $x\uparrow\uparrow 2$, $x\uparrow\uparrow 3$, and $x\uparrow\uparrow\infty$ (`sections/power_towers.tex`)
- Section 5 (`sec:pentation`): Calculus and Antiderivatives of Pentation $x\uparrow\uparrow\uparrow 2 = x\uparrow\uparrow x$ and Strip $4\to 5$ (`sections/pentation.tex`)
- Section 6 (`sec:open`): Consolidated Open Problems (`sections/open.tex`)

## Primary Sources Synthesized
- `theorems/iterated_sophomores_dream.md` (§§1–4)
- `theorems/tetration_iterated_calculus.md` (Parts 1–3)
- `theorems/pentation_antiderivative.md` (§§1–5)
- `theorems/sqr_geometry_integration.md` (Part I Thm. I.1, Part III §§3.1 & 3.3)
- `lean/Hyperops/Groups/StolarskyPsi.lean` (`integral_M_eq_Psi1`, `integral_M_unit_square_inner`)
- Papers 1–5 (`louderback-paper1` through `louderback-paper5`)

## Macros (defined in `main.tex`)
| Macro | Renders | Meaning |
|---|---|---|
| `\R, \C, \N, \Z, \Q, \Rpos, \Rnn` | standard blackboard bold | number sets and positive/nonnegative reals |
| `\Phiq, \Phisq` | `\Phi_q, \Phi_{s,q}` | Construction A and $(s,q)$-surface generators |
| `\Aq, \Mq, \Tq` | `A_q, M_q, T_q` | Construction A operations (Strips 1–3) |
| `\alq, \W, \Om, \eq, \aplus, \aminus` | `\alpha, W, \Omega, e_q, a_+(q), a_-(q)` | $(1-q)/q$, Lambert $W$, $W(1)$, moving identity, bifurcation curves |
| `\Elem, \M, \Hliouv, \Helem, \DA, \ecl` | `\mathcal{E}, \mathcal{M}, \mathcal{H}_{\mathrm{Liouv}}, \mathcal{H}_{\mathrm{elem}}, \mathcal{DA}, \operatorname{ecl}` | differential and Hardy field classes |
| `\slog, \sgn, \trdeg, \Li, \Ein` | math operators | super-logarithm, sign, transcendence degree, polylogarithm, entire exponential integral |
| `\lean{...}` | `\texttt{...}` | Lean 4 declaration identifier |

## Epistemic Discipline
- Every numbered Theorem, Proposition, Lemma, and Corollary carries a complete, self-contained proof (or an explicitly marked `[CONDITIONAL]` hypothesis where noted, namely Theorem~\ref{thm:pent-deformed-cusp}(iv)).
- High-precision numerical tables (15 to 55 verified digits) appear in explicitly designated `[NUMERICAL]` subsections and remarks.
- Open problems are separated cleanly into Section~\ref{sec:open} (`[OPEN]`).
- Non-integrability of $M_q(x,x)$ and $x\uparrow\uparrow n$ in $\Elem(W_{\Z_{\ge 1}})$ cites Paper 5 (`louderback-paper5`, Theorems `thm:main-int` and `thm:theta0-descent`) consistently without contradiction.

## Conventions Avoiding Symbol Clashes
- In Sections 2 and 4, $t_n(x) = x\uparrow\uparrow n$, $\ell = \ln x$ (or $\ell_x = \ln x$ when needed), $u = 1/x$, $S_2(m,k)$ = Stirling numbers of the second kind, $s(m,k)$ = signed Stirling numbers of the first kind, $B_m(z_1,\dots,z_m)$ = complete exponential Bell polynomials.
- In Section 3, $f(x) = e\uparrow\uparrow x$ uses the standard normalization $f(0) = 1$, $f(-1) = 0$, singularity at $x = -2^+$ (the shifted convention $\tilde{f}(x) = f(x-1)$ with singularity at $x = -1^+$ is noted explicitly).
- In Section 4, $h(x) = x\uparrow\uparrow\infty = e^{-W_0(-\ln x)}$ on $[e^{-e}, e^{1/e}]$, and $\theta = x\frac{d}{dx}$ denotes the Euler derivation.
- In Section 5, $(L, \lambda_3, \psi_3, \varphi_3, R_3)$ denote Strip $3\to 4$ Koenigs data when juxtaposed with Strip $4\to 5$ data $(p_0, p_1, \lambda_5, \mu, \psi_5, \varphi_5, R_5)$ for $T^{(4)}_q(a,y)$.
