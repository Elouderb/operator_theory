# Referee report — paper 3

**Manuscript.** *Rank as a variable: the degeneracy locus of a deformed arithmetic as base
locus, stationary set, smoothness locus and monodromy locus*, E. Louderback, August 2026.
Source: `paper3/` (amsart 10pt, pdfLaTeX), 34 pages as built.

**Referee.** `opus-p3-referee`, card `6be9341f`, Phase 3. Two hats, worn separately:
**Hat 1 — fidelity** (does every numbered statement say exactly what its refereed source
file says, no more?); **Hat 2 — journal referee** (is this publishable, and where?). A third
part gives a **trimming plan** to the card's 22–26 page band.

Method: every `\label`ed environment in `sections/*.tex` was matched against the `% Source:`
statement in `theorems/*.md` and compared hypothesis by hypothesis and conclusion by
conclusion; the label set was diffed mechanically against the `NOTATION.md` registry; the
document was rebuilt from scratch into `build_ref/`; nine numerical claims were recomputed in
`mpmath` at 40 digits (`scratch/ref_p3_numerics.py`, `scratch/ref_p3_numerics2.py`).
**No file in `paper3/` was modified.**

---

## 0. Mechanical state of the document

Rebuilt with TinyTeX, `pdflatex ×3 + bibtex`, into `build_ref/`:

| check | result |
|---|---|
| errors | **0** |
| undefined references / citations | **0** |
| Overfull / Underfull boxes | **0 / 0** |
| pages | **34** (band: 22–26) |
| bibliography | 7 entries in `main.bbl`, all cited, all resolve |

**Section spans** (from `build_ref/main.aux`), against `NOTATION.md` targets:

| section | pp. | span | target | over |
|---|---|---|---|---|
| `sec:intro` | 1–2 | 2.0 | 2 | — |
| `sec:prelim` | 3–4 | 2.0 | 1.5 | +0.5 |
| `sec:pencil` | 5–7 | 3.0 | 2.5 | +0.5 |
| `sec:velocity` | 8–11 | 4.0 | 3 | +1.0 |
| `sec:corner` | 12–14 | 3.0 | 2.5 | +0.5 |
| `sec:complexrank` | 15–20 | **6.0** | 3 | **+3.0** |
| `sec:inverse` | 21–24 | 4.0 | 2.5 | +1.5 |
| `sec:selfroot` | 25–27 | 3.0 | 2 | +1.0 |
| `sec:ladder` | 28–29 | 2.0 | 1.5 | +0.5 |
| `sec:rigidity` | 30–30 | 1.0 | 1 | — |
| `sec:formal` | 31–32 | 2.0 | 0.75 | +1.25 |
| `sec:open` | 33–34 | 2.0 | 0.75 | +1.25 |
| **total** | | **34** | ≈23 + 2 | **+11** |

**Bibliography.** `refs.bib` defines 28 entries; 7 are cited (`bronstein2008`, `corless1996`,
`lean4`, `louderback2026a`, `mathlib2020`, `ritt1925`, `rosenlicht1969`). Nothing is cited
and undefined. 21 entries are carried over from paper 2 and never cited:
`aczel1966 artin1964 barnes1900 borges2004 elguindy2013 kcg1990 krull1948 krull1949
kuczma1968 louderback2026 louderback2026b marichal2024 moak1980 mzbook2022 nivanen2003
niven2009 rassias2007 suyari2006 tsallis1988 vigneras1979 webster1997`. BibTeX ignores them,
but they ship in the arXiv bundle. **Recommend pruning to the seven cited plus
`louderback2026b`**, and in particular deleting the unsuffixed `louderback2026`, which
`NOTATION.md` forbids citing and which is a live foot-gun as long as it is in the file.
The `corless1996` entry carries the corrected-form `note` that
`literature/citation_verification.md` asks for. **Good.**

**Label registry.** `NOTATION.md` fixes the label set; new labels need the lead's agreement.
The diff is larger than the two writers flagged:

- *Statement labels beyond the registry (2, both flagged by the writers, both legitimate
  source statements):* `prop:twoinverses` (= `inverse_structure.md` Prop. 2.3),
  `cor:monodromy-M` (= `complex_rank.md` Cor. 4.6). **Ratify both**, or demote them under the
  trimming plan (§3).
- *Equation labels beyond the registry (9; only 4 were flagged):* `eq:zA`, `eq:usub`,
  `eq:transfer`, `eq:strip2self` (flagged by A2) **and** `eq:corner-coeffs`, `eq:defects`,
  `eq:naive`, `eq:twodefect`, `eq:V` (A1, unflagged). All are `\eqref`ed in their own
  section. **Ratify as a registry amendment**; no content consequence.
- *Remark labels beyond the registry (16; only `rem:certificate` was flagged):*
  `rem:asym-sharp rem:bothpoints rem:certificate rem:dsub-endpoints rem:fullcurve
  rem:ladder-flat rem:noexponent-scope rem:notclaimed rem:notlabel rem:profile-reading
  rem:rankinv-elementary rem:shape-breaks rem:strip1only rem:typed rem:universal-scope
  rem:vieta rem:Wn`. Remarks are not numbered content, so the registry is not enlarged in
  substance. **Ratify**, and record them in `NOTATION.md` so the file stays the contract.
- *Registered and unused:* `tab:five` (the optional five-descriptions table in the
  introduction). The prose carries it as a displayed quote instead. **Record the drop.**

---

## 1. Numerical spot-checks (Hat 1, quantitative)

Recomputed at `mp.dps = 40`. Scripts: `scratch/ref_p3_numerics.py`,
`scratch/ref_p3_numerics2.py`.

| # | claim (location) | paper | recomputed | verdict |
|---|---|---|---|---|
| 1 | `lem:intersection`: $\lociA\cap\lociB=\{(2,2)\}$ | $(2,2)$ | unique root $b=2$ on the $b>1$ branch of $\lociA$ | **OK** |
| 2 | the $(4,\tfrac12)$ witness (`sec:prelim`): $\Mq(4,\tfrac12)=2$ for every $q$ | $2$ | $2.0$ at $q=0.1,0.5,0.9$; $a^b-ab=0$, $a+b-ab=2.5\neq0$ | **OK** — it is on $\lociB\setminus\lociA$, so the $b>1$ convention really would falsify `thm:stationary` |
| 3 | `thm:C2`: $(a_2,b_2)=(0.363248758186\ldots,1.296444894727\ldots)$ | as printed | $0.363248758185884$, $1.2964448947267$ | **OK** to all 12 printed digits |
| 4 | `thm:C2`: $\Ltan=\Rtan=-0.5598259013\ldots$ there, $=-2(ab-1)^2$ | as printed | $-0.559825901341$, and $-2(ab-1)^2=-0.559825901341$ | **OK** |
| 5 | `thm:C1` proof: $(1.5,\,2.861835089\ldots)\in\corner$, $\Ltan=\Rtan=-0.2965\ldots$ | as printed | $b=2.86183508892$, common value $-0.29655389$ | **OK** |
| 6 | `eq:branch`: $q_k=s/(s+\W_k(-s/(ep)))$ are branch points | — | $z_A(q_k)+1/e=0$ to $41$ digits at $(2,3)$, $k=0,\pm1,2$; formula re-derived symbolically | **OK** |
| 7 | `thm:accumulation` remark: ratios $\lvert q_k\rvert/(s/2\pi k)$ at $(2,2)$ | $0.8359,\ 0.9562,\ 0.99503,\ 0.998745$ | $0.8358727,\ 0.9562175,\ \mathbf{0.9950544},\ \mathbf{0.9987513}$ | **two last digits wrong** — see M6 |
| 8 | `thm:twotwo-cont`: $2[r]2=4$ on $r\in(1,7/3)$ | $7/3$ | $q^{*}=s/(s+\W_0(-1/e))=4/(4-1)=4/3$ exactly, $r^{*}=7/3$; principal branch gives $4$ at $q=1.2,1.3$ and $3.0435$ at $q=1.4$ | **OK, sharp** |
| 9 | `sec:complexrank`: $A_{1.5}(2,2)=2.182420066\ldots$, $\W_{-1}(z_A(3/2))/\alq(3/2)=4$ | as printed | $2.182420066243$ and exactly $4.0$ | **OK** (but see R4 on the subscript) |
| 10 | `thm:selfroot1`: $\sroot_{1+q}(4)=2$ for every $q$ | $2$ | $2.0$ at $q=0.2,0.5,0.8$ | **OK** |
| 11 | `sec:selfroot`: $a^{*}_q=\W(2\alq/e)/(2\alq)\in(0,1/e)$ is the strict minimiser of $a\Phiq(a)$ | — | formula $=$ numerical argmin to 15 digits at $q=0.1,0.5,0.9$; values $0.0828,0.2315,0.3410<1/e$ | **OK** |

Nine of eleven checks are exact to every printed digit. One is wrong in its last digits (M6);
one is correct but misleadingly labelled (R4).

---

## 2. Hat 1 — fidelity, statement by statement

**Scope of the check.** The manuscript contains **62 numbered assertions** (39 theorems,
9 definitions, 6 corollaries, 5 propositions, 3 lemmas), plus 5 open problems, 29 remarks and
1 table. Every one was matched to the `% Source:` statement in its refereed `theorems/*.md`
file and compared hypothesis by hypothesis and conclusion by conclusion. All `% Source:`
pointers resolve: none names a statement that does not exist or is misnumbered.

### 2.1 `sec:prelim`, `sec:pencil`, `sec:velocity` (23 statements)

| label | source | verdict |
|---|---|---|
| `def:constructionA` | DEFINITIONS.md §2, §3.1 | MINOR (F1) |
| `def:loci`, `lem:intersection` | DEFINITIONS.md §3.2; `rank_velocity.md` §0, Lem. 2.5 | EXACT |
| `def:pencil` | `pencil.md` Defs. 0.1, 0.2 | EXACT |
| `def:velnum` | `pencil.md` Thm. 2.1, Def. 2.2 | MINOR (F2) |
| `thm:twodefect` | `pencil.md` Thm. 2.5 | EXACT |
| `thm:pencil1` | `pencil.md` Thm. 3.1 + Rem. 3.1′ | EXACT — (P1)–(P3) named in the statement |
| `thm:pencil2` | `pencil.md` Thm. 3.2 | MINOR (F3) — (P1)–(P3) only standing, as in the source |
| `cor:nowobble` | `pencil.md` Cors. 3.3, 3.4 | EXACT |
| `thm:bothstrips` | `pencil.md` Thm. 5.3 | **EXACT — (J) is displayed with the theorem** |
| `cor:twotwo` | `pencil.md` Cor. 5.4 | EXACT — the proof verifies (J) |
| `lem:analytic`, `thm:vel1`, `thm:vel2`, `prop:endpoints` | `rank_velocity.md` Lem. 1.1, Thms. 1.2–1.3, Prop. 1.6 | EXACT |
| `thm:stationary` | `rank_velocity.md` Thm. 2.1 | **EXACT — $\lociB$ is the full curve** |
| `cor:twotwo-vel`, `thm:signlaw` | `rank_velocity.md` Cors. 2.3–2.4; Thm. 4.1, Cors. 4.2–4.3 | EXACT |
| `def:rankinv`, `thm:rankinv`, `thm:rankinv-sing` | `rank_velocity.md` Def. 6.1, Thms. 6.2–6.3 | EXACT |
| `thm:rankinv-rational` | `rank_velocity.md` Thm. 6.4 | MINOR (F4) — the formula is `[CITED]`, the attribution is only in a `%` comment |

**No deviation.** No dropped or weakened hypothesis, no added "if and only if", no quantifier
change, no numerical or computer-assisted step used inside a proof of a numbered statement.
The two things this referee was told to watch for both pass: **(J) is displayed with
`thm:bothstrips`** and flagged as a hypothesis, with the rank-curve conclusion placed after
it; and **`\lociB` is the full curve** throughout, `rem:fullcurve` closing the narrow-convention
loophole with the $(4,\tfrac12)$ witness, which this referee confirmed numerically (check 2).
**(P1)–(P3)** are named in `thm:pencil1`; `thm:pencil2` inherits them from the section-standing
assumption exactly as `pencil.md` Thm. 3.2 does.

### 2.2 `sec:corner`, `sec:complexrank` (16 statements)

| label | source | verdict |
|---|---|---|
| `prop:mismatch`, `prop:corner-loci` | `rank_velocity.md` Props. 3.1, 3.2 | EXACT |
| `thm:corner-analytic` | `complex_rank.md` Thms. 5.1, 5.3 | EXACT — $c_1..c_3$, $d_1..d_3$ verbatim |
| `thm:C1` | `complex_rank.md` Thm. 5.4 | EXACT — the component count is kept out |
| `thm:C2` | `complex_rank.md` Thm. 5.5 + §5.4′ Thm. 5.6g | MINOR (F5) — "computer-assisted" is in the statement; the certificate is named only via `\ref{rem:certificate}` |
| `thm:C3` | `complex_rank.md` Thm. 5.6 | EXACT — notes that the count is not used |
| `def:germ`, `prop:germ-const` | `complex_rank.md` Def. 1.2, Prop. 3.1 | EXACT |
| `thm:branchpts` | `complex_rank.md` Thm. 2.1, Cor. 2.2, Rem. 2.3 | **DEVIATION (M1)** |
| `thm:accumulation` | `complex_rank.md` Thm. 2.5 | EXACT — rate PROVED-from-CITED; numerics in the following remark |
| `thm:regular0` | `complex_rank.md` Thms. 2.6, 2.8, Cor. 2.9 | EXACT — radius $r_0=\min\{\delta/M,\,s/4\}$ verbatim; non-isolated singularity recorded; **no "natural boundary" claim** |
| `thm:D` | `complex_rank.md` Def. 3.2, Thms. 3.3–3.4 | EXACT — the $[NUMERICAL]$ extent is omitted |
| `thm:twotwo-cont` | `complex_rank.md` Thm. 3.5, Rem. 3.6 | EXACT — strictly the first-strip germ continued past its own endpoint; $q^{*}=4/3$, $r\in(1,7/3)$ confirmed numerically (checks 8, 9) |
| `lem:fold`, `thm:monodromy`, `thm:winding`, `cor:monodromy-M` | `complex_rank.md` Lems. 4.1, 4.3, Thms. 4.4, 4.5, Cor. 4.6 | EXACT — **no claim to have computed the monodromy group** |

`complex_rank.md` Cor. 5.6b (`[NUMERICAL]` and superseded) is **absent**, as required. No
`[NUMERICAL]` item appears inside any numbered statement in either section. No third-strip
material appears in either section.

### 2.3 `sec:inverse`, `sec:selfroot`, `sec:ladder`, `sec:rigidity`, `sec:formal`, `sec:open` (19 statements + 5 open problems)

| label | source | verdict |
|---|---|---|
| `thm:group` | `inverse_structure.md` Thm. 1.1 | EXACT as mathematics; see **M4** for the Lean claim |
| `thm:iota`, `def:dsub`, `thm:cancellation`, `prop:twoinverses`, `thm:pattern1` | `inverse_structure.md` Thms. 1.2, 1.3, 2.1+2.2, Prop. 2.3, Thm. 2.4 | EXACT |
| `thm:pattern2` | `inverse_structure.md` Thms. 2.5, 2.6, 2.7 | EXACT — $\eq<b<a_+(q)$ **and** $b\neq1$ both kept; Thm. 2.7's quantifier order preserved |
| `thm:profile` | `inverse_structure.md` Thm. 3.2(1)–(5) | EXACT (scope note S1) |
| `thm:noexponent` | `inverse_structure.md` Thm. 4.5 | EXACT — the $L_a<a_+(q)$ hypothesis is kept (scope note S1) |
| `def:selfroot`, `thm:selfroot1`, `thm:selfroot2`, `thm:selfroot-asym`, `thm:universal` | `self_root.md` Def. 0.3, Thms. 1.1+Prop. 1.3, Prop. 2.2+Thm. 2.3+Cor. 2.4, Thm. 4.1, Thm. 5.1 | EXACT — the asymptotic is the two-term form only, the three-term refinement staying in `rem:asym-sharp` |
| `thm:selfroot-q` | `self_root.md` Thms. 3.1, 3.2 | MINOR (F6) — strip-2 case list omits $0<n<1$; the stated sign rule still covers it |
| `cor:root-rankdown` | `self_root.md` Props. 6.1, 6.4, Cor. 6.3 | MINOR (S1) — the numbered statement contains $\Tq(a,2)$ |
| `thm:Wsecond`, `thm:Wfirst`, `cor:solveW`, `def:rankclosed` | `inverse_structure.md` Thms. 5.1, 5.2, Cor. 5.3, Def. 5.4 | EXACT |
| `thm:ladder` | `inverse_structure.md` Thm. 5.5 | EXACT — the source does prove all $r\in(1,3]$, integers included |
| `thm:rigidity-false` | `stationary_rigidity.md` Thm. 3.3 | EXACT — all constants and $\varepsilon_{\max}$ verbatim, framed as a limitation |
| `thm:rigidity-B` | `stationary_rigidity.md` Thm. 6.2′ | **DEVIATION (M2)** |
| `tab:lean` | `lean/STATUS.md` | **DEVIATION (M4)** |
| `openp:pencil-char` | `pencil.md` Rem. 7.2 | **DEVIATION (M3)** |
| `openp:monodromy-global`, `openp:rankinv-junction`, `openp:selfroot2` | `complex_rank.md` §6.1; `rank_velocity.md` Rem. 6.5; `self_root.md` §2.6, §8 | EXACT |
| `openp:thirdsuperroot` | `inverse_structure.md` Rem. 5.6 (O1), (O2) | MINOR (S1, N1) |

Honesty rules 3, 5, 8, 9, 11 pass in these sections: no `[NUMERICAL]` fact sits inside a
numbered environment (the three-term self-root refinement and `stationary_rigidity.md`
Prop. 3.5 are both in remarks); `sec:rigidity` is framed as a limitation throughout; `sec:ladder`
closes with "Nothing further about ``solving equations with operands'' is claimed";
no closed problem is listed as open (`open.tex` names the $C^2$ count and (O1) as *settled*
in its opening paragraph); and no promotional adjective appears anywhere in the manuscript.

---

## 3. Must-fix list

Ordered by severity. **M** = fidelity/correctness, **N** = contract, **R** = presentation.

### M1 — `thm:branchpts` overstates a case (`sections/complexrank.tex:49–50`)
The statement reads: the $q^M_k$ are "all finite unless $b\ln a=p-1$, which occurs only for
$b<1$ and then lets exactly one of them escape to $q=\infty$." `complex_rank.md` Rem. 2.3 says
the equality is impossible for $b>1$, **forces $a=1$ when $b=1$**, and has solutions for $b<1$.
At $(1,1)$ the $W$-argument is exactly $-1/e$, so $q^M_0=q^M_{-1}=\infty$: **two** escape, not
one. The paper's own proof (line 66) states the $b=1\Rightarrow a=1$ case, so the statement
contradicts its proof. Fix: "…which occurs only for $b<1$ or at $(a,b)=(1,1)$; for $b<1$ exactly
one escapes to $q=\infty$, and at $(1,1)$ the two branches $k=0,-1$ collide."

### M2 — `thm:rigidity-B` is circular as written (`sections/rigidity.tex:45–63`)
"let $\Phi_\star := (1-t)x+t\ln x+\lambda(t)\Theta$ be the associated family on $[1,\infty)$",
followed by $\Theta_\star := \chi\cdot\Psi$ with $\Theta_\star|_{[1,\infty)}=\Phi_\star$ and
then $\Phi_t=(1-t)x+t\ln x+\lambda(t)\Theta_\star$, puts the whole $t$-family inside its own
perturbation; $t$ is also used before it is quantified. In `stationary_rigidity.md` Thm. 6.2′,
$\Phi_\star$ **is** the fixed (F1)-solution $\Theta(x)=D(1-2/x)$ of Thm. 6.2. Fix: delete
$\Phi_\star$ and extend $\Theta|_{[1,\infty)}$ throughout. **Also restore the omitted
conclusion** $\Theta_\star\notin\operatorname{span}\{x,\ln x\}$ (source step (vi)) and the
"not a pencil" clause — without them the theorem is not a counterexample, which is the only
reason `sec:rigidity` exists. This is the flagship limitation theorem; it must be right.

### M3 — `openp:pencil-char` contradicts `sec:rigidity` (`sections/open.tex:17–19`)
"§\ref{sec:rigidity} exhibits a pencil whose agreement set contains $\lociA$" — the family
there is $\Phi_t=(1-t)x+t\ln x+\varepsilon t(1-t)\Theta$, **quadratic in $t$**, and
`rigidity.tex` says in terms that "$\Phi_t$ is not a pencil". The genuine pencil
counterexample is `pencil.md` Rem. 7.2 ($\Phi_1:=\mathrm{id}+c\Theta$), which the paper does
not state. Fix: reword to "exhibits an $\lociA$-preserving path", and add that whether a
*pencil* can have $\Agr(A)=\lociA$ exactly is itself open.

### M4 — `tab:lean` claims certification at $q=1$ (`sections/formal.tex`)
`thm:group` is stated for $q\in(0,1]$ and the table maps it to `A_iota`, `A_comm`, … .
`lean/STATUS.md:412` is explicit: "Every Construction-A theorem assumes `0 < q` *and*
`q < 1`". The $q=1$ endpoint is **not** machine-checked; honesty rule 7 forbids claiming it.
Fix: add "for $q\in(0,1)$; the endpoint $q=1$ is not machine-checked" to the row or the
caption. The same caveat is needed on the `A_two_two`/`M_two_two` row. Also: STATUS.md records
that Lean formalizes only the analyticity-on-$(0,\infty)$ version of Theorem 4, not the
neighbourhood-of-$[1,\infty)$ version the paper quotes — one clause fixes it.

### M5 — Theorem 4 of paper 1 is quoted with its conclusion widened (twice)
`rigidity.tex` (verdict paragraph) and `intro.tex:100–102` both say a generator real-analytic
on a neighbourhood of $[1,\infty)$ and satisfying both locus equations "is $Ax+B\ln x$".
The source theorem concludes $\Phi(x)=Ax+B\ln x$ **on $[1,\infty)$**; the conclusion on all of
$\Rpos$ needs analyticity on all of $\Rpos$. This matters precisely here, because the
`sec:rigidity` counterexample lives on $(0,\tfrac12]$. Fix: add "on $[1,\infty)$" in both
places. This is honesty rule 4 (paper 1 cited, not restated more strongly than it is).

### M6 — two printed digits are wrong (`sections/complexrank.tex:92–93`)
The accumulation ratios $\lvert q_k\rvert/(s/2\pi k)$ at $(2,2)$ are printed as $0.8359$,
$0.9562$, $0.99503$, $0.998745$. Recomputed at 40 digits: $0.8358727$, $0.9562175$,
$\mathbf{0.9950544}$, $\mathbf{0.9987513}$. The last two are wrong in their final digits
(no alternative normalisation — negative $k$, $(2k+1)\pi$ — reproduces the printed values).
Fix: $0.99505$ and $0.998751$. The same line writes $s/2\pi k$, which reads as $(s/2)\pi k$;
set it as $s/(2\pi k)$.

### N — contract items (`NOTATION.md`), all small

| id | item | action |
|---|---|---|
| **N1** | The clash table says the Koenigs $\psi$ **does not appear**. It appears three times: `inverse.tex:215–216` (inside the proof of `thm:profile`) and `open.tex:65` ($\Kr_4=\Kr_3(\{\psi_a,\psi_a^{-1}\})$). | Either amend `NOTATION.md` (the complex-rank proof also uses an unrelated local $\psi$, which is a second reason to) or rewrite those two passages without the symbol. Rewriting is cleaner: the `thm:profile` proof can say "linearise $f_a$ near its fixed point". |
| **N2** | 27 labels beyond the registry (2 statements, 9 equations, 16 remarks); only 6 were flagged by the writers. | Ratify as a registry amendment and **write them into `NOTATION.md`**, or the file stops being the contract. |
| **N3** | `refs.bib` carries 21 uncited paper-2 entries, including the unsuffixed `louderback2026` that `NOTATION.md` forbids citing. | Prune to the 7 cited plus `louderback2026b`; delete `louderback2026`. |
| **N4** | `tab:five` is registered and unused. | Record the drop in `NOTATION.md` (paper 2's practice). |
| **N5** | Honesty rule 2 asks for the certificate "in a footnote **or an adjacent remark**". `thm:C2` says "computer-assisted" in the statement and names the script in `rem:certificate`. | **Compliant as written.** Inlining the filename would be a courtesy, not a requirement. |
| **S1** | **Scope.** Five numbered environments carry rank-$(3{+}q)$ material: `thm:pattern2` (the $\Tq(b,-1)$ closed form), `thm:profile` (the $\mathcal I_{3+q}$ clause), `thm:noexponent`, `cor:root-rankdown` (the $\Mq(a,a)=\Tq(a,2)$ display) and `openp:thirdsuperroot`. The card puts "no exponent law at rank 3" **in** scope; `NOTATION.md` rule 10 puts the third strip in paper 4, and says this file wins. | **Lead's call.** The two removable ones are `cor:root-rankdown`'s second display and `thm:profile`'s $\mathcal I_{3+q}$ clause; `thm:pattern2` and `thm:noexponent` cannot be stated without $\Tq$. Removing `thm:noexponent` + `rem:noexponent-scope` would also retire $\Tq$, $\psi_a$, $L_a$, $f_a$ and $a_+(q)$ from the paper — see the trimming plan, T7. |

### R — presentation, in descending order of how much a referee would care

1. **The abstract locates the wrong set.** "For every rank, $\loci$ is at once the base locus
   …, the stationary set …, the locus of trivial rank-monodromy, and the singular set of the
   rank inverse." At a *fixed* rank in strip 1 those sets are $\lociA$, not $\loci$; the
   introduction's quote block gets this right ("their common value is $\lociA$ on the first
   strip and $\lociB$ on the second"). Fix the abstract to match. (144 words; there is room.)
2. **"Five descriptions" is oversold as stated.** (i)$\Rightarrow$(ii) is `thm:pencil1` itself
   (the velocity *is* a positive multiple of the defect) and (ii)$\Leftrightarrow$(iv) is the
   inverse function theorem. The genuinely independent facts are the pencil/velocity cluster,
   the monodromy dichotomy, and the corner. The introduction already hints at this ("The first
   description is the explanation"); one added sentence saying which implications are formal
   and which are substantive would disarm the obvious referee objection instead of inviting it.
3. **`pencil.md` Cor. 7.1 is a theorem presented as an unnumbered remark** (`pencil.tex:243–257`),
   and it **drops the source's caveat** that $\Phi_t/\mu_t=\Phi_{q(t)}/(1-q(t))$ divides by
   $\mu_t$, which vanishes at $t=1$ when $A=0$. Either number it (with the caveat) or state
   the $A=0$ case. As it stands the paper's one "Construction A is selected" statement is the
   least carefully hedged thing in it.
4. **`corner.tex:8`** calls $\corner$ "a curve"; `thm:C1` correctly calls it a real-analytic
   *variety*, smooth only where $\nabla(\Ltan-\Rtan)\neq0$, verified at $(2,2)$ alone.
   Whether $\corner$ is everywhere a smooth curve is open and is listed as such.
5. **`corner.tex:214`** restates "$C^2$ at exactly two points" **without** the
   computer-assisted qualifier that `thm:C2` carries. A reader who meets the fact there first
   meets it unqualified.
6. **`def:constructionA`** sets $q:=r-\lfloor r\rfloor$, which gives $q=0$ at $r=2$ and $r=3$
   where $q=1$ is meant. Use the per-strip convention ($q=r-1$ on $[1,2]$, $q=r-2$ on $[2,3]$).
7. **`def:velnum`** folds `pencil.md` Thm. 2.1 — a theorem, itself cited there from
   `stationary_rigidity.md` Thm. 1.1 — into a *definition*, and states "$t\mapsto A_t$ is
   $C^1$ on $[0,1]$" without the source's one-sided caveat at the endpoints. Split it out.
8. **`thm:rankinv-rational`.** `RESULTS.md` marks the rational formula `[CITED]` (from
   `inverse_structure.md` §5.6). The only attribution is a `%` comment, invisible in print.
9. **`rem:strip1only`**: "has no closed form" — the source (`complex_rank.md` Rem. 3.7) says
   "probably does not exist" and marks it `[OPEN]`. Write "no closed form is known".
10. **`rem:notclaimed`**: "its local generators are the transpositions of Theorem
    \ref{thm:monodromy}" omits the chain shift at the logarithmic branch point over $q=1$,
    which `thm:regular0`'s own proof uses and which `openp:monodromy-global` names. Say
    "include".
11. **`ladder.tex` opening**: "**exactly one** operation does" — the source says "a **single**
    operation"; uniqueness is not proved (Thm. 5.1 works for every $a\neq\eq$).
12. **`rigidity.tex`**: "three orders of magnitude to spare in both end conditions" is a
    30-digit computation for the specific bump $\Theta_B$ (`stationary_rigidity.md` Rem. 3.3′),
    stated here for an arbitrary $\Theta\in C_c^\infty((0.2,0.8))$. Scope it or drop the figure.
13. **`rigidity.tex` verdict** lists what (R) fails to replace but drops Reading C's
    continuation through $x=1$, which the source names as the only survivor.
14. **`velocity.tex:311`**: "the sharpest form of Theorem \ref{thm:stationary}"; the source
    says "equivalent to". A small rhetorical strengthening, easily avoided.
15. **`pencil.tex:9`**: "For Construction A the base locus is $\loci$" conflates
    $\Agr(A)=\lociA$ and $\Agr(M)=\lociB$ with their union — the same slip as the abstract.
16. **`complexrank.tex:219`** writes $A_{1.5}(2,2)$ where $1.5$ is $q$, so the rank is $2.5$;
    a reader three pages after "$r\in(1,7/3)$" will read $1.5$ as a rank. Write $A_q(2,2)$ at
    $q=3/2$. (The value $2.182420066\ldots$ is correct — check 9.)
17. **`pencil.tex:210–213`** relies on the both-strips witness $a^{*}\approx0.3036$, whose
    *value* is `[NUMERICAL]` in `pencil.md` §6.2. Safe as prose, but say the witness is
    computed, or give the branch-free reason ($A_1=ab\neq a/b=M_0$ unless $b=1$).
18. **Cross-paper duplication (lead's call).** `RESULTS.md` §6 assigns `rank_velocity.md`
    Lem. 1.1, Cor. 2.3, Thm. 6.2 and Thm. 6.4 to **paper 1**. Paper 3 renumbers them as
    `lem:analytic`, `cor:twotwo-vel`, `thm:rankinv`, `thm:rankinv-rational`. Decide restate
    vs. cite before submission; citing would also save roughly 0.8 pp (T4 below).

---

## 4. Fidelity verdict

**62 numbered assertions checked, plus 5 open problems, 29 remarks and 1 table.**

| outcome | count | items |
|---|---|---|
| EXACT | 52 | — |
| MINOR (no overclaim; wording, attribution or presentation) | 6 | F1 `def:constructionA`, F2 `def:velnum`, F3 `thm:pencil2`, F4 `thm:rankinv-rational`, F5 `thm:C2`, F6 `thm:selfroot-q` |
| **DEVIATION** | **4** | **M1** `thm:branchpts`, **M2** `thm:rigidity-B`, **M3** `openp:pencil-char`, **M4** `tab:lean` |
| plus, outside numbered statements | 2 | **M5** paper 1's Theorem 4 quoted with a widened conclusion (twice); **M6** two wrong digits in a remark |

**What the brief asked to be watched, and what was found.**

| watch item | finding |
|---|---|
| hypothesis (J) dropped from the both-strips theorem | **Not dropped.** `thm:bothstrips` displays (J) with the theorem, flags it as a hypothesis, and places the rank-curve conclusion after it. `cor:twotwo` verifies (J) explicitly. |
| (P1)–(P3) dropped from the pencil theorems | **Not dropped.** Named in `thm:pencil1`; `thm:pencil2` inherits them from the section-standing assumption exactly as `pencil.md` Thm. 3.2 does (F3 asks only for symmetry). |
| "computer-assisted" missing from the $C^2$ count | **Present**, in the theorem's own title *and* body, with the certificate, its 77 intervals, 256 bits and 34 certified digits named in the adjacent `rem:certificate`. Honesty rule 2 satisfied. |
| $\lociB$ taken as the upper half only | **Never.** `def:loci` takes the full zero set; `rem:fullcurve` states the convention once and closes the loophole with the $(4,\tfrac12)$ witness, which this referee confirmed numerically. |
| third-strip / "attracting regime" leakage | **Present but sanctioned by the card, not by `NOTATION.md`** — see S1. Five numbered environments use $\Tq$; `sec:pencil`, `sec:velocity`, `sec:corner` and `sec:complexrank` are entirely clean. |
| a `[NUMERICAL]` fact stated as proved | **None.** Every numerical item — the $\corner$ component count, the accumulation ratios, the $D(a,b)$ extent, the loop-about-both case, the three-term self-root refinement, Family I — sits in a remark and says so. `complex_rank.md` Cor. 5.6b (numerical and superseded) is absent, as required. |
| label deviation from the registry | **27 unregistered labels**, only 6 flagged. All benign; ratify and record (N2). |
| paper 1 cited, not reproved | **Cited throughout**, but quoted with a widened conclusion twice (M5). |
| rigidity presented as a limitation | **Yes**, from the section title down. But the theorem that carries it is broken (M2). |
| "no new number system" | **Stated outright** in `rem:notclaimed`, together with the disclaimer that the monodromy group is not computed. |
| the $W_n$ remark $\le 5$ lines | **5 lines** (`rem:Wn`, `ladder.tex:126–130`). One caution: it asserts that a companion paper *proves* $W_n\notin\Elem$ for all $n\ge1$, with no citable reference. Write it as forthcoming work rather than as a proved theorem; the mitigation "Only the case $n=1$ is used above" is already there and should stay. |

**Bottom line for Hat 1.** The manuscript is unusually disciplined: hypotheses are carried
verbatim, computer-assisted and numerical content is quarantined correctly, and 52 of 62
statements are exact transcriptions. The four deviations are real but local, and three of the
four (M2, M3, M4) are concentrated in the last three sections, which were written last. **M2
must be fixed before this goes anywhere** — as printed, the paper's flagship limitation
theorem does not parse.

---

## 5. Hat 2 — journal referee

### 5.1 Significance and framing

The paper does one thing and does it well: it takes a one-parameter deformation of
$+,\times,\uparrow$ and shows that a single explicit plane set controls it from four
directions. The pencil theorem is the right organizing result and is correctly positioned —
it is elementary (linearity of "$\Phi$ is additive at $(a,b)$ with value $y$" in $\Phi$), and
the paper says so rather than dressing it up, while still giving it the structural weight it
earns: it explains *why* the coincidences happen, needs no concavity, analyticity, end
condition or domain hypothesis, and immediately yields $2[r]2=4$ as a fixed point of the rank
flow rather than an accident of the endpoints. That is a genuinely satisfying two pages.

The **"five descriptions" headline is not quite earned as worded** (R2). Two of the five are
formal consequences of a third. That does not damage the paper — three independent
descriptions of one locus is still a result — but a referee will notice, and the fix is one
sentence, not a restructuring. The strongest content is elsewhere anyway: the monodromy
dichotomy (`thm:monodromy`) and the corner trichotomy $C^1/C^2/C^3$ (`thm:C1`–`thm:C3`), which
between them make the degeneracy locus look like a genuine invariant rather than a
coincidence of two formulas.

The **honesty of the framing is a strength and should be preserved under any cut.**
`sec:rigidity` — the admission that the locus data cannot replace analyticity — is the kind of
section most authors omit, and a referee who finds it will trust the rest of the paper more.
Likewise `rem:notclaimed` ("no arithmetic is asserted for non-real $r$, no new number system
is proposed, the monodromy group is not computed") and the explicit `[NUMERICAL]` quarantine.

### 5.2 Readability and redundancy

Structure is clean: twelve sections in a defensible order, each with an honest title, and the
introduction forward-references by label. Prose is plain and declarative with no promotional
adjective anywhere. The main problems are length (§6) and three redundancies:

- **`thm:stationary` vs. `thm:pencil1`/`thm:pencil2`.** These are the same fact twice, and the
  paper's own `% Source:` comment admits it ("equivalently `pencil.md` Thms. 3.1–3.2 with
  Rem. 3.6"). The velocity section reproves from scratch what §3 has just proved in more
  generality.
- **`prop:corner-loci` vs. `thm:stationary` + `prop:endpoints`.** The proof of
  `prop:corner-loci` is literally "Combine Proposition~\ref{prop:endpoints} with
  Theorem~\ref{thm:stationary}", then re-derives both zero sets by hand anyway.
- **$2[r]2=4$ is proved four times** — `cor:twotwo` (pencil), `cor:twotwo-vel` (velocity),
  inside `thm:C3` (corner), `thm:twotwo-cont` (complex rank) — and stated a fifth time in
  `thm:universal`. Three of these are genuinely different facts; the reader is not told which.
  One sentence in `sec:prelim` mapping the four occurrences would convert a redundancy into a
  motif.

### 5.3 Notation

Consistent, and the three clash resolutions hold across all thirteen files: $\rankinv$ appears
only in `sec:velocity` (14 uses), $\sroot$ only in `sec:selfroot` and `sec:open` (28), $\dsub$
only in `sec:inverse` and `sec:formal` (11); `selfroot.tex` opens with the required sentence
saying the source file writes $\rho$; `inverse.tex` says the source writes $S_q$. $\lociB$ is
the full curve everywhere. The one breach is $\psi$ (N1). A second, smaller one: `sec:complexrank`
uses $\sigma$ locally for a square root (`complexrank.tex:263, 295–298`) while $\sroot$ is
$\sigma$ elsewhere — different sections, so no collision in practice, but a rename to $\tau$
costs nothing.

### 5.4 Figures — the paper has none, and needs exactly one

`figures/` is empty by design and `NOTATION.md` registers no figure. That is a mistake for
this particular paper, whose entire subject is **a set in the plane**. A reader currently has
to hold in their head: $\lociA$ (a hyperbola-like branch), $\lociB$ (two branches of
$a=b^{1/(b-1)}$ *plus* the line $b=1$ *plus* $(1,1)$), their single intersection $(2,2)$, the
variety $\corner$ (a lens plus an unbounded branch), and the second $C^2$ point
$(a_2,b_2)=(0.363\ldots,1.296\ldots)$ tucked into the corner of the quadrant where the lens is.
Every one of these is asserted in words.

**Recommendation: one figure, in `sec:prelim`** — the quadrant $(0,4]\times(0,4]$ (with an
inset for $a<0.5$) carrying $\lociA$, all of $\lociB$ including the line $b=1$,
the marked point $(2,2)$, the two components of $\corner$, and the marked point $(a_2,b_2)$;
the $(4,\tfrac12)$ witness can be a labelled dot on the lower branch of $\lociB$. That single
picture discharges `rem:fullcurve`, the "strictly contains" clause of `thm:C1`, the component
remark, and `thm:C2` at once, and it is the paper's whole thesis in one frame. It also buys
back page space (T2). All the data are already computed in this referee's scripts.

**Decline** $D(2,2)$: the principal-domain picture needs a careful legend about branch cuts to
be honest, and `sec:complexrank` is the section that most needs to get shorter, not longer.

### 5.5 Typesetting and bibliography

- Build is clean: **0 errors, 0 undefined, 0 Overfull, 0 Underfull**, `bibtex` silent. This is
  better than most submitted manuscripts arrive.
- Preamble is standard `amsart` 10pt with `float`, `booktabs`, `microtype`, `hyperref`; all
  numbering shares one `theorem` counter, so cross-references are unambiguous. No `\tableofcontents`
  — correct for a 25-page article; if the paper stays at 34 pp a ToC becomes worth adding,
  which is itself an argument for cutting.
- `tab:lean` uses `[H]`, so it cannot float — acceptable for a table meant to sit inside its
  paragraph, but check it after any repagination.
- **Bibliography**: every `\cite` resolves; 21 uncited entries ship in the bundle (N3).
  The `corless1996` entry carries the corrected-form `note` that
  `literature/citation_verification.md` asks for — **good**, and worth keeping visible.
- Paper 2 (`louderback2026b`) is **never cited**. For a paper explicitly presented as the third
  of a series, one sentence placing it (in `sec:intro`) would help a referee orient.

### 5.6 Title, MSC, keywords

- **Title.** The long form is 20 words and lists four of the five descriptions, omitting the
  rank inverse; the proposed alternative ("four descriptions of one degeneracy locus")
  contradicts the abstract's "five". Recommend **"Rank as a variable: one degeneracy locus,
  five descriptions"** — it keeps the running head, fits a ToC line, and stops promising a
  list the title cannot finish.
- **MSC.** Two of the four secondaries are wrong or misleading:
  - **26A51** (convexity) advertises exactly the hypothesis the paper's headline theorem
    *disclaims* ("no concavity"). Drop it.
  - **33B15** is Gamma/beta/polygamma functions. Lambert $W$ is not in it. Drop it.
  - Recommend: **Primary 39B22**; **Secondary 26E60** (means — $\Aq$ *is* a quasi-arithmetic
    mean and the paper says so at `selfroot.tex:47`), **30B40** (analytic continuation — the
    correct home for `sec:complexrank`, better than 30D05), **33E20** (other special
    functions — the usual berth for Lambert $W$), **26A24** (differentiation — the corner).
- **Keywords** are good; consider adding "quasi-arithmetic mean", which is the phrase under
  which an Aequationes referee will recognise the object.

### 5.7 Venue and acceptance estimate

- **Aequationes Mathematicae — recommended primary target.** The paper is a functional-equations
  paper about quasi-arithmetic means, iteration and a one-parameter generator family; that is
  squarely the journal's territory, and the 22–26 page target is a normal length there.
- **JMAA — viable secondary.** Would take it, but the referee pool is less likely to value the
  pencil/rigidity framing, and the length limit will bite harder.
- **A complex-analysis venue — do not target.** `sec:complexrank` is competent and correct, but
  its complex content is Lambert-$W$ branch bookkeeping transported through a Möbius map, and
  the paper says outright that the monodromy group is not computed. Submitting there invites
  the one criticism the paper has no answer to.

**Estimate.** At Aequationes Math., after the fixes: **accept with minor-to-moderate revision**,
with roughly 70–75% confidence, conditional on three things — M2 fixed (as printed, the
flagship limitation theorem does not parse), the length brought inside 26 pp, and the figure
added. Without the length cut, expect "major revision: shorten substantially" as the first
report, which costs a review cycle for a purely editorial reason. At JMAA the same estimate
drops to roughly 60% and the length objection arrives sooner.

---

## 6. Trimming plan: 34 pp → the 22–26 pp band

**Where the pages are.** 2136 source lines across the twelve sections produce ~32 pp of body,
i.e. **~67 source lines per typeset page**. The budget divides as: statements 713 ln
(~10.6 pp), proofs 436 ln (~6.5 pp), remarks 312 ln (~4.7 pp), prose 675 ln (~10 pp). The
paper must shed **~9 pp ≈ 600 source lines**.

**Part A — content-preserving actions.** No numbered statement is lost; no hypothesis is
touched. Every proof marked "→ sketch" below is carried in full in the refereed theorem file,
which is the paper's standing justification for compressing it.

| # | section | action | Δ pp |
|---|---|---|---|
| **T1** | `sec:formal` | 2.0 → 1.0. `tab:lean` stays whole (it is the section). Halve the opening paragraph and the "not formalized" paragraph, keeping every negative claim but not its exposition. | **−1.0** |
| **T2** | `sec:open` | 2.0 → 1.0. Five open problems at ~11 lines each. Cut each to question + one sentence of why it is open + the source pointer; move the closing two-paragraph coda into the last item. | **−1.0** |
| **T3** | `sec:complexrank` | Proofs of `thm:regular0` (22 ln), `thm:monodromy` (20 ln) and `thm:branchpts` (16 ln) → sketches; `rem:notlabel` 13 ln → 4. Keep `lem:fold`'s proof in full — it is the mechanism the whole section turns on. | **−1.0** |
| **T5** | `sec:velocity` | Demote `thm:stationary` to a **corollary** of `thm:pencil1`/`thm:pencil2` with a three-line proof. It stays numbered and registered; only the duplicate derivation goes. Fixes redundancy §5.2 at the same time. | **−0.6** |
| **T7** | `sec:corner` | `prop:corner-loci` → a two-line corollary of `prop:endpoints` + `thm:stationary` (its proof already says as much, then re-derives both zero sets by hand). `rem:certificate` 18 ln → 10, or a footnote. | **−0.5** |
| **T8** | `sec:inverse` | Compress the proofs of `thm:cancellation`, `thm:pattern2` and `thm:profile` (62 ln of proof in the section) to their non-routine steps. | **−0.7** |
| **T11** | `sec:selfroot` | Compress the proofs of `thm:selfroot2` and `thm:selfroot-q`; both are inverse-function-theorem arguments carried in full in `self_root.md`. | **−0.5** |
| **T12** | `sec:ladder` | Compress `thm:Wfirst`'s proof; merge `rem:vieta` and `rem:ladder-flat`. | **−0.5** |
| **T13** | `sec:pencil` | Compress `thm:twodefect`'s proof and the `def:pencil`/`def:velnum` preamble. **Do not** trim the (J) display or `cor:twotwo`'s verification of it. | **−0.4** |
| **T14** | global | Merge or cut six low-load remarks: `rem:typed`, `rem:shape-breaks`, `rem:universal-scope`, `rem:dsub-endpoints`, `rem:profile-reading` (16 ln), `rem:bothpoints` → 3 lines. **Keep** `rem:fullcurve`, `rem:certificate`, `rem:notclaimed`, `rem:strip1only`, `rem:asym-sharp`, `rem:Wn` — each discharges an honesty rule. | **−0.8** |
| **T15** | `sec:prelim`, `sec:corner` | Add the §5.4 figure and delete the prose it replaces (the verbal description of $\lociB$'s three pieces, the $\corner$ component remark's geography, the location of $(a_2,b_2)$). Costs ~0.35 pp, saves ~0.45. | **−0.1** |
| | | **Part A subtotal** | **−7.1** |

**Part A alone lands the paper at ≈ 26.9 pp — still outside the band.** The last ~1 pp
cannot be found without giving something up.

**Part B — actions that cost a registered statement.** Each row names exactly what is lost.

| # | action | what is lost | Δ pp | recommend? |
|---|---|---|---|---|
| **T4** | Drop the principal-domain subsection of `sec:complexrank` (`prop:germ-const`, `thm:D`, lines ~155–210). | `thm:D` (registered) and `prop:germ-const` (registered). $D(a,b)$ is the *shape* of the domain, not one of the five descriptions; nothing downstream uses it except orientation. Keep one sentence recording that the real trace is $(0,C/(C-1))$. | **−0.9** | **Yes** |
| **T6a** | Cite `lem:analytic` and `thm:rankinv` to paper 1 instead of restating them. | Two registered statements become citations. `RESULTS.md` §6 already assigns `rank_velocity.md` Lem. 1.1 and Thm. 6.2 to **paper 1** (R18), so this is closer to correct attribution than to a cut. | **−0.35** | **Yes** |
| **T10** | `thm:selfroot-asym` → a remark, merged with `rem:asym-sharp`. | One registered statement demoted. `NOTATION.md` names this as the **first** trim candidate by name. | **−0.5** | **Yes** |
| **T6b** | Also cite `thm:rankinv-rational` to paper 1. | The rational closed form $q=P/(P-Q)$ — description (iv)'s engine and an abstract claim. | −0.15 | **No** — the headline needs it |
| **T9** | Drop `thm:noexponent` + `rem:noexponent-scope`, `thm:profile`'s $\mathcal I_{3+q}$ clause and `cor:root-rankdown`'s $\Tq(a,2)$ display (scope item **S1**). | `thm:noexponent` (registered); part of two others. Retires $\Tq$, $f_a$, $L_a$, $a_+(q)$ and $\psi_a$ from the paper, which also disposes of N1 and of the `NOTATION.md`-vs-card scope conflict. | −0.6 | **Hold in reserve** — the card asks for it; take it only if the band is hard |
| **T16** | Drop `sec:rigidity` entirely. | `thm:rigidity-false`, `thm:rigidity-B`. | −1.0 | **No.** This is the section that makes the paper trustworthy. Fix M2 instead. |

### Recommended package and total

**T1 + T2 + T3 + T5 + T7 + T8 + T11 + T12 + T13 + T14 + T15** (Part A, −7.1)
**+ T4 + T6a + T10** (Part B, −1.75) = **−8.85 pp**.

| | pp |
|---|---|
| current | **34.0** |
| after the recommended package | **≈ 25.2** |
| band | 22–26 |

That leaves ~0.8 pp of margin for the figure and for the M1–M6 fixes (which add net ~0.1 pp).
**T9 stays in reserve**: if the band turns out to be hard at 24, take it — it is the only
remaining cut that removes a scope problem and a notation breach along with its pages.

**Registered statements lost under the recommendation: three** — `thm:D` and
`prop:germ-const` cut, `thm:selfroot-asym` demoted to a remark — **plus two reattributed**
(`lem:analytic`, `thm:rankinv` cited to paper 1 rather than restated, which `RESULTS.md`
arguably wanted anyway). Every one is recorded in `NOTATION.md`'s "registered labels that turn
out not to be needed may be dropped; record the drop" clause. **No hypothesis is weakened, no
computer-assisted or numerical qualifier is removed, and none of the five descriptions of
$\loci$ loses its statement.**

### What must not be trimmed, under any pressure

The (J) display and `cor:twotwo`'s verification of it; `rem:fullcurve` and the $(4,\tfrac12)$
witness; the "computer-assisted" wording and the certificate in `thm:C2`/`rem:certificate`;
`rem:notclaimed`; every `[NUMERICAL]` disclaimer; `sec:rigidity`; and the (P1)–(P3) naming in
`thm:pencil1`. These are what make the paper's honesty legible to a referee, and they cost
about 1.5 pp in total — the best-spent pages in the manuscript.

---

## 7. Action list for the lead, in order

1. **M2** — repair `thm:rigidity-B`. Blocking; the theorem does not parse as printed.
2. **M1, M3, M4, M5, M6** — five local corrections, each one to three lines of edit.
3. **N1–N4** — amend `NOTATION.md` to record the 27 extra labels and the `tab:five` drop;
   prune `refs.bib`; remove or rewrite the two $\psi$ occurrences.
4. **S1** — decide the third-strip scope question (card says in, `NOTATION.md` says out).
5. **R1, R2** — fix the abstract's per-strip imprecision and add the sentence that says which
   of the five descriptions imply which. These two cost four sentences and remove the two
   objections a referee is most likely to open with.
6. **Trim** per §6 to ≈25 pp.
7. **Add the figure** (§5.4).
8. **R3–R18** — presentation, as time allows; R3 (the unnumbered Cor. 7.1 with its dropped
   caveat) is the one that most deserves to be near the top of this list rather than the bottom.

*Referee: `opus-p3-referee`. Read-only pass; no file in `paper3/` was modified. Numerics:
`scratch/ref_p3_numerics.py`, `scratch/ref_p3_numerics2.py`. Build: `paper3/build_ref/`.*
