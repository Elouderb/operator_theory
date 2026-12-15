# Paper 3 — style guide and label registry

Inherits everything from `../paper/NOTATION.md` (engine, packages, theorem environments, prose
rules, the "no new mathematics" rule, the Lean rule) and from `../paper2/NOTATION.md` (the
practice of a single source-of-truth list and a fixed label registry). Only the additions and
the paper-3 registry are recorded here. **Where this file and an inherited one disagree, this
file wins for paper 3.**

## Files
- `main.tex` — preamble, macros, theorem environments, `\input{sections/...}`. Section agents
  do not edit it; ask the lead for a new macro.
- `sections/<name>.tex` — one file per section; starts with `\section{...}\label{sec:<name>}`;
  no preamble, no `\usepackage`, ASCII only outside comments.
- `refs.bib` — keys fixed below.
- `figures/` — currently empty (see `figures/README.md`). No figure is required.
- `build/` — output directory; git-ignored.

Build: `TL=$(ls -d ~/.TinyTeX/bin/*/); export PATH="$TL:$PATH"` then
`pdflatex -interaction=nonstopmode -output-directory=build main.tex`, `(cd build && BIBINPUTS=..
bibtex main)`, then two more `pdflatex` passes. `./make_arxiv.sh` does all of this and
test-compiles the bundle in isolation.

## Source of truth
Every numbered statement in this paper is a statement of one of the following, **with identical
hypotheses**. Nothing else may be numbered.

| source | covers |
|---|---|
| `../RESULTS.md` §6 (rank as a variable) and §7 (transcendence ladder) | the index; use it to check a statement's label (PROVED / CITED / NUMERICAL) before transcribing |
| `../theorems/pencil.md` | `sec:pencil` |
| `../theorems/rank_velocity.md` | `sec:velocity`, part of `sec:corner` |
| `../theorems/complex_rank.md` (incl. §5.4′) | `sec:complexrank`, `sec:corner` |
| `../theorems/inverse_structure.md` | `sec:inverse`, `sec:ladder` |
| `../theorems/self_root.md` | `sec:selfroot` |
| `../theorems/stationary_rigidity.md` | `sec:rigidity` |
| `../theorems/DEFINITIONS.md` | all notation, especially §3.2–§3.3 (the loci) and §12 (clashes) |
| `../lean/STATUS.md` | `sec:formal` — declaration names verbatim |
| `../literature/citation_verification.md` | every bibliographic record, incl. the Corless corrected-form note |

Paper 1 (`\cite{louderback2026a}`) and paper 2 (`\cite{louderback2026b}`) are cited, never
reproved. **The `theorems/*.md` files are not citable objects**: name them in `%` comments
only, never in printed text and never with `\cite`.

Out of scope (paper 4): the third strip, Koenigs coordinates, `super_root_path.md`,
`base_monotonicity.md`, `third_strip_order.md`, the third super-root.

## Macros (defined in `main.tex`; use these, never redefine)

### Inherited and kept
| macro | renders | meaning |
|---|---|---|
| `\R` `\C` `\N` | blackboard | number sets |
| `\Rpos` | `\mathbb{R}_{>0}` | the carrier `X = (0,\infty)` |
| `\Phiq` | `\Phi_q` | the generator `(1-q)x + q\ln x` |
| `\Aq` `\Mq` `\Tq` | `A_q` `M_q` `T_q` | strip operations at ranks `1+q`, `2+q`, `3+q` |
| `\alq` | `\alpha` | `(1-q)/q`; write `\alq = (1-q)/q` **once**, in `sec:prelim` |
| `\W` | `W` | principal Lambert `W`; other branches are `W_k` |
| `\Om` | `\Omega` | the omega constant `W(1)` |
| `\eq` | `e_q` | the moving identity |
| `\lean{...}` | typewriter | Lean declaration names |
| `\Ltan` `\Rtan` | `L_u` `R_v` | the tangent kernels of paper 2's no-go |

### New in paper 3
| macro | renders | meaning |
|---|---|---|
| `\lociA` | `\mathcal{L}_1` | `{(a,b) : a+b = ab}` |
| `\lociB` | `\mathcal{L}_2` | `{(a,b) : a^b = ab}`, the **full** curve (see below) |
| `\loci` | `\mathcal{L}` | the degeneracy locus `\lociA \cup \lociB` |
| `\Agr` | `\operatorname{Agr}` | agreement set / base locus of a pencil |
| `\Zt` / `\Zt[q]` | `\mathcal{Z}_t` / `\mathcal{Z}_q` | stationary set (optional argument = the parameter; default `t`) |
| `\Ztwo` / `\Ztwo[q]` | `\mathcal{Z}^{(2)}_t` | second-strip stationary set |
| `\rankinv` | `\rho` | the **rank inverse** `\rankinv_i(a,b,n)` |
| `\sroot` | `\sigma` | the **self-root** `\sroot_r(n)` |
| `\dsub` | `\ominus_q` | deformed subtraction, used infix: `a \dsub b` |
| `\iq` | `\iota_q` | the group inverse `\iq(b) = \Mq(b,-1)` |
| `\corner` | `\Gamma` | the `C^1` corner-free curve `\{\Ltan = \Rtan\}` |
| `\Elem` `\ElemW` `\Kr` | `\mathcal{E}` `\mathcal{E}(W)` `\mathcal{K}` | elementary class, the `W`-elementary tower, `\Kr_r` the rank-`r` closed forms |

### Deliberately dropped from paper 2's block
`\Fq \Tri \Gimp \Fhier \Gimpk \osc` — the deformed factorial and its hierarchy are paper 2's
subject and appear nowhere in paper 3's sources. If a writer needs one, that is a sign the
section has drifted out of scope; raise it with the lead rather than redefining it locally.

## Fixed notation

- **Rank.** `r \in [1,3]` is the variable. `q := r - \lfloor r\rfloor`, and
  `a[r]b = \Aq(a,b)` for `r \in [1,2]`, `a[r]b = \Mq(a,b)` for `r \in [2,3]`. The junction is
  `r = 2`. Write the invariant in text as `$2\,[r]\,2 = 4$`. Never use `t` for the rank
  parameter of Construction A; `t` is the pencil parameter of `sec:pencil` only.
- **Generator.** `\Phiq(x) = (1-q)x + q\ln x` on `\Rpos`; `\alq = (1-q)/q` for `q\in(0,1)`;
  `\Aq(a,b) = \Phiq^{-1}(\Phiq a + \Phiq b)`, `\Mq(a,b) = \Phiq^{-1}(b\,\Phiq a)`, with the
  Lambert-`W` closed forms of `complex_rank.md` Def. 1.1. Cite `corless1996` at the **first**
  use of `W`.
- **The locus — stated exactly once, in `sec:prelim`, and never re-stated.**
  `\lociA = \{(a,b)\in\Rpos^2 : a+b = ab\} = \{(a-1)(b-1)=1\}`, and
  `\lociB = \{(a,b)\in\Rpos^2 : a^b = ab\}` is the **FULL** zero set — both branches
  `\{(b^{1/(b-1)},b) : b>0,\ b\neq1\}`, the line `b=1`, and `(1,1)`. The upper half alone
  (`b>1`) is the convention of `characterization.md`; **paper 3 never uses it**, because
  `rank_velocity.md` Thm. 2.1 is *false* for it (witness `(4,\tfrac12)`, where
  `\Mq(4,\tfrac12)=2` for every `q`). `sec:prelim` must say this in one sentence.
  `\loci := \lociA \cup \lociB`, and `\lociA \cap \lociB = \{(2,2)\}`.
- **Rank velocity.** `\partial_r`, written `\partial_q` on a fixed strip (they agree, since
  `q = r - \lfloor r\rfloor`); say that once in `sec:velocity` and then use `\partial_q`.
- **Pencil.** `(\Phi_t)_{t\in[0,1]}`, `\Phi_0 = \mathrm{id}`, `\Phi_1 = \ln`; agreement sets
  `\Agr(A)`, `\Agr(M)`; stationary sets `\Zt`, `\Ztwo`. The junction hypothesis of
  `pencil.md` Thm. 5.3 is written `(J)` and is always displayed with the theorem.
- **Real power.** `a^b` for `a>0`. **Complex rank.** the germ `\mathbf A_{a,b}`, its principal
  domain `D(a,b)`, branch points `q_k = s/(s + W_k(-s/(ep)))` with `p = ab`, `s = a+b`.
  In `sec:complexrank` only, `p` and `s` mean `ab` and `a+b`; say so at the top of the section.

## Symbol clashes — the paper-3 resolutions

`../theorems/DEFINITIONS.md` §12 records deliberate collisions across the source files. Paper 3
resolves them as follows; these choices are binding.

| collision (source) | paper 3 writes | why |
|---|---|---|
| `\rho` = rank inverse (`rank_velocity.md` Def. 6.1) **vs** `\rho` = self-root (`self_root.md` Def. 0.3) | **rank inverse `\rankinv_i(a,b,n)` keeps `\rho`; the self-root becomes `\sroot_r(n)`** (`\sigma`) | the rank inverse is one of the paper's five descriptions of `\loci` and appears in more sections; the self-root is confined to `sec:selfroot`. `sec:selfroot` must open with one sentence saying that the source file writes `\rho` |
| `S_q` = deformed subtraction (`inverse_structure.md` Def. 1.3, Lean `Hyperops.S`) **vs** `S_q(a) = a\Phi_q(a)` (`self_root.md` Def. 2.1) | **deformed subtraction becomes the infix operator `a \dsub b`** (`\ominus_q`); `self_root.md`'s generating function is written out as `a\,\Phiq(a)` and given no letter | an operator symbol reads better than `S_q(a,b)` and removes the clash outright. `sec:formal` must note that the Lean name is still `Hyperops.S` |
| `\mathcal L_2` = the full curve **vs** `\mathcal L_2^{+}` (`characterization.md`) **vs** `\mathcal L_S` in `(a,n)` coordinates (`self_root.md` Def. 5.0) | **`\lociB` is always the full curve**; `self_root.md`'s set is renamed or written out in `sec:selfroot`, with a remark that it is not the degeneracy locus | see "Fixed notation" |
| `p` = 1-periodic wobble **vs** `p = ab` (`rank_velocity.md`, `complex_rank.md`) | **`p = ab` only, and only inside `sec:complexrank`**; the wobble does not appear in paper 3 | paper 3 has no wobble section |
| `\alpha` = `(1-q)/q` **vs** Fatou coordinate | **`\alq` is always `(1-q)/q`**; no Fatou coordinate appears | Reading C is out of scope |
| `L` = tangent kernel `L_u` **vs** principal fixed point `L(q,a)` | **`\Ltan` is always the tangent kernel**; the third-strip fixed point does not appear | third strip out of scope |
| `\psi` = Koenigs function **vs** digamma | **neither appears** (satisfied at integration: the Koenigs `\psi_a`, `T_q`, `f_a`, `L_a` and the `\Tq` macro were all removed with the third-strip material — see the integration log below) | — |
| `\psi` = local inverse of `\chi` in the Lambert fold normal form (`complex_rank.md` Lem. 4.1) | **allowed, and used only inside `sec:complexrank`**, where no other `\psi` occurs | it is the source file's own letter for `\chi^{-1}` and is local to `lem:fold`, `thm:monodromy`, `thm:winding` |
| `\sigma` = self-root `\sroot` **vs** `\sigma` = the local square root `\sigma^2 = z_A + 1/e` (`sec:complexrank`) | **both stand**; they never occur in the same section (`\sroot` is `sec:selfroot`/`sec:open` only, the square root is `sec:complexrank` only) | recorded rather than renamed; a rename to `\tau` remains available if a referee objects |

## Label registry (use EXACTLY these; new labels only with the lead's agreement)

**Sections**, in `\input` order — this order is fixed in `main.tex`:
`sec:intro sec:prelim sec:pencil sec:velocity sec:corner sec:complexrank sec:inverse
sec:selfroot sec:ladder sec:rigidity sec:formal sec:open`

**Numbered statements**, by section. Each row of the stub `% Source:` comments carries the same
label, so the registry and the stubs cannot drift apart.

| section | labels |
|---|---|
| `sec:prelim` | `def:constructionA def:loci lem:intersection` |
| `sec:pencil` | `def:pencil def:velnum thm:twodefect thm:pencil1 thm:pencil2 cor:nowobble thm:bothstrips cor:twotwo` |
| `sec:velocity` | `lem:analytic thm:vel1 thm:vel2 prop:endpoints thm:stationary cor:twotwo-vel thm:signlaw def:rankinv thm:rankinv thm:rankinv-sing thm:rankinv-rational` |
| `sec:corner` | `prop:mismatch prop:corner-loci thm:corner-analytic thm:C1 thm:C2 thm:C3` |
| `sec:complexrank` | `def:germ thm:branchpts thm:accumulation thm:regular0 prop:germ-const thm:D thm:twotwo-cont lem:fold thm:monodromy thm:winding` |
| `sec:inverse` | `thm:group thm:iota def:dsub thm:cancellation thm:pattern1 thm:pattern2 thm:profile thm:noexponent` |
| `sec:selfroot` | `def:selfroot thm:selfroot1 thm:selfroot2 thm:selfroot-q thm:selfroot-asym thm:universal cor:root-rankdown` |
| `sec:ladder` | `thm:Wsecond thm:Wfirst cor:solveW def:rankclosed thm:ladder` |
| `sec:rigidity` | `thm:rigidity-false thm:rigidity-B` |
| `sec:open` | `openp:pencil-char openp:monodromy-global openp:rankinv-junction openp:selfroot2 openp:thirdsuperroot` |

A writer who finds that a source statement does not fit any registered label must **stop and
ask**, not invent a label. Registered labels that turn out not to be needed may be dropped;
record the drop here (as `paper2/NOTATION.md` records its retired labels).

**Tables**: `tab:lean` (`sec:formal`, required); `tab:five` (`sec:intro`, optional — the five
descriptions of `\loci` against their section labels; add it only if the prose is clearer with
it). **Figures**: none registered. `figures/` is empty by design.

**Equations**: `eq:Phiq` (`sec:prelim`), `eq:loci` (`sec:prelim`), `eq:V1` `eq:V2`
(`sec:velocity`, the two velocity formulas), `eq:rankinv` (`sec:velocity`, `q = P/(P-Q)`),
`eq:J` (`sec:pencil`, the junction hypothesis), `eq:branch` (`sec:complexrank`, `q_k`).
Use `\eqref`. Displays that need only a `\tag` carry no label.

## Citation keys

Base: `refs.bib` is a copy of `../paper2/refs.bib` plus the paper-3 additions. Cite **only**
keys listed here.

- **Required, new in paper 3**: `louderback2026a` (paper 1 — Construction A, the characterization
  theorem, and strips from rank 0 to pentation), `louderback2026b` (paper 2 — the stationarity
  and rank-flow no-go theorem, wobble selection, and the deformed factorial hierarchy),
  `ritt1925`, `rosenlicht1969`, `bronstein2008` (all three for `sec:ladder`; all three verified
  at source in `../literature/citation_verification.md`).
- **Inherited and expected to be used**: `corless1996` (Lambert `W`; cite at first use, and use
  the **corrected form** of eq. (4.22) recorded in `../literature/citation_verification.md`),
  `lean4`, `mathlib2020` (`sec:formal`), `aczel1966` (functional equations, if needed).
- **Inherited, present but paper-2-only**: everything else in `refs.bib`. Do not cite them.
- **`popoviciu`**: has no verified record anywhere in the repository. **Do not cite it** unless
  the lead adds a verified entry first.
- **No key exists, and none may be added, for the `theorems/*.md` files.** Provenance goes in a
  `%` comment above the statement, in the form `% Source: pencil.md Thm. 3.1`.
- Do not cite the unsuffixed `louderback2026` (paper 2's key for paper 1).

## Honesty rules (binding; a referee pass will check each one)

1. **No new mathematics.** Every numbered statement is a statement of a refereed
   `../theorems/*.md` file with the **same hypotheses**. Put `% Source: <file> <Thm. n.m>`
   immediately above it. If the source has a hypothesis, the paper has it too — in particular
   the junction hypothesis `(J)` of `pencil.md` Thm. 5.3 and the strict-concavity hypotheses of
   `pencil.md` Thm. 4.4 / `stationary_rigidity.md` Thm. 2.1 are never suppressed.
2. **Computer-assisted results say so, in the statement, and name the certificate.** The only
   one in this paper is the `C^2` count (`thm:C2`, `complex_rank.md` §5.4′ Thm. 5.6g):
   write "computer-assisted" in the theorem and name
   `scratch/complex_rank_c2_certificate.py` in a footnote or an adjacent remark.
3. **`[NUMERICAL]` facts appear only in remarks, never in a numbered statement.** This covers
   the accumulation rate of `complex_rank.md` Thm. 2.5, the extent in Thm. 3.4, the components
   of `\corner` in Thm. 5.4, and `stationary_rigidity.md` Prop. 3.5 for Family I.
   `complex_rank.md` Cor. 5.6b is `[NUMERICAL]` **and superseded** — do not state it at all.
4. **Papers 1 and 2 are cited, not reproved.** The characterization theorem is
   `\cite{louderback2026a}` and the stationarity/rank-flow no-go theorem is
   `\cite{louderback2026b}`. `rank_velocity.md` Cor. 3.3 and `pencil.md` Cor. 7.1 rest on
   them; present them as consequences of cited results.
5. **Rigidity is a limitation, not a result.** `sec:rigidity` exists so that `sec:pencil` is not
   read as a characterization. State the bump counterexample (`stationary_rigidity.md` Thm. 3.3,
   Thm. 6.2′) as what it is: the locus data cannot replace analyticity.
6. **The `\lociB` convention is stated once**, in `sec:prelim`, with the sentence explaining why
   the `b>1` half alone would falsify `thm:stationary`. Never re-state or re-qualify it.
7. **Lean.** `\lean{...}` appears in `tab:lean` or a footnote, never inside a theorem statement.
   Claim certification only where `../lean/STATUS.md` shows it; the second-slot inverse and
   `inverse_structure.md` Thm. 2.6(3) are explicitly **not** formalized.
8. **No speculation about the ladder.** `thm:ladder` (`\Kr_r = \ElemW` for `r\in(1,3]`) is the
   whole of what may be claimed. Nothing about "solving equations with operands" beyond it.
9. **Closed problems are not listed as open.** `complex_rank.md` §6.1's first `[OPEN]` (the
   `C^2` count) is closed by §5.4′; `stationary_rigidity.md` (O1) is closed by Thm. 6.2′.
10. **Scope.** The third strip, Koenigs coordinates, the super-root path, base-monotonicity and
    the third super-root belong to paper 4. One sentence in `sec:intro` saying so; otherwise
    they are mentioned only where a source statement forces it, and never numbered.
11. Prose: plain and declarative. No "novel", "remarkable", "elegant", "surprising". Use "we".

## Length targets (pages)

| section | target |
|---|---|
| abstract | ≤ 150 words (hard cap) |
| `sec:intro` | 2 |
| `sec:prelim` | 1.5 |
| `sec:pencil` | 2.5 |
| `sec:velocity` (velocity + rank inverse) | 3 |
| `sec:corner` (smoothness at `r = 2`) | 2.5 |
| `sec:complexrank` | 3 |
| `sec:inverse` | 2.5 |
| `sec:selfroot` | 2 |
| `sec:ladder` | 1.5 |
| `sec:rigidity` | 1 |
| `sec:formal` | 0.75 |
| `sec:open` | 0.75 |
| **body total** | **≈ 23** |
| front matter + references | ≈ 1.5–2 |
| **paper total** | **≈ 22–26** (the card's band) |

If a section overshoots, trim inside it: the first candidates are `sec:selfroot`'s asymptotics
(`thm:selfroot-asym`), `sec:pencil`'s optional structure theorems, and `sec:complexrank`'s
shape results. Never trim a hypothesis, and never delete a numbered statement to make length.

## Phase 1 note (skeleton)

Written by `opus-p3-skeleton` under card `6be9341f`. Section files contain **no mathematical
content**: each is a `\section` with its registry label, a `% Source:` inventory naming the
exact theorem-file statements to transcribe, and a `% Target length:` line. Phase 2 writers
replace the comments with prose and statements; they must leave the `% Source:` lines in place,
above the statements they justify.

### Known phase-1 build condition

`./make_arxiv.sh` **aborts while the stubs are empty**, at its first `bibtex` call: with no
`\cite` anywhere, BibTeX reports "I found no `\citation` commands" and exits `2`, which
`set -euo pipefail` treats as fatal. This is not a defect in the script and needs no fix — the
first citation a Phase 2 writer adds clears it. (Verified: a scratch build carrying the nine
expected keys ran `bibtex` with 0 errors and 0 warnings.) The plain three-pass `pdflatex` build
is clean today: **0 errors, 0 undefined, 0 Overfull, 0 Underfull, 1 page** (all sections empty).

---

## Phase 4 note (integration) — registry amendments and the removal log

Written by `opus-p3-integrate` under card `6be9341f`, after `reviews/REFEREE.md`. Everything in
this section amends the registry above; where the two disagree, this section is current.

### Preamble additions

- `\newtheorem*{remark*}{Remark}` — one unnumbered remark environment, used once (end of
  `sec:inverse`, the pointer to paper 4).
- `\usepackage[section]{placeins}` — inserts a `\FloatBarrier` before every `\section`, so no
  float can cross a section boundary. This is what keeps `fig:locus` inside `sec:prelim` and
  `tab:lean` inside `sec:formal`, and it is what cleared the last underfull `\vbox`.
- `\Tq` **removed** from the macro block: the third-strip operation no longer appears.

### Ratified labels (were used but unregistered; now part of the registry)

- *Statements*: `prop:twoinverses` (`sec:inverse`, = `inverse_structure.md` Prop. 2.3),
  `cor:monodromy-M` — **withdrawn**, see the removal log.
- *Equations*: `eq:zA` `eq:usub` `eq:transfer` (`sec:complexrank`), `eq:strip2self`
  (`sec:selfroot`), `eq:corner-coeffs` (`sec:corner`), `eq:defects` `eq:naive` `eq:V`
  (`sec:pencil`/`sec:prelim`/`sec:velocity`), `eq:twodefect` (`sec:pencil`). Each is `\eqref`ed
  in its own section.
- *Remarks* (remark labels are not numbered content; ratified and recorded here so that the
  file remains the contract): `rem:asym-sharp` (absorbed, see below), `rem:certificate`,
  `rem:dsub-endpoints`, `rem:fullcurve`, `rem:ladder-flat`, `rem:notclaimed`, `rem:notlabel`,
  `rem:profile-reading`, `rem:shape-breaks`, `rem:strip1only`, `rem:typed`,
  `rem:universal-scope`, `rem:vieta`, `rem:Wexpressible`, `rem:Wn`.
  Withdrawn: `rem:bothpoints` (kept, shortened), `rem:noexponent-scope`,
  `rem:rankinv-elementary` (merged into `rem:ladder-flat`).
- *Registered and never used*: `tab:five` (the five-descriptions table in `sec:intro`). The
  prose carries it as a displayed quote instead. **Drop recorded.**

### Removals and demotions, with reasons

**Scope decision S1 (lead: `NOTATION.md` rule 10 wins over the card).** No numbered environment
may carry rank-`3+q` material. Consequences:

| item | action | reason |
|---|---|---|
| `thm:noexponent` (+ `rem:noexponent-scope`) | **removed** | `inverse_structure.md` Thm. 4.5 is a statement *about* rank `3+q`; it cannot be stated without `T_q`, `f_a`, `L_a`, `a_+`. Referee item T9. |
| `openp:thirdsuperroot` | **removed** | rank-4 super-root; folded into one sentence of `sec:open`'s closing paragraph, pointing at paper 4. |
| `thm:pattern2` | **restated**, hypotheses unchanged | `T_q(b,-1)` replaced by the second-strip closed form `c_q(b) := \Phi_q(1)/\Phi_q(b)`, which `inverse_structure.md` Thm. 2.5 proves equal to it under exactly the stated hypotheses (`e_q < b < a_+(q)`, `b != 1`), and which the source itself calls "a property of the closed form". All conclusions of Thms. 2.6 and 2.7 are kept verbatim. |
| `thm:profile` | **clause removed** | the `I_{3+q}(a) = {1}` clause and the Koenigs step in its proof. This is what carried `\psi_a`. |
| `cor:root-rankdown` | **clause removed** | the `M_q(a,a) = T_q(a,2)` display and its proof line. |
| `rem:universal-scope`, `rem:shape-breaks` | **rewritten** | their `T_q` sentences; `rem:shape-breaks` also loses the numerical `\sroot_{2+q} != T_q(.,1/2)` check, which was third-strip. |
| one `remark*` at the end of `sec:inverse` | **added** | the single unnumbered pointer to paper 4 that S1 allows. |

**Length (referee Part A + T4 + T6a + T10, plus the additional demotions below).**

| item | action | reason |
|---|---|---|
| `thm:D`, `prop:germ-const` | **removed** (T4) | the principal domain `D(a,b)` is the *shape* of a domain, not one of the five descriptions. Both facts survive as prose in `sec:complexrank`: the germ is the constant `C` on `\lociA`, and `D(a,b) \cap R = (0, C/(C-1))` — the one sentence the referee asked to keep. |
| `lem:analytic` | **demoted to cited prose** (T6a) | `RESULTS.md` §6 assigns `rank_velocity.md` Lem. 1.1 to paper 1; now cited to `louderback2026a`, with `eq:naive` retained. |
| `thm:rankinv` | **kept, proof reattributed** (T6a) | `RESULTS.md` §6 assigns `rank_velocity.md` Thm. 6.2 to paper 1; the proof is now headed "see `louderback2026a`". The statement stays because description (iv) and `thm:rankinv-sing` depend on it. |
| `thm:selfroot-asym` | **demoted to a remark** (T10) | named in the length-targets section above as the first trim candidate. The two-term asymptotic and the numerical disclaimer are both kept, with `rem:asym-sharp` merged into it. |
| `thm:stationary` | **demoted to a corollary** (T5) | it is `thm:pencil1`/`thm:pencil2` for the pencil `id`/`ln`; the duplicate derivation went, the statement did not. The label is unchanged, so all cross-references still resolve — but it now prints as *Corollary*. |
| `cor:twotwo-vel` | **demoted to a remark** | `2[r]2 = 4` is proved four times in the manuscript; `RESULTS.md` §6 assigns `rank_velocity.md` Cor. 2.3 to paper 1. `cor:twotwo` (pencil) remains the numbered statement. |
| `thm:selfroot-q` | **demoted to a remark** | `self_root.md` Thms. 3.1–3.2, the `q`-monotonicity of the self-root: supporting material, not one of the five descriptions. Statement kept in full; proof replaced by a one-sentence sketch pointing at the source file. |
| `cor:monodromy-M` | **demoted to prose** | it was an unregistered extra label; the `M`-analogue is now a paragraph after `thm:winding`, with the `(4,1/2)` witness intact. |
| `def:pencil`, `def:velnum`, `def:rankinv`, `def:selfroot`, `def:germ` | **demoted to prose** | definitions, not results; no mathematical content lost, and their labels are retired. |
| `prop:corner-loci` | **proof shortened**, statement kept | its old proof re-derived by hand what it had just cited. |

Proofs throughout were compressed to their non-routine steps. The standing justification is that
every proof is carried in full in the refereed theorem file named in the `% Source:` comment
above the statement. **No hypothesis was weakened, no computer-assisted or numerical qualifier
was removed, and none of the five descriptions of `\loci` lost its statement.**

### Figure

`fig:locus` (`figures/locus.pdf`, produced by `figures/make_figures.py` with the project venv)
is the paper's only figure and lives in `sec:prelim`. Two panels: the quadrant `(0,5]^2` with
`\lociA`, the **full** `\lociB` (both branches of `a = b^{1/(b-1)}` plus the line `b = 1`), both
components of `\corner = {L_u = R_v}` drawn as a zero contour, the marked points `(2,2)` and
`(a_2,b_2)`, and the witness `(4,1/2)`; and a zoom on `(2,2)` showing `\corner` crossing
`\lociA` transversally. It is cited from `rem:fullcurve`, `thm:C1`, the `\corner` component
remark and `thm:C2`. The script asserts, at 40 digits, that `(a_2,b_2)` lies on `\corner` and
satisfies `L_u = -2(ab-1)^2`, so the figure cannot silently disagree with `thm:C2`.

### MSC and bibliography

- MSC: **Primary 39B22; Secondary 26E60, 30D05, 33E20, 26A24**. Dropped at the referee's
  instruction: **26A51** (convexity — it advertises the concavity hypothesis `thm:pencil1`
  disclaims) and **33B15** (Gamma and related functions — it does not contain Lambert `W`).
  The referee preferred 30B40 to 30D05; both are recorded in a `% LEAD:` comment in `main.tex`.
- `refs.bib` pruned from 28 entries to the **8** that are cited. The unsuffixed
  **`louderback2026` is deleted**, so the foot-gun recorded above no longer exists.
  `louderback2026b` is now cited once, in `sec:intro`.

### Length status at the end of Phase 4

**31 pages** (band 22–26), clean: 0 errors, 0 undefined references or citations, 0 Overfull,
0 Underfull, every bib entry cited, floats inside their sections. Content-preserving compression
is exhausted; the referee's full recommended package (Part A + T4 + T6a + T10) and its reserve
(T9) have all been applied, together with the additional demotions above. Measured cost of the
remaining five pages, for the lead:

| option | resulting page count | what it costs |
|---|---|---|
| drop `sec:selfroot` **and** `sec:ladder` | **26** (measured) | the self-root results (`self_root.md` Thms. 1.1, 2.3, 4.1, 5.1, Cor. 6.3) and the transcendence ladder (`K_r = E(W)`), both named in the card |
| drop `sec:inverse` | **28** (measured) | the group law, deformed subtraction, the cancellation laws (the Lean-certified block) and the identity profile |
| compress every section to its target above | ≈ 26 | requires removing further registered statements; the writers declined to choose, and so does this pass |

This is the same escalation both Phase 2 writers made: **which mandated content comes out is the
lead's decision, not the integrator's.**

---

## Phase 5 note (refocusing and mathematical repair)

Paper 3 has been refocused into a ~20–22 page manuscript around the **five descriptions of the
degeneracy locus $\mathcal{L}$**:

- **Title tightened** to *Rank as a variable: one degeneracy locus, five descriptions*.
- **Retired and removed from `paper3/sections/`:** `sections/inverse.tex`, `sections/selfroot.tex`,
  `sections/ladder.tex` (no longer included in `main.tex`). Unused macros (`\sroot`, `\dsub`,
  `\iq`, `\Elem`, `\ElemW`, `\Kr`) removed from `main.tex`, and `refs.bib` pruned to the 5 cited
  keys (`corless1996`, `lean4`, `mathlib2020`, `louderback2026a`, `louderback2026b`).
- **New registered label:** `lem:rigidity-crit` in `sec:rigidity` (Cauchy-defect reduction,
  exactness criterion `(E\infty)`--`(E0)`, and end identity, restored so `thm:rigidity-false`
  and `thm:rigidity-B` carry complete, self-contained proofs).
- **Retired labels** (with the removed sections): all labels of `sec:inverse`, `sec:selfroot`,
  `sec:ladder`, and `openp:selfroot2`.
- **Symbol clash resolved:** the local square root in `sec:complexrank` is renamed from
  `\sigma` to `\tau`, avoiding any collision with `\sigma` in `sec:rigidity` and
  `\sigma_1,\sigma_2` in `sec:velocity`.
- **Cross-paper citations:** raw theorem numbers (`Theorem 4 of \cite{louderback2026a}`)
  replaced throughout by title/role references (*the characterization theorem of
  \cite{louderback2026a}*).
