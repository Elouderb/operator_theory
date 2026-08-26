# Revision plan (round 2) — merging the two referee reports

Sources: `build/REFEREE.md` (fidelity referee, §(c) trimming) and `build/JOURNAL_REFEREE.md`
(journal-style referee: significance, presentation, literature, page comments §6). Target:
**≤ 32 pages**, functional-equations framing, no statement changed unless listed here.

## Global decisions (lead)
- **Framing.** The paper is about two *conditional Cauchy equations on curves* (the loci) and what
  they force. Headline results, in this order: the two-strip characterization (`thm:char`), the
  complete solution of the second-strip equation (`thm:strip2`, promoted from "step" to result),
  the `ℓ∞`-family of half-plane counterexamples (`thm:analytic-fails`). Supporting: `thm:cinf-fails`,
  the wobble counterexample (`prop:wobble-counterexample`), the selection theorems of §5, the
  degeneracy lemma. The no-go theorem stays but is presented briefly as a corollary-level result.
- **Appendices.** §6 (bifurcation) becomes **Appendix A** (≤ 1.5 pp): closed forms for `a_±(q)`,
  the multiplier, endpoints `e^{1/e}`, `e^{-e}`, Figure 2 — proofs kept (they are short); drop the
  numerical 2-cycle evidence and the Schröder coefficients; delete the "drawn from the working
  checkpoint" sentence and the script citation. §3.5 + `prop:readingC-reduction` become
  **Appendix B** (≤ 1.5 pp); §9 states the one-strip open problem in disc coordinates with a
  two-sentence indication of the obstruction and points to Appendix B.
- **Literature to add** (bib agent verifies): conditional / restricted-domain Cauchy equations —
  Kuczma 1978 (`kuczma1978`), Dhombres–Ger 1978 (`dhombresger1978`), Kuczma's book (`kuczma1968`),
  Kuczma–Choczewski–Ger 1990 (`kcg1990`) for iterative functional equations and Abel-type
  non-uniqueness; named results now cited: Carlson's theorem via Boas (`boas1954`),
  Bernstein–Doetsch (`bernsteindoetsch1915`), Grönwall (`gronwall1919`), Osgood (`osgood1898`),
  Seeley extension (`seeley1964`). Use exactly these keys.
- **Notation collisions.** flow time in §4 is `\tau` (not `s`); the Tsallis/nonextensive index in
  §7 is `\varsigma` (not `s`); Naudts' integration variable is `v` (not `t`); multipliers in
  Appendix A keep `\lambda` with a one-line note that §4's clock speeds are unrelated. A half-page
  **notation table** goes at the end of §2.
- **Sentences to delete:** the "working checkpoint" sentence (old §6 opening); the
  `verify_construction_A.py` citation inside a proof; Remark 4.13's "not the form we first wrote"
  (keep the §8 paragraph "Formalization changed two things" as the single place).
- **Title:** unchanged for now; the referee's alternative ("Degeneracy-locus preservation
  characterizes a Lambert-$W$ pencil of hyperoperation generators") is recorded as a comment in
  `main.tex` for the author to decide.
- **Small-fraction readability:** in displayed bounds use `\frac` not `\tfrac`.

## Per-file instructions

### abstract.tex (Agent 1)
Rewrite: sentence 1 poses the problem (interpolating +, × by conjugated addition and the two
degeneracy loci); sentence 2 is the characterization theorem; then sharpness (one strip fails for
`C^∞` and half-plane analyticity; full-analyticity open); then the second-strip classification;
then the selection theorem and the no-go in one sentence each; domain caveat; Lean in the last
sentence. Do not use `2[r]2 = 4` before it is explained — write "the identity `2+2 = 2·2 = 2^2 = 4`
propagates to every rank" instead. ≤ 170 words.

### intro.tex (Agent 1) — target 2.5 pp
- Page 1 must contain: the displayed question ("Can the identity be promoted from an imposed axiom
  to a selection principle?"), the two equations (F1)/(F2) in words + display, and a one-line
  statement of `thm:char`. Move the survey of prior families to a short paragraph after that.
- Reduce §1.4 "What is not new" to five lines + pointer to §7 (which absorbs the list).
- Add two sentences placing (F1)/(F2) in the conditional-Cauchy tradition (`kuczma1978`,
  `dhombresger1978`) and noting that `thm:cinf-fails` is the free-choice phenomenon familiar there.
- Keep the domain caveat (short) and the roadmap; keep the Lean paragraph to three sentences.
- Apply the page-referenced comments of JOURNAL_REFEREE.md §6 that concern pp. 1–5.

### prelim.tex (Agent 1) — target 3.5 pp
- Keep all statements. Tighten proofs of `thm:closedforms`; keep Figure 1 (add asymptote marks in
  `figures/make_figures.py` only if trivial — otherwise leave). Add the **notation table**
  (half page) at the end. Apply §6 page comments for pp. 5–9.

### characterization.tex (Agent 1) — target 6.5 pp (+ Appendix B ≤ 1.5 pp)
- Reorder: 3.1 loci and the conditional-Cauchy framing (one paragraph, cite `kuczma1978`); 3.2
  `thm:strip2` presented as a result ("the second-strip equation is solved completely"); 3.3
  `thm:char` with full proof (unchanged); 3.4 sharpness (`thm:cinf-fails`, `thm:analytic-fails`,
  `prop:singular-at-one`). Move 3.5 (`openp:readingC` statement stays in §9 as a pointer — see
  open.tex — and `prop:readingC-reduction`) to a new file `sections/appendix-readingc.tex` with
  `\section{What is known about the one-strip problem}\label{sec:app-readingc}`. Fix the
  `\tfrac43` display to `\frac{4}{3}`; the referee misread it, so make it legible. Apply the §6
  page comments for pp. 10–19.

### nogo.tex (Agent 2) — target 3 pp (from 6.3)
- §4.1–4.3 to ≤ 1.5 pp: one definition block (generator family, strips, junction paths, hypothesis
  (T)), Lemma 2.1 stated with a proof sketch, the kernel lemma as a remark, then `thm:stationary`
  with its 3-step proof (unchanged statement). Keep `rem:nogo-kink` (short). Drop the domain
  remark or fold it into one sentence.
- Rank flows: compress the definition to the five axioms in one display; `thm:nogo` statement
  unchanged; proof in ≤ 12 lines (orbit derivative, Theorem 1, Grönwall `gronwall1919`, `H_3 ≠ H_2`).
  `rem:F4` reduced to two sentences (Osgood `osgood1898` generalization; pointer to §8 for the
  correction story) — delete "not the form we first wrote".
- `prop:wobble-counterexample` is the section's highlight: keep in full; add one sentence framing
  it as the Abel-type non-uniqueness of `kcg1990`.
- Rename the flow time to `\tau`. Replace `verify_construction_A.py` mention (if any here) by
  "computed in 80-digit arithmetic".

### selection.tex (Agent 2) — target 3.5 pp (from 5)
- Move `tab:selection` to the **start** of the section with two sentences of guidance.
- Attribute Lemma `lem:sel-periodic` as standard (cite `kuczma1968` or `kcg1990` for the
  periodic-convex fact; say "well known") and state explicitly that `thm:bohr-mollerup` (1) is the
  constant-inhomogeneity case of Krull (`krull1948`, `marichal2022`); the contributions are part (2)
  and `prop:sharpness`(4). Cite `bernsteindoetsch1915` for the Jensen repair, `boas1954` for
  Carlson.
- Keep `thm:bohr-mollerup`, `prop:sharpness`, `thm:kneser` (statement; proof compressed),
  `thm:doubling` (short), `prop:locus-analytic` (statement + 6-line proof), `rem:rank3` (≤ 10 lines,
  Hooshmand kept). Drop the implication-diagram prose (the table carries it).

### bifurcation.tex → Appendix A (Agent 3)
- Rewrite as `\section{Fixed points and bifurcation curves}\label{sec:bifurcation}` placed after
  `\appendix` (main.tex already does this). ≤ 1.5 pp: `prop:fixedpoint`, `thm:aplus`,
  `prop:multiplier`, `thm:aminus` with their short proofs; endpoints; Figure 2. Delete
  `prop:period-doubling`'s numerical evidence (keep one sentence: "numerically a stable 2-cycle
  appears just below `a_-(q)`; at `q = 1` this is the classical result of `corless2024`") and the
  Schröder coefficients. Delete the two forbidden sentences. Add the one-line note on `\lambda`.

### comparison.tex (Agent 3) — target 1.5 pp (from 3.5)
- Keep `tab:comparison` (moved to the top), `lem:endpoint-obstruction`, one paragraph on
  Tsallis–Borges/Naudts (the normalization point, the displayed placement), one on Urban/Nixon
  (exact endpoints), one on Crespo–Montáns (Condition 11, point vs locus). Absorb the "what is not
  new" list from the intro as a compact itemized list (the honesty content must survive).
  Tsallis index → `\varsigma`.

### formal.tex (Agent 3) — target 1 pp
- Trim `tab:lean` to theorem-level rows (≈ 8 rows); keep the scope-note column; keep the
  "formalization changed two things" paragraph (the single place for it).

### open.tex (Agent 3) — target 1 pp
- Keep `openp:onestrip` (sharp: state in disc coordinates, two-sentence obstruction, pointer to
  Appendix B — and keep a `\label{openp:readingC}` alive here since the intro references it) and
  `openp:rank3` (sharp). Fold `openp:wobble` and `openp:flow` into two short paragraphs (labels
  kept).

### refs.bib (Agent 3)
Add and verify (Crossref/zbMATH): `kuczma1978` (M. Kuczma, Functional equations on restricted
domains, Aequationes Math. 18 (1978) 1–34), `dhombresger1978` (J. Dhombres, R. Ger, Conditional
Cauchy equations, Glas. Mat. 13(33) (1978) 39–62), `kuczma1968` (M. Kuczma, Functional Equations in
a Single Variable, PWN 1968), `kcg1990` (M. Kuczma, B. Choczewski, R. Ger, Iterative Functional
Equations, Cambridge UP 1990), `boas1954` (R. P. Boas, Entire Functions, Academic Press 1954),
`bernsteindoetsch1915` (F. Bernstein, G. Doetsch, Zur Theorie der konvexen Funktionen, Math. Ann.
76 (1915) 514–526), `gronwall1919` (T. H. Grönwall, Ann. of Math. 20 (1919) 292–296),
`osgood1898` (W. F. Osgood, Monatsh. Math. Phys. 9 (1898) 331–345), `seeley1964` (R. T. Seeley,
Extension of C^∞ functions defined in a half space, Proc. AMS 15 (1964) 625–626). Mark anything
unconfirmable `note = {to verify}`.

## Rules
Same as NOTATION.md: no new mathematics, no hypothesis changes, registry labels, ASCII, test-compile
your files. Each agent applies the JOURNAL_REFEREE.md §6 page comments falling in its pages.
