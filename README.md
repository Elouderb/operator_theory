# Continuous hyperoperation / recursive arithmetic

Research project on treating hyperoperation rank as a continuous variable, centred on
**Construction A**: Φ_q(x) = (1−q)x + q ln x, A_q = Φ_q⁻¹(Φ_q(a)+Φ_q(b)), M_q = Φ_q⁻¹(bΦ_q(a)).

The repository contains three manuscripts, their theorem write-ups, numerical verification
suites, and a Lean 4 + Mathlib formalization of the core results. The formalization has no
`sorry` and no `axiom` declarations.

## Papers

| | Title | Source |
|---|---|---|
| Paper 1 | *A Lambert-W deformation of adjacent hyperoperations: characterization by degeneracy preservation and a no-go theorem for rank flows* | `paper/` |
| Paper 2 | *A deformed factorial between the triangular numbers and the Gamma function: a second-order Bohr–Mollerup theorem* | `paper2/` |
| Paper 3 | *Rank as a variable: the degeneracy locus of a deformed arithmetic as base locus, stationary set, smoothness locus and monodromy locus* | `paper3/` |

Each paper directory has `main.tex`, `sections/`, `figures/`, `refs.bib`, a `NOTATION.md`
editing contract, and referee reports in `reviews/`. `RESULTS.md` maps every numbered
result to its theorem file, its Lean declaration (if any), and the paper it appears in.

## Quick start

```bash
# Lean (needs elan; the toolchain is pinned in lean/lean-toolchain)
cd lean && lake exe cache get && lake build

# Numerical checks (Python 3)
python3 -m venv .venv && .venv/bin/pip install mpmath sympy numpy scipy matplotlib
.venv/bin/python tests/run_all.py --fast
```

## Source of truth

- **Definitions and notation** → `theorems/DEFINITIONS.md`. Every symbol used across the
  theorem files (Φ_q, α, κ, e_q, A_q, M_q, the two loci, the third strip, 𝔉_q and 𝔉^{[k]},
  the super-root path, the no-go kernels, the wobble conventions), the notation
  translation table between the theorem files and the two papers, and the
  provenance-label legend.
- **Provenance and status of every result** → `RESULTS.md`. One table per theme: statement,
  file and label, status label, Lean declaration if any, which paper it appears in.
- **Open problems** → `OPEN.md`. The deduplicated open-problem list across all files, each
  with its source file(s) and what would close it, plus a "known dead ends" section.
- The **checkpoint** (`continuous_hyperoperation_framework_checkpoint.md`) is the
  *historical living note*. It is still the narrative record of how the framework was
  built, but its provenance table is **frozen as of the 2026-08-25 revision** and may lag
  the theorem files. Where the checkpoint and a theorem file disagree, the theorem file
  wins; where the checkpoint and `RESULTS.md` disagree about a label, `RESULTS.md` wins.

## Layout

| Path | What |
|---|---|
| `README.md` | This file. |
| `RESULTS.md` | Index of every numbered result: statement · file & label · status label · Lean declaration · paper. |
| `OPEN.md` | Consolidated open problems by theme, with "what would close it", plus known dead ends. |
| `theorems/DEFINITIONS.md` | Canonical definitions, the L₂ convention, the notation translation table, the provenance-label legend. |
| `continuous_hyperoperation_framework_checkpoint.md` | The research checkpoint (Aug 2026). Historical living note; provenance table frozen 2026-08-25. |
| `review_2026-08-25.md` | Independent review of the checkpoint: verification results, critiques, next steps. |
| `verify_construction_A.py` | Numerical verification of every boxed formula in Construction A (mpmath, 30 digits). |
| `theorems/` | 21 theorem/proof write-ups (table below) plus 12 `*_REFEREE.md` adversarial reports. |
| `research/` | Feasibility memos and prior-art reports that gate new theorem work: `feasibility_complex_rank.md`, `feasibility_factorial.md`, `feasibility_third_strip.md`, `feasibility_parabolic.md` (beyond $a_+(q)$: GO on $r(q,a)<1$), `prior_art_round2.md`, `figures/`. |
| `literature/` | `citation_verification.md` (sources verified at publisher/arXiv level, with a patch list) and `deformed_arithmetic_prior_art.md`. |
| `lean/` | Lean 4 + Mathlib formalization, package `Hyperops` (file list below). Status and per-file scope notes: `lean/STATUS.md`. Toolchain/PATH: `lean/README.md`. |
| `tests/` | 18 `test_*.py` files (17 standalone numerical suites + `test_reading_c_numerics2.py`, a helper module driven by `test_reading_c_numerics.py`) and the runner `tests/run_all.py`. `scratch_referee_*.py` are referee scratch checks, not part of the suite. |
| `paper/` | Paper 1 (Construction A: two-strip characterization + no-go). amsart/pdfLaTeX; `main.tex`, `sections/`, `figures/`, `refs.bib`, `NOTATION.md` (editing contract), `make_arxiv.sh`, referee reports in `reviews/`. |
| `paper2/` | Paper 2 (the deformed factorial 𝔉_q: order-2 Bohr–Mollerup note). Same infrastructure; `NOTATION.md` is the editing contract. |
| `paper3/` | Paper 3 (rank as a variable: the degeneracy locus four ways). Same infrastructure. |
| `GROUPS_ELLIPTIC_FINDINGS.md` | Exploratory follow-up: Construction A in group terms, an elliptic analogue of the pencil, Lambert W as an elliptic limit; Lean in `lean/Hyperops/Groups/`. |
| `scratch/` | Exploratory scripts and scan output from the characterization / entire-solution work. Some theorem files and referee reports cite them; they are not part of the test suite. |
| `archive/` | Dated pre-revision snapshots (e.g. `checkpoint_2026-08-25_pre-revision.md`). Never edited; read-only history. |
| `.venv/` | Local Python environment for the tests (not tracked; create it as in Quick start). |

### `theorems/` — one line per file

Each file opens with a pointer line to `theorems/DEFINITIONS.md` stating which L₂
convention it uses. Files marked † have an adversarial referee report beside them
(`<name>_REFEREE.md`, 12 in total).

| File | What it proves |
|---|---|
| `characterization.md` | One strip does not suffice under C^∞ or half-plane analyticity; **two strips characterize Construction A** (Theorem 4). |
| `no_go.md` | Stationary multiplication and the **no-go theorem for rank flows** (tangent kernels L_u, R_v; Theorem 1, Theorem 2). |
| `wobble_selection.md` | Which axioms kill the 1-periodic wobble in the second-strip continuation (Lemma 1.1, Theorem A, Theorem D.3). |
| `rank_velocity.md` † | Closed forms for the rank velocity on the two strips; the degeneracy loci are exactly the stationary sets of the rank flow. |
| `stationary_rigidity.md` † | Whether "stationary set = L₁ for every t" alone forces the linear pencil (rigidity, and its failure modes). |
| `deformed_factorial.md` | The deformed factorial 𝔉_q: a **higher-order Bohr–Mollerup theorem**, and why order one fails. |
| `deformed_hierarchy.md` † | The hierarchy 𝔉^{[k]}_q: at level k, order k fails and order k+1 selects. |
| `inverse_structure.md` † | Inverse structure and negative rank in Construction A; the transcendence ladder ℰ(W). |
| `self_root.md` † | Self-roots a[r]a = n across the strips; the multiplicative-strip special function; 2 is the unique universal self-root of 4. |
| `super_root_path.md` † | The super-root path sroot_h for real height h ∈ (0,∞], its endpoints, and non-monotone transcendence. |
| `third_superroot_transcendence.md` † | Transcendence of the third super-root: W₂ against ℰ, the Liouvillian class, ℰ(W). |
| `third_strip.md` | The attracting-regime third strip: Koenigs selection and the endpoints in q (regimes A/B/C, the exact h-domain). |
| `third_strip_order.md` † | The third strip in its natural coordinates: **no finite selecting order**. |
| `base_monotonicity.md` † | Base-monotonicity of the Koenigs third strip: the translation-family reduction of open point (O1). |
| `complex_rank.md` † | Complex rank on the first two strips: branch points, the principal domain D(a,b), the monodromy dichotomy, corner-free points. |
| `characterization_entire.md` † | Entire solutions of the one-strip degeneracy equation (Theorem C and companions to `characterization.md` §7). |
| `characterization_entire_round2.md` † | Entire solutions, round 2: the sharpened classification after referee round 1. |
| `reading_c_part1.md` | Reading C, part 1: the difference cocycle and what the analyticity hypothesis actually buys. |
| `reading_c.md` | Reading C, core theory: the parabolic point, the even/odd reduction, and what analyticity at z = −1 forces. |
| `reading_c_round2.md` | Reading C, round 2: the repelling side, the Stokes obstruction, and what the ray hypothesis buys. |
| `reading_c_numerics.md` | Reading C — the numerical evidence behind the above (scripts `tests/test_reading_c_numerics*.py`). |
| `pencil.md` † | The pencil theorem: for any pencil of generators the stationary set equals the endpoint agreement set at every $t$; a pencil can never wobble; inversion covariance. |
| `window_sharpness.md` † | Sharpness of the selection windows in the hierarchy: Bernoulli-monospline extremals, cosine profile = $4/\pi^2$ of the true supremum. |
| `tetration_derivatives.md` † | Height/base derivatives of the third strip, and the **fourth strip** (deformed pentation) $T^{(4)}_q$ as the Koenigs iterate of the height map. |
| `tower_integrals.md` † | $\int x\uparrow\uparrow n\,dx$ is non-elementary for every $n\ge2$; convergent series for $\int_0^1 x^{x^x}dx$; the deformed sophomore's dream. |
| `W2_in_EW.md` † | **$W_2\notin\mathcal E(W)$, unconditionally** (Thm. 3.3): the third super-root lies in no $W$-elementary tower; $\ell(3)\ge2$; the Rosenlicht fold-in route refuted. |
| `higher_strip_locus.md` † | The locus story one rank up: third-strip sign law $\operatorname{sign}(T_q-a^h)$ for all heights, $\mathcal L_3\cap$window trivial, stationary set $=\mathcal L_3$ at integer heights, $\mathcal L_4$ located; new classical corollary $a\uparrow\uparrow h$ vs $a^h$. |
| `pentation_concavity.md` † | Pentation is **not** concave in the height: $T^{(4)}$ is a sigmoid $\mathbb R\to(p_0,p_1)$ with one inflection; the Koenigs function of a concave map is concave. |
| `base_monotonicity_region.md` | Base-monotonicity of the third strip as a **region**: Taylor-model certificate $D\ge0.7$ on $q\in[0.3,0.96]$, $L\in[1.02,1.85]$ (η² scaling achieved); **not yet refereed**. |

### `lean/` — files

Package `Hyperops`, Mathlib `v4.34.0-rc2`; root module `lean/Hyperops.lean`.
Counts, informal sources and axiom status per file: **`lean/STATUS.md`** (summary table at
the top, authoritative per-file sections below it).

| File | Formalizes |
|---|---|
| `Hyperops/Basic.lean` | Package stub. |
| `Hyperops/Degeneracy.lean` | Endpoint degeneracy (checkpoint §22.1), the 2[r]2 = 4 invariant. |
| `Hyperops/NoGo.lean` | `theorems/no_go.md` §2–§3: the tangent kernels and Theorem 1. |
| `Hyperops/RankFlow.lean` | `theorems/no_go.md` §5: the rank-flow no-go (Theorem 2). |
| `Hyperops/Wobble.lean` | `theorems/wobble_selection.md` §1, §4. |
| `Hyperops/Char/Interfaces.lean` | Shared interfaces for the Theorem 4 chain. |
| `Hyperops/Char/Strip2.lean` | `theorems/characterization.md` §5 (Theorem 3 mechanism). |
| `Hyperops/Char/Transport.lean` | The transport step of the Theorem 4 chain. |
| `Hyperops/Char/Residual.lean` | Lemma R (`residual_ne_zero`), the last open link of Theorem 4. |
| `Hyperops/Char/Main.lean` | `Hyperops.Char.theorem4`, unconditional. |
| `Hyperops/LambertW.lean` | The Lambert W principal branch on [0,∞). |
| `Hyperops/ConstructionA.lean` | Construction A closed forms (checkpoint §17–§21, §29, §37). |
| `Hyperops/DeformedFactorial.lean` | `theorems/deformed_factorial.md` §0–§5. |
| `Hyperops/Inverse.lean` | `theorems/inverse_structure.md` core. |
| `Hyperops/Groups/*.lean` | Seven files for `GROUPS_ELLIPTIC_FINDINGS.md`: transport of structure, the quandle path, Hom(G_m, G_a), the dequantized ⊞ monoid and its semimodule, the elliptic Vieta identities, strip-2 rigidity lemmas. |

## Running checks

Every numerical suite in `tests/` is run by one script:

```bash
.venv/bin/python tests/run_all.py            # all suites, sequentially
.venv/bin/python tests/run_all.py --fast     # skip the suites over 3 minutes
.venv/bin/python tests/run_all.py --only wobble --only no_go
```

It executes each `tests/test_*.py` as a subprocess with `.venv/bin/python` from the
repository root, prints one aligned line per suite (name · PASS/FAIL · wall seconds · the
suite's own final summary line), then a totals line. **Exit code 1** if any suite fails or
times out (per-suite ceiling: 30 minutes). A suite passes iff it exits 0; the suites
themselves print `n/m test groups passed.` and return 1 when a group fails.
`test_reading_c_numerics2.py` is listed as `MODULE`, not run: it is a helper imported by
`test_reading_c_numerics.py` and is exercised there.

A full run is roughly 36 minutes of wall clock — a handful of the mpmath suites dominate
it; `--fast` skips exactly those (the `SLOW` set at the top of `tests/run_all.py`, which
records the measured times) and finishes in about 8 minutes.

Single suite, or the standalone formula check:

```bash
.venv/bin/python tests/test_no_go.py
.venv/bin/python verify_construction_A.py
```

Recreate the environment if needed:

```bash
python3 -m venv .venv && .venv/bin/pip install mpmath sympy numpy scipy matplotlib
```

The Lean side is built separately (`PATH=~/.elan/bin`, then `lake build` in `lean/`, or
`lake env lean Hyperops/<File>.lean` for one file); see `lean/README.md`.

## Conventions

- Rank: H₁ = +, H₂ = ×, H₃ = ^, H₄ = tetration. Strips: A_q ↔ rank 1+q, M_q ↔ rank 2+q,
  T_q ↔ rank 3+q.
- Provenance labels ([PROVED], [NUMERICAL], [CITED], [CITED-unverified], [OPEN],
  [PROVED (computer-assisted)], and the older [KNOWN] / [REDISCOVERED] /
  [POTENTIALLY NOVEL] of checkpoint §1) — the legend now lives in
  `theorems/DEFINITIONS.md`; keep using them, and record the label in `RESULTS.md`.
- **The L₂ convention.** Two different second-strip loci are in use: `L₂^full` = {(a,b) :
  a^b = ab, a,b > 0} (both branches) and `L₂⁺` = the b > 1 half used by
  `characterization.md`'s parametrization; each theorem file states which one it means in
  its pointer line, and `theorems/DEFINITIONS.md` defines both.
- Do not edit the checkpoint casually — propose edits in `theorems/` or `literature/`
  first, then integrate; the checkpoint's provenance table is frozen (see *Source of
  truth* above).

## License

This project, including the manuscripts, the Lean formalization and the Python code, is licensed under the GNU General Public License v3.0. See [LICENSE](LICENSE).
