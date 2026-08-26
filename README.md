# Continuous hyperoperation / recursive arithmetic

Research project on treating hyperoperation rank as a continuous variable, centred on
**Construction A**: Φ_q(x) = (1−q)x + q ln x, A_q = Φ_q⁻¹(Φ_q(a)+Φ_q(b)), M_q = Φ_q⁻¹(bΦ_q(a)).

## Layout

| Path | What |
|---|---|
| `continuous_hyperoperation_framework_checkpoint.md` | The research checkpoint (Aug 2026). Living note; the source of truth for definitions and provenance labels. |
| `review_2026-08-25.md` | Independent review of the checkpoint: verification results, critiques, next steps. |
| `verify_construction_A.py` | Numerical verification of every boxed formula in Construction A (mpmath, 30 digits). |
| `theorems/` | Formal theorem/proof write-ups (one file per result), each independently refereed. |
| `research/` | Feasibility memos and prior-art reports for follow-up papers (go/no-go decisions). |
| `literature/` | Prior-art comparisons and verified source entries. |
| `tests/` | Symbolic/numeric test scripts supporting the theorems (`scratch_referee_*.py` are referee scratch checks, not part of the suite). |
| `lean/` | Lean 4 + Mathlib formalizations of the core theorems (machine-checked). See `lean/README.md` for PATH/workflow. |
| `paper/` | Paper 1 (Construction A: two-strip characterization + no-go; amsart/pdfLaTeX; `main.pdf`, `arxiv-bundle.tar.gz`, referee reports in `reviews/`). |
| `paper2/` | Paper 2 (deformed factorial 𝔉_q: order-2 Bohr–Mollerup note; same infrastructure; `NOTATION.md` is the editing contract). |
| `scratch/` | Exploratory scripts from the characterization work; disposable. |
| `archive/` | Dated pre-revision snapshots of the checkpoint. Never edited; read-only history. |
| `.agent-os/` | Project-local task cards (work state). |
| `.venv/` | Python environment for all tests — **use this, not the system Python**. |

## Running checks

```bash
.venv/bin/python verify_construction_A.py
.venv/bin/python tests/<script>.py
```

Recreate the environment if needed:

```bash
python3 -m venv .venv && .venv/bin/pip install mpmath sympy numpy scipy matplotlib
```

## Conventions

- Rank: H₁ = +, H₂ = ×, H₃ = ^, H₄ = tetration. Strips: A_q ↔ rank 1+q, M_q ↔ rank 2+q, T_q ↔ rank 3+q.
- Provenance labels ([KNOWN], [REDISCOVERED], [POTENTIALLY NOVEL], [OPEN], …) are defined in checkpoint §1; keep using them.
- Do not edit the checkpoint casually — propose edits in `theorems/` or `literature/` first, then integrate.
