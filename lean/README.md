# Hyperops — Lean 4 formalizations

Machine-checked versions of the cleanest results from `../theorems/`. A theorem that
lives here has been verified by the Lean kernel: there is no "referee round" for these.

## Setup (done 2026-08-25)

- Toolchain manager: `elan` in `~/.elan/bin` — **prepend to PATH** before any command:
  `export PATH="$HOME/.elan/bin:$PATH"`
- Toolchain: see `lean-toolchain` (pinned by the Mathlib template).
- Dependency: Mathlib (`lakefile.toml`), prebuilt cache fetched with `lake exe cache get`
  (~9k files in `.lake/`, git-ignored).

## Workflow

```bash
export PATH="$HOME/.elan/bin:$PATH"
cd lean
lake env lean Hyperops/Wobble.lean   # check a single file (safe to run concurrently)
lake build                           # build everything (lead runs this; ~seconds after cache)
```

- Never edit `lakefile.toml`, `lake-manifest.json`, or `lean-toolchain` casually — they pin
  Mathlib to the toolchain. Re-fetch the cache after any Mathlib bump.
- Find Mathlib lemma names by grepping `.lake/packages/mathlib/Mathlib/`.
- `sorry` is not allowed in files listed as certified in `STATUS.md`.

## Layout

| File | Content | Informal source |
|---|---|---|
| `Hyperops/Wobble.lean` | doubling law ⟹ no wobble; periodic + convex on length > 1 ⟹ constant; Bohr–Mollerup-type selection | `theorems/wobble_selection.md` §1, §4 |
| `Hyperops/NoGo.lean` | stationarity at multiplication (pure substitution argument), tangent-kernel lemmas, gauge invariance | `theorems/no_go.md` §2–§3 |
| `Hyperops/Degeneracy.lean` | endpoint-degeneracy lemma for Φ_q = (1−q)x + q ln x on both strips | checkpoint §22.1 |
| `Hyperops/LambertW.lean` | Lambert `W` principal branch on `[0,∞)` (built from scratch — not in Mathlib) | checkpoint §17 |
| `Hyperops/ConstructionA.lean` | Lambert-`W` closed forms: `Φ_q⁻¹`, `A_q`, `M_q`, `e_q`, `a₊(q)` | checkpoint §17–§21, §29, §37 |
| `Hyperops/DeformedFactorial.lean` | deformed factorial `𝔉_q`: closed form, recurrence, fold, `𝔉_q(1)=1`, `𝔉_q(3)=6`, sandwich, rank-invariant set `{1,3}`, Prop. G convex impostor, abstract Krull-uniqueness argument | `theorems/deformed_factorial.md` §0–§5 |
| `STATUS.md` | informal theorem → Lean declaration → status | — |

Statement fidelity matters more than proof elegance: any hypothesis added for the
formalization must be recorded in `STATUS.md` with a justification.
