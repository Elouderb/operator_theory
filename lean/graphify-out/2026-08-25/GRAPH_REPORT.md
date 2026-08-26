# Graph Report - lean  (2026-08-25)

## Corpus Check
- 4 files · ~3,987 words
- Verdict: corpus is large enough that graph structure adds value.

## Summary
- 26 nodes · 23 edges · 6 communities
- Extraction: 100% EXTRACTED · 0% INFERRED · 0% AMBIGUOUS
- Token cost: 0 input · 0 output

## Community Hubs (Navigation)
- Hyperops — Lean 4 formalizations
- Part A working notes — derivative-free proof of Lemma 1.1
- Part B
- Part A — wobble selection (`Hyperops/Wobble.lean`)
- Lean formalization status
- Theorem 4 — part 1

## God Nodes (most connected - your core abstractions)
1. `Part A working notes — derivative-free proof of Lemma 1.1` - 6 edges
2. `Lean formalization status` - 5 edges
3. `Hyperops — Lean 4 formalizations` - 4 edges
4. `Part B` - 3 edges
5. `Part A — wobble selection (`Hyperops/Wobble.lean`)` - 3 edges
6. `Theorem 4 — part 1` - 3 edges
7. `Theorem 4 — part 2 (Lemma R) — `Hyperops/Char/Residual.lean`` - 3 edges
8. `Setup (done 2026-08-25)` - 1 edges
9. `Workflow` - 1 edges
10. `Layout` - 1 edges

## Surprising Connections (you probably didn't know these)
- None detected - all connections are within the same source files.

## Communities (6 total, 0 thin omitted)

### Community 0 - "Hyperops — Lean 4 formalizations"
Cohesion: 0.40
Nodes (4): Hyperops — Lean 4 formalizations, Layout, Setup (done 2026-08-25), Workflow

### Community 1 - "Part A working notes — derivative-free proof of Lemma 1.1"
Cohesion: 0.29
Nodes (6): Part A working notes — derivative-free proof of Lemma 1.1, Step 0. Two elementary facts about a convex `f` on a convex set `s ⊆ ℝ`, Step 1. Choice of points, Step 2. `p (x + δ) = p x`, Step 3. Conclusion, Theorem A (T3)

### Community 2 - "Part B"
Cohesion: 0.67
Nodes (3): Endpoint degeneracy (checkpoint §22.1) — `Hyperops/Degeneracy.lean`, No-go Theorem 1 and the tangent kernels (`theorems/no_go.md` §2–§3) — `Hyperops/NoGo.lean`, Part B

### Community 3 - "Part A — wobble selection (`Hyperops/Wobble.lean`)"
Cohesion: 0.67
Nodes (3): Hypotheses added for the formalization, Part A — wobble selection (`Hyperops/Wobble.lean`), Proof notes

### Community 4 - "Lean formalization status"
Cohesion: 0.40
Nodes (4): Hypotheses added for the formalization (part 2), Lean formalization status, Proof notes (part 2), Theorem 4 — part 2 (Lemma R) — `Hyperops/Char/Residual.lean`

### Community 5 - "Theorem 4 — part 1"
Cohesion: 0.67
Nodes (3): Hypotheses added for the formalization (part 1), Proof notes (part 1), Theorem 4 — part 1

## Knowledge Gaps
- **16 isolated node(s):** `Setup (done 2026-08-25)`, `Workflow`, `Layout`, `Endpoint degeneracy (checkpoint §22.1) — `Hyperops/Degeneracy.lean``, `No-go Theorem 1 and the tangent kernels (`theorems/no_go.md` §2–§3) — `Hyperops/NoGo.lean`` (+11 more)
  These have ≤1 connection - possible missing edges or undocumented components.

## Suggested Questions
_Questions this graph is uniquely positioned to answer:_

- **Why does `Lean formalization status` connect `Lean formalization status` to `Part B`, `Part A — wobble selection (`Hyperops/Wobble.lean`)`, `Theorem 4 — part 1`?**
  _High betweenness centrality (0.220) - this node is a cross-community bridge._
- **Why does `Part B` connect `Part B` to `Lean formalization status`?**
  _High betweenness centrality (0.077) - this node is a cross-community bridge._
- **Why does `Part A — wobble selection (`Hyperops/Wobble.lean`)` connect `Part A — wobble selection (`Hyperops/Wobble.lean`)` to `Lean formalization status`?**
  _High betweenness centrality (0.077) - this node is a cross-community bridge._
- **What connects `Setup (done 2026-08-25)`, `Workflow`, `Layout` to the rest of the system?**
  _16 weakly-connected nodes found - possible documentation gaps or missing edges._