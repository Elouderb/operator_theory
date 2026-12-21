# Adic Positional Operator Algebra in $\mathcal{M}_5$: Multibase Carry Calculus, Linearized Cuntz $\mathcal{O}_n$–Weyl Renormalization, Eisenstein Fractal Tiles, $2$-Adic Collatz $\mathcal{O}_2$ Transfer Dynamics, and Composite-Base Projective Wheels $\mathbb{P}^1(R_n)$

> *Direct foundations:* [`adic_positional_operator_handoff.md`](file:///D:/Math/operator_theory/adic_positional_operator_handoff.md) (Ethan Louderback's research specification §1–§11: two completions of positional arithmetic, arbitrary integer bases $R_n$, positional operators and cross-base carry identities, carry 2-cocycles and mixed radices, real–adic product formula, Eisenstein radix completions $A_\beta$, and Weyl/Collatz operator integration), [`infinity_eisenstein_padic_fusion_5d.md`](file:///D:/Math/operator_theory/theorems/infinity_eisenstein_padic_fusion_5d.md) ($\infty = -\infty$ projective circular addition $\oplus_\lambda$, $p \bmod 12$ classification, finite quotient towers, and finite Eisenstein–Weyl prime-splitting representation theory), and [`collatz_higher_order_and_spencer_5d.md`](file:///D:/Math/operator_theory/theorems/collatz_higher_order_and_spencer_5d.md) (exact full-spectrum Collatz Walsh–Hadamard analysis, unconditional $\lim_{m\to\infty}\mathrm{Inf}_m(b_{m+r}) = \frac{1}{2}$ for all $r \ge 2$, and lifted unconditional floor $I(b_k) \ge 6.5309$).  
> *Verification script:* [`verify_adic_positional_operator_algebra_5d.py`](file:///D:/Math/operator_theory/scratch/verify_adic_positional_operator_algebra_5d.py) (**69 / 69 checks PASSED, 0 FAILED in $2.53\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exhaustive multibase identities over $m, n \in \{2, \dots, 16\}$ and $x \in [-1000, 1000]$ plus random $\pm 10^{30}$ integers (`33,015` single-base pairs and `454,725` cross-base triples), precision-tracked CRT mod $N = \operatorname{lcm}(1..16) = 720{,}720$ and strict $n^k \to n^{k-1}$ modulus loss, explicit non-Lie / Jacobi `[NULL]` counterexamples, exact $H^2(\mathbb{Z}/n\mathbb{Z}, \mathbb{Z}) \cong \mathbb{Z}/n\mathbb{Z}$ carry cocycle and minimal 2-state transducer, factorial mixed-radix bijection ($7! = 5{,}040$) and CRT orthogonal idempotents mod $n^{20}$ ($R_6, R_{10}, R_{30}$), Cuntz $\mathcal{O}_n$–Weyl intertwining & Cooley–Tukey factorization across $n \in \{2..6\}$, $k = 1 \to 2 \to 3$ (`err <= 2.02e-14`), 10 Eisenstein radix systems exhaustively classified on $|a|, |b| \le 30$ (`3,721` points each) with exact `SymPy` neighbor-automaton Perron–Frobenius boundary minimal polynomials, Bernstein–Lagarias bijectivity mod $2^k$ ($k = 1 \dots 12$) and exact integer-matrix nilpotency of the $\mathcal{O}_2$ Collatz transfer operator $\mathcal{L}_C^{(k)}$ ($k = 1 \dots 10$), and Composite-Base Projective Wheel CRT certification across $n \in \{6, 10, 12, 15, 21, 30\}$).

**Date:** 2026-12-21  
**Scope:** Executes all five research fronts of [`adic_positional_operator_handoff.md`](file:///D:/Math/operator_theory/adic_positional_operator_handoff.md) (§1–§9) and connects their sharpest algebraic, spectral, and fractal structures directly to the 5D Master Space ($\mathcal{M}_5$) Eisenstein, Collatz, Weyl, and projective-wheel program:

1. **Part I (Front 1 — Exact Multibase Carry Calculus, Profinite $\widehat{\mathbb{Z}}$ Commutators, Non-Lie `[NULL]` Wall, Carry Cohomology $H^2$, & Precision-Tracked CRT, §1–§5 & §9):**
   - Proves and exhaustively certifies all single-base ($T_n S_n = \mathrm{Id}$, $S_n T_n = \mathrm{Id} - D_n$, $[T_n, S_n] = D_n$, $T_n I_{n,a} = \mathrm{Id}$, $I_{n, D_n(x)} T_n(x) = x$, telescoping $P_{n,k}$) and cross-base ($[T_m, S_n](x) = \lfloor n D_m(x)/m \rfloor$, $[D_m, S_n](x) = -m\lfloor n D_m(x)/m \rfloor$, and commuting digit removals $T_m T_n = T_{mn} = T_n T_m$) identities on $\mathbb{Z}$, $\widehat{\mathbb{Z}}$, and precision-tracked CRT quotients $\mathbb{Z}/M\mathbb{Z}$ ($M = 720{,}720$ and strict $n^k \to n^{k-1}$ modulus drop).
   - Proves the sharp **`[NULL]` Non-Lie / Jacobi Wall**: right-additivity fails at $[T_2, S_3 + S_3](1) = 3 \neq 2$, and while commuting-linear triples $(T_m, S_n, S_r)$ accidentally satisfy Jacobi, triples with $\ge 2$ nonlinear maps violate Jacobi explicitly ($J(T_2, S_3, T_3)(1) = +1$, $J(T_2, D_3, S_5)(1) = -2$, $J(T_3, S_5, T_5)(2) = +1$), proving why operator linearization (Cuntz $\mathcal{O}_n$) is structurally forced.
   - Proves the carry map $c_n(x, y) = \lfloor (D_n(x) + D_n(y))/n \rfloor$ generates $H^2(\mathbb{Z}/n\mathbb{Z}, \mathbb{Z}) \cong H^2(\mathbb{Z}/n\mathbb{Z}, \widehat{\mathbb{Z}}) \cong \mathbb{Z}/n\mathbb{Z}$ with **exact order $n$** ($\Phi([c_n]) = 1 \bmod n$, $n\cdot c_n = \delta h_n$), certifies the minimal 2-state carry transducer, factorial mixed-radix completion $\varprojlim \mathbb{Z}/(k+1)!\mathbb{Z} \cong \widehat{\mathbb{Z}}$, and explicit primitive orthogonal CRT idempotents mod $n^{20}$ for $R_6, R_{10}, R_{30}$.
2. **Part II (Front 2 — Linearized Cuntz $\mathcal{O}_n$–Weyl Multi-Scale Renormalization Algebra, §3 & §8):**
   - Constructs the exact finite-level Cuntz digit-branch isometries $V_a : L^2(\mathbb{Z}/n^{k-1}\mathbb{Z}, \mu_{k-1}) \to L^2(\mathbb{Z}/n^k\mathbb{Z}, \mu_k)$ alongside unitary translation $U_s$ and modulation $M_t$, proving and certifying to `< 2.1e-14` across $n \in \{2..6\}$, $k = 1 \to 2 \to 3$: (i) exact finite-level Cuntz resolution $V_a^* V_b = \delta_{ab} I$, $\sum_a V_a V_a^* = I$; (ii) **Carry-Driven Translation–Cuntz Intertwining** $U_s V_a = V_{D_n(a+s)} U_{T_n(a+s)}^{(k-1)}$ (so the carry $c_n(a, b)$ literally acts as the coarse-scale unitary translation shift $U_{c_n}^{(k-1)}$!); (iii) **Modulation–Cuntz Intertwining** $M_t V_a = \omega_{n^k}^{a t} V_a M_t^{(k-1)}$; and (iv) **Exact Cuntz–Cooley–Tukey Recursive DFT Factorization** with exact sign reconciliation of the Weyl CCR $M_t U_s = \omega_{n^k}^{s t} U_s M_t$.
3. **Part III (Front 3 — Eisenstein Radix Completions $A_\beta$, Hexagonal Carry Transducers, Canonical Number Systems, & Exact Fractal Tile Boundaries, §7):**
   - Compares all three prime-splitting types in $A = \mathbb{Z}[\omega]$ — **Ramified** $\beta = 1-\omega, -1+\omega$ ($N=3$), **Inert** $\beta = 2, -2$ ($N=4$), and **Split** $\beta = 2+3\omega, -1-3\omega, -2+\omega$ ($N=7$) — across hexagonal Voronoi vs. Smith Normal Form (SNF) digit sets (`10` complete systems).
   - Certifies $[T_\beta, S_\beta] = D_\beta$, exact cross-base commutator $[T_\beta, S_\gamma](x) = (\gamma D_\beta(x) - D_\beta(\gamma x))/\beta \in \mathbb{Z}[\omega]$ (with explicit non-real `[NULL]` no-floor witness), hexagonal carry 2-cocycles, minimal transducer state counts $|Q| \in [4, 21]$, and exhaustive finite-termination vs. periodic-attractor classification on $|a|, |b| \le 30$ (`3,721` points per system: 100% termination for CNS $(-1+\omega, \text{SNF})$, $(-2+\omega, \text{SNF})$, $(-2, \text{Vor})$, and Gosper $(2+3\omega, \text{Vor})$ vs. explicit periodic cycles for non-CNS orientations).
   - Computes exact Bandt–Wang neighbor-automaton Perron–Frobenius minimal polynomials and boundary Hausdorff dimensions: exact **Gosper island** $\dim_H = \frac{2\log 3}{\log 7} = 1.129150068\dots$ (`rho = 3`, empirical box-counting slope `1.1405`), exact **Sierpinski-dimension inert Voronoi reptile** $\dim_H = \frac{\log 3}{\log 2} = 1.58496250\dots$ (`rho = 3`), exact **parallelogram** $\dim_H = 1$ (`(2, SNF)`), exact cubic Perron eigenvalues for ramified $\pm(1-\omega)$ ($x^3 - 2x^2 - 3 = 0 \implies \dim_H = 1.657560$) and CNS split $(-2+\omega)$ ($x^3 - 4x^2 - 2x - 7 = 0 \implies \dim_H = 1.598135$), and uncovers the **index-3 sublattice tiling `[NULL]` overlap** of $(2+3\omega, \text{SNF}\{0..6\})$ ($\Lambda = \mathbb{Z} + 3\omega\mathbb{Z}$, true sublattice boundary $x^3 - 6x - 7 = 0 \implies \dim_H = 1.094509$).
4. **Part IV (Front 4 — $2$-Adic Collatz $\mathcal{O}_2$ Transfer Operator & Base-$2$/Base-$3$ Carry Switch, §8):**
   - Proves the exact algebraic decomposition $C(x) = T_2(x) + D_2(x)(S_3(T_2(x)) - T_2(x) + 2)$ with $[T_2, S_3](x) = D_2(x)$, certifies Bernstein–Lagarias bijectivity and shift-conjugacy $\Phi_k : \mathbb{Z}/2^k\mathbb{Z} \xrightarrow{\sim} \mathbb{Z}/2^k\mathbb{Z}$ for $k = 1 \dots 12$ (`0` collisions up to `4,096/4,096`), derives the exact $\mathcal{O}_2$ Perron–Frobenius factorization $\mathcal{L}_C = \frac{1}{\sqrt{2}}(V_0^* + U_1 V_1^* \mathcal{S}_3^*) = \frac{1}{\sqrt{2}}(V_0^* + V_0^* U_1 \mathcal{S}_3^*)$ (`err = 5.55e-17`), proves via exact integer-matrix powering $(2\mathcal{L}_C^{(k)})^k = \mathbf{1}\mathbf{1}^T$ and traces $\operatorname{tr}((2\mathcal{L}_C^{(k)})^m) = 2^m$ that $\operatorname{Spec}(\mathcal{L}_C^{(k)}) = \{1\text{ (mult. 1)},\, 0\text{ (alg. mult. }2^k - 1\text{)}\}$ with $\operatorname{rank}((\mathcal{L}_C^{(k)} - J)^r) = 2^{k-r} - 1$, and quantifies exact carry-switch contraction of additive characters ($\|\mathcal{L}_C \psi_1\|_2 = 1/\sqrt{2}$) and top Walsh modes ($\|\mathcal{L}_C \chi_{k-1}\|_2^2 = \frac{171}{256} \to \frac{2}{3}$ vs. $1$ for pure shift $T_2$), cleanly connecting to [`collatz_higher_order_and_spencer_5d.md`](file:///D:/Math/operator_theory/theorems/collatz_higher_order_and_spencer_5d.md) while tagging the positive-integer Collatz conjecture strictly `[OPEN]`.
5. **Part V (Front 5 — Composite-Base Projective Wheel $\mathbb{P}^1(R_n)$ CRT Theorem, Adeles, & Honest `[NULL]`/`[OPEN]` Atlas, §2, §6, §7):**
   - Proves the exact **Composite-Base Projective Wheel CRT Theorem**: $(\mathbb{P}^1(R_n), \oplus_\lambda) \cong \prod_{p \mid n} (\mathbb{P}^1(\mathbb{Q}_p), \oplus_\lambda)$ is globally pole-free **iff $-\lambda \notin (\mathbb{Q}_p^\times)^2$ for every $p \mid n$** (certified across $n \in \{6, 10, 12, 15, 21, 30\}$ mod $p^{20}$, with exact unit restoration $\lambda = 1, 3, 1, 7, 1, 13$ and exhaustive finite-ring group tables $\mathbb{P}^1(\mathbb{Z}/n\mathbb{Z}) \cong \prod_{p\mid n} C_{p+1}$ of orders `12, 18, 24, 32, 72`), certifies the adelic product formula $|q|_\infty \prod_p |q|_p = 1$, and documents all six sharp `[NULL]` walls and `[OPEN]` boundaries.

---

## 0. Epistemic Provenance Legend & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, cohomological, operator-theoretic, or number-theoretic proof relying on zero unproven conjectures. |
| **`[PROVED (computer-assisted)]`** | Proof backed by exhaustive exact integer / `Fraction` / `SymPy` / matrix-rank verification in [`verify_adic_positional_operator_algebra_5d.py`](file:///D:/Math/operator_theory/scratch/verify_adic_positional_operator_algebra_5d.py) (`69 / 69` PASS, `0` failures). |
| **`[CITED]`** | Established result from the literature (Cuntz 1977; Kátai–Kovács 1981; Bernstein–Lagarias 1996; Lagarias–Wang 1996; Bandt–Wang 2001; Gouvêa; Serre) or verified prior repository monographs. |
| **`[NUMERICAL]`** | IEEE-754 double-precision matrix identity (`< 1e-13`) or empirical grid box-counting cross-check (never substitutes for an algebraic proof). |
| **`[NULL]`** | Proved impossibility, Lie-bracket / Jacobi failure, zero-divisor non-multiplicativity, inert SNF failure, sublattice-overlap obstruction, or non-ring obstruction with explicit witness. |
| **`[OPEN]`** | Genuine open mathematical frontier (positive-integer **Collatz Conjecture**, unconditional $b_k \notin \mathrm{AC}^0$, Lean 4 formalization of the inverse-limit calculus, and empirical ML/tokenization benchmarks). |

### 0.2 Master Theorem Index

| Part & Theorem | Headline Result | Verification Check (`69/69 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Exact Multibase Carry Calculus & Profinite $\widehat{\mathbb{Z}}$ Commutators:** Exhaustive single/cross-base identities, $T_m T_n = T_{mn} = T_n T_m$, precision-tracked CRT mod $720{,}720$, and strict $n^k \to n^{k-1}$ modulus drop | Checks `1.1–1.3` (`33,015` + `454,725` tests) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. 1.2** | **Non-Lie / Jacobi `[NULL]` Wall, Carry Cohomology $H^2(\mathbb{Z}/n\mathbb{Z}, \widehat{\mathbb{Z}}) \cong \mathbb{Z}/n\mathbb{Z}$, Minimal 2-State Transducer, Factorial $\widehat{\mathbb{Z}}$, & Composite CRT Idempotents:** Exact order-$n$ carry class $[c_n] = 1$, non-Lie witnesses, & idempotents mod $n^{20}$ | Checks `1.4–1.6` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. 2.1** | **Linearized Cuntz $\mathcal{O}_n$–Weyl Multi-Scale Renormalization Algebra:** Exact $V_a^* V_b = \delta_{ab} I$, $\sum V_a V_a^* = I$, carry-driven $U_s V_a = V_{D_n(a+s)} U_{T_n(a+s)}^{(k-1)}$, modulation $M_t V_a = \omega_{n^k}^{a t} V_a M_t^{(k-1)}$, & recursive Cuntz–Cooley–Tukey DFT factorization | Checks `2.1–2.5` ($n = 2..6$, `err <= 2.02e-14`) | `[PROVED (unconditional)]` + `[NUMERICAL]` + `[CITED]` |
| **III · Thm. 3.1** | **Eisenstein Radix Completions $A_\beta$, Hexagonal Carry Transducers, CNS Termination Atlas, & Exact Neighbor-Automaton Fractal Tile Boundaries:** 10 systems across Ramified/Inert/Split, exact `SymPy` Perron minimal polynomials (Gosper $\frac{2\log 3}{\log 7}$, Inert Voronoi $\log_2 3$, Ramified $x^3-2x^2-3$, CNS Split $x^3-4x^2-2x-7$, index-3 sublattice `[NULL]` overlap) | Checks `3.0–3.3` (`3,721` pts/system, `SymPy`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` + `[NULL]` |
| **IV · Thm. 4.1** | **$2$-Adic Collatz $\mathcal{O}_2$ Transfer Operator & Base-$2$/Base-$3$ Carry Switch:** Exact $(T_2, S_3, D_2)$ formula, Bernstein–Lagarias bijectivity ($k=1..12$), $\mathcal{L}_C = \frac{1}{\sqrt{2}}(V_0^* + U_1 V_1^* \mathcal{S}_3^*)$, exact integer-matrix spectrum $\{1, 0^{2^k-1}\}$ & Jordan ranks, & carry-switch contraction of additive/Walsh modes | Checks `4.1–4.4` ($k=1..12$, `err = 5.55e-17`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[OPEN]` |
| **V · Thm. 5.1** | **Composite-Base Projective Wheel $\mathbb{P}^1(R_n)$ CRT Theorem, Adeles, & `[NULL]` Obstruction Atlas:** Pole-free iff $-\lambda \notin (\mathbb{Q}_p^\times)^2$ $\forall p \mid n$ ($n \in \{6,10,12,15,21,30\}$, unit restores $1,3,1,7,1,13$), exhaustive $\mathbb{P}^1(\mathbb{Z}/n\mathbb{Z})$ groups, adelic product formula, & non-multiplicativity / non-ring `[NULL]` witnesses | Checks `5.1–5.5` (mod $p^{20}$ + exhaustive finite groups) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |

---

## Part I — Front 1: Exact Multibase Carry Calculus, Profinite $\widehat{\mathbb{Z}}$ Commutators, Non-Lie Wall, Carry Cohomology, & Precision-Tracked CRT

### 1.1 Theorem 1.1: Exact Multibase Positional Identities & Precision-Tracked CRT

Let $\widehat{\mathbb{Z}} := \varprojlim_N \mathbb{Z}/N\mathbb{Z} \cong \prod_p \mathbb{Z}_p$ be the profinite integers, into which $\mathbb{Z}$ embeds densely via the diagonal map. For every integer base $n \ge 2$, define on $\widehat{\mathbb{Z}}$ (and by restriction on $\mathbb{Z}$):
$$S_n(x) := n x, \qquad D_n(x) := x \bmod n \in \{0, \dots, n-1\}, \qquad T_n(x) := \frac{x - D_n(x)}{n}, \qquad I_{n,a}(x) := n x + a \;\; (0 \le a < n), \tag{1.1}$$
and $P_{n,k}(x) := x \bmod n^k \in \{0, \dots, n^k - 1\}$. Since multiplication by $n$ is injective on $\widehat{\mathbb{Z}}$ (and on every $R_n = \varprojlim_k \mathbb{Z}/n^k\mathbb{Z}$, even when $R_n$ contains zero divisors for composite $n$), $T_n(x)$ is uniquely defined on all of $\widehat{\mathbb{Z}}$.

**Theorem 1.1 (Exact Multibase Carry Calculus & Precision-Tracked CRT; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.3`).**

1. **(Single-Base Identities):** *For every integer $n \ge 2$, every digit $0 \le a < n$, every $k \ge 1$, and every $x \in \widehat{\mathbb{Z}}$:*
   $$\boxed{\;T_n S_n = \mathrm{Id}, \qquad S_n T_n = \mathrm{Id} - D_n, \qquad [T_n, S_n](x) := T_n(S_n(x)) - S_n(T_n(x)) = D_n(x),\;} \tag{1.2}$$
   $$T_n I_{n, a} = \mathrm{Id}, \qquad D_n I_{n, a} = a, \qquad I_{n, D_n(x)}\bigl(T_n(x)\bigr) = x, \qquad P_{n,k}(x) = \sum_{j=0}^{k-1} n^j D_n\bigl(T_n^j(x)\bigr), \qquad x = P_{n,k}(x) + n^k T_n^k(x). \tag{1.3}$$
   *(Exhaustively certified for all $n \in \{2, \dots, 16\}$ and all $x \in [-1000, 1000]$ plus $200$ random integers in $[-10^{30}, 10^{30}]$: `33,015` pairs, `0` failures.)*

2. **(Cross-Base Carry Commutators & Exact Commutativity of Digit Removals):** *For **ALL** integer bases $m, n \ge 2$ and **ALL** $x \in \widehat{\mathbb{Z}}$:*
   $$\boxed{\;[T_m, S_n](x) \;=\; \frac{n D_m(x) - D_m(n x)}{m} \;=\; \left\lfloor \frac{n D_m(x)}{m} \right\rfloor \;\in\; \{0, \dots, n - 1\},\;} \tag{1.4}$$
   $$\boxed{\;[D_m, S_n](x) \;=\; -m\left\lfloor \frac{n D_m(x)}{m} \right\rfloor, \qquad T_m T_n \;=\; T_{mn} \;=\; T_n T_m \quad \bigl([T_m, T_n] = 0\bigr).\;} \tag{1.5}$$
   *(Exhaustively certified for all $15^2 = 225$ ordered base pairs $(m, n) \in \{2, \dots, 16\}^2$ and all $x \in [-1000, 1000]$ plus large signed integers: `454,725` triples, `0` failures.)*

3. **(Precision-Tracked Finite-Modulus Semantics):** *If $x$ is known only modulo $M$ with $m \mid M$, then $D_m(x) \in \{0, \dots, m - 1\}$ is exact, whereas $T_m$ induces a well-defined map $\mathbb{Z}/M\mathbb{Z} \to \mathbb{Z}/(M/m)\mathbb{Z}$ with **strict modulus loss $M \to M/m$** (in particular $n^k \to n^{k-1}$: shifting $x \mapsto x + n^k$ shifts $T_n(x) \mapsto T_n(x) + n^{k-1} \not\equiv T_n(x) \pmod{n^k}$). For $M = N := \operatorname{lcm}(1, \dots, 16) = 720{,}720$, every $T_m$ and cross-base commutator $[T_m, S_n]$ ($2 \le m, n \le 16$) is simultaneously well-defined modulo $N/m$ (Check `1.3`).*

*Proof.*
(1) Write $x = n q + r$ with $q = T_n(x) \in \widehat{\mathbb{Z}}$ and $r = D_n(x) \in \{0, \dots, n-1\}$. Direct substitution yields (1.2)–(1.3); telescoping follows by induction on $k$.
(2) Write $x = m q + r$ ($q = T_m(x) \in \widehat{\mathbb{Z}}$, $r = D_m(x) \in \{0, \dots, m-1\} \subset \mathbb{Z}$). Performing ordinary Euclidean division of the integer $n r$ by $m$ gives $n r = m c + r'$ with $c = \lfloor n r / m \rfloor \in \{0, \dots, n-1\}$ and $0 \le r' < m$. Substituting into $n x = m(n q + c) + r'$ in $\widehat{\mathbb{Z}}$, uniqueness of the canonical remainder mod $m$ and injectivity of multiplication by $m$ on $\widehat{\mathbb{Z}}$ give $D_m(n x) = r'$ and $T_m(n x) = n q + c = S_n(T_m(x)) + c$, proving (1.4) and $[D_m, S_n](x) = r' - n r = -m c$. For $T_m T_n = T_{mn}$, write $x = r_1 + n(r_2 + m q)$ with $0 \le r_1 < n$, $0 \le r_2 < m$; then $0 \le r_1 + n r_2 \le (n-1) + n(m-1) = m n - 1$, so $r_1 + n r_2 = D_{mn}(x)$ and $q = T_{mn}(x) = T_m(T_n(x))$. By symmetry in $(m, n)$, $T_m T_n = T_{mn} = T_n T_m$.
(3) Replacing $x$ by $x + k M$ changes $T_m(x)$ by $k(M/m)$, which vanishes mod $M/m$ but is nonzero mod $M$ for $k = 1$. $\blacksquare$

---

### 1.2 Theorem 1.2: Non-Lie / Jacobi `[NULL]` Wall, Exact Carry Cohomology $H^2$, Minimal Transducer, Mixed-Radix Completion, & CRT Idempotents

**Theorem 1.2 (Non-Lie `[NULL]` Wall, Carry Cohomology Order $n$, 2-State Transducer, & Profinite/CRT Structure; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `1.4–1.6`).**

1. **(Sharp `[NULL]` Non-Lie / Jacobi Wall for Pointwise Positional Commutators):** *Define $[A, B](x) := A(B(x)) - B(A(x))$ on $\mathrm{Map}(\mathbb{Z}, \mathbb{Z})$ and $J(A, B, C) := [[A, B], C] + [[B, C], A] + [[C, A], B]$. Then $[\cdot, \cdot]$ is **NOT** a Lie bracket:*
   - *Right-additivity failure (`[NULL]`):* $[T_2, S_3 + S_3](1) = T_2(6) - 6 T_2(1) = \mathbf{3} \neq \mathbf{2} = [T_2, S_3](1) + [T_2, S_3](1)$.
   - *Subtle positive phenomenon:* Every triple $(T_m, S_n, S_r)$ containing two commuting linear maps satisfies $J(T_m, S_n, S_r) \equiv 0$ identically, because $[[T_m, S_n], S_r](x) = T_m(n r x) - n T_m(r x) - r T_m(n x) + n r T_m(x)$ is symmetric in $(n, r)$ (verified across $m, n, r \in \{2, 3, 5\}$, $x \in [-20, 20]$).
   - *Explicit Jacobi failure with $\ge 2$ nonlinear operators (`[NULL]`):*
     $$\boxed{\;J(T_2, S_3, T_3)(1) \;=\; \mathbf{+1} \neq 0, \qquad J(T_2, D_3, S_5)(1) \;=\; \mathbf{-2} \neq 0, \qquad J(T_3, S_5, T_5)(2) \;=\; \mathbf{+1} \neq 0.\;} \tag{1.6}$$
   *Hence nonlinear positional operators form a transformation monoid with pointwise carry identities, NOT a Lie algebra — motivating the linearized Cuntz $\mathcal{O}_n$ operator representation in Part II.*

2. **(Carry 2-Cocycle & Exact Cohomology Class of Order $n$):** *For every base $n \ge 2$, the carry function $c_n(x, y) := \lfloor (D_n(x) + D_n(y))/n \rfloor \in \{0, 1\}$ satisfies $T_n(x + y) = T_n(x) + T_n(y) + c_n(x, y)$ and factors through an inhomogeneous 2-cocycle $\bar{c}_n : \mathbb{Z}/n\mathbb{Z} \times \mathbb{Z}/n\mathbb{Z} \to \mathbb{Z} \hookrightarrow \widehat{\mathbb{Z}}$:*
   $$c_n(x, y) + c_n(x + y, z) \;=\; c_n(y, z) + c_n(x, y + z). \tag{1.7}$$
   *Under the canonical isomorphism $\Phi : H^2(\mathbb{Z}/n\mathbb{Z}, M) \xrightarrow{\sim} M/nM$, $[f] \mapsto \sum_{a=0}^{n-1} f(a, 1) \bmod nM$ (for $M = \mathbb{Z}$ or $M = \widehat{\mathbb{Z}}$ with trivial $\mathbb{Z}/n\mathbb{Z}$-action):*
   $$\boxed{\;\Phi\bigl([\bar{c}_n]\bigr) \;=\; \sum_{a=0}^{n-1} \bar{c}_n(a, 1) \;=\; \mathbf{1} \pmod n \;\in\; H^2(\mathbb{Z}/n\mathbb{Z}, \mathbb{Z}) \;\cong\; H^2(\mathbb{Z}/n\mathbb{Z}, \widehat{\mathbb{Z}}) \;\cong\; \mathbb{Z}/n\mathbb{Z}.\;} \tag{1.8}$$
   *Thus $[\bar{c}_n]$ is a **non-coboundary generator of exact order $n$**, with explicit trivialization $n\cdot \bar{c}_n = \delta h_n$ for $h_n(a) = a$ ($0 \le a < n$). Moreover, addition on $R_n$ is realized by the unique **minimal 2-state carry transducer** $Q = \{0, 1\}$, $\delta(q, (a, b)) = \lfloor (a + b + q)/n \rfloor$, $\lambda(q, (a, b)) = (a + b + q) \bmod n$ (distinguished by input $(0, 0)$; verified mod $n^6$ including $1 + (-1) = 0$ across $n = 2 \dots 16$).*

3. **(Mixed-Radix Factorial Profinite Completion & Composite CRT Idempotents Mod $n^{20}$):**
   - *For the factorial radix schedule $b_k = k + 1$ ($B_k = (k+1)!$), every prime $p$ satisfies $v_p(B_k) = \sum_{j \ge 1}\lfloor (k+1)/p^j \rfloor \to \infty$, yielding $\varprojlim_k \mathbb{Z}/(k+1)!\mathbb{Z} \cong \widehat{\mathbb{Z}}$ (exact bijection certified on all $7! = 5{,}040$ integers, with $-1 = \sum_{j \ge 1} j \cdot j!$ verified through $24!$).*
   - *For composite bases $R_6 \cong \mathbb{Z}_2 \times \mathbb{Z}_3$, $R_{10} \cong \mathbb{Z}_2 \times \mathbb{Z}_5$, and $R_{30} \cong \mathbb{Z}_2 \times \mathbb{Z}_3 \times \mathbb{Z}_5$, explicit primitive orthogonal CRT idempotents $e_p \in \mathbb{Z}/n^{20}\mathbb{Z}$ satisfy $e_p^2 \equiv e_p$, $e_p e_q \equiv 0$ ($p \neq q$), and $\sum_{p \mid n} e_p \equiv 1 \pmod{n^{20}}$ (mod $n^4$: $R_6 \mapsto [81, 1216]$, $R_{10} \mapsto [625, 9376]$, $R_{30} \mapsto [50625, 460000, 299376]$, Check `1.6b`).*

*Proof.*
(1) Explicit evaluation of $J(T_2, S_3, T_3)(1)$: $[T_2, S_3](x) = D_2(x)$, so $[[T_2, S_3], T_3](1) = D_2(0) - T_3(1) = 0$; $[S_3, T_3](x) = -D_3(x)$, so $[[S_3, T_3], T_2](1) = -D_3(0) - T_2(-1) = 0 - (-1) = +1$; $[T_3, T_2] = 0$. Summing gives $+1 \neq 0$.
(2) Expanding $T_n(x + y + z)$ in both parenthesizations gives (1.7). For any 2-coboundary $(\delta g)(a, b) = g(a) + g(b) - g((a+b)\bmod n)$, $\sum_{a=0}^{n-1} (\delta g)(a, 1) = n g(1) \in nM$, so $\Phi$ is well-defined on $H^2(\mathbb{Z}/n\mathbb{Z}, M)$. Since $\bar{c}_n(a, 1) = \delta_{a, n-1}$, $\Phi([\bar{c}_n]) = 1 \bmod nM$, proving exact order $n$ in both $M = \mathbb{Z}$ and $M = \widehat{\mathbb{Z}}$ (since $\widehat{\mathbb{Z}}/n\widehat{\mathbb{Z}} \cong \mathbb{Z}/n\mathbb{Z}$). Meanwhile $(\delta h_n)(a, b) = a + b - ((a+b)\bmod n) = n\bar{c}_n(a, b)$.
(3) Immediate from cofinality of $\{(k+1)!\}$ in the divisibility poset of $\mathbb{Z}_{>0}$ and CRT on $\mathbb{Z}/n^{20}\mathbb{Z}$. $\blacksquare$

---

## Part II — Front 2: Linearized Cuntz $\mathcal{O}_n$–Weyl Multi-Scale Renormalization Algebra

The non-Lie wall of Theorem 1.2(1) shows that nonlinear positional maps must be linearized onto a Hilbert space to obtain a genuine associative operator algebra. We now fuse the Cuntz $\mathcal{O}_n$ digit-branch isometries (`[CITED]` Cuntz 1977; [`adic_positional_operator_handoff.md`](file:///D:/Math/operator_theory/adic_positional_operator_handoff.md) §3) with the finite Weyl–Heisenberg algebra on $L^2(\mathbb{Z}/n^k\mathbb{Z}, \mu_k)$ (§8), proving exact multi-scale renormalization intertwining laws.

### 2.1 Theorem 2.1: Exact Cuntz $\mathcal{O}_n$–Weyl Intertwining & Cooley–Tukey Factorization

Let $\mathcal{H}_k := L^2(\mathbb{Z}/n^k\mathbb{Z}, \mu_k)$ carry normalized counting measure $\mu_k(\{x\}) = n^{-k}$ and orthonormal basis $e_x^{(k)}(y) := n^{k/2}\delta_{x, y}$ ($0 \le x < n^k$). Define the digit-branch isometries $V_a : \mathcal{H}_{k-1} \to \mathcal{H}_k$ ($0 \le a < n$), additive translation $U_s : \mathcal{H}_k \to \mathcal{H}_k$, and frequency modulation $M_t : \mathcal{H}_k \to \mathcal{H}_k$ ($\omega_N := e^{2\pi i / N}$) by:
$$(V_a f)(x) := \sqrt{n}\,\mathbf{1}_{x \equiv a \pmod n} f(T_n(x)), \qquad (U_s f)(x) := f(x - s \bmod n^k), \qquad (M_t f)(x) := \omega_{n^k}^{t x}\, f(x). \tag{2.1}$$
In the orthonormal bases $\{e_y^{(k-1)}\}$ and $\{e_x^{(k)}\}$, these act with pure combinatorial clarity: $V_a e_y^{(k-1)} = e_{n y + a}^{(k)}$, $U_s e_x^{(k)} = e_{x + s \bmod n^k}^{(k)}$, and $M_t e_x^{(k)} = \omega_{n^k}^{t x} e_x^{(k)}$.

**Theorem 2.1 (Finite-Level Cuntz $\mathcal{O}_n$–Weyl Renormalization Algebra; `[PROVED (unconditional)]` + `[NUMERICAL]` + `[CITED]`, Checks `2.1–2.5`).**
*For every base $n \ge 2$ and every scale transition $k - 1 \to k$ ($k \ge 2$), certified to machine precision across $n \in \{2, 3, 4, 5, 6\}$ and $k \in \{2, 3\}$:*

1. **(Exact Finite-Level Cuntz $\mathcal{O}_n$ Resolution of the Identity — `err = 0.00e+00`):**
   $$\boxed{\;V_a^* V_b \;=\; \delta_{ab}\, I_{\mathcal{H}_{k-1}}, \qquad \sum_{a=0}^{n-1} V_a V_a^* \;=\; I_{\mathcal{H}_k}.\;} \tag{2.2}$$

2. **(Weyl–Heisenberg CCR & Exact Sign Consistency — `err <= 5.47e-15`):** *The unitary operators $U_s$ and $M_t$ satisfy*
   $$\boxed{\;M_t U_s \;=\; \omega_{n^k}^{s t}\, U_s M_t \quad \Longleftrightarrow \quad U_s M_t \;=\; \omega_{n^k}^{-s t}\, M_t U_s\;} \tag{2.3}$$
   *(Equivalently, setting $U_s' := U_{-s}$, $(U_s' f)(x) = f(x + s)$, recovers the handoff §8 sign $U_s' M_t = \omega_{n^k}^{s t} M_t U_s'$; the covariant sign $M_t U_s = \omega_{n^k}^{s t} U_s M_t$ is uniquely forced if BOTH the $+s$ carry law (2.4) and $+a t$ phase law (2.5) hold simultaneously!)*

3. **(Carry-Driven Translation–Cuntz Intertwining — `err = 0.00e+00`):** *For **EVERY** $s \in \mathbb{Z}$ and every digit $a \in \{0, \dots, n - 1\}$:*
   $$\boxed{\;U_s V_a \;=\; V_{D_n(a + s)}\, U_{T_n(a + s)}^{(k-1)}, \qquad\text{in particular}\qquad U_1 V_a \;=\; \begin{cases} V_{a+1} & (0 \le a < n - 1), \\ V_0\, U_1^{(k-1)} & (a = n - 1),\end{cases}\;} \tag{2.4}$$
   *and for single-digit shifts $b \in \{0, \dots, n-1\}$, $U_b V_a = V_{(a+b)\bmod n}\, U_{c_n(a, b)}^{(k-1)}$ — proving that the **carry 2-cocycle $c_n(a, b)$ acts literally as the coarse-scale unitary translation shift $U_{c_n}^{(k-1)}$**!*

4. **(Modulation–Cuntz Intertwining & Exact Cuntz–Cooley–Tukey DFT Factorization — `err <= 2.02e-14`):** *For **EVERY** $t \in \mathbb{Z}$ and $0 \le a < n$:*
   $$\boxed{\;M_t V_a \;=\; \omega_{n^k}^{a t}\, V_a\, M_t^{(k-1)},\;} \tag{2.5}$$
   *which decouples digit $a$ from scale $k - 1$ and yields the exact recursive radix-$n$ Cooley–Tukey / Pontryagin character factorization of the unitary DFT $(\mathcal{F}_k f)(t) := n^{-k/2} \sum_{x=0}^{n^k-1} \omega_{n^k}^{-t x} f(x)$:*
   $$\boxed{\;(\mathcal{F}_k f)(t) \;=\; \frac{1}{\sqrt{n}}\sum_{a=0}^{n-1} \omega_{n^k}^{-a t}\, \bigl(\mathcal{F}_{k-1} V_a^* f\bigr)\bigl(t \bmod n^{k-1}\bigr).\;} \tag{2.6}$$

*Proof.*
(1) Directly from $V_a e_y^{(k-1)} = e_{n y + a}^{(k)}$, since the $n$ residue classes $a + n\mathbb{Z}/n^k\mathbb{Z}$ partition $\mathbb{Z}/n^k\mathbb{Z}$ bijectively.
(2) $M_t U_s e_x = M_t e_{x+s} = \omega_{n^k}^{t(x+s)} e_{x+s} = \omega_{n^k}^{s t} U_s M_t e_x$.
(3) Writing $a + s = n q + r$ with $r = D_n(a+s)$ and $q = T_n(a+s)$, we have $U_s V_a e_y^{(k-1)} = U_s e_{ny+a}^{(k)} = e_{n(y+q)+r \bmod n^k}^{(k)} = V_r e_{y+q \bmod n^{k-1}}^{(k-1)} = V_r U_q^{(k-1)} e_y^{(k-1)}$. Notice also the exact renormalization-group consistency: applying $M_t U_s = \omega_{n^k}^{st} U_s M_t$ to $V_a$ reduces via (2.4)–(2.5) and $r - a + n q = s$ directly to the coarse-scale CCR $M_t^{(k-1)} U_q^{(k-1)} = \omega_{n^{k-1}}^{qt} U_q^{(k-1)} M_t^{(k-1)}$.
(4) $M_t V_a e_y^{(k-1)} = \omega_{n^k}^{t(ny+a)} e_{ny+a}^{(k)} = \omega_{n^k}^{at}\omega_{n^{k-1}}^{ty} V_a e_y^{(k-1)} = \omega_{n^k}^{at} V_a M_t^{(k-1)} e_y^{(k-1)}$. Substituting $x = ny + a$ into $\mathcal{F}_k f$ gives $\mathcal{F}_k f(t) = n^{-k/2} \sum_{a=0}^{n-1} \omega_{n^k}^{-at} \sum_{y=0}^{n^{k-1}-1} \omega_{n^{k-1}}^{-ty} f(ny+a) = n^{-1/2} \sum_{a=0}^{n-1} \omega_{n^k}^{-at} (\mathcal{F}_{k-1} V_a^* f)(t \bmod n^{k-1})$ since $(V_a^* f)(y) = n^{-1/2} f(ny+a)$. $\blacksquare$

---

## Part III — Front 3: Eisenstein Radix Completions $A_\beta$, Hexagonal Carry Transducers, Canonical Number Systems, & Exact Fractal Tile Boundaries

Let $A := \mathbb{Z}[\omega]$ ($\omega^2 + \omega + 1 = 0$, $N(a + b\omega) = a^2 - ab + b^2$). For any nonzero nonunit $\beta \in A$ and complete residue system $\mathcal{D}_\beta \subset A$ modulo $\beta A$ containing $0$ ($|\mathcal{D}_\beta| = N(\beta)$), every element of $A_\beta := \varprojlim_k A/(\beta^k)$ admits a unique expansion $\sum_{k \ge 0} d_k \beta^k$ ($d_k \in \mathcal{D}_\beta$), with positional operators $S_\beta(x) = \beta x$, $D_\beta(x) \in \mathcal{D}_\beta$ ($x \equiv D_\beta(x) \pmod{\beta}$), $T_\beta(x) = (x - D_\beta(x))/\beta$, and hexagonal carry $c_\beta(x, y) := T_\beta(D_\beta(x) + D_\beta(y)) \in A$.

### 3.1 Theorem 3.1: Complete Eisenstein Radix Atlas (Ramified, Inert, Split), Canonical Number Systems, & Exact Fractal Tile Dimensions

**Theorem 3.1 (Eisenstein Positional Calculus, Hexagonal Carry Transducers, CNS vs. Periodic Attractors, & Exact Neighbor-Automaton Tile Dimensions; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Kátai–Kovács 1981 / Lagarias–Wang 1996 / Bandt–Wang 2001 + `[NUMERICAL]` + `[NULL]`, Checks `3.0–3.3`).**

1. **(Exact Single-Base, Cross-Base, Hexagonal 2-Cocycle, & Two `[NULL]` Obstructions):** *For every Eisenstein radix system $(\beta, \mathcal{D}_\beta)$:*
   - *$T_\beta S_\beta = \mathrm{Id}$, $S_\beta T_\beta = \mathrm{Id} - D_\beta$, $[T_\beta, S_\beta] = D_\beta$, and for any second base $\gamma \in A \setminus \{0\}$:*
     $$\boxed{\;[T_\beta, S_\gamma](x) \;=\; \frac{\gamma D_\beta(x) - D_\beta(\gamma x)}{\beta} \;\in\; \mathbb{Z}[\omega], \qquad c_\beta(x, y) + c_\beta(x + y, z) \;=\; c_\beta(y, z) + c_\beta(x, y + z).\;} \tag{3.1}$$
   - *No-Real-Floor `[NULL]` Witness:* Unlike rational bases (1.4), $[T_\beta, S_\gamma](x)$ takes genuinely non-real lattice values in $\mathbb{Z}[\omega] \setminus \mathbb{Z}$ (e.g., for $\beta = 1 - \omega$ with $\mathcal{D}_{\mathrm{Vor}} = \{0, \pm 1\}$, $\gamma = 2$, $x = -6 - 5\omega$: $[T_{1-\omega}, S_2](-6-5\omega) = 2 + \omega \notin \mathbb{Z}$, Check `3.1c`).
   - *Inert SNF `[NULL]` Obstruction:* For inert $\beta = 2$ ($N(2) = 4$), $A/2A \cong (\mathbb{Z}/2\mathbb{Z})^2$ is non-cyclic, so $\{0, 1, 2, 3\}$ collapses to ONLY $2$ residue classes mod $2$ (`[NULL]`, Check `3.0`). The true SNF digit set of $2 I_2$ is the 2D parallelogram $\{0, 1, \omega, 1+\omega\}$, contrasted with the minimal-norm hexagonal Voronoi set $\{0, 1, \omega, \omega^2\}$.

2. **(Exhaustive Termination vs. Periodic-Attractor Atlas & Exact Minimal-Polynomial Fractal Tile Boundaries — Table 3.1):**
   *For each fundamental self-affine tile $\mathcal{T}_\beta := \left\{\sum_{k \ge 1} d_k \beta^{-k} : d_k \in \mathcal{D}_\beta\right\} \subset \mathbb{C}$, let $\Lambda(\beta, \mathcal{D}_\beta) := \mathbb{Z}[\beta](\mathcal{D}_\beta - \mathcal{D}_\beta) \subseteq \mathbb{Z}[\omega]$ be its tiling lattice. Because $\mathcal{D}_\beta$ is a complete residue system mod $\beta$, no nonzero $m \in \Lambda$ satisfies $\beta m + d_2 - d_1 = 0$, so the Bandt–Wang neighbor automaton (`[CITED]` 2001) on $S := \{m \in \Lambda \setminus \{0\} : \mathcal{T}_\beta \cap (\mathcal{T}_\beta + m) \neq \emptyset\}$ with transition matrix $M_S$ yields the **exact algebraic Perron–Frobenius eigenvalue $\rho = \rho(M_S)$** and exact Hausdorff boundary dimension $\dim_H(\partial \mathcal{T}_\beta) = \frac{2\log \rho}{\log N(\beta)}$:*

#### Table 3.1 — Complete Eisenstein Radix Atlas ($10$ Systems, Exhaustive on $|a|, |b| \le 30 \implies 3{,}721$ Points Each, Checks `3.1–3.3`)

| Prime Type & $(\beta, \mathcal{D}_\beta)$ | $N(\beta)$ | Min. Carry $|Q|$ | Term. ($/3721$) | Periodic Attractors ($T_\beta$ Cycles) | $|S|$ | Exact $\rho$ Min. Poly (`SymPy`) | Exact $\rho$ | Exact $\dim_H(\partial \mathcal{T}_\beta)$ |
|---|:---:|:---:|:---:|---|:---:|---|---:|---:|
| **Ramified** $(1-\omega,\; \mathrm{Vor}\,\{0, \pm 1\})$ | $3$ | $13$ | $2{,}725$ | $2$ fixed pts: $\omega^2, -\omega^2$ | $10$ | $x^3 - 2x^2 - 3$ | $2.4856$ | **$1.657560$** |
| **Ramified** $(1-\omega,\; \mathrm{SNF}\,\{0,1,2\})$ | $3$ | $13$ | $468$ | $2$ fixed pts: $2\omega^2, \omega^2$ | $10$ | $x^3 - 2x^2 - 3$ | $2.4856$ | **$1.657560$** |
| **Ramified** $(-1+\omega,\; \mathrm{SNF}\,\{0,1,2\})$ **`[CNS]`** | $3$ | $21$ | **$3{,}721$** | **None ($0$ loops — universal CNS!)** | $10$ | $x^3 - 2x^2 - 3$ | $2.4856$ | **$1.657560$** |
| **Inert** $(2,\; \mathrm{Vor}\,\{0, 1, \omega, \omega^2\})$ | $4$ | $16$ | $2{,}459$ | $3$ fixed pts: $-1, -\omega, -\omega^2$ | $12$ | $x - 3$ | **$3$** | **$\frac{\log 3}{\log 2} = 1.584963$** *(Sierpinski!)* |
| **Inert** $(-2,\; \mathrm{Vor}\,\{0, 1, \omega, \omega^2\})$ **`[Term]`** | $4$ | $19$ | **$3{,}721$** | **None ($0$ loops — universal!)** | $12$ | $x - 3$ | **$3$** | **$\frac{\log 3}{\log 2} = 1.584963$** |
| **Inert** $(2,\; \mathrm{SNF}\,\{0, 1, \omega, 1+\omega\})$ | $4$ | $4$ | $961$ | $3$ fixed pts: $-1, -\omega, \omega^2$ | $8$ | $x - 2$ | **$2$** | **$1.000000$** *(Parallelogram!)* |
| **Split** $(2+3\omega,\; \mathrm{Vor}\,\{0, \pm 1, \pm\omega, \pm\omega^2\})$ **`[Gosper]`** | $7$ | **$7$** | **$3{,}721$** | **None ($0$ loops — universal!)** | **$6$** | $x - 3$ | **$3$** | **$\frac{2\log 3}{\log 7} = 1.129150$** *(Gosper!)* |
| **Split** $(-1-3\omega = \bar\beta_7,\; \mathrm{Vor})$ | $7$ | **$7$** | **$3{,}721$** | **None ($0$ loops — universal!)** | **$6$** | $x - 3$ | **$3$** | **$\frac{2\log 3}{\log 7} = 1.129150$** *(Gosper!)* |
| **Split** $(2+3\omega,\; \mathrm{SNF}\,\{0..6\})$ **`[Sublattice]`** | $7$ | $12$ | $1{,}281$ | $1$ 2-cycle: $(1+\omega \leftrightarrow 1+2\omega)$ | $14$ / $6_{\mathrm{sub}}$ | $x-7$ (`[NULL]` $\mathbb{Z}[\omega]$) / **$x^3-6x-7$** ($\Lambda_3$) | $7$ / **$2.9006$** | $2.000$ (`[NULL]` overlap) / **$1.094509$** |
| **Split** $(-2+\omega,\; \mathrm{SNF}\,\{0..6\})$ **`[CNS]`** | $7$ | $14$ | **$3{,}721$** | **None ($0$ loops — universal CNS!)** | $10$ | $x^3 - 4x^2 - 2x - 7$ | $4.7347$ | **$1.598135$** |

3. **(Unconditional Universal Termination Theorems & Sublattice-Tiling `[NULL]` Discovery):**
   - *Universal Termination for Split Norm-$7$ Hexagonal Voronoi ($\beta_7 = 2 + 3\omega$ and $\bar\beta_7 = -1 - 3\omega$):* Since $\max_{d \in \mathcal{D}_{\mathrm{Vor}}} |d| = 1$ and $|\beta_7| = \sqrt{7} > 2$, every $x \in \mathbb{Z}[\omega]$ with $|x| \ge 2$ obeys $|T_{\beta_7}(x)| \le (|x| + 1)/\sqrt{7} < |x|$, while all $6$ units ($|x| = 1$) lie in $\mathcal{D}_{\mathrm{Vor}}$ and terminate in **1 step**. Thus **100% of $\mathbb{Z}[\omega]$ terminates in finitely many steps**, with a minimal **7-state** hexagonal carry transducer ($Q = \mathcal{D}_{\mathrm{Vor}}$!) and the classic **Gosper island** fundamental tile ($\dim_H(\partial \mathcal{T}) = \frac{2\log 3}{\log 7} = 1.129150068\dots$, independently cross-checked by 2D morphological box-counting at $32, 64, 128$ grids: counts `[86, 189, 418]`, slope `1.1405`, Check `3.3d`).
   - *Universal Termination for Inert $(-2, \mathrm{Vor})$ & CNS Bases $(-1+\omega, \mathrm{SNF})$, $(-2+\omega, \mathrm{SNF})$:* For $(-2, \mathrm{Vor})$, $|T_{-2}(x)| \le (|x|+1)/2 < |x|$ for $|x| > 1$, and all six units map directly to $0$ or via $-u \mapsto u \mapsto 0$ in $\le 2$ steps! For $(-1+\omega, \mathrm{SNF})$ (min. poly $X^2 + 3X + 3$) and $(-2+\omega, \mathrm{SNF})$ (min. poly $X^2 + 5X + 7$), Kátai–Kovács (`[CITED]` 1981: $1 \le p \le q$ and $A = \mathbb{Z}[\beta]$) proves 100% global termination on all of $\mathbb{Z}[\omega]$.
   - *Sublattice-Tiling `[NULL]` Discovery for $(2+3\omega, \mathrm{SNF}\,\{0..6\})$:* Because $\mathcal{D}_{\mathrm{SNF}} \subset \mathbb{Z}$ and $\mathbb{Z}[2+3\omega] = \mathbb{Z} + 3\omega\mathbb{Z}$ has **index $3$** inside $\mathbb{Z}[\omega]$, the tile $\mathcal{T}_{2+3\omega}^{\mathrm{SNF}}$ has Lebesgue measure $3\operatorname{covol}(\mathbb{Z}[\omega])$ and overlaps $\mathcal{T} + \omega$ on positive 2D area (`rho = 7, dim = 2.000`, `[NULL]` for $\mathbb{Z}[\omega]$-tiling!). Restricting the neighbor automaton to its true tiling sublattice $\Lambda_3 = \mathbb{Z} + 3\omega\mathbb{Z}$ immediately removes the interior overlap and isolates the exact fractal boundary ($|S_{\mathrm{sub}}| = 6$, $x^3 - 6x - 7 = 0$, $\rho_{\mathrm{sub}} = 2.900572\dots$, $\dim_H = \mathbf{1.094509}$, Check `3.3b2`)! $\blacksquare$

---

## Part IV — Front 4: $2$-Adic Collatz $\mathcal{O}_2$ Transfer Operator & Base-$2$/Base-$3$ Carry Switch

We now lift the accelerated $2$-adic Collatz map $C : \mathbb{Z}_2 \to \mathbb{Z}_2$ ($C(x) = x/2$ if $x$ even, $(3x+1)/2$ if $x$ odd) into the linearized Cuntz $\mathcal{O}_2$–Weyl algebra of Part II, linking Ethan Louderback's §8 program directly to our proved Collatz Boolean-mixing theorems in [`collatz_higher_order_and_spencer_5d.md`](file:///D:/Math/operator_theory/theorems/collatz_higher_order_and_spencer_5d.md).

### 4.1 Theorem 4.1: Exact $\mathcal{O}_2$ Perron–Frobenius Transfer Operator, Nilpotent Spectrum, & Base-$2$/Base-$3$ Carry-Switch Contraction

Let $(\mathcal{S}_3 f)(x) := f(3 x)$ be the unitary $3$-adic dilation on $L^2(\mathbb{Z}_2, \mu_2)$ (and on $L^2(\mathbb{Z}/2^k\mathbb{Z}, \mu_k)$, since $3 \in \mathbb{Z}_2^\times$), with adjoint $(\mathcal{S}_3^* f)(x) = f(3^{-1} x)$.

**Theorem 4.1 ($2$-Adic Collatz $\mathcal{O}_2$ Transfer Algebra, Exact Nilpotent Spectrum, & Carry-Switch Mode Decay; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Bernstein–Lagarias 1996 + `[OPEN]`, Checks `4.1–4.4`).**

1. **(Exact Multibase Positional Decomposition):** *For every $x \in \mathbb{Z}_2$ (and every $x \in \mathbb{Z}$, verified exhaustively on $[-5000, 5000]$):*
   $$\boxed{\;C(x) \;=\; T_2(x) + D_2(x)\cdot\bigl(S_3(T_2(x)) - T_2(x) + 2\bigr), \qquad [T_2, S_3](x) \;=\; D_2(x).\;} \tag{4.1}$$
   *Equivalently, on the odd branch $D_2(x) = 1$, the $+1$ shift in $3x+1$ combines with the cross-base carry $[T_2, S_3](x) = 1$ to produce the exact $+2$ shift in $3 T_2(x) + 2$.*

2. **(Bernstein–Lagarias $2$-Adic Parity Conjugacy — Certified Mod $2^k$, $k = 1 \dots 12$):** *The parity-itinerary map $\Phi(x) := \sum_{j \ge 0} D_2(C^j(x)) 2^j : \mathbb{Z}_2 \to \mathbb{Z}_2$ reduces modulo $2^k$ to an **EXACT BIJECTION** $\Phi_k : \mathbb{Z}/2^k\mathbb{Z} \xrightarrow{\sim} \mathbb{Z}/2^k\mathbb{Z}$ (`0` collisions for all $k = 1 \dots 12$, up to `4,096/4,096`) satisfying $\Phi_{k-1}(C(x)) \equiv T_2(\Phi_k(x)) \pmod{2^{k-1}}$ (`[CITED]` Bernstein–Lagarias 1996, Check `4.2`).*

3. **(Exact Cuntz $\mathcal{O}_2$ Koopman & Perron–Frobenius Transfer Operator Factorization — `err = 5.55e-17`):** *On $L^2(\mathbb{Z}_2, \mu_2)$, the Koopman isometry $(U_C f)(x) = f(C(x))$ and its adjoint Perron–Frobenius transfer operator $(\mathcal{L}_C f)(y) = \frac{1}{2}\bigl(f(2y) + f(3^{-1}(2y-1))\bigr)$ admit TWO exact equivalent Cuntz–$\mathcal{O}_2$ factorizations (intertwined by Theorem 2.1's $U_1 V_1^* = V_0^* U_1$):*
   $$\boxed{\;U_C \;=\; \frac{1}{\sqrt{2}}\bigl(V_0 + \mathcal{S}_3 V_1 U_1^*\bigr) \;=\; \frac{1}{\sqrt{2}}\bigl(V_0 + \mathcal{S}_3 U_1^* V_0\bigr), \qquad \mathcal{L}_C \;=\; U_C^* \;=\; \frac{1}{\sqrt{2}}\bigl(V_0^* + U_1 V_1^* \mathcal{S}_3^*\bigr) \;=\; \frac{1}{\sqrt{2}}\bigl(V_0^* + V_0^* U_1 \mathcal{S}_3^*\bigr).\;} \tag{4.2}$$

4. **(Exact Finite-Level Spectrum & Nilpotent Jordan Structure on $L^2(\mathbb{Z}/2^k\mathbb{Z})$, $k = 1 \dots 10$):** *On the finite-resolution filtration $V_0 = \mathbb{C}\mathbf{1} \subset V_1 \subset \dots \subset V_k = L^2(\mathbb{Z}/2^k\mathbb{Z})$, $\mathcal{L}_C$ maps $V_j$ strictly onto $V_{j-1}$ ($\forall j \ge 1$) and is unitarily conjugate via $U_{\Phi_k}$ to the pure shift transfer operator $\mathcal{L}_{T_2}^{(k)} = \frac{1}{\sqrt{2}} E(V_0^* + V_1^*)$. Consequently, the integer transfer matrix $A_C^{(k)} := 2\mathcal{L}_C^{(k)} \in \{0, 1\}^{2^k \times 2^k}$ satisfies **EXACTLY** in $\mathbb{Z}^{2^k \times 2^k}$:*
   $$\boxed{\;\bigl(A_C^{(k)}\bigr)^k \;=\; \mathbf{1}_{2^k}\mathbf{1}_{2^k}^T, \qquad \operatorname{tr}\!\Bigl(\bigl(A_C^{(k)}\bigr)^m\Bigr) \;=\; 2^m \;\;(\forall\, m \ge 1), \qquad \chi_{\mathcal{L}_C^{(k)}}(\lambda) \;=\; (\lambda - 1)\,\lambda^{2^k - 1},\;} \tag{4.3}$$
   *with exact nilpotent rank cascade $\operatorname{rank}\!\bigl((\mathcal{L}_C^{(k)} - J)^r\bigr) = 2^{k-r} - 1$ ($0 \le r \le k$, verified with zero floating-point Jordan-block drift for $k = 1 \dots 10$, Check `4.3`).*

5. **(Base-$2$/Base-$3$ Carry-Switch Mode Contraction & Bridge to Boolean Fourier Mixing — `[PROVED (unconditional)]` + `[OPEN]`):**
   *Even though $\mathcal{L}_C^{(k)}$ and $\mathcal{L}_{T_2}^{(k)}$ are isospectral (via $U_{\Phi_k}$), they act **radically differently on the arithmetic Fourier/Walsh bases**:*
   - *Exact Additive-Character Branching Law:* On $\psi_t(x) := \omega_{2^k}^{t x}$,
     $$\boxed{\;(\mathcal{L}_C \psi_t)(y) \;=\; \frac{1}{2}\,\psi_t^{(k-1)}(y) \;+\; \frac{1}{2}\,\omega_{2^k}^{-3^{-1} t}\,\psi_{3^{-1} t}^{(k-1)}(y),\;} \tag{4.4}$$
     *so for EVERY odd frequency $t$ and every $k \ge 3$ ($3^{-1} t \not\equiv t \pmod{2^{k-1}}$), the two branches are **strictly orthogonal**, enforcing an **exact 1-step contraction** $\|\mathcal{L}_C \psi_t\|_2 = \frac{1}{\sqrt{2}} = 0.707107\dots$ (Check `4.4a`)!*
   - *Top Walsh-Mode Contraction vs. Pure Shift Stagnation ($k = 10$, Table 4.1):* For the pure shift $T_2$, the top Walsh mode $\chi_{k-1}(x) = (-1)^{x_{k-1}}$ suffers **ZERO decay** ($\|\mathcal{L}_{T_2}^r \chi_{k-1}\|_2 = \mathbf{1}$ for all $r = 0, \dots, 9$) before sudden extinction at $r = 10$. Under Collatz $\mathcal{L}_C$, the base-$2$/base-$3$ carry switch $\mathcal{S}_3^*$ leaks energy into low bits at **every step**, cutting $\|\mathcal{L}_C \chi_{k-1}\|_2^2 = \frac{171}{256} \approx \frac{2}{3}$ ($\|\cdot\|_2 = 0.817294$) on step 1, down to $0.231229$ by $r = 5$ and $0.058594$ by $r = 9$! Dually, the Koopman pushforward $U_C^{k-1}((-1)^{x_0}) = (-1)^{b_k(x)}$ scrambles the single bit $x_0$ into the full pseudorandom Boolean spectrum of [`collatz_higher_order_and_spencer_5d.md`](file:///D:/Math/operator_theory/theorems/collatz_higher_order_and_spencer_5d.md) (where $\lim_{m\to\infty}\mathrm{Inf}_m(b_{m+r}) = \frac{1}{2}$ unconditionally for all $r \ge 2$ and $I(b_k) \ge 6.5309$ for $k \ge 28$).
   - *Strict Epistemic Caveat (`[OPEN]`):* Exact $2$-adic conjugacy $\Phi : \mathbb{Z}_2 \xrightarrow{\sim} \mathbb{Z}_2$, finite-level nilpotency (4.3), and Walsh–Fourier mixing (4.4) are **purely $2$-adic / measure-theoretic theorems**; they do **NOT** prove that every positive integer $n \in \mathbb{Z}_{>0}$ (a measure-zero dense subset of $\mathbb{Z}_2$) reaches the $\{1, 2\}$ cycle — the positive-integer **Collatz Conjecture remains strictly `[OPEN]`**!

#### Table 4.1 — Arithmetic Mode Decay Under Pure Shift $\mathcal{L}_{T_2}$ vs. Collatz $\mathcal{O}_2$ Transfer Operator $\mathcal{L}_C$ ($k = 10, N = 1{,}024$, Check `4.4`)

| Step $r$ | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ | $6$ | $7$ | $8$ | $9$ | $10$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $\|\mathcal{L}_{T_2}^r \chi_{9}\|_2$ *(pure shift)* | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $1.0000$ | $0.0000$ |
| $\|\mathcal{L}_C^r \chi_{9}\|_2$ *(Collatz Walsh)* | $1.0000$ | **$0.8173$** | $0.5813$ | $0.4971$ | $0.3757$ | **$0.2312$** | $0.2076$ | $0.1430$ | $0.1139$ | $0.0586$ | $0.0000$ |
| $\|\mathcal{L}_C^r \psi_1\|_2$ *(Collatz additive)* | $1.0000$ | **$0.7071$** | $0.4333$ | $0.3726$ | $0.2820$ | **$0.1547$** | $0.1214$ | $0.0587$ | $0.0415$ | $0.0321$ | $0.0000$ |

*Proof.*
(1) Substituting $x = 2 T_2(x) + D_2(x)$ gives $C(x) = T_2(x)$ when $D_2(x) = 0$ and $(6 T_2(x) + 4)/2 = 3 T_2(x) + 2$ when $D_2(x) = 1$, proving (4.1).
(2)–(3) Direct evaluation of $(U_1 V_1^* \mathcal{S}_3^* f)(y) = (V_1^* \mathcal{S}_3^* f)(y - 1) = \frac{1}{\sqrt{2}} f(3^{-1}(2y - 1))$ and $(V_0^* U_1 \mathcal{S}_3^* f)(y) = \frac{1}{\sqrt{2}}(U_1 \mathcal{S}_3^* f)(2y) = \frac{1}{\sqrt{2}} f(3^{-1}(2y - 1))$ proves (4.2) and its adjoint $U_C$.
(4) For $f \in V_j$, $2(y + 2^{j-1}) \equiv 2y \pmod{2^j}$ and $3^{-1}(2(y + 2^{j-1}) - 1) \equiv 3^{-1}(2y - 1) \pmod{2^j}$, so $\mathcal{L}_C(V_j) \subseteq V_{j-1}$ for every $j \ge 1$. Surjectivity follows from unitary conjugacy $\mathcal{L}_C^{(k)} = U_{\Phi_k} \mathcal{L}_{T_2}^{(k)} U_{\Phi_k}^*$, giving $\operatorname{rank}((\mathcal{L}_C^{(k)} - J)^r) = \dim V_{k-r} - 1 = 2^{k-r} - 1$, $(\mathcal{L}_C^{(k)})^k f = \mathbb{E}[f]\mathbf{1}$, and Newton's identities on $\operatorname{tr}((A_C^{(k)})^m) = 2^m$ yield $\chi_{\mathcal{L}_C^{(k)}}(\lambda) = (\lambda - 1)\lambda^{2^k - 1}$.
(5) Direct substitution of $\psi_t(x) = \omega_{2^k}^{tx}$ into $(\mathcal{L}_C \psi_t)(y)$ gives (4.4); for odd $t$ and $k \ge 3$, $3^{-1} t - t \equiv -2\cdot 3^{-1} t \not\equiv 0 \pmod{2^{k-1}}$, so the two characters are orthogonal and $\|\mathcal{L}_C \psi_t\|_2^2 = \frac{1}{4} + \frac{1}{4} = \frac{1}{2}$. $\blacksquare$

---

## Part V — Front 5: Composite-Base Projective Wheel $\mathbb{P}^1(R_n)$ CRT Theorem, Adeles, & Honest `[NULL]`/`[OPEN]` Boundaries

Honoring [`adic_positional_operator_handoff.md`](file:///D:/Math/operator_theory/adic_positional_operator_handoff.md) §7's explicit discipline — identifying $\infty = -\infty$ does **NOT** make $R_n$ a ring, so compatibility with composite completions $R_n \cong \prod_{p \mid n} \mathbb{Z}_p$ must be established independently via projective group geometry — we prove the exact composite-base CRT extension of [`infinity_eisenstein_padic_fusion_5d.md`](file:///D:/Math/operator_theory/theorems/infinity_eisenstein_padic_fusion_5d.md) Theorem 1.1.

### 5.1 Theorem 5.1: Composite-Base Projective Wheel CRT Theorem, Adelic Product Formula, & `[NULL]` Obstructions

**Theorem 5.1 (Composite-Base Projective Wheel CRT Theorem, Adeles, & `[NULL]` Atlas; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `5.1–5.5`).**

1. **(Composite-Base Projective Wheel CRT Theorem):** *For any composite integer base $n = \prod_{p \mid n} p^{e_p} \ge 2$ and $\lambda \in \mathbb{Z} \setminus \{0\}$, the projective line $\mathbb{P}^1(R_n) = \{(u, v) \in R_n^2 : u R_n + v R_n = R_n\}/R_n^\times$ splits via CRT as an exact product $\mathbb{P}^1(R_n) \cong \prod_{p \mid n} \mathbb{P}^1(\mathbb{Z}_p) = \prod_{p \mid n} \mathbb{P}^1(\mathbb{Q}_p)$. Under homogeneous projective circular addition $[u : v] \oplus_\lambda [s : t] = [u t + v s : v t - \lambda u s]$,*
   $$\boxed{\;\bigl(\mathbb{P}^1(R_n),\, \oplus_\lambda\bigr) \;\cong\; \prod_{p \mid n} \bigl(\mathbb{P}^1(\mathbb{Q}_p),\, \oplus_\lambda\bigr)\;\text{ is 100\% globally pole-free} \quad\Longleftrightarrow\quad -\lambda \notin (\mathbb{Q}_p^\times)^2 \;\;\forall\, p \mid n.\;} \tag{5.1}$$
   *Across all six canonical composite bases $n \in \{6, 10, 12, 15, 21, 30\}$ (certified mod $p^{20}$ plus exhaustive finite-ring group tables $\mathbb{P}^1(\mathbb{Z}/n\mathbb{Z}) \cong \prod_{p \mid n} C_{p+1}$, Checks `5.1–5.2`):*

#### Table 5.1 — Composite-Base Projective Wheel Classification & Exhaustive Finite Quotient Groups (Checks `5.1–5.2`)

| Base $n$ | $R_n$ | Bare $\lambda = 1$ on $\mathbb{P}^1(R_n)$ | Smallest Unit Restore $\lambda \in R_n^\times$ | Smallest Non-Unit Restore | Exhaustive Pole-Free Finite Ring $\mathbb{P}^1(\mathbb{Z}/n\mathbb{Z})$ |
|---:|---|---|---:|---:|---|
| **$6$** | $\mathbb{Z}_2 \times \mathbb{Z}_3$ | **100% POLE-FREE** | **$\lambda = 1$** | — | $(\mu=3, \lambda=1) \implies C_3 \times C_4 \cong \mathbf{C_{12}}$ (`12` pts; bare $\mu=0$ hits mod-2 wild-ram `[NULL]`) |
| **$10$** | $\mathbb{Z}_2 \times \mathbb{Z}_5$ | **`[NULL]` pole at $p = 5$** ($i_5 \bmod 5^{20}$) | **$\lambda = 3$** | $\lambda = 2$ | $(\mu=5, \lambda=3) \implies \mathbf{C_3 \times C_6}$ (`18` pts) |
| **$12$** | $\mathbb{Z}_2 \times \mathbb{Z}_3$ | **100% POLE-FREE** *(same prime support as $6$)* | **$\lambda = 1$** | — | *(CRT tower over $\mathbb{Z}_2 \times \mathbb{Z}_3$)* |
| **$15$** | $\mathbb{Z}_3 \times \mathbb{Z}_5$ | **`[NULL]` pole at $p = 5$** | **$\lambda = 7$** | $\lambda = 3$ | $(\mu=0, \lambda=7) \implies \mathbf{C_4 \times C_6}$ (`24` pts, zero valuation loss!) |
| **$21$** | $\mathbb{Z}_3 \times \mathbb{Z}_7$ | **100% POLE-FREE** | **$\lambda = 1$** | — | $(\mu=0, \lambda=1) \implies \mathbf{C_4 \times C_8}$ (`32` pts, zero valuation loss!) |
| **$30$** | $\mathbb{Z}_2 \times \mathbb{Z}_3 \times \mathbb{Z}_5$ | **`[NULL]` pole at $p = 5$** | **$\lambda = 13$** *($\lambda = 7$ fails at $p=2$: $-7 \equiv 1 \bmod 8$!)* | $\lambda = 3$ | $(\mu=15, \lambda=7) \implies \mathbf{C_3 \times C_4 \times C_6}$ (`72` pts, `373,248` triples!) |

2. **(Adelic Product Formula & Sharp `[NULL]` Boundaries):**
   - *Adelic Product Formula (`[CITED]` / Check `5.3`):* For every $q \in \mathbb{Q}^\times$, $|q|_\infty \prod_p |q|_p = 1$ (certified in exact `Fraction` arithmetic across $8$ rationals including $12, 30, 35/12, -720720/143$, and $2^{17} 5^4 13^3 / (3^9 7^2)$).
   - *Non-Multiplicativity `[NULL]` of Composite Metric $d_n(x, y) := n^{-v_n(x-y)}$ (Check `5.4`):* For $R_6$ and $R_{10}$, the primitive CRT idempotents $e_2, e_p$ ($p \in \{3, 5\}$) satisfy $|e_2|_n = 1$ and $|e_p|_n = 1$, yet $|e_2 e_p|_n = |0|_n = 0 \neq 1 \cdot 1$ (verified mod $n^{20}$).
   - *Non-Ring `[NULL]` Obstruction for $\infty = -\infty$ (Check `5.5`):* On $(\mathbb{P}^1(R_n), \oplus_\lambda)$ (with $\mu = 0$), $\infty = [1:0]$ is a nonzero $2$-torsion element ($\infty \oplus_\lambda \infty = 0$). In any commutative ring $R$ with $1$ where $2 \in R^\times$ (every odd $n$, e.g. $n = 15, 21$), $2\cdot \infty = 0 \implies \infty = 0$, contradiction — and over $\mathbb{RP}^1 \cong S^1$, $\operatorname{End}_{\mathrm{top}}(S^1) \cong \mathbb{Z}$ forces every continuous bilinear ring multiplication to vanish identically ([`infinity_eisenstein_padic_fusion_5d.md`](file:///D:/Math/operator_theory/theorems/infinity_eisenstein_padic_fusion_5d.md) Prop. 1.0(3)). Thus projective circular arithmetic $\oplus_\lambda$ is a **topological/projective abelian group** on $\mathbb{P}^1(R_n)$, NEVER a ring extension of $R_n$. $\blacksquare$

*Proof.*
For (1), since $R_n \cong \prod_{p \mid n} \mathbb{Z}_p$ is a finite product of local PIDs, unimodularity of $(u, v)$ holds over $R_n$ iff it holds in every $\mathbb{Z}_p$-factor, and $\mathbb{P}^1(\mathbb{Z}_p) = \mathbb{P}^1(\mathbb{Q}_p)$ via clearing $p$-powers. By Proposition 1.0(2) of [`infinity_eisenstein_padic_fusion_5d.md`](file:///D:/Math/operator_theory/theorems/infinity_eisenstein_padic_fusion_5d.md), each factor $(\mathbb{P}^1(\mathbb{Q}_p), \oplus_\lambda)$ is globally pole-free iff $-\lambda \notin (\mathbb{Q}_p^\times)^2$. At $n = 30$, $\lambda = 7$ gives $-7 \equiv 2 \pmod 3$ and $-7 \equiv 3 \pmod 5$ (both non-squares) but $-7 \equiv 1 \pmod 8 \implies -7 \in (\mathbb{Q}_2^\times)^2$, so $\lambda = 7$ fails at $p = 2$; the smallest positive unit with $-\lambda \not\equiv 1 \pmod 8$, $-\lambda \equiv 2 \pmod 3$, and $-\lambda \equiv 2, 3 \pmod 5$ is $\lambda = 13$ ($-13 \equiv 3 \pmod 8$, $-13 \equiv 2 \pmod 3$, $-13 \equiv 2 \pmod 5$). On finite quotient rings $\mathbb{Z}/n\mathbb{Z}$ with $2 \mid n$, CRT-combining the unramified quadratic $t^2 - t + 1$ mod $2$ ($\mu \equiv 1, \lambda \equiv 1 \pmod 2$) with $(\mu \equiv 0, -\lambda \text{ non-square})$ at each odd $p \mid n$ eliminates the mod-$2$ wild-ramification pole and produces the exact finite group $\prod_{p \mid n} C_{p+1}$ (Table 5.1). Parts (2) follow directly from the explicit witnesses in Checks `5.3–5.5`. $\blacksquare$

---

## Part VI — Unified Provenance Atlas & Verification Certificate

### 6.1 Honest `[NULL]` & `[OPEN]` Boundary Register

| Boundary | Status | Exact Witness / Remaining Frontier |
|---|---|---|
| Pointwise nonlinear positional bracket $[A, B](x)$ | **`[NULL]`** | Violates right-additivity ($[T_2, S_3+S_3](1)=3\neq 2$) and Jacobi ($J(T_2, S_3, T_3)(1)=+1$); requires Cuntz $\mathcal{O}_n$ linearization (Thm. 2.1). |
| Composite ultrametric $d_n(x, y)$ multiplicativity | **`[NULL]`** | CRT zero divisors $e_2, e_p \in R_n$ ($n=6, 10$) satisfy $|e_2|_n = |e_p|_n = 1$ while $|e_2 e_p|_n = 0$. |
| $\infty = -\infty$ ring structure on $\mathbb{P}^1(R_n)$ | **`[NULL]`** | $\infty \oplus_\lambda \infty = 0$ conflicts with $2 \in (\mathbb{Z}/n\mathbb{Z})^\times$ (odd $n$) and $\operatorname{End}_{\mathrm{top}}(S^1) \cong \mathbb{Z}$ ($\mathbb{RP}^1$). |
| Inert Eisenstein SNF $\{0, 1, 2, 3\}$ mod $2$ | **`[NULL]`** | Collapses to 2 classes in $\mathbb{Z}[\omega]/2\mathbb{Z}[\omega] \cong (\mathbb{Z}/2\mathbb{Z})^2$; true SNF is $\{0, 1, \omega, 1+\omega\}$. |
| Eisenstein cross-base real floor formula | **`[NULL]`** | $[T_{1-\omega}, S_2](-6-5\omega) = 2+\omega \in \mathbb{Z}[\omega]\setminus\mathbb{Z}$. |
| Split $(2+3\omega, \mathrm{SNF}\,\{0..6\})$ $\mathbb{Z}[\omega]$-tiling | **`[NULL]`** | Index-3 sublattice $\mathbb{Z} + 3\omega\mathbb{Z}$ forces positive-area overlap mod $\mathbb{Z}[\omega]$ ($\rho=7$); tiles cleanly on $\Lambda_3$ ($\dim_H = 1.094509$). |
| Positive-integer Collatz Conjecture & $b_k \notin \mathrm{AC}^0$ | **`[OPEN]`** | $2$-adic conjugacy $\Phi : \mathbb{Z}_2 \xrightarrow{\sim} \mathbb{Z}_2$ & nilpotent $\mathcal{L}_C^{(k)}$ do not control positive-integer orbits. |
| Lean 4 formalization & ML mixed-radix benchmarks (§8–§9) | **`[OPEN]`** | No compression/learning gain claimed; Lean 4 formalization of `Positional.lean` remains an explicit next engineering step. |

### 6.2 Verification Certificate ([`verify_adic_positional_operator_algebra_5d.py`](file:///D:/Math/operator_theory/scratch/verify_adic_positional_operator_algebra_5d.py))

Single deterministic execution (`OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4`, `python -u`, **69 / 69 checks PASSED, 0 FAILED in $2.53\,\mathrm{s}$**, exit code `0`):
- **Front 1 (`0.83s`):** `33,015` single-base pairs, `454,725` cross-base triples ($m, n \in 2..16$, $x \in [-1000, 1000]$ + random $\pm 10^{30}$), precision-tracked CRT mod $720{,}720$ and strict $n^k \to n^{k-1}$ modulus loss, non-Lie / Jacobi `[NULL]` witnesses, $H^2(\mathbb{Z}/n\mathbb{Z}, \mathbb{Z}) \cong \mathbb{Z}/n\mathbb{Z}$ exact order-$n$ carry cocycle & minimal 2-state transducer, $7! = 5{,}040$ factorial bijection, and CRT orthogonal idempotents mod $n^{20}$ ($R_6, R_{10}, R_{30}$).
- **Front 2 (`0.26s`):** Cuntz $\mathcal{O}_n$–Weyl multi-scale algebra across $n \in \{2..6\}$, $k = 1 \to 2 \to 3$: Cuntz `err = 0.00e+00`, Weyl CCR `err = 5.47e-15`, Carry-Translation intertwining `err = 0.00e+00`, Modulation intertwining `err = 5.40e-15`, and Cuntz–Cooley–Tukey DFT factorization `err = 2.02e-14`.
- **Front 3 (`0.64s`):** All 10 Eisenstein radix systems (Ramified, Inert, Split; Voronoi vs. SNF): single/cross-base identities, non-real carry witness, hexagonal 2-cocycle, minimal transducer state counts $|Q| \in [4, 21]$, exhaustive termination vs. periodic-attractor classification on $|a|, |b| \le 30$ (`3,721` pts each), exact `SymPy` neighbor-automaton Perron minimal polynomials & boundary dimensions, index-3 sublattice tiling check, and empirical Gosper box-counting cross-check (`slope = 1.1405` vs. exact `1.129150`).
- **Front 4 (`0.70s`):** Collatz $(T_2, S_3, D_2)$ decomposition on $[-5000, 5000]$, Bernstein–Lagarias bijectivity & shift conjugacy mod $2^k$ ($k = 1 \dots 12$, `0` collisions), exact $\mathcal{O}_2$ factorization $\mathcal{L}_C$ (`err = 5.55e-17`), exact integer-matrix nilpotency $(2\mathcal{L}_C^{(k)})^k = \mathbf{1}\mathbf{1}^T$ & trace proof ($k = 1 \dots 10$), rank cascade $\operatorname{rank}((\mathcal{L}_C^{(k)}-J)^r) = 2^{k-r}-1$, exact $\|\mathcal{L}_C \psi_1\|_2 = 1/\sqrt{2}$, and $\|\mathcal{L}_C \chi_9\|_2^2 = 171/256$ decay profile.
- **Front 5 (`0.08s`):** Composite-Base Projective Wheel CRT Theorem across $n \in \{6, 10, 12, 15, 21, 30\}$ mod $p^{20}$ (incl. sharp $\lambda = 7$ failure at $p = 2$ on $R_{30}$), exhaustive finite-ring abelian groups $\mathbb{P}^1(\mathbb{Z}/n\mathbb{Z})$ of orders `12, 18, 24, 32, 72`, exact `Fraction` adelic product formula, zero-divisor non-multiplicativity witnesses in $R_6, R_{10}$, and non-ring `[NULL]` witnesses.
