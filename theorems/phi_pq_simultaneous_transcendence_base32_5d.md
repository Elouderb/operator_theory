# Unified $\Phi_p(x; q)$ / $(p - q) C_p$ Simultaneous $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ Transcendence Bridge, $p$-Adic $W_{m, p}$ Schanuel Staircase, & Rank-$2$ Rational Base $\beta = \frac{3}{2}$ Carry Dynamics in $\mathcal{M}_5$

> *Direct foundations:* [`adic_positional_operator_algebra_5d.md`](file:///D:/Math/operator_theory/theorems/adic_positional_operator_algebra_5d.md) (Track 1 multibase positional operators $T_n, S_n, D_n$, carry 2-cocycle $c_n(x, y)$ generating $H^2(\mathbb{Z}/n\mathbb{Z}, \widehat{\mathbb{Z}}) \cong \mathbb{Z}/n\mathbb{Z}$, minimal 2-state carry transducer, and Collatz cross-base commutator $[T_2, S_3] = D_2$), [`fractal_continuous_dimension_arithmetics_5d.md`](file:///D:/Math/operator_theory/theorems/fractal_continuous_dimension_arithmetics_5d.md) (ultrametric Cantor rings $\mathcal{C}_{p, \lambda} \subset \mathbb{R}$ via $\iota_{p, \lambda} = \Phi_p(\cdot; \lambda^{-1})$ in every $d_H \in (0, 1)$), and [`schanuel_step3_mixed_abelian_disjunctions_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step3_mixed_abelian_disjunctions_5d.md) (Archimedean infinite $W_n(\alpha)$ Schanuel staircase $n_{\min}(W_n(\alpha)) = n$ and minimal non-rotundity of $V_{W_n, t}$).  
> *Verification script:* [`verify_phi_pq_simultaneous_transcendence_base32_5d.py`](file:///D:/Math/operator_theory/scratch/verify_phi_pq_simultaneous_transcendence_base32_5d.py) (**13 / 13 checks PASSED, 0 FAILED in $6.57\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: explicit Hensel square roots $y^2 \equiv 1 - kp \pmod{p^{40}}$ across $p \in \{2, 3, 5, 7, 11\}$; 175-dps certification of universal additive & multiplicative $(p - q)$ carry-defect laws and full 2-cocycle across $p \in \{2, 3, 5, 7\}$ and all four $q$-regimes with `max_add_err = 6.455e-168`, `max_mul_err = 8.382e-164`, `max_coc_err = 0.0`; 160-dps Berkovich $\mathcal{M}(\mathbb{Z})$ continuous norm path & $t$-deformed Ostrowski product formula `max_prod_err = 1.778e-161`; 260-dps simultaneous $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ transcendence engine for $k_n = 2^n, 3^n, n!$, Thue–Morse (`R_err = 2.834e-194`, exact Brlek complexity), Fibonacci Sturmian (`5,000/5,000` Beatty exact, $p(n) = n + 1$), and exact closed-form Mahler carry discovery $C_2(x_{\mathrm{TM}}, -\frac{1}{3}; q) \equiv f_{\mathrm{TM}}(q^2)$ (`4,000/4,000` digits); 2,000/1,000-digit carry-entropy audit across 8 constants including exact $\sqrt{2} \in \mathbb{Z}_7$, $i \in \mathbb{Z}_5$, $\omega \in \mathbb{Z}_7$, $W_{1, 5}(5)$, $\exp_5(5)$; exact `SymPy` Newton polygons + mod-$p^{64}$ quadratic Hensel–Newton locking of $W_{1,2,3,p}(p)$ and $\operatorname{artanh}_p(p)$ across $p \in \{3, 5, 7\}$ + `138`-matrix symbolic minimal non-rotundity of $V_{W_m, t}$; exhaustive AFS base-$\frac{3}{2}$ & algebraic Collatz bridge on $n = 0 \dots 10{,}000$; exhaustive Myhill–Nerode separation of all `209` valid base-$\frac{3}{2}$ prefixes (`21,736` pairs) up to $L = 12$; 250-dps Mahler $3/2$-problem discrepancy audit; and exhaustive Avizienis $O(1)$ carry-free parallel addition across `66,429` explicit pairs ($N = 1..5$), all `488,280` sum vectors ($N = 1..8$, covering 100% of all `43,046,721` $N=8$ pairs), plus `10,000` random 100-digit signed-binary pairs and bases $b = 3, 10$ with `max_carry_chain = 1`).

**Date:** 2026-12-21  
**Scope:** Establishes a unified algebraic, analytic, and Diophantine bridge between the non-Archimedean ($p$-adic) and Archimedean (real) completions inside Ethan Louderback's 5D Master Space $\mathcal{M}_5$, organized across four tightly linked research fronts with surgical epistemic honesty separating unconditional theorems from `[NULL]` obstructions and `[OPEN]` frontiers:

1. **Part I (Front 1 — Ring-Homomorphism `[NULL]` Wall, Exact Universal $(p - q)$ Carry-Defect Algebra, Unified Bridge $\Phi_p(x; q)$, & Berkovich $\mathcal{M}(\mathbb{Z})$ Norm Path):**
   - Proves in 3 lines that **NO nonzero ring homomorphism $\varphi : \mathbb{Q}_p \to \mathbb{R}$ exists** (not even discontinuous, not even on $\mathbb{Z}_p$) via explicit Hensel square roots $y^2 = 1 - k p < 0$ (certified mod $p^{40}$ for $p = 2, 3, 5, 7, 11$), and that **NO non-constant continuous additive map $\mathbb{Q}_p \to \mathbb{R}$ exists**.
   - Proves **both** exact universal carry-defect identities for $\Phi_p(x; q) := \sum_{k=0}^\infty a_k q^k$:
     $$\Phi_p(x + y;\, q) = \Phi_p(x;\, q) + \Phi_p(y;\, q) - (p - q)\, C_p(x, y;\, q), \qquad \Phi_p(x y;\, q) = \Phi_p(x;\, q)\Phi_p(y;\, q) - (p - q)\, M_p(x, y;\, q),$$
     with exact linear carry growth bound $0 \le m_k(x, y) \le (k + 1)(p - 1) - 1$ guaranteeing absolute convergence on $\{|q| < 1\}$ and exact full generating-function 2-cocycle $C_p(x, y; q) + C_p(x+y, z; q) = C_p(y, z; q) + C_p(x, y+z; q)$, certified to 163+ dps across $p \in \{2, 3, 5, 7\}$ and ALL four $q$-regimes (Cantor $q < 1/p$, Monna critical $q = 1/p$, golden overlapping $q = \phi^{-1} \in (1/p, 1)$, and $p$-adic identity $q = p$ where $p - q = 0$ kills carries identically!).
   - Certifies the **Berkovich $\mathcal{M}(\mathbb{Z})$ continuous norm path** $|n|_v^t$ ($t \in [0, 1]$) uniting $\mathbb{Q}_p$ and $\mathbb{R}$ through the central $\mathbb{F}_1$ trivial-norm hub $t = 0$, the exact $t$-deformed Ostrowski product formula $|q|_\infty^t \prod_p |q|_p^t = 1$ (`max_prod_err = 1.778e-161`), and the sharp `[NULL]` breakdown of the Archimedean triangle inequality at $t > 1$.
2. **Part II (Front 2 — Simultaneous $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ Transcendence Engine: Ridout + LeVeque–Roth + Mahler + Adamczewski–Bugeaud):**
   - Proves the **Simultaneous Lacunary & Newton-Doubling Transcendence Theorem** across $k_n = 2^n$ (quadratic Mahler $f(q) = q + f(q^2)$, transcendental at $q = p \in \mathbb{Q}_p$ AND at **EVERY** algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$), $k_n = 3^n$ with arbitrary nonzero digits (transcendental at $q = p \in \mathbb{Q}_p$, at $q = 1/b$ $\forall b \ge 2$, and at $q = \beta^{-1}$ for **EVERY Pisot number $\beta > 1$**, including $q = \phi^{-1}$, with exact LeVeque–Roth Mahler-measure threshold $\limsup k_{n+1}/k_n > 2 \frac{\log M(q)}{\log(1/q)}$ cleanly separating Pisot $q = \phi^{-1}$ (`thresh = 2.0`) from non-Pisot $q = 2/3$ (`thresh = 5.4190`)), and $k_n = n!$ (Liouville $\mu = \infty$, transcendental at **EVERY** $q \in (0, 1) \cap \overline{\mathbb{Q}}$ for arbitrary nonzero digits!).
   - Proves **Simultaneous Automatic & Low-Complexity Transcendence** via Adamczewski–Bugeaud (2007), Bugeaud (2013), and Mahler (1929) for **Thue–Morse** ($f_{\mathrm{TM}}(q) = (1 - q)f_{\mathrm{TM}}(q^2) + \frac{q}{1 - q^2}$, exact Brlek complexity $p_{\mathrm{TM}}(n) \le \frac{10}{3} n$), **Fibonacci / Sturmian** ($p_{\mathrm{Fib}}(n) = n + 1$), and **Track 1 Bounded-State Carry Outputs** — uncovering the exact closed-form Mahler carry law **$C_2(x_{\mathrm{TM}}, -\frac{1}{3}; q) \equiv f_{\mathrm{TM}}(q^2)$** alongside the nontrivial 2-state $2$-automatic carry output $C_2(x_{\mathrm{TM}}, -\frac{1}{5}; q)$ (finite 2-kernel of size `6`)!
3. **Part III (Front 3 — Carry-Entropy Diagnostic & the $p$-Adic $W_{m, p}$ Schanuel Staircase):**
   - Performs an exact **2,000/1,000-digit Carry-Entropy Audit** across 8 canonical $p$-adic constants ($-\frac{1}{3} \in \mathbb{Z}_5$, $x_{\mathrm{TM}}, x_{\mathrm{Fib}} \in \mathbb{Z}_2$, $\sqrt{2}, \omega \in \mathbb{Z}_7$, $i \in \mathbb{Z}_5$, $W_{1, 5}(5), \exp_5(5) \in \mathbb{Z}_5$) and proves the exact **Markov Self-Addition Carry Entropy Rate Theorem** ($h_{\mathrm{Markov}}(p) = h_2\bigl(\frac{p+1}{2p}\bigr)$ for odd $p$), revealing a razor-sharp complexity chasm in normalized Lempel–Ziv complexity (`0.0071` rational, `0.0877–0.1151` automatic/Sturmian vs. `0.9511–0.9872` for all five algebraic irrationals and analytic transcendentals) separating the proved simultaneous transcendence zone from `[OPEN]` Borel-normality territory.
   - Proves **unconditional $p$-adic transcendence of $W_{1, p}(\alpha)$ and $\operatorname{artanh}_p(\alpha)$** ($\alpha \in \overline{\mathbb{Q}} \cap \mathcal{D}_p \setminus \{0\}$) via Mahler's $p$-adic Hermite–Lindemann Theorem (1935), proves by exact inductive **Newton Polygon analysis** that $N_{m, p}(t) = \alpha$ has a **UNIQUE simple root $W_{m, p}(\alpha) \in \mathcal{D}_p$** of valuation $v_p(\alpha)$ for ALL depths $m \ge 1$ (locked exact mod $p^{64}$ via quadratic Hensel–Newton for $p = 3, 5, 7$, $m = 1, 2, 3$), and establishes the **Exact $p$-Adic $W_{m, p}$ Schanuel Staircase** $n_{\min, p}(W_{m, p}(\alpha)) = m$ mirroring [`schanuel_step3_mixed_abelian_disjunctions_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step3_mixed_abelian_disjunctions_5d.md).
4. **Part IV (Front 4 — Rank-$2$ Rational Base $\beta = \frac{3}{2}$, Algebraic Collatz Shift Bridge, Myhill–Nerode Non-Regularity, Mahler $3/2$ Discrepancy, & Avizienis $O(1)$ Parallel Addition):**
   - Certifies exact **Akiyama–Frougny–Sakarovitch (AFS) base-$\frac{3}{2}$ representation** on all $n \in \{0, \dots, 10{,}000\}$, proves the **Exact Algebraic Collatz Shift Bridge** showing that on every odd integer $m$, the accelerated Collatz map $C(m) = \frac{3m+1}{2} = I_{3/2, 1}(m)$ literally **appends the base-$\frac{3}{2}$ digit `1`** with exact left inverse $T_{3/2}(C(m)) = m$ ($T_{3/2} = T_3 \circ S_2$), proves unconditionally in 5 lines that **every distinct valid base-$\frac{3}{2}$ prefix occupies its own Myhill–Nerode class** (separated by exact minimal suffix length $v_2(v_1 - v_2) + 1$, exhaustively certified on all `209` prefixes / `21,736` pairs up to $L = 12$, exponential growth $\sim (3/2)^L$), audits **Mahler's $3/2$-problem** at 250 dps while keeping the $Z$-number conjecture strictly `[OPEN]`, and proves & exhaustively certifies **Avizienis $O(1)$ carry-free parallel addition** (`max_carry_chain = 1` vs. non-redundant ripple $N$).

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof relying strictly on first principles and explicitly `[CITED]` proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Complete proof explicitly contingent on a named open conjecture (here $\mathrm{Sch}_{m, p}$ for $m \ge 2$). |
| **`[PROVED (computer-assisted)]`** | Proof supported by exact integer / `Fraction` / `SymPy` / mod-$p^k$ / exhaustive finite-state verification in [`verify_phi_pq_simultaneous_transcendence_base32_5d.py`](file:///D:/Math/operator_theory/scratch/verify_phi_pq_simultaneous_transcendence_base32_5d.py) (`13 / 13` PASS, `0` failures). |
| **`[CITED]`** | Published theorem from the mathematical literature (§0.2) or verified repository monograph. |
| **`[NUMERICAL]`** | High-precision `mpmath` certification (160–260 dps), empirical entropy/LZ statistics, or star discrepancy; never substituted for an irrationality, transcendence, or normality proof. |
| **`[NULL]`** | Proved impossibility, non-existence of homomorphisms, triangle-inequality failure for $t > 1$, non-regularity, worst-case ripple lower bound, or minimal Schanuel-rank insufficiency. |
| **`[OPEN]`** | Genuine open mathematical frontier isolated cleanly without overclaiming (Borel normality & transcendence of $\Phi_7(\sqrt{2}; 1/7)$ and $\Phi_5(W_{1,5}(5); 1/5)$, $p$-adic Schanuel $\mathrm{Sch}_{m, p}$ for $m \ge 2$, Mahler's $Z$-number conjecture & density of $\{(3/2)^k\}$, and the positive-integer Collatz conjecture). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Exact Statement & Scope Used Here | Provenance |
|---|---|---|
| **Mahler (1929, 1930) / Nishioka (1990, 1996)** | *Arithmetische Eigenschaften der Lösungen einer Klasse von Funktionalgleichungen* / *Mahler Functions and Transcendence* (LNM 1631): If $f(z) \in \overline{\mathbb{Q}}[[z]]$ is a transcendental analytic solution of a linear $d$-Mahler functional equation (e.g. $f(z) = z + f(z^2)$ or $f_{\mathrm{TM}}(z) = (1 - z)f_{\mathrm{TM}}(z^2) + \frac{z}{1 - z^2}$), then $f(\alpha)$ is transcendental for EVERY nonzero algebraic $\alpha \in \overline{\mathbb{Q}}$ inside the disk of convergence ($0 < |\alpha| < 1$ in $\mathbb{C}$ AND $0 < |\alpha|_p < 1$ in $\mathbb{C}_p$). | `[CITED]` |
| **Mahler (1935, *Compositio Math.* 2, 259–275)** | *$p$-Adic Hermite–Lindemann Theorem*: For every nonzero algebraic $\alpha \in \overline{\mathbb{Q}} \cap \mathbb{C}_p$ with $|\alpha|_p < p^{-1/(p-1)}$, $\exp_p(\alpha)$ is transcendental over $\mathbb{Q}$. | `[CITED]` |
| **Roth (1955) / LeVeque (1956) / Ridout (1957, 1958)** | Real & $p$-adic Roth/Ridout Theorems and Roth over number fields $K$: For algebraic $\xi \in \mathbb{R}$, $|\xi - \alpha| < H_K(\alpha)^{-2-\varepsilon}$ has only finitely many $\alpha \in K$; for algebraic irrational $\alpha \in \mathbb{Q}_p$, $|\alpha - r|_p < |r|^{-(1+\varepsilon)}$ has only finitely many integer solutions $r \in \mathbb{Z}$; for algebraic irrational $\beta \in \mathbb{R}$, $|\beta - u/b^k| < b^{-(1+\varepsilon)k}$ has only finitely many integer solutions. | `[CITED]` |
| **Adamczewski–Bugeaud (2007, *Ann. of Math.* 165) / Bugeaud (2011, 2013)** | *On the complexity of algebraic numbers I* & *Automatic $p$-adic numbers*: Every non-ultimately-periodic $d$-automatic or Sturmian sequence $(a_k)$ over $\{0, \dots, b-1\}$ defines a transcendental real number $\sum a_k b^{-k} \in \mathbb{R}$ (for all integers $b \ge 2$) AND a transcendental $p$-adic integer $\sum a_k p^k \in \mathbb{Z}_p$ (for all primes $p$ with $a_k < p$). | `[CITED]` |
| **Allouche–Shallit (2003) / Brlek (1989) / Morse–Hedlund (1938)** | Closure of $d$-automatic sequences under deterministic finite-state transduction; exact Thue–Morse complexity $p_{\mathrm{TM}}(n) \le \frac{10}{3} n$; minimal non-periodic complexity $p(n) \ge n + 1$ (attained by Sturmian words). | `[CITED]` |
| **Akiyama–Frougny–Sakarovitch (2008, *Israel J. Math.* 168)** | Unique base-$\frac{3}{2}$ numeration system for $\mathbb{Z}_{\ge 0}$, non-regularity of $\mathcal{L}_{3/2}$, and its connection to Mahler's $3/2$-problem. | `[CITED]` |
| **Mahler (1968) / Flatto–Lagarias–Pollington (1995)** | Definition of Mahler $Z$-numbers ($\{(3/2)^k \xi\} \in [0, 1/2)$ $\forall k \ge 0$) and unconditional spread floor $\limsup \{(3/2)^k \xi\} - \liminf \{(3/2)^k \xi\} \ge \frac{1}{3}$ for every $\xi > 0$. | `[CITED]` |
| **Avizienis (1961, *IRE Trans. EC-10*, 389–400)** | Signed-digit redundant number representations eliminating ripple-carry chains via $O(1)$-depth parallel addition. | `[CITED]` |

### 0.3 Master Theorem Index (`13 / 13` Checks Passed, `0` Failed)

| Part & Theorem | Headline Result | Check (`13/13 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Ring-Homomorphism & Continuous-Additive `[NULL]` Wall:** 3-line proof that NO nonzero ring homomorphism $\mathbb{Z}_p \to \mathbb{R}$ or $\mathbb{Q}_p \to \mathbb{R}$ exists (explicit Hensel $\sqrt{1 - kp}$ mod $p^{40}$, $p = 2..11$) and NO non-constant continuous additive $\mathbb{Q}_p \to \mathbb{R}$ exists | Check `1.1` (mod $p^{40}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **I · Thm. 1.2** | **Exact Universal $(p - q)$ Carry-Defect Algebra & Berkovich $\mathcal{M}(\mathbb{Z})$ Norm Path:** Exact additive & multiplicative $(p - q)$ carry-defect laws, linear bound $m_k \le (k+1)(p-1)-1$, full 2-cocycle $C_p(x,y;q)$, 4 $q$-regimes, & continuous Berkovich $\mathbb{F}_1$-hub norm path + $t$-product formula | Checks `1.2–1.3` (`<= 8.38e-164`, `1.78e-161`) | `[PROVED (unconditional)]` + `[NUMERICAL]` + `[NULL]` |
| **II · Thm. 2.1** | **Simultaneous Lacunary / Newton-Doubling $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ Transcendence:** $k_n = 2^n$ (Mahler, ALL algebraic $q$), $k_n = 3^n$ (Ridout/LeVeque–Roth, ALL Pisot $q = \beta^{-1}$ incl. $\phi^{-1}$ + exact $2\frac{\log M(q)}{\log(1/q)}$ boundary), $k_n = n!$ (Liouville, ALL algebraic $q$, arbitrary digits) | Check `2.1` (260 dps + mod $p^{256}$) | `[PROVED (unconditional)]` + `[CITED]` + `[NUMERICAL]` |
| **II · Thm. 2.2** | **Simultaneous Automatic, Sturmian, & Track-1 Carry-Transducer Transcendence:** Thue–Morse (`R_err = 2.83e-194`, Brlek $p(n) \le \frac{10}{3}n$), Fibonacci Sturmian ($p(n) = n+1$), **exact Mahler carry discovery $C_2(x_{\mathrm{TM}}, -\frac{1}{3}; q) \equiv f_{\mathrm{TM}}(q^2)$**, & $2$-automatic $C_2(x_{\mathrm{TM}}, -\frac{1}{5})$ (`2`-kernel size `6`) | Checks `2.2–2.3` (260 dps + `4,000` digits) | `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]` |
| **III · Thm. 3.1** | **Carry-Entropy Diagnostic & Exact Markov Self-Addition Carry Rate $h_2(\frac{p+1}{2p})$:** 2,000/1,000-digit audit of 8 constants revealing sharp `LZ_norm` chasm (`0.007–0.115` proved zone vs. `0.951–0.987` full-entropy `[OPEN]` frontier) | Check `3.1` (mod $p^{2000}$ / $5^{1000}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` + `[OPEN]` |
| **III · Thm. 3.2** | **Universal $p$-Adic $W_{m, p}$ Newton Polygons, Hensel–Newton Locking, & Exact $p$-Adic Schanuel Staircase:** Unconditional $W_{1,p}(\alpha), \operatorname{artanh}_p(\alpha) \in \mathbb{T}_p$; exact inductive Newton polygon & unique simple root for ALL $m \ge 1$ (mod $p^{64}$); Hensel monotonicity $\mathrm{Sch}_{m,p} \implies \mathrm{Sch}_{k,p}$ & exact sharpness $n_{\min, p}(W_{m,p}(\alpha)) = m$ | Checks `3.2–3.3` (mod $p^{64}$ + `SymPy` `138` mats) | `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[CITED]` + `[NULL]` |
| **IV · Thm. 4.1** | **AFS Base-$\frac{3}{2}$ Numeration, Exact Algebraic Collatz Shift Bridge, Myhill–Nerode Non-Regularity, & Mahler $3/2$ Audit:** $10{,}001/10{,}001$ exact; $C(2k+1) \equiv I_{3/2,1}(2k+1)$ appends digit `1` with $T_{3/2}(C(2k+1)) = 2k+1$; 5-line proof every prefix is its own MN class (`209` classes / `21,736` pairs up to $L=12$); 250-dps Mahler $3/2$ audit | Checks `4.1–4.3` (`10,001` ints + `21,736` pairs + 250 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` + `[OPEN]` |
| **IV · Thm. 4.2** | **Operator-First Indeterminance $\to$ Avizienis $O(1)$ Carry-Free Parallel Addition:** Nonzero kernel $\ker(\Phi_b) \neq \{0\}$ eliminates carry ripples (`max_carry_chain = 1` vs. $N$); exhaustively certified over `66,429` explicit pairs ($N = 1..5$), all `488,280` sum vectors ($N = 1..8$, 100% of `43,046,721` pairs), `10,000` 100-digit pairs, & bases $b = 3, 10$ | Check `4.4` (exhaustive $N=1..8$ + 100-dig) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NULL]` |

---

## Part I — Front 1: Ring-Homomorphism `[NULL]` Wall, Universal $(p - q)$ Carry-Defect Algebra, Unified Bridge $\Phi_p(x; q)$, & Berkovich $\mathcal{M}(\mathbb{Z})$ Path

Before constructing a continuous map between $\mathbb{Z}_p$ and $\mathbb{R}$, we first prove *why* no naive algebraic homomorphism can bridge the non-Archimedean and Archimedean worlds — and why a nonzero $(p - q)$ carry-defect term is **structurally unavoidable**.

### 1.1 Theorem 1.1: The 3-Line Ring-Homomorphism & Continuous-Additive `[NULL]` Wall

**Theorem 1.1 (Ring-Homomorphism & Continuous-Additive `[NULL]` Wall; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Check `1.1`).**
*For **EVERY** prime $p \ge 2$:*
1. **(No Nonzero Ring Homomorphism — Even Discontinuous!):** *There exists **NO** nonzero ring homomorphism $\varphi : \mathbb{Q}_p \to \mathbb{R}$, and in fact **NO** nonzero ring homomorphism $\varphi : \mathbb{Z}_p \to \mathbb{R}$ (not even discontinuous, and without assuming $\varphi(1) = 1$).*
2. **(No Non-Constant Continuous Additive Homomorphism):** *There exists **NO** non-constant continuous group homomorphism $\psi : (\mathbb{Q}_p, +) \to (\mathbb{R}, +)$ (nor $\psi : (\mathbb{Z}_p, +) \to (\mathbb{R}, +)$).*

*Proof.*
(1) Let $\varphi : \mathbb{Z}_p \to \mathbb{R}$ (or $\mathbb{Q}_p \to \mathbb{R}$) be a nonzero ring homomorphism. Since $\varphi(1)^2 = \varphi(1)$ in the field $\mathbb{R}$ and $\varphi(1) = 0$ would force $\varphi(x) = \varphi(x)\varphi(1) = 0$ for all $x$, we must have $\varphi(1) = 1$, hence $\varphi(n) = n$ for every $n \in \mathbb{Z}$. Choose $k = 1$ if $p \ge 3$ and $k = 4$ if $p = 2$, so that $1 - kp < 0$ in $\mathbb{R}$, while $1 - kp \equiv 1 \pmod p$ (for odd $p$) or $1 - 4\cdot 2 = -7 \equiv 1 \pmod 8$ (for $p = 2$). By Hensel's Lemma, there exists $y \in \mathbb{Z}_p$ with $y^2 = 1 - kp$. Applying $\varphi$ yields the contradiction
$$0 \;\le\; \varphi(y)^2 \;=\; \varphi(y^2) \;=\; \varphi(1 - kp) \;=\; 1 - kp \;<\; 0 \quad \text{in } \mathbb{R}. \tag{1.1}$$
(2) Let $\psi : (\mathbb{Z}_p, +) \to (\mathbb{R}, +)$ be a continuous additive homomorphism. Since $\mathbb{Z}_p$ is compact, $\psi(\mathbb{Z}_p)$ is a compact additive subgroup of $\mathbb{R}$; the only compact subgroup of $(\mathbb{R}, +)$ is $\{0\}$ (equivalently, $p^n x \to 0$ in $\mathbb{Z}_p \implies p^n \psi(x) = \psi(p^n x) \to 0$ in $\mathbb{R} \implies \psi(x) = 0$). On $\mathbb{Q}_p = \bigcup_{k \ge 0} p^{-k}\mathbb{Z}_p$, for any $x \in p^{-k}\mathbb{Z}_p$ we have $p^k x \in \mathbb{Z}_p$, so $p^k \psi(x) = \psi(p^k x) = 0 \implies \psi(x) = 0$, hence $\psi \equiv 0$. $\blacksquare$

*Explicit Computer-Assisted Hensel Witnesses Mod $p^{40}$ (Check `1.1`):* Every negative target $1 - kp < 0$ is verified as an exact square $y^2 \equiv 1 - kp \pmod{p^{40}}$ via quadratic Hensel–Newton (noting the exact $p = 2$ precision jump $2^r \to 2^{2r - 2}$):

| Prime $p$ | Negative Witness $1 - kp < 0$ | Exact Hensel Square Root $y \in \mathbb{Z}_p$ (last $8$ base-$p$ digits, verified $y^2 \equiv 1 - kp \pmod{p^{40}}$) |
|:---:|:---:|---|
| $p = 2$ | $1 - 4\cdot 2 = -7$ | $y = \ldots\texttt{10110101}_2$ |
| $p = 3$ | $1 - 1\cdot 3 = -2$ | $y = \ldots\texttt{10200211}_3$ |
| $p = 5$ | $1 - 1\cdot 5 = -4$ | $y = \ldots\texttt{24032021}_5$ |
| $p = 7$ | $1 - 1\cdot 7 = -6$ | $y = \ldots\texttt{01140231}_7$ |
| $p = 11$ | $1 - 1\cdot 11 = -10$ | $y = \ldots\texttt{23688951}_{11}$ |

> *Remark (`[NULL]` Boundary Precision):* Theorem 1.1 leaves open ONLY two non-algebraic pathways: (i) discontinuous $\mathbb{Q}$-linear maps $\mathbb{Q}_p \to \mathbb{R}$ (Axiom-of-Choice Hamel bases, topologically pathological), and (ii) **continuous non-additive maps $\mathbb{Z}_p \to \mathbb{R}$**, whose exact canonical family is the unified generating-function bridge $\Phi_p(x; q)$ below!

---

### 1.2 Theorem 1.2: Exact Universal $(p - q)$ Carry-Defect Algebra & Berkovich $\mathcal{M}(\mathbb{Z})$ Continuous Norm Path

For any prime $p \ge 2$ and any $x = \sum_{k=0}^\infty a_k p^k \in \mathbb{Z}_p$ ($a_k \in \{0, \dots, p - 1\}$), define the **Unified $\Phi_p$ Bridge**:
$$\boxed{\;\Phi_p(x;\, q) \;:=\; \sum_{k=0}^\infty a_k q^k.\;} \tag{1.2}$$
Since $0 \le a_k \le p - 1$, $\Phi_p(x; q)$ converges absolutely and uniformly on compact subsets of $\{q \in \mathbb{C} : |q| < 1\}$ (the Archimedean real/complex branch, continuous in $x \in \mathbb{Z}_p$) AND converges $p$-adically on $\{q \in \mathbb{C}_p : |q|_p < 1\}$ — collapsing to the **exact $p$-adic identity** $\Phi_p(x; p) = x$ at $q = p$!

**Theorem 1.2 (Exact Universal $(p - q)$ Carry-Defect Identities, Linear Multiplication-Carry Bound, & Berkovich $\mathcal{M}(\mathbb{Z})$ Norm Path; `[PROVED (unconditional)]` + `[NUMERICAL]` + `[NULL]`, Checks `1.2–1.3`).**

1. **(Exact Universal Additive Carry-Defect Law & Full Generating-Function 2-Cocycle):** *Let $x = \sum_{k \ge 0} a_k p^k, y = \sum_{k \ge 0} b_k p^k \in \mathbb{Z}_p$, and let $c_k(x, y) \in \{0, 1\}$ be the exact positional addition carries ($c_{-1} = 0$, $a_k + b_k + c_{k-1} = s_k + p c_k$, so $c_0(x, y) = c_p(x, y)$ is Track 1's carry 2-cocycle) with generating function $C_p(x, y; q) := \sum_{k=0}^\infty c_k(x, y) q^k$. Then formally in $\mathbb{Z}[[q]]$, absolutely for EVERY $|q| < 1$ in $\mathbb{C}$, and $p$-adically for EVERY $|q|_p < 1$ in $\mathbb{C}_p$:*
   $$\boxed{\;\Phi_p(x + y;\, q) \;=\; \Phi_p(x;\, q) + \Phi_p(y;\, q) - (p - q)\, C_p(x, y;\, q),\;} \tag{1.3}$$
   *and the full generating function $C_p(\cdot, \cdot; q)$ obeys the **exact 2-cocycle identity** for ALL $x, y, z \in \mathbb{Z}_p$:*
   $$C_p(x, y;\, q) + C_p(x + y, z;\, q) \;=\; C_p(y, z;\, q) + C_p(x, y + z;\, q). \tag{1.4}$$

2. **(Exact Universal Multiplicative Carry-Defect Law & Linear Carry Bound):** *Let $x y = \sum_{k \ge 0} d_k p^k \in \mathbb{Z}_p$, and let $m_k(x, y) \in \mathbb{Z}_{\ge 0}$ be the exact positional multiplication carries ($m_{-1} = 0$, $\sum_{i+j=k} a_i b_j + m_{k-1} = d_k + p m_k$). Then for **EVERY** $k \ge 0$:*
   $$0 \;\le\; m_k(x, y) \;\le\; (k + 1)(p - 1) - 1, \tag{1.5}$$
   *so $M_p(x, y; q) := \sum_{k=0}^\infty m_k(x, y) q^k$ converges absolutely on $\{|q| < 1\}$ (and $p$-adically on $\{|q|_p < 1\}$) and satisfies the **exact Universal Multiplicative Carry-Defect Law**:*
   $$\boxed{\;\Phi_p(x y;\, q) \;=\; \Phi_p(x;\, q)\,\Phi_p(y;\, q) - (p - q)\, M_p(x, y;\, q).\;} \tag{1.6}$$

3. **(Four-Regime Unification — Certified to 163+ dps, Check `1.2`):** *Both (1.3) and (1.6) hold identically across ALL four $q$-regimes (`12` real test cases across $p \in \{2, 3, 5, 7\}$ with `800` $p$-adic digits + `4` $p$-adic mod-$p^{200}$ cases; `max_add_err = 6.455e-168`, `max_mul_err = 8.382e-164`, `max_coc_err = 0.0`):*
   - *Regime 1 — Cantor fractal ($q = 1/\lambda < 1/p$, certified at $q = \frac{1}{p+2}$):* $\Phi_p(\cdot; q) = \iota_{p, \lambda}$ is an injective bi-Hölder homeomorphism onto the Cantor ring $\mathcal{C}_{p, \lambda}$ of dimension $d_H = \frac{\ln p}{\ln \lambda} \in (0, 1)$ ([`fractal_continuous_dimension_arithmetics_5d.md`](file:///D:/Math/operator_theory/theorems/fractal_continuous_dimension_arithmetics_5d.md) Thm. 1.1).
   - *Regime 2 — Monna critical ($q = 1/p$):* $\Phi_p(\cdot; 1/p)$ is the continuous surjective Monna map onto $[0, \frac{p}{p-1}]$, finite-to-one ($2$-to-$1$ on $p$-adic rationals with finite tail).
   - *Regime 3 — Pisot / golden overlapping ($q = \phi^{-1} = \frac{\sqrt{5}-1}{2} \in (1/p, 1)$ for all primes $p \ge 2$):* continuous surjection with uncountable fibers, yet STILL governed by the exact same $(p - q)$ defect!
   - *Regime 4 — $p$-adic identity ($q = p \in \mathbb{Z}_p$):* the factor $(p - q) = 0$ annihilates BOTH $C_p$ and $M_p$ identically, restoring the exact ring identity $\Phi_p(x; p) = x$.

4. **(Berkovich $\mathcal{M}(\mathbb{Z})$ Continuous Norm Path & $t$-Deformed Ostrowski Product Formula — Check `1.3`):** *Inside the Berkovich spectrum $\mathcal{M}(\mathbb{Z})$ of bounded multiplicative seminorms on $\mathbb{Z}$, the family $\rho_{v, t}(n) := |n|_v^t$ ($t \in [0, 1]$, $v \in \{\infty, 2, 3, 5, \dots\}$) defines a continuous path of multiplicative norms uniting every $p$-adic norm $|n|_p$ ($t = 1$ on ray $p$) with the Archimedean norm $|n|_\infty$ ($t = 1$ on ray $\infty$) through the central **$\mathbb{F}_1$ trivial-norm hub** $\rho_0(n) = \mathbf{1}_{n \neq 0}$ at $t = 0$. For **ALL** $t \in [0, 1]$ and **ALL** $q \in \mathbb{Q}^\times$, the exact $t$-deformed Ostrowski product balance holds (`max_prod_err = 1.778e-161`):*
   $$\boxed{\;|q|_\infty^t \prod_{p \text{ prime}} |q|_p^t \;=\; 1 \qquad (\forall\, t \in [0, 1],\;\; \forall\, q \in \mathbb{Q}^\times).\;} \tag{1.7}$$
   *Honest `[NULL]` boundary:* While $|n|_p^t$ remains ultrametric for all $t \in (0, \infty)$, the Archimedean triangle inequality $|x + y|_\infty^t \le |x|_\infty^t + |y|_\infty^t$ holds **if and only if $t \in [0, 1]$** (breaking immediately for every $t > 1$, witnessed at $t = 1.5$ by $|1 + 1|_\infty^{1.5} = 2\sqrt{2} \approx 2.82843 > 2 = |1|_\infty^{1.5} + |1|_\infty^{1.5}$, Check `1.3`).*

*Proof.*
(1) Multiply $a_k + b_k + c_{k-1} = s_k + p c_k$ ($c_{-1} = 0$) by $q^k$ and sum over $k \ge 0$; since $\sum_{k=0}^\infty c_{k-1} q^k = q C_p(x, y; q)$ and all series converge absolutely for $|q| < 1$ (and $p$-adically for $|q|_p < 1$), we obtain $\Phi_p(x; q) + \Phi_p(y; q) + q C_p(x, y; q) = \Phi_p(x + y; q) + p C_p(x, y; q)$, proving (1.3). Expanding $\Phi_p((x+y)+z; q) = \Phi_p(x+(y+z); q)$ via (1.3) in $\mathbb{Z}[[q]]$ and cancelling the non-zero-divisor $(p - q)$ yields (1.4).
(2) We prove $m_k \le (k + 1)(p - 1) - 1$ by induction on $k \ge 0$: for $k = 0$, $p m_0 \le a_0 b_0 \le (p - 1)^2 < (p - 1)p \implies m_0 \le p - 2 = (0 + 1)(p - 1) - 1$. Assuming $m_{k-1} \le k(p - 1) - 1$,
$$p m_k \;\le\; \sum_{i+j=k} a_i b_j + m_{k-1} \;\le\; (k + 1)(p - 1)^2 + k(p - 1) - 1 \;=\; (k + 1)(p - 1) p - p \;=\; p\bigl[(k + 1)(p - 1) - 1\bigr],$$
so $m_k \le (k + 1)(p - 1) - 1$, proving (1.5). Because $m_k = O(k)$, $M_p(x, y; q)$ converges absolutely on $\{|q| < 1\}$; multiplying $\sum_{i+j=k} a_i b_j + m_{k-1} = d_k + p m_k$ by $q^k$, summing over $k \ge 0$, and applying Cauchy's product formula $\sum_{k \ge 0} (\sum_{i+j=k} a_i b_j) q^k = \Phi_p(x; q)\Phi_p(y; q)$ yields (1.6).
(4) Concavity of $u \mapsto u^t$ on $[0, \infty)$ for $t \in [0, 1]$ gives $(u + v)^t \le u^t + v^t$; for $t > 1$, strict convexity gives $(1 + 1)^t = 2^t > 2$. Raising $|q|_\infty \prod_p |q|_p = 1$ to the $t$-th power gives (1.7). $\blacksquare$

---

## Part II — Front 2: Simultaneous $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ Transcendence Engine (Ridout + LeVeque–Roth + Mahler + Adamczewski–Bugeaud)

Although no ring homomorphism connects $\mathbb{Q}_p$ and $\mathbb{R}$ (Theorem 1.1), the unified power series $\Phi_p(x; q)$ simultaneously evaluates a single digit sequence $(a_k)_{k \ge 0}$ at $q = p \in \mathbb{Q}_p$ and at algebraic real parameters $q \in (0, 1) \cap \overline{\mathbb{Q}}$! We now prove two sharp unconditional engines guaranteeing **simultaneous transcendence on BOTH sides of the bridge**.

### 2.1 Theorem 2.1: Simultaneous Lacunary & Newton-Doubling Transcendence Engine

Recall that for an algebraic number $q \in (0, 1) \cap \overline{\mathbb{Q}}$ of minimal polynomial $P(X) = a_D \prod_{i=1}^D (X - q_i) \in \mathbb{Z}[X]$, its **Mahler measure** is $M(q) := |a_D| \prod_{i=1}^D \max(1, |q_i|) = H_K(q)$ (the field height over $K = \mathbb{Q}(q)$). Note the key algebraic identity: for **EVERY Pisot number $\beta > 1$** (an algebraic integer all of whose other conjugates satisfy $|\beta_i| < 1$, including ALL integers $b \ge 2$ and the golden ratio $\phi$), the reciprocal polynomial $X^D P_\beta(X^{-1})$ has identical Mahler measure $M(\beta^{-1}) = M(\beta) = \beta = q^{-1}$, so $\frac{\log M(q)}{\log(1/q)} = 1$ identically!

**Theorem 2.1 (Simultaneous Lacunary & Newton-Doubling Transcendence Engine; `[PROVED (unconditional)]` + `[CITED]` Mahler 1929 / Roth 1955 / LeVeque 1956 / Ridout 1957, 1958 / Nishioka 1996 + `[NUMERICAL]`, Check `2.1`).**
*Let $p \ge 2$ be a prime, $(k_n)_{n \ge 0}$ a strictly increasing sequence of positive integers, and $a_{k_n} \in \{1, \dots, p - 1\}$ nonzero digits, defining $x := \sum_{n=0}^\infty a_{k_n} p^{k_n} \in \mathbb{Z}_p$ and $\Phi_p(x; q) := \sum_{n=0}^\infty a_{k_n} q^{k_n}$. Then:*

1. **(Quadratic Newton-Doubling Mahler Engine — $k_n = 2^n$, Periodic/Constant Digits):** *For constant nonzero digit $a \in \{1, \dots, p - 1\}$ (e.g. $a = 1$), $f(q) := \sum_{n=0}^\infty q^{2^n}$ satisfies the exact Mahler functional equation $f(q) = q + f(q^2)$ (certified to `R_err = 0.0` at 260 dps across $q \in \{\frac{1}{2}, \frac{1}{3}, \frac{1}{5}, \frac{1}{7}, \phi^{-1}, \frac{2}{3}\}$ and exact mod $p^{256}$ in $\mathbb{Q}_p$ for $p \in \{2, 3, 5, 7\}$) and is **SIMULTANEOUSLY TRANSCENDENTAL** at $q = p \in \mathbb{Q}_p$ AND at **EVERY** algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ (`[CITED]` Mahler 1929, Nishioka 1996)!*

2. **(Super-Quadratic Arbitrary-Digit Engine — $\limsup_{n\to\infty} k_{n+1}/k_n > 2$, e.g. $k_n = 3^n$):** *For **ARBITRARY** nonzero digits $a_{k_n} \in \{1, \dots, p - 1\}$ (not necessarily periodic or Mahler!), if $\mu := \limsup_{n\to\infty} k_{n+1}/k_n > 2$, then $\Phi_p(x; q)$ is **SIMULTANEOUSLY UNCONDITIONALLY TRANSCENDENTAL**:*
   - *at $q = p$ in $\mathbb{Q}_p$ ($x \in \mathbb{Z}_p \cap \mathbb{T}_p$, via Ridout 1958 with $\mu > 2 > 1$),*
   - *at $q = 1/b$ in $\mathbb{R}$ for **EVERY** integer $b \ge 2$ (including Monna $q = 1/p$ and integer Cantor $q = 1/\lambda$, via Ridout 1957),*
   - *at $q = \beta^{-1}$ in $\mathbb{R}$ for **EVERY Pisot number $\beta > 1$** (including the golden overlapping twin $q = \phi^{-1}$, where $2 \frac{\log M(\phi^{-1})}{\log \phi} = \mathbf{2.000000} < \mu$, via LeVeque–Roth 1956), AND*
   - *at **EVERY** algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ satisfying the sharp LeVeque–Roth Mahler-measure threshold*
     $$\boxed{\;\limsup_{n\to\infty} \frac{k_{n+1}}{k_n} \;>\; 2\,\frac{\log M(q)}{\log(1/q)}.\;} \tag{2.1}$$
   *(Honest precision note: For non-Pisot algebraic $q$ such as $q = \frac{2}{3}$ where $M(\frac{2}{3}) = 3 \implies 2\frac{\log 3}{\log(3/2)} \approx \mathbf{5.4190} > 3$, arbitrary-digit $k_n = 3^n$ lies below the direct LeVeque–Roth threshold (2.1), whereas periodic-digit $k_n = 3^n$ is STILL transcendental at $q = \frac{2}{3}$ by Mahler's theorem on $g(q) = q + g(q^3)$!)*

3. **(Liouville Universal Arbitrary-Digit Engine — $\limsup_{n\to\infty} k_{n+1}/k_n = \infty$, e.g. $k_n = n!$):** *For **ARBITRARY** nonzero digits $a_{k_n} \in \{1, \dots, p - 1\}$, $\Phi_p(x; q)$ exceeds (2.1) for **EVERY** algebraic $q$ simultaneously, hence is **UNCONDITIONALLY TRANSCENDENTAL** at $q = p \in \mathbb{Q}_p$ AND at **EVERY** algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ (including all Cantor, Monna, Pisot, and non-Pisot twins such as $q = \frac{2}{3}$, verified at $N = 4$ with exact effective exponent $5.0$ in Check `2.1`)!*

*Proof.*
(1) $f(z) = \sum_{n=0}^\infty z^{2^n}$ has natural boundary $|z| = 1$, hence is transcendental over $\mathbb{Q}(z)$ (an algebraic function has only finitely many branch points!). Since $f(z) = z + f(z^2)$ is a $2$-Mahler equation with no nonzero poles in the open unit disk, Mahler (1929, 1930) / Nishioka (1996) (`[CITED]`) yields transcendence of $f(\alpha)$ for every nonzero $\alpha \in \overline{\mathbb{Q}}$ in $\{0 < |\alpha| < 1\} \subset \mathbb{C}$ and in $\{0 < |\alpha|_p < 1\} \subset \mathbb{C}_p$ (in particular $\alpha = p$).
(2)–(3) At $q = p \in \mathbb{Q}_p$, the integer truncations $r_N = \sum_{n=0}^N a_{k_n} p^{k_n} \in \mathbb{Z}_{>0}$ satisfy $r_N < p^{k_N + 1}$ and exact $p$-adic error $|x - r_N|_p = p^{-k_{N+1}} < (p / r_N)^{k_{N+1}/k_N}$. Since $x$ is not rational (non-periodic digits), Ridout's $p$-adic Theorem (`[CITED]` 1958, with fixed denominator $v = 1 \implies$ threshold $1 + \varepsilon$) forces $x \in \mathbb{T}_p$ whenever $\limsup k_{n+1}/k_n > 1$.
For any algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ with $K = \mathbb{Q}(q)$ of degree $D$, the truncations $\alpha_N := \sum_{n=0}^N a_{k_n} q^{k_n} \in K$ satisfy $|\alpha_N|_v \le (N + 1)(p - 1)\max(1, |q|_v)^{k_N}$ at $v \mid \infty$ and $|\alpha_N|_v \le \max(1, |q|_v)^{k_N}$ at $v \nmid \infty$, so their field height obeys $H_K(\alpha_N) = \prod_v \max(1, |\alpha_N|_v)^{n_v} \le \bigl((N + 1)(p - 1)\bigr)^D M(q)^{k_N}$. Meanwhile,
$$0 \;<\; \bigl|\Phi_p(x;\, q) - \alpha_N\bigr| \;=\; \sum_{n = N+1}^\infty a_{k_n} q^{k_n} \;\le\; \frac{p - 1}{1 - q}\, q^{k_{N+1}}.$$
Whenever (2.1) holds, choosing $\varepsilon > 0$ with $(2 + \varepsilon)\frac{\log M(q)}{\log(1/q)} < \limsup \frac{k_{n+1}}{k_n}$ produces infinitely many $N$ with $0 < |\Phi_p(x; q) - \alpha_N| < H_K(\alpha_N)^{-2 - \varepsilon}$, contradicting LeVeque's number-field Roth Theorem (`[CITED]` LeVeque 1956) if $\Phi_p(x; q) \in \overline{\mathbb{Q}}$! For Pisot $q = \beta^{-1}$, $M(q) = M(\beta) = \beta = q^{-1}$, reducing (2.1) to $\limsup k_{n+1}/k_n > 2$; for $\limsup k_{n+1}/k_n = \infty$, (2.1) holds for EVERY $q \in (0, 1) \cap \overline{\mathbb{Q}}$. $\blacksquare$

---

### 2.2 Theorem 2.2: Simultaneous Automatic, Sturmian, & Track-1 Carry-Transducer Transcendence

**Theorem 2.2 (Simultaneous Automatic, Sturmian, & Exact Mahler Carry-Cocycle Transcendence; `[PROVED (unconditional)]` + `[CITED]` Mahler 1929 / Adamczewski–Bugeaud 2007 / Bugeaud 2013 / Allouche–Shallit 2003 + `[PROVED (computer-assisted)]`, Checks `2.2–2.3`).**

1. **(Thue–Morse Simultaneous Transcendence Across ALL Algebraic $q$):** *Let $(t_k)_{k \ge 0} \in \{0, 1\}^{\mathbb{N}}$ be the Thue–Morse sequence ($t_{2n} = t_n$, $t_{2n+1} = 1 - t_n$). Its generating function $f_{\mathrm{TM}}(q) := \sum_{k=0}^\infty t_k q^k$ satisfies the **EXACT $2$-Mahler functional equation** (certified to `R_err = 2.834e-194` across $q \in \{\frac{1}{2}, \frac{1}{3}, \phi^{-1}, \frac{2}{3}\}$ and exact mod $2^{256}$ in $\mathbb{Q}_2$):*
   $$\boxed{\;f_{\mathrm{TM}}(q) \;=\; (1 - q)\, f_{\mathrm{TM}}(q^2) + \frac{q}{1 - q^2},\;} \tag{2.2}$$
   *with exact Brlek block complexity $p_{\mathrm{TM}}(1 \dots 12) = [2, 4, 6, 10, 12, 16, 20, 22, 24, 28, 32, 36] \le \frac{10}{3} n$. Hence $x_{\mathrm{TM}} = \sum_{k=0}^\infty t_k 2^k \in \mathbb{Z}_2$ AND $\Phi_2(x_{\mathrm{TM}}; q) \in \mathbb{R}$ are **SIMULTANEOUSLY UNCONDITIONALLY TRANSCENDENTAL** at $q = 2 \in \mathbb{Q}_2$ and at **EVERY** algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ (both by Mahler 1929 / Nishioka 1996 AND at $q = 1/b$, $b \ge 2$, by Adamczewski–Bugeaud 2007 & Bugeaud 2013)!*

2. **(Fibonacci / Sturmian Minimal-Complexity Simultaneous Transcendence):** *Let $(s_k)_{k \ge 0}$ be the Fibonacci Sturmian word generated by $0 \mapsto 01, 1 \mapsto 0$ (equivalently $s_k = \lfloor (k + 2)/\phi^2 \rfloor - \lfloor (k + 1)/\phi^2 \rfloor$, verified on `5,000/5,000` indices in Check `2.2`), with exact minimal non-periodic complexity $p_{\mathrm{Fib}}(n) = n + 1$ ($n = 1 \dots 12$). Then $x_{\mathrm{Fib}} = \sum_{k=0}^\infty s_k p^k \in \mathbb{Z}_p$ (every prime $p \ge 2$) AND $\Phi_p(x_{\mathrm{Fib}}; 1/b) \in \mathbb{R}$ (every integer $b \ge 2$) are **SIMULTANEOUSLY UNCONDITIONALLY TRANSCENDENTAL** (`[CITED]` Adamczewski–Bugeaud 2007, Bugeaud 2013)!*

3. **(Track 1 Bounded-State Carry-Transducer Output — Exact Mahler Carry Discovery):** *Feeding any pair of $d$-automatic (in particular automatic + periodic rational) $p$-adic inputs $(x, y)$ into Track 1's minimal 2-state carry transducer produces a **$d$-automatic** carry sequence $c_k(x, y)$ (`[CITED]` Allouche–Shallit 2003); whenever $c_k(x, y)$ is not ultimately periodic, BOTH $\sum c_k p^k \in \mathbb{Z}_p$ AND $C_p(x, y; 1/b) \in \mathbb{R}$ ($\forall b \ge 2$) are **simultaneously unconditionally transcendental**! Moreover, for $p = 2$, $x = x_{\mathrm{TM}}$, and $y = -\frac{1}{3} = \sum_{m=0}^\infty 2^{2m} \in \mathbb{Z}_2$, the carry sequence solves an exact closed-form identity (proved unconditionally below and verified on `4,000/4,000` digits, `R_err = 0.0`, Check `2.3`):*
   $$\boxed{\;c_{2m}\!\left(x_{\mathrm{TM}}, -\frac{1}{3}\right) \;=\; t_m, \qquad c_{2m+1}\!\left(x_{\mathrm{TM}}, -\frac{1}{3}\right) \;=\; 0 \quad \Longrightarrow \quad C_2\!\left(x_{\mathrm{TM}}, -\frac{1}{3};\, q\right) \;\equiv\; f_{\mathrm{TM}}(q^2),\;} \tag{2.3}$$
   *making the carry 2-cocycle generating function ITSELF an exact Mahler function transcendental at $q = 2 \in \mathbb{Q}_2$ AND at EVERY algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$! For a genuinely non-resetting 2-state carry witness, $y = -\frac{1}{5} = (1, 1, 0, 0)^\omega \in \mathbb{Z}_2$ yields a non-periodic $2$-automatic carry sequence $c_k(x_{\mathrm{TM}}, -\frac{1}{5})$ with finite $2$-kernel of size `6` and linear complexity $p(1 \dots 8) = [2, 4, 6, 8, 10, 12, 16, 19]$ (Check `2.3`), simultaneously transcendental in $\mathbb{Q}_2$ and $\mathbb{R}$ ($\forall q = 1/b$)!*

*Proof.*
(1) Splitting $f_{\mathrm{TM}}(q) = \sum_{n \ge 0} t_{2n} q^{2n} + \sum_{n \ge 0} t_{2n+1} q^{2n+1} = \sum_{n \ge 0} t_n q^{2n} + q \sum_{n \ge 0} (1 - t_n) q^{2n} = (1 - q) f_{\mathrm{TM}}(q^2) + \frac{q}{1 - q^2}$ proves (2.2). Since $(t_k)$ is overlap-free and non-periodic, $f_{\mathrm{TM}}(q)$ is non-rational (and by Mahler 1929 / Nishioka 1996, transcendental over $\mathbb{Q}(q)$ because its only possible algebraic relation under $q \mapsto q^2$ forces rationality), yielding simultaneous transcendence at $q = 2$ and every $q \in (0, 1) \cap \overline{\mathbb{Q}}$.
(2) Immediate from Adamczewski–Bugeaud (2007) and Bugeaud (2013) (`[CITED]`).
(3) For $x = x_{\mathrm{TM}}$ and $y = -\frac{1}{3} = (1, 0, 1, 0, \dots)_2$, we prove $c_{2m-1} = 0$ and $c_{2m} = t_m$ by induction on $m \ge 0$: base $c_{-1} = 0$. Given $c_{2m-1} = 0$, at $k = 2m$ we have $a_{2m} = t_{2m} = t_m$ and $b_{2m} = 1$, so $a_{2m} + b_{2m} + c_{2m-1} = t_m + 1$, giving $c_{2m} = \lfloor (t_m + 1)/2 \rfloor = t_m$. At $k = 2m + 1$ we have $a_{2m+1} = t_{2m+1} = 1 - t_m$ and $b_{2m+1} = 0$, so $a_{2m+1} + b_{2m+1} + c_{2m} = (1 - t_m) + 0 + t_m = 1 < 2$, giving $c_{2m+1} = \mathbf{0}$ identically! Summing $\sum_{k \ge 0} c_k q^k = \sum_{m \ge 0} t_m q^{2m} = f_{\mathrm{TM}}(q^2)$ proves (2.3). $\blacksquare$

---

## Part III — Front 3: Carry-Entropy Diagnostic & the $p$-Adic $W_{m, p}$ Schanuel Staircase

Why can we prove simultaneous $\mathbb{Q}_p \leftrightarrow \mathbb{R}$ transcendence for Thue–Morse, Sturmian, and lacunary sequences, yet NOT for $\Phi_7(\sqrt{2}; 1/7)$ or $\Phi_5(W_{1, 5}(5); 1/5)$? Front 3 pins down the exact quantitative **carry-entropy wall** and builds the exact $p$-adic mirror of our Archimedean $W_n$ Schanuel Staircase.

### 3.1 Theorem 3.1: Exact Markov Self-Addition Carry Entropy Rate & High-Order Carry-Entropy Diagnostic

**Theorem 3.1 (Exact Markov Self-Addition Carry Entropy Rate & Quantitative Complexity Chasm; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` + `[OPEN]`, Check `3.1`).**

1. **(Exact Self-Addition Carry Markov Equilibrium — `[PROVED (unconditional)]`):** *Let $X = \sum_{k=0}^\infty A_k p^k \in \mathbb{Z}_p$ be a random $p$-adic integer with i.i.d. uniform digits $A_k \sim \mathrm{Unif}\{0, \dots, p - 1\}$ (Haar measure $\mu_p$ on $\mathbb{Z}_p$). Then the self-addition carry sequence $C_k := c_k(X, X) \in \{0, 1\}$ ($2 A_k + C_{k-1} = S_k + p C_k$) is a homogeneous $2$-state Markov chain:*
   - *For $p = 2$: $C_k = A_k$ identically (i.i.d. $\mathrm{Bernoulli}(1/2)$, entropy rate $h_{\mathrm{Markov}}(2) = 1$ bit/digit).*
   - *For every odd prime $p \ge 3$: the transition matrix is **symmetric**,*
     $$P(C_k = 1 \mid C_{k-1} = 0) \;=\; P(C_k = 0 \mid C_{k-1} = 1) \;=\; \frac{p - 1}{2p}, \qquad P(C_k = C_{k-1}) \;=\; \frac{p + 1}{2p}, \tag{3.1}$$
     *with exact unique stationary distribution $(\frac{1}{2}, \frac{1}{2})$, exact 1-step marginal entropy $H_1(C) = 1$ bit, and exact Shannon–Markov carry entropy rate*
     $$\boxed{\;h_{\mathrm{Markov}}(p) \;=\; h_2\!\left(\frac{p + 1}{2p}\right) \qquad \bigl(h_{\mathrm{Markov}}(5) = 0.97095,\;\; h_{\mathrm{Markov}}(7) = 0.98523\bigr).\;} \tag{3.2}$$

2. **(Exact 2,000/1,000-Digit Carry-Entropy Audit — Table 3.1, Check `3.1`):** *Computing `2,000` exact $p$-adic digits via quadratic Hensel–Newton for $-\frac{1}{3} \in \mathbb{Z}_5$, $\sqrt{2} \in \mathbb{Z}_7$ ($x^2 \equiv 2 \pmod{7^{2000}}$), $i \in \mathbb{Z}_5$ ($x^2 \equiv -1 \pmod{5^{2000}}$), $\omega \in \mathbb{Z}_7$ ($x^2 + x + 1 \equiv 0 \pmod{7^{2000}}$), and `1,000` exact $5$-adic digits for $W_{1, 5}(5)$ ($w\exp_5(w) \equiv 5 \pmod{5^{1000}}$) and $\exp_5(5)$ ($\log_5(\exp_5(5)) \equiv 5 \pmod{5^{1000}}$), and contrasting against $x_{\mathrm{TM}}, x_{\mathrm{Fib}} \in \mathbb{Z}_2$ exposes a **razor-sharp complexity chasm**:*

#### Table 3.1 — Exact High-Order $p$-Adic Digit & Self-Addition Carry-Entropy Audit (Check `3.1`)

| Constant & Type | Digits $N$ | $\frac{H_1}{\log_2 p}$ | $\frac{H_2}{\log_2 p}$ | Subword Complexity $p(1 \dots 6)$ | Norm. LZ76 $c_{\mathrm{LZ}}\frac{\log_p N}{N}$ | Carry $H_1(c)$ | Carry Rate $h_c$ | Exact $h_{\mathrm{Markov}}(p)$ | Bridge $\Phi_p(x; 1/p)$ Status |
|---|---:|---:|---:|---|---:|---:|---:|---:|---|
| $-\frac{1}{3} \in \mathbb{Z}_5$ *(rational)* | `2,000` | `0.4307` | `0.2153` | `[2, 2, 2, 2, 2, 2]` | **`0.0071`** | `1.0000` | **`0.0000`** | `0.9710` | Rational (`[PROVED]`) |
| $x_{\mathrm{TM}} \in \mathbb{Z}_2$ *(2-auto)* | `2,000` | `1.0000` | `0.9591` | `[2, 4, 6, 10, 12, 16]` | **`0.1151`** | `1.0000` | `0.9181` | `1.0000` | **Sim. Transc.** (`[PROVED]`) |
| $x_{\mathrm{Fib}} \in \mathbb{Z}_2$ *(Sturmian)* | `2,000` | `0.9594` | `0.7762` | `[2, 3, 4, 5, 6, 7]` | **`0.0877`** | `0.9594` | `0.5930` | `1.0000` | **Sim. Transc.** (`[PROVED]`) |
| $\sqrt{2} \in \mathbb{Z}_7$ *(alg. irrat.)* | `2,000` | **`0.9995`** | **`0.9976`** | `[7, 49, 339, 1367, 1881, 1981]` | **`0.9531`** | `1.0000` | **`0.9811`** | `0.9852` | **`[OPEN]`** *(normality/transc.)* |
| $i \in \mathbb{Z}_5$ *(alg. irrat.)* | `2,000` | **`0.9995`** | **`0.9986`** | `[5, 25, 125, 605, 1482, 1876]` | **`0.9800`** | `0.9985` | **`0.9740`** | `0.9710` | **`[OPEN]`** *(normality/transc.)* |
| $\omega \in \mathbb{Z}_7$ *(alg. irrat.)* | `2,000` | **`0.9995`** | **`0.9970`** | `[7, 49, 343, 1353, 1875, 1973]` | **`0.9511`** | `0.9999` | **`0.9857`** | `0.9852` | **`[OPEN]`** *(normality/transc.)* |
| $W_{1, 5}(5) \in \mathbb{Z}_5$ *(transc.)* | `1,000` | **`0.9987`** | **`0.9957`** | `[5, 25, 125, 500, 840, 968]` | **`0.9872`** | `0.9941` | **`0.9655`** | `0.9710` | **`[OPEN]`** *($W_{1,5}(5) \in \mathbb{T}_5$ PROVED!)* |
| $\exp_5(5) \in \mathbb{Z}_5$ *(transc.)* | `1,000` | **`0.9993`** | **`0.9968`** | `[5, 25, 125, 494, 848, 966]` | **`0.9786`** | `0.9994` | **`0.9772`** | `0.9710` | **`[OPEN]`** *($\exp_5(5) \in \mathbb{T}_5$ PROVED!)* |

> *Honest Epistemic Boundary (`[OPEN]`):* All five non-automatic arithmetic constants ($\sqrt{2}, i, \omega, W_{1, 5}(5), \exp_5(5)$) saturate normalized Shannon entropy ($\ge 0.9987$), normalized Lempel–Ziv complexity (`0.9511–0.9872`, vs. `0.0071–0.1151` in the low-complexity zone!), and the exact Markov carry-entropy rate $h_2(\frac{p+1}{2p})$ to within `< 0.006`. Because Subspace-Theorem / Mahler transcendence methods require **low subword complexity** ($p(L) = O(L)$) or **strong lacunarity**, proving Borel normality OR transcendence of the real Monna/Cantor twins $\Phi_7(\sqrt{2}; 1/7), \Phi_5(W_{1,5}(5); 1/5), \Phi_5(\exp_5(5); 1/5)$ remains strictly **`[OPEN]`**!

*Proof of (1).*
For odd $p$, if $C_{k-1} = 0$, $C_k = 1 \iff 2 A_k \ge p \iff A_k \in \{\frac{p+1}{2}, \dots, p-1\}$ (probability $\frac{p-1}{2p}$); if $C_{k-1} = 1$, $C_k = 0 \iff 2 A_k + 1 < p \iff A_k \in \{0, \dots, \frac{p-3}{2}\}$ (probability $\frac{p-1}{2p}$). Symmetry yields $\pi = (\frac{1}{2}, \frac{1}{2})$ and $h_{\mathrm{Markov}}(p) = \sum_{i=0}^1 \pi_i H(C_k \mid C_{k-1} = i) = h_2(\frac{p+1}{2p})$. $\blacksquare$

---

### 3.2 Theorem 3.2: Universal $p$-Adic $W_{m, p}$ Newton Polygons, Hensel–Newton Locking, & Exact $p$-Adic Schanuel Staircase

Let $r_p := p^{-1/(p-1)}$ and $\mathcal{D}_p := \{z \in \mathbb{C}_p : |z|_p < r_p\} = \{z \in \mathbb{C}_p : v_p(z) > \frac{1}{p-1}\}$ be the exact convergence disk of $\exp_p(z) = \sum_{n=0}^\infty \frac{z^n}{n!}$. Mirroring [`schanuel_step3_mixed_abelian_disjunctions_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step3_mixed_abelian_disjunctions_5d.md) Theorem 2.2, define the iterated $p$-adic Lambert tower inductively on $\mathcal{D}_p$:
$$E_{0, p}(t) := 1, \qquad N_{0, p}(t) := t, \qquad E_{m, p}(t) := \exp_p\!\bigl(N_{m-1, p}(t)\bigr), \qquad N_{m, p}(t) := t\, E_{m, p}(t) = t \exp_p\!\bigl(N_{m-1, p}(t)\bigr) \quad (m \ge 1). \tag{3.3}$$
Let **$\mathrm{Sch}_{m, p}$ ($p$-Adic $m$-Point Schanuel Conjecture)** denote the statement: *for every $m$-tuple of $\mathbb{Q}$-linearly independent $z_1, \dots, z_m \in \mathcal{D}_p$, $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(z_1, \dots, z_m, \exp_p(z_1), \dots, \exp_p(z_m)) \ge m$.* Note that **$\mathrm{Sch}_{1, p}$ is UNCONDITIONALLY PROVED** (`[CITED]` Mahler 1935 $p$-adic Hermite–Lindemann Theorem), whereas $\mathrm{Sch}_{m, p}$ for $m \ge 2$ is strictly **`[OPEN]`**.

**Theorem 3.2 (Universal $p$-Adic $W_{m, p}$ Newton Polygons, Unconditional Transcendence of $W_{1, p}$ & $\operatorname{artanh}_p$, & Exact $p$-Adic Schanuel Staircase $n_{\min, p}(W_{m, p}(\alpha)) = m$; `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Mahler 1935 + `[NULL]`, Checks `3.2–3.3`).**

1. **(Universal Exact Newton Polygon & Unique Root Locking for ALL Depths $m \ge 1$ — `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `3.2`):**
   *For **EVERY** depth $m \ge 1$ and **EVERY** prime $p \ge 2$, the power series $N_{m, p}(t) = t + \sum_{k=2}^\infty a_{m, k} t^k \in \mathbb{Q}[[t]]$ obeys the universal coefficient valuation floor*
   $$\boxed{\;v_p(a_{m, k}) \;\ge\; -\frac{k - 2}{p - 1} \;>\; -\frac{k - 1}{p - 1} \qquad (\forall\, k \ge 2,\;\; \forall\, m \ge 1).\;} \tag{3.4}$$
   *Consequently, for **EVERY** $\alpha \in \mathcal{D}_p \setminus \{0\}$ ($v_p(\alpha) > \frac{1}{p-1}$), the Newton polygon $\mathrm{NP}(N_{m, p}(t) - \alpha)$ has a **UNIQUE segment of slope $< -\frac{1}{p-1}$**, namely the length-$1$ edge from $(0, v_p(\alpha))$ to $(1, 0)$ of slope $-v_p(\alpha)$, while every remaining segment has slope strictly $> -\frac{1}{p-1}$ (min slope margin `+0.02381` certified symbolically across $p \in \{3, 5, 7\}, m \in \{1, 2, 3\}, k \le 20$ in Check `3.2`)! Hence $N_{m, p}(t) = \alpha$ possesses a **UNIQUE simple root $t = W_{m, p}(\alpha) \in \mathcal{D}_p$**, obeying $v_p(W_{m, p}(\alpha)) = v_p(\alpha)$ and $|N'_{m, p}(t)|_p = 1$ on $\mathcal{D}_p$ (so quadratic Hensel–Newton doubles $p$-adic precision at every step — locked exact mod $p^{64}$ for all $9$ pairs $(p, m) \in \{3, 5, 7\} \times \{1, 2, 3\}$ at $\alpha = p$, Check `3.2`!)*

2. **(Unconditional $p$-Adic Transcendence of $W_{1, p}(\alpha)$ & $\operatorname{artanh}_p(\alpha)$ — `[PROVED (unconditional)]` + `[CITED]` Mahler 1935):**
   *For **EVERY** prime $p \ge 2$ and **EVERY** nonzero algebraic $\alpha \in \overline{\mathbb{Q}} \cap \mathcal{D}_p$ ($0 < |\alpha|_p < p^{-1/(p-1)}$):*
   $$\boxed{\;W_{1, p}(\alpha) \;\in\; \mathbb{T}_p, \qquad \operatorname{artanh}_p(\alpha) \;=\; \frac{1}{2}\log_p\!\left(\frac{1 + \alpha}{1 - \alpha}\right) \;\in\; \mathbb{T}_p \qquad (\text{UNCONDITIONAL!}).\;} \tag{3.5}$$
   *(Verified exact mod $p^{64}$ via $\exp_p(2\operatorname{artanh}_p(p)) \equiv \frac{1 + p}{1 - p} \pmod{p^{64}}$ for $p = 3, 5, 7$ in Check `3.2`!)*

3. **(Exact $p$-Adic Schanuel Monotonicity & Infinite $W_{m, p}(\alpha)$ Staircase $n_{\min, p}(W_{m, p}(\alpha)) = m$ — `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[NULL]`, Check `3.3`):**
   - *(a) Unconditional Monotonicity ($\mathrm{Sch}_{m, p} \implies \mathrm{Sch}_{k, p}$ for all $1 \le k \le m$):* Adjoining $m - k$ algebraic elements $u_j = p^2 \sqrt{1 + p^2 \ell_j} \in \overline{\mathbb{Q}} \cap \mathcal{D}_p$ (for distinct primes $\ell_j$, each existing in $\mathbb{Z}_p$ by Hensel's Lemma — certified mod $p^{20}$ for `12/12` pairs in Check `3.3` — and $\mathbb{Q}$-linearly independent by Besicovitch's theorem) adds at most $m - k$ to $\operatorname{trdeg}_{\mathbb{Q}}$, proving $\mathrm{Sch}_{m, p} \implies \mathrm{Sch}_{k, p}$ in 3 lines!
   - *(b) Conditional Sufficiency (`[PROVED (conditional)]`; unconditional at $m = 1$):* For EVERY $m \ge 1$ and EVERY nonzero algebraic $\alpha \in \overline{\mathbb{Q}} \cap \mathcal{D}_p$, **$\mathrm{Sch}_{m, p}$ implies $W_{m, p}(\alpha) \in \mathbb{T}_p$**!
   - *(c) Exact Algebraic Sharpness $n_{\min, p}(W_{m, p}(\alpha)) = m$ (`[PROVED (unconditional)]` + `[NULL]`, Check `3.3`):* Because minimal non-rotundity of the characteristic-$0$ atypical subvariety $V_{W_m, t} := \{z_1 = t,\; z_j = t w_{j-1}\;(2 \le j \le m),\; w_m = \alpha/t\} \subset \mathbb{G}_a^m \times \mathbb{G}_m^m$ is a purely algebraic Jacobian-rank invariant ($\operatorname{rank} J_M \ge k$ for all $1 \le k \le m - 1$ and all full-row-rank $M \in \mathrm{Mat}_{k \times m}(\mathbb{Z})$, certified symbolically in `SymPy` across `138` matrices for $m = 2, 3, 4$ in Check `3.3`!), NO lower rung $\mathrm{Sch}_{m-1, p}$ can deduce $W_{m, p}(\alpha) \in \mathbb{T}_p$ from purely exponential-algebraic Schanuel axioms!

| Depth $m$ | Target $W_{m, p}(\alpha)$ ($\alpha \in \overline{\mathbb{Q}} \cap \mathcal{D}_p \setminus \{0\}$) | Exact Minimal $p$-Adic Rung | Status | Mod-$p^6$ Digits of $W_{m, p}(p)$ ($p = 3, 5, 7$, Verified Mod $p^{64}$) |
|:---:|---|:---:|---|---|
| $m = 1$ | $W_{1, p}(\alpha)$ ($t\exp_p(t) = \alpha$) & $\operatorname{artanh}_p(\alpha)$ | **$\mathrm{Sch}_{1, p}$** *(Mahler 1935!)* | **`[PROVED (unconditional)]`** | $p=3$: $[0,1,2,0,0,0]$, $p=5$: $[0,1,4,3,1,1]$, $p=7$: $[0,1,6,4,5,2]$ |
| $m = 2$ | $W_{2, p}(\alpha)$ ($t\exp_p(t\exp_p(t)) = \alpha$) | **$\mathrm{Sch}_{2, p}$** ($n_{\min, p} = 2$) | **`[PROVED (conditional)]`** | $p=3$: $[0,1,2,2,2,1]$, $p=5$: $[0,1,4,2,2,3]$, $p=7$: $[0,1,6,3,5,3]$ |
| $m = 3$ | $W_{3, p}(\alpha)$ ($N_{3, p}(t) = \alpha$) | **$\mathrm{Sch}_{3, p}$** ($n_{\min, p} = 3$) | **`[PROVED (conditional)]`** | $p=3$: $[0,1,2,2,1,1]$, $p=5$: $[0,1,4,2,1,4]$, $p=7$: $[0,1,6,3,4,3]$ |
| General $m$ | $W_{m, p}(\alpha)$ ($N_{m, p}(t) = \alpha$) | **$\mathrm{Sch}_{m, p}$** ($n_{\min, p} = m$) | **`[PROVED (conditional)]` + `[NULL]`** | Unique root in $\mathcal{D}_p$ by universal Newton polygon (3.4) |

*Proof.*
(1) Induct on $m \ge 0$ to prove $N_{m, p}(t) = t + \sum_{k \ge 2} a_{m, k} t^k$ satisfies $v_p(a_{m, k}) \ge -\frac{k - 1}{p - 1}$ for all $k \ge 1$ (with $a_{m, 1} = 1$, and even $v_p(a_{m, k}) \ge -\frac{k - 2}{p - 1}$ for $m \ge 1, k \ge 2$!). For $m = 0$, $N_{0, p}(t) = t$ holds trivially. Given $g(t) = N_{m-1, p}(t) = \sum_{j \ge 1} b_j t^j$ with $v_p(b_j) \ge -\frac{j - 1}{p - 1}$ for all $j \ge 1$, the $t^n$ coefficient ($n \ge 1$) of $E_{m, p}(t) = \exp_p(g(t)) = 1 + \sum_{r \ge 1} \frac{g(t)^r}{r!}$ is a sum of terms $\frac{1}{r!} b_{j_1} \cdots b_{j_r}$ with $j_1 + \dots + j_r = n$ ($r \ge 1$). Since Legendre's formula gives $v_p(r!) = \frac{r - s_p(r)}{p - 1}$ with $s_p(r) \ge 1$, EVERY term obeys
$$v_p\!\left(\frac{b_{j_1}\cdots b_{j_r}}{r!}\right) \;\ge\; -\frac{r - s_p(r)}{p - 1} - \sum_{i=1}^r \frac{j_i - 1}{p - 1} \;=\; -\frac{n - s_p(r)}{p - 1} \;\ge\; -\frac{n - 1}{p - 1}.$$
Multiplying by $t$ shifts $n \mapsto k = n + 1$, so $a_{m, k}$ ($k \ge 2$) is the $t^{k-1}$ coefficient of $E_{m, p}(t)$ and satisfies $v_p(a_{m, k}) \ge -\frac{k - 2}{p - 1}$ — proving (3.4) for ALL $m \ge 1$! Hence for every $k \ge 2$, the slope from $(1, 0)$ to $(k, v_p(a_{m, k}))$ is $\frac{v_p(a_{m, k})}{k - 1} \ge -\frac{k - 2}{(k - 1)(p - 1)} > -\frac{1}{p - 1} > -v_p(\alpha)$, so the unique Newton-polygon segment of slope $< -\frac{1}{p - 1}$ is $(0, v_p(\alpha)) \to (1, 0)$ of horizontal length $1$, yielding a unique simple root $W_{m, p}(\alpha) \in \mathcal{D}_p$ of valuation $v_p(\alpha)$ by the $p$-adic Weierstrass Preparation Theorem.
(2) If $w = W_{1, p}(\alpha) \in \overline{\mathbb{Q}}$, then $w \in \overline{\mathbb{Q}} \cap \mathcal{D}_p \setminus \{0\}$ and $\exp_p(w) = \alpha / w \in \overline{\mathbb{Q}}^\times$, contradicting Mahler (1935) (`[CITED]`). Similarly, for $\alpha \in \overline{\mathbb{Q}} \cap \mathcal{D}_p \setminus \{0\}$, $v_p(\frac{1+\alpha}{1-\alpha} - 1) = v_p(\frac{2\alpha}{1-\alpha}) = v_p(2) + v_p(\alpha) > \frac{1}{p-1}$, so $2\operatorname{artanh}_p(\alpha) = \log_p(\frac{1+\alpha}{1-\alpha}) \in \mathcal{D}_p \setminus \{0\}$ satisfies $\exp_p(2\operatorname{artanh}_p(\alpha)) = \frac{1+\alpha}{1-\alpha} \in \overline{\mathbb{Q}}^\times$, again contradicting Mahler (1935) if $\operatorname{artanh}_p(\alpha) \in \overline{\mathbb{Q}}$.
(3) For (3a), given $\mathbb{Q}$-independent $z_1, \dots, z_k \in \mathcal{D}_p$, choose $m - k$ elements $u_j = p^2 \sqrt{1 + p^2 \ell_j} \in \overline{\mathbb{Q}} \cap \mathcal{D}_p$ ($\ell_j$ distinct primes, avoiding the finite-dimensional $\mathbb{Q}$-span of $z_1, \dots, z_k$). Since each $u_j \in \overline{\mathbb{Q}}$, adjoining $(u_j, \exp_p(u_j))$ raises $\operatorname{trdeg}_{\mathbb{Q}}$ by at most $1$, so $\mathrm{Sch}_{m, p}$ forces $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(z_1, \dots, z_k, \exp_p(z_1), \dots, \exp_p(z_k)) + (m - k) \ge m$. (3b)–(3c) follow word-for-word from [`schanuel_step3_mixed_abelian_disjunctions_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_step3_mixed_abelian_disjunctions_5d.md) Theorem 2.2(1). $\blacksquare$

---

## Part IV — Front 4: Rank-$2$ Rational Base $\beta = \frac{3}{2}$, Collatz/Mahler $3/2$ Link, & Avizienis $O(1)$ Parallel Addition

We now move from prime bases $p$ to the simplest **non-integer rational base** $\beta = \frac{3}{2}$ (rank-$2$ in $\mathbb{Q}^\times$, coupling primes $2$ and $3$ simultaneously!), unifying Track 1's $[T_2, S_3]$ Collatz algebra with Akiyama–Frougny–Sakarovitch base-$\frac{3}{2}$ numeration and operator-first redundant carry-free addition.

### 4.1 Theorem 4.1: AFS Base-$\frac{3}{2}$ Arithmetic, Exact Algebraic Collatz Shift Bridge, Myhill–Nerode Non-Regularity, & Mahler $3/2$ Audit

For any $n \in \mathbb{Z}_{\ge 0}$, define the **Akiyama–Frougny–Sakarovitch (AFS)** digit recurrence:
$$n_0 := n, \qquad d_k := (2 n_k) \bmod 3 \in \{0, 1, 2\}, \qquad n_{k+1} := \frac{2 n_k - d_k}{3} = \left\lfloor \frac{2 n_k}{3} \right\rfloor =: T_{3/2}(n_k). \tag{4.1}$$
Write $\operatorname{repr}_{3/2}(n) := (d_{L-1}, \dots, d_1, d_0) \in \{0, 1, 2\}^*$ (most-significant digit first, with $\operatorname{repr}_{3/2}(0) = \varepsilon$), and let $\mathcal{L}_{3/2} := \{\operatorname{repr}_{3/2}(n) : n \in \mathbb{Z}_{\ge 0}\} \subset \{0, 1, 2\}^*$ be the base-$\frac{3}{2}$ language.

**Theorem 4.1 (AFS Base-$\frac{3}{2}$ Uniqueness, Exact Algebraic Collatz Shift Bridge, 5-Line Myhill–Nerode Non-Regularity, & Mahler $3/2$ Audit; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` AFS 2008 / Mahler 1968 / Flatto–Lagarias–Pollington 1995 + `[NUMERICAL]` + `[OPEN]`, Checks `4.1–4.3`).**

1. **(Exact Unique Termination & Reconstruction — Certified on ALL $n \in \{0, \dots, 10{,}000\}$, Check `4.1`):** *Every $n \in \mathbb{Z}_{\ge 0}$ admits a **UNIQUE** finite representation $\operatorname{repr}_{3/2}(n) = (d_{L-1}, \dots, d_0)$ with $d_k \in \{0, 1, 2\}$ and no leading zero (in fact $d_{L-1} = \mathbf{2}$ for EVERY $n \ge 1$!) satisfying*
   $$\boxed{\;n \;=\; \sum_{k=0}^{L-1} \frac{d_k}{2}\left(\frac{3}{2}\right)^k \quad \Longleftrightarrow \quad 2n \;=\; \sum_{k=0}^{L-1} d_k\left(\frac{3}{2}\right)^k.\;} \tag{4.2}$$
   *(100% unique termination, injectivity, MSB $= 2$, and exact `Fraction` reconstruction certified on ALL `10,001` integers $n = 0 \dots 10{,}000$!)*

2. **(Exact Algebraic Collatz Shift Bridge Linking Track 1's $T_2, S_2, T_3, S_3$ to Base-$\frac{3}{2}$ — `[PROVED (unconditional)]`, Check `4.1`):**
   *Let $S_{3/2}(m) := \frac{3}{2} m$, let $T_{3/2}(n) := \lfloor \frac{2n}{3} \rfloor$, and define the parity-constrained base-$\frac{3}{2}$ digit-insertion operators $I_{3/2, a}(m) := \frac{3m + a}{2}$ ($a \in \{0, 1, 2\}$, integral iff $a \equiv D_2(m) \pmod 2$). Then for **EVERY** $n, m \in \mathbb{Z}_{\ge 0}$:*
   - *Track 1 composition law:* $T_{3/2}(n) = T_3(S_2(n)) = 2 T_3(n) + [T_3, S_2](n) = 2 T_3(n) + \lfloor 2 D_3(n)/3 \rfloor$.
   - *Even-branch shift:* For every even $m = 2k$, $S_{3/2}(2k) = I_{3/2, 0}(2k) = 3k$ **appends trailing digit `0`** to $\operatorname{repr}_{3/2}(2k)$ (for $k \ge 1$), and $T_{3/2}(S_{3/2}(2k)) = 2k$.
   - *Odd-branch Collatz exact digit-`1` shift:* For **EVERY** odd $m = 2k + 1$, the accelerated Collatz map $C(m) = \frac{3m + 1}{2} = S_{3/2}(m) + \frac{1}{2}$ adds the exact half-digit $\frac{1}{2}$ needed to preserve integrality and **LITERALLY APPENDS THE BASE-$\frac{3}{2}$ DIGIT `1`**:
     $$\boxed{\;C(2k + 1) \;=\; I_{3/2,\, 1}(2k + 1) \;=\; \frac{3(2k + 1) + 1}{2}, \qquad \operatorname{repr}_{3/2}\bigl(C(2k + 1)\bigr) \;=\; \operatorname{repr}_{3/2}(2k + 1) \cdot \texttt{"1"}, \qquad T_{3/2}\bigl(C(2k + 1)\bigr) \;=\; 2k + 1!\;} \tag{4.3}$$
   *(Verified exhaustively on all `5,000` odd integers and `5,001` even integers in $\{0, \dots, 10{,}000\}$!)*

3. **(5-Line Unconditional Myhill–Nerode Non-Regularity & Exact Exponential Class Count — Check `4.2`):**
   *Every pair of distinct valid prefixes $w_1 \neq w_2 \in \mathcal{L}_{3/2} \setminus \{\varepsilon\}$ (representing distinct integers $v(w_1) \neq v(w_2)$) is **Myhill–Nerode inequivalent**, separated by an explicit constructive suffix $u \in \{0, 1, 2\}^*$ of **EXACT minimal length $v_2(v(w_1) - v(w_2)) + 1$**! Consequently, the number of Myhill–Nerode equivalence classes of prefix length $\le L$ equals the total number of valid words $|\mathcal{L}_{3/2}^{\le L}|$ and grows exponentially as $\Theta((3/2)^L)$, proving $\mathcal{L}_{3/2}$ is **NOT finite-state regular** (`[CITED]` AFS 2008)! Exhaustively certified up to $L = 12$:*
   - *Exact word counts $|\mathcal{L}_{3/2}^L|$ ($L = 1 \dots 12$):* `[1, 1, 2, 3, 4, 6, 9, 14, 21, 31, 47, 70]`, total = **`209`** distinct Myhill–Nerode classes, with `c_12 / c_11 = 70 / 47 = 1.4894` ($\to 3/2$)!
   - *Exhaustive pairwise separation:* ALL $\binom{209}{2} = \mathbf{21{,}736}$ pairs separated with exact suffix length $v_2(v_1 - v_2) + 1 \le 8$ (`0` failures, Check `4.2`)!

4. **(Mahler $3/2$-Problem $Z$-Number Discrepancy Audit — 250 dps, `[NUMERICAL]` + `[OPEN]`, Check `4.3`):**
   *Recall that $\xi > 0$ is a Mahler **$Z$-number** (`[CITED]` Mahler 1968) iff $\{(3/2)^k \xi\} \in [0, 1/2)$ for all $k \ge 0$ (equivalently, $\xi_k = \lfloor (3/2)^k \xi \rfloor$ obeys the base-$\frac{3}{2}$ recurrence $2\xi_{k+1} = 3\xi_k + a_k$ with restricted binary digits $a_k \in \{0, 1\}$!). Evaluating $\{(3/2)^k \xi\}$ at 250 dps over $k = 0 \dots 200$ yields:*

| Constant $\xi$ | $\min_{0 \le k \le 200} \{(3/2)^k \xi\}$ | $\max_{0 \le k \le 200} \{(3/2)^k \xi\}$ | Spread ($\ge \frac{1}{3}$, FLP 1995) | Fraction in $[0, \frac{1}{2})$ | Star Discrepancy $D_{201}^*$ |
|---|---:|---:|---:|---:|---:|
| $1$ | `0.000000` | `0.995501` | `0.9955` | `0.5025` | `0.0316` |
| $\sqrt{2}$ | `0.002908` | `0.997910` | `0.9950` | `0.4876` | `0.0690` |
| $\pi$ | `0.019515` | `0.991905` | `0.9724` | `0.4577` | `0.0817` |
| $e$ | `0.000039` | `0.990776` | `0.9907` | `0.5124` | `0.0403` |
| $\phi$ | `0.003543` | `0.980396` | `0.9769` | `0.4925` | `0.0446` |
| $\ln 2$ | `0.001083` | `0.998824` | `0.9977` | `0.4925` | `0.0597` |

   *Strict Epistemic Caveat (`[OPEN]`):* While all 6 tested constants strongly violate the $Z$-number bound (`max >= 0.9804 >> 0.5`) and exhibit empirical equidistribution ($D_{201}^* \le 0.0817$), **Mahler's $3/2$ $Z$-number conjecture** (non-existence of ANY $Z$-number $\xi > 0$) and density/equidistribution of $\{(3/2)^k\}$ remain strictly **`[OPEN]`**!

*Proof.*
(1) Whenever $n_k \ge 1$, $n_{k+1} = \lfloor 2 n_k / 3 \rfloor \le \frac{2}{3} n_k < n_k$, guaranteeing finite termination at $n_L = 0$ with last nonzero iterate $n_{L-1} = 1 \implies d_{L-1} = 2\cdot 1 \bmod 3 = 2$. Iterating $n_k = \frac{d_k}{2} + \frac{3}{2} n_{k+1}$ gives (4.2). For uniqueness, if $\sum_{k=0}^{L-1} d_k (3/2)^k = \sum_{k=0}^{L'-1} d'_k (3/2)^k$, multiplying by $2^{\max(L, L')}$ gives $2^{\max(L,L')} d_0 \equiv 2^{\max(L,L')} d'_0 \pmod 3 \implies d_0 = d'_0$, and induction on $n_1 = n'_1$ finishes uniqueness.
(2) Direct check: for odd $m = 2k+1$, $2 C(m) = 3m + 1 \equiv 1 \pmod 3$, so $d_0(C(m)) = 1$ and $T_{3/2}(C(m)) = (3m + 1 - 1)/3 = m$, proving (4.3).
(3) Let $n = v(w_1) \neq m = v(w_2)$ with $k := v_2(n - m) \ge 0$. Induct on $k$: if $k = 0$, $n$ and $m$ have opposite parity, so appending `"0"` is valid for the even one and invalid for the odd one (length $1 = k + 1$). If $k \ge 1$, $n \equiv m \pmod 2$; picking $a := n \bmod 2 \in \{0, 1\}$ gives $n' = \frac{3n + a}{2}$ and $m' = \frac{3m + a}{2}$ with $v_2(n' - m') = v_2(\frac{3(n - m)}{2}) = k - 1$. By induction, a length-$k$ suffix $u'$ separates $n'$ from $m'$, so $u = a u'$ of length $k + 1$ separates $w_1$ from $w_2$ (and no shorter suffix can separate them since $n \equiv m \pmod{2^k}$ forces identical parity for the first $k$ digit-appending steps!). $\blacksquare$

---

### 4.2 Theorem 4.2: Operator-First Indeterminance $\to$ Avizienis $O(1)$ Carry-Free Parallel Addition

In standard non-redundant base $b$ ($\mathcal{D}_b = \{0, \dots, b - 1\}$), the evaluation map $\Phi_b : \mathcal{D}_b^N \to \mathbb{Z}$ is injective ($\ker \Phi_b = \{0\}$), which **forces** worst-case carry chains of length $N$ (witnessed by $(1, \dots, 1)_2 + (1, 0, \dots, 0)_2$ rippling through all $N = 100$ digits, Check `4.4`). Enlarging the digit set creates a nontrivial representation kernel $\ker(\Phi_b) \neq \{0\}$ — **operator-first indeterminance** — whose local rewrite dipoles $(0, +1) \leftrightarrow (+b, -1)$ absorb incoming carries locally and collapse addition depth from $O(N)$ to **$O(1)$**!

**Theorem 4.2 (Indeterminance-Driven Avizienis $O(1)$ Carry-Free Parallel Addition; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Avizienis 1961 + `[NULL]`, Check `4.4`).**

1. **(Signed-Binary $b = 2$, $\mathcal{D}_{\mathrm{SB}} = \{-1, 0, +1\}$ — Exact 2-Stage $O(1)$ Carry-Free Parallel Adder):**
   *Let $x = (x_0, \dots, x_{N-1}), y = (y_0, \dots, y_{N-1}) \in \{-1, 0, +1\}^N$, set $z_k := x_k + y_k \in \{-2, -1, 0, +1, +2\}$, and define the 1-neighbor non-negative indicator $p_{k-1} := \mathbf{1}_{z_{k-1} \ge 1}$ (with $p_{-1} := 0$). Executing in **two constant-time parallel stages**:*
   - *Stage 1 (parallel across all $k = 0, \dots, N - 1$):*
     $$(t_{k+1},\, w_k) \;:=\; \begin{cases} (+1, 0) & z_k = +2, \\ (+1, -1) & z_k = +1,\; p_{k-1} = 1, \\ (0, +1) & z_k = +1,\; p_{k-1} = 0, \\ (0, 0) & z_k = 0, \\ (0, -1) & z_k = -1,\; p_{k-1} = 1, \\ (-1, +1) & z_k = -1,\; p_{k-1} = 0, \\ (-1, 0) & z_k = -2, \end{cases} \tag{4.4}$$
   - *Stage 2 (parallel across all $k = 0, \dots, N$, with $t_0 = w_N = 0$):* $s_k := w_k + t_k$.

   *Then for **EVERY** word length $N \ge 1$ and **EVERY** pair $(x, y) \in \{-1, 0, +1\}^{2N}$:*
   $$\boxed{\;s_k \in \{-1, 0, +1\} \;\;(\forall\, k), \qquad \sum_{k=0}^N s_k 2^k \;=\; \sum_{k=0}^{N-1} x_k 2^k + \sum_{k=0}^{N-1} y_k 2^k, \qquad \mathrm{max\_carry\_chain} \;=\; 1 \;\;\bigl(\text{depth } O(1)\bigr)!\;} \tag{4.5}$$

2. **(Zero-Lookahead General Base $b \ge 3$ Avizienis Parallel Adder):** *For every integer base $b \ge 3$ and symmetric redundant digit set $\mathcal{D}_{b, a} := \{-a, \dots, a\}$ with $a = \lfloor b/2 \rfloor + 1 \le b - 1$ (e.g. $b = 3, a = 2$ and $b = 10, a = 6$), Stage 1 decomposes $z_k = x_k + y_k = b t_{k+1} + w_k$ with $t_{k+1} \in \{-1, 0, +1\}$ and $|w_k| \le a - 1$ with **ZERO neighbor lookahead**, and Stage 2 computes $s_k = w_k + t_k \in [-a, a]$ with **ZERO overflow** and `max_carry_chain = 1`!*

3. **(Exhaustive Certification Across $N = 1 \dots 8$, 100-Digit Words, & Bases $b = 3, 10$ — Check `4.4`):**
   - *Signed-binary explicit pairs ($N = 1 \dots 5$):* ALL `66,429` pairs (`0` overflows, `0` value mismatches).
   - *Signed-binary exhaustive sum vectors ($N = 1 \dots 8$):* Because (4.4) depends on $(x, y)$ strictly through $z = x + y \in \{-2..2\}^N$, exhausting ALL $5^N$ sum vectors (`488,280` vectors across $N = 1 \dots 8$) certifies **100% of ALL $3^{16} = 43{,}046{,}721$ signed-binary pairs at $N = 8$** (`0` overflows, `0` mismatches)!
   - *Large-word & multi-base stress tests:* `10,000` random 100-digit signed-binary pairs, plus `10,000` random 50-digit pairs each for $(b, a) = (3, 2)$ and $(10, 6)$ — **`0` overflows, exact big-int reconstruction, `max_carry_chain = 1`** vs. `[NULL]` non-redundant binary ripple chain $= \mathbf{100}$!

*Proof.*
(1) Inspection of all 7 rows of (4.4) verifies TWO invariants simultaneously: (i) $2 t_{k+1} + w_k = z_k = x_k + y_k$ identically, so telescoping yields $\sum_{k=0}^N s_k 2^k = \sum_{k=0}^{N-1} (w_k + 2 t_{k+1}) 2^k = \Phi_2(x) + \Phi_2(y)$; and (ii) whenever $p_k = 1$ ($z_k \ge 1$), $t_{k+1} \in \{0, +1\}$, while whenever $p_k = 0$ ($z_k \le 0$), $t_{k+1} \in \{-1, 0\}$. Consequently, at position $k$: if $p_{k-1} = 1$, incoming $t_k \in \{0, +1\}$ while (4.4) forces $w_k \in \{-1, 0\} \implies s_k = w_k + t_k \in \{-1, 0, +1\}$; if $p_{k-1} = 0$, incoming $t_k \in \{-1, 0\}$ while (4.4) forces $w_k \in \{0, +1\} \implies s_k = w_k + t_k \in \{-1, 0, +1\}$. Carry transfer $t_k$ moves strictly 1 digit ($k - 1 \to k$) and terminates at Stage 2.
(2) Since $a = \lfloor b/2 \rfloor + 1$ satisfies $b - a \le a - 1$ and $2a - b \le a - 1$ (as $a \le b - 1$), mapping $z_k \ge a \mapsto (1, z_k - b)$, $z_k \le -a \mapsto (-1, z_k + b)$, and $|z_k| \le a - 1 \mapsto (0, z_k)$ guarantees $|w_k| \le a - 1$, hence $|s_k| = |w_k + t_k| \le a$ with zero second-stage carry. $\blacksquare$

---

## Part V — Verification Ledger & Consolidated Honest `[NULL]` / `[OPEN]` Atlas

### 5.1 Complete Verification Ledger ([`verify_phi_pq_simultaneous_transcendence_base32_5d.py`](file:///D:/Math/operator_theory/scratch/verify_phi_pq_simultaneous_transcendence_base32_5d.py))

Executed under strict 4-CPU-thread cap (`OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4`): **13 / 13 checks PASSED, 0 FAILED in $6.57\,\mathrm{s}$, exit code `0`**.

| Check | Front & Theorem | Precision / Exhaustiveness | Certified Headline Metric | Status |
|---|---|---|---|---|
| **1.1** | Front 1 · Thm. 1.1 (Ring `[NULL]` Wall) | Exact mod $p^{40}$ ($p = 2, 3, 5, 7, 11$) | `5/5` explicit Hensel $\sqrt{1 - kp < 0}$ mod $p^{40}$ | **PASS** |
| **1.2** | Front 1 · Thm. 1.2 (Universal $(p - q)$ Laws) | 175 dps (`800` digits) + mod $p^{200}$ | `max_add_err = 6.455e-168`, `max_mul_err = 8.382e-164`, `max_coc_err = 0.0` | **PASS** |
| **1.3** | Front 1 · Thm. 1.2 (Berkovich $\mathcal{M}(\mathbb{Z})$) | 160 dps ($t \in [0, 1]$) | `max_prod_err = 1.778e-161`, $\mathbb{F}_1$ hub $t=0$, `[NULL]` $2^{1.5} = 2.828 > 2$ | **PASS** |
| **2.1** | Front 2 · Thm. 2.1 (Lacunary $2^n, 3^n, n!$) | 260 dps + mod $p^{256}$ | `2^n R_err = 0.0`; `3^n eff_exp in [2.954, 3.000]`; `thresh(phi^-1)=2.0` vs `5.419` | **PASS** |
| **2.2** | Front 2 · Thm. 2.2 (TM & Fib Sturmian) | 260 dps + mod $2^{256}$ + `10,000` dig | `TM R_err = 2.834e-194`; exact Brlek $p_{\mathrm{TM}}(1..12)$; `5,000/5,000` Beatty $p_{\mathrm{Fib}} = n+1$ | **PASS** |
| **2.3** | Front 2 · Thm. 2.2 (Track 1 Carry Output) | 260 dps + `4,000` digits | $C_2(x_{\mathrm{TM}}, -\frac{1}{3}; q) \equiv f_{\mathrm{TM}}(q^2)$ (`R_err = 0.0`); $C_2(x_{\mathrm{TM}}, -\frac{1}{5})$ `2`-kernel `6` | **PASS** |
| **3.1** | Front 3 · Thm. 3.1 (Carry-Entropy Audit) | Exact mod $p^{2000}$ & $5^{1000}$ | `LZ_norm`: `0.007–0.115` (proved zone) vs `0.951–0.987` (full-entropy `[OPEN]`); Markov carry `< 0.006` | **PASS** |
| **3.2** | Front 3 · Thm. 3.2 (Newton Polygons & Lock) | Symbolic `SymPy` + exact mod $p^{64}$ | NP margin `+0.02381`; all `9` $W_{m,p}(p)$ + `3` $\operatorname{artanh}_p(p)$ exact mod $p^{64}$ | **PASS** |
| **3.3** | Front 3 · Thm. 3.2 ($p$-Adic Staircase) | Mod $p^{20}$ + exact `SymPy` | `12/12` Hensel monotonicity roots; `138` matrices $V_{W_m, t}$ minimal non-rotund ($m=2,3,4$) | **PASS** |
| **4.1** | Front 4 · Thm. 4.1 (AFS Base-$\frac{3}{2}$ & Collatz) | Exact `Fraction` ($n = 0..10{,}000$) | `10,001/10,001` unique; $C(2k+1) \equiv I_{3/2, 1}(2k+1)$ appends `'1'` on all `5,000` odd $n$ | **PASS** |
| **4.2** | Front 4 · Thm. 4.1 (Myhill–Nerode $\mathcal{L}_{3/2}$) | Exhaustive ($L = 1 \dots 12$) | `209` distinct classes (`[1,1,2,3,4,6,9,14,21,31,47,70]`), all `21,736` pairs separated | **PASS** |
| **4.3** | Front 4 · Thm. 4.1 (Mahler $3/2$ Audit) | 250 dps ($k = 0 \dots 200$) | All 6 constants `max >= 0.9804 >> 0.5`, FLP spread `>= 0.9724 >> 1/3`, $D_{201}^* \le 0.0817$ | **PASS** |
| **4.4** | Front 4 · Thm. 4.2 (Avizienis $O(1)$ Add) | Exhaustive $N=1..8$ + `100`-dig + $b=3,10$ | `66,429` explicit + `488,280` sum-vecs (100% of `43,046,721` $N=8$ pairs), `0` ovf, chain `1` vs `100` | **PASS** |

### 5.2 Consolidated Honest `[NULL]` Obstructions & `[OPEN]` Frontier Atlas

1. **`[NULL]` Ring-Homomorphism & Continuous-Additive Wall (Thm. 1.1):** No nonzero ring homomorphism $\mathbb{Z}_p \to \mathbb{R}$ or $\mathbb{Q}_p \to \mathbb{R}$ (even discontinuous) and no non-constant continuous additive map $\mathbb{Q}_p \to \mathbb{R}$ exists; bridging $\mathbb{Q}_p$ and $\mathbb{R}$ continuously forces nonzero $(p - q)$ carry defects $C_p, M_p$.
2. **`[NULL]` Archimedean Berkovich Norm Breakdown for $t > 1$ (Thm. 1.2(4)):** $|x + y|_\infty^t \le |x|_\infty^t + |y|_\infty^t$ fails immediately for every $t > 1$ ($2^{1.5} > 2$), confining the global Berkovich product balance to $t \in [0, 1]$.
3. **`[NULL]` Non-Pisot LeVeque–Roth Threshold & Non-Redundant Ripple Lower Bound (Thm. 2.1(2), Thm. 4.2):** Arbitrary-digit $k_n = 3^n$ sits below the direct LeVeque–Roth Mahler-measure threshold at non-Pisot $q = \frac{2}{3}$ (`5.4190 > 3`), while non-redundant binary addition ($\ker \Phi_2 = \{0\}$) suffers forced worst-case carry chains of length $N$.
4. **`[NULL]` / `[OPEN]` Minimal $p$-Adic Schanuel Levels (Thm. 3.2(3)):** While $W_{1, p}(\alpha), \operatorname{artanh}_p(\alpha) \in \mathbb{T}_p$ are **unconditionally proved** (Mahler 1935), $\mathrm{Sch}_{m, p}$ for $m \ge 2$ is strictly **`[OPEN]`**, and minimal non-rotundity of $V_{W_m, t}$ proves $n_{\min, p}(W_{m, p}(\alpha)) = m$ (`[NULL]` insufficiency of $\mathrm{Sch}_{m-1, p}$).
5. **`[OPEN]` Borel-Normality / High-Entropy Bridge Frontier (Thm. 3.1):** Proving Borel normality OR transcendence of the real Monna/Cantor twins $\Phi_7(\sqrt{2}; 1/7)$, $\Phi_5(i; 1/5)$, $\Phi_7(\omega; 1/7)$, $\Phi_5(W_{1, 5}(5); 1/5)$, and $\Phi_5(\exp_5(5); 1/5)$ remains strictly **`[OPEN]`** beyond the low-complexity Subspace/Mahler wall.
6. **`[OPEN]` Mahler's $3/2$-Problem & Positive-Integer Collatz Conjecture (Thm. 4.1):** Exact AFS base-$\frac{3}{2}$ uniqueness, Myhill–Nerode non-regularity, and the algebraic odd-Collatz digit-`1` shift $C(2k+1) = I_{3/2, 1}(2k+1)$ are unconditionally proved, whereas **Mahler's $Z$-number conjecture**, density of $\{(3/2)^k\}$, and the **positive-integer Collatz conjecture** remain strictly **`[OPEN]`**.
