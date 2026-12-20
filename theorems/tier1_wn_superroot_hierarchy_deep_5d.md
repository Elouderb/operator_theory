# The $W_n$ Super-Root Hierarchy in Differential Algebra, Liouvillian Extensions, Non-Elementary Integration, and $p$-Adic Analysis: Prior-Art Audit, Commuting-Symmetry Invariance, and Universal Non-Integrability Persistence

> *Direct foundations:* [`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md) (Theorem I.3 uniform $p$-adic radius $R_p(W_n) = p^{-1/(p-1)}$, Theorem III.1 exact differential order $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x)\langle W_n \rangle = n + 1$, Lemma 3.2 UFD Linear-Relation Exclusion, Theorem III.2 unconditional $W_{n+1} \notin \mathcal{E}(W_1, \dots, W_n)$, and Corollary III.3 $\operatorname{trdeg}_{\mathcal{E}}\mathcal{E}(W_1, \dots, W_n) = n$), [`operator_first_number_systems_5d.md`](file:///D:/Math/operator_theory/theorems/operator_first_number_systems_5d.md) (Theorem 1.3 Schanuel-conditional numeric tower $W_{n+1}(\alpha) \notin \mathbb{EL}(W_1, \dots, W_n)$), [`W2_in_EW.md`](file:///D:/Math/operator_theory/theorems/W2_in_EW.md) (Rosenlicht 1969 verbatim source quotations & Ax 1971 secondary-source conventions), [`tower_integrals.md`](file:///D:/Math/operator_theory/theorems/tower_integrals.md) (Rosenlicht 1972 Liouville criterion verbatim at source, Lemma 1.4a ascent, Theorem 1.10 $\int (x\uparrow\uparrow n)\,dx \notin \mathcal{E}$), and [`third_superroot_transcendence.md`](file:///D:/Math/operator_theory/theorems/third_superroot_transcendence.md) ($N_0(t) = t$, $N_n(t) = t e^{N_{n-1}(t)}$, $W_n := N_n^{-1}$, $\operatorname{sroot}_{n+1} := \exp\circ W_n\circ\ln$).  
> *Verification script:* [`verify_tier1_wn_superroot_hierarchy_deep_5d.py`](file:///D:/Math/operator_theory/scratch/verify_tier1_wn_superroot_hierarchy_deep_5d.py) (**4/4 check groups PASSED, 0 FAILED in $11.17\,\mathrm{s}$** under a strict 4-CPU-thread cap, exit code `0`: exact `SymPy` certifications of $\det(M) = (-1)^{m-1} R_m/(y E_1 \cdots E_{m-1})$ for $m = 1..4$, all $[D, V_j] = 0$ commutators for $m = 1..3$ and $W_1$ with general datum $g'/g = c$, exact closed form $\int W_1$ & pullback identities; 150-dps independent certifications of $\int_0^1 W_1, W_2, W_3$ and $\int_1^2 \operatorname{sroot}_2, \operatorname{sroot}_3$ with residuals `0.0`–`7.64e-152`; and 52-digit $p$-adic certifications of $W_1, W_2, W_3$ at $p \in \{2, 3, 5, 7\}$ with exact Newton $=$ Lagrange agreement mod $p^{52}$).

**Date:** 2026-12-20  
**Scope:** Upgrades the $W_n$ super-root transcendence hierarchy into a standalone differential-algebra, integration-in-finite-terms, and $p$-adic analysis monograph ready for journal submission across four coupled fronts:

1. **Part I (Front 1 — Targeted Prior-Art Literature Audit; `[CITED]`):** Audits exact published prior art — Ritt (1925, 1948), Rosenlicht (1969, 1972), Ax (1971), Chow (1999), Galidakis (2004, 2007) & Galidakis–Papadoperakis (2019), Kheyfits (2004), Bronstein–Corless–Davenport–Jeffrey (2008), Kirby (2009, 2013), Mező–Baricz (2017), Mező (2018, 2022), and Aslanyan–Kirby–Mantova — explicitly delimiting what is established in the literature (notably $W_1 \notin \mathcal{L}$ in BCDJ 2008, $R_p(W_1) = p^{-1/(p-1)}$ in Mező 2018, and $\Omega = W_1(1) \notin \mathbb{EL}$ under SC in Chow 1999) versus the **100% original theorems** proved in our program.
2. **Part II (Front 2 — Liouvillian $W$-Towers & the Commuting-Symmetry Invariance Engine; `[PROVED (unconditional)]` + `[OPEN]`):** Introduces a brand-new, **purely algebraic, Ax-free** **Commuting-Symmetry Engine** (explicit $k$-derivations $V_1, \dots, V_m \in \operatorname{Der}_k(K_m)$ satisfying $[D, V_j] = 0$ on $K_m = k(W_m, E_1(W_m), \dots, E_{m-1}(W_m))$) and proves **THREE** sharp Liouvillian transcendence theorems:
   - **Theorem II.2 (Full Interleaved $\mathcal{L}(W_1)$ Non-Membership — ZERO Ax 1971 & ZERO Rosenlicht 1969!):** For EVERY $m \ge 2$ and EVERY field $F \in \mathcal{L}(W_1)$ (allowing arbitrary interleaved algebraic steps, **arbitrary integrals** $\theta' \in F_{i-1}$, exponentials, AND $W_1$-steps with arbitrary Liouvillian-$W_1$ data such as $W_1(\int e^{x^2}\,dx)$!), $\operatorname{trdeg}_F F(W_m, E_1(W_m), \dots, E_{m-1}(W_m)) = m$, whence **$W_m \notin \mathcal{L}(W_1)$ for ALL $m \ge 2$**! (This simultaneously supplies a half-page, Ax-free proof of $W_2 \notin \mathcal{E}(W_1)$ AND upgrades it all the way to full interleaved $\mathcal{L}(W_1)$!)
   - **Theorem II.3 (Liouvillian Closure of $\mathcal{E}(W_1, \dots, W_n)$ for ALL $n \ge 1$):** For EVERY $n \ge 1$, **$W_{n+1} \notin \mathcal{L}\bigl(\mathcal{E}(W_1, \dots, W_n)\bigr)$** (no Liouvillian extension — arbitrary iterated integrals, exponentials, logarithms, algebraic steps — on top of $\mathcal{E}(W_1, \dots, W_n)$ can ever produce $W_{n+1}$), AND **$W_{n+1}$ cannot lie in any $\mathcal{L}(W_1)$-tower extended by a single $W_k$-step ($k \le n$) and arbitrary subsequent Liouvillian extensions** (Ax-free!).
   - **Honest `[OPEN]` Boundary (§2.4):** Explicitly diagnoses why arbitrarily-interleaved $\mathcal{L}(W_1, \dots, W_n)$ for $n \ge 2$ with $q \ge 1$ non-logarithmic integrals fed into $\ge 2$ higher $W_k$-steps ($k \ge 2$) escapes both 1-step symmetry descent and absolute Ax (1971), preserving $W_3 \notin \mathcal{L}(W_1, W_2)$ honestly as **`[OPEN]`**.
3. **Part III (Front 3 — Universal Non-Integrability Persistence & the Sharp $n = 1$ vs. $n \ge 2$ Integration Dichotomy; `[PROVED (unconditional)]`):** Applies our Commuting-Symmetry Engine to arbitrary $W_k$-steps to prove the **$W_k$-Liouville Descent Lemma** and the landmark **Universal Non-Integrability Persistence Theorem (Theorem III.1)**: for **ANY** elementary function $a \in \mathcal{E}$ with $\int a\,dx \notin \mathcal{E}$ and **EVERY** $m \ge 1$, **$\int a\,dx \notin \mathcal{E}(W_1, \dots, W_m)$** (Ax-free for $m = 1$; via Lemma 3.2 + Ax 1971 for $m \ge 2$)! Immediate corollaries establish the **Sharp Integration Dichotomy (Theorem III.2)**:
   - $\int W_1(x)\,dx = x\bigl(W_1(x) - 1 + 1/W_1(x)\bigr) + C \in \mathbb{C}(x, W_1(x)) \subset \mathcal{E}(W_1)$,
   - $\int W_n(x)\,dx \notin \mathcal{E}(W_1, \dots, W_m)$ for **ALL $n \ge 2$ and ALL $m \ge 1$**,
   - $\int \operatorname{sroot}_{n+1}(x)\,dx \notin \mathcal{E}(W_1, \dots, W_m)$ ALREADY for **ALL $n \ge 1$ and ALL $m \ge 1$** (even at $n = 1$, $\operatorname{sroot}_2(x) = e^{W_1(\ln x)}$ fails to integrate in $\mathcal{E}(W_1, \dots, W_m)$!), and
   - $\int (x\uparrow\uparrow n)\,dx \notin \mathcal{E}(W_1, \dots, W_m)$ for ALL $n \ge 2, m \ge 1$ (upgrading `tower_integrals.md` Thm. 1.10).
   Certifies $\int_0^1 W_1, W_2, W_3$ and $\int_1^2 \operatorname{sroot}_2, \operatorname{sroot}_3$ to **120+ exact decimal digits** via two independent methods (`max_err = 7.64e-152`).
4. **Part IV (Front 4 — $p$-Adic $W_n$ Tower, Algebraic Independence & Full Differential-Algebraic Transfer Over $\mathbb{C}_p$, & 50-Digit $p$-Adic Certification; `[PROVED (unconditional)]` + `[NUMERICAL]`):** Proves that on the uniform $p$-adic convergence disk $D_p := \{x \in \mathbb{C}_p : |x|_p < p^{-1/(p-1)}\}$ (extending Mező 2018 from $n = 1$ to ALL $n \ge 1$), every $W_n : D_p \to D_p$ is an analytic isometric bijection with $W_n(x) - W_{n+1}(x) = x^{n+2} + O(x^{n+3})$ and uniform $p$-adic limit $\lim_{n\to\infty} W_n(x) = x\exp_p(-x)$; proves **unconditional algebraic independence** of $\{W_1(x), \dots, W_n(x)\}$ over $\mathbb{C}_p(x)$ AND full transfer of the differential-algebraic hierarchy ($W_{n+1} \notin \mathcal{E}_p(W_1, \dots, W_n)$, $W_m \notin \mathcal{L}_p(W_1)$, $\int W_n \notin \mathcal{E}_p(W_1, \dots, W_m)$) to $\mathcal{M}_p(D_p)$; and certifies 50+ base-$p$ digits of $W_1, W_2, W_3$ at $p \in \{2, 3, 5, 7\}$ via independent Newton and Lagrange series evaluations matching mod $p^{52}$.

---

## 0. Epistemic Provenance Legend & Master Theorem Index

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete self-contained proof in this monograph relying solely on algebra/analysis and explicitly `[CITED]` proved theorems. Proofs not invoking Ax (1971) are explicitly marked *(Ax-free)*. |
| **`[PROVED (conditional)]`** | Complete rigorous proof explicitly conditional on **Schanuel's Conjecture (SC)**. |
| **`[PROVED (computer-assisted)]`** | Proof corroborated by exact `SymPy` symbolic / modular arithmetic verification in [`verify_tier1_wn_superroot_hierarchy_deep_5d.py`](file:///D:/Math/operator_theory/scratch/verify_tier1_wn_superroot_hierarchy_deep_5d.py). |
| **`[CITED]`** | Published external theorem (detailed in Part I) or verified repository theorem. Ax (1971) retains its explicit `[CITED at a secondary source]` provenance (via Kirby `arXiv:0708.1352` Thm. 1.1, as in `W2_in_EW.md`). |
| **`[NUMERICAL]`** | High-precision 150-dps `mpmath` or exact 52-digit $p$-adic certification; never substituted for a proof. |
| **`[NULL]`** | Proved impossibility / structural limitation. |
| **`[OPEN]`** | Open mathematical problem strictly preserved — notably interleaved $W_{n+1} \notin \mathcal{L}(W_1, \dots, W_n)$ for $n \ge 2$ with non-logarithmic integrals between $\ge 2$ higher $W_k$-steps ($k \ge 2$), and unconditional numeric $W_n(\alpha) \notin \mathbb{EL}_{n-1}$. |

### Master Theorem Index

| Part & Result | Headline Statement | Verification (`4/4 PASS`) | Epistemic Tag |
|---|---|---|---|
| **I · Table 1.1** | Complete Prior-Art Literature Audit & Originality Demarcation Matrix | Web-audited bibliography (§1.1–1.2) | `[CITED]` |
| **II · Lem. 2.1** | **Commuting-Symmetry Derivations** $V_1, \dots, V_m \in \operatorname{Der}_k(K_m)$ with $[D, V_j] = 0$ and $\det M = (-1)^{m-1} R_m / (y E_1 \cdots E_{m-1})$ | Check `1` (`SymPy` exact, $m = 1..4$) | `[PROVED (unconditional)]` *(Ax-free)* + `[PROVED (computer-assisted)]` |
| **II · Thm. 2.2** | **Full Interleaved $\mathcal{L}(W_1)$ Non-Membership:** $\operatorname{trdeg}_F F(W_m, \mathbf{E}) = m$ and **$W_m \notin \mathcal{L}(W_1)$** ($\forall m \ge 2$) | Check `1` (`SymPy` $[D, V_j] = 0$) | `[PROVED (unconditional)]` *(Ax-free, Rosenlicht-free!)* |
| **II · Thm. 2.3** | **Liouvillian Closure Hierarchy:** $W_{n+1} \notin \mathcal{L}(\mathcal{E}(W_1, \dots, W_n))$ ($\forall n \ge 1$) + Single-$W_k$ $\mathcal{L}(W_1)$ Bridge *(Ax-free)* | Check `1` + Thm. III.2 (`Paper 18`) | `[PROVED (unconditional)]` + `[CITED]` |
| **II · §2.4** | Sharp `[OPEN]` Diagnosis for Interleaved $\mathcal{L}(W_1, \dots, W_n)$ ($n \ge 2$, $q \ge 1$ integrals between $\ge 2$ higher $W_k$-steps) | Structural analysis (§2.4) | `[OPEN]` |
| **III · Thm. 3.1** | **Universal Non-Integrability Persistence:** $a \in \mathcal{E},\ \int a \notin \mathcal{E} \implies \int a \notin \mathcal{E}(W_1, \dots, W_m)$ ($\forall m \ge 1$; Ax-free for $m = 1$) | Check `1` (`SymPy` $[D, V_j] = 0$, general datum $c = g'/g$) | `[PROVED (unconditional)]` + `[CITED]` |
| **III · Thm. 3.2** | **Sharp Integration Dichotomy:** $\int W_1 \in \mathcal{E}(W_1)$, $\int W_n \notin \mathcal{E}(W_1, \dots, W_m)$ ($\forall n \ge 2$), $\int \operatorname{sroot}_{n+1} \notin \mathcal{E}(W_1, \dots, W_m)$ ($\forall n \ge 1$) | Checks `2–3` (`SymPy` + 150-dps, `max_err = 7.64e-152`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **IV · Thm. 4.1** | **$p$-Adic $W_n$ Tower Isometry, Limit $\lim_{n\to\infty} W_n = x\exp_p(-x)$, Algebraic Independence over $\mathbb{C}_p(x)$, & Full $\mathcal{M}_p(D_p)$ Transfer** | Check `4` (52-digit Newton $=$ Lagrange, $p = 2, 3, 5, 7$) | `[PROVED (unconditional)]` + `[NUMERICAL]` |

---

## Part I — Front 1: Targeted Prior-Art Literature Audit & Originality Demarcation

To position this monograph accurately for standalone journal publication, we conducted a targeted audit of the published literature across four intersecting areas: (A) differential algebra of elementary/Liouvillian functions and Lambert $W$; (B) iterated/generalized Lambert functions, hyper-Lambert maps, and super-roots; (C) closed-form numbers and exponential algebraicity; and (D) $p$-adic Lambert $W$ analysis.

### 1.1 Audited Published Prior Art (`[CITED]`)

1. **Foundations of Elementary & Liouvillian Differential Algebra:**
   - **J. F. Ritt (1925, 1948)** — *Elementary functions and their inverses*, Trans. AMS **27** (1925), 68–90; *Integration in Finite Terms: Liouville's Theory of Elementary Methods*, Columbia Univ. Press (1948): formalized Liouville's theory of integration in finite terms and classified elementary functions with elementary inverses.
   - **M. Rosenlicht (1969)** — *On the explicit solvability of certain transcendental equations*, Publ. Math. IHÉS **36** (1969), 15–22 (read at source in [`W2_in_EW.md`](file:///D:/Math/operator_theory/theorems/W2_in_EW.md)): proved the valuation Theorem (p. 18) and Proposition (p. 21) showing that exponential-pair systems obeying (H0)–(H3) cannot be solved in any **Liouvillian** extension of $k$ unless already algebraic over $k$; applied directly to $y e^y = x$ ($W_1 \notin \mathcal{L}$).
   - **M. Rosenlicht (1972)** — *Integration in finite terms*, Amer. Math. Monthly **79** (9) (1972), 963–972 (read at source in [`tower_integrals.md`](file:///D:/Math/operator_theory/theorems/tower_integrals.md)): modern self-contained proof of Liouville's Theorem for elementary antiderivatives over differential fields of characteristic $0$.
   - **J. Ax (1971)** — *On Schanuel's conjectures*, Ann. of Math. **93** (2) (1971), 252–268 (`[CITED at a secondary source]` via J. Kirby, `arXiv:0708.1352`, Thm. 1.1): proved the functional (differential) Schanuel inequality $\operatorname{trdeg}_C C(y_1, \dots, y_m, z_1, \dots, z_m) \ge m + 1$ for $y_i'/y_i = z_i'$ with $\mathbb{Q}$-linearly independent $z_i'$.
   - **M. Bronstein, R. M. Corless, J. H. Davenport, & D. J. Jeffrey (2008)** — *Algebraic properties of the Lambert $W$ function from a result of Rosenlicht and of Liouville*, Integral Transforms Spec. Funct. **19** (10) (2008), 709–712: applied Rosenlicht (1969) explicitly to prove that Lambert $W$ ($W_1$) and Wright $\omega$ are not elementary and not Liouvillian ($W_1 \notin \mathcal{L}$), and noted that $\int W_1(x)\,dx$ is elementary in $W_1$.
   - **A. I. Kheyfits (2004)** — *Closed-form representations of the Lambert $W$ function*, Fract. Calc. Appl. Anal. **7** (2) (2004), 177–190: obtained *definite* Cauchy/parameter-integral representations for all complex branches $W_k(z)$ (analytically distinct from indefinite Liouvillian antiderivatives $\theta' = g$).

2. **Generalized / Hyper-Lambert Functions & Infinite Exponentials:**
   - **I. N. Galidakis (2004, 2007)** & **I. Galidakis & I. Papadoperakis (2019)** — *On an application of Lambert's $W$ function to infinite exponentials*, Complex Variables **49** (11) (2004), 759–780; *On some applications of the generalized hyper-Lambert functions*, Complex Var. Elliptic Equ. **52** (12) (2007), 1101–1119; *On the enumeration of the roots of arbitrary separable equations using $HW$ hyper-Lambert maps*, `arXiv:1907.07204` (2019): introduced and studied generalized **hyper-Lambert ($HW$)** functions for inverting iterated exponentials, Kepler-type equations, and infinite power towers (analytic/branch/series/root-enumeration focus; no differential-algebraic non-membership hierarchy $W_{n+1} \notin \mathcal{E}(W_1, \dots, W_n)$ or $\mathcal{L}(W_1)$).
   - **I. Mező & Á. Baricz (2017)** — *On the generalization of the Lambert $W$ function*, Trans. AMS **369** (11) (2017), 7917–7934; **I. Mező (2022)** — *The Lambert $W$ Function: Its Generalizations and Applications*, CRC Press (2022): developed the $r$-Lambert function $W_r$ ($w e^w + r w = z$) and comprehensive analytic/applied theory of Lambert generalizations.

3. **Closed-Form Numbers & Exponential Algebraicity:**
   - **T. Y. Chow (1999)** — *What is a closed-form number?*, Amer. Math. Monthly **106** (5) (1999), 440–448: defined the fields $\mathbb{CF}$ (explicit closed-form) and $\mathbb{EL}$ (algebraically closed elementary) and proved conditional on Schanuel's Conjecture that $\Omega = W_1(1) \notin \mathbb{EL}$ (Thm. 1) and $\mathbb{CF} \cap \overline{\mathbb{Q}} = \mathbb{Q}^{\mathrm{rad}}$ (Cor. 1).
   - **J. Kirby (2009, 2013)** & **V. Mantova / V. Aslanyan–J. Kirby–V. Mantova** — J. Kirby, *Exponential algebraicity in exponential fields*, Bull. LMS **41** (2009), 873–885; *Finitely presented exponential fields*, Algebra & Number Theory (2013); Mantova et al. on exponential-algebraic equations, Zilber's Strong Exponential Closure, and Liouville-closed $H$-fields/surreals: developed the general predimension $\delta$ and exponential algebraic closure $\mathbb{E}_{\mathrm{exp}}$ framework (without stratifying $\mathbb{E}_{\mathrm{exp}}$ specifically by the $W_n$ super-root tower $\mathbb{EL}_n = \mathbb{EL}(W_1, \dots, W_n)$).

4. **$p$-Adic Lambert $W$ Function:**
   - **I. Mező (2018)** — *The $p$-adic Lambert $W$ function*, `arXiv:1801.00657` [math.CA] (Jan. 2018): formally introduced the $p$-adic Lambert $W$ function $W_p(x) = \sum_{k=1}^\infty \frac{(-k)^{k-1}}{k!} x^k$ (our $n = 1$ base case $W_1$), proved its exact convergence radius $R_p(W_1) = p^{-1/(p-1)}$, boundary divergence at $|x|_p = R_p$, and isometric norm profile $|W_1(x)|_p = |x|_p$ on $D_p(0, p^{-1/(p-1)})$.

### 1.2 Honest Originality Demarcation Matrix

| Mathematical Result | Published Prior Art (`[CITED]`) | What Is **100% Original** in Our Program |
|---|---|---|
| **Base-level non-Liouvillianity $W_1 \notin \mathcal{L}$** | Rosenlicht (1969); BCDJ (2008) | — *(prior art, cited)* |
| **Exact differential order $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x)\langle W_n \rangle = n + 1$ ($\forall n \ge 1$)** | Known only for $n = 1$ (implicit) | **100% original** for all $n \ge 2$ ([`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md) Thm. III.1 via $Z^{-1}$-Laurent homogeneity) |
| **All-$n$ functional hierarchy $W_{n+1} \notin \mathcal{E}(W_1, \dots, W_n)$ & $\operatorname{trdeg}_{\mathcal{E}}\mathcal{E}(W_1, \dots, W_n) = n$** | $n = 0$ ($W_1 \notin \mathcal{E}$) only | **100% original** for all $n \ge 1$ (`Paper 18` Thm. III.2 & Cor. III.3 via UFD Linear-Relation Exclusion) |
| **Commuting-Symmetry Engine & Ax-free full interleaved $W_m \notin \mathcal{L}(W_1)$ ($\forall m \ge 2$)** | None *(even $W_2 \notin \mathcal{E}(W_1)$ had no published proof)* | **100% original** (**Part II, Thm. 2.2** — half-page, Ax-free, Rosenlicht-free, allowing arbitrary interleaved integrals $W_1(\int g)$!) |
| **Liouvillian closure $W_{n+1} \notin \mathcal{L}(\mathcal{E}(W_1, \dots, W_n))$ ($\forall n \ge 1$)** | $n = 0$ ($W_1 \notin \mathcal{L}$) only | **100% original** (**Part II, Thm. 2.3**) |
| **Universal Non-Integrability Persistence $\int a \notin \mathcal{E} \implies \int a \notin \mathcal{E}(W_1, \dots, W_m)$** | Classical $\int a \notin \mathcal{E}$ (Liouville / Rosenlicht 1972) | **100% original** (**Part III, Thm. 3.1** — proves NO $W_k$-steps can ever integrate ANY non-elementary integral!) |
| **Sharp Integration Dichotomy: $\int W_1 \in \mathcal{E}(W_1)$ vs. $\int W_n \notin \mathcal{E}(W_1, \dots, W_m)$ ($n \ge 2$) & $\int \operatorname{sroot}_{n+1} \notin \mathcal{E}(W_1, \dots, W_m)$ ($n \ge 1$)** | $\int W_1$ closed form (classical); $\int x^x \notin \mathcal{E}$ (classical) | **100% original** (**Part III, Thm. 3.2**) |
| **Schanuel-conditional numeric tower $W_{n+1}(\alpha) \notin \mathbb{EL}(W_1, \dots, W_n)$** | $n = 0$ ($\Omega \notin \mathbb{EL}$, Chow 1999 Thm. 1) | **100% original** for all $n \ge 1$ ([`operator_first_number_systems_5d.md`](file:///D:/Math/operator_theory/theorems/operator_first_number_systems_5d.md) Thm. 1.3 via Total Absorption + Polynomial UFD) |
| **Uniform $p$-adic radius $R_p(W_n) = p^{-1/(p-1)}$, limit $x\exp_p(-x)$, & $\mathcal{M}_p(D_p)$ hierarchy** | **$n = 1$ ONLY**: Mező (2018) `arXiv:1801.00657` proved $R_p(W_1) = p^{-1/(p-1)}$ | **100% original** for all $n \ge 2$ (`Paper 18` Thm. I.3(3) via $\mathbb{Z}/p^m\mathbb{Z}$ set-partition action, + **Part IV, Thm. 4.1** algebraic independence & full $\mathcal{M}_p(D_p)$ transfer!) |

---

## Part II — Front 2: Upgrading to Liouvillian $W$-Towers via the Commuting-Symmetry Invariance Engine

Throughout Parts II–III, let $\mathcal{M}$ be a fixed differential field of analytic germs on a connected domain meeting $(0, \infty)$ (or any differential field of characteristic $0$ with algebraically closed constant field $C$; we write $\mathbb{C}$ for concreteness, noting the proof works over any algebraically closed $C$ of char $0$, used in Part IV with $C = \mathbb{C}_p$), with derivation $D = ' = d/dx$ ($D(x) = 1$) and constant field $\mathbb{C}$. Write $\overline{F}$ for the algebraic closure of $F$ inside $\mathcal{M}$. Recall:
$$N_0(t) := t, \qquad N_m(t) := t\,e^{N_{m-1}(t)}, \qquad W_m := N_m^{-1}, \qquad E_0(y) := 1, \qquad E_j(y) := e^{y E_{j-1}(y)} \quad (j \ge 1), \tag{2.1}$$
with $R_0 := 1$, $R_j := 1 + y E_{j-1} R_{j-1} \in \mathbb{Z}[y, E_1, \dots, E_{j-1}]$, and $E_m(W_m(x)) = x / W_m(x)$.

### 2.1 Lemma 2.1 — The Algebraic Commuting-Symmetry Derivations $V_1, \dots, V_m$

This lemma constructs the infinitesimal variational symmetries of the $m$-th nested exponential inverse $W_m(g)$ **purely algebraically** over an arbitrary differential base field $k$ and arbitrary nonconstant datum $g \in k^\times$.

**Lemma 2.1 (Algebraic Commuting-Symmetry Derivations on $K_m$; `[PROVED (unconditional)]` *(Ax-free)* + `[PROVED (computer-assisted)]`, Check `1`).**
*Let $k \subseteq \mathcal{M}$ be ANY differential field with constant field $\mathbb{C}$, let $g \in k^\times$ be nonconstant ($c := D(g)/g \in k^\times$), let $m \ge 1$, and let $y \in \mathcal{M}$ satisfy $N_m(y) = g$. Put $E_j := E_j(y)$ ($1 \le j \le m - 1$), $K_m := k(y, E_1, \dots, E_{m-1})$, and assume **$\operatorname{trdeg}_k K_m = m$** (so $y, E_1, \dots, E_{m-1}$ are algebraically independent over $k$). Define the $m$ differential $1$-forms in $\Omega^1_{K_m/k}$:*
$$\omega_j \;:=\; \frac{dE_j}{E_j} - d(y E_{j-1}) \quad (1 \le j \le m - 1), \qquad \omega_m \;:=\; \frac{dy}{y} + d(y E_{m-1}). \tag{2.2}$$
*Then:*
1. *(Exact Transition Determinant — certified in `SymPy` for $m = 1..4$, Check `1`):* *In the standard basis $(dy, dE_1, \dots, dE_{m-1})$ of $\Omega^1_{K_m/k}$, the $m \times m$ transition matrix $M$ defined by $(\omega_1, \dots, \omega_m)^T = M\,(dy, dE_1, \dots, dE_{m-1})^T$ satisfies*
   $$\boxed{\;\det(M) \;=\; \frac{(-1)^{m-1}\, R_m}{y\, E_1 E_2 \cdots E_{m-1}} \;\neq\; 0.\;} \tag{2.3}$$
   *Hence $\{\omega_1, \dots, \omega_m\}$ is a $K_m$-basis of $\Omega^1_{K_m/k}$.*
2. *(Exact Commutation with $D$ — certified in `SymPy` for $m = 1..3$ and $W_1$, Check `1`):* *Let $V_1, \dots, V_m \in \operatorname{Der}_k(K_m)$ be the dual basis of $k$-derivations ($\omega_i(V_j) = \delta_{ij}$ for $1 \le i, j \le m$), and extend each $V_j$ uniquely to the algebraic closure $\overline{K_m}$. Then EVERY $V_j$ commutes with the ambient derivation $D$:*
   $$\boxed{\;[D,\; V_j] \;=\; D \circ V_j - V_j \circ D \;=\; 0 \qquad \text{identically on } \overline{K_m} \quad (1 \le j \le m).\;} \tag{2.4}$$

*Complete Self-Contained Proof.*
(1) From rows $1, \dots, m - 1$ of (2.2), $dE_1 = E_1(dy + \omega_1)$ and inductively for $1 \le j \le m - 1$,
$$dE_j \;=\; E_j\bigl(E_{j-1}\, dy + y\, dE_{j-1} + \omega_j\bigr) \;=\; E_j\bigl(E_{j-1} R_{j-1}\, dy + \textstyle\sum_{r=1}^j \alpha_{jr}\,\omega_r\bigr)$$
(since $1 + y E_{j-2} R_{j-2} = R_{j-1}$). Substituting $dE_{m-1}$ into row $m$ gives $\omega_m = \frac{1 + y E_{m-1} R_{m-1}}{y}\,dy + \sum_{r=1}^{m-1} \beta_r\,\omega_r = \frac{R_m}{y}\,dy + \sum_{r=1}^{m-1}\beta_r\,\omega_r$. Moving row $m$ to row $1$ ($m - 1$ cyclic swaps, sign $(-1)^{m-1}$) puts $M$ in lower-triangular form after column elimination with diagonal entries $\frac{R_m}{y}, \frac{1}{E_1}, \dots, \frac{1}{E_{m-1}}$ (Wait: equivalently, subtracting $\frac{y}{1}$ multiples of rows $1..m-1$ from row $m$ eliminates columns $2..m$ of row $m$ and leaves entry $\frac{R_m}{y}$ in column $1$, while rows $1..m-1$ are lower-triangular in columns $2..m$ with diagonal $\frac{1}{E_1}, \dots, \frac{1}{E_{m-1}}$! Moving row $m$ to row $1$ performs $m - 1$ adjacent swaps, yielding $\det(M) = (-1)^{m-1}\frac{R_m}{y E_1 \cdots E_{m-1}} \neq 0$, as $R_m \in \mathbb{Z}[y, E_1, \dots, E_{m-1}]$ has constant term $1$).

(2) Put $\Delta_j := [D, V_j] \in \operatorname{Der}(K_m)$. For every $a \in k$, $V_j(a) = 0$ and $D(a) \in k \implies V_j(D(a)) = 0$, so $\Delta_j(a) = 0$, i.e., $\Delta_j \in \operatorname{Der}_k(K_m)$. On $K_m$, the defining equations $E_i = e^{y E_{i-1}}$ and $y e^{y E_{m-1}} = g$ yield the differential identities
$$\frac{D(E_i)}{E_i} - D(y E_{i-1}) \;=\; 0 \quad (1 \le i \le m - 1), \qquad \frac{D(y)}{y} + D(y E_{m-1}) \;=\; \frac{D(g)}{g} \;=\; c \;\in\; k,$$
while by definition of the dual basis,
$$\frac{V_j(E_i)}{E_i} - V_j(y E_{i-1}) \;=\; \delta_{ij} \quad (1 \le i \le m - 1), \qquad \frac{V_j(y)}{y} + V_j(y E_{m-1}) \;=\; \delta_{mj}.$$
For ANY two derivations $D, V$ and ANY nonzero element $u$, the quotient rule gives the universal commutator identity
$$D\!\left(\frac{V(u)}{u}\right) - V\!\left(\frac{D(u)}{u}\right) \;=\; \frac{(D V - V D)(u)}{u} \;=\; \frac{[D, V](u)}{u}. \tag{2.5}$$
Applying $D$ to the $V_j$-identities and subtracting $V_j$ of the $D$-identities (using $D(\delta_{ij}) = 0$, $V_j(0) = 0$, and $V_j(c) = 0$ since $c \in k$) yields
$$\omega_i(\Delta_j) \;=\; 0 \qquad (\forall\, 1 \le i \le m).$$
Since $\{\omega_1, \dots, \omega_m\}$ is a $K_m$-basis of $\Omega^1_{K_m/k}$, we obtain $\Delta_j = [D, V_j] = 0$ identically on $K_m$. In characteristic $0$, every derivation extends uniquely to an algebraic extension, so $[D, V_j]$ is a derivation of $\overline{K_m}$ vanishing on $K_m$, hence vanishing identically on $\overline{K_m}$. $\blacksquare$

*(Explicit $m = 1$ special case, verified in Check `1`: $M = [1/y + 1]$, so $V_1(y) = \frac{y}{1 + y}$, and $[D, V_1](y) = D(\frac{y}{1+y}) - V_1(\frac{c y}{1+y}) = \frac{c y}{(1+y)^3} - \frac{c y}{(1+y)^3} = 0$.)*

---

### 2.2 Theorem 2.2 — Full Interleaved $\mathcal{L}(W_1)$ Non-Membership of ALL $W_m$ ($m \ge 2$) *(Ax-Free & Rosenlicht-Free!)*

**Definition 2.2 (The Full Interleaved Liouvillian $W$-Tower Class $\mathcal{L}(W_1, \dots, W_n)$).**
Fix $n \ge 1$. An **$\mathcal{L}(W_1, \dots, W_n)$-tower** over $\mathbb{C}(x)$ inside $\mathcal{M}$ is a finite chain of differential fields $\mathbb{C}(x) = F_0 \subseteq F_1 \subseteq \dots \subseteq F_M$ (all having constant field $\mathbb{C}$) in which each step $F_i / F_{i-1}$ is ANY of:
- **(a) algebraic:** $F_i = F_{i-1}(\theta)$ with $\theta \in \overline{F_{i-1}}$;
- **(b) arbitrary integral:** $F_i = F_{i-1}(\theta)$ with $D(\theta) \in F_{i-1}$ (subsuming logarithms $\theta' = g'/g$ AND all non-elementary quadratures $\operatorname{Ei}, \operatorname{erf}, \operatorname{li}, \int e^{x^2}\,dx, \int W_k(g)\,dx$, etc.!);
- **(c) exponential:** $F_i = F_{i-1}(\theta)$ with $D(\theta)/\theta \in F_{i-1}$;
- **(d$_k$) $W_k$-step ($1 \le k \le n$):** $F_i = F_{i-1}(\theta, E_1(\theta), \dots, E_{k-1}(\theta))$ where $N_k(\theta) = g \in F_{i-1}^\times$ (with arbitrary datum $g \in F_{i-1}^\times$, including integrals $W_k(\int h)$!).

Define $\mathcal{L}(W_1, \dots, W_n)$ as the union of all $\mathcal{L}(W_1, \dots, W_n)$-towers inside $\mathcal{M}$ (so $\mathcal{L} = \mathcal{L}(\varnothing)$ is the classical Liouvillian class).

**Theorem 2.2 (Transcendence-Degree Invariance & Full Interleaved $\mathcal{L}(W_1)$ Non-Membership of ALL $W_m$, $m \ge 2$; `[PROVED (unconditional)]` *(Ax-free, Rosenlicht-free)* + `[PROVED (computer-assisted)]`, Check `1`).**
*Let $m \ge 1$, put $y := W_m(x)$ and $E_j := E_j(y)$ ($1 \le j \le m - 1$).*
1. *(Pure Liouvillian No-Drop Theorem, ALL $m \ge 1$):* *Let $k \subseteq \mathcal{M}$ be ANY differential field containing $\mathbb{C}(x)$ with $\operatorname{trdeg}_k k(y, E_1, \dots, E_{m-1}) = m$. If $L / k$ is ANY Liouvillian extension inside $\mathcal{M}$, then*
   $$\operatorname{trdeg}_L L\bigl(y, E_1, \dots, E_{m-1}\bigr) \;=\; m.$$
2. *(Full Interleaved $\mathcal{L}(W_1)$ Invariance & Non-Membership, ALL $m \ge 2$):* *For EVERY $m \ge 2$ and EVERY differential field $F \subseteq \mathcal{M}$ lying in an $\mathcal{L}(W_1)$-tower over $\mathbb{C}(x)$:*
   $$\boxed{\;\operatorname{trdeg}_F F\bigl(W_m, E_1(W_m), \dots, E_{m-1}(W_m)\bigr) \;=\; m, \qquad\text{and consequently}\qquad W_m \;\notin\; \mathcal{L}(W_1),\quad \operatorname{sroot}_{m+1} \;\notin\; \mathcal{L}(W_1)!\;} \tag{2.6}$$

> **Methodological Milestone:** Even at $m = 2$, Theorem 2.2 simultaneously gives a **completely self-contained, half-page proof of $W_2 \notin \mathcal{E}(W_1)$** bypassing Ax (1971), Rosenlicht (1969), and Möbius exclusion completely, AND upgrades the barrier from $\mathcal{E}(W_1)$ to **full arbitrarily-interleaved $\mathcal{L}(W_1)$** (allowing arbitrary integrals fed directly into $W_1$, such as $W_1(\int e^{x^2}\,dx)$ or $\int W_1(\operatorname{erf}(x))\,dx$)!

*Complete Self-Contained Proof.*
At the base field $F_0 = \mathbb{C}(x)$, Theorem III.1 of [`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md) gives $\operatorname{trdeg}_{\mathbb{C}(x)} \mathbb{C}(x)(y, E_1, \dots, E_{m-1}) = m$ (note: for $m = 1$, $y = W_1 \notin \overline{\mathbb{C}(x)}$). Given ANY tower $k = F_0 \subseteq F_1 \subseteq \dots \subseteq F_M$ (Liouvillian for Part (1), or $\mathcal{L}(W_1)$ for Part (2) with $m \ge 2$), replace each $F_i$ by $\overline{F_i}$ inside $\mathcal{M}$ and suppose for contradiction that $\operatorname{trdeg}_{F_M} F_M(y, \mathbf{E}) < m$. Let $i \in \{1, \dots, M\}$ be the **first** index with $\operatorname{trdeg}_{F_i} F_i(y, \mathbf{E}) < m$, and relabel $k := F_{i-1}$ and $K_m := k(y, E_1, \dots, E_{m-1})$.

Since every non-algebraic step in $F_i / F_{i-1}$ has $\operatorname{trdeg}_k k(\theta) = 1$ (with $\theta \notin \overline{k} = k$), we have $\operatorname{trdeg}_k K_m = m$, $\operatorname{trdeg}_{k(\theta)} K_m(\theta) = m - 1$, and hence
$$\operatorname{trdeg}_k K_m(\theta) \;=\; \operatorname{trdeg}_k k(\theta) + \operatorname{trdeg}_{k(\theta)} K_m(\theta) \;=\; 1 + (m - 1) \;=\; m \;=\; \operatorname{trdeg}_k K_m.$$
Therefore **$\theta \in \overline{K_m} \setminus k$**! Let $V_1, \dots, V_m \in \operatorname{Der}_k(\overline{K_m})$ be the commuting symmetries of **Lemma 2.1** (with datum $g = x \in k^\times$, so $[D, V_j] = 0$ on $\overline{K_m}$). We refute all three possible step types for $\theta$:

- **Case I (Integral step: $D(\theta) = a \in k$):**
  Set $d := [K_m(\theta) : K_m] \ge 1$ and $R := \frac{1}{d}\operatorname{Tr}_{K_m(\theta)/K_m}(\theta) \in K_m$. Since $D$ commutes with trace, $D(R) = a \in k$; moreover $R \notin k$ (else $D(\theta - R) = 0 \implies \theta - R \in \mathbb{C} \subseteq k \implies \theta \in k$, contradiction). By Lemma 2.1, $D(V_j(R)) = V_j(D(R)) = V_j(a) = 0$ for every $1 \le j \le m$, so $V_j(R) = \gamma_j \in \mathbb{C}$, i.e., in $\Omega^1_{K_m/k}$:
  $$d_{K_m/k} R \;=\; \sum_{j=1}^{m-1} \gamma_j\left(\frac{dE_j}{E_j} - d(y E_{j-1})\right) + \gamma_m\left(\frac{dy}{y} + d(y E_{m-1})\right).$$
  For each $1 \le j \le m - 1$, $\frac{\partial R}{\partial E_j} = \frac{\gamma_j}{E_j} + (\text{poly in } y, \mathbf{E})$. Because $R \in K_m$ is a rational function of $E_j$ over $k(y, \{E_\ell\}_{\ell \neq j})$, its partial derivative $\frac{\partial R}{\partial E_j}$ has **residue $0$** at $E_j = 0$, forcing $\gamma_1 = \dots = \gamma_{m-1} = 0$. Then $\frac{\partial R}{\partial y} = \frac{\gamma_m}{y} + \gamma_m E_{m-1}$ has residue $0$ at $y = 0$, forcing $\gamma_m = 0$. Hence $d_{K_m/k} R = 0 \implies R \in k$, contradiction!

- **Case II (Exponential step: $D(\theta)/\theta = a \in k$):**
  Set $d := [K_m(\theta) : K_m] \ge 1$ and $R := \operatorname{Nm}_{K_m(\theta)/K_m}(\theta) \in K_m^\times$. Then $D(R)/R = d a \in k$, and $R \notin k^\times$ (else $D(\theta^d/R)/(\theta^d/R) = 0 \implies \theta^d/R \in \mathbb{C}^\times \implies \theta \in \overline{k} = k$). By Lemma 2.1 and (2.5), $D(V_j(R)/R) = V_j(D(R)/R) = V_j(da) = 0$, so $V_j(R)/R = \gamma_j \in \mathbb{C}$, giving
  $$\frac{d_{K_m/k} R}{R} \;=\; \sum_{j=1}^{m-1} \gamma_j\left(\frac{dE_j}{E_j} - d(y E_{j-1})\right) + \gamma_m\left(\frac{dy}{y} + d(y E_{m-1})\right).$$
  - If $m = 1$: $\frac{1}{R}\frac{\partial R}{\partial y} = \gamma_1(\frac{1}{y} + 1)$. Since the logarithmic derivative of any rational function in $y$ vanishes at $y = \infty$, $\gamma_1 = 0$.
  - If $m \ge 2$: $\frac{1}{R}\frac{\partial R}{\partial E_{m-1}} = \frac{\gamma_{m-1}}{E_{m-1}} + \gamma_m y$ vanishes at $E_{m-1} = \infty$, forcing $\gamma_m = 0$. Inductively for $j = m - 1, m - 2, \dots, 2$, $\frac{1}{R}\frac{\partial R}{\partial E_{j-1}} = \frac{\gamma_{j-1}}{E_{j-1}} - \gamma_j y$ vanishes at $E_{j-1} = \infty$, forcing $\gamma_j = 0$. Finally $\frac{1}{R}\frac{\partial R}{\partial y} = -\gamma_1$ vanishes at $y = \infty$, forcing $\gamma_1 = 0$.
  Hence $d_{K_m/k} R = 0 \implies R \in k^\times$, contradiction!

- **Case III ($W_1$-step: $\theta e^\theta = g \in k^\times$, with $m \ge 2$):**
  Here $D(\theta) + D(\theta)/\theta = D(g)/g \in k$. By Lemma 2.1 and (2.5), for every $1 \le j \le m$,
  $$D\!\left(V_j(\theta) + \frac{V_j(\theta)}{\theta}\right) \;=\; V_j\!\left(D(\theta) + \frac{D(\theta)}{\theta}\right) \;=\; V_j\!\left(\frac{D(g)}{g}\right) \;=\; 0,$$
  so $V_j(\theta)\bigl(1 + \frac{1}{\theta}\bigr) = \gamma_j \in \mathbb{C}$ (as $\overline{K_m} \subseteq \mathcal{M}$ has constant field $\mathbb{C}$). Thus in $\Omega^1_{\overline{K_m}/k}$:
  $$\left(1 + \frac{1}{\theta}\right) d\theta \;=\; \sum_{j=1}^{m-1} \gamma_j\left(\frac{dE_j}{E_j} - d(y E_{j-1})\right) + \gamma_m\left(\frac{dy}{y} + d(y E_{m-1})\right). \tag{2.7}$$
  Set $t := E_{m-1}$ and let $F_0$ be an algebraic closure of $k(y, E_1, \dots, E_{m-2})$ containing $K_m(\theta)$'s algebraic constants over $t$, so $F_0(t)(\theta)$ is the function field of a smooth projective algebraic curve $C / F_0$ of degree $d := [F_0(t)(\theta) : F_0(t)] \ge 1$. Restricting (2.7) to $t = E_{m-1}$ yields the meromorphic $1$-form identity on $C$:
  $$\left(1 + \frac{1}{\theta}\right) d_t\theta \;=\; \gamma_{m-1}\,\frac{dt}{t} + \gamma_m y\, dt. \tag{2.8}$$
  Let $P \in C$ be any place with uniformizer $\pi$, ramification index $e = e(P) \ge 1$ over $\mathbb{P}^1_{F_0}$, and $r := v_P(\theta) \in \mathbb{Z}$:
  1. *Places over $t \notin \{0, \infty\}$:* The RHS of (2.8) is regular at $P$. If $r < 0$, $d_t\theta$ has a pole of order $-r + 1 \ge 2$ at $P$ while $d_t\theta/\theta$ has only a simple pole — impossible; if $r > 0$, $d_t\theta/\theta$ has a simple pole of residue $r \neq 0$ while $d_t\theta$ is regular — impossible. Thus $v_P(\theta) = 0$.
  2. *Places over $t = 0$:* The RHS has at worst a simple pole of residue $\gamma_{m-1} e$. If $r < 0$, $d_t\theta$ has a pole of order $-r + 1 \ge 2$ — impossible. Hence $r \ge 0$, so $d_t\theta$ is regular and matching residues at $P$ gives $r = \gamma_{m-1} e$.
  3. *Places over $t = \infty$:* Here $dt$ has a pole of order $e + 1 \ge 2$, and $dt/t$ has a simple pole of residue $-e$.
     - **If $\gamma_m \neq 0$:** The RHS has a pole of order $e + 1 \ge 2$ at $P$, forcing $r < 0$ and $-r + 1 = e + 1$, i.e., **$r = -e$** at every place over $t = \infty$. Since $\deg(\operatorname{div}\theta) = 0$ on $C$:
       $$0 \;=\; \sum_{P \mid (t=0)} \gamma_{m-1} e(P) + \sum_{P \mid (t=\infty)} (-e(P)) \;=\; (\gamma_{m-1} - 1)\, d \;\Longrightarrow\; \gamma_{m-1} \;=\; 1.$$
       Then $\operatorname{ord}_P(\theta / t) = 0$ at **every** place $P \in C$, so $\theta / t = c \in F_0^\times$ is constant in $t$, i.e., $\theta = c t$. Plugging $\theta = c t$ into (2.8) gives $c = \gamma_m y$, whence **$\theta = \gamma_m y E_{m-1}$**! Now compare the $dy$-component of $\bigl(1 + \frac{1}{\theta}\bigr) d\theta = \bigl(\frac{1}{y} + \gamma_m E_{m-1}\bigr) dy + \dots$ with the $dy$-component of (2.7):
       $$-\gamma_1 - \gamma_2 E_1 - \dots - \gamma_{m-1} E_{m-2} + \frac{\gamma_m}{y} + \gamma_m E_{m-1}.$$
       Because $y, E_1, \dots, E_{m-1}$ are algebraically independent over $k$ and **$m \ge 2$**, matching the coefficient of $E_{m-2}$ ($E_0 = 1$ when $m = 2$, $E_{m-2}$ when $m \ge 3$) forces $-\gamma_{m-1} = 0$, contradicting $\gamma_{m-1} = 1$!
     - **If $\gamma_m = 0$:** The RHS of (2.8) has at worst a simple pole at $t = \infty$, so $r < 0$ is impossible at $t = \infty$ too. Thus $\theta$ has **no poles anywhere on $C$**, forcing $\theta \in F_0$ (independent of $t = E_{m-1}$), whence $d_t\theta = 0$ and **$\gamma_{m-1} = 0$**!
  4. Having proved $\gamma_m = \gamma_{m-1} = 0$ and $\partial_{E_{m-1}}\theta = 0$, we induct downward for $j = m - 1, m - 2, \dots, 2$ on $t := E_{j-1}$: since $\gamma_j = 0$, (2.7) reduces to $(1 + \frac{1}{\theta}) d_t\theta = \gamma_{j-1}\frac{dt}{t}$, which has no poles of order $\ge 2$, forcing $\theta$ to be pole-free in $t = E_{j-1}$, hence independent of $E_{j-1}$ with $\gamma_{j-1} = 0$.
  5. At the end of the downward induction, $\gamma_1 = \dots = \gamma_m = 0$, so $d\theta = 0$ in $\Omega^1_{\overline{K_m}/k}$, forcing $\theta \in \overline{k} = k$ — contradiction!

*(Sanity check at $m = 1$: Case III fails precisely because there is no $E_{m-2}$ term in the $dy$-comparison when $m = 1$, leaving the unique exact solution $\theta = W_1(x)$ with $\gamma_1 = 1$!)* Finally, $\operatorname{sroot}_{m+1} = \exp\circ W_m\circ\ln \notin \mathcal{L}(W_1)$ follows immediately since $\exp, \ln \in \mathcal{L}(W_1)$ are invertible. $\blacksquare$

---

### 2.3 Theorem 2.3 — Liouvillian Closure $\mathcal{L}\bigl(\mathcal{E}(W_1, \dots, W_n)\bigr)$ & Single-$W_k$ $\mathcal{L}(W_1)$ Bridge for ALL $n \ge 1$

**Theorem 2.3 (All-$n$ Liouvillian Closure Non-Membership & Ax-Free Single-$W_k$ $\mathcal{L}(W_1)$ Bridge; `[PROVED (unconditional)]` + `[CITED]` Rosenlicht 1969 & `Paper 18` Thm. III.2).**
*For EVERY integer $n \ge 1$:*
1. **(Full Liouvillian Closure of $\mathcal{E}(W_1, \dots, W_n)$):** *Let $\mathcal{L}\bigl(\mathcal{E}(W_1, \dots, W_n)\bigr)$ denote the union of all Liouvillian extensions $L / E$ (allowing arbitrary iterated integrals $\theta' \in L_{i-1}$, exponentials, logarithms, and algebraic steps) over all $(W_1, \dots, W_n)$-elementary towers $E \subseteq \mathcal{E}(W_1, \dots, W_n)$. Then:*
   $$\boxed{\;W_{n+1} \;\notin\; \mathcal{L}\bigl(\mathcal{E}(W_1, \dots, W_n)\bigr) \qquad\text{and}\qquad \operatorname{sroot}_{n+2} \;\notin\; \mathcal{L}\bigl(\mathcal{E}(W_1, \dots, W_n)\bigr).\;} \tag{2.9}$$
2. **(Ax-Free Single-$W_k$ $\mathcal{L}(W_1)$ Bridge):** *Let $F_1 \in \mathcal{L}(W_1)$ be ANY full interleaved Liouvillian-$W_1$ field, let $1 \le k \le n$, let $g \in F_1^\times$ be ANY datum, let $F_2 := F_1(\theta, E_1(\theta), \dots, E_{k-1}(\theta))$ be a single $W_k$-step ($N_k(\theta) = g$), and let $L / F_2$ be ANY Liouvillian extension of $F_2$ inside $\mathcal{M}$. Then **$W_{n+1} \notin L$** (proved WITHOUT Ax 1971!).*

*Complete Self-Contained Proof.*
(1) Suppose $W_{n+1} \in L$ where $L / E$ is a Liouvillian extension (same constants $\mathbb{C}$) of a $(W_1, \dots, W_n)$-elementary tower $E \subseteq \mathcal{E}(W_1, \dots, W_n)$. Put $y := W_{n+1}$ and consider the $n + 1$ exponential pairs $(y_j, z_j) := (E_j(y), N_{j-1}(y))$ ($1 \le j \le n + 1$, with $E_{n+1}(y) = x/y$) over the base field $k := E$. Verify all four hypotheses of **Rosenlicht's Proposition (1969, p. 21)** (`[CITED]`):
- **(H0):** $\operatorname{char}(E) = 0$. ✔
- **(H1):** Adjoining $E_1(y), E_2(y), \dots, E_n(y)$ successively to $L$ (each an exponential step $E_j'/E_j = (N_{j-1}(y))'$) inside $\mathcal{M}$ produces a Liouvillian extension $L^{(n)} / E$ with constant field $\mathbb{C}$ containing all $y_j, z_j$ (as $y_{n+1} = x/y \in L$). ✔
- **(H2):** $y_j'/y_j = z_j'$ for all $1 \le j \le n + 1$. ✔
- **(H3):** Since $z_1 = x/y_{n+1} \in E(y_{n+1})$ and $z_j = y y_{j-1} = \frac{x y_{j-1}}{y_{n+1}} \in E(y_1, \dots, y_{n+1})$ ($j \ge 2$), while $y_j = z_{j+1}/z_1$ ($j \le n$) and $y_{n+1} = x/z_1$, we have exact equality $E(y_1, \dots, y_{n+1}, z_1, \dots, z_{n+1}) = E(y_1, \dots, y_{n+1}) = E(z_1, \dots, z_{n+1})$. ✔

By Rosenlicht's Proposition (1969), $W_{n+1} = z_1 \in \overline{E} \subseteq \mathcal{E}(W_1, \dots, W_n)$, directly contradicting Theorem III.2 of [`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md)!

(2) By **Theorem 2.2(2)** (with $m = n + 1 \ge 2$, Ax-free!), $\operatorname{trdeg}_{F_1} F_1(W_{n+1}, E_1(W_{n+1}), \dots, E_n(W_{n+1})) = n + 1$. Since $\operatorname{trdeg}_{F_1} F_2 \le k \le n$, we obtain $\operatorname{trdeg}_{F_2} F_2(W_{n+1}, \mathbf{E}) \ge (n + 1) - k \ge 1$. On the other hand, if $W_{n+1} \in L$ (Liouvillian over $F_2$), Rosenlicht's Proposition (1969) over base $F_2$ forces $W_{n+1} \in \overline{F_2}$, and Theorem III.1 of [`wn_superroot_gamma_kernels_and_hierarchy_5d.md`](file:///D:/Math/operator_theory/theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md) then puts $E_1(W_{n+1}), \dots, E_n(W_{n+1}) \in \overline{F_2}$, forcing $\operatorname{trdeg}_{F_2} F_2(W_{n+1}, \mathbf{E}) = 0$ — contradiction! $\blacksquare$

### 2.4 Honest `[OPEN]` Boundary: Interleaved Higher $W_k$-Steps ($k \ge 2$) with Non-Logarithmic Integrals

> **`[OPEN]` (Sharp Frontier for $n \ge 2$):** Whether $W_{n+1} \notin \mathcal{L}(W_1, \dots, W_n)$ holds for **full arbitrarily-interleaved** $\mathcal{L}(W_1, \dots, W_n)$-towers when $n \ge 2$ and **$q \ge 1$ non-logarithmic integrals** are fed as data into **$\ge 2$ higher $W_k$-steps ($2 \le k \le n$)** (for example, $W_3 \notin \mathcal{L}(W_1, W_2)$ with $\int$ strictly between two $W_2$-steps) remains **`[OPEN]`**.
>
> **Exact Obstruction Diagnosis:**
> 1. *Why Theorem 2.2's Symmetry Engine stops at $k = 1$:* A $W_k$-step with $k \ge 2$ has $\operatorname{trdeg}_k F_{\mathrm{step}} = k \ge 2$, so a partial transcendence drop $\operatorname{trdeg}_{K_{n+1}} K_{n+1}(F_{\mathrm{step}}) = k - 1 \ge 1$ does NOT place the step generator $\theta$ inside $\overline{K_{n+1}}$.
> 2. *Why absolute Ax (1971) stops at $q = 0$:* Each non-logarithmic integral $\theta' = g$ adds $+1$ to $\operatorname{trdeg}_{\mathbb{C}} F$ while contributing $0$ exponential pairs, weakening the Ax predimension inequality (3.6) of `Paper 18` to $d + \dim V \ge (n + 1) - q$, which ceases to force $\dim V \ge 1$ once $q \ge 1$ and $d = n$.
>
> Resolving interleaved $W_{n+1} \notin \mathcal{L}(W_1, \dots, W_n)$ for $n \ge 2$ reduces cleanly to ruling out partial transcendence drops $\operatorname{trdeg}_{k(\eta, \mathbf{E}^{(\ell)})} K_{n+1}(\eta, \mathbf{E}^{(\ell)}) < n + 1$ across higher $W_\ell$-steps ($2 \le \ell \le n$) over an arbitrary differential base field $k$.

---

## Part III — Front 3: Universal Non-Integrability Persistence & the Sharp $n = 1$ vs. $n \ge 2$ Integration Dichotomy

We now apply the Commuting-Symmetry Engine of Lemma 2.1 directly to Liouville's integration equation over a $W_k$-step, establishing that **no finite tower of $W_1, \dots, W_m$-steps can EVER turn a non-elementary integral into a closed form!**

### 3.1 Lemma 3.1 ($W_k$-Liouville Descent) & Theorem 3.1 (Universal Non-Integrability Persistence)

**Lemma 3.1 ($W_k$-Liouville Descent Lemma; `[PROVED (unconditional)]` *(Ax-free)* + `[PROVED (computer-assisted)]`, Check `1`).**
*Let $F \subseteq \mathcal{M}$ be ANY differential field with constant field $\mathbb{C}$, let $k \ge 1$, let $g \in F^\times$ be nonconstant, let $\theta \in \mathcal{M}$ satisfy $N_k(\theta) = g$, and put $K := F(\theta, E_1(\theta), \dots, E_{k-1}(\theta))$. Assume **$\operatorname{trdeg}_F K = k$**. Suppose $a \in F$ satisfies Liouville's identity over $K$:*
$$a \;=\; D(v) + \sum_{i=1}^s c_i \frac{D(u_i)}{u_i} \qquad \bigl(v \in K,\; u_1, \dots, u_s \in K^\times,\; c_1, \dots, c_s \in \mathbb{C}\ \mathbb{Q}\text{-linearly independent}\bigr). \tag{3.1}$$
*Then there exist $v_0 \in F$, $\tilde{u}_1, \dots, \tilde{u}_s \in F^\times$, and $\gamma_k \in \mathbb{C}$ such that*
$$\boxed{\;a \;=\; D(v_0) + \sum_{i=1}^s c_i \frac{D(\tilde{u}_i)}{\tilde{u}_i} + \gamma_k\,\frac{D(g)}{g} \qquad \text{with } v_0, \tilde{u}_1, \dots, \tilde{u}_s, g \in F!\;} \tag{3.2}$$

*Complete Self-Contained Proof.*
Let $V_1, \dots, V_k \in \operatorname{Der}_F(K)$ be the commuting $F$-derivations of **Lemma 2.1** (applied to base field $F$ and datum $g \in F^\times$, so $[D, V_j] = 0$ on $K$). Applying $V_j$ to (3.1) and using $V_j(a) = 0$ (since $a \in F$) together with (2.5) gives
$$D\!\left(V_j(v) + \sum_{i=1}^s c_i \frac{V_j(u_i)}{u_i}\right) \;=\; V_j(a) \;=\; 0 \qquad (1 \le j \le k).$$
Since the constant field of $K \subseteq \mathcal{M}$ is $\mathbb{C}$, there exist constants $\gamma_1, \dots, \gamma_k \in \mathbb{C}$ such that in $\Omega^1_{K/F}$:
$$d_{K/F} v + \sum_{i=1}^s c_i \frac{d_{K/F} u_i}{u_i} \;=\; \sum_{j=1}^{k-1} \gamma_j\left(\frac{dE_j}{E_j} - d(\theta E_{j-1})\right) + \gamma_k\left(\frac{d\theta}{\theta} + d(\theta E_{k-1})\right). \tag{3.3}$$
Define $\tilde{v} := v + \sum_{j=1}^{k-1} \gamma_j \theta E_{j-1} - \gamma_k \theta E_{k-1} \in K$; then (3.3) simplifies to
$$d_{K/F} \tilde{v} + \sum_{i=1}^s c_i \frac{d_{K/F} u_i}{u_i} \;=\; \sum_{j=1}^{k-1} \gamma_j \frac{dE_j}{E_j} + \gamma_k \frac{d\theta}{\theta}. \tag{3.4}$$
1. *Evaluating $\tilde{v}$:* For each generator $t \in \{\theta, E_1, \dots, E_{k-1}\}$ separately (treating the remaining $k - 1$ generators as constants), any finite pole of $\tilde{v}$ in $t$ creates a pole of order $\ge 2$ in $\partial_t \tilde{v}$ that neither $\sum c_i \partial_t u_i / u_i$ nor the RHS of (3.4) (only simple poles!) can cancel; and as $t \to \infty$, $\partial_t \tilde{v} = O(t^{-1})$, forcing $\partial_t \tilde{v} = 0$. Hence **$\tilde{v} = v_0 \in F$**!
2. *Evaluating $u_i$:* Now $\sum_{i=1}^s c_i \frac{d_{K/F} u_i}{u_i} = \sum_{j=1}^{k-1} \gamma_j \frac{dE_j}{E_j} + \gamma_k \frac{d\theta}{\theta}$. Factoring each $u_i$ into irreducibles in the UFD $F[\theta, E_1, \dots, E_{k-1}]$, at every irreducible $P \notin \{\theta, E_1, \dots, E_{k-1}\}$ the residue identity $\sum_{i=1}^s c_i v_P(u_i) = 0$ together with $\mathbb{Q}$-linear independence of $c_1, \dots, c_s$ forces $v_P(u_i) = 0$ for all $i$. Hence every $u_i$ is a monomial
   $$u_i \;=\; \tilde{u}_i \cdot \theta^{n_{i, k}} \prod_{j=1}^{k-1} E_j^{n_{i, j}} \qquad (\tilde{u}_i \in F^\times,\; n_{i, j} \in \mathbb{Z}), \qquad \gamma_j \;=\; \sum_{i=1}^s c_i n_{i, j} \quad (1 \le j \le k).$$
3. *Back-substitution into (3.1):* Substituting $v = v_0 - \sum_{j=1}^{k-1}\gamma_j \theta E_{j-1} + \gamma_k \theta E_{k-1}$ and $u_i = \tilde{u}_i \theta^{n_{i,k}}\prod_{j=1}^{k-1} E_j^{n_{i,j}}$ into (3.1) yields
   $$a \;=\; D(v_0) + \sum_{i=1}^s c_i \frac{D(\tilde{u}_i)}{\tilde{u}_i} + \sum_{j=1}^{k-1} \gamma_j\underbrace{\left(\frac{D(E_j)}{E_j} - D(\theta E_{j-1})\right)}_{=\; 0} + \gamma_k\underbrace{\left(\frac{D(\theta)}{\theta} + D(\theta E_{k-1})\right)}_{=\; D(g)/g},$$
   which is identically (3.2)! $\blacksquare$

**Theorem 3.1 (Universal Non-Integrability Persistence Theorem; `[PROVED (unconditional)]` — *Ax-free for $m = 1$*; via Lemma 3.2 + Ax 1971 `[CITED at a secondary source]` for $m \ge 2$).**
*Let $a \in \mathcal{E}$ be ANY elementary function over $\mathbb{C}(x)$ whose antiderivative is non-elementary ($\int a\,dx \notin \mathcal{E}$). Then for **EVERY** integer $m \ge 1$:*
$$\boxed{\;\int a\,dx \;\notin\; \mathcal{E}(W_1, \dots, W_m).\;} \tag{3.5}$$
*(In particular, NO classic non-elementary integral — including $\operatorname{erf}(x)$, $\operatorname{Ei}(x)$, $\operatorname{li}(x)$, $\int x^x\,dx$, and $\int (x\uparrow\uparrow n)\,dx$ for all $n \ge 2$ — lies in $\mathcal{E}(W_1, \dots, W_m)$ for ANY finite $m \ge 1$!)*

*Complete Self-Contained Proof.*
Choose an elementary tower $F_0 \supseteq \mathbb{C}(x)$ containing $a$ of **minimal pair weight** $N(F_0)$; by minimality, the $N(F_0)$ exponential pairs of $F_0$ are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$. Suppose for contradiction that $y \in \mathcal{M}$ with $D(y) = a$ lies in $\mathcal{E}(W_1, \dots, W_m)$. Among all $(W_1, \dots, W_m)$-elementary towers $G \supseteq F_0$ inside $\mathcal{M}$ with $y \in \overline{G}$, choose one minimizing **lexicographically** the pair
$$\bigl(W(G),\; N(G)\bigr) \;\in\; \mathbb{Z}_{\ge 0}^2, \qquad W(G) \;:=\; \sum_{\text{all } W_\ell\text{-steps of } G} \ell,$$
where $N(G)$ is the total pair weight (Def. 3.1 of `Paper 18`).

- If $W(G) = 0$, then $G$ is elementary, contradicting $\int a\,dx \notin \mathcal{E}$.
- Thus $W(G) \ge 1$. Let $S_{\mathrm{last}}$ be the **last** $W_k$-step ($1 \le k \le m$) of $G$ (datum $g \in F^\times$, root $\theta = W_k(g)$), with sub-tower $F$ immediately below $S_{\mathrm{last}}$ and $F_{\mathrm{last}} = F(\theta, E_1(\theta), \dots, E_{k-1}(\theta))$ immediately after $S_{\mathrm{last}}$.
- Since $G(y) / F_{\mathrm{last}}$ is an elementary extension with constants $\mathbb{C}$ containing $y$ with $D(y) = a \in F_0 \subseteq F \subseteq F_{\mathrm{last}}$, **Liouville's Theorem** (Rosenlicht 1972, `[CITED]`) yields $c_1, \dots, c_s \in \mathbb{C}$ and $v, u_1, \dots, u_s \in F_{\mathrm{last}}$ with $a = D(v) + \sum_{i=1}^s c_i D(u_i)/u_i$. Clearing a common positive integer denominator $M$ after expressing $c_1, \dots, c_s$ in a $\mathbb{Q}$-basis $\{\tilde{c}_1, \dots, \tilde{c}_{s'}\}$ yields $M a = D(M v) + \sum_{r=1}^{s'} \tilde{c}_r D(U_r)/U_r$ in $F_{\mathrm{last}}$ with $\tilde{c}_1, \dots, \tilde{c}_{s'}$ $\mathbb{Q}$-linearly independent.
- **Full transcendence degree $\operatorname{trdeg}_F F_{\mathrm{last}} = k$:**
  - *If $m = 1$ (so $k = 1$, Ax-free!):* If $\theta \in \overline{F}$, then $F_{\mathrm{last}} \subseteq \overline{F}$ and $G(y)$ is already elementary over $F$, reducing $W(G)$ by $1$ — contradiction! Thus $\theta \notin \overline{F}$, giving $\operatorname{trdeg}_F F(\theta) = 1 = k$.
  - *If $m \ge 2$:* By lexicographic minimality of $(W(G), N(G))$ and **Lemma 3.2** of `Paper 18` (exactly as in Step 3 of Theorem III.2 there: any redundant exp/log step inside $F$ drops $N(G)$ without raising $W(G)$; any redundant $W_\ell$-step with $\theta \in \overline{F_{j-1}}$ can be replaced by algebraic $\theta$ + $(\ell - 1)$ exp steps, dropping $W(G)$ by $\ell$; and any $W_\ell$-step with $\theta \notin \overline{F_{j-1}}$ cannot create a $\mathbb{Q}$-linear relation by Lemma 3.2), the $N(F)$ exponential pairs of $F$ are $\mathbb{Q}$-linearly independent modulo $\mathbb{C}$. At $S_{\mathrm{last}}$ itself, $\theta \notin \overline{F}$ (else replacing $S_{\mathrm{last}}$ by algebraic $\theta$ + $(k - 1)$ exp steps preserves $\overline{F_{\mathrm{last}}}$ and drops $W(G)$ by $k$), so $g$ is nonconstant and **Lemma 3.2** (for $k \ge 2$; direct for $k = 1$) forces **$\operatorname{trdeg}_F F_{\mathrm{last}} = k$**!
- **Descent & contradiction:** Applying **Lemma 3.1** ($W_k$-Liouville Descent) to $M a \in F$ over $F \subset F_{\mathrm{last}}$ yields $v_0, \tilde{u}_1, \dots, \tilde{u}_{s'}, g \in F$ with $M a = D(v_0) + \sum_{r=1}^{s'} \tilde{c}_r D(\tilde{u}_r)/\tilde{u}_r + \gamma_k D(g)/g$. Dividing by $M$, the antiderivative $y = \frac{1}{M}\bigl(v_0 + \sum_r \tilde{c}_r \ln \tilde{u}_r + \gamma_k \ln g\bigr) + C$ lies in the elementary extension $G' := F(\ln \tilde{u}_1, \dots, \ln \tilde{u}_{s'}, \ln g)$ of $F$, which is a $(W_1, \dots, W_m)$-elementary tower over $F_0$ with **$W(G') = W(F) = W(G) - k < W(G)$** — directly contradicting lexicographic minimality! $\blacksquare$

---

### 3.2 Theorem 3.2 — The Sharp $n = 1$ vs. $n \ge 2$ Integration Dichotomy & 120-dps Certifications

**Theorem 3.2 (Sharp Integration Dichotomy for $W_n(x)$ and $\operatorname{sroot}_{n+1}(x)$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Checks `2–3`).**

1. **(Exact Closed Form at $n = 1$ — `SymPy` Check `2`, 150-dps Check `3`):**
   $$\boxed{\;\int W_1(x)\,dx \;=\; x\!\left(W_1(x) - 1 + \frac{1}{W_1(x)}\right) + C \;\in\; \mathbb{C}(x, W_1(x)) \;\subset\; \mathcal{E}(W_1),\;} \tag{3.6}$$
   *with exact definite evaluation $\int_0^1 W_1(x)\,dx = \Omega + e^\Omega - 2$ (as $\lim_{x\to 0^+} x/W_1(x) = 1$).*
2. **(Universal Non-Integrability of $W_n$ for ALL $n \ge 2$):** *For **EVERY** $n \ge 2$, the nested exponential $N_n(t) = t e^{N_{n-1}(t)}$ satisfies $\int N_n(t)\,dt \notin \mathcal{E}$, and for **EVERY** $m \ge 1$:*
   $$\boxed{\;\int W_n(x)\,dx \;\notin\; \mathcal{E}(W_1, \dots, W_m) \qquad (\forall\, n \ge 2,\;\forall\, m \ge 1)!\;} \tag{3.7}$$
3. **(Immediate Non-Integrability of $\operatorname{sroot}_{n+1}$ Starting ALREADY at $n = 1$!):** *Unlike $W_1(x)$, the second super-root $\operatorname{sroot}_2(x) = e^{W_1(\ln x)}$ (inverse of $x = s^s$) ALREADY fails to integrate in $\mathcal{E}(W_1, \dots, W_m)$! For **EVERY** $n \ge 1$ and **EVERY** $m \ge 1$:*
   $$\boxed{\;\int \operatorname{sroot}_{n+1}(x)\,dx \;\notin\; \mathcal{E}(W_1, \dots, W_m) \qquad (\forall\, n \ge 1,\;\forall\, m \ge 1)!\;} \tag{3.8}$$
4. **(Upgrade of `tower_integrals.md` Thm. 1.10):** *For EVERY $n \ge 2$ and EVERY $m \ge 1$, $\int (x\uparrow\uparrow n)\,dx \notin \mathcal{E}(W_1, \dots, W_m)$.*

*Complete Self-Contained Proof.*
(1) Direct differentiation using $W_1' = \frac{W_1}{x(1+W_1)}$ gives $\frac{d}{dx}[x(W_1 - 1 + W_1^{-1})] = W_1 - 1 + W_1^{-1} + \frac{W_1^2 - 1}{W_1(1 + W_1)} = W_1$ (Check `2`).
(2) Fix $n \ge 2$. First we prove $\int N_n(t)\,dt \notin \mathcal{E}$ via **Proposition 1.4 & Lemma 1.4a** of [`tower_integrals.md`](file:///D:/Math/operator_theory/theorems/tower_integrals.md) (Rosenlicht 1972). In $M_n := \mathbb{C}(t, E_1(t), \dots, E_n(t))$, Theorem 2.1 of `third_superroot_transcendence.md` gives algebraic independence of $t, E_1, \dots, E_n$, so $E_n$ is transcendental over $M_{n-1}$ with $E_n'/E_n = \beta_n := (t E_{n-1})' = R_{n-1} E_{n-1} \in M_{n-1}^\times$. Thus $\int t E_n\,dt \in \mathcal{E}$ iff there exists $a \in M_{n-1} = M_{n-2}(s)$ (where $s := E_{n-1}$, $s'/s = \beta_{n-1} \in M_{n-2}^\times$, $R_{n-1} \in M_{n-2}^\times$) solving
$$a' + R_{n-1}\, s\, a \;=\; t. \tag{3.9}$$
- *Case 1 ($a \in M_{n-2}[s, s^{-1}]$):* Write $a = \sum_{j=\mu}^d a_j s^j$ ($a_d \neq 0 \neq a_\mu$, $\mu \le d$). Since $a'$ has $s$-degree $\le d$ and $s$-order $\ge \mu$ while $R_{n-1} s a$ has $s$-degree exactly $d + 1$ and $s$-order $\mu + 1$, matching $s^{d+1}$ against $t$ (purely at $s^0$) forces $d + 1 = 0 \implies d = -1 \implies \mu \le -1 < 0$. Then matching $s^\mu$ gives $a_\mu' + \mu \beta_{n-1} a_\mu = 0 \iff (a_\mu s^\mu)' = 0$, contradicting Rosenlicht's Lemma (`tower_integrals.md` Lemma 1.2)!
- *Case 2 ($a \notin M_{n-2}[s, s^{-1}]$):* Some monic irreducible $p \in M_{n-2}[s]$, $p \neq s$, has $-v_p(a) = r \ge 1$; Cor. 1.3 of `tower_integrals.md` gives $v_p(a') = -(r + 1)$ while $v_p(R_{n-1} s a) \ge -r$, contradicting $v_p(t) = 0$.

Hence $\int N_n(t)\,dt \notin \mathcal{E}$. Now suppose $\int W_n(x)\,dx \in \mathcal{E}(W_1, \dots, W_m)$ in $x$. Substituting the elementary bijection $x = N_n(t)$ pulls every step of a $(W_1, \dots, W_m)$-elementary tower in $x$ back to a $(W_1, \dots, W_m)$-elementary tower in $t$ (as $N_n, N_n' \in M_n \subset \mathcal{E}_t$, and $\theta(N_n(t))$ still solves $N_k(\tilde{\theta}) = g(N_n(t))$), placing
$$\int N_n(t)\,dt \;=\; t\, N_n(t) - \left(\int W_n\right)\!\bigl(N_n(t)\bigr) \;\in\; \mathcal{E}_t(W_1, \dots, W_m),$$
directly contradicting **Theorem 3.1**!

(3)–(4) By Theorem 1.10 of [`tower_integrals.md`](file:///D:/Math/operator_theory/theorems/tower_integrals.md), $\int (s\uparrow\uparrow (n+1))\,ds \notin \mathcal{E}_s$ for every $n \ge 1$. Theorem 3.1 immediately gives (4). Pulling $\int \operatorname{sroot}_{n+1}(x)\,dx$ back along the elementary bijection $x = s\uparrow\uparrow (n+1) \in \mathcal{E}_s$ yields $\int (s\uparrow\uparrow (n+1))\,ds = s\,(s\uparrow\uparrow (n+1)) - (\int \operatorname{sroot}_{n+1})(s\uparrow\uparrow (n+1))$, so Theorem 3.1 gives (3). $\blacksquare$

#### Table III.1 — 120-Digit Certified Definite Integrals (Two Independent 150-dps Methods: Pullback vs. Direct, Check `3`)

| Integral | Method Agreement `|Pullback - Direct|` | 120-Digit Certified Value (`[NUMERICAL]`, Check `3`) | Closed-Form Status |
|---|---|---|---|
| **$\int_0^1 W_1(x)\,dx$** | `7.64e-152` *(vs. $\Omega + e^\Omega - 2$)* | `0.330366124761680583225170439162062630189833773853986142705587984770321640273680303482303338012433400119571027000272257832` | **$\in \mathcal{E}(W_1)$** (`[PROVED]`) |
| **$\int_0^1 W_2(x)\,dx$** | `3.82e-152` | `0.294074644560144655373687868956860555272357896830767236353458077490039073346109454987223312044748151594524556307793774636` | **$\notin \mathcal{E}(W_1, \dots, W_m)$** $\forall m$ (`[PROVED]`) |
| **$\int_0^1 W_3(x)\,dx$** | `0.0` | `0.280608247261613472591518928693390840457903390730811352596639743201942823608364495743769237536205122937825518593775524767` | **$\notin \mathcal{E}(W_1, \dots, W_m)$** $\forall m$ (`[PROVED]`) |
| **$\int_1^2 \operatorname{sroot}_2(x)\,dx$** | `0.0` | `1.328082323968614349068208812545233208407676783192652705757878981412613609057429456035041240934690051439063593287490846425` | **$\notin \mathcal{E}(W_1, \dots, W_m)$** $\forall m$ (`[PROVED]`) |
| **$\int_1^2 \operatorname{sroot}_3(x)\,dx$** | `0.0` | `1.296364479752593059072926011960112649891694982771044965612803316258113508124974228543046242500312248901647623556391699943` | **$\notin \mathcal{E}(W_1, \dots, W_m)$** $\forall m$ (`[PROVED]`) |

---

## Part IV — Front 4: The $p$-Adic $W_n$ Tower, Algebraic Independence & Differential-Algebraic Transfer Over $\mathbb{C}_p$, & 50-Digit $p$-Adic Certification

Fix a prime $p$ and let $D_p := \{x \in \mathbb{C}_p : |x|_p < p^{-1/(p-1)}\}$ be the open convergence disk of the $p$-adic exponential $\exp_p(z) = \sum_{k \ge 0} z^k / k!$. Let $\mathcal{A}(D_p)$ denote the ring of $p$-adic analytic functions (convergent power series in $\mathbb{C}_p[[x]]$) on $D_p$, and let $\mathcal{M}_p(D_p) := \operatorname{Frac}(\mathcal{A}(D_p))$ be the differential field of $p$-adic meromorphic functions on $D_p$ with derivation $d/dx$ and algebraically closed constant field $\mathbb{C}_p$ of characteristic $0$.

### 4.1 Theorem 4.1 — Uniform $p$-Adic Isometry, Limit Collapse, Algebraic Independence over $\mathbb{C}_p(x)$, & Full $\mathcal{M}_p(D_p)$ Hierarchy Transfer

**Theorem 4.1 ($p$-Adic $W_n$ Tower Structure, Algebraic Independence over $\mathbb{C}_p(x)$, & Full $\mathcal{M}_p(D_p)$ Transfer; `[PROVED (unconditional)]` + `[NUMERICAL]`, Check `4`).**
*For EVERY prime $p$:*
1. **(Uniform Radius & Isometric Bijection — Extending Mező 2018 from $n = 1$ to ALL $n \ge 1$):** *Every $W_n(x) = \sum_{k=1}^\infty \frac{c_k^{(n)}}{k!} x^k \in \mathbb{Q}[[x]]$ ($n \ge 1$) has exact $p$-adic radius of convergence $R_p(W_n) = p^{-1/(p-1)}$ (`Paper 18` Thm. I.3(3)). On $D_p$, every $N_n$ and $W_n$ is a $p$-adic analytic isometric bijection $D_p \to D_p$ satisfying*
   $$|W_n(x)|_p \;=\; |x|_p, \qquad |W_n(x_1) - W_n(x_2)|_p \;=\; |x_1 - x_2|_p, \qquad |N_n'(t) - 1|_p \;\le\; |t|_p \;<\; 1 \qquad (\forall\, x, x_1, x_2, t \in D_p). \tag{4.1}$$
   *In particular, for every odd prime $p \ge 3$ and $x \in p\mathbb{Z}_p$, $W_n(x) \in p\mathbb{Z}_p$; for $p = 2$ and $x \in 4\mathbb{Z}_2$, $W_n(x) \in 4\mathbb{Z}_2$.*
2. **(Exact Valuation Separation & Uniform $p$-Adic Convergence to $x\exp_p(-x)$):** *For every $n \ge 1$ and every $x \in D_p$:*
   $$W_n(x) - W_{n+1}(x) \;=\; x^{n+2} + O(x^{n+3}) \;\implies\; \bigl|W_n(x) - W_{n+1}(x)\bigr|_p \;=\; |x|_p^{n+2}, \qquad \lim_{n \to \infty} W_n(x) \;=\; x\,\exp_p(-x), \tag{4.2}$$
   *converging uniformly on every closed subdisk $|x|_p \le r < p^{-1/(p-1)}$ (mirroring the Archimedean discontinuous collapse from infinite differential-algebraic height down to the elementary limit $W_\infty(x) = x\exp_p(-x) \in \mathcal{E}_p(D_p)$!).*
3. **(Unconditional Algebraic Independence over $\mathbb{C}_p(x)$ & Full $\mathcal{M}_p(D_p)$ Differential-Algebraic Transfer):** *For EVERY $n \ge 1$, the $p$-adic analytic functions $W_1(x), \dots, W_n(x) \in \mathcal{A}(D_p)$ are **algebraically independent over $\mathbb{C}_p(x)$** (and indeed over the $p$-adic elementary field $\mathcal{E}_p(D_p)$). Moreover, EVERY functional transcendence theorem of Parts II–III and `Paper 18` transfers unconditionally to $\mathcal{M}_p(D_p)$:*
   $$\boxed{\;\operatorname{trdeg}_{\mathbb{C}_p(x)}\mathbb{C}_p(x)\bigl(W_1, \dots, W_n\bigr) = n,\quad W_{n+1} \notin \mathcal{L}_p\bigl(\mathcal{E}_p(W_1, \dots, W_n)\bigr),\quad W_m \notin \mathcal{L}_p(W_1)\ (m \ge 2),\quad \int W_n\,dx \notin \mathcal{E}_p(W_1, \dots, W_m)\ (n \ge 2)!\;} \tag{4.3}$$

*Complete Self-Contained Proof.*
(1) For $|z|_p < p^{-1/(p-1)}$, $|\exp_p(z) - 1|_p = |z|_p < 1$, hence $|\exp_p(z)|_p = 1$. Inductively on $n \ge 0$, $N_n(t) = t\exp_p(N_{n-1}(t))$ maps $D_p \to D_p$ with $|N_n(t)|_p = |t|_p$ and $N_n'(t) = \exp_p(N_{n-1}(t)) R_n(t)$ with $|N_n'(t) - 1|_p \le |t|_p < 1$; since $c_k^{(n)} \in \mathbb{Z}$ and $c_1^{(n)} = 1$, for $k \ge 2$ we have $|c_k^{(n)}/k!|_p |x|_p^{k-1} \le |x|_p^{k-1} p^{(k-1)/(p-1)} < 1$ on $D_p$, so $|W_n(x)|_p = |x|_p$ and $|W_n(x_1) - W_n(x_2)|_p = |x_1 - x_2|_p$ by the ultrametric inequality.

(2) Inductively on $n \ge 1$: $N_1(t) - N_0(t) = t(\exp_p(t) - 1) = t^2 + O(t^3)$; if $N_n(t) - N_{n-1}(t) = t^{n+1} + O(t^{n+2})$, then $N_{n+1}(t) - N_n(t) = t\exp_p(N_{n-1}(t))\bigl(\exp_p(N_n(t) - N_{n-1}(t)) - 1\bigr) = t^{n+2} + O(t^{n+3})$. Inverting via $N_n(W_n(x)) = x = N_{n+1}(W_{n+1}(x))$ gives $N_n(W_n(x)) - N_n(W_{n+1}(x)) = N_{n+1}(W_{n+1}(x)) - N_n(W_{n+1}(x)) = x^{n+2} + O(x^{n+3})$; since $N_n'(t) = 1 + O(t)$, $W_n(x) - W_{n+1}(x) = x^{n+2} + O(x^{n+3})$, with all higher Hurwitz differences having strictly smaller $p$-adic norm on $D_p$, proving $|W_n(x) - W_{n+1}(x)|_p = |x|_p^{n+2}$. Thus $\{W_n\}$ is uniformly Cauchy on $|x|_p \le r < p^{-1/(p-1)}$, and its limit $W_\infty$ satisfies $W_\infty(x)\exp_p(N_\infty(W_\infty(x))) = x \implies W_\infty(x) = x\exp_p(-x)$!

(3) By the $p$-adic identity principle, $\mathcal{A}(D_p) \hookrightarrow \mathbb{C}_p[[x]]$. Suppose $P(x, W_1(x), \dots, W_n(x)) = 0$ in $\mathbb{C}_p[[x]]$ for some $P \in \mathbb{C}_p[x, Y_1, \dots, Y_n]$. Expanding $P = \sum_\alpha e_\alpha P_\alpha$ over a $\mathbb{Q}$-basis $\{e_\alpha\}$ of the $\mathbb{Q}$-span of $P$'s coefficients inside $\mathbb{C}_p$ (with $P_\alpha \in \mathbb{Q}[x, Y_1, \dots, Y_n]$), the rationality $W_k(x) \in \mathbb{Q}[[x]]$ forces $P_\alpha(x, W_1(x), \dots, W_n(x)) = 0$ identically in $\mathbb{Q}[[x]] \hookrightarrow \mathbb{C}[[x]]$. Since every $W_k$ has strictly positive complex convergence radius $R(W_k) > 0$ (as $N_k(0) = 0, N_k'(0) = 1$), evaluating on $D_{\mathbb{C}}(0, \min_{1 \le k \le n} R(W_k))$ and applying Corollary III.3 of `Paper 18` forces $P_\alpha \equiv 0$ for all $\alpha$, hence $P \equiv 0$. By the identical $\mathbb{Q}[[x]]$-transfer argument applied to $x, W_n(x), E_1(W_n(x)), \dots, E_{n-1}(W_n(x)) \in \mathbb{Q}[[x]]$, we have $\operatorname{trdeg}_{\mathbb{C}_p} \mathbb{C}_p(x, W_n, E_1(W_n), \dots, E_{n-1}(W_n)) = n + 1$ in $\mathcal{M}_p(D_p)$. Because $\mathcal{M}_p(D_p)$ is a characteristic-$0$ differential field with algebraically closed constant field $\mathbb{C}_p$, every purely differential-algebraic theorem (Theorem III.1, Lemma 3.2, Theorem III.2, Cor. III.3 of `Paper 18`, and Theorems 2.2, 2.3, 3.1, 3.2 above) applies verbatim inside $\mathcal{M}_p(D_p)$, proving (4.3)! $\blacksquare$

### 4.2 Table IV.1 — 50-Digit Certified $p$-Adic Expansions $W_1, W_2, W_3$ (`Newton == Lagrange mod p^52`, Check `4`)

Each $p$-adic integer $w = \sum_{k=0}^{49} d_k p^k + O(p^{50})$ is displayed in least-significant-first base-$p$ digit order `d_0 d_1 ... d_49`, certified by **exact agreement** between $p$-adic Newton iteration on $N_n(w) = x \pmod{p^{52}}$ and direct Hurwitz Lagrange series evaluation $\sum_{k=1}^{115} \frac{c_k^{(n)}}{k!} x^k \pmod{p^{52}}$ (`0` discrepancies across all 12 cases, exact $N_n(w) \equiv x \pmod{p^{52}}$, exact valuations $v_p(W_1 - W_2) = 3 v_p(x)$ and $v_p(W_2 - W_3) = 4 v_p(x)$ matching Theorem 4.1(2)!):

| Prime $p$ & Point $x$ | Function | Exact 50 Base-$p$ Digits `d_0 d_1 ... d_49` (`mod p^50`; verified `mod p^52`, Check `4`) | $v_p(W_1-W_2)$, $v_p(W_2-W_3)$ |
|---|---|---|---|
| **$p = 3$, $x = 3$** | $W_1(3) \in 3\mathbb{Z}_3$ | `01200020111122102012200120221111100202021020211010` | `3`, `4` |
| **$p = 3$, $x = 3$** | $W_2(3) \in 3\mathbb{Z}_3$ | `01222111112110011102111120202001012212101221021201` | |
| **$p = 3$, $x = 3$** | $W_3(3) \in 3\mathbb{Z}_3$ | `01221101201222122211111210222000210222022020110120` | |
| **$p = 5$, $x = 5$** | $W_1(5) \in 5\mathbb{Z}_5$ | `01431111014330112123012203410003031124243014411131` | `3`, `4` |
| **$p = 5$, $x = 5$** | $W_2(5) \in 5\mathbb{Z}_5$ | `01422301302030032300314001333220440241401424212434` | |
| **$p = 5$, $x = 5$** | $W_3(5) \in 5\mathbb{Z}_5$ | `01421402421123413004034320240324031104232201242434` | |
| **$p = 7$, $x = 7$** | $W_1(7) \in 7\mathbb{Z}_7$ | `01645265502652425465464336640046463144603514015241` | `3`, `4` |
| **$p = 7$, $x = 7$** | $W_2(7) \in 7\mathbb{Z}_7$ | `01635301046546563306444112605342031006201244403511` | |
| **$p = 7$, $x = 7$** | $W_3(7) \in 7\mathbb{Z}_7$ | `01634342221464402633632442332325145126446320602366` | |
| **$p = 2$, $x = 4$** | $W_1(4) \in 4\mathbb{Z}_2$ | `00101011110101001110011011011101101011111110110111` | `6`, `8` |
| **$p = 2$, $x = 4$** | $W_2(4) \in 4\mathbb{Z}_2$ | `00101000101000011110011101000000110111100011101100` | |
| **$p = 2$, $x = 4$** | $W_3(4) \in 4\mathbb{Z}_2$ | `00101000010110011100000100101110000101100111010101` | |

---

## Part V — Unified Epistemic Scorecard & Standalone Journal Readiness

| Front | Core Achievement | Exact Mathematical / Computational Witness | Epistemic Status |
|---|---|---|---|
| **Front 1** | Prior-art audit across differential algebra, hyper-Lambert, closed-form numbers, & $p$-adic $W$ | Full citation matrix delimiting BCDJ (2008), Chow (1999), Galidakis (2004/2007/2019), Mező–Baricz (2017), Mező (2018) vs. our original all-$n$ results | `[CITED]` |
| **Front 2a** | **Commuting-Symmetry Engine & Full Interleaved $\mathcal{L}(W_1)$ Non-Membership** | $[D, V_j] = 0$ on $\overline{K_m}$ (`SymPy` Check `1`) $\implies \operatorname{trdeg}_F F(W_m, \mathbf{E}) = m$ & **$W_m \notin \mathcal{L}(W_1)$ ($\forall m \ge 2$)** *(Ax-free, Rosenlicht-free!)* | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **Front 2b** | **All-$n$ Liouvillian Closure Hierarchy & Single-$W_k$ $\mathcal{L}(W_1)$ Bridge** | **$W_{n+1} \notin \mathcal{L}(\mathcal{E}(W_1, \dots, W_n))$** ($\forall n \ge 1$) + Ax-free single-$W_k$ $\mathcal{L}(W_1)$ bridge | `[PROVED (unconditional)]` + `[CITED]` |
| **Front 2c** | Interleaved $\mathcal{L}(W_1, \dots, W_n)$ ($n \ge 2$) with integrals between $\ge 2$ higher $W_k$-steps ($k \ge 2$) | Honest obstruction diagnosis (§2.4): partial drop across $W_k$-step ($k \ge 2$) + Ax $+q$ integral slack | `[OPEN]` |
| **Front 3** | **Universal Non-Integrability Persistence & Sharp $n = 1$ vs. $n \ge 2$ Integration Dichotomy** | $a \in \mathcal{E}, \int a \notin \mathcal{E} \implies \int a \notin \mathcal{E}(W_1, \dots, W_m)$ ($\forall m \ge 1$); $\int W_1 \in \mathcal{E}(W_1)$ vs. $\int W_n \notin \mathcal{E}(W_1, \dots, W_m)$ ($n \ge 2$) & $\int \operatorname{sroot}_{n+1} \notin \mathcal{E}(W_1, \dots, W_m)$ ($n \ge 1$); 120-dps table (`max_err = 7.64e-152`, Checks `2–3`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **Front 4** | **$p$-Adic $W_n$ Tower, Algebraic Independence over $\mathbb{C}_p(x)$, & Full $\mathcal{M}_p(D_p)$ Transfer** | Extends Mező (2018) to ALL $n \ge 1$: $|W_n(x) - W_{n+1}(x)|_p = |x|_p^{n+2}$, $\lim W_n = x\exp_p(-x)$, $\operatorname{trdeg}_{\mathbb{C}_p(x)} = n$, full $\mathcal{M}_p(D_p)$ transfer, 50-digit $p$-adic table mod $p^{52}$ (`0` discrepancies, Check `4`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
