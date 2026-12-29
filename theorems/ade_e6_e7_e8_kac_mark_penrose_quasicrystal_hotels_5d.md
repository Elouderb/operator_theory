# The Universal Simply-Laced ADE ($A_n, D_n, E_6, E_7, E_8$) Highest-Root Kac-Mark Discrepancy Law, Infinite 4D $D_4$ ($O(4)$) & 8D $E_8$ ($O(8)$) Non-Congruent $D = 1$ Patterson Twins, and 2D Five-Fold Penrose Tiling Stealth Phason Hotels

> *Direct foundations:* [`higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md`](file:///D:/Math/operator_theory/theorems/higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md) (3D $A_3$ & 4D $D_4$ all-orders root-lattice hotels, sharp $D_4$ witness $\Delta N = +2$, infinite 3D non-coplanar $D = 1$ Patterson twins, and 1D canonical Fibonacci quasicrystal stealth phason hotel with exact $\mu = 2\phi$) and [`mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md`](file:///D:/Math/operator_theory/theorems/mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md) (unconditional non-Liouville all-orders $C^\infty$-flat Mahler hotels $H_k(1/b)$ with exact $\mu = k - 1$ for odd $k \ge 5$).  
> *Verification script:* [`verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py`](file:///D:/Math/operator_theory/scratch/verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py) (**7 / 7 suites PASSED, `49,532` checks passed, `0` failed in `5.24 s`**, exit code `0`, strictly $\le 4$ CPU threads: pure exact integer Weyl-reflection root-system generation, exact analytical $\Delta N(\mathbf{M})$ evaluators with explicit attaining integer witness boxes, `80`-dps exact multilinear Taylor-jet $r$-D mixed partials up to $\partial_{1\cdots 8}$, exact `Fraction` $O(4)$ & $O(8)$ 3-tensor Frobenius invariants, and exact de Bruijn pentagrid 2D Penrose rhomb patches up to $N = 11,913$ vertices).

**Date:** 2026-12-29  
**Executive Breakthrough Summary:**
1. **Exact Programmatic ADE Root-System & Kac-Mark Anatomy (Pillar 1):** Pure exact integer Weyl-reflection BFS from Bourbaki Cartan matrices constructs and self-certifies ALL positive roots $\Phi^+(\Lambda)$ of $A_2, A_3, D_4, D_5, D_6, E_6, E_7, E_8$, verifying exact Cartan determinants $(3, 4, 4, 4, 4, 3, 2, 1)$, positive root counts $(3, 6, 12, 20, 30, 36, 63, 120)$, kissing numbers $(6, 12, 24, 40, 60, 72, 126, 240)$, $v^\mathsf{T} C v = 2$, Weyl invariance $s_i(\Phi) = \Phi$, highest-root Kac marks $\theta = \sum m_i \alpha_i$ ($\max m_i = 1, 1, 2, 2, 2, 3, 4, 6$), Coxeter numbers $h = (3, 4, 6, 8, 10, 12, 18, 30)$, and exact $\max_i c_i$ spectra:
   - $E_6$: `{1: 25, 2: 9, 3: 2}` (`11` non-$\{0,1\}$ roots);
   - $E_7$: `{1: 34, 2: 18, 3: 8, 4: 3}` (`29` non-$\{0,1\}$ roots);
   - $E_8$: `{1: 44, 2: 30, 3: 20, 4: 15, 5: 6, 6: 5}` (`76` non-$\{0,1\}$ roots).  
   We prove the **Universal Parity-Support Lemma** (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`): every simply-laced root $a \in \Phi^+$ has at least one **odd** coordinate (since $C$ is an even quadratic form), AND every non-$\{0,1\}$ positive root in $A_n, D_n, E_6, E_7, E_8$ possesses at least one **even nonzero** coordinate $a_j \in \{2, 4, 6\}$.
2. **The Two-Part Universal ADE Kac-Mark Hyperbox Discrepancy Theorem (Pillar 2):** Letting exact mathematics decide the true sharp discrepancy ceiling of all-kissing-vector `D = 1` hotels on $E_6$ (`72` vectors), $E_7$ (`126` vectors), and **`E_8` (`240` vectors!!)** uncovers a sharp **two-regime Lie-theoretic dichotomy**:
   - **Regime A — Fixed Period-2 Checkerboard $2\Lambda^+ = (2\mathbb{N}_0)^r$ (`[PROVED (unconditional)]` + `[NULL]`):** Parity locking $c_j \equiv a_j \pmod 2$ forces unequal slopes $c_j \neq c_l$ on every mixed-parity root, creating a **structural slope-splitting obstruction** that forbids $|\Delta N| \le 1$ on $2\Lambda^+$ whenever any non-$\{0,1\}$ root is activated. Under the Disjoint-Block $2\Lambda^+$ scheme ($W = 2\lceil (m_{\max}+1)/2\rceil$, $P = WR + 1$ odd), the **exact, sharply attained** hyperbox discrepancy is **neither** $\max m_i$ (`1, 1, 2, 3, 4, 6`) **nor** $1 + \#\{\text{non-}\{0,1\}\}$ (`1, 1, 2, 12, 30, 77`), but the **exact Dynkin Kac-Support Formula**:
     $$\boxed{\;\sup_{\mathbf{M} \in \mathbb{N}_0^r}\bigl|\Delta N_\Lambda^{(2\Lambda^+)}(\mathbf{M})\bigr| \;=\; \min\!\Bigl(r,\;\; 1 + \#\bigl\{i : m_i(\theta_\Lambda) \ge 2\bigr\}\Bigr) \;=\; \begin{cases} 1 & (A_n), \\ n - 2 & (D_n,\, n \ge 4), \\ \mathbf{5} & (E_6), \\ \mathbf{7} & (E_7), \\ \mathbf{8} & (E_8),\end{cases}\;}$$
     with explicit integer witness boxes $\mathbf{M}^*$ certifying exact attainment $\Delta N(\mathbf{M}^*) = +1, +1, +2, +3, +4, +5, +7, +8$ across all 8 systems (while restricting $2\Lambda^+$ to the $\{0,1\}^r$ root sub-families — `50, 68, 88` kissing vectors on $E_6, E_7, E_8$ — preserves exact $|\Delta N| \le 1$).
   - **Regime B — Optimal Equal-Slope $2P$-Periodic ADE Crystal Hotel (`[PROVED (unconditional)]`):** Passing from $2\Lambda^+$ to the explicit $2P$-periodic root-lattice crystal $A_{\mathrm{per}} \subset \Lambda^+$ with Kac-governed block width $W = m_{\max}(\Lambda) + 1 = (2, 2, 3, 4, 5, 7)$ and $P = W|\Phi^+(\Lambda)| = (6, 12, 36, 144, 315, 840)$ unifies every sector to equal diagonal slope $\mathbf{c}^{(\nu)} = \mathbf{1}$ (`G_opt(z) = H_k((z_1\cdots z_r)^P) \sum_\nu (z^{a^{(\nu)}} - 1)(z_1\cdots z_r)^{W\nu}`), **completely annihilating the slope-splitting obstruction** and proving unconditionally:
     $$\boxed{\;\sup_{\mathbf{M} \in \mathbb{N}_0^r}\bigl|\Delta N_\Lambda^{\mathrm{opt}}(\mathbf{M})\bigr| \;=\; \mathbf{1} \qquad \bigl(\text{100\% of all kissing vectors — including ALL } \mathbf{240} \text{ roots of } E_8!\bigr),\;}$$
     with zero collisions, exact rational-ray $\mu = k - 1$ ($\forall$ odd $k \ge 5$), and `80`-dps exact $r$-dimensional mixed-partial $C^\infty$-flatness ($|\partial_{1\cdots 6} G_{E_6}| = 5.27 \times 10^{-237}$, $|\partial_{1\cdots 7} G_{E_7}| = 1.00 \times 10^{-197}$, $|\partial_{1\cdots 8} G_{E_8}| = 1.87 \times 10^{-156}$ at $h = 10^{-22}$).
3. **Infinite 4D Hurwitz $D_4$ ($O(4)$) & 8D Half-Integer Spinor $E_8$ ($O(8)$) Non-Congruent $D = 1$ Patterson Twins (Pillar 3):** Using the universal $O(d)$-invariant Gram identity $\|M_3(S)\|_F^2 = \frac{1}{|S|^2}\sum_{u, v \in S} (\tilde{u}\cdot\tilde{v})^3$ and 3rd-cumulant Minkowski polarization, we construct two explicit infinite 1-parameter full-dimensional $D = 1$ root-lattice homometric twin families ($\forall\, m \ge 1$):
   - **9-point 4D Hurwitz $D_4$ twins** $W_1^{(m)}, W_2^{(m)} \subset D_4$ (4D simplex volume $\frac{m}{6} > 0$, unit root move $\mathbf{e}_{D_4} = (1,1,0,0)$, identical 81-element 4D difference multiset) with exact positive $O(4)$-invariant Frobenius gap
     $$\boxed{\;\bigl\|M_3(W_1^{(m)})\bigr\|_F^2 - \bigl\|M_3(W_2^{(m)})\bigr\|_F^2 \;=\; \frac{10368\, m^2 + 6912\, m + 1024}{729} \;>\; 0 \qquad (\forall\, m \ge 1);\;}$$
   - **21-point 8D half-integer spinor $E_8$ twins** $E_1^{(m)}, E_2^{(m)} \subset E_8$ (8D simplex volume $\frac{m}{5040} > 0$, genuine spinor root move $\mathbf{e}_{E_8} = (\frac{1}{2}, \dots, \frac{1}{2}) \in E_8 \setminus D_8$, identical 441-element 8D difference multiset) with exact positive $O(8)$-invariant Frobenius gap
     $$\boxed{\;\bigl\|M_3(E_1^{(m)})\bigr\|_F^2 - \bigl\|M_3(E_2^{(m)})\bigr\|_F^2 \;=\; \frac{4320\, m^2 + 2160\, m + 240}{343} \;>\; 0 \qquad (\forall\, m \ge 1),\;}$$
     certifying strict non-congruence under ALL of $\mathrm{Isom}(\mathbb{R}^4)$ and $\mathrm{Isom}(\mathbb{R}^8)$ (both proper rotations and improper reflections!).
4. **2D Five-Fold Penrose Tiling Stealth Phason Hotel via De Bruijn Pentagrid & Exact 10-Fold Bragg Preservation (Pillar 4):** On a genuine 2D 5-fold Penrose rhomb tiling constructed via de Bruijn's exact pentagrid dual ($\zeta_5 = e^{2\pi i/5}$, certified 10-fold Bragg rings at $\frac{2\phi^2}{5}$ and $\frac{2\phi^4}{5}$ to `0.03%`), we extract the infinite horizontal $y = 0$ Conway worm and prove that its opposite thin-thin-fat flippable degree-3 hexagons (`sum = 4`, $\Delta x = +\phi^{-1}$ vs. `sum = 1`, $\Delta x = -\phi^{-1}$; exact sub-unit flip distance $D_{\mathrm{flip}} = \phi^{-1} < 1$ preserving **100% of all unit rhomb edge lengths $= 1$**!) correspond to **exact $\frac{1}{2}$-translated fractional-part windows** $\{n/\phi\} \in (\frac{1}{\phi^2} + \frac{1}{2}, 1)$ vs. $(\frac{1}{\phi^2}, \frac{1}{2})$ of half-width $\frac{1}{4\phi^3} \approx 0.05902 > 0.03648 = \sum_{i=1}^\infty \frac{1}{2}\phi^{-3(i+1)}$. Applying our exact Fibonacci schedule $q_i = \frac{F_{3(i+1)}}{2}$ ($\mu = 2\phi$, starting at $n_0 = 8$) locks **100% of all infinite subsets $S$** inside the flippable-hexagon windows (verified across `4,096/4,096` subsets and matched 8/8 against the actual de Bruijn pentagrid), proves **100% preservation of the ENTIRE 2D 10-fold pure-point Bragg spectrum** at the **faster-than-1D rate** $|\eta_B^{(R)} - \eta_A^{(R)}| = O(R^{\delta_{\mathrm{Fib}} - 2}) = O(R^{-1.51986}) \to 0$, and uncovers an **exact 2D algebraic additivity & Even-Odd Bragg Parity Dichotomy**: maximal coherent Cantor Halo $S_\Delta \asymp R_m^{2\delta_{\mathrm{Fib}}}$ (slope `0.96105` vs. exact `0.96028`) at odd half-harmonics & bright 10-fold peaks $(\frac{2\phi^2}{5}, 0)$ versus **super-exponential stealth suppression** $S_\Delta(R_m; s\,\mathbf{k}_{\mathrm{even}}^*) = O_s(\phi^{-3m^2}) \to 0$ (`1.09e-42` at $m = 9$) along the exact 10-fold Penrose Bragg peak $\mathbf{k}_{\mathrm{even}}^* = 2(\mathbf{e}_1^* + \mathbf{e}_4^*) - \mathbf{e}_0^* = (\frac{2}{\sqrt{5}\phi^2}, 0) \in \mathcal{M}^*$!

---

## 0. Epistemic Provenance Legend & Prior Art Citations

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph from first principles and explicitly `[CITED]` theorems. |
| **`[PROVED (computer-assisted)]`** | Proof incorporating exact integer/`Fraction` arithmetic, exact Weyl BFS, exact witness-box evaluation, or exact finite verification in [`verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py`](file:///D:/Math/operator_theory/scratch/verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py) (`7 / 7` PASS, `49,532` checks, `0` failed, `5.24 s`). |
| **`[CITED]`** | Published theorem (Bourbaki *Lie Groups and Lie Algebras* Ch. IV–VI, Kac 1990, Rosenblatt–Seymour 1982, de Bruijn 1981, Hof 1995 / Baake–Grimm 2013) or verified predecessor monographs [`mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md`](file:///D:/Math/operator_theory/theorems/mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md) and [`higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md`](file:///D:/Math/operator_theory/theorems/higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md). |
| **`[NUMERICAL]`** | High-precision `50`–`80`-dps `mpmath` or finite-disk Penrose diffraction computation corroborating exact theorems; never substituted for a proof. |
| **`[NULL]`** | Proved obstruction, counterexample, or structural impossibility (e.g., Parity-Induced Slope-Splitting Obstruction forbidding $|\Delta N| \le 1$ on $2\Lambda^+$ once any mixed-parity root is activated; exact sub-unit flip displacement $D_{\mathrm{flip}} \in \{\phi^{-1}, \phi^{-2}\} < 1$ rather than $1$ for all 3-rhomb Penrose hexagon flips). |
| **`[OPEN]`** | Genuine open mathematical frontier sharply delimited (§5.3). |

---

## 1. Pillar 1 — Exact Programmatic Construction & Kac-Mark Anatomy of Simply-Laced ADE Root Systems (`Suite 1`)

Let $\Lambda \in \{A_n (n \ge 2),\; D_n (n \ge 4),\; E_6, E_7, E_8\}$ be an irreducible simply-laced root system of rank $r$ with Bourbaki Dynkin diagram $\Gamma(\Lambda)$, simple roots $\alpha_1, \dots, \alpha_r$, and symmetric Cartan matrix $C_{ij} = \langle \alpha_i, \alpha_j \rangle = 2\delta_{ij} - A_{ij}$ (so every root $a = \sum_{j=1}^r a_j \alpha_j \in \Phi(\Lambda)$ has squared norm $a^\mathsf{T} C a = 2$, rescaled by $1/\sqrt{2}$ to unit kissing length $D = 1$). Because $\Lambda$ is simply-laced, for every positive root $v \in \Phi^+(\Lambda)$ and simple index $i$, the simple reflection $s_i(v) = v - (Cv)_i e_i$ satisfies $(Cv)_i \in \{-1, 0, +1\}$ for $v \neq e_i$; hence pure exact integer BFS starting from $\{e_1, \dots, e_r\}$ and adjoining $v + e_i$ whenever $(Cv)_i = -1$ generates 100% of $\Phi^+(\Lambda)$ with zero floating-point arithmetic.

### 1.1 Proposition 1.1: Universal Parity-Support & Non-$\{0, 1\}$ Even-Entry Lemma (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Suite `1`)

**Proposition 1.1 (ADE Root Parity-Support & Even-Entry Law; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Suite `1`).**
1. *(Universal Odd-Coordinate Existence, `[PROVED (unconditional)]`):* *Every root $a = (a_1, \dots, a_r) \in \Phi(\Lambda)$ of ANY simply-laced root system has at least one **odd** simple-root coordinate ($a \not\equiv \mathbf{0} \pmod 2$).*
2. *(Universal Non-$\{0, 1\}$ Even-Entry Property, `[PROVED (unconditional)]` for $A_n, D_n$ + `[PROVED (computer-assisted)]` for $E_6, E_7, E_8$):* *Every positive root $a \in \Phi^+(\Lambda)$ with $\max_j a_j \ge 2$ possesses at least one **even nonzero** coordinate $a_j \in \{2, 4, 6\}$. Equivalently, no simply-laced positive root has entries lying solely in $\{0, 1, 3, 5\}$ with $\max_j a_j \ge 3$.*

*Proof.*
(1) If $a = 2 b$ for some $b \in \mathbb{Z}^r$, then $2 = a^\mathsf{T} C a = 4(b^\mathsf{T} C b)$. Since $C$ has even diagonal $2$ and symmetric integer off-diagonal entries, $b^\mathsf{T} C b = 2\sum b_i^2 + 2\sum_{i<j} C_{ij} b_i b_j \in 2\mathbb{Z}$, forcing $2 = 4(b^\mathsf{T} C b) \in 8\mathbb{Z}$, a contradiction.
(2) For $A_n$, every positive root lies in $\{0, 1\}^n$ (vacuous). For $D_n$, every positive root has entries in $\{0, 1, 2\}$, so $\max_j a_j \ge 2 \iff \exists j: a_j = 2$. For $E_6, E_7, E_8$, Suite `1` exhaustively verifies `even_nz_count == non01_count` across all `36, 63, 120` positive roots (`11 = 11`, `29 = 29`, `76 = 76`). $\blacksquare$

#### Table 1.1 — Exact Certified Simply-Laced ADE Root-System & Kac-Mark Atlas (`Suite 1`)

| Root System $\Lambda$ | Rank $r$ | $\det(C)$ | $|\Phi^+|$ | Kissing $2|\Phi^+|$ | Coxeter $h$ | Highest Root $\theta = (m_1, \dots, m_r)$ (Bourbaki) | $m_{\max}$ | $N_{\ge 2}(\Lambda)$ | Exact $\max_i a_i$ Distribution $\{k : \text{count}\}$ | Non-$\{0,1\}$ Roots |
|:---:|:---:|:---:|---:|---:|---:|---|:---:|:---:|---|---:|
| **$A_2$** | $2$ | $3$ | $3$ | $6$ | $3$ | $(1, 1)$ | $1$ | $0$ | `{1: 3}` | $0$ |
| **$A_3$** | $3$ | $4$ | $6$ | $12$ | $4$ | $(1, 1, 1)$ | $1$ | $0$ | `{1: 6}` | $0$ |
| **$D_4$** | $4$ | $4$ | $12$ | $24$ | $6$ | $(1, 2, 1, 1)$ | $2$ | $1$ | `{1: 11, 2: 1}` | $1$ |
| **$D_5$** | $5$ | $4$ | $20$ | $40$ | $8$ | $(1, 2, 2, 1, 1)$ | $2$ | $2$ | `{1: 17, 2: 3}` | $3$ |
| **$D_6$** | $6$ | $4$ | $30$ | $60$ | $10$ | $(1, 2, 2, 2, 1, 1)$ | $2$ | $3$ | `{1: 24, 2: 6}` | $6$ |
| **$E_6$** | $6$ | $3$ | $36$ | $72$ | $12$ | $(1, 2, 2, 3, 2, 1)$ | $3$ | $4$ | **`{1: 25, 2: 9, 3: 2}`** | **`11`** |
| **$E_7$** | $7$ | $2$ | $63$ | $126$ | $18$ | $(2, 2, 3, 4, 3, 2, 1)$ | $4$ | $6$ | **`{1: 34, 2: 18, 3: 8, 4: 3}`** | **`29`** |
| **$E_8$** | $8$ | $1$ | $120$ | $240$ | $30$ | $(2, 3, 4, 6, 5, 4, 3, 2)$ | $6$ | $8$ | **`{1: 44, 2: 30, 3: 20, 4: 15, 5: 6, 6: 5}`** | **`76`** |

*(Bourbaki node conventions for $E_r$: spine $1\text{--}3\text{--}4\text{--}\cdots\text{--}r$ with branch $2\text{--}4$; every root satisfies $v^\mathsf{T} C v = 2$, $2|\Phi^+| = r h$, and $s_i(\Phi) = \Phi$ in Suite `1`.)*

---

## 2. Pillar 2 — The Two-Part Universal ADE Kac-Mark Hyperbox Discrepancy Theorem (`Suites 2–3`)

Identify $\Lambda \cong \mathbb{Z}^r$ via the simple-root $\mathbb{Z}$-basis $\alpha_1, \dots, \alpha_r$, so every move $\mathbf{x} \leftrightarrow \mathbf{x} + a$ ($a \in \Phi^+(\Lambda)$) has exact Euclidean kissing length $D = 1$. Fix any odd Mahler base $k \ge 3$ and $H_k(u) := \prod_{i=1}^\infty (1 - u^{k^i}) = \sum_{S \subset \mathbb{N}\text{ finite}} (-1)^{|S|} u^{e(S)}$, where $\mathcal{E}_k := \{e(S) = \sum_{i\in S} k^i\}$ has $e(S) \equiv |S| \pmod 2$ and minimum pairwise gap $k \ge 3$. For any hyperbox $B(\mathbf{M}) := \prod_{j=1}^r [0, M_j)$ ($\mathbf{M} \in \mathbb{N}_0^r$), let $\Delta N(\mathbf{M}) := |B_{\text{hotel}} \cap B(\mathbf{M})| - |A_{\text{base}} \cap B(\mathbf{M})|$.

### 2.1 Theorem 2.1: Canonical Pure-Checkerboard $2\Lambda^+$ Hotels, Parity-Induced Slope-Splitting Obstruction, & Exact Sharp Discrepancy $\min(r, 1 + N_{\ge 2}(\Lambda))$ (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Suite `2`)

On the fixed period-2 checkerboard $2\Lambda^+ = (2\mathbb{N}_0)^r$, a diagonal Mahler sector $G_\nu(\mathbf{z}) = (\mathbf{z}^{a^{(\nu)}} - 1)\mathbf{z}^{2\mathbf{s}^{(\nu)}} H_k(\mathbf{z}^{P\mathbf{c}^{(\nu)}})$ ($P$ odd, $\mathbf{c}^{(\nu)} \in \mathbb{Z}_{>0}^r$) is a valid binary $D = 1$ rearrangement on $2\Lambda^+$ **if and only if** the parity lock
$$c_j^{(\nu)} \;\equiv\; a_j^{(\nu)} \pmod{2} \qquad (\forall\, j = 1, \dots, r) \tag{2.1}$$
holds (when $e$ is even, $\mathbf{u}(e) = P e \mathbf{c}^{(\nu)} + 2\mathbf{s}^{(\nu)} \in 2\Lambda^+$ and $\mathbf{u}(e) + a^{(\nu)} \notin 2\Lambda^+$ by Proposition 1.1(1); when $e$ is odd, $\mathbf{u}(e) + a^{(\nu)} \in 2\Lambda^+$ and $\mathbf{u}(e) \notin 2\Lambda^+$ by (2.1)).

Define the **Disjoint-Block $2\Lambda^+$ ADE Hotel** activating **100% of all $R = |\Phi^+(\Lambda)|$ positive roots** ($2R$ kissing vectors) by choosing the minimal even block width $W := 2\lceil (m_{\max} + 1)/2\rceil$ and odd modulus $P := W R + 1$, and for each sector $\nu \in \{0, \dots, R - 1\}$ with root $a^{(\nu)} \in \Phi^+(\Lambda)$:
$$c_j^{(\nu)} := \begin{cases} 1 & (a_j^{(\nu)} \text{ odd}), \\ 2 & (a_j^{(\nu)} \text{ even}), \end{cases} \qquad 2 s_j^{(\nu)} := \begin{cases} W\nu & (a_j^{(\nu)} \text{ odd}), \\ W\nu + 2P & (a_j^{(\nu)} \text{ even}), \end{cases} \tag{2.2}$$
with $G_\Lambda^{(2\Lambda^+)}(\mathbf{z}) := \sum_{\nu = 0}^{R-1} (\mathbf{z}^{a^{(\nu)}} - 1)\,\mathbf{z}^{2\mathbf{s}^{(\nu)}} H_k(\mathbf{z}^{P\mathbf{c}^{(\nu)}})$.

**Theorem 2.1 (Canonical $2\Lambda^+$ ADE Discrepancy Law & Parity-Induced Slope-Splitting Obstruction; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Suite `2`).**
1. *(Zero Collisions & All-Kissing-Vector Binary Validity, `[PROVED (unconditional)]`):* *For every simply-laced ADE root system $\Lambda$, every site $\mathbf{x} = \mathbf{u}^{(\nu)}(e) + \delta a^{(\nu)}$ ($\delta \in \{0, 1\}$) touched by Sector $\nu$ satisfies*
   $$\bigl(\min_{1 \le j \le r} x_j\bigr) \bmod P \;\in\; \bigl[W\nu,\; W\nu + m_{\max}\bigr], \tag{2.3}$$
   *which are $R$ pairwise disjoint intervals modulo $P$. Hence all $R$ sectors are 100% collision-free and binary parity-locked to $2\Lambda^+$, activating all $6, 12, 24, 40, 60, 72, 126, 240$ kissing vectors of $A_2, A_3, D_4, D_5, D_6, E_6, E_7, E_8$.*
2. *(Parity-Induced Slope-Splitting Obstruction on $2\Lambda^+$, `[NULL]`, `[PROVED (unconditional)]`):* *By Proposition 1.1, EVERY non-$\{0, 1\}$ positive root $a$ contains BOTH an odd coordinate $a_{j_1}$ and a nonzero even coordinate $a_{j_2} \ge 2$. Condition (2.1) forces $c_{j_1} \neq c_{j_2}$ in ANY diagonal Mahler hotel on $2\Lambda^+$, decoupling $M_{j_1}$ and $M_{j_2}$ at large scales and obstructing $|\Delta N| \le 1$ whenever a non-$\{0, 1\}$ root is combined with $\sum_{j=1}^r \alpha_j = (1, \dots, 1) \in \Phi^+$. Restricting $2\Lambda^+$ to the $\{0, 1\}^r$ root sub-family ($25, 34, 44$ sectors = $50, 68, 88$ kissing vectors on $E_6, E_7, E_8$) preserves exact $|\Delta N| \le 1$.*
3. *(Exact Sharp Universal ADE Discrepancy Law on $2\Lambda^+$, `[PROVED (unconditional)]` for $A_n, D_n$ + `[PROVED (computer-assisted)]` for $E_6, E_7, E_8$):* *Let $N_{\ge 2}(\Lambda) := \#\{i \in \{1, \dots, r\} : m_i(\theta_\Lambda) \ge 2\}$ be the number of Dynkin nodes whose highest-root Kac mark is at least $2$. For EVERY simply-laced ADE root system $\Lambda$, the exact sharp hyperbox discrepancy ceiling of $G_\Lambda^{(2\Lambda^+)}$ is*
   $$\boxed{\;\sup_{\mathbf{M} \in \mathbb{N}_0^r}\bigl|\Delta N_\Lambda^{(2\Lambda^+)}(\mathbf{M})\bigr| \;=\; \min\!\bigl(r,\; 1 + N_{\ge 2}(\Lambda)\bigr) \;=\; \begin{cases} 1 & (A_n,\; n \ge 2), \\ n - 2 & (D_n,\; n \ge 4), \\ \mathbf{5} & (E_6), \\ \mathbf{7} & (E_7), \\ \mathbf{8} & (E_8).\end{cases}\;} \tag{2.4}$$

*Proof.*
(1) By Proposition 1.1(1), every root $a^{(\nu)}$ has at least one odd entry $j_1$, where $x_{j_1} = P e + W\nu + \delta a_{j_1}^{(\nu)} \in [P e + W\nu,\; P e + W\nu + m_{\max}]$. For every even entry $l$, $x_l = 2 P e + W\nu + 2P + \delta a_l^{(\nu)} \ge P e + W\nu + 2P > P e + W\nu + m_{\max} \ge x_{j_1}$, proving (2.3). Within each sector, $e_2 - e_1 \ge k \ge 3$ separates pairs by $\ge 3P - m_{\max} > 0$.

(3) *(Upper bound $\le \min(r, 1 + N_{\ge 2}(\Lambda))$):* Fix any box $\mathbf{M} \in \mathbb{N}_0^r$. A sector $\nu$ fires at $\mathbf{M}$ iff for its unique candidate $e \in \mathcal{E}_k$, $u_j^{(\nu)}(e) < M_j$ ($\forall j$) and $\exists j_0$ ($a_{j_0}^{(\nu)} \ge 1$) with $M_{j_0} \le u_{j_0}^{(\nu)}(e) + a_{j_0}^{(\nu)}$. Since $u_{j_0}^{(\nu)}(e) \equiv W\nu \pmod P$, this forces
$$M_{j_0} \bmod P \;\in\; \bigl[W\nu + 1,\; W\nu + a_{j_0}^{(\nu)}\bigr] \;\subseteq\; \bigl[W\nu + 1,\; W\nu + m_{\max}\bigr]. \tag{2.5}$$
Because the $R$ residue blocks $[W\nu + 1, W\nu + m_{\max}] \pmod P$ are pairwise disjoint, **each coordinate $j \in \{1, \dots, r\}$ can trigger at most ONE sector** (immediately proving $|\Delta N(\mathbf{M})| \le r$). Moreover, if sector $\nu$ fires via an **odd** coordinate $a_{j_0}^{(\nu)}$, then every even coordinate $l$ satisfies $M_l > 2 P e + W\nu + 2P > P e + W\nu + m_{\max} \ge M_{j_0}$ while every odd coordinate $l$ satisfies $M_l > P e + W\nu$, forcing $M_{\min} \bmod P \in [W\nu + 1, W\nu + m_{\max}]$. Hence **at most ONE sector in total can fire via an odd coordinate**! Every remaining simultaneously firing sector must fire via an **even nonzero** coordinate $a_{j_0}^{(\nu)} \in \{2, 4, 6\}$, which can ONLY occur at one of the $N_{\ge 2}(\Lambda)$ Dynkin nodes with $m_{j_0}(\theta_\Lambda) \ge 2$. Therefore $|\Delta N(\mathbf{M})| \le \min(r, 1 + N_{\ge 2}(\Lambda))$ universally!

*(Necessary & sufficient chain condition + sharp attainment):* If sectors $\nu_0$ (odd-firing at $j_0$) and $\nu_1, \dots, \nu_t$ (even-firing at $j_1, \dots, j_t$ ordered by $e_1 < \dots < e_t$) fire simultaneously with the same sign:
- $u_{j_p}^{(\nu_q)}(e_q) < M_{j_p} \approx 2 P e_p < 2 P e_q$ ($1 \le p < q$) forces $c_{j_p}^{(\nu_q)} = 1$ (i.e., $a_{j_p}^{(\nu_q)}$ odd); similarly $a_{j_0}^{(\nu_q)}$ must be odd and $e_q < e_0$.
- Conversely, $u_{j_q}^{(\nu_0)}(e_0) < M_{j_q} \approx 2 P e_q$ with $e_0 > e_q$ forces $c_{j_q}^{(\nu_0)} = 1$ (i.e., $a_{j_q}^{(\nu_0)}$ odd for ALL $q = 1, \dots, t$).
- Because $\nu_0 = (1, 1, \dots, 1) \in \Phi^+(\Lambda)$ has ALL $r$ entries odd, ANY chain of distinct nodes $(j_0, j_1, \dots, j_t)$ and roots $\nu_q$ with $a_{j_q}^{(\nu_q)} \in \{2, 4, 6\}$ and $a_{j_p}^{(\nu_q)}$ odd ($\forall p < q$) is realized by choosing odd-parity Cantor indices $e_1 < e_2 < \dots < e_t < e_0 < 2 e_1$ (explicitly, $e_0 = 3^{14} + 3^{13} + 3^{12}$ and $e_q = 3^{14} + 3^{q+1} + 3^1$, $1 \le q \le t$), setting $M_{j_0} = P e_0 + W\nu_0 + 1$, $M_{j_q} = 2 P e_q + W\nu_q + 2P + 1$, and setting any unused coordinate $M_l = 10 \max M + 100 P$.
  - For $D_n$ ($n \ge 4$), $\nu_0 = (1, \dots, 1)$ at $j_0 = n$ together with the $n - 3$ roots $(0^{q-1}, 1, 2^{n-2-q}, 1, 1)$ ($q = 1, \dots, n - 3$) yields an explicit chain of length $n - 2$ for ALL $n \ge 4$.
  - For $E_6, E_7, E_8$, Suite `2` constructs the explicit maximal chains of lengths **`5, 7, 8`** and evaluates $\Delta N(\mathbf{M}^*)$ directly over all $R$ sectors (exact over all infinite $\mathcal{E}_3$), certifying exact attainment $\Delta N(\mathbf{M}^*) = +5, +7, +8$! $\blacksquare$

> **Explicit Certified Maximal Chains Attaining $+5, +7, +8$ on $E_6, E_7, E_8$ (`Suite 2`, Bourbaki 1-indexed nodes):**
> - **$E_6$ ($\Delta N(\mathbf{M}^*) = +5$):** Node 6: `(0,1,1,1,1,1)`; Node 2: `(1,2,2,3,2,1)`; Node 3: `(1,1,2,2,1,1)`; Node 5: `(0,1,1,2,2,1)`; Node 4: `(0,1,1,2,1,1)`.
> - **$E_7$ ($\Delta N(\mathbf{M}^*) = +7$):** Node 7: `(1,1,1,1,1,1,1)`; Node 1: `(2,2,3,4,3,2,1)`; Node 2: `(1,2,2,3,2,1,1)`; Node 3: `(1,1,2,2,1,1,1)`; Node 6: `(1,1,1,2,2,2,1)`; Node 5: `(1,1,1,2,2,1,1)`; Node 4: `(1,1,1,2,1,1,1)`.
> - **$E_8$ ($\Delta N(\mathbf{M}^*) = +8$):** Node 2: `(1,1,1,1,1,1,1,1)`; Node 5: `(0,1,1,2,2,1,0,0)`; Node 7: `(1,1,2,3,3,2,2,1)`; Node 8: `(2,3,4,6,5,4,3,2)`; Node 1: `(2,3,4,6,5,4,3,1)`; Node 6: `(1,1,2,3,3,2,1,1)`; Node 3: `(1,1,2,2,1,1,1,1)`; Node 4: `(1,1,1,2,1,1,1,1)`.

---

### 2.2 Theorem 2.2: Optimal Equal-Slope $2P$-Periodic ADE Crystal Hotel — Exact $|\Delta N| \le 1$ Across ALL 240 Roots of $E_8$! (`[PROVED (unconditional)]`, Suite `3`)

Can we **completely defeat** the $2\Lambda^+$ slope-splitting obstruction without losing periodicity of the base crystal? **YES — by upgrading from period $2$ to period $2P$!**

For any simply-laced ADE root system $\Lambda$ of rank $r$ with $R = |\Phi^+(\Lambda)|$ positive roots and highest-root maximum Kac mark $m_{\max} = \max_i m_i(\theta_\Lambda)$, set:
$$\boxed{\;W(\Lambda) \;:=\; m_{\max}(\Lambda) + 1, \qquad P(\Lambda) \;:=\; W(\Lambda)\, R \;=\; \bigl(m_{\max}(\Lambda) + 1\bigr)\,|\Phi^+(\Lambda)|.\;} \tag{2.6}$$
In $(\mathbb{Z}/2P\mathbb{Z})^r$, define the two $2R$-element residue sets (writing $\mathbf{1} = (1, \dots, 1)$):
$$\mathcal{R}_+ := \bigl\{W\nu\,\mathbf{1},\; (P + W\nu)\mathbf{1} + a^{(\nu)} : 0 \le \nu < R\bigr\}, \qquad \mathcal{R}_- := \bigl\{W\nu\,\mathbf{1} + a^{(\nu)},\; (P + W\nu)\mathbf{1} : 0 \le \nu < R\bigr\}, \tag{2.7}$$
and let $A_{\mathrm{per}} \subset \mathbb{N}_0^r$ be the **$2P$-periodic crystal** containing every $\mathbf{n} \in \mathbb{N}_0^r$ with $\mathbf{n} \bmod 2P \in \mathcal{R}_+$, excluding every $\mathbf{n}$ with $\mathbf{n} \bmod 2P \in \mathcal{R}_-$, and agreeing with $2\Lambda^+$ on all remaining residue classes mod $2P$. Define the **Equal-Slope Optimal ADE Hotel** $B_\Lambda^{\mathrm{opt}}$ by
$$\boxed{\;G_\Lambda^{\mathrm{opt}}(\mathbf{z}) \;:=\; F_{B_\Lambda^{\mathrm{opt}}}(\mathbf{z}) - F_{A_{\mathrm{per}}}(\mathbf{z}) \;=\; H_k\!\left((z_1 \cdots z_r)^P\right) \sum_{\nu = 0}^{R - 1}\bigl(\mathbf{z}^{a^{(\nu)}} - 1\bigr)\,(z_1 \cdots z_r)^{W\nu}.\;} \tag{2.8}$$

**Theorem 2.2 (Optimal Equal-Slope $2P$-Periodic ADE Hotel: Exact $|\Delta N| \le 1$ Across ALL Kissing Vectors of $A_n, D_n, E_6, E_7, E_8$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Suite `3`).**
*For EVERY irreducible simply-laced ADE root system $\Lambda \in \{A_n, D_n, E_6, E_7, E_8\}$ and EVERY odd integer $k \ge 3$:*
1. *(Exact $4R$-Class Separation & Collision-Free Binary $D = 1$ Bijection):* *All $4R$ residue vectors in $\mathcal{R}_+ \cup \mathcal{R}_-$ are **100% pairwise distinct** in $(\mathbb{Z}/2P\mathbb{Z})^r$ (and $\mathcal{R}_+ \cap \mathcal{R}_- = \emptyset$). Consequently, $B_\Lambda^{\mathrm{opt}}$ is a strictly binary, collision-free $D = 1$ rearrangement of $A_{\mathrm{per}}$ activating **100% of all kissing vectors** $\pm a \in \Phi(\Lambda)$ (`72` on $E_6$, `126` on $E_7$, **`240` on $E_8$**).*
2. *(Exact Optimal Unit Hyperbox Discrepancy $|\Delta N| \le 1$ Everywhere!):* *For **EVERY** hyperbox $\mathbf{M} = (M_1, \dots, M_r) \in \mathbb{N}_0^r$,*
   $$\boxed{\;\bigl|\Delta N_\Lambda^{\mathrm{opt}}(\mathbf{M})\bigr| \;\le\; \mathbf{1} \qquad \bigl(\text{with } \sup_{\mathbf{M}} |\Delta N_\Lambda^{\mathrm{opt}}(\mathbf{M})| = \mathbf{1}\bigr).\;} \tag{2.9}$$
3. *(Exact $r$-Dimensional Mixed-Partial $C^\infty$-Flatness & Non-Liouville Rational-Ray Measure):* *For EVERY multi-index $\mathbf{j} \in \mathbb{N}_0^r$, $\lim_{\mathbf{r} \uparrow \mathbf{1}} \partial^{\mathbf{j}} G_\Lambda^{\mathrm{opt}}(\mathbf{r}) = 0$ uniformly on $(1/2, 1)^r$; and along any positive rational ray $r_j = b^{-d_j}$ ($b \ge 2$, $d_j \in \mathbb{Z}_{>0}$), $G_\Lambda^{\mathrm{opt}}(\mathbf{r})$ is a nonzero rational multiple of $H_k(b^{-P\sum d_j})$, inheriting exact irrationality measure $\mu = k - 1$ ($\forall$ odd $k \ge 5$, $\in [2, 4]$ for $k = 3$).*

*Proof.*
(1) Every coordinate of $W\nu\mathbf{1} + \delta a^{(\nu)}$ lies in $[W\nu,\, W\nu + m_{\max}] = [W\nu,\, W(\nu+1) - 1] \subset [0, P - 1]$, while every coordinate of $(P + W\nu)\mathbf{1} + \delta a^{(\nu)}$ lies in $[P + W\nu,\, P + W(\nu+1) - 1] \subset [P, 2P - 1]$. These $2R$ intervals are pairwise disjoint in $\{0, \dots, 2P - 1\}$, separating all pairs $(\nu, \text{parity})$, and within each $(\nu, \text{parity})$, $a^{(\nu)} \neq \mathbf{0}$ separates $\delta = 0$ from $\delta = 1$. Since $P e \equiv 0 \pmod{2P}$ for even $e$ and $P e \equiv P \pmod{2P}$ for odd $e$, parity locking to $A_{\mathrm{per}}$ is exact; within each sector, $e_2 - e_1 \ge k \ge 3$ gives gap $\ge 3P - m_{\max} > 0$.
(2) Fix any $\mathbf{M} \in \mathbb{N}_0^r$ with $M_{\min} := \min_j M_j \ge 1$ (if $M_{\min} = 0$, $B(\mathbf{M}) = \emptyset$ and $\Delta N = 0$). A pair $(\mathbf{u}^{(\nu)}(e), \mathbf{v}^{(\nu)}(e)) = ((Pe + W\nu)\mathbf{1},\; (Pe + W\nu)\mathbf{1} + a^{(\nu)})$ contributes $\pm 1$ to $\Delta N(\mathbf{M})$ iff $\mathbf{u}^{(\nu)}(e) \in B(\mathbf{M})$ and $\mathbf{v}^{(\nu)}(e) \notin B(\mathbf{M})$, i.e.:
- $\forall j:\; Pe + W\nu < M_j \iff Pe + W\nu \le M_{\min} - 1$, AND
- $\exists j_0:\; M_{j_0} \le Pe + W\nu + a_{j_0}^{(\nu)} \implies M_{\min} \le M_{j_0} \le Pe + W\nu + m_{\max} = Pe + W\nu + W - 1$.
Combining both inequalities gives
$$Pe + W\nu \;\le\; M_{\min} - 1 \;\le\; Pe + W\nu + W - 2 \;<\; Pe + W(\nu + 1) \;\le\; P(e + 1).$$
Dividing $M_{\min} - 1$ by $P$ determines $e = \lfloor (M_{\min} - 1)/P \rfloor$ **uniquely**, and dividing the remainder $(M_{\min} - 1) \bmod P$ by $W$ determines $\nu = \lfloor ((M_{\min} - 1) \bmod P)/W \rfloor$ **uniquely**! Hence **at most ONE pair $(\nu, e)$ in the entire root system can fire at $\mathbf{M}$**, proving $|\Delta N_\Lambda^{\mathrm{opt}}(\mathbf{M})| \le 1$ unconditionally!
(3) Because $u = r_1 \cdots r_r \uparrow 1^-$ uniformly on $(1/2, 1)^r$ and $H_k(u^P)$ has all derivatives vanishing as $u \uparrow 1^-$ ([`mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md`](file:///D:/Math/operator_theory/theorems/mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md) Theorem 1.2), the multivariate Leibniz rule forces $\partial^{\mathbf{j}} G_\Lambda^{\mathrm{opt}}(\mathbf{r}) \to 0$ for all $\mathbf{j} \in \mathbb{N}_0^r$; the rational-ray irrationality measure follows immediately from the factored form (2.8) and Theorem 1.3 of the same monograph. $\blacksquare$

#### Table 2.1 — Unified ADE Kac-Mark Comparison & `80`-dps Mixed-Partial Flatness (`Suites 2–3`)

| System $\Lambda$ | Kissing $2R$ | $2\Lambda^+$ Params $(W, P)$ | Sharp $2\Lambda^+$ $\max|\Delta N|$ | Opt $2P$-Crystal $(W, P, 2P)$ | Sharp Opt $\max|\Delta N|$ | `80`-dps $|G_{\mathrm{opt}}(\text{diag}, 10^{-18})|$ | `80`-dps $|\partial_{1\cdots r} G_{\mathrm{opt}}(\text{skew}, 10^{-18})|$ | `80`-dps $|\partial_{1\cdots r} G_{\mathrm{opt}}(\text{skew}, 10^{-22})|$ |
|:---:|---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| **$A_2$** | $6$ | $(2, 7)$ | **`1`** | $(2, 6, 12)$ | **`1`** | — | — | — |
| **$A_3$** | $12$ | $(2, 13)$ | **`1`** | $(2, 12, 24)$ | **`1`** | — | — | — |
| **$D_4$** | $24$ | $(4, 49)$ | **`2`** | $(3, 36, 72)$ | **`1`** | — | — | — |
| **$E_6$** | $72$ | $(4, 145)$ | **`5`** | $(4, 144, 288)$ | **`1`** | `4.053e-247` | `3.431e-121` | **`5.271e-237`** |
| **$E_7$** | $126$ | $(6, 379)$ | **`7`** | $(5, 315, 630)$ | **`1`** | `3.055e-234` | `5.808e-90` | **`1.001e-197`** |
| **$E_8$** | $240$ | $(8, 961)$ | **`8`** | $(7, 840, 1680)$ | **`1`** | `2.274e-219` | `2.369e-57` | **`1.869e-156`** |

---

## 3. Pillar 3 — Infinite 4D Hurwitz $D_4$ ($O(4)$) & 8D Spinor $E_8$ ($O(8)$) Non-Congruent $D = 1$ Patterson Homometric Twins (`Suites 4–5`)

### 3.1 Lemma 3.1: Universal $O(d)$ 3-Tensor Gram Identity & Minkowski Polarization (`[PROVED (unconditional)]`)

**Lemma 3.1 (Universal $O(d)$-Invariant 3-Tensor Gram Identity & Minkowski Polarization; `[PROVED (unconditional)]`).**
*For any finite set $S \subset \mathbb{R}^d$ with centroid $\bar{s} := \frac{1}{|S|}\sum_{u \in S} u$ and centered vectors $\tilde{u} := u - \bar{s}$, let $M_3(S) := \frac{1}{|S|}\sum_{u \in S} \tilde{u}^{\otimes 3} \in (\mathbb{R}^d)^{\otimes 3}$. Then:*
1. *(Exact Gram Formula & Full $\mathrm{Isom}(\mathbb{R}^d)$ Invariance):*
   $$\boxed{\;\bigl\|M_3(S)\bigr\|_F^2 \;=\; \frac{1}{|S|^2}\sum_{u, v \in S} (\tilde{u} \cdot \tilde{v})^3,\;} \tag{3.1}$$
   *which is manifestly invariant under ALL rigid motions $S \mapsto R S + t$ ($R \in O(d)$, both proper rotations $\det R = +1$ and improper reflections $\det R = -1$, and all $t \in \mathbb{R}^d$).*
2. *(Exact Quadratic Polarization for $D = 1$ Three-Point Minkowski Twins):* *If $S_1 = A + B$ and $S_2 = A + B^*$ have $|S_1| = |S_2| = 3|A|$, where $B = \{0, v, 2v + \mathbf{e}\}$ and $B^* = (2v + \mathbf{e}) - B = \{0, v + \mathbf{e}, 2v + \mathbf{e}\}$, then $S_1$ and $S_2$ have identical vector-difference multisets ($|P_{S_1}(\mathbf{z})|^2 \equiv |P_{S_2}(\mathbf{z})|^2$ on $\mathbb{T}^d$), admit a $D = \|\mathbf{e}\|/\sqrt{2}$ bijection moving $|A|$ points by $\mathbf{e}$, and satisfy the exact closed-form Frobenius gap*
   $$\boxed{\;\bigl\|M_3(S_1)\bigr\|_F^2 - \bigl\|M_3(S_2)\bigr\|_F^2 \;=\; 4\bigl\langle M_3(A), M_3(B)\bigr\rangle_F \;=\; \frac{4}{3|A|}\sum_{a \in A}\!\left[(\tilde{a}\cdot v)^2(\tilde{a}\cdot\mathbf{e}) + (\tilde{a}\cdot v)(\tilde{a}\cdot\mathbf{e})^2 + \frac{2}{9}(\tilde{a}\cdot\mathbf{e})^3\right].\;} \tag{3.2}$$

*Proof.*
(1) Expanding $\|M_3(S)\|_F^2 = \sum_{i,j,k=1}^d \bigl(\frac{1}{|S|}\sum_u \tilde{u}_i \tilde{u}_j \tilde{u}_k\bigr)^2 = \frac{1}{|S|^2}\sum_{u,v} (\sum_i \tilde{u}_i \tilde{v}_i)^3$ gives (3.1); $(R\tilde{u})\cdot(R\tilde{v}) = \tilde{u}\cdot\tilde{v}$ gives full $O(d)$ invariance in one line.
(2) By 3rd-cumulant additivity of independent uniform sums, $M_3(A + B) = M_3(A) + M_3(B)$ and $M_3(A + B^*) = M_3(A) - M_3(B)$, so $\|M_3(S_1)\|_F^2 - \|M_3(S_2)\|_F^2 = 4\langle M_3(A), M_3(B)\rangle_F$. The centered points of $B$ are $\{-v - \frac{1}{3}\mathbf{e},\; -\frac{1}{3}\mathbf{e},\; v + \frac{2}{3}\mathbf{e}\}$; the cubic $v^{\otimes 3}$ terms cancel identically, giving $\langle \tilde{a}^{\otimes 3}, M_3(B)\rangle_F = \frac{1}{3}\bigl[(\tilde{a}\cdot v + \frac{2}{3}\tilde{a}\cdot\mathbf{e})^3 - (\tilde{a}\cdot v + \frac{1}{3}\tilde{a}\cdot\mathbf{e})^3 - (\frac{1}{3}\tilde{a}\cdot\mathbf{e})^3\bigr] = \frac{1}{3}\bigl[(\tilde{a}\cdot v)^2(\tilde{a}\cdot\mathbf{e}) + (\tilde{a}\cdot v)(\tilde{a}\cdot\mathbf{e})^2 + \frac{2}{9}(\tilde{a}\cdot\mathbf{e})^3\bigr]$. Averaging over $a \in A$ yields (3.2). $\blacksquare$

---

### 3.2 Theorem 3.1: Infinite 9-Point 4D Hurwitz $D_4$ ($O(4)$) & 21-Point 8D Spinor $E_8$ ($O(8)$) Non-Congruent $D = 1$ Patterson Twins (`[PROVED (unconditional)]`, Suites `4–5`)

Recall $D_4 = \{x \in \mathbb{Z}^4 : \sum x_i \equiv 0 \pmod 2\}$ and $E_8 = \{x \in \mathbb{Z}^8 : \sum x_i \equiv 0 \pmod 2\} \cup \{x \in (\mathbb{Z} + \frac{1}{2})^8 : \sum x_i \equiv 0 \pmod 2\}$, where every kissing root has squared norm $2$ (unit length $D = 1$ after standard $1/\sqrt{2}$ rescaling).

**Theorem 3.1 (Infinite Full-Dimensional 4D $D_4$ & 8D Spinor $E_8$ Non-Congruent $D = 1$ Patterson Twins; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Suites `4–5`).**
1. *(Infinite 9-Point 4D Hurwitz $D_4$ Family, Suite `4`):* *Set $A_{D_4} := \{(0,0,0,0),\; (1,-1,0,0),\; (3,1,2,0)\} \subset D_4$, unit root $\mathbf{e}_{D_4} := (1,1,0,0) \in \Phi(D_4)$, and for every integer $m \ge 1$ set $v_m := (m, m, m, m) \in D_4$, $B_m := \{0, v_m, 2v_m + \mathbf{e}_{D_4}\}$, $W_1^{(m)} := A_{D_4} + B_m$, $W_2^{(m)} := A_{D_4} + B_m^*$. Then for EVERY $m \ge 1$:*
   - $|W_1^{(m)}| = |W_2^{(m)}| = 9$ (disjoint 4th coordinates $\{0\} \sqcup \{m\} \sqcup \{2m\}$), spanning all of $\mathbb{R}^4$ with exact 4D simplex volume $\frac{1}{24}|\det(a_1, a_2, v_m, \mathbf{e}_{D_4})| = \frac{4m}{24} = \frac{m}{6} > 0$;
   - Identical 81-element 4D vector-difference multiset, $|P_{W_1^{(m)}}(\mathbf{z})|^2 \equiv |P_{W_2^{(m)}}(\mathbf{z})|^2$ on $\mathbb{T}^4$, and exact $D = 1$ Hurwitz-root bijection (3 points move by $\mathbf{e}_{D_4}$, 6 fixed);
   - Strictly non-congruent under ALL of $\mathrm{Isom}(\mathbb{R}^4)$ ($SO(4)$ rotations AND improper reflections in $O(4)\setminus SO(4)$) via the exact positive Frobenius gap:
     $$\boxed{\;\bigl\|M_3(W_1^{(m)})\bigr\|_F^2 - \bigl\|M_3(W_2^{(m)})\bigr\|_F^2 \;=\; \frac{10368\, m^2 + 6912\, m + 1024}{729} \;>\; 0 \qquad (\forall\, m \ge 1).\;} \tag{3.3}$$
2. *(Infinite 21-Point 8D Half-Integer Spinor $E_8$ Family, Suite `5`):* *Set $A_{E_8} := \{0, a_1, \dots, a_6\} \subset E_8$ with $a_1 = (1,-1,0,0,0,0,0,0)$, $a_2 = (0,1,-1,0,0,0,0,0)$, $a_3 = (0,0,1,-1,0,0,0,0)$, $a_4 = (0,0,0,1,-1,0,0,0)$, $a_5 = (0,0,0,0,1,-1,0,0)$, $a_6 = (2,2,0,0,0,0,2,0)$, genuine **half-integer spinor root** $\mathbf{e}_{E_8} := (\frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}, \frac{1}{2}) \in E_8 \setminus D_8$, and for every integer $m \ge 1$ set $v_m := (m,m,m,m,m,m,m,3m) \in E_8$, $E_1^{(m)} := A_{E_8} + B_m$, $E_2^{(m)} := A_{E_8} + B_m^*$. Then for EVERY $m \ge 1$:*
   - $|E_1^{(m)}| = |E_2^{(m)}| = 21$ (disjoint 8th coordinates $\{0\} \sqcup \{3m\} \sqcup \{6m + \frac{1}{2}\}$, with 7 spinor points in $E_1^{(m)}$ and 14 spinor points in $E_2^{(m)}$!), spanning all of $\mathbb{R}^8$ with exact 8D simplex volume $\frac{1}{8!}|\det(a_1, \dots, a_6, v_m, \mathbf{e}_{E_8})| = \frac{8m}{40320} = \frac{m}{5040} > 0$;
   - Identical 441-element 8D vector-difference multiset, $|P_{E_1^{(m)}}(\mathbf{z})|^2 \equiv |P_{E_2^{(m)}}(\mathbf{z})|^2$ on $\mathbb{T}^8$, and exact $D = 1$ spinor-root bijection (7 points move by $\mathbf{e}_{E_8}$, 14 fixed);
   - Strictly non-congruent under ALL of $\mathrm{Isom}(\mathbb{R}^8)$ ($SO(8)$ AND improper $O(8)\setminus SO(8)$) via the exact positive Frobenius gap:
     $$\boxed{\;\bigl\|M_3(E_1^{(m)})\bigr\|_F^2 - \bigl\|M_3(E_2^{(m)})\bigr\|_F^2 \;=\; \frac{4320\, m^2 + 2160\, m + 240}{343} \;>\; 0 \qquad (\forall\, m \ge 1).\;} \tag{3.4}$$

*Proof.*
For $D_4$, $a_0 \cdot v_m = a_1 \cdot v_m = 0, a_2 \cdot v_m = 6m$ and $a_0 \cdot \mathbf{e} = a_1 \cdot \mathbf{e} = 0, a_2 \cdot \mathbf{e} = 4$; plugging centered values $(-2m, -2m, +4m)$ and $(-\frac{4}{3}, -\frac{4}{3}, +\frac{8}{3})$ directly into Lemma 3.1(2) yields $\frac{4}{9}[32 m^2 + \frac{64}{3} m + \frac{256}{81}] = \frac{10368 m^2 + 6912 m + 1024}{729}$. For $E_8$, $a_0..a_5$ all satisfy $a_i \cdot v_m = a_i \cdot \mathbf{e}_{E_8} = 0$ while $a_6 \cdot v_m = 6m$ and $a_6 \cdot \mathbf{e}_{E_8} = 3$; plugging six $(-V/7)$ and one $(+6V/7)$ into Lemma 3.1(2) yields $\frac{4}{21}\cdot\frac{30}{49}[108 m^2 + 54 m + 6] = \frac{4320 m^2 + 2160 m + 240}{343}$. Direct 64-component ($D_4$) and 512-component ($E_8$) tensor cross-checks plus exact rational Householder improper reflection & $SO(d)$ rotation invariance are certified in Suites `4` and `5`. $\blacksquare$

---

## 4. Pillar 4 — 2D Five-Fold Penrose Tiling Stealth Phason Hotel & Exact 10-Fold Bragg Preservation (`Suites 6–7`)

Let $\mathbf{e}_j := (\cos(2\pi j/5), \sin(2\pi j/5)) = \zeta_5^j \in \mathbb{R}^2$ ($j = 0, \dots, 4$) be the 5 unit star vectors, and consider de Bruijn's exact pentagrid dual Penrose rhomb tiling (`[CITED]` de Bruijn 1981, Baake–Grimm 2013) with symmetric generic shifts $\gamma = (0, \varepsilon, -\varepsilon, -\varepsilon, \varepsilon)$ ($\sum \gamma_j = 0$, $0 < \varepsilon \ll 1$; in Suites `6–7`, $\varepsilon = 10^{-5}$). Every vertex $\mathbf{m} \in \mathbb{Z}^5$ projects to $\pi_\parallel(\mathbf{m}) = \sum_{j=0}^4 m_j \mathbf{e}_j \in \mathbb{R}^2$ with 5D index sum $s(\mathbf{m}) = \sum m_j \in \{1, 2, 3, 4\}$, every rhomb edge is $\pm\mathbf{e}_j$ of exact Euclidean length $1$, and the 2D 10-fold Bragg Fourier module is $\mathcal{M}^* = \{\frac{2}{5}\sum_{j=0}^4 h_j \mathbf{e}_j : \mathbf{h} \in \mathbb{Z}^5\}$.

> **Strict Geometric Note on 2D Penrose Hexagon Flips (`[NULL]` / Exactness Clarification):** In a 2D Penrose rhomb tiling of unit edge length $1$, EVERY valid 3-rhomb hexagon flip replaces one interior degree-3 vertex $\mathbf{m}$ by $\mathbf{m}'$ while keeping 100% of all rhomb edges of exact length $= 1$. The ONLY two angle partitions of $180^\circ$ into three multiples of $36^\circ$ are $(36^\circ, 36^\circ, 108^\circ)$ (thin-thin-fat, exact vertex displacement $D_{\mathrm{flip}} = \mathbf{\phi^{-1} \approx 0.618034 < 1}$) and $(36^\circ, 72^\circ, 72^\circ)$ (fat-fat-thin, exact vertex displacement $D_{\mathrm{flip}} = \mathbf{\phi^{-2} \approx 0.381966 < 1}$). Thus a true rhomb-preserving Penrose hexagon flip is strictly **sub-unit** ($D_{\mathrm{flip}} = \phi^{-1} < 1$, hence $D \le 1$!), while every tiling edge before and after the flip retains exact unit length $1$.

### 4.1 Theorem 4.1: Exact Conway-Worm Half-Shift Window Lock & Fibonacci Stealth Phason Hotel on the 2D Penrose Tiling (`[PROVED (unconditional)]`, Suites `6–7`)

Along the infinite horizontal Conway worm $y = 0$, every vertex has $m_1 = m_4, m_2 = m_3$. Parameterizing by $n := -m_2 \in \mathbb{Z}$ and $p := -(m_1 + m_2) = \lfloor n/\phi \rfloor$ gives $\mathbf{m}(n, s) = (s + 2p,\; n - p,\; -n,\; -n,\; n - p)$ with exact parallel and perpendicular projections
$$x_\parallel(n, s) \;=\; s + \sqrt{5}\!\left(n + \frac{p}{\phi}\right), \qquad x_\perp(n, s) \;=\; s - \sqrt{5}\,\phi\left\{\frac{n}{\phi}\right\}. \tag{4.1}$$

**Theorem 4.1 (2D Five-Fold Penrose Conway-Worm Stealth Phason Hotel; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Suites `6–7`).**
*Let $q_i := \frac{F_{3(i+1)}}{2}$ ($i \ge 1$: `4, 17, 72, 305, 1292, ...`) be the Binet half-shift Fibonacci schedule ($\mu(H_{\mathrm{Fib}}(1/b)) = 2\phi$ exact, `[CITED]` [`higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md`](file:///D:/Math/operator_theory/theorems/higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md) Theorem 4.1), and start at worm index $n_0 = 8$ ($\{8/\phi\} = 0.944272$).*
1. *(Exact $\frac{1}{2}$-Translated Flippable-Hexagon Windows & 100% Infinite Lock):* *Along $y = 0$, the opposite thin-thin-fat flippable degree-3 hexagons (`sum = 4`, $\mathbf{m}' - \mathbf{m} = (-1, 0, -1, -1, 0)$, $\Delta x = +\phi^{-1}$; vs. `sum = 1`, $\mathbf{m}' - \mathbf{m} = (+1, 0, +1, +1, 0)$, $\Delta x = -\phi^{-1}$) occupy the exact $\frac{1}{2}$-shifted windows*
   $$\boxed{\;I_{4\to 1} \;=\; \left(\frac{1}{\phi^2} + \frac{1}{2},\; 1\right) \;=\; (0.881966,\; 1), \qquad I_{1\to 4} \;=\; \left(\frac{1}{\phi^2},\; \frac{1}{2}\right) \;=\; (0.381966,\; 0.5),\;} \tag{4.2}$$
   *of exact width $\frac{1}{2\phi^3} \approx 0.118034$ and half-width $\frac{1}{4\phi^3} \approx 0.059017$. Because the total infinite Binet drift satisfies $\sum_{i=1}^\infty \frac{1}{2}\phi^{-3(i+1)} = \frac{\phi^{-6}}{2(1 - \phi^{-3})} \approx \mathbf{0.036475} < 0.059017$, EVERY subset $S \subset \mathbb{N}$ locks $n(S) = 8 + \sum_{i\in S} q_i$ strictly inside $I_{4\to 1}$ for even $|S|$ ($\{n/\phi\} \in [0.9078, 0.9807]$) and strictly inside $I_{1\to 4}$ for odd $|S|$ ($\{n/\phi\} \in [0.4078, 0.4807]$)! Since $\min_{S \neq S'} |n(S) - n(S')| = q_1 = 4$, no two flipped hexagons ever share a rhomb: flipping all $n(S)$ produces a collision-free valid 2D Penrose-rhomb bijection $\Lambda_B^{(\mathrm{Pen})}$ with exact move distance $D_{\mathrm{flip}} = \phi^{-1} < 1$ and 100% unit rhomb edges $= 1$.*
2. *(Exact Preservation of 100% of the 2D 10-Fold Pure-Point Bragg Diffraction Spectrum — Faster-Than-1D Convergence!):* *On disks $B_R \subset \mathbb{R}^2$, total Penrose vertices grow as $N(R) = \rho_{\mathrm{Pen}}\pi R^2 + O(R)$, while flipped Conway-worm hexagons grow only as $M(R) = \Theta(R^{\delta_{\mathrm{Fib}}})$ with $\delta_{\mathrm{Fib}} = \frac{\ln 2}{3\ln\phi} \approx 0.480140$. Hence for every lag $\mathbf{z} \in \mathbb{R}^2$,*
   $$\boxed{\;\bigl|\eta_B^{(R)}(\mathbf{z}) - \eta_A^{(R)}(\mathbf{z})\bigr| \;\le\; \frac{C\, M(R)}{R^2} \;=\; O\!\left(R^{\delta_{\mathrm{Fib}} - 2}\right) \;=\; O\!\left(R^{-1.51986}\right) \;\xrightarrow{R \to \infty}\; 0,\;} \tag{4.3}$$
   *converging a full power of $R$ faster than in 1D ($O(R^{\delta_{\mathrm{Fib}} - 1})$)! By Bochner's theorem (`[CITED]`), $\gamma_{\Lambda_B^{(\mathrm{Pen})}} \equiv \gamma_{\Lambda_A^{(\mathrm{Pen})}}$ and the **ENTIRE 2D 10-fold pure-point Bragg diffraction measure is 100% identically preserved** ($\widehat{\gamma}_{\Lambda_B^{(\mathrm{Pen})}} \equiv \widehat{\gamma}_{\Lambda_A^{(\mathrm{Pen})}}$).*
3. *(Exact Algebraic Additivity & 2D Even-Odd Bragg Parity Dichotomy):* *Because $F_{3t} + \frac{F_{3t-1}}{\phi} = \phi^{3t-1}$ identically, the left endpoint $x_{\mathrm{left}}(S)$ of EVERY flipped pair obeys the **exact zero-error additivity law***
   $$\boxed{\;x_{\mathrm{left}}(S) \;=\; x_0 \;+\; \delta_0\,\mathbf{1}_{|S|\text{ odd}} \;+\; \sum_{i \in S} u_i, \qquad \delta_0 := -\frac{\sqrt{5}}{2}\,\phi^2, \qquad u_i := \frac{\sqrt{5}}{2}\,\phi^{3i+2}.\;} \tag{4.4}$$
   *Hence at scale $R_m$ ($M(R_m) = 2^m$ flips), the unnormalized 2D difference diffraction $S_\Delta(R_m; \mathbf{k}) = \bigl|\sum_{\mathbf{v} \in B_{R_m}} \Delta(\mathbf{v}) e^{-2\pi i \mathbf{k}\cdot\mathbf{v}}\bigr|^2$ obeys the exact closed-form product identity*
   $$S_\Delta(R_m; (k_x, k_y)) \;=\; \bigl|e^{-2\pi i k_x/\phi} - 1\bigr|^2\left|\frac{1 - e^{-2\pi i k_x \delta_0}}{2}\prod_{i=1}^m\bigl(1 + e^{-2\pi i k_x u_i}\bigr) + \frac{1 + e^{-2\pi i k_x \delta_0}}{2}\prod_{i=1}^m\bigl(1 - e^{-2\pi i k_x u_i}\bigr)\right|^2. \tag{4.5}$$
   *Along the exact 10-fold Penrose Bragg wavevector $\mathbf{k}_{\mathrm{even}}^* := 2(\mathbf{e}_1^* + \mathbf{e}_4^*) - \mathbf{e}_0^* = \bigl(\frac{2}{\sqrt{5}\phi^2}, 0\bigr) \in \mathcal{M}^*$ and its half-harmonics $\mathbf{k}_r = \bigl(\frac{r}{\sqrt{5}\phi^2}, k_y\bigr)$ ($\forall k_y \in \mathbb{R}$), Lucas parity ($L_{3i} \equiv 0 \pmod 2$) splits the spectrum sharply:*
   $$\boxed{\;\begin{aligned}
   \text{\textbf{Even 10-Fold Penrose Bragg} } (r = 2s,\; s\,\mathbf{k}_{\mathrm{even}}^* \in \mathcal{M}^*):&\quad S_\Delta(R_m; \mathbf{k}_{2s}) \;=\; O_s\!\left(\phi^{-3 m^2}\right) \;\longrightarrow\; \mathbf{0} \;\;\text{(super-exponential stealth!)}, \\[4pt]
   \text{\textbf{Odd Half-Harmonic / Bright Bragg} } \bigl(r = 2s+1,\; \tfrac{2\phi^2}{5}\bigr):&\quad S_\Delta(R_m; \mathbf{k}) \;\asymp\; 4^m \;\asymp\; R_m^{2\delta_{\mathrm{Fib}}} \;=\; R_m^{\frac{2\ln 2}{3\ln\phi}} \;\longrightarrow\; +\infty.
   \end{aligned}\;} \tag{4.6}$$

*Proof.*
(1) From (4.1), $x_\perp(n, 4) \in (\phi^{-2}, \frac{1}{2}\phi)$ iff $\{n/\phi\} \in (\frac{1}{\phi^2} + \frac{1}{2}, 1)$ and $x_\perp(n, 1) \in (-\frac{1}{2}\phi, -\phi^{-2})$ iff $\{n/\phi\} \in (\frac{1}{\phi^2}, \frac{1}{2})$; Binet's half-shift identity $q_i/\phi \equiv \frac{1}{2} + \frac{(-1)^i}{2}\phi^{-3(i+1)} \pmod 1$ and $0.944272 \pm 0.036475 \subset (0.881966, 1)$ lock all infinite subsets $S$ strictly inside $I_{4\to 1}$ (even $|S|$) and $I_{1\to 4}$ (odd $|S|$). Verified 8/8 directly on the de Bruijn pentagrid (`0` rhomb overlaps, Suite `6`) and `4,096/4,096` subsets (Suite `7`).
(2) Identical to the autocorrelation bound of [`higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md`](file:///D:/Math/operator_theory/theorems/higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md) Theorem 4.2, with 2D volume $\pi R^2$ replacing 1D length $N$.
(3) Because $F_{3(i+1)-1}$ is always odd and $\sum_{i\in S} \frac{(-1)^i}{2}\phi^{-3(i+1)} \in (-0.0365, +0.0365)$ never crosses $0.055$ from $0.9443$, $p(S) = \lfloor (8 + e(S))/\phi \rfloor = 4 + \frac{1}{2}\mathbf{1}_{|S|\text{ odd}} + \sum_{i\in S} \frac{F_{3(i+1)-1}}{2}$. Substituting into $x_{\mathrm{left}}(S)$ and applying the exact algebraic identity $F_{3t} + F_{3t-1}/\phi = \phi^{3t-1}$ yields (4.4) with $\delta_0 = (1 - \phi^{-1} - 4) + \frac{\sqrt{5}}{2\phi} = -\frac{\sqrt{5}}{2}\phi^2$. Splitting $\sum_S$ into even and odd $|S|$ gives (4.5). At $k_x = \frac{2s}{\sqrt{5}\phi^2}$, $k_x \delta_0 = -s \in \mathbb{Z}$ annihilates $1 - e^{-2\pi i k_x \delta_0} \equiv 0$, while $k_x u_i = s\phi^{3i} = s L_{3i} - (-1)^i s \phi^{-3i}$ gives $\prod_{i=1}^m |1 - e^{-2\pi i k_x u_i}|^2 = O_s(\phi^{-3 m^2}) \to 0$. At $k_x = \frac{2s+1}{\sqrt{5}\phi^2}$, $k_x \delta_0 = -s - \frac{1}{2}$ makes $1 - e^{-2\pi i k_x \delta_0} = 2$ while $L_{3i}$ even gives $e^{-2\pi i k_x u_i} = +1 + O(\phi^{-3i})$, so $\prod_{i=1}^m |1 + e^{-2\pi i k_x u_i}|^2 \asymp 4^m \asymp R_m^{2\delta_{\mathrm{Fib}}}$. $\blacksquare$

#### Table 4.1 — Certified 2D Penrose Tiling Diffraction & Even-Odd Parity Staircase (`Suites 6–7`)

| Scale $m$ | Worm Length $R_m$ | Flips $2^m$ | Odd $r = 1$ $\bigl(\frac{1}{\sqrt{5}\phi^2}, 0\bigr)$ | Bright 10-Fold Peak $\bigl(\frac{2\phi^2}{5}, 0\bigr)$ | **Even 10-Fold Bragg $\mathbf{k}_{\mathrm{even}}^* = \bigl(\frac{2}{\sqrt{5}\phi^2}, 0\bigr) \in \mathcal{M}^*$** |
|:---:|---:|---:|---:|---:|---:|
| $1$ | `40.4` | $2$ | `1.47e+00` | `8.05e-01` | `2.77e+00` |
| $2$ | `93.0` | $4$ | `5.85e+00` | `2.12e+00` | `3.36e-01` |
| $3$ | `315.7` | $8$ | `2.34e+01` | `8.47e+00` | **`2.29e-03`** |
| $4$ | `1,259.2` | $16$ | `9.36e+01` | `3.39e+01` | **`8.73e-07`** |
| $5$ | `5,255.1` | $32$ | `3.74e+02` | `1.36e+02` | **`1.85e-11`** |
| $6$ | `22,182.3` | $64$ | `1.50e+03` | `5.42e+02` | **`2.19e-17`** |
| $7$ | `93,886.9` | $128$ | `5.99e+03` | `2.17e+03` | **`1.44e-24`** |
| $9$ | `1,682,860.5` | $512$ | `9.58e+04` (`slope 0.96105`) | `3.47e+04` (`slope 0.96105`) | **`1.09e-42`** *(super-exponential!)* |

*2D Circular Disk 10-Fold Bragg Preservation (centered at worm origin $x_{\mathrm{grid}} = 11.0$, `Suite 7`):*
- `R_grid = 5.0` ($N = 651$, $M = 2$): `max|I_B - I_A| = 1.077e-03` (`bound 4M/N = 1.229e-02`);
- `R_grid = 10.0` ($N = 2,508$, $M = 2$): `max|I_B - I_A| = 2.758e-04` (`bound 4M/N = 3.190e-03`);
- `R_grid = 16.0` ($N = 6,342$, $M = 2$): `max|I_B - I_A| = 1.089e-04` (`bound 4M/N = 1.261e-03`);
- `R_grid = 22.0` ($N = 11,913$, $M = 3$): `max|I_B - I_A| = 8.007e-05` (`bound 4M/N = 1.007e-03`).

---

## 5. Master Atlas, `[NULL]` Obstruction Ledger, `[OPEN]` Frontiers, & Reproducible Verification Summary

### 5.1 Master Atlas of ADE Hotels, 4D/8D Patterson Twins, & 2D Penrose Stealth Phason Hotels

| Construction | Ambient Space / Crystal | Kissing / Phason Moves | Exact $\max|\Delta N|$ | All-Orders $C^\infty$-Flat? | Key Exact Invariant / Rate | Provenance |
|---|---|---|---|---|---|---|
| **$2\Lambda^+$ ADE Hotels** ($A_n, D_n, E_6, E_7, E_8$) | $(2\mathbb{N}_0)^r \subset \Lambda$ | **All** $6..240$ roots | **$\min(r, 1 + N_{\ge 2})$** (`1,1,2,3,4,5,7,8`) | $r$-D mixed-partial | Exact witness $\mathbf{M}^*$ attains $+1..+8$ | `[PROVED (unconditional)]` + `[PROVED (c.-a.)]` |
| **Opt $2P$-Periodic ADE Hotels** ($A_n, D_n, E_6, E_7, E_8$) | $A_{\mathrm{per}} \subset \Lambda$ ($W = m_{\max}+1$) | **All** `72, 126, 240` roots | **$\mathbf{1}$ (EXACT!)** | **`80`-dps $\partial_{1\cdots 8}$** | $P = (m_{\max}+1)|\Phi^+|$ (`144, 315, 840`); $\mu = k-1$ | `[PROVED (unconditional)]` |
| **4D Hurwitz $D_4$ Twins** $W_{1,2}^{(m)}$ ($m \ge 1$) | $D_4 \subset \mathbb{R}^4$, $|W| = 9$ | $D = 1$ ($\mathbf{e} = (1,1,0,0)$) | Homometric ($81$ diffs) | Finite cluster | $O(4)$ gap $\frac{10368 m^2 + 6912 m + 1024}{729} > 0$ | `[PROVED (unconditional)]` |
| **8D Spinor $E_8$ Twins** $E_{1,2}^{(m)}$ ($m \ge 1$) | $E_8 \subset \mathbb{R}^8$, $|E| = 21$ | $D = 1$ ($\mathbf{e} = (\frac{1}{2})^8 \in E_8 \setminus D_8$) | Homometric ($441$ diffs) | Finite cluster | $O(8)$ gap $\frac{4320 m^2 + 2160 m + 240}{343} > 0$ | `[PROVED (unconditional)]` |
| **2D Penrose Phason Hotel** $\Lambda_B^{(\mathrm{Pen})}$ | De Bruijn 5-fold Penrose | $D_{\mathrm{flip}} = \phi^{-1} < 1$ (unit rhombs!) | Exact worm flips | $\mu = 2\phi$ schedule | 2D Bragg diff $O(R^{\delta_{\mathrm{Fib}}-2})$; even Bragg $O(\phi^{-3m^2})$ | `[PROVED (unconditional)]` |

### 5.2 `[NULL]` Obstruction Ledger
1. **Parity-Induced Slope-Splitting Obstruction on Fixed $2\Lambda^+$ (`[NULL]`, Theorem 2.1(2)):** On the fixed period-2 checkerboard $2\Lambda^+$, every non-$\{0,1\}$ root contains both an odd and an even nonzero entry (Proposition 1.1), forcing $c_{j_1} \neq c_{j_2}$ and making $|\Delta N| \le 1$ impossible once any non-$\{0,1\}$ root is activated alongside $(1, \dots, 1)$; the sharp $2\Lambda^+$ ceiling jumps to $\min(r, 1 + N_{\ge 2}(\Lambda)) = (1, 1, 2, 5, 7, 8)$, resolved only by moving to the $2P$-periodic crystal $A_{\mathrm{per}}$ (Theorem 2.2).
2. **Strict Sub-Unit Flip Distance of 2D Penrose 3-Rhomb Hexagons (`[NULL]`, §4):** No valid 3-rhomb hexagon flip in a unit-edge Penrose tiling moves its central vertex by Euclidean distance $1$; the only two legal flips move by exact distances $\phi^{-1} \approx 0.618034$ (thin-thin-fat) and $\phi^{-2} \approx 0.381966$ (fat-fat-thin), strictly $< 1$ while preserving 100% of all unit rhomb edges $= 1$.

### 5.3 Genuine Open Frontiers (`[OPEN]`)
1. **Non-Simply-Laced Root Systems ($B_n, C_n, F_4, G_2$, `[OPEN]`):** Extending Theorems 2.1–2.2 to short/long root pairs (two distinct move radii $D_1, D_2$ with ratio $\sqrt{2}$ or $\sqrt{3}$) and determining whether $F_4$ (`48` roots) admits a $2P$-periodic unit-discrepancy hotel with exact dual-radius separation.
2. **Minimal Cardinality of Full-Dimensional $D_4$ & $E_8$ Patterson Twins (`[OPEN]`):** Theorem 3.1 achieves $|W| = 9$ in 4D $D_4$ and $|E| = 21$ in 8D spinor $E_8$ — matching the $3(d - 1)$ floor for 3-translate Minkowski sums $A + B_m$ spanning $\mathbb{R}^d$ ($d - 2$ edge vectors from $A$ plus $\{v_m, \mathbf{e}\}$). Whether non-Minkowski $D = 1$ non-congruent full-dimensional twins exist with strictly fewer than $3(d - 1)$ points in $d = 4, 8$ remains open.
3. **2D Multi-Worm Intersecting Penrose Stealth Hotels (`[OPEN]`):** Activating Fibonacci phason schedules simultaneously along all 5 star-rotated Conway worms (10-fold symmetric perturbation network) while maintaining zero rhomb collisions at worm intersections and preserving the exact 10-fold Bragg spectrum.

### 5.4 Reproducible Verification Summary (`7 / 7` Suites Passed, `49,532` Checks, `5.24 s`)

Executed under strict 4-thread CPU cap via [`verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py`](file:///D:/Math/operator_theory/scratch/verify_ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.py):

| Suite | Scope Verified | Headline Certified Numbers | Status |
|:---:|---|---|---|
| **1** | Pillar 1: Exact integer Weyl BFS & Kac-mark anatomy ($A_2 \dots E_8$) | $\det(C)=(3,4,4,4,4,3,2,1)$; $|\Phi^+|=(3,6,12,20,30,36,63,120)$; `even_nz == non01` (`0,0,1,3,6,11,29,76`) | **PASS** |
| **2** | Pillar 2A: Canonical $2\Lambda^+$ hotels & sharp $\min(r, 1+N_{\ge 2})$ law | `0` collisions; exact integer witness boxes attain $\Delta N(\mathbf{M}^*) = +1, +1, +2, +3, +4, +5, +7, +8$; $\{0,1\}^r$ subfamilies $|\Delta N|\le 1$ | **PASS** |
| **3** | Pillar 2B: Optimal $2P$-periodic ADE hotel & `80`-dps $\partial_{1\cdots r}$ flatness | All `4R` classes disjoint (`480` on $E_8$); exact $\max|\Delta N| = \mathbf{1}$ across all `240` $E_8$ roots; $|\partial_{1\cdots 8} G_{E_8}| = 1.87\times 10^{-156}$ | **PASS** |
| **4** | Pillar 3A: Infinite 9-pt 4D Hurwitz $D_4$ ($O(4)$) Patterson twins ($m=1..12$) | $|\det|=4m$ (vol $m/6$); 81-elem diff match; exact gap $\frac{10368m^2+6912m+1024}{729}$; exact rational $SO(4)$ & $O(4)\setminus SO(4)$ invariance | **PASS** |
| **5** | Pillar 3B: Infinite 21-pt 8D spinor $E_8$ ($O(8)$) Patterson twins ($m=1..8$) | $|\det|=8m$ (vol $m/5040$); 441-elem diff match; exact gap $\frac{4320m^2+2160m+240}{343}$; 512-comp cross-check & $O(8)$ invariance | **PASS** |
| **6** | Pillar 4A: De Bruijn 2D Penrose patch & Conway-worm hexagon extraction | `N=606`, `560` rhombs, max edge err `1.22e-15`, 10-fold Bragg ratio `1.00031`; `8/8` Fibonacci worm hexagons matched (`0` rhomb overlaps, $D_{\mathrm{flip}}=\phi^{-1}$) | **PASS** |
| **7** | Pillar 4B: Infinite window lock, additivity, & 2D Even-Odd Bragg Dichotomy | `4,096/4,096` locked; additivity err `1.4e-45`; odd halo slope `0.96105` (`2*delta=0.96028`); even Bragg `1.09e-42` ($m=9$); disk `max|I_B-I_A|` drops to `8.01e-05` ($N=11,913$) | **PASS** |
