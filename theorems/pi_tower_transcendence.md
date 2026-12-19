# The $\pi^\pi$ & Hyperoperation Transcendence Program: Universal Two-Point Bounds, Strong-Exponential Disjunctions, Nesterenko's Elliptic Bridge, Schanuel-Conditional Towers, and Functional Ax–Schanuel Independence

> *Companion to:* [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) ($\mathcal{L}_2$ convention: $\mathcal{L}_2^{\mathrm{full}} = \{(a,b) \in \mathbb{R}_{>0}^2 : a^b = ab\}$), [`PiTower.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/PiTower.lean), [`GSRoute.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/GSRoute.lean), [`SchanuelRoute.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/SchanuelRoute.lean), [`Transcendence.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Transcendence.lean), [`Wn_transcendence.md`](file:///D:/Math/operator_theory/theorems/Wn_transcendence.md), [`third_superroot_transcendence.md`](file:///D:/Math/operator_theory/theorems/third_superroot_transcendence.md), [`iterated_sophomores_dream.md`](file:///D:/Math/operator_theory/theorems/iterated_sophomores_dream.md), [`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md), and [`sqr_geometry_integration.md`](file:///D:/Math/operator_theory/theorems/sqr_geometry_integration.md).  
> *Verification script:* [`scratch/verify_pi_tower_transcendence.py`](file:///D:/Math/operator_theory/scratch/verify_pi_tower_transcendence.py) (70–95 dps `mpmath` + exact `SymPy`, all assertions passed in $1.27\,\mathrm{s}$).

---

## 0. Epistemic Provenance, External Theorems, and Executive Verdict Table

### 0.1 Strict Epistemic Provenance Legend

Transcendental number theory demands zero ambiguity between proved theorems and conditional consequences of open conjectures. Every claim in this document carries an explicit tag:

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete proof in this file relying **only** on proved theorems of transcendental number theory or differential algebra (listed in §0.2). |
| **`[PROVED (conditional on Strong Four Exponentials)]`** | Complete proof in this file assuming the Strong Four Exponentials Conjecture (Waldschmidt 1988 / Roy 1992). |
| **`[PROVED (conditional on Schanuel)]`** | Complete proof in this file assuming Schanuel's Conjecture. |
| **`[CITED]`** | Named external theorem from the published literature (exact citation recorded in §0.2). |
| **`[NUMERICAL]`** | High-precision `mpmath` computation / PSLQ diagnostic (precision and tolerances stated explicitly); never a proof. |
| **`[NULL]`** | Proved obstruction showing why a classical method or naive extension fails. |
| **`[OPEN]`** | Open mathematical problem (notably $\pi^\pi \notin \overline{\mathbb{Q}}$ and $\ln\pi \notin \overline{\mathbb{Q}}$). |

### 0.2 External Theorems & Conjectures Used

| Label | Statement | Provenance |
|---|---|---|
| **Hermite–Lindemann (1882)** | For every nonzero $\beta \in \overline{\mathbb{Q}}$, $e^\beta \notin \overline{\mathbb{Q}}$; equivalently, for $\alpha \in \overline{\mathbb{Q}} \setminus \{0, 1\}$, $\ln\alpha \notin \overline{\mathbb{Q}}$, and $\pi \notin \overline{\mathbb{Q}}$. (F. Lindemann, *Math. Ann.* **20** (1882), 213–225.) | `[CITED]` |
| **Gelfond–Schneider (1934)** | For $\alpha \in \overline{\mathbb{Q}} \setminus \{0, 1\}$ and $\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$, $\alpha^\beta \notin \overline{\mathbb{Q}}$ (for any nonzero branch of $\ln\alpha$). (A. O. Gelfond, *Dokl. Akad. Nauk SSSR* **2** (1934), 1–6; T. Schneider, *J. Reine Angew. Math.* **172** (1934), 65–69.) | `[CITED]` |
| **Baker (1966 / 1975 Thm. 2.1)** | Let $\alpha_1, \dots, \alpha_n \in \overline{\mathbb{Q}} \setminus \{0\}$ with fixed determinations $\ln\alpha_i$. If $\ln\alpha_1, \dots, \ln\alpha_n$ are $\mathbb{Q}$-linearly independent, then $1, \ln\alpha_1, \dots, \ln\alpha_n$ are $\overline{\mathbb{Q}}$-linearly independent. *Inhomogeneous corollary:* for ANY $\alpha_1, \dots, \alpha_n \in \overline{\mathbb{Q}} \setminus \{0\}$ and $\beta_0, \dots, \beta_n \in \overline{\mathbb{Q}}$ with $\beta_0 \neq 0$, $\beta_0 + \sum_{i=1}^n \beta_i \ln\alpha_i \neq 0$. (A. Baker, *Mathematika* **13** (1966), 204–216; *Transcendental Number Theory*, Cambridge Univ. Press, 1975, Thm. 2.1.) | `[CITED]` |
| **Rosenlicht (1969, Prop., p. 21)** | If $y_i'/y_i = z_i'$ ($1 \le i \le n$) lie in a Liouvillian extension of a differential field $k$ (same constants) and $k(y_*, z_*)$ is algebraic over both $k(y_*)$ and $k(z_*)$, then all $y_i, z_i$ are algebraic over $k$. (M. Rosenlicht, *Publ. Math. IHÉS* **36** (1969), 15–22; read at source in `third_superroot_transcendence.md` §2.4.) | `[CITED]` |
| **Ax (1971, Thm. 3)** | Let $(K, D)$ be a differential field of characteristic $0$ with constant field $C$. If $z_1, \dots, z_n, y_1, \dots, y_n \in K$ satisfy $Dy_i/y_i = Dz_i$ ($y_i \neq 0$) and $z_1, \dots, z_n$ are $\mathbb{Q}$-linearly independent mod $C$ ($n \ge 1$), then $\operatorname{trdeg}_C C(z_1, \dots, z_n, y_1, \dots, y_n) \ge n + 1$. (J. Ax, *Ann. of Math.* (2) **93** (1971), 252–268; cross-verified in `Wn_transcendence.md` §0.2.) | `[CITED]` |
| **Roy Strong Six Exponentials (1992, Cor. 2)** | Let $\mathcal{L} := \{\lambda \in \mathbb{C} : e^\lambda \in \overline{\mathbb{Q}}\}$ and $\widetilde{\mathcal{L}} := \overline{\mathbb{Q}} + \overline{\mathbb{Q}}\cdot\mathcal{L}$. If $x_1, x_2, x_3 \in \mathbb{C}$ are $\overline{\mathbb{Q}}$-linearly independent and $y_1, y_2 \in \mathbb{C}$ are $\overline{\mathbb{Q}}$-linearly independent, then at least one of the six products $x_i y_j$ ($1 \le i \le 3$, $1 \le j \le 2$) does not lie in $\widetilde{\mathcal{L}}$. (D. Roy, *J. Number Theory* **41** (1992), 22–47, Cor. 2; also M. Waldschmidt, *Diophantine Approximation on Linear Algebraic Groups*, Springer, 2000, Thm. 11.18.) | `[CITED]` |
| **Nesterenko (1996)** | $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(1/4)) = 3$ and $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^{\pi\sqrt{3}}, \Gamma(1/3)) = 3$. (Yu. V. Nesterenko, *Mat. Sb.* **187** (1996), no. 9, 65–96 / *Sb. Math.* **187** (1996), 1319–1348.) | `[CITED]` |
| **Strong Four Exponentials Conjecture** | If $x_1, x_2 \in \mathbb{C}$ and $y_1, y_2 \in \mathbb{C}$ are each $\overline{\mathbb{Q}}$-linearly independent, then at least one of the four products $x_i y_j$ ($1 \le i, j \le 2$) does not lie in $\widetilde{\mathcal{L}}$. (Waldschmidt 1988; Roy 1992.) | `[OPEN]` |
| **Schanuel's Conjecture** | If $z_1, \dots, z_n \in \mathbb{C}$ are $\mathbb{Q}$-linearly independent, then $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(z_1, \dots, z_n, e^{z_1}, \dots, e^{z_n}) \ge n$. (S. Lang, *Introduction to Transcendental Numbers*, 1966, pp. 30–31.) | `[OPEN]` |

### 0.3 Standing Notation

Following [`DEFINITIONS.md`](file:///D:/Math/operator_theory/theorems/DEFINITIONS.md) §2–§3:
- For $q \in (0, 1)$, $\alpha_q := \frac{1-q}{q} \in (0, \infty)$ (with boundary $\alpha_1 := 0$ at $q = 1$), $\Phi_q(x) := (1-q)x + q\ln x = q(\alpha_q x + \ln x)$, $\ln\sigma_q(x) := \alpha_q x + \ln x$, and
  $$A_q(a, b) := \Phi_q^{-1}\bigl(\Phi_q(a) + \Phi_q(b)\bigr), \qquad M_q(a, b) := \Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr), \qquad T_q(a, 1) := a,\quad T_q(a, n+1) := M_q\bigl(a, T_q(a, n)\bigr).$$
- The degeneracy loci are $\mathcal{L}_1 := \{(a, b) \in \mathbb{R}_{>0}^2 : a + b = ab\}$ and $\mathcal{L}_2 := \mathcal{L}_2^{\mathrm{full}} = \{(a, b) \in \mathbb{R}_{>0}^2 : a^b = ab\}$.
- The **$\pi$-tower** is defined recursively by $\pi_0 := 1$, $\pi_1 := \pi$, $\pi_{k+1} := \pi^{\pi_k} = \pi \uparrow\uparrow (k+1)$ ($k \ge 0$), with $L := \ln\pi > 0$.
- The **$n$-th super-root** $\operatorname{sroot}_n : (1, \infty) \to (1, \infty)$ ($n \ge 2$) is the inverse of $x \mapsto x \uparrow\uparrow n$, satisfying $\operatorname{sroot}_n = \exp \circ W_{n-1} \circ \ln$ (so $\operatorname{sroot}_2(\pi) = e^{W(\ln\pi)} = \frac{\ln\pi}{W(\ln\pi)}$).
- For the $(s, q)$ generator surface (`sqr_geometry_integration.md`, `elliptic_suq_surface.md`):
  $$\Phi'_{s,q}(u) = \bigl((1-q) + q u^{-s}\bigr)^{1/s}\ (s \neq 0), \qquad \Phi'_{0,q}(u) = u^{-q},$$
  with canonical gauge $\Phi_{s,q}^{\mathrm{can}}(u) = (1-q) + \int_1^u \Phi'_{s,q}(t)\,dt$ and Box–Cox gauge $\Phi_{s,q}^{\mathrm{BC}}(u) = \int_1^u \Phi'_{s,q}(t)\,dt$.

### 0.4 Executive Verdict Table

| Section & Label | Statement | Provenance |
|---|---|---|
| **I · Lem. I.1** | Strict convexity/concavity of $g(\alpha) = \alpha\,y(\alpha)$ on $[0, \infty)$ off $P = V$: exact formula $g''(\alpha) = \frac{y(P-y)(\alpha(P+y)+2)}{(\alpha y+1)^3}$ and strict nonvanishing of the Vandermonde determinant $\Delta_g(\alpha_1, \alpha_2, \alpha_3) \neq 0$ (simplifying to $\alpha_2\alpha_3(y_3 - y_2)$ at $\alpha_1 = 0$). | `[PROVED (unconditional)]` + `[NUMERICAL]` (70 dps) |
| **I · Thm. I.2 & Prop. I.3** | **Universal Two-Point Algebraicity Bound (SHARP):** For EVERY $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_2$ (even completely arbitrary transcendental numbers!), at most **2** rational ranks $q \in [0, 1] \cap \mathbb{Q}$ (via **Hermite–Lindemann 1882 alone**) and at most **2** algebraic ranks $q \in [0, 1] \cap \overline{\mathbb{Q}}$ (via **Baker 1966 + Hermite–Lindemann**) yield algebraic $M_q(a, b)$ (same for $A_q(a, b)$ off $\mathcal{L}_1$). Sharpness witnessed by explicit $(a^*, b^*) \notin \mathcal{L}_2$ with $M_{1/2}(a^*, b^*) = 2$, $M_{1/3}(a^*, b^*) = 3$. | `[PROVED (unconditional)]` + `[NUMERICAL]` (70 dps) |
| **I · Cor. I.4** | **$\pi^\pi$ & $\pi$-Tower Hermite–Lindemann Disjunctions:** For EVERY $k \ge 1$ and ANY two distinct rational (resp. algebraic) $q_1, q_2 \in (0, 1)$, at least one of $\{\pi_{k+1},\; M_{q_1}(\pi, \pi_k),\; M_{q_2}(\pi, \pi_k)\}$ is transcendental — using **ONLY Hermite–Lindemann (1882)** for rational ranks! In particular, at least one of $\{\pi^\pi, M_{1/2}(\pi, \pi), M_{1/3}(\pi, \pi)\}$ is transcendental. | `[PROVED (unconditional)]` |
| **I · Thm. I.5** | **$(s, q)$ Surface Contrast at $(\pi, \pi)$:** At $s = 0$, $A_{0,q}^{\mathrm{BC/can}}(\pi,\pi)$ and $M_{0,q}^{\mathrm{BC/can}}(\pi,\pi)$ are individually transcendental for EVERY $q \in [0, 1) \cap \mathbb{Q}$ (Lindemann 1882); at $s = -1$, $A_{-1,q}^{\mathrm{BC}}(\pi,\pi)$ is individually transcendental for EVERY $q \in [0, 1] \cap \overline{\mathbb{Q}}$, and for EVERY algebraic $q \in (0, 1) \setminus \{1/2\}$ at least one of $\{A_{-1,q}^{\mathrm{can}}(\pi,\pi), A_{-1,1-q}^{\mathrm{can}}(\pi,\pi)\}$ is transcendental; $M_{-1,q}^{\mathrm{BC}}(\pi, \pi)$ for $q \in (0, 1]$ remains open alongside $\pi^\pi$. | `[PROVED (unconditional)]` + `[OPEN]` |
| **II · Lem. II.1 & Prop. II.2** | At least one of $\{\ln\pi, \pi^\pi\}$ is transcendental (Gelfond–Schneider 1934). For EVERY algebraic $q \in (0, 1)$, $M_q(1, \pi) = \frac{1}{\alpha_q} W(\alpha_q e^{\alpha_q \pi})$ is individually transcendental (Baker 1966). | `[PROVED (unconditional)]` |
| **II · Thm. II.3** | **Four Unconditional 3-Term $\pi$-Tower Disjunctions (Roy 1992 + Baker 1966):** For every algebraic $a > 0, a \neq 1$ and $q \in (0, 1) \cap \overline{\mathbb{Q}}$, at least one element is transcendental in each of $\{\pi^\pi, \pi^{\pi^\pi}, \pi^{\ln a}\}$, $\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \ln\pi)\}$ (discharging `GSRoute.lean`'s `hx`), $\{\pi^\pi, \pi^{\pi^\pi}, a^\pi\}$, and $\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \pi)\}$; plus 2-term $\{a^\pi, b^\pi\}$ and exact `[NULL]` obstruction explaining why pure-$\pi$ triples fail under Roy ($\pi^2, (\ln\pi)^2 \notin \widetilde{\mathcal{L}}$). | `[PROVED (unconditional)]` + `[NULL]` |
| **II · Thm. II.4** | **Strong Four Exponentials Reductions:** Eliminates the third term: at least one of $\{\pi^\pi, \pi^{\pi^\pi}\}$ is transcendental; at least one of $\{\pi^\pi, M_q(a, \ln\pi)\}$ (and $\{\pi^\pi, \pi^{\ln a}\}$) is transcendental; and every $a^\pi$ and $M_q(a, \pi)$ ($a \neq 1, q \in (0,1)$ algebraic) is individually transcendental. | `[PROVED (conditional on Strong Four Exponentials)]` |
| **II · Thm. II.5** | **Nesterenko (1996) Elliptic $(s, u, q)$ & Construction A Bridge:** At CM curves $\tau = i$ ($g_2 \in \overline{\mathbb{Q}}_{>0}, g_3 = 0$) and $\tau = e^{\pi i/3}$ ($g_2 = 0, g_3 \in \overline{\mathbb{Q}}_{>0}$), $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\Phi_{1,q_1;\,i}(\omega_1), \Phi_{1,q_2;\,i}(\omega_1), e^\pi) = 3$ and $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\Phi_{1,q_1;\,e^{\pi i/3}}(\omega_1), \Phi_{1,q_2;\,e^{\pi i/3}}(\omega_1), e^{\pi\sqrt{3}}) = 3$ for distinct algebraic $q_1, q_2 \in \overline{\mathbb{Q}}$; exact transcendence + algebraic independence from $e^\pi$ of Legendre-circle radii $R_{\Lambda_i}, R_{\Lambda_{\mathrm{Eis}}}$, 2-torsion wall $A$-period $\Pi_A(-1, \tfrac{1}{2}; i) = 2(\omega_1 + \eta_1)$, moving-identity rank $q^*(e^{-\pi}) = \frac{1}{1+\pi e^\pi}$, and inverse strip-2 ranks $q_*(c)$ solving $M_{q_*}(e^\pi, c) = 1$. | `[PROVED (unconditional)]` + `[NUMERICAL]` (70 dps) |
| **III · Thms. III.1–III.5** | **Complete Schanuel-Conditional Theory:** $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, \ln\pi, \pi_2, \dots, \pi_n) = n + 1$ for all $n \ge 1$ (and $= n + 5$ with $e, e^e, e^\pi, \pi^e$); joint algebraic independence of $\{\pi, \ln\pi, \pi_2, \dots, \pi_n, A_{q_1}(\pi,\pi), \dots, A_{q_\ell}(\pi,\pi), M_{p_1}(\pi,\pi), \dots, M_{p_m}(\pi,\pi)\}$; deformed tetration $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, \ln\pi, T_q(\pi,2), \dots, T_q(\pi,n)) = n + 1$; transcendence of all Strip 1 & 2 inverse ranks for $\pi[r_*]\pi = c \in \overline{\mathbb{Q}}$; and exact greedy-basis super-root tower independence $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\ln\operatorname{sroot}_n(\pi), \operatorname{sroot}_n(\pi), \dots, \operatorname{sroot}_n(\pi)\uparrow\uparrow(n-1), \pi) = n + 1$ for ALL $n \ge 2$. | `[PROVED (conditional on Schanuel)]` |
| **IV · Thms. IV.1–IV.2 & Prop. IV.3** | **Unconditional Functional Ax–Schanuel Companion:** $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x, x^x, \dots, x\uparrow\uparrow n) = n + 1$ ($\operatorname{trdeg}_{\mathbb{C}(x)} = n$); for ANY distinct $q_1, \dots, q_m \in \mathbb{C} \setminus \{0, 1\}$, $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x, x^x, M_{q_1}(x,x), \dots, M_{q_m}(x,x)) = m + 3$ ($\operatorname{trdeg}_{\mathbb{C}(x)} = m + 2$); same for Strip 1 and $T_q(x, n)$; non-Liouvillianity of $M_q(x,x)$ over $\mathbb{C}(x, \ln x, x^x)$ (Rosenlicht 1969) and bridge to `Wn_transcendence.md` & `iterated_sophomores_dream.md`. | `[PROVED (unconditional)]` |
| **V · §§5.1–5.3** | Honest barrier hierarchy for $\pi^\pi \notin \overline{\mathbb{Q}}$ (`[OPEN]`), 60-digit constants, 95-digit PSLQ verification confirming no degree-$\le 6$ algebraic relations ($|c_i| \le 10^7$, $\text{tol} = 10^{-75}$), and concrete Lean 4 formalization targets. | `[NUMERICAL]` + `[OPEN]` |

---

## Part I — Unconditional Universal Two-Point Algebraicity Bound & $\pi^\pi$ Disjunctions

A striking feature of Construction A ($\Phi_q(x) = (1-q)x + q\ln x$) is that its defining equation depends on the carrier pair $(a, b)$ **solely through two real numbers $(P, Q)$**, independent of the rank $q$:
- **Strip 1 ($A_q$):** $P := a + b > 0$, $Q := \ln(ab)$, $V := e^Q = ab > 0$, with $P = V \iff (a, b) \in \mathcal{L}_1$.
- **Strip 2 ($M_q$):** $P := ab > 0$, $Q := b\ln a$, $V := e^Q = a^b > 0$, with $P = V \iff (a, b) \in \mathcal{L}_2$.

Because there are only two unknowns $(P, Q)$, eliminating both across any **three** distinct ranks produces a universal transcendence obstruction that holds for **completely arbitrary** inputs $(a, b) \in \mathbb{R}_{>0}^2$ — including arbitrary transcendental pairs like $(\pi, \pi)$ or $(\pi, \pi_k)$ — with ZERO Diophantine assumptions on $(a, b)$!

### 1.1 Exact Strict Convexity/Concavity of $\alpha \mapsto \alpha\,y(\alpha)$

Fix arbitrary $P > 0$ and $V > 0$ with $P \neq V$, and put $Q := \ln V$. For every $\alpha \in [0, \infty)$ (corresponding to $q = \frac{1}{1+\alpha} \in (0, 1]$, with $\alpha = 0 \leftrightarrow q = 1$), let $y(\alpha) > 0$ denote the unique positive solution of
$$\alpha\,y(\alpha) + \ln y(\alpha) = \alpha P + Q. \tag{1.1}$$
At $\alpha = 0$, (1.1) reduces directly to $\ln y(0) = Q$, i.e. $y(0) = V$; for $\alpha > 0$, $y(\alpha) = \alpha^{-1} W(\alpha V e^{\alpha P})$, and $\lim_{\alpha \to \infty} y(\alpha) = P$. Define
$$g(\alpha) := \alpha\,y(\alpha) = \alpha P + Q - \ln y(\alpha) \qquad (\alpha \in [0, \infty)),$$
with $g(0) = 0$.

**Lemma I.1 (Strict convexity/concavity and Vandermonde nonvanishing) `[PROVED (unconditional)]`.**
*Let $P, V > 0$ with $P \neq V$, and let $y(\alpha)$ solve (1.1) on $[0, \infty)$.*
1. *(Strict separation & monotonicity)* For every $\alpha \in [0, \infty)$, $y(\alpha)$ lies strictly between $P$ and $V$ for $\alpha > 0$ (and equals $V$ at $\alpha = 0$); in particular, $P - y(\alpha)$ has the **strict constant sign** $\operatorname{sgn}(P - V) \neq 0$ on ALL of $[0, \infty)$, and $y'(\alpha) = \frac{y(\alpha)(P - y(\alpha))}{\alpha y(\alpha) + 1}$ has the same strict constant sign on $[0, \infty)$.
2. *(Exact second-derivative formula)* $g(\alpha) = \alpha\,y(\alpha)$ is real-analytic on $[0, \infty)$ with
   $$g'(\alpha) = \frac{y(\alpha)(\alpha P + 1)}{\alpha y(\alpha) + 1}, \qquad g''(\alpha) = -(\ln y(\alpha))'' = \frac{y(\alpha)\bigl(P - y(\alpha)\bigr)\bigl(\alpha(P + y(\alpha)) + 2\bigr)}{\bigl(\alpha y(\alpha) + 1\bigr)^3}. \tag{1.2}$$
   Consequently, on ALL of $[0, \infty)$:
   - if $V > P$, $g$ is **strictly concave** ($g'' < 0$) and $\ln y$ is **strictly convex**;
   - if $V < P$, $g$ is **strictly convex** ($g'' > 0$) and $\ln y$ is **strictly concave**.
3. *(Strict nonvanishing of the Vandermonde elimination determinant)* For every strictly increasing triple $0 \le \alpha_1 < \alpha_2 < \alpha_3 < \infty$, put $y_i := y(\alpha_i)$ and $g_i := g(\alpha_i) = \alpha_i y_i$. Define
   $$\Delta_g(\alpha_1, \alpha_2, \alpha_3) := \det\begin{pmatrix} 1 & 1 & 1 \\ \alpha_1 & \alpha_2 & \alpha_3 \\ g_1 & g_2 & g_3 \end{pmatrix} = (\alpha_3 - \alpha_2)\alpha_1 y_1 + (\alpha_1 - \alpha_3)\alpha_2 y_2 + (\alpha_2 - \alpha_1)\alpha_3 y_3. \tag{1.3}$$
   Then there exists $\xi \in (\alpha_1, \alpha_3)$ such that
   $$\Delta_g(\alpha_1, \alpha_2, \alpha_3) = \frac{1}{2}(\alpha_3 - \alpha_2)(\alpha_3 - \alpha_1)(\alpha_2 - \alpha_1)\,g''(\xi) \neq 0, \tag{1.4}$$
   having strict constant sign $\operatorname{sgn}(P - V) \neq 0$. Moreover, when $\alpha_1 = 0$ ($q_1 = 1$, $y_1 = V$), (1.3) collapses algebraically to
   $$\Delta_g(0, \alpha_2, \alpha_3) = \alpha_2\alpha_3(y_3 - y_2) \neq 0, \tag{1.5}$$
   whose nonvanishing follows directly from strict monotonicity of $y(\alpha)$ alone.

*Proof.*
(1) Rewrite (1.1) as $\alpha(y(\alpha) - P) + \ln(y(\alpha)/V) = 0$. If $V > P$, then at $\alpha = 0$ we have $P - y(0) = P - V < 0$; for $\alpha > 0$, $y(\alpha) \le P < V$ makes both terms nonpositive with the second strictly negative (contradiction), and $y(\alpha) \ge V > P$ makes both nonnegative with the first strictly positive (contradiction). Thus $P < y(\alpha) \le V$ on $[0, \infty)$, so $P - y(\alpha) < 0$ everywhere. The case $V < P$ is symmetric ($V \le y(\alpha) < P$, $P - y(\alpha) > 0$). Differentiating (1.1) in $\alpha$ yields $y + (\alpha + 1/y)y' = P$, hence $y' = \frac{y(P - y)}{\alpha y + 1}$.

(2) Since $g(\alpha) = \alpha P + Q - \ln y(\alpha)$, we have
$$g'(\alpha) = P - \frac{y'}{y} = P - \frac{P - y}{\alpha y + 1} = \frac{y(\alpha P + 1)}{\alpha y + 1}.$$
Differentiating $g'(\alpha) = P - \frac{P - y}{\alpha y + 1}$ once more gives
$$g''(\alpha) = -\frac{(-y')(\alpha y + 1) - (P - y)(y + \alpha y')}{(\alpha y + 1)^2} = \frac{y'(\alpha P + 1) + y(P - y)}{(\alpha y + 1)^2}.$$
Substituting $y' = \frac{y(P - y)}{\alpha y + 1}$ yields
$$g''(\alpha) = \frac{y(P - y)}{(\alpha y + 1)^2}\left(\frac{\alpha P + 1}{\alpha y + 1} + 1\right) = \frac{y(P - y)\bigl(\alpha(P + y) + 2\bigr)}{(\alpha y + 1)^3},$$
matching (1.2). Since $y > 0$, $\alpha(P + y) + 2 \ge 2 > 0$, and $(\alpha y + 1)^3 \ge 1 > 0$ on $[0, \infty)$, $\operatorname{sgn}(g''(\alpha)) = \operatorname{sgn}(P - y(\alpha)) = \operatorname{sgn}(P - V) \neq 0$ on all of $[0, \infty)$.

(3) Expanding the determinant in (1.3) gives $(\alpha_3 - \alpha_2)g_1 + (\alpha_1 - \alpha_3)g_2 + (\alpha_2 - \alpha_1)g_3 = (\alpha_3 - \alpha_1)(\alpha_2 - \alpha_1)\bigl(\frac{g_3 - g_1}{\alpha_3 - \alpha_1} - \frac{g_2 - g_1}{\alpha_2 - \alpha_1}\bigr) = (\alpha_3 - \alpha_2)(\alpha_3 - \alpha_1)(\alpha_2 - \alpha_1)\,g[\alpha_1, \alpha_2, \alpha_3]$, where $g[\alpha_1, \alpha_2, \alpha_3]$ is the second divided difference of $g$. By the standard mean-value theorem for divided differences (Rolle's theorem applied twice to $g(\alpha) - \mathcal{P}_2(\alpha)$, where $\mathcal{P}_2$ is the quadratic interpolating $g$ at $\alpha_1, \alpha_2, \alpha_3$), there exists $\xi \in (\alpha_1, \alpha_3)$ with $g[\alpha_1, \alpha_2, \alpha_3] = \frac{1}{2}g''(\xi)$, proving (1.4). Setting $\alpha_1 = 0$ ($g_1 = 0$) in (1.3) gives $-\alpha_3(\alpha_2 y_2) + \alpha_2(\alpha_3 y_3) = \alpha_2\alpha_3(y_3 - y_2)$, proving (1.5). $\blacksquare$

*(Numerical & symbolic verification in `verify_pi_tower_transcendence.py`: `SymPy` confirms `g''(alpha) - formula == 0` identically; `mpmath` at 70 dps matches (1.2) to $\le 4.5 \times 10^{-71}$ on Strip 2 $(\pi, \pi)$, Strip 1 $(\pi, \pi)$, and the convex case Strip 2 $(\pi, \frac{1}{2})$.)*

### 1.2 The Universal Two-Point Algebraicity Bound (Hermite–Lindemann & Baker)

**Theorem I.2 (Universal Two-Point Algebraicity Bound) `[PROVED (unconditional)]`.**
*Let $P, V > 0$ with $P \neq V$ (in particular, ANY pair $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_2$ for $M_q$, or $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$ for $A_q$, with NO algebraicity assumption whatsoever on $(a, b)$).*
1. *(Universal elimination identity)* For any three distinct $\alpha_1 < \alpha_2 < \alpha_3$ in $[0, \infty)$ with $y_i := y(\alpha_i)$,
   $$\Delta_g(\alpha_1, \alpha_2, \alpha_3) + (\alpha_3 - \alpha_2)\ln y_1 + (\alpha_1 - \alpha_3)\ln y_2 + (\alpha_2 - \alpha_1)\ln y_3 = 0, \tag{1.6}$$
   where $\Delta_g(\alpha_1, \alpha_2, \alpha_3) \neq 0$ by Lemma I.1(3).
2. *(Hermite–Lindemann bound — rational ranks, 1882 only!)* For ANY three distinct **rational** ranks $q_1, q_2, q_3 \in (0, 1] \cap \mathbb{Q}$, at least one of $y(\alpha_{q_1}), y(\alpha_{q_2}), y(\alpha_{q_3})$ is **transcendental**.
3. *(Baker bound — all algebraic ranks, 1966)* For ANY three distinct **algebraic** ranks $q_1, q_2, q_3 \in (0, 1] \cap \overline{\mathbb{Q}}$, at least one of $y(\alpha_{q_1}), y(\alpha_{q_2}), y(\alpha_{q_3})$ is **transcendental**.
4. *(Endpoint $q = 0$ closure — Hermite–Lindemann 1882 only!)* If $P \in \overline{\mathbb{Q}}$ (i.e., the $q = 0$ output $y(\infty) = P$ is algebraic), then for ANY two distinct **algebraic** ranks $q_1, q_2 \in (0, 1] \cap \overline{\mathbb{Q}}$, at least one of $y(\alpha_{q_1}), y(\alpha_{q_2})$ is **transcendental** (via Hermite–Lindemann alone!).
5. *(Global closed-interval bound)* Consequently, for **EVERY** $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_2$ (resp. $\setminus \mathcal{L}_1$), there exist **AT MOST TWO** algebraic ranks $q \in [0, 1] \cap \overline{\mathbb{Q}}$ such that $M_q(a, b) \in \overline{\mathbb{Q}}$ (resp. $A_q(a, b) \in \overline{\mathbb{Q}}$).

*Proof.*
(1) Multiply the three equations $\alpha_i y_i + \ln y_i = \alpha_i P + Q$ ($i = 1, 2, 3$) by $(\alpha_3 - \alpha_2)$, $(\alpha_1 - \alpha_3)$, $(\alpha_2 - \alpha_1)$ respectively and sum. Since $(\alpha_3 - \alpha_2) + (\alpha_1 - \alpha_3) + (\alpha_2 - \alpha_1) = 0$ and $(\alpha_3 - \alpha_2)\alpha_1 + (\alpha_1 - \alpha_3)\alpha_2 + (\alpha_2 - \alpha_1)\alpha_3 = 0$, both $P$ and $Q$ cancel identically, yielding (1.6).

(2) Order the three distinct rational ranks so $0 \le \alpha_1 < \alpha_2 < \alpha_3$ ($\alpha_i = (1-q_i)/q_i \in \mathbb{Q}_{\ge 0}$), and suppose for contradiction that $y_1, y_2, y_3 \in \overline{\mathbb{Q}} \cap \mathbb{R}_{>0}$. Choose a common denominator $D \in \mathbb{Z}_{\ge 1}$ so that $m_1 := D(\alpha_3 - \alpha_2)$, $m_2 := D(\alpha_1 - \alpha_3)$, $m_3 := D(\alpha_2 - \alpha_1)$ all lie in $\mathbb{Z}$. Multiplying (1.6) by $D$ and exponentiating gives
$$\exp\!\bigl(-D\,\Delta_g(\alpha_1, \alpha_2, \alpha_3)\bigr) = y_1^{m_1} y_2^{m_2} y_3^{m_3}.$$
The exponent $-D\,\Delta_g(\alpha_1, \alpha_2, \alpha_3)$ is algebraic and **strictly nonzero** (by Lemma I.1(3) and $D \ge 1$), whereas the right-hand side is algebraic (a product of integer powers of positive algebraic numbers). This directly contradicts **Hermite–Lindemann (1882)**.

(3) Order the three distinct algebraic ranks so $0 \le \alpha_1 < \alpha_2 < \alpha_3$ ($\alpha_i \in \overline{\mathbb{Q}}_{\ge 0}$), and suppose for contradiction that $y_1, y_2, y_3 \in \overline{\mathbb{Q}} \cap \mathbb{R}_{>0}$. In (1.6), the constant term $\beta_0 := \Delta_g(\alpha_1, \alpha_2, \alpha_3)$ is algebraic and **strictly nonzero** (Lemma I.1(3)), the log coefficients $\alpha_3 - \alpha_2, \alpha_1 - \alpha_3, \alpha_2 - \alpha_1$ are algebraic, and $y_1, y_2, y_3 \in \overline{\mathbb{Q}}_{>0}$. This directly contradicts **Baker's inhomogeneous theorem (1966 / 1975 Thm. 2.1)**!

(4) Suppose $P \in \overline{\mathbb{Q}}$ and $y_1, y_2 \in \overline{\mathbb{Q}}_{>0}$ for algebraic $0 \le \alpha_1 < \alpha_2 < \infty$. Subtracting $\alpha_1 y_1 + \ln y_1 = \alpha_1 P + Q$ from $\alpha_2 y_2 + \ln y_2 = \alpha_2 P + Q$ eliminates $Q$ and yields
$$\bigl(\alpha_2(y_2 - P) - \alpha_1(y_1 - P)\bigr) + \ln(y_2 / y_1) = 0, \qquad\text{i.e.,}\qquad \exp\!\bigl(\alpha_2(P - y_2) - \alpha_1(P - y_1)\bigr) = \frac{y_2}{y_1}.$$
By strict monotonicity (Lemma I.1(1)), $y_2 \neq y_1$, so $\ln(y_2/y_1) \neq 0$, whence the exponent $\beta := \alpha_2(P - y_2) - \alpha_1(P - y_1) = \ln(y_2/y_1)$ is **strictly nonzero** and algebraic, while $y_2/y_1 \in \overline{\mathbb{Q}}$, contradicting **Hermite–Lindemann (1882)**!

(5) If $q = 0$ is not among the ranks giving algebraic output, (3) bounds the count by $2$ on $(0, 1] \cap \overline{\mathbb{Q}}$. If $q = 0$ gives an algebraic output ($P \in \overline{\mathbb{Q}}$), (4) allows at most $1$ rank in $(0, 1] \cap \overline{\mathbb{Q}}$, so at most $1 + 1 = 2$ ranks in all of $[0, 1] \cap \overline{\mathbb{Q}}$. $\blacksquare$

**Proposition I.3 (Exact sharpness of the bound 2) `[PROVED (unconditional)]` + `[NUMERICAL]`.**
*The bound of $2$ in Theorem I.2(2), (3), and (5) is **exact**: for any two distinct rational ranks $q_1, q_2 \in (0, 1) \cap \mathbb{Q}$, there exist transcendental pairs $(a^*, b^*) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_2$ such that BOTH $M_{q_1}(a^*, b^*) \in \mathbb{Q}$ and $M_{q_2}(a^*, b^*) \in \mathbb{Q}$.*

*Proof (explicit witness).* Take $q_1 = \frac{1}{2}$ ($\alpha_1 = 1$), $q_2 = \frac{1}{3}$ ($\alpha_2 = 2$), and targets $y_1 = 2$, $y_2 = 3$. Solving the $2 \times 2$ linear system $\alpha_i P + Q = \alpha_i y_i + \ln y_i$ ($i = 1, 2$) yields
$$P^* = 4 + \ln\!\left(\frac{3}{2}\right) \approx 4.4054651081 > 0, \qquad Q^* = -2 + \ln\!\left(\frac{4}{3}\right) \approx -1.7123179275 < 0.$$
Since $V^* = e^{Q^*} < 1 < P^*$, we have $P^* \neq V^*$. Setting $u^* := W_0(-Q^*/P^*) > 0$ (well-defined since $-Q^*/P^* > 0$), $a^* := e^{-u^*} \in (0, 1)$, and $b^* := P^*/a^* > 0$, we verify immediately:
$$a^* b^* = P^*, \qquad b^* \ln a^* = \frac{P^*}{e^{-u^*}}(-u^*) = -P^*\,u^* e^{u^*} = -P^*\left(-\frac{Q^*}{P^*}\right) = Q^*.$$
Hence $(a^*, b^*) \notin \mathcal{L}_2$, $M_{1/2}(a^*, b^*) = 2 \in \mathbb{Q}$, and $M_{1/3}(a^*, b^*) = 3 \in \mathbb{Q}$ (verified to $3.6 \times 10^{-71}$ in `verify_pi_tower_transcendence.py`, with $a^* \approx 0.7477794406551951111325212$, $b^* \approx 5.891396404597791910328301$). (Moreover, at algebraic $(2, 3) \notin \mathcal{L}_2$, the boundary ranks $q = 0, 1$ give $M_0(2,3) = 6, M_1(2,3) = 8 \in \mathbb{Q}$.) $\blacksquare$

### 1.3 Immediate Specializations to $\pi^\pi$ and the Full $\pi$-Tower

**Corollary I.4 (Unconditional $\pi^\pi$ & $\pi$-tower 3-term disjunctions) `[PROVED (unconditional)]`.**
1. *(Hermite–Lindemann 1882 only!)* For ANY two distinct **rational** ranks $q_1, q_2 \in (0, 1) \cap \mathbb{Q}$ (e.g., $q_1 = \frac{1}{2}, q_2 = \frac{1}{3}$), **at least one of $\{\pi^\pi,\; M_{q_1}(\pi, \pi),\; M_{q_2}(\pi, \pi)\}$ is transcendental**.
2. *(Arbitrary height $k \ge 1$ of the $\pi$-tower)* For EVERY integer $k \ge 1$ and ANY two distinct **rational** (resp. **algebraic**) ranks $q_1, q_2 \in (0, 1)$, **at least one of $\{\pi_{k+1},\; M_{q_1}(\pi, \pi_k),\; M_{q_2}(\pi, \pi_k)\}$ is transcendental** (using ONLY Hermite–Lindemann for rational ranks, and Baker for algebraic ranks).
3. *(Strip 1 at $(\pi, \pi)$)* For ANY three distinct **rational** (resp. **algebraic**) ranks $q_1, q_2, q_3 \in (0, 1)$, **at least one of $\{A_{q_1}(\pi, \pi),\; A_{q_2}(\pi, \pi),\; A_{q_3}(\pi, \pi)\}$ is transcendental**; and across ALL of $[0, 1] \cap \overline{\mathbb{Q}}$, at most two algebraic ranks can make $A_q(\pi, \pi)$ (resp. $M_q(\pi, \pi)$) algebraic (with $q = 0$ already excluded since $2\pi, \pi^2 \notin \overline{\mathbb{Q}}$ by Lindemann 1882!).

*Proof.* For every $k \ge 1$, $\pi_k \ge \pi > e$, so $\pi^{\pi_k} > \pi \cdot \pi_k$ (equivalently $\pi_k \ln\pi > \ln\pi + \ln\pi_k$, since $(\pi_k - 1)\ln\pi > \pi_k - 1 > \ln\pi_k$ for all $\pi_k > 1$). Hence $(\pi, \pi_k) \notin \mathcal{L}_2$ for all $k \ge 1$, and $(\pi, \pi) \notin \mathcal{L}_1$ since $\pi^2 > 2\pi$. Apply Theorem I.2(2)–(3) with $q_3 = 1$ ($\alpha_3 = 0$, $y_3 = \pi^{\pi_k} = \pi_{k+1}$) for (1)–(2) and with interior $q_1, q_2, q_3$ for (3). Note that when $q_3 = 1$, the simplified determinant (1.5) $\Delta_g(0, \alpha_1, \alpha_2) = \alpha_1\alpha_2(y_2 - y_1) \neq 0$ bypasses $g''$ completely! $\blacksquare$

### 1.4 Extension Across the $(s, q)$ Surface ($s = 0$ and $s = -1$)

How does transcendence at $(\pi, \pi)$ behave as we move off Construction A ($s = 1$) across the $(s, q)$ surface?

**Theorem I.5 (Transcendence contrast across $s \in \{-1, 0, 1\}$ at $(\pi, \pi)$) `[PROVED (unconditional)]` + `[OPEN]`.**
1. *(Box–Cox and Canonical $s = 0$ slices — individually transcendental!)* For **EVERY rational rank $q \in [0, 1) \cap \mathbb{Q}$**, all four values
   $$A_{0,q}^{\mathrm{BC}}(\pi, \pi),\qquad A_{0,q}^{\mathrm{can}}(\pi, \pi),\qquad M_{0,q}^{\mathrm{BC}}(\pi, \pi),\qquad M_{0,q}^{\mathrm{can}}(\pi, \pi)$$
   are **individually unconditionally transcendental** (by **Lindemann 1882** alone).
2. *(Box–Cox $s = -1$ Strip 1 — individually transcendental!)* For **EVERY algebraic rank $q \in [0, 1] \cap \overline{\mathbb{Q}}$**,
   $$A_{-1,q}^{\mathrm{BC}}(\pi, \pi) = q\pi^2 + 2(1-q)\pi - (1-q)$$
   is **individually unconditionally transcendental** (Lindemann 1882).
3. *(Canonical $s = -1$ Strip 1 — exact $q \leftrightarrow 1-q$ reflection disjunction!)* For **EVERY algebraic rank $q \in (0, 1) \cap \overline{\mathbb{Q}}$ with $q \neq \frac{1}{2}$**, **at least one of $\{A_{-1,q}^{\mathrm{can}}(\pi, \pi),\; A_{-1,1-q}^{\mathrm{can}}(\pi, \pi)\}$ is unconditionally transcendental** (Lindemann 1882).
4. *(Box–Cox $s = -1$ Strip 2 — honest open barrier `[OPEN]`)* On $s = -1$, $M_{-1,q}^{\mathrm{BC}}(\pi, \pi) = \frac{((1-q) + q\pi)^\pi - (1-q)}{q}$ interpolates from $\pi^2$ ($q = 0$, transcendental) to $\pi^\pi$ ($q = 1$, `[OPEN]`). Unlike $s = 1$, the base $(1-q) + q\pi$ varies with $q$, so $(P, Q)$-elimination fails and transcendence of $M_{-1,q}^{\mathrm{BC}}(\pi, \pi)$ for $q \in (0, 1] \cap \overline{\mathbb{Q}}$ remains `[OPEN]`. (However, for algebraic $a > 0, a \neq 1$, $M_{-1,q}^{\mathrm{BC}}(a, \pi) = \frac{((1-q)+qa)^\pi - (1-q)}{q}$ obeys Roy's 2-term disjunction: at least one of $M_{-1,q_1}^{\mathrm{BC}}(a, \pi), M_{-1,q_2}^{\mathrm{BC}}(a, \pi)$ is transcendental whenever $(1-q_1)+q_1 a$ and $(1-q_2)+q_2 a$ are multiplicatively independent.)

*Proof.*
(1) Write $q = m/n \in [0, 1) \cap \mathbb{Q}$ ($0 \le m < n$) and set $t := \pi^{1/n}$. Since $\Phi_{0,q}^{\mathrm{BC}}(x) = \frac{x^{1-q}-1}{1-q}$ and $\Phi_{0,q}^{\mathrm{can}}(x) = \frac{x^{1-q} - q(2-q)}{1-q}$, if $y \in \overline{\mathbb{Q}}$ equals $A_{0,q}^{\mathrm{BC}}(\pi, \pi)$ or $A_{0,q}^{\mathrm{can}}(\pi, \pi)$, then $2 t^{n-m} - c_q = y^{1-q} \in \overline{\mathbb{Q}}$ ($c_q \in \{1, q(2-q)\}$), giving $t^{n-m} \in \overline{\mathbb{Q}}$ and hence $\pi = t^n \in \overline{\mathbb{Q}}$, contradicting Lindemann (1882). Similarly, if $y \in \overline{\mathbb{Q}}$ equals $M_{0,q}^{\mathrm{BC}}(\pi, \pi)$ or $M_{0,q}^{\mathrm{can}}(\pi, \pi)$, then
$$t^{2n - m} - c_q t^n + \bigl(c_q - y^{1-q}\bigr) = 0,$$
a monic polynomial equation of degree $2n - m > n \ge 1$ over $\overline{\mathbb{Q}}$ satisfied by $t = \pi^{1/n}$, forcing $t \in \overline{\mathbb{Q}}$ and $\pi = t^n \in \overline{\mathbb{Q}}$, contradiction.

(2) Since $q$ and $2(1-q)$ cannot both vanish on $[0, 1]$, $q\pi^2 + 2(1-q)\pi - (1-q) = y \in \overline{\mathbb{Q}}$ is a nontrivial polynomial equation of degree $1$ or $2$ for $\pi$ over $\overline{\mathbb{Q}}$, contradicting Lindemann (1882).

(3) From $\Phi_{-1,q}^{\mathrm{can}}(u) = (1-q) + \frac{1}{q}\ln((1-q)+qu)$, we have $q A_{-1,q}^{\mathrm{can}}(\pi, \pi) + (1-q) = e^{q(1-q)}((1-q) + q\pi)^2$ (verified to $0.0$ in `verify_pi_tower_transcendence.py`). Because $q(1-q)$ is invariant under $q \mapsto 1-q$, assuming both $A_{-1,q}^{\mathrm{can}}(\pi, \pi)$ and $A_{-1,1-q}^{\mathrm{can}}(\pi, \pi)$ are algebraic and dividing the two equations cancels $e^{q(1-q)}$ identically, giving
$$\frac{(1-q) + q\pi}{q + (1-q)\pi} = c \in \overline{\mathbb{Q}} \implies \bigl(q - c(1-q)\bigr)\pi = c q - (1-q).$$
If $q - c(1-q) = 0$, then $c = \frac{q}{1-q}$, whence $cq - (1-q) = \frac{2q - 1}{1-q} \neq 0$ (as $q \neq \frac{1}{2}$), contradiction. Thus $q - c(1-q) \neq 0$ and $\pi \in \overline{\mathbb{Q}}$, contradicting Lindemann (1882). $\blacksquare$

---

## Part II — Pushing Roy's Strong Six Exponentials, Strong Four Exponentials, and Nesterenko (1996) Around $\pi^\pi$

### 2.1 Unconditional Building Blocks: Gelfond–Schneider & Baker

We first record two sharp unconditional lemmas that simplify and strengthen all subsequent Strong Six / Strong Four arguments.

**Lemma II.1 (Unconditional $\{\ln\pi, \pi^\pi\}$ disjunction — Gelfond–Schneider 1934) `[PROVED (unconditional)]`.**
*At least one of $\ln\pi$ and $\pi^\pi$ is transcendental.*

*Proof.* Suppose $\beta := \ln\pi \in \overline{\mathbb{Q}}$. Since $\pi > 1$, $\beta$ is a positive real algebraic number, so $-i\beta \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$. Writing $\pi^\pi = e^{\beta\pi} = (e^{i\pi})^{-i\beta} = (-1)^{-i\beta}$, **Gelfond–Schneider (1934)** implies that $\pi^\pi$ is transcendental. $\blacksquare$

*(Epistemic note: Neither $\ln\pi \notin \overline{\mathbb{Q}}$ nor $\pi^\pi \notin \overline{\mathbb{Q}}$ is known individually! Lemma II.1 rigorously guarantees that **whenever we assume $\pi^\pi \in \overline{\mathbb{Q}}$ for contradiction**, $\ln\pi$ is automatically transcendental — without needing $\pi^{\pi^\pi} \in \overline{\mathbb{Q}}$!)*

**Proposition II.2 (Individual unconditional transcendence of $M_q(1, \pi)$ — Baker 1966) `[PROVED (unconditional)]`.**
*For EVERY algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ and EVERY nonzero $t \in \overline{\mathbb{Q}}\cdot\mathcal{L}$ (a homogeneous $\overline{\mathbb{Q}}$-linear combination of logarithms of algebraic numbers; in particular $t = \pi = (-i)\ln(-1)$ or $t = \ln a$ for algebraic $a > 0, a \neq 1$), the Construction-A value $M_q(1, t) = \frac{1}{\alpha_q} W(\alpha_q e^{\alpha_q t})$ is **individually unconditionally transcendental**.*

*Proof.* Put $y := M_q(1, t) > 0$. Since $\Phi_q(1) = 1 - q$, the defining equation $\Phi_q(y) = t\Phi_q(1)$ reads $\alpha_q y + \ln y - \alpha_q t = 0$. Write $t = \sum_{j=1}^k \gamma_j \ln \beta_j$ ($\gamma_j \in \overline{\mathbb{Q}}$, $\beta_j \in \overline{\mathbb{Q}}^\times$). If $y \in \overline{\mathbb{Q}}$, then
$$\alpha_q y + \ln y - \sum_{j=1}^k (\alpha_q \gamma_j)\ln\beta_j = 0$$
has algebraic nonzero constant term $\alpha_q y > 0$, directly contradicting **Baker's inhomogeneous theorem (1966 / 1975 Thm. 2.1)**. (At $q = \frac{1}{2}, t = \pi$, this proves $W(e^\pi) = M_{1/2}(1, \pi) \approx 2.30605456837411\dots$ is unconditionally transcendental!) $\blacksquare$

### 2.2 New Unconditional 3-Term $\pi$-Tower Disjunctions via Roy (1992) + Baker (1966)

In [`GSRoute.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/GSRoute.lean#L239-L280), `pi_tower_three` applies Roy's Strong Six Exponentials to $y = (1, \ln\pi)$ and $x = (1, \pi, \ln\sigma_q(a))$ to deduce that one of $\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \ln\pi)\}$ is transcendental (with `hx : AlgIndep ![1, π, lnσ q a]` passed as an explicit hypothesis). Using BOTH dual orientations $y = (1, \ln\pi)$ and $y = (1, \pi)$ together with Baker's inhomogeneous theorem, we establish four unconditional families — and diagnose the exact `[NULL]` boundary of Roy's theorem.

**Theorem II.3 (Four Unconditional 3-Term $\pi$-Tower Disjunctions & Sharpness of Roy 1992) `[PROVED (unconditional)]` + `[NULL]`.**
*Let $a \in \overline{\mathbb{Q}} \cap \mathbb{R}_{>0}$ with $a \neq 1$, and let $q \in (0, 1) \cap \overline{\mathbb{Q}}$. Then at least one element is **unconditionally transcendental** in EACH of the following four triples:*
1. **$\bigl\{\pi^\pi,\; \pi^{\pi^\pi},\; \pi^{\ln a}\bigr\}$** *(equivalently $\{\pi^\pi, \pi^{\pi^\pi}, a^{\ln\pi}\}$; e.g. $a = 2$)*;
2. **$\bigl\{\pi^\pi,\; \pi^{\pi^\pi},\; M_q(a, \ln\pi)\bigr\}$** *(discharging `GSRoute.lean`'s hypothesis `hx` unconditionally via Baker)*;
3. **$\bigl\{\pi^\pi,\; \pi^{\pi^\pi},\; a^\pi\bigr\}$** *(e.g., at least one of $\pi^\pi, \pi^{\pi^\pi}, 2^\pi$ is transcendental!)*;
4. **$\bigl\{\pi^\pi,\; \pi^{\pi^\pi},\; M_q(a, \pi)\bigr\}$** *(e.g., at least one of $\pi^\pi, \pi^{\pi^\pi}, M_{1/2}(2, \pi)$ is transcendental!)*.

*Additionally:*
5. *(2-term sharpening of classical Six Exponentials)* For ANY multiplicatively independent algebraic $a, b > 0$ (e.g. $a = 2, b = 3$), **at least one of $\{a^\pi, b^\pi\}$ is unconditionally transcendental** (improving classical Six Exponentials' 3-term $\{2^\pi, 3^\pi, 5^\pi\}$ because $1 \cdot \pi \in \widetilde{\mathcal{L}}$).
6. *(`NULL` obstruction for pure-$\pi$ triples under Roy)* Under the assumption $A = \pi^\pi \in \overline{\mathbb{Q}}$ and $B = \pi^A \in \overline{\mathbb{Q}}$, we have $\pi, \ln\pi, \pi\ln\pi \in \widetilde{\mathcal{L}}$, **but neither $\pi^2$ nor $(\ln\pi)^2$ is known to lie in $\widetilde{\mathcal{L}}$** (and Schanuel predicts $\pi^2, (\ln\pi)^2 \notin \widetilde{\mathcal{L}}$). Consequently, Roy's Strong Six Exponentials cannot close a $3 \times 2$ matrix with $x_3 \in \{\pi^2, \ln\pi, \ln\sigma_q(\pi)\}$ against $y = (1, \ln\pi)$ or $y = (1, \pi)$ to yield a pure-$\pi$ triple such as $\{\pi^\pi, \pi^{\pi^\pi}, \pi^{\pi^{\pi^\pi}}\}$ or $\{\pi^\pi, \pi^{\pi^\pi}, M_q(\pi, \pi)\}$.

*Proof.*
Put $A := \pi^\pi > 1$, $B := \pi^A > 1$, $L := \ln\pi > 0$. In all four cases (1)–(4), assume for contradiction that $A, B \in \overline{\mathbb{Q}}$ together with the third element. Then $L = \frac{1}{A}\ln B \in \widetilde{\mathcal{L}}$, $\pi L = \ln A \in \widetilde{\mathcal{L}}$, and $\pi = (-i)\ln(-1) \in \widetilde{\mathcal{L}}$. Also $L \notin \overline{\mathbb{Q}}$ (by Lemma II.1, or directly because $B = e^{AL} \in \overline{\mathbb{Q}}$ with $A \in \overline{\mathbb{Q}}^\times$ forces $L \notin \overline{\mathbb{Q}}$ by Hermite–Lindemann).

**Proof of (1) and (2):** Take $y := (1, L)$ (which is $\overline{\mathbb{Q}}$-linearly independent since $L \notin \overline{\mathbb{Q}}$).
- Because $i\pi = \ln(-1) \in i\mathbb{R} \setminus \{0\}$ and $\ln a \in \mathbb{R} \setminus \{0\}$ are $\mathbb{Q}$-linearly independent, **Baker's Theorem (1966)** guarantees that $1, i\pi, \ln a$ — and hence $1, \pi, \ln a$ — are $\overline{\mathbb{Q}}$-linearly independent! Since $\alpha_q a \in \overline{\mathbb{Q}}$, $1, \pi, \ln\sigma_q(a) = \alpha_q a + \ln a$ are likewise $\overline{\mathbb{Q}}$-linearly independent.
- For (1), take $x := (1, \pi, \ln a)$: the six products are $1, L, \pi, \pi L = \ln A, \ln a, (\ln a)L = \ln(\pi^{\ln a})$, all in $\widetilde{\mathcal{L}}$, contradicting **Roy (1992)**.
- For (2), take $x := (1, \pi, \ln\sigma_q(a))$: the six products are $1, L, \pi, \ln A, \ln\sigma_q(a), \ln\sigma_q(M_q(a, L))$, all in $\widetilde{\mathcal{L}}$, contradicting **Roy (1992)**.

**Proof of (3) and (4):** Take $y := (1, \pi)$ (which is $\overline{\mathbb{Q}}$-linearly independent by Lindemann 1882).
- *Claim (multiplicative independence of $B$ and $a$):* Under $A, B \in \overline{\mathbb{Q}}$ and either (3) $a^\pi \in \overline{\mathbb{Q}}$ or (4) $y_0 := M_q(a, \pi) \in \overline{\mathbb{Q}}$, the algebraic numbers $B$ and $a$ are multiplicatively independent.
  *Proof of Claim:* Suppose $B^m = a^n$ for $(m, n) \in \mathbb{Z}^2 \setminus \{(0, 0)\}$. Since $B > 1$ and $a > 0, a \neq 1$, both $m \neq 0$ and $n \neq 0$, and $m A L = m \ln B = n \ln a$, so $\pi\ln a = \frac{mA}{n}\pi L = \frac{mA}{n}\ln A$.
  - In case (3) ($a^\pi \in \overline{\mathbb{Q}}$): $\ln(a^\pi) = \frac{mA}{n}\ln A$, where both $a^\pi \neq 1$ and $A > 1$ are positive algebraic numbers and $\frac{mA}{n} \in \overline{\mathbb{Q}}^\times$. By **Baker (1966)** (or Gelfond–Schneider), the ratio of two nonzero logarithms of algebraic numbers is algebraic only if it is rational, so $\frac{mA}{n} \in \mathbb{Q}^\times$, hence $A = r \in \mathbb{Q}_{>0}$. Then $B^m = \pi^{rm} = a^n \in \overline{\mathbb{Q}}$, forcing $\pi \in \overline{\mathbb{Q}}$, contradicting Lindemann (1882).
  - In case (4) ($y_0 = M_q(a, \pi) \in \overline{\mathbb{Q}}_{>0}$): $\Phi_q(y_0) = \pi\Phi_q(a)$ reads $\alpha_q y_0 + \ln y_0 = \alpha_q a \pi + \pi\ln a = \alpha_q a \pi + \frac{mA}{n}\ln A$. Writing $\pi = (-i)\ln(-1)$ gives
    $$\alpha_q y_0 + \ln y_0 - \frac{mA}{n}\ln A + (i\alpha_q a)\ln(-1) = 0,$$
    which has **nonzero algebraic constant term** $\alpha_q y_0 > 0$, directly contradicting **Baker's inhomogeneous theorem (1966)**! $\square$
- Since $B$ and $a$ are multiplicatively independent, **Baker (1966)** implies $1, \ln B, \ln a$ are $\overline{\mathbb{Q}}$-linearly independent. Because $A \in \overline{\mathbb{Q}}^\times$ and $\alpha_q a \in \overline{\mathbb{Q}}$, both $x^{(3)} := (1, L, \ln a)$ and $x^{(4)} := (1, L, \ln\sigma_q(a))$ are $\overline{\mathbb{Q}}$-linearly independent.
- All six products $x_i^{(3)} y_j$ are $1, \pi, L, \ln A, \ln a, \ln(a^\pi) \in \widetilde{\mathcal{L}}$; all six products $x_i^{(4)} y_j$ are $1, \pi, L, \ln A, \ln\sigma_q(a), \ln\sigma_q(M_q(a, \pi)) \in \widetilde{\mathcal{L}}$. Both contradict **Roy (1992)**.

**Proof of (5):** Apply Roy (1992) to $x = (1, \ln a, \ln b)$ ($\overline{\mathbb{Q}}$-independent by Baker since $a, b$ are multiplicatively independent) and $y = (1, \pi)$: the six products are $1, \pi, \ln a, \ln(a^\pi), \ln b, \ln(b^\pi)$.

**Proof of (6):** Taking $y = (1, L)$, the candidate $x_3 = \pi^2$ fails at $x_3 y_1 = \pi^2 \notin \widetilde{\mathcal{L}}$; $x_3 = L$ fails at $x_3 y_2 = L^2 \notin \widetilde{\mathcal{L}}$; $x_3 = \ln\sigma_q(\pi) = \alpha_q\pi + L$ fails at $x_3 y_2 = \alpha_q\pi L + L^2 \notin \widetilde{\mathcal{L}}$ (and similarly against $y = (1, \pi)$, $x_3 y_2 = \alpha_q\pi^2 + \pi L$ still contains $\pi^2$); while $x_3 = A$ is $\overline{\mathbb{Q}}$-dependent on $1$ under $A \in \overline{\mathbb{Q}}$. $\blacksquare$

### 2.3 Sharp Conditional Reductions under Strong Four Exponentials

**Theorem II.4 (Strong Four Exponentials eliminates the third term) `[PROVED (conditional on Strong Four Exponentials)]`.**
*Assume the Strong Four Exponentials Conjecture. Let $a \in \overline{\mathbb{Q}} \cap \mathbb{R}_{>0}$ with $a \neq 1$ and $q \in (0, 1) \cap \overline{\mathbb{Q}}$. Then:*
1. **At least one of $\{\pi^\pi,\; \pi^{\pi^\pi}\}$ is transcendental** (eliminating the third term of `GSRoute.lean`'s `pi_tower_three` completely!).
2. **At least one of $\{\pi^\pi,\; M_q(a, \ln\pi)\}$ is transcendental**, and **at least one of $\{\pi^\pi,\; \pi^{\ln a}\}$ is transcendental**.
3. **Every $a^\pi$ is individually transcendental**, and **every $M_q(a, \pi)$ is individually transcendental**.

*Proof.*
(1) Assume $A = \pi^\pi \in \overline{\mathbb{Q}}$ and $B = \pi^A \in \overline{\mathbb{Q}}$. Then $x = (1, \pi)$ is $\overline{\mathbb{Q}}$-independent (Lindemann 1882) and $y = (1, L)$ is $\overline{\mathbb{Q}}$-independent (Lemma II.1). The four products are $1, L = A^{-1}\ln B, \pi = (-i)\ln(-1), \pi L = \ln A$, all in $\widetilde{\mathcal{L}}$, contradicting Strong Four Exponentials.

(2) Assume $A = \pi^\pi \in \overline{\mathbb{Q}}$ and $M_q(a, L) \in \overline{\mathbb{Q}}$ (resp. $\pi^{\ln a} \in \overline{\mathbb{Q}}$). By Lemma II.1, $L \notin \overline{\mathbb{Q}}$, so $y = (1, L)$ is $\overline{\mathbb{Q}}$-independent. By Baker (1966), $(1, \pi, \ln a)$ is $\overline{\mathbb{Q}}$-independent, so $x = (\pi, \ln\sigma_q(a))$ (resp. $x = (\pi, \ln a)$) is $\overline{\mathbb{Q}}$-independent! The four products are $\pi, \ln A, \ln\sigma_q(a), \ln\sigma_q(M_q(a, L))$ (resp. $\pi, \ln A, \ln a, \ln(\pi^{\ln a})$), all in $\widetilde{\mathcal{L}}$, contradicting Strong Four Exponentials.

(3) Take $x = (1, \ln a)$ (resp. $x = (1, \ln\sigma_q(a))$), which is $\overline{\mathbb{Q}}$-independent by Hermite–Lindemann (since $\ln a \notin \overline{\mathbb{Q}}$ and $\alpha_q a \in \overline{\mathbb{Q}}$), and $y = (1, \pi)$, which is $\overline{\mathbb{Q}}$-independent by Lindemann. If $a^\pi \in \overline{\mathbb{Q}}$ (resp. $M_q(a, \pi) \in \overline{\mathbb{Q}}$), all four products lie in $\widetilde{\mathcal{L}}$, contradicting Strong Four Exponentials. $\blacksquare$

### 2.4 Nesterenko (1996) & the Elliptic $(s, u, q)$ + Construction A Bridge

Recall from [`elliptic_suq_surface.md`](file:///D:/Math/operator_theory/theorems/elliptic_suq_surface.md) §0–§1 that for a smooth real Weierstrass curve $E_\tau : y^2 = 4x^3 - g_2 x - g_3$ with lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0$, $\tau = \omega_3/\omega_1 \in \mathbb{H}$), quasi-periods $\eta_k = \zeta(\omega_k)$ obeying Legendre's relation $\eta_1\omega_3 - \eta_3\omega_1 = \frac{i\pi}{2}$, Legendre circle radius $R_\Lambda := \frac{\pi}{\operatorname{Area}(\Lambda)}$, and $s = 1$ generator $\Phi_{1,q;\,\tau}(u) = (1-q)u - q\,\zeta(u;\tau)$, the CM points $j = 1728$ ($\tau = i$) and $j = 0$ ($\tau = e^{\pi i/3}$) connect **directly and unconditionally** to Nesterenko's 1996 theorem!

**Theorem II.5 (Unconditional Elliptic $(s, u, q)$ & Construction A Transcendence via Nesterenko 1996) `[PROVED (unconditional)]` + `[NUMERICAL]` (70 dps).**
1. *(Lemniscatic CM curve $j = 1728$, $\tau = i$, $y^2 = 4x^3 - g_2 x$ with ANY algebraic $g_2 \in \overline{\mathbb{Q}}_{>0}$)*
   For the normalized curve $g_2 = 4, g_3 = 0$ ($e_1 = 1, e_2 = 0, e_3 = -1$; general algebraic $g_2 > 0$ scales $\omega_1 \mapsto \lambda\omega_1$, $\eta_1 \mapsto \lambda^{-1}\eta_1$ by the algebraic factor $\lambda = (4/g_2)^{1/4} \in \overline{\mathbb{Q}}_{>0}$):
   $$\omega_1 = \frac{\Gamma(1/4)^2}{4\sqrt{2\pi}}, \qquad \eta_1 = \frac{\pi}{4\omega_1} = \frac{\sqrt{2}\,\pi^{3/2}}{\Gamma(1/4)^2}, \qquad R_{\Lambda_i} = \frac{\pi}{4\omega_1^2} = \frac{8\pi^2}{\Gamma(1/4)^4}. \tag{2.1}$$
   Consequently, by **Nesterenko (1996)** ($\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(1/4)) = 3$):
   - For **EVERY** algebraic $q \in \overline{\mathbb{Q}}$, the elliptic $(s, u, q)$ half-period value $\Phi_{1,q;\,i}(\omega_1) = (1-q)\omega_1 - q\eta_1$ is **unconditionally transcendental** and **algebraically independent of $e^\pi$**;
   - For **ANY two distinct** algebraic $q_1, q_2 \in \overline{\mathbb{Q}}$,
     $$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\Bigl(\Phi_{1,q_1;\,i}(\omega_1),\; \Phi_{1,q_2;\,i}(\omega_1),\; e^\pi\Bigr) = 3; \tag{2.2}$$
   - The Legendre circle radius $R_{\Lambda_i} = \frac{\pi}{\operatorname{Area}(\Lambda_i)}$ satisfies $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, R_{\Lambda_i}, e^\pi) = 3$, and the $s = -1$ 2-torsion wall $A$-period (`elliptic_suq_surface.md` (1.5) at $q_3 = \frac{-e_3}{1 - e_3} = \frac{1}{2}$ for $g_2 = 4$) equals
     $$\Pi_A(-1, \tfrac{1}{2};\, i) = 2(\omega_1 + \eta_1),$$
     which is unconditionally transcendental and algebraically independent of $e^\pi$ (and of $\Phi_{1,q;\,i}(\omega_1)$ for every algebraic $q \neq -1$).
2. *(Eisenstein CM curve $j = 0$, $\tau = e^{\pi i/3}$, $y^2 = 4x^3 - g_3$ with ANY algebraic $g_3 \in \overline{\mathbb{Q}}_{>0}$)*
   For the normalized curve $g_2 = 0, g_3 = 4$ ($e_1 = 1$; general algebraic $g_3 > 0$ scales by $\lambda = (4/g_3)^{1/6} \in \overline{\mathbb{Q}}_{>0}$):
   $$\omega_1 = \frac{\Gamma(1/3)^3}{2^{7/3}\pi}, \qquad \eta_1 = \frac{\pi}{2\sqrt{3}\,\omega_1} = \frac{2^{4/3}\pi^2}{\sqrt{3}\,\Gamma(1/3)^3}, \qquad R_{\Lambda_{\mathrm{Eis}}} = \frac{\pi}{2\sqrt{3}\,\omega_1^2} = \frac{2^{11/3}\pi^3}{\sqrt{3}\,\Gamma(1/3)^6}. \tag{2.3}$$
   Consequently, by **Nesterenko (1996)** ($\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^{\pi\sqrt{3}}, \Gamma(1/3)) = 3$):
   - For **EVERY** algebraic $q \in \overline{\mathbb{Q}}$, $\Phi_{1,q;\,e^{\pi i/3}}(\omega_1) = (1-q)\omega_1 - q\eta_1$ is **unconditionally transcendental** and **algebraically independent of $e^{\pi\sqrt{3}}$**;
   - For **ANY two distinct** algebraic $q_1, q_2 \in \overline{\mathbb{Q}}$,
     $$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\Bigl(\Phi_{1,q_1;\,e^{\pi i/3}}(\omega_1),\; \Phi_{1,q_2;\,e^{\pi i/3}}(\omega_1),\; e^{\pi\sqrt{3}}\Bigr) = 3, \tag{2.4}$$
     and $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, R_{\Lambda_{\mathrm{Eis}}}, e^{\pi\sqrt{3}}) = 3$.
3. *(Construction A & $s = -1$ Nesterenko corollaries)*
   - *(Moving-identity ranks)* The unique Construction-A rank $q^*(e^{-\pi}) = \frac{1}{1 + \pi e^\pi} \in (0, 1)$ with moving identity $e_{q^*} = e^{-\pi}$ is unconditionally transcendental and algebraically independent of $\Gamma(1/4)$ (and similarly $q^*(e^{-\pi\sqrt{3}}) = \frac{1}{1 + \pi\sqrt{3}\,e^{\pi\sqrt{3}}}$ is transcendental and algebraically independent of $\Gamma(1/3)$).
   - *(Inverse strip-2 ranks)* For every algebraic $c \in (0, e^{-\pi})$ (e.g. $c = \frac{1}{24}$), the unique strip-2 rank $q_*(c) = \frac{1 - c e^\pi}{1 - c e^\pi + c\pi} \in (0, 1)$ solving $M_{q_*}(e^\pi, c) = 1$ is unconditionally transcendental; and for any two distinct algebraic $c_1, c_2 \in (0, e^{-\pi})$,
     $$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(q_*(c_1),\; q_*(c_2),\; \Gamma(1/4)\bigr) = 3.$$
   - *(Box–Cox $s = -1$ on $(\pi, e^\pi)$)* For any two distinct algebraic $q_1, q_2 \in [0, 1]$, $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(A_{-1,q_1}^{\mathrm{BC}}(\pi, e^\pi),\; A_{-1,q_2}^{\mathrm{BC}}(\pi, e^\pi),\; \Gamma(1/4)\bigr) = 3$.

*Proof.*
(1) For $y^2 = 4x^3 - 4x$, substituting $x = t^{-1/2}$ in $\omega_1 = \frac{1}{2}\int_1^\infty \frac{dx}{\sqrt{x^3-x}}$ gives $\omega_1 = \frac{1}{4} B(\frac{1}{4}, \frac{1}{2}) = \frac{\Gamma(1/4)\sqrt{\pi}}{4\Gamma(3/4)} = \frac{\Gamma(1/4)^2}{4\sqrt{2\pi}}$ (via Euler's reflection formula $\Gamma(1/4)\Gamma(3/4) = \pi\sqrt{2}$). By $\mathbb{Z}[i]$-invariance of $\Lambda_i$, $\omega_3 = i\omega_1$ and $\eta_3 = \zeta(i\omega_1) = -i\eta_1$, so Legendre's relation $\eta_1\omega_3 - \eta_3\omega_1 = 2i\eta_1\omega_1 = \frac{i\pi}{2}$ yields $\eta_1 = \frac{\pi}{4\omega_1} = \frac{\sqrt{2}\pi^{3/2}}{\Gamma(1/4)^2}$ and $R_{\Lambda_i} = \frac{\pi}{4\omega_1^2} = \frac{8\pi^2}{\Gamma(1/4)^4}$. Put $X := \sqrt{\pi}$, $Y := \Gamma(1/4)$, $Z := e^\pi$, which are algebraically independent over $\overline{\mathbb{Q}}$ by Nesterenko (1996). For any $g_2 \in \overline{\mathbb{Q}}_{>0}$ with $\lambda = (4/g_2)^{1/4} \in \overline{\mathbb{Q}}_{>0}$:
- $\omega_1 \eta_1 = \frac{\pi}{4} = \frac{X^2}{4}$ and $\frac{\omega_1}{\eta_1} = \frac{\lambda^2 Y^4}{8 X^4}$, so $\overline{\mathbb{Q}}(\omega_1, \eta_1) = \overline{\mathbb{Q}}(X, Y)$ has transcendence degree $2$ over $\mathbb{Q}$, and $\overline{\mathbb{Q}}(\omega_1, \eta_1, e^\pi) = \overline{\mathbb{Q}}(X, Y, Z)$ has transcendence degree $3$.
- For any $q \in \overline{\mathbb{Q}}$, $\Phi_{1,q;\,i}(\omega_1) = \frac{(1-q)\lambda Y^4 - 8q\lambda^{-1} X^4}{4\sqrt{2}\, X Y^2} \in \overline{\mathbb{Q}}(X, Y) \setminus \overline{\mathbb{Q}}$ because the monomials $Y^4, X^4, XY^2$ are distinct and $(1-q, q) \neq (0, 0)$. Hence $\Phi_{1,q;\,i}(\omega_1)$ is transcendental and algebraically independent of $Z = e^\pi$.
- For distinct $q_1, q_2 \in \overline{\mathbb{Q}}$, $\det\begin{pmatrix} 1-q_1 & -q_1 \\ 1-q_2 & -q_2 \end{pmatrix} = q_1 - q_2 \neq 0$, so $\overline{\mathbb{Q}}(\Phi_{1,q_1;\,i}(\omega_1), \Phi_{1,q_2;\,i}(\omega_1)) = \overline{\mathbb{Q}}(\omega_1, \eta_1)$, proving (2.2).
- Similarly, $R_{\Lambda_i} \propto X^4/Y^4$ gives $\overline{\mathbb{Q}}(\pi, R_{\Lambda_i}, e^\pi) = \overline{\mathbb{Q}}(X, Y, Z)$ of trdeg $3$; and $\Pi_A(-1, \tfrac{1}{2}; i) = 2(\omega_1 + \eta_1) = 2\Phi_{1,-1;\,i}(\omega_1)$ follows from `elliptic_suq_surface.md` (1.5) at $e_1 = 1, e_2 = 0, e_3 = -1$.

(2) For $y^2 = 4x^3 - 4$, substituting $x = t^{-1/3}$ in $\omega_1 = \frac{1}{2}\int_1^\infty \frac{dx}{\sqrt{x^3-1}}$ gives $\omega_1 = \frac{1}{6}B(\frac{1}{6}, \frac{1}{2}) = \frac{\Gamma(1/6)\sqrt{\pi}}{6\Gamma(2/3)}$. Using Legendre's duplication formula $\Gamma(1/6)\Gamma(2/3) = 2^{2/3}\sqrt{\pi}\Gamma(1/3)$ and Euler's reflection formula $\Gamma(1/3)\Gamma(2/3) = \frac{2\pi}{\sqrt{3}}$ gives $\omega_1 = \frac{\Gamma(1/3)^3}{2^{7/3}\pi}$. By $\mathbb{Z}[e^{\pi i/3}]$-invariance, $\omega_3 = e^{\pi i/3}\omega_1$ and $\eta_3 = e^{-\pi i/3}\eta_1$, so Legendre's relation $(e^{\pi i/3} - e^{-\pi i/3})\eta_1\omega_1 = i\sqrt{3}\eta_1\omega_1 = \frac{i\pi}{2}$ yields $\eta_1 = \frac{\pi}{2\sqrt{3}\omega_1} = \frac{2^{4/3}\pi^2}{\sqrt{3}\Gamma(1/3)^3}$ and $R_{\Lambda_{\mathrm{Eis}}} = \frac{\pi}{2\sqrt{3}\omega_1^2} = \frac{2^{11/3}\pi^3}{\sqrt{3}\Gamma(1/3)^6}$. Again $\omega_1\eta_1 = \frac{\pi}{2\sqrt{3}}$ and $\omega_1/\eta_1 \propto \Gamma(1/3)^6/\pi^3$, so $\overline{\mathbb{Q}}(\omega_1, \eta_1, e^{\pi\sqrt{3}}) = \overline{\mathbb{Q}}(\pi, \Gamma(1/3), e^{\pi\sqrt{3}})$ has transcendence degree $3$ by Nesterenko (1996), yielding (2.4).

(3) Solving $\Phi_q(e^{-\pi}) = (1-q)e^{-\pi} - q\pi = 0$ gives $q^*(e^{-\pi}) = \frac{1}{1 + \pi e^\pi} \in (0, 1)$, nonconstant in $\overline{\mathbb{Q}}(\pi, e^\pi)$, hence transcendental and algebraically independent of $\Gamma(1/4)$. Solving $\Phi_q(1) = c\Phi_q(e^\pi)$ gives $1-q = c((1-q)e^\pi + q\pi) \iff \alpha_q(c) = \frac{1-q_*(c)}{q_*(c)} = \frac{c\pi}{1 - c e^\pi} > 0$ for $0 < c < e^{-\pi}$, whence $q_*(c) = \frac{1 - c e^\pi}{1 - c e^\pi + c\pi} \in (0, 1)$. For distinct algebraic $c_1, c_2$, $\frac{1}{\alpha_q(c_j)} = \frac{1}{c_j\pi} - \frac{e^\pi}{\pi}$ ($j = 1, 2$) is an invertible linear system for $(\pi^{-1}, e^\pi/\pi)$, so $\overline{\mathbb{Q}}(q_*(c_1), q_*(c_2), \Gamma(1/4)) = \overline{\mathbb{Q}}(\pi, e^\pi, \Gamma(1/4))$ has trdeg $3$. Finally, $A_{-1,q}^{\mathrm{BC}}(\pi, e^\pi) = (1-q)(\pi + e^\pi - 1) + q\pi e^\pi$ recovers both elementary symmetric polynomials $\pi + e^\pi$ and $\pi e^\pi$ from any two distinct algebraic $q_1, q_2 \in [0, 1]$, giving $\overline{\mathbb{Q}}(A_{-1,q_1}^{\mathrm{BC}}, A_{-1,q_2}^{\mathrm{BC}}, \Gamma(1/4)) = \overline{\mathbb{Q}}(\pi, e^\pi, \Gamma(1/4))$ of trdeg $3$. $\blacksquare$

*(Numerical verification in `verify_pi_tower_transcendence.py`: ALL identities in (2.1), (2.3), $\Pi_A(-1, \frac{1}{2}; i)$, $q^*(e^{-\pi})$, and $q_*(1/24)$ are verified against independent high-precision quadrature, complete elliptic integrals $K, E$, and the $E_2(\tau)$ $q$-series to errors $\le 1.8 \times 10^{-71}$!)*

---

## Part III — Complete Schanuel-Conditional Theory of the Full $\pi$-Tower, Construction A at $\pi$, and Super-Roots of $\pi$

Every theorem in Part III is **`[PROVED (conditional on Schanuel)]`**. We verify every $\mathbb{Q}$-linear independence hypothesis explicitly with zero shortcuts.

### 3.1 Arbitrary-Height $\pi$-Tower Independence (Generalizing `PiTower.lean`)

**Theorem III.1 (Arbitrary-height $\pi$-tower independence) `[PROVED (conditional on Schanuel)]`.**
*Assume Schanuel's Conjecture. For every integer $n \ge 1$, the $n + 1$ numbers $\pi, \ln\pi, \pi_2, \pi_3, \dots, \pi_n$ are **algebraically independent over $\mathbb{Q}$**:*
$$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(\pi,\; \ln\pi,\; \pi^\pi,\; \pi^{\pi^\pi},\; \dots,\; \pi \uparrow\uparrow n\bigr) = n + 1. \tag{3.1}$$

*Proof (induction on $n \ge 1$).*
Recall $L := \ln\pi > 0$ and $\pi_k = \exp(\pi_{k-1} L)$ for $k \ge 1$ ($\pi_0 = 1, \pi_1 = \pi$).
- *Base case $n = 1$:* Take $z = (i\pi, L)$. Since $i\pi \in i\mathbb{R} \setminus \{0\}$ and $L \in \mathbb{R} \setminus \{0\}$, $z$ is $\mathbb{Q}$-linearly independent. Its exponentials are $(-1, \pi)$, and all four numbers lie in $\mathbb{Q}(i)(\pi, L)$. Schanuel gives $2 \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(i\pi, L, -1, \pi) \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, L) \le 2$, so $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, L) = 2$.
- *Inductive step ($n - 1 \to n$, $n \ge 2$):* Assume $\pi_1, L, \pi_2, \dots, \pi_{n-1}$ are algebraically independent over $\mathbb{Q}$. Consider the $n + 1$ complex numbers
  $$z_0 := i\pi,\qquad z_1 := L,\qquad z_2 := \pi_1 L,\qquad \dots,\qquad z_n := \pi_{n-1} L.$$
  *$\mathbb{Q}$-linear independence:* Suppose $c_0(i\pi) + c_1 L + \sum_{k=2}^n c_k \pi_{k-1} L = 0$ ($c_j \in \mathbb{Q}$). Taking the imaginary part yields $c_0 \pi = 0 \implies c_0 = 0$. Dividing the real part by $L > 0$ gives $c_1 + \sum_{k=2}^n c_k \pi_{k-1} = 0$, a linear polynomial over $\mathbb{Q}$ vanishing at the algebraically independent tuple $(\pi_1, \dots, \pi_{n-1})$, forcing $c_1 = \dots = c_n = 0$.
  *Transcendence degree count:* The exponentials are $e^{z_0} = -1$ and $e^{z_k} = \pi_k$ ($1 \le k \le n$). All $2(n+1)$ numbers $z_j, e^{z_j}$ lie in $\mathbb{Q}(i)(\pi_1, L, \pi_2, \dots, \pi_n)$, so Schanuel yields
  $$n + 1 \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(z_0, \dots, z_n, e^{z_0}, \dots, e^{z_n}) \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi_1, L, \pi_2, \dots, \pi_n) \le n + 1. \qquad \blacksquare$$

**Proposition III.2 (Joint independence with $e, e^e, e^\pi, \pi^e$) `[PROVED (conditional on Schanuel)]`.**
*Assume Schanuel's Conjecture. For every $n \ge 1$, the $n + 5$ numbers*
$$e,\; \pi,\; \ln\pi,\; e^e,\; e^\pi,\; \pi^e,\; \pi_2,\; \dots,\; \pi_n$$
*are algebraically independent over $\mathbb{Q}$.*

*Proof.* Build in four staged applications of Schanuel:
1. $z = (1, i\pi)$ ($\mathbb{Q}$-independent: real vs. imaginary) gives $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(e, \pi) = 2$.
2. $z = (1, i\pi, L)$: $c_0 + c_1(i\pi) + c_2 L = 0 \implies c_1 = 0$, and $c_2 \neq 0 \implies L = -c_0/c_2 \in \mathbb{Q} \implies \pi = e^{-c_0/c_2}$ algebraic over $\mathbb{Q}(e)$, contradicting Stage 1. Thus $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(e, \pi, L) = 3$.
3. $z = (1, i\pi, L, e, \pi, eL)$: taking imaginary part gives $c_1 = 0$, and the real part $c_0 + c_3 e + c_4 \pi + c_2 L + c_5 eL = 0$ is a $\mathbb{Q}$-linear combination of five distinct monomials in the algebraically independent triple $(e, \pi, L)$, forcing all coefficients to vanish. Exponentials are $(e, -1, \pi, e^e, e^\pi, \pi^e)$, yielding $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(e, \pi, L, e^e, e^\pi, \pi^e) = 6$.
4. Induction on $k = 2, \dots, n$: take $z = (1, i\pi, L, e, \pi, eL, \pi_1 L, \dots, \pi_{k-1} L)$ ($k + 5$ elements). Imaginary part forces the $i\pi$-coefficient to vanish, and the real part $c_0 + c_3 e + c_4 \pi + (c_2 + c_5 e + \sum_{j=1}^{k-1} d_j \pi_j)L = 0$ is a $\mathbb{Q}$-linear combination of distinct monomials in the algebraically independent set $\{e, \pi, L, \pi_2, \dots, \pi_{k-1}\}$, forcing all coefficients to vanish. Schanuel gives $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(e, \pi, L, e^e, e^\pi, \pi^e, \pi_2, \dots, \pi_k) = k + 5$. $\blacksquare$

### 3.2 Full Construction A Rank-Deformation Independence at $\pi$

**Theorem III.3 (Joint rank-deformation independence for $A_q(\pi, \pi)$ and $M_q(\pi, \pi)$) `[PROVED (conditional on Schanuel)]`.**
*Assume Schanuel's Conjecture. Let $n \ge 2$, let $q_1, \dots, q_\ell \in (0, 1) \cap \overline{\mathbb{Q}}$ be distinct, and let $p_1, \dots, p_m \in (0, 1) \cap \overline{\mathbb{Q}}$ be distinct. Then the $n + 1 + \ell + m$ numbers*
$$\pi,\; \ln\pi,\; \pi_2,\; \dots,\; \pi_n,\; A_{q_1}(\pi, \pi),\; \dots,\; A_{q_\ell}(\pi, \pi),\; M_{p_1}(\pi, \pi),\; \dots,\; M_{p_m}(\pi, \pi)$$
*are **algebraically independent over $\mathbb{Q}$**! In particular, for any distinct algebraic $p_1, \dots, p_m \in (0, 1)$,*
$$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(\pi,\; \ln\pi,\; \pi^\pi,\; M_{p_1}(\pi, \pi),\; \dots,\; M_{p_m}(\pi, \pi)\bigr) = m + 3. \tag{3.2}$$

*Proof.* Put $\alpha_j := \frac{1-q_j}{q_j} \in \overline{\mathbb{Q}}_{>0}$ (distinct), $\beta_i := \frac{1-p_i}{p_i} \in \overline{\mathbb{Q}}_{>0}$ (distinct), $w_j := A_{q_j}(\pi, \pi)$, and $y_i := M_{p_i}(\pi, \pi)$. Recall:
$$\ln y_i = \beta_i(\pi^2 - y_i) + \pi L \quad (1 \le i \le m), \qquad \ln w_j = \alpha_j(2\pi - w_j) + 2L \quad (1 \le j \le \ell). \tag{3.3}$$
We first adjoin $y_1, \dots, y_m$ inductively to the base set $\{\pi, L, \pi_2, \dots, \pi_n\}$ (which has transcendence degree $n + 1$ by Theorem III.1), and then adjoin $w_1, \dots, w_\ell$ inductively.

*Phase 1 (adjoining $y_1, \dots, y_m$):* Assume by induction on $r \in \{1, \dots, m\}$ that $S_{r-1} := \{\pi, L, \pi_2, \dots, \pi_n, y_1, \dots, y_{r-1}\}$ is algebraically independent over $\mathbb{Q}$ and that the $n + r$ numbers $Z_{r-1} := \{i\pi, L, \pi_1 L, \dots, \pi_{n-1} L, \ln y_1, \dots, \ln y_{r-1}\}$ are $\mathbb{Q}$-linearly independent (base $r = 1$ is Theorem III.1). Suppose for contradiction that $Z_r = Z_{r-1} \cup \{\ln y_r\}$ is $\mathbb{Q}$-linearly dependent. Taking the imaginary part eliminates $i\pi$, and by the inductive hypothesis the coefficient of $\ln y_r$ is nonzero; dividing by it gives a rational relation
$$\ln y_r = \sum_{k=0}^{n-1} c_k \pi_k L + \sum_{i=1}^{r-1} s_i \ln y_i \qquad (c_k, s_i \in \mathbb{Q}). \tag{3.4}$$
1. *Multiplicative form:* Exponentiating (3.4) expresses $y_r$ as a fractional monomial independent of $L$:
   $$y_r = \left(\prod_{k=0}^{n-1} \pi_{k+1}^{c_k}\right) \prod_{i=1}^{r-1} y_i^{s_i} \in \overline{\mathbb{Q}(\pi, \pi_2, \dots, \pi_n, y_1, \dots, y_{r-1})}. \tag{E1}$$
2. *Linear form:* Substituting (3.3) into (3.4) and solving for $y_r$ (dividing by $\beta_r \neq 0$) gives
   $$y_r = \left(1 - \sum_{i=1}^{r-1} s_i\frac{\beta_i}{\beta_r}\right)\pi^2 + \sum_{i=1}^{r-1} s_i\frac{\beta_i}{\beta_r}\,y_i + \frac{1}{\beta_r}\left[\left(1 - c_1 - \sum_{i=1}^{r-1} s_i\right)\pi - c_0 - \sum_{k=2}^{n-1} c_k \pi_k\right] L. \tag{E2}$$
3. *Comparison in the purely transcendental field $\overline{\mathbb{Q}}(S_{r-1})$:* Since $L$ is transcendental over $\overline{\mathbb{Q}}(\pi, \pi_2, \dots, \pi_n, y_1, \dots, y_{r-1})$ while (E1) is algebraic over that subfield, the $L$-coefficient in (E2) MUST vanish identically! Since $1, \pi, \pi_2, \dots, \pi_{n-1}$ are algebraically independent over $\overline{\mathbb{Q}}$, this forces
   $$c_0 = 0, \qquad c_2 = \dots = c_{n-1} = 0, \qquad c_1 + \sum_{i=1}^{r-1} s_i = 1.$$
   Equating (E1) and (E2) now yields an identity over $\overline{\mathbb{Q}}$ among the algebraically independent indeterminates $(\pi, \pi_2, y_1, \dots, y_{r-1})$:
   $$\pi_2^{c_1}\prod_{i=1}^{r-1} y_i^{s_i} = \left(1 - \sum_{i=1}^{r-1} s_i\frac{\beta_i}{\beta_r}\right)\pi^2 + \sum_{i=1}^{r-1} s_i\frac{\beta_i}{\beta_r}\,y_i. \tag{E3}$$
   Let $D \in \mathbb{Z}_{\ge 1}$ be a common denominator of $c_1, s_1, \dots, s_{r-1}$. Raising both sides of (E3) to the $D$-th power gives an identity in the Laurent polynomial ring $\overline{\mathbb{Q}}[\pi^{\pm 1}, \pi_2^{\pm 1}, y_1^{\pm 1}, \dots, y_{r-1}^{\pm 1}]$ whose LHS is a **single monomial**. Because the $D$-th power of a $\overline{\mathbb{Q}}$-linear combination of $\ge 2$ distinct monomials with nonzero coefficients contains $\ge 2$ distinct monomials (its Newton polytope is a nondegenerate polytope scaled by $D$, hence has $\ge 2$ extreme vertices!), **at most one term on the RHS of (E3) can be nonzero**:
   - If the $\pi^2$ term is nonzero: then all $s_i = 0$, so $c_1 = 1$, and (E3) becomes $\pi_2 = \pi^2$, contradicting algebraic independence of $\pi_2$ and $\pi$.
   - Hence the $\pi^2$ term vanishes and **exact one** $s_{i_0} \neq 0$ (all other $s_i = 0$), giving $\pi_2^{c_1} y_{i_0}^{s_{i_0}} = \left(s_{i_0}\frac{\beta_{i_0}}{\beta_r}\right) y_{i_0}$. Matching exponents and coefficients of the algebraically independent variables $(\pi_2, y_{i_0})$ forces $c_1 = 0$, $s_{i_0} = 1$, and $\beta_{i_0}/\beta_r = 1$, contradicting $\beta_{i_0} \neq \beta_r$!

Thus $Z_r$ is $\mathbb{Q}$-linearly independent. Its exponentials are $\{-1, \pi, \pi_2, \dots, \pi_n, y_1, \dots, y_r\}$, and all elements of $Z_r \cup \exp(Z_r)$ lie in $\overline{\mathbb{Q}}(S_r)$, so Schanuel yields $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(S_r) = n + 1 + r$.

*Phase 2 (adjoining $w_1, \dots, w_\ell$):* By identical induction on $u \in \{1, \dots, \ell\}$, suppose
$$\ln w_u = \sum_{k=0}^{n-1} c_k \pi_k L + \sum_{i=1}^m t_i \ln y_i + \sum_{j=1}^{u-1} s_j \ln w_j \qquad (c_k, t_i, s_j \in \mathbb{Q}).$$
Vanishing of the $L$-coefficient after substituting (3.3) forces $c_2 = \dots = c_{n-1} = 0$, $c_0 + 2\sum_{j=1}^{u-1} s_j = 2$, and $c_1 + \sum_{i=1}^m t_i = 0$. Equating multiplicative and linear forms gives
$$\pi^{c_0}\pi_2^{c_1}\prod_{i=1}^m y_i^{t_i}\prod_{j=1}^{u-1} w_j^{s_j} = 2\left(1 - \sum_{j=1}^{u-1} s_j\frac{\alpha_j}{\alpha_u}\right)\pi - \left(\sum_{i=1}^m t_i\frac{\beta_i}{\alpha_u}\right)\pi^2 + \sum_{i=1}^m t_i\frac{\beta_i}{\alpha_u} y_i + \sum_{j=1}^{u-1} s_j\frac{\alpha_j}{\alpha_u} w_j.$$
Again the RHS must reduce to a single monomial:
- *Single $\pi$ term:* forces all $t_i = 0$, all $s_j = 0$, hence $c_0 = 2$ and $c_1 = 0$, giving $\pi^2 = 2\pi$ (impossible).
- *Single $\pi^2$ term:* forces all $t_i = 0$, making the $\pi^2$-coefficient $-\sum t_i \beta_i/\alpha_u = 0$ (impossible).
- *Single $y_{i_0}$ term:* forces $t_{i_0} = 1$, all other $t_i = 0$, all $s_j = 0$, hence $c_1 = -t_{i_0} = -1 \neq 0$, leaving $\pi_2^{-1}$ on the LHS while $\pi_2$ does not appear on the RHS (impossible).
- *Single $w_{j_0}$ term:* forces $s_{j_0} = 1$, all other $s_j = 0$, all $t_i = 0$, $c_0 = c_1 = 0$, and $\alpha_{j_0}/\alpha_u = 1$, contradicting $\alpha_{j_0} \neq \alpha_u$!

Hence $Z_m \cup \{\ln w_1, \dots, \ln w_u\}$ is $\mathbb{Q}$-linearly independent, and Schanuel yields full transcendence degree $n + 1 + m + \ell$. $\blacksquare$

### 3.3 Deformed $\pi$-Tetration $T_q(\pi, n)$ & Inverse Ranks

**Theorem III.4 (Deformed $\pi$-tetration and inverse ranks under Schanuel) `[PROVED (conditional on Schanuel)]`.**
*Assume Schanuel's Conjecture.*
1. *(Deformed $\pi$-tetration)* For EVERY algebraic $q \in (0, 1) \cap \overline{\mathbb{Q}}$ and EVERY integer $n \ge 1$, the $n + 1$ numbers $\pi, \ln\pi, T_q(\pi, 2), \dots, T_q(\pi, n)$ are **algebraically independent over $\mathbb{Q}$** (in particular, $T_q(\pi, n)$ is transcendental for all $n \ge 2$).
2. *(Strip 1 & 2 inverse ranks at $(\pi, \pi)$)* For EVERY algebraic $c \in \overline{\mathbb{Q}}_{>0}$, every rank $r_* \in [1, 3]$ solving $\pi[r_*]\pi = c$ (namely $r_* = 1 + q_*$ with $A_{q_*}(\pi, \pi) = c$ for $c \in (2\pi, \pi^2)$, or $r_* = 2 + q_*$ with $M_{q_*}(\pi, \pi) = c$ for $c \in (\pi^2, \pi^\pi)$) is **transcendental**.

*Proof.*
(1) Put $t_1 := \pi$, $t_k := T_q(\pi, k) = M_q(\pi, t_{k-1})$ ($k \ge 2$), $\alpha := \frac{1-q}{q} \in \overline{\mathbb{Q}}_{>0}$. Then $\ln t_k = t_{k-1}(\alpha\pi + L) - \alpha t_k$ ($k \ge 2$). Induct on $n \ge 1$ (base $n = 1$: $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, L) = 2$ by Theorem III.1). For $n \ge 2$, assume $\{\pi, L, t_2, \dots, t_{n-1}\}$ is algebraically independent and $\{i\pi, L, \ln t_2, \dots, \ln t_{n-1}\}$ is $\mathbb{Q}$-linearly independent. If $\ln t_n$ is $\mathbb{Q}$-dependent on them, taking imaginary part removes $i\pi$ and yields $\ln t_n = r L + \sum_{k=2}^{n-1} s_k \ln t_k$ ($r, s_k \in \mathbb{Q}$). Exponentiating expresses $t_n = \pi^r \prod_{k=2}^{n-1} t_k^{s_k}$ independently of $L$, while substituting $\ln t_k = t_{k-1}(\alpha\pi + L) - \alpha t_k$ yields
$$t_n = \frac{1}{\alpha}\left(t_{n-1} - r - \sum_{k=2}^{n-1} s_k t_{k-1}\right) L + \pi t_{n-1} - \sum_{k=2}^{n-1} s_k(\pi t_{k-1} - t_k).$$
Since $L$ is transcendental over $\overline{\mathbb{Q}}(\pi, t_2, \dots, t_{n-1})$, the $L$-coefficient must vanish:
$$t_{n-1} - r - s_2\pi - s_3 t_2 - \dots - s_{n-1} t_{n-2} = 0.$$
This is **immediately impossible** because $t_{n-1}$ appears with coefficient $1 \neq 0$ and $\{\pi, t_2, \dots, t_{n-1}\}$ is algebraically independent over $\mathbb{Q}$! Hence $\{i\pi, L, \ln t_2, \dots, \ln t_n\}$ is $\mathbb{Q}$-linearly independent, and Schanuel gives $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, L, t_2, \dots, t_n) = n + 1$.

(2) At boundaries $r_* \in \{1, 2, 3\}$, $\pi[r_*]\pi \in \{2\pi, \pi^2, \pi^\pi\}$ is never algebraic (Lindemann for $1, 2$; Theorem III.1 for $3$). If $r_* = 1 + q_* \in (1, 2) \cap \overline{\mathbb{Q}}$ (resp. $r_* = 2 + q_* \in (2, 3) \cap \overline{\mathbb{Q}}$), then $q_* \in (0, 1) \cap \overline{\mathbb{Q}}$ and $A_{q_*}(\pi, \pi) = c \in \overline{\mathbb{Q}}$ (resp. $M_{q_*}(\pi, \pi) = c \in \overline{\mathbb{Q}}$), directly contradicting Theorem III.3! $\blacksquare$

### 3.4 Super-Roots of $\pi$: Complete Inverse-Tower Independence via Greedy Basis

**Theorem III.5 (Arbitrary-order super-roots of $\pi$ under Schanuel) `[PROVED (conditional on Schanuel)]`.**
*Assume Schanuel's Conjecture. For EVERY integer $n \ge 2$, let $x := \operatorname{sroot}_n(\pi) > 1$ be the unique positive solution of $x \uparrow\uparrow n = \pi$, and set $u_k := x \uparrow\uparrow k$ ($1 \le k \le n$, so $u_1 = x$ and $u_n = \pi$). Then the $n + 1$ numbers*
$$\ln x,\; x,\; x^x,\; \dots,\; x \uparrow\uparrow (n - 1),\; \pi$$
*are **algebraically independent over $\mathbb{Q}$**:*
$$\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(\ln\operatorname{sroot}_n(\pi),\; \operatorname{sroot}_n(\pi),\; \dots,\; \operatorname{sroot}_n(\pi) \uparrow\uparrow (n-1),\; \pi\bigr) = n + 1. \tag{3.5}$$
*In particular, for every $n \ge 2$, $\operatorname{sroot}_n(\pi)$ is transcendental and algebraically independent of $\pi$ (at $n = 2$, $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(W(\ln\pi), \operatorname{sroot}_2(\pi), \pi) = 3$).*

*Proof (greedy-basis Schanuel argument).*
Put $u_0 := 1$ and $\ell := \ln x > 0$ (since $x > 1$), so $1 = u_0 < u_1 < u_2 < \dots < u_n = \pi$ and $u_{k+1} = \exp(u_k \ell)$ for $0 \le k \le n - 1$.
1. Construct a subset $J \subseteq \{0, 1, \dots, n-1\}$ greedily from left to right: put $0 \in J$ (since $u_0 = 1 \neq 0$), and for $1 \le k \le n - 1$, include $k \in J \iff u_k \notin \operatorname{span}_{\mathbb{Q}}\{u_0, \dots, u_{k-1}\}$. Then $\{u_j : j \in J\}$ is a $\mathbb{Q}$-basis of $V := \operatorname{span}_{\mathbb{Q}}\{u_0, \dots, u_{n-1}\}$ of size $r := |J| \in \{1, \dots, n\}$.
2. Consider the $r + 1$ complex numbers $Z := \{i\pi\} \cup \{u_j \ell : j \in J\}$. If $a(i\pi) + \sum_{j \in J} b_j (u_j \ell) = 0$ ($a, b_j \in \mathbb{Q}$), taking the imaginary part gives $a = 0$, and dividing the real part by $\ell > 0$ gives $\sum_{j \in J} b_j u_j = 0 \implies$ all $b_j = 0$. Hence $Z$ is $\mathbb{Q}$-linearly independent of size $r + 1$.
3. Put $T := \{u_{j+1} : j \in J\} \subseteq \{u_1, \dots, u_n\}$. Because $u_1 < \dots < u_n$, $|T| = r$. For EVERY $k \in \{0, 1, \dots, n-1\}$, write $u_k = \sum_{j \in J} c_{k,j} u_j$ ($c_{k,j} \in \mathbb{Q}$). Exponentiating $u_k \ell$ gives
   $$u_{k+1} = \exp(u_k \ell) = \prod_{j \in J} \exp(u_j \ell)^{c_{k,j}} = \prod_{j \in J} u_{j+1}^{c_{k,j}} \in \overline{\mathbb{Q}(T)} \qquad (0 \le k \le n - 1).$$
   Thus **all** of $u_1, u_2, \dots, u_n = \pi$ lie in $\overline{\mathbb{Q}(T)}$! Consequently, every element of $Z \cup \exp(Z) = \{i\pi, -1\} \cup \{u_j\ell, u_{j+1} : j \in J\}$ lies in $\overline{\mathbb{Q}(\ell, T)}$.
4. Applying Schanuel's Conjecture to $Z$ gives
   $$r + 1 \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(Z \cup \exp(Z)) \le \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\ell, T) \le 1 + |T| = r + 1,$$
   so **$\{\ell\} \cup T$ is algebraically independent over $\mathbb{Q}$**!
5. Suppose for contradiction that $r < n$, i.e. $\{0, 1, \dots, n-1\} \setminus J \neq \varnothing$, and let $k_0 := \min(\{0, 1, \dots, n-1\} \setminus J)$. Since $0 \in J$, we have $1 \le k_0 \le n - 1$ and $\{0, 1, \dots, k_0 - 1\} \subseteq J$, whence $\{u_1, u_2, \dots, u_{k_0}\} \subseteq T$! On the other hand, by the greedy definition of $J$, $k_0 \notin J$ means $u_{k_0} = \sum_{j=0}^{k_0 - 1} c_j u_j$ for some $c_0, \dots, c_{k_0 - 1} \in \mathbb{Q}$ — a nontrivial degree-$1$ polynomial relation over $\mathbb{Q}$ among $\{u_1, \dots, u_{k_0}\} \subseteq T$, contradicting the algebraic independence of $T$!
6. Therefore $r = n$, $J = \{0, 1, \dots, n-1\}$, $T = \{u_1, \dots, u_n\}$, and Step 4 gives (3.5). $\blacksquare$

---

## Part IV — Unconditional Functional (Ax–Schanuel 1971) & Differential-Algebraic Companion

Replacing the constant $\pi$ by an independent complex variable $x$ turns Schanuel's Conjecture into **Ax's Theorem (1971, Theorem 3)** — which is **UNCONDITIONALLY PROVED**! Work in the differential field $\mathcal{M}$ of germs of meromorphic functions on a connected open domain $\Omega \subset \mathbb{C}$ meeting $(0, \infty)$ (around e.g. $x_0 = 2$), with derivation $' = d/dx$ and constant field $\mathbb{C}$ (`Wn_transcendence.md` §0.1). Put $t_0(x) := 1$, $t_1(x) := x$, $t_{k+1}(x) := x^{t_k(x)} = \exp(t_k(x)\ln x)$ ($k \ge 1$).

**Theorem IV.1 (Unconditional functional power-tower independence — Ax 1971) `[PROVED (unconditional)]`.**
*For every integer $n \ge 1$, the functions $x, \ln x, t_2(x), \dots, t_n(x)$ are algebraically independent over $\mathbb{C}$:*
$$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\bigl(x,\; \ln x,\; x^x,\; x^{x^x},\; \dots,\; x \uparrow\uparrow n\bigr) = n + 1, \qquad \operatorname{trdeg}_{\mathbb{C}(x)}\mathbb{C}\bigl(x,\; \ln x,\; x^x,\; \dots,\; x \uparrow\uparrow n\bigr) = n. \tag{4.1}$$

*Proof (induction on $n \ge 1$).*
Base $n = 1$: the pair $(\ln x, x)$ has $\ln x \notin \mathbb{C}$, so Ax (1971, Thm. 3) gives $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x) = 2$. For $n \ge 2$, assume $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x, t_2, \dots, t_{n-1}) = n$. For the $n$ differential exponential pairs $(z_k, y_k) := (t_{k-1}\ln x,\; t_k)$ ($1 \le k \le n$, satisfying $y_k'/y_k = z_k'$), any $\mathbb{Q}$-linear relation mod $\mathbb{C}$ reads $(c_1 + c_2 x + c_3 t_2 + \dots + c_n t_{n-1})\ln x - C = 0$ ($c_k \in \mathbb{Q}, C \in \mathbb{C}$), which forces $C = 0$ and $c_1 = \dots = c_n = 0$ by the induction hypothesis. Ax (1971, Thm. 3) yields $\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x, t_2, \dots, t_n) \ge n + 1$, hence $= n + 1$ (and $= n$ over $\mathbb{C}(x)$). $\blacksquare$

*(Note on transcendence-degree counting: over $\mathbb{C}$, the $+1$ from Ax's Theorem accounts for the independent variable $x$, mirroring the role of $i\pi$ in Theorem III.1's $n + 1$ count over $\mathbb{Q}$: $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, \ln\pi, \pi_2, \dots, \pi_n) = n + 1 \longleftrightarrow \operatorname{trdeg}_{\mathbb{C}}\mathbb{C}(x, \ln x, t_2, \dots, t_n) = n + 1$.)*

**Theorem IV.2 (Unconditional functional rank-deformation independence — Ax 1971) `[PROVED (unconditional)]`.**
*Let $q_1, \dots, q_m \in \mathbb{C} \setminus \{0, 1\}$ be **ANY** distinct complex ranks (in particular any distinct real ranks in $(0, 1)$, with NO algebraicity assumption!). Put $\alpha_j := \frac{1-q_j}{q_j} \in \mathbb{C}^\times$, and let $M_{q_j}(x, x) = \frac{1}{\alpha_j} W(\alpha_j x^x e^{\alpha_j x^2})$ and $A_{q_j}(x, x) = \frac{1}{\alpha_j} W(\alpha_j x^2 e^{2\alpha_j x})$ be the germs on $\Omega$. Then:*
1. **Strip 2 rank deformation of $x^x$:**
   $$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\bigl(x,\; \ln x,\; x^x,\; M_{q_1}(x, x),\; \dots,\; M_{q_m}(x, x)\bigr) = m + 3, \quad \operatorname{trdeg}_{\mathbb{C}(x)}\mathbb{C}\bigl(x,\; \ln x,\; x^x,\; M_{q_1}(x, x),\; \dots,\; M_{q_m}(x, x)\bigr) = m + 2. \tag{4.2}$$
2. **Strip 1 rank deformation:**
   $$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\bigl(x,\; \ln x,\; A_{q_1}(x, x),\; \dots,\; A_{q_m}(x, x)\bigr) = m + 2, \qquad \operatorname{trdeg}_{\mathbb{C}(x)}\mathbb{C}\bigl(x,\; \ln x,\; A_{q_1}(x, x),\; \dots,\; A_{q_m}(x, x)\bigr) = m + 1. \tag{4.3}$$
3. **Functional deformed tetration:** For any $q \in \mathbb{C} \setminus \{0, 1\}$ and $n \ge 1$,
   $$\operatorname{trdeg}_{\mathbb{C}}\mathbb{C}\bigl(x,\; \ln x,\; T_q(x, 2),\; \dots,\; T_q(x, n)\bigr) = n + 1, \qquad \operatorname{trdeg}_{\mathbb{C}(x)}\mathbb{C}\bigl(x,\; \ln x,\; T_q(x, 2),\; \dots,\; T_q(x, n)\bigr) = n. \tag{4.4}$$

*Proof.*
(1) Put $y_j := M_{q_j}(x, x)$ and $K_r := \mathbb{C}(x, \ln x, x^x, y_1, \dots, y_r)$. In $K_r$, we have the $r + 2$ differential exponential pairs $(\ln x, x)$, $(x\ln x, x^x)$, and $(z_j, y_j)$ ($1 \le j \le r$), where $z_j := \alpha_j(x^2 - y_j) + x\ln x$ satisfies $z_j' = (\ln y_j)' = y_j'/y_j$. We induct on $r \ge 0$ (base $r = 0$ is Theorem IV.1 at $n = 2$: $\operatorname{trdeg}_{\mathbb{C}} K_0 = 3$). For $r \ge 1$, assume $\operatorname{trdeg}_{\mathbb{C}} K_{r-1} = r + 2$ and the first $r + 1$ additive slots are $\mathbb{Q}$-linearly independent mod $\mathbb{C}$. If the $r + 2$ slots are $\mathbb{Q}$-linearly dependent mod $\mathbb{C}$, then there exist $c_0, c_1, s_1, \dots, s_{r-1} \in \mathbb{Q}$ and $C \in \mathbb{C}$ such that
$$\ln y_r = C + c_0 \ln x + c_1 x\ln x + \sum_{j=1}^{r-1} s_j \ln y_j.$$
Exponentiating gives $y_r = c\,x^{c_0}(x^x)^{c_1}\prod_{j=1}^{r-1} y_j^{s_j}$ ($c := e^C \in \mathbb{C}^\times$), independent of $\ln x$; substituting $\ln y_j = \alpha_j(x^2 - y_j) + x\ln x$ and solving for $y_r$ gives
$$y_r = -\frac{C}{\alpha_r} + \left(1 - \sum_{j=1}^{r-1} s_j\frac{\alpha_j}{\alpha_r}\right) x^2 + \frac{1 - c_1 - \sum_{j=1}^{r-1} s_j}{\alpha_r} x\ln x - \frac{c_0}{\alpha_r}\ln x + \sum_{j=1}^{r-1} s_j\frac{\alpha_j}{\alpha_r} y_j.$$
Since $\ln x$ is transcendental over $\mathbb{C}(x, x^x, y_1, \dots, y_{r-1})$, its coefficients must vanish: $c_0 = 0$ and $c_1 + \sum s_j = 1$. Equating the remaining expressions yields
$$c\,(x^x)^{c_1}\prod_{j=1}^{r-1} y_j^{s_j} = -\frac{C}{\alpha_r} + \left(1 - \sum_{j=1}^{r-1} s_j\frac{\alpha_j}{\alpha_r}\right) x^2 + \sum_{j=1}^{r-1} s_j\frac{\alpha_j}{\alpha_r} y_j.$$
By the Newton-polytope single-monomial argument over the algebraically independent indeterminates $(x, x^x, y_1, \dots, y_{r-1})$ (as in Theorem III.3), the RHS can have at most one nonzero term:
- Not $-C/\alpha_r$ (else all $s_j = 0, c_1 = 1 \implies c x^x = -C/\alpha_r \in \mathbb{C}$, impossible);
- Not the $x^2$ term (else all $s_j = 0, c_1 = 1 \implies c x^x = x^2$, impossible);
- Hence a single $y_{j_0}$ term, forcing $C = 0$ (so $c = e^0 = 1$), $c_1 = 0$, $s_{j_0} = 1$, all other $s_j = 0$, and $1 = s_{j_0}\frac{\alpha_{j_0}}{\alpha_r} \implies \alpha_{j_0} = \alpha_r$, contradiction!
Ax (1971, Thm. 3) gives $\operatorname{trdeg}_{\mathbb{C}} K_r = r + 3$, proving (4.2). The proofs of (4.3) and (4.4) mirror Phase 2 of Theorem III.3 and Theorem III.4(1) verbatim over $\mathbb{C}$. $\blacksquare$

**Proposition IV.3 (Non-Liouvillianity of $M_q(x, x)$ & bridge to `Wn_transcendence.md` and `iterated_sophomores_dream.md`) `[PROVED (unconditional)]`.**
*For every $q \in (0, 1)$, let $K := \mathbb{C}(x, \ln x, x^x)$.*
1. *$M_q(x, x)$ lies in **no Liouvillian extension** of $K$ (in particular, $M_q(x, x)$ is non-elementary over $\mathbb{C}(x)$ and cannot be expressed by algebraics, exponentials, logarithms, or indefinite integrals over $\mathbb{C}(x, \ln x, x^x)$).*
2. *Combined with [`iterated_sophomores_dream.md`](file:///D:/Math/operator_theory/theorems/iterated_sophomores_dream.md) Theorem 4.5 ($\int M_q(x, x)\,dx \notin \mathcal{E}(W_{\mathbb{Z}_{\ge 1}})$) and [`Wn_transcendence.md`](file:///D:/Math/operator_theory/theorems/Wn_transcendence.md) Theorems 1.2 & 3.1 ($\operatorname{trdeg}_{\mathbb{C}(x)}\mathbb{C}(x)\langle W_n \rangle = n$ and $W_k \notin \mathcal{E}(W_S)$ for $k \notin S$), the functional $\pi^\pi$-deformation $M_q(x, x)$ occupies an exact tier in the differential-algebraic hierarchy:*
   $$\mathcal{E} \;\subsetneq\; \mathcal{E}(W_1) \ni M_q(x, x) \;\subsetneq\; \mathcal{E}(W_1, W_2) \ni \operatorname{sroot}_3(x) \;\subsetneq\; \dots \;\subsetneq\; \mathcal{E}(W_{\mathbb{Z}_{\ge 1}}) \not\ni \int M_q(x, x)\,dx, \int (x\uparrow\uparrow n)\,dx\ (n \ge 2).$$

*Proof of (1).* Put $y := M_q(x, x) \in \mathcal{M}$, $z := \alpha_q y$, and $w := \alpha_q^{-1} e^{\alpha_q y} = y^{-1} x^x e^{\alpha_q x^2}$. Notice $w'/w = \alpha_q y' = z'$, $K(z) = K(y)$, and $K(w) = K(y)$ (since $x^x e^{\alpha_q x^2} \in K^\times$? Wait: $e^{\alpha_q x^2}$ is NOT in $K = \mathbb{C}(x, \ln x, x^x)$, so replace $K$ by the elementary differential field $K_1 := \mathbb{C}(x, \ln x, x^x, e^{\alpha_q x^2})$, which is itself a Liouvillian extension of $K$!). Over $K_1$, $w = y^{-1} x^x e^{\alpha_q x^2} \in K_1(y)$ and $y = w^{-1} x^x e^{\alpha_q x^2} \in K_1(w)$, so $K_1(z, w) = K_1(z) = K_1(w) = K_1(y)$. If $y$ lay in a Liouvillian extension of $K$, it would lie in a Liouvillian extension of $K_1$; **Rosenlicht's Proposition (1969, p. 21)** then forces $y \in \overline{K_1}$. However, $(z_1, y_1) = (\ln x, x)$, $(z_2, y_2) = (x\ln x, x^x)$, $(z_3, y_3) = (\alpha_q x^2, e^{\alpha_q x^2})$, $(z_4, y_4) = (\ln y, y)$: wait — check directly that $y \notin \overline{K_1}$ via Ax (1971)!
Indeed, $K_1$ has $\operatorname{trdeg}_{\mathbb{C}} K_1 = 4$ (from the three pairs $(\ln x, x), (x\ln x, x^x), (\alpha_q x^2, e^{\alpha_q x^2})$, since $\ln x, x\ln x, \alpha_q x^2$ are $\mathbb{Q}$-linearly independent mod $\mathbb{C}$). If $y \in \overline{K_1}$, then $\operatorname{trdeg}_{\mathbb{C}} K_1(y) = 4$, so applying Ax (1971, Thm. 3) to the four pairs in $K_1(y)$ forces a $\mathbb{Q}$-linear dependence mod $\mathbb{C}$:
$$\ln y = C + c_0 \ln x + c_1 x\ln x + c_2 \alpha_q x^2 \qquad (c_0, c_1, c_2 \in \mathbb{Q},\ C \in \mathbb{C}).$$
On the other hand, $\ln y = \alpha_q x^2 + x\ln x - \alpha_q y$. Equating gives $\alpha_q y = -C - c_0\ln x + (1 - c_1)x\ln x + (1 - c_2)\alpha_q x^2$ (a polynomial in $x, \ln x$) while exponentiating gives $y = e^C x^{c_0}(x^x)^{c_1} e^{c_2 \alpha_q x^2}$. By algebraic independence of $(x, \ln x, x^x, e^{\alpha_q x^2})$, this forces $c_1 = c_2 = 0$, leaving $e^C x^{c_0} = \alpha_q^{-1}(-C - c_0\ln x + x\ln x + \alpha_q x^2)$, impossible since $\ln x$ has nonzero coefficient $x - c_0 \neq 0$! Hence $y \notin \overline{K_1}$, completing the contradiction. $\blacksquare$

---

## Part V — Honest Barrier Diagnosis, 60-Digit Diophantine Diagnostics, and Lean 4 Targets

### 5.1 Exact Barrier Hierarchy for $\pi^\pi \notin \overline{\mathbb{Q}}$

Why does $\pi^\pi \notin \overline{\mathbb{Q}}$ remain one of the landmark `[OPEN]` problems of transcendental number theory? Every proved unconditional tool stops at a **structural arithmetic wall** around $\ln\pi$:

| Tool / Conjecture | Status | Exact Strength on the $\pi$-Ladder & Construction A | Exact Structural Barrier Blocking $\pi^\pi \notin \overline{\mathbb{Q}}$ |
|---|---|---|---|
| **Hermite–Lindemann (1882)** | `[CITED]` (proved) | $\pi, 2\pi, \pi^2 \notin \overline{\mathbb{Q}}$; $A_{0,q}, M_{0,q}(\pi,\pi)$ for $q \in [0,1)\cap\mathbb{Q}$; $A_{-1,q}^{\mathrm{BC}}(\pi,\pi)$; $\{A_{-1,q}^{\mathrm{can}}, A_{-1,1-q}^{\mathrm{can}}\}$; **NEW (Cor. I.4):** at least 1 of $\{\pi^\pi, M_{q_1}(\pi,\pi), M_{q_2}(\pi,\pi)\}$ for rational $q_1 \neq q_2$! | Requires the exponent $\beta$ in $e^\beta$ to be algebraic; in $\pi^\pi = e^{\pi\ln\pi}$, neither $\pi$ nor $\pi\ln\pi$ is algebraic. |
| **Gelfond–Schneider (1934)** | `[CITED]` (proved) | $e^\pi = (-1)^{-i} \notin \overline{\mathbb{Q}}$; **NEW (Lem. II.1):** at least 1 of $\{\ln\pi, \pi^\pi\}$ is transcendental. | Requires an **algebraic base** $\alpha \in \overline{\mathbb{Q}} \setminus \{0,1\}$ in $\alpha^\beta$; in $\pi^\pi$, the base $\pi$ is itself transcendental. |
| **Baker (1966)** | `[CITED]` (proved) | Upgrades Universal Two-Point Bound (Thm. I.2) to ALL algebraic $q_i \in [0,1] \cap \overline{\mathbb{Q}}$; **NEW (Prop. II.2):** $M_q(1, \pi) = \frac{1}{\alpha_q} W(\alpha_q e^{\alpha_q\pi})$ is individually transcendental for all algebraic $q \in (0,1)$. | Linear forms in logarithms apply only to $\ln\alpha_i$ with $\alpha_i \in \overline{\mathbb{Q}}$; $\ln\pi \notin \mathcal{L}$ (transcendental argument inside $\ln$). |
| **Roy Strong Six Exponentials (1992)** | `[CITED]` (proved) | At least 1 of $\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \ln\pi)\}$; **NEW (Thm. II.3):** at least 1 of $\{\pi^\pi, \pi^{\pi^\pi}, \pi^{\ln a}\}$, $\{\pi^\pi, \pi^{\pi^\pi}, a^\pi\}$, $\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \pi)\}$; and at least 1 of $\{a^\pi, b^\pi\}$. | Needs a $3 \times 2$ matrix over $\widetilde{\mathcal{L}}$; under $\pi^\pi, \pi^{\pi^\pi} \in \overline{\mathbb{Q}}$, the $\pi$-block is only $2 \times 2$ ($\{1,\pi\} \times \{1,\ln\pi\}$), and $\pi^2, (\ln\pi)^2 \notin \widetilde{\mathcal{L}}$ (Thm. II.3(6) `[NULL]`). |
| **Nesterenko (1996)** | `[CITED]` (proved) | $\operatorname{trdeg}(\pi, e^\pi, \Gamma(1/4)) = 3$ and $\operatorname{trdeg}(\pi, e^{\pi\sqrt{3}}, \Gamma(1/3)) = 3$; **NEW (Thm. II.5):** full trdeg $3$ for elliptic $(s,u,q)$ half-periods $\Phi_{1,q_1}(\omega_1), \Phi_{1,q_2}(\omega_1)$ at $j = 0, 1728$, Legendre radii $R_\Lambda$, 2-torsion wall $\Pi_A(-1,\tfrac{1}{2};i)$, and Construction-A ranks $q^*(e^{-\pi}), q_*(c)$. | Driven by differential algebra of Eisenstein series $(E_2, E_4, E_6)$ on elliptic curves ($q$-expansions in $e^{2\pi i \tau}$); $\ln\pi$ is a non-elliptic / mixed-Tate log outside the modular ring! |
| **Strong Four Exponentials** | `[OPEN]` | **NEW (Thm. II.4):** at least 1 of $\{\pi^\pi, \pi^{\pi^\pi}\}$ is transcendental; at least 1 of $\{\pi^\pi, M_q(a,\ln\pi)\}$ is transcendental; every $a^\pi$ and $M_q(a,\pi)$ is individually transcendental. | Closes the $2 \times 2$ block $\{1,\pi\} \times \{1,\ln\pi\}$, giving a 2-term disjunction $\{\pi^\pi, \pi^{\pi^\pi}\}$, but still cannot rule out $\pi^\pi \in \overline{\mathbb{Q}}$ alone while $\pi^{\pi^\pi} \notin \overline{\mathbb{Q}}$. |
| **Schanuel's Conjecture** | `[OPEN]` | **Thms. III.1–III.5:** $\pi^\pi \notin \overline{\mathbb{Q}}$, full algebraic independence of $\{\pi, \ln\pi, \pi_2, \dots, \pi_n, A_{q_j}(\pi,\pi), M_{p_i}(\pi,\pi)\}$, $T_q(\pi,n)$, all Strip 1 & 2 inverse ranks, and all super-root towers $\operatorname{sroot}_n(\pi)$ ($n \ge 2$). | Completely resolves the entire $\pi$-ladder, Construction A at $\pi$, and all super-roots of $\pi$ (while Ax 1971 unconditionally proves the exact functional mirror in Part IV!). |

### 5.2 High-Precision Numerical Values & 95-Digit PSLQ Diophantine Diagnostics (`[NUMERICAL]`)

All values below were computed at 70–95 dps in [`scratch/verify_pi_tower_transcendence.py`](file:///D:/Math/operator_theory/scratch/verify_pi_tower_transcendence.py) (runtime $1.27\,\mathrm{s}$):

| Constant | 60-Digit Value | Transcendence Status |
|---|---|---|
| $\pi^\pi$ | `36.4621596072079117709908260226921236663655084022288187387093` | `[OPEN]` (Schanuel: proved) |
| $\log_{10}(\pi^{\pi^\pi})$ | `18.1271580068766030004577368398589626304120572710409625400334` | ($\pi^{\pi^\pi} \approx 1.340164183 \times 10^{18}$, `[OPEN]`) |
| $A_{1/2}(\pi, \pi)$ | `6.6743702270505370037308459860526041838040102827296547760784` | `[OPEN]` (Thm. I.2: $\le 2$ alg. $q$; Schanuel: proved) |
| $M_{1/2}(\pi, \pi)$ | `11.0623334462995433242344859341899451535606778092610487068812` | `[OPEN]` (Cor. I.4: 1 of $\{\pi^\pi, M_{1/2}, M_{1/3}\}$) |
| $M_{1/3}(\pi, \pi)$ | `10.4924155663798455415993783737311468264471550537244273890162` | `[OPEN]` (Cor. I.4; Schanuel: proved) |
| $M_{1/4}(\pi, \pi)$ | `10.2912642657228221496038537779218273206530016256347080058524` | `[OPEN]` (Cor. I.4; Schanuel: proved) |
| $T_{1/2}(\pi, 3)$ | `43.6407381151153650321490129035637463445502795128153181109571` | `[OPEN]` (Thm. III.4: Schanuel proved) |
| $M_{1/2}(1, \pi) = W(e^\pi)$ | `2.30605456837411387999592213801190217005167553938206607633105` | **`[PROVED (unconditional)]`** (Prop. II.2, Baker) |
| $\operatorname{sroot}_2(\pi) = \frac{\ln\pi}{W(\ln\pi)}$ | `1.85410596792102643274837071841029324542923267502726193084698` | `[OPEN]` (Thm. III.5: Schanuel proved) |
| $\operatorname{sroot}_3(\pi)$ | `1.65017975076884835974468311992047637261868912534214824320808` | `[OPEN]` (Thm. III.5: Schanuel proved) |
| $q^*(e^{-\pi}) = \frac{1}{1+\pi e^\pi}$ | `0.0135687732641865405138899316852109741722014979772492869400134` | **`[PROVED (unconditional)]`** (Thm. II.5, Nesterenko) |
| $q_*(\frac{1}{24})$ [$M_q(e^\pi, \frac{1}{24}) = 1$] | `0.214778515521776973264623839492367728203976338686432015111086` | **`[PROVED (unconditional)]`** (Thm. II.5, Nesterenko) |
| $\Phi_{1,1/2;\,i}(\omega_1)$ ($g_2=4$) | `0.3559793298891319007562292744026988838638855720539929011` (55 dps) | **`[PROVED (unconditional)]`** (Thm. II.5, Nesterenko) |
| $\Pi_A(-1, \frac{1}{2}; i)$ ($g_2=4$) | `3.820197789027712017904762082171443291909967614647274721` (55 dps) | **`[PROVED (unconditional)]`** (Thm. II.5, Nesterenko) |
| $\Phi_{1,1/2;\,e^{\pi i/3}}(\omega_1)$ ($g_3=4$) | `0.2337455618608019964032499821671377339429127160452053163` (55 dps) | **`[PROVED (unconditional)]`** (Thm. II.5, Nesterenko) |

**95-Digit PSLQ Diophantine Diagnostics (`[NUMERICAL]`):**
At working precision $95$ decimal digits with tolerance $10^{-75}$ and maximum integer coefficient $|c_i| \le 10^7$ (providing $> 25$ orders of magnitude of safety margin above the $d = 7$ Dirichlet pigeonhole threshold $\approx 10^{-49}$):
- **Minimal polynomial tests (degree $\le 6$):** **NONE FOUND** for $\pi^\pi$, $M_{1/2}(\pi, \pi)$, $A_{1/2}(\pi, \pi)$, $\operatorname{sroot}_2(\pi)$, and $M_{1/2}(1, \pi) = W(e^\pi)$.
- **$\mathbb{Z}$-linear relation test** among $\{1, \pi, \ln\pi, \pi^\pi, M_{1/2}(\pi,\pi), A_{1/2}(\pi,\pi), \operatorname{sroot}_2(\pi)\}$: **NONE FOUND**.
- **Multiplicative relation test** among $\{\pi, \pi^\pi, M_{1/2}(\pi,\pi), A_{1/2}(\pi,\pi), \operatorname{sroot}_2(\pi), e\}$: **NONE FOUND**.

### 5.3 Concrete Lean 4 Formalization Targets

Four theorems from this file are **immediately formalizable in Lean 4** using the exact `Prop`-hypothesis discipline of [`PiTower.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/PiTower.lean), [`GSRoute.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/GSRoute.lean), and [`Transcendence.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Transcendence.lean) (zero new axioms!):

1. **Target 1 (High-priority, ~50 lines in `Transcendence.lean` / new `UniversalTwoPoint.lean`):**
   - `pi_rpow_pi_two_rat_ranks (hHL : HermiteLindemann) {q₁ q₂ : ℚ} (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1) (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1) (hne : q₁ ≠ q₂) : ¬ (IsAlgebraic ℚ (Real.pi ^ Real.pi) ∧ IsAlgebraic ℚ (M q₁ Real.pi Real.pi) ∧ IsAlgebraic ℚ (M q₂ Real.pi Real.pi))`.
   - Uses ONLY `HermiteLindemann` + strict monotonicity of $q \mapsto M_q(a, b)$ (via the simplified $\alpha_1 = 0$ determinant $\Delta_g(0, \alpha_2, \alpha_3) = \alpha_2\alpha_3(y_3 - y_2) \neq 0$, (1.5)!).
2. **Target 2 (~120 lines, `UniversalTwoPoint.lean`):**
   - Full `Lemma I.1` (`HasDerivAt` for $y(\alpha)$ and $g(\alpha) = \alpha y(\alpha)$ giving $g''(\alpha) = \frac{y(P-y)(\alpha(P+y)+2)}{(\alpha y+1)^3}$, strict concavity/convexity via Mathlib's `strictConcaveOn_of_deriv2_neg` / `strictConvexOn_of_deriv2_pos`) and full `Theorem I.2(2)–(4)` (both the rational-rank Hermite–Lindemann theorem and the algebraic-rank Baker-inhomogeneous theorem for ALL $(a, b) \notin \mathcal{L}_1, \mathcal{L}_2$).
3. **Target 3 (~80 lines, extending `PiTower.lean`):**
   - `piTower_algIndep (hS : SchanuelConjecture) (n : ℕ) : AlgebraicIndepOn ℚ id (insert (Real.pi : ℂ) (insert ((Real.log Real.pi : ℝ) : ℂ) ((fun k : Fin (n - 1) => ((piTower (k.val + 2) : ℝ) : ℂ)) '' Set.univ)))` — directly formalizing Theorem III.1's 3-line induction using `SchanuelRoute.schanuel_bound` and Mathlib's `AlgebraicIndependent.matroid`!
4. **Target 4 (~70 lines, extending `GSRoute.lean`):**
   - `pi_tower_three_pow` ($\{\pi^\pi, \pi^{\pi^\pi}, \pi^{\ln a}\}$), `pi_tower_three_apow_pi` ($\{\pi^\pi, \pi^{\pi^\pi}, a^\pi\}$), `pi_tower_three_M_pi` ($\{\pi^\pi, \pi^{\pi^\pi}, M_q(a, \pi)\}$), plus `StrongFour` (`Prop`) $\implies$ `pi_tower_two : Transcendental ℚ (Real.pi ^ Real.pi) ∨ Transcendental ℚ (Real.pi ^ (Real.pi ^ Real.pi))` (Theorem II.4(1)) and `log_pi_or_pi_rpow_pi` (Lemma II.1 from a `GelfondSchneider` `Prop` hypothesis)!
