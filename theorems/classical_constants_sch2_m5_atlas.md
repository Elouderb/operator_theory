# Unified $\mathrm{Sch}_2$–$\mathrm{Sch}_4$ & 5D Master Space $\mathcal{M}_5$ Atlas Across the Classical Transcendence Zoo $\{e+\pi,\; e\pi,\; \ln\pi,\; e^e,\; e^{\pi^2},\; \pi^\pi,\; \pi^e\}$

> *Direct foundations:* [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md) ($\mathrm{Sch}_3$ predimension lattice, Zilber-axiom separation EC + SEC + CCP vs. SP, sub-axiom hierarchy, Diaz/Brownawell–Waldschmidt higher-tower laws, and $\mathcal{M}_5$ birational transport for $\pi^\pi$), [`disjunction_independence_models_5d.md`](file:///D:/Math/operator_theory/theorems/disjunction_independence_models_5d.md) (formal classical theory $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$, UFD Strong-Six Master Criterion, and Total Surjective Free Extension Theorem), [`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md) (Lemma 0.1 Universal Zero-Multiplicity-Loss Polynomial-to-Root Bridge, Hermite–Padé & Waldschmidt effective measures), and [`transcendental_operations_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/transcendental_operations_forcing_5d.md) (Strip-1/Strip-2 collapsed-line geometry, $(a,b)$-free HL fold-partner law, and exact $(e, e)$ lower fold $y_{\mathrm{fold}}^-(e, e) = e$).  
> *Verification script:* [`scratch/verify_classical_constants_sch2_m5_atlas.py`](file:///D:/Math/operator_theory/scratch/verify_classical_constants_sch2_m5_atlas.py) (**68/68 exact symbolic `SymPy` + 160-dps `mpmath` checks PASS in $17.14\,\mathrm{s}$** under a strict 4-CPU-thread cap, exit code `0`).

**Date:** 2026-12-15  
**Scope:** Constructs the unified geometric, Diophantine, and model-theoretic atlas across the seven canonical open classical constants
$$\mathcal{Z}_7 := \bigl\{\; e + \pi,\quad e\pi,\quad \ln\pi,\quad e^e,\quad e^{\pi^2},\quad \pi^\pi,\quad \pi^e \;\bigr\}$$
(anchored alongside unconditionally transcendental $e^\pi$) inside both $\mathbb{G}_a^n \times \mathbb{G}_m^n$ and Ethan Louderback's 5D Master Space $\mathcal{M}_5 = (s, u, r, a, b)$. Across four fronts we establish:
1. **5D Master Space $\mathcal{M}_5$ Geometry & Zero-Black-Box Effective Measures:** Self-contained $3 \times 3$ Hermite Padé determinant proof $\det(F_{n,k}(x, j)) = (-1)^n 2^{2n+1} x^{6n+3}$ giving an asymptotically optimal Popken–Mahler degree-2 measure for $e$ and a polynomial-in-$Q^{-1}$ simultaneous Vieta measure for $\{e+\pi, e\pi\}$ ($Q^{-3 - 45/\ln\ln(e^2 Q)}$ common denom / $Q^{-6 - 43/\ln\ln(e^2 Q)}$ indep. denoms); universal Strip-2 lower-fold theorem $y_{\mathrm{fold}}^{(2),-}(e, b) = e$ ($\forall b > 1$); unconditional transcendence and zero-black-box Hermite–Padé measure for $\kappa_e := y_{\mathrm{fold}}^+(e, e)/e$; exact rational collapse $r_{\mathrm{eff}}(e^e; e, e) = 2 + \frac{e-2}{e^e - 3e + 2}$; Strip-1 cross-duality of $\pi^e$ and $e^\pi$; lower-fold partner triples for $\ln\pi$ on both $(\pi, \pi)$ and $(e, \pi)$; and explicit Hermite–Padé & Waldschmidt effective measures across the entire zoo.
2. **Unconditional Higher-Tower Disjunctions & Infinite $\operatorname{trdeg}$ Growth:** Six Roy Strong Six / Five Exponentials 3-term disjunctions (including $\{e^e, e^{e^2}, e^{e^3}\}$ — proved sharp in $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$ — pure-real $\{e^{\pi^2}, e^{\pi^4}, e^{\pi^6}\}$, and mixed $\{e\pi, e^e, e^{e^2}\}$, $\{e^e, e\pi, e^{i\pi^2}\}$, $\{\pi^e, \pi^{\pi e}, e^{i\pi^2}\}$), plus optimal Brownawell–Waldschmidt (zero technical hypothesis) $\operatorname{trdeg} \ge 2$ and Diaz + Mahler–Popken / Mahler–Feldman linear $\operatorname{trdeg} \ge t$ growth laws ($N = 4t - 5$ for the $e$-tower, $4t - 4$ for pure $e^\pi$-tower without $e$, and $4t - 3$ / $4t - 5$ for the $\pi^e$-tower).
3. **Exact $\mathbb{G}_a^n \times \mathbb{G}_m^n$ Atypical Variety Geometry & Minimal Schanuel Level $n_{\min} \in \{2, 3, 4\}$ (`$\pi^e$ Sits Strictly at $\mathrm{Sch}_4$`!):** Exhaustive classification of all seven atypical subvarieties $V_{c, \alpha} \subset \mathbb{G}_a^{n_{\min}} \times \mathbb{G}_m^{n_{\min}}$ (every one smooth, strictly atypical of expected dim $-1$, **minimally non-rotund** failing exclusively at $k = n_{\min}$, and Ax–Schanuel isolated), proving **unconditionally** that $\mathcal{Z}_7$ partitions into three strictly separated Schanuel tiers: **$\mathrm{Sch}_2$** ($\{e+\pi, e\pi, \ln\pi, e^e, e^{\pi^2}\}$), **$\mathrm{Sch}_3$** ($\{\pi^\pi\}$), and **$\mathrm{Sch}_4$** ($\{\pi^e\}$) — certified by an explicit model $\mathcal{S}_{\pi^e, \omega}^{\mathrm{SEC}} \models \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC + SEC + CCP} + \mathbf{\mathrm{Sch}_3} + (\pi^e = 23)$!
4. **Complete $\mathrm{Sch}_2$–$\mathrm{Sch}_4$ Flipping-Model Atlas, Exact $7 \times 7$ Pairwise Independence Matrix, & 150-dps PSLQ Null Census:** 25 symbolically certified partial exponential models (8 single-constant + 1 sharpness + all 16 flippable pairs), partitioning all $\binom{7}{2} = 21$ pairs into 4 exact tiers (**5 unconditionally forbidden**, **3 S4E/AIL-killed pairs anchored on $e\pi$**, **6 S4E/AIL-killed pairs anchored on $e^{\pi^2}$**, and **7 fully simultaneous-flip pairs surviving $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC + SEC + CCP}$**), plus a 12/12 150-dps PSLQ null census.

---

## 0. Epistemic Provenance, External Theorems Cited, and Executive Verdict Table

### 0.1 Strict Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this document relying strictly on elementary algebra, calculus, algebraic geometry, model theory, and proved literature theorems in §0.2. |
| **`[PROVED (conditional)]`** | Complete proof assuming an explicitly named open conjecture or axiom ($\mathrm{S4E}$, $\mathrm{AIL}$, $\mathrm{Sch}_2$, $\mathrm{Sch}_3$, $\mathrm{Sch}_4$, or $\mathrm{Sch}_5$). |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact symbolic `SymPy` computation over $\mathbb{Q}(i, \sqrt{2}, \sqrt{3})$ or finite-range certified bounds in [`verify_classical_constants_sch2_m5_atlas.py`](file:///D:/Math/operator_theory/scratch/verify_classical_constants_sch2_m5_atlas.py). |
| **`[CITED]`** | Named proved theorem or published framework from the transcendence or model-theory literature (§0.2). |
| **`[NUMERICAL]`** | High-precision 160-dps `mpmath` evaluation (reporting 60 certified digits) or 150-dps PSLQ null search; never substitutes for a proof. |
| **`[NULL]`** | Proved impossibility, non-existence wall, or logical insufficiency barrier (e.g., $\mathrm{Sch}_3 + \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP} \not\vdash \pi^e \notin \overline{\mathbb{Q}}$). |
| **`[OPEN]`** | Open mathematical problem sharply delineated here (notably unconditional transcendence of every element of $\mathcal{Z}_7$, $\mathrm{S4E}$, $\mathrm{AIL}$, and $\mathrm{Sch}_n$ for $n \ge 2$). |

### 0.2 External Theorems & Frameworks Cited

| Label | Statement / Role | Provenance |
|---|---|---|
| **Hermite (1873) & Lindemann–Weierstrass (1882 / 1885)** | $e, \pi \notin \overline{\mathbb{Q}}$; for $\mathbb{Q}$-independent $\alpha_1, \dots, \alpha_n \in \overline{\mathbb{Q}}$, $e^{\alpha_1}, \dots, e^{\alpha_n}$ are algebraically independent over $\overline{\mathbb{Q}}$. | `[CITED]` |
| **Popken (1929) / Mahler (1932) / Baker (1965)** | Transcendence measure of $e$: for every nonzero $P \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H \ge 2$, $|P(e)| > H^{-D - c(D)/\ln\ln H}$ (stronger than $\exp(-H^\varepsilon)$). (J. Popken, *Math. Z.* **29** (1929), 525–541; K. Mahler, *J. Reine Angew. Math.* **166** (1932), 118–136; A. Baker, *Canad. J. Math.* **17** (1965), 616–626.) | `[CITED]` |
| **Gelfond–Schneider (1934)** | For $\alpha \in \overline{\mathbb{Q}}\setminus\{0,1\}$ and $\beta \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$, $\alpha^\beta \notin \overline{\mathbb{Q}}$ (in particular $e^\pi = (-1)^{-i} \notin \overline{\mathbb{Q}}$). | `[CITED]` |
| **Mahler (1953) / Feldman (1960) / Zeilberger–Zudilin (2020)** | Polynomial transcendence measure of $\pi$: $|P(\pi)| > H^{-c(D)}$ for $\deg P \le D, H(P) \le H$; irrationality measure $\mu(\pi) \le 7.103206$. | `[CITED]` |
| **Baker (1966 / 1975 Thm. 2.1)** | If $\ln\alpha_1, \dots, \ln\alpha_n \in \mathcal{L}$ are $\mathbb{Q}$-independent, then $1, \ln\alpha_1, \dots, \ln\alpha_n$ are $\overline{\mathbb{Q}}$-linearly independent. | `[CITED]` |
| **Six Exponentials (Lang / Ramachandra 1966) & Roy Strong Six / Five Exponentials (Roy 1992, Cor. 2; Waldschmidt 2000, Cor. 11.15)** | Any $2 \times 3$ matrix over $\widetilde{\mathcal{L}} = \overline{\mathbb{Q}} + \overline{\mathbb{Q}}\cdot\mathcal{L}$ with $\overline{\mathbb{Q}}$-independent rows & columns has rank $2$. | `[CITED]` |
| **Ax (1971, Thm. 3)** | Functional/differential Schanuel theorem in characteristic-$0$ differential fields. | `[CITED]` |
| **Brownawell (1974) / Waldschmidt (1973, 1974 Thms. 7.1.1–7.3.1)** | Zero-technical-hypothesis $\operatorname{trdeg} \ge 2$: $\operatorname{trdeg}_{\mathbb{Q}} K_{\mathrm{II}} \ge 2$ if $\theta_{\mathrm{II}} = \frac{mn+m}{m+n} > 2$; $\operatorname{trdeg}_{\mathbb{Q}} K_{\mathrm{III}} \ge 2$ if $\theta_{\mathrm{III}} = 1 + \frac{mn}{m+n} > 2$. | `[CITED]` |
| **Philippon (1986) / Diaz (1989, Thms. 1–2)** | Large transcendence degree under the linear-independence technical hypothesis: $\operatorname{trdeg}_{\mathbb{Q}} K_\nu(X, Y) \ge \lceil \theta_\nu(m, n)\rceil - 1$. | `[CITED]` |
| **Philippon–Waldschmidt (1988) / Waldschmidt (1993 Thm. 1.1; 2000 Ch. 9)** | Explicit algebraic-coefficient & inhomogeneous linear-forms-in-logarithms lower bounds ($n=1$ inhomogeneous: $d^3 h(h+\ln d)\ln(edh)$; $m=2$ algebraic-coefficient: $d^4 (\log A_1)(\log A_2)(h(\beta_1/\beta_2)+\ln(ed\log A))^2$). | `[CITED]` |
| **Nesterenko (1996)** | $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(\frac14)) = 3$ and $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^{\pi\sqrt{3}}, \Gamma(\frac13)) = 3$. | `[CITED]` |
| **Zilber (2005), Kirby (2009 / 2010), & Bays–Kirby (2018)** | Pseudo-exponential fields $\mathbb{B}$ (ELA + Ker, SP, EC/SEC, CCP), freeness & rotundity on $\mathbb{G}_a^n \times \mathbb{G}_m^n$, and strong-amalgamation quasiminimal fields over finitely generated bases. | `[CITED]` |

### 0.3 Executive Verdict Table (All Four Fronts)

| Part & Theorem | Headline Result | Verification (`68/68 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. I.1** | **Zero-Black-Box Hermite $3\times 3$ Padé & Vieta Measure for $\{e+\pi, e\pi\}$:** Elementary proof of $\det(F_{n,k}(x,j)) = (-1)^n 2^{2n+1} x^{6n+3}$ and exact cancellation $3\ln 3 - 2 - 2(\ln(\frac{3\sqrt3}{2}) - 1) = 2\ln 2$, yielding $|P(e)| > H^{-2 - 34/\ln\ln(e^2 H)}$ ($\forall H \ge 2$; asymp. $2\ln 2$) and simultaneous polynomial-in-$Q^{-1}$ Vieta measure $\max(|e+\pi-p_1/Q|, |e\pi-p_2/Q|) > Q^{-3 - 45/\ln\ln(e^2 Q)}$ (indep. denoms: $Q^{-6 - 43/\ln\ln(e^2 Q)}$), plus algebraic/polynomial Mahler–Popken & dual $\pi$-route bounds. | Checks `1A.1–1A.3` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` |
| **I · Thms. I.2–I.3** | **5D $\mathcal{M}_5$ Universal Fold Landmarks & Effective Measures Across $\mathcal{Z}_7$:** Proves universal Strip-2 lower fold $y_{\mathrm{fold}}^{(2),-}(e, b) = e$ ($\forall b > 1$), unconditional transcendence + zero-black-box $\exp(-218 q\ln q)$ measure of $\kappa_e = y_{\mathrm{fold}}^+(e, e)/e$, exact rational collapse $r_{\mathrm{eff}}(e^e; e, e) = 2 + \frac{e-2}{e^e - 3e + 2}$, Strip-1 cross-duality $R_{e,\pi}(e^\pi) < R_{e,\pi}(\pi^e) < r_{\max}(e, \pi)$, lower-fold triples for $\ln\pi$ on $(\pi,\pi)$ & $(e,\pi)$, and explicit Hermite–Padé + Waldschmidt measures for all 5D triples and all 5 unconditional zoo pairs (including $\kappa = 1$ $\exp(-90 Q\ln Q)$ for $\{e\pi, \ln\pi\}$!). | Checks `1B.1–1B.12` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NUMERICAL]` |
| **II · Thm. II.1** | **Higher-Tower 3-Term Disjunctions & Optimal Linear $\operatorname{trdeg} \ge t$ Growth:** Proves 6 sharp 3-term Roy Strong Six disjunctions ($\{e^e, e^{e^2}, e^{e^3}\}$ — sharp in $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$! — pure-real $\{e^{\pi^2}, e^{\pi^4}, e^{\pi^6}\}$, $\{e^{i\pi^2}, e^{\pi^2}, e^{\pi^3}\}$, $\{e^e, e\pi, e^{i\pi^2}\}$, $\{e\pi, e^e, e^{e^2}\}$, $\{\pi^e, \pi^{\pi e}, e^{i\pi^2}\}$), zero-tech-hyp $\operatorname{trdeg} \ge 2$ on $\{e, e^e, e^{e^2}, e^{e^3}\}$ and $\{\pi, e^{\pi^2}, e^{\pi^4}, e^{\pi^6}, e^{\pi^8}\}$, and exact optimal Diaz growth $\operatorname{trdeg}(e, e^e, \dots, e^{e^{4t-5}}) \ge t$, $\operatorname{trdeg}(\pi, e^\pi, \dots, e^{\pi^{4t-4}}) \ge t$ (no $e$!), and $\operatorname{trdeg}(e, \pi, \pi^e, \dots, \pi^{e^{4t-3}}) \ge t$ (no $\ln\pi$!). | Checks `2A` (6 matrices), `2B.1` ($t=2..24$) | `[PROVED (unconditional)]` + `[CITED]` |
| **III · Thm. III.1** | **Complete $\mathbb{G}_a^n \times \mathbb{G}_m^n$ Atypical Variety Atlas & Exact $n_{\min} \in \{2, 3, 4\}$ (`$\pi^e$ Sits Strictly at $\mathrm{Sch}_4$`!):** Classifies all 7 atypical varieties $V_{c, \alpha}$ ($\dim = n_{\min}-1$, expected dim $-1$, **minimally non-rotund** failing exclusively at $k = n_{\min}$, Ax–Schanuel isolated). Proves analytically & model-theoretically that **$n_{\min}(\pi^e) = 4$** strictly: $\mathcal{S}_{\pi^e,\omega}^{\mathrm{SEC}} \models \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP} + \mathbf{\mathrm{Sch}_3} + (\pi^e = 23)$! Proves $V_{e^{\pi^2}, \alpha}$ is the unique $\mathrm{Sch}_2$ additively-free, multiplicatively-confined variety explaining why S4E & AIL kill $e^{\pi^2}$ alone. | Checks `3A` (5 varieties), `3B.1–3B.3` (332 matrix ranks), `4A.1` (92 subsets) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **IV · Thms. IV.1–IV.2** | **25-Model $\mathrm{Sch}_2$–$\mathrm{Sch}_4$ Atlas, Complete $7 \times 7$ Pairwise Independence Matrix & 150-dps PSLQ Census:** Certifies 8 single-constant models, 1 sharpness model ($\{e^e, e^{e^2}\}$), and all 16 flippable pair models; partitions all 21 pairs into **5 Tier U (unconditional)** + **3 Tier S4E-Pair ($e\pi$-anchored)** + **6 Tier S4E-Single ($e^{\pi^2}$-anchored)** + **7 Tier Free-Pair (surviving $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP}$)**; 12/12 150-dps PSLQ NULL. | Checks `4A` (25 models), `4B` (12 PSLQ searches) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` + `[NULL]` |

---

## Part I — 5D Master Space $\mathcal{M}_5$ Geometry & Unconditional Effective Transcendence Measures

### 1.1 Theorem I.1 — Zero-Black-Box Hermite $3 \times 3$ Padé Construction for $e$ & Sharp Effective Vieta Measure for $\{e + \pi,\; e\pi\}$

To obtain an **asymptotically optimal, polynomial-in-$Q^{-1}$, zero-black-box** simultaneous rational irrationality measure for $\{e + \pi, e\pi\}$ (far stronger than any exponential $\exp(-C Q^\kappa \ln Q)$ bound!), we route Vieta's quadratic $Q_{\beta_1, \beta_2}(X) = X^2 - \beta_1 X + \beta_2$ through $e$ via a self-contained $3 \times 3$ Hermite simultaneous Padé construction for $(1, e, e^2)$.

**Theorem I.1 (Self-contained Hermite $3\times 3$ Padé determinant, zero-black-box Popken–Mahler degree-2 measure for $e$, and sharp effective Vieta measures for $\{e+\pi, e\pi\}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `1A.1–1A.3`).**

1. **(Exact Hermite $3 \times 3$ Polynomial Determinant — Zero Black Boxes):**
   *For every integer $n \ge 0$, define $f_{n, 0}(t, x) := \frac{1}{n!} t^n (t - x)^n (t - 2x)^n$, $f_{n, 1}(t, x) := t\, f_{n, 0}(t, x)$, $f_{n, 2}(t, x) := t(t - x)\, f_{n, 0}(t, x)$, and for $k, j \in \{0, 1, 2\}$ set $F_{n, k}(x, j) := \int_0^\infty f_{n, k}(t + j x, x)\, e^{-t}\, dt \in \mathbb{Z}[x]$. Then for **ALL** $n \ge 0$:*
   $$\boxed{\;\det\bigl(F_{n, k}(x, j)\bigr)_{0 \le k, j \le 2} \;=\; (-1)^n\, 2^{2n + 1}\, x^{6n + 3}.\;} \tag{1.1}$$
   *In particular, at $x = 1$, the integer matrix $M_{n, k}(j) := F_{n, k}(1, j) \in \mathbb{Z}$ satisfies $\det(M_{n, k}(j)) = (-1)^n 2^{2n+1} \neq 0$ and the exact remainder identity $e^j M_{n, k}(0) - M_{n, k}(j) = R_{n, k}(j) := e^j \int_0^j f_{n, k}(u, 1) e^{-u}\, du$ (verified symbolically for $n = 0, \dots, 6$ and to $5.71 \times 10^{-110}$ at 120 dps, Checks `1A.1–1A.2`).*

2. **(Zero-Black-Box Quadratic Transcendence Measure for $e$):**
   *For EVERY nonzero quadratic polynomial $P(X) = a_0 + a_1 X + a_2 X^2 \in \mathbb{Z}[X]$ of height $H = \max(|a_0|, |a_1|, |a_2|) \ge 2$,*
   $$\boxed{\;|P(e)| \;>\; H^{-\,2 \;-\; \frac{34}{\ln\ln(e^2 H)}}\;} \tag{1.2}$$
   *(for $H \ge 100$, the constant $34$ sharpens to $\mathbf{11}$; as $H \to \infty$, the exact asymptotic excess constant is $\mathbf{2\ln 2 = 1.386294\ldots}$ from the exact cancellation $3\ln 3 - 2 - 2(\ln(\frac{3\sqrt{3}}{2}) - 1) = 2\ln 2$, Check `1A.3`).*

3. **(Zero-Black-Box Polynomial-in-$Q^{-1}$ Simultaneous Vieta Measure for $\{e + \pi,\; e\pi\}$):**
   *For EVERY integer $Q \ge 2$ and ALL rationals $p_1/q_1, p_2/q_2 \in \mathbb{Q}$:*
   - *(Common denominator $q_1 = q_2 = Q$):*
     $$\boxed{\;\max\!\left(\left|e + \pi - \frac{p_1}{Q}\right|,\; \left|e\pi - \frac{p_2}{Q}\right|\right) \;>\; Q^{-\,3 \;-\; \frac{45}{\ln\ln(e^2 Q)}}.\;} \tag{1.3}$$
   - *(Independent denominators $1 \le q_1, q_2 \le Q$):*
     $$\boxed{\;\max\!\left(\left|e + \pi - \frac{p_1}{q_1}\right|,\; \left|e\pi - \frac{p_2}{q_2}\right|\right) \;>\; Q^{-\,6 \;-\; \frac{43}{\ln\ln(e^2 Q)}}.\;} \tag{1.4}$$

4. **(Algebraic & Arbitrary-Polynomial Vieta Measures — $e$-Route vs. Dual $\pi$-Route `[CITED]`):**
   *Let $(\beta_1, \beta_2) \in \overline{\mathbb{Q}}^2$ generate $K = \mathbb{Q}(\beta_1, \beta_2)$ of degree $d = [K : \mathbb{Q}]$ and height $h = \max(1, h(\beta_1), h(\beta_2))$, and let $P_1, P_2 \in \mathbb{Z}[X] \setminus \{0\}$ have degree $\le D$ and height $\le H$ ($\widetilde{h} = \ln H + \frac{1}{2}\ln(D+1)$). Via Vieta's quadratic $Q_{\beta_1, \beta_2}(X) = (X - \gamma_1)(X - \gamma_2)$ ($[\mathbb{Q}(\gamma_j):\mathbb{Q}] \le 2d$, $h(\gamma_j) \le h + \ln 2$):*
   - *($e$-route via **Popken 1929 / Mahler 1932 / Baker 1965** `[CITED]` + Lemma 0.1 of [`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md)):*
     $$\max\bigl(|e+\pi - \beta_1|,\; |e\pi - \beta_2|\bigr) \;>\; \exp\!\Bigl(-C_e\, d^2\, h\,\bigl(1 + \tfrac{d\ln(e d)}{\ln(e h)}\bigr)\Bigr), \qquad \max\bigl(|P_1(e+\pi)|,\; |P_2(e\pi)|\bigr) \;>\; \exp\!\Bigl(-C_{e,\mathrm{poly}}\, D^4\, \widetilde{h}\,\bigl(1 + \tfrac{D^2\ln(e D)}{\ln(e\widetilde{h})}\bigr)\Bigr). \tag{1.5}$$
   - *(Dual $\pi$-route via **Mahler 1953 / Feldman 1960 / Waldschmidt 2000** `[CITED]`):* Replacing $e$ by $\pi$ via $|Q_{\beta_1, \beta_2}(\pi)| \le (\pi + 1)\delta < 4.1416\,\delta$ yields $\max(|e+\pi-\beta_1|, |e\pi-\beta_2|) > \exp(-C_\pi\, d^2 (h + d\ln(ed))\ln(edh))$ — strictly weaker in $h$-exponent at $d = 1$ than the sharp $e$-route (1.3)–(1.4) (and note that Zeilberger–Zudilin's $\mu(\pi) \le 7.103206$ applies only to degree-$1$ rationals, not to Vieta's degree-$2$ quadratic!).
   - *(5D Strip-1 Rank-Fold Lift):* For EVERY target $y$ on $(e, \pi)$ (e.g. $y = e^\pi$ or $y = \pi^e$), the Strip-1 triple $\{e + \pi,\; e\pi,\; r_{\mathrm{eff}}(y; e, \pi)\}$ immediately inherits the exact sharp Vieta lower bounds (1.3)–(1.5) via $\max(|e+\pi-\beta_1|, |e\pi-\beta_2|, |r_{\mathrm{eff}}-\beta_3|) \ge \max(|e+\pi-\beta_1|, |e\pi-\beta_2|)$.

*Proof.*
(1) Since $f_{n, k}(t + j x, x)$ is divisible by $t^n$ for every $k, j \in \{0, 1, 2\}$, term-by-term integration via $\int_0^\infty t^m e^{-t}\, dt = m!$ yields $F_{n, k}(x, j) \in \mathbb{Z}[x]$ with $\deg_x F_{n, k}(x, j) \le 2n + k$, hence $\deg_x \det(F_{n, k}(x, j)) \le 2n + (2n + 1) + (2n + 2) = 6n + 3$. Replacing columns $j = 1, 2$ by $e^{jx} F_{n, k}(x, 0) - F_{n, k}(x, j) = e^{jx} \int_0^{jx} f_{n, k}(u, x) e^{-u}\, du$ preserves $\det$ (since $(-1)^2 = +1$). Substituting $u = x s$ shows column $j \in \{1, 2\}$ in row $k$ is $O(x^{3n + k + 1})$ as $x \to 0$, so every term in the Laplace expansion picking column $0$ from row $r$ and columns $1, 2$ from rows $k_1, k_2$ has vanishing order at $x = 0$ at least $(3n + k_1 + 1) + (3n + k_2 + 1) \ge (3n + 1) + (3n + 2) = 6n + 3$. Hence $\det(F_{n, k}(x, j)) = C_n x^{6n + 3}$ is a pure monomial, where $C_n$ is the determinant of the $3 \times 3$ matrix of coefficients of $x^{2n + k}$ in row $k$:
$$\begin{pmatrix} 2^n & (-1)^n & 2^n \\ 0 & (-1)^n & 2^{n+1} \\ 0 & 0 & 2^{n+1} \end{pmatrix} \implies C_n = 2^n \cdot (-1)^n \cdot 2^{n+1} = (-1)^n\, 2^{2n + 1}.$$

(2) For $P(X) = a_0 + a_1 X + a_2 X^2 \in \mathbb{Z}[X] \setminus \{0\}$ of height $H \ge 2$, define $L_k := \sum_{j=0}^2 a_j M_{n, k}(j) \in \mathbb{Z}$. By (1.1) at $x = 1$, $\det(M_{n, k}(j)) \neq 0$, so at least one $k \in \{0, 1, 2\}$ has $L_k \neq 0$, whence $|L_k| \ge 1$. Using $M_{n, k}(j) = e^j M_{n, k}(0) - R_{n, k}(j)$ gives $1 \le |L_k| \le |P(e)|\,|M_{n, k}(0)| + H(|R_{n, k}(1)| + |R_{n, k}(2)|)$. On $[0, 2]$, $\max_{u \in [0, 2]} |u(u-1)(u-2)| = \frac{2}{3\sqrt{3}}$, $|u| \le 2$, $|u(u-1)| \le 2$ (and $\le 1$ on $[0, 1]$), yielding
$$|R_{n, k}(1)| + |R_{n, k}(2)| \le \frac{e + 4 e^2}{n!}\left(\frac{2}{3\sqrt{3}}\right)^n < \frac{32.3}{n!}\left(\frac{2}{3\sqrt{3}}\right)^n, \qquad |M_{n, k}(0)| \le \frac{1}{n!}\int_0^\infty (t+2)^{3n+2} e^{-t}\, dt = e^2 \frac{(3n+2)!}{n!}.$$
Choosing the smallest $n \ge 1$ with $H \frac{e+4e^2}{n!}(\frac{2}{3\sqrt{3}})^n < \frac{1}{2}$ forces $|P(e)| > \frac{1}{2 e^2} \frac{n!}{(3n+2)!}$. Direct verification over $2 \le H \le 10^{12}$ combined with the monotonically decreasing Stirling tail for $H \ge 10^6$ (Check `1A.3`) proves (1.2), with asymptotic excess $(3\ln 3 - 2) - 2(\ln\frac{3\sqrt{3}}{2} - 1) = 2\ln 2$.

(3) Assume $\delta := \max(|e+\pi - p_1/q_1|, |e\pi - p_2/q_2|) \le 0.01$ (else (1.3)–(1.4) are trivial). Clearing denominators $A = \operatorname{lcm}(q_1, q_2) \le Q^\kappa$ ($\kappa = 1$ for $q_1 = q_2 = Q$; $\kappa = 2$ for $q_1, q_2 \le Q$) produces $P(X) = A X^2 - (A p_1/q_1) X + (A p_2/q_2) \in \mathbb{Z}[X]$ of height $H \le 9 Q^\kappa$ satisfying $|P(e)| = A |e(e+\pi - p_1/q_1) - (e\pi - p_2/q_2)| \le (e + 1) Q^\kappa \delta < 3.7183\, Q^\kappa \delta$. Combining with (1.2) (certified across $Q \ge 2$ in Check `1A.3`) proves (1.3)–(1.4). (4) Follows from $|Q_{\beta_1, \beta_2}(e)| \le (e+1)\delta$, root separation $|e - \gamma_2| > 0.4$ on $\delta \le 0.01$, Popken–Mahler–Baker (`[CITED]`), and Lemma 0.1(3) ($d \le D^2$, zero multiplicity loss). $\blacksquare$

---

### 1.2 Theorem I.2 — Universal 5D $\mathcal{M}_5$ Fold Landmarks, $(e, e)$ Exact Ratios & Cross-Duality of $(e, \pi)$ vs. $(\pi, e)$

Recall on Construction A ($s = +1$) of $\mathcal{M}_5 = (s, u, r, a, b)$:
- **Strip 1** ($r \in [1, 2]$): interpolates $a + b$ ($r = 1$) $\to$ $ab$ ($r = 2$) with collapse map $R_{a, b}^{(1)}(y) = 1 + \frac{a+b-y}{(a+b-y) + \ln(y/(ab))}$, symmetric in $(a, b)$, having Regime-I folds $y_{\mathrm{fold}}^\pm(a, b) = -\frac{a+b}{W_{0,-1}(-(a+b)/(eab))}$ whenever $a + b < ab$.
- **Strip 2** ($r \in [2, 3]$): breaks $(a, b)$-symmetry, interpolating $ab$ ($r = 2$) $\to$ $a^b$ ($r = 3$) with $P_2 = ab, V_2 = a^b$, and fold equation $h_{a, b}^{(2)}(y) := \frac{ab}{y} - 1 + \ln(y/a^b) = 0$.

**Theorem I.2 (Universal Strip-2 lower fold on $(e, b)$, unconditional transcendence & Hermite–Padé measure of $\kappa_e = y_{\mathrm{fold}}^+(e, e)/e$, exact rational collapse of $e^e$, and $(e, \pi) \leftrightarrow (\pi, e)$ cross-duality; `[PROVED (unconditional)]` + `[PROVED (conditional)]` + `[PROVED (computer-assisted)]`, Checks `1B.1–1B.6, 1B.11–1B.12`).**

1. **(Universal Strip-2 Lower Fold Theorem — Generalizing $(e, e)$ to ALL $(e, b)$):**
   *For **EVERY** real $b > 1$ (including $b = e$ and $b = \pi$!), the Strip-2 argument satisfies $-\frac{P_2(e, b)}{e V_2(e, b)} = -\frac{eb}{e\cdot e^b} = -b e^{-b}$ with $W_{-1}(-b e^{-b}) = -b$, forcing the **$b$-independent exact lower fold** (Checks `1B.1, 1B.11`):*
   $$\boxed{\;y_{\mathrm{fold}}^{(2),-}(e, b) \;=\; \mathbf{e} \;\in\; \mathbb{T}, \qquad r_{\min}^{(2)}(e, b) \;=\; 3 + \frac{1}{e - 1} \;\in\; \mathbb{T} \qquad (\forall\, b > 1).\;} \tag{1.6}$$
   *(On Strip 1, the diagonal $(e, e)$ curve similarly achieves $y_{\mathrm{fold}}^-(e, e) = e$ and $r_{\min}(e, e) = 2 + \frac{1}{e - 1} \in \mathbb{T}$, with overhang fold $y_{\mathrm{fold}}^+(e, e) = 13.3781698126\ldots$ and overhang peak $r_{\max}(e, e) = 2 + \frac{1}{y_{\mathrm{fold}}^+(e, e) - 1} = 2.0807873874\ldots$.)*

2. **(Unconditional Transcendence & Zero-Black-Box Measure of the $(e, e)$ Fold Ratio $\kappa_e := y_{\mathrm{fold}}^+(e, e)/e$):**
   *Although $y_{\mathrm{fold}}^+(e, e)$ itself is open unconditionally (proved transcendental under **$\mathrm{Sch}_2$** on $\{1, \ln y_{\mathrm{fold}}^+(e, e)\}$, since $y_+ \in \overline{\mathbb{Q}} \implies e = \frac{y_+}{2}(3 - \ln y_+)$ gives $\delta_2 = -1$), the exact fold-partner ratio $\kappa_e := \frac{y_{\mathrm{fold}}^+(e, e)}{y_{\mathrm{fold}}^-(e, e)} = \frac{y_{\mathrm{fold}}^+(e, e)}{e} = -\frac{2}{W_0(-2e^{-2})} = 4.921553634567\ldots$ satisfies (Check `1B.3`):*
   $$\boxed{\;\exp\!\Bigl(2\bigl(1 - \kappa_e^{-1}\bigr)\Bigr) \;=\; \kappa_e \;\implies\; \kappa_e \;\in\; \mathbb{T} \quad \text{(\textbf{unconditionally} by Hermite–Lindemann 1882)!}\;} \tag{1.7}$$
   *Moreover, $\kappa_e$ obeys the **zero-black-box Hermite–Padé irrationality measure** (Check `1B.4`):*
   $$\left|\kappa_e - \frac{p}{q}\right| \;>\; \exp\!\bigl(-218\, q\ln q\bigr) \qquad (\forall\, q \ge 2;\;\; q \ge 10:\; 77,\;\; \text{asymp. } 34.1140),$$
   *and via Waldschmidt ($n = 1$ inhomogeneous), $|P(\kappa_e)| > \exp(-C\, D^3 \widetilde{h}(\widetilde{h} + \ln D)\ln(e D\widetilde{h}))$ for all nonzero $P \in \mathbb{Z}[X]$!*

3. **(Exact Rational Collapse of $e^e$ on $(e, e)$ & Schanuel Step-Up Ladder in $\mathcal{M}_5$):**
   *Because $\ln(e^e / e^2) = e - 2 \in \mathbb{Q}(e)$ eliminates the logarithm identically, the Strip-1 collapse rank of $e^e$ on $(e, e)$ is a **pure rational function** of $(e, e^e)$ (Checks `1B.2, 1B.5`):*
   $$\boxed{\;r_{\mathrm{eff}}(e^e;\; e, e) \;=\; 2 + \frac{e - 2}{e^e - 3e + 2} \;\implies\; \mathbb{Q}\bigl(e,\; e^e\bigr) \;=\; \mathbb{Q}\bigl(e,\; r_{\mathrm{eff}}(e^e; e, e)\bigr).\;} \tag{1.8}$$
   *Thus across $\mathcal{M}_5$, the Schanuel threshold steps up by $+1$ from $(y, r_{\mathrm{eff}})$ to its Strip-1 conjugate partner $y^*$:*
   - *$(e, e)$ at $y = e^e$:* $e^e, r_{\mathrm{eff}}(e^e; e, e)$ sit at **$\mathrm{Sch}_2$** on $(1, e)$; $y^*(e^e; e, e)$ steps up to **$\mathrm{Sch}_3$** on $(1, e, \ln y^*)$.
   - *$(\pi, \pi)$ at $y = \pi^\pi$:* $\pi^\pi, r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)$ sit at **$\mathrm{Sch}_3$**; $y^*(\pi^\pi; \pi, \pi)$ steps up to **$\mathrm{Sch}_4$** ([`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md) Thm. V.1).
   - *$(e, \pi)$ at $y = e^\pi$ vs. $(\pi, e)$ at $y = \pi^e$ (**Exact Cross-Duality**):* Both $e^\pi = 23.14069\ldots$ and $\pi^e = 22.45915\ldots$ lie on the SAME symmetric Strip-1 $(e, \pi)$ overhang branch $(y_{\mathrm{fold}}^+(e, \pi), \infty)$ with $R_{e,\pi}(e^\pi) = 2.061217\ldots < R_{e,\pi}(\pi^e) = 2.061857\ldots < r_{\max}(e, \pi) = 2.066010\ldots$ (Check `1B.6`), while their Strip-2 curves are exact $(a, b)$-transposes mapping $r = 3 \mapsto e^\pi \in \mathbb{T}$ (unconditional, GS/Nesterenko) vs. $r = 3 \mapsto \pi^e$ (**strictly $\mathrm{Sch}_4$**, Theorem III.1 below!); in $\mathcal{M}_5$, $r_{\mathrm{eff}}(e^\pi; e, \pi)$ and $(\pi^e, r_{\mathrm{eff}}(\pi^e; e, \pi))$ sit at **$\mathrm{Sch}_4$**, while $y^*(e^\pi; e, \pi)$ and $y^*(\pi^e; e, \pi)$ step up to **$\mathrm{Sch}_5$**!

4. **(Universal Regime-I Fold-Pair Elimination Disjunctions — Check `1B.12`):**
   *For EVERY Regime-I pair $(a, b)$ (in particular $(e, \pi)$), eliminating $ab$ or $a + b$ between $h_{a, b}(y_{\mathrm{fold}}^\pm) = 0$ yields*
   $$\ln\!\left(\frac{y_+}{y_-}\right) = (a + b)\!\left(\frac{1}{y_-} - \frac{1}{y_+}\right) \qquad \text{AND} \qquad y_+\ln\!\left(\frac{y_+}{ab}\right) - y_-\ln\!\left(\frac{y_-}{ab}\right) = y_+ - y_-, \tag{1.9}$$
   *proving unconditionally that at least one of $\{a+b,\; y_{\mathrm{fold}}^+(a, b),\; y_{\mathrm{fold}}^-(a, b)\}$ is transcendental (**Hermite–Lindemann 1882**) AND at least one of $\{ab,\; y_{\mathrm{fold}}^+(a, b),\; y_{\mathrm{fold}}^-(a, b)\}$ is transcendental (**Baker 1966**).*

*Proof.* (1) Direct substitution into $h_{e, b}^{(2)}(e) = \frac{eb}{e} - 1 + \ln(e/e^b) = b - 1 + (1 - b) = 0$; since $e < eb = P_2$ for $b > 1$, $y = e$ is the unique lower fold $y_{\mathrm{fold}}^{(2),-}(e, b)$. (2) Subtracting $h_{e, e}(e) = 0$ from $h_{e, e}(y_+) = 0$ gives $\ln(y_+/e) = 2(1 - e/y_+)$, i.e. (1.7); since $\kappa_e > 1$, $2(1 - \kappa_e^{-1}) \neq 0$, so Hermite–Lindemann forces $\kappa_e \in \mathbb{T}$, and the diagonal Hermite–Padé method of [`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md) Thm. I.1 with $w = 2(p - q)/p$ ($v = p \le c_v q$, $\kappa = 1$) gives the exact bound in Check `1B.4`. (3)–(4) Immediate from symbolic identities in Checks `1B.2, 1B.5–1B.6, 1B.12` and Baker (1966). $\blacksquare$

---

### 1.3 Theorem I.3 — Complete Effective Measure Atlas Across ALL 5D Fold-Partner Triples & Unconditional Zoo Pairs

Because $\ln\pi = 1.14472988\ldots$ lies strictly inside the lower-fold interval $(f_-(a, b), y_{\mathrm{fold}}^-(a, b))$ on **BOTH** $(\pi, \pi)$ ($0.01857 < \ln\pi < 2.76496$) AND $(e, \pi)$ ($0.02497 < \ln\pi < 2.74451$), it possesses a **unique lower-fold conjugate partner** $y_*^-(\ln\pi; a, b) \in (y_{\mathrm{fold}}^-(a, b), f_+(a, b))$ obeying the **exact same** $(a, b)$-free Hermite–Lindemann equation $\frac{y_*^-}{\ln\pi} = \exp\!\bigl(\frac{r_{\mathrm{eff}}^- - 2}{r_{\mathrm{eff}}^- - 1}(y_*^- - \ln\pi)\bigr)$ as the upper-fold triples of $e^e, \pi^e, e^{\pi^2}, \pi^\pi$!

**Theorem I.3 (Unified zero-black-box Hermite–Padé & Waldschmidt effective transcendence measures across $\mathcal{Z}_7$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `1B.5–1B.10`).**

1. **(5D Fold-Partner Triples — Zero-Black-Box Hermite–Padé & Waldschmidt $D^9$ Polynomial Measures):**
   *For EVERY triple $(y_1, y_2, y_3)$ in Table I.1 below, for ALL $Q \ge 2$ and ALL nonzero $P_1, P_2, P_3 \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$ ($\widetilde{h} = \ln H + \frac{1}{2}\ln(D+1)$):*
   $$\max_{j=1,2,3}\left|y_j - \frac{p_j}{Q}\right| > \exp\!\bigl(-C_2\, Q^2\ln Q\bigr), \qquad \max_{j=1,2,3}\left|y_j - \frac{p_j}{q_j}\right| > \exp\!\bigl(-C_3\, Q^3\ln Q\bigr) \quad (1 \le q_j \le Q), \tag{1.10}$$
   $$\max_{j=1,2,3}|P_j(y_j)| \;>\; \exp\!\Bigl(-C_{\mathrm{W,poly}}\, \mathbf{D^9}\, \widetilde{h}(\widetilde{h} + \ln D)\ln(e D\widetilde{h})\Bigr). \tag{1.11}$$

#### Table I.1 — Certified Effective Measure Constants Across All 5D $\mathcal{M}_5$ Fold-Partner Triples (Checks `1B.5–1B.8`)

| 5D Fold-Partner Triple $(y_1, y_2, y_3)$ | Branch & Curve | $C_{\mathrm{Lip}}$ / $C_{\mathrm{exp}}$ | $\kappa = 2$ Common Denom $(Q \ge 2;\; Q \ge 10;\; \text{asymp.})$ | $\kappa = 3$ Indep. Denoms $(Q \ge 2;\; Q \ge 10;\; \text{asymp.})$ |
|---|---|---|---|---|
| $\{e^e,\; y^*(e^e; e, e),\; r_{\mathrm{eff}}(e^e; e, e)\}$ | Upper fold, $(e, e)$ | $2.7437$ / $3.4843$ | **$(19;\; 1;\; 0.3557)$** | **$(13;\; 1;\; 0.5336)$** |
| $\{\pi^e,\; y^*(\pi^e; e, \pi),\; r_{\mathrm{eff}}(\pi^e; e, \pi)\}$ | Upper fold, $(e, \pi)$ | $8.7186$ / $15.6721$ | **$(24;\; 3;\; 2.1412)$** | **$(17;\; 4;\; 3.2117)$** |
| $\{y_*^-(\ln\pi; \pi, \pi),\; \ln\pi,\; r_{\mathrm{eff}}^-(\ln\pi; \pi, \pi)\}$ | **Lower fold**, $(\pi, \pi)$ | $1.7235$ / $6.5432$ | **$(59;\; 22;\; 16.7169)$** | **$(57;\; 30;\; 25.0753)$** |
| $\{y_*^-(\ln\pi; e, \pi),\; \ln\pi,\; r_{\mathrm{eff}}^-(\ln\pi; e, \pi)\}$ | **Lower fold**, $(e, \pi)$ | $1.6534$ / $6.1081$ | **$(57;\; 22;\; 16.2320)$** | **$(56;\; 29;\; 24.3480)$** |
| $\{e^{\pi^2},\; y^*(e^{\pi^2}; \pi, \pi),\; r_{\mathrm{eff}}(e^{\pi^2}; \pi, \pi)\}$ | Upper fold, $(\pi, \pi)$ | $19309.14$ / $4.17\times 10^7$ | **$(987;\; 503;\; 328.835)$** | **$(1114;\; 665;\; 493.253)$** |
| *Anchor:* $\{\pi^\pi,\; y^*(\pi, \pi),\; r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)\}$ ([`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md)) | Upper fold, $(\pi, \pi)$ | $21.3061$ / $60.8596$ | $(35;\; 9;\; 6.9240)$ | $(28;\; 12;\; 10.3860)$ |

2. **(All Five Unconditional Zoo Pairs + Complex-Euler Gelfond–Schneider Pairs — Checks `1B.9–1B.10`):**
   - **$\{e\pi,\; \ln\pi\}$** ($e^{1 + \ln\pi} = e\pi$, **Hermite–Lindemann 1882**): **zero-black-box $\kappa = 1$ Hermite–Padé**
     $$\max\!\left(\left|e\pi - \frac{p_1}{q_1}\right|,\; \left|\ln\pi - \frac{p_2}{q_2}\right|\right) \;>\; \exp\!\bigl(-90\, Q\ln Q\bigr) \quad (\forall\, 1 \le q_1, q_2 \le Q,\; Q \ge 2;\;\; Q \ge 10:\; 25,\;\; \text{asymp. } 12.6332), \tag{1.12}$$
     and Waldschmidt $n = 1$ polynomial bound $\max(|P_1(e\pi)|, |P_2(\ln\pi)|) > \exp(-C\, D^6 \widetilde{h}(\widetilde{h}+\ln D)\ln(e D\widetilde{h}))$ ($d \le D^2 \implies d^3 \le D^6$).
   - **$\{e + \pi,\; e^e\}$** ($-(e+\pi) + \ln(e^e) - i\ln(-1) = 0$, **Baker 1966**): Waldschmidt $m = 2$ inhomogeneous bound with $\alpha_2 = -1$ height collapse ($h(-1) = 0$!), yielding $\max(|P_1(e+\pi)|, |P_2(e^e)|) > \exp(-C\, D^6 \widetilde{h}(\widetilde{h} + \ln D)^2\ln(e D\widetilde{h}))$!
   - **$\{e + \pi,\; \ln\pi\}$** ($e^1 + e^{\ln\pi} = e + \pi$, **Lindemann–Weierstrass 1882/1885**): effective LW / Philippon–Waldschmidt measure!
   - **$\{\ln\pi,\; \pi^\pi\}$** ($\ln(\pi^\pi) + i(\ln\pi)\ln(-1) = 0$, **Gelfond–Schneider 1934**): Waldschmidt $m = 2$ algebraic-coefficient bound with $\alpha_2 = -1$ height collapse: $\max(|P_1(\ln\pi)|, |P_2(\pi^\pi)|) > \exp(-C\, D^6 \widetilde{h}(\widetilde{h} + \ln D)^2)$!
   - **Complex-Euler GS Pairs $\{e^e, e^{ie}\}$, $\{\pi^e, \pi^{ie}\}$, $\{e^{\pi^2}, e^{i\pi^2}\}$:** Each obeys $\max(|P_1(y)|, |P_2(y^i)|) > \exp(-C\, D^8 \widetilde{h}^2 (\ln(e D\widetilde{h}))^2)$ via Waldschmidt $m = 2$ identically to [`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md) Thm. II.1(1).

*Proof.* All 5D triples follow by the exact self-contained Hermite–Padé + Waldschmidt + Lemma 0.1 proof of [`pi_pi_effective_measures_5d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_effective_measures_5d.md) Thms. I.1–I.2 with certified constants verified across finite $2 \le Q < 200$ and the exact Stirling tail $Q \ge 200$ in Checks `1B.5–1B.8`. For $\{e\pi, \ln\pi\}$, $w = 1 + p_2/q_2$ has denominator $v = q_2 \le Q$ and $\beta = p_1/q_1$ has $B = q_1 \le Q$, collapsing the Hermite–Padé exponent from $\kappa = 2, 3$ down to **$\kappa = 1$** ($O(Q\ln Q)$, Check `1B.9`). The five pairwise identities vanish to `0.0` at 160 dps (Check `1B.10`). $\blacksquare$

---

## Part II — Unconditional Higher-Tower Disjunctions & Infinite $\operatorname{trdeg}$ Growth Laws

We apply **Roy's Strong Six Exponentials (1992, Cor. 2)** / **Five Exponentials**, **Brownawell–Waldschmidt (1974)** (ZERO technical hypothesis), and **Diaz (1989, Thm. 2)** combined with **Mahler–Popken (1929/1932)** (for $e$-powers) and **Mahler–Feldman (1953/1960)** (for $\pi$-powers) across the $e$-tower, $\pi^e$-tower, $e^\pi$-tower, and $e^{\pi^2}$-tower. Every linear-independence hypothesis is verified rigorously without a single skipped technical condition!

**Theorem II.1 (Unconditional 3-term higher-tower disjunctions, sharpness of $\{e^e, e^{e^2}, e^{e^3}\}$, zero-technical-hypothesis $\operatorname{trdeg} \ge 2$, and optimal linear $\operatorname{trdeg} \ge t$ growth; `[PROVED (unconditional)]` + `[CITED]`, Checks `2A, 2B.1`).**

1. **(Six Sharp Unconditional 3-Term Roy Strong Six / Five Exponentials Disjunctions — Check `2A`):**
   *In **EACH** of the following triples, **at least ONE** element is **UNCONDITIONALLY TRANSCENDENTAL**:*
   $$\begin{aligned}
   &(a)\;\; \Bigl\{\; e^e,\quad e^{e^2},\quad e^{e^3} \;\Bigr\} \qquad\qquad\qquad\qquad &&\bigl(M_e = (1, e)^{\mathsf{T}}(1, e, e^2);\text{ \textbf{SHARP} in }\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}\text{!}\bigr), \\
   &(b)\;\; \Bigl\{\; e^{\pi^2},\quad e^{\pi^4},\quad e^{\pi^6} \;\Bigr\} \quad\bigl(\text{and } \{e^{\pi^k}, e^{\pi^{2k}}, e^{\pi^{3k}}\}\;\forall k \ge 2\bigr) &&\bigl(M_{\pi^2}^{\mathrm{real}} = (1, \pi^2)^{\mathsf{T}}(1, \pi^2, \pi^4);\text{ \textbf{pure real}!}\bigr), \\
   &(c)\;\; \Bigl\{\; e^{i\pi^2},\quad e^{\pi^2},\quad e^{\pi^3} \;\Bigr\} &&\bigl(M_{\pi^2}^{\mathrm{mix}} = (1, \pi)^{\mathsf{T}}(i, i\pi, \pi^2)\bigr), \\
   &(d)\;\; \Bigl\{\; e^e,\quad e\pi,\quad e^{i\pi^2} \;\Bigr\} \quad\text{AND}\quad \Bigl\{\; e^e,\quad e^{e\pi},\quad e^{i\pi^2} \;\Bigr\} &&\bigl(M_{\mathrm{mix},1} = (1, \pi)^{\mathsf{T}}(i, i\pi, e)\bigr), \\
   &(e)\;\; \Bigl\{\; e\pi,\quad e^e,\quad e^{e^2} \;\Bigr\} \quad\text{AND}\quad \Bigl\{\; e^{ie\pi},\quad e^e,\quad e^{e^2} \;\Bigr\} &&\bigl(M_{\mathrm{mix},2} = (1, e)^{\mathsf{T}}(1, i\pi, e);\text{ \textbf{pure real}!}\bigr), \\
   &(f)\;\; \Bigl\{\; \pi^e,\quad \pi^{\pi e},\quad e^{i\pi^2} \;\Bigr\} &&\bigl(M_{\pi^e} = (1, \pi)^{\mathsf{T}}(i, i\pi, e\ln\pi)\bigr),
   \end{aligned} \tag{2.1}$$
   *alongside the pure 4-term Classical Six Exponentials disjunctions $\{\pi^e, \pi^{e^2}, \pi^{e^3}, \pi^{e^4}\}$ and $\{e^{\pi^2}, e^{\pi^3}, e^{\pi^4}, e^{\pi^5}\}$. Moreover, (a) is **provably sharp inside $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$**: our verified Type-III model $\mathcal{E}_{e^e, e^{e^2}} \models \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$ realizes $e^e = 15 \land e^{e^2} = 1618$ simultaneously (while Strong Four Exponentials shrinks (a) to $\{e^e, e^{e^2}\}$!).*

2. **(Sharp Unconditional $\operatorname{trdeg} \ge 2$ Tower Bounds — ZERO Technical Hypothesis, Brownawell–Waldschmidt 1974):**
   *Each of the following fields has **unconditional $\operatorname{trdeg}_{\mathbb{Q}} \ge 2$** (zero technical hypothesis!):*
   $$\begin{aligned}
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; e^e,\;\; e^{e^2},\;\; e^{e^3}\Bigr) &\;\ge\; \mathbf{2} && \bigl(\text{Case III, } (2, 3),\; \theta_{\mathrm{III}} = \tfrac{11}{5} > 2\text{ — only 3 powers!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; \pi,\;\; \ln\pi,\;\; \pi^e,\;\; \pi^{e^2},\;\; \pi^{e^3}\Bigr) &\;\ge\; \mathbf{2} && \bigl(\text{Case III, } (2, 3),\; \theta_{\mathrm{III}} = \tfrac{11}{5} > 2\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; \pi,\;\; \pi^e,\;\; \pi^{e^2},\;\; \pi^{e^3},\;\; \pi^{e^4},\;\; \pi^{e^5}\Bigr) &\;\ge\; \mathbf{2} && \bigl(\text{Case II, } (4, 3),\; \theta_{\mathrm{II}} = \tfrac{16}{7} > 2\text{ — NO }\ln\pi\text{!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(\pi,\;\; e^{\pi^2},\;\; e^{\pi^3},\;\; e^{\pi^4},\;\; e^{\pi^5}\Bigr) &\;\ge\; \mathbf{2} && \bigl(\text{Case III, } (2, 3),\; \theta_{\mathrm{III}} = \tfrac{11}{5} > 2\text{ — NO }e, e^\pi\text{!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(\pi,\;\; e^{\pi^2},\;\; e^{\pi^4},\;\; e^{\pi^6},\;\; e^{\pi^8}\Bigr) &\;\ge\; \mathbf{2} && \bigl(\text{Case III, } X=\{1,\pi^2\},\; Y=\{\pi^2,\pi^4,\pi^6\}\bigr).
   \end{aligned} \tag{2.2}$$
   *In particular, **at least ONE** of $\{e^e, e^{e^2}, e^{e^3}\}$ is unconditionally algebraically independent of $e$, and **at least ONE** of $\{e^{\pi^2}, e^{\pi^3}, e^{\pi^4}, e^{\pi^5}\}$ (and of $\{e^{\pi^2}, e^{\pi^4}, e^{\pi^6}, e^{\pi^8}\}$) is unconditionally algebraically independent of $\pi$!*

3. **(Optimal Infinite Linear Transcendence-Degree Growth $\operatorname{trdeg} \ge t$ — Diaz 1989 + Mahler–Popken / Mahler–Feldman, Check `2B.1`):**
   *Because both $X_m(e) = \{1, e, \dots, e^{m-1}\}$ (by **Mahler–Popken 1929/1932**) and $X_m(\pi) = \{1, \pi, \dots, \pi^{m-1}\}$ (by **Mahler–Feldman 1953/1960**) — together with any nonzero scalar multiple $(\ln\pi) X_n(e)$ or $\pi^r X_n(\pi)$ — satisfy the Philippon–Diaz linear-independence technical hypothesis **UNCONDITIONALLY** ($> H^{-c(m)} \gg \exp(-H^\varepsilon)$), **Diaz (1989, Thm. 2)** proves for **EVERY** integer $t \ge 2$:*
   $$\begin{aligned}
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; e^e,\;\; e^{e^2},\;\; \dots,\;\; e^{e^{4t - 5}}\Bigr) &\;\ge\; \mathbf{t} && \bigl(t = 3:\; e,\; e^e, \dots, e^{e^7}\text{; \textbf{SHARPEST} Case III!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(\pi,\;\; e^\pi,\;\; e^{\pi^2},\;\; \dots,\;\; e^{\pi^{4t - 4}}\Bigr) &\;\ge\; \mathbf{t} && \bigl(t = 3:\; \pi,\; e^\pi, \dots, e^{\pi^8}\text{ — pure real, NO }e\text{!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(\pi,\;\; e^{\pi^2},\;\; e^{\pi^3},\;\; \dots,\;\; e^{\pi^{4t - 3}}\Bigr) &\;\ge\; \mathbf{t} && \bigl(t = 3:\; \pi,\; e^{\pi^2}, \dots, e^{\pi^9}\text{ — NO }e, e^\pi\text{!}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; \pi,\;\; \pi^e,\;\; \dots,\;\; \pi^{e^{4t - 3}}\Bigr) &\;\ge\; \mathbf{t} && \bigl(\text{Case II, NO }\ln\pi\text{! } t = 3:\; \pi^e, \dots, \pi^{e^9}\bigr), \\
   \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\!\Bigl(e,\;\; \pi,\;\; \ln\pi,\;\; \pi^e,\;\; \dots,\;\; \pi^{e^{4t - 5}}\Bigr) &\;\ge\; \mathbf{t} && \bigl(\text{Case III, with }\ln\pi\text{! } t = 3:\; \pi^e, \dots, \pi^{e^7}\bigr).
   \end{aligned} \tag{2.3}$$
   *Combining line 2 at $t = 3$ with **Nesterenko (1996)** ($\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi) = 2$) proves unconditionally that **at least ONE of $\{e^{\pi^2}, e^{\pi^3}, e^{\pi^4}, e^{\pi^5}, e^{\pi^6}, e^{\pi^7}, e^{\pi^8}\}$ is algebraically independent of $\{\pi, e^\pi\}$**! Moreover, Check `2B.1` verifies across $t = 2, \dots, 24$ that $(2t-2, 2t-1)$ (Case III, $N = 4t - 5$) and $(2t, 2t-1)$ (Case II, $N = 4t - 3$) are the **exact minimum-length** Philippon–Diaz thresholds.*

*Proof.*
(1) Each matrix in (2.1) has symbolic rank $1$ (Check `2A`). In (a)–(c), row and column $\overline{\mathbb{Q}}$-independence follow solely from **Hermite (1873)** / **Lindemann (1882)** ($e, \pi \notin \overline{\mathbb{Q}}$). In (d)–(f), the first row is $(i, i\pi, e)$ (resp. $(1, i\pi, e)$ or $(i, i\pi, e\ln\pi)$): since $i\pi \in i\mathbb{R}^\times \cap \mathcal{L}$ and $e$ (resp. $e\ln\pi$) lies in $\mathbb{R}^\times \cap \mathcal{L}$ under the algebraicity assumption, the two logarithms are unconditionally $\mathbb{Q}$-linearly independent (pure imaginary vs. real!), so **Baker (1966)** guarantees $\overline{\mathbb{Q}}$-linear independence of all three columns! In (d)–(e), the $(2, 3)$ entry $e\pi$ (resp. $(2, 2)$ entry $i e\pi$) lies in $\widetilde{\mathcal{L}}$ if EITHER $e\pi \in \overline{\mathbb{Q}}$ OR $e^{e\pi} \in \overline{\mathbb{Q}}$ (resp. $e^{ie\pi} \in \overline{\mathbb{Q}}$). Thus $\operatorname{rank} = 1$ contradicts **Roy's Strong Six Exponentials (1992, Cor. 2)**.

(2)–(3) All $X, Y$ choices are $\mathbb{Q}$-linearly independent by Hermite/Lindemann, and Hankel products compress all $mn$ entries into $m + n - 1$ distinct exponentials. Crucially, on the $e$-tower ($X_m = \{1, \dots, e^{m-1}\}$, $Y_n = \{1, \dots, e^{n-1}\}$), $X_m \cup Y_n \subset \mathbb{Q}(e)$ adds **zero** extra generators beyond $e$, allowing Case III with $\theta_{\mathrm{III}}(2t-2, 2t-1) = t + \frac{t-1}{4t-3} > t$ ($N = 4t - 5$, saving 2 full powers over $\pi^\pi$'s $4t - 3$!). On the $e^\pi$-tower without $e$, shifting $Y_n = \pi X_n$ keeps $X_m \cup Y_n \subset \mathbb{Q}(\pi)$ while eliminating $e^1 = e$ ($N = 4t - 4$). For $t = 2$, **Brownawell–Waldschmidt (1974)** requires zero technical hypothesis; for $t \ge 3$, **Mahler–Popken** and **Mahler–Feldman** certify the Philippon–Diaz technical hypothesis unconditionally (including on $Y_n = (\ln\pi) X_n(e)$ since $|\ln\pi| > 1$ is a fixed nonzero scalar!). $\blacksquare$

---

## Part III — Exact $\mathbb{G}_a^n \times \mathbb{G}_m^n$ Atypical Variety Atlas & The Exact Minimal Schanuel Level $n_{\min} \in \{2, 3, 4\}$ (`$\pi^e$ Sits Strictly at $\mathrm{Sch}_4$`!)

For every constant $c \in \mathcal{Z}_7$, assuming $c = \alpha \in \overline{\mathbb{Q}}$ cuts out a canonical smooth irreducible atypical subvariety $V_{c, \alpha} \subset \mathbb{G}_a^{n} \times \mathbb{G}_m^{n}$ carrying the putative exponential point $P_c = (\mathbf{z}_c; e^{\mathbf{z}_c}) \in V_{c, \alpha}(\mathbb{C}) \cap \Gamma_{\exp}$.

### 3.1 Theorem III.1 — Complete Classification of All 7 Atypical Varieties & Exact Proof That $n_{\min}(\pi^e) = 4$

**Theorem III.1 (Exact $\mathbb{G}_a^n \times \mathbb{G}_m^n$ atypicality, freeness, universal minimal non-rotundity, Ax–Schanuel isolation, and exact 3-tier Schanuel classification $n_{\min} \in \{2, 3, 4\}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `3A, 3B.1–3B.3, 4A.1`).**

1. **(Universal Minimal Non-Rotundity & Ax–Schanuel Isolation Across All 7 Varieties):**
   *For **EVERY** $c \in \mathcal{Z}_7$ and its minimal tuple $\mathbf{z}_c \in \mathbb{C}^{n_{\min}}$ in Table III.1, the cutting variety $V_{c, \alpha} \subset \mathbb{G}_a^{n_{\min}} \times \mathbb{G}_m^{n_{\min}}$ is smooth, irreducible, and rational of dimension $\dim V_{c, \alpha} = n_{\min} - 1$ and codimension $n_{\min} + 1$, with expected intersection dimension*
   $$\dim V_{c, \alpha} + \dim \Gamma_{\exp} - 2 n_{\min} \;=\; (n_{\min} - 1) + n_{\min} - 2 n_{\min} \;=\; \mathbf{-1} \quad (\text{strictly atypical!}).$$
   *Moreover, EVERY $V_{c, \alpha}$ is:*
   - **Minimally non-rotund:** *$\dim \pi_M(V_{c, \alpha}) \ge k$ holds for **ALL** $1 \le k \le n_{\min} - 1$ and **ALL** full-row-rank $M \in \mathrm{Mat}_{k \times n_{\min}}(\mathbb{Z})$, failing rotundity **EXCLUSIVELY at $k = n_{\min}$** ($\dim = n_{\min} - 1 < n_{\min}$, exact rotundity defect $1$)!*
   - **Ax–Schanuel isolated (`[NULL]` functional barrier):** *Every complex-analytic component of $V_{c, \alpha}(\mathbb{C}) \cap \Gamma_{\exp}$ is **0-dimensional (isolated)**, so differential Ax–Schanuel (1971) cannot exclude $P_c$ for ANY $c \in \mathcal{Z}_7$!*

2. **(Geometric Uniqueness of $e^{\pi^2}$ Among All 5 $\mathrm{Sch}_2$ Varieties):**
   *Among the five $\mathrm{Sch}_2$ curves $V_{c, \alpha} \subset \mathbb{G}_a^2 \times \mathbb{G}_m^2$ ($c \in \{e+\pi, e\pi, \ln\pi, e^e, e^{\pi^2}\}$), **$V_{e^{\pi^2}, \alpha}$ is the UNIQUE additively free, totally multiplicatively confined variety** (multiplicative obstruction lattice $\mathbb{Z}^2$: both $w_1 = -1$ and $w_2 = \alpha$ constant!). Geometrically, this traps its entire curve $(it, t^2)$ inside $\mathcal{L}^2$, which is the exact reason $e^{\pi^2}$ is the **UNIQUE** constant in $\mathcal{Z}_7$ killed by Strong Four Exponentials (S4E) and by Algebraic Independence of $\mathcal{L}$ (AIL)!*

3. **(Flagship Catch — $\pi^e$ Sits STRICTLY at $\mathrm{Sch}_4$, NOT $\mathrm{Sch}_3$!):**
   *On the 4-tuple $\mathbf{z}_{\pi^e} := (1,\; i\pi,\; \ln\pi,\; e\ln\pi) \mapsto (e,\; -1,\; \pi,\; \pi^e)$, **$\mathrm{Sch}_4$** proves $\pi^e \notin \overline{\mathbb{Q}}$ (first $\mathrm{Sch}_3$ on $(1, i\pi, \ln\pi)$ forces $\operatorname{trdeg}(e, \pi, \ln\pi) = 3$, certifying $\mathbb{Q}$-independence of $\mathbf{z}_{\pi^e}$, and then $\mathrm{Sch}_4$ forces $\operatorname{trdeg}(e, \pi, \ln\pi, \pi^e) = 4$). Conversely, **NO 3-point tuple (and indeed NO application of full 3-Point Schanuel $\mathrm{Sch}_3$ anywhere on the field!) can prove $\pi^e \notin \overline{\mathbb{Q}}$**:*
   - *(Geometric proof):* *The 3-fold $V_{\pi^e, \alpha} = \{z_1 = 1,\; w_2 = -1,\; w_3 = -i z_2,\; z_4 = w_1 z_3,\; w_4 = \alpha\} \subset \mathbb{G}_a^4 \times \mathbb{G}_m^4$ satisfies $\dim \pi_M(V_{\pi^e, \alpha}) \ge k$ for **EVERY** full-row-rank $M \in \mathrm{Mat}_{k \times 4}(\mathbb{Z})$ with $k \in \{1, 2, 3\}$ (and $\dim \pi_M = 3$ for EVERY rank-3 $M$, Checks `3B.1–3B.3`).*
   - *(Model-theoretic proof):* *The explicit flipping model $\mathcal{S}_{\pi^e}$ ($\pi^e = 23 \in \mathbb{Q}$) extends strongly via Theorem II.1 of [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md) to a countable total surjective exponential field $\mathcal{S}_{\pi^e, \omega}^{\mathrm{SEC}}$ (and Bays–Kirby continuum field $\mathbb{B}(\mathcal{S}_{\pi^e})$) satisfying*
     $$\boxed{\;\mathcal{S}_{\pi^e, \omega}^{\mathrm{SEC}} \;\models\; \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} \;+\; \mathbf{\mathrm{S4E}} \;+\; \mathbf{\mathrm{AIL}} \;+\; \mathbf{\mathrm{EC + SEC + CCP}} \;+\; \mathbf{\mathrm{Sch}_3} \;+\; (\pi^e = 23 \in \mathbb{Q})!\;} \tag{3.1}$$
   *Thus $\mathcal{Z}_7$ partitions strictly into **three provably separated Schanuel tiers**:*
   $$\underbrace{\bigl\{\; e+\pi,\;\; e\pi,\;\; \ln\pi,\;\; e^e,\;\; e^{\pi^2} \;\bigr\}}_{n_{\min} \;=\; \mathbf{2}\;\;(\mathrm{Sch}_2)} \quad\subsetneq\quad \underbrace{\bigl\{\; \pi^\pi \;\bigr\}}_{n_{\min} \;=\; \mathbf{3}\;\;(\mathrm{Sch}_3)} \quad\subsetneq\quad \underbrace{\bigl\{\; \pi^e \;\bigr\}}_{n_{\min} \;=\; \mathbf{4}\;\;(\mathrm{Sch}_4)}! \tag{3.2}$$

#### Table III.1 — Complete $\mathbb{G}_a^n \times \mathbb{G}_m^n$ Atypical Variety Atlas Across All 7 Classical Constants (Checks `3A, 3B.1–3B.3`)

| Constant $c$ | $n_{\min}$ | Minimal Tuple $\mathbf{z}_c \mapsto e^{\mathbf{z}_c}$ | Defining Equations of $V_{c, \alpha}$ | $\dim$ / Codim | Add. Obstruction Lattice | Mult. Obstruction Lattice | Rotundity ($k < n_{\min}$ vs. $k = n_{\min}$) | Killed by S4E / AIL? |
|---|---|---|---|---|---|---|---|---|
| **$e + \pi$** | **$2$** | $(1, i\pi) \mapsto (e, -1)$ | $z_1 = 1,\; w_2 = -1,\; w_1 - iz_2 = \alpha$ | $1$ / $3$ | $\mathbb{Z}(1,0)$ (rk 1) | $\mathbb{Z}(0,1)$ (rk 1) | $k=1$: YES; $k=2$: NO | NO |
| **$e\pi$** | **$2$** | $(1, i\pi) \mapsto (e, -1)$ | $z_1 = 1,\; w_2 = -1,\; -iz_2 w_1 = \alpha$ | $1$ / $3$ | $\mathbb{Z}(1,0)$ (rk 1) | $\mathbb{Z}(0,1)$ (rk 1) | $k=1$: YES; $k=2$: NO | NO |
| **$\ln\pi$** | **$2$** | $(i\pi, \ln\pi) \mapsto (-1, \pi)$ | $w_1 = -1,\; z_2 = \alpha,\; w_2 = -iz_1$ | $1$ / $3$ | $\mathbb{Z}(0,1)$ (rk 1) | $\mathbb{Z}(1,0)$ (rk 1) | $k=1$: YES; $k=2$: NO | NO |
| **$e^e$** | **$2$** | $(1, e) \mapsto (e, e^e)$ | $z_1 = 1,\; z_2 = w_1,\; w_2 = \alpha$ | $1$ / $3$ | $\mathbb{Z}(1,0)$ (rk 1) | $\mathbb{Z}(0,1)$ (rk 1) | $k=1$: YES; $k=2$: NO | NO |
| **$e^{\pi^2}$** | **$2$** | $(i\pi, \pi^2) \mapsto (-1, e^{\pi^2})$ | $w_1 = -1,\; z_2 = -z_1^2,\; w_2 = \alpha$ | $1$ / $3$ | **$\{0\}$ (FREE!)** | **$\mathbb{Z}^2$ (rk 2!)** | $k=1$: YES; $k=2$: NO | **YES (BOTH!)** |
| **$\pi^\pi$** | **$3$** | $(i\pi, \ln\pi, \pi\ln\pi) \mapsto (-1, \pi, \pi^\pi)$ | $w_1 = -1,\; w_2 = -iz_1,\; iz_3 = z_1 z_2,\; w_3 = \alpha$ | $2$ / $4$ | **$\{0\}$ (FREE!)** | $\{(m_1,0,m_3)\}$ (rk 2) | $k=1,2$: YES; $k=3$: NO | NO |
| **$\pi^e$** | **$4$** | $(1, i\pi, \ln\pi, e\ln\pi) \mapsto (e, -1, \pi, \pi^e)$ | $z_1=1,\; w_2=-1,\; w_3=-iz_2,\; z_4=w_1 z_3,\; w_4=\alpha$ | $3$ / $5$ | $\mathbb{Z}(1,0,0,0)$ (rk 1) | $\{(0,m_2,0,m_4)\}$ (rk 2) | **$k=1,2,3$: YES; $k=4$: NO** | NO |

*Proof of Theorem III.1 (highlighting the analytical proof of $k=1,2,3$ rotundity & global $\mathrm{Sch}_3$ for $\pi^e$).*
(1)–(2) For all five $\mathrm{Sch}_2$ curves (parameterized by $t_1$), Check `3A` certifies defining Jacobian rank $3$, exact freeness lattices, and that $(\frac{d}{dt_1}(\mathbf{m}\cdot\mathbf{z}),\; \frac{d}{dt_1}\ln\mathbf{w}^{\mathbf{m}}) \equiv (0, 0)$ iff $m_1 = m_2 = 0$, proving universal $k = 1$ rotundity (while $k = 2$ gives $\dim = 1 < 2$). Ax–Schanuel isolation is immediate on every curve because either $z_1 \equiv 1 \implies w_1$ constant or $w_1 \equiv -1 \implies z_1$ constant, pinning all remaining coordinates to constants. For $\pi^\pi$, see [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md) Thm. I.2.

(3) Parameterize $V_{\pi^e, \alpha} \cong \mathbb{G}_m^2 \times \mathbb{G}_a$ by $(t_1, t_2, t_3) = (\pi, e, \ln\pi) \mapsto (1, i t_1, t_3, t_2 t_3;\; t_2, -1, t_1, \alpha)$ (defining rank $5$, Check `3B.1`; freeness lattices in Check `3B.2`; Ax–Schanuel isolation: $z_1 = 1 \implies t_2$ constant, $w_2 = -1 \implies t_1$ constant, $w_3 = t_1 \implies t_3$ constant). For any full-row-rank $M \in \mathrm{Mat}_{k \times 4}(\mathbb{Z})$ with rows $(a_r, b_r, c_r, d_r)$, the logarithmic-additive Jacobian $J_M(t_1, t_2, t_3)$ has additive rows $(i b_r,\; d_r t_3,\; c_r + d_r t_2)$ stacked above multiplicative rows $(c_r / t_1,\; a_r / t_2,\; 0)$.

To prove $\operatorname{rank}_{\mathbb{C}(t_1, t_2, t_3)} J_M = 3$ for **EVERY** rank-$3$ integer matrix $M \in \mathrm{Mat}_{3 \times 4}(\mathbb{Z})$ (and simultaneously that $\delta(U) \ge 0$ for EVERY 3D $\mathbb{Q}$-subspace $U \subsetneq V_{\pi^e} = \operatorname{span}_{\mathbb{Q}}\{1, i\pi, \ell_{23}/e_K, \ell_{23}\}$ in $\mathcal{S}_{\pi^e}$!): let $\mathbf{v} = (v_1, v_2, v_3, v_4) \in \mathbb{Q}^4 \setminus \{0\}$ be a constant rational normal with $\operatorname{row}(M) = \mathbf{v}^\perp$. If $(p, q, s)^{\mathsf{T}} \in \mathbb{C}(t_1, t_2, t_3)^3 \setminus \{0\}$ lay in $\ker J_M$, then for ALL $(a, b, c, d) \in \mathbf{v}^\perp$:
$$\frac{q}{t_2}\,a + \frac{p}{t_1}\,c = 0 \qquad\text{AND}\qquad (i p)\,b + s\,c + (q t_3 + s t_2)\,d = 0,$$
meaning BOTH vectors $\mathbf{u}_{\mathrm{mult}} := (q/t_2,\; 0,\; p/t_1,\; 0)$ and $\mathbf{u}_{\mathrm{add}} := (0,\; i p,\; s,\; q t_3 + s t_2)$ must be $\mathbb{C}(t_1, t_2, t_3)$-scalar multiples of the **same constant vector** $\mathbf{v} \in \mathbb{Q}^4 \setminus \{0\}$!
- **Case A ($(p, q) \neq (0, 0)$):** $\mathbf{u}_{\mathrm{mult}} \propto \mathbf{v}$ forces $v_2 = v_4 = 0$. Plugging $v_2 = v_4 = 0$ into $\mathbf{u}_{\mathrm{add}} \propto \mathbf{v}$ forces $i p = 0 \implies p = 0$ AND $q t_3 + s t_2 = 0 \implies s = -q t_3 / t_2 \neq 0$ (since $q \neq 0$). Now $\mathbf{u}_{\mathrm{mult}} = (q/t_2, 0, 0, 0) \propto \mathbf{v}$ forces $v_3 = 0$, while $\mathbf{u}_{\mathrm{add}} = (0, 0, -q t_3/t_2, 0) \propto \mathbf{v}$ forces $v_1 = 0$, contradicting $\mathbf{v} \neq 0$!
- **Case B ($p = q = 0$):** Then $\mathbf{u}_{\mathrm{add}} = s\,(0, 0, 1, t_2) \propto \mathbf{v}$; since $\mathbf{v}$ is constant while $t_2$ is transcendental, $s = 0$, contradicting $(p, q, s) \neq 0$!

Hence $\operatorname{rank} J_M = 3$ for **EVERY** rank-$3$ $M \in \mathrm{Mat}_{3 \times 4}(\mathbb{Z})$! (By restricting to submatrices — and confirmed independently across 40 $k=1$, 252 $k=2$, and 40 $k=3$ hyperplanes in Check `3B.3` — $\dim \pi_M(V_{\pi^e, \alpha}) \ge k$ for all $k = 1, 2, 3$ as well!) In Stage-0 model $\mathcal{S}_{\pi^e}$ (where $D_0 = V_{\pi^e} \oplus \operatorname{span}_{\mathbb{Q}}\{\pi, \pi\sqrt{3}, \ell_2, \ell_3\}$ maps the complement onto fresh independent indeterminates $\{u_1, u_2, 2, 3\}$), EVERY subspace $U \subset D_0$ of dimension $\le 3$ satisfies $\delta(U) \ge \delta(U \cap V_{\pi^e}) \ge 0$ (also verified across all $\binom{8}{1}+\binom{8}{2}+\binom{8}{3} = 92$ coordinate subsets in Check `4A.1`!). Passing to the strong extension $\mathcal{S}_{\pi^e} \triangleleft \mathcal{S}_{\pi^e, \omega}^{\mathrm{SEC}}$ (Theorem II.1 of [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md)), ANY 3D subspace $W \subset \mathcal{S}_{\pi^e, \omega}^{\mathrm{SEC}}$ obeys $\delta(W) = \delta(W \cap D_0) + \delta(W / D_0) \ge \delta(W \cap D_0) \ge 0$, proving **global $\mathrm{Sch}_3$** while $\pi^e = 23$! $\blacksquare$

---

## Part IV — Complete $\mathrm{Sch}_2$–$\mathrm{Sch}_4$ Flipping-Model Atlas, Exact $7 \times 7$ Pairwise Independence Matrix & 150-dps PSLQ Census

### 4.1 Theorem IV.1 — Single-Constant Flipping Atlas Across All 7 Classical Constants

Every Stage-0 model below is verified symbolically in `verify_classical_constants_sch2_m5_atlas.py` (Part 4A: exact $\mathbb{Q}$-independence over $\mathbb{Q}(i, \sqrt{2}, \sqrt{3})$, multiplicative independence of transcendental exponentials via log-Jacobian or UFD prime-factorization rank, (A1) LW, (A2) Baker, (A3)–(A4) Roy Strong Six + S4E + AIL, (A5) Nesterenko $E_1, E_0$, (A6) prime logs, and exact $\delta_{\min}, k_{\min}$) and lifts strongly ($\mathcal{K}_0 \triangleleft \mathcal{K}_\omega^{\mathrm{SEC}}$, $\mathcal{K}_0 \triangleleft \mathbb{B}(\mathcal{K}_0)$) to **total surjective SEC + CCP models** via Theorem II.1 of [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md).

**Theorem IV.1 (Complete single-constant independence atlas across $\mathcal{Z}_7$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Bays–Kirby 2018 + `[NULL]`, Part 4A).**
*Every one of the seven constants $c \in \mathcal{Z}_7$ admits an explicit verified flipping model $\mathcal{S}_c$ extending to $\mathcal{S}_{c,\omega}^{\mathrm{SEC}} \models \mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC + SEC + CCP}$:*

| Model | Flipped Value | Construction ($K_0, D_E, E$) | $\widetilde{\mathcal{L}}_K$ Type | $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$ + SEC/CCP | **S4E & AIL** | Max $\mathrm{Sch}_k$ Alive | Minimal Killing Axiom |
|---|---|---|---|---|---|---|---|
| **$\mathcal{S}_{e+\pi}$** | $e + \pi = 5$ | $E(1) = 5 - \pi$ | Type I | **YES** | **YES** | $\mathrm{Sch}_1$ (HL) | **$\mathrm{Sch}_2$** ($\delta=-1, k=2$) |
| **$\mathcal{S}_{e\pi}$** | $e\pi = 8$ | $E(1) = 8/\pi$ | Type I | **YES** | **YES** | $\mathrm{Sch}_1$ (HL) | **$\mathrm{Sch}_2$** ($\delta=-1, k=2$) |
| **$\mathcal{S}_{\ln\pi}^{\mathbb{Q}}$** | $\ln\pi = \frac{8}{7} \in \mathbb{Q}$ | $E(1) = \pi^{7/8}$ | Type I | **YES** | **YES** | $\mathrm{Sch}_1$ (HL) | **$\mathrm{Sch}_2$** ($\delta=-1, k=2$) |
| **$\mathcal{S}_{\ln\pi}^{\sqrt{2}}$** | $\ln\pi = \sqrt{2}$ | $E(1)=e_K,\; E(\sqrt{2})=\pi$ ($e, \pi$ indep.!) | Type I | **YES** | **YES** | $\mathrm{Sch}_1$ (HL) | **$\mathrm{Sch}_2$** ($\delta=-1, k=2$) |
| **$\mathcal{S}_{e^e}$** | $e^e = 15$ | $E(1) = e_K,\; E(e_K) = 15$ | Type I | **YES** | **YES** | $\mathrm{Sch}_1$ (HL) | **$\mathrm{Sch}_2$** ($\delta=-1, k=2$) |
| **$\mathcal{S}_{e^{\pi^2}}$** | $e^{\pi^2} = 19333$ | $E(\pi^2) = 19333$ | **Type III ($\pi^2$)** | **YES** | **NO (KILLED!)** | $\mathrm{Sch}_1$ (HL) | **S4E / AIL** (and $\mathrm{Sch}_2$) |
| **$\mathcal{S}_{\pi^\pi}$** | $\pi^\pi = 37$ | $\lambda = \ell_{37}/\pi,\; E(\lambda) = \pi$ | Type I | **YES** | **YES** | **$\mathrm{Sch}_2$** | **$\mathrm{Sch}_3$** ($\delta=-1, k=3$) |
| **$\mathcal{S}_{\pi^e}$** | **$\pi^e = 23$** | $\lambda = \ell_{23}/e_K,\; E(\lambda) = \pi$ | Type I | **YES** | **YES** | **$\mathrm{Sch}_3$ (ALL 92 subsets!)** | **$\mathrm{Sch}_4$** ($\delta=-1, k=4$) |

> [!IMPORTANT]
> **Subtlety on $\ln\pi \in \mathbb{Q}$ vs. $\ln\pi \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$:** Both $\mathcal{S}_{\ln\pi}^{\mathbb{Q}}$ ($\ln\pi = \frac{8}{7}$) and $\mathcal{S}_{\ln\pi}^{\sqrt{2}}$ ($\ln\pi = \sqrt{2}$) satisfy $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP}$ as single flips! However, for simultaneous pairs like $\{\ln\pi, e^e\}$ or $\{\ln\pi, \pi^e\}$, choosing $\ln\pi = \sqrt{2} \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$ keeps $e$ and $\pi$ **algebraically independent** (satisfying LW cleanly and preserving **S4E + AIL**!), whereas $\ln\pi \in \mathbb{Q}$ forces $e$ and $\pi$ to be algebraically dependent.

---

### 4.2 Theorem IV.2 — Exact Complete $7 \times 7$ Pairwise Independence Matrix Across $\mathcal{Z}_7$

**Theorem IV.2 (Exact 4-tier classification of all $\binom{7}{2} = 21$ pairs in $\mathcal{Z}_7$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Models `P01–P16` & Check `1B.10`).**
*Across all $21$ unordered pairs $\{X, Y\} \subset \mathcal{Z}_7$, the simultaneous algebraicity question "$X \in \overline{\mathbb{Q}} \land Y \in \overline{\mathbb{Q}}$?" splits with **ZERO** open borderline cases relative to $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP}$ into **four exact tiers**:*

1. **Tier U — 5 Unconditionally Forbidden Pairs (`[PROVED (unconditional)]`):**
   - $\{e+\pi,\; e\pi\}$: Vieta quadratic $X^2 - (e+\pi)X + e\pi = 0 \implies e, \pi \in \overline{\mathbb{Q}}$ (**Hermite 1873 / Lindemann 1882**).
   - $\{e+\pi,\; \ln\pi\}$: $e^1 + e^{\ln\pi} = e + \pi$ (**Lindemann–Weierstrass 1882/1885**; for $\ln\pi = p/q \neq 1$, $X^q + X^p - (e+\pi) = 0$ gives $e \in \overline{\mathbb{Q}}$).
   - $\{e+\pi,\; e^e\}$: $-(e+\pi) + \ln(e^e) - i\ln(-1) = 0$ (**Baker 1966** — since $e \in \mathbb{R}^\times$ and $i\pi \in i\mathbb{R}^\times$ are $\mathbb{Q}$-independent!).
   - $\{e\pi,\; \ln\pi\}$: $e^{1 + \ln\pi} = e\pi$ with $1 + \ln\pi \neq 0$ (**Hermite–Lindemann 1882**).
   - $\{\ln\pi,\; \pi^\pi\}$: $(-1)^{-i\ln\pi} = \pi^\pi$ with $-i\ln\pi \in i\mathbb{R}^\times \subset \mathbb{C}\setminus\mathbb{Q}$ (**Gelfond–Schneider 1934**).

2. **Tier S4E-Pair — 3 Pairs Surviving $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC+SEC+CCP}$, Killed Jointly by S4E & AIL (ALL 3 Anchored on $e\pi$!):**
   *When $e\pi = \alpha \in \overline{\mathbb{Q}}^\times$, we gain BOTH $e = \alpha/\pi$ AND $\ln\pi = \ln\alpha - 1 \in \widetilde{\mathcal{L}}$, producing rank-$1$ $2\times 2$ S4E-violating matrices over $\widetilde{\mathcal{L}}$ while $\widetilde{\mathcal{L}}_K$ stays strictly within UFD dimension $\le 2$ (satisfying Roy Strong Six globally!):*
   - $\{e\pi,\; e^e\}$ (**Model `P08`**: $e\pi = 8 \land e^e = 15$; $\widetilde{\mathcal{L}} = \operatorname{span}\{1, \pi, \pi^{-1}, \ell_p\}$, $\max\dim = 2$; S4E fails on $\begin{pmatrix} 1 & i\pi \\ e & i\alpha \end{pmatrix}$).
   - $\{e\pi,\; \pi^\pi\}$ (**Model `P09`**: $e\pi = 8 \land \pi^\pi = 37$; Type II $\pi\ell_2$, $\max\dim = 2$; S4E fails on $\begin{pmatrix} i & \ln\alpha - 1 \\ i\pi & \ln(\pi^\pi) \end{pmatrix}$).
   - $\{e\pi,\; \pi^e\}$ (**Model `P10`**: $e\pi = 8 \land \pi^e = 23$; Type II $\pi\ell_{23}$, $\max\dim = 2$; S4E fails on $\begin{pmatrix} i & \ln(\pi^e) \\ i\pi & \alpha(\ln\alpha - 1) \end{pmatrix}$).

3. **Tier S4E-Single — 6 Pairs Involving $e^{\pi^2}$ (Surviving $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC+SEC+CCP}$, Killed by S4E & AIL via $e^{\pi^2}$ Alone):**
   *All 6 pairs $\{e^{\pi^2}, X\}$ ($X \in \{e+\pi, e\pi, \ln\pi, e^e, \pi^\pi, \pi^e\}$) are realized simultaneously by verified Type-III ($\pi^2$) models **Models `P11–P16`** ($\max\dim = 2$, $\delta = -2$).*

4. **Tier Free-Pair — 7 Pairs Simultaneously Flippable EVEN IN $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC + SEC + CCP}$:**
   *Realized by verified Type-I models **Models `P01–P07`** ($\max\dim = 1$, global S4E + AIL!): $\{e+\pi, \pi^\pi\}$ (`P01`, UFD multiplicative independence of $5-\pi$ and $\pi$!), $\{e+\pi, \pi^e\}$ (`P02`), $\{\ln\pi, e^e\}$ (`P03`, $\ln\pi = \sqrt{2}$), $\{\ln\pi, \pi^e\}$ (`P04`, $\ln\pi = \sqrt{2}$), $\{e^e, \pi^\pi\}$ (`P05`), $\{e^e, \pi^e\}$ (`P06`), and $\{\pi^\pi, \pi^e\}$ (`P07`, $e_K = \pi\ell_{23}/\ell_{37}$!).*

#### Table IV.1 — Exact $7 \times 7$ Pairwise Independence Matrix Across $\mathcal{Z}_7$ (`5 U + 3 S4E-Pair + 6 S4E-Single + 7 Free = 21`)

| | **$e + \pi$** | **$e\pi$** | **$\ln\pi$** | **$e^e$** | **$e^{\pi^2}$** | **$\pi^\pi$** | **$\pi^e$** |
|---|---|---|---|---|---|---|---|
| **$e + \pi$** | $\mathcal{S}_{e+\pi}$ ($\mathrm{Sch}_2$) | **U (Vieta/HL)** | **U (LW)** | **U (Baker)** | **S4E-1** (`P11`) | **FREE** (`P01`) | **FREE** (`P02`) |
| **$e\pi$** | **U (Vieta/HL)** | $\mathcal{S}_{e\pi}$ ($\mathrm{Sch}_2$) | **U (HL)** | **S4E-2** (`P08`) | **S4E-1** (`P12`) | **S4E-2** (`P09`) | **S4E-2** (`P10`) |
| **$\ln\pi$** | **U (LW)** | **U (HL)** | $\mathcal{S}_{\ln\pi}$ ($\mathrm{Sch}_2$) | **FREE** (`P03`) | **S4E-1** (`P13`) | **U (GS)** | **FREE** (`P04`) |
| **$e^e$** | **U (Baker)** | **S4E-2** (`P08`) | **FREE** (`P03`) | $\mathcal{S}_{e^e}$ ($\mathrm{Sch}_2$) | **S4E-1** (`P14`) | **FREE** (`P05`) | **FREE** (`P06`) |
| **$e^{\pi^2}$** | **S4E-1** (`P11`) | **S4E-1** (`P12`) | **S4E-1** (`P13`) | **S4E-1** (`P14`) | $\mathcal{S}_{e^{\pi^2}}$ (S4E/AIL) | **S4E-1** (`P15`) | **S4E-1** (`P16`) |
| **$\pi^\pi$** | **FREE** (`P01`) | **S4E-2** (`P09`) | **U (GS)** | **FREE** (`P05`) | **S4E-1** (`P15`) | $\mathcal{S}_{\pi^\pi}$ ($\mathrm{Sch}_3$) | **FREE** (`P07`) |
| **$\pi^e$** | **FREE** (`P02`) | **S4E-2** (`P10`) | **FREE** (`P04`) | **FREE** (`P06`) | **S4E-1** (`P16`) | **FREE** (`P07`) | $\mathcal{S}_{\pi^e}$ (**$\mathrm{Sch}_4$!**) |

*(Legend: **U** = unconditionally forbidden to be simultaneously algebraic; **S4E-2** = simultaneously flippable in $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC+SEC+CCP}$, killed jointly by S4E/AIL; **S4E-1** = simultaneously flippable in $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC+SEC+CCP}$, killed by S4E/AIL through $e^{\pi^2}$ alone; **FREE** = simultaneously flippable even in $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{S4E} + \mathrm{AIL} + \mathrm{EC+SEC+CCP}$!)*

*Proof.* Every Tier-U contradiction is proved in Theorem IV.2(1) and checked numerically to `0.0` at 160 dps (Check `1B.10`). Every one of the 16 flippable models `P01–P16` is explicitly constructed and symbolically verified for (A1)–(A6), exact S4E/AIL status, and exact UFD intersection bound $\le 2$ (resp. $\le 1$) in `verify_classical_constants_sch2_m5_atlas.py` (Part 4A); in `P01–P02`, multiplicative independence of $E(1) = 5 - \pi$ and $E(\lambda) = \pi$ follows from unique factorization in $\overline{\mathbb{Q}}[\pi]$ (since $5 - \pi$ and $\pi$ are non-associate irreducibles!). Strong extension via Lemma II.1 + Theorem II.1 of [`schanuel_3point_frontier_5d.md`](file:///D:/Math/operator_theory/theorems/schanuel_3point_frontier_5d.md) preserves $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}}$ (plus S4E & AIL for all 7 Type-I models `P01–P07`) together with EC + SEC + CCP. $\blacksquare$

---

### 4.3 Certified 60-Digit Atlas & 150-dps PSLQ Null Census (`[NUMERICAL]`, Part 4B)

Working at **160 decimal digits** (`mp.mp.dps = 160`, guaranteeing $> 100$ spare digits even on $(e^{\pi^2})^6 \approx 5.2 \times 10^{25}$):

#### Table IV.2 — Certified 60-Digit Classical Zoo & New 5D Master Space $\mathcal{M}_5$ Landmarks (`[NUMERICAL]`)

| Quantity | Certified 60-Digit Value (`mpmath`, 160 dps) |
|---|---|
| $e + \pi$ | `5.85987448204883847382293085463216538195441649307506539594191` |
| $e\pi$ | `8.5397342226735670654635508695465744950348885357651149618796` |
| $\ln\pi$ | `1.14472988584940017414342735135305871164729481291531157151362` |
| $e^e$ | `15.1542622414792641897604302726299119055285485368561397691407` |
| $\pi^e$ | `22.459157718361045473427152204543735027589315133996692249203` |
| $e^{\pi^2}$ | `19333.689074365145322916833025010915672847808136123727098633` |
| $\pi^\pi$ | `36.4621596072079117709908260226921236663655084022288187387093` |
| $e^\pi$ *(anchor $\in \mathbb{T}$)* | `23.140692632779269005729086367948547380266106242600211993445` |
| $\kappa_e = y_{\mathrm{fold}}^+(e, e)/e$ *(uncond. $\in \mathbb{T}$!)* | `4.9215536345675050924567623117544787415944276173499083415924` |
| $y_{\mathrm{fold}}^{(2),+}(e, e)$ / $y_{\mathrm{fold}}^{(2),+}(e, \pi)$ | `32.9092420065491193933697758327190244599538515375053567430536` / `53.6459336744785788011279230979657492897918742924702429419414` |
| $y_*^-(\ln\pi;\; \pi, \pi)$ / $r_{\mathrm{eff}}^-(\ln\pi;\; \pi, \pi)$ | `4.30322968776911445395136380221591445913807314140876491241465` / `2.72190764867709222727706601104503894994703236969195543005306` |
| $y_*^-(\ln\pi;\; e, \pi)$ / $r_{\mathrm{eff}}^-(\ln\pi;\; e, \pi)$ | `4.18818382953571273891327006275938428179407342694842015523309` / `2.74274597313754199983533725668694035825349269370018838388682` |
| $y^*(e^{\pi^2};\; \pi, \pi)$ / $r_{\mathrm{eff}}(e^{\pi^2};\; \pi, \pi)$ | `9.88355063354971067776878781136266478749619587152787252818765` / `2.00039235056928898595118766404942407134305919278237606715847` |

**12/12 High-Precision 150-dps PSLQ Searches (`tol = 1e-110`, `1e-100` for $(e^{\pi^2})^6$, `maxcoeff = 10^7`, Part 4B) ALL RETURNED `None` (`[NUMERICAL]`):**
1. Global linear relation in $\{1, e, \pi, \ln\pi, e\pi, e^e, \pi^e, e^{\pi^2}, \pi^\pi, e^\pi\}$: **`None`**;
2. Linear relation in $\{1, e+\pi, e\pi, \ln\pi, e^e, \pi^e, e^{\pi^2}, \pi^\pi\}$: **`None`**;
3. Degree-$\le 2$ polynomial in $(e, \pi, \ln\pi)$ (10 monomials): **`None`**;
4. Degree-$\le 2$ polynomial in $(e, e^e, \pi^e)$ (10 monomials): **`None`**;
5–11. Individual minimal polynomials of degree $\le 6$ for ALL 7 constants $e+\pi, e\pi, \ln\pi, e^e, \pi^e, e^{\pi^2}, \pi^\pi$: **`None` (all 7)**;
12. Bilinear cross-duality relation in $\{1, e^\pi, \pi^e, e^e, \pi^\pi, e^\pi\pi^e, e^e\pi^\pi\}$: **`None`**.

---

## Summary of Open Boundaries & Verification Audit (`[OPEN]` / `[NULL]`)

1. **Unconditional transcendence** of every individual constant in $\mathcal{Z}_7 = \{e+\pi, e\pi, \ln\pi, e^e, e^{\pi^2}, \pi^\pi, \pi^e\}$ remains **`[OPEN]`** (as does ZFC-independence).
2. **Exact logical barrier established here (`[PROVED (unconditional)]` + `[NULL]`):**
   - None of $\mathcal{Z}_7$ is provable from $\mathcal{T}_{\mathrm{class}}^{\mathrm{tot}} + \mathrm{EC + SEC + CCP} + \text{Differential Ax–Schanuel}$.
   - Adjoining **S4E** (or **AIL**) kills ONLY $e^{\pi^2}$ individually (plus the 3 $e\pi$-anchored pairs $\{e\pi, e^e\}$, $\{e\pi, \pi^\pi\}$, $\{e\pi, \pi^e\}$), leaving all other 6 constants and 7 simultaneous pairs completely alive.
   - **$\mathrm{Sch}_2$** kills $\{e+\pi, e\pi, \ln\pi, e^e, e^{\pi^2}\}$ while leaving $\pi^\pi$ and $\pi^e$ alive; **$\mathrm{Sch}_3$** kills $\pi^\pi$ while **STILL leaving $\pi^e = 23$ alive**; **$\mathrm{Sch}_4$** is the exact minimal Schanuel level required to kill $\pi^e$!
3. **Complete Verification Audit:** [`scratch/verify_classical_constants_sch2_m5_atlas.py`](file:///D:/Math/operator_theory/scratch/verify_classical_constants_sch2_m5_atlas.py) executed deterministically under a strict 4-CPU-thread cap: **68/68 checks PASS in $17.14\,\mathrm{s}$**, exit code `0`.
