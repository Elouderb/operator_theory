# RESULTS — index of every numbered statement in `theorems/`

*Last updated: 2026-08-27.*

This is a **navigation index**, not a restatement. It lists every numbered statement of the
21 theorem files (`theorems/*.md`, excluding the `*_REFEREE.md` reports), one line each, with
its provenance label exactly as the source file carries it, the Lean declaration that certifies
it (from `lean/STATUS.md`) where one exists, and whether it appears in paper 1 (`paper/`) or
paper 2 (`paper2/`).

**Nothing here is upgraded.** Where a source file says "conditional on (M)", "forward direction
only", "attracting regime only", "PROVED for $n\le2$", "modulo the CITED Theorem 3.1" — this
index says the same. If a one-line summary and the source file disagree, the source file wins.

Definitions and notation: `theorems/DEFINITIONS.md`. Open problems: `OPEN.md`.

### Label legend

| Label | Meaning |
|---|---|
| **[PROVED]** | Complete proof in the file, refereed. |
| **[PROVED (computer-assisted)]** | Rigorous interval/ball enclosure; script and precision named in the file. |
| **[NUMERICAL]** | Verified numerically only; no proof. Never cite as proved. |
| **[CITED]** | Taken from the literature, checked at source. |
| **[CITED-unverified]** | Taken from the literature, **not** checked at source (see `OPEN.md` §Verify-at-source). |
| **[OPEN]** | Stated, not proved. |
| **[PARTIAL]** / **[ARGUED]** / **[HEURISTIC]** | The file's own weaker labels; the gap is named in the file. |
| **[withdrawn]** | A claim retracted in a referee round; kept so it is not re-derived. See `OPEN.md` §Known dead ends. |

"Lean" is the declaration name in `lean/` (namespace `Hyperops`); "–" means not formalized.
"Paper" is 1 (`paper/`), 2 (`paper2/`), or "–" (not in either paper).

---

## 1. Characterization and the no-go

`theorems/characterization.md`, `theorems/no_go.md`.
(F1) = first-strip degeneracy preservation; (F2) = second-strip; (T) = the tangent hypothesis;
$L_u,R_v$ = the two tangent kernels.

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| Four equivalent forms of (F1), ending in a transfer-operator fixed-point equation for $w\mapsto w^2+\tfrac14$ | characterization.md Prop. 1 | PROVED | – | 1 |
| For $x\ge4$: $\alpha(x)$ is the unique $a\ge2$ with $C(a)=x$; $\beta=\alpha/(\alpha-1)\in(1,2]$; $2\le\alpha<x-1$ | characterization.md Lem. 1.1 | PROVED | – | 1 |
| With **no** regularity: $\Phi$ is free exactly on $(0,4)$ and uniquely determined on $[4,\infty)$ | characterization.md Thm. 1 | PROVED | – | 1 (`thm:char`) |
| $\mathcal S_1$ is infinite-dimensional; $(0,4)$ is *exactly* the free set | characterization.md Cor. 1.1 | PROVED | – | 1 |
| Explicit $C^\infty$, strictly increasing counterexample family on $(0,\infty)$ (sharp condition on the weight $\lambda$) — Reading A is FALSE | characterization.md Cor. 1.2 | PROVED | – | 1 (`thm:cinf-fails`) |
| Half-plane analyticity is not enough: the solution space on $\{\operatorname{Re}x>1\}$ contains a subspace in linear bijection with $\ell^\infty$ — Reading B is FALSE | characterization.md Thm. 2 | PROVED | – | 1 (`thm:analytic-fails`) |
| Why Thm. 2 does not contradict Thm. 1 (analyticity ties $(0,4)$ to $[4,\infty)$; the constraints are solvable with the odd Taylor coefficients at $x=2$ free) | characterization.md Rem. 2.1 | PROVED | – | 1 |
| Finite-support data $\Rightarrow$ $D\in C^\infty(\overline{\mathbb D})$ and $\Phi\in C^\infty([1,\infty))$ with all derivatives bounded | characterization.md Cor. 2.2 | PROVED | – | 1 |
| Full counterexample family $\Phi_t$, $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$, real-analytic on $(1,\infty)$, $C^\infty$ and strictly increasing on $(0,\infty)$, locus-preserving for every $t$, outside the span | characterization.md Cor. 2.3 | PROVED | – | 1 |
| Those counterexamples are **not** real-analytic at $x=1$ (Pringsheim–Vivanti + an exact evenness identity) | characterization.md Prop. 2.5 | PROVED **modulo one numerical input** (radius of convergence $=1$) | – | 1 (`prop:singular-at-one`) |
| (F2) solved completely: $\Phi(x)=\ln x\cdot h(x/\ln x)$, $h$ arbitrary | characterization.md Thm. 3 | PROVED | `Char.level_set_of_L2`, `Char.exists_small_partner`, `Char.small_partner_near_one` | 1 (`thm:strip2`) |
| The (F2) solution space is infinite-dimensional and contains real-analytic members ($h(v)=v^{-k}$) | characterization.md Cor. 3.1 | PROVED | – | 1 |
| Explicit analytic generator outside $\operatorname{span}\{x,\ln x\}$ | characterization.md Cor. 3.2 | PROVED | – | 1 |
| Second-strip counterexample family: the second-strip conjecture is false even for generators real-analytic on all of $(0,\infty)$ ($\Phi(x)=x-(\ln x)^2/x$) | characterization.md Cor. 3.3 | PROVED | – | 1 |
| **Positive result.** (F1) + (F2) + real-analytic on a neighbourhood of $[1,\infty)$ $\Rightarrow$ $\Phi=Ax+B\ln x$ on $[1,\infty)$; on $(0,\infty)$ if real-analytic there | characterization.md Thm. 4 | PROVED | `Char.theorem4` (unconditional; Lemma R closed in `Char/Residual.lean`), `Char.transport` | 1 |
| Strict monotonicity $\Rightarrow$ $A+B=\Phi'(1)\ne0$ | characterization.md Cor. 4.1 | PROVED | – | 1 |
| Construction A is selected: under Thm. 4's hypotheses every $\Phi_t$ lies in the pencil $\{(1-q)x+q\ln x\}$, $q(0)=0$, $q(1)=1$; $q$ continuous if $t\mapsto\Phi_t$ is | characterization.md Cor. 4.2 | PROVED | – | 1 (`cor:constructionA-selected`) |
| Reading C — one strip alone with $\Phi$ real-analytic on **all** of $(0,\infty)$ | characterization.md §7.1 | OPEN | – | 1 (`openp:readingC`) |
| Tangent formulas $L_u$, $R_v$ at the $r=2$ junction | no_go.md Lem. 2.1 | PROVED, under junction paths + (G2) + *locally uniform* (G3) $r$-differentiability + existence of the one-sided strip derivatives | `L_apply_one_right`, `R_apply_one_right`, `L_apply_one_left`, `R_apply_one_left` | 1 (`lem:nogo-tangent`) |
| Family-plus-clock presentation of Lem. 2.1's hypotheses | no_go.md Cor. 2.2 | PROVED, given (G3$'$) + regular clock | – | 1 |
| The implicit function theorem at an endpoint | no_go.md Rem. 2.3 | PROVED | – | – |
| Gauge invariance: $L_{u+C\ln}=L_u$, $R_{v+D\,\mathrm{id}}=R_v$ | no_go.md Lem. 2.4 | PROVED | `L_add_log`, `R_add_id` | 1 (`rem:nogo-kernels`) |
| Kernels of the tangent maps: $R_v\equiv0\iff v=Dx$; $L_u\equiv0\iff u$ additive on products (and $\iff u=C\ln$ under continuity) | no_go.md Lem. 2.5 | PROVED | `R_eq_zero_iff`, `L_eq_zero_iff`, `log_of_continuous`, `additive_continuous_linear` | 1 |
| The gauge is exactly the kernel | no_go.md Cor. 2.6 | PROVED | `L_log`, `R_id`, `L_eq_zero_iff_log` | 1 (`rem:nogo-kernels`) |
| **Theorem 1.** Stationarity at multiplication: the rank tangent at $r=2$ is zero | no_go.md Thm. 1 | PROVED, **conditional**: (T) *and* pointwise differentiability of the rank curve at $r=2$; no regularity needed for the Cauchy step | `tangent_vanishes` | 1 (`thm:stationary`) |
| The structural reason Step 1 works ($T(a,1)\equiv0$ for any generator/family/clock) | no_go.md Rem. 3.1 | PROVED (no hypotheses) | – | – |
| What Theorem 1 does **not** say: Construction A in its raw parameter is not differentiable at $r=2$ at all | no_go.md Rem. 3.2 | PROVED | – | 1 (`rem:nogo-kink`) |
| Family-plus-clock form of Theorem 1 | no_go.md Cor. 3.3 | PROVED, given (G1), (G2), (G3$'$), clock regular at the junction, differentiability at $r=2$ | – | 1 |
| Structure of the endpoint perturbations: $v=Dx$ unconditional; $u=C\ln x$ needs one of continuity / measurability / local boundedness / monotonicity / Baire property, and $\lambda,\mu\ne0$ to descend to $u_1,v_0$ | no_go.md Cor. 3.4 | PROVED | – | 1 |
| The Cauchy step is not needed for the no-go | no_go.md Rem. 3.5 | PROVED | – | – |
| The rank curve is stationary at $r=3$ **from the left** | no_go.md Cor. 3.6 | PROVED, but under restrictive extra hypotheses ($\Psi=\Phi$ with the same parametrization, $\lambda,\mu\ne0$, the Cauchy regularity) | – | 1 |
| Those hypotheses are restrictive and are **not** satisfied by raw-clock or external-clock Construction A — read before using Cor. 3.6 | no_go.md Rem. 3.7 | PROVED (negative) | – | 1 |
| Uniqueness of the generator, first strip | no_go.md Lem. 4.1 | PROVED, needs the stated hypothesis on $I$ | – | – |
| Uniqueness of the generator, second strip | no_go.md Lem. 4.3 | PROVED, **with its domain caveat** | – | – |
| No clock, no reparametrization freedom | no_go.md Prop. 4.5 | PROVED | – | – |
| Scale-free stationarity: any leading-order profile in *some* scale on each side, plus finite $\lambda',\mu'$ (strictly weaker than a regular clock) | no_go.md Prop. 4.6 | PROVED | – | – |
| What Prop. 4.6 buys, and the gap it leaves | no_go.md Rem. 4.7 | PROVED / OPEN (the gap) | – | – |
| Why not a seminorm on a compact rectangle | no_go.md Rem. 5.2 | PROVED | – | – |
| (F1) is a group; how much of it is used | no_go.md Rem. 5.4 | PROVED | – | – |
| The flow orbit solves $\dot\gamma=X(\gamma)$ | no_go.md Lem. 5.5 | PROVED | `RankFlow.orbit_hasDerivAt` | 1 |
| $H_2$ is not an equilibrium ($\mathcal S_1(H_2)=H_3\ne H_2$; witness $2^3=8\ne6$) | no_go.md Lem. 5.6 | PROVED | `RankFlow.H₃_ne_H₂` | 1 |
| Zero velocity does not imply equilibrium in general — the $(x^{1/3}+s)^3$ pathology | no_go.md Rem. 5.7 | PROVED (as a counterexample in $\mathbb R$); whether an analogue is realizable by a rank flow is OPEN | – | 1 (`rem:F4`) |
| Zero velocity $\Rightarrow$ equilibrium, **under (F4)** (Osgood/Lipschitz) | no_go.md Lem. 5.8 | PROVED | `eq_zero_of_locally_lipschitz`, `RankFlow.X_H₂_eq_zero`, `RankFlow.S_H₂_eq` | 1 |
| A Dini-derivative variant | no_go.md Rem. 5.9 | PROVED | – | – |
| **Theorem 2.** No rank flow exists | no_go.md Thm. 2 | PROVED, under (F1)–(F3), Osgood/Lipschitz (F4), $\mathcal O\subseteq H_2+E_w$, and (F5-i) *or* (F5-ii) | `RankFlow.no_rank_flow`, `RankFlow` (structure), `tangent_of_strips` | 1 (`thm:nogo`) |
| The same contradiction at rank 3 | no_go.md Cor. 5.10 | PROVED | – | – |
| A Banach-manifold version | no_go.md Rem. 5.11 | PROVED | – | 1 (`rem:F4`) |
| Case analysis in the extended rank speed | no_go.md Prop. 6.1 | PROVED | – | – |
| The two conditions ((T) and the extended rank speed) are genuinely different | no_go.md Prop. 6.3 | PROVED (corrected in referee round 1) | – | – |
| **Theorem 1 is FALSE without the scalar-action axiom**: explicit counterexample (one family, identity clock, $C^1$ at $r=2$, tangent $-\epsilon$ at $(1/2,1/2)$) | no_go.md §7(a) | PROVED | – | 1 (`prop:wobble-counterexample`) |
| Endpoint-degeneracy preservation for the affine pencil ($D1$–$D4'$, $2[r]2=4$) | checkpoint §22.1, restated in characterization.md / no_go.md preliminaries | PROVED | `degenerate_of_affine_combination`, `degenerate_of_affine_combination_smul`, `first_strip_degenerate`, `second_strip_degenerate`, `two_two_four` | 1 (`lem:degeneracy`, `cor:twotwo`) |

---

## 2. Wobble and the selection axioms

`theorems/wobble_selection.md`. $p$ = the $1$-periodic wobble of a second-strip continuation
$N$; $F_a(b):=\Phi(N(a,b))=b\Phi(a)+p(a,b)$; the axioms are (C) convexity, (K) Kneser-type
growth, (L) locus preservation, (S) scalar action, (M) monotonicity, (B) boundedness.

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| (M) must exclude the zeros of $\Phi$ — the restriction is not cosmetic | wobble_selection.md Rem. 0.4a | PROVED | – | – |
| Any two axioms that force $p\equiv0$ are logically equivalent on this class — stated once | wobble_selection.md Rem. 0.4 | PROVED | – | – |
| (B) is vacuous: a continuous $1$-periodic $p(a,\cdot)$ is automatically bounded | wobble_selection.md Rem. 0.5 | PROVED | – | – |
| A convex $1$-periodic function on an interval of length $>1$ is constant | wobble_selection.md Lem. 1.1 | PROVED | `periodic_convexOn_const` | 1 (`lem:sel-periodic`) |
| **Theorem A(1).** $F_a$ $\Phi$-convex (or concave) on an interval of length $>1$ $\Rightarrow p\equiv0$ — no sign condition on $\Phi(a)$, no continuity, no measurability, no growth condition | wobble_selection.md Thm. A | PROVED | `wobble_eq_zero_of_convexOn`, `theoremA_selection`, `theoremA_selection_concave` | 1 (`thm:bohr-mollerup`) |
| **Theorem A(2).** Length exactly $1$, closed, **plus differentiability of $F_a$ at one endpoint** $\Rightarrow p\equiv0$ | wobble_selection.md Thm. A | PROVED, with the endpoint-differentiability hypothesis | – | 1 |
| The statement in selection form (the canonical continuation is the unique $\Phi$-convex one) | wobble_selection.md Cor. A.1 | PROVED | – | 1 (`cor:sel-selection`) |
| Why this is the exact analogue of Bohr–Mollerup, and where it is easier | wobble_selection.md Rem. A.2 | PROVED (commentary) | – | 1 |
| Hypotheses that are *not* needed | wobble_selection.md Rem. A.3 | PROVED | – | 1 |
| Length $<1$ is not enough — a real-analytic family with $\ell\uparrow1$ | wobble_selection.md Prop. A.4 | PROVED | – | 1 (`prop:sharpness`) |
| Length exactly $1$ is not enough **without regularity** ($C^0$ witness) | wobble_selection.md Prop. A.5 | PROVED | `exists_nonzero_wobble_convexOn_Icc` | 1 (`prop:sharpness`) |
| Sharp form: among "convex on some interval of length $\ell$" hypotheses, $\ell>1$ is optimal and $\ell=1$ is not attained | wobble_selection.md Cor. A.6 | PROVED | – | 1 |
| The $C^2$ one-liner | wobble_selection.md Rem. A.7 | PROVED | – | 1 |
| Midpoint convexity alone is not enough (Hamel witness) | wobble_selection.md Prop. A.8 | PROVED | – | 1 (`prop:sharpness`) |
| …and what repairs it: measurability / local boundedness / continuity at a point | wobble_selection.md Prop. A.9 | PROVED | – | 1 (`prop:sharpness`) |
| The regularity caveat is not special to convexity — it also hits (S) | wobble_selection.md Rem. A.10 | PROVED | – | 1 |
| **Untransformed convexity is strictly weaker**: convexity of $N$ itself does not select ($\Phi=\ln$ counterexample, convex for *every* $a>0$) | wobble_selection.md Prop. B | PROVED | – | 1 (`prop:sharpness`) |
| The general principle, and where the untransformed axiom *does* work | wobble_selection.md Rem. B.1 | PROVED | – | – |
| Periodic continuation of the wobble to an entire $1$-periodic function | wobble_selection.md Lem. B.0 | PROVED | – | 1 (`thm:kneser`) |
| **Theorem B(1).** $p$ bounded on the closed strip $\Rightarrow p\equiv0$ (Liouville) | wobble_selection.md Thm. B | PROVED | – | 1 (`thm:kneser`) |
| **Theorem B(2).** Bounded on a **half**-strip $\Rightarrow p\equiv0$ — needs $p$ real-valued on $\mathbb R$ (automatic); **corrects** §9 Q3's lead note | wobble_selection.md Thm. B | PROVED | – | 1 (`thm:kneser`) |
| **Theorem B(3).** $\liminf M(y)e^{-2\pi|y|}=0\Rightarrow p\equiv0$; sharp, extremal $\sin2\pi b$ | wobble_selection.md Thm. B | PROVED | – | 1 (`thm:kneser`) |
| **Theorem B(4).** $M(y)=O(e^{2\pi|y|})\Rightarrow$ first harmonic only; identifies `no_go.md` §7(a)'s wobble as extremal | wobble_selection.md Thm. B | PROVED | – | 1 (`thm:kneser`) |
| Boundedness on $\mathbb R$ is useless; boundedness on a strip is not | wobble_selection.md Cor. B.1 | PROVED | – | 1 |
| Relation to Carlson's theorem | wobble_selection.md Rem. B.3 | CITED | – | 1 |
| (K) vs (C): different currencies; both force $p\equiv0$ | wobble_selection.md Rem. B.4 | PROVED | – | – |
| Construction A's generator on the locus | wobble_selection.md Lem. C.0 | PROVED | – | – |
| Structure of the locus $\mathcal L$: $\{b=1\}\cup\{(\ell(b),b)\}$ | wobble_selection.md Lem. C.1 | PROVED | – | 1 (`prop:locus-analytic`) |
| **(L) alone is not enough**: under $(\Lambda)$ an explicit $C^\infty$ counterexample satisfying (L), (M), (A), (B) | wobble_selection.md Prop. C.2 | PROVED, **conditional on $(\Lambda)$** ($\Phi(ab)=b\Phi(a)$ on the locus, i.e. $\Phi\in\operatorname{span}\{x,\ln x\}$) | – | 1 (`prop:locus-analytic`) |
| **(L) + real-analyticity in $a$ on all of $(0,\infty)$ $\Rightarrow p\equiv0$**; analyticity only near $a=1$ does **not** suffice | wobble_selection.md Prop. C.3 | PROVED, conditional on $(\Lambda)$ + Lem. C.1(3) | – | 1 (`prop:locus-analytic`) |
| The obstruction in Prop. C.2 is entirely a phenomenon of the locus geometry | wobble_selection.md Rem. C.4 | PROVED | – | – |
| What does **not** repair (L): monotonicity in $b$, real-analyticity in $b$, growth in $b$ | wobble_selection.md Rem. C.5 | PROVED (negative) | – | – |
| (S) in wobble coordinates | wobble_selection.md Prop. D.1 | PROVED | – | 1 (`thm:doubling`) |
| Scalar composition and its integer instances | wobble_selection.md Prop. D.2 | PROVED | – | 1 |
| **Theorem D.3.** The diagonal suffices: $p(a,2b)=2p(a,b)$ + $p$ bounded $\Rightarrow p\equiv0$ | wobble_selection.md Thm. D.3 | PROVED | `doubling_bounded_zero`, `doubling_pow` | 1 (`thm:doubling`) |
| The full scalar-action law restores `no_go.md` Theorem 1 | wobble_selection.md Cor. D.4 | PROVED | – | 1 (`thm:doubling`) |
| Why (S$_2$) needs boundedness and (C) does not | wobble_selection.md Rem. D.5 | PROVED | – | – |
| **Remark E.** The freedom propagates to strip 3 (Abel non-uniqueness; no exponent law at rank 3; Kneser-type normalization is the classical answer); Hooshmand's unit-interval convexity selects $\mathrm{uxp}$, **not** Kneser | wobble_selection.md §6, Rem. E–E.4 | PROVED / CITED (Hooshmand's hypotheses flagged *to verify*) | – | 1 (`rem:rank3`) |

---

## 3. Reading C and entire solutions of the one-strip equation

`theorems/reading_c_part1.md`, `reading_c.md`, `reading_c_round2.md`, `reading_c_numerics.md`,
`characterization_entire.md`, `characterization_entire_round2.md`.
$(E)$ is (F1) in the disc coordinate; $\zeta(z)=\tfrac{1+z^2}{2}$; $D$ is the transported
generator; $R$ the span-subtracted solution; $\mathcal S$ the Stokes obstruction.
**Reading C itself is OPEN**; what is proved is its exact shape.

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| The difference is the reflected function: $D\circ\zeta-D=D(-\,\cdot\,)$ | reading_c_part1.md Lem. 1 | PROVED | – | 1 (App. B) |
| The hypothesis controls $D\circ\zeta-D$ at the parabolic point, never $D$ itself | reading_c_part1.md Rem. 1.1 | PROVED (obstruction) | – | 1 |
| The cocycle $H$ and its propagation along $(1,\infty)$ | reading_c_part1.md Lem. 2 | PROVED, under (E) + (RC) | – | 1 |
| (RC) does **not** assert that $D$ is analytic at any point of $(1,\infty)$ | reading_c_part1.md Rem. 2.1 | PROVED (negative) | – | 1 |
| Reduction: Reading C is exactly a statement about the difference at the parabolic ray (three equivalent forms) | reading_c_part1.md Lem. 3 | PROVED | – | 1 (`prop:readingC-reduction`) |
| The Theorem 2 counterexamples of `characterization.md` fail Reading C | reading_c_part1.md Rem. 4 | PROVED, modulo `characterization.md` Prop. 2.5's numerical input | – | 1 |
| P1 — $\zeta(\mathbb D)\subset D(\tfrac12,\tfrac12)$; $z=1$ the only fixed point; $\zeta^n\to1$ loc. unif. (Denjoy–Wolff) | reading_c.md L1.1 | PROVED | – | 1 |
| P2 — exact parabolic normal form $f(u)=u-\tfrac{u^2}2$; Fatou coordinate $\alpha(u)=\tfrac2u+\ln u+h(u)$; $\tfrac2{u_n}=n+\ln n+C+o(1)$ | reading_c.md L1.2–L1.5 | PROVED | – | 1 |
| P3 — the Fatou coordinate is **even**: $\alpha(-z)=\alpha(z)$ | reading_c.md L1.6 | PROVED | – | 1 |
| P4 — $(E)\iff D=\tfrac12 D\circ\zeta+O$ with $O=\mathrm{odd}(D)$ free (the closed form of `characterization.md` Thm. 2's "odd coefficients are free") | reading_c.md L2.1 | PROVED | – | 1 |
| P5 — additive $1$-periodic freedom is **forbidden**: $D+\Pi\circ\alpha$ solves $(E)$ iff $\Pi\circ\alpha\equiv0$ | reading_c.md L3.1–L3.3 | PROVED | – | 1 |
| P6 — the true homogeneous freedom is multiplicative: $T\circ\zeta=2T$, $T_\star=2^\alpha$ a genuine non-zero example | reading_c.md L3.4 | PROVED | – | 1 |
| P7 — **Rigidity**: $T\circ\zeta=2T$ and $T$ bounded near $z=-1$ $\Rightarrow T\equiv0$; $T_\star$ is not analytic at $z=-1$ | reading_c.md L4.4, Cor. L4.5 | PROVED | – | 1 |
| P8 — **Representation**: under Reading C, $D=\sum_{n\ge0}2^{-n}O\circ\zeta^{\,n}$ loc. unif. — a Reading-C solution is determined by its odd part | reading_c.md Lem. L4.1, Thm. L4.3 | PROVED (numerically verified to $10^{-39}$) | – | 1 |
| P9 — under Reading C, $D(\zeta^N z)=D(-1)N+O(\log N)$ | reading_c.md Lem. L4.2 | PROVED | – | 1 |
| P10 — **Span subtraction**: $R:=D-g_0D_1-(2g_1-g_0)D_2$ solves $(E)$, satisfies Reading C, $R(-1)=R'(-1)=0$; Reading C $\iff$ every such $R$ vanishes | reading_c.md L5.1–L5.2 | PROVED | – | 1 |
| P11 — boundedness by backward iteration on bounded-$\operatorname{Im}\alpha$ sub-petals (repair supplied in review; **superseded by round 2 Q1**) | reading_c.md L5.3 | PROVED | – | – |
| P12 — modulo (C0): $R+\sum_{n\ge0}R\circ(-\zeta^{\,n})$ is bounded, $\zeta$-invariant, hence constant | reading_c.md L5.5 | PROVED **modulo (C0)** | – | 1 |
| P13 — there is no non-zero **entire** solution of $(E)$ | reading_c.md L5.6 (C2)(i) | PROVED | – | 1 |
| The forced singular part of $O$, bounded form | reading_c.md L5.4 | PARTIAL | – | – |
| The three remaining gaps (C0), (C1), (C2) | reading_c.md L5.6 | CONJECTURE / OPEN | – | 1 (`openp:readingC`) |
| Q1 — **uniform petal bound**: $\mathcal D_{\rm att}=-\sum_{n\ge0}\mathcal B_R\circ f^{\,n}$ converges and is bounded on the whole half-plane petal (replaces L5.3/P11) | reading_c_round2.md S1.2 | PROVED | – | 1 |
| Q2 — **exact split** $R(1-u)=\mathcal D_{\rm att}(u)+\Lambda(\alpha(u))$, $\Lambda$ entire and $1$-periodic | reading_c_round2.md S1.3 | PROVED | – | 1 |
| Q3 — (C0) $\iff\Lambda$ bounded $\iff\Lambda$ const $\iff L$ const | reading_c_round2.md S1.4 | PROVED | – | 1 |
| Q4 — the ray builds a canonically associated **repelling** solution $\mathcal D_{\rm rep}$ (not a continuation of $R$ unless (C0) holds) | reading_c_round2.md S1.5 | PROVED | – | 1 |
| Q5 — **(C1) $\iff$ (C1a) $\wedge$ (C1b)**, (C1a) $=$ (C0) global, (C1b) $=$ "$\mathcal S(\mathcal B_R)=0$" local/resurgent | reading_c_round2.md S2.1–S2.2 | PROVED | – | 1 |
| Q6 — $\mathcal S$ linear, $\ker\mathcal S=\{$analytic coboundaries$\}$, $\mathcal S(\mathcal B)=0\iff\widehat{\mathcal D}$ converges | reading_c_round2.md S3.1 | PROVED | – | 1 |
| Q7 — **$\mathcal S\not\equiv0$ on the ray-analytic class**, via the Fatou cocycle $\mathcal B_0$ | reading_c_round2.md S2.3 | PROVED (via the Fatou cocycle); **NUMERICAL** for the monomial family | – | 1 |
| Values of $\mathcal S$ on monomials: $\mathcal S(u^2)=0$ exactly; $j\ge2$ relations | reading_c_round2.md S3.2 | PROVED / NUMERICAL | – | – |
| Q8 — the self-reference closes into a tautology: $\Lambda$ is invisible to every local datum at $z=-1$ and along the ray | reading_c_round2.md S3.3 | PROVED | – | 1 |
| Cleanest formulation of Reading C | reading_c_round2.md S3.4 | PROVED | – | 1 |
| Q9 — all boundary growth of $R$ is odd and concentrated at $z=\pm1$ | reading_c_round2.md S3.5 | PROVED | – | 1 |
| Which $\mathcal B$ arise from disc solutions | reading_c_round2.md S3.6 | OPEN | – | – |
| Q11 — the route "$\mathcal D_{\rm rep}$ bounded $\Rightarrow$ (C0$'$)" is **empty** | reading_c_round2.md S4.1 | PROVED for the route; the generalisation ("no local datum can give (C0)") is HEURISTIC | – | – |
| Q10 — **tempered boundary growth $\Rightarrow$ (C0)**: $|R|\le C(1-|z|)^{-N}$ forces $\Lambda$ constant; a counterexample must grow like $\exp(c/|1-z|)$ | reading_c_round2.md S4.2 + Cor. | PROVED | – | 1 |
| Why that scale is exactly borderline and Phragmén–Lindelöf cannot be pushed | reading_c_round2.md S4.3 | PROVED | – | – |
| A boundary-value reformulation of (C0) | reading_c_round2.md S4.4 | PROVED | – | – |
| Taylor radius at $z_0=-1+\delta$; coefficient asymptotics (the constant in `characterization.md` Prop. 2.5(ii)); Fatou-coordinate fit; the singularity at $z=+1$ is not of span type; linear combinations do not cancel it | reading_c_numerics.md §1–§5 | NUMERICAL (all five sections) | – | – |
| A — the Taylor system of (F1) at $x=0$; free coefficients are exactly $c_1$ and **all** odd $c_{2j+1}$ | characterization_entire.md §1, Lem. 1.1, Prop. 1.2 | PROVED | – | – |
| B — the only **polynomial** solution is $\Phi=Ax$ | characterization_entire.md Prop. 2.1 | PROVED | – | – |
| C — **Main.** Every entire solution of exponential type $<\tau^\*=1.25643120862617\ldots$ (the positive root of $e^\tau=1+2\tau$) is $\Phi=Ax$; in particular every entire solution of order $<1$ | characterization_entire.md §0 C | PROVED | – | – |
| D — every entire solution satisfies $\Phi(x)=O(|x|)$ on the whole real axis; $\Phi-\Phi\circ\alpha$ extends holomorphically to $x=\infty$ | characterization_entire.md §0 D | PROVED | – | – |
| E — the eigenvalue-$1$ eigenspace of the transfer operator of $q(w)=w^2+\tfrac14$ is $\{0\}$; $\operatorname{spec}=\{2,0\}$ | characterization_entire.md §7.5 | PROVED | – | – |
| F — the generic formal solution is **divergent**: $|c_n|\asymp A\,n!\,\pi^{-n}/n$, Gevrey-$1$ | characterization_entire.md §0 F | PROVED | – | – |
| F$'$ — the divergence constant $A$ is linear, hence cancellable: tuning $p$ free odd coefficients moves the nearest Borel singularity to $\pm(2p+1)i\pi$ (tested $p\le3$) | characterization_entire.md §0 F$'$ | NUMERICAL | – | – |
| G — the descent-kernel criterion forces $c_j=0$ ($j\ge2$) for exponential type $<\tau_c$, with $\tau_c=2\pi$ to within $\approx1\%$ ($M\le600$) | characterization_entire.md §6 | NUMERICAL (the value $\tau_c=2\pi$); the implication is PROVED | – | – |
| H — entire solutions of order $1$ and type $\ge\tau^\*$, or of order $>1$ | characterization_entire.md §0 H | OPEN | – | – |
| I — the descent symbol $\lambda(s)=\frac{e^{-s}-1+s}{s}$; $\lambda(s)=1$ exactly on $2\pi i\mathbb Z\setminus\{0\}$; resolvent poles likewise | characterization_entire_round2.md Prop. 1.1 | PROVED (the prose deriving $2\pi$ from it is HEURISTIC) | – | – |
| J — **No-go**: no argument using only the triangle inequality on the descent plus the type-$\sigma$ bound can prove $c\equiv0$ beyond $\tau^\*$; route (R1) is impossible in that form | characterization_entire_round2.md §1.2 | PROVED | – | – |
| K — round 1's $f_3(M,\tau)$ table reproduced from an exact rational kernel with **arb** ball arithmetic at $M\in\{40,\dots,600\}$ | characterization_entire_round2.md §1.3 | PROVED (computer-assisted) | – | – |
| L — certified profile scan: $r^{(M)}(n)\le1098.1711$ over $464$ scanned $M\le599$, with a **slowly rising envelope** (round 1's "$\le933$, no trend" is false); the conditional theorem (bounded envelope $\Rightarrow$ type $<2\pi$ forces $Ax$) | characterization_entire_round2.md §1.3–§1.4 | PROVED (computer-assisted) for the scan + PROVED for the implication + **OPEN** for the boundedness hypothesis (K) | – | – |
| M — certified unconditional threshold is still $\tau_c=\tau^\*$; the extrapolated $2\pi$ remains NUMERICAL, but the same constant arises independently as $\operatorname{dist}(0,\{\lambda=1\})$ and as the first Stokes frequency | characterization_entire_round2.md §1.4 | PROVED / NUMERICAL | – | – |
| N — (T2): P–L in the half-planes returns exactly $h(\theta)\le\sigma|\sin\theta|$ (sharp); no orbit of $C$ joins $\mathbb R$ to $i\mathbb R$; $\cos(2\pi x)$ obstructs the translation model | characterization_entire_round2.md Props. 2.1, 2.2, §2.3–2.4 | PROVED (each item) / **OPEN** (the $o(|y|)$ estimate itself) | – | – |
| O — (T3): exact dictionary $x=2/(1-z)$, $(E)\equiv$ (F1), $F\equiv C$; the "factor 2" is $u=2/x$; the $2\pi$ of I, N and §6.3 are one constant | characterization_entire_round2.md §3.1, §3.3 | PROVED (dictionary) / NUMERICAL (the parity pattern of §3.2's $\pi$) | – | – |
| P — for entire $\Phi$: $\Phi=Ax\Rightarrow\mathcal S(\mathcal B_R)=0$ (**forward direction only**); the converse is OPEN; **(C2) is PROVED** for entire $\Phi$ | characterization_entire_round2.md Thm. 3.1, §3.4 | PROVED ($\Rightarrow$, and (C2)) / **OPEN** ($\Leftarrow$); round 1's monodromy argument for $\Leftarrow$ is **withdrawn** | – | – |
| The conjecture: every entire solution of $(E)$/(F1) is $Ax$ | characterization_entire_round2.md §3.5 | OPEN (conjecture) | – | – |

---

## 4. The deformed factorial and the deformed hierarchy

`theorems/deformed_factorial.md`, `theorems/deformed_hierarchy.md`.
$\mathfrak F_q$ = the deformed factorial; $\mathfrak F^{[k]}_q$ = its level-$k$ iterate;
(R)/(N) the recurrence and normalization; (C$_p$) = eventual $p$-convexity of the generator
coordinate; [MZ] = Marichal–Zenaïdi.

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| $\Phi_q$ is real-analytic, strictly increasing (the generator) | deformed_factorial.md Lem. 0.1 | PROVED | `Φ_strictMonoOn`, `Φ_injOn`, `Φ_eq_mul` | 2 (`def:Fq`) |
| $\mathfrak F_q(x)=W(\alpha\Gamma(x+1)e^{\alpha T(x)})/\alpha$; $\Phi_q(\mathfrak F_q x)=(1-q)T(x)+q\ln\Gamma(x+1)$ | deformed_factorial.md Def. 0.2 | PROVED | `F`, `T`, `F_pos`, `Φ_F`, `gamma_succ_pos` | 2 (`def:Fq`, `eq:Fq`) |
| Transport: solutions of (R) correspond to solutions of Krull's equation in the generator coordinate | deformed_factorial.md Lem. 1.1 | PROVED | – | 2 (`lem:transport`) |
| The closed form solves (K); the fold identity; $\mathfrak F_q(1)=1$, $\mathfrak F_q(3)=6$ for every $q$ | deformed_factorial.md Prop. 1.2 | PROVED | `F_succ`, `F_zero`, `fold`, `F_nat`, `F_one`, `F_three`, `Gamma_four` | 2 (`prop:closedform`) |
| Sandwich $\min(T,\Gamma(\cdot+1))\le\mathfrak F_q\le\max(T,\Gamma(\cdot+1))$ | deformed_factorial.md Prop. 1.3 | PROVED | `F_le_max`, `min_le_F`, `F_sandwich`, `F_key` | 2 (`prop:sandwich`) |
| The rank-invariant set is exactly $\{1,3\}$ (upgraded from the memo's grid scan) | deformed_factorial.md Prop. 1.4 | PROVED | `invariant_set`, `strictConvexOn_φ`, `φ_eq_iff`, `StrictConvexOn.not_eq_three` | 2 (`prop:invariant`) |
| Endpoint degenerations: $q\to1^-$ gives $\Gamma(\cdot+1)$, $q\to0^+$ gives $T$ — uniform on compacts; **fails on $(-1,0)$ as $q\to0$** | deformed_factorial.md Prop. 1.5 | PROVED | – | 2 (`prop:degen`) |
| Monotonicity in $q$: strictly $\nearrow$ on $(-1,1)\cup(3,\infty)$, $\searrow$ on $(1,3)$, constant on $\{1,3\}$; exact derivative (M) | deformed_factorial.md Prop. 1.6 | PROVED | – | 2 (`prop:monoq`) |
| The inhomogeneity: $\Delta g(n)\to1-q\ne0$, $\Delta^2g(n)\to0$; least order is $2$ | deformed_factorial.md Lem. 2.1 | PROVED | – | 2 |
| The closed-form solution on $(0,\infty)$ | deformed_factorial.md Lem. 2.2 | PROVED | – | 2 |
| Marichal–Zenaïdi Theorem 1.4 (the uniqueness engine) | deformed_factorial.md Thm. 3.1 | **CITED** | – | 2 |
| **Theorem F (deformed Bohr–Mollerup).** (R)+(N)+(C$_2$) $\Rightarrow\mathfrak F=\mathfrak F_q$, with a deformed Gauss limit; **no** regularity, monotonicity or measurability assumed | deformed_factorial.md Thm. F | PROVED, **modulo the CITED Thm. 3.1** | – | 2 (`thm:F`) |
| Existence is a linear combination of two catalogued [MZ] examples | deformed_factorial.md Rem. 3.2 | PROVED (attribution) | – | 2 |
| The two endpoints $q=1$ and $q\to0$ | deformed_factorial.md Cor. 3.3 | PROVED | – | 2 |
| The $p=1$ limit converges — to $q\ln\Gamma$, which is **not** a solution of (K) | deformed_factorial.md Rem. 3.4 | PROVED | – | 2 |
| **Proposition G (the convex impostor).** (C$_1$) and (C$_0$) do **not** select: explicit impostor for $0<\varepsilon<(1-q)/4\pi^2$ | deformed_factorial.md Prop. G | PROVED | `Fimp`, `Fimp_convexOn`, `Fimp_succ_sub`, `Fimp_one`, `Fimp_ne`, `gpart_convexOn` | 2 (`prop:G`) |
| $p=2$ is the least selecting order | deformed_factorial.md Cor. G.1 | PROVED | – | 2 (`cor:least-order`) |
| The admissible amplitude window is the deformation ($\varepsilon<(1-q)/4\pi^2$ closes at $q=1$) | deformed_factorial.md Rem. G.2 | PROVED | – | 2 |
| Prior art: the *phenomenon* is Moak's (Jackson's $\Gamma_q$, $q>1$); the witness is not | deformed_factorial.md Rem. G.3 | **CITED** (Moak 1980; MZ book Rem. 10.3) | – | 2 |
| The defect is periodic | deformed_factorial.md Lem. 5.1 | PROVED | `periodic_deriv` | 2 |
| **Proposition H (self-contained uniqueness in $C^3$).** $\operatorname{osc}p''\le q/(T-1)^2$; **no citation used** | deformed_factorial.md Prop. H | PROVED | `krull_unique`, `krull_defect_const`, `not_monotoneOn_of_periodic_add`, `eq_zero_of_deriv2_const` | 2 (`thm:F-selfcontained`) |
| Only the concave branch of the dichotomy is ever realized | deformed_factorial.md Rem. H.1 | PROVED | – | 2 |
| $C^2$ refinement with the exact constant $q/T^2$ | deformed_factorial.md Prop. H.3 | PROVED | `abs_sub_le_of_antitoneOn`, `exists_mem_Icc_periodic` | 2 |
| **Sharpness: one bounded interval never suffices** — (C$_2^{[T]}$) never selects; H(b) sharp up to $\pi$ | deformed_factorial.md Prop. H.4 | PROVED | – | 2 (`prop:H4`) |
| At rank 2 the particular solution is the wobble-free one | deformed_factorial.md Rem. H.5 | PROVED | – | – |
| **Theorem S (deformed Stirling).** $R(x)\in[-\kappa\frac{1+2\kappa\ln x}x,\,-\kappa(\frac{11}{12x}-\frac1{2x^2})]$ for $x\ge3$ — **not uniform in $q$** | deformed_factorial.md Thm. S | PROVED | – | 2 (`thm:stirling`) |
| Fork Lemma 1: $B_q=M_q$ exactly on $\{e_q\}\times(0,\infty)$ | deformed_factorial.md Prop. 7.1 | PROVED | – | 2 |
| Fork Lemma 2: $M^\Phi$ is associative $\iff\Phi=k\,\mathrm{id}$ | deformed_factorial.md Prop. 7.2 | PROVED | – | 2 (`prop:fork2`) |
| Where the ladder forks | deformed_factorial.md Cor. 7.3 | PROVED | – | 2 |
| The infinite fold converges $\iff\sum\Phi_q(a_n)$ does; $a_n\to e_q$ | deformed_factorial.md Prop. 7.4 | PROVED (generic) | – | 2 |
| The associative candidate is not the successor | deformed_factorial.md Rem. 7.5 | PROVED | – | 2 |
| **No fold-series converges**: the naive deformed exponential and zeta diverge for all $x>0$; $\mathfrak F_q(n)^{1/n}\to1$ | deformed_factorial.md Rem. 7.6 | PROVED | – | 2 (`rem:fold`) |
| Iterated triangular numbers $P_k=\binom{\cdot+k}{k+1}$; $\Delta^{k+1}P_k\equiv1$ | deformed_hierarchy.md Lem. 0.4 | PROVED (checked symbolically for $k\le3$) | – | 2 (`def:Fk`) |
| $\lambda$-calculus: $\Delta\lambda_m=x^m\ln x$ and the derivative formula | deformed_hierarchy.md Lem. 0.6(1)–(3) | PROVED, **modulo the standard analytic continuation of $\zeta(s,x)$** | – | 2 |
| $\lambda_1=(x-1)\ln\Gamma-\ln G$ (Lerch–Barnes) | deformed_hierarchy.md Lem. 0.6(4) | **CITED-unverified** + NUMERICAL; used nowhere essential | – | – |
| Closed form for the iterated log-gamma: $L_k=\sum_m c_{k,m}\lambda_m(\cdot+1)$, $\Delta^jL_k=L_{k-j}(\cdot+j)$ | deformed_hierarchy.md Thm. 0.7 | PROVED (checked symbolically and numerically for $k\le3$) | – | 2 |
| $e^{L_k}$ is the Barnes/Vignéras multiple gamma | deformed_hierarchy.md Rem. 0.8 | **CITED-unverified**; used nowhere | – | – |
| The inhomogeneity of $(\mathrm K_k)$: $\Delta^kg_k\to1-q\ne0$, $\Delta^{k+1}g_k\to0$; least $p$ is $k+1$ | deformed_hierarchy.md Lem. 1.1 | PROVED | – | 2 |
| Summation bound (restated after referee item 2) | deformed_hierarchy.md Lem. 2.1 | PROVED | – | – |
| Growth of the iterates | deformed_hierarchy.md Cor. 2.2 | PROVED | – | – |
| **Sign Lemma**: $\ell_k^{(j)}=(-1)^{k+j+1}(j-1)!\sum_N\binom N{k-1}(x+N)^{-j}$ for $j\ge k+1$ | deformed_hierarchy.md Lem. 2.3 | PROVED (verified to $30$ digits for $k\le3$) | – | 2 (`lem:sign`) |
| The two derivatives that decide everything: $f_k^{(k+1)}>1-q>0$, $f_k^{(k+2)}<0$, $\delta_k\sim q/x^2$ | deformed_hierarchy.md Cor. 2.4 | PROVED | – | 2 |
| **Theorem A (deformed Bohr–Mollerup at level $k$).** Order $k+1$ selects $\mathfrak F^{[k]}_q$; deformed Gauss limit; **no regularity assumed** | deformed_hierarchy.md Thm. A | PROVED, **modulo the CITED [MZ] Thm. 1.4 at $p=k+1$** | – | 2 (`thm:hierA`) |
| Which branch of the dichotomy occurs: never the convex one | deformed_hierarchy.md Rem. 3.1 | PROVED | – | 2 |
| The [MZ] limit at the *wrong* order $p=k$ converges, to a non-solution | deformed_hierarchy.md Rem. 3.2 | PROVED (checked $k=1,2$) | – | 2 (`rem:wrongorder`) |
| The defect is periodic at level $k$ | deformed_hierarchy.md Lem. 3.3 | PROVED | – | – |
| **Proposition C (self-contained uniqueness at level $k$).** Same conclusion for $f\in C^{k+2}$, quantitative; **no citation used** | deformed_hierarchy.md Prop. C | PROVED | – | 2 |
| One bounded window never suffices, at any level | deformed_hierarchy.md Prop. C.1 | PROVED | – | 2 |
| **Theorem B (the $k$-convex impostor).** Globally $k$-convex, window $\varepsilon\le(1-q)(2\pi)^{-(k+1)}$ | deformed_hierarchy.md Thm. B | PROVED | – | 2 (`thm:hierB`) |
| The least selecting order at level $k$ is $k+1$; every order $j\le k$ fails (eventual sense) | deformed_hierarchy.md Cor. B.1 | PROVED | – | 2 |
| The admissible amplitude window is the deformation, level by level | deformed_hierarchy.md Rem. B.2 | PROVED | – | 2 |
| For $j<k$ the impostor is only *eventually* $j$-convex — do not over-read B(4) | deformed_hierarchy.md Rem. B.3 | **NUMERICAL** (samples at $q=\tfrac12$, $k=2,3$) | – | 2 |
| The low derivatives of $\ell_k$ blow up: $\ell_k^{(i)}\to+\infty$ for $1\le i\le k$ | deformed_hierarchy.md Lem. D.0 | PROVED | – | 2 |
| **Theorem D (classical selection at order $k$).** At $q=1$, order $k$ selects and every order $j\le k-1$ fails | deformed_hierarchy.md Thm. D | PROVED, **modulo the CITED [MZ] Thm. 1.4 at $p=k$** | – | 2 (`thm:hierD`) |
| Prior art at $q=1$ (the $k=2$ case of Thm. D(a)) | deformed_hierarchy.md Rem. D.1 | **CITED-unverified** (page not opened) | – | – |
| **Theorem E.** The deformation shifts the least selecting order by exactly one at every level: $p^{\min}(k,q)=k+1$ on $[0,1)$, $=k$ at $q=1$ | deformed_hierarchy.md Thm. E | PROVED, **modulo the CITED [MZ] input** | – | 2 (`thm:hierE`) |
| Why the shift is exactly one, and not more | deformed_hierarchy.md Rem. E.1 | PROVED | – | 2 |
| Sandwich and $q$-invariance at every level ($q$-invariance $\iff P_k=e^{L_k}$) | deformed_hierarchy.md Prop. 6.1 | PROVED | – | 2 |
| The level-$2$ invariant set has exactly two points $\{1,x_2^\star\}$ | deformed_hierarchy.md Prop. 6.2 | PROVED for the count; $x_2^\star$ **NUMERICAL** | – | 2 (`rem:invariant2`) |
| Values of $\mathfrak F^{[2]}_q$; the level-3 point $x_3^\star$ | deformed_hierarchy.md §6.3–6.4 | **NUMERICAL** | – | – |

---

## 5. The third strip: Koenigs selection, convexity order, the super-root path, base-monotonicity

`theorems/third_strip.md`, `theorems/third_strip_order.md`, `theorems/super_root_path.md`,
`theorems/base_monotonicity.md`.
Regimes: (A) $e_q<a<a_+(q)$ attracting/orientation-preserving; (B) $a_-(q)<a<e_q$; (C) elsewhere.
$\psi_a$ = Koenigs function, $\lambda$ = multiplier, $L$ = fixed point, $T_q(a,h)$ = the regular
third-strip iterate, $\eta=\psi/\psi'$, $D=\partial_aV_a$, $m=\inf\eta'$.
**Everything below is confined to the regime named in its row.**

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| $f_{q,a}$ strictly monotone; convex for $a>e_q$; exact inverse | third_strip.md Lem. 1.1 | PROVED | – | – |
| Sign of the multiplier at a fixed point | third_strip.md Prop. 1.2 | PROVED | – | 1 (`prop:multiplier`) |
| $\lambda$ is a strictly increasing bijection in $a$ onto $(-\infty,1)$ (principal branch, $0<a<a_+(q)$) | third_strip.md Prop. 1.3 | PROVED | `a_plus`, `C_a_plus` | 1 (`thm:aplus`) |
| The regime map: $a_-(q)<e_q<1<a_+(q)$ | third_strip.md Cor. 1.4 | PROVED | – | 1 (`prop:fixedpoint`, `thm:aminus`, `prop:period-doubling`) |
| The basin $J$, and $1\in J$ | third_strip.md Lem. 2.1 | PROVED, **regime (A) only** | – | – |
| Koenigs linearization | third_strip.md Thm. 2.2 | **CITED** (classical); exact theorem numbers in Milnor / KCG flagged *to verify at source* | – | – |
| The Koenigs function on $J$: $\psi$ injective, $\psi(J)$ an open interval | third_strip.md Prop. 2.3 | PROVED | – | – |
| Definition of the regular third strip $T_q(a,h)$ | third_strip.md Def. 2.4 | (definition) | – | – |
| Exact $h$-domain; $h_{\min}=h_e-1$ | third_strip.md Prop. 2.5 | PROVED, (A), $a\ne1$ | – | – |
| $T_q$ solves (R3), is analytic and monotone | third_strip.md Prop. 2.6 | PROVED, (A) | – | – |
| **Theorem 3.1 (Koenigs–Bohr–Mollerup).** Convexity/concavity on an interval of length $>1$ **in the Koenigs coordinate** selects the regular iterate | third_strip.md Thm. 3.1 | PROVED, (A), $a\ne1$, $T$ continuous with values in $J\setminus\{L\}$ | – | 1 |
| Selection form, for the paper | third_strip.md Cor. 3.2 | PROVED | – | 1 |
| The excluded base $a=1$ is not cosmetic | third_strip.md Rem. 3.3 | PROVED | – | – |
| Honest calibration and prior art (the proof is three lines given Lem. 1.1) | third_strip.md Rem. 3.4 | PROVED / CITED | – | – |
| Holomorphic dependence of $\psi$ on complex $q$ | third_strip.md Lem. 4.2 | PROVED | – | – |
| Uniform convergence of the Koenigs functions | third_strip.md Thm. 4.3 | PROVED | – | – |
| **$q\to1$: $T_q\to$ Szekeres regular tetration, rate $O(1-q)$** on compacta of $(-1,\infty)$, $1<a<e^{1/e}$ | third_strip.md Thm. 4.5 | PROVED (the **rate** is proved; the implied constant is **not** explicit — Rem. 4.6) | – | – |
| $a_+(q)=1+\frac q{e(1-q)}+O(q^2)$, $e_q\to0^+$ as $q\to0^+$ | third_strip.md Prop. 5.1 | PROVED | – | 1 |
| The $q=0$ data for fixed $a\in(0,1)$ | third_strip.md Prop. 5.2 | PROVED | – | – |
| $q\to0$: $T_q(a,h)\to a^h$ pointwise, $0<a<1$ | third_strip.md Prop. 5.3 | **PARTIAL** — the missing estimate is named in Rem. 5.4 | – | – |
| Left tangent at $r=3$: $a^b(a^b-ab)$ | third_strip.md Prop. 6.1 | PROVED — uses `no_go.md` Cor. 3.6's tangent **formula** only, **not** its vanishing conclusion | – | – |
| Right tangent $\partial_qT_q|_{q=0}$ and the kink at $r=3$ | third_strip.md §6 | **NUMERICAL** (Richardson; existence of the derivative not proved) | – | – |
| Kink formula; convexity does not select in the natural coordinate; no Hooshmand analogue for $a>1$ | third_strip.md Prop. 7.1 | PROVED, (A) | – | – |
| Convexity/concavity of $T_q$ itself in $h$ | third_strip.md §7 | **NUMERICAL** | – | – |
| No real solution in regime (B) | third_strip.md Prop. 7.2 | PROVED, (B) | – | – |
| The phase and the $\cos^2$ identification | third_strip.md Prop. 7.3 | PROVED **given (W)** | – | – |
| Minimal-winding uniqueness | third_strip.md Prop. 7.4 | **PARTIAL** — needs holomorphy of the competitors and single-valuedness of $\psi^{-1}$ along the spiral | – | – |
| The periodic defect in the Koenigs coordinate (= third_strip.md Thm. 3.1(1) restated additively) | third_strip_order.md Lem. 1.1 | PROVED | – | – |
| The two natural coordinates differ by a unit shift, so they are one axiom | third_strip_order.md Lem. 1.2, Cor. 1.3 | PROVED | – | – |
| The leftmost unit interval, $a>1$ | third_strip_order.md Rem. 1.2a | PROVED | – | – |
| $T_q$ is the flow of $V=\ell\,\psi/\psi'$; $\eta\circ f=f'\eta$ | third_strip_order.md Prop. 2.1 | PROVED | – | – |
| Transport identity $T''=\eta(T)[u'^2\eta'(T)+u'']$ | third_strip_order.md Prop. 2.2 | PROVED | – | – |
| Koenigs convexity $\Rightarrow$ natural convexity — **one way only**, with slack | third_strip_order.md Cor. 2.3 | PROVED | – | – |
| Telescoping formula for $\eta'$ | third_strip_order.md Lem. 3.0 | PROVED | – | – |
| **$\eta'>1$ on $(0,L)$ and $T_q$ strictly concave on its whole domain, for $1<a<a_+(q)$** | third_strip_order.md Thm. 3.1 | PROVED (upgrades third_strip.md §7.1) | – | – |
| $\eta'<1$ on $(L,\infty)$; $T_q$ strictly convex on a half-line, $e_q<a<1$ | third_strip_order.md Prop. 3.2 | PROVED as stated | – | – |
| Convexity propagates forward, concavity backward | third_strip_order.md Lem. 3.3 | PROVED | – | – |
| $f'<\kappa<1$ and $\eta\to\infty$ for $a<1$ | third_strip_order.md Prop. 3.4(1) | PROVED | – | – |
| $\eta'$ decreases along backward orbits; increments summable | third_strip_order.md Prop. 3.4(2) | PROVED | – | – |
| $\eta'=R(\ln y)+o(1)$, $R$ periodic with $\operatorname{mean}R=\ln\kappa/\ln\lambda$, $m=\min R<\operatorname{mean}R$ | third_strip_order.md Prop. 3.4(3) | **NUMERICAL** | – | – |
| "$T_q$ convex on all of $\mathbb R$ for $e_q<a<1$; $\eta'\to\ln\kappa/\ln\lambda$" | third_strip_order.md Rem. 3.5–3.6 | **FALSE** — retracted; counterexample at $(q,a)=(0.99,0.999)$, **NUMERICAL**, reproduced independently | – | – |
| **Theorem 4.1 (the analytic impostor).** Window $\varepsilon_*=m\ell^2/4\pi\sqrt{\pi^2+m^2\ell^2}$ | third_strip_order.md Thm. 4.1 | PROVED **unconditionally for $1<a<a_+(q)$** (where $m\ge1$); for $e_q<a<1$ **CONDITIONAL on $m=\inf\eta'>0$** over an uncharacterised sub-region, and the hypothesis fails at $(0.99,0.999)$ | – | – |
| Simplified window when $m|\ell|\le\pi\sqrt3$ | third_strip_order.md Cor. 4.2 | PROVED | – | – |
| The window closes exactly at the parabolic boundary, like $(\ln\lambda)^2$ | third_strip_order.md Cor. 4.3 | PROVED | – | – |
| Honesty about the lower bound for $m$ | third_strip_order.md Rem. 4.4a | PROVED (caveat) | – | – |
| **Theorem 5.1. No finite convexity order selects** in either natural coordinate | third_strip_order.md Thm. 5.1 | PROVED, regime (A), $a\ne1$ | – | – |
| Regularity does not help: each impostor $T_\varepsilon$ is real-analytic | third_strip_order.md Cor. 5.2 | PROVED | – | – |
| **In the Koenigs coordinate the least selecting order is exactly $1$** (order $0$ fails there too) | third_strip_order.md Prop. 6.1 | PROVED | – | – |
| Szekeres at $q=1$: concave, with impostors, no order | third_strip_order.md §7.2 | PROVED | – | – |
| The order-$k$ window scales like $(|\ln\lambda|/2\pi)^{k+1}$; $\varepsilon_*$ sharp within $5\%$ in the saturation region | third_strip_order.md §5, §8 | **NUMERICAL** | – | – |
| $\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$ for integer $h$ ($N_n$ the $n$-fold nesting) | super_root_path.md Thm. 1.2 | PROVED | – | – |
| The $\infty$-th level: $W_\infty(T)=Te^{-T}$, $N_\infty(t)=-W(-t)$, $\mathrm{sroot}_\infty(y)=y^{1/y}$ | super_root_path.md Thm. 1.3 | PROVED | – | – |
| $\partial_aM_q(a,x)=x\Phi_q'(a)/\Phi_q'(y)$ | super_root_path.md Prop. 2.1 | PROVED | – | – |
| Integer heights are strictly ordered in the base — on the whole of $a>e_q$ (no Koenigs; applies at $a=2$) | super_root_path.md Prop. 2.2 | PROVED | – | – |
| Analytic dependence of the Koenigs data on the base | super_root_path.md Lem. 2.3 | PROVED | – | – |
| Transport of $R=\partial_aT_q$, and the **reduction of (A) to the unit window $h\in(0,1]$** | super_root_path.md Prop. 2.4 | PROVED | – | – |
| **Base-monotonicity is FALSE for $h<0$**, with the explicit $T_q(a,-1)=(1-q)/\Phi_q(a)$ | super_root_path.md Prop. 2.5 | PROVED (negative) | – | – |
| The generator criterion $R(h)=\int_0^hD\,E$: $D>0$ on the **forward orbit** $\Rightarrow$ base-monotonicity for $h>0$ | super_root_path.md Prop. 2.6 | PROVED | – | – |
| **$D$ is not positive on the whole basin** — a negative result | super_root_path.md Rem. 2.6a | PROVED at $q=1$; **NUMERICAL** in general | – | – |
| $D>0$ at the fixed point, in closed form | super_root_path.md Prop. 2.7 | PROVED | – | – |
| **Base-monotonicity for all real $h>0$** | super_root_path.md Thm. 2.8 | **NUMERICAL** for real $h\in(0,1)$, hence for all real $h>0$ (integer $h$ is proved: Prop. 2.2) | – | – |
| The fiber of $T_q(\cdot,h)$ | super_root_path.md Thm. 3.1 | PROVED where marked | – | – |
| The super-root path: $T_q(a,h)=y$ has a unique solution for $h>0$ | super_root_path.md Cor. 3.2 | PROVED **given Thm. 2.8** (i.e. conditional on a NUMERICAL statement) | – | – |
| $T_q\to L$ uniformly on compacts | super_root_path.md Prop. 3.3 | PROVED | – | – |
| Continuity of the path at $h=\infty$ | super_root_path.md Thm. 3.4 | PROVED **given Thm. 2.8** | – | – |
| $h=1$: the identity | super_root_path.md Prop. 4.1 | PROVED | – | – |
| $h=2$: the second-strip self-root | super_root_path.md Thm. 4.2 | PROVED | – | – |
| The path is *not* the height-$\tfrac12$ strip | super_root_path.md Rem. 4.2a | PROVED | – | – |
| $h=\infty$: $\mathrm{sroot}^{(q)}_\infty(y)=M_q(y,1/y)=W(\alpha y^{1/y}e^\alpha)/\alpha$ | super_root_path.md Thm. 4.3 | PROVED | – | – |
| **The deformed nesting**: $\ln\rightsquigarrow\Phi_q$, $\exp\rightsquigarrow\Phi_q^{-1}$, integer $h$ | super_root_path.md Thm. 4.5 | PROVED | – | – |
| The two endpoints re-derived from the nesting | super_root_path.md Cor. 4.6 | PROVED | – | – |
| Does the identification persist at intermediate $h$? — three separate claims, separated | super_root_path.md Rem. 4.7 | PROVED / OPEN (as marked there) | – | – |
| **Transcendence is not monotone in the height** | super_root_path.md Thm. 5.2 | PROVED **at $q=1$ for $h\in\{1,2,\infty\}$ only** | – | – |
| What changes at $q<1$ | super_root_path.md Rem. 5.3 | OPEN (see (O3)) | – | – |
| The $0$-th super-root fiber and its rank-$(2{+}q)$ shadow $M_q(a,0)=e_q$ | super_root_path.md Prop. 5.4 | PROVED (part (4) is **NUMERICAL**) | `M_zero` | – |
| The path is monotone in $h$ | super_root_path.md Rem. 6.1 | PROVED **given Thm. 2.8** | – | – |
| The base family is the pure translation family $H_\tau=Q+\tau$ in $s=\ln\Phi_q(y)$, with $s_0$ base-independent | base_monotonicity.md Prop. 2.2, Lem. 2.3 | PROVED | – | – |
| Transport of signs between the coordinates | base_monotonicity.md Lem. 2.4 | PROVED | – | – |
| Single-term transport identity $D(H(s))=Q'(s)D(s)-v'(H(s))$ | base_monotonicity.md Thm. 2.5 | PROVED | – | – |
| $v'<\ln\lambda<0$ on the whole forward orbit when $a>1$; and $v'>\ln\lambda$ (sometimes $>0$) on $\mathcal O_+$ when $a<1$ — the problem is genuinely one-sided | base_monotonicity.md Thm. 2.6 | PROVED | – | – |
| Forward-propagation criterion: for $1<a<a_+(q)$, $D\ge0$ on one fundamental domain $\Rightarrow$ $D>0$ on the whole forward orbit | base_monotonicity.md Cor. 2.7 | PROVED | – | – |
| The Abel cocycle and the **exact criterion**: (A) $\iff$ $A\circ\sigma$ stays strictly on one side of $A(s_0)$ (an equivalence; $D>0$ is sufficient, not necessary) | base_monotonicity.md Prop. 2.8 | PROVED | – | – |
| The fixed-point constants $D^\ast=\frac{-\ln\lambda}{1-\lambda}$, $v''(s^*)$, $D'(s^*)<0$ | base_monotonicity.md Lem. 3.1 | PROVED | – | – |
| The defect $\varepsilon$ and the series identity for $\delta$ | base_monotonicity.md Def. 3.2 | PROVED (the series identity) | – | – |
| Exact renormalised representation $D=D^\ast+v(\Xi_\infty-\Sigma)$ | base_monotonicity.md Thm. 3.3 | PROVED | – | – |
| **Theorem 4.1 — a genuine unconditional sub-window**: for each $q\in(0,1)$ there is $\epsilon_q>0$ with base-monotonicity for all real $h>0$ on $|a-1|<\epsilon_q$; $\epsilon_q$ is **non-effective** and collapses as $q\uparrow1$ | base_monotonicity.md Thm. 4.1 | PROVED | – | – |
| The upper half reduces to one scalar inequality (M), with sufficient forms (M$\uparrow$)/(M$\downarrow$) | base_monotonicity.md Thm. 4.2 | PROVED (the reduction) | – | – |
| Why this is a real reduction, and where it still stops | base_monotonicity.md Rem. 4.3 | PROVED (informal reading of PROVED statements) | – | – |
| (M) itself — $\min_{\mathcal O_+}D\ge0.866$, $D\ge D^\ast$ throughout the upper half, over a scan out to $t=10^{-6}$, $t=1-10^{-5}$ | base_monotonicity.md §5.1 | **NUMERICAL** | – | – |

---

## 6. Rank as a variable: velocity, rank inverse, self-roots, inverse structure, complex rank, stationary rigidity

`theorems/rank_velocity.md`, `theorems/inverse_structure.md`, `theorems/self_root.md`,
`theorems/complex_rank.md`, `theorems/stationary_rigidity.md`.
$\mathcal L_1=\{(a-1)(b-1)=1\}$; $\mathcal L_2^{\rm full}=\{a^b=ab,\ a,b>0\}$ (**both** branches
— see `DEFINITIONS.md`; `characterization.md` uses the $b>1$ half only, and item 5 below is
false for that version).

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| Branch decomposition of $\mathcal L_2$ (corrected) | rank_velocity.md Rem. 0.1 | PROVED | – | – |
| A genuine cross-file discrepancy in the $\mathcal L_2$ convention — flagged for the lead | rank_velocity.md Rem. 0.2 | PROVED (bookkeeping) | – | – |
| $q\mapsto A_q(a,b),M_q(a,b)$ real-analytic on $(0,1)$; unique solutions | rank_velocity.md Lem. 1.1 | PROVED | `A`, `M`, `A_pos`, `M_pos` | 1 (`thm:closedforms`) |
| First-strip velocity $\partial_qA_q=\frac{y-(a+b)}{q\Phi_q'(y)}=\frac{\ln(ab/y)}{(1-q)\Phi_q'(y)}$ (V1) | rank_velocity.md Thm. 1.2 | PROVED | – | – |
| Second-strip velocity $\partial_qM_q=\frac{y-ab}{q\Phi_q'(y)}=\frac{\ln(a^b/y)}{(1-q)\Phi_q'(y)}$ (V2) | rank_velocity.md Thm. 1.3 | PROVED | – | – |
| Endpoint reductions: $\ln\frac{ab}{a+b}$; $ab(ab-a-b)=L_u$; $(b-1)\ln a-\ln b=R_v$; $a^b(a^b-ab)$ | rank_velocity.md Prop. 1.6 | PROVED | – | – |
| **Stationary set $=$ degeneracy locus**: $\{\partial_qA_q=0\}=\mathcal L_1$, $\{\partial_qM_q=0\}=\mathcal L_2^{\rm full}$ | rank_velocity.md Thm. 2.1 | PROVED | – | – |
| $2[r]2=4$ structurally, on $[1,3]$, $C^1$ (constant) at $r=2$ | rank_velocity.md Cor. 2.3 | PROVED | `A_two_two`, `M_two_two`, `two_two_four` | 1 (`cor:twotwo`) |
| The flow picture | rank_velocity.md Cor. 2.4 | PROVED | – | – |
| $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ | rank_velocity.md Lem. 2.5 | PROVED | – | 1 |
| The mismatch $L_u\ne R_v$ in general, restated | rank_velocity.md Prop. 3.1 | PROVED | – | 1 |
| The corner closes exactly on the loci | rank_velocity.md Prop. 3.2 | PROVED | – | – |
| The no-go, restated | rank_velocity.md Cor. 3.3 | **CITED** (`no_go.md` Thm. 1) | – | 1 |
| **The sign is $q$-independent**: $\operatorname{sign}\partial_qA_q=\operatorname{sign}(ab-a-b)$, $\operatorname{sign}\partial_qM_q=\operatorname{sign}(a^b-ab)$ | rank_velocity.md Thm. 4.1 | PROVED | – | – |
| Strict monotonicity in $r$ on each strip | rank_velocity.md Cor. 4.2 | PROVED | – | – |
| The strict sandwich | rank_velocity.md Cor. 4.3 | PROVED | – | – |
| Four global shapes on $[1,3]$ ($\nearrow$, $\searrow$, V, $\Lambda$) | rank_velocity.md Cor. 4.4 | PROVED | – | – |
| $a_+(q)<e^{1/e}<2$ always | rank_velocity.md Obs. 5.0 | PROVED | `a_plus_pos`, `C_a_plus` | – |
| Third-strip velocity, Koenigs form (V3), gauge-invariant | rank_velocity.md Prop. 5.1, Thm. 5.2 | PROVED; **a formula, not a closed form** — NUMERICAL in practice (Rem. 5.3) | – | – |
| Integer-height recursion (V3$'$), elementary; $D_0=D_1=0$; $D_n\to\partial_qL$ | rank_velocity.md Prop. 5.4 | PROVED | – | – |
| Third-strip sign on the whole domain of `third_strip.md` Prop. 2.5 | rank_velocity.md §5.5 | PROVED | – | – |
| Integer-$h$ members of $\mathcal L_3$: roots of $a\uparrow\uparrow(h-1)=h$, one for every integer $h\ge2$, **all** with $a>e^{1/e}$ — regime (A) sees none of them | rank_velocity.md Lem. 5.6 | PROVED | – | – |
| Unified sign law $\operatorname{sign}\partial_q(a[k+q]b)=\operatorname{sign}(a[k+q]b-a[k]b)$ | rank_velocity.md §5.7 | PROVED **for $k=1,2$ only**; **NUMERICAL** for $k=3$; OPEN for $k\ge3$ | – | – |
| Rank inverse $\rho_i$: existence, uniqueness, domain $I_i$, real-analyticity, $\partial_n\rho_i=1/\text{velocity}$ | rank_velocity.md Thm. 6.2 | PROVED | – | 1 (`prop:rankinverse`) |
| The singular set of $\rho_i$ is exactly $\mathcal L_i$ | rank_velocity.md Thm. 6.3 | PROVED | – | – |
| Rational closed form $\rho_i=i+\frac P{P-Q}$; sharp domain criterion $PQ<0$; no branch condition | rank_velocity.md Thm. 6.4 | PROVED (the formula itself **CITED** from the checkpoint) | – | 1 |
| $\rho$ across the junction is not single-valued | rank_velocity.md Rem. 6.5 | PROVED | – | – |
| **$(X,A_q)$ is an abelian group for every $q\in(0,1]$**; none at $q=0$ | inverse_structure.md Thm. 1.1 | PROVED | `ι`, `ι_pos`, `Φ_ι`, `A_ι` (+ `A_comm`, `A_assoc`, `A_e`) | 1 (`prop:recurrence`) |
| Inverse $=$ the $(-1)$-st scalar multiple: $\iota_q(b)=M_q(b,-1)$ | inverse_structure.md Thm. 1.2 | PROVED | `ι_eq_M_neg_one` | 1 |
| Endpoints: $S_q\to$ **truncated** subtraction as $q\to0$; $=a/b$ at $q=1$ | inverse_structure.md Thm. 1.4 | PROVED (limits; **not** formalized) | – | – |
| Four cancellation laws | inverse_structure.md Thm. 2.1 | PROVED | `S_A_cancel`, `A_S_cancel`, `M_scalar_action`, `M_M_inv_cancel` | – |
| The scalar monoid; $m_0\equiv e_q$ is the non-invertible scalar | inverse_structure.md Cor. 2.2 | PROVED | `M_zero` | – |
| Both rank-$(2+q)$ inverses (the second needs $a\ne e_q$) | inverse_structure.md Prop. 2.3 | PROVED; second-slot inverse **not** formalized (side condition $\Phi_q a\ne0$) | – | – |
| **The pattern at $n=1+q$**: $S_q(a,b)=A_q(a,M_q(b,-1))$ | inverse_structure.md Thm. 2.4 | PROVED | `S`, `S_pos`, `Φ_S`, `S_eq_A_M_neg_one` | – |
| The correction term at $n=2+q$ in closed form: $T_q(b,-1)=(1-q)/\Phi_q(b)$ | inverse_structure.md Thm. 2.5 | PROVED | – | – |
| The two endpoint limits live on **disjoint** $b$-windows $(0,1)$ and $(1,e^{1/e})$ — no single base admits both | inverse_structure.md Rem. 2.5.1 | PROVED (repair) | – | – |
| The pattern at $n=2+q$: exact failure ($M_q(1,\cdot)$ of the true inverse; injective for $q<1$, collapsing at $q=1$) | inverse_structure.md Thm. 2.6 | PROVED; Thm. 2.6(3) **not** formalized | – | – |
| **No correction whatsoever fixes the second slot** | inverse_structure.md Thm. 2.7 | PROVED (a second-order statement; deliberately left informal in Lean) | – | – |
| The identity profile: one analytic arc $q\mapsto e_q=e^{-W(\alpha)}$ from $0$ to $1$, then constant | inverse_structure.md Thm. 3.2 | PROVED | `e`, `e_pos`, `Φ_e`, `A_e`, `S_self_eq_e` | 1 (`prop:identity`) |
| No rank-$0$ operation of either strip form; the wider $[0,1)$ gap is stated as **open**, not proved | inverse_structure.md Prop. 3.3 | PROVED (as stated) / OPEN (the wider gap) | – | – |
| Non-commutation of the base maps | inverse_structure.md Thm. 4.1 | PROVED | – | – |
| No common Koenigs coordinate | inverse_structure.md Thm. 4.2 | PROVED | – | – |
| The **affine** variant is NOT settled by Thm. 4.1 | inverse_structure.md Rem. 4.3 | **[ARGUED]**, not proved | – | – |
| Fixed points are strictly increasing in the base | inverse_structure.md Lem. 4.4 | PROVED | – | – |
| **No exponent law at rank $3+q$** | inverse_structure.md Thm. 4.5 | PROVED, **for the stated window only** (Thm. 4.5 for $e_q<a<1$ or heights $b<1$ is open, (O4)) | – | – |
| What does survive ($b=1$ or $c=1$) | inverse_structure.md Cor. 4.6 | PROVED | – | – |
| Read before quoting §4: what is proved and what is not | inverse_structure.md Rem. 4.8 | PROVED (caveat) | – | – |
| $W$ as a single **second**-strip operation of Construction A | inverse_structure.md Thm. 5.1 | PROVED | – | – |
| $W$ as a single **first**-strip operation | inverse_structure.md Thm. 5.2 | PROVED | – | – |
| $y e^y=x$ solved by one operation of Construction A | inverse_structure.md Cor. 5.3 | PROVED | `lambertW`, `lambertW_spec`, `eq_lambertW`, `lambertW_exp_mul`, `lambertW_strictMonoOn` | 1 (`thm:closedforms`) |
| **$\mathcal K_r=\mathcal E(W)$ for every $r\in(1,3]$** — the class does not stratify inside $(1,3]$ | inverse_structure.md Thm. 5.5 | PROVED (the one external input, "$W$ is not Liouvillian", is **CITED, verified** — Bronstein–Corless–Davenport–Jeffrey 2008) | – | – |
| Closure, and two open questions | inverse_structure.md Rem. 5.6 | OPEN | – | – |
| $\rho_{1+q}(n)=M_q(n,\tfrac12)=\frac1\alpha W(\alpha\sqrt n e^{\alpha n/2})$; a bijection $(0,\infty)\to(0,\infty)$ | self_root.md Thm. 1.1 | PROVED | – | – |
| Sandwich $\sqrt n<\rho_{1+q}(n)<n/2$ for $n>4$, reversed for $n<4$, $=2$ at $n=4$ | self_root.md Prop. 1.3 | PROVED | – | – |
| Asymptotics on strip 1 | self_root.md Cor. 1.4 | PROVED | – | – |
| $S_q=a\Phi_q(a)$ strictly convex; $a_q^\ast=W(2\alpha/e)/(2\alpha)$; $m_q$ | self_root.md Prop. 2.2 | PROVED | – | – |
| Exact domain $[n_q^{\min},\infty)$ with $0/1/2$ solutions per the table | self_root.md Thm. 2.3 | PROVED | – | – |
| The domain shrinks with $q$: $dn_q^{\min}/dq>0$, $0\nearrow e^{-1/e}$ | self_root.md Cor. 2.4 | PROVED | – | – |
| Exact reduction $ue^{u-\lambda/u}=\alpha$ | self_root.md Prop. 2.6.1 | PROVED | – | – |
| (2.5) is **not** an $r$-Lambert / rational-multiplier generalized-$W$ defining equation; $\lambda=0$ exactly at $n=e_q$ | self_root.md §2.6 | PROVED + CITED | – | – |
| A working series, not a closed form | self_root.md Rem. 2.6.2 | PROVED | – | – |
| $\frac d{dq}\rho_{1+q}(n)$, sign $=\operatorname{sign}(4-n)$ | self_root.md Thm. 3.1 | PROVED | – | – |
| $\frac d{dq}\rho_{2+q}(n)$; sandwich between $\sqrt n$ and $e^{W(\ln n)}$ | self_root.md Thm. 3.2 | PROVED | – | – |
| Invariant fibres: $\{4\}$ on strip 1, $\{1,4\}$ on strip 2 | self_root.md Rem. 3.3 | PROVED | – | – |
| $\rho_{2+q}(n)=\sqrt n-\tfrac\kappa4\ln n+O((\ln n)^2/\sqrt n)$ | self_root.md Thm. 4.1 | PROVED (the next two terms are **NUMERICAL**, Ref. 4.1$'$) | – | – |
| No $n\to0^+$ regime; square-root fold at $n_q^{\min}$ | self_root.md Thm. 4.2 | PROVED | – | – |
| **$2$ is the unique universal self-root and its $n$ is $4$**: $a[r]a=n$ for all $r\in[1,3]$ $\iff(a,n)=(2,4)$ | self_root.md Thm. 5.1 | PROVED | – | 1 |
| Sufficiency is machine-checked | self_root.md Cor. 5.3 | **CITED** | `A_two_two`, `M_two_two` | 1 |
| $T_q(2,2)=4$ for *every* interpolation obeying the recursion — extends Thm. 5.1 to $[1,4]$; **not** a numerical statement | self_root.md Thm. 5.4 | PROVED | – | – |
| The deformed power law $M_q(M_q(a,b),c)=M_q(a,bc)$ | self_root.md Prop. 6.1 | PROVED | `M_scalar_action` | – |
| The two partial inverses of $M_q$ | self_root.md Prop. 6.2 | PROVED | – | – |
| Root $=$ fractional "power", one rank down: $\rho_{1+q}=M_q(\cdot,\tfrac12)$ | self_root.md Cor. 6.3 | PROVED | – | – |
| The general shape, and exactly where it breaks ($T_q$ has no power law) | self_root.md Prop. 6.4 | PROVED | – | – |
| $\rho_{2+q}\ne T_q(\cdot,\tfrac12)$ | self_root.md Claim 6.5 | **NUMERICAL** — not a corollary of Prop. 6.4, and false at $q=0$ | – | – |
| The strip-3 self-root ($T_q(a,a)=n$), inside the attracting window only | self_root.md §7 | **NUMERICAL / OPEN** | – | – |
| Branch points of the Lambert argument: $z_A(q)=-\tfrac1e\iff q=q_k$; simple zero at $q=1$, essential singularity at $q=0$ | complex_rank.md Thm. 2.1 | PROVED | – | – |
| $M$-analogue $q^M_k$; one exceptional family $a^b=e^{ab-1}$, only for $b<1$ | complex_rank.md Cor. 2.2, Rem. 2.3 | PROVED | – | – |
| The real branch points: argument $\ge-1/e\iff(a-1)(b-1)\ge1$ | complex_rank.md Prop. 2.4 | PROVED | – | – |
| Accumulation rate $|q_k|\sim s/(2\pi|k|)$, $\arg q_k\to\mp\pi/2$ | complex_rank.md Thm. 2.5 | PROVED; the $W_k$ asymptotic is **CITED**, the rate confirmed **NUMERICALLY** | – | – |
| **$q=0$ is a regular point of the germ**: $q\mapsto A_q(a,b)$ holomorphic in a disc about $q=0$, radius $r_0\le s/4$ | complex_rank.md Thm. 2.6 | PROVED | – | – |
| No single Lambert branch represents the germ near $q=0$ | complex_rank.md Rem. 2.7 | **NUMERICAL** + PROVED | – | – |
| The wall, correctly stated: $0$ is a **non-isolated singular point of the complete analytic function**; no punctured-disc covering | complex_rank.md Thm. 2.8, Cor. 2.9 | PROVED | – | – |
| $q=0$ is **not** a natural boundary | complex_rank.md Cor. 2.9 | PROVED | – | – |
| On $\mathcal L_1$ the germ is the constant $C$, entire in $q$ | complex_rank.md Prop. 3.1 | PROVED | – | – |
| $D(a,b)$ is a Möbius image of the principal Lambert region | complex_rank.md Thm. 3.3 | PROVED | – | – |
| Shape: cusp at $q=0$, tip at $q^\ast=C/(C-1)$, inscribed disc | complex_rank.md Thm. 3.4 | PROVED; **extent NUMERICAL** | – | – |
| **$2[r]2=4$ for all real $r\in(1,\tfrac73)$** — continuation of $A_q$ past $r=2$, **not** $M_q$; $\equiv4$ as a germ for all $q$; the $r=7/3$ transition is $W_0\to W_{-1}$ | complex_rank.md Thm. 3.5, Rem. 3.6 | PROVED | `two_two_four` | 1 (`cor:twotwo`) |
| Off the locus ($p\ne s$) the germ is non-constant | complex_rank.md Rem. 3.7 | **OPEN** | – | – |
| Fold normal form of $W$ at $-1/e$; elementary monodromy | complex_rank.md Lem. 4.1, Cor. 4.2 | PROVED; equivalent to **CITED** Corless et al. 1996 eq. (4.22) | – | – |
| $\partial_\alpha z_A=0\iff\alpha=-1/s$, and $z_A=-1/e$ there $\iff(a,b)\in\mathcal L_1$ | complex_rank.md Lem. 4.3 | PROVED | – | – |
| **Local monodromy dichotomy**; winding-number (global) form | complex_rank.md Thm. 4.4, Thm. 4.5 | PROVED | – | – |
| The "loop about both" case | complex_rank.md Rem. 4.5a | PROVED **where an admissible $\Omega$ exists** (fails at $(10,10)$); true there anyway by **measurement** | – | – |
| $M$-analogue of the monodromy dichotomy: trivial $\iff$ on $\mathcal L_2$ in the **full** sense | complex_rank.md Cor. 4.6 | PROVED (widened in referee round 1) | – | – |
| Rank-monodromy is invisible exactly where the hyperoperation is rank-independent | complex_rank.md Rem. 4.7 | PROVED | – | – |
| The non-principal sheets and $q=1$ | complex_rank.md Rem. 4.8 | PROVED / **OPEN** (corrected in referee round 1) | – | – |
| Analyticity at the corner: $A$ holomorphic at $q=1$, $M$ at $q=0$ | complex_rank.md Thm. 5.1, Rem. 5.2 | PROVED | – | – |
| Taylor coefficients at the corner: $c_1=ab(ab-a-b)$, $d_1=(b-1)\ln a-\ln b$, and $c_2,d_2,c_3,d_3$ | complex_rank.md Thm. 5.3 | PROVED ($c_1,d_1$ **CITED**) | – | – |
| **$C^1$ at $r=2$ $\iff(a,b)\in\Gamma=\{L_u=R_v\}$** — a curve strictly containing $\{(2,2)\}$ | complex_rank.md Thm. 5.4 | PROVED; components **NUMERICAL** | – | – |
| **$C^2$ at exactly two points**: $(2,2)$ and $(0.363248758185884206674\ldots,1.296444894726698647287\ldots)$ | complex_rank.md Thm. 5.5, Thm. 5.6g (§5.4′) | criterion PROVED, **point count PROVED (computer-assisted)** | – | – |
| The second $C^2$ branch is the algebraic curve $3p^2-ps-4p+2=0$ | complex_rank.md Prop. 5.6a | PROVED (reduction) | – | – |
| "Exactly two": $g_+>0$ on $(\tfrac13,\infty)$, $g_-$ has exactly one zero — analytic tails (explicit thresholds $\tfrac18,3,\tfrac25,6$) + a $256$-bit `arb` certificate on the compact middles | complex_rank.md §5.4′ Lem. 5.6c–5.6e, Prop. 5.6f, Thm. 5.6g (supersedes Cor. 5.6b's scan) | **PROVED (computer-assisted)** | – | – |
| **$C^3\iff C^\omega\iff(a,b)=(2,2)$** | complex_rank.md Thm. 5.6 | PROVED (no numerical input) | – | – |
| $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ in $(a,b)$; `self_root.md`'s $\{(2,4)\}$ is the same fact in $(a,n)$ | complex_rank.md Thm. 5.7, Rem. 5.9 | **CITED** (`rank_velocity.md` Lem. 2.5) / PROVED | – | – |
| Corner-free $=\Gamma$; Theorem 1's conclusion is realised on $\{L_u=R_v=0\}=\mathcal L_1\cap\mathcal L_2$ | complex_rank.md Cor. 5.10 | PROVED, **given `no_go.md` Thm. 1 (CITED)** | – | – |
| No analytic bypass of the corner off $(2,2)$ | complex_rank.md Thm. 5.11 | PROVED | – | – |
| The rank axis is a $C^0$ chain of analytic arcs | complex_rank.md Cor. 5.12 | PROVED (the $C^2$ point count inherits **PROVED (computer-assisted)**, §5.4′) | – | – |
| General-path rank velocity, both strips | stationary_rigidity.md Thm. 1.1 | PROVED | – | – |
| $\mathcal L_1$-preservation $\iff\Phi_t\in\mathcal S_1$ $\Rightarrow\mathcal L_1\subseteq\mathcal Z_t$ | stationary_rigidity.md Prop. 1.3 | PROVED | – | – |
| **Cauchy-defect form**: $\mathcal Z_t$ is the **additivity locus** of $w_t=u_t\circ\Phi_t^{-1}$ | stationary_rigidity.md Thm. 1.5 | PROVED | – | – |
| Three equivalent forms of the concavity hypothesis | stationary_rigidity.md Lem. 2.0 | PROVED | – | – |
| Under strict concavity, $\mathcal E(w)$ is a single $C^1$ graph over $(\sigma^*,\infty)\sqcup(-\infty,\sigma^{**})$ | stationary_rigidity.md Thm. 2.1 | PROVED | – | – |
| End identity $\Phi(1)=\lim_{x\to\infty}\Phi'(x)$ for solutions of (F1) — and of (F2) | stationary_rigidity.md Lem. 2.3, Lem. 4.3 | PROVED | – | – |
| Exactness criterion: $\mathcal Z_t=\mathcal L_1\iff$ (E$\infty$) $\wedge$ (E0) | stationary_rigidity.md Thm. 2.4 | PROVED | – | – |
| (E$\infty$) is automatic whenever $\Phi_t',u_t'$ converge at $\infty$ | stationary_rigidity.md Cor. 2.5 | PROVED | – | – |
| Construction A, strip 1 — re-derivation of `rank_velocity.md` Thm. 2.1 | stationary_rigidity.md Cor. 2.6 | PROVED | – | – |
| Every $\Theta\in C_c^\infty((0,1))$ solves (F1) **and** (F2) exactly | stationary_rigidity.md Obs. 3.1 | PROVED | – | – |
| **The locus-based rigidity conjecture is FALSE**: explicit $C^\infty$ non-pencil family with $\mathcal Z_t=\mathcal L_1$ exactly, for every $t$ | stationary_rigidity.md Thm. 3.3 | PROVED | – | – |
| The closed forms of $E_\pm$, and why the bump cannot create a zero (with $\sim10^3\times$ headroom) | stationary_rigidity.md Rem. 3.3$'$ | PROVED | – | – |
| Exactly what Thm. 3.3 does and does not show | stationary_rigidity.md Rem. 3.4 | PROVED (caveat) | – | – |
| The wobble mechanism: $\Theta'\not\to0$ and $\mathcal A(t)\ne0$ $\Rightarrow$ $\omega_t$ non-monotone | stationary_rigidity.md Prop. 3.5 | PROVED for the criterion; **NUMERICAL** for Family I ($\ge75$ extra stationary points per slice at $t=0.35,0.45,0.55$) | – | – |
| A sufficient condition for infinitely many extra stationary points | stationary_rigidity.md Prop. 3.7 | PROVED | – | – |
| Strip 2: the stationary set is the **homogeneity locus** | stationary_rigidity.md Thm. 4.1 | PROVED | – | – |
| Both halves of $\mathcal L_2^{\rm full}$ impose the same condition on $\Phi$ | stationary_rigidity.md Lem. 4.2 | PROVED | – | – |
| Strip-2 structure and exactness (roots **with multiplicity**) | stationary_rigidity.md Thm. 4.4 | PROVED | – | – |
| The strip-2 exactness hypothesis is redundant once both loci are preserved | stationary_rigidity.md Cor. 4.5 | PROVED | – | – |
| Construction A, strip 2, in closed form: $T>0\iff r<\Phi_q(e)$ | stationary_rigidity.md Cor. 4.6 | PROVED | – | – |
| **The answer to the card**: (R) does not upgrade the rigidity conjecture | stationary_rigidity.md Thm. 6.1 | PROVED | – | – |
| **(R) does not upgrade Reading B either** — a Reading-B (real-analytic on $(1,\infty)$) counterexample family; $C_1=3.991441$, $C_2=7.974351$ | stationary_rigidity.md Thm. 6.2 | PROVED **on $[1,\infty)^2$** | – | – |
| The counterexample can be taken real-analytic on $(1,\infty)$ on all of $X^2$ (Whitney–Seeley) — closes the previous (O1) | stationary_rigidity.md Thm. 6.2$'$ | PROVED | – | – |
| What 6.2$'$ costs and what it buys | stationary_rigidity.md Rem. 6.3 | PROVED | – | – |

---

## 7. The transcendence ladder

`theorems/third_superroot_transcendence.md` (with `theorems/super_root_path.md` §5 and
`theorems/inverse_structure.md` §5 as its neighbours).
$N_n$ = the $n$-fold nesting $N_n(t)=te^{N_{n-1}(t)}$; $W_n=N_n^{-1}$; $\mathcal E$ = elementary
(Liouville); $\mathcal E(W)$ = the $W$-elementary tower; $\mathfrak C_n$ = Ritt chains of length $n$;
$\ell(h)$ = the rung of the height-$h$ super-root.

| Statement | Source | Label | Lean | Paper |
|---|---|---|---|---|
| Ritt's theorem on elementary functions of one complex variable | third_superroot_transcendence.md Thm. 1.2 | **CITED — read at source** | – | – |
| $\mathfrak C_n$ is closed under compositional inverse | third_superroot_transcendence.md Lem. 1.3 | PROVED | – | – |
| $P_n(t):=\ln N_n(e^t)$ satisfies $P_n=t+e^{P_{n-1}}$ | third_superroot_transcendence.md Cor. 1.4 | PROVED | – | – |
| Reduction of the chain question to $P_n$ | third_superroot_transcendence.md Thm. 1.5 | PROVED, **given Thm. 1.2 (CITED)** | – | – |
| Chain length bounds autonomous order: $F\in\mathfrak C_n\Rightarrow$ autonomous ADE of order $\le n+1$ | third_superroot_transcendence.md Thm. 1.6 | PROVED | – | – |
| $\operatorname{trdeg}\mathbb C\langle N_1\rangle=2$, $\operatorname{trdeg}\mathbb C\langle N_2\rangle=3$ | third_superroot_transcendence.md Thm. 1.7 | PROVED **for $n\le2$**; upper bound only for all $n$ (the value $n+1$ is OPEN for $n\ge3$) | – | – |
| $N_1\notin\mathfrak C_0$ and $N_2\notin\mathfrak C_1$ | third_superroot_transcendence.md Cor. 1.8 | PROVED | – | – |
| Kolchin–Ostrowski | third_superroot_transcendence.md Thm. KO | **CITED — read at source** | – | – |
| $h$ algebraic over $\mathbb C(t)$ and $e^h$ algebraic $\Rightarrow$ $h$ constant (Rosenlicht's residue argument) | third_superroot_transcendence.md Lem. 1.8b | PROVED (**CITED**, Rosenlicht p. 22) | – | – |
| $N_1(t)=te^t\notin\mathfrak C_1$ | third_superroot_transcendence.md Thm. 1.9 | PROVED, **modulo Theorem KO (CITED)** | – | – |
| $N_n\notin\mathfrak C_1$ with a $\log$ last step, for every $n$ | third_superroot_transcendence.md Thm. 1.9$'$ | PROVED | – | – |
| The $\gamma=\exp$ half does **not** close this way | third_superroot_transcendence.md Rem. 1.9.1 | PROVED (limitation) | – | – |
| $N_n\notin\mathfrak C$ for every $n\ge1$: no Ritt chain of any length | third_superroot_transcendence.md Thm. 1.10 | PROVED | – | – |
| Dominance lemma for integer exponent vectors | third_superroot_transcendence.md Lem. 2.0 | PROVED | – | – |
| $t,e^t,e^{te^t},\dots,e^{N_{n-1}(t)}$ are algebraically independent over $\mathbb C$ — by elementary dominance, **no appeal to Ax** | third_superroot_transcendence.md Thm. 2.1 | PROVED | – | – |
| The exact first-order system for $W_n$ | third_superroot_transcendence.md Prop. 2.2 | PROVED (verified numerically to 40 dps; 80 dps by the referee) | – | – |
| Two-logarithm form for $n=2$: $ye^y=\ln x-\ln y$ | third_superroot_transcendence.md Cor. 2.3 | PROVED | – | – |
| For every $n\ge2$, $W_n$ satisfies **no** first-order algebraic ODE over $\mathbb C(x)$ | third_superroot_transcendence.md Thm. 2.4 | PROVED | – | – |
| $W_2$ has differential order exactly $2$, with an explicit ADE | third_superroot_transcendence.md Thm. 2.5 | PROVED (verified numerically) | – | – |
| Rosenlicht 1969 p. 21 Definition and Proposition, verbatim | third_superroot_transcendence.md §2.5 | **CITED — read at source** | – | – |
| **Headline. For every $n\ge1$, $W_n$ lies in no Liouvillian extension of $\mathbb C(x)$** | third_superroot_transcendence.md Thm. 2.7 | PROVED (Rosenlicht 1969, **CITED, read at source**) | – | – |
| $W_n\notin\mathcal E$ for every $n\ge1$ | third_superroot_transcendence.md Cor. 2.8 | PROVED | – | – |
| $N_n$ is not a Ritt chain; $\ell(h)\ne0$ for every finite $h\ge2$ | third_superroot_transcendence.md Cor. 2.9 | PROVED | – | – |
| What Thms. 2.4/2.5 are now for (no longer an obstruction) | third_superroot_transcendence.md Rem. 2.10 | PROVED (commentary) | – | – |
| $\mathcal E(W)$ as a differential-field tower; a $W$-step supplies its own exponential | third_superroot_transcendence.md Def. 3.1, Prop. 3.2 | PROVED | – | – |
| **Single-$W$ reduction**: $W_2$ is **not** $W$ of an elementary function | third_superroot_transcendence.md Thm. 3.4 | PROVED (unconditional, given Cor. 2.8) | – | – |
| Why the same trick gives nothing for $\mathcal E(W)$ | third_superroot_transcendence.md Rem. 3.4.1 | PROVED (limitation) | – | – |
| The exact fixed-point relation for $x>1$ | third_superroot_transcendence.md Prop. 3.5 | PROVED | – | – |
| Problem 3.6 — a Rosenlicht/Singer-type normal form for $W$-elementary towers | third_superroot_transcendence.md §3 | **OPEN** | – | – |
| **Only the $W$-steps can carry $W_n$**: in any $W$-elementary tower containing $W_n$, $W_n$ is algebraic over the field at the last $W$-step | third_superroot_transcendence.md Prop. 3.7 | PROVED | – | – |
| Uniform statements in $n$ (Thm. 4.1 items 0, 1, 2, 4) | third_superroot_transcendence.md Thm. 4.1 | PROVED for all $n$ in range | – | – |
| The $n$-dependent floors (autonomous order $=n$, chain length $\ge n$) | third_superroot_transcendence.md Rem. 4.2 | **OPEN** | – | – |
| $\ell(3)\ge1$: $\mathrm{sroot}_3\notin\mathcal E$ | third_superroot_transcendence.md Cor. 4.2b | PROVED | – | – |
| The cheap route to $\ell(3)=1$ is provably unavailable | third_superroot_transcendence.md Cor. 4.3 | PROVED | – | – |
| A proved structural separation between $h=2$ and $h=3$: $W_1$ satisfies a first-order ADE, $W_2$ does not | third_superroot_transcendence.md Cor. 4.4 | PROVED | – | – |
| Rung (C): $W_2\notin\mathcal E(W)$ — i.e. $\ell(3)\ge2$ | third_superroot_transcendence.md §5.2 | **OPEN** (the only open rung) | – | – |
| Round 1's summary "the third super-root is not harder than the second for a reason anyone has proved" | third_superroot_transcendence.md §5.2 | **[withdrawn]** — false; rested on a claim about Rosenlicht made without reading it | – | – |
| Transcendence is not monotone in the height (the $h\in\{1,2,\infty\}$ column at $q=1$) | super_root_path.md Thm. 5.2 | PROVED **at $q=1$, for $h\in\{1,2,\infty\}$ only** | – | – |
| Theorem 2.7 of `third_superroot_transcendence.md` restated in the super-root-path language | super_root_path.md §5 | PROVED (cross-reference) | – | – |
| $\mathcal K_r=\mathcal E(W)$ for every $r\in(1,3]$ | inverse_structure.md Thm. 5.5 | PROVED | – | – |


## Addendum 2026-08-27 (round: region / W₂ / parabolic / pentation / higher loci)

| Statement | File & label | Status | Lean | Paper |
|---|---|---|---|---|
| $W_2\notin\mathcal E(W)$; $\ell(3)\ge2$; $\mathrm{sroot}_3\notin\mathcal K_3$ (supersedes the OPEN rung (C) row above) | W2_in_EW.md Thm. 3.3 | **PROVED (unconditional)**; absolute Ax [CITED at secondary source] | – | – |
| $W_2$ not algebraic over $F(W(g))$ for any elementary $F$, $g$ ("smallest open case" closed) | W2_in_EW.md Cor. 3.3.2 | PROVED | – | – |
| Rosenlicht's Proposition cannot be relaxed to admit $W$-steps (explicit counterexample) | W2_in_EW.md Thm. 1.7 | PROVED | – | – |
| Growth cannot separate $W_2$ from $W(\ln x)$ (first difference $-\ln\ln\ln x/\ln x$) | W2_in_EW.md Cor. 2.4.1 | PROVED | – | – |
| $\operatorname{sign}(T_q(a,h)-a^h)$: $0$ at $h\in\{0,1\}$, $+$ on $(0,1)$, $-$ elsewhere, all $q\in(0,1]$, $1<a<a_+(q)$ | higher_strip_locus.md Thm. A.6 | PROVED | – | – |
| Classical: $a\uparrow\uparrow h>a^h$ on $(0,1)$, $<$ on $(-1,0)\cup(1,\infty)$, $1<a<e^{1/e}$ | higher_strip_locus.md Cor. A.6.1 | PROVED | – | – |
| $\mathcal L_3\cap\{1<a<a_+(q)\}=\{h=0\}\cup\{h=1\}$; stationary set $=\mathcal L_3$ on regime A $\times\mathbb N_0$ | higher_strip_locus.md Thm. A.7, A.11(1) | PROVED | – | – |
| At fixed $a\ne1$ the third strip's $q$-interval reaches at most one classical endpoint | higher_strip_locus.md Thm. A.1 | PROVED | – | – |
| Endpoint agreement $\not\Rightarrow$ stationarity for Koenigs families | higher_strip_locus.md Prop. A.3 | PROVED (counterexample) | – | – |
| Real-height sign law at $k=3$ reduces to single crossing of $\partial_q\Upsilon$ (A.10) | higher_strip_locus.md Thm. A.9′ | PROVED reduction; (A.10) NUMERICAL | – | – |
| $\mathcal L_4\cap\mathcal W_4=\{y=0,1\}$; $k=4$ sign law | higher_strip_locus.md §B | NUMERICAL | – | – |
| Fourth strip $T^{(4)}_q$ is a sigmoid, not concave; concave exactly on $(y^*,\infty)$ | pentation_concavity.md Thm. 2.1, Prop. 3.1 | PROVED (retracts tetration_derivatives.md Rem. C.5a's [OPEN] as posed) | – | – |
| Koenigs function of an increasing concave map is concave | pentation_concavity.md Thm. 4.1 | PROVED | – | – |
| Beyond $a_+(q)$: fixed points of $M_q(a,\cdot)$ are the classical ones for base $e^{C_q(a)}$; $f_0(L)=L\iff r(q,a)<1$; GO region $\{r<1\}$, $q_c=0.434015$ | research/feasibility_parabolic.md §1, Prop. 1.5, §6 | PROVED / feasibility | – | – |
| $T_q(a,h)\to T_{a_+}(h)$ at first order in $a_+-a$; parabolic modulus $\beta=\tfrac13+\tfrac43\alpha_q e$ | research/feasibility_parabolic.md §3 | NUMERICAL / PROVED (jet) | – | – |
| $\partial_aT_q(a,h)>0$ for all real $h>0$ on the region $q\in[0.3,0.96]$, $L\in[1.02,1.85]$ ($D\ge0.7$ on the fundamental domain, $D\ge0.075132$ on $\mathcal O_+$); 10 804 leaves, 400 bits, 3 009 s | base_monotonicity_region.md Thm. 4.1 / Cor. 4.2 | **PROVED (computer-assisted)** — **not yet refereed** (round wound down 2026-08-27) | – | – |
