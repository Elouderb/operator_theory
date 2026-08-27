# Feasibility: complex rank $a[c+di]b$ — analytic continuation of Construction A in $q$, Lambert-W branches, and hyperoperation monodromy

**Card:** 946b86ef · **Date:** 2026-08-26 · **Author:** opus-complexrank
**Scripts:** `scratch/complex_rank_domain.py`, `scratch/complex_rank_monodromy.py`, `scratch/complex_rank_corner.py`, `scratch/complex_rank_figures.py` (run with `.venv/bin/python`)
**Figure:** `research/figures/complex_rank_D22.png`
**Labels:** **[PROVED]** / **[NUMERICAL]** / **[OPEN]**

---

## 0. Verdict first

**GO.** There is a real theorem here, and it is better than the one the card asked for. The domain
question (1) has a complete, explicit, provable answer. The monodromy question (2)–(3) has an answer
that is *not* the expected one and is the most interesting thing in the memo:

> **The rank-monodromy of Construction A is trivial exactly on the degeneracy loci.**

Question (4) is settled negatively by a one-line identity-theorem argument, after correcting a
plausible-but-false intermediate claim (§5). Candidate theorem statement in §7.

| # | Statement | Label |
|---|---|---|
| T1 | For $(a,b)\in\mathcal L_1$ with $C=a+b=ab$: the maximal domain of the principal continuation of $q\mapsto A_q(a,b)$ containing $(0,1)$ is $D(a,b)=\{q:\,C(1-q)/q\in\mathcal R_0\}$, the Möbius image of the principal Lambert region $\mathcal R_0=\operatorname{ran}W_0$; and $A_q(a,b)\equiv C$ on it | **[PROVED]** |
| T2 | $D(2,2)$ is a cusped teardrop: cusp at $q=0$, tip at $q^\*=4/3$, inscribed in the disk $\lvert q-\tfrac23\rvert<\tfrac23$ which it touches at both ends. Real trace exactly $q\in(0,4/3)$, i.e. rank $r\in(1,7/3)$ | **[PROVED]** + **[NUMERICAL]** |
| T3 | Branch points of $q\mapsto A_q(a,b)$ are exactly $q_k=\dfrac{s}{s+W_k(-s/(ep))}$, $k\in\mathbb Z$ ($s=a+b$, $p=ab$); of $q\mapsto M_q(a,b)$, exactly $q_k=\dfrac{ab}{ab+W_k(-ab/(e\,a^{b}))}$ | **[PROVED]** |
| T4 | $z_A'(q)=0$ at a branch point $\iff p=s \iff (a,b)\in\mathcal L_1$; likewise $z_M'=0 \iff a^b=ab \iff (a,b)\in\mathcal L_2$ | **[PROVED]** |
| T5 | **Monodromy dichotomy.** On the locus the two real branch points coalesce at $q^\*=C/(C-1)$, the $q$-loop winds *twice* around $-1/e$, and the monodromy is **trivial** — the value returns. Off the locus they split into two simple points, each with $\mathbb Z/2$ monodromy $W_0\leftrightarrow W_{-1}$ — the value does **not** return; a loop around both does | **[NUMERICAL]**, proof sketched in §4.3 |
| T6 | $q^\*=C/(C-1)$ is exactly the $q$ at which the degenerate value $C$ becomes the *critical point* of $\Phi_q$: $-1/\alpha(q^\*)=C$. For $q>q^\*$ (rank $r>1+q^\*$) $\Phi_q$ is no longer injective on $(0,\infty)$ and $A_q(a,b)$ leaves $\mathbb R$ | **[PROVED]** |
| T7 | $\lvert q_k\rvert\sim s/(2\pi\lvert k\rvert)\to0$: branch points accumulate at $q=0$. Rank $r=1$ is a **non-isolated** singularity (essential singularity of $z(q)$), and the global monodromy group is infinite | **[NUMERICAL]**, elementary from $W_k\sim\ln+2\pi ik$ |
| T8 | Both $A_q$ ($q=1$) and $M_q$ ($q=0$) are **analytic** at the corner $r=2$ — the $\alpha=\infty$ in the Lambert form is an *apparent* singularity. Their germs differ: $\partial_rA\lvert_{2^-}=ab(ab-a-b)$, $\partial_rM\lvert_{2^+}=b\ln a-\ln ab$ | **[PROVED]** |
| T9 | Hence **no** common analytic continuation in complex $q$ bypasses the $r=2$ corner: two distinct germs at the same point, and only $k=0$ is finite there, so no non-principal branch can attach either | **[PROVED]** |

**Two claims I started with and had to discard** (both recorded so nobody re-derives them):
*(i)* "the loop around $q^\*$ for $(2,2)$ changes branch" — false, the monodromy is trivial there, see T4/T5;
*(ii)* "$M_q$ is only $C^1$ at $q=0$ because of a $q^2\ln q$ term" — false, see T8/§5.1. The $W$
large-argument expansion suggests such a term; it cancels, as the implicit function theorem predicts
and as `scratch/complex_rank_corner.py` confirms ($M''(q)\to0.4795$, finite, for $(a,b)=(2,3)$).

---

## 1. Setup: the exact closed forms

From `verify_construction_A.py` (`A_cf`, `M_cf`) and `lean/Hyperops/ConstructionA.lean`
(`Hyperops.α`, `Φ_inv`, `A`, `M`), with $\alpha(q)=\dfrac{1-q}{q}$:

$$\Phi_q(x)=(1-q)x+q\ln x=q\bigl(\alpha x+\ln x\bigr),\qquad
\Phi_q^{-1}(s)=\frac{W\!\bigl(\alpha e^{s/q}\bigr)}{\alpha},$$

$$\boxed{\;A_q(a,b)=\frac{W\!\bigl(\alpha\,ab\,e^{\alpha(a+b)}\bigr)}{\alpha}\;}\qquad
\boxed{\;M_q(a,b)=\frac{W\!\bigl(\alpha\,a^{b}\,e^{\alpha ab}\bigr)}{\alpha}\;}$$

with rank $r=1+q$ on the first strip and $r=2+q$ on the second.

$\Phi_q(x)$ is **affine in $q$** for fixed $x>0$, hence entire in $q$; this is Lean
`Hyperops.Φ_eq_affine_combination`, and it is why the *generator-level* degeneracy identities
(`first_strip_degenerate`, `second_strip_degenerate`, `two_two_four`) continue verbatim to
complex $q$ — they are linear identities in $\Phi_q$. **All** the complex-rank content is in
the inversion $\Phi_q^{-1}$, i.e. in the branch structure of $W$. **[PROVED]**

### 1.1 The one algebraic observation that organises everything

Write $s=a+b$, $p=ab$, and substitute $u=\alpha s$ in the $A$-argument:

$$z_A(q)=\alpha\,p\,e^{\alpha s}=\frac{p}{s}\,u\,e^{u},\qquad u=\alpha(q)\,s=\frac{(1-q)s}{q}.$$

So $z_A=u e^{u}$ **exactly when $p=s$**, i.e. exactly on the first-strip degeneracy locus
$\mathcal L_1=\{(a-1)(b-1)=1\}$ of `theorems/characterization.md` §1, on which $a+b=ab=:C$.
Identically, with $u=\alpha ab$,

$$z_M(q)=\alpha\,a^{b}e^{\alpha ab}=\frac{a^{b}}{ab}\,u\,e^{u},$$

equal to $ue^u$ exactly on the second-strip locus $\mathcal L_2=\{a^{b-1}=b\}$, where $ab=a^b$.
The point $(2,2)$ lies on **both** loci ($C=4$, $u=4\alpha$ in both cases), which is why $A$ and
$M$ have *identical* complex-rank behaviour at $(2,2)$. **[PROVED]**

Consequence: on the loci, the question "does $a[q]b$ keep its degenerate value?" is *precisely*
the classical question **"for which $u\in\mathbb C$ is $W_0(u e^u)=u$?"**

---

## 2. Question (1): the domain $D(a,b)$ and persistence of $2[q]2=4$

### 2.1 The classical input

**Fact (Corless, Gonnet, Hare, Jeffrey & Knuth, *On the Lambert W function*, Adv. Comput. Math. 5
(1996) 329–359, §4 and Fig. 4; `paper/refs.bib` key `corless1996`).** The range of the principal
branch is the open region

$$\mathcal R_0=\Bigl\{w\in\mathbb C:\ \lvert\Im w\rvert<\pi\ \text{and}\ \Re w>-\Im w\cot(\Im w)\Bigr\}$$

(the second condition read as $\Re w>-1$ when $\Im w=0$), i.e. the region bounded by the curve
$\{-\eta\cot\eta+i\eta:-\pi<\eta<\pi\}$, which passes through $-1$ and is asymptotic to
$\Im w=\pm\pi$ as $\Re w\to+\infty$. Since $W_0$ is a bijection $\mathbb C\setminus(-\infty,-1/e]\to\mathcal R_0$
and $W_0(we^{w})=w$ on it,

$$\boxed{\;W_0(u e^{u})=u\iff u\in\mathcal R_0.\;}$$

**[PROVED]** (classical). Independently re-validated against `mpmath.lambertw(·,0)` on 4000 random
points of $[-6,6]\times[-8i,8i]$: **0 mismatches** away from the boundary (`scratch/complex_rank_domain.py`).
Note $\mathcal R_0\subset\{\Re w>-1\}$, since $-\eta\cot\eta\ge-1$ on $(-\pi,\pi)$; this is used in §2.3.

### 2.2 T1 — the domain on the first-strip locus

Let $(a,b)\in\mathcal L_1$, so $C:=a+b=ab$ and, by §1.1, $z_A(q)=u e^{u}$ with $u=C\alpha(q)$.
Define the Möbius map $u\mapsto q=\dfrac{C}{C+u}$ (inverse $\alpha=u/C$, $q=1/(1+\alpha)$). Then

$$\boxed{\;D(a,b):=\Bigl\{q\in\mathbb C:\ \tfrac{C(1-q)}{q}\in\mathcal R_0\Bigr\}
=\text{Möbius image of }\mathcal R_0,\qquad A_q(a,b)\equiv C\ \text{ on }D(a,b).\;}$$

*Proof.* On $D$, $W_0(z_A)=W_0(ue^u)=u=C\alpha$, so $A_q=W_0(z_A)/\alpha=C$. $D$ is open and connected
(Möbius image of a connected open set), contains $(0,1)$ (there $\alpha>0$, $u>0\subset\mathcal R_0$),
and is maximal: on $\partial D$, $z_A\in(-\infty,-1/e]$, the branch cut of $W_0$, across which the
principal branch is discontinuous. $\square$ **[PROVED]**

Since the $R_k$ tile $\mathbb C$, the connected components of the set where the principal-branch
formula is analytic are exactly the Möbius images of the $\mathcal R_k$; $D(a,b)$ is the one meeting $(0,1)$.

### 2.3 T2 — $D(2,2)$ explicitly

$a=b=2$: $C=4$, $u=4\alpha(q)$, $q=4/(4+u)$. Boundary curve, parametrised by $\eta\in(-\pi,\pi)$:

$$\partial D(2,2)=\Bigl\{\,q(\eta)=\frac{4}{\,4-\eta\cot\eta+i\eta\,}\ :\ -\pi<\eta<\pi\Bigr\}.$$

* $\eta\to0$: $q\to 4/3$ — the **tip**, the branch point $q^\*$.
* $\eta\to\pm\pi$: $-\eta\cot\eta\to+\infty$ so $q\to0$ tangentially to $\mathbb R_{>0}$ from both sides — a **cusp** at $q=0$.
* $\mathcal R_0\subset\{\Re u>-1\}\Rightarrow\Re(4+u)>3\Rightarrow q=4/(4+u)$ lies in the disk $\lvert q-\tfrac23\rvert<\tfrac23$, whose diameter is exactly the segment $[0,4/3]$. Numerically the boundary meets that disk at both endpoints and nowhere else (max deviation $=0.66666667=2/3$ at the cusp).
* Extent: $\max\lvert\Im q\rvert=0.348609$ attained at $\Re q=0.955951$; $\max\Re q=4/3$.
* **Real trace: exactly $q\in(0,4/3)$**, i.e. rank $r=1+q\in(1,7/3)$ — the identity survives *past* the strip endpoint $r=2$ and dies at $r=7/3$.

**Figure:** `research/figures/complex_rank_D22.png`. Left, the analytic boundary, the circumscribed
disk, the branch points, and the images of the neighbouring $\mathcal R_k$ boundaries (grey, all
accumulating at the cusp). Right, $\log_{10}\lvert A_q(2,2)-4\rvert$ evaluated with the principal
branch on a $340\times300$ grid: black ($<10^{-16}$) inside, $O(1)$ outside, and the transition
coincides with the analytic curve to plotting accuracy. ASCII version of the real trace:

```
 q:  0      0.25     0.5      0.8      1.0      1.2     1.3    4/3 |  1.34    1.5     2.0
 A:  --- 4.0000000000 exactly (30 dps) ------------------------ 4 | 3.8829 2.1824 0.8128
                 rank r = 1+q :  (1 ...................... 7/3)  |  identity dead
```

**[NUMERICAL]** confirmation of "$2[q]2=4$ on *all* of $D(2,2)$, not just the real trace": 509 random
complex $q$ drawn in $[-0.2,1.6]\times[-0.9i,0.9i]$ and accepted by the membership test gave
$\max\lvert A_q(2,2)-4\rvert=5.4\times10^{-30}$ at 30 dps. Six control points outside gave errors
$0.88$ to $4.67$. The same holds verbatim for $M_q(2,2)$, since $(2,2)\in\mathcal L_1\cap\mathcal L_2$
makes $z_M=z_A$ (§1.1) — checked to 30 dps at every tabulated $q$.

### 2.4 Off the locus

If $p\ne s$ then $z_A=(p/s)ue^u$ is not $ue^u$, the identity has nothing to persist, and
$A_q(a,b)$ is a non-constant analytic function on the corresponding component. Its domain is still
the component of $\{q:z_A(q)\notin(-\infty,-1/e]\}$ containing $(0,1)$, but that component is no
longer a Möbius image of $\mathcal R_0$ and has no closed form. **[OPEN]** (probably not worth chasing).

---

## 3. Question (2a): branch points as functions of $(a,b)$

$q$ is a branch point iff the $W$-argument hits the branch point $-1/e$. With $s=a+b$, $p=ab$,
$u=\alpha s$:

$$z_A(q)=\tfrac{p}{s}\,ue^{u}=-\tfrac1e\iff u e^{u}=-\tfrac{s}{ep}\iff u=W_k\!\Bigl(-\tfrac{s}{ep}\Bigr),$$

$$\boxed{\;q_k(a,b)=\frac{s}{\,s+W_k\!\bigl(-\frac{s}{ep}\bigr)\,},\qquad k\in\mathbb Z.\;}\tag{BP-A}$$

Analogously, with $u=\alpha ab$,

$$\boxed{\;q_k^{M}(a,b)=\frac{ab}{\,ab+W_k\!\bigl(-\frac{ab}{e\,a^{b}}\bigr)\,}.\;}\tag{BP-M}$$

**[PROVED]** (algebra). Verified: for every $(a,b)$ and $k$ tabulated, $\lvert z(q_k)+1/e\rvert<10^{-30}$.

Note $-\dfrac{s}{ep}=-\dfrac1e\Bigl(\dfrac1a+\dfrac1b\Bigr)$, so the $W_k$ argument is real
$\ge-1/e$ **iff** $\tfrac1a+\tfrac1b\le1$ **iff** $(a-1)(b-1)\ge1$ — the closed first-strip
degeneracy region, with equality exactly on $\mathcal L_1$. This is the same inequality that defines
$\mathcal L_1$ in `theorems/characterization.md` §1, arriving here from a completely different
direction. Consequences:

* **On $\mathcal L_1$** the argument is exactly $-1/e$, so $W_0=W_{-1}=-1$: the two real branch points **coalesce** into the single double point $q^\*=\dfrac{s}{s-1}=\dfrac{C}{C-1}$. For $(2,2)$: $q^\*=4/3$; $(3,1.5)$: $9/7=1.285714$; $(5,1.25)$: $25/21=1.190476$; $(1.2,6)$: $1.161290$.
* **Strictly inside the degeneracy region** ($(a-1)(b-1)>1$, argument in $(-1/e,0)$) there are two distinct real branch points $q_0<q_{-1}$, both $>1$: $(2,3)\mapsto1.113850,\ 1.529543$; $(2,5)\mapsto1.056523,\ 1.427799$; $(1.5,4)\mapsto1.131388,\ 1.367165$.
* **Outside it** ($(a-1)(b-1)<1$) the argument is $<-1/e$ and *all* branch points are non-real.
* The remaining $q_k$, $k\ne0,-1$, are complex-conjugate pairs; for $(2,2)$, $q_{\pm1}=0.064502\mp0.528209i$, lying **outside** $D(2,2)$ (whose $\max\lvert\Im q\rvert$ is $0.3486$).

### 3.1 T6 — what the branch point means in real terms

For $q>1$ one has $\alpha<0$, and $\Phi_q(x)=(1-q)x+q\ln x$ has an interior maximum at
$x^\*=-1/\alpha=q/(q-1)$; it is no longer injective on $(0,\infty)$, so "$A_q$" is only defined by a
branch choice, $W_0$ and $W_{-1}$ being the two real preimages. The branch point is exactly where
the target value collides with that maximum. On $\mathcal L_1$, $A_q\equiv C$, so the collision is
$-1/\alpha(q)=C$, i.e. $q(C-1)=C$, i.e. $q^\*=C/(C-1)$ — matching (BP-A) exactly. **[PROVED]**

Past $q^\*$ the principal value goes complex for real rank: $A_q(2,3)=5.3309\mp3.4321i$ at $q=1.2$.
So "complex rank" and "complex value" are entangled: real ranks beyond $q_0(a,b)$ already force
complex outputs on the principal branch.

### 3.2 T7 — the wall at rank $r=1$

$W_k(\zeta)=\ln\zeta+2\pi ik-\ln(\ln\zeta+2\pi ik)+o(1)$, so $\lvert W_k\rvert\sim2\pi\lvert k\rvert$
and $\lvert q_k\rvert\sim s/(2\pi\lvert k\rvert)\to0$. Measured for $(2,2)$ ($s=4$):

| $k$ | 1 | 2 | 5 | 10 | 50 | 200 |
|---|---|---|---|---|---|---|
| $\lvert q_k\rvert$ | 0.532133 | 0.288120 | 0.121749 | 0.062176 | 0.012669 | 0.003179 |
| $s/(2\pi k)$ | 0.636620 | 0.318310 | 0.127324 | 0.063662 | 0.012732 | 0.003183 |

So the branch points accumulate at $q=0$ and $q=0$ is a **non-isolated** singularity — as it must be,
since $z(q)=\alpha p\,e^{\alpha s}$ has an essential singularity there ($\alpha\sim1/q$). Rank $r=1$
(addition) is a genuine wall in the complex-rank plane, not a puncture. The global monodromy group is
therefore infinite (it contains the log-type monodromy coming from $z=0$ on the non-principal sheets;
see the $k=-1$ loops in §4.2). **[NUMERICAL]**, elementary to prove.

---

## 4. Question (2b)–(3): hyperoperation monodromy

### 4.1 Method

`scratch/complex_rank_monodromy.py`. March $q$ along a circle in $N$ equal steps ($N=600$–$2400$);
at each step choose the branch index $k$ minimising $\lvert W_k(z(q))-W_{\text{prev}}\rvert$ over a
window $k_{\text{prev}}\pm2$. With steps this small the nearest-value rule *is* analytic continuation
along the path. Report the start value, the end value, whether they agree, and which branch indices
were visited. 20 dps throughout.

### 4.2 Results

| loop | start $\to$ end | verdict |
|---|---|---|
| $A_q(2,2)$, $\lvert q-\tfrac43\rvert=0.10$, 1 turn | $2.7002841927\to2.7002841927$ | **RETURNS** ($\lvert\Delta\rvert=2.3\cdot10^{-16}$), visits $k=-1,0,1$ |
| $A_q(2,2)$, same, 2 turns | returns | **RETURNS** |
| $A_q(2,2)$, $\lvert q-\tfrac43\rvert=0.30$ | returns | **RETURNS** |
| $A_q(2,2)$, $\lvert q-1\rvert=0.20$ | $4\to4$, only $k=0$ | RETURNS (no branch point enclosed) |
| $A_q(2,2)$, $\lvert q-0.7\rvert=0.90$ (encloses $q^\*$, $q_{\pm1}$, $q=1$, $q=0$) | returns | **RETURNS** |
| $A_q(2,2)$ **started on the $W_{-1}$ sheet**, $\lvert q-1\rvert=0.20$ | $8.5761\to18.9812-44.7153i$ | **DOES NOT RETURN**, $k=-1\to+1$ |
| $A_q(2,3)$, $\lvert q-1.113850\rvert=0.08$ | $5.4909-3.4745i\ \to\ 5.4909+3.4745i$ | **DOES NOT RETURN**, $W_0\leftrightarrow W_{-1}$ |
| $A_q(2,3)$, $\lvert q-1.529543\rvert=0.08$ | $1.75705\to3.77987$ | **DOES NOT RETURN** |
| $A_q(2,3)$, circle enclosing **both** | returns | **RETURNS** |
| $M_q(2,2)$, $\lvert q-\tfrac43\rvert=0.10$ | identical to $A$ | **RETURNS** |
| $M_q(4^{1/3},4)\in\mathcal L_2$, $\lvert q-q^{M\*}\rvert=0.06$, $q^{M\*}=1.186930$ | $3.94067\to3.94067$ | **RETURNS** |

### 4.3 T4/T5 — the dichotomy, and why

The results are *not* what one expects from "a Lambert-$W$ branch point must give $\mathbb Z/2$
monodromy". The explanation is a critical-point cancellation:

$$\frac{\partial z_A}{\partial\alpha}=p\,e^{\alpha s}\,(1+\alpha s)=0\iff\alpha=-\tfrac1s,
\qquad\text{and then}\quad z_A=-\tfrac{p}{s}e^{-1}=-\tfrac1e\iff p=s.$$

**So the branch point of $q\mapsto A_q(a,b)$ is a critical point of $z_A$ iff $(a,b)\in\mathcal L_1$.**
Measured $\lvert dz/dq\rvert$ at the branch points: $(2,2)\ 1.3\cdot10^{-13}$; $(3,1.5)\ 1.6\cdot10^{-13}$;
$(5,1.25)\ 1.5\cdot10^{-13}$ (all on $\mathcal L_1$, numerically zero) versus $(2,3)\ 1.418$ and $0.332$;
$(2,5)\ 3.853$ and $0.661$; $(1.5,4)\ 0.894$ and $0.350$ (off $\mathcal L_1$, nonzero). Identically,
$\partial_\alpha z_M=a^b e^{\alpha ab}(1+\alpha ab)$ vanishes at $\alpha=-1/(ab)$, where
$z_M=-1/e\iff a^b=ab\iff(a,b)\in\mathcal L_2$. **[PROVED]**

Consequently, on the locus $z_A(q)+1/e\sim c\,(q-q^\*)^2$: a simple loop in $q$ about $q^\*$ maps to a
loop in $z$ winding **twice** about $-1/e$, and the square-root monodromy $W_0\leftrightarrow W_{-1}$
is applied twice, i.e. trivially. Locally, writing $u=C\alpha$,
$W_0(ue^u)=-1+\sqrt{(u+1)^2}=-1\pm(u+1)$: two *single-valued analytic* germs, the constant $A\equiv C$
and its reflection, glued continuously (but not analytically) at $q^\*$. Off the locus the branch point
is simple and the monodromy is the honest transposition; two of them compose to the identity, which is
why the circle enclosing both of $(2,3)$'s branch points returns.

> **"Hyperoperation monodromy" exists, but it is invisible precisely where the hyperoperation is
> degenerate.** The degeneracy that makes $2[r]2=4$ rank-independent is the same degeneracy that
> makes its complex-rank continuation single-valued around its own branch point.

### 4.4 What is left over

The non-trivial monodromy lives on the non-principal sheets and around $q=0$: the $k=-1$ loop about
$q=1$ shifts $k=-1\to+1$ (the logarithmic monodromy of $W$ at $z=0$, reachable because $z_A(1)=0$).
The global group is thus generated by transpositions $(0\,{-}1)$ at the $q_k$ and a $\mathbb Z$-shift
at $q=1$ on the non-principal sheets, with the whole configuration accumulating at $q=0$. Computing
that group precisely is **[OPEN]** and, in my judgement, a restatement of the known branch structure
of $W$ rather than new hyperoperation content — see §7.

---

## 5. Question (4): can a complex path bypass the $r=2$ corner?

**No.** And the reason is cleaner than the "two different branches" story the card anticipated.

### 5.1 First correct the tempting error

The Lambert form makes $M_q$ look singular at $q=0$ ($\alpha\to\infty$) and $A_q$ singular at $q=1$
($\alpha\to0$). Both are **apparent**. $\Phi_q(x)=(1-q)x+q\ln x$ is jointly analytic in $(q,x)$ on
$\mathbb C\times\{\Re x>0\}$ and

$$\partial_x\Phi_q(x)=(1-q)+\frac{q}{x}=\begin{cases}1,&q=0\\ 1/x,&q=1\end{cases}\ \ne0 .$$

So the analytic implicit function theorem applied to $F(c,q)=\Phi_q(c)-\Phi_q(a)-\Phi_q(b)$ at
$(c,q)=(ab,1)$, and to $G(c,q)=\Phi_q(c)-b\Phi_q(a)$ at $(c,q)=(ab,0)$, gives: **$A_q(a,b)$ is analytic
at $q=1$ and $M_q(a,b)$ is analytic at $q=0$.** **[PROVED]**

Differentiating implicitly at those points:

$$\boxed{\ \partial_rA\big|_{r=2^-}=ab\,(ab-a-b),\qquad \partial_rM\big|_{r=2^+}=b\ln a-\ln(ab).\ }$$

Numerically ($40$ dps, `scratch/complex_rank_corner.py`): $(2,3)$ gives $6.0$ vs $0.287682072452$,
jump $-5.712318$; $(1.2,6)$ gives $0$ vs $-0.880152$; $(4^{1/3},4)$ gives $4.839688$ vs $0$;
$(2,2)$ gives $0$ vs $0$ — the one case with **no** corner, because $(2,2)\in\mathcal L_1\cap\mathcal L_2$.
The finite-difference check of $(M_q-ab)/q$ at $q=10^{-8}$ reproduces the predicted slope to 9 digits,
and $M''(q)$ tends to the **finite** limit $0.4795$ (not $\propto\ln1/q$) — confirming analyticity and
refuting the $q^2\ln q$ term that the naive $W$ large-argument expansion suggests. A Cauchy/DFT Taylor
extraction of $A_q(2,2)$ on $\lvert q-1\rvert=0.25$ (inside the nearest branch point, distance $1/3$)
returns $c_0=4$, $c_{1..5}=O(10^{-40})$ and reconstructs $A(1.1)=4$ exactly.

### 5.2 The argument

$A_\bullet$ and $M_\bullet$ define two analytic germs at $r=2$ with the same value $ab$ but different
first derivatives whenever $ab(ab-a-b)\ne b\ln a-\ln ab$, i.e. off $\mathcal L_1\cap\mathcal L_2$. By
the identity theorem no single analytic function of $r$ on a connected neighbourhood of $r=2$ can
restrict to $A$ below and $M$ above. Complex paths do not help: a path from the strip-1 side to the
strip-2 side that avoids $r=2$ still ends at the germ obtained by continuing $A$, and continuation is
path-independent up to monodromy — which permutes the branches $W_k(z_A)/\alpha$ and nothing else.
Finally, no non-principal branch can rescue it, because $z_A(q)\to0$ as $q\to1$ and $W_k(0)=-\infty$
for $k\ne0$: **only $k=0$ is finite at the corner**. **[PROVED]**

Direct evidence (`complex_rank_corner.py` §(v)): at rank $r=2+\varepsilon$, comparing $A$'s continuation
past its endpoint with $M$'s value at the same rank —

| $(a,b)$ | $\varepsilon$ | $A_{1+\varepsilon}$ (strip-1 continuation) | $M_\varepsilon$ (strip 2) |
|---|---|---|---|
| $(2,3)$ | $0.05$ | $6.4196338294$ | $6.0150096624$ |
| $(2,3)$ | $0.2$ | $5.3309-3.4321i$ | $6.0690594738$ |
| $(3,1.5)$ | $0.05$ | $4.5$ (locus, constant) | $4.5074831315$ |
| $(3,1.5)$ | $0.5$ | $1.8773476026$ | $4.6179644255$ |

The strip-1 continuation even leaves $\mathbb R$ once $\varepsilon$ passes $q_0-1$; strip 2 stays real.
They are simply different functions. The one case where the corner vanishes is $(2,2)$ — the fixed
point of the whole framework — and even there the two germs are different functions that merely agree
to all orders in the trivial way ($A_q(2,2)\equiv M_q(2,2)\equiv4$).

**Corollary (framework-level).** The rank axis of Construction A is *not* a single analytic curve
through $r=2$; it is a chain of analytic arcs, one per strip, glued $C^0$ (and $C^1$ only on
$\mathcal L_1\cap\mathcal L_2$). This is the analytic-continuation counterpart of Theorem 1 of
`theorems/no_go.md`: the corner is not an artefact of a bad parametrisation, and no reparametrisation
of the rank can remove it.

---

## 6. Question (5): analyticity in the rank vs analyticity in the operand

These are orthogonal axes and the memo should not be read as bearing on the other one.
`theorems/characterization_entire.md` asks about analyticity **in the operand**: it fixes the
functional equation (F1) and asks which *generators* $\Phi:(0,\infty)\to\mathbb R$, entire or
real-analytic in $x$, satisfy it — a rigidity question about an infinite-dimensional solution space,
whose answers (Theorem C: exponential type $<\tau^\*=1.2564\ldots$ forces $\Phi=Ax$; Claim F: the
generic formal solution is Gevrey-1 with Borel singularities at $\pm i\pi$) constrain *which
constructions exist at all*. This memo fixes the generator — Construction A, the one two-parameter
pencil $\Phi_q=(1-q)x+q\ln x$ that the characterization singles out — and asks about analyticity
**in the deformation parameter $q$**, i.e. along the rank axis, with $x$ frozen at real $a,b>0$. In
the operand direction $\Phi_q$ is as good as it gets (real-analytic on $(0,\infty)$, and $\Phi_q$ is
*affine* in $q$, hence entire in $q$ for each fixed $x$); every obstruction found above is created by
the **inversion** $\Phi_q^{-1}$, which is where $W$ and its branch cut enter. Concretely: the
degeneracy identities are linear in $\Phi$, so they extend to complex $q$ for free (Lean
`Hyperops.two_two_four` transports verbatim); the *operations* $A_q,M_q$ do not, because they require
solving $\Phi_q(c)=\cdot$ and $\Phi_q$ stops being injective at $\alpha=-1/c$. A statement proved in
one direction says nothing about the other, and in particular nothing here weakens or strengthens
the entire-solutions programme.

---

## 7. Question (6): verdict — GO, with a specific statement

**Is there a theorem, or only pictures?** There is a theorem. The pictures are pretty, but the content
is T1+T4+T5+T6: an explicit domain, an explicit branch-point formula, and a monodromy dichotomy whose
discriminating condition turns out to be *the degeneracy locus itself*. That last coincidence is the
part worth publishing; it is a statement about the framework, not about the Lambert function.

**Recommended theorem card — "Complex rank and rank-monodromy of Construction A".**

> Let $\Phi_q(x)=(1-q)x+q\ln x$, $\alpha=(1-q)/q$, and for $a,b>0$ let
> $A_q(a,b)=W(\alpha ab\,e^{\alpha(a+b)})/\alpha$, $M_q(a,b)=W(\alpha a^b e^{\alpha ab})/\alpha$ be
> continued in complex $q$ from the principal branch on $(0,1)$. Put $s=a+b$, $p=ab$.
>
> **(a) Branch points.** $q\mapsto A_q(a,b)$ has branch points exactly at
> $q_k=s/\bigl(s+W_k(-s/(ep))\bigr)$, $k\in\mathbb Z$, and $q\mapsto M_q(a,b)$ exactly at
> $q_k=ab/\bigl(ab+W_k(-ab/(e\,a^{b}))\bigr)$. They accumulate at $q=0$, which is a non-isolated
> singularity; rank $r=1$ is a natural boundary of the complex-rank plane.
>
> **(b) Degenerate case.** $(a,b)\in\mathcal L_1$ (i.e. $(a-1)(b-1)=1$, $C:=a+b=ab$) iff the branch
> point is a critical point of the $W$-argument, iff $q_0=q_{-1}$. Then the maximal domain of the
> principal continuation containing $(0,1)$ is the Möbius image
> $D(a,b)=\{q:C(1-q)/q\in\operatorname{ran}W_0\}$ of the principal Lambert region — a cusped
> teardrop with cusp at $q=0$ and tip at the double branch point $q^\*=C/(C-1)$, inscribed in the disk
> $\lvert q-\tfrac{C}{2(C-1)}\rvert<\tfrac{C}{2(C-1)}$ — the degeneracy $A_q(a,b)\equiv C$ holds
> identically on $D(a,b)$, and its real trace is exactly $q\in(0,C/(C-1))$. For $(a,b)=(2,2)$:
> $D(2,2)=\{q:4(1-q)/q\in\operatorname{ran}W_0\}$, real trace $(0,4/3)$, i.e. $2[r]2=4$ for all
> real rank $r\in(1,7/3)$ and fails for $r>7/3$.
>
> **(c) Monodromy dichotomy.** The monodromy of $q\mapsto A_q(a,b)$ about $q^\*$ is trivial iff
> $(a,b)\in\mathcal L_1$; off $\mathcal L_1$ each of the two branch points carries the transposition
> $W_0\leftrightarrow W_{-1}$. The same with $\mathcal L_2$ and $a^b=ab$ for $M_q$.
>
> **(d) No bypass.** $A_q$ is analytic at $q=1$ and $M_q$ at $q=0$, with
> $\partial_rA\lvert_{2^-}=ab(ab-a-b)$ and $\partial_rM\lvert_{2^+}=b\ln a-\ln ab$; these agree iff
> $(a,b)\in\mathcal L_1\cap\mathcal L_2$. Hence no analytic function of complex rank restricts to
> $A$ below $r=2$ and to $M$ above it.

Everything except the word "exactly" in (c) is already proved above by elementary means; (c) needs
the standard local normal forms of $W$ at $-1/e$ written out, which is a page. Estimated effort:
**one focused session**, no new machinery. Suggested Lean scope: none for now — the content is
complex-analytic and Mathlib's Lambert-$W$ support (`lean/Hyperops/LambertW.lean` is real-only) is not
ready; keep it informal with the scripts as verification, like `characterization_entire.md`.

**What I recommend *not* doing.** (i) Chasing the global monodromy group: §4.4 shows it is the branch
structure of $W$ transported through a Möbius map, i.e. classical, with no hyperoperation content.
(ii) The off-locus domain (§2.4): no closed form, and the identity it would describe does not exist.
(iii) Marketing this as "$a[c+di]b$": the honest reading is that complex rank is well defined and
single-valued on an explicit teardrop around the real strip, that it stops being real before it stops
being defined, and that rank $r=1$ is a wall — not that a new number system has been opened up.

---

## 8. Reproduction

```
.venv/bin/python scratch/complex_rank_domain.py     # sec 2, sec 3   (~40 s)
.venv/bin/python scratch/complex_rank_monodromy.py  # sec 4          (~6 min)
.venv/bin/python scratch/complex_rank_corner.py     # sec 5          (~30 s)
.venv/bin/python scratch/complex_rank_figures.py    # sec 3.2, 4.3, figure  (~2 min)
```

All at `mp.dps` 20–40. Nothing outside `scratch/`, `research/` was touched.
