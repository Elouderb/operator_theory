# The pencil theorem: the agreement set of the endpoints *is* the stationary set of the pencil

*Definitions and notation: `theorems/DEFINITIONS.md`.*

**Card:** 67506f2a. **Provenance:** the *pencil framing* (§0–§3, §4.1–§4.5, §5.2, §6.2–§6.3, §7.1) is new to this
project; every analytic ingredient is in-project and cited where used
(`rank_velocity.md` §1–§2, `stationary_rigidity.md` §1–§2, §4, `characterization.md` §1).
Labels: **[PROVED]** = complete proof here or by cited specialisation; **[NUMERICAL]** = checked to
stated precision in `tests/test_pencil.py`; **[OPEN]** = not settled.

**Referee round 1 (2026-08-27), `theorems/pencil_REFEREE.md`:** headline (Thms 2.5, 3.1, 3.2)
accepted as PROVED under (P1)–(P3), with $\mathcal Z_t$ taken inside $\operatorname{dom}A_t$ and
$\partial_t$ one-sided at $t\in\{0,1\}$. Fixes applied in this revision: the false "inversion does
not conjugate $M_t$" claim in §6.2 (replaced by Lemma 6.2, full vs half inversion, and an honest
restatement of what Pencil 2 is); the junction hypothesis $A_1=M_0$ promoted into Thm. 5.3; the
non-generator $\Theta$ of Rem. 7.2 replaced by $\mathrm{id}+c\Theta$; the Thm. 2.1 citation
(non-surjective $\Phi_t$, closed $[0,1]$); the $\kappa_\pm=\mp\infty$ conventions in Thm. 4.4;
the multiplicity caveat in Thm. 5.1; two clauses in Lem. 4.7; the value of $a^*$; and ten smaller
items. Referee scripts: `scratch/ref_pencil_1..4.py`.

**One-sentence summary.** For a *pencil* $\Phi_t=(1-t)\Phi_0+t\Phi_1$ the velocity of the induced
operation is a positive multiple of a **single** quantity — the defect of the endpoint generator —
so the stationary set of the flow is exactly the set where the two endpoint operations already
agree, **for every $t$, with no concavity, analyticity or end conditions**; strict concavity is
needed not for exactness but only to know that this agreement set is a *single curve*.
For Construction A this says: $2[r]2=4$ because $(2,2)$ lies in the base locus of the pencil.

---

## 0. Setting

$X\subseteq(0,\infty)$ is an open interval (for Construction A, $X=(0,\infty)$).

**(P1) Endpoints.** $\Phi_0,\Phi_1:X\to\mathbb R$ are $C^2$ with $\Phi_0'>0$, $\Phi_1'>0$; each is
then a strictly increasing $C^2$ bijection onto an open interval $I_i:=\Phi_i(X)$, i.e. a generator
in the sense of `DEFINITIONS.md` §3.1. **Note the surjectivity gap with
`stationary_rigidity.md` §0**, which requires $I_i=\mathbb R$: we do **not**, and the difference is
live — Construction A at $t=0$ has $I_0=(0,\infty)$ and Pencil 2 (§6.2) has $I_0=(-\infty,0)$, and
§4.2/§6 compute at exactly those endpoints. *Regularity used:* §1–§3 need only $C^1$ (for the
implicit function theorem in Thm. 2.1), and if one takes $\mathcal Z_t:=\{N_t=0\}$ as the
definition, only continuity and strict monotonicity; $C^2$ is a §4 hypothesis (the Wronskian).

**(P2) The pencil.** $\Phi_t:=(1-t)\Phi_0+t\Phi_1$, $t\in[0,1]$. Then $\Phi_t'=(1-t)\Phi_0'+t\Phi_1'>0$,
so **every member of the pencil is again a generator**, onto $I_t:=\Phi_t(X)$. Write
$$A_t(a,b):=\Phi_t^{-1}\bigl(\Phi_t(a)+\Phi_t(b)\bigr),\qquad
M_t(a,b):=\Phi_t^{-1}\bigl(b\,\Phi_t(a)\bigr),$$
defined on $\operatorname{dom}A_t:=\{(a,b)\in X^2:\Phi_t(a)+\Phi_t(b)\in I_t\}$ and
$\operatorname{dom}M_t:=\{(a,b):b\,\Phi_t(a)\in I_t\}$ (`DEFINITIONS.md` §2, §3.1: in $M$ the second
slot is a **scalar**, not a carrier point). If $I_t=\mathbb R$ these are all of $X^2$, resp.
$X\times\mathbb R$ — hypothesis (G2′) of `no_go.md`, valid for Construction A on $t\in(0,1]$.

**(P3) The velocity field.** $u:=\Phi_1-\Phi_0\in C^2(X)$. Then
$$\partial_t\Phi_t=u\quad\textbf{independently of }t,\qquad \partial_t\Phi_t'=u' .$$
*A pencil is therefore automatically a "path" in the sense of `stationary_rigidity.md` §0*
($C^1$ in $t$, $C^2$ in $x$, $u_t$ again $C^2$, $\partial_t\Phi_t'=u_t'$), with the extra feature
that $u_t\equiv u$ does not move. **That single extra feature is the whole content of this file.**

**Definition 0.1 (agreement set = base locus of the pencil).**
$$\operatorname{Agr}(A):=\{(a,b)\in\operatorname{dom}A_0\cap\operatorname{dom}A_1:\ A_0(a,b)=A_1(a,b)\},$$
$$\operatorname{Agr}(M):=\{(a,b)\in\operatorname{dom}M_0\cap\operatorname{dom}M_1:\ M_0(a,b)=M_1(a,b)\}.$$

**Definition 0.2 (stationary sets).** For $t\in[0,1]$ (one-sided at the ends),
$$\mathcal Z_t:=\{(a,b)\in\operatorname{dom}A_t:\ \partial_tA_t(a,b)=0\},\qquad
\mathcal Z_t^{(2)}:=\{(a,b)\in\operatorname{dom}M_t:\ \partial_tM_t(a,b)=0\}.$$

**Gauge.** $\Phi\mapsto c\Phi$ ($c\neq0$; within the class (P1), $c>0$) changes neither $A_\Phi$ nor $M_\Phi$
(`characterization.md` §1). A pencil is **not** gauge-invariant as a *parametrised family*:
$(\Phi_0,\Phi_1)$ and $(c_0\Phi_0,c_1\Phi_1)$ generate the same two endpoint operations but
different intermediate ones. Both $\operatorname{Agr}$ sets, being defined by the endpoints only,
*are* gauge-invariant. Construction A $\Phi_q=(1-q)x+q\ln x$ is the pencil with
$\Phi_0=\mathrm{id}$, $\Phi_1=\ln$ (`DEFINITIONS.md` §2), $u=\ln x-x$.

---

## 1. The base-locus lemma

**Lemma 1.1 (base locus, first strip; PROVED).** Let $(a,b)\in\operatorname{Agr}(A)$ and
$c:=A_0(a,b)=A_1(a,b)$. Then the identity
$$\Phi_t(c)=\Phi_t(a)+\Phi_t(b)$$
holds for **every** $t\in\mathbb R$, and for every $t$ for which $\Phi_t$ is a *generator* (in
particular all $t\in[0,1]$, by (P2)) it gives $(a,b)\in\operatorname{dom}A_t$ and $A_t(a,b)=c$
— injectivity, not surjectivity, is what the last step uses. In particular $t\mapsto A_t(a,b)$ is
**constant** on $[0,1]$, $\partial_tA_t(a,b)\equiv0$, and
$$\boxed{\ \operatorname{Agr}(A)\subseteq\mathcal Z_t\quad\text{for every }t\in[0,1].\ }$$

*Proof.* By hypothesis $\Phi_0(c)=\Phi_0(a)+\Phi_0(b)$ and $\Phi_1(c)=\Phi_1(a)+\Phi_1(b)$. The map
$\Phi\mapsto\Phi(c)-\Phi(a)-\Phi(b)$ is **linear** in $\Phi$, and $\Phi_t$ is a linear (affine in
$t$) combination of $\Phi_0,\Phi_1$; so
$$\Phi_t(c)-\Phi_t(a)-\Phi_t(b)=(1-t)\bigl[\Phi_0(c)-\Phi_0(a)-\Phi_0(b)\bigr]
+t\bigl[\Phi_1(c)-\Phi_1(a)-\Phi_1(b)\bigr]=0 .$$
Since $c\in X$, the value $\Phi_t(a)+\Phi_t(b)=\Phi_t(c)$ lies in $I_t$ automatically — *no domain
hypothesis is needed* — and $\Phi_t$ is injective, so $A_t(a,b)=c$. $\blacksquare$

**Lemma 1.2 (base locus, second strip; PROVED).** Let $(a,b)\in\operatorname{Agr}(M)$ and
$c:=M_0(a,b)=M_1(a,b)$. Then $\Phi_t(c)=b\,\Phi_t(a)$ for every $t$, hence $M_t(a,b)=c$ for all $t$
and $\operatorname{Agr}(M)\subseteq\mathcal Z^{(2)}_t$ for every $t\in[0,1]$.

*Proof.* Identical: $\Phi\mapsto\Phi(c)-b\,\Phi(a)$ is linear in $\Phi$ for each fixed $b$, and
vanishes at $\Phi_0$ and at $\Phi_1$, hence at every $\Phi_t$. $\blacksquare$

**Remark 1.3 (why "base locus").** Both proofs use only that the defining relation
$\Phi(c)=\Lambda(\Phi(a),\Phi(b))$ is **linear in $\Phi$** for fixed $(a,b)$ — the observation behind
`rank_velocity.md` Rem. 1.4. A pencil is a projective line in the affine space of generators, and
$\operatorname{Agr}$ is the locus where all members of that line impose the *same* relation: the
**base locus** of the pencil. The identity $\Phi_t(c)=\Phi_t(a)+\Phi_t(b)$ holds for every real $t$
(the affine line through $\Phi_0,\Phi_1$), and the conclusion $A_t(a,b)=c$ at every $t$ for which
$\Phi_t$ is a generator; the lemma also extends to any linear family $\Phi_\theta=\sum_i\theta_i\Phi_i$: the agreement set of
*any two* members contains the agreement set of the whole family, and the common value is the same.

**Proposition 1.4 ($\operatorname{Agr}$ is exactly the *common* stationary set; PROVED).**
$$\operatorname{Agr}(A)=\bigcap_{t\in[0,1]}\mathcal Z_t,\qquad
\operatorname{Agr}(M)=\bigcap_{t\in[0,1]}\mathcal Z^{(2)}_t .$$
*Proof.* "$\subseteq$" is Lemma 1.1/1.2. "$\supseteq$": if $\partial_tA_t(a,b)=0$ for every
$t\in[0,1]$ then $t\mapsto A_t(a,b)$ is constant (it is $C^1$ by Theorem 2.1 below), so
$A_0(a,b)=A_1(a,b)$. $\blacksquare$

*The whole point of §3 is that this intersection is superfluous: **one** $t$ already suffices.*

---

## 2. The pencil velocity formula and the two defects

### 2.1 The velocity (cited and specialised)

**Theorem 2.1 (pencil velocity; PROVED — `stationary_rigidity.md` Thm. 1.1 with Rem. 2.7,
specialised).**
Let $(\Phi_t)$ be a pencil (P1)–(P3) and $(a,b)\in\operatorname{dom}A_t$. Then $t\mapsto A_t(a,b)$ is
$C^1$ and, with $y:=A_t(a,b)$, $z:=M_t(a,b)$,
$$\boxed{\ \partial_tA_t(a,b)=\frac{u(a)+u(b)-u(y)}{\Phi_t'(y)},\qquad
\partial_tM_t(a,b)=\frac{b\,u(a)-u(z)}{\Phi_t'(z)},\qquad u=\Phi_1-\Phi_0 .\ }\tag{V}$$

*Proof.* A pencil satisfies the path hypotheses of `stationary_rigidity.md` §0 by (P3), and the
argument of Thm. 1.1 there is the $C^1$ implicit function theorem applied to
$\Psi_1(t,y)=\Phi_t(y)-\Phi_t(a)-\Phi_t(b)$ at $(t_0,y_0)$, $y_0=A_{t_0}(a,b)$, with
$\partial_y\Psi_1=\Phi_{t_0}'(y_0)>0$ and $\partial_t\Psi_1=u(y)-u(a)-u(b)$.
**It is not applicable verbatim,** for two reasons, and both are repaired by that file's own
Rem. 2.7 (which grants the generalisation from $\mathbb R$ to $J=\Phi(X)$):
(i) *codomain* — Thm. 1.1 there uses "$\Psi_1(t,\cdot)$ is a bijection $X\to\mathbb R$, hence has
exactly one zero", which (P1) does not grant; here one argues instead that $\Psi_1(t,\cdot)$ is
strictly increasing, so it has **at most** one zero, and the IFT solution is that zero *where a zero
exists*, i.e. exactly on $\{(t,a,b):(a,b)\in\operatorname{dom}A_t\}$ — which the same IFT shows is
relatively open in $[0,1]\times X^2$. Surjectivity onto $\mathbb R$ is used nowhere.
(ii) *parameter range* — Thm. 1.1 there concludes $C^1$ on the **open** $(0,1)$, whereas Def. 0.2
quantifies over the closed $[0,1]$; the IFT gives one-sided differentiability at $t=0,1$, and
one-sidedness is genuinely necessary, since a pencil need not extend past $[0,1]$ as a family of
generators (Construction A has $\Phi_t'=(1-t)+t/x<0$ near $0$ for $t<0$).
The **only** specialisation is that $u_t=\partial_t\Phi_t$ is the $t$-independent function
$u=\Phi_1-\Phi_0$. $\blacksquare$

**Definition 2.2.** The **velocity numerators** are
$$N_t(a,b):=u(a)+u(b)-u\bigl(A_t(a,b)\bigr),\qquad
N^{(2)}_t(a,b):=b\,u(a)-u\bigl(M_t(a,b)\bigr),$$
so $\operatorname{sign}\partial_tA_t=\operatorname{sign}N_t$ and
$\mathcal Z_t=\{N_t=0\}$, $\mathcal Z^{(2)}_t=\{N^{(2)}_t=0\}$ (as $\Phi_t'>0$).

**Corollary 2.3 (Cauchy-defect form; PROVED — `stationary_rigidity.md` Thm. 1.5, Thm. 4.1).**
Put $w_t:=u\circ\Phi_t^{-1}:I_t\to\mathbb R$ and, for $s,\sigma\in I_t$ with $s+\sigma\in I_t$,
$$F_t(s,\sigma):=w_t(s)+w_t(\sigma)-w_t(s+\sigma),\qquad \Lambda_t(s,b):=b\,w_t(s)-w_t(bs).$$
Then $N_t(a,b)=F_t(\Phi_t(a),\Phi_t(b))$ and $N^{(2)}_t(a,b)=\Lambda_t(\Phi_t(a),b)$; hence
$$\mathcal Z_t=(\Phi_t\times\Phi_t)^{-1}\bigl(\mathcal E(w_t)\bigr),\qquad
\mathcal E(w):=\{w(s+\sigma)=w(s)+w(\sigma)\},$$
and $\mathcal Z^{(2)}_t$ is the pull-back of the *homogeneity* locus $\{\Lambda_t=0\}$.
**Pencil specialisation:** $u$ does not move, so the only $t$-dependence of $w_t$ is through
$\Phi_t^{-1}$ — $w_t=w_0\circ(\Phi_0\circ\Phi_t^{-1})$, an increasing reparametrisation of a fixed
function. *(Proof: substitute $u=w_t\circ\Phi_t$ into Definition 2.2.)* $\blacksquare$

### 2.2 The two defects — the pencil-specific identity

This is the structure that replaces `rank_velocity.md`'s "collapse" §1.2 and makes §3 unconditional.

**Definition 2.4 (endpoint defects).** For $(a,b)\in X^2$ and $y\in X$ put
$$D_0(y):=\Phi_0(a)+\Phi_0(b)-\Phi_0(y),\qquad D_1(y):=\Phi_1(a)+\Phi_1(b)-\Phi_1(y),$$
and likewise $D^{(2)}_i(z):=b\,\Phi_i(a)-\Phi_i(z)$ on the second strip. So
$$\operatorname{Agr}(A)=\{(a,b):\exists y\in X,\ D_0(y)=D_1(y)=0\}.$$

**Theorem 2.5 (two-defect identity; PROVED).** Fix $t\in[0,1]$ and $(a,b)\in\operatorname{dom}A_t$,
and let $y=A_t(a,b)$. Then
$$(1-t)\,D_0(y)+t\,D_1(y)=0\qquad\text{(the defining identity)},\tag{2.1}$$
$$N_t(a,b)=D_1(y)-D_0(y),\tag{2.2}$$
and consequently, for $t\in(0,1)$,
$$\boxed{\ N_t(a,b)=\frac{D_1(y)}{1-t}=-\frac{D_0(y)}{t}\ },\qquad
\text{while }N_0=D_1(A_0(a,b)),\quad N_1=-D_0(A_1(a,b)).\tag{2.3}$$
The same three identities hold on the second strip with $D_i^{(2)}$, $z=M_t(a,b)$, $N^{(2)}_t$.

*Proof.* (2.1) is $\Phi_t(y)=\Phi_t(a)+\Phi_t(b)$ rewritten with $\Phi_t=(1-t)\Phi_0+t\Phi_1$.
(2.2): $u=\Phi_1-\Phi_0$, so $u(a)+u(b)-u(y)=D_1(y)-D_0(y)$ by definition. For (2.3), solve (2.1):
$D_0=-\frac t{1-t}D_1$ for $t<1$, whence $N_t=D_1+\frac t{1-t}D_1=\frac{D_1}{1-t}$; symmetrically
$D_1=-\frac{1-t}tD_0$ for $t>0$ gives $N_t=-\frac{D_0}t$. At $t=0$, $D_0(A_0(a,b))=0$ by definition of
$A_0$, so $N_0=D_1$; at $t=1$, $D_1=0$ and $N_1=-D_0$. Second strip: replace the linear functional
$\Phi\mapsto\Phi(a)+\Phi(b)-\Phi(y)$ by $\Phi\mapsto b\Phi(a)-\Phi(z)$; both are linear in $\Phi$, which
is all that was used. $\blacksquare$

**Remark 2.6 (this *is* `rank_velocity.md` (V1)–(V2)).** For Construction A, $\Phi_0=\mathrm{id}$,
$\Phi_1=\ln$, $y=A_q(a,b)$:
$$D_0(y)=a+b-y=-S_1,\qquad D_1(y)=\ln(ab)-\ln y=P_1,$$
so (2.1) is exactly $(1-q)S_1=qP_1$ of `rank_velocity.md` (1.4), and (2.3) is
$N_q=P_1/(1-q)=S_1/q$, i.e. the boxed formula (V1). The "$S$-form and $P$-form" of that file are the
**two endpoint defects of the pencil**, and their proportionality is (2.1). The same reading turns
(1.5) into the strip-2 case. *So `rank_velocity.md` §1.2 was a pencil argument in disguise; §3 below
is that argument with $\mathrm{id}$ and $\ln$ replaced by arbitrary generators.*

---

## 3. The pencil theorem

**Theorem 3.1 (the pencil theorem, first strip; PROVED).** Let $(\Phi_t)_{t\in[0,1]}$ be a pencil
(P1)–(P3). Then for **every** $t\in[0,1]$
$$\boxed{\ \mathcal Z_t=\operatorname{Agr}(A)\ }$$
— the stationary set of the rank flow at time $t$ is exactly the set on which the two **endpoint**
operations agree — and on that set $A_t(a,b)$ is independent of $t$. *No hypotheses beyond
(P1)–(P3): no concavity, no analyticity, no end conditions, and no domain hypothesis beyond the
pointwise $(a,b)\in\operatorname{dom}A_t$ built into Def. 0.2.*

**The reason, in one line (this is the primary statement; the defect bookkeeping below is the
route).** $\Phi_s=\Phi_t+(s-t)u$ for all $s$, so "$\Phi_t$ is additive at $(a,b)$ with value $y$"
and "$u$ is additive at $(a,b)$ with value $y$" are **two linear conditions on the plane
$\operatorname{span}\{\Phi_0,\Phi_1\}$**; the first holds by definition of $y$ and the second is
$N_t=0$, and together they say that *every* member of the plane is additive at $(a,b)$ with the same
value $y$. Two independent members of a $2$-plane determine it: **stationarity at one $t$ propagates
along the whole line.**

*Proof.* "$\supseteq$" is Lemma 1.1. "$\subseteq$": let $(a,b)\in\mathcal Z_t$ and $y:=A_t(a,b)$.
By Theorem 2.5 (2.3), $N_t(a,b)=0$ forces $D_0(y)=D_1(y)=0$ (for $t\in(0,1)$ each of $D_0,D_1$ is a
nonzero multiple of $N_t$; at $t=0$ we have $D_0(y)=0$ by definition and $N_0=D_1(y)=0$; at $t=1$
symmetrically). $D_0(y)=0$ says $\Phi_0(y)=\Phi_0(a)+\Phi_0(b)$, i.e. $(a,b)\in\operatorname{dom}A_0$
with $A_0(a,b)=y$; $D_1(y)=0$ says the same for $\Phi_1$. Hence $A_0(a,b)=y=A_1(a,b)$ and
$(a,b)\in\operatorname{Agr}(A)$. $\blacksquare$

**Remark 3.1′ (why no domain hypothesis is needed — the one non-obvious step).** $D_0(y)=0$ cannot
hold vacuously: it asserts that the *specific* point $y\in X$ satisfies
$\Phi_0(y)=\Phi_0(a)+\Phi_0(b)$, and that by itself certifies $\Phi_0(a)+\Phi_0(b)\in I_0$.
**Membership in $\operatorname{dom}A_0$ is a conclusion here, never a hypothesis.** (Referee test,
`scratch/ref_pencil_4.py`: for $\Phi_0=\arctan(\ln x)$, $I_0=(-\pi/2,\pi/2)$, $\Phi_1=\ln x$ and
$(a,b)=(30,40)$, $A_0(a,b)$ is **undefined** while $A_t(a,b)$ exists for every $t\in(0,1]$; Thm. 3.1
predicts such a point is never stationary, and the measured $N_t$ are
$-21.14,\,-3.742,\,-1.645,\,-1.160$ at $t=0.05,0.3,0.7,1$ — no zero, as (2.3) requires.)

**Theorem 3.2 (the pencil theorem, second strip; PROVED).** For every $t\in[0,1]$,
$$\boxed{\ \mathcal Z^{(2)}_t=\operatorname{Agr}(M)\ }$$
and $M_t(a,b)$ is independent of $t$ there. *Proof.* Verbatim, with $D^{(2)}_i$ and Lemma 1.2.
$\blacksquare$

**Corollary 3.3 ($\mathcal Z_t$ does not move; PROVED).** $\mathcal Z_t$ and $\mathcal Z_t^{(2)}$ are
**independent of $t$**. (For a general path they need not be: `stationary_rigidity.md` §3.)

**Corollary 3.4 (a pencil cannot wobble; PROVED).** Let $(a,b)\in\bigcap_t\operatorname{dom}A_t$.
Then either $(a,b)\in\operatorname{Agr}(A)$ and $t\mapsto A_t(a,b)$ is constant, or
$t\mapsto A_t(a,b)$ is **strictly monotone** on $[0,1]$, with
$\operatorname{sign}\partial_tA_t=\operatorname{sign}\bigl(A_1(a,b)-A_0(a,b)\bigr)$ for every $t$.
The same holds for $M_t$.

*Proof.* By Theorem 3.1, off $\operatorname{Agr}(A)$ the continuous function
$t\mapsto\partial_tA_t(a,b)$ never vanishes on $[0,1]$, hence has one sign, hence $A_t(a,b)$ is
strictly monotone; the sign is that of $A_1-A_0$. $\blacksquare$

*(Read against `wobble_selection.md`: the wobble — a rank curve leaving and re-entering a value — is
a **non-pencil** phenomenon. Any family exhibiting it is not a pencil of generators, whatever its
endpoints. This is a clean structural obstruction, and it is exactly why the counterexample paths of
`stationary_rigidity.md` §3 are built with a $t$-dependent bump weight $\lambda(t)$: for those,
$u_t=\ln-\mathrm{id}+\lambda'(t)\Theta$ **does** move with $t$, and (2.1)–(2.3) fail.)*

**Remark 3.5 (exactly which hypothesis of `stationary_rigidity.md` §2 the pencil replaces).**
That file needs, for a general path, (i) strict concavity of $w_t$ (Lemma 2.0), (ii) $w_t(0)<0$,
(iii) $\Phi_t(1)>0$, and (iv) the two end conditions (E$\infty$), (E0), to conclude
$\mathcal Z_t=\mathcal L_1$. **A pencil needs none of them** to conclude
$\mathcal Z_t=\operatorname{Agr}(A)$. The difference is precisely $\partial_tu_t=0$: for a general
path the numerator $N_t=u_t(a)+u_t(b)-u_t(y)$ involves a function $u_t$ that has no *a priori*
relation to $\Phi_t$, so its additivity locus must be controlled by a convexity argument; for a
pencil $u=\Phi_1-\Phi_0$ lies in the **same two-dimensional space** as $\Phi_t$, i.e.
$\operatorname{span}\{\Phi_0,\Phi_1\}\ni\Phi_t,u$, and "additive at $(a,b)$" is a linear condition on
that plane, so it is determined by any two independent members. §4 says what the concavity
hypothesis *does* buy: not exactness, but the **geometry** of $\operatorname{Agr}(A)$.

**Remark 3.6 (Construction A, immediately).** $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$:
$$\operatorname{Agr}(A)=\{a+b=ab\}=\mathcal L_1,\qquad
\operatorname{Agr}(M)=\{ab=a^b\}=\mathcal L_2^{\mathrm{full}} ,$$
by definition of the loci (`DEFINITIONS.md` §3.2 — the *full* locus in both cases, including
$\{b=1\}$ and the lower half $b<1$: the agreement set never sees the $b>1$ restriction of
`characterization.md`, which settles `rank_velocity.md` Rem. 0.2 in favour of
$\mathcal L_2^{\mathrm{full}}$ *by definition* rather than by inspection). Theorems 3.1–3.2 therefore
**re-prove `rank_velocity.md` Thm. 2.1 in three lines and for a reason** — $\mathcal L_i$ is the base
locus of the pencil — and simultaneously re-prove `stationary_rigidity.md` Cor. 2.6 and Cor. 4.6
without the concavity computation.

---

## 4. What strict concavity *does* buy: the geometry of the base locus

Theorem 3.1 identifies $\mathcal Z_t$ as a set. It says nothing about what that set *looks like*.
Strict concavity of $w_t$ — the hypothesis `stationary_rigidity.md` §2 needs for **exactness** — is
needed here only for **structure**, and in the pencil setting it becomes a $t$-independent
Wronskian condition on the pair $(\Phi_0,\Phi_1)$.

### 4.1 The concavity criterion is a Wronskian of the endpoints, and does not move

**Proposition 4.1 (the Wronskian is $t$-independent; PROVED).** With
$\omega_t:=u'/\Phi_t'$ and $\mathcal W_t:=u'\Phi_t''-u''\Phi_t'$ as in
`stationary_rigidity.md` §2, put
$$\mathbb W:=\Phi_0'\Phi_1''-\Phi_0''\Phi_1'\qquad(\text{the classical Wronskian of }\Phi_0',\Phi_1'
\text{, up to sign}).$$
Then $\mathcal W_t\equiv-\mathbb W$ for **every** $t$. Consequently, by
`stationary_rigidity.md` Lemma 2.0, the following are equivalent and **independent of $t$**:
$$w_t\ \text{strictly concave}\iff\omega_t\ \text{strictly decreasing}\iff\mathcal W_t>0
\iff\mathbb W<0\ \text{on }X .$$
Moreover $\mathbb W\equiv0$ on $X$ $\iff$ $\Phi_1=c\,\Phi_0+d$ for constants $c>0$ (forced by $\Phi_0',\Phi_1'>0$) and $d\in\mathbb R$ $\iff$ every
$w_t$ is affine.

*Proof.* $\mathcal W_t=(1-t)\mathcal W_0+t\mathcal W_1$ by linearity in $\Phi_t$, and
$$\mathcal W_1-\mathcal W_0=u'(\Phi_1''-\Phi_0'')-u''(\Phi_1'-\Phi_0')=u'u''-u''u'=0,$$
so $\mathcal W_t\equiv\mathcal W_0=u'\Phi_0''-u''\Phi_0'
=(\Phi_1'-\Phi_0')\Phi_0''-(\Phi_1''-\Phi_0'')\Phi_0'=\Phi_1'\Phi_0''-\Phi_1''\Phi_0'=-\mathbb W$.
For the last claim, $\mathbb W$ is the Wronskian of $f=\Phi_0'>0$ and $g=\Phi_1'>0$; $fg'-f'g\equiv0$
on an interval with $f>0$ gives $(g/f)'=0$, i.e. $\Phi_1'=c\Phi_0'$, and the converse is immediate.
The affineness statement is `stationary_rigidity.md` Rem. 1.6. $\blacksquare$

**Remark 4.2 (concave vs convex is a labelling choice for pencils).** Reversing the parameter
$t\mapsto1-t$ swaps $\Phi_0\leftrightarrow\Phi_1$ and sends $u\mapsto-u$, hence $w_t\mapsto-w_t$ and
$\mathbb W\mapsto-\mathbb W$, while leaving $A_t$ (up to reparametrisation), $\operatorname{Agr}(A)$
and $\mathcal Z_t$ **unchanged**. So "strictly concave" below always means "$\mathbb W$ has one
sign on $X$", and we normalise to the concave case; this is the pencil form of the parenthetical in
`stationary_rigidity.md` Lemma 2.0. *Examples:* Construction A has
$\mathbb W=1\cdot(-x^{-2})-0=-x^{-2}<0$ (concave, matching $\mathcal W_q=x^{-2}$ of Cor. 2.6 there);
the pencil $\Phi_0=-1/x,\ \Phi_1=\ln x$ of §6.2 has $\mathbb W=x^{-4}>0$ (convex — reverse $t$).

### 4.2 Endpoint reduction

**Proposition 4.3 (compute the base locus at whichever endpoint is convenient; PROVED).** With
$w_t=u\circ\Phi_t^{-1}$ on $I_t$ and $\mathcal E_{I}(w):=\{(s,\sigma)\in I^2:s+\sigma\in I,\
w(s+\sigma)=w(s)+w(\sigma)\}$,
$$\operatorname{Agr}(A)=(\Phi_t\times\Phi_t)^{-1}\bigl(\mathcal E_{I_t}(w_t)\bigr)
\qquad\text{for every }t\in[0,1],$$
in particular for $t=0$: $\operatorname{Agr}(A)=(\Phi_0\times\Phi_0)^{-1}(\mathcal E_{I_0}(w_0))$
with $w_0=u\circ\Phi_0^{-1}$. *Proof.* Theorem 3.1 combined with Corollary 2.3. $\blacksquare$

*This is a genuine simplification: for Construction A take $t=0$, where $\Phi_0=\mathrm{id}$,
$I_0=(0,\infty)$ and $w_0=u=\ln x-x$, so that $\mathcal E$ is computed with **no** Lambert function
in sight. See §6.1.*

### 4.3 The structure theorem and the pencil form of (E$\infty$)/(E0)

**Theorem 4.4 (structure of $\operatorname{Agr}(A)$ under strict concavity; PROVED —
`stationary_rigidity.md` Thm. 2.1 with Rem. 2.7).** Fix $t$ and assume
$I_t\in\{\mathbb R,\ (0,\infty),\ (-\infty,0)\}$ — this is exactly the generality that is used, and
it is not a restriction in practice: every pencil in §6 is of this kind, and a $\sigma>0$ slice
needs $\sup I_t=+\infty$, a $\sigma<0$ slice needs $\inf I_t=-\infty$, so a finite non-zero endpoint
contributes nothing. *(A general $I_t=(m,M)$ with $M<\infty$ genuinely breaks the statement below:
$\lim_{s\to(M-\sigma)^-}h(s)=w(M-\sigma)+w(\sigma)-w(M^-)$, which is **not** $E_+(\sigma)$.)*
Write $I_t=(m,M)$ and assume $w:=w_t$ is $C^1$ and strictly concave on $I_t$ with
$\ell_0:=\lim_{s\to0,\,s\in I_t}w(s)<0$ (so $\ell_0=w(0)$ when $I_t=\mathbb R$).
Put $\kappa_\pm:=\lim_{x\to\sup X,\ \inf X}\omega_t(x)$ — equivalently $\kappa_+=\lim_{s\to M}w'(s)$,
$\kappa_-=\lim_{s\to m}w'(s)$, allowed to be $\mp\infty$ — and $E_\pm(\sigma):=w(\sigma)-\kappa_\pm\sigma$,
**with the conventions of `stationary_rigidity.md` Thm. 2.1: $E_+\equiv+\infty$ on $\sigma>0$ if
$\kappa_+=-\infty$, and $E_-\equiv+\infty$ on $\sigma<0$ if $\kappa_-=+\infty$.** *(The conventions
are needed, not decorative: Construction A at $t=1$ has $w_1(s)=s-e^{s}$ and $\kappa_+=-\infty$, and
the correct $\sigma^*=0$ — i.e. $\operatorname{Agr}(A)=\mathcal L_1$ read in the chart $\sigma=\ln b$
— comes out only through them.)* Then:

1. each slice $\{s:F_t(s,\sigma)=0\}$, $\sigma\neq0$, has **at most one** point;
2. the slice at $\sigma>0$ is nonempty iff $E_+(\sigma)>0$; the slice at $\sigma<0$ is nonempty iff
   $E_-(\sigma)>0$. *(The hypothesis $\ell_0<0$ is used in **both** cases: when $m$ is finite it is
   the value $h(m^+)$ itself, and when $m=-\infty$ it is what forces $E_-(\sigma)<E_-(0)=\ell_0<0$
   for $\sigma>0$, so that the left-hand limit is negative either way.)*
3. with $\sigma^*:=\inf\{\sigma>0:E_+(\sigma)>0\}$, $\sigma^{**}:=\sup\{\sigma<0:E_-(\sigma)>0\}$,
   $$\mathcal E_{I_t}(w_t)=\{(\gamma(\sigma),\sigma):\sigma>\sigma^*\}\ \sqcup\
   \{(\gamma(\sigma),\sigma):\sigma<\sigma^{**}\},$$
   two disjoint $C^1$ graphs, symmetric in $(s,\sigma)$, either possibly empty.
   **Hence $\operatorname{Agr}(A)$ is a union of at most two symmetric $C^1$ curves in $X^2$** —
   never $2$-dimensional, never with isolated extra branches.

*Proof.* `stationary_rigidity.md` Thm. 2.1 verbatim on $I_t=\mathbb R$. For $I_t=(0,\infty)$ or
$(-\infty,0)$ (Rem. 2.7 there): take $\sigma>0$, so necessarily $M=+\infty$; $h(s)=F_t(s,\sigma)$ is
strictly increasing on $(m,\infty)$ with $h(+\infty)=E_+(\sigma)$ (mean value theorem, as there,
including the $\kappa_+=-\infty$ case, where $h\to+\infty$) and $h(m^+)=\ell_0<0$ when $m=0$ (since
$h(0^+)=w(0^+)+w(\sigma)-w(\sigma)$), resp. $h(-\infty)=E_-(\sigma)<E_-(0)=\ell_0<0$ when
$m=-\infty$. Mirror for $\sigma<0$. $\blacksquare$

**Definition 4.5 (the end conditions for a general pencil).** Let $L\subseteq\operatorname{Agr}(A)$
be a *prescribed* locus which, under $\Phi_t\times\Phi_t$, is a graph over
$\sigma\in(\sigma_L,\infty)$ with $\sigma_L:=\inf\{\Phi_t(b):(a,b)\in L\}>0$, and set
$a_L:=\Phi_t^{-1}(\sigma_L)$ (the limiting first coordinate along $L$). Then
$$\textbf{(E}\infty\textbf{)}_L:\quad \sigma^*=\sigma_L\iff E_+(\sigma_L)=0\iff u(a_L)=\kappa_+\Phi_t(a_L),$$
$$\textbf{(E0)}:\quad \sigma^{**}=-\infty\iff\kappa_-\ \text{finite and}\
\lim_{x\to\inf X}\bigl[u(x)-\kappa_-\Phi_t(x)\bigr]\le0 .$$
For $L=\mathcal L_1$ and Construction A, $\sigma_L=\Phi_t(1)$ and $a_L=1$: these are literally
(E$\infty$) and (E0) of `stationary_rigidity.md` Thm. 2.4.

**Theorem 4.6 (exactness against a prescribed locus; PROVED).** Under the hypotheses of Thm. 4.4 and
Def. 4.5, $\operatorname{Agr}(A)=L$ $\iff$ (E$\infty$)$_L$ and (E0). Since
$\mathcal Z_t=\operatorname{Agr}(A)$ for every $t$ (Theorem 3.1), also $\mathcal Z_t=L\iff$
(E$\infty$)$_L$ and (E0), **for one $t$ iff for all $t$**.
*Proof.* `stationary_rigidity.md` Thm. 2.4 with $\mathcal L_1$ replaced by $L$ and $\Phi_t(1)$ by
$\sigma_L$: $L\subseteq\operatorname{Agr}(A)$ gives $\sigma^*\le\sigma_L$ by Thm. 4.4(2)–(3), so the
excess $\operatorname{Agr}(A)\setminus L$ consists exactly of the slices over
$(\sigma^*,\sigma_L]$ and over $(-\infty,\sigma^{**})$. The final clause holds because
$\operatorname{Agr}(A)$ and $L$ are $t$-independent sets. $\blacksquare$

### 4.4 When is (E$\infty$) automatic? — the pencil end lemma

`stationary_rigidity.md` Lemma 2.3 proved $\Phi(1)=\lim_{x\to\infty}\Phi'(x)$ *from* (F1), i.e. from
the specific geometry of $\mathcal L_1$ (as $a\to1^+$ on $\mathcal L_1$, $b\to\infty$ and $c-b=a$),
and Cor. 2.5 deduced (E$\infty$) from it. A general pencil has no (F1). The correct replacement uses
only the base locus itself, and is in fact *sharper* (it needs the limit of the **ratio**
$u'/\Phi_t'$, not the two limits $\lambda_u,\lambda_\Phi$ separately).

**Lemma 4.7 (pencil end identity; PROVED).** Fix $t\in[0,1]$. Let $\beta\in\{\inf X,\sup X\}$ and
suppose
1. there are $(a_n,b_n)\in\operatorname{Agr}(A)$ with $b_n\to\beta$ and $a_n\to a_0\in X$ with
   $\Phi_t(a_0)\neq0$;
2. $c_n:=A_t(a_n,b_n)\to\beta$ — *automatic when $|\Phi_t|\to\infty$ at $\beta$: then
   $\Phi_t(c_n)=\Phi_t(a_n)+\Phi_t(b_n)$ with $\Phi_t(a_n)\to\Phi_t(a_0)$ finite and
   $|\Phi_t(b_n)|\to\infty$ forces $|\Phi_t(c_n)|\to\infty$, i.e. $c_n\to\beta$*;
3. $\omega_t=u'/\Phi_t'$ has a limit $\kappa_\beta\in\mathbb R$ at $\beta$.

Then
$$\boxed{\ u(a_0)=\kappa_\beta\,\Phi_t(a_0),\quad\text{i.e.}\quad E_{\pm}\bigl(\Phi_t(a_0)\bigr)=0\ }$$
($E_+$ if $\beta=\sup X$, $E_-$ if $\beta=\inf X$). If moreover $w_t$ is strictly concave **and
$\ell_0<0$ as in Thm. 4.4** — the second clause is what puts $E_\pm(0)=\ell_0<0$, hence places the
zero on the correct side of $0$ and lets it be *identified* with $\sigma^*$ (resp. $\sigma^{**}$) —
then $E_\pm$ is strictly monotone, so $\Phi_t(a_0)$ is its **unique** zero and
$\sigma^*=\Phi_t(a_0)$ (resp. $\sigma^{**}=\Phi_t(a_0)$): **(E$\infty$)$_L$ holds for
$L=$ the branch ending at $\beta$.**

*Proof.* $(a_n,b_n)\in\operatorname{Agr}(A)$ means $\Phi_0$ **and** $\Phi_1$ are additive at
$(a_n,b_n)$ with common value $c_n$; hence so are the linear combinations $\Phi_t$ and $u$:
$$\Phi_t(c_n)-\Phi_t(b_n)=\Phi_t(a_n),\qquad u(c_n)-u(b_n)=u(a_n).$$
For large $n$, $\Phi_t(a_n)\ne0$, so $c_n\ne b_n$, and Cauchy's mean value theorem on the interval
with endpoints $b_n,c_n\subset X$ (legitimate: $\Phi_t'>0$ there) gives $\xi_n$ strictly between
them with
$$\frac{u(a_n)}{\Phi_t(a_n)}=\frac{u(c_n)-u(b_n)}{\Phi_t(c_n)-\Phi_t(b_n)}
=\frac{u'(\xi_n)}{\Phi_t'(\xi_n)}=\omega_t(\xi_n).$$
By (1)–(2), $\xi_n\to\beta$, so the right side $\to\kappa_\beta$ by (3); the left side
$\to u(a_0)/\Phi_t(a_0)$ by continuity. Unwinding $E_\pm(\sigma)=w_t(\sigma)-\kappa_\pm\sigma$ at
$\sigma=\Phi_t(a_0)$, where $w_t(\sigma)=u(a_0)$, gives $E_\pm(\Phi_t(a_0))=0$. $\blacksquare$

*Checks.* Construction A ($\beta=\infty$, $a_0=1$): $\omega_q(x)=\frac{1-x}{(1-q)x+q}\to-\frac1{1-q}
=\kappa_+$ and $u(1)=-1=\kappa_+\Phi_q(1)=-\frac{1-q}{1-q}$. ✓
Pencil 2 of §6.2 ($\beta=0^+$, $a_0=1$): $\omega_t(x)=\frac{x-1}{tx+1-t}\to-\frac1{1-t}=\kappa_-$ and
$u(1)=1=\kappa_-\Phi_t(1)=-\frac{1}{1-t}\cdot(-(1-t))$. ✓

### 4.5 The verdict, stated without hedging

**(a) For exactness, neither end condition is ever needed.** $\mathcal Z_t=\operatorname{Agr}(A)$
holds for every pencil and every $t$ (Theorem 3.1). (E$\infty$)/(E0) never enter. **[PROVED]**

**(b) (E$\infty$) is automatic exactly when the base locus reaches the boundary of $X^2$ with an
interior limit, and $\omega_t$ has a limit there** (Lemma 4.7). This is the honest pencil-general
version of `stationary_rigidity.md` Lemma 2.3/Cor. 2.5: the extra hypothesis that makes (E$\infty$)
automatic is *not* "analyticity" or "(F1)", it is
$$\exists\,(a_n,b_n)\in\operatorname{Agr}(A):\ b_n\to\partial X,\ a_n\to a_0\in X,
\qquad\text{plus }\lim_{\beta}u'/\Phi_t'\ \text{exists.}$$
Both are visibly satisfied by Construction A and by the pencil of §6.2, and both can fail: if
$\operatorname{Agr}(A)=\varnothing$ (Rem. 6.4) there is no end at all and (E$\infty$)$_L$ is vacuous; if
$\operatorname{Agr}(A)$ is a **compact** curve inside $X^2$ then $\sigma^*$ is not pinned by any end
identity. **[PROVED]**

**(c) (E0) is *not* automatic, and cannot be made so by any hypothesis at the far end.** It says the
base locus has no *second* branch, i.e. that $\Phi_0$ and $\Phi_1$ do not agree a second time near
the other end of $X$ — a condition on $\Phi_0,\Phi_1$ on $(0,1]$, precisely the interval on which
(F1)/(F2) impose nothing (`characterization.md` §1, "Note on domains"). For a pencil it is at least
*decidable in closed form*: it is the sign condition $\lim_{x\to\inf X}[u-\kappa_-\Phi_t]\le0$ of
Def. 4.5, or, better, **one of the two sides of Theorem 4.4 is vacuous whenever some endpoint image $I_0=\Phi_0(X)$ is a
half-line** — the $\sigma<0$ side if $I_0=(0,\infty)$, the $\sigma>0$ side if $I_0=(-\infty,0)$ — and
then the corresponding end condition holds for free (Cor. 4.8, and §6.2 for the mirrored case). **[PROVED]**

**Corollary 4.8 (a clean sufficient condition, and the four-line proof of Construction A's
exactness; PROVED).** Suppose $\Phi_0(X)=(0,\infty)$ (e.g. $\Phi_0=\mathrm{id}$), $w_0=u\circ\Phi_0^{-1}$
is strictly concave with $\lim_{s\to0^+}w_0(s)<0$, and $\kappa_+=\lim_{s\to\infty}w_0'(s)$ is finite.
Then **(E0) is vacuous** — the $\sigma<0$ side of Thm. 4.4 is empty *as a set*, not merely killed by
a sign condition — $\operatorname{Agr}(A)$ is the single symmetric $C^1$ curve
$\{(\gamma(\sigma),\sigma):\sigma>\sigma^*\}$ with $\sigma^*$ the unique zero of
$E_+(\sigma)=w_0(\sigma)-\kappa_+\sigma$ *if $E_+$ has a zero at all* (otherwise $\sigma^*=+\infty$
and $\operatorname{Agr}(A)=\varnothing$), and $\mathcal Z_t=\operatorname{Agr}(A)$ for every $t$.
*Construction A:* $w_0=\ln x-x$, $w_0''=-x^{-2}<0$, $w_0(0^+)=-\infty<0$, $\kappa_+=\lim(1/x-1)=-1$,
so $E_+(\sigma)=\ln\sigma-\sigma+\sigma=\ln\sigma$, whose unique zero is $\sigma^*=1$: the branch is
over $b\in(1,\infty)$ and is $\{a+b=ab\}=\mathcal L_1$. **This replaces the Lambert-function
computation of `stationary_rigidity.md` Cor. 2.6 by four lines with no $\Phi_q^{-1}$ at all.**
$\blacksquare$

---

## 5. Strip 2, and the "both strips" statement

### 5.1 The second strip

Theorem 3.2 already gives $\mathcal Z^{(2)}_t=\operatorname{Agr}(M)$ unconditionally. The structural
companion is `stationary_rigidity.md` Thm. 4.4, specialised:

**Theorem 5.1 (structure of $\operatorname{Agr}(M)$; PROVED — Thm. 4.4 there, specialised).** Fix
$t$, assume $w:=w_t$ strictly concave with $\ell_0<0$ (Thm. 4.4's hypothesis; $w(0)$ need not be
defined — Pencil 2 at $t=0$ has $0\notin I_0$), and put $T(r):=r\,w'(r)-w(r)$, so $T(0)=-\ell_0>0$
and $T'(r)=r\,w''(r)$ — $T$ is the derivative test that produces the unimodality of $b\mapsto
w(bs)/b$ in the cited proof. For $s=\Phi_t(a)\neq0$ the slice $\{b>0:\Lambda_t(s,b)=0\}$ always
contains $b=1$ and contains **at most one** further point **counted with multiplicity**, present iff
$E_+(s)>0$ ($s>0$) resp. $E_-(s)>0$ ($s<0$) — *the same $E_\pm$ as on strip 1*.
**The multiplicity caveat is not vacuous** (`stationary_rigidity.md` Thm. 4.4, referee round 1
there): at the single $s=r^*$ where $T$ changes sign, the second root *coincides with* $b=1$ and the
slice is $\{1\}$ even though $E_+(r^*)>0$; for Construction A this is $a=e$, matching
$\mathcal L_2^{\mathrm{full}}\cap\{a=e\}=\{b=1\}$ (the equation $e^{b-1}=b$ has $b=1$ as a double
root). So "present" must be read with multiplicity, not as "a second *distinct* point exists".
Consequently $\operatorname{Agr}(M)$ is
$$\{b=1\}\ \cup\ \{\text{at most one graph }b=\beta(a)\},$$
and $\operatorname{Agr}(M)=L^{(2)}$ for a prescribed $L^{(2)}$ iff (E$\infty$)$_{L}$ and (E0) — the
**same** two conditions as on strip 1 (`stationary_rigidity.md` Cor. 4.5).

**Remark 5.2 (the universal branches).** For **every** pencil and every generator,
$M_t(a,1)=\Phi_t^{-1}(\Phi_t(a))=a$, so
$$\{b=1\}\subseteq\operatorname{Agr}(M)=\mathcal Z^{(2)}_t\qquad\text{always}$$
(`no_go.md` Rem. 3.1; `rank_velocity.md` Rem. 2.6). Strip 1 has an analogue only conditionally:
$A_t(a,b)=a$ forces $\Phi_t(b)=0$, i.e. $b=e_t:=\Phi_t^{-1}(0)$, the moving identity; and
$$\{(a,e):a\in X\}\subseteq\operatorname{Agr}(A)\iff \Phi_0(e)=\Phi_1(e)=0
\iff e_t\ \text{is the same point for all }t .$$
So *the first strip has a universal horizontal branch precisely when the two endpoint generators
share a zero* — a condition on the pencil, not on either endpoint alone. Construction A fails it
($\Phi_0=\mathrm{id}$ has no zero in $X$; $e_q=W(\alpha)/\alpha$ genuinely moves,
`DEFINITIONS.md` §2), which is exactly `rank_velocity.md` Rem. 2.6's observation, now with its
reason.

### 5.2 Both strips

**Theorem 5.3 (the both-strips statement; PROVED).** Let $(\Phi_t)$ be a pencil. Then,
**unconditionally**, for $(a,b)\in X\times X$:
$$\boxed{\ \partial_tA_t(a,b)=0\ \text{and}\ \partial_tM_t(a,b)=0\ \text{for every }t\in[0,1]
\iff (a,b)\in\operatorname{Agr}(A)\cap\operatorname{Agr}(M),\ }$$
and there $A_t(a,b)$ and $M_t(a,b)$ are each constant in $t$.

**Assume in addition that the junction is consistent:**
$$\textbf{(J)}\qquad A_1=M_0\ \text{ on }\operatorname{dom}A_1\cap\operatorname{dom}M_0$$
— *this is a hypothesis, not a remark*; it is what makes the glued rank curve $H_{1+t}:=A_t$,
$H_{2+t}:=M_t$ on $[1,3]$ (`DEFINITIONS.md` §2 rank convention) well defined. It holds for
Construction A, where $A_1=M_0=ab$, and **fails for Pencil 2 of §6.2**, where $A_1(a,b)=ab$ but
$M_0(a,b)=a/b$. Under (J),
$$\boxed{\ \partial_r\bigl(a[r]b\bigr)=0\ \text{for every }r\in[1,3]
\iff (a,b)\in\operatorname{Agr}(A)\cap\operatorname{Agr}(M),\ }$$
and on that set $a[r]b$ is **constant** in $r$, equal to the common endpoint value; so the set of
pairs whose rank curve is not merely continuous but constant across the junction $r=2$ is exactly
$\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$.
*Proof.* The unconditional display is Theorems 3.1–3.2 with Lemmas 1.1–1.2 applied on each strip.
Under (J) the two constant values agree at $r=2$, so the glued curve is constant on $[1,3]$; without
(J) it jumps there even at a both-strips stationary pair — §6.2 exhibits the jump numerically
($0.2114\ldots$ against $0.4361\ldots$). $\blacksquare$

**Corollary 5.4 (Construction A: $2[r]2=4$; PROVED).** For $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$,
$$\operatorname{Agr}(A)\cap\operatorname{Agr}(M)=\mathcal L_1\cap\mathcal L_2^{\mathrm{full}}=\{(2,2)\}$$
by `rank_velocity.md` Lemma 2.5, so $(2,2)$ is the **unique** pair with $a[r]b$ constant on all of
$[1,3]$, and $2[r]2=4$. *The pencil reading of this: $2+2=2\cdot2=2^2=4$ says exactly that $(2,2)$
lies in the base locus of the pencil on both strips; Theorem 5.3 says base locus $=$ stationary set;
so $2[r]2=4$ is not a coincidence of the endpoints but the statement that the rank flow fixes
$(2,2)$.* $\blacksquare$

**Remark 5.5 (what the intersection is in general).** $\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$
is the set where $\Phi_0$ and $\Phi_1$ impose the same relation on *both* the additive and the
multiplicative transport. It is generically $0$-dimensional (two curves in a surface), it always
misses $\{b=1\}$ unless $A_0(a,1)=A_1(a,1)$, and it can be empty. §6.2 computes it in closed form
for a second pencil, where it is again a single point but **not** $(2,2)$.

---

## 6. Three worked examples

### 6.1 Construction A — the motivating instance [PROVED]

$X=(0,\infty)$, $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$, $\Phi_q=(1-q)x+q\ln x$, $u=\ln x-x$,
$\mathbb W=-x^{-2}<0$ (Prop. 4.1: $w_q$ strictly concave for every $q$, no computation of
$\Phi_q^{-1}$ required).

* **Base locus.** $\operatorname{Agr}(A)=\{a+b=ab\}=\mathcal L_1$,
  $\operatorname{Agr}(M)=\{ab=a^b\}=\mathcal L_2^{\mathrm{full}}$ (Rem. 3.6).
* **Exactness.** $\mathcal Z_q=\mathcal L_1$ and $\mathcal Z^{(2)}_q=\mathcal L_2^{\mathrm{full}}$ for
  every $q\in[0,1]$, by Theorems 3.1–3.2 — three lines, no concavity, no end conditions. This is
  `rank_velocity.md` Thm. 2.1 and `stationary_rigidity.md` Cor. 2.6 / Cor. 4.6.
* **Structure.** By Cor. 4.8 at $t=0$: $w_0=\ln x-x$ is strictly concave, $w_0(0^+)=-\infty<0$,
  $\kappa_+=-1$, $E_+(\sigma)=\ln\sigma$, $\sigma^*=1$, (E0) vacuous since $I_0=(0,\infty)$. So
  $\mathcal L_1$ is a single symmetric $C^1$ curve, a graph over $b\in(1,\infty)$. Lemma 4.7 with
  $\beta=\infty$, $a_0=1$, $\kappa_+=-1/(1-q)$ recovers (E$\infty$) as an identity.
* **Both strips.** $\operatorname{Agr}(A)\cap\operatorname{Agr}(M)=\{(2,2)\}$ (Cor. 5.4), whence
  $2[r]2=4$ for all $r\in[1,3]$.

### 6.2 A second explicit pencil: $\Phi_0=-1/x$, $\Phi_1=\ln x$ — Construction A in two inversion charts [PROVED, checked NUMERICAL]

$X=(0,\infty)$. $\Phi_t(x)=-\dfrac{1-t}x+t\ln x$, $\Phi_t'=\dfrac{1-t}{x^2}+\dfrac tx>0$;
$I_0=(-\infty,0)$ and $I_t=\mathbb R$ for $t\in(0,1]$. $u=\ln x+1/x$.
$$\mathbb W=\Phi_0'\Phi_1''-\Phi_0''\Phi_1'=\frac1{x^2}\Bigl(-\frac1{x^2}\Bigr)
-\Bigl(-\frac2{x^3}\Bigr)\frac1x=\frac1{x^4}>0,$$
so by Prop. 4.1 every $w_t$ is strictly **convex**; by Rem. 4.2 apply §4 to $-w_t$ (equivalently
reverse $t$).

**Closed-form inverse.** For $t\in(0,1)$, substituting $y=\dfrac{1-t}{tx}$ turns $\Phi_t(x)=s$ into
$y+\ln y=-\dfrac st+\ln\dfrac{1-t}t$, hence
$$\boxed{\ \Phi_t^{-1}(s)=\frac{1-t}{t\,W\!\bigl(\tfrac{1-t}t\,e^{-s/t}\bigr)}\ }\qquad
(\Phi_0^{-1}(s)=-1/s,\ \Phi_1^{-1}(s)=e^{s}),$$
with $W$ the principal Lambert branch (`DEFINITIONS.md` §2). *(Verified to $10^{-40}$, group 2 of
`tests/test_pencil.py`.)*

**The two agreement sets, in closed form.**
$$A_0(a,b)=\frac{ab}{a+b},\quad A_1(a,b)=ab\ \Longrightarrow\
\boxed{\ \operatorname{Agr}(A)=\{(a,b)\in X^2:\ a+b=1\}\ }$$
$$M_0(a,b)=\frac ab,\quad M_1(a,b)=a^b\ \Longrightarrow\
\boxed{\ \operatorname{Agr}(M)=\{b=1\}\cup\bigl\{\bigl(b^{1/(1-b)},b\bigr):b>0,\ b\ne1\bigr\}\ }$$
(from $a^{b-1}=1/b$; the branch $\{b=1\}$ is the universal one of Rem. 5.2). So the base locus of the
first strip is a **straight segment**, and Theorem 3.1 says: *for every $t$, the stationary set of
this pencil's first strip is exactly the line $a+b=1$.*

**Endpoint reduction (Prop. 4.3 at $t=0$) — and why this is Construction A in the mirror.**
$w_0(s)=u(-1/s)=-\ln(-s)-s$; with $z:=-s>0$, $-w_0=\ln z-z$, *the same function as Construction A's
$w_0$*. Its additivity locus is $\ln z_1+\ln z_2=\ln(z_1+z_2)$ with $z_i=1/a,1/b$, i.e.
$\frac1{ab}=\frac1a+\frac1b$, i.e. $a+b=1$. Indeed $x\mapsto1/x$ conjugates this pencil to
Construction A, in the following precise sense.

**Lemma 6.2 (inversion covariance — full on strip 1, half on strip 2; PROVED).** Let
$\iota(x)=1/x$ and let $\Phi=-\Psi\circ\iota$ for a generator $\Psi$ on $(0,\infty)$ (so
$\Phi^{-1}(s)=1/\Psi^{-1}(-s)$, and $\Phi\mapsto-\Phi$ is a gauge). Then
$$A_\Phi(a,b)=\frac1{A_\Psi\bigl(\tfrac1a,\tfrac1b\bigr)},\qquad
M_\Phi(a,b)=\frac1{M_\Psi\bigl(\tfrac1a,\ b\bigr)} .$$
*Proof.* $A_\Phi(a,b)=\Phi^{-1}(-\Psi(1/a)-\Psi(1/b))=1/\Psi^{-1}(\Psi(1/a)+\Psi(1/b))$; and
$M_\Phi(a,b)=\Phi^{-1}(-b\Psi(1/a))=1/\Psi^{-1}(b\,\Psi(1/a))$ — **$b$ rides through untouched
precisely *because* it is a scalar and not a carrier point** (`DEFINITIONS.md` §2, slot types).
$\blacksquare$ Consequently
$$\operatorname{Agr}(A)=\{(1/a,1/b):(a,b)\in\operatorname{Agr}(A_\Psi\text{-pencil})\},\qquad
\operatorname{Agr}(M)=\{(1/a,b):(a,b)\in\operatorname{Agr}(M_\Psi\text{-pencil})\}:$$
*strip 1 is conjugated by the **full** inversion $(a,b)\mapsto(1/a,1/b)$, strip 2 by the **half**
inversion $(a,b)\mapsto(1/a,b)$.*

Here $\Phi_t(x)=-\Phi^{A}_{t}(1/x)$ with the *same* $t$ (residual $0$ at 40 dps), so Lemma 6.2
applies with $\Psi=\Phi^A_t$ at every $t$: $\operatorname{Agr}(A)=\{a+b=1\}$ is the full-inversion
image of $\mathcal L_1$, and $\operatorname{Agr}(M)$ **is** the half-inversion image of
$\mathcal L_2^{\mathrm{full}}$ — as the file's own display shows, since
$b^{1/(1-b)}=1/b^{1/(b-1)}$ (residual $0$; group 9). *(An earlier draft asserted that inversion does
not conjugate $M_t$; that was wrong, and the scalar slot is exactly why. Referee round 1, §3.2:
at $t=0.42$, $(a,b)=(1.9,2.6)$, $M^{P2}_t=1.7584369090977753119=1/M^{CA}_t(1/a,b)$ to all 20 printed
digits.)*

**So Pencil 2 is not an independent second example: it is Construction A read in two different
inversion charts.** It is kept because it is a clean worked instance of Lemma 6.2 and because the
*two charts differ*: the full inversion sends $(2,2)\mapsto(1/2,1/2)$ while the half inversion sends
it to $(1/2,2)$, so the **intersection** $\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$ is the
image of $\mathcal L_1\cap\mathcal L_2^{\mathrm{full}}=\{(2,2)\}$ under *neither*. Numerically:
$(1/2,2)\in\operatorname{Agr}(M)$ (indeed $a/b=a^b=1/4$) but $a+b=5/2\neq1$, and
$(1/2,1/2)\in\operatorname{Agr}(A)$ but not in $\operatorname{Agr}(M)$ (defect $0.141$). *That* is
why the both-strips point below is $(a^*,b^*)\neq(1/2,1/2)$, and it is the same failure of alignment
that breaks hypothesis (J) of Thm. 5.3. A pencil genuinely inequivalent to Construction A would be,
e.g., $(\sqrt x,\ln x)$; §6.3 supplies one, and it is inequivalent for a stronger reason
($\mathbb W$ changes sign, which no conjugation can do to Construction A).

**End conditions, explicitly.** $\omega_t(x)=\dfrac{u'}{\Phi_t'}=\dfrac{x-1}{tx+1-t}$, strictly
increasing (convex case), with $\kappa_+=\omega_t(\infty)=1/t$ and $\kappa_-=\omega_t(0^+)=-1/(1-t)$.
Theorem 4.4 is applied to the concave function $\widehat w_t:=-w_t$, whose end slopes are
$\widehat\kappa_\pm=-\kappa_\pm$, so that
$\widehat E_\pm(\sigma)=\widehat w_t(\sigma)-\widehat\kappa_\pm\sigma=-u(x)+\kappa_\pm\Phi_t(x)$ at
$\sigma=\Phi_t(x)$. **For $t\in(0,1)$** (at $t=0$, $\kappa_+=+\infty$ and $I_0=(-\infty,0)$ has no
$\sigma>0$ anyway) one computes **exactly**
$$\widehat E_+(\sigma)=-u(x)+\frac{\Phi_t(x)}t=-\frac1{tx}<0\ \ \text{for all }x>0,\qquad
\widehat E_-(\sigma)=-u(x)-\frac{\Phi_t(x)}{1-t}=-\frac{\ln x}{1-t}.$$
Hence $\sigma^*=+\infty$ — **there is no branch on the $\sigma>0$ side, the (E0)-analogue holds** —
and $\widehat E_-$ vanishes exactly at $x=1$, so $\sigma^{**}=\Phi_t(1)=-(1-t)$: the single branch
lies over $b<1$, which is $\{a+b=1\}$. This is (E$\infty$), and Lemma 4.7 predicts it without
computation: along $\{a+b=1\}$, $b\to0^+$ forces $a\to a_0=1$, and
$u(1)=1=\kappa_-\Phi_t(1)=\bigl(-\tfrac1{1-t}\bigr)\bigl(-(1-t)\bigr)$. ✓

**Both strips.** $\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$: the branch $b=1$ misses
$a+b=1$ (it would need $a=0$), and on $a=1-b$ the second branch gives $(1-b)^{1-b}=b$, i.e.
$b=a^a$ with $a+a^a=1$. **That equation has exactly one root in $(0,1)$** [PROVED]: taking logs,
$a+a^a=1\iff\varphi(a):=a\ln a-\ln(1-a)=0$, and $\varphi''(a)=\frac1a+\frac1{(1-a)^2}>0$, so
$\varphi$ is strictly convex; it extends continuously to $[0,1)$ with $\varphi(0)=0$, has
$\varphi'(0^+)=-\infty$ (so $\varphi<0$ just right of $0$) and $\varphi(1^-)=+\infty$. A strictly
convex function has at most two zeros on $[0,1)$; one of them is $a=0$, so exactly one lies in
$(0,1)$, and it exists by the sign change:
$$a^*=0.30365912702996605125,\qquad b^*=(a^*)^{a^*}=0.69634087297003394875\qquad(a^*+b^*=1),$$
$$A_t(a^*,b^*)\equiv a^*b^*=0.21145026160\ldots,\qquad M_t(a^*,b^*)\equiv a^*/b^*=0.43607827548\ldots
\quad\text{for every }t .$$
*(30 dps, group 5.)* **Honest caveat:** here $A_1(a,b)=ab\neq a/b=M_0(a,b)$, so **hypothesis (J) of
Thm. 5.3 fails** and this pencil does not assemble into a rank curve across $r=2$: at $(a^*,b^*)$ the
glued curve is constant at $0.21145\ldots$ on $[1,2]$ and constant at $0.43608\ldots$ on $[2,3]$, and
jumps between them. The two strips are two separate pencils sharing their generator family, and by
Lemma 6.2 they are Construction A's two strips read in *different* charts — which is exactly the
reason (J) fails. What survives is Thm. 5.3's unconditional display: $(a^*,b^*)$ is the unique pair
stationary on **both** strips simultaneously — the structural analogue of $(2,2)$, with a different
number and without the rank-curve interpretation.

### 6.3 Sharpness: a pencil violating strict concavity, with two extra stationary curves

*This example shows exactly what strict concavity is and is not responsible for.*

Let $X=(0,\infty)$, $\Phi_0=\mathrm{id}$ and
$$\Phi_1(x)=G(x):=\ln x+\varepsilon\sin(\omega\ln x),\qquad
\omega:=\frac\pi{\ln2}=4.5323601418\ldots,\qquad \varepsilon:=\frac{0.9}\omega=0.1985720401\ldots$$

* **It is a legitimate pencil.** $G'(x)=\dfrac{1+\varepsilon\omega\cos(\omega\ln x)}x>0$ since
  $\varepsilon\omega=0.9<1$, and $G(x)\to\pm\infty$ as $x\to\infty,0^+$ (the sine is bounded), so $G$
  is a $C^\infty$ generator onto $\mathbb R$; $\Phi_t'=(1-t)+tG'>0$ for all $t\in[0,1]$.
* **Strict concavity fails.** $\mathbb W=\Phi_0'\Phi_1''-\Phi_0''\Phi_1'=G''$ and
  $$G''(x)=-\frac{1+\varepsilon\omega\cos(\omega\ln x)+\varepsilon\omega^2\sin(\omega\ln x)}{x^2},$$
  whose numerator has amplitude $\varepsilon\omega^2=4.079\ldots\gg1$ in the $\sin$ term: e.g.
  $G''(0.3)=-51.22$, $G''(0.6)=+7.25$, $G''(3)=+0.2997$, $G''(5)=-0.1974$. So $\mathbb W$ changes
  sign, and by Prop. 4.1 no $w_t$ is concave or convex — Theorem 4.4 does not apply for any $t$.
* **The base locus, in closed form on the diagonal.** With $\Phi_0=\mathrm{id}$, Prop. 4.3 gives
  $\operatorname{Agr}(A)=\{(a,b):u(a)+u(b)=u(a+b)\}$ with $u=G-\mathrm{id}$, i.e. simply
  $$\operatorname{Agr}(A)=\{(a,b):G(a)+G(b)=G(a+b)\}.$$
  On the diagonal, writing $v=\ln a$ and using $\sin(\theta+\pi)=-\sin\theta$ (this is why
  $\omega\ln2=\pi$ was chosen),
  $$2G(a)-G(2a)=v-\ln2+3\varepsilon\sin(\omega v)=:\rho(v),$$
  which is **odd about $v=\ln2$**. Its zeros are $v=\ln2$ and $v=\ln2\pm h^*$ with
  $h^*=\theta^*/\omega$ and $\theta^*$ the unique positive root of $\theta=2.7\sin\theta$;
  equivalently
  $$\boxed{\ a\in\bigl\{2^{1-\theta^*/\pi},\ 2,\ 2^{1+\theta^*/\pi}\bigr\}
  =\{1.2326998819061\ldots,\ 2,\ 3.2449098590117\ldots\}\ }$$
  $$\theta^*=2.193392138216696306210\ldots\quad(\text{30 dps in group 6}).$$
  *Uniqueness of $\theta^*$ [PROVED]:* $g(\theta):=2.7\sin\theta-\theta$ has $g(0)=0$ and
  $g'=2.7\cos\theta-1$, which vanishes exactly once on $(0,\pi)$, at $\arccos(1/2.7)$; so $g$ rises
  then falls on $(0,2.7]$ and has exactly one positive zero there, while for $\theta>2.7$,
  $2.7\sin\theta\le2.7<\theta$.
  *Three* diagonal agreement points, not one.
* **An extra stationary curve, exhibited.** The slice $b=2$ of $\operatorname{Agr}(A)$ —
  $\{a:G(a)+\ln2=G(a+2)\}$, using $G(2)=\ln2$ — contains
  $$a=1.1712852731734\ldots,\qquad a=2,\qquad a=3.7186729631849\ldots$$
  (three roots, 30 dps, group 6), and the slice $b=1.23269988\ldots$ contains
  $a=1.2326998819062,\ 2.1266070292285,\ 4.3650360229014$. Theorem 4.4(1) — *at most one point per slice* —
  therefore fails, as it must: its proof needs $h'(s)=w'(s)-w'(s+\sigma)>0$, which is exactly strict
  concavity. So $\operatorname{Agr}(A)$ contains (at least) **three** curves through the diagonal,
  and the middle one is the only one an observer expecting Construction-A behaviour would predict.
* **But exactness still holds.** At each of the three diagonal points, $\partial_tA_t(a,a)=0$ for
  every $t$ (checked at $t=0,\frac14,\frac12,\frac34,1$; worst residual $2.6\cdot10^{-30}$, group 6), and at nearby
  non-agreement points $a=1.1,1.5,2.5,4$ the velocity is $O(1)$ and nonzero. **Theorem 3.1 is not
  violated and cannot be: the "extra stationary curves" are extra *agreement* curves.** What the
  example refutes is the *structure* statement, not the *exactness* statement.
* **The criterion, read off.** $\omega_t=u'/\Phi_t'$ is non-monotone precisely because
  $\mathcal W_t=-G''$ changes sign (Prop. 4.1); non-monotone $w_t'$ makes $s\mapsto F_t(s,\sigma)$
  non-monotone, so a slice can have several zeros; each extra zero is a point where $\Phi_0$ and
  $\Phi_1$ happen to agree again. Strict concavity is exactly the hypothesis that forbids the
  "happening again".

**Remark 6.4 (the other degenerate ends of the phenomenon).**
(i) *Empty base locus.* $\Phi_0=x$, $\Phi_1=x^3$: $A_0=a+b>(a^3+b^3)^{1/3}=A_1$ for all $a,b>0$, so
$\operatorname{Agr}(A)=\varnothing$ and, by Theorem 3.1, $\partial_tA_t$ **never** vanishes — the
whole quadrant moves, at every $t$. Same for $\Phi_0=x,\Phi_1=-1/x$ ($\operatorname{Agr}(A)=
\{(a+b)^2=ab\}=\varnothing$ since $(a+b)^2\ge4ab$) and for $\Phi_0=x,\Phi_1=\sqrt x$
($\{\sqrt{ab}=0\}=\varnothing$). *Exactness holds vacuously, and (E$\infty$)/(E0) have nothing to
say.* [PROVED]
(ii) *Everything stationary, or nothing.* If $\Phi_1=c\Phi_0$ ($c>0$) then $A_1=A_0$,
$\operatorname{Agr}(A)=X^2$ and $\partial_tA_t\equiv0$: the pencil is a pure gauge motion
($\mathbb W\equiv0$, Prop. 4.1, and `stationary_rigidity.md` Rem. 1.6). If $\Phi_1=c\Phi_0+d$ with
$d\neq0$ then $A_1=A_0+d/c\neq A_0$, the pencil moves everywhere and
$\operatorname{Agr}(A)=\varnothing$. [PROVED]
(iii) *Shifting the endpoint is not a gauge.* Separately from (ii): $\Phi_0=x$, $\Phi_1=\ln x+d$
gives $A_1=ab\,e^{d}$ and hence $\operatorname{Agr}(A)=\{\frac1a+\frac1b=e^{d}\}$ — *nonempty and a
single curve for every $d$, deforming $\mathcal L_1$ ($d=0$) continuously.* This is a genuine
one-parameter deformation of Construction A and **not** a gauge of it, since $\Phi\mapsto\Phi+d$ is
not a gauge; note $\Phi_1$ here is **not** of the form $c\Phi_0+d$, so (ii) does not apply. [PROVED]

---

## 7. Where this sits: it explains the phenomenon, it does not characterize the pencil

The pencil theorem is a statement *about a family that is already assumed affine in $t$*; the
`characterization.md` / `stationary_rigidity.md` results are statements about families that are
**not** assumed affine. The three fit together like this. `characterization.md` Thm. 4 says that a
real-analytic $\Phi$ satisfying **both** locus equations (F1),(F2) is $Ax+B\ln x$, and its Cor. 4.2
selects Construction A among analytic locus-preserving families. `stationary_rigidity.md` Thm. 3.3
and Thm. 6.2′ say that the *converse* direction fails badly without analyticity: there are
$C^\infty$, $\mathcal L_1$-preserving paths, on all of $X^2$, whose stationary set is exactly
$\mathcal L_1$ for every $t$ and which are **not** Construction A — so the hypothesis "the stationary
set is exactly $\mathcal L_1$" (their (R)) does not force the linear pencil. The present file adds
the missing middle term: **for a pencil, (R) is not a hypothesis at all but a tautology**
$(\mathcal Z_t=\operatorname{Agr}(A))$, so (R) carries *no information whatsoever* about a family
already known to be a pencil, and conversely (R) alone can never detect pencil-ness — which is
exactly why `stationary_rigidity.md`'s counterexamples exist and why its Thm. 6.1 verdict is
negative. In one sentence: **the pencil theorem explains *why* $2[r]2=4$ — $(2,2)$ is in the base
locus of the pencil, and the base locus is the stationary set — but it is a one-way street: the
phenomenon is a consequence of the pencil, not a characterisation of it.** What *does* characterize
is the pair of loci plus analyticity, and in the pencil setting that takes the following sharp form.

**Corollary 7.1 (Construction A among analytic pencils based at the identity; PROVED — Theorems
3.1–3.2 with `characterization.md` Thm. 4 / Cor. 4.2).** Let $X=(0,\infty)$,
$\Phi_0\in\mathbb R^\times\!\cdot\mathrm{id}$, and let $\Phi_1$ be a generator, real-analytic on
$(0,\infty)$. Suppose that **at one single $t\in[0,1]$**
$$\partial_tA_t=0\ \text{ on }\mathcal L_1\qquad\text{and}\qquad
\partial_tM_t=0\ \text{ on }\mathcal L_2^{\mathrm{full}} .$$
Then $\Phi_1(x)=Ax+B\ln x$ with $A\ge0$ and $B>0$ — the signs are *forced*, not arranged by a gauge —
and, writing $\mu_t:=c(1-t)+tA$ where $\Phi_0=c\,\mathrm{id}$ ($c>0$),
$$\Phi_t=\mu_t\,x+tB\ln x,\qquad
\frac{\Phi_t}{\mu_t}=\frac{\Phi_{q(t)}}{1-q(t)},\qquad
q(t)=\frac{tB}{tB+\mu_t},\quad q'(t)=\frac{Bc}{(tB+\mu_t)^2}>0 ,$$
so $q:[0,1]\to[0,q_1]$, $q_1=B/(A+B)$, is a strictly increasing homeomorphism and
$$\{A_t\}_{t\in[0,1]}=\{A_q\}_{q\in[0,q_1]}\quad\text{as families of operations}$$
— a *sub-arc* of Construction A, proper whenever $A>0$ — with
$\operatorname{Agr}(A)=\mathcal L_1$ and $\operatorname{Agr}(M)=\mathcal L_2^{\mathrm{full}}$
exactly. *(Two caveats. The display divides by $\mu_t$, which vanishes at $t=1$ only in the case
$A=0$; there $q_1=1$ and $\Phi_1=B\ln$ is a gauge of $\ln$, so the conclusion is the whole of
Construction A. And the gauge factor $\mu_t$ is **$t$-dependent**: $(\Phi_t)$ is a reparametrised
Construction A as a family of **operations**, not as a family of **generators** — consistent with the
warning in §0 that a pencil is not gauge-invariant as a parametrised family.)*

*Proof.* By Theorems 3.1–3.2 the two vanishing hypotheses *at one $t$* give
$\mathcal L_1\subseteq\operatorname{Agr}(A)$ and
$\mathcal L_2^{\mathrm{full}}\subseteq\operatorname{Agr}(M)$. With $\Phi_0=c\,\mathrm{id}$, on
$\mathcal L_1$ one has $A_0(a,b)=a+b=ab$, so $A_1(a,b)=ab$ there, which is precisely (F1) for
$\Phi_1$; likewise $M_0(a,b)=\Phi_0^{-1}(b\Phi_0(a))=ab$, and $ab=a^b$ on
$\mathcal L_2^{\mathrm{full}}$, so $M_1(a,b)=ab=a^b$ there, which is (F2) for
$\Phi_1$ — in the wide sense, whose $b>1$ half is literally (F2), so no appeal to
`stationary_rigidity.md` Lemma 4.2 is needed here (the hypothesis is on the *full* locus).
`characterization.md` Thm. 4 — applied to the **endpoint $\Phi_1$**, which is the generator
hypothesised real-analytic on all of $(0,\infty)$, so the stronger conclusion is available — gives
$\Phi_1=Ax+B\ln x$ on $(0,\infty)$; $\Phi_1'=A+B/x>0$ forces $A\ge0$ (let $x\to\infty$) and
$B\ge0$ (let $x\to0^+$), not both $0$, and $B\neq0$ (else $\Phi_1$ is a gauge of $\Phi_0$ and the
pencil is constant). The reparametrisation display follows by dividing by $\mu_t$. Finally
$\operatorname{Agr}(A)=\{\Phi_1(a)+\Phi_1(b)=\Phi_1(a+b)\}=\{B\ln(ab)=B\ln(a+b)\}=\mathcal L_1$, and
similarly on strip 2. $\blacksquare$

**Remark 7.2 (what is genuinely open here).** Drop analyticity from Cor. 7.1. `characterization.md`
Cor. 1.2 supplies a $C^\infty$ solution $\Theta\in\mathcal S_1$ outside
$\operatorname{span}\{x,\ln x\}$. **$\Theta$ is not itself a generator** — it vanishes identically
on $(0,2.5]$ (that file's Cor. 1.2, item 4), so $\Theta'\not>0$ and (P1) fails for
$(\mathrm{id},\Theta)$; "strictly increasing" there refers to the family
$(1-t)x+t\ln x+\lambda(t)\Theta$, not to $\Theta$. Take instead
$$\Phi_1:=\mathrm{id}+c\,\Theta,\qquad 0<c<1/\sup|\Theta'| ,$$
so that $\Phi_1'=1+c\Theta'>0$ and $\Phi_t'=1+tc\Theta'>0$ for every $t\in[0,1]$; then
$\Phi_1\in\mathcal S_1\setminus\operatorname{span}\{x,\ln x\}$, $u=c\Theta$, and the pencil
$(\mathrm{id},\Phi_1)$ satisfies $\mathcal L_1\subseteq\operatorname{Agr}(A)=\mathcal Z_t$ for every
$t$ while being no reparametrisation of Construction A. (Note $\Phi_1=\ln+c\Theta$ would *not* work:
$1/x+c\Theta'$ goes negative for large $x$ on the support — the base point matters.) For this
$\Phi_1$, $\operatorname{Agr}(A)=\{\Theta(a)+\Theta(b)=\Theta(a+b)\}$ contains the whole open set
$\{a,b>0:a+b\le2.5\}$, hence is $2$-dimensional and very far from $\mathcal L_1$ — which sharpens
rather than answers the question below. Whether such a pencil can have
$\operatorname{Agr}(A)=\mathcal L_1$ **exactly** — equivalently, whether (E0) can be arranged for a
non-analytic $\Theta\in\mathcal S_1\cap\mathcal S_2$ — is the pencil form of
`stationary_rigidity.md` Prop. 3.5/3.7 (the wobble mechanism, [NUMERICAL] there) and is **[OPEN]**
here. Note the pencil setting makes it a question about a *single* function $\Theta$ rather than
about a path, which is a strict simplification of `stationary_rigidity.md` §3.

---

## 8. Numerics, scorecard, and open questions

### 8.1 `tests/test_pencil.py` (9 groups, all passing, `.venv/bin/python`, mp.dps = 30, 5 s)

```
PASS  group 1  base-locus lemma on Construction A (L1, L2_full, 5 t each): worst |A_t-c| = 1.58e-30
PASS  group 2  velocity formula (V) vs central differences, 3 pencils x 3 t x 4 pts x 2 strips: worst rel err =
               1.45e-18
PASS  group 3  two-defect identity (2.1)-(2.3), 3 pencils x 3 t x 4 pts x 2 strips: worst = 3.16e-30
PASS  group 4  pencil P2: Lambert inverse (worst 7.89e-31), Agr(A)={a+b=1} and Agr(M) constant in t, velocities
               0
PASS  group 5  P2 both strips: a* = 0.30365912702996605125, b* = 0.69634087297003394875, A=0.211450261601,
               M=0.436078275479 (t-independent); Ehat_+ = -1/(tx) < 0 and Ehat_- = -ln x/(1-t) (worst 3.94e-31),
               Lemma 4.7 verified
PASS  group 6  sharpness pencil S: G" changes sign (no concavity, Prop 4.1); theta* = 2.19339213822; diagonal
               Agr(A) = {1.23269988191, 2, 3.24490985901}; slice b=2 has 3 roots {1.17128527317, 2.0,
               3.71867296318}; all stationary for every t, nearby points not
PASS  group 7  exactness scan: 1860 off-locus grid points, velocity nonzero with the sign of A_1-A_0 (CA and P2,
               3 t); no wobble on 4 sample fibres
PASS  group 8  Prop 4.1: W_t = -W (Phi_0,Phi_1) for 3 pencils x 4 x x 5 t, worst rel 1.88e-15; Cor 4.8 E_+(s)=ln
               s; Lemma 4.7 verified for CA and P2
PASS  group 9  inversion covariance (Lem 6.2): A by the full inversion, M by the HALF inversion, worst 7.89e-31;
               M_P2(0.42;1.9,2.6) = 1.7584369090977753119 = 1/M_CA(0.42;1/1.9,2.6); Agr(M) is the half-inversion
               image of L2_full; (1/2,2) in Agr(M) but not Agr(A), (1/2,1/2) vice versa

9/9 groups passed (theorems/pencil.md, card 67506f2a)
```

### 8.2 Scorecard

| statement | content | label |
|---|---|---|
| Lem. 1.1, 1.2 | $\operatorname{Agr}\subseteq\mathcal Z_t$, value constant in $t$, both strips | **[PROVED]** |
| Prop. 1.4 | $\operatorname{Agr}=\bigcap_t\mathcal Z_t$ | **[PROVED]** |
| Thm. 2.1 | pencil velocity (V), $u=\Phi_1-\Phi_0$ $t$-independent | **[PROVED]** (cited) |
| Cor. 2.3 | Cauchy-defect / homogeneity-defect form | **[PROVED]** (cited) |
| Thm. 2.5 | two-defect identity $N_t=D_1/(1-t)=-D_0/t$ | **[PROVED]** |
| **Thm. 3.1, 3.2** | **$\mathcal Z_t=\operatorname{Agr}(A)$, $\mathcal Z^{(2)}_t=\operatorname{Agr}(M)$, every $t\in[0,1]$, no hypotheses beyond (P1)–(P3)** | **[PROVED]** |
| Cor. 3.3, 3.4 | $\mathcal Z_t$ is $t$-independent; a pencil cannot wobble | **[PROVED]** |
| Prop. 4.1 | $\mathcal W_t\equiv-\mathbb W$: concavity is a $t$-independent Wronskian condition | **[PROVED]** |
| Prop. 4.3 | endpoint reduction (compute $\operatorname{Agr}$ at $t=0$) | **[PROVED]** |
| Thm. 4.4 | structure: $\le2$ symmetric $C^1$ curves (with the $\kappa_\pm=\mp\infty$ conventions) | **[PROVED]** (cited) |
| Thm. 4.6 | exactness against a prescribed locus $L$; one $t$ iff all $t$ | **[PROVED]** (cited) |
| Lem. 4.7 | pencil end identity $u(a_0)=\kappa_\beta\Phi_t(a_0)$ — replaces Lem. 2.3 of `stationary_rigidity.md` | **[PROVED]** |
| Cor. 4.8 | (E0) vacuous when $I_0$ is a half-line; Construction A in four lines | **[PROVED]** |
| Thm. 5.1 | strip-2 structure: $\{b=1\}\cup$ one graph, multiplicity caveat at $s=r^*$ | **[PROVED]** (cited) |
| Thm. 5.3 | both strips stationary $\iff\operatorname{Agr}(A)\cap\operatorname{Agr}(M)$ (unconditional); the *rank-curve* form **requires (J): $A_1=M_0$** | **[PROVED]** |
| Cor. 5.4 | $\operatorname{Agr}(A)\cap\operatorname{Agr}(M)=\{(2,2)\}$ and $2[r]2=4$ (Construction A satisfies (J)) | **[PROVED]** |
| Lem. 6.2 | inversion covariance: full inversion on strip 1, **half** inversion on strip 2 | **[PROVED]** |
| §6.1, §6.2 | Construction A; $\operatorname{Agr}(A)=\{a+b=1\}$ etc. for $(-1/x,\ln x)$ — *Construction A in two charts, not an independent example* | **[PROVED]** + **[NUMERICAL]** |
| §6.2 both-strips point | $a^*$ the unique root of $a+a^a=1$ | **[PROVED]** (uniqueness) + **[NUMERICAL]** (value) |
| §6.3 | non-concave pencil with three agreement curves | **[PROVED]** (setup, closed forms) + **[NUMERICAL]** (root counts) |
| Cor. 7.1 | analytic pencils based at $\mathrm{id}$ with both loci stationary $=$ Construction A | **[PROVED]** (cited Thm. 4) |
| Rem. 7.2 | non-analytic pencil with $\operatorname{Agr}(A)=\mathcal L_1$ exactly? | **[OPEN]** |

### 8.3 Open questions

1. **[OPEN]** (Rem. 7.2) Is there a generator $\Theta\in\mathcal S_1\cap\mathcal S_2$, not in
   $\operatorname{span}\{x,\ln x\}$, with $\operatorname{Agr}(A)=\mathcal L_1$ and
   $\operatorname{Agr}(M)=\mathcal L_2^{\mathrm{full}}$ for the pencil $(\mathrm{id},\Theta)$? By
   Cor. 7.1 it cannot be real-analytic on $(0,\infty)$. This is the pencil form of
   `stationary_rigidity.md` §3.3 and would sharpen Thm. 6.1 there from "paths" to "pencils".
2. **[OPEN]** Classify the possible base loci: which closed subsets $S\subseteq X^2$, symmetric and
   containing no point with $a$ or $b$ isolated, arise as $\operatorname{Agr}(A)$ of a pencil? §6.3
   shows $S$ can have arbitrarily many branches (take $\omega\ln2=k\pi$); Rem. 6.4 shows
   $S=\varnothing$ and $S=X^2$ occur. Is every finite union of admissible curves realisable?
3. **[OPEN]** The third strip. `rank_velocity.md` §5 shows $T_q$ has no defect collapse for
   non-integer heights; $T_q$ is not of the form $\Phi^{-1}\circ(\text{linear in }\Phi)$, so the
   linear-in-$\Phi$ argument of Lem. 1.1 does not even start. Is there a substitute — e.g. does the
   Koenigs coordinate turn a pencil of generators into a pencil of something on the third strip?
4. **[OPEN]** Higher-dimensional families. Rem. 1.3 shows the base locus of a linear family
   $\Phi_\theta=\sum\theta_i\Phi_i$ is the common agreement set. Is
   $\{\partial_\theta A_\theta=0\}=\bigcap$(pairwise agreement sets) for $k\ge3$ generators, i.e.
   does Thm. 3.1 survive in the plane spanned by three generators?

### 8.4 Lean feasibility (record only; no Lean written for this card)

Lemma 1.1, Theorem 2.5 and Theorem 3.1 are the most Lean-ready statements in the project: the proofs
use only linearity of $\Phi\mapsto\Phi(c)-\Phi(a)-\Phi(b)$, injectivity of $\Phi_t$, and two
divisions by $t,1-t\neq0$ — no analysis beyond `StrictMono.injective`, no Lambert $W$, and (per the
(P1) regularity note) **not even $C^2$**: with $\mathcal Z_t$ *defined* as $\{N_t=0\}$, Lemma 1.1 and
Theorems 2.5/3.1/3.2 need only continuity and strict monotonicity, so the whole headline is a
statement about strictly monotone functions and linear algebra in a $2$-plane. The velocity formula
(Thm. 2.1) — which is what identifies $\{N_t=0\}$ with $\{\partial_tA_t=0\}$ — needs the $C^1$
implicit function theorem and is the only analytic prerequisite; §4 needs convexity theory and is
not recommended.
