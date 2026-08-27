# Inverse structure and negative rank in Construction A

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** be34ac36 · **Date:** 2026-08-26 · **Sources:** `theorems/deformed_factorial.md` §0
(generator, $A_q$, $M_q$, $e_q$), `theorems/no_go.md` §1.1, §7(a) (the two strips, the
scalar-action axiom), `theorems/third_strip.md` §1–§3 (regime map, Koenigs coordinate,
Definition 2.4, Theorem 3.1), `theorems/third_strip_order.md` §0–§3 (defect, log-periodic
$\eta'$) · **Numerics:** `tests/test_inverse_structure.py` (mpmath, 30 dps) ·
**Referee round 1 (2026-08-26):** `theorems/inverse_structure_REFEREE.md`, verdict *accept with
revisions*; no theorem false. Two substantive defects — **M1** (Thm 2.5's endpoint clause: the
two limits live on disjoint $b$-windows) and **M2** (the status **[OPEN]** on $r\in(1,2)$ was
wrong; the referee's Vieta construction settles it, now Theorem 5.2) — plus items 3–13 of the
report's must-fix list are incorporated below. · **Status
legend:** **[PROVED]** proved in full here; **[CITED]** reduced to a named, verified external
theorem; **[NUMERICAL]** test file only; **[ARGUED]** a heuristic that is *not* a proof, so
labelled; **[OPEN]**.

**What this file does.** It makes precise the slogan *"negative rank = inverse operation"*
inside Construction A. Four things are proved:

1. the first strip $r=1+q$ carries a genuine **abelian group** for every $q>0$ and none at
   $q=0$, with an explicit Lambert-$W$ deformed subtraction (§1);
2. the user's pattern $a[-n]b=a[n]\bigl(b[n+1](-1)\bigr)$ is a **theorem at $n=1+q$** and
   **fails at $n=2+q$** — and the failure is computed exactly, not merely exhibited: the
   pattern returns $M_q(1,\cdot)$ of the correct answer, an injection for $q<1$ that
   collapses to the constant $1$ at the classical endpoint $q=1$, which is precisely the
   classical degeneracy $a[-3]b=a^{b\uparrow\uparrow(-1)}=a^0=1$ (§2); the correction term has
   the closed form $T_q(b,-1)=(1-q)/\Phi_q(b)$, whose two endpoint values $1/b$ and $0$ are
   attained on **disjoint** $b$-windows (Thm 2.5 and Rem. 2.5.1 — this is defect M1 of the
   referee report, repaired);
3. the user's *identity profile* $2,0,1,1,1,\dots$ is, when read continuously, one
   continuous curve $q\mapsto e_q$ from $0$ to $1$ across the first strip followed by the
   constant $1$ — the constancy being a structural consequence of the second argument
   changing character (carrier point $\to$ scalar) at rank $2$ (§3);
4. at rank $3+q$ there is **no exponent law** $(a[3+q]b)[3+q]c=a[3+q]g(b,c)$, proved twice:
   once through the non-commutation of the base maps and once directly through the fixed
   points; and the base maps admit **no common linearizing coordinate** (§4).

§5 is the transcendence-ladder memo: what the rank line costs in closed-form vocabulary, with
the boundary between proved and open drawn explicitly.

**Provenance.** The pattern $a[-n]b=a[n](b[n+1](-1))$ and the profile $2,0,1,1,1,\dots$ are the
user's observations; §2 and §3 are what happens when they are pushed through Construction A.
The group structure of §1 is transport of $(\mathbb R,+)$ and is only a bookkeeping statement;
what is not bookkeeping is Corollary 2.6 (the exact defect), Theorem 3.2 (the profile as one
curve), and §4.

---

## 0. Conventions

Throughout $q\in(0,1)$ is fixed; $q=0$ and $q=1$ occur only as limits and are always flagged.
$X:=(0,\infty)$. Following `deformed_factorial.md` §0 and `no_go.md` Def. 1.3,

$$\alpha:=\frac{1-q}{q},\qquad \Phi_q(x):=(1-q)x+q\ln x\quad(x>0),\qquad
\Phi_q^{-1}(s)=\frac{W(\alpha e^{s/q})}{\alpha},$$

$$e_q:=\Phi_q^{-1}(0)=\frac{W(\alpha)}{\alpha}\in(0,1),\qquad
\boxed{\ a[1{+}q]b:=A_q(a,b)=\Phi_q^{-1}\bigl(\Phi_q a+\Phi_q b\bigr),\quad
a[2{+}q]b:=M_q(a,b)=\Phi_q^{-1}\bigl(b\,\Phi_q a\bigr).\ }$$

$W$ is the principal Lambert branch. By Lemma 0.1 of `deformed_factorial.md` **[PROVED]**,
$\Phi_q:X\to\mathbb R$ is a real-analytic, strictly increasing **bijection**, strictly concave
($\Phi_q''=-q/x^2<0$), with $\Phi_q(1)=1-q>0=\Phi_q(e_q)$. The rank convention is that of
`no_go.md` Def. 1.3: $A_0=H_1=+$, $A_1=H_2=\times$, $M_0=H_2$, $M_1=H_3=\uparrow$; so the
first strip is $r\in[1,2]$ with $r=1+q$ and the second is $r\in[2,3]$ with $r=2+q$.

For the third strip we use `third_strip.md` verbatim: for $e_q<a<a_+(q)$, $a\ne1$, the **base
map** is

$$f_a(y):=M_q(a,y)=\Phi_q^{-1}\bigl(y\,\Phi_q(a)\bigr),\qquad
f_a^{-1}(z)=\frac{\Phi_q(z)}{\Phi_q(a)}\quad\text{(Lemma 1.1 there)},$$

$L=L_a$ is its principal (attracting) fixed point, $\lambda=\lambda_a=f_a'(L)\in(0,1)$, $J$ the
immediate basin, $\psi=\psi_a:J\to\psi(J)$ the Koenigs function ($\psi(L)=0$, $\psi'(L)=1$,
$\psi\circ f_a=\lambda\psi$), and

$$a[3{+}q]h:=T_q(a,h):=\psi_a^{-1}\bigl(\lambda_a^{\,h}\,\psi_a(1)\bigr)
\qquad\text{(Definition 2.4 there)},$$

defined on all of $\mathbb R$ for $e_q<a<1$ and on $(h_{\min},\infty)$, $h_{\min}=h_e-1<-1$,
for $1<a<a_+(q)$ (Prop. 2.5 there). $T_q$ satisfies $T_q(a,0)=1$, $T_q(a,1)=a$,
$T_q(a,h+1)=f_a(T_q(a,h))$.

**Standing warning about slots.** In $A_q(a,b)$ **both** arguments are points of the carrier
$X$. In $M_q(a,b)$ the first argument is a carrier point and the second is a **real scalar**
($b\in\mathbb R$ is allowed; $M_q(a,b)>0$ always). In $T_q(a,h)$ the first is a carrier point
and the second a **real height**. Nearly every phenomenon below is a consequence of this
change of type at rank $2$ and again at rank $3$; it is stated once here and used silently.

---

## 1. The first strip is a group; deformed subtraction

**Theorem 1.1 (the group; PROVED).** For every $q\in(0,1]$, $\bigl(X,A_q\bigr)$ is an abelian
group, and $\Phi_q:(X,A_q)\to(\mathbb R,+)$ is a group isomorphism, with neutral element
$e_q:=\Phi_q^{-1}(0)$ and inverse map $\iota_q(b):=\Phi_q^{-1}(-\Phi_q b)$. **For
$q\in(0,1)$** — the scope of Lemma 0.1 of `deformed_factorial.md`, and of the whole Lambert
apparatus, since $\alpha=(1-q)/q$ must be nonzero — these have the closed forms

$$e_q=\frac{W(\alpha)}{\alpha},\qquad
\iota_q(b)=\frac{W\bigl(\alpha\,b^{-1}e^{-\alpha b}\bigr)}{\alpha}\qquad(0<q<1).$$

**At $q=1$** both displays are $0/0$ and are replaced by the classical ones: $\Phi_1=\ln$,
$e_1=1$, $\iota_1(b)=1/b$, and the theorem is $(X,\times)\cong(\mathbb R,+)$.

*Proof.* For $q\in(0,1)$, $\Phi_q$ is a bijection $X\to\mathbb R$ (Lemma 0.1 of
`deformed_factorial.md`, stated there for $q\in(0,1)$; at $q=1$, $\ln$ is a bijection
directly) and
$A_q$ is by definition the transport of $+$ along it; transport of a group structure along a
bijection is a group structure and the transported neutral and inverse are the images of $0$
and $-\Phi_q b$. The closed form: $\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha$ with
$s=-\Phi_q b=-(1-q)b-q\ln b$ gives $e^{s/q}=b^{-1}e^{-\alpha b}$, valid for $q<1$ only.
$\blacksquare$

**Theorem 1.2 (inverse = the $(-1)$-st scalar multiple; PROVED).** For all $b>0$ and
$q\in(0,1)$,
$$\boxed{\ \iota_q(b)=M_q(b,-1)=b[2{+}q](-1).\ }$$

*Proof.* $\Phi_q\bigl(M_q(b,-1)\bigr)=(-1)\Phi_q(b)=-\Phi_q b=\Phi_q(\iota_q b)$, and $\Phi_q$
is injective on $X$ while $M_q(b,-1)>0$. $\blacksquare$

This is the whole content of the classical identity $-b=b\cdot(-1)$, and it is the $n=1$ case
of the user's pattern; §2 turns it into Theorem 2.4.

**Definition 1.3 (deformed subtraction).**
$$S_q(a,b):=A_q\bigl(a,\iota_q(b)\bigr)=\Phi_q^{-1}\bigl(\Phi_q a-\Phi_q b\bigr)
=\frac{W\bigl(\alpha\,\tfrac ab\,e^{\alpha(a-b)}\bigr)}{\alpha},$$
a real-analytic function $X\times X\to X$. We write $a[-(1{+}q)]b:=S_q(a,b)$.

**Theorem 1.4 (endpoints; PROVED).** Fix $a,b>0$.

1. $S_1(a,b)=a/b$ (with $\Phi_1=\ln$).
2. As $q\to0^+$: $S_q(a,b)\to a-b$ if $a>b$, $S_q(a,b)\to0^+$ if $a<b$, and $S_q(a,a)=e_q\to0$.
   So the $q\to0$ limit of deformed subtraction is **truncated** subtraction
   $a\stackrel{\cdot}{-}b=\max(a-b,0)$, not subtraction. Two caveats: the limit value $0$ is
   **not in the carrier** $X$, so $\stackrel{\cdot}{-}$ is an operation on $[0,\infty)$ and
   not on $X$ — which is item (3) below in another guise; and the convergence is **pointwise,
   not uniform** (it cannot be: the $a<b$ branch decays like $e^{-c/q}$ while the $a>b$ branch
   has error $O(q\ln\tfrac1q)$).
3. At $q=0$ exactly, $(X,A_0)=(X,+)$ is a cancellative commutative semigroup with **no**
   neutral element and no inverses. For every $q>0$ it is a group. The transition is caused by
   the single term $q\ln x$, which is what extends $\operatorname{ran}\Phi_q$ from $(0,\infty)$
   to $\mathbb R$.

*Proof.* (1) is $\exp(\ln a-\ln b)$. (3): $\Phi_0=\mathrm{id}$ has range $(0,\infty)$, which is
not a group under $+$; for $q>0$ the range is $\mathbb R$ by Lemma 0.1. (2) Put
$s_q:=\Phi_q a-\Phi_q b\to a-b$. If $a>b$ then $s_q\to a-b>0$; from
$\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha$ and $W(z)=\ln z-\ln\ln z+o(1)$ as $z\to\infty$,
$$\Phi_q^{-1}(s_q)=\frac{\ln\alpha+s_q/q-\ln\ln(\alpha e^{s_q/q})+o(1)}{\alpha}
=\frac{s_q}{q\alpha}+O\!\left(\frac{\ln(1/q)}{\alpha}\right)=\frac{s_q}{1-q}+O\bigl(q\ln\tfrac1q\bigr)\to a-b,$$
since $q\alpha=1-q$ and $\alpha\to\infty$. If $a<b$ then $s_q\to a-b<0$, so
$\alpha e^{s_q/q}\to0$ and $W(z)\sim z$ gives $\Phi_q^{-1}(s_q)\sim e^{s_q/q}\to0$. Finally
$S_q(a,a)=\Phi_q^{-1}(0)=e_q=W(\alpha)/\alpha\sim\ln\alpha/\alpha\to0$. $\blacksquare$

**Remark 1.5 (where the "negatives" are).** Under $\Phi_q$ the negative half-line corresponds
to $(0,e_q)$ and the positive half-line to $(e_q,\infty)$. So in Construction A the "negative
numbers" of rank $1+q$ are the interval $(0,e_q)$, which shrinks to $\varnothing$ as $q\to0$
and to $(0,1)$ as $q\to1$ — the familiar statement that the reciprocals of numbers $>1$ are the
"negatives" of multiplication. $S_q(a,b)<e_q\iff a<b$, so the order is respected.
$S_q(A_q(a,b),b)=a$ is Theorem 2.1(1).

---

## 2. Cancellation, the scalar action, and the user's pattern

### 2.1 The four cancellation laws

**Theorem 2.1 (cancellation; PROVED).** Let $q\in(0,1)$, $a,b>0$, $s,t\in\mathbb R$.

1. **(First strip.)** $S_q\bigl(A_q(a,b),b\bigr)=a$ and $A_q\bigl(S_q(a,b),b\bigr)=a$.
2. **(Second strip, first slot — "root".)** For $b\ne0$, $\ M_q\bigl(M_q(a,b),1/b\bigr)=a$.
3. **(Second strip, second slot — "deformed logarithm".)** For $a\ne e_q$,
   $\ \dfrac{\Phi_q\bigl(M_q(a,b)\bigr)}{\Phi_q(a)}=b$.
4. **(Scalar action.)** $M_q\bigl(M_q(a,s),t\bigr)=M_q(a,st)$ and $M_q(a,1)=a$.

*Proof.* All four are one line in generator coordinates, using that $\Phi_q$ is injective on
$X$ and that $A_q,M_q,S_q$ take values in $X$. (1) $\Phi_q(S_q(A_q(a,b),b))=(\Phi_qa+\Phi_qb)-\Phi_qb$.
(2) $\Phi_q(M_q(M_q(a,b),1/b))=\tfrac1b\cdot b\,\Phi_qa=\Phi_qa$. (3)
$\Phi_q(M_q(a,b))=b\Phi_qa$ and $\Phi_qa\ne0$. (4) $\Phi_q(M_q(M_q(a,s),t))=t\,s\,\Phi_qa$;
$M_q(a,1)$ from $1\cdot\Phi_qa$. $\blacksquare$

**Corollary 2.2 (the scalar monoid; PROVED).** For $s\in\mathbb R$ let $m_s:X\to X$,
$m_s(x):=M_q(x,s)=\Phi_q^{-1}(s\Phi_qx)$. Then $m_s\circ m_t=m_{st}$ and $m_1=\mathrm{id}$: the
map $s\mapsto m_s$ is a monoid homomorphism $(\mathbb R,\cdot)\to(\mathrm{Maps}(X,X),\circ)$.
It is injective, $m_s$ is a bijection of $X$ **iff $s\ne0$** (inverse $m_{1/s}$), and
$m_0\equiv e_q$ is the constant map. Hence $\{m_s\}_{s\ne0}\cong(\mathbb R^\times,\cdot)$ is a
group and the full family is a monoid with a **non-invertible** element $m_0$.

*Proof.* Theorem 2.1(4) is the homomorphism property, read with the roles of the two arguments
as displayed. Injectivity: $m_s(x)=m_t(x)$ at any $x\ne e_q$ forces $s=t$. $m_0(x)=\Phi_q^{-1}(0)=e_q$.
$\blacksquare$

This is exactly the scalar-action/distributive axiom that `no_go.md` §7(a) identifies as the
axiom singling out $\Phi^{-1}(b\Phi(a))$ among all continuations of the hyperoperation
recursion. Corollary 2.2 is the reason the pattern fails one strip up: *a monoid action has no
inverse elements for the points it acts on.*

### 2.2 The two inverses at rank $2+q$

**Proposition 2.3 (both inverses; PROVED).** Fix $q\in(0,1)$ and $a,y>0$.

1. **(First slot.)** $\{x>0:\ M_q(x,b)=y\}=\{M_q(y,1/b)\}$ for $b\ne0$; it is $\varnothing$ for
   $b=0,y\ne e_q$ and all of $X$ for $b=0,y=e_q$. Write $y\oslash_{\!L}b:=M_q(y,1/b)$.
2. **(Second slot.)** For $a\ne e_q$, $\{x\in\mathbb R:\ M_q(a,x)=y\}=\{\Phi_q(y)/\Phi_q(a)\}$;
   for $a=e_q$ it is $\varnothing$ if $y\ne e_q$ and $\mathbb R$ if $y=e_q$. Write
   $y\oslash_{\!R}a:=\Phi_q(y)/\Phi_q(a)$.
3. The two have different **types** — $\oslash_{\!L}:X\times\mathbb R^\times\to X$ and
   $\oslash_{\!R}:X\times X\to\mathbb R$ — so they are not comparable as functions. What is
   comparable is the pair of *formulas* $\Phi_q^{-1}(\Phi_qy/b)$ and $\Phi_qy/\Phi_qb$: they
   agree identically at $q=0$ (both $y/b$) and at no $q\in(0,1]$.

*Proof.* (1) $M_q(x,b)=y\iff b\Phi_qx=\Phi_qy$, solvable in $\mathbb R$ for $\Phi_qx$ iff
$b\ne0$ or $\Phi_qy=0$; when $b\ne0$, $\Phi_qx=\Phi_qy/b$, i.e. $x=M_q(y,1/b)$. (2) is the same
equation solved for the scalar. (3) At $q=0$, $\Phi_0=\mathrm{id}$ gives $y/b$ in both formulas. For $q\in(0,1]$ they differ:
$\Phi_q^{-1}(\Phi_qy/b)$ lands in $X$ for every input while $\Phi_qy/\Phi_qb$ is unbounded
above and below near $b=e_q$ (and at $q=1$ they are $y^{1/b}$ and $\ln y/\ln b$).
$\blacksquare$

Both inverses are still Lambert-closed-form: $\oslash_L$ is $W\bigl(\alpha y^{1/b}e^{\alpha y/b}\bigr)/\alpha$
and $\oslash_R$ is elementary. That is §5(i).

### 2.3 The user's pattern

> **The pattern.** $\quad a[-n]b\ =\ a[n]\bigl(b[n+1](-1)\bigr).$

**Theorem 2.4 (the pattern at $n=1+q$; PROVED).** For every $q\in(0,1)$ and $a,b>0$,
$$\boxed{\ a[-(1{+}q)]b\ :=\ S_q(a,b)\ =\ A_q\bigl(a,\,M_q(b,-1)\bigr)\ =\ a[1{+}q]\bigl(b[2{+}q](-1)\bigr).\ }$$
Moreover the correction $M_q(b,-1)=\iota_q(b)$ is the *unique* $c\in X$ with
$A_q(a,c)=S_q(a,b)$ for one — equivalently every — $a$.

*Proof.* Definition 1.3 and Theorem 1.2; uniqueness because $A_q(a,\cdot)$ is injective
(Theorem 1.1). Specialising $q\to0$ gives $a-b=a+b\cdot(-1)$ and $q\to1$ gives
$a/b=a\cdot b^{-1}$. $\blacksquare$

**Theorem 2.5 (the correction term at $n=2+q$, in closed form; PROVED).** Let $q\in(0,1)$ and
let $b$ be in the attracting regime, $e_q<b<a_+(q)$, $b\ne1$. Then $h=-1$ lies in the domain of
$T_q(b,\cdot)$ (`third_strip.md` Prop. 2.5(3),(4)) and

$$\boxed{\ b[3{+}q](-1)\ =\ T_q(b,-1)\ =\ f_b^{-1}(1)\ =\ \frac{\Phi_q(1)}{\Phi_q(b)}\ =\ \frac{1-q}{\Phi_q(b)}\ >\ 0 .\ }$$

Consequently, for **fixed** $q\in(0,1)$,
$$T_q(b,-1)=\frac1b\iff q\ln b=0\iff b=1 .$$
The endpoint behaviour in $q$ is *not* a statement about a fixed base; see Remark 2.5.1.

*Proof.* $T_q(b,0)=1$ and $T_q(b,h+1)=f_b(T_q(b,h))$ (`third_strip.md` Prop. 2.6(1)) give
$f_b(T_q(b,-1))=1$, i.e. $T_q(b,-1)=f_b^{-1}(1)$; and $f_b^{-1}(z)=\Phi_q(z)/\Phi_q(b)$ (Lemma
1.1 there), with $\Phi_q(1)=1-q$ and $\Phi_q(b)>\Phi_q(e_q)=0$. For the coincidence,
$(1-q)/\Phi_q(b)=1/b\iff(1-q)b=\Phi_q(b)=(1-q)b+q\ln b$. $\blacksquare$

**Remark 2.5.1 (the two endpoint limits live on disjoint $b$-windows; PROVED).** *This repairs
defect M1 of the referee report: the identity of Theorem 2.5 is correct, but the endpoint
narrative below it cannot be run along one fixed base.* The regime-A window $(e_q,a_+(q))$
moves with $q$ —

| $q$ | $0.01$ | $0.1$ | $0.5$ | $0.9$ | $0.99$ |
|---|---|---|---|---|---|
| $e_q$ | $0.03412$ | $0.18656$ | $0.56714$ | $0.90440$ | $0.99005$ |
| $a_+(q)$ | $1.00368$ | $1.03685$ | $1.19213$ | $1.38428$ | $1.43829$ |

— shrinking to $(0,1)$ as $q\to0^+$ ($e_q\downarrow0$ by Thm 3.2(2), $a_+(q)\downarrow1$) and to
$(1,e^{1/e})$ as $q\to1^-$ ($e_q\uparrow1$, $a_+(q)\uparrow e^{1/e}=1.44467\ldots$). Hence:

1. **($q\to0^+$.)** For fixed $b\in(0,1)$ and $q$ small enough that $e_q<b$, the base is
   admissible and $T_q(b,-1)=(1-q)/\Phi_q(b)\to1/b$ — the classical $b[3](-1)=b^{-1}$. For any
   fixed $b>1$ this limit is **unavailable**: $b\ge a_+(q)$ for all small $q$, so $T_q(b,\cdot)$
   is not defined at all.
2. **($q\to1^-$.)** For fixed $b\in(1,e^{1/e})$ and $q$ near $1$, the base is admissible and
   $T_q(b,-1)\to0$ — the classical $b\uparrow\uparrow(-1)=0$. For any fixed $b<1$ this limit is
   **unavailable**: $b\le e_q$ for $q$ near $1$.
3. **No single $b$ admits both limits**: the windows $(0,1)$ and $(1,e^{1/e})$ are disjoint.

*Proof.* $e_q=e^{-W(\alpha)}$ is a strictly increasing bijection $(0,1)\to(0,1)$ (Thm 3.2(2));
$a_+(q)=W(\alpha e^{\alpha+1/e})/\alpha$ is characterised by $\Phi_q(a_+)=(1-q)+q/e$
(`ConstructionA` `C_a_plus`), whence $a_+(q)\to1$ as $q\to0$ and $a_+(q)\to e^{1/e}$ as
$q\to1$. Given admissibility, the limits are $\Phi_q(b)\to b$ (so $(1-q)/\Phi_q(b)\to1/b$)
and $(1-q)\to0$ with $\Phi_q(b)\to\ln b\ne0$. $\blacksquare$

So the interpolation is a property of the **closed form** $(1-q)/\Phi_q(b)$, which is defined
for every $b>e_q$ and every $q\in(0,1)$ and runs from $1/b$ (the value that makes the pattern
**true** at rank $2$) to $0$ (the value that makes it **vacuous** at rank $3$) as $q$ runs from
$0$ to $1$. Its *identification* with $T_q(b,-1)$ holds only inside the moving window
$(e_q,a_+(q))$, hence — by Remark 2.5.1 — only on the part of the $q$-range where the base $b$
is admissible. The next theorem says precisely what happens in between.

**Theorem 2.6 (the pattern at $n=2+q$: exact failure; PROVED).** Let $q\in(0,1)$, let
$e_q<b<a_+(q)$ with $b\ne1$, and let $a>0$. Write $P_q(a,b):=M_q\bigl(a,\,T_q(b,-1)\bigr)$ for
the value the pattern proposes for $a[-(2{+}q)]b$. Then

$$\boxed{\ P_q(a,b)\ =\ M_q\Bigl(1,\ \frac{\Phi_q(a)}{\Phi_q(b)}\Bigr)\ =\ M_q\bigl(1,\ a\oslash_{\!R}b\bigr),\qquad
M_q(1,t)=\Phi_q^{-1}\bigl((1-q)t\bigr).\ }$$

Consequently:

1. $P_q(a,b)\ne a\oslash_{\!R}b$ for every $q\in(0,1)$ and every $a\ne e_q$ — indeed
   $M_q(1,\cdot)=\mathrm{id}$ on $\mathbb R_{>0}$ would force $q\ln t\equiv0$. So the pattern
   does **not** return the second-slot inverse.
2. $P_q(a,b)=a\oslash_{\!L}b$ would force $T_q(b,-1)=1/b$ (Prop. 2.3(1) and injectivity of
   $M_q(a,\cdot)$ for $a\ne e_q$), i.e. $b=1$ by Theorem 2.5 — excluded. So the pattern does
   **not** return the first-slot inverse either.
3. $M_q(1,\cdot):\mathbb R\to X$ is a **bijection** for every $q\in(0,1)$, so no information is
   destroyed: $P_q(a,b)$ determines $a\oslash_{\!R}b$. At $q=1$ it degenerates,
   $M_1(1,t)=1^t\equiv1$, and $P_1(a,b)=1$ for all $a,b$ — the classical statement
   $a[-3]b=a^{\,b\uparrow\uparrow(-1)}=a^0=1$. At $q=0$, $M_0(1,t)=t$ and
   $P_0(a,b)=a/b=a\oslash_{\!L}b=a\oslash_{\!R}b$ — the classical statement $a[-2]b=a\cdot b^{-1}$.

*Proof.* $\Phi_q(P_q(a,b))=T_q(b,-1)\,\Phi_q(a)=\dfrac{(1-q)\Phi_q(a)}{\Phi_q(b)}
=\Phi_q(1)\cdot\bigl(a\oslash_{\!R}b\bigr)=\Phi_q\bigl(M_q(1,a\oslash_{\!R}b)\bigr)$ by
Theorem 2.5 and Prop. 2.3(2); both sides lie in $X$ and $\Phi_q$ is injective there. (1)
$M_q(1,t)=t$ for all $t>0$ would give $(1-q)t=\Phi_q(t)$, i.e. $q\ln t\equiv0$. (2) If
$M_q(a,T_q(b,-1))=M_q(a,1/b)$ with $\Phi_q(a)\ne0$, apply $\Phi_q$ and divide. (3)
$M_q(1,\cdot)=\Phi_q^{-1}\circ\bigl((1-q)\,\cdot\bigr)$ is a composition of bijections
$\mathbb R\to\mathbb R\to X$ for $q<1$; at $q=1$, $\Phi_1(1)=0$. $\blacksquare$

> **Reading.** The pattern fails at rank $2+q$ for a *typed* reason. At rank $1+q$ both
> arguments are carrier points, the operation is a group law, and the inverse of $b$ is again a
> carrier point — so "replace $b$ by its inverse element" is available. At rank $2+q$ the second
> argument is a **scalar**, the correct inverses leave the operation ($\oslash_R$ lands in
> $\mathbb R$, $\oslash_L$ needs the *undeformed* reciprocal $1/b$), and the pattern's insistence
> on landing back in the carrier costs exactly one application of $M_q(1,\cdot)=\Phi_q^{-1}((1-q)\,\cdot)$.
> That map is invertible for $q<1$ and constant at $q=1$: the classical collapse $a^0=1$ is the
> $q\to1$ endpoint of a defect that is present, and measurable, at every $q>0$.

**Theorem 2.7 (no correction whatsoever fixes the second slot; PROVED).** Fix $q\in(0,1)$.
There is **no** function $\beta:X\to\mathbb R$ with
$$\forall\,y>0\ \ \forall\,a\in X\setminus\{e_q\}:\qquad
M_q\bigl(a,\beta(y)\bigr)=y\oslash_{\!R}a=\frac{\Phi_q(y)}{\Phi_q(a)} .$$
(The quantifier order matters and is displayed: a $\beta$ allowed to depend on $a$ would of
course exist — it is $\beta_a(y)=y\oslash_{\!R}a$ read through $M_q(a,\cdot)^{-1}$.)
In particular the pattern's $\beta(y)=T_q(y,-1)$ cannot be repaired by any other choice.

*Proof.* Two independent obstructions. **(Range.)** The left side lies in $X=(0,\infty)$ for
every $a,\beta$, while the right side is negative whenever $y<e_q<a$. **(Boundedness.)** Fix
$y\ne e_q$ and let $a\to e_q$, so $\Phi_q(a)\to0$. The left side is
$\Phi_q^{-1}\bigl(\beta(y)\Phi_q(a)\bigr)\to\Phi_q^{-1}(0)=e_q$, a finite limit, while
$|\Phi_q(y)/\Phi_q(a)|\to\infty$. $\blacksquare$

**Remark 2.8 (the structural statement).** Theorem 2.7 is Corollary 2.2 in disguise: the second
slot of $M_q$ is the *acting* monoid $(\mathbb R,\cdot)$, and undoing the action of a scalar
$b$ means multiplying by $1/b$ **inside the monoid**, not applying the operation to a modified
carrier point. The element $0\in(\mathbb R,\cdot)$ has no inverse and $m_0\equiv e_q$ is
constant, which is the same fact as the classical $a^0=1$; the pattern's prescription
$b[n+1](-1)$ converges to that non-invertible element as $q\to1$ (Theorem 2.5). Note this is
*not* the failure of a group axiom for $M_q$ in its first slot: $\{m_s\}_{s\ne0}$ is a group,
which is why $\oslash_L$ exists and is a fractional scalar ("root $=$ fractional scalar",
Theorem 2.1(2)).

---

## 3. The identity profile

**Definition 3.1.** For a rank $r$ at which $[r]$ is defined and $a$ admissible, the
*self-quotient* of $a$ at rank $r$ is the solution set
$\mathcal I_r(a):=\{x:\ a[r]x=a\}$ — the right-neutral element seen from $a$. The user's
sequence is $\mathcal I_n(2)$ for $n=0,1,2,3,4$.

**Theorem 3.2 (the profile; PROVED).** Let $q\in(0,1)$.

1. **(Rank $1+q$.)** For every $a>0$: $\ \mathcal I_{1+q}(a)=\{e_q\}$, and
   $a[-(1{+}q)]a=S_q(a,a)=e_q$. In particular $2[-(1{+}q)]2=e_q$, independent of the base.
2. **(The sweep.)** $e_q=e^{-W(\alpha)}$; the map $q\mapsto e_q$ is a real-analytic, strictly
   increasing bijection $(0,1)\to(0,1)$, with $e_{0^+}=0$ and $e_{1^-}=1$.
3. **(Rank $2+q$.)** For $a\ne e_q$: $\ \mathcal I_{2+q}(a)=\{1\}$, and $a\oslash_{\!R}a=1$.
   For $a=e_q$: $\mathcal I_{2+q}(e_q)=\mathbb R$.
4. **(Rank $3+q$.)** For $e_q<a<a_+(q)$, $a\ne1$: $\ \mathcal I_{3+q}(a)=\{1\}$.
5. **(Integer specialisations.)** $\mathcal I_1(a)=\{0\}$, $\mathcal I_2(a)=\{1\}$,
   $\mathcal I_3(a)=\{1\}$ ($a\ne1$), $\mathcal I_4(a)=\{1\}$ — the tail $0,1,1,1,\dots$ of the
   user's sequence.

*Proof.* (1) $A_q(a,x)=a\iff\Phi_qa+\Phi_qx=\Phi_qa\iff\Phi_qx=0\iff x=e_q$ ($\Phi_q$
injective); and $S_q(a,a)=\Phi_q^{-1}(0)=e_q$.
(2) From $W(\alpha)e^{W(\alpha)}=\alpha$ we get $W(\alpha)/\alpha=e^{-W(\alpha)}$, so
$e_q=e^{-W(\alpha)}$ with $\alpha=(1-q)/q$. On $q\in(0,1)$, $\alpha$ is a real-analytic
strictly **decreasing** bijection onto $(0,\infty)$, and $W$ is real-analytic and strictly
increasing on $(0,\infty)$ with $W(0^+)=0$, $W(+\infty)=+\infty$; so $q\mapsto e^{-W(\alpha(q))}$
is real-analytic, strictly increasing, and maps $(0,1)$ onto $(e^{-\infty},e^{-0})=(0,1)$.
(3) $M_q(a,x)=a\iff x\Phi_qa=\Phi_qa$; divide by $\Phi_qa\ne0$. If $\Phi_qa=0$ every $x$ works
and the common value is $M_q(e_q,x)=e_q=a$.
(4) $T_q(a,x)=a$; apply $\psi_a$: $\lambda^x\psi_a(1)=\psi_a(a)=\psi_a(f_a(1))=\lambda\psi_a(1)$
by (S). For $a\ne1$, $\psi_a(1)\ne0$ (`third_strip.md` Prop. 2.3(v)), so $\lambda^x=\lambda$
with $\lambda\in(0,1)$, whence $x=1$.
(5) directly, one line each: $a+x=a\iff x=0$; $ax=a\iff x=1$ ($a\ne0$); $a^x=a\iff x=1$
($a>0$, $a\ne1$); $a\uparrow\uparrow x=a\iff x=1$ (the tetration normalisation
$a\uparrow\uparrow1=a$ with $x\mapsto a\uparrow\uparrow x$ injective for $a\ne1$). The
endpoint limits of (1)–(4) are *consistent* with these values — $e_q\to0$ as $q\to0$ and
$e_q\to1$ as $q\to1$ — but a limit of solution **sets** is not a proof about the endpoint
solution set, so the values are computed directly and the limits are only the consistency
check. $\blacksquare$

> **Reading.** The user's discrete profile $\;2,\;0,\;1,\;1,\;1,\dots\;$ is the integer
> sampling of a curve that is **not** a jump. Between rank $1$ and rank $2$ the profile is the
> single continuous, strictly increasing, real-analytic arc $q\mapsto e_q$ running from $0$ to
> $1$; from rank $2$ onwards it is identically $1$. Both halves have structural causes:
> *below* rank $2$ the second argument is a carrier point, so the neutral element is whatever
> $\Phi_q$ sends to $0$, and that moves with $q$; *at and above* rank $2$ the second argument
> is a scalar or a height, and $1$ is the neutral element of the acting monoid $(\mathbb R,\cdot)$
> (Corollary 2.2) at rank $2+q$ and the normalisation $T_q(a,1)=a$ at rank $3+q$. The profile is
> therefore a diagnostic for the type change identified in §2: *it is non-constant exactly on
> the strip where the operation is a group law.*

**Proposition 3.3 (no rank-$0$ operation of either strip form; PROVED).** *What is proved here
is the two statements at $r=0$; the wider claim about the whole interval $[0,1)$ is an
observation about the definitions, not a theorem, and has been moved to the **[OPEN]**
paragraph below (defect m4 of the referee report).* For the two classical conventions at rank
$0$:

1. **(Successor, $a[0]b=b+1$.)** There is no generator $\Phi$ with
   $\Phi^{-1}(\Phi a+\Phi b)=b+1$ for all $a,b\in X$: the left side is symmetric in $(a,b)$,
   the right side is not. There is no generator $\Phi$ with $\Phi^{-1}(b\,\Phi a)=b+1$ either:
   putting $b=1$ gives $a=2$ for every $a$.
2. **(Projection, $a[0]b=a$.)** Then $\mathcal I_0(a)=\mathbb R$ — every $x$ solves $a[0]x=a$ —
   so Definition 3.1 does not single out a value, and the user's entry $2$ at rank $0$ is the
   reading "$a[-0]a=a$", i.e. *undo nothing*. It is a convention, not a theorem.

**[OPEN].** Construction A as defined here has no rank in $[0,1)$ — both strip forms are
anchored at $r=1$ ($A^\Phi_0=H_1$, `no_go.md` Def. 1.3) and neither is given below it. That is a
statement about *this* construction, not a non-existence theorem: whether some other
generator-type family interpolates $[0,1)$, and which (if either) rank-$0$ convention the rank
line should then carry, is open and is not addressed here.
Note that the entry $2$ is base-dependent ($a$, not a universal constant) whereas every entry
from rank $1$ up is base-independent — a further sign that rank $0$ is of a different kind.

---

## 4. Rank $3+q$: no exponent law

At rank $2+q$ the exponent law **holds**: $M_q(M_q(a,s),t)=M_q(a,st)$ (Theorem 2.1(4)), the
deformation of $(a^b)^c=a^{bc}$. This section shows the law does not survive to rank $3+q$, and
separates what is proved from what is only suggestive.

### 4.1 The base maps never commute

**Theorem 4.1 (non-commutation; PROVED).** Let $q\in(0,1)$ and $a,b>0$ with $a\ne b$. Then
$f_a\circ f_b\ne f_b\circ f_a$ on $X$; indeed they differ on a right neighbourhood of $0$, with
$$\lim_{y\to0^+}f_a(f_b(y))=M_q(a,e_q)=\Phi_q^{-1}\bigl(e_q\Phi_q(a)\bigr),\qquad
\lim_{y\to0^+}f_b(f_a(y))=\Phi_q^{-1}\bigl(e_q\Phi_q(b)\bigr).$$

*Proof.* $f_b(y)=\Phi_q^{-1}(y\Phi_q b)\to\Phi_q^{-1}(0)=e_q$ as $y\to0^+$, and $\Phi_q^{-1}$ is
continuous, so $f_a(f_b(y))\to\Phi_q^{-1}(e_q\Phi_qa)$; symmetrically for the other order. The
two limits are equal iff $e_q\Phi_q(a)=e_q\Phi_q(b)$ (injectivity of $\Phi_q^{-1}$), iff
$\Phi_q(a)=\Phi_q(b)$ (as $e_q>0$), iff $a=b$. Two continuous functions with different limits
at $0^+$ differ near $0^+$. $\blacksquare$

The classical shadow at $q=1$ is $e_1=1$ and
$\lim_{y\to0^+}a^{b^y}=a^1=a\ne b=\lim_{y\to0^+}b^{a^y}$. Away from the boundary the defect is
of ordinary size: at $(q,a,b,y)=(0.4,\ 1.7,\ 1.6,\ 1.3)$,
$f_a(f_b(y))-f_b(f_a(y))=1.564808\ldots\times10^{-2}$ **[NUMERICAL]**, group 5 of the test file.

**Theorem 4.2 (no common Koenigs coordinate; PROVED).** Let $q\in(0,1)$ and let
$S\subseteq X$ have at least two elements. There is **no** injective $\chi:X\to\mathbb R$
together with $c:S\to\mathbb R$ such that
$$\chi\circ f_a=c(a)\cdot\chi\qquad\text{on }X,\ \text{ for every }a\in S .$$

*Proof.* For $a,b\in S$, $\chi\circ(f_a\circ f_b)=c(a)c(b)\chi=\chi\circ(f_b\circ f_a)$;
injectivity of $\chi$ gives $f_a\circ f_b=f_b\circ f_a$, contradicting Theorem 4.1 for $a\ne b$.
$\blacksquare$

Theorem 4.2 is exactly the failure of the mechanism that makes rank $2+q$ work: there $\Phi_q$
is a *single* coordinate satisfying $\Phi_q\circ m_s=s\cdot\Phi_q$ for **every** $s$
simultaneously (Corollary 2.2), which is why the scalar action, and with it the exponent law,
exists. At rank $3+q$ each $f_a$ has its own Koenigs coordinate $\psi_a$ with its own multiplier
$\lambda_a$, and Theorem 4.2 says these cannot be amalgamated.

**Remark 4.3 (the affine variant is NOT settled by Theorem 4.1 — [ARGUED], not proved).**
Suppose instead $\chi\circ f_a=c(a)\chi+d(a)$ with $\chi$ injective and $c(a)\ne1$, and suppose
each $f_a$, $a\in S$, has a fixed point $L_a\in X$. Applying the relation at $L_a$ gives
$\chi(L_a)=d(a)/(1-c(a))$. A direct computation of the two composites gives
$$\chi\circ f_a\circ f_b-\chi\circ f_b\circ f_a=c(a)d(b)+d(a)-c(b)d(a)-d(b)
=(1-c(a))(1-c(b))\bigl[\chi(L_b)-\chi(L_a)\bigr].$$
So a common **affine** linearizer forces $f_a\circ f_b=f_b\circ f_a$ **only when**
$\chi(L_a)=\chi(L_b)$, i.e. $L_a=L_b$. Since distinct bases have distinct fixed points (Lemma
4.4 below), non-commutation is *consistent* with a common affine linearizer, and Theorem 4.1
does not exclude one. We do not claim it is excluded; we do not use it. The theorem that
matters, Theorem 4.5, needs no linearization hypothesis at all.

### 4.2 No exponent law

**Lemma 4.4 (fixed points are strictly increasing in the base; PROVED).** Let $q\in(0,1)$ and
$1<a<a_+(q)$, and let $L_a\in(1,e)$ be the attracting fixed point of $f_a$ (`third_strip.md`
Lemma 2.1(3)). Put $\Xi(L):=\Phi_q(L)/L=(1-q)+q\,\dfrac{\ln L}{L}$. Then $\Phi_q(a)=\Xi(L_a)$,
$\Xi$ is a strictly increasing bijection $(1,e)\to\bigl(1-q,\ (1-q)+q/e\bigr)$, and hence
$a\mapsto L_a$ is a strictly increasing bijection $(1,a_+(q))\to(1,e)$ with $L_{1^+}=1$.

*Proof.* $f_a(L)=L$ means $\Phi_q(L)=L\Phi_q(a)$, i.e. $\Xi(L)=\Phi_q(a)$. $\Xi'(L)=q(1-\ln L)/L^2>0$
on $(1,e)$, $\Xi(1)=1-q=\Phi_q(1)$ and $\Xi(e^-)=(1-q)+q/e=\Phi_q(a_+(q))$ by `ConstructionA`
`C_a_plus` / `third_strip.md` §1. Compose the increasing bijections $\Phi_q$ and $\Xi^{-1}$.
$\blacksquare$

**Theorem 4.5 (no exponent law at rank $3+q$; PROVED).** Let $q\in(0,1)$ and let
$1<a<a_+(q)$ satisfy $L_a<a_+(q)$ (a nonempty open condition: $L_a\to1$ as $a\downarrow1$ and
$a_+(q)>1$). Let $b>1$ be any height in the domain of $T_q(a,\cdot)$. Then there is **no**
function $g$ with
$$\bigl(a[3{+}q]b\bigr)[3{+}q]c\ =\ a[3{+}q]\,g(b,c)\qquad\text{for all }c\ge0 ,$$
i.e. no $g$ with $T_q\bigl(T_q(a,b),c\bigr)=T_q\bigl(a,g(b,c)\bigr)$ on $c\in[0,\infty)$.

*Proof.* Write $a_b:=T_q(a,b)$. Since $a>1$, $T_q(a,\cdot)$ is strictly increasing with
$T_q(a,1)=a$ and $T_q(a,h)\uparrow L_a$ as $h\to\infty$ (`third_strip.md` Prop. 2.5(4), 2.6(2),(3));
so $b>1$ gives $a<a_b<L_a<a_+(q)$, and $a_b$ is itself in the attracting regime with
$T_q(a_b,\cdot)$ defined on $[0,\infty)$ and increasing to $L_{a_b}$. By Lemma 4.4 and $a_b>a$,
$$L_{a_b}>L_a .$$
The range of $T_q(a,\cdot)$ on its whole domain is $(0,L_a)$ (same propositions). Hence
$T_q(a,g(b,c))<L_a$ for every $c$, whereas $T_q(a_b,c)\to L_{a_b}>L_a$ as $c\to+\infty$; so the
proposed identity fails for all large $c$. $\blacksquare$

**Corollary 4.6 (what does survive; PROVED).** For $b=1$ or $c=1$ the identity holds trivially
with $g(b,1)=b$, $g(1,c)=c$ (from $T_q(a,1)=a$). If any $g$ existed it would have to be
associative with two-sided unit $1$ (compose the law twice and use injectivity of
$T_q(a,\cdot)$). Theorem 4.5 says no such $g$ exists; in particular the classical-looking
guess $g(b,c)=bc$ fails. **[NUMERICAL]** (group 6 of the test file, $q=0.4$, $b=2$.) At
$a=1.02$: $a_b=1.0325266$, $L_a=1.0538882$, $L_{a_b}=1.0922651$, and $T_q(a_b,c)$ already
exceeds $L_a$ at $c=3$ — so no $g(2,3)$ exists at all. At $c=2$ the identity is still solvable
and forces $g(2,2)=10.42293\ldots$ for $a=1.02$ but $g(2,2)=6.87104\ldots$ for $a=1.05$ — an
$a$-dependence that no function $g(b,c)$ can have. *(The second base lies outside the
hypothesis of Theorem 4.5: at $q=0.4$ the admissible window is $a\in(1,a^*(q))$ with
$a^*(0.4)=1.0494277$, and $a=1.05$ has $L_a=1.1534881>a_+(0.4)=1.1513159$. The
$a$-dependence argument does not use Theorem 4.5 — it needs only $a_b=1.0833073<a_+(0.4)$, so
that $T_q(a_b,\cdot)$ is defined — but a reader should not assume both illustrations satisfy the
theorem's hypothesis.)*

**Remark 4.7 (the height direction, by contrast; PROVED — `third_strip.md` Def. 2.4, Thm. 3.1).**
The *height* variable does carry an exact one-parameter group. From $\psi_a\circ f_a=\lambda_a\psi_a$
and $\psi_a(T_q(a,h))=\lambda_a^{\,h}\psi_a(1)$:
$$T_q(a,h+h')=\psi_a^{-1}\bigl(\lambda_a^{\,h}\psi_a(T_q(a,h'))\bigr)=f_a^{\circ h}\bigl(T_q(a,h')\bigr),$$
i.e. $h\mapsto T_q(a,h)$ is an orbit of the regular fractional-iteration flow of $f_a$, and the
**super-logarithm inverts in closed form once $\psi_a$ is adjoined** — $\psi_a$ itself being a
Koenigs limit, not an elementary or Lambert-type object (§5.4(a)), which is why the fourth row
of the table in §5.5 reads "$r=3+q$ (adjoins $\psi_a$)":
$$\boxed{\ h=\log_{\lambda_a}\!\frac{\psi_a(y)}{\psi_a(1)}\ }\qquad\text{solves }T_q(a,h)=y .$$
There is no analogue for the **super-root** (solve $T_q(a,h)=y$ for $a$): the base $a$ enters
both $\psi_a$ and $\lambda_a$, and by Theorem 4.2 these cannot be replaced by one $a$-independent
coordinate. Theorem 3.1(1) of `third_strip.md` and Prop. 3.4(3) of `third_strip_order.md` make
the $a$-dependence quantitative — the log-periodic profile of $\eta'=(\psi/\psi')'$ has period
$|\ln\kappa|$ with $\kappa=\Phi_q(a)/(1-q)$, so even the asymptotics of $\psi_a$ moves with $a$.

**Remark 4.8 (what is proved and what is not — read this before quoting §4).**
**PROVED:** Theorem 4.1 (non-commutation, *all* pairs $a\ne b$, with an explicit numerical
witness); Theorem 4.2 (no common fixed-point-centred linear coordinate); Lemma 4.4;
Theorem 4.5 (no exponent law) — this last is *independent* of 4.1–4.2 and rests only on the
monotonicity of $a\mapsto L_a$ and the range of $T_q(a,\cdot)$.
**NOT proved, and not claimed:** (i) that no common *affine* coordinate exists (Remark 4.3
shows the commutation argument is silent here); (ii) the informal implication "no common
linearizing coordinate $\Rightarrow$ no exponent law" — it is a *motivation*, not a deduction:
a common linear coordinate would give a law of the special shape
$T_q(a,h)=\chi^{-1}(c(a)^h\chi(1))$, but the converse implication needs the extra hypothesis
that $c(T_q(a,b))$ is a power of $c(a)$ with $a$-independent exponent. Theorem 4.5 is proved
directly and does not go through that route. (iii) Theorem 4.5 is stated for bases $a$ near $1$
from above with $L_a<a_+(q)$ and heights $b>1$; the regimes $e_q<a<1$ and $b<1$ are **[OPEN]**
here (the same fixed-point argument runs, but the inclusion of ranges goes the other way and
does not close).

---

## 5. Memo: the transcendence ladder

The user's intuition is: *the operands index how much transcendence a problem needs.* This
section makes that precise where it can be made precise, and marks exactly where it stops.
Write $\mathcal E$ for the field of **elementary** functions in Liouville's sense (rational
operations, $\exp$, $\log$, algebraic elements, and composition) and $\mathcal E(W)$ for its
closure under composition with the Lambert function $W$.

### 5.1 (i) Everything on $r\in[-3,3]\setminus[0,1)$ is in $\mathcal E(W)$ — [PROVED by construction]

Every operation and every inverse constructed in §§1–3 is a single $W$ applied to elementary
data. With $\alpha=(1-q)/q$:

| object | rank | closed form |
|---|---|---|
| $A_q(a,b)$ | $1+q$ | $W\bigl(\alpha\,ab\,e^{\alpha(a+b)}\bigr)/\alpha$ |
| $S_q(a,b)$ | $-(1+q)$ | $W\bigl(\alpha\,\tfrac ab\,e^{\alpha(a-b)}\bigr)/\alpha$ |
| $\iota_q(b)=M_q(b,-1)$ | $-(1+q)$ | $W\bigl(\alpha\,b^{-1}e^{-\alpha b}\bigr)/\alpha$ |
| $M_q(a,b)$ | $2+q$ | $W\bigl(\alpha\,a^{b}e^{\alpha ab}\bigr)/\alpha$ |
| $a\oslash_{\!L}b=M_q(a,1/b)$ | $-(2+q)$ | $W\bigl(\alpha\,a^{1/b}e^{\alpha a/b}\bigr)/\alpha$ |
| $a\oslash_{\!R}b=\Phi_q(a)/\Phi_q(b)$ | $-(2+q)$ | elementary |
| $e_q$ | — | $e^{-W(\alpha)}=W(\alpha)/\alpha$ |
| $T_q(b,-1)$ | $3+q$, $h=-1$ | $(1-q)/\Phi_q(b)$, elementary (Theorem 2.5) |
| $r=1,2,3$ and their inverses | integer | $+,-,\times,\div,{\uparrow},\sqrt[\ ]{\ },\log$ — elementary |

*Proof.* Each line is Lemma 0.1 of `deformed_factorial.md` (the formula
$\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha$) applied to the relevant $s$, exactly as in Theorem
1.1; the integer ranks are the endpoints $q\in\{0,1\}$, where $\Phi_q\in\{\mathrm{id},\ln\}$ and
no $W$ occurs. Construction A gives no rank in $[0,1)$ at all (§3, Prop. 3.3), which is why
that interval is excised. $\square$

So the whole of Construction A up to rank $3$, **with all its inverses**, costs exactly one new
function beyond the elementary ones. That is the first — and, as it turns out, the only
completely proved — rung of the ladder.

### 5.2 (ii) The second super-root is in $\mathcal E(W)$ — [PROVED]

$x^x=y$ ($x,y>1$) $\iff x\ln x=\ln y\iff(\ln x)e^{\ln x}=\ln y\iff\ln x=W(\ln y)$, so
$$x=e^{W(\ln y)}=\frac{\ln y}{W(\ln y)}\in\mathcal E(W),$$
using $e^{W(z)}=z/W(z)$. Equivalently: the rank-$3$ diagonal $a[3]a$ is invertible inside
$\mathcal E(W)$.


> **Update 2026-08-27 (lead).** `W2_in_EW.md` Thm. 3.3 proves $W_2\notin\mathcal E(W)$ unconditionally: wish-list item (2) below is discharged and item (3) (Hardy-field closure) is not needed for that conclusion; “(O1) $\Rightarrow\mathcal K_3\subsetneq\mathcal K_4$” is now unconditional (Rem. 5.6).

### 5.3 (iii) The third super-root — [OPEN]

$x^{x^x}=y$: substituting $t=\ln x$ gives $x^x=e^{te^t}$ and hence
$$\boxed{\ t\,e^{\,t\,e^{\,t}}=\ln y\ }$$
— a Lambert equation one exponential level up. Whether its solution lies in $\mathcal E(W)$ is
**[OPEN]**; we are aware of no proof either way, and we do not conjecture one here.

**[CITED]** M. Bronstein, R. M. Corless, J. H. Davenport, D. J. Jeffrey, *Algebraic properties
of the Lambert $W$ function from a result of Rosenlicht and of Liouville*, **Integral Transforms
and Special Functions 19** (2008), no. 10, 709–712, doi:`10.1080/10652460802332342`. Reference
verified 2026-08-26 (publisher record and the Bath research portal). The result: $W$ is **not
Liouvillian** — it lies in no Liouvillian extension of $\mathbb C(z)$ — the proof going through
Rosenlicht's theorem; the same is shown for the Wright $\omega$ function. This is what makes
$\mathcal E\subsetneq\mathcal E(W)$ a **theorem** and not a presumption.

**What a Rosenlicht-type non-expressibility proof for the third super-root would need.** Four
ingredients, none of which we have:

1. a differential-algebraic definition of $\mathcal E(W)$ — Rosenlicht's and Liouville's
   framework handles *elementary* differential field extensions (algebraic, exponential,
   logarithmic towers); $W$ is differentially algebraic ($z(1+W)W'=W$) but not Liouvillian, so
   one must define and work in "elementary-plus-$W$" extensions, i.e. towers admitting
   adjunction of solutions of $z(1+u)u'=u$;
2. a **structure theorem** for such towers — the analogue of Rosenlicht's: a normal form
   controlling which new $W$-monomials can occur in an expression for a given function, and a
   Liouville-type criterion (the residue/logarithmic-derivative argument) adapted to them;
3. an argument that the solution $t(z)$ of $te^{te^t}=z$ genuinely produces a monomial outside
   any such tower — plausibly via the asymptotic/transseries route (its expansion at $\infty$
   nests $\log$s at depth $3$, whereas $W$'s nests at depth $2$), which needs a Hardy-field or
   transseries closure statement, not just an asymptotic expansion;
4. a check that the *composition* closure does not accidentally produce it, which is the step
   Bronstein et al. handle for $W$ itself by Rosenlicht's theorem.

Until (1)–(3) exist, the honest statement is: **the ladder is proved to rise once
($\mathcal E\subsetneq\mathcal E(W)$) and is not proved to rise again.**

### 5.4 (iv) Strip $3$ adjoins the Koenigs function; rank $4$ the Abel function

Above rank $3$ the closed-form vocabulary changes character. By Definition 2.4 and Theorem 3.1
of `third_strip.md` **[PROVED]**, the third strip is generated by the Koenigs function $\psi_a$
of the base map $f_a$: $T_q(a,h)=\psi_a^{-1}(\lambda_a^h\psi_a(1))$, and the selected solution is
the unique one whose Koenigs coordinate $u=\ln|\psi_a\circ T|$ is affine. The Abel function
$\alpha_{\mathrm{Ab}}=\ln|\psi_a|/\ln\lambda_a$, satisfying $\alpha_{\mathrm{Ab}}\circ f_a=\alpha_{\mathrm{Ab}}+1$,
is the rank-$4$ object: it is the super-logarithm, i.e. the height inverse of Remark 4.7.

Two warnings, both **[PROVED]** in the cited files. (a) $\psi_a$ is *not* a Lambert-type closed
form: it is defined by the limit $\psi_a=\lim_n\lambda_a^{-n}(f_a^{\circ n}-L_a)$ (Theorem 2.2
there), and it depends on $a$ in a way that Theorem 4.2 above shows cannot be normalised away.
(b) Its behaviour at infinity is genuinely non-elementary in a measurable sense: by Prop. 3.4(3)
of `third_strip_order.md` **[NUMERICAL]**, $\eta'=(\psi_a/\psi_a')'$ is asymptotically
**log-periodic** with period $|\ln\kappa|$, $\kappa=\Phi_q(a)/(1-q)$, and
$\lim_{y\to\infty}\eta'(y)$ *does not exist* — only its mean over a period, $\ln\kappa/\ln\lambda_a$,
is canonical. A log-periodic oscillation of that kind is the signature of a conjugacy invariant
that no finite adjunction of elementary functions produces.

### 5.5 (v) Classical equations against the rank line

Read the table as: *at which ranks do the closed forms of Construction A already contain the
solution?* The membership ("$\subseteq$") direction is proved throughout; the minimality
("nothing lower suffices") direction is proved only where the last column says so.

| classical equation | solution | ranks whose closed forms contain it | status |
|---|---|---|---|
| $y\,e^{y}=x$ | $y=W(x)$ | every non-integer $r\in(1,2)\cup(2,3)$ — **both** strips; **no** integer rank | membership **[PROVED]** (§5.6, Thms 5.1–5.2); exclusion of $r\in\{1,2,3\}$ **[CITED]** (Bronstein et al.) |
| $x^{x}=y$ | $x=\ln y/W(\ln y)$ | same | membership **[PROVED]** (§5.2); exclusion **[CITED]** |
| $x^{x^{x}}=y$ | $t\,e^{t e^{t}}=\ln y$ | not known to be contained at any $r\le3$ | **[OPEN]** — §5.3 |
| $a\!\uparrow\!\uparrow b=y$, solve for $b$ | $b=\log_{\lambda_a}\bigl(\psi_a(y)/\psi_a(1)\bigr)$ | $r=3+q$ (adjoins $\psi_a$) | **[PROVED]** — Remark 4.7 |
| $a\!\uparrow\!\uparrow b=y$, solve for $a$ | no closed form known | — | **[OPEN]**; at $b=2$ it *is* $\mathcal E(W)$ (§5.2), at $b=3$ it is §5.3 |

The one genuinely surprising row is the first, and it is the point of the memo: the equation
$ye^y=x$ — the standard example of an equation with no elementary solution — is solved by a
**single operation of Construction A with elementary operands, at every non-integer rank of
$[1,3]$ — on the first strip as well as the second** — and by none at the integer ranks
$1,2,3$. The transcendence needed is not monotone in the rank; it is concentrated *off* the
integers. §5.6 proves both halves (Theorem 5.1 for $r=2+q$, Theorem 5.2 for $r=1+q$).

**What the table does not say.** It does not say that a lower rank *cannot* solve the last three
rows; only the first two rows have a proved exclusion, and that exclusion is imported, not
proved here. Any statement of the form "rank $r$ is exactly the transcendence of problem $P$"
is, for $r\ge3$, currently **[OPEN]**.

### 5.6 $W$ is a single rank-$r$ operation at every non-integer $r\in(1,3)$, and the class $\mathcal K_r$

**Theorem 5.1 ($W$ as a single second-strip operation; PROVED).** Let $q\in(0,1)$,
$\alpha=(1-q)/q$, and let $a>0$ with $a\ne e_q$. Then for every $z>0$
$$\boxed{\ W(z)\ =\ \alpha\cdot M_q\!\left(a,\ \frac{q\,\ln(z/\alpha)}{\Phi_q(a)}\right)
\ =\ \alpha\cdot\bigl(a\,[2{+}q]\,s\bigr),\qquad s=\frac{q\ln(z/\alpha)}{\Phi_q(a)} .\ }$$

*Proof.* $\Phi_q^{-1}(t)=W(\alpha e^{t/q})/\alpha$ (Lemma 0.1 of `deformed_factorial.md`; the
Lean spec `Hyperops.Φ_inv`, `Φ q (lambertW (α q * exp (s/q)) / α q) = s`). Put
$t:=q\ln(z/\alpha)$, so $\alpha e^{t/q}=z$ and $W(z)=\alpha\,\Phi_q^{-1}(t)$. Separately
$\Phi_q(M_q(a,s))=s\,\Phi_q(a)=t$ for $s=t/\Phi_q(a)$, and $M_q(a,s)>0$, so
$M_q(a,s)=\Phi_q^{-1}(t)$ by injectivity of $\Phi_q$ on $X$. $\blacksquare$ *(Group 7.)*

**Theorem 5.2 ($W$ as a single *first*-strip operation; PROVED).** *This is the construction of
§5.6 of the referee report, which settles defect M2: the earlier **[OPEN]** on $r\in(1,2)$ was
wrong, and the reason offered for it — "$A_q$ offers only sums $\Phi_qa+\Phi_qb$ of generator
values of elementary data" — is not an obstruction, because those sums exhaust $\mathbb R$.*
Fix $q\in(0,1)$, $\alpha=(1-q)/q$. For $z>0$ put
$$c:=2\sqrt{z/\alpha}+1,\qquad P:=\frac z\alpha e^{-\alpha c},\qquad D:=\sqrt{c^2-4P},\qquad
a(z):=\frac{c+D}2,\qquad b(z):=\frac Pa=\frac{c-D}2 .$$
Then $a,b$ are elementary in $z$ (one square root, one exponential), strictly positive, and
$$\boxed{\ W(z)\ =\ \alpha\cdot A_q\bigl(a(z),\,b(z)\bigr)\ =\ \alpha\cdot\bigl(a(z)\,[1{+}q]\,b(z)\bigr).\ }$$

*Proof.* $D$ is real: $e^{-\alpha c}<1$ gives $4P<4z/\alpha<c^2$ (as $c>2\sqrt{z/\alpha}$).
$a,b$ are the two roots of $x^2-cx+P=0$, so $a+b=c>0$ and $ab=P>0$, whence $a,b>0$. Then, using
$q\alpha=1-q$,
$$\Phi_qa+\Phi_qb=(1-q)(a+b)+q\ln(ab)=(1-q)c+q\ln(z/\alpha)-q\alpha c=q\ln(z/\alpha),$$
the terms in $c$ cancelling **identically**. Hence $A_q(a,b)=\Phi_q^{-1}(q\ln(z/\alpha))=W(z)/\alpha$
by the computation in the proof of Theorem 5.1. $\blacksquare$ *(Group 10; verified
independently by the referee at 35 points to $4.2\times10^{-59}$, and reproduced here: at
$q=0.5$, $z=1$, $a=2.9833114749$, $b=0.0166885251$, $\alpha A_q(a,b)=0.5671432904=W(1)$.)*

**Remark 5.2.1.** The cancellation is identical in $c$, so **any** elementary $c(z)>0$ with
$c^2\ge4(z/\alpha)e^{-\alpha c}$ works; $c=2\sqrt{z/\alpha}+1$ merely makes the discriminant
condition automatic. What supplies the freedom is Vieta: one equation
$\Phi_qa+\Phi_qb=t$ in two unknowns, with $(a+b,ab)$ free. The set
$\{\Phi_qa+\Phi_qb:a,b\in\mathcal E,\ a,b>0\}$ is all of $\mathcal E$ — which is exactly what
the retracted parenthetical denied. *(Numerically, evaluate $b$ as $P/a$ and not as
$(c-D)/2$: $P$ carries the factor $e^{-\alpha c}$, so $c-D$ cancels to nothing in floating
point while $P/a$ does not. The test file does this and works at 70 dps.)*

**Corollary 5.3 (PROVED).** $y\,e^{y}=x$ ($x>0$) is solved by one operation of Construction A
on elementary operands at **every** non-integer rank $r\in(1,2)\cup(2,3)$: by
$y=\alpha\,(a[2{+}q]s)$ with $s=q\ln(x/\alpha)/\Phi_q(a)$ for $r=2+q$ (Thm 5.1), and by
$y=\alpha\,(a(x)[1{+}q]b(x))$ for $r=1+q$ (Thm 5.2). At the integer ranks $1,2,3$ the operations
are $+,\times,\uparrow$, all elementary, and no such expression exists since
$W\notin\mathcal E$ **[CITED]**. This is the first row of the table in §5.5.

**Definition 5.4 (rank-closed forms).** Fix $n\ge1$ and $r\ge1$. Let $\mathcal E^{(n)}$ be the
elementary functions of $n$ real variables. $\mathcal K^{(n)}_r$ is the smallest class of
partial functions $U\subseteq\mathbb R^n\to\mathbb R$ containing $\mathcal E^{(n)}$ and closed
under (i) composition and (ii) the rule: if $a,b\in\mathcal K^{(n)}_r$ and $s\in\mathcal E^{(n)}$
with $s(U)\subseteq[1,r]$, then $x\mapsto a(x)\,[s(x)]\,b(x)$ belongs, **on the subdomain where
the slot conditions of §0 hold** — $a(x)>0$ *and* $b(x)>0$ where $s(x)\in[1,2]$ (both arguments
are carrier points), $a(x)>0$ and $b(x)\in\mathbb R$ unrestricted where $s(x)\in(2,3]$ (the
second argument is a scalar). Write $\mathcal K_r:=\bigcup_n\mathcal K^{(n)}_r$. No excision of
$[0,1)$ is needed: $[1,r]\cap[0,1)=\varnothing$, and Prop. 3.3 is what says there is nothing
below $r=1$ to excise. *(The first version of this definition had a vacuous set difference, no
arity discipline and no slot types — defect 5 of the referee report.)*

**Theorem 5.5 ($\mathcal K_r=\mathcal E(W)$ for every $r\in(1,3]$; PROVED).** $\mathcal K_1=\mathcal E$,
and for every $r\in(1,3]$, $\mathcal K_r=\mathcal E(W)$. Moreover $W\in\mathcal K_r$ for every
$r>1$.

*Proof.* $\mathcal K_1$: only $s\equiv1$ is admissible and $a[1]b=a+b$ is elementary.
*($\subseteq$, for $r\le3$)* Each generating step is elementary at $s\in\{1,2,3\}$, or one $W$
on elementary data at $s=1+q$ or $s=2+q$ with $\alpha=(1-q)/q\in\mathcal E$ in the data (§5.1);
and $\mathcal E(W)$ is closed under composition by definition. *($\supseteq$, for every $r>1$)*
$\mathcal E\subseteq\mathcal K_r$ by definition, and $W\in\mathcal K_r$ by Theorem 5.2 applied
with the constant rank $s\equiv1+q$, $q:=\min\{(r-1)/2,\ 1/2\}\in(0,1)$, so that
$s\in(1,r]$. $\blacksquare$

> **Consequence (the honest retraction).** $\mathcal K_2=\mathcal K_3=\mathcal E(W)$: the class
> **does not stratify anywhere inside $(1,3]$**. It jumps once, immediately above $r=1$, and is
> constant thereafter. Theorem 5.5 supersedes the earlier framing "$\mathcal K_3$ is the first
> rung"; the correct statement is "$\mathcal K_{1+\varepsilon}$ already is". This *strengthens*
> the memo's thesis — $W$ really does live at every non-integer rank of $[1,3]$ and at no
> integer rank — at the price of retiring $\mathcal K_r$ as a graded object below $r=3$.

**Remark 5.6 (closure, and two open questions).** $\mathcal K_r$ ($r\in(1,3]$) contains the
**three structural inverses** of its own operations: the root $\oslash_L$ and the deformed
logarithm $\oslash_R$ (Prop. 2.3), the first-strip inverse $S_q$ (§5.1), and also the *rank*
inverse — given $a,b,y>0$ with $y=a[1{+}q]b$ resp. $y=a[2{+}q]b$, the parameter $q$ is the
**rational** expression
$$q=\frac{P}{P-Q},\qquad (P,Q)=\bigl(a+b-y,\ \ln(ab/y)\bigr)\ \text{ resp. }\
(P,Q)=\bigl(ba-y,\ b\ln a-\ln y\bigr),$$
**provided $P\ne Q$** **[PROVED]**, by affineness of $q\mapsto\Phi_q$; the locus $P=Q$ is
exactly where the defining equation holds for every $q$ or for none, and there the rank is not
determined by $(a,b,y)$ (group 8). It is **not** closed under inverting arbitrary
*compositions* of its operations: $x^{x^x}=y$ inverts a two-fold composition and is **[OPEN]**
(§5.3). Two open questions, stated and not attempted: **(O1)** is the third super-root in
$\mathcal K_4$? **(O2)** is $\mathcal K_4=\mathcal K_3\bigl(\{\psi_a,\psi_a^{-1}\}\bigr)$, the
adjunction of the Koenigs functions of the base maps $x\mapsto M_q(a,x)$?

---

## 6. Summary, and what remains open

**Proved here.** Thm 1.1 ($(X,A_q)$ is an abelian group for $q>0$, none at $q=0$); Thm 1.2
($\iota_q(b)=M_q(b,-1)$); Thm 1.4 ($S_q\to$ *truncated* subtraction as $q\to0$, $=a/b$ at
$q=1$); Thm 2.1 (four cancellation laws) and Cor. 2.2 (the scalar monoid); Prop. 2.3 (both
rank-$(2+q)$ inverses); **Thm 2.4** (the user's pattern at $n=1+q$); **Thm 2.5**
($T_q(b,-1)=(1-q)/\Phi_q(b)$) with Rem. 2.5.1 (the closed form runs $1/b\rightsquigarrow0$, but
its two endpoint values are attained on the **disjoint** $b$-windows $(0,1)$ and $(1,e^{1/e})$ —
no single base admits both); **Thm 2.6** (the pattern at
$n=2+q$ equals $M_q(1,\cdot)$ of the true inverse — injective for $q<1$, collapsing to the
classical $a^0=1$ at $q=1$); Thm 2.7 (no correction repairs it); **Thm 3.2** (the identity
profile is one analytic arc $q\mapsto e_q=e^{-W(\alpha)}$ from $0$ to $1$, then constant $1$);
Prop. 3.3 (no rank-$0$ operation of either strip form; the wider $[0,1)$ gap is stated as open,
not proved); Thm 4.1–4.2 (non-commutation; no common Koenigs coordinate); Lemma 4.4;
**Thm 4.5** (no exponent law at rank $3+q$); **Thms 5.1–5.2** ($W$ is one operation of
Construction A on elementary operands at *every* non-integer rank of $(1,3)$ — second strip and
first strip) and **Thm 5.5** ($\mathcal K_r=\mathcal E(W)$ for every $r\in(1,3]$, so
$\mathcal K_2=\mathcal K_3$ and the class does not stratify inside $(1,3]$).

**Cited, verified.** Bronstein–Corless–Davenport–Jeffrey (2008): $W$ is not Liouvillian. This
is the only external input, and it is what makes $\mathcal E\subsetneq\mathcal E(W)$ a theorem.

**Open.** (O1) the third super-root: is it in $\mathcal E(W)$, or in $\mathcal K_4$? (O2) is
$\mathcal K_4=\mathcal K_3(\psi_a,\psi_a^{-1})$? (O3) does any generator-type family define
ranks $r\in[0,1)$ at all (Prop. 3.3)? (O4) Theorem 4.5 for $e_q<a<1$ or heights $b<1$. (O5) is
there a common **affine** linearizing coordinate for the base maps (Remark 4.3)? (O6) the
"ranks that contain it" column of §5.5 is proved minimal only in its first two rows; every other
minimality claim on the rank line is open. **Retracted:** "is $r\in(1,2)$ enough for $W$?" was
listed as open in the first draft and is **not** open — Theorem 5.2 answers it yes.

**Formalized (Lean 4 + Mathlib, `lake build` green, no `sorry`), for $q\in(0,1)$** — the open
interval, since $\alpha=(1-q)/q$ must be nonzero; the endpoint $q=1$ of Thm 1.1 is *not*
machine-checked. `lean/Hyperops/Inverse.lean`: `Φinv`, `eq_of_Φ_eq`, `ι`, `S`, and the theorems
`ι_eq_M_neg_one` (Thm 1.2), `S_eq_A_M_neg_one` (**Thm 2.4**, the user's pattern),
`S_A_cancel` / `A_S_cancel` (Thm 2.1(1)), `M_scalar_action` (Thm 2.1(4)), `M_M_inv_cancel`
(Thm 2.1(2)), `S_self_eq_e` (**Thm 3.2(1)**), `M_zero` (**Cor. 2.2 / Rem. 2.8** — $m_0\equiv e_q$
is the constant map, the non-invertible element of the scalar monoid; this is *not* Thm 2.6(3),
which is about the bijectivity of $M_q(1,\cdot)$ and is not formalized). **Theorem 1.1 is
machine-checked in full for $q\in(0,1)$**: `A_ι` here supplies inverses, and `A_comm`,
`A_assoc`, `A_e` in `ConstructionA.lean` supply commutativity, associativity and the neutral
element — together, the abelian group. `#print axioms` returns
`[propext, Classical.choice, Quot.sound]` for each of the 13 declarations. See
`lean/STATUS.md` §Inverse structure for the table and the scope notes (nothing from the third
strip is formalized).

**Explicitly not claimed.** That "no common linearizing coordinate" *implies* "no exponent
law" (Remark 4.8(ii)); that the rank line measures transcendence monotonically (§5.5 shows it
does not — $W$ appears at every non-integer rank of $[1,3]$ and at no integer rank).
