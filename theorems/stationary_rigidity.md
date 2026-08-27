# Stationary rigidity: is "the stationary set of the rank flow is exactly $\mathcal L_1$, for every $t$" enough to force the linear pencil?

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2:a^b=ab\}$, the **full** zero set (both branches and the line $b=1$).

**Card:** a6e81b6d · **Date:** 2026-08-26 · **Author:** opus-rigidity
· **Sources restated (not reproved):** `theorems/rank_velocity.md` §0–§2 (the velocity formulas
(V1)–(V2), Theorem 2.1, the *full* $\mathcal L_2$ of Rem. 0.1–0.2), `theorems/characterization.md`
§1 (the functional equations (F1),(F2) and the loci), §3 Theorem 1 + Cor. 1.1–1.2 (the
unregularised solution space; the $C^\infty$ counterexample family), §4 Theorem 2 + Cor. 2.2–2.3
(half-plane analyticity is not enough), §5 Theorem 3, §6 Theorem 4 + Cor. 4.2, §0 Readings A/B/C.
· **Numerics:** `tests/test_stationary_rigidity.py` (mpmath, 30–40 dps).
· **Referee round 1 (2026-08-27):** `theorems/stationary_rigidity_REFEREE.md`
(opus-referee-rigidity) — **Theorem 3.3 survives an adversarial pass on all five of its
components and is citable as PROVED**; no boxed claim was broken. Corrections applied here:
the §5 self-contradiction, the multiplicity caveat in Thm. 4.4 at $s=r^{*}$, the missing
$\kappa_-<\infty$ in Thm. 6.1, the $\Phi_q$-vs-$\Phi_t$ typo in Thm. 6.2, the assembled Wronskian
constant in Thm. 3.3(b), the $t=0$ onto-$\mathbb R$ wording, and three cosmetics. Two upgrades
taken: **Cor. 4.6 is now PROVED** in closed form (§4), and **(O1) closes — Theorem 6.2′**,
which promotes the counterexample from a $C^\infty$ bump to a family **real-analytic on
$(1,\infty)$** (Reading B).
· **Status legend** as in `no_go.md`: **[PROVED]** = proof in hand or a one-line reduction to a
cited theorem; **[NUMERICAL]** = high-precision evidence, no proof; **[OPEN]**.

**Verdict in one line.** *The rigidity conjecture, as stated, is **FALSE** — Theorem 3.3 gives an
explicit $C^\infty$ counterexample — but the counterexample lives entirely on $(0,1]$, the interval
the functional equation never sees, and the failure is completely explained by a clean criterion
(Theorem 2.4) which reduces the whole question to the monotonicity of the single function
$\omega_t:=u_t'/\Phi_t'$.*

**Status in one paragraph.** §1 proves the general-path velocity formula (Theorem 1.1 — the
$\Phi_q$-specific Theorem 1.2 of `rank_velocity.md` generalises verbatim) and then makes the
substitution that the card asks for. It is *not* the substitution of `rank_velocity.md` §1.2 (which
uses the affineness of Construction A and is unavailable for a general path); it is the change of
variables $s=\Phi_t(a)$, $\sigma=\Phi_t(b)$, $w_t:=u_t\circ\Phi_t^{-1}$, under which the velocity
numerator becomes the **Cauchy defect**
$$F_t(s,\sigma)=w_t(s)+w_t(\sigma)-w_t(s+\sigma)$$
of the single function $w_t$ (Theorem 1.5). The stationary set of the rank flow is therefore
*exactly the additivity locus of $w_t$*, transported by $\Phi_t$; on strip 2 it is exactly the
**homogeneity locus** $\{w_t(b s)=b\,w_t(s)\}$ (Theorem 4.1). This is the entire algebra of the
problem. §2 then answers the card's question "*what condition on the pair $(\Phi_t,u_t)$ makes the
zero set exactly $\mathcal L_1$?*" with a sharp criterion: **if the ratio $\omega_t=u_t'/\Phi_t'$ is
strictly monotone (equivalently the Wronskian $u_t'\Phi_t''-u_t''\Phi_t'$ is of one sign,
equivalently $w_t$ is strictly concave/convex) then the zero set is a single graph**, and its two
endpoints are pinned by two end conditions of which **one is automatic** for any $\mathcal
L_1$-preserving path (Lemma 2.3 — the parabolic fixed point $x=\infty$ does the work) and the other
is a one-sided inequality at $x=0^+$. §3 applies this to two explicit non-pencil
$\mathcal L_1$-preserving families and gets *opposite* answers, which is the whole story: the
$C^\infty$ bump supported in $(0,1)$ (Family II) keeps the stationary set exactly $\mathcal L_1$ —
**refuting the conjecture** — while the Corollary-1.2 family of `characterization.md` (Family I,
support in $[2.5,\infty)$) **acquires extra stationary points**, because its defect $\Theta'$ does
not decay at $\infty$ and destroys the monotonicity of $\omega_t$. §5 relates this to Readings
A/B/C: the exact-stationary hypothesis is **strictly weaker than analyticity** and does *not*
replace it; what it does replace, cleanly, is one half of the second-strip hypothesis of Theorem 4.

**Provenance.** The velocity formulas and Theorem 2.1 for Construction A are in-project
(`rank_velocity.md`); the functional equations, Theorem 1, Cor. 1.2 and Readings A/B/C are
in-project (`characterization.md`). New here: the $w=u\circ\Phi^{-1}$ reduction (§1.3), the
monotone-ratio criterion and its two end conditions (§2), the end identity $\Phi(1)=\lim\Phi'$
(Lemma 2.3), the counterexample (Theorem 3.3), the extra-stationary mechanism (§3.4) and the
strip-2 analogue (§4).

---

## 0. Setting

$X:=(0,\infty)$. A **generator** is a $C^2$, strictly increasing bijection $\Phi:X\to\mathbb R$
(bijectivity onto all of $\mathbb R$ is used; Construction A has it for every $q\in(0,1]$, and
Remark 2.7 says what changes without it). As in `characterization.md` §1,
$$A_\Phi(a,b)=\Phi^{-1}\bigl(\Phi(a)+\Phi(b)\bigr),\qquad M_\Phi(a,b)=\Phi^{-1}\bigl(b\,\Phi(a)\bigr),$$
$$\mathcal L_1=\{(a,b)\in X^2: a+b=ab\}=\{(a-1)(b-1)=1\},\qquad
\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2: a^b=ab\},$$
the second in the **wide** sense of `rank_velocity.md` §0 (Rem. 0.1–0.2), i.e. the entire zero set
of $a^b-ab$ on $X^2$, which is $\{b=1\}\cup\{(b^{1/(b-1)},b):b>0,b\ne1\}$. Note
$\mathcal L_1\subset(1,\infty)^2$ and $a+b=ab\ge4$ there.

A **path** is a family $(\Phi_t)_{t\in[0,1]}$ of generators, $C^1$ in $t$ for each fixed $x$ and
$C^2$ in $x$, with $u_t:=\partial_t\Phi_t$ again $C^2$ in $x$ and $\partial_t\Phi_t'=u_t'$
(differentiation under $\partial_x$; true for every family below). Endpoints:
$\Phi_0=\mathrm{id}$, $\Phi_1=\ln$, or more generally $\Phi_0\in\mathbb R^\times\!\cdot\mathrm{id}$,
$\Phi_1\in\mathbb R^\times\!\cdot\ln$ (the gauge $\Phi\mapsto c\Phi$ changes neither $A_\Phi$ nor
$M_\Phi$). Write $A_t:=A_{\Phi_t}$, $M_t:=M_{\Phi_t}$.

**(F1)** and **(F2)** denote the locus-preservation functional equations of
`characterization.md` §1:
$$\text{(F1)}\quad \Phi(a)+\Phi\Bigl(\tfrac a{a-1}\Bigr)=\Phi\Bigl(\tfrac{a^2}{a-1}\Bigr)\ \ (a>1),
\qquad
\text{(F2)}\quad b\,\Phi\bigl(b^{1/(b-1)}\bigr)=\Phi\bigl(b^{b/(b-1)}\bigr)\ \ (b>1).$$
Both are **linear** in $\Phi$; write $\mathcal S_1,\mathcal S_2$ for their solution spaces. Both
contain $\operatorname{span}\{x,\ln x\}$.

**The hypothesis under test.** *(R)* For every $t\in(0,1)$,
$\{(a,b)\in X^2:\partial_tA_t(a,b)=0\}=\mathcal L_1$ **exactly**.

**The conjecture under test.** *(R)* $\Longrightarrow$ $A_t=A_{q(t)}$ for a monotone
reparametrisation $q$, i.e. $\Phi_t\in\operatorname{span}\{x,\ln x\}$ for every $t$.

---

## 1. The general-path velocity, and the reduction to a Cauchy defect

### 1.1 The formula

**Theorem 1.1 (general-path rank velocity; PROVED).** Let $(\Phi_t)$ be a path as in §0 and fix
$(a,b)\in X^2$. Then $t\mapsto A_t(a,b)$ is $C^1$ on $(0,1)$ and, with $y:=A_t(a,b)$,
$$\boxed{\ \partial_tA_t(a,b)=\frac{u_t(a)+u_t(b)-u_t(y)}{\Phi_t'(y)},\qquad
\partial_tM_t(a,b)=\frac{b\,u_t(a)-u_t(z)}{\Phi_t'(z)},\quad z:=M_t(a,b).\ }\tag{V}$$

*Proof.* Verbatim `rank_velocity.md` Lemma 1.1 with $q$ replaced by $t$ and $\Phi_q$ by $\Phi_t$.
Put $\Psi_1(t,y):=\Phi_t(y)-\Phi_t(a)-\Phi_t(b)$. For fixed $t$, $\Psi_1(t,\cdot)$ is a strictly
increasing bijection $X\to\mathbb R$ (shifted by a constant), so it has exactly one zero, namely
$y=A_t(a,b)$; $\partial_y\Psi_1=\Phi_t'(y)>0$ everywhere; $\Psi_1$ is $C^1$ in $t$ and $C^1$ in $y$.
The $C^1$ implicit function theorem gives a $C^1$ local solution which, by uniqueness of the zero,
is $y$ itself, and $\partial_ty=-\partial_t\Psi_1/\partial_y\Psi_1$. Since
$\partial_t\Psi_1=u_t(y)-u_t(a)-u_t(b)$, the first formula follows; the second is identical with
$\Psi_2(t,z)=\Phi_t(z)-b\Phi_t(a)$, $\partial_t\Psi_2=u_t(z)-b\,u_t(a)$. $\blacksquare$

*(No affineness in $t$, no analyticity, and no property of Construction A is used; only strict
monotonicity in $x$ and $C^1$-ness in $t$. This is exactly the "re-prove for general paths" the card
asks for. `rank_velocity.md` (1.3) is the special case $\Phi_t=\Phi_q$, $u_t=\ln-\mathrm{id}$.)*

**Definition 1.2.** The **velocity numerator** (first strip) is
$$N_t(a,b):=u_t(a)+u_t(b)-u_t\bigl(A_t(a,b)\bigr),$$
so that $\operatorname{sign}\partial_tA_t=\operatorname{sign}N_t$ and
$$\mathcal Z_t:=\{\partial_tA_t=0\}=\{N_t=0\}=\bigl\{(a,b):u_t\text{ is }A_t\text{-additive at }(a,b)\bigr\}.$$

### 1.2 Preservation, and why $\mathcal L_1\subseteq\mathcal Z_t$

**Proposition 1.3 (PROVED).** For a path as in §0 the following are equivalent.
1. $A_t$ preserves $\mathcal L_1$ for every $t$ (i.e. $A_t(a,b)=ab$ on $\mathcal L_1$).
2. $\Phi_t\in\mathcal S_1$ for every $t$.
3. $\partial_tA_t\equiv0$ on $\mathcal L_1$ for every $t$, and $A_0$ preserves $\mathcal L_1$.

Moreover each of these implies $u_t\in\mathcal S_1$ for every $t$, hence
$$\mathcal L_1\subseteq\mathcal Z_t\qquad\text{for every }t. \tag{1.1}$$

*Proof.* (1)$\Leftrightarrow$(2) is the definition of (F1) (`characterization.md` §1), since
$(a,b)\in\mathcal L_1$ has $b=a/(a-1)$ and $ab=a^2/(a-1)$. (1)$\Rightarrow$(3) is trivial
($A_t(a,b)$ is constant in $t$ on $\mathcal L_1$). (3)$\Rightarrow$(1): integrate
$\partial_tA_t=0$ in $t$ from $0$ — this is the card's fact (i). For the "moreover":
(F1) holds for $\Phi_t$ *for every $t$ at a fixed $a>1$*, and $\mathcal L_1$ is a $t$-independent
set, so we may differentiate the identity in $t$:
$$u_t(a)+u_t\Bigl(\tfrac a{a-1}\Bigr)=u_t\Bigl(\tfrac{a^2}{a-1}\Bigr),$$
i.e. $u_t\in\mathcal S_1$. Finally, for $(a,b)\in\mathcal L_1$ we have $A_t(a,b)=ab$, so
$N_t(a,b)=u_t(a)+u_t(b)-u_t(ab)=0$. $\blacksquare$

**Remark 1.4 (this is the whole "$\supseteq$" of `rank_velocity.md` Thm. 2.1, and it is soft).**
The inclusion (1.1) needs *nothing* about the path beyond $\mathcal L_1$-preservation. So every
counterexample family of `characterization.md` §3–§4 automatically has
$\mathcal L_1\subseteq\mathcal Z_t$. The entire content of hypothesis (R) is the reverse inclusion,
and that is what §2 analyses.

### 1.3 The reduction: the stationary set is the additivity locus of one function

This is the substitution that replaces `rank_velocity.md` §1.2. That collapse used the affineness of
$\Phi_q$ in $q$ and is unavailable here; the following works for every path.

**Theorem 1.5 (Cauchy-defect form; PROVED).** Fix $t$ and set
$$w_t:=u_t\circ\Phi_t^{-1}:\mathbb R\to\mathbb R\qquad(C^2,\ \text{well defined since }\Phi_t:X\to\mathbb R\text{ is a bijection}),$$
$$F_t(s,\sigma):=w_t(s)+w_t(\sigma)-w_t(s+\sigma)\qquad\bigl(\text{the \emph{Cauchy defect} of }w_t\bigr).$$
Then for all $(a,b)\in X^2$, with $s:=\Phi_t(a)$, $\sigma:=\Phi_t(b)$,
$$\boxed{\ N_t(a,b)=F_t\bigl(\Phi_t(a),\Phi_t(b)\bigr),\qquad
\partial_tA_t(a,b)=\frac{F_t(\Phi_t(a),\Phi_t(b))}{\Phi_t'\bigl(\Phi_t^{-1}(s+\sigma)\bigr)}\ }$$
and consequently
$$\mathcal Z_t=(\Phi_t\times\Phi_t)^{-1}\bigl(\mathcal E(w_t)\bigr),\qquad
\mathcal E(w):=\{(s,\sigma)\in\mathbb R^2:\ w(s+\sigma)=w(s)+w(\sigma)\}.$$
*The stationary set of the rank flow is exactly the **additivity locus** of $w_t$, pulled back by
$\Phi_t$.*

*Proof.* $A_t(a,b)=\Phi_t^{-1}(s+\sigma)$ by definition, and $u_t=w_t\circ\Phi_t$, so
$u_t(a)=w_t(s)$, $u_t(b)=w_t(\sigma)$, $u_t(A_t(a,b))=w_t(s+\sigma)$. Substitute into
Definition 1.2. $\Phi_t\times\Phi_t:X^2\to\mathbb R^2$ is a bijection, so the pullback statement is
an equality of sets. $\blacksquare$

**Remark 1.6 (the two degenerate cases, and the gauge).** If $w_t$ is **linear** ($w_t(s)=\kappa s$)
then $F_t\equiv0$: *every* point is stationary. Indeed $u_t=\kappa\Phi_t$ means
$\partial_t\Phi_t=\kappa(t)\Phi_t$, i.e. $\Phi_t=c(t)\Phi_0$ — a pure gauge motion, $A_t\equiv A_0$.
If $w_t$ is **affine but not linear** ($w_t=\kappa s+\beta$, $\beta\ne0$) then $F_t\equiv\beta$
never vanishes: *no* point is stationary, and $\mathcal Z_t=\varnothing\ne\mathcal L_1$. So
hypothesis (R) already forces $w_t$ to be non-affine, i.e. the **Wronskian**
$$\mathcal W_t(x):=u_t'(x)\Phi_t''(x)-u_t''(x)\Phi_t'(x)$$
to be $\not\equiv0$; $\mathcal W_t\equiv0$ on an interval is exactly $u_t=\kappa\Phi_t+\beta$ there.

**Remark 1.7 (the sanity check).** For Construction A, $\Phi_q(y)=(1-q)y+q\ln y$ and
$u=\ln-\mathrm{id}$ give, with $\psi:=\Phi_q^{-1}$,
$$w_q(s)=\ln\psi(s)-\psi(s)=\frac{s-(1-q)\psi(s)}{q}-\psi(s)=\frac{s-\psi(s)}{q},$$
using $q\ln\psi=s-(1-q)\psi$. Hence
$F_q(s,\sigma)=\frac{\psi(s+\sigma)-\psi(s)-\psi(\sigma)}q=\frac{y-a-b}{q}$, which is exactly the
numerator $S_1/q$ of `rank_velocity.md` (V1). The two derivations agree.

---

## 2. When is the stationary set *exactly* $\mathcal L_1$? — the monotone-ratio criterion

Throughout §2, $\Phi$ is a generator (§0), $u\in C^2(X)$, and
$$w:=u\circ\Phi^{-1},\qquad \omega(x):=\frac{u'(x)}{\Phi'(x)}=w'\bigl(\Phi(x)\bigr),\qquad
\mathcal W(x):=u'(x)\Phi''(x)-u''(x)\Phi'(x).$$

**Lemma 2.0 (three equivalent forms of one hypothesis; PROVED).** The following are equivalent:
(i) $w$ is strictly concave on $\mathbb R$; (ii) $\omega$ is strictly decreasing on $X$;
(iii) $\mathcal W>0$ on $X$ *(if $\mathcal W\ge0$ with no interior zero interval, (i)–(ii) hold in
the non-strict-derivative sense; we use the strict version)*.
*Proof.* $w'=\omega\circ\Phi^{-1}$ and $\Phi^{-1}$ is increasing, so (i)$\Leftrightarrow$(ii).
$\omega'=\dfrac{u''\Phi'-u'\Phi''}{(\Phi')^2}=-\dfrac{\mathcal W}{(\Phi')^2}$, and
$w''(s)=\dfrac{u''\Phi'-u'\Phi''}{(\Phi')^3}\Big|_{x=\Phi^{-1}(s)}=-\dfrac{\mathcal W}{(\Phi')^3}$;
$\Phi'>0$. $\blacksquare$
*(Replacing $u$ by $-u$ swaps concave/convex, so the "strictly convex" case needs no separate
treatment: $\mathcal Z$ is unchanged.)*

### 2.1 The additivity locus of a strictly concave function

**Theorem 2.1 (PROVED).** Let $w\in C^1(\mathbb R)$ be strictly concave with $w(0)<0$, and put
$$\kappa_-:=\lim_{s\to-\infty}w'(s)\in(-\infty,+\infty],\qquad
\kappa_+:=\lim_{s\to+\infty}w'(s)\in[-\infty,+\infty)$$
(the limits exist by monotonicity of $w'$, and $\kappa_+<w'<\kappa_-$ everywhere). Define
$$E_+(\sigma):=w(\sigma)-\kappa_+\sigma,\qquad E_-(\sigma):=w(\sigma)-\kappa_-\sigma$$
(with the conventions $E_+\equiv+\infty$ on $\sigma>0$ if $\kappa_+=-\infty$, and
$E_-\equiv+\infty$ on $\sigma<0$ if $\kappa_-=+\infty$). Then:

1. $E_+$ is strictly increasing and $E_-$ strictly decreasing on $\mathbb R$, and
   $E_+(0)=E_-(0)=w(0)<0$.
2. For every $\sigma\ne0$ the slice $\{s:F(s,\sigma)=0\}$ contains **at most one** point;
   the slice at $\sigma=0$ is empty (as $F(s,0)=w(0)\ne0$).
3. The slice at $\sigma$ is **nonempty iff** $E_+(\sigma)>0$ (case $\sigma>0$), resp.
   $E_-(\sigma)>0$ (case $\sigma<0$).
4. Consequently, with
   $$\sigma^{*}:=\inf\{\sigma>0:E_+(\sigma)>0\}\in(0,+\infty],\qquad
     \sigma^{**}:=\sup\{\sigma<0:E_-(\sigma)>0\}\in[-\infty,0),$$
   the additivity locus is the disjoint union of two $C^1$ graphs
   $$\mathcal E(w)=\{(\gamma(\sigma),\sigma):\sigma\in(\sigma^{*},\infty)\}\ \sqcup\
   \{(\gamma(\sigma),\sigma):\sigma\in(-\infty,\sigma^{**})\},$$
   symmetric under $(s,\sigma)\mapsto(\sigma,s)$; each is empty iff the corresponding
   $\sigma^{*}=+\infty$ / $\sigma^{**}=-\infty$. *In particular $\mathcal E(w)$ is never
   $2$-dimensional and never has isolated extra branches: **strict concavity alone forces the
   stationary set to be a single curve** (plus possibly one spurious extra branch, killed by (E0)
   below).*

*Proof.* (1) $E_\pm'=w'-\kappa_\pm$, and $\kappa_+<w'<\kappa_-$ pointwise by strict concavity;
$E_\pm(0)=w(0)$.

(2) Fix $\sigma>0$ and put $h(s):=F(s,\sigma)$. Then $h'(s)=w'(s)-w'(s+\sigma)>0$ because $w'$ is
strictly decreasing and $\sigma>0$. So $h$ is strictly increasing and has at most one zero. For
$\sigma<0$, $h'<0$ and the same conclusion holds. For $\sigma=0$, $F(s,0)=w(s)+w(0)-w(s)=w(0)$.

(3) By the mean value theorem $w(s+\sigma)-w(s)=\sigma\,w'(\xi_s)$ with $\xi_s\in(s,s+\sigma)$
(or $(s+\sigma,s)$), so as $s\to\pm\infty$ we get $\xi_s\to\pm\infty$ and
$$\lim_{s\to-\infty}h(s)=w(\sigma)-\kappa_-\sigma=E_-(\sigma),\qquad
\lim_{s\to+\infty}h(s)=w(\sigma)-\kappa_+\sigma=E_+(\sigma).$$
For $\sigma>0$, $h$ is strictly increasing from $E_-(\sigma)$ to $E_+(\sigma)$, so it has a (unique)
zero iff $E_-(\sigma)<0<E_+(\sigma)$; but $E_-(\sigma)<E_-(0)=w(0)<0$ automatically by (1), so the
criterion reduces to $E_+(\sigma)>0$. For $\sigma<0$, $h$ decreases from $E_-(\sigma)$ to
$E_+(\sigma)$, so a zero exists iff $E_+(\sigma)<0<E_-(\sigma)$, and $E_+(\sigma)<E_+(0)=w(0)<0$
is automatic; the criterion is $E_-(\sigma)>0$.

(4) By (1) and $E_\pm(0)=w(0)<0$, $\{\sigma>0:E_+>0\}$ is an interval $(\sigma^{*},\infty)$ and
$\{\sigma<0:E_->0\}$ is $(-\infty,\sigma^{**})$. On these, $\gamma(\sigma):=$ the unique zero;
$\partial_sF=w'(s)-w'(s+\sigma)\ne0$ there, so the implicit function theorem gives $\gamma\in C^1$.
Symmetry is $F(s,\sigma)=F(\sigma,s)$. $\blacksquare$

### 2.2 The two end conditions, and the one that is automatic

**Lemma 2.3 (end identity at the parabolic fixed point $x=\infty$; PROVED).** Let $\Phi\in\mathcal
S_1$ be $C^1$ on $(1,\infty)$ and continuous at $1$, and suppose $\Phi'(x)\to\lambda$ as
$x\to\infty$, $\lambda\in\mathbb R$. Then
$$\boxed{\ \Phi(1)=\lambda=\lim_{x\to\infty}\Phi'(x).\ }$$

*Proof.* For $a>1$ set $b=\frac a{a-1}$ and $c=ab=a+b$, so that $c-b=a$ and $(a,b)\in\mathcal L_1$.
(F1) reads $\Phi(a)=\Phi(c)-\Phi(b)=\Phi(b+a)-\Phi(b)=a\,\Phi'(\xi_a)$ for some
$\xi_a\in(b,b+a)$ (mean value theorem). Let $a\to1^+$: then $b\to\infty$, hence $\xi_a\to\infty$
and $\Phi'(\xi_a)\to\lambda$, while $a\to1$; so $\Phi(a)\to\lambda$. By continuity
$\Phi(a)\to\Phi(1)$. $\blacksquare$

*Check.* $\Phi_q(1)=1-q$ and $\Phi_q'(x)=(1-q)+q/x\to1-q$. $u(1)=\ln1-1=-1$ and
$u'(x)=1/x-1\to-1$. Both hold. *(This lemma is the analytic shadow of the parabolic fixed point
$\zeta(1)=1$, $\zeta'(1)=1$ of `characterization.md` Prop. 1: the locus's own degeneration
$a\to1^+,b\to\infty$ transports the behaviour at $\infty$ to the value at $1$.)*

**Theorem 2.4 (exactness criterion; PROVED).** Let $(\Phi_t)$ be an $\mathcal L_1$-preserving path
(§0, Prop. 1.3), fix $t$, and suppose $w_t$ is strictly concave with $w_t(0)<0$ and $\Phi_t(1)>0$.
Then, with $\sigma^{*},\sigma^{**},\kappa_\pm$ as in Theorem 2.1 applied to $w_t$,
$$\boxed{\ \mathcal Z_t=\mathcal L_1\iff \underbrace{\sigma^{*}=\Phi_t(1)}_{\textbf{(E}\infty\textbf{)}}
\ \text{ and }\ \underbrace{\sigma^{**}=-\infty}_{\textbf{(E0)}},}$$
and these unwind to
$$\textbf{(E}\infty\textbf{)}\iff u_t(1)=\kappa_+\,\Phi_t(1),\qquad
\textbf{(E0)}\iff \kappa_-<\infty\ \text{ and }\ \lim_{x\to0^+}\bigl[u_t(x)-\kappa_-\Phi_t(x)\bigr]\le0 .$$

*Proof.* $\Gamma_t:=(\Phi_t\times\Phi_t)(\mathcal L_1)=\{(\Phi_t(\tfrac b{b-1}),\Phi_t(b)):b>1\}$ is
a graph over $\sigma=\Phi_t(b)\in(\Phi_t(1),\infty)$ (as $b\mapsto\Phi_t(b)$ is an increasing
bijection $(1,\infty)\to(\Phi_t(1),\infty)$), and $\Gamma_t\subseteq\mathcal E(w_t)$ by (1.1) and
Theorem 1.5. Since $\Phi_t(1)>0$, every such $\sigma$ is $>0$; by Theorem 2.1(2) the slice at each
$\sigma>\Phi_t(1)$ has at most one point, so it *is* the $\Gamma_t$ point, and by Theorem 2.1(3)
$E_+(\sigma)>0$ there, whence $\sigma^{*}\le\Phi_t(1)$. Therefore
$\mathcal E(w_t)\setminus\Gamma_t$ consists precisely of the slices at
$\sigma\in(\sigma^{*},\Phi_t(1)]$ and at $\sigma<\sigma^{**}$, and is empty iff
$\sigma^{*}=\Phi_t(1)$ and $\sigma^{**}=-\infty$. For the unwinding: $E_+$ is strictly increasing
with $E_+(\sigma)<0$ for $\sigma<\sigma^*$ and $>0$ for $\sigma>\sigma^*$, so
$\sigma^{*}=\Phi_t(1)$ $\iff$ $E_+(\Phi_t(1))=0$ $\iff$ $w_t(\Phi_t(1))=\kappa_+\Phi_t(1)$ $\iff$
$u_t(1)=\kappa_+\Phi_t(1)$; and $E_-$ is strictly decreasing on $\sigma<0$ with
$E_-(0)=w_t(0)<0$, so $E_-<0$ throughout $\sigma<0$ iff $\lim_{\sigma\to-\infty}E_-(\sigma)\le0$,
which is $\lim_{x\to0^+}[u_t(x)-\kappa_-\Phi_t(x)]\le0$ (and requires $\kappa_-$ finite, else
$E_-\equiv+\infty$ there). $\blacksquare$

**Corollary 2.5 ((E$\infty$) is automatic; PROVED).** If in addition $\Phi_t'(x)\to\lambda_\Phi>0$
and $u_t'(x)\to\lambda_u$ as $x\to\infty$, then $\kappa_+=\lambda_u/\lambda_\Phi$ and, by Lemma 2.3
applied to both $\Phi_t\in\mathcal S_1$ and $u_t\in\mathcal S_1$,
$$u_t(1)=\lambda_u=\frac{\lambda_u}{\lambda_\Phi}\,\lambda_\Phi=\kappa_+\Phi_t(1):\quad
\textbf{(E}\infty\textbf{)}\text{ holds identically, and }\Phi_t(1)=\lambda_\Phi>0.$$
*So under (concavity + end limits) the **only** obstruction to $\mathcal Z_t=\mathcal L_1$ is the
condition **(E0)**, which is a statement about $\Phi_t,u_t$ on $(0,1]$ — precisely the interval
where (F1) imposes nothing (`characterization.md` §1, "Note on domains").* This is the structural
reason the conjecture fails: see §3.3.

**Corollary 2.6 (Construction A; PROVED — re-derivation of `rank_velocity.md` Thm. 2.1).** For
$\Phi_q=(1-q)x+q\ln x$, $u=\ln x-x$, $q\in(0,1)$:
$$\omega_q(x)=\frac{1/x-1}{(1-q)+q/x}=\frac{1-x}{(1-q)x+q},\qquad
\omega_q'(x)=\frac{-1}{\bigl((1-q)x+q\bigr)^{2}}<0,\qquad \mathcal W_q(x)=\frac1{x^{2}}>0,$$
so $w_q$ is strictly concave; $\kappa_-=\omega_q(0^+)=1/q$, $\kappa_+=\omega_q(\infty)=-1/(1-q)$;
$w_q(0)=-\Phi_q^{-1}(0)/q<0$. **(E$\infty$):** $E_+(\sigma)=u(x)+\Phi_q(x)/(1-q)=\dfrac{\ln x}{1-q}$ vanishes iff
$\ln x=0$ iff $x=1$, i.e. $\sigma^{*}=\Phi_q(1)=1-q$. **(E0):**
$E_-(\sigma)=u(x)-\Phi_q(x)/q=-x/q<0$ for every $x>0$, with limit $0^-$ as $x\to0^+$, so
$\sigma^{**}=-\infty$. By Theorem 2.4, $\mathcal Z_q=\mathcal L_1$ exactly, for every $q\in(0,1)$.
$\blacksquare$

**Remark 2.7 (if $\Phi$ is not onto $\mathbb R$).** $\Phi_0=\mathrm{id}$ has image $(0,\infty)$, so
$w_0$ lives on $(0,\infty)$ only and the "$\sigma<0$" half of Theorem 2.1 is vacuous — consistent
with $\partial_tA_t$ at $t=0$ having $\kappa_-=\lim_{s\to0^+}w_0'$. All statements above hold with
$\mathbb R$ replaced by the open interval $J=\Phi(X)$ and $\kappa_\pm$ the limits at its endpoints,
provided one restricts $F$ to $\{(s,\sigma)\in J^2:s+\sigma\in J\}$. Every family used in §3 has
$J=\mathbb R$ for $t\in(0,1)$.

---

## 3. Two explicit non-pencil $\mathcal L_1$-preserving families — and the counterexample

Both families have the shape
$$\Phi_t(x)=(1-t)x+t\ln x+\lambda(t)\,\Theta(x),\qquad
u_t(x)=\ln x-x+\lambda'(t)\,\Theta(x),\qquad \lambda(0)=\lambda(1)=0,$$
with $\Theta\in\mathcal S_1\setminus\operatorname{span}\{x,\ln x\}$ fixed. Since $\mathcal S_1$ is a
vector space containing $x$ and $\ln x$, every $\Phi_t$ and every $u_t$ lies in $\mathcal S_1$, so
Proposition 1.3 applies: **$\mathcal L_1$ is preserved for every $t$, and
$\mathcal L_1\subseteq\mathcal Z_t$**. The endpoints are $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$.

### 3.1 Family I — the Corollary-1.2 family of `characterization.md` (support in $[2.5,\infty)$)

$\Theta_A$ is the extension (Theorem 1 of `characterization.md`) of the seed
$\varphi(x)=e\exp\bigl(-1/(1-4(x-3)^2)\bigr)\in C_c^\infty((2.5,3.5))$; explicitly
$\Theta_A=\varphi\circ\alpha^{\circ k}$ on the $k$-th generation $C^{\circ k}([2.5,3.5])$ and $0$
elsewhere, $\alpha(x)=\frac{x+\sqrt{x^2-4x}}2$. It is $C^\infty$ on $(0,\infty)$, vanishes on
$(0,2.5]$, and $\|\Theta_A\|_\infty\le1$, $\|\Theta_A'\|_\infty\le M\|\varphi'\|_\infty=10.845$
with $M=2.49835$. Weight:
$$\lambda_A(t)=\varepsilon_A(1-t)\sin(2\pi t),\qquad \varepsilon_A=0.09<\tfrac1{M\|\varphi'\|_\infty}=0.09221,$$
which satisfies the *sharp* admissibility condition $|\lambda(t)|\le\varepsilon_A(1-t)$,
$\lambda(0)=\lambda(1)=0$ of Cor. 1.2, so every $\Phi_t$ is a strictly increasing $C^\infty$
generator. (Any admissible weight works; this one is chosen because the amplitude
$\mathcal A(t):=(1-t)\lambda'(t)+\lambda(t)=\varepsilon_A(1-t)^2\,2\pi\cos(2\pi t)$ of Prop. 3.5 is
large. The `characterization.md` default $\lambda=\varepsilon t(1-t)^2$ has
$\mathcal A=\varepsilon(1-t)^2(1-2t)$, which **vanishes at $t=\frac12$** — see Remark 3.6.)

### 3.2 Family II — a bump supported in $(0,1)$

**Observation 3.1 (PROVED).** *Every* $\Theta\in C^\infty_c\bigl((0,1)\bigr)$ satisfies **(F1) and
(F2) exactly.*

*Proof.* (F1) evaluates $\Phi$ only at $a>1$, $b=\frac a{a-1}>1$ and $c=\frac{a^2}{a-1}\ge4$; (F2)
only at $b^{1/(b-1)}\in(1,e)$ and $b^{b/(b-1)}>e$, for $b>1$. All of these are $>1$, where
$\Theta\equiv0$, so both equations read $0+0=0$. $\blacksquare$

*(This is `characterization.md` Theorem 1 / "Note on domains" made maximally concrete: $(0,1]$ is a
free direction for **both** functional equations simultaneously, so $\Theta$ is also a
$C^\infty$ counterexample to the **two-strip** Corollary 4.2 without analyticity — see §5.)*

Take $\Theta_B(x)=\exp\bigl(1-\frac1{1-((x-0.5)/0.3)^2}\bigr)$ on $(0.2,0.8)$, $0$ elsewhere:
$\|\Theta_B\|_\infty=1$, $\|\Theta_B'\|_\infty=7.23452362$ (at $x=0.27204929$ and its
mirror), $\|\Theta_B''\|_\infty=234.065332$ (at $x=0.23145454$)
(computed at 30 dps). Weight $\lambda_B(t)=\varepsilon_B\,t(1-t)$.

**Theorem 3.3 (the rigidity conjecture is FALSE; PROVED).** Let $\Theta\in C_c^\infty((0.2,0.8))$,
$\Theta\ge0$, $\Theta\not\equiv0$, and $\lambda(t)=\varepsilon\,t(1-t)$ with
$$0<\varepsilon<\varepsilon_{\max}:=\min\Bigl\{\frac1{\|\Theta'\|_\infty},\
\frac{25/16}{6\|\Theta''\|_\infty+\tfrac{125}4\|\Theta'\|_\infty},\ 1\Bigr\}
\qquad\bigl(=9.583121\cdot10^{-4}\text{ for }\Theta_B\bigr).$$
Then $\Phi_t(x)=(1-t)x+t\ln x+\lambda(t)\Theta(x)$ is, for every $t\in[0,1]$, a strictly increasing
$C^\infty$ generator on $(0,\infty)$ — onto $\mathbb R$ for $t\in(0,1]$; at $t=0$,
$\Phi_0=\mathrm{id}$ has image $(0,\infty)$ only, cf. Remark 2.7 — with $\Phi_0=\mathrm{id}$,
$\Phi_1=\ln$,
$A_t$ preserves $\mathcal L_1$ (and $M_t$ preserves $\mathcal L_2^{\mathrm{full}}$) for every $t$,
$\Phi_t\notin\operatorname{span}\{x,\ln x\}$ for every $t\in(0,1)$ — and
$$\boxed{\ \mathcal Z_t=\{\partial_tA_t=0\}=\mathcal L_1\ \textbf{ exactly, for every }t\in(0,1).\ }$$
*Hence hypothesis (R) does **not** imply $\Phi_t\in\operatorname{span}\{x,\ln x\}$, and does not
imply $A_t=A_{q(t)}$ for any reparametrisation $q$.*

*Proof.* Write $q:=t\in(0,1)$, $\lambda:=\lambda(t)$, $\mu:=\lambda'(t)$; note
$|\lambda|\le\varepsilon/4$ and $|\mu|\le\varepsilon$. All of $\Theta,\Theta',\Theta''$ vanish off
$K:=[0.2,0.8]$.

*(a) Generator.* $\Phi_t'=(1-q)+\frac qx+\lambda\Theta'$. Off $K$ this is $>0$; on $K$,
$(1-q)+\frac qx\ge(1-q)+\frac q{0.8}\ge1$, so $\Phi_t'\ge1-\varepsilon\|\Theta'\|_\infty/4>0$.
$\Phi_t$ is $C^\infty$, and $\Phi_t\to-\infty$ ($x\to0^+$), $\to+\infty$ ($x\to\infty$), so it is a
bijection onto $\mathbb R$. Non-pencil: $\Theta$ vanishes on an interval and no non-zero element of
$\operatorname{span}\{x,\ln x\}$ does. Locus preservation: Observation 3.1 and linearity.

*(b) Strict concavity of $w_t$ (Lemma 2.0).* Expanding the Wronskian with
$u_t=u+\mu\Theta$, $\Phi_t=\Phi_q+\lambda\Theta$ and $u=\ln-\mathrm{id}$,
$$\mathcal W_t=\underbrace{u'\Phi_q''-u''\Phi_q'}_{=\,1/x^2}
+\lambda\bigl[u'\Theta''-u''\Theta'\bigr]+\mu\bigl[\Theta'\Phi_q''-\Theta''\Phi_q'\bigr]$$
(the $\lambda\mu$ terms cancel: $\Theta'\Theta''-\Theta''\Theta'=0$). Off $K$ this is $1/x^2>0$.
On $K$: $1/x^2\ge1/0.64=25/16$, while $|u'|=|1/x-1|\le4$, $|u''|=1/x^2\le25$,
$\Phi_q'=(1-q)+q/x\le5$, $|\Phi_q''|=q/x^2\le25$, so the perturbation is at most
$$\tfrac\varepsilon4\bigl(4\|\Theta''\|+25\|\Theta'\|\bigr)+\varepsilon\bigl(25\|\Theta'\|+5\|\Theta''\|\bigr)
=\varepsilon\bigl(6\|\Theta''\|+\tfrac{125}4\|\Theta'\|\bigr)<\tfrac{25}{16}$$
by the definition of $\varepsilon_{\max}$. Hence $\mathcal W_t>0$ everywhere. *(Referee round 1
corrected this constant: the file previously printed the safe but non-following
$9\|\Theta''\|+50\|\Theta'\|$, i.e. $\varepsilon_{\max}=6.330231\cdot10^{-4}$; the tests use
$\varepsilon_B=5\cdot10^{-4}$, below both. Recomputed:
$6\cdot234.065332+\tfrac{125}4\cdot7.23452362=1630.470856$, so the ceiling is
$\tfrac{25}{16}/1630.470856=9.583121\cdot10^{-4}$. The referee's own figure $1.0489\cdot10^{-3}$
for this ceiling does not reproduce.)*

*(c) $w_t(0)<0$.* $u_t(x)=\ln x-x+\mu\Theta(x)\le-1+\varepsilon<0$ for every $x>0$ (as
$\ln x-x\le-1$), so $w_t<0$ on all of $\mathbb R$; in particular $w_t(0)<0$.

*(d) (E$\infty$).* $\Theta\equiv0$ on $[1,\infty)$, so there $\Phi_t=\Phi_q$ and $u_t=u$; hence
$\kappa_+=\lim_{x\to\infty}\frac{1/x-1}{(1-q)+q/x}=-\frac1{1-q}$, $\Phi_t(1)=1-q>0$,
$u_t(1)=-1$, and $\kappa_+\Phi_t(1)=-1=u_t(1)$. *(This is Corollary 2.5; it holds here on the nose.)*

*(e) (E0).* Likewise $\Theta\equiv0$ near $0$, so $\kappa_-=\lim_{x\to0^+}\frac{1/x-1}{(1-q)+q/x}=\frac1q<\infty$, and
$$u_t(x)-\kappa_-\Phi_t(x)=\Bigl[\ln x-x+\mu\Theta\Bigr]-\frac1q\Bigl[(1-q)x+q\ln x+\lambda\Theta\Bigr]
=-\frac xq+\Bigl(\mu-\frac\lambda q\Bigr)\Theta(x).$$
With $\lambda=\varepsilon q(1-q)$, $\mu=\varepsilon(1-2q)$ one gets
$q\mu-\lambda=\varepsilon q(1-2q)-\varepsilon q(1-q)=-\varepsilon q^2<0$, so
$\mu-\lambda/q<0$; since $\Theta\ge0$ this makes $u_t-\kappa_-\Phi_t\le-x/q<0$ for every $x>0$, and
its limit as $x\to0^+$ is $0^-\le0$. So $\sigma^{**}=-\infty$.

By (b),(c) Theorem 2.4 applies, and by (d),(e) both its conditions hold: $\mathcal Z_t=\mathcal L_1$.
$\blacksquare$

**Remark 3.3′ (the closed forms of $E_\pm$, and why the bump cannot create a zero; PROVED).**
Steps (d),(e) above check the two end conditions at a point. In fact both unwind completely.
Pulling $E_\pm$ back through $\Phi_t$ and writing $G_\pm(x):=E_\pm(\Phi_t(x))=u_t(x)-\kappa_\pm\Phi_t(x)$,
with $\lambda=\varepsilon q(1-q)$, $\mu=\varepsilon(1-2q)$, $q=t$:
$$\mu+\frac\lambda{1-q}=\varepsilon(1-q),\qquad \mu-\frac\lambda q=-\varepsilon q,$$
$$\boxed{\ G_+(x)=\frac{\ln x}{1-t}+\varepsilon(1-t)\,\Theta(x),\qquad
G_-(x)=-\frac xt-\varepsilon t\,\Theta(x).\ }$$
So $G_+(1)=0$ exactly and $G_+>0$ on $(1,\infty)$ (where $\Theta\equiv0$); $G_+<0$ on $(0,1)$ —
which is what pins $\sigma^{*}=\Phi_t(1)$ — **iff** $\varepsilon(1-t)^2\Theta(x)<-\ln x$ on
$[0.2,0.8]$, i.e. iff
$$\varepsilon(1-t)^{2}<\Bigl[\max_{[0.2,0.8]}\frac{\Theta_B(x)}{-\ln x}\Bigr]^{-1}
=\frac1{1.732086032}=0.5773385\quad(\text{max at }x=0.6112479).$$
And $G_-<0$ for every $x>0$ since $\Theta\ge0$; even *without* $\Theta\ge0$ it needs only
$\varepsilon t^{2}<\min_{[0.2,0.8]}x/\Theta_B(x)=0.4526183$ (at $x=0.4092503$).
**Both hold with a factor of order $10^{3}$ to spare** — $0.5773/(6.330\cdot10^{-4})=912$ and
$0.4526/(6.330\cdot10^{-4})=715$ against the previously printed ceiling, or $1155$ and $905$
against the $\varepsilon_B=5\cdot10^{-4}$ the tests actually use. *This is the answer to the
obvious objection "for $a$ or $b$ inside the bump support, $u_t(a)$ **does** see $\Theta$ — why is
the zero set unchanged?": the bump genuinely perturbs $F_t$ on those slices, but $F_t(\cdot,\sigma)$
stays strictly monotone (step (b)) and $E_\pm(\sigma)$ keep their signs by three orders of
magnitude, so no slice can be pushed back across zero. Nothing is hidden.* (Referee round 1; both
thresholds recomputed here at 30 dps.)

**Remark 3.4 (why this is not a cheat, and exactly what it does and does not show).** The
counterexample uses only the free direction $(0,1]$, which **(F1) and (F2) both ignore**
(`characterization.md` §1). That is the point: hypothesis (R) is a statement about the *zero set*
of a velocity, and by Theorem 2.4 the only thing it can say about $(0,1]$ is the one-sided
inequality (E0) — an open condition, not an equation. So (R) can never determine $\Phi_t|_{(0,1]}$,
exactly as (F1)/(F2) cannot. Consequently:
* the honest question is (R) **restricted to $[1,\infty)$**, i.e. does (R) force
  $\Phi_t|_{[1,\infty)}\in\operatorname{span}\{x,\ln x\}$? — see §6, still **[OPEN]**;
* (R) is *not* a substitute for Reading C's analyticity, which is precisely a hypothesis about
  continuation through $x=1$ into $(0,1)$ (Prop. 2.5 of `characterization.md`).

### 3.3 Family I *does* acquire extra stationary points — the mechanism

**Proposition 3.5 (the wobble mechanism; [PROVED] for the criterion, [NUMERICAL] for Family I).**
For the shape $\Phi_t=\Phi_q+\lambda\Theta$, $u_t=u+\mu\Theta$ ($q=t$, $\mu=\lambda'$),
$$\omega_t(x)=\frac{1/x-1+\mu\Theta'(x)}{(1-q)+q/x+\lambda\Theta'(x)}
\ \xrightarrow[\ x\to\infty\ ]{}\ \frac{-1+\mu\,\theta}{(1-q)+\lambda\,\theta}
\quad\text{where }\theta:=\Theta'(x),$$
and the sensitivity of this limit to the wobble $\theta$ is
$$\frac{\partial}{\partial\theta}\frac{-1+\mu\theta}{(1-q)+\lambda\theta}\Big|_{\theta=0}
=\frac{(1-q)\mu+\lambda}{(1-q)^2}=\frac{\mathcal A(t)}{(1-t)^2},\qquad
\boxed{\ \mathcal A(t):=(1-t)\lambda'(t)+\lambda(t)=(1-t)^2\frac{d}{dt}\Bigl[\frac{\lambda(t)}{1-t}\Bigr].\ }$$
Hence: **if $\Theta'$ does not tend to $0$ at $\infty$ and $\mathcal A(t)\ne0$, then $\omega_t$ does
not converge, $\kappa_+$ does not exist, and $w_t$ is not concave.** For $\Theta_A$ (whose
generations $C^{\circ k}([2.5,3.5])$ march off to $\infty$ with $|\Theta_A'|$ *increasing* to
$M\|\varphi'\|_\infty$ — the sharp warning of `characterization.md` Cor. 1.2), this is the case,
and numerically the extra stationary points are abundant. With
$\lambda_A(t)=0.09(1-t)\sin2\pi t$ and the slice $b=1.1$ (whose $\mathcal L_1$ partner is $a=11$),
scanning $a\in[1.05,120]$:

| $t$ | $\mathcal A(t)$ | $\omega_t$ increasing on | zeros of $\partial_tA_t(\cdot,1.1)$ | of which **off $\mathcal L_1$** | first extra $a$ | $|(a-1)(b-1)-1|$ |
|---|---|---|---|---|---|---|
| $0.35$ | $-0.1404$ | $137/400$ steps | $98$ | $97$ | $4.78632048243$ | $0.6214$ |
| $0.45$ | $-0.1627$ | $137/400$ | $102$ | $101$ | $3.45005951322$ | $0.7550$ |
| $0.55$ | $-0.1089$ | $137/400$ | $76$ | $75$ | $4.82868959409$ | $0.6171$ |

(Construction A gives $0/400$ increasing steps and exactly $1$ zero, at $a=11$, in the same scan.)
Each first extra zero was re-solved at $30$ dps: $|N_t|\le2\cdot10^{-30}$, with a genuine sign change
across it. So **Family I violates (R)**, at every $t$ where $\mathcal A(t)$ is large enough — group 6
of `tests/test_stationary_rigidity.py`. **[NUMERICAL]** *(What is proved is the criterion of
Theorem 2.1/2.4 and the displayed sensitivity formula; what is numerical is that for this particular
$\Theta_A,\lambda_A$ the resulting non-monotonicity is large enough to push $F_t(\cdot,\sigma)$ back
across zero.)*

**Remark 3.6 (a trap worth recording).** With the *default* weight $\lambda(t)=\varepsilon t(1-t)^2$
of `characterization.md` Cor. 1.2 one gets $\mathcal A(t)=\varepsilon(1-t)^2(1-2t)$, which
**vanishes at $t=\frac12$**; there the leading wobble of $\omega_t$ cancels identically and no extra
stationary points are found in the same scan. $\mathcal A\equiv0$ means $\lambda(t)=c(1-t)$, which is
incompatible with $\lambda(0)=0$ unless $\lambda\equiv0$ — so the cancellation can only ever be
pointwise in $t$, never on an interval; but it is a real trap for a numerical search that fixes
$t=\frac12$. *(Discovered the hard way: the first scans at $t=\frac12$ with that weight found nothing.)*

**Proposition 3.7 (a sufficient condition for extra stationary points; PROVED).** Fix $t$ and
$\sigma>0$, and suppose
$$\liminf_{s\to+\infty}F_t(s,\sigma)<0<\limsup_{s\to+\infty}F_t(s,\sigma).$$
Then $\{s:F_t(s,\sigma)=0\}$ is infinite; in particular $\mathcal Z_t\supsetneq\mathcal L_1$.
*Proof.* $F_t(\cdot,\sigma)$ is continuous and takes values of both signs on every neighbourhood of
$+\infty$, hence has infinitely many zeros there, while $\Gamma_t$ contributes exactly one point to
the slice. $\blacksquare$ *(Under concavity the two limits coincide and equal $E_+(\sigma)$, and the
criterion degenerates to $E_+(\sigma)>0$ of Theorem 2.1(3). Proposition 3.7 is what replaces it when
$\kappa_+$ fails to exist — which is exactly the Family I situation.)*

---

## 4. Strip 2: the same theorem, with "additive" replaced by "homogeneous"

**Theorem 4.1 (homogeneity-defect form; PROVED).** With $w_t=u_t\circ\Phi_t^{-1}$ and
$s=\Phi_t(a)$, the strip-2 velocity numerator of Theorem 1.1 is
$$\boxed{\ b\,u_t(a)-u_t\bigl(M_t(a,b)\bigr)=\Lambda_t(s,b):=b\,w_t(s)-w_t(bs),\ }$$
so $\mathcal Z_t^{(2)}:=\{\partial_tM_t=0\}=\{(a,b):w_t(b\,\Phi_t(a))=b\,w_t(\Phi_t(a))\}$ — the
**homogeneity locus** of $w_t$, pulled back by $\Phi_t$ in the first slot.
*Proof.* $M_t(a,b)=\Phi_t^{-1}(b\,\Phi_t(a))$, so $u_t(M_t(a,b))=w_t(bs)$ and $u_t(a)=w_t(s)$.
$\blacksquare$

**Lemma 4.2 (the two halves of $\mathcal L_2^{\mathrm{full}}$ impose the same conditions; PROVED).**
Let $(a,b)$ lie on the upper half of the locus, $b>1$, $a=b^{1/(b-1)}$, $c:=ab=a^b$. Then
$(c,1/b)$ lies on the **lower** half ($1/b<1$ and $(1/b)^{1/(1/b-1)}=b^{b/(b-1)}=c$), and the
lower-half condition $\tfrac1b\Phi(c)=\Phi(c^{1/b})=\Phi(a)$ is the upper-half condition
$b\,\Phi(a)=\Phi(c)$. The line $\{b=1\}$ imposes $\Phi(a)=\Phi(a)$, i.e. nothing. Hence
$$\text{(F2) for }b>1\iff M_\Phi\ \text{preserves the \emph{whole} of }\mathcal L_2^{\mathrm{full}}.$$
*(This settles, positively, the worry behind `rank_velocity.md` Rem. 0.2: the wider locus is not a
stronger hypothesis on $\Phi$, only a wider set on which the conclusion is asserted. So
`characterization.md`'s (F2) may be used verbatim with the wide locus.)* $\blacksquare$
Consequently, exactly as in Prop. 1.3, $\Phi_t\in\mathcal S_2$ for all $t$ implies $u_t\in\mathcal
S_2$ and $\mathcal L_2^{\mathrm{full}}\subseteq\mathcal Z_t^{(2)}$.

**Lemma 4.3 (end identity, strip-2 version; PROVED).** If $\Phi\in\mathcal S_2$ is $C^1$, continuous
at $1$, and $\Phi'(x)\to\lambda$ as $x\to\infty$, then $\Phi(1)=\lambda$.
*Proof.* Take $b\to\infty$ in (F2): $a=b^{1/(b-1)}\to1^+$ and $c=ab\to\infty$ with $c/b=a\to1$.
Since $\Phi'\to\lambda$ we have $\Phi(x)=\lambda x+o(x)$, so
$\Phi(a)=\Phi(c)/b=\lambda\,(c/b)+o(c)/b\to\lambda$, while $\Phi(a)\to\Phi(1)$. $\blacksquare$

**Theorem 4.4 (strip-2 structure and exactness; PROVED).** Let $w:=w_t$ be $C^1$, strictly concave,
with $w(0)<0$, and put
$$T(r):=r\,w'(r)-w(r),\qquad T'(r)=r\,w''(r),\qquad T(0)=-w(0)>0 .$$
Then for every $s\ne0$ the slice $\{b>0:\Lambda_t(s,b)=0\}$ contains $b=1$ and **at most one** other
point *counted with multiplicity*, and it contains exactly one other point iff
$$E_+(s)>0\ (\text{case }s>0)\qquad\text{resp.}\qquad E_-(s)>0\ (\text{case }s<0),$$
**the very same conditions as on strip 1** (Theorem 2.1(3)). **The multiplicity caveat is not
vacuous:** at the single value $s=r^{*}$ (i.e. $a=e$ for Construction A) the maximiser of $g$ is
$b^{*}=r^{*}/s=1$, so the "other" root *coincides with* $b=1$ and the slice is the single point
$\{1\}$ even though $E_+(r^{*})>0$. This is exactly right: $\mathcal L_2^{\mathrm{full}}\cap\{a=e\}
=\{b=1\}$ too, since $e^{\,b-1}=b$ has $b=1$ as its unique (double) root. *(Referee round 1: the
statement without "counted with multiplicity" is false at that one point.)* The slice at $s=0$ is $\{b=1\}$.
Consequently, for an $\mathcal L_2^{\mathrm{full}}$-preserving path with $w_t$ strictly concave and
$w_t(0)<0$, and with $\Phi_t(1)>0$,
$$\boxed{\ \mathcal Z_t^{(2)}=\mathcal L_2^{\mathrm{full}}\iff \textbf{(E}\infty\textbf{)}\ \text{and}\ \textbf{(E0)}\ }$$
— *identical to the strip-1 criterion of Theorem 2.4.*

*Proof.* Put $g(b):=w(bs)/b$ on $b>0$; $\Lambda_t(s,b)=b\,[\,w(s)-g(b)\,]$, so the slice is
$\{g=g(1)\}$. Then
$$g'(b)=\frac{bs\,w'(bs)-w(bs)}{b^{2}}=\frac{T(bs)}{b^{2}} .$$
*Case $s>0$.* As $b$ runs over $(0,\infty)$, $r=bs$ runs over $(0,\infty)$; $T$ is strictly
decreasing there ($T'=rw''<0$) and starts at $T(0^+)=-w(0)>0$. So either $T>0$ throughout — $g$
strictly increasing, slice $=\{1\}$ — or $T$ has a unique zero $r^{*}>0$ and $g$ is **unimodal**,
strictly increasing on $(0,r^{*}/s)$ and strictly decreasing after. In the unimodal case
$g(0^+)=-\infty$ (as $w(bs)\to w(0)<0$ and $b\to0^+$) and
$g(+\infty)=s\lim_{r\to\infty}w(r)/r=\kappa_+s$, so $g=g(1)$ has exactly two solutions iff
$w(s)>\kappa_+s$, i.e. $E_+(s)>0$, and exactly one ($b=1$, on the increasing branch) otherwise.
*Case $s<0$.* Now $r=bs$ runs over $(-\infty,0)$ as $b$ increases, $T'=rw''>0$ there so $T(bs)$
again decreases in $b$ from $-w(0)>0$; $g(0^+)=-\infty$, $g(+\infty)=s\lim_{r\to-\infty}w(r)/r
=\kappa_-s$, and the criterion is $w(s)>\kappa_-s$, i.e. $E_-(s)>0$.
*Case $s=0$.* $\Lambda_t(0,b)=(b-1)w(0)$.
*Exactness.* Parametrise $\mathcal L_2^{\mathrm{full}}$: the line $b=1$ is always in
$\mathcal Z_t^{(2)}$ and always in $\mathcal L_2^{\mathrm{full}}$; the curve
$\{(b^{1/(b-1)},b)\}$ has $a\in(1,e)$ for $b>1$ and $a\in(e,\infty)$ for $b<1$
(`rank_velocity.md` Rem. 0.1), i.e. it is a graph over $a\in(1,\infty)$, i.e. over
$s\in(\Phi_t(1),\infty)$, with the cusp $a=e$ ($b=1$, a double root) at $s=r^{*}$. So the extra
solutions exist exactly where the locus has them iff $\sigma^{*}=\Phi_t(1)$ and
$\sigma^{**}=-\infty$. $\blacksquare$

**Corollary 4.5 (the strip-2 *exactness* hypothesis is redundant; PROVED).** For a path preserving **both** loci
with $w_t$ strictly concave and $w_t(0)<0$: *the strip-2 exact-stationary hypothesis holds if and
only if the strip-1 one does.* In particular **Family II of §3.2 is a counterexample on both strips
simultaneously** — $\Theta_B\in\mathcal S_1\cap\mathcal S_2$ by Observation 3.1, and the criterion
(d),(e) of Theorem 3.3 is the same one. So the answer to the card's item (4) is: **the strip-2
analogue of the rigidity conjecture is FALSE for exactly the same reason, and the two
*exact-stationary* hypotheses carry literally the same information about $(\Phi_t,u_t)$.**
**Read this narrowly.** It is a statement about the two **exactness** hypotheses, *given* that both
loci are preserved. It does **not** say that (R) on strip 1 implies (F2) — see §5.

**Corollary 4.6 (Construction A, strip 2; PROVED — re-derivation of `rank_velocity.md` Thm. 2.1).**
*The whole strip-2 sign law is one closed-form identity.* With $\psi:=\Phi_q^{-1}$ and
$w_q(s)=(s-\psi(s))/q$ (Rem. 1.7), $\psi'=1/\Phi_q'(\psi)=\psi/\bigl((1-q)\psi+q\bigr)$, so
$$T(r)=\frac{\psi-r\psi'}q=\frac{\psi\bigl[\bigl((1-q)\psi+q\bigr)-r\bigr]}{q\bigl((1-q)\psi+q\bigr)}
\ \overset{r=(1-q)\psi+q\ln\psi}{=}\
\boxed{\ T(r)=\frac{\psi(r)\bigl(1-\ln\psi(r)\bigr)}{(1-q)\psi(r)+q}\ }$$
since $\bigl((1-q)\psi+q\bigr)-r=q\bigl(1-\ln\psi\bigr)$. Both $\psi>0$ and $(1-q)\psi+q>0$, hence
$$T(r)>0\iff \psi(r)<e\iff r<\Phi_q(e),$$
**exactly** — which in one stroke gives $T>0$ on $(-\infty,0)$ (so $\sigma^{**}=-\infty$), $T>0$ on
$(0,\Phi_q(e))$, the unique sign change, and $r^{*}=\Phi_q(e)$: *the cusp of the strip-2 locus at
$a=e$ is exactly the critical point of the homogeneity test.* With $\sigma^{*}=\Phi_q(1)$ from
Cor. 2.6, Theorem 4.4 gives $\mathcal Z_q^{(2)}=\mathcal L_2^{\mathrm{full}}$ exactly. $\blacksquare$
*(Referee round 1 supplied this identity and it also removes a real numerical fragility: at
$q=0.25$, $r=-30$ a direct 30-dps evaluation of $r\,w'-w$ returns exactly $0.0$ by cancellation,
while the true value is $\approx3.7\cdot10^{-50}$. Group 7 of the test file now uses the closed form,
so the check is exact rather than at the edge of its own precision. The label is upgraded from
[NUMERICAL] to **[PROVED]**.)*

---

## 5. What hypothesis does (R) replace? — an honest paragraph on Readings A/B/C

`characterization.md` §0 asks the conjecture under three regularity readings: **A** ($C^\infty$ on
$(0,\infty)$) — false, Cor. 1.2; **B** (real-analytic on $(1,\infty)$, i.e. on the entire region the
locus and its image occupy) — false, Thm. 2 / Cor. 2.3; **C** (real-analytic on all of $(0,\infty)$)
— open. Theorem 4 recovers the pencil from **two strips plus analyticity near $[1,\infty)$**.
Where does (R) sit?

**(R) is strictly weaker than analyticity, and does not replace it.** By Theorem 2.4, everything (R)
can say splits into three parts: (i) $w_t$ is such that each slice of $\mathcal E(w_t)$ is a single
point — for which strict concavity (a *convexity* hypothesis on the pair $(\Phi_t,u_t)$, i.e.
$\mathcal W_t>0$) is sufficient; (ii) the end condition **(E$\infty$)** at the parabolic fixed point
$x=\infty$; (iii) the end condition **(E0)** at $x=0$. Of these, (ii) is **automatic** for any
$\mathcal L_1$-preserving path whose $\Phi_t',u_t'$ converge at $\infty$ (Cor. 2.5, via Lemma 2.3),
so it contributes *no* new information; and (iii) is a one-sided **inequality** about $(0,1]$, an
open condition, so it cannot pin down $\Phi_t|_{(0,1]}$ even in principle. That is the content of
Theorem 3.3: (R) leaves the whole free direction $C_c^\infty((0,1))$ of `characterization.md`
Theorem 1 untouched. **So (R) replaces neither Reading A's $C^\infty$, nor Reading B's half-plane
analyticity, nor Reading C's continuation through $x=1$ — under (R) alone, Reading A remains false,
and it remains false for the same reason.**

**What (R) *does* make redundant is the second-strip _exactness_ hypothesis — and nothing more.**
Corollary 4.5 says: *given* that both loci are preserved and $w_t$ is strictly concave, the strip-2
exactness hypothesis $\mathcal Z_t^{(2)}=\mathcal L_2^{\mathrm{full}}$ is *equivalent* to the
strip-1 one — both unwind to (E$\infty$)+(E0). That is a statement about two **exactness**
hypotheses, and it must not be misread as "(R) supplies the second strip". It does not, and it
cannot: Theorem 4 of `characterization.md` consumes (F2) through Theorem 3's structure
$\Phi=\ln x\cdot h(x/\ln x)$, and no hypothesis about the *zero set of a velocity* produces that
structure. So in the hypothesis of Corollary 4.2 ("first strip **and** second strip **and**
analyticity"), upgrading "preserves $\mathcal L_1$" to "the stationary set is exactly
$\mathcal L_1$" buys only the same two end conditions the second strip already gives — it does not
buy (F2) itself. Concretely, $\Theta_B\in\mathcal S_1\cap\mathcal
S_2$ shows that *both strips together* still leave $(0,1]$ free, which is precisely why Theorem 4
needs analyticity at and below $x=1$ — as `characterization.md` §7.1 and Prop. 2.5 already say.

**Where (R) *is* genuinely informative.** On $[1,\infty)$ it is a real constraint, and a
non-classical one: it forbids the *wobble at infinity* that all the known $C^\infty$
counterexamples carry. Family I is the canonical Reading-A counterexample, and Prop. 3.5 shows it
fails (R) at generic $t$ precisely because $\Theta_A'\not\to0$ — the phenomenon flagged in the
sharp warning of `characterization.md` Cor. 1.2. The Reading-B counterexamples of Theorem 2 have
$D\in C^\infty(\overline{\mathbb D})$, hence $\Theta'(x)=O(x^{-2})$ and $\Theta''(x)=O(x^{-3})$, so
$\mathcal W_t=x^{-2}+O(x^{-3})>0$ for large $x$: **they are not excluded by the mechanism of
Prop. 3.5** — and, by **Theorem 6.2′**, they are not excluded at all. So (R) fails under Reading B
as well as Reading A, and the honest frontier is Reading C alone — see §6, item (O1′).

---

## 6. The verdict, a summary table, and what is open

### 6.1 The sharpest statements proved

**Theorem 6.1 (the answer to the card, PROVED).** Let $(\Phi_t)_{t\in[0,1]}$ be an $\mathcal
L_1$-preserving path of $C^2$ generators on $X$, with $\Phi_0=\mathrm{id}$, $\Phi_1=\ln$, and with
$\Phi_t:X\to\mathbb R$ onto for $t\in(0,1)$ (at $t=0$ the image is $(0,\infty)$; cf. Rem. 2.7).
Assume, for each $t\in(0,1)$: (a) $\mathcal W_t=u_t'\Phi_t''-u_t''\Phi_t'>0$ on $X$; (b)
$u_t(\Phi_t^{-1}(0))<0$; (c) $\Phi_t'\to\lambda_\Phi(t)\in(0,\infty)$ and $u_t'\to\lambda_u(t)$ as
$x\to\infty$. Then
$$\mathcal Z_t=\mathcal L_1\ \text{for every }t\iff
\Bigl[\ \kappa_-(t)<\infty\ \ \text{and}\ \
\lim_{x\to0^+}\bigl[u_t(x)-\kappa_-(t)\,\Phi_t(x)\bigr]\le0\ \Bigr]\ \text{for every }t,
\qquad \kappa_-(t):=\lim_{x\to0^+}\frac{u_t'}{\Phi_t'} .$$
*(The finiteness clause is not decorative: hypothesis (a) makes $\omega_t$ strictly decreasing, so
$\kappa_-\in(-\infty,+\infty]$ always exists, but if $\kappa_-=+\infty$ then $E_-\equiv+\infty$ on
$\sigma<0$ and $\mathcal Z_t\supsetneq\mathcal L_1$. Theorem 2.4 carries the clause; referee
round 1 caught its omission here.)*
*The right-hand side is a one-sided inequality supported on $(0,1]$; it does not force
$\Phi_t\in\operatorname{span}\{x,\ln x\}$, and by Theorem 3.3 it is satisfied by an explicit
$C^\infty$ non-pencil family.* **Hence the rigidity conjecture is FALSE.** The same statement holds
verbatim on strip 2 with $\mathcal L_2^{\mathrm{full}}$ (Theorem 4.4, Cor. 4.5).

**Theorem 6.2 ((R) does not upgrade Reading B either; PROVED on $[1,\infty)^2$).** Let $\Theta$ be
a solution of Theorem 2 of `characterization.md` with finite odd data $y$, so that (Cor. 2.2)
$D\in C^\infty(\overline{\mathbb D})$ and $\Theta(x)=D(1-2/x)$ is real-analytic on $(1,\infty)$,
$C^\infty$ on $[1,\infty)$, and, by the chain rule with $z=1-2/x$, $dz/dx=2/x^2$,
$$\Theta'(x)=D'(z)\tfrac2{x^{2}},\qquad
\Theta''(x)=D''(z)\tfrac4{x^{4}}-D'(z)\tfrac4{x^{3}},$$
so that $|\Theta'|\le C_1x^{-2}$ and $|\Theta''|\le C_2x^{-3}$ on $[1,\infty)$ with
$C_1:=2\|D'\|_{\overline{\mathbb D}}$, $C_2:=4\|D''\|_{\overline{\mathbb D}}+4\|D'\|_{\overline{\mathbb D}}$
finite. *(The decay rates are **proved upstream** in Cor. 2.2, not assumed here.)* Take
$$\Phi_t(x)=(1-t)x+t\ln x+\lambda(t)\Theta(x),\quad u_t=\ln x-x+\lambda'(t)\Theta,\quad
\lambda(t)=\varepsilon\,t(1-t),\quad 0<\varepsilon<\frac4{5(C_1+C_2)},$$
so $\lambda(0)=\lambda(1)=0$, $\|\lambda\|_\infty\le\varepsilon/4$, $\|\lambda'\|_\infty\le\varepsilon$,
and restrict to $t\in(0,1)$. Then for $x\ge1$ one has $|u'|,|u''|,\Phi_q',|\Phi_q''|\le1$ — note
these are the **unperturbed** $\Phi_q=(1-t)x+t\ln x$, which is what the expansion of $\mathcal W_t$
in Theorem 3.3(b) involves (the $\lambda\lambda'$ terms cancel); $\Phi_t'=\Phi_q'+\lambda\Theta'$ may
exceed $1$ — so
$$\mathcal W_t\ \ge\ \frac1{x^{2}}-\tfrac54\varepsilon\bigl(|\Theta'|+|\Theta''|\bigr)
\ \ge\ \frac1{x^{2}}\Bigl(1-\tfrac54\varepsilon\bigl(C_1+\tfrac{C_2}x\bigr)\Bigr)>0 .$$
Two steps that were silent before: $\Phi_t'\ge\bigl((1-t)x^{2}+tx-\tfrac\varepsilon4C_1\bigr)/x^{2}
\ge\bigl(1-\tfrac\varepsilon4C_1\bigr)/x^{2}>0$ on $[1,\infty)$; and $\Theta\notin
\operatorname{span}\{x,\ln x\}$ because in disc coordinates $x=2/(1-z)$ has odd Taylor data
$(2,2,2,\dots)$ and $\ln x$ has $(1,\tfrac13,\tfrac15,\dots)$, so $Ax+B\ln x$ has odd data
$\bigl(2A+B,\,2A+\tfrac B3,\,2A+\tfrac B5,\dots\bigr)$, finitely supported only if $A=B=0$.
So $w_t$ is strictly concave on $[\Phi_t(1),\infty)$; $\Theta'\to0$ gives $\Theta(1)=0$
(Lemma 2.3) and hence (E$\infty$) exactly as in Theorem 3.3(d). Since $a,b\ge1$ forces
$s,\sigma\ge\Phi_t(1)$ and $s+\sigma\ge2\Phi_t(1)>\Phi_t(1)$, the slice argument of
Theorem 2.1(2)–(3) applies inside $[1,\infty)^2$ and gives
$$\mathcal Z_t\cap[1,\infty)^2=\mathcal L_1\quad\text{for every }t\in(0,1),$$
for a family that is **real-analytic on $(1,\infty)$ and not in $\operatorname{span}\{x,\ln x\}$**.
*So even the honest restricted question — "(R) on $[1,\infty)$" — is answered negatively for
Reading B.*

**Numerics for Theorem 6.2 (30 dps / cancellation-free float64; group 8).** For the $y=e_1$
solution, the Neumann iteration $x\leftarrow\frac12(Kx+r)$ of `characterization.md` Thm. 2 Step 4
converges in $53$ steps to $c_0=0.5892836537$, $c_2=0.3429835769$, $c_4=0.0542483836$,
$c_6=0.0085406970$ (all $c_n\ge0$, Prop. 2.5(i), so the evaluation is cancellation-free); the
$(\star)$ residual is $\le5\cdot10^{-16}$; (F1) for $\Phi_\star$ holds to $8.9\cdot10^{-16}$ on
$a\in[1.05,11]$; and
$$\Phi_\star(1)=D(-1)=0.000000000000,\qquad \Phi_\star'(1)=0.000000$$
— **Lemma 2.3 confirmed on a genuinely non-trivial (F1)-solution** (and consistent with
`characterization.md` §7 item 3, which derives $D(-1)=D'(-1)=0$ independently). Measured
$$C_1=\sup_{x\ge1}x^{2}|\Theta'|=3.991441,\qquad C_2=\sup_{x\ge1}x^{3}|\Theta''|=7.974351,
\qquad \tfrac4{5(C_1+C_2)}=0.066857 .$$
At $\varepsilon=0.05$ and $t\in\{0.25,0.5,0.75\}$, an $11$-slice scan
($b\in\{1,1.01,1.05,1.2,1.5,2,2.5,3,5,9,40\}$, $901$ log-spaced $a\in(1,3000)$, every sign change
bisected to $90$ bits) finds **exactly one zero per slice for $b>1$, at the $\mathcal L_1$ point
$a=b/(b-1)$, and none at $b=1$** — $\mathcal Z_t\cap[1,\infty)^2=\mathcal L_1$, reproduced.

### **Theorem 6.2′ ((O1) closes: a Reading-B counterexample on all of $X^2$; PROVED).**

*The counterexample to (R) need not be a compactly supported bump: it can be real-analytic on
$(1,\infty)$.* Let $\Phi_\star$ be as in Theorem 6.2 and let $\Psi\in C^\infty(\mathbb R)$ be a
Whitney–Seeley extension of $\Phi_\star|_{[1,\infty)}$ with all derivatives bounded (this exists by
Cor. 2.2, and is exactly the extension performed in `characterization.md` **Cor. 2.3**). Let
$\chi\in C^\infty$ with $\chi\equiv0$ on $(-\infty,\tfrac12]$, $\chi\equiv1$ on $[\tfrac34,\infty)$,
and put
$$\boxed{\ \Theta_\star:=\chi\cdot\Psi\ }\qquad\text{so}\qquad
\Theta_\star\equiv0\ \text{on }(0,\tfrac12],\qquad \Theta_\star|_{[1,\infty)}=\Phi_\star .$$
*(Cor. 2.3 sets $\Theta_\star=\Psi(\tfrac12)+\chi\cdot(\Psi-\Psi(\tfrac12))$, which is constant
$=\Psi(\tfrac12)$ on $(0,\tfrac12]$; **normalising that constant to $0$** is legitimate because (F1)
never evaluates $\Phi$ below $1$ — Observation 3.1 — and it is what makes (E0) close on the nose.)*
Then $\Theta_\star\in C^\infty((0,\infty))$ with $M_0:=\|\Theta_\star\|_\infty$,
$M_1:=\|\Theta_\star'\|_\infty$, $M_2:=\|\Theta_\star''\|_\infty$ all finite, $\Theta_\star\in
\mathcal S_1$, and $\Theta_\star\notin\operatorname{span}\{x,\ln x\}$. With
$\lambda(t)=\varepsilon\,t(1-t)$ and
$$0<\varepsilon<\varepsilon_\star:=\min\Bigl\{\frac1{M_0},\ \frac1{\tfrac94M_2+5M_1},\
\frac4{5(C_1+C_2)}\Bigr\},$$
the family $\Phi_t=(1-t)x+t\ln x+\lambda(t)\Theta_\star$, $t\in[0,1]$, satisfies **all** hypotheses
of Theorem 2.4 on **all** of $X$, hence
$$\boxed{\ \mathcal Z_t=\mathcal L_1\ \textbf{exactly, for every }t\in(0,1),\ \text{for a family
real-analytic on }(1,\infty).\ }$$

*Proof.* Write $q=t$, $\lambda=\lambda(t)$, $\mu=\lambda'(t)$, so $|\lambda|\le\varepsilon/4$,
$|\mu|\le\varepsilon$. Split $X=(0,\tfrac12]\cup[\tfrac12,1]\cup[1,\infty)$.

*(i) Generator, $t\in(0,1)$.* On $(0,\tfrac12]$, $\Theta_\star'=0$ and $\Phi_t'=(1-q)+q/x>0$. On
$[\tfrac12,1]$, $(1-q)+q/x\ge(1-q)+q=1$, so $\Phi_t'\ge1-\tfrac\varepsilon4M_1>0$. On
$[1,\infty)$, Theorem 6.2's bound. $\Phi_t\to-\infty$ at $0^+$ (where $\Theta_\star\equiv0$) and
$\to+\infty$ at $\infty$ ($\Theta_\star$ bounded): $\Phi_t$ is onto $\mathbb R$.
$\Phi_0=\mathrm{id}$, $\Phi_1=\ln$ on all of $X$ since $\lambda(0)=\lambda(1)=0$.

*(ii) $\mathcal W_t>0$ on $X$.* Expand as in Theorem 3.3(b):
$\mathcal W_t=x^{-2}+\lambda[u'\Theta_\star''-u''\Theta_\star']
+\mu[\Theta_\star'\Phi_q''-\Theta_\star''\Phi_q']$.
On $(0,\tfrac12]$: $\Theta_\star'=\Theta_\star''=0$, so $\mathcal W_t=x^{-2}>0$.
On $[\tfrac12,1]$: $x^{-2}\ge1$, and there $|u'|=|1/x-1|\le1$, $|u''|=1/x^{2}\le4$,
$\Phi_q'=(1-q)+q/x\le1+q\le2$, $|\Phi_q''|=q/x^{2}\le4$, so the perturbation is at most
$\tfrac\varepsilon4(M_2+4M_1)+\varepsilon(4M_1+2M_2)=\varepsilon(\tfrac94M_2+5M_1)<1$.
On $[1,\infty)$: Theorem 6.2's bound.

*(iii) $w_t(0)<0$.* $u_t=\ln x-x+\mu\Theta_\star\le-1+\varepsilon M_0<0$ on all of $X$.

*(iv) (E$\infty$).* $|\Theta_\star'|\le C_1x^{-2}\to0$, so $\Phi_t'\to1-q$ and $u_t'\to-1$, giving
$\kappa_+=-1/(1-q)$; and $\Theta_\star(1)=\Phi_\star(1)=0$ by Lemma 2.3. Hence
$\Phi_t(1)=1-q>0$, $u_t(1)=-1$, and $\kappa_+\Phi_t(1)=-1=u_t(1)$: (E$\infty$) holds exactly.

*(v) (E0).* $\Theta_\star\equiv0$ on $(0,\tfrac12]$, so $\kappa_-=\lim_{x\to0^+}\frac{1/x-1}{(1-q)+q/x}
=\frac1q<\infty$, and with $\mu-\lambda/q=\varepsilon(1-2q)-\varepsilon(1-q)=-\varepsilon q$,
$$G_-(x):=u_t(x)-\kappa_-\Phi_t(x)=-\frac xq-\varepsilon q\,\Theta_\star(x)
\ \xrightarrow[x\to0^+]{}\ 0 ,$$
since $\Theta_\star$ vanishes identically near $0$. So the limit is $\le0$ (indeed $=0$),
$\sigma^{**}=-\infty$. **This is precisely where normalising the constant to $0$ is used**: with
$\Theta_\star\equiv c_0$ on $(0,\tfrac12]$ the limit would be $-\varepsilon q c_0$, still $\le0$
for $c_0\ge0$, but $>0$ — hence a violation — if $c_0<0$.

*(vi) Non-pencil.* Theorem 6.2's odd-data argument, applied to $\Theta_\star|_{[1,\infty)}=\Phi_\star$.

By Theorem 2.4, $\mathcal Z_t=\mathcal L_1$ on all of $X^2$. $\blacksquare$

**Remark 6.3 (what 6.2′ costs and what it buys).** It buys: the counterexample to (R) is now
**real-analytic on $(1,\infty)$** (holomorphic on $\{\operatorname{Re}x>1\}$), i.e. it lives at
Reading B, not merely Reading A — so (R) fails under exactly the two regularity hypotheses the
locus itself motivates. It costs: $M_0,M_1,M_2$ are Whitney–Seeley constants, finite but not
computed, so $\varepsilon_\star$ is explicit as a formula with two of its three entries
non-numerical. The third, $\tfrac4{5(C_1+C_2)}=0.066857$, *is* numerical (group 8), and on
$[1,\infty)$ — the only region where the two families differ in an essential way — the whole
argument is quantitative. *(Referee round 1 proposed this upgrade; it survives, so item (O1) of the
previous revision is now a theorem and has been removed from the open list.)*

### 6.2 Summary table

| # | Statement | Status |
|---|---|---|
| Thm. 1.1 | General-path rank velocity $\partial_tA_t=[u_t(a)+u_t(b)-u_t(y)]/\Phi_t'(y)$, both strips | **[PROVED]** |
| Prop. 1.3 | $\mathcal L_1$-preservation $\iff\Phi_t\in\mathcal S_1$ $\Rightarrow u_t\in\mathcal S_1$ $\Rightarrow\mathcal L_1\subseteq\mathcal Z_t$ | **[PROVED]** |
| Thm. 1.5 | $\mathcal Z_t=(\Phi_t\!\times\!\Phi_t)^{-1}\mathcal E(w_t)$: the stationary set is the **additivity locus** of $w_t=u_t\circ\Phi_t^{-1}$ | **[PROVED]** |
| Thm. 4.1 | Strip 2: the stationary set is the **homogeneity locus** $\{w_t(bs)=b\,w_t(s)\}$ | **[PROVED]** |
| Lem. 2.0 | $w_t$ strictly concave $\iff\omega_t=u_t'/\Phi_t'$ strictly decreasing $\iff\mathcal W_t>0$ | **[PROVED]** |
| Thm. 2.1 | Under strict concavity, $\mathcal E(w)$ is a single $C^1$ graph over $(\sigma^{*},\infty)\sqcup(-\infty,\sigma^{**})$ | **[PROVED]** |
| Lem. 2.3/4.3 | End identity $\Phi(1)=\lim_{x\to\infty}\Phi'(x)$ for solutions of (F1) — and of (F2) | **[PROVED]** |
| Thm. 2.4 | $\mathcal Z_t=\mathcal L_1\iff$ (E$\infty$) $\wedge$ (E0); explicit unwinding of both | **[PROVED]** |
| Cor. 2.5 | (E$\infty$) is **automatic** whenever $\Phi_t',u_t'$ converge at $\infty$ | **[PROVED]** |
| Cor. 2.6 | Construction A, strip 1: re-derivation of `rank_velocity.md` Thm. 2.1 | **[PROVED]** |
| Cor. 4.6 | Construction A, strip 2, in closed form $T=\psi(1-\ln\psi)/((1-q)\psi+q)$: $T>0\iff r<\Phi_q(e)$ | **[PROVED]** |
| Obs. 3.1 | Every $\Theta\in C_c^\infty((0,1))$ solves (F1) **and** (F2) exactly | **[PROVED]** |
| **Thm. 3.3** | **Explicit $C^\infty$ non-pencil family with $\mathcal Z_t=\mathcal L_1$ exactly for every $t$ — the conjecture is FALSE** | **[PROVED]** |
| Prop. 3.5 | Wobble mechanism: $\Theta'\not\to0$ and $\mathcal A(t)\ne0$ $\Rightarrow$ $\omega_t$ non-monotone | **[PROVED]** |
| — | Family I (Cor. 1.2 of `characterization.md`) has $\ge75$ extra stationary points per slice at $t=0.35,0.45,0.55$ | **[NUMERICAL]** |
| Prop. 3.7 | $\liminf_sF_t<0<\limsup_sF_t$ $\Rightarrow$ infinitely many extra stationary points | **[PROVED]** |
| Lem. 4.2 | Upper and lower halves of $\mathcal L_2^{\mathrm{full}}$ impose the *same* condition on $\Phi$ | **[PROVED]** |
| Thm. 4.4 | Strip 2: same $\sigma^{*},\sigma^{**}$, same criterion (roots **with multiplicity**); $\mathcal Z^{(2)}_t=\mathcal L_2^{\mathrm{full}}\iff$ (E$\infty$)$\wedge$(E0) | **[PROVED]** |
| Cor. 4.5 | Strip-2 (R) $\iff$ strip-1 (R): the second strip adds nothing once (R) is imposed | **[PROVED]** |
| Rem. 3.3′ | $E_+=\ln x/(1-t)+\varepsilon(1-t)\Theta$, $E_-=-x/t-\varepsilon t\Theta$; both close with $\sim10^3\times$ headroom | **[PROVED]** |
| Thm. 6.2 | (R) on $[1,\infty)^2$ also fails, for a Reading-B (real-analytic on $(1,\infty)$) family; $C_1=3.991441$, $C_2=7.974351$ | **[PROVED]** |
| **Thm. 6.2′** | **The counterexample can be taken real-analytic on $(1,\infty)$ on all of $X^2$** (Whitney–Seeley extension, constant normalised to $0$) — closes the previous (O1) | **[PROVED]** |

### 6.3 Open points

* **(O1′)** **Reading C** — real-analytic on all of $(0,\infty)$ — is now the *only* surviving
  regularity hypothesis, and it is untouched by (R). Theorem 6.2′ removes the previous (O1) (the
  Whitney–Seeley extension) and puts the counterexample at Reading B; the Reading-B family is
  singular exactly at $x=1$ (`characterization.md` Prop. 2.5), which is precisely what Reading C
  adds. Conjecturally **(R) contributes nothing to Reading C**: every mechanism it supplies is
  either automatic ((E$\infty$), Cor. 2.5) or an open inequality on $(0,1]$ ((E0)), and Reading C's
  strength comes from analytic continuation, not from the equation. Proving that would be a genuine
  negative result about this entire line of attack. **[OPEN]**
* **(O2)** Sharpen Prop. 3.5 to a theorem: *if $\Theta\in\mathcal S_1$ is $C^2$ with
  $\limsup_{x\to\infty}x^{2}|\Theta''(x)|=\infty$, must every admissible path through $\Theta$ have
  extra stationary points for a.e. $t$?* Numerics say yes for $\Theta_A$; the missing step is a
  lower bound on the oscillation of $s\mapsto\int_s^{s+\sigma}w_t'$, i.e. a non-cancellation
  statement for the $C$-orbit generations. **[OPEN]**
* **(O3)** Drop strict concavity. Theorem 2.1 uses it only to make each slice of $F_t$ monotone. Is
  there a weaker, checkable condition on $(\Phi_t,u_t)$ — e.g. total positivity, or a Chebyshev-system
  condition on $\{1,w_t\}$ — under which $\mathcal E(w_t)$ is still a single curve? **[OPEN]**
* **(O4)** The degenerate case $\mathcal W_t\equiv0$ (Remark 1.6) is a *pure gauge* motion,
  $\Phi_t=c(t)\Phi_0$; between that and strict concavity there is a stratum $\mathcal W_t\ge0$ with
  interior zeros, unclassified here. **[OPEN]**
* **(O5)** Make $\varepsilon_\star$ of Theorem 6.2′ fully numerical by exhibiting a concrete
  extension of $\Phi_\star$ below $1$ with computed $M_0,M_1,M_2$ (Whitney–Seeley supplies only
  finiteness). This is bookkeeping, not mathematics, but it would make 6.2′ as quantitative as 3.3.
  **[OPEN]**

### 6.4 Numerics

`tests/test_stationary_rigidity.py` (mpmath 30 dps, plus cancellation-free float64 for the
Theorem-2 coefficients — legitimate by `characterization.md` Prop. 2.5(i); 8 groups,
**78/78 passing**): the velocity
formula against finite differences on both strips and all three families; the Cauchy- and
homogeneity-defect identities; (F1)/(F2) for $\Theta_A,\Theta_B$ and their non-pencil-ness;
vanishing on $\mathcal L_1$; Lemma 2.3; the four hypotheses of Theorem 3.3 plus a nine-slice
zero-set scan at $t=0.25,0.5,0.75$ giving **exactly** the $\mathcal L_1$ point for $b>1$ and nothing
for $b\le1$; the non-monotonicity of $\omega_t$ and the extra stationary points of Family I at
$t=0.35,0.45,0.55$ (re-solved at 30 dps, sign changes confirmed, distance to $\mathcal L_1$
$\approx0.62$–$0.76$); and the strip-2 locus including the witness $(4,\tfrac12)$ of
`rank_velocity.md` Rem. 0.2, the line $b=1$, and the cusp $r^{*}=\Phi_q(e)$ — the last now via the
**closed form** of Cor. 4.6, checked against the naive $r\,w'-w$ to $10^{-20}$ *relative* on
$r>0$ and then used on $280$ sample points of $[-30,5)$ where the naive form underflows.
**Group 8** (new, referee round 1) builds the Theorem-2 solution from scratch — Neumann iteration
for $(\star)$, the $(\star)$ residual, (F1) for $\Phi_\star$, $\Phi_\star(1)=\Phi_\star'(1)=0$
(Lemma 2.3 on a non-trivial solution), $C_1=3.991441$, $C_2=7.974351$, $\mathcal W_t>0$ and
$\Phi_t'>0$ on $[1,\infty)$, and the $11$-slice zero-set scan giving
$\mathcal Z_t\cap[1,\infty)^2=\mathcal L_1$ at $t=0.25,0.5,0.75$ — i.e. Theorem 6.2 end to end,
which is the quantitative half of Theorem 6.2′.
