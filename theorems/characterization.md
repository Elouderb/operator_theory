# Degeneracy-locus preservation: one strip does not suffice under $C^\infty$ or half-plane analyticity; two strips characterize Construction A

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{+}=\{a^{\,b-1}=b,\ b>1\}$, the **upper half only** — widen it to $\mathcal L_2^{\mathrm{full}}$ before importing the symbol elsewhere (DEFINITIONS.md §3.3).

**Card:** 617911f9 · **Date:** 2026-08-25 (rev. 2, after adversarial referee report)
**Numerical verification:** `tests/test_characterization.py`
**Sources:** `continuous_hyperoperation_framework_checkpoint.md` §15–25, §96–97; `review_2026-08-25.md` §2

---

## 0. Summary of what is proved

| # | Statement | Status |
|---|---|---|
| Prop. 1 | Four equivalent forms of the first-strip condition, ending in a transfer-operator fixed-point equation for the parabolic quadratic map \(w\mapsto w^2+\tfrac14\) | **proved** |
| Thm. 1 | With **no** regularity: \(\Phi\) is free *exactly* on \((0,4)\) and uniquely determined on \([4,\infty)\); solution space \(\cong\) all functions on \((0,4)\) | **proved** |
| Cor. 1.2 | Explicit \(C^\infty\), strictly increasing counterexample family on \((0,\infty)\) (with the sharp condition on the interpolation weight \(\lambda\)) | **proved** |
| Thm. 2 | **Half-plane analyticity is not enough.** The solution space \(\mathcal A\) on \(\{\operatorname{Re}x>1\}\) *contains a subspace in linear bijection with \(\ell^\infty\)*; the full \(\mathcal A\) is characterized by \((\star)\) but is not classified here | **proved** |
| Cor. 2.3 | Explicit family \(\Phi_t\), \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), real-analytic on \((1,\infty)\), \(C^\infty\) and strictly increasing on \((0,\infty)\), preserving the locus for every \(t\), not in \(\operatorname{span}\{x,\ln x\}\) | **proved** |
| Prop. 2.5 | Those counterexamples are **not** real-analytic at \(x=1\) — proved from one numerical input (radius of convergence \(=1\)) via Pringsheim–Vivanti plus an exact evenness identity | **proved modulo one numerical input** |
| Thm. 3 | The **second-strip** condition is solved completely: \(\Phi(x)=\ln x\cdot h(x/\ln x)\), \(h\) arbitrary | **proved** |
| Cor. 3.2/3.3 | Second-strip conjecture is **false even for real-analytic generators on \((0,\infty)\)**: \(\Phi(x)=x-(\ln x)^2/x\) | **proved** |
| Thm. 4 | **Positive result.** First strip **and** second strip **and** \(\Phi\) real-analytic on a neighbourhood of \([1,\infty)\) \(\Rightarrow\) \(\Phi\in\operatorname{span}\{x,\ln x\}\) on \([1,\infty)\); on \((0,\infty)\) if \(\Phi\) is real-analytic there | **proved** |
| Cor. 4.2 | Under those hypotheses every \(\Phi_t\) lies in the Construction-A pencil \(\{(1-q)x+q\ln x: q\in[0,1]\}\), \(q(0)=0\), \(q(1)=1\); \(q\) is continuous if \(t\mapsto\Phi_t\) is | **proved** |
| §7.1 | Open: first strip alone with \(\Phi\) real-analytic on **all** of \((0,\infty)\) | **open** |

### The verdict, stated carefully

`review_2026-08-25.md` §2 conjectures: generators \(\Phi_t:(0,\infty)\to\) image, \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), "\(\Phi_t\) analytic in \(x\)", locus preservation for all \(t\) \(\Rightarrow\) \(\Phi_t\in\operatorname{span}\{x,\ln x\}\). The regularity clause admits two readings, and they have **different answers**:

* **Reading A — \(C^\infty\) on \((0,\infty)\): FALSE.** Corollary 1.2 gives an explicit counterexample family.
* **Reading B — real-analytic on \((1,\infty)\) (equivalently holomorphic on \(\{\operatorname{Re}x>1\}\)), i.e. analytic on the entire region the locus and its image occupy: FALSE.** Theorem 2 and Corollary 2.3 give an infinite-dimensional counterexample family, each member \(C^\infty\) and strictly increasing on all of \((0,\infty)\).
* **Reading C — real-analytic on all of \((0,\infty)\) (the literal reading of the review, since the stated domain is \((0,\infty)\)): OPEN.** This is §7.1. The counterexamples of Reading B do not survive it: Proposition 2.5 shows they are singular exactly at \(x=1\), which is the one point Reading C adds beyond Reading B. Note the functional equation says nothing whatsoever about \(\Phi|_{(0,1]}\); under Reading C all the extra strength comes from analytic continuation, not from the equation.

So the conjecture is refuted under the two regularity hypotheses that the locus itself motivates, and remains open under the strictly stronger literal one. Separately, the **second-strip** analogue is refuted outright, even under Reading C.

Theorem 4 is the positive counterpart: degeneracy preservation on **both** strips — which is what Construction A actually does (review §2) — together with real-analyticity, does force Construction A.

---

## 1. Setting and definitions

Throughout, a **generator** is a map \(\Phi:(0,\infty)\to\mathbb R\) that is continuous and strictly monotone (hence a homeomorphism onto an interval). Two generators define

\[
A_\Phi(a,b)=\Phi^{-1}\bigl(\Phi(a)+\Phi(b)\bigr),
\qquad
M_\Phi(a,b)=\Phi^{-1}\bigl(b\,\Phi(a)\bigr) .
\]

\(A_\Phi\) is the first-strip (addition \(\to\) multiplication) operation, \(M_\Phi\) its hyperoperation successor on the second strip (multiplication \(\to\) exponentiation); see checkpoint §16, §19–21. The **gauge** \(\Phi\mapsto c\Phi\) (\(c\ne 0\)) leaves both \(A_\Phi\) and \(M_\Phi\) unchanged.

**Construction A** is \(\Phi_q(x)=(1-q)x+q\ln x\), \(q\in[0,1]\); \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\).

**First-strip degeneracy locus.**
\[
\mathcal L_1=\{(a,b)\in(0,\infty)^2:\ (a-1)(b-1)=1\}.
\]
If \((a,b)\in\mathcal L_1\) then \(a,b>1\) (if \(a,b<1\) then \((1-a)(1-b)<1\)), \(b=\dfrac{a}{a-1}\), \(\dfrac1a+\dfrac1b=1\), and
\[
a+b \;=\; ab \;=\; \frac{a^2}{a-1}\;=:\;C(a) .
\]
So \(A_0(a,b)=a+b\) and \(A_1(a,b)=ab\) agree: the triple is degenerate at both integer endpoints of the strip. For a generator \(\Phi\), \(A_\Phi\) preserves the locus iff

\[
\boxed{\;\Phi(a)+\Phi\!\Bigl(\frac{a}{a-1}\Bigr)=\Phi\!\Bigl(\frac{a^2}{a-1}\Bigr)\qquad\text{for all }a>1.\;}
\tag{F1}
\]

Equivalently, in the parametrisation of the card (\(a=1+s\), \(b=1+1/s\), \(g(s)=\Phi(1+s)\)): \(g(s)+g(1/s)=g(1+s+1/s)\).

**Second-strip degeneracy locus.**
\[
\mathcal L_2=\{(a,b):\ a^{\,b-1}=b,\ b>1\}=\Bigl\{\bigl(b^{1/(b-1)},\,b\bigr):b>1\Bigr\},
\]
on which \(ab=a^b\), i.e. \(M_0(a,b)=M_1(a,b)\). For a generator \(\Phi\), \(M_\Phi\) preserves it iff

\[
\boxed{\;b\,\Phi\bigl(b^{1/(b-1)}\bigr)=\Phi\bigl(b^{\,b/(b-1)}\bigr)\qquad\text{for all }b>1.\;}
\tag{F2}
\]

(The operations \(A_\Phi,M_\Phi\) presuppose that \(\Phi\) is injective; the theorems below are stated for the functional equations (F1), (F2) themselves, which make sense for arbitrary \(\Phi\), and specialise to statements about \(A_\Phi,M_\Phi\) when \(\Phi\) is a generator.)

Both (F1) and (F2) are **linear** in \(\Phi\), so their solution sets are real vector spaces. Both are satisfied by \(x\) and by \(\ln x\), hence by \(\operatorname{span}\{x,\ln x\}\) — for the trivial reason that on \(\mathcal L_1\) one has \(a+b=ab\) and on \(\mathcal L_2\) one has \(ab=a^b\).

**Note on domains.** \(\mathcal L_1\) lives entirely in \(a,b>1\), \(c\ge4\); \(\mathcal L_2\) lives in \(a\in(1,e)\), \(c\in(e,\infty)\). *Neither functional equation constrains \(\Phi\) on \((0,1]\) at all.* Any statement forcing \(\Phi\) on \((0,1]\) does so only through a regularity hypothesis (analytic continuation), never through the equation.

---

## 2. Proposition 1 — four equivalent forms

**Proposition 1.** For \(\Phi:(1,\infty)\to\mathbb R\) the following are equivalent.

1. **(F1)**: \(\Phi(a)+\Phi\!\left(\frac{a}{a-1}\right)=\Phi\!\left(\frac{a^{2}}{a-1}\right)\) for all \(a>1\).
2. **Logistic form.** With \(\Psi(\alpha):=\Phi(1/\alpha)\) on \((0,1)\):
   \[\Psi(\alpha)+\Psi(1-\alpha)=\Psi\bigl(\alpha(1-\alpha)\bigr),\qquad \alpha\in(0,1).\]
3. **Disc form.** With \(D(z):=\Phi\!\left(\frac{2}{1-z}\right)\) on \((-1,1)\) and \(\zeta(z)=\frac{1+z^{2}}{2}\):
   \[D(z)+D(-z)=D\bigl(\zeta(z)\bigr),\qquad z\in(-1,1).\]
4. **Transfer-operator form.** For every \(u\in\zeta\bigl(\mathbb D\bigr)=D(\tfrac12,\tfrac12)\),
   \[D(u)=\!\!\sum_{z:\ \zeta(z)=u}\!\! D(z)\quad\text{(roots counted with multiplicity)},\]
   i.e. with \(\widetilde D(w):=D(2w)\) and \(q(w)=w^{2}+\tfrac14\), \(\widetilde D=\mathcal L_q\widetilde D\) where \((\mathcal L_qf)(u)=\sum_{q(w)=u}f(w)\): \(\widetilde D\) is a fixed point of the *unweighted transfer operator of the parabolic quadratic map* \(w\mapsto w^{2}+\frac14\) (the "cauliflower" map).

*Proof.* (1)\(\Leftrightarrow\)(2): put \(\alpha=1/a\); then \(1-\alpha=1/b\) because \(1/a+1/b=1\), and \(\alpha(1-\alpha)=1/(ab)=1/c\).

(2)\(\Leftrightarrow\)(3): put \(\alpha=\frac{1-z}{2}\), so \(1-\alpha=\frac{1+z}{2}\) and \(\alpha(1-\alpha)=\frac{1-z^{2}}{4}=\frac{1-\zeta(z)}{2}\). Equivalently \(z=1-\frac2a\); the Möbius map \(z\mapsto \frac{2}{1-z}\) sends \((-1,1)\) onto \((1,\infty)\) with \(0\mapsto2\), \(-1\mapsto1\), \(1\mapsto\infty\), and conjugates \(a\mapsto\frac{a}{a-1}\) to \(z\mapsto-z\) and \(a\mapsto\frac{a^{2}}{a-1}\) to \(z\mapsto\zeta(z)\).

(3)\(\Leftrightarrow\)(4): \(\zeta(z)=u\) has the two roots \(z=\pm\sqrt{2u-1}\), so \(\sum_{\zeta(z)=u}D(z)=D(z)+D(-z)\) for either root \(z\). **Multiplicity matters at \(u=\frac12\)**, where the double root is \(z=0\) and the identity reads \(2D(0)=D(\tfrac12)\) — which is (3) at \(z=0\). The identity is asserted only for \(u\in\zeta(\mathbb D)=D(\frac12,\frac12)\), the image of the disc. Substituting \(z=2w\) turns \(\zeta\) into \(w\mapsto w^{2}+\frac14\). \(\square\)

Two structural facts follow at once and organise everything below.

* \(\zeta\) maps \((-1,1)\) **onto** \([\tfrac12,1)\); equivalently \(C\) maps \((1,\infty)\) onto \([4,\infty)\). Preservation is a one-way propagation.
* \(\zeta\) has a **parabolic fixed point at \(z=1\)** (\(\zeta(1)=1,\ \zeta'(1)=1\)), i.e. at \(x=\infty\); the other real boundary point \(z=-1\) is \(x=1\). All the delicacy of the problem sits at these two points.

---

## 3. Theorem 1 — the unregularised solution space

Define, for \(x\ge4\),
\[
\alpha(x)=\frac{x+\sqrt{x^{2}-4x}}{2},\qquad \beta(x)=x-\alpha(x)=\frac{x-\sqrt{x^{2}-4x}}{2}.
\]

**Lemma 1.1.** For \(x\ge 4\): \(\alpha(x)\) is the unique \(a\ge2\) with \(C(a)=x\); \(\beta(x)=\frac{\alpha(x)}{\alpha(x)-1}\in(1,2]\); and \(2\le\alpha(x)<x-1\).

*Proof.* \(C(a)=\frac{a^{2}}{a-1}\) has \(C'(a)=\frac{a^{2}-2a}{(a-1)^{2}}\), so \(C\) decreases on \((1,2]\), increases on \([2,\infty)\), \(C(2)=4\), \(C\to\infty\) at both ends: \(C:[2,\infty)\to[4,\infty)\) is an increasing bijection and \(\alpha\) is its inverse (solve \(a^{2}-xa+x=0\)). The two roots of \(a^{2}-xa+x=0\) are \(\alpha,\beta\) with \(\alpha+\beta=\alpha\beta=x\), which is exactly the locus relation; hence \(\beta=\alpha/(\alpha-1)\in(1,2]\). Finally \(\alpha(x)<x-1\iff\sqrt{x^{2}-4x}<x-2\iff x^{2}-4x<x^{2}-4x+4\), always true. \(\square\)

**Theorem 1 (complete description, no regularity).**
Let \(\mathcal S_1\) be the set of **all** functions \(\Phi:(0,\infty)\to\mathbb R\) satisfying (F1). Then the restriction map
\[
\mathcal S_1\longrightarrow \mathbb R^{(0,4)},\qquad \Phi\longmapsto \Phi|_{(0,4)}
\]
is a linear **bijection**. Explicitly, \(\Phi\) is free on \((0,4)\) and on \([4,\infty)\) is given by the well-founded recursion
\[
\boxed{\ \Phi(x)=\Phi\bigl(\alpha(x)\bigr)+\Phi\bigl(x-\alpha(x)\bigr),\qquad x\ge4.\ }
\]

*Proof.* By Lemma 1.1 the involution \(\iota(a)=a/(a-1)\) of \((1,\infty)\) fixes \(2\), exchanges \((1,2)\) and \((2,\infty)\), and satisfies \(C\circ\iota=C\); hence the family of conditions (F1) indexed by \(a>1\) is the same as the family indexed by \(a\in[2,\infty)\), i.e. one condition for each \(x=C(a)\in[4,\infty)\), namely \(\Phi(x)=\Phi(\alpha(x))+\Phi(\beta(x))\). Distinct \(x\) give conditions with distinct left-hand sides, so no value is over-determined, and the values \(\Phi(x)\), \(x\in(0,4)\), occur only on right-hand sides.

Well-foundedness: \(\beta(x)\in(1,2]\subset(0,4)\) is always base data, and \(\alpha(x)<x-1\), so iterating \(x\mapsto\alpha(x)\) strictly decreases the argument by more than \(1\) at each step and reaches \((0,4)\) in at most \(\lceil x\rceil\) steps. Hence for each \(\Phi_0:(0,4)\to\mathbb R\) there is exactly one extension in \(\mathcal S_1\). \(\square\)

**Corollary 1.1.** \(\mathcal S_1\) is infinite dimensional (of the dimension of \(\mathbb R^{(0,4)}\)). The interval \((0,4)\) is **exactly** the free set: no point of \((0,4)\) lies in \(C((1,\infty))=[4,\infty)\), and every point of \([4,\infty)\) is determined.

*(This makes precise the parenthetical in `review_2026-08-25.md` §2. In the card's variable \(s=x-1\) the free set is \(s\in(-1,3)\); the part of it that the card's parametrisation \(g(s)=\Phi(1+s)\), \(s>0\), can see is \(s\in(0,3)\), and the remaining piece \(s\in(-1,0]\), i.e. \(\Phi|_{(0,1]}\), is never mentioned by the equation at all. Propagation is consistent because each equation determines exactly one new value.)*

**Corollary 1.2 (\(C^\infty\), strictly increasing counterexample family).**
Let \(\varphi\in C_c^{\infty}\bigl((2.5,3.5)\bigr)\), \(\varphi\ge0\), \(\varphi\not\equiv0\). Let \(\Theta\in\mathcal S_1\) be the extension of the seed \(\Theta_0=\varphi\) on \((0,4)\). Then:

1. \(\Theta(x)=\Theta(\alpha(x))\) for \(x\ge4\) (because \(\beta(x)\in(1,2]\), where \(\varphi=0\)); hence \(\Theta=\varphi\circ\alpha^{\circ k}\) on \(C^{\circ k}\bigl([2.5,3.5]\bigr)\) and \(\Theta=0\) off \(\bigcup_{k\ge0}C^{\circ k}([2.5,3.5])\).
2. *(structural, not numerical)* The sets \(C^{\circ k}([2.5,3.5])\), \(k\ge0\), are **pairwise disjoint**. Indeed \(C^{\circ j}(a)\ge4\) for \(a\ge2.5\), \(j\ge1\), so \(\alpha^{\circ k}\circ C^{\circ k}=\mathrm{id}\) on \([2.5,3.5]\); if \(x\in C^{\circ k}([2.5,3.5])\) then \(\alpha^{\circ k}(x)\in[2.5,3.5]\subset(0,4)\), so \(\alpha^{\circ(k+1)}(x)\) is undefined and \(x\notin C^{\circ k'}([2.5,3.5])\) for any \(k'>k\). Moreover \(\Theta\equiv0\) on \([4,C(2.5)]=[4,4.1\overline{6}]\), and \(\alpha\) is real-analytic on \((4,\infty)\). Hence \(\Theta\in C^{\infty}\bigl((0,\infty)\bigr)\).
3. \(\|\Theta\|_\infty\le\|\varphi\|_\infty\) and \(\|\Theta'\|_\infty\le M\|\varphi'\|_\infty\), where the relevant supremum is taken **along the orbits** (over all \(x\ge4\) one has \(\sup(\alpha^{\circ k})'=+\infty\), since \(\alpha'(x)\to\infty\) as \(x\to4^{+}\); but \(\Theta'\) vanishes there):
   \[
   M:=\sup_{k\ge1}\ \sup_{x\in C^{\circ k}([2.5,3.5])}(\alpha^{\circ k})'(x)
   \le\exp\Bigl(\sum_{j\ge0}\frac{1}{(2.5+j)(0.5+j)}\Bigr)=e^{4/3}=3.7937 .
   \]
   *Proof:* \((\alpha^{\circ k})'=\prod_j 1/C'(a_j)\) along the orbit, \(1/C'(a)=1+\frac{1}{a(a-2)}\), \(\log(1+u)\le u\); the orbit points satisfy \(a_j\ge2.5+j\) because \(C(a)-a=\frac{a}{a-1}>1\); and \(\sum_{j\ge0}\frac1{(j+0.5)(j+2.5)}=\frac12\bigl(\frac1{0.5}+\frac1{1.5}\bigr)=\frac43\). (Numerically \(M=2.4983\).)
4. \(\Theta\equiv0\) on \((0,2.5]\) and \(\Theta\not\equiv0\); no non-zero element of \(\operatorname{span}\{x,\ln x\}\) vanishes on an interval, so \(\Theta\notin\operatorname{span}\{x,\ln x\}\).

Consequently, with \(0<\varepsilon<1/(M\|\varphi'\|_\infty)\) and
\[
\boxed{\ \lambda(t)=\varepsilon\,t(1-t)^{2}\ }\qquad\text{(or, more generally, any }\lambda\text{ with }|\lambda(t)|\le\varepsilon(1-t)\text{ and }\lambda(0)=\lambda(1)=0),
\]
the family
\[
\Phi_t(x)=(1-t)x+t\ln x+\lambda(t)\,\Theta(x)
\]
consists of strictly increasing \(C^{\infty}\) generators on \((0,\infty)\) with \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), such that \(A_{\Phi_t}\) preserves \(\mathcal L_1\) for **every** \(t\), yet \(\Phi_t\notin\operatorname{span}\{x,\ln x\}\) whenever \(\lambda(t)\ne0\).

*Monotonicity.* Off \(\operatorname{supp}\Theta'\), \(\Phi_t'=(1-t)+t/x>0\). On \(\operatorname{supp}\Theta'\subset[2.5,\infty)\),
\[
\Phi_t'\ \ge\ (1-t)+\frac tx-|\lambda(t)|\,M\|\varphi'\|_\infty\ \ge\ (1-t)\bigl(1-\varepsilon M\|\varphi'\|_\infty\bigr)>0\quad(t<1),
\]
using \(|\lambda(t)|\le\varepsilon(1-t)\); and \(\Phi_1=\ln\) since \(\lambda(1)=0\).

> **Warning (this is sharp).** The bound \(|\lambda(t)|\le\varepsilon(1-t)\) cannot be dropped: \(\|\Theta'\|_\infty\) does **not** decay at infinity — \((\alpha^{\circ k})'\) *increases* to \(M\), so late generations carry \(|\Theta'|\approx M\|\varphi'\|_\infty\) at points \(x\to\infty\), where \((1-t)+t/x\to(1-t)\). Concretely, for the bump \(\varphi(x)=e\exp\bigl(-1/(1-4(x-3)^{2})\bigr)\) one has \(\|\varphi'\|_\infty=4.34071\), \(M=2.49835\); taking \(\varepsilon=0.999/(M\|\varphi'\|_\infty)=0.09212\) and the *inadmissible* weight \(\lambda(t)=\varepsilon t\sqrt{1-t}\) gives, at the generation-40 point \(x^{*}=47.1955\) where \(\Theta'(x^{*})=-6.77881\),
> \[\Phi_{0.9}'(x^{*})=-0.0587<0 .\]
> With \(\lambda(t)=\varepsilon t(1-t)^{2}\) the same scan gives \(\min\Phi_t'=+0.0686>0\).

So **Reading A of the conjecture (\(C^\infty\) on \((0,\infty)\)) is false.**

---

## 4. Theorem 2 — half-plane analyticity is **not** enough

Let \(\mathbb D=\{|z|<1\}\) and \(H=\{a\in\mathbb C:\operatorname{Re}a>1\}\). The Möbius map \(z\mapsto \frac{2}{1-z}\) is a conformal bijection \(\mathbb D\to H\) with \(0\mapsto2\), \(-1\mapsto1\), \(1\mapsto\infty\). Note \(\zeta(\mathbb D)\subset\mathbb D\) since \(|1+z^{2}|\le1+|z|^{2}<2\).

**Theorem 2.** Let
\[
\mathcal A=\Bigl\{\Phi:H\to\mathbb C\ \text{holomorphic, real on }(1,\infty),\ \text{satisfying (F1) on }(1,\infty)\Bigr\},
\]
and write \(D(z)=\Phi\bigl(\tfrac{2}{1-z}\bigr)=\sum_{n\ge0}c_nz^{n}\).

1. \(\Phi\in\mathcal A\) **iff** the coefficients satisfy
   \[
   \sum_{n\ge m}\binom{n}{m}2^{-n}c_n=2\,c_{2m}\qquad(m\ge0).
   \tag{$\star$}
   \]
2. Let \(\mathcal A_b\subset\mathcal A\) be the subset for which \((c_n)\) is bounded. Then
   \[
   \mathcal A_b\longrightarrow \ell^{\infty}_{\mathbb R}(\{1,3,5,\dots\}),\qquad \Phi\longmapsto (c_1,c_3,c_5,\dots)
   \]
   is a **linear bijection**. In particular \(\mathcal A\) contains a subspace in linear bijection with \(\ell^{\infty}\); it is infinite-dimensional and strictly contains \(\operatorname{span}\{x,\ln x\}\).

*(We do **not** claim \(\mathcal A=\mathcal A_b\): \((\star)\) characterizes all of \(\mathcal A\), but solutions with unbounded coefficients are not classified here.)*

*Proof.*

**Step 1 (disc form).** By Proposition 1, \(\Phi\in\mathcal A\) iff \(D\) is holomorphic on \(\mathbb D\), real on \((-1,1)\), and \(D(z)+D(-z)=D(\zeta(z))\) on \((-1,1)\); by the identity theorem this then holds on all of \(\mathbb D\).

**Step 2 (coefficients).** Put \(u=z^{2}\). Then \(D(z)+D(-z)=2\sum_{m\ge0}c_{2m}u^{m}\), and for **any** \(D\) holomorphic on \(\mathbb D\) (radius \(R\ge1\)) and \(|u|<1\) we have \(\frac{1+|u|}{2}<1\le R\), so \(\sum_n|c_n|2^{-n}(1+|u|)^{n}<\infty\) and the rearrangement
\[
D\Bigl(\frac{1+u}{2}\Bigr)=\sum_{n\ge0}c_n2^{-n}(1+u)^{n}
=\sum_{m\ge0}u^{m}\sum_{n\ge m}\binom{n}{m}2^{-n}c_n
\]
is legitimate. Comparing coefficients gives part 1.

**Step 3 (even/odd splitting).** Write \(x_j=c_{2j}\), \(y_n=c_n\) (\(n\) odd). Separating \(n\) even/odd in \((\star)\):
\[
2x_m-\sum_{j\ge0}K_{m,j}x_j=r_m,\qquad
K_{m,j}=\binom{2j}{m}4^{-j},\qquad
r_m=\sum_{\substack{n\ \mathrm{odd},\ n\ge m}}\binom{n}{m}2^{-n}y_n .
\]

**Step 4 (norm of \(K\)).** From \(\sum_{n\ge m}\binom{n}{m}x^{n}=\frac{x^{m}}{(1-x)^{m+1}}\) at \(x=\pm\frac12\), taking even and odd parts,
\[
\sum_{j\ge0}K_{m,j}=1+\frac{(-1)^{m}}{3^{\,m+1}},
\qquad
\sum_{\substack{n\ \mathrm{odd},\ n\ge m}}\binom{n}{m}2^{-n}=1-\frac{(-1)^{m}}{3^{\,m+1}} .
\]
All \(K_{m,j}\ge0\), so \(\|K\|_{\ell^{\infty}\to\ell^{\infty}}=\sup_m\bigl(1+(-1)^m3^{-m-1}\bigr)=\frac43<2\) and \(|r_m|\le\frac43\|y\|_{\infty}\). Therefore \(S=2I-K\) is invertible on \(\ell^{\infty}\) with \(\|S^{-1}\|\le\frac{1}{2-4/3}=\frac32\) (Neumann series), and

> for **every** bounded real odd sequence \(y\) there is a **unique** bounded even sequence \(x=S^{-1}r\).

The map \(y\mapsto(x,y)\mapsto D\mapsto\Phi\) is linear and injective (\(y\) is part of the data) and surjective onto \(\mathcal A_b\) by construction. \(\square\)

**Remark 2.1 (why this does not contradict Theorem 1).** Theorem 1 says the free data is a function on \((0,4)\); analyticity ties the values on \((0,4)\) to those on \([4,\infty)\), so the constraint is genuine and infinitely many conditions must hold. Theorem 2 says those conditions are nevertheless solvable — with "half" of a function's worth of freedom left (the odd Taylor coefficients at \(x=2\)).

**Corollary 2.2 (regularity of the new solutions).** Let \(y\) have finite support. Then \(\sum_n|c_n|\,n^{p}<\infty\) for **every** \(p\ge0\); consequently \(D\in C^{\infty}(\overline{\mathbb D})\), and \(\Phi\) extends to a \(C^{\infty}\) function on \([1,\infty)\) with all derivatives bounded.

*Proof.* Fix \(p\) and use the weighted norm \(\|x\|=\sum_m|x_m|w_m\) on \(\ell^{1}(w)\), \(w_m=(2m+1+A)^{p}\), \(A=p^{2}\). The relevant operator norm is the weighted column sum
\[
R_p(j)=\frac{1}{w_j}\sum_{m}K_{m,j}w_m=\frac{\mathbb E\bigl[(2M+1+A)^{p}\bigr]}{(2j+1+A)^{p}},\qquad M\sim\mathrm{Bin}(2j,\tfrac12),
\]
since \(4^{-j}\binom{2j}{m}\) is the \(\mathrm{Bin}(2j,\frac12)\) mass. Put \(c=2j+1+A\), \(X=2M-2j\); then \(1+X/c>0\), \(\mathbb E X=0\), and using \((1+u)^{p}\le e^{pu}\) and \(\mathbb E e^{\lambda(M-j)}=\cosh(\lambda/2)^{2j}\), \(\cosh v\le e^{v^{2}/2}\), \(j\le c/2\), \(A=p^{2}\):
\[
R_p(j)\le\mathbb E\,e^{pX/c}=\cosh(p/c)^{2j}\le e^{\,jp^{2}/c^{2}}\le e^{\,p^{2}/(2c)}\le e^{\,p^{2}/(2(1+p^{2}))}\le e^{1/2}<2 .
\]
Hence \(2I-K\) is invertible on \(\ell^{1}(w)\). For finitely supported \(y\), \(r\) is finitely supported, so the \(\ell^{1}(w)\) solution exists; since \(w_m\ge1\), \(\ell^{1}(w)\subset\ell^{\infty}\), and by the \(\ell^{\infty}\)-uniqueness of Theorem 2 the \(\ell^{1}(w)\) solution **is** the \(\ell^\infty\) solution. Thus \(\sum_m|c_{2m}|(2m+1)^{p}<\infty\) (the odd part is finite). Absolute convergence of \(\sum n^{p}|c_n|\) for all \(p\) gives \(D\in C^{\infty}(\overline{\mathbb D})\), and \(\Phi(x)=D(1-2/x)\) inherits it on \([1,\infty)\), with \(|\Phi'(x)|=|D'(z)|\cdot2/x^{2}\le2\sum_n n|c_n|\). \(\square\)

*(The cases \(p=1,2,3\) are exact and elementary with \(A=0\): \(R_1\equiv1\), \(R_2=1+\frac{2j}{(2j+1)^{2}}\le\frac{11}9\), \(R_3=1+\frac{6j}{(2j+1)^{2}}\le\frac53\); at \(p=4\), \(A=0\) already fails (\(R_4(1)=2.432\)), which is why the shift \(A=p^{2}\) is needed.)*

**A useful identity.** Summing \((\star)\) over \(m\) and using the exact column sums \(\sum_m K_{m,j}=4^{-j}2^{2j}=1\) and \(\sum_{m\le n}\binom nm 2^{-n}=1\) gives, for any \(\ell^{1}\) solution,
\[
\sum_{n\ \mathrm{even}}c_n=\sum_{n\ \mathrm{odd}}c_n,\qquad\text{i.e.}\qquad D(-1)=0,\qquad D(1)=2\!\!\sum_{n\ \mathrm{odd}}\!\!c_n .
\]
Equivalently \(\Phi(1)=0\): this is (F1) in the limit \(a\to1^{+}\) and is forced for every solution continuous on \(\overline{\mathbb D}\).

**Explicit counterexample.** Take \(y=e_1\): \(c_1=1\), \(c_3=c_5=\dots=0\). Then
\[
c_0=0.5892836537,\quad c_2=0.3429835769,\quad c_4=0.0542483836,\quad c_6=0.0085406970,\quad c_8=0.0032694622,\ \dots
\]
all \(c_n\ge0\), \(D(1)=\sum c_n=2\), \(D(-1)=0\). The functional equation holds to \(2\cdot10^{-16}\) at \(z=0.3,-0.45,\pm0.6,0.55,0.81\), and (F1) holds for \(\Phi_\star(x)=D(1-2/x)\) to \(2\cdot10^{-16}\) at \(x=1.6,2,2.5,4,8,20\). It is **not** in \(\operatorname{span}\{x,\ln x\}\): there \(c_n=2A+B/n\) for odd \(n\), and \(c_1=1,\ c_3=0\) force \(A=-\frac14,\ B=\frac32\), whence \(c_5=-\frac15\ne0\). *(Structurally,* the solutions with odd data \(e_1,e_3,e_5,\dots\) are linearly independent because \(y\mapsto\Phi_y\) is a linear injection and the \(e_k\) are independent — no numerical rank computation is needed.)

**Corollary 2.3 (a full counterexample family).** Fix once and for all a \(\Theta_\star\in C^{\infty}\bigl((0,\infty)\bigr)\) with
\[
\Theta_\star|_{[1,\infty)}=\Phi_\star,\qquad \Theta_\star\equiv\text{const on }(0,\tfrac12],\qquad \|\Theta_\star'\|_\infty=:M'<\infty .
\]
*(Construction: by Corollary 2.2, \(\Phi_\star\) is \(C^\infty\) on \([1,\infty)\) with all derivatives bounded, so Whitney–Seeley extends it to \(\Psi\in C^{\infty}(\mathbb R)\) with all derivatives bounded; pick \(\chi\in C^{\infty}\), \(\chi\equiv1\) on \([\frac34,\infty)\), \(\chi\equiv0\) on \((-\infty,\frac12]\), and set \(\Theta_\star=\Psi(\tfrac12)+\chi\cdot(\Psi-\Psi(\tfrac12))\). No positivity of the extension is needed — only a bounded derivative.)*
Let \(0<\varepsilon<1/M'\) and \(\lambda(t)=\varepsilon\,t(1-t)^{2}\), and put
\[
\Phi_t(x)=(1-t)x+t\ln x+\lambda(t)\,\Theta_\star(x),\qquad x\in(0,\infty).
\]
Then each \(\Phi_t\) is a strictly increasing \(C^{\infty}\) generator on \((0,\infty)\), **real-analytic on \((1,\infty)\)** (indeed holomorphic on \(\{\operatorname{Re}x>1\}\)); \(\Phi_0=\mathrm{id}\) and \(\Phi_1=\ln\) hold on **all** of \((0,\infty)\) because \(\lambda(0)=\lambda(1)=0\); \(A_{\Phi_t}\) preserves \(\mathcal L_1\) for every \(t\); and \(\Phi_t\notin\operatorname{span}\{x,\ln x\}\) for \(t\in(0,1)\).

*Monotonicity.* On \((0,1)\), \((1-t)+t/x>(1-t)+t=1\), so \(\Phi_t'\ge1-\varepsilon M'>0\). On \([1,\infty)\), \(\Phi_t'\ge(1-t)+t/x-\varepsilon t(1-t)^{2}M'\ge(1-t)(1-\varepsilon M')>0\) for \(t<1\); and \(\Phi_1'=1/x>0\).

> **Hence Reading B of the conjecture is false:** locus preservation on the first strip, together with analyticity on the whole region \((1,\infty)\) that the locus and its image occupy (and \(C^{\infty}\) monotonicity on \((0,\infty)\)), does not force \(\Phi_t\in\operatorname{span}\{x,\ln x\}\).

### Proposition 2.5 — the counterexamples are not real-analytic at \(x=1\)

This is what separates Reading B from Reading C.

**Proposition 2.5.** For the \(y=e_1\) solution:

(i) *(proved)* \(c_n\ge0\) for all \(n\). Indeed \(K\ge0\) entrywise and \(r=(\tfrac12,\tfrac12,0,0,\dots)\ge0\), and the Neumann iteration \(x\leftarrow\frac12(Kx+r)\) started at \(0\) preserves non-negativity; its limit is the (unique) solution. In particular the computation of \((c_n)\) is cancellation-free, so a floating-point evaluation has full **relative** accuracy.

(ii) *(numerical input)* The radius of convergence of \(D\) is exactly \(1\): the coefficients decay **subexponentially**, \(\log c_n\approx a-b\sqrt n\), hence radius \(\le1\); and \(\ge1\) by boundedness. The fitted constants drift with the window (there is a slowly varying correction), but \(b\) is stable: a 60-digit fit gives \(-1.08-2.485\sqrt n\) on \(n=200,\dots,418\) (referee), and \(-1.90-2.442\sqrt n\) on \(n=200,\dots,1400\) (this run, rms \(7\cdot10^{-2}\)). This is the **only** non-rigorous input to Proposition 2.5, and it is a well-conditioned one by (i).

(iii) *(proved from (i)+(ii))* \(z=+1\) is a singular point of \(D\), by **Pringsheim–Vivanti** (a power series with non-negative coefficients is singular at the positive real point of its circle of convergence).

(iv) *(proved)* \(D(z)-z\) is **even**, because the odd part of \(D\) is the single term \(c_1z=z\). Since \(z\) is entire, \(D\) is analytic at \(z_0\) iff \(D-z\) is, iff \(D-z\) is analytic at \(-z_0\). With (iii): \(z=-1\) is also a singular point of \(D\).

(v) Therefore \(\Phi_\star=D(1-2/x)\) is **not** real-analytic at \(x=1\), and neither is \(\Phi_t\) for \(t\in(0,1)\).

The same argument applies to the whole class of Corollary 2.2 with \(y\ge0\) finitely supported: then \(D_{\mathrm{odd}}\) is a polynomial, hence entire, so \(D-D_{\mathrm{odd}}=D_{\mathrm{even}}\) is even and \(D\) is analytic at \(+1\) iff analytic at \(-1\).

> **Retraction.** In revision 1 this was argued from a Taylor-coefficient ratio test at \(z_0=-\frac12\) versus \(z_0=+\frac12\). That diagnostic is **vacuous** here: since \(D-z\) is even, \(|d_k(-\tfrac12)|=|d_k(+\tfrac12)|\) exactly for all \(k\ge2\) (verified to 60 digits: \(k=2\): \(0.433987069016\) both; \(k=40\): \(244.696163025\) both). The ratio test measures nothing. It has been replaced by the argument above.

---

## 5. Theorem 3 — the second strip, solved completely

**Theorem 3.** Let \(\Phi:(0,\infty)\to\mathbb R\) be any function. Then **(F2) holds** if and only if there is a function \(h:[e,\infty)\to\mathbb R\) with
\[
\boxed{\ \Phi(x)=\ln x\cdot h\!\Bigl(\frac{x}{\ln x}\Bigr)\qquad\text{for all }x>1.\ }
\]
The restriction \(\Phi|_{(0,1]}\) is unconstrained. (For a generator \(\Phi\), (F2) is equivalent to \(M_\Phi\) preserving \(\mathcal L_2\).)

*Proof.* Parametrise \(\mathcal L_2\) by \(b=e^{\mu}\), \(\mu>0\): \(a=b^{1/(b-1)}\), \(c=ab=a^{b}\). Set \(y=\ln a\), \(Y=\ln c\). Then
\[
y=\frac{\mu}{e^{\mu}-1},\qquad Y=y+\mu,\qquad b=e^{\mu}=1+\frac{\mu}{y}=\frac Yy .
\]
(F2) reads \(\Phi(e^{Y})=b\,\Phi(e^{y})=\frac Yy\Phi(e^{y})\), i.e. with \(\chi(y):=\Phi(e^{y})/y\), simply \(\chi(y)=\chi(Y)\). Now put \(v(y)=e^{y}/y\); then
\[
v(Y)=v(y)\iff e^{Y-y}=\frac Yy\iff e^{\mu}=1+\frac\mu y\iff y(e^{\mu}-1)=\mu,
\]
which is precisely the relation linking \(y\) and \(Y\). Since \(v\) strictly decreases on \((0,1)\), strictly increases on \((1,\infty)\), with minimum \(v(1)=e\), each level set \(\{v=w\}\), \(w>e\), is exactly one such pair \(\{y,Y\}\) with \(0<y<1<Y\), and \(w\) runs over \((e,\infty)\) as \(\mu\) runs over \((0,\infty)\). So (F2) says exactly that \(\chi\) is constant on the level sets of \(v\), i.e. \(\chi=h\circ v\) for some \(h\) on \([e,\infty)\) (the level set at \(w=e\) is the singleton \(\{1\}\), so \(h(e)\) is free). Undoing \(y=\ln x\) gives the boxed form. Finally \(a\in(1,e)\) and \(c\in(e,\infty)\) for all \(b>1\), so (F2) never mentions \(x\le1\). \(\square\)

**Corollary 3.1.** The solution space of (F2) is infinite dimensional and contains many real-analytic members: \(h(v)=v^{-k}\) gives \(\Phi(x)=(\ln x)^{k+1}x^{-k}\), and generally
\[
\Phi(x)=\sum_{k\ge-1}h_k\,(\ln x)^{k+1}x^{-k}
=h_{-1}x+h_0\ln x+h_1\frac{(\ln x)^{2}}{x}+h_2\frac{(\ln x)^{3}}{x^{2}}+\cdots
\]
whenever the series converges. \(\operatorname{span}\{x,\ln x\}\) is the two-term truncation \(h(v)=h_{-1}v+h_0\).

**Corollary 3.2 (explicit analytic generator outside the span).**
\[
\Phi(x)=x-\frac{(\ln x)^{2}}{x}
\]
is real-analytic on \((0,\infty)\), satisfies (F2), and is a strictly increasing bijection \((0,\infty)\to\mathbb R\).

*Proof.* (F2) holds by Theorem 3 with \(h(v)=v-1/v\). With \(t=\ln x\),
\(\Phi'(x)=1-\frac{2\ln x-(\ln x)^{2}}{x^{2}}=1-f(t)\), \(f(t)=(2t-t^{2})e^{-2t}\).
\(f'(t)=2e^{-2t}(t^{2}-3t+1)\) vanishes at \(t=\frac{3\pm\sqrt5}{2}\); the global maximum is at \(t_\ast=\frac{3-\sqrt5}{2}=0.381966\), \(f(t_\ast)=0.287899\). Hence \(\Phi'\ge0.712101>0\). \(\Phi\to-\infty\) at \(0^{+}\) and \(+\infty\) at \(\infty\), so \(\Phi\) is an increasing bijection onto \(\mathbb R\). \(\square\)

**Corollary 3.3 (second-strip counterexample family).** For \(t\in[0,1]\),
\[
\Phi_t(x)=(1-t)x+t\ln x-t(1-t)\frac{(\ln x)^{2}}{x}
\]
is real-analytic and strictly increasing on \((0,\infty)\), \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), \(M_{\Phi_t}\) preserves \(\mathcal L_2\) for every \(t\), and \(\Phi_t\notin\operatorname{span}\{x,\ln x\}\) for \(t\in(0,1)\).

*Proof.* \(\Phi_t'(x)=(1-t)+t/x-t(1-t)f(\ln x)\). If \(f(\ln x)\le0\) (i.e. \(x\le1\) or \(x\ge e^{2}\)) then \(\Phi_t'\ge(1-t)+t/x>0\). If \(1<x<e^{2}\) then \(1/x>e^{-2}\) and \(f\le0.2879\), so
\(\Phi_t'\ge1-t+te^{-2}-0.2879\,t(1-t)=1-1.15256\,t+0.2879\,t^{2}\),
a quadratic with vertex at \(t=2.002>1\); its minimum on \([0,1]\) is at \(t=1\), value \(0.1353>0\). \(\square\)

> **The second-strip analogue of the conjecture is therefore false even under Reading C.** The second-strip locus imposes a far weaker constraint than the first: it merely says that \(\Phi(x)/\ln x\) is constant on the level sets of \(x/\ln x\) — a *free function's* worth of analytic solutions, with no propagation structure at all (the pairing \(y\leftrightarrow Y\) is a single bijection \((0,1)\to(1,\infty)\), not a recursion).

---

## 6. Theorem 4 — both strips together **do** characterize Construction A

**Theorem 4.** Let \(\Phi\) be real-analytic on a neighbourhood of \([1,\infty)\) and satisfy **both** (F1) and (F2). Then \(\Phi(x)=Ax+B\ln x\) on \([1,\infty)\) for constants \(A,B\). If moreover \(\Phi\) is real-analytic on all of \((0,\infty)\), the identity holds on \((0,\infty)\).

*(Real-analyticity on a neighbourhood of \([1,\infty)\) is the hypothesis actually consumed: analyticity **at \(x=1\)** produces the Laurent expansion, analyticity on \((1,\infty)\) transports it, and analyticity on \((0,\infty)\) is used only in the final extension step.)*

*Proof.*

**Step 1 (form from the second strip).** By Theorem 3, \(\Phi(x)=\ln x\cdot h(x/\ln x)\) on \((1,\infty)\). Since \(x\mapsto v=x/\ln x\) is a real-analytic diffeomorphism of \((e,\infty)\) onto \((e,\infty)\) (derivative \((\ln x-1)/(\ln x)^{2}>0\)) and \(\ln x\ne0\) there, \(h\) is real-analytic on \((e,\infty)\).

**Step 2 (Laurent expansion at \(v=\infty\), from analyticity at \(x=1\)).** Let \(F(t)=\Phi(e^{t})\), holomorphic on \(|t|<\tau\) because \(\Phi\) is real-analytic **at \(x=1\)**. Put \(w(t)=te^{-t}\); \(w(0)=0\), \(w'(0)=1\), so \(w\) is a biholomorphism of a neighbourhood of \(0\) with inverse \(t(w)=-W(-w)=w+w^{2}+\frac32w^{3}+\cdots\) (principal Lambert \(W\)). Since \(x/\ln x=e^{t}/t=1/w(t)\), Step 1 says \(F(t)=t\,h(1/w(t))\), so
\[
G(w):=\frac{F(t(w))}{t(w)}
\]
is holomorphic on a punctured disc \(0<|w|<r\) with at most a simple pole at \(0\); as \(t(w)=w+O(w^{2})\) and \(F(t(w))=F(0)+O(w)\), the pole is simple with residue \(F(0)=\Phi(1)\), i.e. \(h_{-1}=\Phi(1)\). By construction \(G(1/v)=h(v)\) for \(v\) in some interval; both sides are real-analytic on the connected set \(\{v>\max(e,1/r)\}\), so by the identity theorem \(h(v)=G(1/v)=\sum_{k\ge-1}h_kv^{-k}\) there. Substituting \(w=(\ln x)/x\), \(t=\ln x\),
\[
\Phi(x)=t\,G(w)=\sum_{k\ge-1}h_k\,(\ln x)^{k+1}x^{-k},
\tag{6.1}
\]
valid whenever \((\ln x)/x<r\) — in particular for all \(x\ge X_0\) (since \((\ln x)/x\to0\)) and for \(x\) near \(1\). *This is how analyticity at the single point \(x=1\) is transported to \(x\to\infty\): through the level sets of \(x/\ln x\), which pair a neighbourhood of \(1\) with a neighbourhood of \(\infty\).*

**Step 3 (normalise).** Put \(\widetilde\Phi=\Phi-h_{-1}x-h_0\ln x\). Since \(x\) and \(\ln x\) satisfy (F1) and (F2), \(\widetilde\Phi\) does too, and by (6.1)
\[
\widetilde\Phi(x)=\sum_{k\ge1}h_k(\ln x)^{k+1}x^{-k}\quad\text{for }x\ge X_0\text{ and for }x\text{ near }1 .
\tag{6.2}
\]
Each term vanishes to order \(k+1\ge2\) at \(x=1\).

**Step 4 (induction on \(k\)).** Suppose \(h_1=\dots=h_{K-1}=0\) for some \(K\ge1\) (vacuous when \(K=1\)); we show \(h_K=0\). Fix \(\rho<r\); then \(|h_k|\le C\rho^{-k}\). Write \(t=\ln x\), \(a=x\), \(b=\frac{x}{x-1}=1+\frac1{x-1}\), \(c=a+b\); (F1) reads \(\widetilde\Phi(a)+\widetilde\Phi(b)-\widetilde\Phi(c)=0\).

*(a)* Near \(x=1\), (6.2) gives \(\widetilde\Phi(x)=O\bigl((x-1)^{K+1}\bigr)\); since \(b-1=\frac1{x-1}\), \(\widetilde\Phi(b)=O\bigl(x^{-(K+1)}\bigr)\).

*(b)* For \(u\ge X_1\), \(s=\ln u\), termwise differentiation of (6.2) gives
\[
\widetilde\Phi'(u)=\frac1u\sum_{k\ge K}h_k\,s^{k}\bigl[(k+1)-ks\bigr]e^{-ks}
=h_K\,s^{K}\bigl[(K+1)-Ks\bigr]u^{-(K+1)}+O\!\bigl(s^{K+2}u^{-(K+2)}\bigr),
\]
the \(k\)-th term being \(O(s^{k+1}u^{-(k+1)})\) uniformly.

*(c)* \(c-a=b\in(1,2]\) and \([a,c]\subset[x,x+2]\), on which \(s=t+O(1/x)\) and \(u^{-(K+1)}=x^{-(K+1)}\bigl(1+O(1/x)\bigr)\). Hence
\[
\widetilde\Phi(c)-\widetilde\Phi(a)=\int_a^c\widetilde\Phi'(u)\,du
= h_K\,t^{K}\bigl[(K+1)-Kt\bigr]x^{-(K+1)}+O\!\bigl(t^{K+2}x^{-(K+2)}\bigr).
\]
Substituting into (F1) and multiplying by \(x^{K+1}/t^{K+1}\):
\[
0=\underbrace{O\bigl(t^{-(K+1)}\bigr)}_{\text{from }\widetilde\Phi(b)}\;-\;h_K\Bigl(\frac{K+1}{t}-K\Bigr)\;+\;O\Bigl(\frac tx\Bigr)\ \xrightarrow[x\to\infty]{}\ K\,h_K .
\]
Hence \(h_K=0\); by induction \(h_k=0\) for all \(k\ge1\).

**Step 5.** Then \(\widetilde\Phi\equiv0\) on \([X_0,\infty)\) by (6.2); \(\widetilde\Phi\) is real-analytic on the connected set \((1,\infty)\) and vanishes on a subinterval, so \(\widetilde\Phi\equiv0\) there, and by continuity on \([1,\infty)\). If \(\Phi\) is real-analytic on \((0,\infty)\), the identity theorem extends this to \((0,\infty)\). \(\square\)

The asymptotic engine of Step 4 is the exact statement, for \(\Phi_k(x)=(\ln x)^{k+1}x^{-k}\), \(t=\ln x\):
\[
\boxed{\ R_1[\Phi_k](x)=x^{-(k+1)}\bigl[k\,t^{k+1}-(k+1)t^{k}+1\bigr]+O\!\bigl(t^{k+2}x^{-(k+2)}\bigr),
\qquad\text{hence}\qquad R_1[\Phi_k](x)\sim k\,\frac{(\ln x)^{k+1}}{x^{k+1}}\ \ (k\ge1).\ }
\]
The leading coefficient is \(k\) — zero exactly for \(k=0\) (\(\ln x\)) and, with \(\Phi_{-1}=x\), for \(k=-1\). Verified numerically to relative error \(<1.4\cdot10^{-10}\) at \(x=10^{10}\) for \(k=1,2,3,4\).

**Corollary 4.1.** If in addition \(\Phi\) is strictly monotone then \(A+B=\Phi'(1)\ne0\) (else \(\Phi=A(x-\ln x)\), whose derivative \(A(1-1/x)\) changes sign at \(x=1\)).

**Corollary 4.2 (Construction A is selected).** Let \(\Phi_t\), \(t\in[0,1]\), be generators on \((0,\infty)\), each real-analytic, with \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), such that \(A_{\Phi_t}\) preserves \(\mathcal L_1\) and \(M_{\Phi_t}\) preserves \(\mathcal L_2\) for every \(t\). Then, after the gauge normalisation \(\Phi_t'(1)=1\) (permissible by Cor. 4.1; \(\Phi\mapsto c\Phi\) changes neither \(A_\Phi\) nor \(M_\Phi\)),
\[
\boxed{\ \Phi_t(x)=(1-q(t))\,x+q(t)\ln x\ \text{ for some }q(t)\in[0,1],\qquad q(0)=0,\ q(1)=1 .\ }
\]
That is, **every member of the family lies in the Construction-A pencil**, with the correct endpoints.

*Proof.* Theorem 4 gives \(\Phi_t=A(t)x+B(t)\ln x\), \(A+B\ne0\); the gauge sets \(A+B=1\), i.e. \(A=1-q\), \(B=q\). Monotonicity: \(\Phi_t'(x)=(1-q)+q/x>0\) on \((0,\infty)\) iff \(q\in[0,1]\) (for \(q>1\) it vanishes at \(x=q/(q-1)\); for \(q<0\) it is negative near \(0\)). The endpoints give \(q(0)=0\), \(q(1)=1\). \(\square\)

**Remark 4.3 (what is *not* claimed).** No regularity in \(t\) is assumed anywhere, so \(q\) need not be monotone or even measurable, and the family need not be a *reparametrisation* of Construction A in the strict sense. However:

> If \(t\mapsto\Phi_t(x)\) is continuous for each \(x\) — in fact for the two values \(x=e\) and \(x=e^{2}\) alone — then \(q\) is continuous. Indeed \(\Phi_t(e)=A e+B\) and \(\Phi_t(e^{2})=A e^{2}+2B\), and \(\det\begin{psmallmatrix}e&1\\ e^{2}&2\end{psmallmatrix}=e(2-e)\ne0\), so \(A(t),B(t)\) are continuous linear functionals of \(\bigl(\Phi_t(e),\Phi_t(e^{2})\bigr)\), and \(q=B/(A+B)\) is continuous since \(A+B\ne0\).

In that case \(t\mapsto\Phi_t\) is a continuous path from \(\mathrm{id}\) to \(\ln\) inside the Construction-A pencil, surjective onto \(\{q\in[0,1]\}\) by the intermediate value theorem; it is a reparametrisation of Construction A in the strict sense precisely when \(q\) is in addition injective.

---

> *Scope note on $\mathcal L_2$ (2026-08-26, card c749c6f2):* this file's definition of the
> second-strip locus builds in $b>1$. The full zero set of $a^b-ab$ in the positive quadrant has a
> second branch with $b\in(0,1)$, $a\in(e,\infty)$ (e.g. $(4,\tfrac12)$: $4^{1/2}=2=4\cdot\tfrac12$), on
> which $M_q(a,b)\equiv ab$ and the rank velocity vanishes for every $q$ just as on the $b>1$ branch.
> `theorems/rank_velocity.md` (Theorem 2.1, "stationary set $=$ locus") is stated for the **full**
> curve $\mathcal L_2^{\rm full}$ and is false for the $b>1$ half alone. Everything in this file that
> uses $\mathcal L_2$ with $b>1$ is unaffected; the two definitions should be reconciled before the
> loci are cited together in a paper.

## 7. What remains open

> *Update 2026-08-26 (card 1994e191):* items 4 and 5 below are addressed in
> `theorems/characterization_entire.md` (refereed). **Theorem C** there: every entire solution of
> (F1) of exponential type $<\tau^*=1.2564\ldots$ (root of $e^\tau=1+2\tau$) is $\Phi=Ax$.
> **Theorem E**: on $H^\infty(D(0,R))$, $R>(1+\sqrt2)/2$, the transfer operator has spectrum
> $\{0,2\}$ and eigenvalue-$1$ eigenspace $\{0\}$ — so the compact-operator route of item 5
> cannot decide the entire question (it is settled negatively as a route, not as a counterexample).
> Numerically, generic formal solutions are Gevrey-1 with $|c_n|\asymp n!\,\pi^{-n}/n$, and no
> entire solution of type $<2\pi$ is expected. Order $1$ with type $\ge\tau^*$ and order $>1$ remain open.
> *Round 2 (2026-08-27, card 74dd10b4, `theorems/characterization_entire_round2.md`, refereed):*
> the threshold $\tau^*$ is sharp for every majorant-type argument (Theorem J there), so
> route (R1) is closed; the empirical $2\pi$ is the first fixed mode of the descent symbol
> $\lambda(s)=(e^{-s}-1+s)/s$ (Prop. 1.1), and "type $<2\pi\Rightarrow\Phi=Ax$" is reduced to one
> uniform kernel bound (Theorem K, conditional; the certified profile grows slowly with $M$,
> sup $\approx1098$ over $M\le599$). The imaginary-axis estimate of (R2) is obstructed by a
> translation-cocycle witness (Prop. 2.2). Resurgent form: $\Phi=Ax\Rightarrow$ all Stokes data
> of the parabolic cocycle at $x=\infty$ vanish (Theorem 3.1, forward direction only); the converse
> is exactly (C1b) plus an Écalle–Voronin gluing across the repelling petal — **open**.

1. **Reading C — the sharp version of the original conjecture.** *Is the solution space of (F1) among functions real-analytic on all of \((0,\infty)\) exactly \(\operatorname{span}\{x,\ln x\}\)?* Theorem 2 refutes Reading B; Proposition 2.5 shows the counterexamples it produces are singular precisely at \(x=1\) (\(z=-1\)), which is exactly what Reading C adds. In disc coordinates:

   > Let \(D\) be holomorphic on \(\mathbb D\) with \(D(z)+D(-z)=D\bigl(\frac{1+z^{2}}{2}\bigr)\), and suppose in addition \(D\) extends holomorphically to a neighbourhood of \(z=-1\) and along \((-\infty,-1)\). Must \(D\in\operatorname{span}\bigl\{\frac{2}{1-z},\ \ln\frac{2}{1-z}\bigr\}\)?

   Note that Reading C is *strictly* stronger than analyticity at \(x=1\): it also requires continuation of \(D\) along the whole ray \((-\infty,-1)\), which the equation never touches.

2. **The even/odd obstruction — a concrete line of attack.** Proposition 2.5(iv) generalises to a **dichotomy**:

   > If a solution's odd part \(D_{\mathrm{odd}}\) is entire, then \(D\) is analytic at \(-1\) **iff** it is analytic at \(+1\).

   Since every non-zero element of \(\operatorname{span}\{x,\ln x\}\) is singular at \(z=+1\) (the parabolic point) yet analytic at \(z=-1\), the span escapes the dichotomy only because its even and odd parts have *cancelling* singularities at \(-1\):
   \[
   \frac{2}{1-z}=\underbrace{\frac{2}{1-z^{2}}}_{\text{even}}+\underbrace{\frac{2z}{1-z^{2}}}_{\text{odd}},\qquad
   \ln\frac{2}{1-z}=\underbrace{\ln 2-\tfrac12\ln(1-z^{2})}_{\text{even}}+\underbrace{\tfrac12\ln\tfrac{1+z}{1-z}}_{\text{odd}} .
   \]
   A proof of Reading C would presumably show that this cancellation forces the pole/log structure, i.e. that the odd data must itself be singular at \(z=\pm1\) in exactly the two-parameter way exhibited above.

3. **A cleaner obstruction at \(x=1\).** The two facts \(D(-1)=0\) and (for \(D\in C^{1}(\overline{\mathbb D})\)) \(D'(-1)=0\) follow from
   \(D(\zeta^{n}(z))=D(z)+D(-z)+\sum_{k=1}^{n-1}D(-\zeta^{k}(z))\) with \(1-\zeta^{n}(z)\sim2/n\). A normal-form analysis of the parabolic cocycle
   \[
   \delta(\eta-\tfrac{\eta^{2}}{2})-\delta(\eta)=N(\eta),\qquad \delta(\eta)=D(1-\eta)=\Phi(2/\eta),\quad N(\eta)=D(-1+\eta)=\Phi\bigl(\tfrac{2}{2-\eta}\bigr),
   \]
   (which is (F1) written near \(z=\pm1\) simultaneously) via Fatou coordinates \(u(\eta)=\frac2\eta+\ln\eta+c+O(\eta)\) is the natural route. Note \(u=\Phi_{x}-\Phi_{\ln}+\text{const}\): the Fatou coordinate of the propagation map is the difference of the two known solutions — probably not an accident.

4. **Entire solutions.** For \(\Phi\) entire, (F1) reduces to a triangular system. With \(p_n\) the power sums of the roots of \(z^{2}-xz+x\) (\(p_0=2\), \(p_1=x\), \(p_n=x(p_{n-1}-p_{n-2})\)) and \(q_n=p_n-x^{n}\), one has \(\deg q_n=n-1\) with leading coefficient \(-n\), and \(\operatorname{ord}q_n=\lceil n/2\rceil\); so (F1) for \(\Phi=\sum c_nx^{n}\) is:
   * \(k=0\): \(c_0=0\) (from \(q_0=p_0-1=1\));
   * for each \(k\ge1\): **one** equation \(\sum_{n=k+1}^{2k}P_{n,k}c_n=0\) in the \(k\) unknowns \(c_{k+1},\dots,c_{2k}\), where \(P_{n,k}=[x^{k}]p_n\).
   
   The first few read \(-2c_2=0\); \(-3c_3+2c_4=0\); \(-4c_4+5c_5-2c_6=0\). The system is formally underdetermined, so the question is whether any non-trivial formal solution has \(|c_n|^{1/n}\to0\). Is \(\Phi=Ax\) the only entire solution?

5. **Transfer-operator viewpoint.** Proposition 1(4) identifies the problem with the fixed points of the unweighted transfer operator of the parabolic quadratic \(w\mapsto w^{2}+\frac14\). On a disc \(D(0,R)\) with \(R>\frac{1+\sqrt2}{2}\) the operator is compact, so eigenvalue \(1\) has finite multiplicity — but both known solutions are singular at the parabolic point \(w=\frac12\) and so lie outside every such space. A petal-adapted (Écalle–Voronin) setting would be the right home for a clean multiplicity-\(2\) statement.

6. **Third strip and higher.** Theorem 3's method should apply verbatim to \(T_\Phi\); the third-strip degeneracy \(2[4]2=4\) holds for a trivial reason (integer height), so a genuinely new locus would have to be identified first.

7. **Is there \(\Phi\in\mathcal A_b\setminus\operatorname{span}\{x,\ln x\}\) whose \(D\) is analytic at \(z=-1\)?** By item 2 this cannot happen with entire odd data. A positive answer for general odd data would settle item 1 negatively.

---

## 8. Honest scorecard

* **Refuted (complete proofs):** the conjecture under Reading A (\(C^\infty\) on \((0,\infty)\)) — Cor. 1.2; under Reading B (real-analytic on \((1,\infty)\), i.e. on the whole region the locus occupies, plus \(C^\infty\) monotone on \((0,\infty)\)) — Thm. 2 + Cor. 2.3; and the **second-strip analogue** even under Reading C — Cor. 3.2/3.3.
* **Proved:** the exact unregularised solution space (Thm. 1); the complete solution of the second-strip equation (Thm. 3); and — the result that rescues the programme — that preserving the degeneracy locus on **both** strips, with real-analyticity on a neighbourhood of \([1,\infty)\), forces \(\Phi\in\operatorname{span}\{x,\ln x\}\), so that a real-analytic family from \(\mathrm{id}\) to \(\ln\) lies in the Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\), \(q(0)=0\), \(q(1)=1\) (Thm. 4, Cor. 4.2), with \(q\) continuous under pointwise continuity in \(t\) (Rem. 4.3).
* **Proved modulo one well-conditioned numerical input:** the Reading-B counterexamples are not real-analytic at \(x=1\) (Prop. 2.5) — so they do not refute Reading C.
* **Open:** Reading C, i.e. one strip alone with real-analyticity on all of \((0,\infty)\) (§7.1), together with the sharper questions §7.2–§7.7.

**Recommended statement for the paper.** Use Theorem 4 / Corollary 4.2 as the characterization theorem. It is true, it is proved, its hypotheses are natural (Construction A really does preserve degeneracy on both strips), and it makes the point the conjecture was aiming at: the observation \(2[r]2=4\), imposed across the hyperoperation hierarchy rather than on a single strip, is an axiom that *selects* Construction A. Theorems 1–3 are the sharpness statements: smoothness alone is not enough, one strip with half-plane analyticity is not enough, and the second strip alone is very far from enough. The status of one strip under full \((0,\infty)\)-analyticity should be stated as an open problem, not as a refuted claim.
