# Reading C, part 1: the difference cocycle and what the hypothesis actually buys

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** 035e899b · sub-task T1 (theory) · **Date:** 2026-08-25
**Reads:** `theorems/characterization.md` §2 (Prop. 1), §4 (Thm. 2), §7.1 (open problem 1)

---

## 0. Setting and standing hypotheses

Throughout, \(\mathbb D=\{|z|<1\}\), and

\[
\zeta(z)=\frac{1+z^{2}}{2},\qquad
D:\mathbb D\to\mathbb C\ \text{holomorphic, real on }(-1,1),
\]
\[
\textbf{(E)}\qquad D(z)+D(-z)=D\bigl(\zeta(z)\bigr)\qquad (z\in\mathbb D).
\]

By Prop. 1 of `characterization.md`, (E) is the disc form of (F1) under \(z=1-\frac2a\), \(a=\frac2{1-z}\); this Möbius map carries \(\mathbb D\) onto \(H=\{\operatorname{Re}a>1\}\), \((-1,1)\) onto \((1,\infty)\), \(-1\mapsto1\), \(1\mapsto\infty\), and conjugates \(z\mapsto-z\) to \(a\mapsto\frac a{a-1}\) and \(\zeta\) to \(a\mapsto\frac{a^{2}}{a-1}\). Two dictionary entries used below:

\[
z\in(-\infty,-1)\ \Longleftrightarrow\ a\in(0,1),
\qquad
z\in(1,\infty)\ \Longleftrightarrow\ a\in(-\infty,0).
\]

> **Notation note (cross-file).** In `theorems/reading_c.md` and `theorems/reading_c_numerics.md` the letter \(\alpha\) denotes the **Fatou coordinate** of the parabolic map and \(u=1-z\) the parabolic coordinate. In this file \(\alpha,\beta\) are **endpoints of a real interval** in \((1,\infty)\) (Lemma 2 only) and the parabolic coordinate is written \(\eta=1-z\) (Remark 2.2); no Fatou coordinate is used here. The symbols \(D\), \(G=D\circ\zeta-D\), \(H=\widehat D(-\,\cdot\,)\), \(\zeta\), \(D_{1}=\frac2{1-z}\), \(D_{2}=\ln\frac2{1-z}\), \((E)\) and (RC) agree across all three files.

Standing facts (all elementary): \(\zeta(\mathbb D)=D(\tfrac12,\tfrac12)\subset\mathbb D\) (it is \(w\mapsto\frac{1+w}2\) after \(w=z^{2}\)), internally tangent to \(\partial\mathbb D\) at \(1\); \(\zeta(e^{i\theta})=e^{i\theta}\cos\theta\), so \(\zeta\) pushes \(\partial\mathbb D\) strictly inside except at \(\pm1\), where \(\zeta(\pm1)=1\); \(\zeta(z)-z=\frac{(1-z)^{2}}2\), so \(z=1\) is a **parabolic** fixed point with multiplier \(\zeta'(1)=1\); \(\zeta\) is even, and injective on \(\{\operatorname{Re}z>0\}\).

> **(RC) Reading C hypothesis.** There is a domain \(\Omega\subseteq\mathbb C\) with \(\mathbb D\cup(-\infty,-1]\subset\Omega\) and a holomorphic \(\widehat D:\Omega\to\mathbb C\) with \(\widehat D|_{\mathbb D}=D\).
> Equivalently (Prop. 1 dictionary): \(\Phi(a)=D(1-\tfrac2a)\) is real-analytic on all of \((0,\infty)\), not merely on \((1,\infty)\).

*Normalisation.* We may and do take \(\Omega=\overline\Omega{}^{\,*}:=\{\bar z:z\in\Omega\}\) and \(\widehat D\) real on \(\Omega\cap\mathbb R\). Indeed \(D(\bar z)=\overline{D(z)}\) on \(\mathbb D\) (Schwarz, \(D\) real on \((-1,1)\)); replace \(\Omega\) by the component of \(\Omega\cap\Omega^{*}\) containing \(\mathbb D\) (it contains \((-\infty,-1]\), which is real) and note \(z\mapsto\overline{\widehat D(\bar z)}\) is holomorphic there and equals \(D\) on \(\mathbb D\), hence equals \(\widehat D\) by the identity theorem; so \(\widehat D\) is real on \(\Omega\cap\mathbb R\supseteq(-\infty,1)\).

---

## 1. Lemma 1 — the difference is the reflected function

**Lemma 1.** Define
\[
G(z):=D\bigl(\zeta(z)\bigr)-D(z),\qquad z\in\mathbb D .
\]

1. \(G\) is well defined and holomorphic on \(\mathbb D\), and \(G(z)=D(-z)\) there.
2. \(D\) extends holomorphically to a neighbourhood of \(-1\) **iff** \(G\) extends holomorphically to a neighbourhood of \(+1\); the extensions correspond under \(z\mapsto-z\).
3. \(G\) restricted to \(\mathbb D\cap B(1,r)\) depends only on \(D|_{\mathbb D\cap B(1,r)}\), for every \(r>0\): \(\zeta\bigl(\mathbb D\cap B(1,r)\bigr)\subseteq D(\tfrac12,\tfrac12)\cap B(1,r)\subset\mathbb D\cap B(1,r)\). Thus "\(G\) is holomorphic at \(+1\)" is a statement about \(D\) on the one-sided region \(\mathbb D\cap B(1,r)\) — a region whose \(\zeta\)-image is squeezed into the horodisc \(D(\frac12,\frac12)\), internally tangent to \(\partial\mathbb D\) at the parabolic point.
4. Consequently \(G\) can extend holomorphically across \(\partial\mathbb D\) at \(z=1\) although \(D\) does not: the two singular contributions cancel in the difference.

*Proof.* (1) \(\zeta(\mathbb D)\subset\mathbb D\), so \(D\circ\zeta\) is holomorphic on \(\mathbb D\); \(z\mapsto-z\) preserves \(\mathbb D\), so \(D(-\,\cdot\,)\) is holomorphic on \(\mathbb D\). The identity \(G(z)=D(-z)\) is (E) rearranged, valid on \((-1,1)\) by hypothesis and hence on \(\mathbb D\) by the identity theorem.

(2) Let \(\rho(z)=-z\), a biholomorphism of \(\mathbb C\) with \(\rho(\mathbb D)=\mathbb D\), \(\rho(1)=-1\). By (1), \(G=D\circ\rho\) on \(\mathbb D\). If \(\widetilde D\) is holomorphic on an open \(U\ni-1\) with \(\widetilde D=D\) on \(U\cap\mathbb D\), then \(\widetilde G:=\widetilde D\circ\rho\) is holomorphic on \(-U\ni1\) and \(\widetilde G=D\circ\rho=G\) on \((-U)\cap\mathbb D\). The converse is the same computation with \(\rho^{-1}=\rho\). \(\square\)

(3) For \(z\in\mathbb D\cap B(1,r)\): \(|\zeta(z)-1|=\tfrac12|1-z|\,|1+z|<\tfrac12\cdot r\cdot2=r\), and \(\zeta(z)\in\zeta(\mathbb D)=D(\tfrac12,\tfrac12)\). \(\square\)

(4) The two spanning solutions illustrate it exactly. With \(1-\zeta(z)=\frac{(1-z)(1+z)}2\):

\[
D_{1}(z)=\frac2{1-z}:\qquad
D_{1}(\zeta(z))-D_{1}(z)=\frac4{1-z^{2}}-\frac2{1-z}=\frac{2}{1+z},
\]
\[
D_{2}(z)=\ln\frac2{1-z}:\qquad
D_{2}(\zeta(z))-D_{2}(z)=\ln\frac4{1-z^{2}}-\ln\frac2{1-z}=\ln\frac2{1+z}.
\]

In both cases the left-hand side is built from a function with a **pole** (resp. a **logarithmic branch point**) at \(z=1\), yet the difference is holomorphic on \(\mathbb C\setminus\{-1\}\) (resp. on \(\mathbb C\setminus(-\infty,-1]\)), in particular on a neighbourhood of \([1,\infty)\), with value \(1\) (resp. \(0\)) at \(z=1\). The singular part at \(+1\) cancels because \(\zeta\) is tangent to the identity there. Consistently with (2), \(D_{1},D_{2}\) are holomorphic near \(-1\) and along \((-\infty,-1)\): both satisfy (RC). \(\blacksquare\)

**Remark 1.1.** (4) is the whole difficulty of Reading C in one line: the hypothesis controls \(D\circ\zeta-D\) at the parabolic point, never \(D\) itself. Any proof must extract information about \(D\) from a *coboundary-type* difference across a parabolic fixed point.

---

## 2. Lemma 2 — the cocycle \(H\), and propagation along \((1,\infty)\)

Assume (E) and (RC), with \(\Omega,\widehat D\) normalised as in §0. Put
\[
N:=-\Omega=\{-z:z\in\Omega\},\qquad
H(z):=\widehat D(-z)\quad(z\in N).
\]
Then \(N\) is a domain containing \(\mathbb D\cup[1,\infty)\), \(H\) is holomorphic on \(N\), real on \(N\cap\mathbb R\supseteq(-1,\infty)\), and by Lemma 1(1)

\[
\textbf{(C)}\qquad D\bigl(\zeta(z)\bigr)-D(z)=H(z)\qquad(z\in\mathbb D).
\]

So **(RC) says exactly: the difference \(D\circ\zeta-D\), a priori defined only on \(\mathbb D\), has a holomorphic extension \(H\) to a neighbourhood of the closed parabolic ray \([1,\infty)\), real there.** Nothing is claimed about \(D\) on \((1,\infty)\).

**Lemma 2.** Under (E) and (RC):

1. **(Real dynamics.)** \(\zeta\) maps \((1,\infty)\) strictly increasingly onto \((1,\infty)\), with \(\zeta(x)-x=\frac{(x-1)^{2}}2>0\) and \(\zeta'(x)=x>1\). Its inverse branch there is
 \[
 \zeta^{-1}(y)=\sqrt{2y-1},
 \]
 the principal square root, holomorphic on \(\mathbb C\setminus(-\infty,\tfrac12]\) and mapping a neighbourhood of \([1,\infty)\) into one. For every \(x>1\), \(\zeta^{n}(x)\uparrow\infty\) and \(\zeta^{-n}(x)\downarrow1\).
 *(Correction to the task statement: \(1+\sqrt{2(y-1)}\) is **not** the inverse — e.g. \(\zeta(3)=5\) but \(1+\sqrt{8}=3.828\ne3\), while \(\sqrt{2\cdot5-1}=3\).)*
2. **(One-step transport.)** Let \(V\subseteq N\cap\{\operatorname{Re}z>0\}\) be open (the inclusion \(V\subseteq N\) is what makes \(H\) available on \(V\)) and let \(F\) be holomorphic on \(V\). Then \(\zeta|_{V}\) is injective, \(\zeta(V)\) is open, and
 \[
 (\mathcal T F)(w):=F\bigl(\zeta^{-1}(w)\bigr)+H\bigl(\zeta^{-1}(w)\bigr)\quad\bigl(w\in\zeta(V),\ \zeta^{-1}=(\zeta|_V)^{-1}\bigr)
 \]
 is holomorphic on \(\zeta(V)\); and \((\mathcal T^{-1}F)(w):=F(\zeta(w))-H(w)\) is holomorphic on \(\zeta^{-1}(V)\cap N\). If \(F\) is a branch of \(D\) (i.e. an analytic continuation of \(D\) satisfying (C)), so are \(\mathcal TF\) and \(\mathcal T^{-1}F\), and the definitions agree with \(F\) on any overlap, by the identity theorem applied on a connected overlap containing a real interval.
3. **(Covering criterion — sharp.)** Suppose \(D\) continues holomorphically to a domain \(U\subseteq N\cap\{\operatorname{Re}z>0\}\) with \(U\cap\mathbb R\supseteq(\alpha,\beta)\subseteq(1,\infty)\). Iterating 2 gives a continuation of \(D\) to \(\bigcup_{n\in\mathbb Z}\zeta^{n}(U)\), whose real trace is \(\bigcup_{n\in\mathbb Z}\bigl(\zeta^{n}(\alpha),\zeta^{n}(\beta)\bigr)\). This trace equals \((1,\infty)\) **iff**
 \[
 \beta\ >\ \zeta(\alpha)\qquad\text{(strictly)},
 \]
 — equivalently, iff \((\alpha,\beta)\) contains a closed fundamental interval \([x,\zeta(x)]\), \(x>1\). **The inequality must be strict:** if \(\beta=\zeta(\alpha)\) the open intervals \(\zeta^{n}(\alpha,\beta)\) merely abut and the trace is \((1,\infty)\setminus\{\zeta^{n}(\beta):n\in\mathbb Z\}\). If \(\beta\le\zeta(\alpha)\) the intervals \(\zeta^{n}(\alpha,\beta)\), \(n\in\mathbb Z\), are pairwise disjoint; for \(\beta<\zeta(\alpha)\) the omitted gaps \([\zeta^{n}\beta,\zeta^{n+1}\alpha]\) are moreover non-degenerate.
4. **(Corrected conclusion.)** Under (RC), \(D\) is holomorphic on a neighbourhood of all of \((1,\infty)\) **iff** it is holomorphic on a neighbourhood of one closed fundamental interval \([x,\zeta(x)]\), \(x>1\). Holomorphy near a *single point* of \((1,\infty)\) is **not** enough for this argument.
5. **(Outward determination.)** If \(D\) does continue to a neighbourhood of \((1,\infty)\), then (C) determines it there from its values on any one fundamental interval, and dually — reading (E) as \(D(-x)=D(\zeta(x))-D(x)\) — the values of \(\widehat D\) on \((-\infty,-1)\) are the values of \(H\) on \((1,\infty)\), i.e. \(\widehat D(-x)=H(x)\); no independent information.

*Proof.* (1) \(\zeta(x)-x=\frac{(1-x)^{2}}2\) and \(\zeta'(x)=x\) are immediate; \(\zeta(1)=1\) and \(\zeta(x)\to\infty\) give the bijection. \(y=\zeta(x)\iff x^{2}=2y-1\), and \(x>1\Rightarrow x=+\sqrt{2y-1}\). The orbit \(x_{n}=\zeta^{n}(x)\) is strictly increasing; a finite limit \(L\) would satisfy \(\zeta(L)=L\), forcing \(L=1<x\), impossible, so \(x_{n}\to\infty\). Backwards, \(x_{-n}\) is strictly decreasing and bounded below by \(1\), so converges to a fixed point, necessarily \(1\).

(2) \(\zeta(z)=\zeta(z')\iff z^{2}=z'^{2}\iff z'=\pm z\), so \(\zeta\) is injective on the right half-plane; it is non-constant holomorphic, hence open. The formulas are compositions of holomorphic maps; \(H\) is defined at \(\zeta^{-1}(w)\) because \(V\subseteq N\). That \(\mathcal TF\) again satisfies (C) is the substitution \(z\mapsto\zeta^{-1}(w)\) in (C). Coherence on overlaps: two continuations of \(D\) that satisfy (C) and agree on a real subinterval agree on the connected overlap.

(3) By (1), \(\zeta\) is an increasing bijection of \((1,\infty)\) with no fixed point there, so consecutive images \(I_{n}=(\zeta^{n}\alpha,\zeta^{n}\beta)\) satisfy \(I_{n}\cap I_{n+1}\ne\emptyset\iff\zeta^{n+1}(\alpha)<\zeta^{n}(\beta)\iff\zeta(\alpha)<\beta\) (apply the increasing bijection \(\zeta^{-n}\)); the same equivalence holds for every \(n\) simultaneously. If \(\beta>\zeta(\alpha)\) then \(I_{n}\cap I_{n+1}\ne\emptyset\) for every \(n\), so \(\bigcup_{n}I_{n}\) is an interval with endpoints \(\lim_{n}\zeta^{-n}(\alpha)=1\) and \(\lim_{n}\zeta^{n}(\beta)=\infty\), i.e. \((1,\infty)\). If \(\beta=\zeta(\alpha)\) then \(\zeta^{n}(\beta)=\zeta^{n+1}(\alpha)\), so the \(I_{n}\) are pairwise disjoint and their union omits exactly the endpoints \(\zeta^{n}(\beta)\); if \(\beta<\zeta(\alpha)\) then \(\zeta^{n}(\beta)<\zeta^{n+1}(\alpha)\) for all \(n\), the \(I_{n}\) are pairwise disjoint, and the closed gaps are non-degenerate; note also that \(\bigcup_{n\in\mathbb Z}I_{n}\) is then a completely \(\zeta\)-invariant proper open subset of \((1,\infty)\), so no iteration of (C) can remove the gaps. \(\square\)

(4) is (3) plus the observation that the set \(S\) of points of \((1,\infty)\) admitting a continuation is open and completely invariant (\(\zeta(S)=\zeta^{-1}(S)=S\), by 2 in both directions), hence a union of \(\zeta\)-orbits of intervals; (3) says an orbit of an open interval is everything precisely when \(\beta>\zeta(\alpha)\), i.e. precisely when the interval contains a closed fundamental domain \([x,\zeta(x)]\) (given \(\beta>\zeta(\alpha)\), continuity supplies \(x>\alpha\) with \(\zeta(x)<\beta\); conversely \(\alpha<x\) and \(\zeta(x)<\beta\) force \(\zeta(\alpha)<\zeta(x)<\beta\)).

(5) Immediate from (C) and Lemma 1(1). \(\blacksquare\)

**Remark 2.1 (what (RC) does *not* give).** (RC) does **not** assert that \(D\) is analytic at any point of \((1,\infty)\), nor that it continues across \(z=1\) from outside \(\mathbb D\). Both spanning solutions are singular at \(z=1\) (a pole, a branch point), yet satisfy (RC). \(H\) constrains \(D\) only through the difference \(D\circ\zeta-D\); adding a solution of the homogeneous problem \(P\circ\zeta=P\) — i.e. a \(\zeta\)-invariant function — changes \(D\) without changing \(H\).

**Remark 2.2 (where the obstruction lives).** In the coordinate \(\eta=1-z\), (C) reads \(\delta(\eta-\frac{\eta^{2}}2)-\delta(\eta)=N(\eta)\) with \(\delta(\eta)=D(1-\eta)\), \(N(\eta)=H(1-\eta)\) (cf. `characterization.md` §7.1 item 3). The direction \(\eta>0\) (i.e. \(z\in(-1,1)\), inside \(\mathbb D\)) is the **attracting** petal, where \(D\) is known; \(\eta<0\) (i.e. \(z\in(1,\infty)\)) is the **repelling** petal, where it is not. Forward and backward \(\zeta\)-iteration never carries the attracting petal into the repelling one, which is precisely why (RC) leaves \(D|_{(1,\infty)}\) undetermined: the only obstruction to continuing \(D\) from \(\mathbb D\cup\mathrm{nbhd}(-1)\cup(-\infty,-1]\) onto \((1,\infty)\) is the parabolic point itself.

---

## 3. Lemma 3 — Reading C is exactly a statement about the difference at the parabolic ray

**Lemma 3 (reduction).** Let \(D\) be holomorphic on \(\mathbb D\), real on \((-1,1)\), and satisfy (E). The following are equivalent.

* **(i) (RC)** \(D\) extends holomorphically to a domain \(\Omega\supseteq\mathbb D\cup(-\infty,-1]\) (equivalently: \(\Phi(a)=D(1-\frac2a)\) is real-analytic on all of \((0,\infty)\); equivalently: \(D\) extends holomorphically to a neighbourhood of \(-1\) **and** along the ray \((-\infty,-1)\)).
* **(ii)** The difference \(G=D\circ\zeta-D\) extends holomorphically to a domain \(N\supseteq\mathbb D\cup[1,\infty)\).

*(No realness need be assumed in (ii): it is automatic. \(N\cap\mathbb R\) contains the interval \((-1,\infty)\); \(\operatorname{Im}H\) is real-analytic on it and vanishes on \((-1,1)\), since \(H=G=D(-\,\cdot\,)\) is real there; a real-analytic function on an interval vanishing on a subinterval vanishes identically. Hence \(H\) is real on \([1,\infty)\), and by Lemma 3 so is \(\widehat D\) on \((-\infty,-1]\).)*

Moreover the extensions determine one another by \(\widehat D(w)=H(-w)\), \(H(z)=\widehat D(-z)\), and \(\Omega=-N\).

*The equivalence is, granted Lemma 1(1), essentially tautological — \(G\) **is** \(D(-\,\cdot\,)\), so (ii) is (i) read through the reflection \(z\mapsto-z\).* Its value is not depth but placement: it moves the hypothesis off the unknown boundary behaviour of \(D\) and onto the difference \(D\circ\zeta-D\) at the parabolic ray, which is the object the normal-form analysis actually manipulates.

*Proof.*

**(i) \(\Rightarrow\) (ii).** Normalise \(\Omega\) as in §0, so \(\Omega=\Omega^{*}\), \(\widehat D\) is holomorphic on \(\Omega\supseteq\mathbb D\cup(-\infty,-1]\) and real on \(\Omega\cap\mathbb R\). Put \(N:=-\Omega\) and \(H(z):=\widehat D(-z)\). Then \(N\) is a domain, \(N\supseteq-\mathbb D\cup[1,\infty)=\mathbb D\cup[1,\infty)\), \(H\) is holomorphic on \(N\), and \(H\) is real on \(N\cap\mathbb R\supseteq[1,\infty)\). On \(\mathbb D\), \(H(z)=\widehat D(-z)=D(-z)=G(z)\) by Lemma 1(1). So \(H\) is the required extension of \(G\).

**(ii) \(\Rightarrow\) (i).** Let \(H\) be holomorphic on \(N\supseteq\mathbb D\cup[1,\infty)\) with \(H=G\) on \(\mathbb D\); as just noted, \(H\) is then automatically real on \([1,\infty)\). Put
\[
\Omega:=-N\ \supseteq\ \mathbb D\cup(-\infty,-1],\qquad
\widehat D(w):=H(-w)\quad(w\in\Omega).
\]
\(\Omega\) is a domain and \(\widehat D\) is holomorphic on it. It remains to check \(\widehat D=D\) on \(\mathbb D\) (note \(\mathbb D\subseteq\Omega\), so no partial gluing is needed). For \(w\in\mathbb D\) we have \(-w\in\mathbb D\), so \(H(-w)=G(-w)\), and using that \(\zeta\) is **even** together with (E):
\[
\widehat D(w)=G(-w)=D\bigl(\zeta(-w)\bigr)-D(-w)=D\bigl(\zeta(w)\bigr)-D(-w)
=\bigl[D(w)+D(-w)\bigr]-D(-w)=D(w).
\]
Hence \(\widehat D\) is a holomorphic extension of \(D\) to \(\Omega\supseteq\mathbb D\cup(-\infty,-1]\); it is real on \((-\infty,-1]\) because \(H\) is real on \([1,\infty)\) (automatic, as above), and real on \((-1,1)\) because \(D\) is. This is (RC). \(\blacksquare\)

**Remark 3.1 (why no identity-theorem gluing is needed).** Because \(G=D(-\,\cdot\,)\) already lives on all of \(\mathbb D\), any extension of \(G\) past \(+1\) automatically carries an extension of \(D\) past \(-1\), on the *reflected* domain. If one prefers the a-priori weaker hypothesis "\(G\) extends to some connected neighbourhood \(W\) of \([1,\infty)\)", one must additionally require **\(W\cap\mathbb D\) connected** (e.g. \(W\) simply connected and meeting \(\mathbb D\) in a neighbourhood of a real interval): then \(W\cap\mathbb D\) is a single domain containing a real interval on which the two definitions agree, so they agree on all of \(W\cap\mathbb D\) by the identity theorem, \(N:=\mathbb D\cup W\) carries a single-valued glue, and the proof applies verbatim. Without that hypothesis the glue on \(\mathbb D\cup W\) is ill-defined: on a second component of \(W\cap\mathbb D\) the two definitions may differ.

**Remark 3.2 (\(a\)-coordinates).** Under \(a=\frac2{1-z}\): \(z\in(-\infty,-1)\leftrightarrow a\in(0,1)\), \(z\in(1,\infty)\leftrightarrow a\in(-\infty,0)\), and \(z\mapsto-z\) is \(a\mapsto\frac a{a-1}\), which maps \((0,1)\) onto \((-\infty,0)\). So Lemma 3 in generator language reads: *\(\Phi\) real-analytic on \((0,1]\)* \(\iff\) *the difference \(\Phi\bigl(\frac{a^{2}}{a-1}\bigr)-\Phi(a)\) — a priori a function on \((1,\infty)\) — is real-analytic across the whole negative \(a\)-axis, a region \(\Phi\) itself never visits.* The extra strength of Reading C over Reading B is entirely of this analytic-continuation type; the functional equation (F1) says nothing about \(\Phi|_{(0,1]}\) (cf. `characterization.md` §0).

**Remark 4 (the Theorem 2 counterexamples fail Reading C).** Proposition 2.5 of `characterization.md` shows that for the Theorem 2 solutions with \(y\ge0\) finitely supported (in particular \(y=e_{1}\)) all coefficients satisfy \(c_{n}\ge0\), so by Pringsheim–Vivanti \(z=+1\) is singular, and since \(D-D_{\mathrm{odd}}\) is even with \(D_{\mathrm{odd}}\) entire, \(z=-1\) is singular too; hence those \(D\) do not extend past \(-1\) and fail (RC) — equivalently, by Lemma 3, their difference \(G=D(-\,\cdot\,)\) is singular at \(+1\).

---

## 4. What this reduces the problem to

1. Reading C's hypothesis is **not** a hypothesis on \(D\) at the parabolic point; it is the hypothesis that the parabolic **difference cocycle** \(H=D\circ\zeta-D\) is holomorphic (and real) on a neighbourhood of the closed ray \([1,\infty)\) — Lemma 3, an exact equivalence.
2. On \(\mathbb D\) the cocycle is just the reflected solution, \(H=D(-\,\cdot\,)\); the two spanning solutions have \(H=\frac2{1+z}\) and \(H=\ln\frac2{1+z}\), both holomorphic on a neighbourhood of \([1,\infty)\) (Lemma 1(4)).
3. \(D\) itself is known only on the **attracting** petal side of the parabolic point \(z=1\) (namely \(\mathbb D\)); \(\zeta\)-iteration never reaches the repelling side \((1,\infty)\), so (RC) determines nothing there (Lemma 2, Remarks 2.1–2.2).
4. If \(D\) is holomorphic near one closed **fundamental interval** \([x,\zeta(x)]\subset(1,\infty)\) — equivalently, near a real interval \((\alpha,\beta)\) with \(\beta>\zeta(\alpha)\) strictly — then it is holomorphic near all of \((1,\infty)\); a single point does not suffice for the iteration (Lemma 2(3)–(4)).
5. §7.1's open question is therefore: *does (E) plus "the cocycle \(D\circ\zeta-D\) extends holomorphically and really across \([1,\infty)\)" force \(D\in\operatorname{span}\{\frac2{1-z},\ln\frac2{1-z}\}\)?* — a two-dimensional rigidity statement for a parabolic coboundary equation, with the residual freedom being \(\zeta\)-invariant additions (Remark 2.1).
