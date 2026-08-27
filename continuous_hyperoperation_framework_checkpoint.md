# Continuous Hyperoperation / Recursive Arithmetic Framework

## Research Checkpoint — August 2026

> **Status note (2026-08-27).** Definitions and provenance are now maintained in
> `theorems/DEFINITIONS.md` and `RESULTS.md`; open problems in `OPEN.md`. The provenance
> labels in this document are frozen as of the 2026-08-25 revision and may lag the
> theorem files.

### Status

Working synthesis document.

This document records the framework developed in the current research thread, the derivations obtained so far, the known literature that overlaps with those derivations, corrections to earlier novelty estimates, and the strongest remaining candidates for genuinely new work.

It is not a finished paper.

It is intended to be a checkpoint from which a more rigorous research program can proceed.

### Revision 2026-08-25

This revision integrates an independent review, two formal theorem write-ups, and a
deformed-arithmetic prior-art pass. Nothing was deleted; the pre-revision text is preserved
verbatim in `archive/checkpoint_2026-08-25_pre-revision.md`.

What changed:

- **§0** — the domain limitation (Construction A lives on \((0,\infty)\); the \(q\to0\) limit is structurally singular) is now stated up front, together with the two new theorems.
- **§7, §19, §22, §25, §29, §58** — provenance tags narrowed where the review showed a claim to be general rather than specific to \(\Phi_q\); the invariant locus upgraded to *all three strips* with an explicit endpoint-degeneracy lemma.
- **§27–§28** — the stationary-multiplication paragraph replaced by a pointer to the proved theorem, its explicit hypotheses, and the counterexample that shows what the result rests on.
- **§77–§80 (Part XXVII)** — a leading provenance note conceding Borges 2004 as the architecture of this program.
- **§91–§95** — Paper-1 outline rebuilt around the characterization and no-go theorems; the phase-lift material demoted to an outlook paragraph.
- **§96–§100** — updated with the selection principle and the no-go, plus the new open questions.
- **§97, §103, §104 (Part XXXVIII), Part XL** — replaced/extended from the prior-art pass; twelve verified source entries added to §104 and the Nixon 2022 manuscript to Part XL.
- **§15, §17, §98, §111** — itemised amendments (Naudts placement, Wright \(\omega\), Kaniadakis \(\kappa\)-sum on \(\mathbb R\), three new "do not claim" items).

Supporting files:

| File | What it carries |
|---|---|
| `review_2026-08-25.md` | Independent review: verification table, critiques, narrowed novelty map. |
| `theorems/no_go.md` | Theorem 1 (multiplication is stationary) and Theorem 2 (no rank flow), with hypotheses, remarks and the counterexample. |
| `theorems/characterization.md` | Theorems 1–4: one strip is not enough (even analytically), two strips plus real-analyticity force \(\Phi=Ax+B\ln x\). |
| `literature/deformed_arithmetic_prior_art.md` | Tsallis/Borges, Kaniadakis, Naudts, Nixon; comparison suite results; verified ledger entries. |
| `verify_construction_A.py` | Numerical verification of every boxed Construction-A formula (mpmath, 30 digits). |
| `tests/` | `test_no_go.py`, `test_characterization.py`, `deformed_arithmetic_families.py`, `test_families_compare.py`. |
| `archive/` | Pre-revision snapshots of this checkpoint. |

---

## 0. Executive summary

The motivating idea is to treat arithmetic operation rank itself as a mathematical variable.

Instead of regarding

- addition,
- multiplication,
- exponentiation,
- tetration,
- pentation,
- and higher recursive operations

as an unrelated list, we seek a single framework

\[
H_r(a,b)
\]

or informally

\[
a[r]b
\]

where integer values of \(r\) reproduce the familiar hierarchy and noninteger values represent operations between the familiar ranks.

The long-term goal is broader than fractional tetration.

The desired framework should organize:

1. direct operations;
2. left and right inverses;
3. continuous and complex operation rank;
4. continuous and complex operands;
5. recursive iteration;
6. sequence folds such as sums, products, and factorials;
7. derived special functions such as Lambert \(W\), generalized Lambert functions, Gamma, and super-logarithms;
8. limits and infinite sums/products;
9. differential and integral calculus;
10. state-space enlargement when scalar recursion loses phase, orientation, or branch information.

Several parts of this broad agenda are already established fields of mathematics.

The project therefore does **not** claim to invent fractional hyperoperations, continuous iteration, generalized arithmetic, multiplicative calculus, or hyper-Lambert functions.

The potentially interesting contribution is a specific synthesis based on a simple coordinate deformation

\[
\Phi_q(x)=(1-q)x+q\ln x,
\]

combined with the ordinary hyperoperation recursion.

That pairing gives explicit Lambert-\(W\) formulas for operations between addition, multiplication, and exponentiation; an explicit inverse in the operation-rank coordinate; a continuous family of fixed-point and bifurcation surfaces approaching the classical tetration thresholds \(e^{-e}\) and \(e^{1/e}\); and a natural state-space interpretation of the low-base period-two regime.

The strongest current candidate results are therefore not the broad philosophy but the exact consequences of this particular construction.

### Domain limitation, stated up front

Construction A lives on \((0,\infty)\) and nowhere else, and the limit at the additive endpoint
is structurally — not merely numerically — singular. For \(q>0\) the generator
\(\Phi_q\) maps \((0,\infty)\) **onto** \(\mathbb R\), so \(((0,\infty),A_q)\) is a *group*, isomorphic to
\((\mathbb R,+)\) via \(\Phi_q\), with identity \(e_q=W(\alpha)/\alpha>0\) (§29). At \(q=0\), however,
\(\Phi_0=\mathrm{id}\) maps \((0,\infty)\) onto \((0,\infty)\), and \(((0,\infty),+)\) is only a *semigroup*: the
identity leaves the domain. So \(A_q\to a+b\) pointwise and uniformly on compacta, but the
algebraic structure jumps at \(q=0\), and the identity curve \(e_q\) runs to the boundary rather
than to a limit inside the domain. **Addition on all of \(\mathbb R\) — negatives and zero — is never
recovered at any \(q\), including \(q=0\).** Every statement in this document about "interpolating
addition" means interpolating the restriction of addition to the positive reals
(`review_2026-08-25.md` §4c; `theorems/no_go.md` §0). A related caution from the same source:
the raw parameter \(q\) is a very non-uniform clock — \(A_q(3,5)\) is \(8.15,\,8.39,\,8.80,\,9.73\) at
\(q=0.2,0.4,0.6,0.8\) and only reaches \(14.9\) at \(q=0.999\) — so \(q\) should not be identified
with rank position (§28).

### The two theorems this checkpoint is now organized around

**(i) Characterization — the old invariant \(2[r]2=4\) is what *selects* Construction A.**
Let \(\Phi\) be real-analytic on \((0,\infty)\) and suppose the induced first-strip operation
\(A_\Phi\) preserves the first-strip degeneracy locus \((a-1)(b-1)=1\) **and** the induced
second-strip operation \(M_\Phi\) preserves the second-strip locus \(a^b=ab\). Then
\(\Phi(x)=Ax+B\ln x\) (in fact real-analyticity on a neighbourhood of \([1,\infty)\) suffices);
for a family with \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\), every member therefore lies in the
Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\), with \(q(0)=0\), \(q(1)=1\) — and \(q\) is
continuous as soon as \(t\mapsto\Phi_t\) is pointwise continuous, so the family is a
reparametrization of Construction A precisely when \(q\) is also injective (Theorem 4,
Corollary 4.2 and Remark 4.3 of `theorems/characterization.md`). The sharpness statements matter as much as the theorem:
with **one** strip alone the conclusion is **false** for \(C^\infty\) generators (an explicit
strictly-increasing counterexample) and **false** even for generators real-analytic on the
half-plane \(\{\operatorname{Re}x>1\}\) (an infinite-dimensional solution space in bijection with
\(\ell^\infty\)); the second strip alone is likewise insufficient. The one-strip question with
real-analyticity on all of \((0,\infty)\) is **open**. So the honest claim is: *two* degeneracy
conditions plus analyticity characterize Construction A; one does not.

**(ii) No-go — no generator-strip architecture is a rank flow.**
For any generator-strip rank curve whose junction paths admit a leading-order profile at
\(r=2\): **if** the curve is differentiable at multiplication, its tangent there is identically
zero (Theorem 1 of `theorems/no_go.md`). A flow orbit is differentiable everywhere and, under
an Osgood condition, stationary only at equilibria; multiplication is not an equilibrium
because \(\mathcal S_1(H_2)=H_3\neq H_2\). Hence **no such architecture — Construction A included —
can be the orbit of a global rank flow** (Theorem 2, contradicting the hope of §100). Two
qualifications belong with the statement. First, the conditional is essential: Construction A
in its raw \(q\) is *not* differentiable at \(r=2\) at all (one-sided tangents \(ab(ab-a-b)\) and
\((b-1)\ln a-\ln b\)) — it is a kink, and the smooth clock of §28 that repairs the kink is exactly
what forces the tangent to vanish. Second, the theorem rests on the **scalar-action axiom** for
the second strip, \(N(a,b+b')=A(N(a,b),N(a,b'))\) — i.e. on which continuation of the recursion is
chosen — and **not** on smoothness: an explicit \(1\)-periodic wobble satisfying the recursion at
every integer height yields a \(C^1\) rank curve with nonzero tangent (`theorems/no_go.md`
Remark (a)). Naming that axiom is part of stating the theorem.

---

## 1. Provenance labels used in this document

To avoid accidentally converting rediscovery into a novelty claim, results are tagged conceptually as follows.

### [KNOWN]

A result or construction is well established in peer-reviewed or classical literature.

### [KNOWN / NICHE]

Established, but mainly found in specialist papers, dissertations, Tetration Forum discussions, or obscure historical work.

### [REDISCOVERED]

We independently arrived at the result, but a targeted literature pass found prior art.

### [NEW SYNTHESIS]

The ingredients are known, but the interpretation or coupling used here appears uncommon.

### [POTENTIALLY NOVEL]

A targeted search did not locate a direct precedent for the exact formula or theorem.

This does **not** mean novelty has been proved.

### [OPEN]

A conjecture, incomplete derivation, or question requiring deeper proof.

---

# Part I — The integer skeleton

## 2. Rank convention

For the central calculations in this checkpoint, use

\[
H_1(a,b)=a+b,
\]

\[
H_2(a,b)=ab,
\]

\[
H_3(a,b)=a^b,
\]

\[
H_4(a,b)={}^ba=a\uparrow\uparrow b,
\]

with the Goodstein-style recursion

\[
H_{r+1}(a,b+1)
=
H_r\!\left(a,H_{r+1}(a,b)\right)
\]

for integer ranks where the usual initial values are supplied.

This indexing agrees with the convention common in modern hyperoperation discussions where rank 1 is addition, rank 2 multiplication, rank 3 exponentiation, and rank 4 tetration.

[KNOWN]

Goodstein's 1947 formulation and related Ackermann-style hierarchies provide the standard recursive backbone.

---

## 3. The optional identity rank

A separate convention explored in this project is

\[
H_0(a,b)=a.
\]

This is **not** the standard Goodstein zeroth-rank operation.

In Goodstein's hierarchy, rank zero is essentially successor and ignores the left operand.

The motivation for the project-specific \(H_0(a,b)=a\) convention is different:

- it places an identity operation at the origin of signed rank;
- it offers a conceptual reflection point between direct and inverse families;
- it makes \(r=0\) act as “do nothing to the first operand.”

[OPEN]

The identity-rank convention should not be forced into the Goodstein recursion until a consistent modified recursion is proved.

This is one of the places where the eventual notation may need two coordinates rather than one.

---

## 4. Successor as generator rather than binary rank

A cleaner foundational view is:

\[
S(n)=n+1.
\]

Repeated successor gives addition.

Repeated addition gives multiplication.

Repeated multiplication gives exponentiation.

Repeated exponentiation gives tetration.

Thus successor can be treated as the generator below the binary hierarchy rather than being forced to share the same binary notation.

Symbolically,

\[
S
\xrightarrow{\text{iteration}}
+
\xrightarrow{\text{iteration}}
\times
\xrightarrow{\text{iteration}}
\operatorname{pow}
\xrightarrow{\text{iteration}}
\operatorname{tet}
\xrightarrow{\text{iteration}}
\cdots
\]

[KNOWN]

This is the conceptual content behind Ackermann/Goodstein recursion.

---

# Part II — Inverses are not one thing

## 5. Right-recursive inverse

Given

\[
H_r(a,b)=c,
\]

solving for \(b\) gives the inverse in the recursively iterated argument.

At the first ranks:

\[
a+b=c
\quad\Rightarrow\quad
b=c-a,
\]

\[
ab=c
\quad\Rightarrow\quad
b=\frac ca,
\]

\[
a^b=c
\quad\Rightarrow\quad
b=\log_a c,
\]

\[
{}^ba=c
\quad\Rightarrow\quad
b=\operatorname{slog}_a c.
\]

Therefore the structurally natural inverse chain is

\[
-\,,\quad /\,,\quad \log\,,\quad \operatorname{slog}\,,\ldots
\]

rather than a chain in which roots are treated as the inverse of exponentiation.

[KNOWN]

Hyperoperation terminology already distinguishes root-kind and log-kind inverse operations.

Crespo and Montáns explicitly formalize left and right inverses in their 2016 fractional-operator paper.

Rubtsov and Romerio also proposed systematic terminology for hyperroots and hyperlogarithms.

---

## 6. Base inverse

Solving

\[
H_r(a,b)=c
\]

for \(a\) gives a different inverse family.

At exponentiation,

\[
a^b=c
\quad\Rightarrow\quad
 a=c^{1/b}.
\]

This is a root.

At tetration it becomes a super-root.

Thus logarithm and root are not competing answers to the same inverse question.

They solve different coordinates of the same ternary relation.

---

## 7. Rank inverse

The project introduces a third inverse problem:

\[
H_r(a,b)=c
\]

with \(r\) unknown.

Define the rank spectrum

\[
\mathcal R(a,b;c)
=
\{r:H_r(a,b)=c\}.
\]

Unlike ordinary inverses, \(\mathcal R\) can be multivalued or even contain intervals.

This is especially important because of rank-degenerate triples such as

\[
2[r]2=4.
\]

[DEFINITION — becomes a theorem only via §22/§25]

Targeted searches found extensive discussion of operand inverses, but no established theory centered on solving explicitly for hyperoperation rank and treating the answer as a rank spectrum.

**Tag narrowed 2026-08-25** (`review_2026-08-25.md` §4d). As written, \(\mathcal R(a,b;c)\) is a
*definition*, and it is interpolation-dependent: only its integer part is canonical, because
every non-integer \(r\) in it is an artefact of whichever continuation was chosen. It acquires
theorem status only when paired with a construction that pins the continuation down — here, via
the endpoint-degeneracy lemma of §22, which gives the genuinely non-trivial statement
\(\mathcal R(2,2;4)\supseteq[1,4]\) *for Construction A*, and via the characterization theorem
(Theorem 4 of `theorems/characterization.md`), which says that requiring such degeneracies to
survive on two strips selects Construction A among real-analytic generator families. The
systematic-object claim should be made in that conditional form, not for \(\mathcal R\) in the
abstract.

---

# Part III — The old invariant \(2[r]2=4\)

## 8. Integer-rank identity

For standard hyperoperations,

\[
2+2=4,
\]

\[
2\cdot2=4,
\]

\[
2^2=4,
\]

\[
2\uparrow\uparrow2=4,
\]

and higher ranks inherit the same value at second argument 2.

Thus

\[
\boxed{2[n]2=4}
\]

for the ordinary integer hierarchy at and above addition.

[REDISCOVERED]

The user independently noticed this years before the present project.

The literature pass found it explicitly in Crespo–Montáns as a lemma for natural ranks.

---

## 9. Structural explanation

The recursion implies that for suitable initial conditions,

\[
H_{r+1}(a,2)=H_r(a,a).
\]

At \(a=2\), once

\[
H_r(2,2)=4
\]

holds at one rank, the recurrence propagates it upward.

This makes \((2,2,4)\) a rank-fixed triple.

The continuous-rank question then becomes:

> Should a canonical interpolation preserve this degeneracy for noninteger rank?

That is a useful selection criterion, but it is not automatically required by continuity alone.

---

# Part IV — Known approaches to noninteger rank

## 10. The rank-raising operator \(\Sigma\)

One of the first ideas we independently proposed was to imagine an operator

\[
\Sigma(H_r)=H_{r+1}
\]

acting on a space of binary operations.

Then

\[
H_r=\Sigma^{\circ r}(H_0)
\]

would suggest defining noninteger rank through fractional iteration of \(\Sigma\).

[REDISCOVERED / KNOWN NICHE]

A targeted pass found this idea clearly articulated in the tetration community.

MphLee's “Introduction to the non-integer ranks problem” states that one can seek a map \(\Sigma\) on a suitable function space such that

\[
\Sigma[+_s]=+_{s+1},
\]

and then ask for

\[
\Sigma^{\circ\sigma}[+_0]=+_\sigma.
\]

That document attributes the reduction of real-rank hyperoperations to an iteration problem to Henrik Trappmann around 2008, with later development by James Nixon through “meta-superfunctions” around 2011.

Therefore the operator-space fractional-iteration concept is prior art.

---

## 11. Meta-superfunctions

James Nixon's 2011 Tetration Forum work asks, in effect:

> What operation lies between a function and its superfunction?

This elevates the problem one level above ordinary functional iteration.

[KNOWN / NICHE]

This is extremely close to the abstract version of the present project's original intuition.

Any publication from this project must cite it.

---

## 12. Recent MathOverflow status

A May 2026 MathOverflow question asks whether one can construct a continuous real-rank family

\[
F_z(x,y)
\]

that matches the integer hyperoperations and satisfies the hyperoperation recurrence for real \(z\).

The posted answer emphasizes nonuniqueness.

[KNOWN CURRENT OPEN PROBLEM]

This is useful evidence that a canonical global real-rank extension remains unsettled.

---

## 13. Crespo–Montáns 2016

Crespo and Montáns define an “arithmetical continuous spectrum” and explicitly study a rank-\(3/2\) operation.

Their construction is motivated partly by engineering interpolation.

They emphasize that many intermediate-rank operations are possible.

Their chosen \(H_{3/2}\) is built through a mean-based construction and does not give a unique canonical interpolation principle for the whole hierarchy.

[KNOWN]

DOI:

https://doi.org/10.1155/2016/4356371

---

## 14. Urban's addiplication

Sebastian Urban's 2018 dissertation, with related 2015/2016 papers, constructs a differentiable continuum between addition and multiplication using fractional iteration of the exponential.

His operator is of the form

\[
x\oplus_n y
=
\exp^{\circ n}
\left(
\exp^{\circ(-n)}(x)
+
\exp^{\circ(-n)}(y)
\right).
\]

At \(n=0\), this is addition.

At \(n=1\), this is multiplication.

He calls the interpolated operation “addiplication.”

[KNOWN]

This is important prior art against any broad claim that the project invented an addition-to-multiplication continuum based on conjugacy.

Dissertation:

https://mediatum.ub.tum.de/doc/1402689/1402689.pdf

Related arXiv paper:

https://arxiv.org/abs/1503.05724

---

# Part V — Construction A: a Lambert-W coordinate deformation

## 15. Definition of the deformation coordinate

The specific construction developed in this project begins with

\[
\boxed{
\Phi_q(x)=(1-q)x+q\ln x
}
\]

for \(x>0\) and \(0\le q\le1\).

The endpoints are

\[
\Phi_0(x)=x,
\]

\[
\Phi_1(x)=\ln x.
\]

This is not fractional iteration of the exponential.

It is a direct linear interpolation in function space between the identity coordinate and logarithmic coordinate.

[POTENTIALLY NOVEL SPECIFIC CHOICE]

Targeted searches for the exact formula and its use in fractional hyperoperations did not locate a direct precedent.

Related deformed logarithms and generalized arithmetics exist extensively, so novelty here would concern the exact coupling and consequences, not the generic concept of a deformed coordinate.

**Exact placement, 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §4, §6). Replacing
the vague sentence above with something falsifiable: write

\[
\Phi_q(x)=L_q(x)+(1-q),
\qquad
L_q(x)=(1-q)(x-1)+q\ln x=\ln_\varphi(x),
\qquad
\varphi(t)=\frac{t}{(1-q)t+q},
\]

where \(\ln_\varphi(u)=\int_1^u dv/\varphi(v)\) is Naudts' \(\varphi\)-logarithm. So \(\Phi_q\) is an
**un-normalized Naudts \(\varphi\)-logarithm**: it violates Naudts' normalization axiom
\(\ln_\varphi(1)=0\) by exactly the constant \((1-q)\). That constant is not cosmetic — it is what
produces (i) the exact additive endpoint \(a+b\) rather than \(a+b-1\) and (ii) the moving identity
\(0\to\Omega\to1\) (§29). The novelty surface is therefore **the linear path together with that
constant**, not the deformed-coordinate concept, and not the conjugacy representation (§16).
Running the same linear path in Naudts-normalized form gives endpoints \(a+b-1\) and \(ab\),
identity \(1\) for all \(q\), and no invariant locus (numerically \(2\,\square_{1/2}\,2=3.2176\); §103).

---

## 16. Addition-to-multiplication operation

Define

\[
\boxed{
A_q(a,b)
=
\Phi_q^{-1}
\left(
\Phi_q(a)+\Phi_q(b)
\right).
}
\]

Then

\[
A_0(a,b)=a+b,
\]

and

\[
A_1(a,b)=ab.
\]

Because it is conjugated addition, \(A_q\) is associative and commutative wherever \(\Phi_q\) is an appropriate monotone bijection.

[KNOWN GENERAL FORM]

Aczél-type representation theorems classify broad classes of continuous associative monotone operations as

\[
f^{-1}(f(x)+f(y)).
\]

The novelty candidate is not the representation itself.

---

## 17. Lambert-W inversion of \(\Phi_q\)

For \(0<q<1\), define

\[
\alpha=\frac{1-q}{q}.
\]

Then

\[
\Phi_q(x)
=q(\alpha x+\ln x).
\]

Set

\[
\Phi_q(x)=s.
\]

Then

\[
\alpha x+\ln x=\frac{s}{q}.
\]

Exponentiating,

\[
x e^{\alpha x}=e^{s/q}.
\]

Multiply by \(\alpha\):

\[
\alpha x e^{\alpha x}
=
\alpha e^{s/q}.
\]

Hence

\[
\boxed{
\Phi_q^{-1}(s)
=
\frac1\alpha
W\!\left(
\alpha e^{s/q}
\right).
}
\]

[DERIVED]

**Wright \(\omega\) form, added 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §1, §6).
The intermediate equation \(\alpha x+\ln x=s/q\) is, after the substitution \(y=\alpha x\), the
defining equation \(\omega+\ln\omega=z\) of the **Wright \(\omega\) function** (Corless–Jeffrey 2002).
Hence

\[
\boxed{
\Phi_q^{-1}(s)=\frac1\alpha\,\omega\!\left(\frac{s}{q}+\ln\alpha\right),
\qquad
\Phi_{1/2}^{-1}(s)=\omega(2s),
}
\]

verified numerically to 20 digits. \(\omega\) is the unwinding-free companion of \(W\): it has
fewer discontinuities and a cleaner branch structure, so **use \(\omega\) rather than \(W\) wherever
branch continuity matters** — in particular for §98/Q16 (branch continuity in \(q\)) and anywhere
the argument is continued into \(\mathbb C\). The \(W\) form above stays as the working formula for
real \(q\in(0,1)\), where the principal branch suffices.

---

## 18. Closed form for \(A_q\)

Since

\[
\Phi_q(a)+\Phi_q(b)
=
(1-q)(a+b)+q\ln(ab),
\]

we obtain

\[
\boxed{
A_q(a,b)
=
\frac1\alpha
W\!\left(
\alpha ab\,e^{\alpha(a+b)}
\right).
}
\]

At the exact midpoint \(q=1/2\), \(\alpha=1\), so

\[
\boxed{
A_{1/2}(a,b)
=
W\!\left(ab e^{a+b}\right).
}
\]

[POTENTIALLY NOVEL FORMULA AS FRACTIONAL-RANK ARITHMETIC]

Exact-expression searches did not find this formula used as an addition/multiplication hyperoperation interpolation.

---

## 19. Hyperoperation-recursive successor of \(A_q\)

For fixed \(a\), repeated application of \(A_q(a,\cdot)\) is translation by \(\Phi_q(a)\) in \(\Phi_q\)-coordinates.

Therefore after \(b\) iterations,

\[
\boxed{
M_q(a,b)
=
\Phi_q^{-1}
\left(
b\Phi_q(a)
\right).
}
\]

This is the operation immediately above \(A_q\) under the hyperoperation recursion.

The endpoints are

\[
M_0(a,b)=ab,
\]

\[
M_1(a,b)=a^b.
\]

Thus the *same* deformation parameter simultaneously gives

\[
+\longrightarrow\times
\]

and

\[
\times\longrightarrow\exp.
\]

[KNOWN — general; NEW SYNTHESIS only for the linear path]

**Narrowed 2026-08-25** (`review_2026-08-25.md` §4a; `literature/deformed_arithmetic_prior_art.md` §4). The coupling itself is a
tautology, not a discovery: for *any* generator path \(\Phi_t\) running from \(\mathrm{id}\) to
\(\ln\), the conjugated addition \(A=\Phi^{-1}(\Phi(a)+\Phi(b))\) has iterate
\(\Phi^{-1}(b\Phi(a))\), which automatically interpolates \(\times\) to \(\wedge\), and the adjacent
recursion \(M(a,b+1)=A(a,M(a,b))\) holds by construction. Borges' \(q\)-power
\(x^{\otimes n}=\ln_q^{-1}(n\ln_q x)\) and Kaniadakis' \(f^{\otimes r}=\exp_\kappa(r\ln_\kappa f)\) are
the same second-strip scalar action on other paths. So "one parameter gives both strips" must
**not** be claimed as novel.

What *is* specific to Construction A is the **linear** path \(\Phi_q=(1-q)x+q\ln x\), and the three
things linearity in \(q\) buys — all of which fail for the power-law and \(\sinh\) paths:

1. closed-form inversion through Lambert \(W\) / Wright \(\omega\) (§17, §18, §20);
2. a rank inverse that is *rational* in \((a,b,n)\), because \(q\) enters \(\Phi_q(n)=\Phi_q(a)+\Phi_q(b)\)
   affinely (§23, §24);
3. preservation of the endpoint-degeneracy loci on every strip (§22, §25).

---

## 20. Closed form for \(M_q\)

Using the inverse above,

\[
\boxed{
M_q(a,b)
=
\frac1\alpha
W\!\left(
\alpha a^b e^{\alpha ab}
\right).
}
\]

At \(q=1/2\),

\[
\boxed{
M_{1/2}(a,b)
=
W\!\left(a^b e^{ab}\right).
}
\]

This is the candidate rank-\(5/2\) operation under the rank convention used here.

---

## 21. Hyperoperation recurrence compatibility

By construction,

\[
\Phi_q(M_q(a,b+1))
=(b+1)\Phi_q(a),
\]

while

\[
\Phi_q(A_q(a,M_q(a,b)))
=
\Phi_q(a)+b\Phi_q(a).
\]

Therefore

\[
\boxed{
M_q(a,b+1)
=
A_q(a,M_q(a,b)).
}
\]

This is exactly the adjacent-rank recurrence on the first two fractional strips.

---

# Part VI — Rank invariants and rank inversion

## 22. General invariant locus between addition and multiplication

Suppose

\[
a+b=ab=c.
\]

Then

\[
\Phi_q(c)
=(1-q)c+q\ln c,
\]

and

\[
\Phi_q(a)+\Phi_q(b)
=(1-q)(a+b)+q\ln(ab)
=(1-q)c+q\ln c.
\]

Hence

\[
\boxed{A_q(a,b)=c}
\]

for every \(q\).

The invariant locus is

\[
\boxed{(a-1)(b-1)=1.}
\]

The point \((2,2)\) is the symmetric member of this curve.

[DERIVED]

### 22.1 The locus is preserved on all three strips

**Added 2026-08-25** (`review_2026-08-25.md` §2; verified numerically in
`verify_construction_A.py` and `tests/test_families_compare.py`). The computation above is the
first-strip case of a phenomenon that runs the whole way up:

- **First strip** (\(A_q\), ranks \(1\) to \(2\)): \(A_q(a,b)=c\) for all \(q\) exactly on \(a+b=ab\), i.e.
  \((a-1)(b-1)=1\). Checked to \(<2\times10^{-30}\) at \((2,2)\), \((3,\tfrac32)\), \((5,\tfrac54)\).
- **Second strip** (\(M_q\), ranks \(2\) to \(3\)): \(M_q(a,b)=c\) for all \(q\) exactly on the locus
  \(ab=a^{b}\) (equivalently \(a^{b-1}=b\)). In particular \(M_q(2,2)=4\) for every \(q\), and
  \(M_q(4^{1/3},4)=4\cdot4^{1/3}\) for every \(q\).
- **Third strip** (\(T_q\), ranks \(3\) to \(4\)): \(T_q(2,2)=f_{q,2}(f_{q,2}(1))=M_q(2,2)=4\) independently
  of the fractional-iteration scheme, because height \(2\) is an integer and no continuation choice
  is involved.

Consequently, **in Construction A, \(2[r]2=4\) for every real \(r\in[1,4]\)** — not merely at the
integers of Part III, and not merely on the first strip. This is the strongest form of the old
invariant available here.

> **Lemma (endpoint-degeneracy preservation).** \(\Phi_q=(1-q)x+q\ln x\) is a linear combination
> of the two functions \(x\) and \(\ln x\), i.e. \(\Phi_q\) is *linear in \(q\)*. Hence if a triple
> \((a,b;c)\) satisfies \(H_n(a,b)=H_{n+1}(a,b)=c\) at both integer endpoints of a strip
> (\(n\in\{1,2\}\)), then \(H_r(a,b)=c\) for every \(r\in[n,n+1]\).
>
> *Proof sketch.* Degeneracy at the two endpoints says the two basis generators separately
> satisfy the defining relation of the strip; the relation is affine in the generator, so every
> convex combination satisfies it too. \(\square\)

That one fact is the engine behind §22, §25, §65 (\(\mathfrak F_q(3)=6\)) and the two extensions
above; it deserves to be quoted as a lemma rather than rederived in each case.

**Prior art and its correct framing** (`literature/deformed_arithmetic_prior_art.md` §4–§5).
Crespo–Montáns (§13) **impose** \(2[r]2=4\) as their Condition 11 — an axiom on admissible
continuous-rank operations. The right claim here is therefore not "we discovered that
\(2[r]2=4\) can hold", but: *the invariant Crespo–Montáns impose as an axiom is a theorem for
Construction A, and it holds on the entire locus rather than at the single point where they
check it* — their \(H_{3/2}\) already fails at \((3,\tfrac32)\) by \(0.043\). The Tsallis/Borges,
Kaniadakis, Naudts-normalized, Urban and Bennett families all fail even at \((2,2)\); for the
nonextensive families this is structural, since endpoints \(a+b-1\) and \(ab\) admit no non-trivial
invariant triple at all (endpoint-obstruction lemma, §97).

**Uniqueness consequence.** Preserving these loci is not merely a pleasant property — it is a
*selection principle*. Requiring a real-analytic generator to preserve the first-strip locus
**and** the second-strip locus forces \(\Phi(x)=Ax+B\ln x\), i.e. the Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\) (a reparametrization of Construction A exactly when \(q(t)\) is continuous and injective — Remark 4.3) (Theorem 4 / Corollary 4.2 of `theorems/characterization.md`). One strip alone
does **not** suffice: the conclusion is false for \(C^\infty\) generators and false for generators
analytic only on \(\{\operatorname{Re}x>1\}\); see §97 and §96.

---

## 23. Rank inversion on the first strip

Let

\[
n=A_q(a,b).
\]

Then

\[
(1-q)n+q\ln n
=
(1-q)(a+b)+q\ln(ab).
\]

Rearranging gives

\[
\boxed{
q=
\frac{a+b-n}
{a+b-n+\ln(n/(ab))}
}
\]

when the denominator is nonzero and the solution lies in the intended domain.

[POTENTIALLY NOVEL]

No direct prior theory of this explicit operation-rank inverse was found in the targeted pass.

---

## 24. Rank inversion on the second strip

Let

\[
n=M_q(a,b).
\]

Then

\[
\Phi_q(n)=b\Phi_q(a).
\]

Therefore

\[
(1-q)(n-ab)
+
q\ln\left(\frac{n}{a^b}\right)
=0.
\]

Thus

\[
\boxed{
q=
\frac{ab-n}
{ab-n+\ln(n/a^b)}.
}
\]

Again, this is an explicit “operation logarithm” for the multiplication-to-exponentiation strip.

---

## 25. Rank-spectrum singularities

For \(a=b=2\), \(n=4\), both numerator and denominator vanish in the rank inverse.

Thus one obtains an indeterminate

\[
\frac00,
\]

not because the construction fails, but because every rank in the strip maps \((2,2)\) to 4.

This motivates treating rank inversion as a spectrum rather than a single-valued function.

**Extended 2026-08-25.** By §22.1 the \(0/0\) is not an isolated accident of the first strip: the
same indeterminacy occurs at every point of \((a-1)(b-1)=1\) on the first strip, at every point of
\(a^b=ab\) on the second strip, and trivially at height \(2\) on the third. The rank spectrum of the
degenerate triple is therefore an *interval*,

\[
\mathcal R(2,2;4)\supseteq[1,4],
\]

and more generally \(\mathcal R(a,b;c)\supseteq[n,n+1]\) whenever \((a,b;c)\) is degenerate at both
integer endpoints of the strip (endpoint-degeneracy lemma, §22.1). This is the concrete content
behind the "rank spectrum" definition of §7, and it is exactly the property that the
characterization theorem turns into a uniqueness statement.

---

# Part VII — Smoothness in rank

## 26. The original kink

If the raw deformation parameter is identified directly with rank position, the addition-to-multiplication strip and multiplication-to-exponentiation strip meet continuously at multiplication but generally with mismatched first derivatives in rank.

This means continuity alone does not give a smooth rank geometry.

---

## 27. Stationary multiplication calculation

Consider a differentiable family \(\Phi_t\) with endpoints

\[
\Phi_0(x)=x,
\]

\[
\Phi_1(x)=\ln x.
\]

Define the induced addition-like and scalar-action operations in the same way as above.

Let

\[
u_0(x)=\left.\partial_t\Phi_t(x)\right|_{t=0},
\]

\[
u_1(x)=\left.\partial_t\Phi_t(x)\right|_{t=1}.
\]

Demanding \(C^1\) matching of the two strips at multiplication produces the functional constraint

\[
ab\,[u_1(a)+u_1(b)-u_1(ab)]
=
bu_0(a)-u_0(ab).
\]

Setting \(b=1\) gives

\[
u_1(1)=0.
\]

Setting \(a=1\) gives

\[
u_0(b)=bu_0(1).
\]

Substitution then yields

\[
u_1(ab)=u_1(a)+u_1(b).
\]

Under continuity,

\[
u_1(x)=C\ln x.
\]

Similarly,

\[
u_0(x)=Dx.
\]

But multiplying a generator by a nonzero scalar does not change the induced conjugated-addition operation.

These endpoint tangent directions are therefore gauge directions.

The operation itself has zero first-order rank motion at multiplication.

Thus within this conjugacy architecture,

\[
\boxed{
\left.
\frac{\partial H_r(a,b)}{\partial r}
\right|_{r=2}
=0
}
\]

modulo the generator-rescaling gauge.

[PROVED — see `theorems/no_go.md` Theorem 1]

**Status upgraded and hypotheses made explicit, 2026-08-25.** The calculation above is correct;
it is now written up as a theorem, and what it actually says is narrower and sharper than the
paragraph it replaces.

**Theorem 1 (`theorems/no_go.md` §3).** Let \(r\mapsto H_r\) be a generator-strip rank curve on
\([2-\delta,2+\delta]\) satisfying the junction hypothesis (T). **If** \(r\mapsto H_r\) is
*pointwise differentiable at \(r=2\)*, then \(\partial_rH_r(a,b)|_{r=2}=0\) for all \(a,b>0\).

Four things must be said with it.

1. **No Cauchy regularity is needed.** The proof above invoked continuity to pass from
   \(u_1(ab)=u_1(a)+u_1(b)\) to \(u_1=C\ln x\). The theorem does not: Step 1 (\(b=1\)) gives
   \(u_1(1)=0\), Step 2 (\(a=1\)) gives \(v_0(b)=Db\) outright, and Step 3 then gives
   \(R_v\equiv0\) and hence \(L_u\equiv0\). Continuity/measurability is needed only for the *further*
   conclusion \(u_1=C\ln x\) (Cor. 3.4), which is a statement about the gauge direction, not about
   the tangent. The vanishing of the tangent is unconditional given differentiability.
2. **The conditional is essential — Construction A in raw \(q\) is a kink, not a stationary
   point.** With \(\partial_q\Phi_q=\ln x-x\) for every \(q\), the one-sided tangents at \(r=2\) are
   \[
   L(a,b)=ab\,(ab-a-b),\qquad R(a,b)=(b-1)\ln a-\ln b,
   \]
   which are unequal (e.g. \(L(2,3)=6\)). So the raw-\(q\) rank curve is not differentiable at
   \(r=2\) at all, and Theorem 1 does not apply to it. (Pleasingly, \(L\) vanishes *exactly* on the
   first-strip locus \((a-1)(b-1)=1\) and \(R\) *exactly* on the second-strip locus \(a^b=ab\) of
   §22.1.)
3. **The \(\sin^2\) clock's zero endpoint derivatives are forced, not a stylistic choice.** See
   §28 below.
4. **The consequence for §100 is a no-go theorem.** See Theorem 2 (`theorems/no_go.md` §5.3) and
   §100.

**What the whole result rests on — the scalar-action axiom, not smoothness.** The derivation
above silently used \(M(a,b)=\Phi^{-1}(b\Phi(a))\) for *non-integer* \(b\). The hyperoperation
recursion only forces the integer values. A general continuation satisfies
\(\Phi_t(N_t(a,b))=b\Phi_t(a)+p_t(a,b)\) with \(p_t(a,\cdot)\) \(1\)-periodic and vanishing at positive
integers, and the right tangent becomes \(\widetilde R(a,b)=b\,v_0(a)-v_0(ab)+\dot p(a,b)\).
`theorems/no_go.md` Remark (a) exhibits an explicit family — one generator family for both
strips, identity clock, \(\epsilon=1/50\), \(\Phi_t(x)=(1-q)x+q\ln x+m(t)s(x)/x+n(t)s(x)\) with
\(s(x)=\sin2\pi x\) and \(p_t(a,b)=\epsilon t(1-t)a\,s(b)\) — whose rank curve **is** \(C^1\) at \(r=2\)
with tangent \(T(a,b)=\epsilon[b\,s(a)+a\,s(b)-s(ab)]\) and \(T(\tfrac12,\tfrac12)=-\epsilon\neq0\).
Steps 1 and 2 survive; Step 3 fails. What singles out \(\Phi^{-1}(b\Phi(a))\) is precisely the
**scalar-action / distributive law** of §31 and §33,
\[
N_t(a,b+b')=A^{\Phi_t}\!\left(N_t(a,b),N_t(a,b')\right),
\]
which forces \(p_t(a,\cdot)\) additive, hence (with \(p_t(a,1)=0\)) identically zero. The evading
continuations are exactly those that break that law by a \(1\)-periodic wobble — the classical
Abel/Schröder non-uniqueness of fractional iteration, arriving one rank earlier than usual.
Monotonicity in \(b\), real-analyticity in \(b\), and real growth conditions do **not** rule the
wobble out (the counterexample has all three); the weaker cure that does work is Kneser-type
strip-boundedness: require \(b\mapsto N_t(a,b)\) to extend holomorphically to
\(\{0\le\operatorname{Re}b\le1\}\) with bounded values, whereupon Liouville kills the wobble. A
one-sided half-plane condition is not enough (\(e^{2\pi ib}\) is bounded in the upper half-plane).
See `theorems/no_go.md` Remark (a) and Open Question 3.

**Therefore, in any write-up, the scalar-action axiom must be stated up front as a hypothesis.**
It is the single most attackable assumption in the result, and it is attackable: the
counterexample is explicit, complete, and verified to 30 digits (`tests/test_no_go.py`, group 7).

---

## 28. Smooth rank clocks

A simple reparameterization satisfying zero derivative at the endpoints is

\[
\boxed{
q(t)=\sin^2\left(\frac{\pi t}{2}\right)
=
\frac{1-\cos(\pi t)}2.
}
\]

Then

\[
q(0)=0,
\quad
q(1)=1,
\quad
q'(0)=q'(1)=0.
\]

Higher-order smoothstep or regularized-beta clocks can make more endpoint derivatives vanish.

The geometric path in operation space and the rank clock should therefore be distinguished.

**The vanishing endpoint derivatives are forced, not optional** (`theorems/no_go.md` Remark (c)).
For Construction A the one-sided tangents \(L\) and \(R\) of §27 are linearly independent as
functions: if \(\lambda L=\mu R\), evaluating at \((3,\tfrac32)\) — which lies on
\((a-1)(b-1)=1\), so \(L=0\) while \(R=\tfrac12\ln3-\ln\tfrac32=0.143841\ldots\neq0\) — forces
\(\mu=0\), whence \(L\equiv0\), which is false since \(L(2,3)=6\); so \(\lambda=\mu=0\). Hence:

> **Any** rank clock making the Construction-A rank curve differentiable at \(r=2\) must satisfy
> \(\theta_1'(1^-)=\theta_2'(0^+)=0\).

The \(\sin^2\) clock is merely *a* clock with this property; what is determined is the vanishing,
not the function. Note the sting in the tail: **the clock that repairs the §26 kink is exactly the
clock that makes the rank tangent vanish, which is exactly what puts the construction in conflict
with the rank-flow hypothesis of §100.** The smoothness repair and the no-go are the same fact
seen twice.

---

# Part VIII — The moving identity and the Omega constant

## 29. Neutral element of \(A_q\)

Let \(e_q\) satisfy

\[
A_q(a,e_q)=a.
\]

In \(\Phi_q\)-coordinates this requires

\[
\Phi_q(e_q)=0.
\]

Thus

\[
(1-q)e_q+q\ln e_q=0.
\]

With \(\alpha=(1-q)/q\),

\[
\alpha e_q+\ln e_q=0.
\]

Hence

\[
e_qe^{\alpha e_q}=1,
\]

so

\[
\boxed{
e_q=
\frac{W(\alpha)}{\alpha}.
}
\]

At the endpoints,

\[
e_0=0,
\]

\[
e_1=1.
\]

At the midpoint,

\[
\boxed{
e_{1/2}=W(1)=\Omega.
}
\]

Thus \(\Omega\) is the identity element of the midpoint arithmetic in Construction A.

[KNOWN — that the identity moves; POTENTIALLY NOVEL — the closed form and the value at the midpoint]

The Omega constant and its identity \(\Omega e^\Omega=1\) are classical.

**Tag narrowed 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §4, §6). A moving
identity is **forced**, not discovered: for *any* family whose endpoints are exactly \(a+b\) and
\(ab\), the identity must travel from \(0\) to \(1\), because \(0\) and \(1\) are the identities of those
two endpoint operations. Moving identities are also standard in the literature —
Crespo–Montáns' \(\varepsilon_{3/2}\approx0.70305194\), Kaniadakis' field product with
\(I=\sinh\kappa/\kappa\), Urban's \(\exp^{\circ n}(0)\), Bennett's \(\exp^{\circ t}(1)\). Nothing about the
*existence* or the *motion* of \(e_q\) may be claimed as new.

What is specific to Construction A is (i) the **closed form** \(e_q=W(\alpha)/\alpha\), obtainable
because the generator is linear in \(q\), and (ii) the fact that this curve passes through
\(\Omega\) at the **exact midpoint** \(q=\tfrac12\). That is the claim to make, and it is falsifiable
as stated.

A structural aside worth keeping next to this section: for \(q>0\) the identity \(e_q\) lies *inside*
\((0,\infty)\) and \(((0,\infty),A_q)\) is a group; at \(q=0\) it reaches the boundary and the structure
degenerates to the semigroup \(((0,\infty),+)\). See the domain-limitation paragraph of §0.

---

# Part IX — A structural fork at exponentiation

## 30. Fully transported field multiplication

Given the deformed addition \(A_q\), one can preserve the entire field structure by transporting ordinary multiplication through the same coordinate map:

\[
\boxed{
B_q(a,b)
=
\Phi_q^{-1}
\left(
\Phi_q(a)\Phi_q(b)
\right).
}
\]

At \(q=0\),

\[
B_0(a,b)=ab.
\]

At \(q=1\),

\[
\boxed{
B_1(a,b)=e^{\ln a\ln b}.
}
\]

This remains associative and commutative.

[KNOWN]

This endpoint is Bennett's commutative third-grade operation and also the geometric multiplication of non-Newtonian arithmetic.

---

## 31. Hyperoperation scalar action

The hyperoperation recursion instead gives

\[
M_q(a,b)=\Phi_q^{-1}(b\Phi_q(a)).
\]

At \(q=0\),

\[
M_0(a,b)=ab.
\]

At \(q=1\),

\[
M_1(a,b)=a^b.
\]

Thus

\[
B_0=M_0,
\]

but

\[
B_1\ne M_1
\]

generically.

---

## 32. Exponentiation boundary interpretation

This suggests the structural statement:

> Multiplication is the rank at which internal field multiplication and external scalar/iteration action still coincide. Moving upward causes them to separate; exponentiation is the scalar-action branch, while Bennett/geometric multiplication is the field-preserving branch.

[NEW SYNTHESIS / POTENTIALLY NOVEL INTERPRETATION]

Bennett's hierarchy is classical niche mathematics.

Non-Newtonian arithmetic is established.

The interpretation of their divergence from the Goodstein branch as the structural reason exponentiation loses commutativity appears not to be standard terminology in the sources found.

---

## 33. Exponent laws as scalar-action laws

In logarithmic coordinates, multiplication acts as vector addition and exponentiation acts as scalar multiplication.

Hence

\[
a^{b+c}=a^ba^c
\]

is simply additivity of scalar action,

and

\[
(a^b)^c=a^{bc}
\]

is scalar composition.

This explains why certain exponent laws look like shifted field laws while full associativity and commutativity disappear.

---

# Part X — Toward tetration: iterating \(M_q\)

## 34. Generator map for the next operation

For fixed \(q\) and base \(a\), define

\[
\boxed{
f_{q,a}(y)=M_q(a,y)
=
\Phi_q^{-1}(y\Phi_q(a)).
}
\]

At \(q=0\),

\[
f_{0,a}(y)=ay.
\]

At \(q=1\),

\[
f_{1,a}(y)=a^y.
\]

Define the next operation formally by fractional iteration:

\[
\boxed{
T_q(a,h)=f_{q,a}^{\circ h}(1).
}
\]

Then

\[
T_0(a,h)=a^h,
\]

while

\[
T_1(a,h)={}^ha
\]

for a suitable continuous tetration branch.

---

# Part XI — Fixed points and generalized tetration thresholds

## 35. Fixed-point equation

A fixed point \(L\) satisfies

\[
f_{q,a}(L)=L.
\]

Applying \(\Phi_q\),

\[
\Phi_q(L)=L\Phi_q(a).
\]

With \(\alpha=(1-q)/q\), this becomes

\[
\boxed{
\frac{\ln L}{L}
=
\alpha(a-1)+\ln a.
}
\]

Define

\[
C_q(a)=\alpha(a-1)+\ln a.
\]

Then

\[
\frac{\ln L}{L}=C_q(a).
\]

---

## 36. Lambert-W solution for the fixed point

Let \(u=\ln L\).

Then

\[
ue^{-u}=C.
\]

Equivalently,

\[
(-u)e^{-u}=-C.
\]

Thus

\[
-u=W_k(-C),
\]

and

\[
\boxed{
L=e^{-W_k(-C)}
=-\frac{W_k(-C)}{C}
}
\]

when \(C\ne0\).

The branch index determines which fixed point is selected in the complex plane.

---

## 37. Upper real fixed-point boundary

The real function

\[
\frac{\ln L}{L}
\]

has maximum \(1/e\) at \(L=e\).

Therefore the upper real fixed-point boundary satisfies

\[
C_q(a)=\frac1e.
\]

Solving for \(a\) gives

\[
\boxed{
a_+(q)
=
\frac1\alpha
W\!\left(
\alpha e^{\alpha+1/e}
\right).
}
\]

As \(q\to1\), \(\alpha\to0\) and

\[
\boxed{a_+(1)=e^{1/e}.}
\]

This recovers the classical upper infinite-power-tower threshold.

[POTENTIALLY NOVEL CURVE FOR THIS DEFORMATION]

The endpoint threshold is classical.

No prior source was found for this particular \(q\)-deformed boundary.

---

## 38. Fixed-point multiplier

Differentiating

\[
f_{q,a}(y)=\Phi_q^{-1}(y\Phi_q(a))
\]

gives

\[
f'_{q,a}(y)
=
\frac{\Phi_q(a)}{\Phi_q'(f_{q,a}(y))}.
\]

At a fixed point \(L\),

\[
\lambda=f'_{q,a}(L)
=
\frac{\Phi_q(a)}{\Phi_q'(L)}.
\]

Using the fixed-point relation yields

\[
\boxed{
\lambda
=
\frac{(1-q)L+q\ln L}
{(1-q)L+q}.
}
\]

This multiplier organizes the local iteration dynamics.

---

## 39. Period-doubling boundary

The real period-doubling condition is

\[
\lambda=-1.
\]

Substitution gives

\[
2(1-q)L+q(\ln L+1)=0.
\]

Equivalently,

\[
2\alpha L+\ln L+1=0.
\]

Solving with Lambert \(W\),

\[
\boxed{
L_-(q)
=
\frac{W(2\alpha/e)}{2\alpha}.
}
\]

Then the corresponding base is found from the fixed-point equation:

\[
\boxed{
a_-(q)
=
\frac1\alpha
W\!\left[
\alpha
\exp\left(
\alpha+
\frac{\ln L_-}{L_-}
\right)
\right].
}
\]

At \(q=1\),

\[
L_-(1)=1/e,
\]

and

\[
\boxed{a_-(1)=e^{-e}.}
\]

Thus the classical lower tetration threshold appears as the endpoint of a continuous bifurcation curve.

[POTENTIALLY NOVEL CURVE FOR THIS DEFORMATION]

---

# Part XII — Continuous iteration by Schröder / Koenigs theory

## 40. Positive multiplier regime

When a fixed point \(L\) is attracting with

\[
0<\lambda<1,
\]

Koenigs linearization seeks \(\psi\) satisfying

\[
\boxed{
\psi(f(y))=\lambda\psi(y),
}
\]

with

\[
\psi(L)=0,
\quad
\psi'(L)=1.
\]

Then

\[
f^{\circ h}(y)
=
\psi^{-1}
\left(
\lambda^h\psi(y)
\right).
\]

[KNOWN]

This is standard fractional-iteration machinery.

---

## 41. Local series obtained for the deformed map

Write

\[
y=L+x.
\]

Normalize

\[
\psi(L+x)
=x+c_2x^2+c_3x^3+\cdots.
\]

For the present \(f_{q,a}\), the calculation produced

\[
\boxed{
c_2
=
\frac{\lambda}
{2L(1-\ln L)}
}
\]

and

\[
\boxed{
c_3
=
\frac{
\lambda^2(1+2\ln L)
}
{6L^2(1-\ln L)^2(1+\lambda)}.
}
\]

The inverse series begins

\[
\psi^{-1}(w)
=
L+w
-
\frac{\lambda}{2L(1-\ln L)}w^2
+\cdots.
\]

[DERIVED]

The denominators become singular precisely near the parabolic and period-doubling resonances.

---

## 42. Root-of-unity resonance

For a general Schröder expansion, coefficients typically involve denominators

\[
\lambda-\lambda^n
=
\lambda(1-\lambda^{n-1}).
\]

Resonance occurs when

\[
\lambda^{n-1}=1.
\]

The real cases \(\lambda=1\) and \(\lambda=-1\) correspond to major dynamical transitions.

[KNOWN DYNAMICAL PRINCIPLE]

Its role in this deformed-rank phase diagram is specific to the present construction.

---

# Part XIII — Negative multipliers and mandatory phase

## 43. Orientation reversal

When

\[
-1<\lambda<0,
\]

one-step iteration reverses local orientation.

A continuous one-dimensional real flow cannot have an orientation-reversing time-one map.

Therefore real scalar continuous iteration cannot remain both one-dimensional and flow-like across this regime.

The natural alternatives are:

- complex values;
- a two-dimensional real lift;
- or additional branch/phase state.

[KNOWN PRINCIPLE]

---

## 44. Complex phase factor

Write

\[
\lambda=-\rho,
\qquad
0<\rho<1.
\]

Then

\[
\lambda^h
=(-\rho)^h
=
\rho^h e^{i\pi h}
\]

on the principal branch.

Thus the fractional iterate in linearized coordinates is a shrinking rotation.

This gives a precise dynamical interpretation of the complex values that appear in low-base tetration.

---

# Part XIV — Low-base tetration and the period-two cycle

## 45. Classical low-base behavior

For ordinary exponentiation

\[
f_a(x)=a^x,
\]

there is a fixed-point stability transition at

\[
a=e^{-e}.
\]

For smaller positive bases, the fixed point is unstable and a stable 2-cycle appears.

[KNOWN]

---

## 46. Recent peer-reviewed / journal overlap

Corless, Jeffrey, and Joby published “Two-cycles in the Infinite Exponential Tower” in Maple Transactions, Vol. 3 No. 4, published January 2024.

They study stable two-cycles in exponential towers using Lambert \(W\), parametric solutions, and dynamical-systems methods.

DOI:

https://doi.org/10.5206/mt.v3i4.17247

[IMPORTANT CORRECTION]

Therefore the general claim “we discovered Lambert-W structure in tetration 2-cycles” is not novel.

---

## 47. Two-cycle equations

Let

\[
p\leftrightarrow r
\]

under

\[
f_a(x)=a^x.
\]

Then

\[
r=a^p,
\]

\[
p=a^r.
\]

Taking logarithms gives

\[
\ln r=p\ln a,
\]

\[
\ln p=r\ln a.
\]

Hence

\[
\boxed{p\ln p=r\ln r.}
\]

This naturally involves the two real branches of Lambert \(W\).

[KNOWN / OVERLAPPING WITH CORLESS–JEFFREY–JOBY]

---

# Part XV — The 2007 cosine-squared antecedent

## 48. Exact prior mention

On August 31, 2007, in the Tetration Forum thread “Tetration below 1,” Andrew Robbins (“andydude”) wrote that manual polynomial solutions suggested

\[
{}^x b
\approx
\cos^2\left(\frac{\pi x}{2}\right)
\]

for \(0<b<1\) over a critical interval, describing the low-base behavior as substantially more sinusoidal than the behavior at larger bases.

The same thread discusses exponentially scaled sine-wave behavior and the possibility that complex values are the more natural resolution.

Source:

https://tetrationforum.org/showthread.php?tid=43

[REDISCOVERED]

Therefore the raw cosine-squared intuition is explicitly prior art.

---

## 49. Zero-base discrete orbit

Using the limiting/conventional integer behavior,

\[
{}^00=1,
\]

\[
{}^10=0,
\]

\[
{}^20=1,
\]

and so on.

Thus the discrete base-zero orbit is

\[
1,0,1,0,\ldots
\]

or a two-cycle

\[
1\leftrightarrow0.
\]

---

# Part XVI — Swap-matrix phase lift of zero tetration

## 50. Two-state swap operator

Represent the two phases with basis vectors and define

\[
P=
\begin{pmatrix}
0&1\\
1&0
\end{pmatrix}.
\]

Then

\[
P^2=I.
\]

The eigenvalues are

\[
+1,
\qquad
-1.
\]

Define projectors

\[
E_+=\frac{I+P}{2},
\]

\[
E_-=\frac{I-P}{2}.
\]

Then a principal fractional power is

\[
\boxed{
P^h=E_++e^{i\pi h}E_-.
}
\]

[KNOWN MATRIX-FUNCTION MECHANISM]

Fractional matrix powers and roots of unity are standard.

The use as a minimal lift of the limiting zero-tetration cycle is the project-specific synthesis.

---

## 51. Complex zero-tetration phase state

Starting from the high-state basis vector gives a first component

\[
\boxed{
\widetilde T_0(h)
=
\frac{1+e^{i\pi h}}2.
}
\]

This is the natural complex phase lift of the two-cycle under the principal, minimal-winding branch.

[POTENTIALLY NOVEL DERIVATION / NEW SYNTHESIS]

The ingredients are classical and the cosine approximation is prior art.

The exact swap-matrix-to-complex-lift derivation was not located in the targeted tetration literature.

---

## 52. Recovery of cosine-squared

Euler's formula gives

\[
e^{i\theta}=\cos\theta+i\sin\theta.
\]

Therefore

\[
\operatorname{Re}\widetilde T_0(h)
=
\frac{1+\cos(\pi h)}2
=
\cos^2\left(\frac{\pi h}{2}\right).
\]

Even more strongly,

\[
\left|\widetilde T_0(h)\right|^2
=
\cos^2\left(\frac{\pi h}{2}\right).
\]

Thus

\[
\boxed{
\operatorname{Re}\widetilde T_0(h)
=
|\widetilde T_0(h)|^2
=
\cos^2\left(\frac{\pi h}{2}\right).
}
\]

This gives the real formula two simultaneous interpretations:

1. real projection of phase;
2. squared magnitude of phase amplitude.

---

## 53. Group-homomorphism normalization

Define

\[
Z(h)=2\widetilde T_0(h)-1.
\]

Then

\[
\boxed{Z(h)=e^{i\pi h}.}
\]

Hence

\[
Z(h+k)=Z(h)Z(k).
\]

So the lifted phase is a continuous homomorphism

\[
(\mathbb R,+)\to U(1).
\]

The condition

\[
Z(1)=-1
\]

allows odd winding frequencies

\[
(2k+1)\pi.
\]

The minimal-winding choice is \(\pi\).

This yields a principled selection criterion for the fundamental cosine mode.

---

## 54. First-order complex versus second-order real dynamics

The lifted state obeys

\[
Z'=i\pi Z.
\]

The projected real observable obeys

\[
T''+\pi^2\left(T-\frac12\right)=0.
\]

Thus eliminating phase converts first-order complex dynamics into second-order real dynamics.

This illustrates the broader framework principle:

> losing hidden state often increases the apparent differential order of the observable dynamics.

---

# Part XVII — General cycles and roots of unity

## 55. Minimal lift of a two-cycle \(p\leftrightarrow r\)

Let

\[
m=\frac{p+r}{2},
\]

\[
d=\frac{p-r}{2}.
\]

The minimal harmonic phase lift is

\[
\widetilde C(h)=m+d e^{i\pi h}.
\]

Its real projection is

\[
C(h)=m+d\cos(\pi h).
\]

Equivalently,

\[
\boxed{
C(h)
=
r+(p-r)
\cos^2\left(\frac{\pi h}{2}\right).
}
\]

Therefore cosine-squared is the normalized scalar phase coordinate of a minimal two-cycle lift.

---

## 56. Extension to an \(m\)-cycle

An \(m\)-cycle is represented by a cyclic permutation matrix \(P_m\).

Its eigenvalues are

\[
\omega_k=e^{2\pi ik/m}.
\]

Fractional powers give

\[
\omega_k^h=e^{2\pi ikh/m}.
\]

Thus continuous interpolation of a discrete cycle naturally becomes a Fourier/root-of-unity phase system.

[KNOWN LINEAR ALGEBRA]

[NEW SYNTHESIS FOR HYPEROPERATION STATE LIFTS]

---

# Part XVIII — Generalized cycle branches inside Construction A

## 57. Two-cycle branch equation

For

\[
f_{q,a}(y)=\Phi_q^{-1}(y\Phi_q(a)),
\]

suppose

\[
p\leftrightarrow r.
\]

Then

\[
\Phi_q(r)=p\Phi_q(a),
\]

\[
\Phi_q(p)=r\Phi_q(a).
\]

Therefore

\[
\boxed{
p\Phi_q(p)=r\Phi_q(r).}
\]

Define

\[
\boxed{
G_q(x)=x\Phi_q(x)
=(1-q)x^2+q x\ln x.
}
\]

The cycle values are two branches of

\[
G_q^{-1}(C).
\]

At \(q=1\),

\[
G_1(x)=x\ln x,
\]

which reduces to Lambert-W branch structure.

---

## 58. Branch birth and period doubling coincide

Differentiate:

\[
G_q'(x)
=
2(1-q)x+q(\ln x+1).
\]

The inverse develops a turning point when

\[
G_q'(x)=0.
\]

But this is exactly the period-doubling equation obtained from

\[
\lambda=-1.
\]

Thus in Construction A:

\[
\boxed{
\text{period doubling}
\Longleftrightarrow
\text{two real inverse branches of }G_q
}
\]

at the local threshold.

[REMARK — general for conjugated scalings, not specific to \(\Phi_q\)]

**Downgraded 2026-08-25** (`review_2026-08-25.md` §4f). The coincidence is not a property of the
linear path. For *any* map of the conjugated-scaling form \(f=\Phi^{-1}(c\,\Phi(\cdot))\) one has

\[
\lambda=f'(L)=\frac{\Phi(L)}{L\,\Phi'(L)}
\]

at a fixed point \(L\), so

\[
\lambda=-1
\iff
\Phi(L)+L\Phi'(L)=0
\iff
\bigl(x\Phi(x)\bigr)'(L)=0,
\]

and \((x\Phi(x))'\) is exactly the derivative whose vanishing creates a second real inverse branch
of \(G=x\Phi(x)\). The identity therefore holds for every generator, not only for
\(\Phi_q=(1-q)x+q\ln x\); \(G_q'\) above is just this general statement written out for the linear
path. It remains a clean and useful remark — it explains *why* the branch structure and the
bifurcation structure track each other, and it is what makes the \(a_\pm(q)\) surfaces of §37–§39
computable — but it must not be presented as a structural identity peculiar to this family.

---

# Part XIX — Lambert W and higher inverse families

## 59. Ordinary super-root and Lambert W

The square super-root solves

\[
x^x=y.
\]

Set

\[
u=\ln x.
\]

Then

\[
ue^u=\ln y.
\]

Hence

\[
\boxed{
x=e^{W(\ln y)}.}
\]

[KNOWN]

---

## 60. Higher super-root inverse functions are not new

Earlier in the conversation we suggested a hierarchy of inverses of functions such as

\[
x e^{x e^x},
\]

\[
x e^{x e^{x e^x}},
\]

and so on.

A deeper literature pass found substantial prior work.

I. N. Galidakis developed generalized **hyper-Lambert functions** in peer-reviewed papers, including:

- “On solving the p-th complex auxiliary equation \(f^{(p)}(z)=z\),” Complex Variables 50 (2005);
- “On some applications of the generalized hyper-Lambert functions,” Complex Variables and Elliptic Equations 52(12), 1101–1119 (2007).

DOI for the 2007 paper:

https://doi.org/10.1080/17476930701589563

A later Tetration Forum manuscript “Wexzal_Superroot” also explicitly constructs generalized Lambert-like inverses for higher super-roots by formal series reversion.

[IMPORTANT CORRECTION]

Therefore the broad claim that higher nested Lambert inverses arise naturally from super-roots is **known**.

---

## 61. Generalized Lambert W is a large existing field

Mező and Baricz developed generalized Lambert functions in peer-reviewed work:

I. Mező and Á. Baricz,
“On the generalization of the Lambert W function,”
Transactions of the American Mathematical Society 369(11), 7917–7934 (2017).

DOI:

https://doi.org/10.1090/TRAN/6911

Mező's 2022 book surveys classical and generalized Lambert functions.

Thus any nomenclature such as “hyper-Lambert” or “generalized W” must be checked carefully before introducing new symbols.

---

# Part XX — Fold as a recursive constructor

## 62. Finite fold

For an associative binary operation \(A\), define

\[
\operatorname{Fold}_A(a_1,\ldots,a_n)
=
A(\cdots A(A(a_1,a_2),a_3),\ldots,a_n).
\]

Addition gives finite sums.

Multiplication gives finite products.

Exponentiation requires an orientation choice because it is not associative.

Thus tree structure becomes data above multiplication.

---

## 63. Factorial as changing-input multiplicative fold

Factorial is

\[
\boxed{
n!=\prod_{k=1}^n k.
}
\]

Equivalently,

\[
F(0)=1,
\]

\[
F(n+1)=(n+1)F(n).
\]

This is sequence-fed recursion rather than fixed-input recursion.

[KNOWN]

---

# Part XXI — Deformed factorial

## 64. Rank-fold factorial

Define

\[
\boxed{
\mathfrak F_q(n)
=
\operatorname{Fold}_{A_q}(1,2,\ldots,n).
}
\]

Since \(A_q\) linearizes under \(\Phi_q\),

\[
\Phi_q(\mathfrak F_q(n))
=
\sum_{k=1}^n\Phi_q(k).
\]

Therefore

\[
\boxed{
\Phi_q(\mathfrak F_q(n))
=
(1-q)\frac{n(n+1)}2
+q\ln(n!).
}
\]

At \(q=0\),

\[
\boxed{\mathfrak F_0(n)=\frac{n(n+1)}2}
\]

is the triangular number.

At \(q=1\),

\[
\boxed{\mathfrak F_1(n)=n!.}
\]

Thus Construction A continuously deforms triangular numbers into factorials.

[POTENTIALLY NOVEL SPECIFIC DEFORMATION]

No exact prior formula was found in the targeted pass.

---

## 65. Lambert-W closed form

Using \(\Phi_q^{-1}\),

\[
\boxed{
\mathfrak F_q(n)
=
\frac1\alpha
W\!\left(
\alpha n!\,
e^{\alpha n(n+1)/2}
\right).
}
\]

At \(q=1/2\),

\[
\boxed{
\mathfrak F_{1/2}(n)
=
W\!\left(
n!e^{n(n+1)/2}
\right).
}
\]

The point \(n=3\) is rank-degenerate because

\[
1+2+3=1\cdot2\cdot3=6.
\]

Hence

\[
\mathfrak F_q(3)=6
\]

for every \(q\).

---

# Part XXII — Gamma and canonical continuation

## 66. Gamma as continuous factorial

The Gamma function satisfies

\[
\Gamma(x+1)=x\Gamma(x),
\]

and

\[
\Gamma(n+1)=n!.
\]

[KNOWN]

The recurrence alone does not uniquely select Gamma.

The Bohr–Mollerup theorem supplies an additional log-convexity condition that selects the canonical positive extension.

This is an important analogy for fractional operation rank:

> discrete recursive data generally do not determine a unique continuous continuation; extra structure is necessary.

---

## 67. Continuous rank-fold factorial

A natural real-argument continuation inside Construction A is

\[
\boxed{
\mathfrak F_q(x)
=
\Phi_q^{-1}
\left[
(1-q)\frac{x(x+1)}2
+q\ln\Gamma(x+1)
\right].
}
\]

This obeys the deformed factorial recurrence

\[
\boxed{
\mathfrak F_q(x+1)
=
A_q(\mathfrak F_q(x),x+1).
}
\]

This formula depends on Gamma as the chosen continuous extension.

---

# Part XXIII — Infinite sums and products as one deformed fold

## 68. Infinite fold

Define finite partial \(A_q\)-folds by

\[
S_N^{(q)}
=
\operatorname{Fold}_{A_q}(a_1,\ldots,a_N).
\]

Then

\[
\Phi_q(S_N^{(q)})
=
\sum_{k=1}^N\Phi_q(a_k).
\]

Hence define an infinite generalized fold by

\[
\boxed{
\bigoplus_{q,k=1}^{\infty}a_k
=
\Phi_q^{-1}
\left(
\sum_{k=1}^{\infty}\Phi_q(a_k)
\right)
}
\]

whenever the transformed series converges appropriately.

At \(q=0\), this is an ordinary infinite sum.

At \(q=1\), this is an ordinary infinite product.

[KNOWN GENERAL TRANSPORT IDEA]

[NEW SYNTHESIS WITH THE HYPEROPERATION DEFORMATION]

---

## 69. Moving convergence identity

For ordinary sums, a necessary term condition is

\[
a_n\to0.
\]

For nonzero infinite products, a necessary term condition is

\[
a_n\to1.
\]

In Construction A, both become

\[
\Phi_q(a_n)\to0,
\]

so

\[
\boxed{a_n\to e_q.}
\]

Thus the convergence identity moves continuously

\[
0\to\Omega\to1.
\]

This is a clean unification of the term tests for sums and products.

---

# Part XXIV — Reconstructing the exponential internally

## 70. Exponential series

Once factorial and infinite summation are available, define

\[
\boxed{
E(x)=
\sum_{n=0}^{\infty}
\frac{x^n}{n!}.
}
\]

The Cauchy product plus the binomial theorem gives

\[
\boxed{E(x+y)=E(x)E(y).}
\]

Define

\[
\boxed{e=E(1).}
\]

Then \(E\) is the natural exponential.

[KNOWN]

This eliminates a foundational circularity in Construction A: \(e\) and \(\ln\) can be reconstructed before they are used as coordinates.

---

## 71. Logarithm from inversion

Define

\[
L=E^{-1}
\]

on the positive reals.

Then

\[
\boxed{L(xy)=L(x)+L(y).}
\]

This recovers the natural logarithm.

---

# Part XXV — Constructing \(i\), \(\pi\), and trigonometry

## 72. Imaginary unit

After inverse operations and exponentiation are available,

\[
-1=0-1,
\]

and one may define

\[
\boxed{i=(-1)^{1/2}}
\]

with a branch convention.

Complex numbers become necessary naturally when inverse closure or fractional iteration crosses orientation-reversing regions.

---

## 73. Trigonometry from zero-tetration phase

If the regularized base-zero phase is

\[
\widetilde T_0(h)=\frac{1+e^{i\pi h}}2,
\]

then the normalized real observable is

\[
2\operatorname{Re}\widetilde T_0(h)-1
=
\cos(\pi h).
\]

Thus zero-tetration height acts naturally in half-turn units.

The constant \(\pi\) converts these half-turn units to radian phase.

---

## 74. Independent constructions of \(\pi\)

The framework can reconstruct \(\pi\) independently through classical operation-and-limit constructions such as the Wallis product:

\[
\frac\pi2
=
\prod_{n=1}^{\infty}
\frac{(2n)^2}{(2n-1)(2n+1)}.
\]

It can also reconstruct \(\pi\) from the complex exponential as the smallest positive \(p\) satisfying

\[
e^{ip}=-1.
\]

A future consistency test should prove that the phase constant selected by the zero-tetration lift agrees with these independent constructions.

---

# Part XXVI — Calculus reconstructed from difference and fold

## 75. Ordinary derivative

Define

\[
\boxed{
Df(x)
=
\lim_{n\to\infty}
 n\left[
f\left(x+\frac1n\right)-f(x)
\right].
}
\]

This uses only arithmetic operations and limits at every finite stage.

[KNOWN]

---

## 76. Ordinary integral

Define a Riemann integral by the continuum limit of weighted additive folds:

\[
\boxed{
\int_a^b f(x)\,dx
=
\lim
\sum_k f(\xi_k)\Delta x_k.
}
\]

Thus integration is naturally

1. scalar action by interval width;
2. fold under addition;
3. continuum limit.

---

# Part XXVII — Hierarchy-adapted calculus

### Provenance note for the whole Part (added 2026-08-25)

[REDISCOVERED PROGRAM — NEW PATH]

**This program is not new; only the path is.** Deriving a whole deformed calculus — deformed sum,
difference, product, quotient, power, derivative, integral, chain rules and a fundamental theorem,
all generated from a deformed logarithm — was carried out by **E. P. Borges**, *"A possible
deformed algebra and calculus inspired in nonextensive thermostatistics"*, Physica A **340**
(2004) 95–101, using the power-law path \(\ln_q x=(x^{1-q}-1)/(1-q)\); and independently and
near-simultaneously by **Nivanen, Le Méhauté and Wang**, Rep. Math. Phys. **52** (2003) 437–444.
Kaniadakis' \(\kappa\)-calculus is a third instance. What follows in §77–§80 is **the same program
on the linear path** (`literature/deformed_arithmetic_prior_art.md` §4). This concession must be
made explicitly in any write-up; a referee will otherwise make it first.

Three differences are real and should be stated alongside the concession:

1. **Endpoints.** Borges' \(q\)-sum is \(x\oplus_qy=x+y+(1-q)xy\) and his \(q\)-product interpolates
   \(a+b-1\) at the low end; Construction A has the endpoints **exactly** \(a+b\) and \(ab\). That
   difference is the constant \((1-q)\) of §15, and it is what makes a non-trivial invariant locus
   possible at all (endpoint-obstruction lemma, §97).
2. **The identity moves.** Borges' and Kaniadakis' number-level constructions keep \(\ln_q(1)=0\)
   and hence identity \(1\) for all \(q\); here the identity travels \(0\to\Omega\to1\) (§29).
3. **The derivative is a different operator.** Borges' \(q\)-derivative deforms the *difference
   quotient*, \(D_{(q)}f=[1+(1-q)x]f'\); the \(D_q\) of §78 **conjugates the whole derivative**,
   \(D_qf=\Phi_q^{-1}\bigl((\Phi_q\circ f)'\bigr)\). These are genuinely different operators, and only
   the latter has \(e^{f'/f}\) as its \(q=1\) endpoint. Note also that neither is Jackson's dilation
   \(q\)-derivative (Abe 1997): there are **three** unrelated "\(q\)-derivatives" in the literature and
   the one used here is none of the two standard ones. Say which you mean.

## 77. Deformed subtraction

Define

\[
\boxed{
a\ominus_q b
=
\Phi_q^{-1}
\left(
\Phi_q(a)-\Phi_q(b)
\right).
}
\]

At \(q=0\),

\[
a\ominus_0b=a-b.
\]

At \(q=1\),

\[
a\ominus_1b=a/b.
\]

---

## 78. Rank-deformed derivative

Define

\[
\boxed{
D_qf(x)
=
\lim_{n\to\infty}
M_q\left(
 f(x+1/n)\ominus_q f(x),
n
\right).
}
\]

Applying \(\Phi_q\) gives

\[
\boxed{
D_qf(x)
=
\Phi_q^{-1}
\left(
\frac{d}{dx}\Phi_q(f(x))
\right).
}
\]

At \(q=0\),

\[
D_0f=f'.
\]

At \(q=1\),

\[
\boxed{
D_1f=e^{f'/f}.
}
\]

This endpoint is the established multiplicative/geometric derivative.

[KNOWN ENDPOINT]

[NEW SYNTHESIS AS HYPEROPERATION-ADAPTED PATH — see the Part XXVII provenance note: the program
is Borges 2004, the path and the conjugated (rather than difference-quotient) form of \(D_q\) are
what differ]

---

## 79. Deformed integral

Define

\[
\boxed{
\mathcal I_q[f;a,b]
=
\Phi_q^{-1}
\left(
\int_a^b\Phi_q(f(x))\,dx
\right).
}
\]

At \(q=0\), this is ordinary integration.

At \(q=1\),

\[
\boxed{
\mathcal I_1[f;a,b]
=
\exp\left(
\int_a^b\ln f(x)\,dx
\right),
}
\]

which is the geometric product integral.

[KNOWN ENDPOINT]

---

## 80. Fundamental theorem

By construction,

\[
\boxed{D_q\mathcal I_q f=f}
\]

up to the expected normalization/initial-value choice.

Conversely,

\[
\boxed{
\mathcal I_q[D_qf;a,b]
=
f(b)\ominus_qf(a).
}
\]

At \(q=0\), this becomes

\[
f(b)-f(a).
\]

At \(q=1\), it becomes

\[
\frac{f(b)}{f(a)}.
\]

---

# Part XXVIII — Fully transported field calculus

## 81. Non-Newtonian arithmetic overlap

Grossman and Katz developed non-Newtonian calculus beginning in the late 1960s and published their general theory in 1972.

Given a generator \(\alpha\), one transports addition, subtraction, multiplication, and division through the coordinate map.

Modern papers describe the resulting \(\alpha\)-arithmetic as a complete ordered field isomorphic to the ordinary real field.

[KNOWN]

This strongly overlaps with the field-preserving \(B_q\) branch of the present framework.

---

## 82. Bigeometric derivative

If both input and output coordinates are transported, define

\[
\boxed{
\widehat D_qf(x)
=
\Phi_q^{-1}
\left(
\frac{d\Phi_q(f(x))}
{d\Phi_q(x)}
\right).
}
\]

At \(q=1\),

\[
\boxed{
\widehat D_1f
=e^{x f'/f},
}
\]

which is the bigeometric derivative.

[KNOWN]

Therefore the calculus endpoint itself is not novel.

---

# Part XXIX — What the final research pass changed

## 83. Major novelty corrections

The extra literature pass materially changed several earlier assessments.

### Correction A — fractional operation rank

Not novel.

Rubtsov/Romerio, Tetration Forum researchers, Crespo–Montáns, Urban, and others have all studied noninteger operation rank.

### Correction B — rank-raising operator iteration

Not novel.

Trappmann, Nixon, and MphLee explicitly discuss reducing noninteger rank to fractional iteration of an operator that raises operation rank.

### Correction C — addition-to-multiplication interpolation by conjugacy

Not novel in general.

Urban constructed an explicit smooth interpolation using fractional exponential iterates.

Aczél-type associative representations and non-Newtonian arithmetic are much older.

### Correction D — cosine-squared low-base tetration

Not novel.

The exact shape \(\cos^2(\pi x/2)\) appears in a 2007 Tetration Forum post as an approximation in the low-base region.

### Correction E — complex phase for low-base tetration

Not novel as a broad idea.

The same 2007 discussion explicitly leans toward complex-valued solutions to encode behavior below 1.

### Correction F — higher Lambert inverses / hyper-Lambert functions

Not novel.

Galidakis developed peer-reviewed generalized hyper-Lambert functions by 2007, and other generalized Lambert families are now well established.

### Correction G — Lambert-W structure in tetration 2-cycles

Not novel.

Corless, Jeffrey, and Joby published a dedicated paper on 2-cycles and Lambert \(W\) in 2024.

### Correction H — generalized calculus endpoints

Not novel.

Multiplicative, geometric, bigeometric, and non-Newtonian calculi are established theories.

---

# Part XXX — 2026 preprints with broad philosophical overlap

## 84. Shifa Liu: Operational Mathematics

Cambridge Open Engage contains several 2026 working papers by Shifa Liu.

These are explicitly marked as not peer-reviewed by Cambridge University Press.

Relevant examples include:

### Operational Mathematics of Differentiation and Integration

Posted April 28, 2026.

The abstract describes extending operation repetition counts from naturals to integers, rationals, reals, and complex numbers and applying Abel/Schröder-like ideas to differentiation and integration.

URL:

https://www.cambridge.org/engage/coe/article-details/69e7a43c4770e67d92266fc9

### Meta-Operational Mathematics: From Iteration of Operations to Operations on Operations

Posted April 14, 2026.

The abstract treats operations themselves as mathematical objects and introduces meta-operations including composition, exponentiation, differentiation, integration, infinite sums, and infinite compositions.

URL:

https://client.prod.orp.cambridge.org/engage/coe/article-details/69d676b4810b9dcc82f683fa

### Operational Mathematics of Geometric Transformations

Posted May 20, 2026.

The abstract extends iteration counts of plane transformations into real and complex domains using Schröder, Abel, and matrix logarithm/exponential methods.

[CURRENT PREPRINT OVERLAP]

These works substantially weaken any claim to novelty of the grand philosophical framing “operation count is a continuous variable.”

They do not, based on the material reviewed, duplicate the specific \(\Phi_q\), rank-inverse, or deformed tetration bifurcation formulas developed here.

---

# Part XXXI — Other niche corners discovered

## 85. Bennett's commutative hyperoperations

Albert A. Bennett's 1915 “Note on an Operation of the Third Grade” constructs a commutative hierarchy generated through repeated logarithmic/exponential conjugation.

The third operation is

\[
\boxed{
e^{\ln a\ln b}=a^{\ln b}=b^{\ln a}.
}
\]

It is associative, commutative, and distributes over multiplication.

An AMS feature column from 2022 gives an accessible modern discussion.

This is extremely relevant to the field/scalar-action split.

---

## 86. Hyperoperations in exponential fields

A 2020 paper titled “Hyperoperations in exponential fields” studies commutative hyperoperations generated from exponential/logarithmic structure in abstract exponential fields.

This is adjacent to the field-preserving branch and should be included in a serious future literature review.

---

## 87. Holomorphic semi-operators / Bennett interpolation

A 2022 Tetration Forum thread on “Holomorphic semi operators, using the beta method” discusses continuous spectra of homomorphic abelian groups extending Bennett's operations and connects them to superfunctions of the exponential.

This is niche but close to the “continuous field branch” of the present project.

---

## 88. Zeration / negative ranks

Rubtsov and Romerio developed “zeration” as an alternative continuation below addition.

MphLee's reference survey emphasizes that negative ranks are controversial and depend strongly on the chosen rank-zero convention.

A 2025 Tetration Forum thread “Zeration and Deltation” even discusses introducing a new unit for certain fractional inverse-rank questions.

This reinforces the project's conclusion that negative rank should not be assigned casually before the inverse coordinate and the rank-raising recursion are separated.

---

## 89. Operational Depth preprint

A recent non-peer-reviewed work titled “Operational Depth: A Unified Iterative-Reductive Framework for Fundamental Arithmetic” describes generative and reductive depths of arithmetic operations.

Its focus is more computational/pedagogical than analytic continuous-rank theory, but it overlaps philosophically with the idea of organizing direct operations and inverses around an operational hierarchy.

This should be acknowledged if the project later adopts “depth” language.

---

# Part XXXII — Current novelty map after the final pass

## 90. High-confidence known material

The following should be treated as established or clearly anticipated:

- Ackermann/Goodstein hyperoperation recursion;
- fractional operation rank as a research problem;
- zeration and negative-rank debates;
- rank-raising operator / meta-superfunction concepts;
- addition-to-multiplication interpolation through functional conjugacy;
- Aczél representation of associative continuous operations;
- non-Newtonian / generator arithmetic;
- multiplicative and bigeometric calculus;
- Bennett commutative hyperoperations;
- Lambert \(W\) for square super-root;
- generalized/hyper-Lambert functions;
- low-base tetration sinusoidal intuition;
- complex-valued low-base tetration intuition;
- Lambert-W analysis of exponential-tower fixed points and 2-cycles;
- Schröder / Abel / Koenigs continuous iteration;
- Gamma as canonical factorial continuation under extra axioms.

---

## 91. Strongest potentially novel pieces

The best current candidates are narrower.

**Revised 2026-08-25.** The list below was reordered after the review, the two theorem
write-ups, and the prior-art pass. Two results are now the headline; the older candidates are
retained but several are narrowed, and one is demoted.

### Headline result I — Characterization: the invariant \(2[r]2=4\) *selects* Construction A

If \(\Phi\) is real-analytic on \((0,\infty)\) and the induced operations preserve the degeneracy
locus on **both** the first strip (\((a-1)(b-1)=1\)) and the second strip (\(a^b=ab\)), then
\(\Phi(x)=Ax+B\ln x\); for a family with \(\Phi_0=\mathrm{id}\), \(\Phi_1=\ln\) this is exactly
the Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\) (a reparametrization of Construction A exactly when \(q(t)\) is continuous and injective — Remark 4.3). Theorem 4 / Corollary 4.2 of
`theorems/characterization.md`.

Its sharpness statements are part of the claim and must travel with it: one strip alone is
**not** enough for \(C^\infty\) generators (explicit strictly-increasing counterexample), nor for
generators real-analytic on \(\{\operatorname{Re}x>1\}\) (solution space in linear bijection with
\(\ell^\infty\)); the second-strip equation alone is solved completely and is very far from enough
(\(\Phi(x)=\ln x\cdot h(x/\ln x)\), \(h\) arbitrary). The one-strip question with real-analyticity on
all of \((0,\infty)\) is **open**.

This converts the user's old \(2[r]2=4\) observation from a curiosity Construction A happens to
preserve into the axiom that picks it out. [PROVED]

### Headline result II — No-go: no generator-strip architecture is a rank flow

If a generator-strip rank curve is differentiable at multiplication, its tangent there vanishes
identically (Theorem 1, `theorems/no_go.md`); a flow orbit is differentiable everywhere and,
under an Osgood condition, stationary only at equilibria, while \(H_2\) is not an equilibrium since
\(\mathcal S_1(H_2)=H_3\). Hence Construction A — and every conjugacy-strip construction — cannot
be the restriction of a global rank flow (Theorem 2). This is the correct disposal of the §100
hope, and it comes with a named, attackable hypothesis: the **scalar-action axiom** for the
second-strip continuation (see §27). [PROVED]

### Candidate 1 — Construction A itself

\[
\Phi_q(x)=(1-q)x+q\ln x,
\]

\[
A_q(a,b)=\Phi_q^{-1}(\Phi_q(a)+\Phi_q(b)),
\]

\[
M_q(a,b)=\Phi_q^{-1}(b\Phi_q(a)).
\]

**Narrowed 2026-08-25** (`review_2026-08-25.md` §4a; `literature/deformed_arithmetic_prior_art.md`
§4). The claim is *not* "one parameter gives both strips" — that is automatic for any generator
path (§19) — nor the conjugacy representation (§16), nor deformed arithmetic in general (Tsallis,
Borges, Nivanen et al., Kaniadakis, Naudts, Burgin–Czachor). The defensible claim is exactly:

> the **linear** generator path \(\Phi_q=(1-q)x+q\ln x\), which appears to be unoccupied in both the
> nonextensive and the hyperoperation literatures, and which is the only path found that has
> **exact endpoints \(a+b\) and \(ab\) *and* a closed-form inverse generator simultaneously** —
> \(A_q(a,b)=\alpha^{-1}W(\alpha ab\,e^{\alpha(a+b)})\), \(A_{1/2}(a,b)=W(ab\,e^{a+b})\), equivalently a
> rescaled Wright \(\omega\).

The nonextensive families have elementary inverse generators but the wrong low endpoint
(\(a+b-1\)); Urban and Nixon have the right endpoints but no closed form and no canonical scheme.
State it in that comparative form, with the exact Naudts placement of §15 attached.

### Candidate 2 — Explicit first-strip and second-strip rank inverse

\[
q=
\frac{a+b-n}{a+b-n+\ln(n/ab)},
\]

and

\[
q=
\frac{ab-n}{ab-n+\ln(n/a^b)}.
\]

No direct precedent was found.

### Candidate 3 — Rank spectra as a formal object

Treating

\[
\mathcal R(a,b;n)=\{r:H_r(a,b)=n\}
\]

as an operation-spectrum inverse, with rank-degenerate intervals such as \((2,2,4)\), appears potentially original as a systematic viewpoint.

**Narrowed 2026-08-25** (`review_2026-08-25.md` §4d). By itself \(\mathcal R\) is a *definition*, and
an interpolation-dependent one: only its integer part is canonical. It becomes a result only when
paired with §22.1 — for Construction A, \(\mathcal R(2,2;4)\supseteq[1,4]\), i.e. \(2[r]2=4\) on all
three strips — or with the characterization theorem, which makes that property a selection
principle. Claim the pairing, not the definition.

### Candidate 4 — Stationary multiplication theorem

Within the conjugacy/hyperoperation coupling, smooth matching forces multiplication to be stationary in rank modulo generator-scale gauge.

**Resolved 2026-08-25 — this is now Headline result II.** Proved as Theorem 1 of
`theorems/no_go.md` under explicit hypotheses (no Cauchy regularity needed; conditional on
differentiability at \(r=2\), which raw-\(q\) Construction A does not have), together with its
consequence Theorem 2 and the counterexample delimiting it. See §27.

### Candidate 5 — Deformed tetration bifurcation curves

The explicit \(a_-(q)\) and \(a_+(q)\) surfaces approach \(e^{-e}\) and \(e^{1/e}\) at the tetration endpoint.

No direct prior formula was found for this family.

### Candidate 6 — Field branch versus scalar-action branch

The interpretation

\[
B_q\quad\text{versus}\quad M_q
\]

as the precise fork that explains the structural boundary at exponentiation appears conceptually promising.

### Candidate 7 — Swap-matrix derivation of zero-tetration phase

**Demoted 2026-08-25 to an outlook remark** (`review_2026-08-25.md` §4e). Reasons, all of which a
referee would raise: \((1+e^{i\pi h})/2\) is just the principal fractional iterate of \(x\mapsto1-x\);
"\(\operatorname{Re}z=|z|^2\)" is just the statement that \(z\) lies on the circle
\(|z-\tfrac12|=\tfrac12\) — both are one-liners; the actual map \(0^x\) on the reals is
\(x\mapsto[x=0]\), not \(x\mapsto1-x\), so the swap-matrix lift is a formal object whose relation to
the true \(a\to0^+\) limit of the Corless–Jeffrey–Joby 2-cycles is *asserted, not derived*; and the
2007 forum thread (§48, §107) already contains both the \(\cos^2\) shape and the
complex-values suggestion. Keep it as a paragraph of outlook in Paper 1 (§94); do not build a
manuscript on it.

The cosine shape is prior art.

The potentially new part is the derivation

\[
1\leftrightarrow0
\to
P
\to
P^h
\to
\frac{1+e^{i\pi h}}2
\to
\cos^2\left(\frac{\pi h}{2}\right)
\]

with the equality of real projection and squared magnitude.

### Candidate 8 — Rank-deformed fold genealogy

The specific path

\[
\text{triangular numbers}
\to
\text{factorial}
\]

and

\[
\text{infinite sum}
\to
\text{infinite product}
\]

through the same \(\Phi_q\)-deformed arithmetic appears not to have been located elsewhere.

---

# Part XXXIII — What would constitute a publishable first paper

## 92. Keep the first paper narrow

A first paper should **not** claim a theory of all operations.

The broad framing is too crowded with prior work and too difficult to prove globally.

A defensible first manuscript could focus on Construction A.

**Restructured 2026-08-25** (card 4cec8ac5; `review_2026-08-25.md` §5–§6). The paper is now
organized around the two proved theorems rather than around the closed forms, and the phase-lift
material is demoted to outlook.

Provisional title:

> **A Lambert-W Deformation of Adjacent Arithmetic Hyperoperations**

Possible subtitle:

> Closed forms, a degeneracy characterization, and a no-go theorem for rank flows

The one-sentence pitch the paper has to earn:

> *There is essentially one conjugacy interpolation between addition and multiplication that keeps
> \(2[r]2=4\); here it is in closed form; and here is why it — and everything in its class — cannot
> be a rank flow.*

Two framing obligations, both non-negotiable:

- **State the domain limitation in the abstract-level summary**: everything lives on
  \((0,\infty)\), \(((0,\infty),A_q)\) is a group for \(q>0\) but only a semigroup at \(q=0\), and
  addition on \(\mathbb R\) is never recovered (§0).
- **State the scalar-action axiom up front** as the hypothesis carrying the no-go, and give the
  counterexample that shows it is load-bearing (§27).

---

## 93. Proposed theorem sequence

The sequence below is the 2026-08-25 restructuring. The older labels (Theorems A–H,
Propositions I–J) are retained inside the new sections so nothing is lost.

### §1 of the paper — Construction A and its closed forms

Content: the generator \(\Phi_q=(1-q)x+q\ln x\); its exact placement as an **un-normalized Naudts
\(\varphi\)-logarithm** with \(\varphi(t)=t/((1-q)t+q)\), shifted by the constant \((1-q)\) (§15); the
induced \(A_q\), \(M_q\); the Lambert-\(W\) / Wright-\(\omega\) inversion (§17), with \(\omega\) used wherever
branch continuity matters.

- **Theorem A — Associative interpolation.** Domain conditions under which \(A_q\) is a continuous
  associative commutative operation interpolating addition and multiplication on \((0,\infty)\).
- **Theorem B — Hyperoperation successor.** \(M_q(a,b+1)=A_q(a,M_q(a,b))\), endpoints \(ab\) and
  \(a^b\); with the explicit warning (§19) that this coupling is automatic for any generator path.
- **Theorem C — Lambert-W closed forms.** Explicit formulas for \(A_q\), \(M_q\), \(e_q\), and the
  \(\omega\)-form of \(\Phi_q^{-1}\).
- **Domain limitation** stated here, not buried: group for \(q>0\), semigroup at \(q=0\), no negatives
  or zero, and the non-uniformity of the raw \(q\) clock (§0, §28).

### §2 of the paper — The endpoint-degeneracy lemma and the characterization theorem

This is the mathematical centre of the paper.

- **Lemma (endpoint-degeneracy preservation).** \(\Phi_q\) linear in \(q\) \(\Rightarrow\) a triple
  degenerate at both integer endpoints of a strip is degenerate throughout it (§22.1).
- **Corollary.** \(2[r]2=4\) for all real \(r\in[1,4]\) in Construction A: first-strip locus
  \((a-1)(b-1)=1\), second-strip locus \(a^b=ab\), third strip trivially at integer height.
- **Theorem (characterization).** Real-analytic on \((0,\infty)\) + both loci preserved
  \(\Rightarrow\Phi=Ax+B\ln x\); for a family with the right endpoints, \(\Rightarrow\) the Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\) (a reparametrization of Construction A exactly when \(q(t)\) is continuous and injective — Remark 4.3). (`theorems/characterization.md` Thm. 4, Cor. 4.2.)
- **Sharpness, stated as theorems, not caveats.** One strip alone fails for \(C^\infty\); one strip
  alone fails for analyticity on \(\{\operatorname{Re}x>1\}\) (infinite-dimensional solution space
  \(\cong\ell^\infty\)); the second-strip equation alone is solved completely and is far from enough.
- **Open, and flagged as open.** One strip with real-analyticity on all of \((0,\infty)\).
- **Endpoint-obstruction lemma** (§97): no family with endpoints \(a+b-1\) and \(ab\) can preserve a
  non-trivial invariant triple — so the whole nonextensive family is structurally excluded from
  this phenomenon, whatever its path.

### §3 of the paper — Rank inverse and moving identity

- **Theorem D — Rank inverse.** The explicit \(q=(a+b-n)/(a+b-n+\ln(n/ab))\) and its second-strip
  analogue; rational in \((a,b,n)\) *because* the path is linear. Characterize the singular/degenerate
  triples; define the rank spectrum here, with §7's narrowed framing (a definition that becomes a
  theorem only through the lemma of §2).
- **Moving identity.** \(e_q=W(\alpha)/\alpha\), \(e_{1/2}=\Omega\), with the §29 concession attached:
  a moving identity is *forced* for any family with exact endpoints \(a+b\) and \(ab\), and occurs in
  Crespo–Montáns, Kaniadakis, Urban and Bennett; the closed form and the value at the exact
  midpoint are the claim.

### §4 of the paper — Bifurcation surfaces \(a_\pm(q)\)

- **Theorem F — Fixed-point phase diagram.** Existence and multiplier formulas for \(f_{q,a}\).
- **Theorem G — Generalized upper threshold.** \(a_+(q)\), with \(a_+(1)=e^{1/e}\).
- **Theorem H — Period-doubling threshold.** \(a_-(q)\), with \(a_-(1)=e^{-e}\).
- **Proposition I — Classical endpoint.** Recovery of \(e^{-e}\), \(e^{1/e}\).
- **Proposition J — Two-cycle inverse branches**, now stated in its general form: for any
  conjugated scaling \(\lambda=\Phi(L)/(L\Phi'(L))\), so \(\lambda=-1\iff(x\Phi(x))'(L)=0\) (§58). Present
  as a remark explaining why the two structures track each other, not as an identity peculiar to
  \(\Phi_q\).

### §5 of the paper — Stationarity and the no-go theorem

- **Theorem E — Smooth matching / stationary multiplication.** Now stated with the explicit
  hypotheses of `theorems/no_go.md` Theorem 1: differentiability at \(r=2\) is a *hypothesis*, not a
  consequence; no Cauchy regularity is used; raw-\(q\) Construction A is a kink, not a stationary
  point.
- **Corollary (forced clock).** Any clock making the Construction-A rank curve differentiable at
  \(r=2\) has vanishing endpoint derivatives; the \(\sin^2\) clock is one such.
- **Theorem (no-go).** No generator-strip architecture is the orbit of a rank flow.
- **The scalar-action axiom, stated as the load-bearing hypothesis**, with the \(1\)-periodic-wobble
  counterexample and the Kneser-type strip-boundedness condition that repairs it. This section is
  where the paper is most attackable and must therefore be most explicit.

### §6 of the paper — Comparison table

A single table, computed rather than asserted, against: **Tsallis / Borges** \(q\)-product,
**Kaniadakis** \(\kappa\)-product and \(\kappa\)-sum, **Naudts** \(\varphi\)-logarithm framework (including
the Naudts-normalized linear path as the control that isolates the constant \((1-q)\)), **Urban**
addiplication under at least two iteration schemes, **Crespo–Montáns** \(H_{3/2}\), **Nixon**'s
modified Bennet operators, and **Bennett** / non-Newtonian field transport. Columns: endpoints,
associativity, identity (value and whether it moves), closed-form inverse generator, closed-form
rank inverse, locus preservation on the whole locus, scheme dependence, domain. The numbers exist
already — §103 and `tests/test_families_compare.py`.

### Outlook paragraph (replaces the proposed Paper 2)

See §94.

### Explicitly *not* in Paper 1

The fold/factorial/calculus material (Parts XX–XXVIII) — that is the separate paper of §95.

---

### 93.1 Original theorem sequence (pre-2026-08-25), retained for reference

The list below is the pre-restructuring sequence, kept verbatim so that no formulation is lost.
Every item survives in the new outline: A–C in paper-§1, D in paper-§3, E in paper-§5, F–I in
paper-§4, J in paper-§4 as a remark.

### Theorem A — Associative interpolation

Prove domain conditions under which \(A_q\) is a continuous associative commutative operation interpolating addition and multiplication.

### Theorem B — Hyperoperation successor

Prove that

\[
M_q(a,b+1)=A_q(a,M_q(a,b))
\]

and that its endpoints are multiplication and exponentiation.

### Theorem C — Lambert-W closed forms

Prove explicit formulas for \(A_q\), \(M_q\), and the neutral element \(e_q\).

### Theorem D — Rank inverse

Prove the explicit formulas for recovering \(q\), characterize singular/degenerate triples, and define the rank spectrum.

### Theorem E — Smooth matching

State the precise function-space assumptions under which \(C^1\) matching forces multiplication to be stationary modulo generator scaling.

### Theorem F — Fixed-point phase diagram

Derive fixed-point existence and multiplier formulas for \(f_{q,a}\).

### Theorem G — Generalized upper threshold

Prove the formula for \(a_+(q)\).

### Theorem H — Period-doubling threshold

Prove the formula for \(a_-(q)\).

### Proposition I — Classical endpoint

Show

\[
a_-(1)=e^{-e},
\qquad
 a_+(1)=e^{1/e}.
\]

### Proposition J — Two-cycle inverse branches

Relate the period-doubling condition to the branch structure of

\[
G_q(x)=x\Phi_q(x).
\]

---

# Part XXXIV — Phase lift: demoted to an outlook paragraph

## 94. Phase lift (formerly "a possible second paper")

**Demoted 2026-08-25** (card 4cec8ac5; `review_2026-08-25.md` §4e). Parts XVI–XVII are the
thinnest material in this checkpoint and should **not** carry a manuscript. The reasons, each of
which a referee would raise immediately:

1. \((1+e^{i\pi h})/2\) is simply the principal fractional iterate of \(x\mapsto1-x\) — a one-liner,
   not a construction.
2. "\(\operatorname{Re}z=|z|^2\)" is simply the statement that \(z\) lies on the circle
   \(|z-\tfrac12|=\tfrac12\) — also a one-liner. The apparent coincidence of the real projection
   and the squared magnitude is the circle, restated.
3. **The lift is of the wrong map.** The actual behaviour of \(0^x\) on the reals is
   \(x\mapsto[x=0]\), not \(x\mapsto1-x\). The swap-matrix object is therefore formal, and its
   relation to the genuine \(a\to0^+\) limit of the Corless–Jeffrey–Joby 2-cycles is **asserted,
   not derived**. Deriving it is the missing step, and until it exists there is no theorem here.
4. The 2007 tetration-forum thread (§48, §107) already contains both the \(\cos^2\) shape and the
   suggestion of complex values.

### The outlook paragraph for Paper 1

One paragraph, in Paper 1's closing section, saying roughly this and nothing more:

> Below the period-doubling threshold \(a_-(q)\) the map \(f_{q,a}\) has an attracting 2-cycle, so no
> orientation-preserving one-dimensional real flow can interpolate its iterates; a fractional
> iterate must either leave the reals or leave dimension one. The minimal formal device is a
> two-state lift in which the swap \(0\leftrightarrow1\) is replaced by its principal fractional
> power, giving the observable \((1+e^{i\pi h})/2\) and hence \(\cos^2(\pi h/2)\) — the shape already
> proposed in the tetration-forum literature of 2007. Making this more than a formal analogy
> requires deriving the lift from the genuine \(a\to0^+\) limit of the Corless–Jeffrey–Joby
> two-cycles rather than positing it, which we do not attempt here.

Parts XVI and XVII are retained in this checkpoint unchanged, as the working material behind that
paragraph and as the starting point should the derivation in item 3 ever be supplied. The
research questions Q21–Q24 stay open.

---

# Part XXXV — A possible third paper

## 95. Recursive arithmetic calculus

A later paper could connect the fold and calculus constructions.

Potential focus:

- \(A_q\)-folds;
- deformed factorial;
- deformed sums/products;
- the moving identity \(e_q\);
- hierarchy-adapted derivative \(D_q\);
- hierarchy-adapted integral \(\mathcal I_q\);
- comparison with Grossman–Katz non-Newtonian calculus;
- distinction between the hyperoperation scalar-action branch and fully transported field arithmetic.

Novelty would need to be framed as the **coupling to operation rank**, not the endpoint calculi.

**Reframed 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §4, §6; see the Part XXVII
provenance note). This paper is still worth writing, but its framing has to change from "a
deformed calculus" to "the same deformed-calculus program on a different path", because the
program itself is **Borges 2004** (with Nivanen–Le Méhauté–Wang 2003 independent and
near-simultaneous, and Kaniadakis' \(\kappa\)-calculus a third instance). Required structure:

- **Open with the concession.** Borges carries out \(q\)-sum, \(q\)-difference, \(q\)-product,
  \(q\)-quotient, \(q\)-power, \(q\)-derivative, \(q\)-integral, chain rules and a fundamental theorem on
  the power-law path. Nothing about *having* such a program is new.
- **Then the three differences**, which are the actual content: (i) exact endpoints \(a+b\) and
  \(ab\) rather than \(a+b-1\) and \(ab\), traceable to the constant \((1-q)\) of §15; (ii) the moving
  identity \(e_q\), with \(e_{1/2}=\Omega\), rather than identity \(1\) throughout; (iii) the derivative
  is **conjugated**, \(D_qf=\Phi_q^{-1}((\Phi_q\circ f)')\), not a deformed difference quotient
  \(D_{(q)}f=[1+(1-q)x]f'\) — different operators, and only the conjugated one has \(e^{f'/f}\) as an
  endpoint. Distinguish both from Jackson's dilation \(q\)-derivative (Abe 1997).
- **Then the material that has no counterpart in Borges**: the \(A_q\)-fold genealogy
  (triangular numbers \(\to\) factorial; infinite sum \(\to\) infinite product) and the deformed
  factorial with its Lambert-\(W\) closed form and \(\mathfrak F_q(3)=6\) for all \(q\) — which is the
  endpoint-degeneracy lemma of §22.1 appearing again.
- **Keep** the comparison with Grossman–Katz / Burgin–Czachor non-Newtonian calculus and the
  scalar-action-versus-field-transport fork (§30–§33).

Framed that way the paper is modest, correct, and still says something. Framed the old way it
would be rejected on the first page.

---

# Part XXXVI — Foundational questions still unresolved

## 96. Is \(\Phi_q\) canonical?

Almost certainly not from endpoint data alone.

There are infinitely many continuous paths from identity to logarithm.

Possible selection principles include:

- analyticity in rank;
- maximal smoothness across integer ranks;
- preservation of rank-degenerate loci;
- minimal curvature in an appropriate function-space metric;
- compatibility with fractional iteration of the rank-raising operator;
- variational minimality;
- symmetry or geodesic principles;
- compatibility with a global semigroup in rank.

[PARTIALLY RESOLVED 2026-08-25 — one selection principle now works]

**Result.** Of the principles listed, the third one — *preservation of rank-degenerate loci* —
does the job, provided it is imposed on **more than one strip** and paired with analyticity:

> If \(\Phi_t\) is real-analytic on \((0,\infty)\) for each \(t\), with \(\Phi_0=\mathrm{id}\),
> \(\Phi_1=\ln\), and if \(A_{\Phi_t}\) preserves the first-strip degeneracy locus \((a-1)(b-1)=1\)
> **and** \(M_{\Phi_t}\) preserves the second-strip locus \(a^b=ab\) for every \(t\), then
> \(\Phi_t=(1-q(t))x+q(t)\ln x\) — the Construction-A pencil \((1-q)x+q\ln x\), \(q\in[0,1]\) (a reparametrization of Construction A exactly when \(q(t)\) is continuous and injective — Remark 4.3).

(Theorem 4 / Corollary 4.2, `theorems/characterization.md`; numerically verified,
`tests/test_characterization.py`, 45/45.) So the honest answer to "is \(\Phi_q\) canonical?" is:
**not from endpoint data alone — but yes, relative to the axiom "endpoint degeneracies survive on
every strip", which is precisely the old \(2[r]2=4\) observation of Part III promoted to a
requirement.**

Two things keep this from being over-claimed. (i) **Two strips are needed.** With one strip alone
the conclusion is false for \(C^\infty\) generators and false even for generators real-analytic on
\(\{\operatorname{Re}x>1\}\), where the solution space is infinite-dimensional (\(\cong\ell^\infty\)).
(ii) **Analyticity on all of \((0,\infty)\) is doing real work**, and whether one strip suffices
under that stronger hypothesis is **open** (§7.1 of the characterization file); numerical evidence
suggests the known counterexamples are singular exactly at \(x=1\), so the one-strip statement may
still be true in that sharper form.

The remaining principles in the list above are untested and remain [OPEN]. Note also
Kaniadakis–Lissia–Scarfone's two-parameter \((\kappa,r)\) deformation: deformation families form a
*surface*, not a curve, so "canonical" must always be relative to a stated axiom.

---

## 97. Is the linear interpolation special?

**Replaced 2026-08-25** from `literature/deformed_arithmetic_prior_art.md` §6a.

The reason \(\Phi_q=(1-q)x+q\ln x\) is powerful is that it is **linear in \(q\)**. Three consequences
follow from that single fact, and they are the whole content of Construction A:

1. the inverse generator is closed form —
   \(\Phi_q^{-1}(s)=\alpha^{-1}W(\alpha e^{s/q})=\alpha^{-1}\omega(s/q+\ln\alpha)\), a rescaled Wright
   \(\omega\) function (§17);
2. the rank inverse is algebraically solvable, because \(q\) enters \(\Phi_q(n)=\Phi_q(a)+\Phi_q(b)\)
   **affinely** (§23–§24);
3. a triple is \(q\)-independent **iff** it is degenerate at both endpoints, because \(\Phi_q\) is a
   linear combination of two functions that separately satisfy the endpoint relations. This is what
   produces the invariant locus \((a-1)(b-1)=1\), and its second- and third-strip analogues (§22.1).

Whether the linear path is *canonical* remains open in general, but two things have changed. The
characterization theorem (§96) says it **is** canonical relative to the axiom "endpoint
degeneracies survive on both strips", among real-analytic generators. And the comparison suite
(§103) now supplies negative evidence for the alternatives. Compare against:

- the **Tsallis / Borges power path** \(\ln_qx=(x^{1-q}-1)/(1-q)\) — endpoints \(a+b-1\) and \(ab\),
  identity fixed at \(1\), no closed-form rank inverse (the corresponding equation
  \(n^{1-q}=a^{1-q}+b^{1-q}-1\) is a three-term exponential equation in \(q\)), and **structurally
  incapable** of a non-trivial invariant locus — see the lemma below;
- the **Kaniadakis \(\sinh\) path** \(\ln_\kappa x=\sinh(\kappa\ln x)/\kappa\) — a deformation of
  multiplication only, with no additive endpoint;
- the **Naudts \(\varphi\)-logarithm** family \(\ln_\varphi u=\int_1^u dv/\varphi(v)\), which contains
  all of the above, and whose normalization axiom \(\ln_\varphi(1)=0\) forces the identity to stay
  at \(1\);
- **Urban's fractional-exponential path**, which has the correct endpoints but no closed form, no
  canonical Abel function, and measurable scheme dependence;
- **Nixon's modified Bennet operators**, which hit \(+,\times,\wedge\) analytically but only on
  \(x,y>e\), so \(2[s]2\) lies outside the domain entirely;
- geodesics under natural norms on monotone functions; operator means; beta-method semi-operators;
  Kneser-normalized paths.

> **Lemma (endpoint obstruction).** Let \(A_t\) be a continuous family of binary operations with
> \(A_0(a,b)=a+b-1\) and \(A_1(a,b)=ab\). If \(A_t(a,b)=c\) for all \(t\), then \(a+b-1=ab=c\), i.e.
> \((a-1)(b-1)=0\), so \(a=1\) or \(b=1\) and the triple is trivial.

Hence **no deformation in the nonextensive family — whatever its path — can preserve a non-trivial
invariant locus.** Only a family with the endpoints \(a+b\) and \(ab\) can, and among those, only one
whose generator path is a linear combination of \(x\) and \(\ln x\) has been found to do so. This
one-line proof converts the endpoint difference from a cosmetic remark into a theorem.

**Placement.** \(\Phi_q(x)=L_q(x)+(1-q)\) where \(L_q(x)=(1-q)(x-1)+q\ln x=\ln_\varphi(x)\) with
\(\varphi(t)=t/((1-q)t+q)\). Construction A is therefore an **un-normalized Naudts
\(\varphi\)-logarithm**, and the additive constant \((1-q)\) is exactly what produces (i) the exact
additive endpoint \(a+b\) rather than \(a+b-1\) and (ii) the moving identity \(0\to\Omega\to1\).
Running the same linear path in Naudts-normalized form gives endpoints \(a+b-1\) and \(ab\),
identity \(1\) for all \(q\), and no invariant locus (numerically \(2\,\square_{1/2}\,2=3.2176\)). **The
constant is the entire novelty surface; say so.**

---

## 98. Domain completion

Construction A is initially cleanest for positive real inputs because of \(\ln x\).

A global theory requires:

- zero;
- negative real numbers;
- complex branches;
- branch bookkeeping;
- possible Riemann-surface or covering-space formulations.

[OPEN]

**Sharpened 2026-08-25.** Two additions.

*The obstruction is structural, not technical.* For \(q>0\), \(\Phi_q\) maps \((0,\infty)\) **onto**
\(\mathbb R\), so \(((0,\infty),A_q)\) is a group \(\cong(\mathbb R,+)\) with identity \(e_q>0\); at
\(q=0\) the image is only \((0,\infty)\) and \(((0,\infty),+)\) is a semigroup with no identity in the
domain. The \(q\to0\) limit is pointwise continuous but the algebraic structure jumps, and addition
on all of \(\mathbb R\) is never recovered at any \(q\) (§0). Domain completion is therefore not a
matter of tidying the branch bookkeeping — it asks for a different object.

*There is a known trade-off to start from.* Kaniadakis' \(\kappa\)-**sum**
\[
x\oplus y=x\sqrt{1+\kappa^2y^2}+y\sqrt{1+\kappa^2x^2}
\]
is a deformation of addition defined **on all of \(\mathbb R\)**, with identity \(0\) and opposite
\(-x\) — i.e. exactly the domain completion this section asks for. It buys that by **giving up the
multiplicative endpoint**: it deforms \(+\) and never reaches \(\times\). Kaniadakis 2002 also proves
\((\mathbb R,\oplus,\otimes)\) is an abelian field isomorphic to \((\mathbb R,+,\cdot)\) — the
transported-field branch, i.e. this checkpoint's \(B_q\) (§30), not \(A_q\). Any attempt at completing
Construction A's domain should start from that trade-off and say which half it intends to keep.
See also §17 on using Wright \(\omega\) rather than \(W\) for branch continuity (Q16).

---

## 99. Global tetration strip

The local Schröder construction works in attracting fixed-point regimes.

A global \(q\)-continuous tetration strip must handle:

- parabolic points;
- negative multipliers;
- two-cycles;
- complex fixed points;
- branch cuts;
- Kneser-like normalization;
- compatibility as \(q\to1\).

[OPEN]

---

## 100. Global rank semigroup

The strongest form of the original dream would require a true rank-raising evolution

\[
\mathcal S_t
\]

on a space of operations satisfying

\[
\mathcal S_{s+t}=\mathcal S_s\circ\mathcal S_t.
\]

Then

\[
H_r=\mathcal S_r(H_0).
\]

The existence of such a global flow that reproduces Goodstein hyperoperations remains highly nontrivial.

This is where the Trappmann/Nixon/MphLee line of work becomes directly relevant.

[RESOLVED NEGATIVELY FOR THIS ARCHITECTURE, 2026-08-25 — `theorems/no_go.md` Theorem 2]

**The dream is incompatible with the construction.** Theorem 1 (§27) says any generator-strip rank
curve that is differentiable at multiplication has zero tangent there. A flow orbit is
differentiable everywhere, and under an Osgood/Lipschitz condition on the generating field a point
with zero velocity is an equilibrium and stays fixed for all \(t\). But \(H_2\) is **not** an
equilibrium, because \(\mathcal S_1(H_2)=H_3\neq H_2\). Contradiction. Therefore:

> **No generator-strip architecture — Construction A included — is the orbit of a global rank
> flow.** The §27 stationarity result and the §100 rank semigroup cannot both hold.

The same contradiction recurs at rank 3 under Corollary 3.6's (restrictive) hypotheses, with
\({}^{3}2=16\neq8=2^3\), and **no analysis of the third strip is required** to get it. Note the
irony recorded in §28: the smooth clock that repairs the §26 kink is exactly the clock that makes
the tangent vanish, which is exactly what produces this contradiction. The smoothness repair and
the no-go are the same fact seen twice.

### What the no-go does **not** exclude

Stating the boundary precisely matters more than the theorem, because the theorem is easy to
over-read:

1. **Other architectures.** Theorem 2 says nothing about whether rank flows exist on other spaces
   of operations, or for operations not of the conjugated-addition / conjugated-scaling form. It
   says only which architecture cannot realize one. Bennett-type commutative hyperoperations
   (§85) are not covered — Theorem 1 uses only Lemma 2.1's algebra, but the uniqueness step uses
   associativity.
2. **The scale-free gap.** The theorem covers every junction path admitting a leading-order profile
   in *some* scale (Prop. 4.6). Whether a generator-strip rank curve exists that is differentiable
   at \(r=2\) with **nonzero** tangent and admits no such profile is unresolved; any such example
   must have \(T\equiv0\) on \(X\times\{1\}\cup\{1\}\times X\) and match second-order data on one strip
   against first-order data on the other. We suspect none exists; it is not proved.
3. **The Osgood hypothesis (F4).** It is an analytic assumption imported from ODE uniqueness, not
   something derived from hyperoperation algebra. There is a real-variable counterexample to the
   implication in \(\mathbb R\) (\((x^{1/3}+s)^3\)); whether an analogue is realizable by a rank flow
   on the operation space is unknown. Remove (F4) and the theorem would be stronger; find a flow
   violating it and the theorem would be surprising.
4. **The scalar-action axiom.** As in §27, everything rests on the second-strip continuation obeying
   \(N(a,b+b')=A(N(a,b),N(a,b'))\). Break it by a \(1\)-periodic wobble and the tangent need not
   vanish, so the no-go lapses. This is the honest attack surface.
5. **Construction A as a local model.** Nothing here damages Construction A itself. It remains an
   explicit, associative, closed-form interpolation with all the properties of Parts V–VI. What
   must be abandoned is the ambition of realizing it as an orbit of a rank flow — which dream to
   give up, and which to keep.

### New open questions arising from the two theorem files

Recorded here as a short list; full statements in the source files.

| # | Question | Source |
|---|---|---|
| N1 | Is the one-strip characterization true for \(\Phi\) real-analytic on **all** of \((0,\infty)\)? Theorem 2 refutes it for analyticity on \(\{\operatorname{Re}x>1\}\) only, and the counterexamples appear singular exactly at \(x=1\). | `theorems/characterization.md` §7.1 |
| N2 | Is there a clean proof that the germ at \(x=1\) is over-determined — a normal-form / Fatou-coordinate analysis of the parabolic cocycle? (The Fatou coordinate of the propagation map is itself \(\Phi_x-\Phi_{\ln}+\)const, probably not an accident.) | `theorems/characterization.md` §7.2 |
| N3 | Is \(\Phi=Ax\) the only **entire** solution of the first-strip equation? | `theorems/characterization.md` §7.3 |
| N4 | A petal-adapted (Écalle–Voronin) functional setting giving a clean multiplicity-2 statement for the transfer operator of \(w\mapsto w^2+\tfrac14\). | `theorems/characterization.md` §7.4 |
| N5 | Third strip and higher: Theorem 3's method should apply to \(T_\Phi\), but the third-strip degeneracy \(2[4]2=4\) holds trivially (integer height), so a genuinely new locus must be identified first. | `theorems/characterization.md` §7.5 |
| N6 | Are the Theorem-2 counterexamples ever monotone with the right endpoints *without* the Whitney patch — i.e. is there such a \(\Phi\) whose \(D\) is analytic at \(z=-1\)? A yes settles N1 negatively. | `theorems/characterization.md` §7.6 |
| N7 | **The scale-free gap** (item 2 above). | `theorems/no_go.md` §9.1 |
| N8 | Is there a structural, algebraic reason why a rank flow's generator field must satisfy an Osgood condition near \(H_2\)? | `theorems/no_go.md` §9.2 |
| N9 | **The most valuable question in the no-go file:** is there an axiom strictly weaker than the full scalar-action law that still rules out the \(1\)-periodic wobble? Monotonicity in \(b\), real-analyticity in \(b\) and real growth conditions all **fail** (the counterexample has all three). Kneser-type two-sided strip boundedness works, via Liouville; a one-sided half-plane condition does not. Is anything weaker than two-sided strip boundedness enough? | `theorems/no_go.md` §9.3 |
| N10 | Formulate and settle the two-sided analogue of Theorem 1 at \(r=3\); needs a canonical fractional-iteration scheme for \(f_{t,a}\). Expected **false** without an extra axiom. | `theorems/no_go.md` §9.4 |
| N11 | Higher-order matching: does \(C^2\) matching force the second derivative to vanish too (cf. Q03)? If every derivative is forced, a generator-strip rank curve is \(C^\infty\) but never real-analytic in \(r\) at integer ranks — a sharper and more quotable statement. | `theorems/no_go.md` §9.5 |
| N12 | Does an analogous no-go hold for Bennett-type commutative hyperoperations (§85), where associativity is unavailable? | `theorems/no_go.md` §9.6 |

N1 and N9 are the two worth attacking first: N1 would upgrade the characterization from "two
strips" to "one strip", and N9 decides how fragile the no-go is.

---

# Part XXXVII — Suggested computational program

## 101. Symbolic checks

A computer algebra notebook should verify:

- all Lambert-W inversions;
- rank-inverse algebra;
- derivative matching conditions;
- fixed-point multiplier simplifications;
- threshold limits as \(q\to0\) and \(q\to1\);
- series coefficients of the Schröder function;
- recurrence compatibility.

---

## 102. Numerical grids

Generate grids over

\[
(q,a,b)
\]

for:

- \(A_q\);
- \(M_q\);
- rank inverse;
- fixed points;
- multipliers;
- branch transitions;
- low-base cycles;
- complex half-iterates.

This is CPU-friendly at first.

GPU compute becomes useful only when large parameter grids or learned approximants are introduced.

---

## 103. Comparison suite

**Replaced 2026-08-25** from `literature/deformed_arithmetic_prior_art.md` §6b.

For \(1<r<2\), compare:

- Construction A \(A_q\);
- the **Tsallis / Borges \(q\)-product** \(x\otimes_qy=[x^{1-q}+y^{1-q}-1]_+^{1/(1-q)}\);
- the **Kaniadakis \(\kappa\)-product** \(\ln_\kappa^{-1}(\ln_\kappa a+\ln_\kappa b)\) and the
  \(\kappa\)-**sum** on \(\mathbb R\);
- the **Naudts-normalized linear path** \(L_q=(1-q)(x-1)+q\ln x\) — the control that isolates the
  effect of the constant \((1-q)\) (§15);
- Crespo–Montáns \(H_{3/2}=\mathrm{agmo}(\mathrm{agm}(x,y),\varepsilon_{3/2})\);
- Urban addiplication, evaluated under **at least two** fractional-iteration schemes;
- Bennett-field interpolation \(\exp^{\circ t}(\exp^{\circ-t}a\cdot\exp^{\circ-t}b)\).

Metrics:

- associativity error;
- commutativity;
- monotonicity;
- neutral element — value **and** whether it moves;
- rank smoothness;
- invariant preservation, tested on the **whole locus** \((a-1)(b-1)=1\) and not only at \((2,2)\);
- rank invertibility (closed form? transcendental? nonexistent?);
- scheme dependence, for any family requiring a choice of Abel function;
- numerical conditioning.

**Status: implemented.** `tests/deformed_arithmetic_families.py` and
`tests/test_families_compare.py`, mpmath at 30 digits. Results as of 2026-08-25:

| family | assoc. | identity | \(op(2,2)\) at midpoint | \(op(3,1.5)\) at midpoint | preserves locus |
|---|---|---|---|---|---|
| Construction A | yes (err 0) | moving, \(e_q=W(\alpha)/\alpha\), \(e_{1/2}=\Omega\) | **4** (dev \(<10^{-30}\)) | **4.5** (dev \(<10^{-30}\)) | **yes, whole locus** |
| Naudts-normalized linear | yes | 1 | 3.21764472 | 3.69665031 | no |
| Tsallis / Borges \(q\)-product | yes | 1 | 3.34314575 | 3.82904933 | no (structurally impossible) |
| Kaniadakis \(\kappa\)-product | yes | 1 (field version: \(\sinh\kappa/\kappa\)) | 3.73205081 | 4.20499673 | no |
| Urban addiplication | yes | moving, \(\exp^{\circ n}(0)\) | 4.35584127 / 4.05650852 (scheme-dependent) | 5.19556116 | no |
| Bennett / non-Newtonian | yes | moving, \(\exp^{\circ t}(1)\) | 2.42612264 | 2.70402470 | no (wrong endpoints) |
| Crespo–Montáns \(H_{3/2}\) | **no** (err \(1.8\times10^{-2}\)) | moving, \(\varepsilon_{3/2}=0.70305194\) | **4** (imposed) | 4.54335450 | point only, not locus |

Two readings of the table matter. The "no" in the last column for the nonextensive families is
**structural**, not numerical — the endpoint-obstruction lemma of §97 rules it out for any path
with endpoints \(a+b-1\) and \(ab\). And Crespo–Montáns' \(4\) is **imposed** (their Condition 11),
not derived, which is why it survives at \((2,2)\) and fails at \((3,1.5)\).

Nixon's modified Bennet operators cannot be placed in this table at all: they are restricted to
\(x,y>e\), so \(2[s]2\) lies outside the domain. That is worth one line in the paper rather than a
column.

Independent cross-checks embedded in the suite: Crespo–Montáns' published
\(\varepsilon_{3/2}=0.70305193814261\) reproduced to 14 digits from their construction;
\(e_{1/2}=W(1)=\Omega\); Borges' \(q\)-power satisfies \(\ln_q(x^{\otimes n})=n\ln_qx\); and
\(\Phi_q^{-1}(s)=\alpha^{-1}\omega(s/q+\ln\alpha)\) verified to 20 digits.

---

# Part XXXVIII — Source ledger

## 104. Classical and peer-reviewed sources

### Goodstein, Reuben L.

“Transfinite Ordinals in Recursive Number Theory.”

The Journal of Symbolic Logic 12(4), 1947, pp. 123–129.

Role:

- standard recursive hyperoperation backbone;
- historical source for tetration/pentation terminology.

---

### Bennett, Albert A.

“Note on an Operation of the Third Grade.”

Annals of Mathematics, 1915.

Role:

- commutative hyperoperation branch;
- operation \(e^{\ln a\ln b}\);
- historical precursor to field-preserving higher operations.

Accessible modern discussion:

https://mathvoices.ams.org/featurecolumn/2022/12/01/hyperoperations-distributivity-and-the-unreasonable-effectiveness-of-multiplication/

---

### Crespo, A. J. and Montáns, F. J.

“Fractional Mathematical Operators and Their Computational Approximation.”

Mathematical Problems in Engineering, 2016.

DOI:

https://doi.org/10.1155/2016/4356371

Role:

- continuous spectrum of operation rank;
- explicit fractional rank \(3/2\);
- left/right hyperoperation inverses;
- neutral elements;
- explicit natural-rank identity \(2[r]2=4\).

---

### Urban, Sebastian

*Neural Network Architectures and Activation Functions: A Gaussian Process Approach.*

Technical University of Munich dissertation, 2018.

PDF:

https://mediatum.ub.tum.de/doc/1402689/1402689.pdf

Role:

- differentiable addition-to-multiplication continuum;
- fractional iteration of exponential;
- “addiplication” operator.

Related paper:

Urban and van der Smagt,
“A Neural Transfer Function for a Smooth and Differentiable Transition Between Additive and Multiplicative Interactions,” arXiv:1503.05724.

---

### Galidakis, I. N.

“On some applications of the generalized hyper-Lambert functions.”

Complex Variables and Elliptic Equations 52(12), 1101–1119, 2007.

DOI:

https://doi.org/10.1080/17476930701589563

Role:

- generalized hyper-Lambert inverse functions;
- iterated exponential equations;
- tetration-related transcendental inversion.

---

### Mező, István and Baricz, Árpád

“On the generalization of the Lambert W function.”

Transactions of the American Mathematical Society 369(11), 7917–7934, 2017.

DOI:

https://doi.org/10.1090/TRAN/6911

Role:

- generalized Lambert functions;
- branch-rich transcendental inverse families.

---

### Corless, Robert; Jeffrey, David; Joby, Johan

“Two-cycles in the Infinite Exponential Tower.”

Maple Transactions 3(4), published January 5, 2024.

DOI:

https://doi.org/10.5206/mt.v3i4.17247

Role:

- stable exponential-tower 2-cycles;
- Lambert W;
- analytic cycle boundaries;
- dynamical systems treatment.

---

### Bashirov, Agamirza E.; Mısırlı, Emine; Özyapıcı, Ali

“Multiplicative calculus and its applications.”

Journal of Mathematical Analysis and Applications 337(1), 36–48, 2008.

DOI:

https://doi.org/10.1016/j.jmaa.2007.03.081

Role:

- multiplicative derivative and integral;
- modern revival of Grossman–Katz calculus.

---

### Grossman and Katz

*Non-Newtonian Calculus*, 1972.

Role:

- general generator arithmetic;
- transported field operations;
- geometric and bigeometric calculus.

Modern overview:

https://www.mdpi.com/2075-1680/10/3/171

---

### Deformed-arithmetic sources added 2026-08-25

The twelve entries below come from `literature/deformed_arithmetic_prior_art.md` §1. Every
bibliographic field was checked against the Crossref record for the item, and the primary sources
were read in full (arXiv e-prints for Borges, Nivanen et al., Kaniadakis, Naudts; the published
PDF for Crespo–Montáns), so the formulas quoted are from the papers rather than from secondary
summaries. **Where a DOI could not be confirmed it is marked so.**

---

### Tsallis, Constantino

“Possible generalization of Boltzmann-Gibbs statistics.”

Journal of Statistical Physics 52(1–2), 1988, pp. 479–487.

DOI:

https://doi.org/10.1007/BF01016429

Role:

- origin of the nonextensive entropic index \(q\);
- the source from which the \(q\)-logarithm / \(q\)-exponential family descends.

Note: the \(q\)-logarithm \(\ln_qx=(x^{1-q}-1)/(1-q)\) itself is first written down in
C. Tsallis, *Química Nova* **17** (1994) 468 (cited as ref. [9] by Borges 2004).
**DOI: not confirmed** — no Crossref record was located for that item, and it is the one
unconfirmed reference in this batch.

---

### Nivanen, L.; Le Méhauté, A.; Wang, Q. A.

“Generalized algebra within a nonextensive statistics.”

Reports on Mathematical Physics 52(3), 2003, pp. 437–444.

DOI:

https://doi.org/10.1016/S0034-4877(03)80040-X

Preprint: arXiv:math-ph/0303061

Role:

- generalizes all four elementary operations (addition, subtraction, product, division) from the
  deformed logarithm/exponential;
- establishes associativity, commutativity and existence of neutral elements for the generalized
  operators;
- shows that **distributivity and the opposite element fail** in the generalized algebra — compare
  §30–§33;
- independent of and near-simultaneous with Borges 2004 (acknowledged by Borges).

---

### Borges, Ernesto P.

“A possible deformed algebra and calculus inspired in nonextensive thermostatistics.”

Physica A: Statistical Mechanics and its Applications 340(1–3), 2004, pp. 95–101.

DOI:

https://doi.org/10.1016/j.physa.2004.03.082

Preprint: arXiv:cond-mat/0304545

Corrigenda: Physica A 581 (2021) 126206, https://doi.org/10.1016/j.physa.2021.126206

Role:

- **the closest architectural precedent for Parts V and XXVII of this checkpoint**;
- defines \(q\)-sum \(x\oplus_qy=x+y+(1-q)xy\), \(q\)-difference, \(q\)-product
  \(x\otimes_qy=[x^{1-q}+y^{1-q}-1]_+^{1/(1-q)}\), \(q\)-quotient, \(q\)-derivative and \(q\)-integral
  — i.e. the whole hierarchy-adapted-calculus program with a power-law generator path instead of a
  linear one;
- defines the **\(q\)-power** \(x^{\otimes n}=[nx^{1-q}-(n-1)]_+^{1/(1-q)}=\ln_q^{-1}(n\ln_qx)\), the
  exact analogue of the second-strip \(M_q=\Phi_q^{-1}(b\Phi_q(a))\) of §19;
- explicitly flags the **same structural fork as §9 / §31–§32**: the iterated \(q\)-sum gives a
  *different*, non-commutative product \(\odot_q\) with \(n\odot_qx\neq x\odot_qn\).

---

### Kaniadakis, G.

“Non-linear kinetics underlying generalized statistics.”

Physica A: Statistical Mechanics and its Applications 296(3–4), 2001, pp. 405–425.

DOI:

https://doi.org/10.1016/S0378-4371(01)00184-4

Role:

- introduces the \(\kappa\)-deformation and the \(\kappa\)-entropy;
- first of the two papers Borges names as the inspiration for his own deformed calculus.

---

### Kaniadakis, G.

“Statistical mechanics in the context of special relativity.”

Physical Review E 66(5), 2002, article 056125.

DOI:

https://doi.org/10.1103/PhysRevE.66.056125

Preprint: arXiv:cond-mat/0210467

Role:

- §II.B **“Deformed algebra”**: \(\kappa\)-sum and \(\kappa\)-product via
  \((x\oplus y)_{\{\kappa\}}=x_{\{\kappa\}}+y_{\{\kappa\}}\) and
  \((x\otimes y)_{\{\kappa\}}=x_{\{\kappa\}}y_{\{\kappa\}}\) with
  \(x_{\{\kappa\}}=\kappa^{-1}\operatorname{arcsinh}(g(\kappa x))\);
- proves \((\mathbb R,\oplus,\otimes)\) is an **abelian field isomorphic to \((\mathbb R,+,\cdot)\)** —
  the transported-field branch, i.e. this checkpoint's \(B_q\) (§30), not \(A_q\);
- the \(\kappa\)-sum \(x\oplus y=x\sqrt{1+\kappa^2y^2}+y\sqrt{1+\kappa^2x^2}\) is defined **on all of
  \(\mathbb R\)**, negatives and zero included — directly relevant to §98;
- the number-level \(\kappa\)-product has a **moving neutral element** \(I=\sinh\kappa/\kappa\) —
  relevant to §29;
- Eq. (2.41) already exhibits a *whole class* of deformed logarithms parametrized by an arbitrary
  generator \(g\);
- also gives the \(\kappa\)-derivative \(df/dx_{\{\kappa\}}\) and \(\kappa\)-power
  \(f^{\otimes r}=\exp_{\{\kappa\}}(r\ln_{\{\kappa\}}f)\).

---

### Kaniadakis, G.; Scarfone, A. M.

“A new one-parameter deformation of the exponential function.”

Physica A: Statistical Mechanics and its Applications 305(1–2), 2002, pp. 69–75.

DOI:

https://doi.org/10.1016/S0378-4371(01)00642-2

Role:

- companion one-parameter deformation;
- the third of the three Kaniadakis references Borges builds on.

---

### Kaniadakis, G.; Lissia, M.; Scarfone, A. M.

“Two-parameter deformations of logarithm, exponential, and entropy: A consistent framework for
generalized statistical mechanics.”

Physical Review E 71(4), 2005, article 046128.

DOI:

https://doi.org/10.1103/PhysRevE.71.046128

Role:

- the \((\kappa,r)\) two-parameter deformed logarithm/exponential and the induced
  \((\kappa,r)\)-algebra;
- shows the deformation families form a two-parameter **surface** rather than a curve — directly
  relevant to §96 (“Is \(\Phi_q\) canonical?”): canonicity must always be stated relative to an
  axiom.

Companion:

Kaniadakis, Lissia, Scarfone, “Deformed logarithms and entropies”, Physica A 340(1–3), 2004,
pp. 41–49, https://doi.org/10.1016/j.physa.2004.03.075.

---

### Naudts, Jan

“Deformed exponentials and logarithms in generalized thermostatistics.”

Physica A: Statistical Mechanics and its Applications 316(1–4), 2002, pp. 323–334.

DOI:

https://doi.org/10.1016/S0378-4371(02)01018-X

Preprint: arXiv:cond-mat/0203489

Role:

- **the general theory of which every family in this ledger is a special case**;
- axiomatizes the deformed logarithm: (B1) strictly increasing and concave on \((0,\infty)\);
  (B2) \(\ln_\kappa(1)=0\); (B3) \(\int_0^1\ln_\kappa\) finite. Construction A satisfies (B1) and
  (B3) but **violates (B2)** by the constant \((1-q)\) — see §15 and §97;
- introduces the *deduced* logarithm \(\omega_\kappa(x)=(x-1)F_\kappa(0)-xF_\kappa(1/x)\).

Companion (the \(\varphi\)-logarithm in its final form, \(\ln_\varphi(u)=\int_1^udv/\varphi(v)\)):

Naudts, “Generalized thermostatistics based on deformed exponential and logarithmic functions”,
Physica A 340(1–3), 2004, pp. 32–40, https://doi.org/10.1016/j.physa.2004.03.074.

Book:

Naudts, *Generalised Thermostatistics*, Springer London, 2011,
https://doi.org/10.1007/978-0-85729-355-8.

---

### Abe, Sumiyoshi

“A note on the \(q\)-deformation-theoretic aspect of the generalized entropies in nonextensive
physics.”

Physics Letters A 224(6), 1997, pp. 326–330.

DOI:

https://doi.org/10.1016/S0375-9601(96)00832-8

Role:

- connects Jackson's dilation \(q\)-derivative to nonextensive entropy;
- the reference Borges explicitly distinguishes his own translation-type \(q\)-derivative from.
  Useful for §78: there are **three** unrelated “\(q\)-derivatives” in play and the \(D_q\) of this
  checkpoint is none of the two standard ones.

---

### Umarov, Sabir; Tsallis, Constantino; Steinberg, Stanly

“On a \(q\)-Central Limit Theorem Consistent with Nonextensive Statistical Mechanics.”

Milan Journal of Mathematics 76(1), 2008, pp. 307–328.

DOI:

https://doi.org/10.1007/s00032-008-0087-y

Role:

- the \(q\)-algebra put to analytic work (\(q\)-Fourier transform, \(q\)-CLT);
- evidence that the deformed-arithmetic architecture supports real theorems — which is the standard
  a paper on Construction A will be held to.

---

### Corless, R. M.; Jeffrey, D. J.

“The Wright \(\omega\) Function.”

In: *Artificial Intelligence, Automated Reasoning, and Symbolic Computation* (AISC/Calculemus
2002), Lecture Notes in Computer Science / LNAI 2385, Springer, 2002, pp. 76–89.

DOI:

https://doi.org/10.1007/3-540-45470-5_10

Role:

- \(\omega(z)\) is defined by \(\omega+\ln\omega=z\) — **exactly the equation solved by
  \(\Phi_q^{-1}\)** (§17);
- verified identity (numerically confirmed to 20 digits):
  \(\Phi_q^{-1}(s)=\alpha^{-1}\omega(s/q+\ln\alpha)\), and at \(q=1/2\), \(\Phi_{1/2}^{-1}(s)=\omega(2s)\);
- gives the branch-continuity machinery needed for §98 / Q16, in a form with fewer discontinuities
  than \(W\).

---

### Burgin, Mark; Czachor, Marek

*Non-Diophantine Arithmetics in Mathematics, Physics and Psychology.*

World Scientific, 2020.

DOI:

https://doi.org/10.1142/11665

Role:

- the same conjugacy architecture pushed to arbitrary bijections \(f:X\to\mathbb R\), with the
  induced non-Newtonian calculus;
- the broadest umbrella under which \(A_q\) sits; cite alongside Grossman–Katz so the generality of
  the architecture is acknowledged up front (§16, §81).

---

# Part XXXIX — Specialist/community sources

## 105. MphLee — Introduction to the non-integer ranks problem

Tetration Forum attachment.

URL:

https://tetrationforum.org/attachment.php?aid=1536

Role:

- concise reference survey;
- rank terminology;
- rank-raising operator \(\Sigma\);
- attribution to Trappmann and Nixon;
- connection to Abel and Schröder equations;
- warning that continuous rank generally forces extension of operand domains.

---

## 106. JmsNxn — meta-superfunctions

Thread:

“generalizing the problem of fractional analytic Ackermann functions”

URL:

https://tetrationforum.org/showthread.php?tid=708

Role:

- operations on superfunctions;
- explicit question of what lies between a function and its superfunction;
- direct conceptual prior art for the operation-space version of fractional rank.

---

## 107. 2007 low-base cosine thread

“Tetration below 1.”

URL:

https://tetrationforum.org/showthread.php?tid=43

Role:

- explicit \(\cos^2(\pi x/2)\) low-base approximation;
- sinusoidal interpretation;
- discussion of complex-valued continuation.

---

## 108. Wexzal / generalized super-root manuscript

Tetration Forum attachment:

https://tetrationforum.org/attachment.php?aid=1215

Role:

- generalized Lambert-like series inverses for higher super-root problems;
- evidence that the nested-W direction was explored explicitly before this project.

---

## 109. Rubtsov–Romerio hyperoperation reports

A historical PDF is available at:

https://www.rotarysaluzzo.it/Z_Vecchio_Sito/filePDF/Iperoperazioni%20%281%29.pdf

Role:

- hyperoperation terminology;
- zeration;
- hyperroots and superlogs;
- early systematic work on rank and inverse operations.

---

# Part XL — Current / non-peer-reviewed overlap

## 110. Shifa Liu preprints

These should be cited as **working papers, not established results**.

### Meta-Operational Mathematics

https://client.prod.orp.cambridge.org/engage/coe/article-details/69d676b4810b9dcc82f683fa

### Operational Mathematics of Differentiation and Integration

https://www.cambridge.org/engage/coe/article-details/69e7a43c4770e67d92266fc9

Role:

- recent overlap with operation-count continuation and meta-operations;
- useful evidence that the broad theme is active in 2026.

---

## 110a. Nixon, James David — *Analytically Interpolating Addition, Multiplication, and Exponentiation* (2022)

**Added 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §1, §6c).

Tetration Forum manuscript, 24 June 2022 (non-peer-reviewed).

URL:

https://www.tetrationforum.org/attachment.php?aid=1748

DOI: not applicable (forum manuscript).

Role:

- **non-peer-reviewed but directly competing prior art** for the addition→multiplication→
  exponentiation interpolation, and more specific than the §87 thread currently cited: a *single*
  analytic family (“modified Bennet operators”)
  \(x[s]y=\exp^{\circ s}_{y^{1/y}}\!\left(\log^{\circ s}_{y^{1/y}}(x)+y\right)\)
  hitting \(x+y\), \(xy\), \(x^y\) at \(s=0,1,2\);
- solves Goodstein's functional equation
  \(x\langle s\rangle(x\langle s+1\rangle y)=x\langle s+1\rangle(y+1)\) perturbatively about a
  first-order approximation;
- restricted to \(x,y>e\), so \(2[s]2\) lies **outside its domain** and the construction cannot be
  compared against the invariant locus at all (§22.1, §103).

Cite this alongside Urban (§14) wherever the addition→multiplication continuum is discussed.

---

# Part XLI — Key warnings for future writing

## 111. Do not claim the following

Do **not** say:

> We invented fractional hyperoperations.

Do **not** say:

> We invented continuous operation rank.

Do **not** say:

> We discovered the idea of fractionally iterating a rank-raising operator.

Do **not** say:

> We discovered cosine-squared as a low-base tetration shape.

Do **not** say:

> We discovered that complex phase may be needed below base 1.

Do **not** say:

> We invented higher Lambert-W functions for super-roots.

Do **not** say:

> We discovered Lambert-W structure in exponential-tower 2-cycles.

Do **not** say:

> We invented multiplicative or bigeometric calculus.

**Added 2026-08-25** (`literature/deformed_arithmetic_prior_art.md` §6):

Do **not** say:

> We invented a deformed calculus generated from a deformed logarithm.

(Borges, Physica A **340** (2004) 95–101, does the entire program — sum, difference, product,
quotient, power, derivative, integral, chain rules, fundamental theorem — on the power-law path;
Nivanen–Le Méhauté–Wang 2003 independently. See the Part XXVII provenance note.)

Do **not** say:

> We discovered that the arithmetic identity moves with the deformation parameter.

(A moving identity is *forced* for any family with exact endpoints \(a+b\) and \(ab\), and occurs in
Crespo–Montáns, Kaniadakis' field product, Urban and Bennett. See §29.)

Do **not** say:

> We introduced \(2[r]2=4\) as a design criterion for continuous-rank operations.

(Crespo–Montáns state it explicitly as their Condition 11. See §22.1.)

Do **not** say:

> One parameter simultaneously giving \(+\to\times\) and \(\times\to\exp\) is new.

(It is automatic for any generator path; Borges' \(q\)-power and Kaniadakis' \(\kappa\)-power are the
same second-strip scalar action. See §19.)

### The claims that *are* defensible

For contrast, the list the paper may stand on: the **linear generator path** and the constant
\((1-q)\) that takes it outside Naudts' normalization; its **closed forms** (Lambert \(W\) / Wright
\(\omega\)); the **rational rank inverse**; **locus preservation as a theorem**, over the whole locus
and on every strip rather than at a single imposed point; the **closed-form identity curve**
through \(\Omega\) at the exact midpoint; the \(a_\pm(q)\) **bifurcation surfaces**; and the two
theorems of §91 — the **characterization** and the **no-go** — each stated with its hypotheses,
its sharpness statements, and its open case.

---

## 112. Safer novelty language

Use formulations such as:

> We introduce a specific Lambert-W-solvable deformation ...

> Within this deformation we derive ...

> We have not located a prior derivation of the following rank inverse ...

> The result appears to provide a new interpretation of ...

> This construction couples two known ideas in a way that yields ...

> To our knowledge, under the literature search described here ...

and always distinguish “not found” from “proven novel.”

---

# Part XLII — Research questions ledger

The following questions are intended to structure the next stage.

## Q01. Canonical rank coordinate

**Question.** Can a variational or geometric principle select a unique path from identity to logarithm?

**Next action.** Compare linear interpolation, fractional-exp conjugacy, and function-space geodesics.

**Status.** OPEN

---

## Q02. Gauge freedom

**Question.** What is the correct quotient space of generators under nonzero scalar rescaling?

**Next action.** Formalize stationary multiplication on the quotient.

**Status.** OPEN

---

## Q03. C2 matching

**Question.** What conditions are imposed by second-order rank smoothness at multiplication?

**Next action.** Derive endpoint Hessian constraints.

**Status.** OPEN

---

## Q04. C-infinity matching

**Question.** Can a smooth rank clock make the local hierarchy C-infinity at integer ranks without becoming flat in a pathological way?

**Next action.** Study bump/smoothstep parameterizations.

**Status.** OPEN

---

## Q05. Analytic rank

**Question.** Can the rank dependence be real-analytic across multiplication?

**Next action.** Stationarity may create strong rigidity conditions.

**Status.** OPEN

---

## Q06. Rank monotonicity

**Question.** For fixed a,b, is q -> A_q(a,b) monotone?

**Next action.** Determine regions and counterexamples.

**Status.** OPEN

---

## Q07. Second-strip monotonicity

**Question.** For fixed a,b, is q -> M_q(a,b) monotone?

**Next action.** Map rank inverse multiplicity.

**Status.** OPEN

---

## Q08. Rank spectrum topology

**Question.** Can rank spectra contain disconnected sets, intervals, or Cantor-like structures at higher ranks?

**Next action.** Begin with numerical experiments.

**Status.** OPEN

---

## Q09. Degenerate curves

**Question.** Classify all triples for which A_q(a,b) is q-independent.

**Next action.** First strip gives a+b=ab.

**Status.** OPEN

---

## Q10. Second-strip degeneracy

**Question.** Classify ab=a^b and its consequences for rank spectra.

**Next action.** Analyze branches and symmetry.

**Status.** OPEN

---

## Q11. Higher-strip degeneracy

**Question.** Does 2[r]2=4 survive every recursively generated fractional strip?

**Next action.** This is a major consistency test.

**Status.** OPEN

---

## Q12. Negative rank

**Question.** Should signed rank encode the right inverse, the base inverse, or rank-raising inversion?

**Next action.** Probably requires separate notation.

**Status.** OPEN

---

## Q13. Identity rank

**Question.** Can H_0(a,b)=a be made compatible with a modified recursion?

**Next action.** Compare to Goodstein successor rank.

**Status.** OPEN

---

## Q14. Zeration comparison

**Question.** How does the identity-rank proposal compare mathematically with Rubtsov-Romerio zeration?

**Next action.** Do not conflate them.

**Status.** OPEN

---

## Q15. Complex domain

**Question.** What is the minimal Riemann surface for Phi_q^{-1}?

**Next action.** Track Lambert-W branches explicitly.

**Status.** OPEN

---

## Q16. Branch continuity in q

**Question.** How should Lambert-W branches be transported as q varies?

**Next action.** Necessary for complex rank continuity.

**Status.** OPEN

---

## Q17. Upper bifurcation

**Question.** Prove global meaning of a_+(q), not merely local fixed-point existence.

**Next action.** Compare to Shell-Thron/Kneser regions.

**Status.** OPEN

---

## Q18. Lower bifurcation

**Question.** Prove the a_-(q) curve is the actual onset of a stable two-cycle under relevant conditions.

**Next action.** Use one-dimensional dynamics.

**Status.** OPEN

---

## Q19. General period doubling

**Question.** Does the deformed family produce a Feigenbaum cascade for sufficiently low bases?

**Next action.** Numerically explore f_{q,a}.

**Status.** OPEN

---

## Q20. m-cycles

**Question.** Can m-cycle state lifts be integrated consistently into fractional height?

**Next action.** Use cyclic permutation eigenmodes.

**Status.** OPEN

---

## Q21. Phase observables

**Question.** Which real observable of the complex phase lift should define the scalar hyperoperation?

**Next action.** Real part, magnitude, probability-like projection, or another invariant?

**Status.** OPEN

---

## Q22. Minimal winding

**Question.** Can minimal winding be promoted from heuristic to an axiom selecting the zero-tetration phase?

**Next action.** Study uniqueness under homomorphism constraints.

**Status.** OPEN

---

## Q23. Zero-base limit

**Question.** Does an appropriately normalized q=1 low-base Kneser/two-cycle continuation converge to the swap-matrix phase lift?

**Next action.** This would strongly justify cos^2.

**Status.** OPEN

---

## Q24. Comparison with Corless cycles

**Question.** Translate Corless-Jeffrey-Joby cycle parameterization into p,r and swap-coordinate notation.

**Next action.** Determine exact overlap.

**Status.** OPEN

---

## Q25. Hyper-Lambert genealogy

**Question.** How does Galidakis HW relate to the nested inverse family generated by finite super-roots?

**Next action.** Build explicit dictionary before new notation.

**Status.** OPEN

---

## Q26. Mezo generalized W

**Question.** Which of our inverse equations fall into Mezo-Baricz generalized Lambert classes?

**Next action.** Avoid redundant special functions.

**Status.** OPEN

---

## Q27. Midpoint identity

**Question.** Are there arithmetic or dynamical characterizations of Omega beyond being e_{1/2}?

**Next action.** Check fixed points and neutral-element flows.

**Status.** OPEN

---

## Q28. Deformed factorial uniqueness

**Question.** Is the Gamma-based continuation of F_q canonical under a q-log-convexity axiom?

**Next action.** Formulate a Bohr-Mollerup analogue.

**Status.** OPEN

---

## Q29. Deformed Barnes G

**Question.** What is the next discrete antiderivative of the q-factorial?

**Next action.** Construct rank-deformed Barnes-type functions.

**Status.** OPEN

---

## Q30. Infinite q-fold convergence

**Question.** Develop absolute/conditional convergence theory in Phi_q coordinates.

**Next action.** Transport classical series theorems carefully.

**Status.** OPEN

---

## Q31. Rearrangement

**Question.** What is the analogue of the Riemann rearrangement theorem for A_q-fold series?

**Next action.** Coordinate conjugacy should give a direct answer.

**Status.** OPEN

---

## Q32. q-zeta

**Question.** What natural zeta-like functions arise from rank-deformed folds?

**Next action.** Distinguish coordinate transports from genuinely new analytic objects.

**Status.** OPEN

---

## Q33. q-polylog

**Question.** Can the polylogarithm be transported through A_q in a useful rank-aware way?

**Next action.** Potential special-function genealogy.

**Status.** OPEN

---

## Q34. Derivative spectrum

**Question.** For a fixed f,x, can one solve D_q f(x)=y explicitly for q?

**Next action.** This would define a calculus-rank inverse.

**Status.** OPEN

---

## Q35. Integral spectrum

**Question.** Similarly, can operation rank be inferred from a generalized integral value?

**Next action.** Potential inverse-calculus concept.

**Status.** OPEN

---

## Q36. Product-rule transport

**Question.** Separate laws involving M_q from laws involving B_q.

**Next action.** Do not confuse scalar action and field multiplication.

**Status.** OPEN

---

## Q37. Field/hyperoperation fork

**Question.** Can the B_q vs M_q split be formulated categorically?

**Next action.** Maybe internal multiplication vs module action.

**Status.** OPEN

---

## Q38. Exponentiation boundary theorem

**Question.** Can one prove that commutative field continuation and Goodstein scalar recursion must diverge at exponentiation under broad axioms?

**Next action.** Potential conceptual theorem.

**Status.** OPEN

---

## Q39. Aczel uniqueness

**Question.** Within associative monotone operations, what extra conditions single out Phi_q?

**Next action.** Use additive-generator representation.

**Status.** OPEN

---

## Q40. Urban comparison

**Question.** Numerically and analytically compare Construction A with Urban addiplication.

**Next action.** Focus on invariant preservation and rank smoothness.

**Status.** OPEN

---

## Q41. Crespo comparison

**Question.** Compare midpoint A_{1/2} with Crespo-Montans H_{3/2}.

**Next action.** Associativity difference may be informative.

**Status.** OPEN

---

## Q42. Bennett comparison

**Question.** Relate B_q endpoint and Bennett hierarchy precisely.

**Next action.** Potential field-preserving ladder.

**Status.** OPEN

---

## Q43. Sigma-flow compatibility

**Question.** Can Construction A be embedded into an actual fractional iteration of the rank-raising operator Sigma?

**Next action.** This is crucial for global legitimacy.

**Status.** OPEN

---

## Q44. Operator-space metric

**Question.** What topology or metric should be used on the space of binary operations?

**Next action.** Necessary for continuity and geodesic claims.

**Status.** OPEN

---

## Q45. Function-space Abel equation

**Question.** Can an Abel coordinate be built for Sigma itself?

**Next action.** The grand real-rank problem.

**Status.** OPEN

---

## Q46. Analyticity in operands

**Question.** For which q are A_q and M_q analytic on positive reals and complex extensions?

**Next action.** Map singularities.

**Status.** OPEN

---

## Q47. Limit q->0

**Question.** Obtain full asymptotic expansions of A_q and M_q near ordinary arithmetic.

**Next action.** May define infinitesimal rank generators.

**Status.** OPEN

---

## Q48. Limit q->1

**Question.** Obtain asymptotics near multiplication/exponentiation and compare to logarithmic coordinates.

**Next action.** Useful for matching tetration theory.

**Status.** OPEN

---

## Q49. Rank generator PDE

**Question.** Does H(q,a,b) satisfy a differential equation in q?

**Next action.** Differentiate implicit Phi_q relation.

**Status.** OPEN

---

## Q50. Infinitesimal rank operator

**Question.** Can ∂_q at fixed q be interpreted as a derivation on operation space?

**Next action.** Stationary multiplication suggests nontrivial geometry.

**Status.** OPEN

---

## Q51. Curvature

**Question.** Can operation-space curvature quantify why exponentiation is a boundary?

**Next action.** Speculative but mathematically testable after choosing a metric.

**Status.** OPEN

---

## Q52. Branch memory

**Question.** Can hidden branch/phase state be formalized as a fiber over scalar values?

**Next action.** Potential bundle formulation.

**Status.** OPEN

---

## Q53. Cycle bundles

**Question.** For an m-cycle, is the natural hidden state a U(1) phase or finite Fourier fiber?

**Next action.** Clarify minimality.

**Status.** OPEN

---

## Q54. Stochastic interpretation

**Question.** Does |T~|^2 having the same value as Re(T~) at zero base admit a probability interpretation?

**Next action.** Do not overinterpret without structure.

**Status.** OPEN

---

## Q55. Pi consistency

**Question.** Prove equality between the zero-tetration phase constant and classical pi constructions.

**Next action.** Important foundational consistency check.

**Status.** OPEN

---

## Q56. e consistency

**Question.** Compare e from factorial series, extremum of x^{1/x}, and tetration threshold geometry.

**Next action.** Multiple genealogies should agree.

**Status.** OPEN

---

## Q57. i necessity

**Question.** Formalize conditions under which complexification is the minimal extension for inverse closure and orientation reversal.

**Next action.** Connect algebraic and dynamical motivations.

**Status.** OPEN

---

## Q58. Taylor theory

**Question.** Derive ordinary Taylor expansion from fold/factorial calculus, then transport it through Phi_q.

**Next action.** Next planned stage.

**Status.** OPEN

---

## Q59. Euler formula

**Question.** Reconstruct e^{ix}=cos x+i sin x independently from power series and compare to the zero-tetration phase lift.

**Next action.** Strong cross-check.

**Status.** OPEN

---

## Q60. Trig genealogy

**Question.** Determine whether all trig functions can be generated as observables/inverses of zero-tetration phase.

**Next action.** Handle sign and branch state.

**Status.** OPEN

---

## Q61. Differential equations

**Question.** Classify functions that become eigenfunctions of D_q.

**Next action.** Generalize exponential eigenfunction structure.

**Status.** OPEN

---

## Q62. Special constants

**Question.** Build a genealogy graph for Omega, e, pi, Euler gamma, Catalan, Apery, etc.

**Next action.** Mark primitive constructors required.

**Status.** OPEN

---

## Q63. Computability

**Question.** Which generated functions are computable/primitive recursive/analytic?

**Next action.** Connect to recursion theory.

**Status.** OPEN

---

## Q64. Expressive closure

**Question.** What class of functions is generated by successor, composition, recursion, inversion, diagonalization, limits, and phase lifting?

**Next action.** Long-term foundational question.

**Status.** OPEN

---

## Q65. Proof assistant

**Question.** Could integer and low-rank derivations be formalized in Lean/Coq?

**Next action.** Useful before strong claims.

**Status.** OPEN

---

## Q66. Numerical library

**Question.** Implement branch-aware A_q, M_q, rank inverse, fixed points, and cycles.

**Next action.** Needed for reproducibility.

**Status.** OPEN

---

## Q67. Benchmark bases

**Question.** Standardize test bases: 0, e^{-e}, 0.5, Omega, 0.8, 1, 2, e^{1/e}.

**Next action.** Compare regimes.

**Status.** OPEN

---

## Q68. Peer review target

**Question.** Identify journals appropriate for functional equations, iteration theory, or special functions.

**Next action.** Keep first paper narrow.

**Status.** OPEN

---

## Q69. Literature audit

**Question.** Search MathSciNet/zbMATH by exact formulas before submission.

**Next action.** Web search is not sufficient to certify novelty.

**Status.** OPEN

---

# Part XLIII — Equation index

The following is a compact equation index for future reference.

## E1 — Integer hierarchy

\[
H_1(a,b)=a+b.
\]

## E2

\[
H_2(a,b)=ab.
\]

## E3

\[
H_3(a,b)=a^b.
\]

## E4

\[
H_4(a,b)={}^ba.
\]

## E5 — Recursion

\[
H_{r+1}(a,b+1)=H_r(a,H_{r+1}(a,b)).
\]

## E6 — Construction-A coordinate

\[
\Phi_q(x)=(1-q)x+q\ln x.
\]

## E7 — Deformed addition

\[
A_q(a,b)=\Phi_q^{-1}(\Phi_q(a)+\Phi_q(b)).
\]

## E8 — Deformed scalar action

\[
M_q(a,b)=\Phi_q^{-1}(b\Phi_q(a)).
\]

## E9 — Inverse coordinate

\[
\Phi_q^{-1}(s)=\frac1\alpha W(\alpha e^{s/q}),
\qquad
\alpha=\frac{1-q}{q}.
\]

## E10 — Explicit \(A_q\)

\[
A_q(a,b)=\frac1\alpha W(\alpha ab e^{\alpha(a+b)}).
\]

## E11 — Midpoint \(A\)

\[
A_{1/2}(a,b)=W(ab e^{a+b}).
\]

## E12 — Explicit \(M_q\)

\[
M_q(a,b)=\frac1\alpha W(\alpha a^b e^{\alpha ab}).
\]

## E13 — Midpoint \(M\)

\[
M_{1/2}(a,b)=W(a^b e^{ab}).
\]

## E14 — First rank inverse

\[
q=\frac{a+b-n}{a+b-n+\ln(n/ab)}.
\]

## E15 — Second rank inverse

\[
q=\frac{ab-n}{ab-n+\ln(n/a^b)}.
\]

## E16 — Moving identity

\[
e_q=\frac{W(\alpha)}{\alpha}.
\]

## E17 — Omega midpoint

\[
e_{1/2}=W(1)=\Omega.
\]

## E18 — Field-preserving multiplication

\[
B_q(a,b)=\Phi_q^{-1}(\Phi_q(a)\Phi_q(b)).
\]

## E19 — Tetration-strip map

\[
f_{q,a}(y)=\Phi_q^{-1}(y\Phi_q(a)).
\]

## E20 — Fixed point

\[
\frac{\ln L}{L}=\alpha(a-1)+\ln a.
\]

## E21 — Fixed-point multiplier

\[
\lambda=\frac{(1-q)L+q\ln L}{(1-q)L+q}.
\]

## E22 — Upper threshold

\[
a_+(q)=\frac1\alpha W(\alpha e^{\alpha+1/e}).
\]

## E23 — Period-doubling fixed point

\[
L_-(q)=\frac{W(2\alpha/e)}{2\alpha}.
\]

## E24 — Lower threshold

\[
a_-(q)=\frac1\alpha W\left[\alpha\exp\left(\alpha+\frac{\ln L_-}{L_-}\right)\right].
\]

## E25 — Schröder equation

\[
\psi(f(y))=\lambda\psi(y).
\]

## E26 — Fractional iterate

\[
f^{\circ h}(y)=\psi^{-1}(\lambda^h\psi(y)).
\]

## E27 — Two-cycle swap

\[
P=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
\]

## E28 — Fractional swap

\[
P^h=E_++e^{i\pi h}E_-.
\]

## E29 — Complex zero-tetration phase

\[
\widetilde T_0(h)=\frac{1+e^{i\pi h}}2.
\]

## E30 — Real zero-tetration observable

\[
T_0(h)=\cos^2\left(\frac{\pi h}{2}\right).
\]

## E31 — General two-cycle observable

\[
C(h)=r+(p-r)\cos^2\left(\frac{\pi h}{2}\right).
\]

## E32 — Cycle branch function

\[
G_q(x)=(1-q)x^2+q x\ln x.
\]

## E33 — Deformed factorial

\[
\Phi_q(\mathfrak F_q(n))=(1-q)\frac{n(n+1)}2+q\ln(n!).
\]

## E34 — Explicit deformed factorial

\[
\mathfrak F_q(n)=\frac1\alpha W\left(\alpha n!e^{\alpha n(n+1)/2}\right).
\]

## E35 — Infinite q-fold

\[
\bigoplus_{q,k=1}^{\infty}a_k
=
\Phi_q^{-1}\left(\sum_{k=1}^{\infty}\Phi_q(a_k)\right).
\]

## E36 — Exponential series

\[
E(x)=\sum_{n=0}^{\infty}\frac{x^n}{n!}.
\]

## E37 — Exponential homomorphism

\[
E(x+y)=E(x)E(y).
\]

## E38 — Deformed subtraction

\[
a\ominus_q b=\Phi_q^{-1}(\Phi_q(a)-\Phi_q(b)).
\]

## E39 — Rank-deformed derivative

\[
D_qf=\Phi_q^{-1}\left(\frac d{dx}\Phi_q(f)\right).
\]

## E40 — Rank-deformed integral

\[
\mathcal I_q[f;a,b]
=
\Phi_q^{-1}\left(\int_a^b\Phi_q(f(x))\,dx\right).
\]

## E41 — Fully transported derivative

\[
\widehat D_qf
=
\Phi_q^{-1}\left(\frac{d\Phi_q(f)}{d\Phi_q(x)}\right).
\]

---

# Part XLIV — Checkpoint conclusions

## 113. What has actually been accomplished

The project began from a loose idea:

> treat operation rank as a variable and try to place arithmetic, inverse arithmetic, fractional operations, and higher recursion inside one framework.

After several passes, that idea has separated into distinguishable mathematical layers.

The most important conceptual cleanup is that there are several independent continuations:

1. continuation in the recursive operand;
2. continuation in the base operand;
3. continuation in operation rank;
4. inversion in each coordinate;
5. continuation of discrete iteration to real/complex height;
6. lifting of scalar state when iteration is not continuously embeddable on the real line.

Conflating these is the source of many apparent paradoxes.

---

## 114. The strongest local mathematical object

Construction A currently provides the cleanest concrete object:

\[
\Phi_q(x)=(1-q)x+q\ln x,
\]

\[
A_q(a,b)=\Phi_q^{-1}(\Phi_q(a)+\Phi_q(b)),
\]

\[
M_q(a,b)=\Phi_q^{-1}(b\Phi_q(a)).
\]

It is explicit.

It is differentiable on appropriate domains.

It is Lambert-W solvable.

It recovers the correct integer endpoints.

It obeys the adjacent hyperoperation recursion.

It yields explicit operation-rank inversion.

It produces a dynamical family whose tetration endpoint recovers the classical \(e^{-e}\) and \(e^{1/e}\) thresholds.

This is the most defensible mathematical core to formalize first.

---

## 115. The strongest conceptual insight

The hierarchy seems to contain a genuine structural fork:

\[
\text{field-preserving transport}
\quad\text{vs}\quad
\text{recursive scalar action}.
\]

At ordinary multiplication these coincide.

One path remains commutative and associative and leads toward Bennett/non-Newtonian arithmetic.

The other path becomes exponentiation and loses operand symmetry.

This gives a plausible structural explanation of why the familiar field-like identities change character at exponentiation.

---

## 116. The strongest dynamical insight

When the recursive map becomes orientation reversing or periodic, a scalar real continuation is no longer sufficient if one demands a flow-like fractional iteration.

The missing information behaves like phase.

For a period-two cycle, the minimal phase mode is

\[
e^{i\pi h}.
\]

The limiting \(1\leftrightarrow0\) cycle then gives

\[
\widetilde T_0(h)=\frac{1+e^{i\pi h}}2,
\]

whose canonical real projection is

\[
\cos^2\left(\frac{\pi h}{2}\right).
\]

The cosine shape itself is not new.

The state-space derivation remains a potentially useful contribution.

---

## 117. The strongest caution

The history of tetration contains many elegant local constructions that fail to become canonical global definitions.

Therefore the main danger is not algebraic error alone.

It is **nonuniqueness**.

Every proposed interpolation must answer:

> Why this continuation rather than infinitely many others?

The project should therefore prioritize uniqueness principles, invariants, and comparison theorems over generating ever more exotic formulas.

---

## 118. Immediate next step

The recommended next phase is:

1. formalize Construction A carefully;
2. prove all local theorems under explicit domain assumptions;
3. reproduce them symbolically and numerically;
4. compare against Urban, Crespo–Montáns, Bennett, and non-Newtonian arithmetic;
5. perform a MathSciNet/zbMATH-level literature audit;
6. only then draft a narrow preprint.

After that foundation is stable, return to Taylor theory, Euler's formula, and the broader “function genealogy” program.

---

# End of checkpoint

This document should be treated as a living research note.

Equations labeled “potentially novel” are hypotheses about provenance, not certified novelty claims.

The next revision should include formal theorem/proof formatting, numerical notebooks, and a source-by-source comparison matrix.
