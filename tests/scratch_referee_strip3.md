# Adversarial referee: theorems/third_strip.md  (2026-08-25)

Test suite rerun: `./.venv/bin/python tests/test_third_strip.py` -> **13/13 groups pass**.

---

## Item 1 - Prop. 1.3 (lambda strictly increasing bijection (0,a_+) -> (-inf,1))  **CONFIRMED**

(i) C_q'(a)=alpha+1/a>0, C_q(0+)=-inf (ln a -> -inf), C_q(a_+)=1/e by thm:aplus -> increasing
bijection (0,a_+)->(-inf,1/e).  L |-> ln L/L is an increasing bijection (0,e)->(-inf,1/e)
(derivative (1-ln L)/L^2>0).  Principal branch L=e^{-W(-C)}: C<0 => W(-C)>0 => L<1; 0<C<1/e =>
W(-C) in (-1,0) => L in (1,e).  So a|->L increasing bijection (0,a_+)->(0,e).  OK.

(ii) Algebra of g' verified by hand:
  numerator = (beta+q/L)(beta L+q) - beta(beta L+q ln L)
            = beta^2 L + beta q + q beta + q^2/L - beta^2 L - beta q ln L
            = q(2 beta + q/L - beta ln L).                                   <- matches file
B(L)=2beta+q/L-beta ln L, B'=-q/L^2-beta/L<0, B(e)=2beta+q/e-beta=beta+q/e>0, so B>0 on (0,e].
Monotone-decreasing + positive at the right endpoint is exactly the right argument.  OK.
(File's g' formula independently re-derived in test group 3 too.)

(iii) g(L)->-inf as L->0+ (num -> -inf, den -> q>0); g(e)=(beta e+q)/(beta e+q)=1.  Increasing +
continuous + those two limits => bijection (0,e)->(-inf,1).  Composition of two increasing
bijections.  OK.

Listed values all check: lambda=0 <=> Phi_q(L)=0 <=> L=e_q <=> Phi_q(a)=0 <=> a=e_q (and e_q<e
because Phi_q(e)=(1-q)e+q>0); lambda=1-q at a=1 (L=1 since Phi_q(1)=1*Phi_q(1)); lambda=+-1 at
a_+- by thm:aplus/thm:aminus.  a->0+: C_q->-inf, L->0+, lambda->-inf - consistent, and the
proposition's range statement is exactly that.  **No gap found.**

---

## Item 2 - Lem. 2.1 (basin J; 1 in J)  **CONFIRMED**

(1) Delta''=Phi_q''<0 strictly concave OK.  Delta(y)=Phi_q(y)-Phi_q(f(y)) and Phi_q strictly
increasing gives both sign equivalences and identifies zeros with fixed points.  Delta(0+)=-inf OK.

(2) e_q<a<=1: 0<Phi_q(a)<=1-q so Delta'=(1-q)+q/y-Phi_q(a)>=q/y>0.  Delta(+inf)=+inf: linear
coefficient (1-q)-Phi_q(a) > 0 for a<1; at a=1, Delta=q ln y -> +inf.  Both cases covered by the
file.  Unique zero L, L<=1 from Delta(1)=(1-q)-Phi_q(a)>=0 (strict for a<1, so L<1 iff a<1 -
which Prop. 2.3(v) needs and gets).  Monotone-orbit argument: y<L => y<f(y)<f(L)=L, increasing
and bounded, limit is a fixed point in (y,L], i.e. L; symmetric above.  So basin = X, connected,
J=X.  OK.

(3) 1<a<a_+ => C_q(a) in (0,1/e) (C_q(1)=0, C_q increasing, C_q(a_+)=1/e).  Two roots
L in (1,e), L_2=e^{-W_{-1}(-C)}>e.  Delta concave with two zeros => Delta<0 outside [L,L_2],
>0 inside => f>id on (0,L), f<id on (L,L_2), f>id on (L_2,inf).  Matches file.
Multiplier at L_2: g(L)>1 <=> beta L+q ln L > beta L+q <=> ln L>1 <=> L>e, so g(L_2)>1: repelling.
OK.  f increasing with f(L_2)=L_2 and f(0+)=e_q>0 gives f((0,L_2))=(e_q,L_2) subset (0,L_2).
Monotone-orbit argument applies on (0,L_2).  For y>L_2 the orbit is increasing with no fixed point
above L_2, hence -> +inf, so J=(0,L_2) exactly.  OK.

**1 in J for ALL a in (e_q,a_+), including a>1:** yes.  Case (2) J=X.  Case (3) L_2>e>1, so
1<L_2 with room to spare.  The referee's worry is unfounded: L_2>e is forced by the W_{-1} branch
(L_2=e^{-W_{-1}(-C)} and W_{-1}(x)<-1 for x in (-1/e,0)).  Confirmed numerically at
(q,a)=(0.5,1.15) and near the boundary (below).

---

## Item 3 - Thm. 2.2 (Koenigs; the self-contained real proof)  **CONFIRMED with 2 minor gaps**

The estimates are correct.  theta in (lambda, sqrt lambda) nonempty since 0<lambda<1.
|f(L+x)-L| <= lambda|x|+Kx^2 <= theta|x| once Kr <= theta-lambda: the file asserts both bounds
"for |x|<=r" without saying r must be shrunk to enforce the second - harmless, standard.
|psi_{n+1}-psi_n| <= lambda^{-(n+1)} K x_n^2 <= lambda^{-(n+1)} K theta^{2n} r^2
                   = (K r^2/lambda) (theta^2/lambda)^n,  and theta^2<lambda.  Verified.
So psi_n -> psi uniformly on [L-r,L+r], and (S) passes to the limit.  OK.

**Minor gap 3a (psi'(L)=1).**  The file writes "psi'(L) = lim lambda^{-n}(f^{on})'(L) = 1 pass to
the limit".  Uniform convergence of psi_n does *not* transmit derivatives in the real category;
the assertion as written is not justified.  It is repaired in one line by keeping x_n^2 <=
theta^{2n}|x|^2 instead of theta^{2n}r^2:
   |psi(L+x) - x| <= sum_n lambda^{-(n+1)} K theta^{2n}|x|^2 = (K/lambda)(1-theta^2/lambda)^{-1}|x|^2,
which gives differentiability at L with psi'(L)=1 directly.  Recommend inserting that.

**Minor gap 3b (what the real proof does and does not deliver).**  The real-variable argument
gives a *continuous* solution of (S) only.  Two claims in the theorem are not real-variable:
 - real-analyticity of psi.  A uniform limit of real-analytic functions need not be real-analytic;
   analyticity here comes from the *complex* statement (Weierstrass on the holomorphic psi_n),
   exactly the argument that Thm. 4.3 later spells out.
 - uniqueness.  The uniqueness paragraph uses a power series (a_k lambda^k = lambda a_k), i.e. it
   is a holomorphic-category argument.  In the continuous category uniqueness is *false*: for any
   1-periodic P>0, psi~ := psi * P(ln|psi|/ln lambda) also solves (S).  That is precisely the
   wobble of Thm. 3.1(1), so the file cannot afford to blur it.
The theorem *statement* is correct as stated (it says "unique psi holomorphic near L"); it is the
label "*Real-variable proof* on an explicit interval" that overstates.  Suggested fix: call it
"the convergence estimate (real form, reused in §4)" and note that analyticity/uniqueness come
from the holomorphic version.  Nothing downstream breaks: f_{q,a} does extend holomorphically
(the file says so on l.176-177), so Thm. 2.2's complex form applies and psi is real-analytic.

**Does §4 need more than Thm. 2.2 gives?**  Yes, and the file knows it: Thm. 4.3 redoes the whole
estimate with q-uniform constants (K, theta, lambda_*, r all independent of q).  That is the right
architecture; Thm. 2.2 alone would give an r=r(q) that could collapse.

---

## Item 4 - Prop. 2.3 / Prop. 2.5  **CONFIRMED**

Prop. 2.3.  (i) admissible n's are upward closed because (L-r,L+r) is forward invariant
(|f(L+x)-L|<=theta|x|), so consistency by (S) is enough.  (ii) psi'(y)=lambda^{-n}psi'(f^{on}(y))
(f^{on})'(y): all three factors >0 (lambda>0; f'>0 by Lem. 1.1; psi'>0 near L after shrinking r,
legitimate since psi'(L)=1 and psi' is continuous).  (iii),(iv) OK; (v) sign psi(1)=sign(1-L) and
L<1 iff a<1 comes from Delta(1)=(1-q)-Phi_q(a)>0 for a<1 - so the strict inequality Prop. 2.3(v)
needs is available.  **Injectivity really does need f injective on J, i.e. Lem. 1.1 with a>e_q -
correctly flagged in §9's table.**

Prop. 2.5.  All four parts check.
 (2) psi(0+)=lambda^{-1}psi(e_q): needs e_q in J, which holds because e_q<1 (Phi_q(1)=1-q>0) and
     L_2>e>1; and f^{-1}(z)=Phi_q(z)/Phi_q(a) -> 0+ as z -> e_q+.  Negativity from e_q<L
     (Phi_q(L)=L Phi_q(a)>0=Phi_q(e_q)).  OK.
 (3) sup_X psi=+inf via the backward orbit: correct, and it uses uniqueness of the fixed point in
     case (2) ("no finite limit, which would be a fixed point >L").  OK.
 (4) The inequality chain is right: lambda^h|psi(1)| < lambda^{-1}|psi(e_q)|  =>
     h ln lambda < -ln lambda + ln(|psi(e_q)|/|psi(1)|)  => (dividing by ln lambda<0) h > h_e-1.
     h_e<0 because psi(e_q)<psi(1)<0 => ratio>1 => ln>0 => /ln lambda<0.  h_min=h_e-1<-1.  OK.
 One compression: the descent T_q(h-1)=f^{-1}(T_q(h)) implicitly needs f^{-1}(T_q(h)) in J, true
 because T_q(h)<L_2=f(L_2).  Worth one clause.
 **Numerics reproduced independently at (q,a)=(0.5,1.15):** L=1.58116361, lambda=0.790079576,
 psi(1)=-0.450913039, psi(e_q)=-0.661964032, h_e=-1.629463101, h_min=-2.629463101,
 T(h_e)-e_q=2e-38, and psi(1e-12) = lambda^{-1}psi(e_q) = -0.837844759 to 10 digits.  All match
 the file exactly.

---

## Item 5 - Thm. 3.1 (selection)  **CONFIRMED**

(1) w=psi o T is continuous, real, nonvanishing on the interval I, hence of constant sign
(IVT), equal to sign w(0)=sign psi(1) - and psi(1)!=0 is exactly where a!=1 enters.  lambda>0
makes h |-> lambda^{-h}w(h) 1-periodic; ln|.| gives u(h)=h ln lambda+ln|psi(1)|+p(h), p(0)=0.
Sign-tracking is right and is the only place the argument could have slipped: it does not.
The converse direction uses injectivity of psi on J (Prop. 2.3(iii)).  OK.

(2) p = u - (ln lambda) id - ln|psi(1)| is convex-minus-affine, 1-periodic.  Note I+1 subset I
and 0 in I force I superset [0,inf), so p (defined on I) extends uniquely 1-periodically to R -
the form Lemma 1.1 of `wobble_selection.md` is stated in ("p: R -> R 1-periodic, convex on an
interval of length >1").  That one-line remark is not in the file; add it.  Lemma 1.1's own
proof was re-read and is correct (p'_+ nondecreasing, p'_+(x)=p'_+(x+1), overlapping chain).

(3) The argument reproduced in the file is exactly Theorem A(2)'s proof of
`wobble_selection.md` and is correct.  **"Theorem A(2) ... verbatim" is however an overstatement**:
Theorem A is stated for a *second-strip* continuation with F_a=Phi(N(a,b)) and normalization
p(a,1)=0; here the object is p from ln|psi o T| with p(0)=0.  It is the same lemma re-applied,
not the same theorem invoked.  Same for the §0 header's "by verbatim application of ... Theorem A".
Lemma 1.1 *is* applied verbatim.  Recommend: "applying Lemma 1.1 of wobble_selection.md, and
repeating the argument of its Theorem A(2)".

(4) Equivalences OK ([B,inf) has infinite length; I superset [0,inf) makes the proviso vacuous).

**a=1 exclusion is justified and honestly handled.**  At a=1, L=1=T(0), so "values in J\{L}"
with T(0)=1 is vacuous, and Rem. 3.3's counterexample w(h)=lambda^h sin^2(pi h) is genuine:
w(h+1)=lambda^{h+1}sin^2(pi h+pi)=lambda w(h), w(0)=0, w>=0 lies in psi(X)=(lambda^{-1}psi(e_q),
+inf) (J=X since a=1<=1), so T=psi^{-1}(w) is a continuous solution != 1.  Correct.

**Consistency check:** T_q itself satisfies the hypotheses (lambda^h psi(1)!=0 for a!=1, so
T_q != L), so the theorem is not vacuous.  And T_lin (a<1) stays strictly above L: verified
numerically, min over [0,1] is a=0.8 > L=0.7332492, and forward iterates stay above L.  Its
defect p is 1-periodic with p(0)=0, p(0.5)=0.2229079295, p(1.5)=p(2.5)=same to 12 digits,
p(0.25)=p(3.25)=0.1388066046.  So the group-5 claim reproduces exactly.

*Small imprecision:* Cor. 3.2's coordinate-free form uses alpha^{-1}, which exists only on one
component of J\{L} (alpha=ln|psi|/ln lambda is monotone on each side of L separately).  Say so.

---

## Item 7 - Prop. 5.1 (a_+(q) expansion)  **CONFIRMED (but the numeric annotation is WRONG)**

The proof is correct and self-contained: epsilon=a_+-1 satisfies alpha*epsilon = 1/e -
ln(1+epsilon) <= 1/e, giving epsilon <= 1/(e alpha) -> 0; feeding ln(1+epsilon)=O(epsilon)=
O(1/alpha) back gives epsilon = 1/(e alpha) + O(alpha^{-2}) and 1/alpha=q/(1-q),
O(alpha^{-2})=O(q^2).  The parenthetical W(z)=ln z - ln ln z + O(ln ln z/ln z) is the standard
large-z asymptotic and z=alpha e^{alpha+1/e} -> inf, so the remark is sound; the direct argument
is used, so nothing rests on it.  e_q: alpha e_q = -ln e_q, and e_q >= c>0 along alpha -> inf is
contradictory.  Regime-(A) degeneration to (0,1) follows since e_q -> 0 and a_+ -> 1.

**MUST FIX (factual error).**  The numerics line reads "at q=10^{-3}, a_+=1.00036787951 against
1+q/(e(1-q))=1.00036824769, a discrepancy 3.7e-10 ~ 0.37 q^2."  Both a_+ values are right, but
the discrepancy is **3.68e-7**, not 3.7e-10 (0.37 q^2 = 3.7e-7 - the "~0.37 q^2" gloss is what is
consistent, the exponent is a typo).  Independently recomputed at 40 dps:
   q=1e-2: disc=3.7092e-5, disc/q^2=0.37092
   q=1e-3: disc=3.6818e-7, disc/q^2=0.36818
   q=1e-4: disc=3.6791e-9, disc/q^2=0.36791
(clean O(q^2) with constant -> ~0.3679 = 1/e - 1/(2e)?  in any case 0.368.)
(The empirical constant 0.36788 is 1/e to 5 digits, so a_+ = 1 + q/(e(1-q)) - q^2/e + O(q^3).)

---

## Item 6 - Thm. 4.5 (q -> 1)  **CONFIRMED; 4 pieces of loose bookkeeping, no substantive gap**

(i) **Holomorphic dependence.**  Lem. 4.2 is correct.  G(q,s,z)=(1-q)z+q ln z-s has
partial_z G = (1-q)+q/z = 1/L_1 != 0 at (1, ln L_1, L_1), and ln L_1 = L_1 ln a because
a^{L_1}=L_1 - so the file's base point "(1, L_1 ln a, L_1)" is the right one.  Holomorphic IFT
gives Phi_q^{-1} holomorphic in (q,s) with Phi_1^{-1}=exp, hence F(q,y)=Phi_q^{-1}(y Phi_q(a))
with F(1,y)=a^y.  H(q,L)=F-L has partial_L H(1,L_1)=lambda_1-1 != 0 since lambda_1<1, so L(q),
lambda(q) are holomorphic.  (3) is an open condition at q=1 since lambda_1<sqrt(lambda_1).
All correct.  For real q near 1 one does need e_q<a<a_+(q): e_q -> 1^- and a_+(q) -> e^{1/e}
from below, so this holds for q close to 1 - the file uses it in Step 3 but never states it as a
standing fact.  Worth one clause.

(ii) **Uniform radius.**  Yes, this is exactly what Thm. 4.3 supplies, and the estimate chain is
correct and q-uniform:  |b_k| <= M/(2rho)^k (Cauchy) => |F(q,L(q)+x)-L(q)-lambda x| <= K|x|^2
with K=M/(2 rho^2) for |x|<=rho (sum_{k>=2} M t^k with t=|x|/(2rho)<=1/2 gives
M|x|^2/(4rho^2) * 2);  theta in (lambda^*, sqrt(lambda_*));  r=min{rho,(theta-lambda^*)/K}
forces theta-contraction; then |Psi_{n+1}-Psi_n| <= (K r^2/lambda_*)(theta^2/lambda_*)^n with
theta^2/lambda_*<1.  Uniform in (q,x); each Psi_n holomorphic; Weierstrass.  Correct.
K and theta are independent of q, and lambda(q) is bounded away from 0 and from
sqrt(lambda_*) - precisely the two uniformities the referee asked about.  Both present.

  *Loose bookkeeping 6a.*  "Cauchy's estimates on Dbar(L_1,2rho) give M with
  |F(q,L(q)+x)-L(q)|<=M for |x|<=2rho" - (a) that is a sup bound on a compact set, not a Cauchy
  estimate (Cauchy enters at the next line, for b_k); (b) L(q)+x for |x|<=2rho need not lie in
  Dbar(L_1,2rho) since L(q)!=L_1.  Fix: shrink delta so |L(q)-L_1|<=rho/2 and state the bound on
  Dbar(L(q), 3rho/2) subset Dbar(L_1,2rho).  Purely cosmetic; constants unaffected.

(iii) **psi_q -> psi_1  ==>  T_q -> T_1.**  The inverse-function step is correct:
|partial_x Psi - 1| <= 1/2 on Dbar(0,r') (uniform continuity of partial_x Psi on the compact
Q x Dbar(0,r/2), plus partial_x Psi(q,0)=1) gives injectivity and image containing D(0,r'/4)
(via |Psi| >= |x|/2, Rouche); then
   (1/2)|sigma(q,w)-sigma(1,w)| <= |Psi(1,sigma(q,w)) - Psi(q,sigma(q,w))| <= O(|q-1|)
because Psi(1,sigma(q,w)) - w = Psi(1,sigma(q,w)) - Psi(q,sigma(q,w)).  Correct as written.

(iv) **"locally uniformly on (-1,inf)" is genuinely established, not just h>=0.**  Step 3 is the
part that does it and it works: for [c,d] subset (-1,inf) pick m with c+m>=h_0; for j>=1 every
h in [c+j,d+j] has h >= c+1 > 0, so T_1(h)>T_1(0)=1 (T_1 increasing since a>1), the values sit in
a compact K_j with min K_j > 1 > e_q for q near 1, and the *exact* inverse (1.1),
T_q(h-1)=Phi_q(T_q(h))/Phi_q(a), is available and Lipschitz in (q,z) near {1} x K_j because
Phi_q(a) -> ln a != 0.  Finitely many steps, so the O(1-q) constant depends on [c,d].
  *Loose bookkeeping 6b.*  Writing T_q(h-1)=f^{-1}(T_q(h)) presumes T_q(h-1) is in the domain;
  it is, because T_q(h) < L_2 = f(L_2) implies f^{-1}(T_q(h)) in J - one clause, missing.

(v) **The O(1-q) rate** is Lipschitz-in-q from holomorphy (Cauchy estimate for partial_q Psi on
{|q-1|<=delta/2}), **uniform on |x|<=r** and then, via Steps 1-2, uniform on h>=h_0; Step 3
propagates it to each compact [c,d] with a constant depending on [c,d].  It is *not* uniform up
to h=-1, and the file does not claim that.  Numerically confirmed: at a=1.2, q=0.999,
(T_q-T_1)/(1-q) = 1.05 at h=-0.5, 4.04 at h=-0.9, 5.29 at h=-0.99 - the constant does blow up
as h -> -1^+, exactly as "compacta of (-1,inf)" allows.
  *Loose bookkeeping 6c.*  |lambda(q)^h - lambda_1^h| <= h theta^{h-1}|lambda(q)-lambda_1| is a
  real-variable MVT bound; for the *complex* q needed by Rem. 4.6 one must say lambda(q)^h means
  e^{h Log lambda(q)} with lambda(q) near lambda_1>0, and re-run the bound as
  <= h (lambda^*)^h |Log lambda(q) - Log lambda_1|.  Same conclusion.
  *Loose bookkeeping 6d.*  The last sentence of Thm. 4.5 ("the same proof, carrying a as a second
  parameter, gives local uniformity in (a,h)") is asserted, not carried out.  It is routine, but
  it should be labelled as a sketch or demoted to a remark.

**Numerics reproduced:** (T_q(0.5)-T_1(0.5))/(1-q) -> -0.11683 (a=1.2) and -0.13336 (a=1.4)
over q in {0.99,0.999,0.9999}; the file quotes -0.117 and -0.133.  Match.

---

## Item 8 - Prop. 7.1 (T_lin corner; f'(1)<1; a_+<e)  **CONFIRMED, one wrong index**

(1) D(a):=Phi_q(a)-Phi_q'(a)=(1-q)(a-1)+q(ln a - 1/a) has D'=(1-q)+q(1/a+1/a^2)>0, so D is
strictly increasing.  At a_+ the fixed point is L=e, so Phi_q(a_+)=Phi_q(e)/e=(1-q)+q/e and
Phi_q'(a_+)=(1-q)+q/a_+, hence D(a_+)<0 <=> a_+<e.  **The a_+<e argument is airtight and does
not need monotonicity of a_+:** C_q is increasing and C_q(e)=alpha(e-1)+1 > 1 > 1/e = C_q(a_+),
so a_+<e for every q in (0,1).  Then D<0 on (0,a_+) and f'(1)=Phi_q(a)/Phi_q'(a) in (0,1).
Numerically: sup over a in (e_q,a_+) of f'(1) is 0.9645 at q=0.05, 0.7399 at q=0.5, 0.5289 at
q=0.999 - always <1; a_+(q) rises monotonically from 1.0000004 (q=1e-6) to 1.4446672
(q=1-1e-6) < e^{1/e} < e.

(2) Corner formula re-derived independently:
  T_lin'(n^+) = (f^{on})'(1)(a-1),  T_lin'(n^-) = (f^{o(n-1)})'(a)(a-1),
  (f^{on})'(1) = (f^{o(n-1)})'(a) f'(1)  =>  jump = (a-1)(f^{o(n-1)})'(a)(f'(1)-1).
Matches the file exactly, and the sign statement follows.  Values reproduced:
  (0.5,0.8): +0.148724, +0.0367581, +0.00899862   (file +0.149, +0.037, +0.009)
  (0.5,1.15): -0.0465191, -0.0333988, -0.024608   (file -0.047, -0.033, -0.025)
T_lin''(-0.7) at (0.5,0.8) = -0.0784759 (file -0.078).  All confirmed.

**MINOR ERROR.**  Prop. 7.1(2) says "T_lin is strictly convex on each [n,n+1], n>=0".  On
[0,1] T_lin is **affine** (1+h(a-1)), not strictly convex; f^{o0}=id is not strictly convex.
Should read n>=1 (with "affine on [0,1]").  Nothing downstream breaks: (3) only needs convex-
on-each-piece + upward corners, and (4) only needs strict convexity on one side of n>=1.

(3)/(4) correct.  Note (3)'s conclusion holds however T_q behaves: either T_q is convex too
(two convex solutions) or it is not (the axiom excludes T_q) - in both cases plain convexity
fails to select T_q.  The file's phrasing leans on T_q's convexity, which is only NUMERICAL
(reproduced: T_q''>0 at h=-6,-3,0,2,5,10 for (0.5,0.8); T_q''<0 for (0.5,1.15)).  A one-clause
strengthening would make (3) independent of that numeric.

---

## Item 9 - Props. 7.2-7.4 (regime B)  **7.2 CONFIRMED; 7.3 CONFIRMED-modulo-well-definedness**

Preamble to §7.2 is correct: in psi'(y)=lambda^{-n}psi'(f^{on}(y))(f^{on})'(y) both lambda^{-n}
and (f^{on})' have sign (-1)^n, so psi'>0.  L<e_q<1 because Phi_q(L)=L Phi_q(a)<0.

**Prop. 7.2** is correct and the proof is the right two lines (w real, continuous, nonvanishing
on an interval => constant sign; w(h+1)=lambda w(h), lambda<0, contradiction).
*Precision gap:* the statement writes "T: I -> J\{L}" without recalling that I must satisfy
I+1 subset I (from (R3) §0) - otherwise, for I of length <1, no contradiction arises.  One clause.
*Second gap:* **§7.2 never defines J in regime (B)**, and Lem. 2.1 (which does define it) is
proved only for a>e_q.  In (B), f is decreasing so f^2 is increasing and the same monotone-orbit
argument applies to f^2; that gives the basin, but it is not written.  Also "psi(1)>0" presumes
1 in J, which is asserted, not shown.  Both hold - verified numerically at q=0.5 for
a in {0.05,0.2,0.4,0.55}: the forward orbit of 1 converges to L to 1e-20 in every case.

**Prop. 7.3** the identities are **exact, not numerical**: with Log lambda = ln rho + i pi,
lambda^h = rho^h e^{i pi h}, so |psi(T(h))| = rho^h psi(1) and arg psi(T(h)) = pi h are pure
definition-chasing; |1+e^{i theta}|^2 = 2+2cos theta gives cos^2(pi h/2).  All correct.
Reproduced at (q,a)=(0.5,0.2): L=0.3903877 (file 0.39039), psi(1)=0.50371303>0,
T(0.5)=0.36539976+0.31072386i (file 0.365400+0.310724i), |psi(T)|-rho^h psi(1)=0 and
arg-pi h = 0 identically, T(1)-a and T(2)-f(a) at 1e-40.
**LABEL ISSUE (must address).**  Prop. 7.3 is tagged PROVED, but the object T_q(a,h) :=
psi^{-1}(rho^h e^{i pi h} psi(1)) is only defined once psi^{-1} is single-valued along that
spiral - which is exactly one of the two gaps Prop. 7.4 declares "not done".  So Prop. 7.3 is
"PROVED given the branch is well defined", and the identities are then tautological.  Either
prove a well-definedness lemma (continuation in h through the explicit inverse (1.1), showing
the orbit never meets the log cut) or tag Prop. 7.3 accordingly.

**Prop. 7.4** the Laurent argument is right (P(h)=Q(e^{2 pi i h}), two removable singularities).
Two imprecisions: (a) "bounded on C - **equivalently** |P(h)|=o(e^{2 pi |Im h|})" - these are not
equivalent growth conditions (the second is strictly weaker); they are only equivalent *as
selection axioms*, which is `wobble_selection.md` Rem. 0.4's own caveat and should be said.
(b) "A one-sided bound kills only the k>0 branches": |e^{2 pi i k(x+iy)}| = e^{-2 pi k y}, so a
bound as y -> +inf (the upper half-strip, i.e. axiom (K+) of `wobble_selection.md`) kills k<0,
and a bound as y -> -inf kills k>0.  The sentence is correct only for the *lower* half-strip and
therefore conflicts with the sibling file's (K+) convention.  State which side.

---

## Item 10 - Labels, citations, test coverage

### Label honesty - mostly excellent, three defects

1. **Prop. 5.3 carries two contradictory tags in its own three lines**: the heading says
   "(q->0; **PARTIAL**)" and the next sentence says "*Status:* **NUMERICAL**".  §0 and the §9
   table both say PARTIAL.  Per the file's own key, PARTIAL = "proof modulo a stated gap";
   Rem. 5.4(b) does isolate a gap ((i) equicontinuity + (ii) a fixed convexity interval), so
   PARTIAL is defensible - but the "*Status:* NUMERICAL" line must go or be rewritten as
   "the convergence itself is currently only NUMERICAL".  **Must fix (internal contradiction).**
2. **Prop. 7.3 PROVED** presupposes the well-definedness that Prop. 7.4 lists as a gap (above).
3. **Thm. 2.2's "real-variable proof"** proves less than the theorem states (analyticity and
   uniqueness are holomorphic-category facts; psi'(L)=1 needs the sharper x_n^2<=theta^{2n}|x|^2
   estimate).  The *statement* is fine; the proof label overstates.  Everything downstream is
   safe because f_{q,a} does extend holomorphically and the file says so.

Everything else is honest, and unusually so: §4's "constant not explicit", §6's right tangent as
NUMERICAL against a PROVED left tangent, §5's "Scope consequence" killing the tempting global
"$T_q$ interpolates $a^h$" claim, §8's explicit out-of-scope list, Rem. 3.4's refusal to claim
Kuczma-domination, Rem. 5.4's naming of the exact missing estimate, and the note that Rem. 5.4's
hypothesis (ii) is *false* on all of R.  Two smaller overstatements:
* §0 header and Thm. 3.1(3): "**verbatim** application of ... Theorem A" - Lemma 1.1 is verbatim;
  Theorem A is restated for a different object (second-strip F_a vs third-strip ln|psi o T|).
* Cor. 1.4's regime-(C) row asserts "attracting 2-cycle" inside a PROVED corollary; §8 correctly
  tags it NUMERICAL.  (It is in fact provable in one line: f decreasing => f^2 increasing =>
  every f^2-orbit is monotone => no attractor of period >2; verified numerically down to
  a = 1e-20 * a_-(q), where |mult_2| = 2e-10.  Worth upgrading rather than hedging.)

### Citations - used for what they contain

* **Koenigs 1884**, Ann. Sci. Ec. Norm. Sup. (3) **1**, suppl. 3-41: correct venue/pages.
* **Milnor, 3rd ed., Thm. 8.2 (Koenigs Linearization)**: correct to the best of my knowledge, and
  the file conservatively marks it "to verify at source".  Fine.
* **KCG 1990**: Thm. 2.2 says "the volume was not accessible"; `prior_art_round2.md` says the
  **Cambridge ToC was verified** (Ch. 2 pp. 51-95; Ch. 9 Abel pp. 365-388).  Not a contradiction
  (ToC != text) but the two files should be phrased consistently; Rem. 3.4 already uses the ToC.
* **Szekeres 1958**: used for the *construction* of T_1 only, explicitly "no convexity criterion",
  matching `prior_art_round2.md`'s "the word convex does not occur".  Correct and disciplined.
* **Kuczma 1965**: correctly identified as the **parabolic** case (the hypothesis
  lim f(x)/x = 1), correctly declared disjoint from Thm. 3.1's hyperbolic case, and correctly
  flagged as not obtained at source (quoted via Finch arXiv:2503.00579v2).  Rem. 3.4 is the most
  scrupulous paragraph in the file.
* **Hooshmand 2006**: `prior_art_round2.md` ends its entry with "*(Per-base hypotheses unverified
  at source.)*" - **that caveat is dropped in §7.1**, which states flatly that his axiom "picks
  T_{lin}".  Carry the caveat.  (The claim itself is consistent with the abstract-level evidence,
  and note his equation is f(x)=a f(x-1) / the exp_a-Abel equation, i.e. an *analogue*, not a
  direct application - §7.1 does say "analogue", which is right.)
* **no_go.md Cor. 3.6 / Rem. 3.7**: Prop. 6.1 uses only the tangent formula and explicitly
  disclaims the vanishing conclusion.  Verified independently: differentiating
  Phi_q(M)=b Phi_q(a) at q=1 gives partial_q M = M[b u_1(a) - u_1(M)] with M=a^b and
  u_1=ln - id, i.e. a^b(a^b-ab).  All five table values reproduce to 8 digits
  (0.3232233, -0.14016504, 0.44222912, -1.1384853, 0.094932815).

### Test coverage (`tests/test_third_strip.py`, 13 groups, all pass on rerun)

Good coverage of §§1-4 and §7.  Gaps:
* **Lem. 2.1(3) is untested**: no group computes L_2 = e^{-W_{-1}(-C_q(a))}, checks L_2>e, its
  multiplier >1, or that J=(0,L_2).  This is the one structural claim in §2.1 with no numeric
  backing.  (I verified it: (0.5,1.15) -> L=1.5811636, L_2=6.4136265, lam(L_2)=1.1157901;
  (0.25,1.05) -> L_2=12.840824; and at a=(1-1e-8)a_+(0.5) the pair is 2.71734/2.71922 straddling
  e, as the merge predicts.)
* The a_+ expansion test (l.193) uses tolerance **50 q^2**, which does not pin the constant -
  which is why the "3.7e-10" typo in Prop. 5.1's numerics survived.  Tighten to ~0.5 q^2.
* `t05_theorem24` is a stale name (the memo's "Theorem 2.4" = this file's Theorem 3.1).
* Nothing tests Prop. 2.3(iv) (psi(J) an open interval) or the sign statement (v) directly,
  though t04b covers the consequences.

---

## Verdict

| # | Item | Verdict |
|---|---|---|
| 1 | Prop. 1.3 (monotonicity, bijectivity, a->0+) | **CONFIRMED** |
| 2 | Lem. 2.1 (Delta concave, sign pattern, J, 1 in J incl. a>1) | **CONFIRMED** |
| 3 | Thm. 2.2 (Koenigs, self-contained real proof) | **CONFIRMED**, 2 minor gaps (psi'(L)=1; real proof != analyticity/uniqueness) |
| 4 | Prop. 2.3 / 2.5 (injectivity, psi(J), h-domain, h_min) | **CONFIRMED**, numerics exact |
| 5 | Thm. 3.1 (selection, Theorem A application, a=1) | **CONFIRMED**, "verbatim" overstated |
| 6 | Thm. 4.5 (q->1, holomorphy, uniform radius, rate, (-1,inf)) | **CONFIRMED**, 4 bookkeeping slips |
| 7 | Prop. 5.1 (a_+ expansion) | **CONFIRMED**; numeric annotation **FLAWED** (3.7e-10 -> 3.68e-7) |
| 8 | Prop. 7.1 (corner, f'(1)<1, a_+<e) | **CONFIRMED**; "n>=0" should be "n>=1" |
| 9 | Props. 7.2-7.4 (regime B) | 7.2/7.3 **CONFIRMED**; 7.3's label is conditional on 7.4's gap; 7.4's one-sided-bound side is wrong/ambiguous |
| 10 | Labels, citations, tests | Honest overall; 3 label defects, 1 dropped caveat, 3 test gaps |

**Recommendation: MINOR REVISION.**  No theorem in the file is wrong.  The two things that must
change are a numeric typo (Prop. 5.1) and a self-contradictory status tag (Prop. 5.3); the rest
is tightening.  This is a notably careful document - the honest-calibration remarks (3.4, 4.6,
5.4, 7.1's numerical complements, §8, §9) are doing real work and should be preserved verbatim.
