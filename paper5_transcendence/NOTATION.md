# Notation Guide for `paper5_transcendence`

All macros are defined in `main.tex` and must not be redefined inside `sections/*.tex`.

## Ambient differential fields and operators (Part I)
- $\M$ (`\M`): differential field of germs of meromorphic functions at a basepoint $x_0 \in (0,\infty)$, with derivation $' = d/dx$ (and $\dot{} = d/dt$ in the forward variable $t$) and constant field $\C$.
- $\overline{K}$: relative algebraic closure of a subfield $K \subseteq \M$ inside $\M$.
- $K\langle f \rangle$: differential field generated over $K$ by $f$ and all its derivatives.
- $\trdeg_K L$ (`\trdeg`): transcendence degree of a field extension $L/K$.
- $\ecl(\C(x))$ (`\ecl`): exponential algebraic closure of $\C(x)$ inside $\M$ (in the sense of Kirby 2010).

## Nested exponentials and iterated Lambert functions (Part I)
- $N_0(t) = t$, $N_k(t) = t\,e^{N_{k-1}(t)}$ ($k \ge 1$): $k$-fold nested exponential.
- $E_0(t) = 1$, $E_k(t) = e^{N_{k-1}(t)}$ ($k \ge 1$): exponential tower coordinates, so $N_k(t) = t E_k(t)$.
- $R_0 = 1$, $R_k = 1 + t E_{k-1} R_{k-1} \in \Z[t, E_1, \dots, E_{k-1}]$: derivative polynomials ($\dot{N}_k = E_k R_k$).
- $B_0 = \C(t)$, $B_k = \C(t, E_1, \dots, E_k)$: forward exponential tower fields.
- $\alpha_k = \ddot{N}_k / \dot{N}_k = \dot{N}_{k-1} + \dot{R}_k / R_k \in B_{k-1}$ (Section 3 only; in Construction A sections, $\alpha_q := (1-q)/q$).
- $W_n = N_n^{-1}$ ($n \ge 1$): $n$-th iterated Lambert function ($W_1 = W$ is the principal Lambert $W$ function).
- $\sroot_{n+1} = \exp \circ W_n \circ \ln$ (`\sroot`): $(n+1)$-th super-root (inverse of $y \mapsto y \uparrow\uparrow (n+1)$ on $(1,\infty)$).

## Function classes and Ritt chains (Part I)
- $\Elem$ (`\Elem`): classical elementary functions over $\C(x)$.
- $\Elem(W_S)$: union of all $W_S$-elementary towers over $\C(x)$ inside $\M$, for any subset $S \subseteq \Z_{\ge 1}$.
- $\Elem(W_1) = \Elem(W)$, $\Elem(W_1, \dots, W_M)$, $\Elem(W_{\Z_{\ge 1}}) = \bigcup_{S \subseteq \Z_{\ge 1}} \Elem(W_S)$.
- $\Cchain_n$ (`\Cchain`): Ritt chains of length $\le n$.
- $\Pow(\Z_{\ge 1})$ (`\Pow`): power set of $\Z_{\ge 1}$.

## Valuations and Laurent expansions (Part I)
- $v$: discrete valuation ($E_{k-1}^{-1}$-adic on $B_{k-1}$ in Section 3; $p$-adic on polynomial rings in Section 5).
- $\Ocal_v, \mfrak_v, \kappa(v)$ (`\Ocal`, `\mfrak`): valuation ring, maximal ideal, and residue field.
- $\partial_K$: coefficient-wise derivation on $K' = K(\theta, \eta_1, \dots, \eta_{m-2})$ holding $\theta, \eta_1, \dots, \eta_{m-2}$ constant.

## Construction A, the $\pi$-tower, and numeric transcendence (Section 6 & Part II)
- $\Qbar$ (`\Qbar`): algebraic closure of $\Q$ in $\C$.
- $\Rpos$ (`\Rpos`): positive real numbers $(0,\infty)$.
- $\Lcal := \{\lambda \in \C : e^\lambda \in \Qbar\}$ (`\Lcal`) and $\Ltilde := \Qbar + \Qbar \cdot \Lcal$ (`\Ltilde`): logarithms of algebraic numbers and their inhomogeneous $\Qbar$-span.
- $\alpha_q := (1-q)/q$ for $q \in (0,1]$ (with $\alpha_1 = 0$), $\Phi_q(x) := (1-q)x + q\ln x = q(\alpha_q x + \ln x)$, $\ln\sigma_q(x) := \alpha_q x + \ln x$.
- $A_q(a,b) := \Phi_q^{-1}(\Phi_q(a)+\Phi_q(b))$, $M_q(a,b) := \Phi_q^{-1}(b\,\Phi_q(a))$, $T_q(a,1) := a$, $T_q(a,n+1) := M_q(a, T_q(a,n))$.
- Degeneracy loci: $\mathcal{L}_1 := \{(a,b) \in \Rpos^2 : a+b = ab\}$ and $\mathcal{L}_2 := \{(a,b) \in \Rpos^2 : a^b = ab\}$.
- $\pi$-tower: $\pi_0 := 1$, $\pi_1 := \pi$, $\pi_{k+1} := \pi^{\pi_k} = \pi \uparrow\uparrow (k+1)$ ($k \ge 0$), with $L := \ln\pi$.
- $(s,q)$ generator surface: $\Phi'_{s,q}(u) = ((1-q) + q u^{-s})^{1/s}$ ($s \ne 0$), $\Phi'_{0,q}(u) = u^{-q}$, with Box--Cox gauge $\Phi_{s,q}^{\mathrm{BC}}$ and canonical gauge $\Phi_{s,q}^{\mathrm{can}}$.
- Elliptic $(s,u,q)$ generator at modulus $\tau \in \mathbb{H}$: $\Phi_{1,q;\,\tau}(u) = (1-q)u - q\,\zeta(u;\tau)$, half-period $\omega_1$, quasi-period $\eta_1 = \zeta(\omega_1)$, Legendre circle radius $R_\Lambda = \pi / \Area(\Lambda)$.
- `\lean{...}`: monospace identifier for verified Lean 4 declarations.
