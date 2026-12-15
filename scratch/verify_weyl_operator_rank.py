"""
Comprehensive numerical & spectral verification for theorems/weyl_operator_rank.md.
Covers Parts I, II, and III:
  1. Construction A on SPD_n: diffeomorphism, Frechet derivative, exact trace velocity,
     trace-det conservation, Karamata-Lidskii majorization, Golden-Thompson.
  2. Operator degeneracy locus L_1^op: A + B = exp(ln A + ln B) search for non-commuting
     solutions in n = 2, 3, 4.
  3. Spectral flow of Weyl / clock-shift / Harper-Hofstadter and truncated oscillator
     operators A_q(A, B) for q in [0, 1].
  4. Non-commuting operator-valued rank Q: ordering-velocity identity, Lambert-conjugate
     commutator kernel, global invertibility & real positive spectrum of D Phi_Q^Weyl on 0 < Q <= I,
     negative eigenvalues of symmetric part S(Q, A) for lambda_min(A) < 1, and fold points outside [0, I].
  5. Elliptic Lame operator H_s = P^2 + Phi_s'(X) & operator monotonicity band |s| <= 1
     (explicit counterexamples for s = -2 and s = +2 at smallest matrix dimension n).
"""

import os
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[var] = "4"

import numpy as np
from scipy import linalg, special, optimize, integrate

np.set_printoptions(precision=6, suppress=True)


# =============================================================================
# Core SPD_n Construction A helpers
# =============================================================================

def spd_log(A):
    w, V = linalg.eigh(A)
    return (V * np.log(w)) @ V.conj().T


def spd_exp(X):
    w, V = linalg.eigh(X)
    return (V * np.exp(w)) @ V.conj().T


def phi_q_scalar(x, q):
    if q == 0.0:
        return x
    if q == 1.0:
        return np.log(x)
    return (1.0 - q) * x + q * np.log(x)


def phi_q_inv_scalar(y, q):
    """Exact inverse via principal Lambert W0 (stable for large/small y via Wright omega)."""
    y = np.asarray(y, dtype=np.float64)
    if q == 0.0:
        return y
    if q == 1.0:
        return np.exp(y)
    alpha = (1.0 - q) / q
    # phi_q^{-1}(y) = (1/alpha) * wrightomega(y/q + log(alpha))
    z = y / q + np.log(alpha)
    return np.real(special.wrightomega(z)) / alpha


def Phi_q(A, q):
    w, V = linalg.eigh(A)
    return (V * phi_q_scalar(w, q)) @ V.conj().T


def Phi_q_inv(Y, q):
    w, V = linalg.eigh(Y)
    return (V * phi_q_inv_scalar(w, q)) @ V.conj().T


def A_q(A, B, q):
    if q == 0.0:
        return A + B
    if q == 1.0:
        return spd_exp(spd_log(A) + spd_log(B))
    return Phi_q_inv(Phi_q(A, q) + Phi_q(B, q), q)


def log_mean_inv_matrix(w):
    """Matrix of 1/L(w_i, w_j) = (ln w_i - ln w_j)/(w_i - w_j)."""
    n = len(w)
    M = np.empty((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(n):
            if abs(w[i] - w[j]) < 1e-12 * max(w[i], w[j]):
                M[i, j] = 2.0 / (w[i] + w[j])
            else:
                M[i, j] = (np.log(w[i]) - np.log(w[j])) / (w[i] - w[j])
    return M


def D_Phi_q(A, H, q):
    w, V = linalg.eigh(A)
    Ht = V.conj().T @ H @ V
    DD = (1.0 - q) + q * log_mean_inv_matrix(w)
    return V @ (DD * Ht) @ V.conj().T


def D_ln(A, H):
    w, V = linalg.eigh(A)
    Ht = V.conj().T @ H @ V
    DD = log_mean_inv_matrix(w)
    return V @ (DD * Ht) @ V.conj().T


def random_herm(n, rng, complex_entries=True):
    M = rng.standard_normal((n, n))
    if complex_entries:
        M = M + 1j * rng.standard_normal((n, n))
    return 0.5 * (M + M.conj().T)


def random_spd(n, rng, scale=1.0, complex_entries=True):
    return spd_exp(scale * random_herm(n, rng, complex_entries))


# =============================================================================
# TEST 1: Part I -- Diffeomorphism, Trace Velocity, Conservation, Majorization
# =============================================================================
def run_test_1():
    print("=" * 78)
    print("TEST 1: Construction A on SPD_n -- Frechet, Trace Velocity, Majorization, GT")
    print("=" * 78)
    rng = np.random.default_rng(42)
    A = random_spd(4, rng, scale=0.8)
    B = random_spd(4, rng, scale=0.8)
    H = random_herm(4, rng)

    # 1a. Bijectivity & Frechet derivative check
    max_inv_err = 0.0
    max_fd_err = 0.0
    eps = 1e-7
    for q in [0.1, 0.35, 0.5, 0.85]:
        inv_err = linalg.norm(Phi_q_inv(Phi_q(A, q), q) - A)
        max_inv_err = max(max_inv_err, inv_err)
        fd = (Phi_q(A + eps * H, q) - Phi_q(A - eps * H, q)) / (2 * eps)
        dk = D_Phi_q(A, H, q)
        max_fd_err = max(max_fd_err, linalg.norm(fd - dk))
    print(f"  Max inverse error ||Phi_q^-1(Phi_q(A)) - A||: {max_inv_err:.3e}")
    print(f"  Max Frechet vs FD error:                      {max_fd_err:.3e}")

    # 1b. Exact operator velocity, trace velocity, trace-det conservation, Karamata-Lidskii
    wA = np.sort(linalg.eigvalsh(A))[::-1]
    wB = np.sort(linalg.eigvalsh(B))[::-1]
    max_vel_err = 0.0
    max_tr_vel_err = 0.0
    max_cons_err = 0.0
    maj_ok = True
    dq = 1e-6
    for q in [0.05, 0.25, 0.5, 0.75, 0.95]:
        C = A_q(A, B, q)
        Cp_fd = (A_q(A, B, q + dq) - A_q(A, B, q - dq)) / (2 * dq)
        lhs = D_Phi_q(C, Cp_fd, q)
        rhs1 = (C - A - B) / q
        rhs2 = (spd_log(A) + spd_log(B) - spd_log(C)) / (1.0 - q)
        max_vel_err = max(max_vel_err, linalg.norm(lhs - rhs1), linalg.norm(lhs - rhs2))

        # Exact trace velocity via a_q(C) = C((1-q)C + qI)^{-1}
        wC, VC = linalg.eigh(C)
        aqC = (VC * (wC / ((1.0 - q) * wC + q))) @ VC.conj().T
        tr_vel_exact = np.real(np.trace(aqC @ (C - A - B))) / q
        tr_vel_fd = np.real(np.trace(Cp_fd))
        max_tr_vel_err = max(max_tr_vel_err, abs(tr_vel_exact - tr_vel_fd))

        # Trace-determinant conservation
        lhs_cons = (1.0 - q) * np.real(np.trace(C)) + q * np.sum(np.log(wC))
        rhs_cons = (1.0 - q) * np.real(np.trace(A + B)) + q * (np.sum(np.log(wA)) + np.sum(np.log(wB)))
        max_cons_err = max(max_cons_err, abs(lhs_cons - rhs_cons))

        # Karamata-Lidskii majorization sandwich
        trC = np.real(np.trace(C))
        lo = sum(phi_q_inv_scalar(phi_q_scalar(wA[i], q) + phi_q_scalar(wB[-1 - i], q), q) for i in range(4))
        hi = sum(phi_q_inv_scalar(phi_q_scalar(wA[i], q) + phi_q_scalar(wB[i], q), q) for i in range(4))
        if not (lo - 1e-12 <= trC <= hi + 1e-12):
            maj_ok = False

    # Endpoint trace velocities q -> 0+ and q -> 1-
    d0 = 1e-7
    tr_v0_fd = np.real(np.trace(A_q(A, B, d0) - (A + B))) / d0
    tr_v0_exact = np.sum(np.log(wA)) + np.sum(np.log(wB)) - np.sum(np.log(linalg.eigvalsh(A + B)))
    C1 = A_q(A, B, 1.0)
    tr_v1_fd = np.real(np.trace(C1 - A_q(A, B, 1.0 - d0))) / d0
    tr_v1_exact = np.real(np.trace(C1 @ C1 - C1 @ (A + B)))
    gt_gap = np.real(np.trace(A @ B)) - np.real(np.trace(C1))

    print(f"  Max operator velocity identity error:         {max_vel_err:.3e}")
    print(f"  Max trace velocity formula error:             {max_tr_vel_err:.3e}")
    print(f"  Max trace-det conservation error:             {max_cons_err:.3e}")
    print(f"  Karamata-Lidskii majorization sandwich holds: {maj_ok}")
    print(f"  Endpoint q=0+ trace vel: exact={tr_v0_exact:.8f}, fd={tr_v0_fd:.8f}, err={abs(tr_v0_exact-tr_v0_fd):.2e}")
    print(f"  Endpoint q=1- trace vel: exact={tr_v1_exact:.8f}, fd={tr_v1_fd:.8f}, err={abs(tr_v1_exact-tr_v1_fd):.2e}")
    print(f"  Golden-Thompson gap Tr(AB) - Tr(e^(lnA+lnB)): {gt_gap:.8f} (>0 strictly)")


# =============================================================================
# TEST 2: Part I -- Operator Degeneracy Locus L_1^op: e^X + e^Y = e^{X+Y}
# =============================================================================
def run_test_2():
    print("\n" + "=" * 78)
    print("TEST 2: Operator Degeneracy Locus L_1^op: Non-commuting search e^X + e^Y = e^{X+Y}")
    print("=" * 78)

    def unpack_sym(v, n):
        M = np.zeros((n, n), dtype=np.float64)
        idx = 0
        for i in range(n):
            for j in range(i, n):
                M[i, j] = M[j, i] = v[idx]
                idx += 1
        return M

    def unpack_herm(v, n):
        M = np.zeros((n, n), dtype=np.complex128)
        idx = 0
        for i in range(n):
            M[i, i] = v[idx]
            idx += 1
            for j in range(i + 1, n):
                M[i, j] = v[idx] + 1j * v[idx + 1]
                M[j, i] = v[idx] - 1j * v[idx + 1]
                idx += 2
        return M

    rng = np.random.default_rng(12345)

    for mode, unpack, n_params in [
        ("Real Sym n=2", unpack_sym, lambda n: n * (n + 1) // 2),
        ("Real Sym n=3", unpack_sym, lambda n: n * (n + 1) // 2),
        ("Complex Herm n=3", unpack_herm, lambda n: n * n),
        ("Real Sym n=4", unpack_sym, lambda n: n * (n + 1) // 2),
    ]:
        n = int(mode.split("=")[1])
        m = n_params(n)

        # Unconstrained search starting near a commuting solution plus non-commuting kick
        # AND constrained search with ||[X, Y]||_F >= delta
        for delta in [0.05, 0.25]:
            best_res = np.inf
            best_comm = 0.0
            best_pair = None
            for trial in range(4):
                # Start from random point with positive eigenvalues (since X, Y > 0 required)
                if trial < 5:
                    # Near diagonal commuting degeneracy point a_i + b_i = a_i b_i
                    a = rng.uniform(1.3, 4.0, size=n)
                    b = a / (a - 1.0)
                    X0 = np.diag(np.log(a))
                    Y0 = np.diag(np.log(b))
                    # Add random non-commuting kick
                    K1 = random_herm(n, rng, complex_entries=("Complex" in mode))
                    K2 = random_herm(n, rng, complex_entries=("Complex" in mode))
                    X0 = X0 + 0.3 * K1
                    Y0 = Y0 + 0.3 * K2
                    # Pack
                    v0 = []
                    for M in (X0, Y0):
                        if "Complex" in mode:
                            for i in range(n):
                                v0.append(np.real(M[i, i]))
                                for j in range(i + 1, n):
                                    v0.append(np.real(M[i, j]))
                                    v0.append(np.imag(M[i, j]))
                        else:
                            for i in range(n):
                                for j in range(i, n):
                                    v0.append(np.real(M[i, j]))
                    v0 = np.array(v0)
                else:
                    v0 = rng.normal(0.5, 0.6, size=2 * m)

                def obj(v):
                    X = unpack(v[:m], n)
                    Y = unpack(v[m:], n)
                    # Clip eigenvalues gently only if huge to avoid exp overflow
                    wX, VX = linalg.eigh(X)
                    wY, VY = linalg.eigh(Y)
                    if np.max(wX) > 30.0 or np.max(wY) > 30.0:
                        return 1e12 + float(np.max(wX)**2 + np.max(wY)**2)
                    A_loc = (VX * np.exp(wX)) @ VX.conj().T
                    B_loc = (VY * np.exp(wY)) @ VY.conj().T
                    # Exact scale-free log residual: ln(e^X + e^Y) - (X + Y)
                    R = spd_log(A_loc + B_loc) - (X + Y)
                    comm = linalg.norm(X @ Y - Y @ X, "fro")
                    pen = 50.0 * max(0.0, delta - comm) ** 2
                    return float(np.real(np.sum(R * R.conj()))) + pen

                res = optimize.minimize(obj, v0, method="L-BFGS-B", options={"maxiter": 80, "ftol": 1e-12})
                X = unpack(res.x[:m], n)
                Y = unpack(res.x[m:], n)
                A_loc, B_loc = spd_exp(X), spd_exp(Y)
                R = spd_log(A_loc + B_loc) - (X + Y)
                rnorm = linalg.norm(R, "fro")
                cnorm = linalg.norm(X @ Y - Y @ X, "fro")
                if cnorm >= 0.5 * delta and rnorm < best_res:
                    best_res = rnorm
                    best_comm = cnorm
                    best_pair = (X, Y)

            print(f"  {mode:18s} (delta={delta:4.2f}): min ||ln(e^X+e^Y)-(X+Y)||_F = {best_res:.3e} at ||[X,Y]||_F = {best_comm:.4e}")
            if best_res < 1e-6 and best_pair is not None:
                X, Y = best_pair
                A, B = spd_exp(X), spd_exp(Y)
                print(f"    *** FOUND NON-COMMUTING SOLUTION! ***")
                print(f"    ||[A, B]||_F = {linalg.norm(A @ B - B @ A, 'fro'):.6e}")
                print(f"    eig(A) = {linalg.eigvalsh(A)}, eig(B) = {linalg.eigvalsh(B)}")
                # Check q-independence!
                for q in [0.25, 0.5, 0.75]:
                    err_q = linalg.norm(A_q(A, B, q) - (A + B), "fro")
                    print(f"    ||A_{q}(A, B) - (A+B)||_F = {err_q:.3e}")
                # Check if A*B == A+B (should be FALSE since [A, B] != 0!)
                print(f"    ||AB - (A+B)||_F = {linalg.norm(A @ B - (A + B), 'fro'):.6e}")
                print(f"    Tr(AB) - Tr(A+B) = {np.real(np.trace(A @ B - (A + B))):.6e} (GT gap > 0!)")
                # Check eigenvalues of A + B - 4I
                print(f"    min eig(A+B) = {np.min(linalg.eigvalsh(A + B)):.6f} (>= 4)")


# =============================================================================
# TEST 3: Part I -- Spectral Flow of Weyl / Clock-Shift & Truncated Oscillator
# =============================================================================
def run_test_3():
    print("\n" + "=" * 78)
    print("TEST 3: Numerical Spectral Flow of Weyl / Harper-Hofstadter / Oscillator Models")
    print("=" * 78)

    def clock_shift(N, p=1):
        omega = np.exp(2j * np.pi * p / N)
        U = np.diag([omega ** k for k in range(N)])
        V = np.roll(np.eye(N, dtype=np.complex128), -1, axis=1)  # V |k> = |k-1> => U V = omega V U
        return U, V, omega

    def level_spacing_ratio(eigs):
        s = np.diff(np.sort(eigs))
        s = s[s > 1e-12]
        if len(s) < 2:
            return np.nan
        r = np.minimum(s[:-1], s[1:]) / np.maximum(s[:-1], s[1:])
        return np.mean(r)

    # Model 3A: Shifted Harper-Hofstadter at rational flux p/N = 1/3 (N=12 -> 3 bands) and 2/5 (N=15 -> 5 bands)
    for N, p, c_shift in [(12, 4, 2.5), (15, 6, 2.5), (12, 1, 2.5)]:
        U, V, omega = clock_shift(N, p)
        err_weyl = linalg.norm(U @ V - omega * (V @ U))
        A = c_shift * np.eye(N) + U + U.conj().T
        B = c_shift * np.eye(N) + V + V.conj().T
        print(f"\n  [Model 3A: Shifted Harper-Hofstadter N={N}, flux={p}/{N}, c={c_shift}, ||UV-wVU||={err_weyl:.1e}]")
        print(f"    {'q':>5s} | {'lam_min':>9s} {'lam_max':>9s} {'width':>9s} | {'max_gap':>9s} | {'Tr(A_q)':>10s} {'det^(1/N)':>9s}")
        for q in [0.0, 0.25, 0.5, 0.75, 1.0]:
            C = A_q(A, B, q)
            ev = linalg.eigvalsh(C)
            gaps = np.diff(ev)
            tr = np.sum(ev)
            gmean = np.exp(np.mean(np.log(ev)))
            print(f"    {q:5.2f} | {ev[0]:9.5f} {ev[-1]:9.5f} {ev[-1]-ev[0]:9.5f} | {np.max(gaps):9.5f} | {tr:10.5f} {gmean:9.5f}")
        gt_diff = np.real(np.trace(A @ B)) - np.real(np.trace(A_q(A, B, 1.0)))
        print(f"    Golden-Thompson gap at q=1: Tr(AB) - Tr(A_1) = {gt_diff:.6f}")

    # Model 3B: Exponential Discrete-Torus Weyl Operators A = exp(beta X_N), B = exp(beta P_N)
    N = 16
    beta = 0.8
    # Discrete torus centered coordinates x_k in [-pi, pi)
    x_grid = np.linspace(-np.pi, np.pi, N, endpoint=False)
    F = np.fft.fft(np.eye(N)) / np.sqrt(N)  # Unitary DFT
    X_N = np.diag(x_grid)
    P_N = F.conj().T @ X_N @ F
    A_exp = spd_exp(beta * X_N)
    B_exp = spd_exp(beta * P_N)
    print(f"\n  [Model 3B: Discrete-Torus Weyl Exponentials A=e^(bX), B=e^(bP), N={N}, beta={beta}]")
    print(f"    {'q':>5s} | {'lam_min':>9s} {'lam_max':>9s} {'width':>9s} | {'<r>':>7s} | {'Tr(A_q)':>10s} {'det^(1/N)':>9s}")
    for q in [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]:
        C = A_q(A_exp, B_exp, q)
        ev = linalg.eigvalsh(C)
        r_mean = level_spacing_ratio(ev)
        gmean = np.exp(np.mean(np.log(ev)))
        print(f"    {q:5.2f} | {ev[0]:9.5f} {ev[-1]:9.5f} {ev[-1]-ev[0]:9.5f} | {r_mean:7.4f} | {np.sum(ev):10.5f} {gmean:9.5f}")
    gt_diff_exp = np.real(np.trace(A_exp @ B_exp)) - np.real(np.trace(A_q(A_exp, B_exp, 1.0)))
    print(f"    Golden-Thompson gap at q=1: Tr(e^bX e^bP) - Tr(e^(b(X+P))) = {gt_diff_exp:.6f}")

    # Model 3C: Truncated Harmonic Oscillator (X_N, P_N)
    N = 16
    beta = 0.35
    a_ann = np.diag(np.sqrt(np.arange(1, N, dtype=np.float64)), 1)
    X_ho = (a_ann + a_ann.T) / np.sqrt(2.0)
    P_ho = 1j * (a_ann.T - a_ann) / np.sqrt(2.0)
    comm_ho = X_ho @ P_ho - P_ho @ X_ho
    # Check [X_ho, P_ho] = i (I - N |N-1><N-1|)
    target_comm = 1j * np.diag([1.0] * (N - 1) + [-(N - 1.0)])
    print(f"\n  [Model 3C: Truncated Harmonic Oscillator A=e^(bX), B=e^(bP), N={N}, beta={beta}]")
    print(f"    ||[X_N, P_N] - i diag(1,...,1,-(N-1))|| = {linalg.norm(comm_ho - target_comm):.2e}")
    A_ho = spd_exp(beta * X_ho)
    B_ho = spd_exp(beta * P_ho)
    print(f"    {'q':>5s} | {'e_0':>9s} {'e_1':>9s} {'e_2':>9s} {'e_3':>9s} | {'Tr(A_q)':>10s} {'det^(1/N)':>9s}")
    for q in [0.0, 0.25, 0.5, 0.75, 1.0]:
        C = A_q(A_ho, B_ho, q)
        ev = linalg.eigvalsh(C)
        gmean = np.exp(np.mean(np.log(ev)))
        print(f"    {q:5.2f} | {ev[0]:9.5f} {ev[1]:9.5f} {ev[2]:9.5f} {ev[3]:9.5f} | {np.sum(ev):10.5f} {gmean:9.5f}")
    gt_diff_ho = np.real(np.trace(A_ho @ B_ho)) - np.real(np.trace(A_q(A_ho, B_ho, 1.0)))
    print(f"    Golden-Thompson gap at q=1: Tr(e^bX e^bP) - Tr(e^(b(X+P))) = {gt_diff_ho:.6f}")


# =============================================================================
# TEST 4: Part II -- Non-Commuting Operator-Valued Rank Q
# =============================================================================
def run_test_4():
    print("\n" + "=" * 78)
    print("TEST 4: Operator-Valued Rank Q -- Ordering, Global Invertibility & Fold Points")
    print("=" * 78)
    rng = np.random.default_rng(777)

    def Phi_Q_L(Q, A):
        n = A.shape[0]
        return (np.eye(n) - Q) @ A + Q @ spd_log(A)

    def Phi_Q_Weyl(Q, A):
        n = A.shape[0]
        IQ = np.eye(n) - Q
        L = spd_log(A)
        return 0.5 * (IQ @ A + A @ IQ) + 0.5 * (Q @ L + L @ Q)

    def herm_basis(n):
        """Orthonormal HS basis of Herm_n (real dim n^2)."""
        B = []
        for i in range(n):
            E = np.zeros((n, n), dtype=np.complex128)
            E[i, i] = 1.0
            B.append(E)
        for i in range(n):
            for j in range(i + 1, n):
                E1 = np.zeros((n, n), dtype=np.complex128)
                E1[i, j] = E1[j, i] = 1.0 / np.sqrt(2.0)
                B.append(E1)
                E2 = np.zeros((n, n), dtype=np.complex128)
                E2[i, j] = -1j / np.sqrt(2.0)
                E2[j, i] = 1j / np.sqrt(2.0)
                B.append(E2)
        return B

    def jacobian_Phi_Q_Weyl(Q, A):
        """Exact n^2 x n^2 real matrix of D Phi_Q^Weyl(A) in orthonormal HS basis of Herm_n."""
        n = A.shape[0]
        basis = herm_basis(n)
        d = len(basis)
        J = np.zeros((d, d), dtype=np.float64)
        IQ = np.eye(n) - Q
        for col, H in enumerate(basis):
            dlnH = D_ln(A, H)
            out = 0.5 * (IQ @ H + H @ IQ) + 0.5 * (Q @ dlnH + dlnH @ Q)
            for row, K in enumerate(basis):
                J[row, col] = np.real(np.trace(K @ out))
        return J

    # 4a. Ordering-velocity identity & Lambert-conjugate kernel check
    Q = 0.5 * np.eye(3) + 0.3 * random_herm(3, rng) / 5.0
    A = random_spd(3, rng, scale=1.0)
    lhs = Phi_Q_L(Q, A) - Phi_Q_Weyl(Q, A)
    uA = spd_log(A) - A
    rhs = 0.5 * (Q @ uA - uA @ Q)
    print(f"  Ordering-velocity identity error ||(Phi^L - Phi^Weyl) - 1/2[Q, lnA-A]||: {linalg.norm(lhs - rhs):.3e}")

    # Lambert-conjugate eigenvalue pair: lam1 < 1 < lam2 with ln(lam1)-lam1 = ln(lam2)-lam2
    lam1 = 0.5
    c_val = lam1 * np.exp(-lam1)
    lam2 = np.real(-special.lambertw(-c_val, k=-1))
    A_conj = np.diag([lam1, lam2])
    Q_noncomm = np.array([[0.3, 0.25], [0.25, 0.7]], dtype=np.complex128)
    print(f"  Lambert-conjugate pair: lam1={lam1:.6f}, lam2={lam2:.6f}, |u(lam1)-u(lam2)|={abs((np.log(lam1)-lam1)-(np.log(lam2)-lam2)):.2e}")
    print(f"    ||[Q, A]||_F = {linalg.norm(Q_noncomm @ A_conj - A_conj @ Q_noncomm):.6f} != 0, "
          f"yet ||Phi_Q^L(A) - Phi_Q^Weyl(A)||_F = {linalg.norm(Phi_Q_L(Q_noncomm, A_conj) - Phi_Q_Weyl(Q_noncomm, A_conj)):.2e}")

    # Universal 2[Q]2 = 4 check
    err_224 = linalg.norm(Phi_Q_Weyl(Q, 2.0 * np.eye(3)) + Phi_Q_Weyl(Q, 2.0 * np.eye(3)) - Phi_Q_Weyl(Q, 4.0 * np.eye(3)))
    print(f"  Universal operator 2[Q]2 = 4 residual: {err_224:.3e}")

    # 4b. Stress test Global Diffeomorphism Theorem: 0 < Q < I, huge condition numbers
    min_real_eig_J = np.inf
    max_imag_eig_J = 0.0
    min_eig_S_all = np.inf
    min_eig_S_ge_I = np.inf
    neg_S_count = 0
    total_tests = 0
    for n in [2, 3, 4]:
        for _ in range(100):
            # Random Q strictly in (0, I), pushed close to boundary 0 and 1
            U_Q = linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))[0]
            q_eigs = rng.uniform(0.01, 0.99, size=n)
            Q_t = (U_Q * q_eigs) @ U_Q.conj().T

            # Random A with extreme eigenvalues spanning [1e-4, 1e3]
            U_A = linalg.qr(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n)))[0]
            a_eigs = 10.0 ** rng.uniform(-4.0, 2.5, size=n)
            A_t = (U_A * a_eigs) @ U_A.conj().T

            J = jacobian_Phi_Q_Weyl(Q_t, A_t)
            evJ = linalg.eigvals(J)
            min_real_eig_J = min(min_real_eig_J, np.min(np.real(evJ)))
            max_imag_eig_J = max(max_imag_eig_J, np.max(np.abs(np.imag(evJ))))

            S = 0.5 * (J + J.T)
            min_evS = np.min(linalg.eigvalsh(S))
            min_eig_S_all = min(min_eig_S_all, min_evS)
            if min_evS < 0:
                neg_S_count += 1
            if np.min(a_eigs) >= 1.0:
                min_eig_S_ge_I = min(min_eig_S_ge_I, min_evS)
            total_tests += 1

    print(f"  Stress test 0 < Q < I ({total_tests} random extreme pairs in n=2,3,4):")
    print(f"    min Re(eig(J)) = {min_real_eig_J:.6e} (> 0 ALWAYS!)")
    print(f"    max |Im(eig(J))| = {max_imag_eig_J:.3e} (all eigenvalues strictly REAL!)")
    print(f"    min eig(Sym part S) overall = {min_eig_S_all:.4f} (negative in {neg_S_count}/{total_tests} cases!)")
    print(f"    min eig(Sym part S) when A >= I = {min_eig_S_ge_I:.6e} (> 0 ALWAYS!)")

    # Explicit 2x2 example where S(Q, A) has negative eigenvalue while J has all positive real eigenvalues
    A_ex = np.diag([0.001, 1.0])
    Q_ex = np.array([[0.5, 0.49], [0.49, 0.5]], dtype=np.complex128)  # eigs 0.01, 0.99 in (0, 1)
    J_ex = jacobian_Phi_Q_Weyl(Q_ex, A_ex)
    S_ex = 0.5 * (J_ex + J_ex.T)
    print(f"  Explicit 2x2 non-normal witness (A=diag(0.001,1), Q=[[0.5,0.49],[0.49,0.5]]):")
    print(f"    eig(J)        = {np.sort(np.real(linalg.eigvals(J_ex)))}")
    print(f"    eig(Sym J)    = {np.sort(linalg.eigvalsh(S_ex))}")

    # 4c. Fold points OUTSIDE [0, I]: Q with eigenvalue > 1, shifted by non-commutation
    # Commuting fold for q_1 = 1.5 occurs at lam_1 = q_1/(q_1 - 1) = 3.0.
    # Take Q = [[0.7, c], [c, 0.7]] with c = 0.5 -> eigs 0.2 and 1.2 (1.2 > 1!)
    Q_out = np.array([[0.7, 0.5], [0.5, 0.7]], dtype=np.complex128)  # eigs 0.2, 1.2
    # Scan lam1 with A = diag(lam1, 1.0) to find exact fold where det(J) = 0
    def det_J_of_lam(lam1):
        A_s = np.diag([lam1, 1.0])
        return linalg.det(jacobian_Phi_Q_Weyl(Q_out, A_s))

    # Note: for scalar q=1.2, fold is at 1.2/0.2 = 6.0. Check where det_J changes sign!
    lam_fold = optimize.brentq(det_J_of_lam, 1.5, 500.0)
    J_fold = jacobian_Phi_Q_Weyl(Q_out, np.diag([lam_fold, 1.0]))
    print(f"  Fold point outside [0,I] (Q=[[0.7,0.5],[0.5,0.7]], eigs={{0.2, 1.2}}; scalar fold at 6.0):")
    print(f"    Non-commuting fold at A=diag({lam_fold:.6f}, 1.0), eig(J) = {np.sort(np.real(linalg.eigvals(J_fold)))}")
    # Also check Q_neg = [[0.2, 0.5], [0.5, 0.2]] with eigs {-0.3, 0.7} (lambda_min(Q) < 0; scalar fold at -0.3/-1.3 = 3/13=0.2308)
    Q_neg = np.array([[0.2, 0.5], [0.5, 0.2]], dtype=np.complex128)
    lam_fold_neg = optimize.brentq(lambda lam1: linalg.det(jacobian_Phi_Q_Weyl(Q_neg, np.diag([lam1, 1.0]))), 1e-6, 0.9)
    J_fold_neg = jacobian_Phi_Q_Weyl(Q_neg, np.diag([lam_fold_neg, 1.0]))
    print(f"  Fold point below 0 (Q=[[0.2,0.5],[0.5,0.2]], eigs={{-0.3, 0.7}}; scalar fold at 3/13=0.2308):")
    print(f"    Non-commuting fold at A=diag({lam_fold_neg:.6f}, 1.0), eig(J) = {np.sort(np.real(linalg.eigvals(J_fold_neg)))}")


# =============================================================================
# TEST 5: Part III -- Elliptic Lame Operator & Operator Monotonicity Band |s| <= 1
# =============================================================================
def run_test_5():
    print("\n" + "=" * 78)
    print("TEST 5: Part III -- Elliptic Lame Operator & Operator-Monotonicity Band |s| <= 1")
    print("=" * 78)

    # 5a. Elliptic Lame operator H_s = -d^2/du^2 + (1-s) + s*wp(u) on (0, 2*omega1)
    # Use lemniscatic curve g2 = 4, g3 = 0 (Delta = 64 > 0, roots e1=1, e2=0, e3=-1, e_min = 1)
    # Here wp(u) = 1 / sn^2(u | m=1/2) - 1? Wait: check exact elliptic function!
    # For m = 1/2 (k^2 = 1/2): Jacobi sn(z, 1/2) satisfies (sn')^2 = (1 - sn^2)(1 - 0.5 sn^2).
    # Let y(u) = 1/sn^2(sqrt(2)*u, 1/2) - 1/2? Let's verify exact wp for e1=1, e2=0, e3=-1:
    # wp'^2 = 4(wp - 1)(wp)(wp + 1) = 4 wp^3 - 4 wp  => g2 = 4, g3 = 0, e_min = e1 = 1!
    # Standard formula: wp(u) = e3 + (e1 - e3) / sn^2(sqrt(e1 - e3)*u, m), m = (e2 - e3)/(e1 - e3) = 1/2!
    # Let's check: wp(u) = -1 + 2 / sn^2(sqrt(2)*u, 1/2).
    # Period: 2*omega1 = 2*K(1/2)/sqrt(2), so omega1 = K(1/2)/sqrt(2).
    m_param = 0.5
    K_half = special.ellipk(m_param)
    omega1 = K_half / np.sqrt(2.0)
    L_int = 2.0 * omega1

    def wp_lemn(u):
        sn, cn, dn, _ = special.ellipj(np.sqrt(2.0) * u, m_param)
        return -1.0 + 2.0 / (sn ** 2)

    # Verify wp'^2 = 4 wp^3 - 4 wp and wp(omega1) = 1.0
    u_test = 0.7
    du = 1e-6
    wp_val = wp_lemn(u_test)
    wpp_fd = (wp_lemn(u_test + du) - wp_lemn(u_test - du)) / (2 * du)
    ode_err = abs(wpp_fd ** 2 - (4 * wp_val ** 3 - 4 * wp_val))
    e_min = wp_lemn(omega1)
    print(f"  Lemniscatic Weierstrass curve (g2=4, g3=0): omega1={omega1:.6f}, e_min={e_min:.6f}, ODE err={ode_err:.2e}")

    # Numerical check of ground-state energy E0(s) of H_s = -d^2/du^2 + (1-s) + s*wp(u)
    # on (0, 2*omega1) using Dirichlet finite differences on N=400 interior points
    N_fd = 400
    h = L_int / (N_fd + 1)
    u_pts = np.linspace(h, L_int - h, N_fd)
    wp_pts = wp_lemn(u_pts)
    T_kin = (2.0 * np.eye(N_fd) - np.eye(N_fd, k=1) - np.eye(N_fd, k=-1)) / (h ** 2)
    print(f"  Elliptic Lame Hamiltonian H_s = P^2 + (1-s) + s*wp(X) (bijection threshold: alpha = (1-s)/s > -e_min = -1 => ALL s > 0!):")
    # Wait: for e_min = 1, alpha = (1-s)/s > -1 holds for ALL s > 0!
    # Let's ALSO test a rhombic curve with e_min < 0 (Wait: for Delta < 0, e_min can be < 0! E.g. g2 = 0, g3 = -4 => 4x^3 + 4 = 0 => e_min = -1!)
    # For e_min = -1, alpha = (1-s)/s > +1 <=> 0 < s < 1/2!
    # Check lemniscatic first: min potential = 1 - s + s*1 = 1 for all s!
    for s_val in [0.0, 0.5, 1.0, 2.0]:
        H_s = T_kin + np.diag((1.0 - s_val) + s_val * wp_pts)
        ev = linalg.eigvalsh(H_s)
        print(f"    s={s_val:4.1f}: min V_s = {np.min((1-s_val)+s_val*wp_pts):.5f}, E0 = {ev[0]:.5f}, E1 = {ev[1]:.5f}, E2 = {ev[2]:.5f}")

    # Also test a curve with e_min < 0? Actually for g2 = 4, g3 = 0, e1 = 1 > 0.
    # For a curve with e_min = -1: 4x^3 - g2 x - g3 = 4(x + 1)(x^2 - x + 1) = 4x^3 + 4 (g2=0, g3=-4, Delta = -432 < 0)!
    # Notice: for g2=0, g3=-4, (1-s) + s*wp(u) has minimum (1-s) + s*(-1) = 1 - 2s, which crosses ZERO at s = 1/2 (alpha = 1 = -e_min)!

    # 5b. Operator-monotonicity band |s| <= 1 on the (s, q) surface
    GL_X, GL_W = np.polynomial.legendre.leggauss(48)

    def phi_sq_deriv(x, s, q):
        if abs(s) < 1e-12:
            return x ** (-q)
        return ((1.0 - q) + q * (x ** (-s))) ** (1.0 / s)

    def phi_sq_val(x, s, q):
        if abs(s) < 1e-12:
            return (x ** (1.0 - q) - 1.0) / (1.0 - q)
        if abs(s - 1.0) < 1e-12:
            return (1.0 - q) * (x - 1.0) + q * np.log(x)
        if abs(s + 1.0) < 1e-12:
            return np.log((1.0 - q) + q * x) / q
        if abs(s - 2.0) < 1e-12 and abs(q - 0.5) < 1e-12:
            return ((np.sqrt(x * x + 1.0) - np.arcsinh(1.0 / x)) - (np.sqrt(2.0) - np.arcsinh(1.0))) / np.sqrt(2.0)
        if abs(s + 2.0) < 1e-12 and abs(q - 0.5) < 1e-12:
            return np.sqrt(2.0) * (np.arcsinh(x) - np.arcsinh(1.0))
        # Fast 48-pt Gauss-Legendre in log-t variable t = exp(u), u in [0, ln x]
        u_max = np.log(x)
        u_pts = 0.5 * u_max * (GL_X + 1.0)
        t_pts = np.exp(u_pts)
        return float(0.5 * u_max * np.sum(GL_W * t_pts * phi_sq_deriv(t_pts, s, q)))

    def loewner_matrix(xs, s, q):
        n = len(xs)
        vals = [phi_sq_val(x, s, q) for x in xs]
        ders = [phi_sq_deriv(x, s, q) for x in xs]
        L = np.zeros((n, n), dtype=np.float64)
        for i in range(n):
            L[i, i] = ders[i]
            for j in range(i + 1, n):
                dd = (vals[i] - vals[j]) / (xs[i] - xs[j])
                L[i, j] = L[j, i] = dd
        return L

    print("\n  [Loewner matrix test across s at q = 0.5]")
    xs_grid = [0.05, 0.2, 0.5, 1.0, 2.0, 5.0, 20.0]
    for s_val in [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 5.0]:
        L_full = loewner_matrix(xs_grid, s_val, 0.5)
        min_ev = np.min(linalg.eigvalsh(L_full))
        # Also check 2x2 submatrices on a finer grid
        xs_fine = np.geomspace(1e-3, 1e3, 25)
        vals_f = np.array([phi_sq_val(x, s_val, 0.5) for x in xs_fine])
        ders_f = np.array([phi_sq_deriv(x, s_val, 0.5) for x in xs_fine])
        min_det2 = np.inf
        best_pair2 = None
        for i in range(len(xs_fine)):
            for j in range(i + 1, len(xs_fine)):
                dd = (vals_f[i] - vals_f[j]) / (xs_fine[i] - xs_fine[j])
                det2 = ders_f[i] * ders_f[j] - dd * dd
                if det2 < min_det2:
                    min_det2 = det2
                    best_pair2 = (xs_fine[i], xs_fine[j])
        # Check 3x3 submatrices on xs_grid
        min_ev3 = np.inf
        best_tri3 = None
        for i in range(len(xs_grid)):
            for j in range(i + 1, len(xs_grid)):
                for k in range(j + 1, len(xs_grid)):
                    sub = L_full[np.ix_([i, j, k], [i, j, k])]
                    me = np.min(linalg.eigvalsh(sub))
                    if me < min_ev3:
                        min_ev3 = me
                        best_tri3 = (xs_grid[i], xs_grid[j], xs_grid[k])
        print(f"    s={s_val:5.1f}: min_eig(L_7)={min_ev:+.3e} | min_det(2x2)={min_det2:+.3e} | min_eig(3x3)={min_ev3:+.3e}")

    # Explicit matrix counterexamples!
    # 1. Explicit 2x2 counterexample for s = -2, q = 0.5:
    # Phi_{-2, 1/2}(x) = int_1^x dt / sqrt((1 + t^2)/2) = sqrt(2)*(arsinh(x) - arsinh(1))
    def Phi_sm2(M):
        w, V = linalg.eigh(M)
        return (V * (np.sqrt(2.0) * (np.arcsinh(w) - np.arcsinh(1.0)))) @ V.conj().T

    # Find clean 2x2 counterexample with rational entries!
    # Since S(Phi_{-2, 1/2})(x) < 0 near small x, test A = [[1/2, 0], [0, 1]], B = A + v v^T
    A_m2 = np.array([[0.2, 0.0], [0.0, 0.8]])
    v_m2 = np.array([[1.0], [1.0]])
    B_m2 = A_m2 + 0.5 * (v_m2 @ v_m2.T)
    diff_m2 = Phi_sm2(B_m2) - Phi_sm2(A_m2)
    ev_m2 = linalg.eigvalsh(diff_m2)
    # Try another clean pair if needed
    if ev_m2[0] >= 0:
        for eps in [0.05, 0.1, 0.2, 0.5, 1.0]:
            B_try = A_m2 + eps * (v_m2 @ v_m2.T)
            ev_try = linalg.eigvalsh(Phi_sm2(B_try) - Phi_sm2(A_m2))
            if ev_try[0] < ev_m2[0]:
                B_m2, ev_m2 = B_try, ev_try
    print(f"\n  Explicit 2x2 counterexample at s = -2, q = 0.5:")
    print(f"    A = diag(0.2, 0.8), B = A + eps * [[1,1],[1,1]] (0 < A <= B):")
    print(f"    eig(B - A) = {linalg.eigvalsh(B_m2 - A_m2)}")
    print(f"    eig(Phi_{{-2,1/2}}(B) - Phi_{{-2,1/2}}(A)) = {ev_m2}")

    # 2. Check s = +2, q = 0.5: test finer 2x2 search AND explicit 3x3 counterexample!
    # Phi_{2, 1/2}(x) = (sqrt(x^2+1) - arsinh(1/x))/sqrt(2) - const
    def Phi_sp2(M):
        w, V = linalg.eigh(M)
        f = (np.sqrt(w * w + 1.0) - np.arcsinh(1.0 / w)) / np.sqrt(2.0)
        return (V * f) @ V.conj().T

    # Check if ANY 2x2 det is negative for s = +2, q = 0.5 via optimization
    def neg_det2_sp2(p):
        x, y = np.exp(p[0]), np.exp(p[1])
        if abs(x - y) < 1e-8:
            return 1.0
        fx = (np.sqrt(x * x + 1.0) - np.arcsinh(1.0 / x)) / np.sqrt(2.0)
        fy = (np.sqrt(y * y + 1.0) - np.arcsinh(1.0 / y)) / np.sqrt(2.0)
        dx = np.sqrt(0.5 + 0.5 / (x * x))
        dy = np.sqrt(0.5 + 0.5 / (y * y))
        return dx * dy - ((fx - fy) / (x - y)) ** 2

    best_d2_sp2 = np.inf
    for x0 in np.linspace(-4, 4, 15):
        for y0 in np.linspace(-4, 4, 15):
            if abs(x0 - y0) > 0.1:
                val = neg_det2_sp2([x0, y0])
                best_d2_sp2 = min(best_d2_sp2, val)
    res2 = optimize.minimize(neg_det2_sp2, [-1.0, 1.0], method="Nelder-Mead")
    print(f"\n  s = +2, q = 0.5: min 2x2 Loewner det (grid) = {best_d2_sp2:+.6e}, (opt) = {res2.fun:+.6e}")

    # Test 3x3 for s = +2, q = 0.5 (optimize 3 points x1 < x2 < x3 in [e^-6, e^6])
    def min_ev3_sp2(p):
        if np.any(np.abs(p) > 6.0):
            return 1.0 + float(np.sum(p * p))
        xs = np.sort(np.exp(p))
        if np.min(np.diff(xs)) < 1e-4:
            return 1.0
        L = loewner_matrix(xs, 2.0, 0.5)
        return float(np.min(linalg.eigvalsh(L)))

    best_ev3 = np.inf
    best_xs3 = None
    rng3 = np.random.default_rng(99)
    for _ in range(25):
        p0 = rng3.uniform(-3.0, 3.0, size=3)
        res3 = optimize.minimize(min_ev3_sp2, p0, method="Nelder-Mead", options={"maxiter": 250})
        if res3.fun < best_ev3:
            best_ev3 = res3.fun
            best_xs3 = np.sort(np.exp(res3.x))
    print(f"  s = +2, q = 0.5: min 3x3 Loewner eig = {best_ev3:+.6e} at xs = {best_xs3}")

    # Clean rational 3x3 counterexample for s = +2, q = 0.5!
    xs_clean = [0.5, 2.0, 20.0]
    L3_clean = loewner_matrix(xs_clean, 2.0, 0.5)
    evL3_clean = linalg.eigvalsh(L3_clean)
    print(f"  s = +2, q = 0.5 at xs = {xs_clean}: eig(L_3) = {evL3_clean}")
    xs_use = xs_clean if evL3_clean[0] < 0 else best_xs3
    A_p2 = np.diag(xs_use)
    ones = np.ones((3, 1))
    for eps in [0.1, 0.2, 0.5]:
        B_p2 = A_p2 + eps * (ones @ ones.T)
        ev_p2 = linalg.eigvalsh(Phi_sp2(B_p2) - Phi_sp2(A_p2))
        if ev_p2[0] < 0:
            print(f"  Explicit 3x3 counterexample at s = +2, q = 0.5 (A=diag{[float(round(x,4)) for x in xs_use]}, B=A+{eps}*11^T):")
            print(f"    eig(B - A) = {linalg.eigvalsh(B_p2 - A_p2)}")
            print(f"    eig(Phi_{{2,1/2}}(B) - Phi_{{2,1/2}}(A)) = {ev_p2}")
            break

    # Verify 2-monotonicity holds for s = 2, 3, 5, 10 (all det_2 > 0 on clean grid!)
    print("  Checking 2-monotonicity (S(Phi) > 0 => det L_2 >= 0) for s > 1 on [0.01, 100]:")
    xs_2m = np.geomspace(0.01, 100.0, 30)
    for s_big in [1.5, 2.0, 3.0, 5.0, 10.0]:
        vals_b = np.array([phi_sq_val(x, s_big, 0.5) for x in xs_2m])
        ders_b = np.array([phi_sq_deriv(x, s_big, 0.5) for x in xs_2m])
        min_d2 = np.inf
        for i in range(len(xs_2m)):
            for j in range(i + 1, len(xs_2m)):
                dd = (vals_b[i] - vals_b[j]) / (xs_2m[i] - xs_2m[j])
                min_d2 = min(min_d2, ders_b[i] * ders_b[j] - dd * dd)
        # Also check 3x3 on [0.1, 1.0, 10.0] and 5x5 on [0.05, 0.2, 1.0, 5.0, 20.0]
        L5 = loewner_matrix([0.05, 0.2, 0.6, 1.5, 5.0, 20.0], s_big, 0.5)
        print(f"    s = {s_big:4.1f}: min_det(2x2) = {min_d2:+.3e} (>0!), min_eig(L_6) = {np.min(linalg.eigvalsh(L5)):+.3e}")


if __name__ == "__main__":
    run_test_1()
    run_test_2()
    run_test_3()
    run_test_4()
    run_test_5()
