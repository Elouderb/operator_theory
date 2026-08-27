"""Card 946b86ef (2)-(3): branch points and numerical monodromy of q -> A_q(a,b), M_q(a,b).
Continuation rule: march q along a loop in small steps, at each step pick the Lambert-W
branch index k minimising |W_k(z(q)) - W_prev| (search k in a window around k_prev)."""
import numpy as np, mpmath as mp
mp.mp.dps = 20
import functools
print = functools.partial(print, flush=True)
alpha = lambda q: (1 - q) / q
def zA(q, a, b): al = alpha(q); return al * a * b * mp.e**(al * (a + b))
def zM(q, a, b): al = alpha(q); return al * a**b * mp.e**(al * a * b)

def continue_loop(zfun, a, b, center, radius, nsteps, turns=1, k0=0, start_angle=0.0):
    ks = []; q0 = center + radius * np.exp(1j * start_angle)
    w = mp.lambertw(zfun(mp.mpc(q0), a, b), k0); k = k0; ks.append(k)
    first = complex(w / alpha(mp.mpc(q0)))
    for j in range(1, nsteps + 1):
        th = start_angle + 2 * np.pi * turns * j / nsteps
        q = mp.mpc(center + radius * np.exp(1j * th)); z = zfun(q, a, b)
        best, bk = None, k
        for kk in range(k - 2, k + 3):
            wc = mp.lambertw(z, kk); d = abs(wc - w)
            if best is None or d < best: best, bk, wbest = d, kk, wc
        k, w = bk, wbest; ks.append(k)
    last = complex(w / alpha(mp.mpc(center + radius * np.exp(1j * (start_angle + 2*np.pi*turns)))))
    return first, last, k0, k, sorted(set(ks))

def report(tag, res, tol=1e-9):
    f, l, k0, k1, kseen = res
    same = abs(f - l) < tol
    print(f"  {tag}: start {f:.10f} (k={k0}) -> end {l:.10f} (k={k1})   "
          f"{'RETURNS' if same else 'DOES NOT RETURN'}   |diff|={abs(f-l):.3e}  branches visited {kseen}")

print("== A_q(2,2): loops in the q-plane (branch point q* = 4/3, essential sing. at q=0) ==")
report("|q-4/3|=0.10, 1 turn ", continue_loop(zA, 2, 2, 4/3, 0.10, 900, 1))
report("|q-4/3|=0.10, 2 turns", continue_loop(zA, 2, 2, 4/3, 0.10, 1800, 2))
report("|q-4/3|=0.30, 1 turn ", continue_loop(zA, 2, 2, 4/3, 0.30, 1800, 1))
report("|q-1|=0.20,   1 turn ", continue_loop(zA, 2, 2, 1.0, 0.20, 900, 1))
report("|q-0.7|=0.15, 1 turn (no bp enclosed)", continue_loop(zA, 2, 2, 0.7, 0.15, 600, 1))
print("  -- same loops started on the W_{-1} sheet (second sheet):")
report("|q-1|=0.20, 1 turn, k0=-1", continue_loop(zA, 2, 2, 1.0, 0.20, 1200, 1, k0=-1))
report("|q-1|=0.05, 1 turn, k0=-1", continue_loop(zA, 2, 2, 1.0, 0.05, 1200, 1, k0=-1))
print("  -- big loop enclosing q*=4/3 AND the complex bps q_{+-1}=0.0645-+0.528i and q=1:")
report("|q-0.7|=0.90, 1 turn", continue_loop(zA, 2, 2, 0.7, 0.90, 2400, 1))

print("\n== A_q(2,3): two DISTINCT real branch points q_0=1.113850, q_{-1}=1.529543 ==")
report("|q-1.11385|=0.08", continue_loop(zA, 2, 3, 1.113850, 0.08, 1200, 1))
report("|q-1.52954|=0.08", continue_loop(zA, 2, 3, 1.529543, 0.08, 1200, 1))
report("enclosing both: center 1.3217, r=0.30", continue_loop(zA, 2, 3, 1.3217, 0.30, 1500, 1))

print("\n== M_q(2,2) and M_q on the second-strip locus L2 = {a^{b-1}=b} ==")
report("M(2,2) |q-4/3|=0.10", continue_loop(zM, 2, 2, 4/3, 0.10, 900, 1))
a2 = float(mp.mpf(4)**(mp.mpf(1)/3)); print(f"  L2 point (a,b)=({a2:.6f},4): a^b={a2**4:.6f}, ab={a2*4:.6f}")
Cm = a2 * 4; print(f"  predicted M branch point q* = ab/(ab-1) = {Cm/(Cm-1):.6f}")
report("M(4^(1/3),4) |q-q*|=0.06", continue_loop(zM, mp.mpf(4)**(mp.mpf(1)/3), 4, Cm/(Cm-1), 0.06, 1200, 1))
print("\n== off-locus: does the loop change the VALUE meaningfully (not just the branch)? ==")
for q in [1.20, 1.25]:
    print(f"  A_q(2,3) at q={q}: W_0 -> {complex(mp.lambertw(zA(mp.mpf(q),2,3),0)/alpha(mp.mpf(q))):.8f}   "
          f"W_-1 -> {complex(mp.lambertw(zA(mp.mpf(q),2,3),-1)/alpha(mp.mpf(q))):.8f}")
