"""Basin hopping for the Thomson problem in the unit disk, version 2.

Energy E = sum_{i<j} 1/|p_i - p_j| with every |p_i| <= 1.
Each charge is p_i = r_i (cos t_i, sin t_i) with r_i in [-1, 1], handled as box bounds by
L-BFGS-B, so charges reach the rim (|r| = 1) on their own and the number on the rim is free.
A final polish fixes the rim set and runs BFGS on (rim angles, interior x, y).

Usage: python disk_bh2.py OUT.csv REFCSV|none REFDIR STEPS CHAINS N1 N2 ...
"""
import sys, os, time
import numpy as np
from numba import njit
from scipy.optimize import minimize


@njit(cache=True)
def eg_polar(z, N):
    r = z[:N]; t = z[N:]
    c = np.cos(t); s = np.sin(t)
    X = r * c; Y = r * s
    FX = np.zeros(N); FY = np.zeros(N); E = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            dx = X[i] - X[j]; dy = Y[i] - Y[j]
            ir = 1.0 / np.sqrt(dx * dx + dy * dy); ir3 = ir * ir * ir
            E += ir
            FX[i] -= dx * ir3; FY[i] -= dy * ir3; FX[j] += dx * ir3; FY[j] += dy * ir3
    g = np.empty(2 * N)
    for i in range(N):
        g[i] = FX[i] * c[i] + FY[i] * s[i]
        g[N + i] = r[i] * (-FX[i] * s[i] + FY[i] * c[i])
    return E, g


@njit(cache=True)
def eg_fixed(x, N, Nb):
    P = np.empty((N, 2))
    for i in range(Nb):
        P[i, 0] = np.cos(x[i]); P[i, 1] = np.sin(x[i])
    for k in range(N - Nb):
        P[Nb + k, 0] = x[Nb + 2 * k]; P[Nb + k, 1] = x[Nb + 2 * k + 1]
    F = np.zeros((N, 2)); E = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            dx = P[i, 0] - P[j, 0]; dy = P[i, 1] - P[j, 1]
            ir = 1.0 / np.sqrt(dx * dx + dy * dy); ir3 = ir * ir * ir
            E += ir
            F[i, 0] -= dx * ir3; F[i, 1] -= dy * ir3; F[j, 0] += dx * ir3; F[j, 1] += dy * ir3
    g = np.empty(x.shape[0])
    for i in range(Nb):
        g[i] = -F[i, 0] * np.sin(x[i]) + F[i, 1] * np.cos(x[i])
    for k in range(N - Nb):
        g[Nb + 2 * k] = F[Nb + k, 0]; g[Nb + 2 * k + 1] = F[Nb + k, 1]
    return E, g


def cart_to_z(P):
    r = np.sqrt((P ** 2).sum(1)); t = np.arctan2(P[:, 1], P[:, 0])
    return np.concatenate([np.minimum(r, 1.0), t])


def z_to_cart(z, N):
    r = z[:N]; t = z[N:]
    return np.c_[r * np.cos(t), r * np.sin(t)]


def relax(P, maxiter=20000):
    N = len(P)
    bounds = [(-1.0, 1.0)] * N + [(None, None)] * N
    res = minimize(eg_polar, cart_to_z(P), args=(N,), jac=True, method="L-BFGS-B", bounds=bounds,
                   options=dict(maxiter=maxiter, maxcor=30, ftol=1e-14, gtol=1e-8))
    return z_to_cart(res.x, N), res.fun


def polish(P, tol=1e-9):
    """Fix the rim set (|p| > 1 - tol), then BFGS on rim angles + interior coordinates."""
    N = len(P); r = np.sqrt((P ** 2).sum(1)); rim = r > 1 - tol
    Nb = int(rim.sum())
    th = np.arctan2(P[rim, 1], P[rim, 0])
    x = np.concatenate([th, P[~rim].ravel()])
    res = minimize(eg_fixed, x, args=(N, Nb), jac=True, method="BFGS", options=dict(gtol=1e-12, maxiter=20000))
    x = res.x if res.fun <= eg_fixed(x, N, Nb)[0] else x
    Q = np.empty((N, 2)); Q[:Nb, 0] = np.cos(x[:Nb]); Q[:Nb, 1] = np.sin(x[:Nb]); Q[Nb:] = x[Nb:].reshape(-1, 2)
    ok = bool(np.all((Q[Nb:] ** 2).sum(1) < 1.0))
    return Q, eg_fixed(x, N, Nb)[0], Nb, ok


def random_start(N, rng):
    r = np.sqrt(rng.uniform(0, 1, N)); a = rng.uniform(0, 2 * np.pi, N)
    return np.c_[r * np.cos(a), r * np.sin(a)]


def perturb(P, rng):
    N = len(P); Q = P.copy(); r = np.sqrt((Q ** 2).sum(1))
    inner = np.where(r < 1 - 1e-9)[0]; rim = np.where(r >= 1 - 1e-9)[0]
    u = rng.random()
    if u < 0.55 and len(inner):            # kick a few interior charges
        k = rng.integers(1, max(2, len(inner) // 5) + 1)
        idx = rng.choice(inner, size=min(k, len(inner)), replace=False)
        Q[idx] += rng.normal(0, 0.7 / np.sqrt(N), (len(idx), 2))
    elif u < 0.75 and len(inner):          # move one interior charge to a random place
        i = rng.choice(inner); rr = np.sqrt(rng.random()); a = rng.uniform(0, 2 * np.pi)
        Q[i] = (rr * np.cos(a), rr * np.sin(a))
    elif u < 0.88 and len(rim):            # pull one rim charge inward
        i = rng.choice(rim); Q[i] *= 1 - rng.uniform(0.05, 0.25)
    elif len(inner):                       # push the outermost interior charge to the rim
        i = inner[np.argmax(r[inner])]; Q[i] /= max(r[i], 1e-12)
    rr = np.sqrt((Q ** 2).sum(1)); big = rr > 1; Q[big] /= rr[big][:, None]
    return Q


def bh(P0, steps, rng):
    N = len(P0)
    P, E = relax(P0)
    cur = (P, E); best = (P, E)
    T = 1e-3 * N / 100
    for _ in range(steps):
        Q, Eq = relax(perturb(cur[0], rng))
        if Eq < cur[1] or rng.random() < np.exp(-(Eq - cur[1]) / T):
            cur = (Q, Eq)
        if Eq < best[1] - 1e-10:
            best = (Q, Eq)
    return best


def main():
    out, refcsv, refdir, steps, chains = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    Ns = [int(a) for a in sys.argv[6:]]
    cfgdir = os.path.join(os.path.dirname(os.path.abspath(out)), "configs2"); os.makedirs(cfgdir, exist_ok=True)
    ref = None
    if refcsv != "none":
        import pandas as pd
        ref = pd.read_csv(refcsv).set_index("N")
    for N in Ns:
        t0 = time.time(); rng = np.random.default_rng(7000 + N)
        cands = []
        Eref = float("nan"); nbref = -1
        if ref is not None:
            nbz = int(ref.loc[N, "Nb_file"])
            Pa = np.loadtxt(os.path.join(refdir, f"disk_n_{N}_{nbz}_best.dat"))
            Qa, Eref, nbref, _ = polish(Pa, tol=1e-7)
            cands.append(bh(Qa, steps, rng))
        for c in range(chains):
            cands.append(bh(random_start(N, rng), steps, rng))
        Pb = min(cands, key=lambda t: t[1])[0]
        Q, E, Nb, ok = polish(Pb)
        np.savetxt(os.path.join(cfgdir, f"disk_N{N}.txt"), Q, fmt="%.16f")
        new = not os.path.exists(out)
        with open(out, "a") as fh:
            if new:
                fh.write("N,Nb_ref,E_ref_polished,Nb_ours,E_ours,diff,valid,secs\n")
            fh.write(f"{N},{nbref},{Eref:.12f},{Nb},{E:.12f},{E - Eref:.3e},{ok},{time.time() - t0:.1f}\n")


if __name__ == "__main__":
    main()
