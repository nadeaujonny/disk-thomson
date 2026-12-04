"""Basin-hopping search for the Thomson problem in the unit disk.

Energy: E = sum_{i<j} 1/|r_i - r_j|, all |r_i| <= 1.
Parametrization (as in Amore & Zarate 2023): Nb charges pinned to the rim, given by angles;
the other N - Nb charges move freely inside. A configuration is valid only if every interior
charge ends strictly inside the disk.

Usage: python disk_bh.py OUTCSV AZCSV AZDIR STEPS N1 N2 ... (each worker gets a list of N)
"""
import sys, os, time, json
import numpy as np
from numba import njit
from scipy.optimize import minimize


@njit(cache=True, fastmath=False)
def eg(x, N, Nb):
    P = np.empty((N, 2))
    for i in range(Nb):
        P[i, 0] = np.cos(x[i]); P[i, 1] = np.sin(x[i])
    for k in range(N - Nb):
        P[Nb + k, 0] = x[Nb + 2 * k]; P[Nb + k, 1] = x[Nb + 2 * k + 1]
    F = np.zeros((N, 2)); E = 0.0
    for i in range(N):
        for j in range(i + 1, N):
            dx = P[i, 0] - P[j, 0]; dy = P[i, 1] - P[j, 1]
            r2 = dx * dx + dy * dy; ir = 1.0 / np.sqrt(r2); ir3 = ir * ir * ir
            E += ir
            F[i, 0] -= dx * ir3; F[i, 1] -= dy * ir3
            F[j, 0] += dx * ir3; F[j, 1] += dy * ir3
    g = np.empty(x.shape[0])
    for i in range(Nb):
        g[i] = -F[i, 0] * np.sin(x[i]) + F[i, 1] * np.cos(x[i])
    for k in range(N - Nb):
        g[Nb + 2 * k] = F[Nb + k, 0]; g[Nb + 2 * k + 1] = F[Nb + k, 1]
    return E, g


def f(x, N, Nb):
    E, g = eg(x, N, Nb)
    return E, g


def to_P(x, N, Nb):
    P = np.empty((N, 2))
    P[:Nb, 0] = np.cos(x[:Nb]); P[:Nb, 1] = np.sin(x[:Nb]); P[Nb:] = x[Nb:].reshape(-1, 2)
    return P


def relax(x, N, Nb, polish=False):
    r = minimize(f, x, args=(N, Nb), jac=True, method="L-BFGS-B",
                 options=dict(maxiter=20000, maxcor=30, ftol=1e-15, gtol=1e-9))
    x = r.x
    if polish:
        r2 = minimize(f, x, args=(N, Nb), jac=True, method="BFGS", options=dict(gtol=1e-12, maxiter=20000))
        if r2.fun <= r.fun:
            x = r2.x
    E = eg(x, N, Nb)[0]
    P = to_P(x, N, Nb)
    ok = bool(np.all((P[Nb:] ** 2).sum(1) < 1.0))
    return x, E, ok


def random_start(N, Nb, rng):
    th = np.linspace(0, 2 * np.pi, Nb, endpoint=False) + rng.uniform(0, 1)
    m = N - Nb
    r = 0.9 * np.sqrt(rng.uniform(0, 1, m)); a = rng.uniform(0, 2 * np.pi, m)
    return np.concatenate([th, np.c_[r * np.cos(a), r * np.sin(a)].ravel()])


def perturb(x, N, Nb, rng):
    y = x.copy(); m = N - Nb
    xy = y[Nb:].reshape(-1, 2)
    mode = rng.random()
    if mode < 0.6:          # kick a few interior charges
        k = rng.integers(1, max(2, m // 5) + 1)
        idx = rng.choice(m, size=min(k, m), replace=False)
        xy[idx] += rng.normal(0, 0.6 / np.sqrt(N), (len(idx), 2))
    elif mode < 0.85:       # relocate one interior charge to a random spot
        i = rng.integers(m)
        rr = 0.9 * np.sqrt(rng.random()); a = rng.uniform(0, 2 * np.pi)
        xy[i] = (rr * np.cos(a), rr * np.sin(a))
    else:                   # rotate the interior as a block against the rim
        a = rng.normal(0, 0.3 / np.sqrt(N)); c, s = np.cos(a), np.sin(a)
        xy[:] = xy @ np.array([[c, s], [-s, c]])
    rr = np.sqrt((xy ** 2).sum(1)); big = rr > 0.97
    xy[big] *= (0.97 / rr[big])[:, None]
    y[:Nb] += rng.normal(0, 0.05 / Nb, Nb)
    return y


def bh(N, Nb, steps, rng, x0=None):
    if N - Nb < 1:
        return None
    x = x0 if x0 is not None else random_start(N, Nb, rng)
    x, E, ok = relax(x, N, Nb)
    tries = 0
    while not ok and tries < 20:
        x, E, ok = relax(random_start(N, Nb, rng), N, Nb); tries += 1
    if not ok:
        return None
    cur = (x, E); best = (x, E)
    T = 2e-3 * N / 100
    for s in range(steps):
        y, Ey, ok = relax(perturb(cur[0], N, Nb, rng), N, Nb)
        if not ok:
            continue
        if Ey < cur[1] or rng.random() < np.exp(-(Ey - cur[1]) / T):
            cur = (y, Ey)
        if Ey < best[1] - 1e-10:
            best = (y, Ey)
    return best


def az_x(P):
    r = np.sqrt((P ** 2).sum(1)); rim = r > 1 - 1e-7
    th = np.arctan2(P[rim, 1], P[rim, 0])
    return np.concatenate([th, P[~rim].ravel()]), int(rim.sum())


def main():
    out, azcsv, azdir, steps = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
    Ns = [int(a) for a in sys.argv[5:]]
    import pandas as pd
    use_az = azcsv != "none"
    if use_az:
        az = pd.read_csv(azcsv).set_index("N")
    cfgdir = os.path.join(os.path.dirname(out), "configs"); os.makedirs(cfgdir, exist_ok=True)
    for N in Ns:
        t0 = time.time(); rng = np.random.default_rng(1000 + N)
        nbfit = int(round(2.84328 * N ** (2 / 3) - 0.530196 * N ** (1 / 3) - 2.32866))
        best = (None, np.inf, None)
        if use_az:
            nbz = int(az.loc[N, "Nb_file"])
            P = np.loadtxt(os.path.join(azdir, f"disk_n_{N}_{nbz}_best.dat"))
            x0, nb0 = az_x(P)
            xa, Ea, oka = relax(x0, N, nb0, polish=True)
            b = bh(N, nb0, steps, rng, x0=xa.copy())       # hop from the record itself
            if b and b[1] < best[1]: best = (b[0], b[1], nb0)
            cand = sorted({nb0 - 1, nb0, nb0 + 1, nbfit})
        else:
            nb0, Ea = nbfit, float("nan")
            cand = [nbfit - 1, nbfit, nbfit + 1]
        cand = [c for c in cand if 3 <= c < N]
        for nb in cand:                                       # hop from random starts
            b = bh(N, nb, steps, rng)
            if b and b[1] < best[1]: best = (b[0], b[1], nb)
        x, E, ok = relax(best[0], N, best[2], polish=True)
        np.savetxt(os.path.join(cfgdir, f"disk_N{N}_Nb{best[2]}.txt"), to_P(x, N, best[2]), fmt="%.16f")
        line = f"{N},{nb0},{Ea:.12f},{best[2]},{E:.12f},{E-Ea:.3e},{ok},{time.time()-t0:.1f}\n"
        newfile = not os.path.exists(out)
        with open(out, "a") as fh:
            if newfile: fh.write("N,Nb_AZ,E_AZ_relaxed,Nb_ours,E_ours,diff,valid,secs\n")
            fh.write(line)


if __name__ == "__main__":
    main()
