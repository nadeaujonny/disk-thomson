import numpy as np, math

def _unpack(x, N, Nb):
    P = np.empty((N, 2))
    P[:Nb, 0] = np.cos(x[:Nb]); P[:Nb, 1] = np.sin(x[:Nb]); P[Nb:] = x[Nb:].reshape(-1, 2)
    return P

def energy_exact(P):
    d = P[:, None, :] - P[None, :, :]; r = np.sqrt((d ** 2).sum(-1)); iu = np.triu_indices(len(P), 1)
    return math.fsum((1.0 / r[iu]).tolist())

def grad_hess(x, N, Nb):
    P = _unpack(x, N, Nb)
    d = P[:, None, :] - P[None, :, :]; r2 = (d ** 2).sum(-1); np.fill_diagonal(r2, 1.0)
    ir = 1 / np.sqrt(r2); np.fill_diagonal(ir, 0.0); ir3 = ir ** 3; ir5 = ir3 * ir * ir
    G = -(d * ir3[:, :, None]).sum(1)                       # dE/dP_i
    B = 3 * d[:, :, :, None] * d[:, :, None, :] * ir5[:, :, None, None] - np.eye(2) * ir3[:, :, None, None]
    Hc = np.zeros((N, 2, N, 2))
    Hc[np.arange(N), :, np.arange(N), :] = B.sum(1)
    Hc -= B.transpose(0, 2, 1, 3)
    Hc = Hc.reshape(2 * N, 2 * N)
    n = Nb + 2 * (N - Nb); J = np.zeros((2 * N, n))
    J[2 * np.arange(Nb), np.arange(Nb)] = -np.sin(x[:Nb]); J[2 * np.arange(Nb) + 1, np.arange(Nb)] = np.cos(x[:Nb])
    k = np.arange(N - Nb); J[2 * (Nb + k), Nb + 2 * k] = 1; J[2 * (Nb + k) + 1, Nb + 2 * k + 1] = 1
    g = J.T @ G.ravel()
    H = J.T @ Hc @ J
    H[np.arange(Nb), np.arange(Nb)] += -(G[:Nb] * P[:Nb]).sum(1)
    return g, H

def newton(P, Nb, iters=30):
    """P: rim charges first (|p| = 1), interior after. Returns (P, E, |g|, min Hessian eigenvalue)."""
    N = len(P)
    x = np.concatenate([np.arctan2(P[:Nb, 1], P[:Nb, 0]), P[Nb:].ravel()])
    E = energy_exact(_unpack(x, N, Nb))
    for _ in range(iters):
        g, H = grad_hess(x, N, Nb)
        if np.abs(g[1:]).max() < 1e-13: break
        step = np.zeros_like(x); step[1:] = np.linalg.solve(H[1:, 1:], g[1:]); t = 1.0  # fix rim angle 0 (rotation mode)
        while t > 1e-6:
            xn = x - t * step; Pn = _unpack(xn, N, Nb)
            if np.all((Pn[Nb:] ** 2).sum(1) < 1):
                En = energy_exact(Pn)
                if En <= E + 1e-11: break
            t /= 2
        if t <= 1e-6: break
        x, E = xn, En
    g, H = grad_hess(x, N, Nb)
    return _unpack(x, N, Nb), E, float(np.abs(g[1:]).max()), float(np.linalg.eigvalsh(H[1:, 1:])[0])

def rim_first(P, tol=1e-6):
    r = np.sqrt((P ** 2).sum(1)); idx = np.argsort(-r); P = P[idx].copy(); r = r[idx]
    Nb = int((r > 1 - tol).sum()); P[:Nb] /= r[:Nb, None]
    return P, Nb
