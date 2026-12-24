"""Input design for the detrended model dZ = (h(t) + u(t) - kappa(t) Z) dt + sigma dW, h in a baseline space."""
import numpy as np


def green(kappa, t):
    """Lower-triangular response matrix: m = K u, midpoint rule on grid t (cell centres)."""
    h = t[1] - t[0]
    A = np.r_[0, np.cumsum((kappa[1:] + kappa[:-1]) * h / 2)]
    D = A[:, None] - A[None, :]
    K = np.tril(np.exp(-np.maximum(D, 0))) * h
    K[np.diag_indices_from(K)] *= 0.5
    return K


def info_operator(kappa, dk, t, baseline=None):
    """Matrix G with ||P_perp(dk * K u)||^2 = u' G u h (information per sigma^-2)."""
    K = green(kappa, t); R = dk[:, None] * K
    if baseline is not None and baseline.shape[1]:
        Q, _ = np.linalg.qr(baseline)
        R = R - Q @ (Q.T @ R)
    return R.T @ R


def top(G):
    w, v = np.linalg.eigh(G)
    x = v[:, -1]
    return w[-1], x * np.sign(x[np.argmax(np.abs(x))])


def safe_opt(G, iters=4000, restarts=6, seed=0):
    """max u'Gu over u>=0, |u|=1 (projected power iteration, multistart incl. both signs of the top vector)."""
    lam, x = top(G); rng = np.random.default_rng(seed); n = len(x)
    best = (-1, None)
    starts = [np.maximum(x, 0), np.maximum(-x, 0)] + [np.abs(rng.standard_normal(n)) for _ in range(restarts)]
    for u in starts:
        u = u / np.linalg.norm(u); old = -1
        for _ in range(iters):
            y = np.maximum(G @ u + 0.05 * lam * u, 0); u = y / np.linalg.norm(y)
            val = u @ G @ u
            if abs(val - old) < 1e-13 * lam: break
            old = val
        if val > best[0]: best = (val, u)
    return best


def pulse_train(t, period, width):
    return ((t % period) < width).astype(float)
