"""Fold versus slow plateau over the class |q''| <= M, q = kappa^2 (= 4 a mu).

Dimensionless: H = remaining linear horizon, m = M H / r (relative change of the ramp rate over H),
N_rem = kappa(T) H.  Least favourable KL of a linear ramp against the plateau set: N_rem * Phi(m)."""
import numpy as np


def interval(q, r, M):
    """Earliest and latest collapse compatible with (q, slope -r) at T and |q''|<=M."""
    lo = (np.sqrt(r * r + 2 * M * q) - r) / M
    d = r * r - 2 * M * q
    return lo, ((r - np.sqrt(d)) / M if d >= 0 else np.inf)


def phi(m, record=np.inf, n=700):
    """Phi(m) = min (1/16) int d^2 (1+tau)^{-3/2} s.t. |d''|<=m and a plateau is reachable after T.
    Solved in the scaled variables x = m tau, D = m d (well conditioned for small m)."""
    import cvxpy as cp
    if m >= 0.5:
        return 0.0, None, None
    R = min(record * m, 9.0)
    g = np.linspace(0, 1, n + 1)
    a = min(1.0, 3 * m / R)
    x = R * (0.5 * a * g + (1 - 0.5 * a) * g ** 3); h = np.diff(x)
    d = cp.Variable(n + 1); p = cp.Variable(n + 1); s = cp.Variable(n); y = cp.Variable(nonneg=True)
    cons = [d[1:] == d[:-1] + cp.multiply(h, p[:-1]) + cp.multiply(h ** 2 / 2, s),
            p[1:] == p[:-1] + cp.multiply(h, s), cp.abs(s) <= 1, x + m + d >= 0,
            y >= 1 + p[0], cp.square(y) <= 2 * (m + d[0])]
    if record * m > 9.0:
        cons += [d[n] == 0, p[n] == 0]
    wm = np.sqrt(h * ((x[1:] + x[:-1]) / 2 + m) ** -1.5 / 16)
    pr = cp.Problem(cp.Minimize(cp.sum_squares(cp.multiply(wm, (d[1:] + d[:-1]) / 2))), cons)
    pr.solve(solver=cp.CLARABEL)
    if pr.status != "optimal":
        raise RuntimeError(pr.status)
    return float(pr.value) * m ** -1.5, x / m, d.value / m


def kl_qs_exact(N, t, d):
    """Quasi-stationary KL rate (k1-k0)^2/(4 k0) integrated along the pair."""
    k0 = np.sqrt(1 + t); k1 = np.sqrt(np.maximum(1 + t + d, 0))
    f = (k1 - k0) ** 2 / (4 * k0)
    return N * np.trapezoid(f, t)
