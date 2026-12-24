"""Exact Girsanov information of the linear surrogate  dY = -kappa(t) Y dt + sigma dW,
kappa(t) = c sqrt(t_c - t).  All functions are high precision (mpmath)."""
from mpmath import (mp, mpf, sqrt, exp, log, gamma, gammainc, quad, pi, euler, linspace, matrix)


def w(z):
    """Dimensionless variance c^{2/3} v(t) with infinite history; z = (t_c-t) c^{2/3}."""
    b = mpf(4) / 3
    p = b * mpf(z) ** mpf("1.5")
    return b ** (-mpf(2) / 3) * mpf(2) / 3 * exp(p) * gammainc(mpf(2) / 3, p)


def w0():
    """Kibble-Zurek ceiling of the surrogate, (3/4)^{2/3} Gamma(5/3)."""
    return (mpf(3) / 4) ** (mpf(2) / 3) * gamma(mpf(5) / 3)


def J(h):
    """int_h^inf w(z)/z dz, so that I_exact(t_c) = c^{4/3} J(h)/4 (infinite history)."""
    h = mpf(h)
    pts = [log(h)] + [x for x in linspace(-40, 0, 9) if x > log(h)] + [2, 5]
    f = lambda x: w(exp(x))
    return quad(f, pts) + quad(f, linspace(5, 200, 14))


def J_constant():
    """J(h) = w0 (log(1/h) + C) + o(1), C = (2/3)(pi/sqrt3 - gamma_E - log(4/3))."""
    return mpf(2) / 3 * (pi / sqrt(mpf(3)) - euler - log(mpf(4) / 3))


def fisher_qs(c, tc, H):
    """Quasi-stationary Fisher matrix in (t_c, c), closed form."""
    c, tc, H = map(mpf, (c, tc, H))
    itt = c / 4 * (1 / sqrt(H) - 1 / sqrt(tc))
    itc = (sqrt(tc) - sqrt(H)) / 2
    icc = (tc ** mpf("1.5") - H ** mpf("1.5")) / (3 * c)
    return itt, itc, icc


def schur_qs(c, tc, H):
    """Closed-form efficient information on t_c when c is unknown."""
    c, tc, H = map(mpf, (c, tc, H))
    h = sqrt(H / tc)
    return c * sqrt(H) / (4 * H) * (1 - h) ** 3 / (1 + h + h * h)


def variance_exact(c, s, s0, v0):
    """v at distance s from t_c for kappa=c sqrt(s), started from v0 at distance s0 (closed form)."""
    c, s, s0, v0 = map(mpf, (c, s, s0, v0))
    b = 4 * c / 3
    p, p0 = b * s ** mpf("1.5"), b * s0 ** mpf("1.5")
    return v0 * exp(p - p0) + b ** (-mpf(2) / 3) * mpf(2) / 3 * exp(p) * gammainc(mpf(2) / 3, p, p0)


def fisher_exact(c, tc, H):
    """Exact Fisher matrix in (t_c, c) (stationary start at t=0, initial-law term omitted)."""
    c, tc, H = map(mpf, (c, tc, H))
    b = 4 * c / 3; a = mpf(2) / 3; p0 = b * tc ** mpf("1.5")
    G0 = gammainc(a, p0); K0 = b ** (-a) * a; D0 = exp(-p0) / (2 * c * sqrt(tc))
    def vf(s):
        p = b * s ** mpf("1.5")
        return exp(p) * (D0 + K0 * (gammainc(a, p) - G0))
    lo, hi = log(H), log(tc)
    n = max(4, int((hi - lo) / 2) + 2)
    pts = linspace(lo, hi, n)
    itt = quad(lambda x: c ** 2 / 4 * vf(exp(x)), pts)
    itc = quad(lambda x: c / 2 * vf(exp(x)) * exp(x), pts)
    icc = quad(lambda x: exp(2 * x) * vf(exp(x)), pts)
    return itt, itc, icc


def kl_surrogate_c(c1, c2, tc, H):
    """KL between two surrogate laws with c1 != c2 (same t_c, common stationary-under-1 start)."""
    c1, c2, tc, H = map(mpf, (c1, c2, tc, H))
    v0 = 1 / (2 * c1 * sqrt(tc))
    return (c1 - c2) ** 2 / 2 * quad(lambda s: s * variance_exact(c1, s, tc, v0), linspace(H, tc, 9))
