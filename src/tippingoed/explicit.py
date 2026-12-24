"""Explicit objects used in the proofs of docs/THEORY.md."""
import numpy as np


def bang_path(m, e, t1):
    """Explicit plateau-extendable perturbation d of the ramp 1+tau: d(0)=e, 1+d'(0)=sqrt(2m(1+e)), d''=+m on [0,t1],
    then -m? no: +m,-m pattern ending with d=d'=0.  Returns breakpoints and quadratic pieces [(tau0,d0,p0,s)]."""
    p0 = -1 + np.sqrt(2 * m * (1 + e))
    d1 = e + p0 * t1 + m * t1 ** 2 / 2; p1 = p0 + m * t1
    # finish: d''=s1*m for x, then -s1*m for y, reaching (0,0): time-optimal double integrator
    f = d1 + p1 * abs(p1) / (2 * m)
    s = -1.0 if f > 0 else 1.0
    # p1 + s m x - s m y = 0 ; solve quadratic for x
    A = m; B = 2 * s * p1; C = (p1 * p1 / (2 * m)) + s * d1     # m x^2 + 2 s p1 x + p1^2/(2m) + s d1 = 0
    x = (-B + np.sqrt(max(B * B - 4 * A * C, 0))) / (2 * A); y = x + s * p1 / m
    d2 = d1 + p1 * x + s * m * x * x / 2; p2 = p1 + s * m * x
    return [(0.0, t1, e, p0, m), (t1, x, d1, p1, s * m), (t1 + x, y, d2, p2, -s * m)]


def bang_kl(m, e, t1, n=4000):
    """Rigorous-form bound KL/N_rem <= int (sqrt q1 - sqrt q0)^2/(4 sqrt q0) along the explicit path (numerical value)."""
    tot = 0.0; ok = True
    for a, L, d, p, s in bang_path(m, e, t1):
        x = (np.arange(n) + .5) * L / n; v = d + p * x + s * x * x / 2; q0 = 1 + a + x; q1 = q0 + v
        ok &= bool(np.all(q1 >= 0)); q1 = np.maximum(q1, 0)
        tot += np.sum((np.sqrt(q1) - np.sqrt(q0)) ** 2 / (4 * np.sqrt(q0))) * L / n
    return tot if ok else np.inf


def best_bang(m):
    from scipy.optimize import minimize
    f = lambda z: bang_kl(m, np.exp(z[0]) - 1 if True else 0, np.exp(z[1]) / m, n=1500)
    best = min((minimize(f, z0, method="Nelder-Mead", options=dict(xatol=1e-7, fatol=1e-14, maxiter=600)) for z0 in ((.05, -1.), (.5, -.5), (.02, -2.))), key=lambda r: r.fun)
    return float(np.exp(best.x[0]) - 1), float(np.exp(best.x[1]) / m), float(best.fun)


def pulse_efficiency(kappa, d, P):
    """steady-state int m^2 / int u^2 of a periodic pulse train relative to the constant probe (1/kappa^2)."""
    return 1 - 2 * np.sinh(kappa * d / 2) * np.sinh(kappa * (P - d) / 2) / (kappa * d * np.sinh(kappa * P / 2))


def mask_closed(kappa, lam):
    """explicit near-optimal double-pole mask and its exact KL rate."""
    r = np.sqrt((lam - kappa) ** 2 + lam ** 2)
    return (lam - kappa) + r, (lam - kappa) ** 4 / (4 * kappa * (lam + r) ** 2)
