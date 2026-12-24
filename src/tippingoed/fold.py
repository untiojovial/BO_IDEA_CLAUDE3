"""The true slowly ramped fold dX = (nu (t_c - t) - a X^2 + u) dt + sigma dW.

Canonical units: time 1/k, length k/a, k=(a nu)^{1/3};  z = k (t_c - t), eps = sigma sqrt(a/nu):
      d xi = (z - xi^2 + u) d tau + eps dW,   z = -tau.
Slow solution xi = -Ai'(z)/Ai(z) (Haberman; Peters-Le Berre-Pomeau 2012 for the variance integral)."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import solve_banded
from scipy.special import airy, airye

AIRY_ZERO = 2.338107410459767


def xi_slow(z):
    a = airye(z) if z > 0 else airy(z)
    return -a[1] / a[0]


def V0_closed():
    from mpmath import log, pi, airyai
    return log(3) / (24 * pi ** 2 * airyai(0) ** 4)


def lna_profile(z_end=-2.0, z_start=4000.0, rtol=1e-11):
    """Linear-noise variance V(z) and detrended information J_A(z)=int_z^inf (2 xi')^2 V."""
    def rhs(tau, y):
        z = z_start - tau
        x = xi_slow(z)
        kp = 2 * (x * x - z)
        return [-4 * x * y[0] + 1, kp * kp * y[0]]
    s = solve_ivp(rhs, [0, z_start - z_end], [1 / (4 * np.sqrt(z_start)), 1 / (2 * np.sqrt(z_start))],
                  method="LSODA", rtol=rtol, atol=1e-14, dense_output=True)
    return (lambda z: s.sol(z_start - z)[0]), (lambda z: s.sol(z_start - z)[1])


def fokker_planck(eps, z0=8.0, z1=-6.0, u=None, L=-8.0, R=9.0, n=1700, nt=7000, drift=None, x0=None, stages=2):
    """Survival and moments of the canonical fold with absorption at L.
    Scharfetter-Gummel fluxes, backward Euler start then Crank-Nicolson."""
    x = np.linspace(L, R, n + 2)
    dx = x[1] - x[0]
    xm = 0.5 * (x[1:] + x[:-1])
    D = eps ** 2 / 2
    dt = (z0 - z1) / nt
    u = u or (lambda tau: 0.0)
    drift = drift or (lambda tau, y: z0 - tau - y * y)

    def bern(q):
        q = np.clip(q, -500, 500)
        with np.errstate(all="ignore"):
            r = np.where(np.abs(q) < 1e-8, 1 - q / 2, q / np.expm1(q))
        return r

    def bands(tau):
        b = drift(tau, xm) + u(tau)
        p = b * dx / D
        up = D / dx ** 2 * bern(-p)      # flux i -> i+1 rate
        dn = D / dx ** 2 * bern(p)       # flux i+1 -> i rate
        up = up.copy(); dn = dn.copy()
        up[-1] = 0; dn[-1] = 0           # reflecting right end
        lo = up[1:-1]; hi = dn[1:-1]
        di = -(up[1:] + dn[:-1])
        return lo, di, hi
    m0 = np.sqrt(z0) if x0 is None else x0
    s0 = eps * np.sqrt(1 / (4 * np.sqrt(z0))) if x0 is None else max(3 * dx, 0.02)
    p = np.exp(-(x[1:-1] - m0) ** 2 / (2 * s0 ** 2)); p /= p.sum() * dx
    out = np.zeros((nt + 1, 4)); xi = x[1:-1]
    def rec(i):
        S = p.sum() * dx; m = (p * xi).sum() * dx / max(S, 1e-300)
        out[i] = S, m, (p * (xi - m) ** 2).sum() * dx / max(S, 1e-300), (p * (xi ** 2 - (p * xi ** 2).sum() * dx / max(S, 1e-300)) ** 2).sum() * dx
    rec(0); damp = 0
    for i in range(nt):
        jump = i > 0 and abs(u((i + 0.5) * dt) - u((i - 0.5) * dt)) > 1e-9
        damp = 6 if (i < 20 or jump) else max(damp - 1, 0)          # Rannacher damping after data/probe jumps
        th = 1.0 if damp > 0 else 0.5
        lo, di, hi = bands((i + 0.5) * dt)
        rhs = p + (1 - th) * dt * (di * p + np.r_[0, lo * p[:-1]] + np.r_[hi * p[1:], 0])
        ab = np.zeros((3, n))
        ab[0, 1:] = -th * dt * hi; ab[1] = 1 - th * dt * di; ab[2, :-1] = -th * dt * lo
        p = np.maximum(solve_banded((1, 1), ab, rhs), 0)
        rec(i + 1)
    tau = np.linspace(0, z0 - z1, nt + 1)
    return dict(tau=tau, z=z0 - tau, S=out[:, 0], mean=out[:, 1], var=out[:, 2], varsq=out[:, 3])


def coupled_paths(eps, us, z0=8.0, z1=-6.0, dt=2e-3, n=20000, seed=0, L=-8.0):
    """Synchronously coupled paths for several probes; exact Riccati sub-step + noise kicks
    (order preserving, unlike explicit Euler). Returns escape times and any order violation."""
    rng = np.random.default_rng(seed)
    N = int(round((z0 - z1) / dt)); k = len(us)
    x = np.full((k, n), np.sqrt(z0)); esc = np.full((k, n), np.inf); viol = 0
    for i in range(N):
        tau = i * dt; z = z0 - tau - dt / 2
        dW = rng.standard_normal(n) * np.sqrt(dt) * eps
        for j, u in enumerate(us):
            m = z + u(tau + dt / 2); alive = np.isfinite(x[j]) & (esc[j] == np.inf)
            y, dead = riccati_step(x[j], m, dt)
            y = y + dW
            hit = alive & (dead | (y < L))
            esc[j, hit] = tau + dt
            x[j] = np.where(alive & ~hit, y, -np.inf)
        if k > 1:
            for j in range(1, k):
                viol += int(np.sum(x[j] < x[0] - 1e-12))
    return esc, x, viol


def riccati_step(x, m, dt):
    """Exact flow of x' = m - x^2 over dt (constant m); returns (value, exploded flag)."""
    if m > 1e-14:
        r = np.sqrt(m); t = np.tanh(r * dt)
        den = 1 + x * t / r; num = x + r * t
    elif m < -1e-14:
        r = np.sqrt(-m); t = np.tan(r * dt)
        den = 1 + x * t / r; num = x - r * t
    else:
        den = 1 + x * dt; num = x
    dead = ~(den > 0)
    with np.errstate(all="ignore"):
        return np.where(dead, -np.inf, num / np.where(dead, 1.0, den)), dead
