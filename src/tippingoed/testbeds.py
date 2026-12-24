"""Phase-4 testbeds.  Every model is written so that escape is Z -> -infinity (or below a threshold) and u >= 0 is the safe side."""
import numpy as np
from scipy.optimize import brentq
from . import safeprobe as SP

ALPHA, Z95 = .05, 1.6448536269514722


class NormalForm:
    """dZ = (nu(tc-t) - a (Z-b)^2 + u)dt + sigma dW, optional ramp stop (plateau) at time t_stop."""
    def __init__(s, sigma, a=1., nu=.25, tc=16., b=.7, t_stop=np.inf, z_abs=-6.):
        s.sigma, s.a, s.nu, s.tc, s.b, s.t_stop, s.z_abs = sigma, a, nu, tc, b, t_stop, z_abs
    def mu(s, t): return s.nu * (s.tc - min(t, s.t_stop))
    def q(s, t): return 4 * s.a * s.mu(t)
    def init(s, n, rng):
        k = np.sqrt(s.q(0)); return s.b + k / (2 * s.a) + s.sigma / np.sqrt(2 * k) * rng.standard_normal(n)
    def step(s, z, t, u, dt, rng): return z + (s.mu(t) - s.a * (z - s.b) ** 2 + u) * dt + s.sigma * np.sqrt(dt) * rng.standard_normal(len(z))
    obs = staticmethod(lambda z: z)
    def escaped(s, z): return z < s.z_abs


class Voltage(NormalForm):
    """Single load on a line: tau V' = (E V - V^2)/X - Q(t) + u, u = temporary reactive support.  Exactly quadratic in V."""
    def __init__(s, sigma, E=1., X=.5, tau=.5, Q0=.1, Qdot=.03, z_abs=-1.):
        s.par = (E, X, tau, Q0, Qdot); a = 1 / (X * tau); super().__init__(sigma, a, Qdot / tau, (E * E / (4 * X) - Q0) / Qdot, E / 2, np.inf, z_abs)


class WilsonCowan:
    """E-I neural mass; seizure onset is the saddle-node of the low-activity state when the drive P(t) grows.
    Z = -E/L, time in units of tau0 membrane constants; u = additive hyperpolarising stimulation, noise on E."""
    wee, wei, wie, wii, the, thi, taui = 14., 8., 10., 1., 4.5, 5., .25
    def __init__(s, sigma, tc=16., dP=.6, L=.1, tau0=5.):
        s.sigma, s.tc, s.dP, s.L, s.tau0 = sigma, tc, dP, L, tau0
        g = lambda e: s._P(e + 1e-6) - s._P(e - 1e-6); s.Ef = brentq(g, .03, .2); s.Pf = s._P(s.Ef)
    S = staticmethod(lambda x: 1 / (1 + np.exp(-x)))
    def _I(s, E): return brentq(lambda i: i - s.S(s.wie * E - s.wii * i - s.thi), 0, 1)
    def _P(s, E): return np.log(E / (1 - E)) - s.wee * E + s.wei * s._I(E) + s.the
    def P(s, t): return s.Pf - s.dP * (1 - t / s.tc)
    def eq(s, t): return brentq(lambda e: s._P(e) - s.P(t), 1e-4, s.Ef)
    def q(s, t):
        e = s.eq(t); i = s._I(e); s1, s2 = e * (1 - e), i * (1 - i)
        J = np.array([[-1 + s.wee * s1, -s.wei * s1], [s.wie * s2 / s.taui, (-1 - s.wii * s2) / s.taui]]); return (-np.linalg.eigvals(J).real.max() * s.tau0) ** 2
    def init(s, n, rng):
        e = s.eq(0); k = np.sqrt(s.q(0)); return np.stack([e + s.L * s.sigma / np.sqrt(2 * k) * rng.standard_normal(n), np.full(n, s._I(e))])
    def step(s, x, t, u, dt, rng):
        E, I = x; h = dt * s.tau0
        dE = -E + s.S(s.wee * E - s.wei * I + s.P(t) - s.the); dI = (-I + s.S(s.wie * E - s.wii * I - s.thi)) / s.taui
        return np.stack([E + dE * h - s.L * u * dt + s.L * s.sigma * np.sqrt(dt) * rng.standard_normal(E.shape), I + dI * h])
    def obs(s, x): return -x[0] / s.L
    def escaped(s, x): return x[0] > .4


def schedule(policy, N, dt, E, U, period=1., width=.1):
    tp = np.arange(N) * dt; on = ((tp % period) < width * period - 1e-12).astype(float); amp = min(U, np.sqrt(E / (on.sum() * dt))); per = on * amp
    if policy == "passive": return np.zeros(N)
    if policy == "periodic": return per                                       # safe side
    if policy == "adhoc": return -per                                         # pulses towards the fold (excitatory / load pulses)
    if policy == "symmetric": return per * np.where((tp + 1e-9) // period % 2 == 0, 1., -1.)
    raise ValueError(policy)


def run(dyn, policy, n, T, E=10., U=6., dt=5e-3, block=1., prior_sd=(10, 2, 5, 3), seed=0, cert=True):
    """Simulates one policy; returns end-of-block histories of estimate, pointwise s.e. and anytime-valid interval of q(t).
    'safe' = SAFE-PROBE-OED: constant pilot in the first half block, then receding-horizon c-optimal safe design."""
    rng = np.random.default_rng(seed); sig = dyn.sigma; N = int(round(T / dt)); nb = int(round(block / dt)); x = dyn.init(n, rng); z = dyn.obs(x)
    R = np.diag((sig / np.asarray(prior_sd, float)) ** 2); V = np.repeat(R[None], n, 0); s = np.zeros((n, 4)); esc = np.full(n, np.inf); used = np.zeros(n); pat = np.zeros((n, nb)); H = []
    fixed = None if policy == "safe" else schedule(policy, N, dt, E, U)
    for i in range(N):
        t = i * dt; alive = np.isinf(esc)
        if policy == "safe" and i % nb == 0:
            if i == 0: pat[:] = min(U, np.sqrt(E / T)); pat[:, nb // 2:] = 0
            else:
                th = np.linalg.solve(V, s[..., None])[..., 0]; th[:, 3] = np.clip(th[:, 3], .05, 50); left = np.maximum(E - used, 0)
                pl, h = SP.plan(z, t, th, V, left, U, T, T); pat = pl[:, np.minimum(((np.arange(nb) + .5) * dt / h).astype(int), pl.shape[1] - 1)]
        u = np.minimum(pat[:, i % nb], np.sqrt(np.maximum(E - used, 0) / dt)) if policy == "safe" else np.full(n, fixed[i])
        x1 = dyn.step(x, t, u, dt, rng); z1 = dyn.obs(x1); f = SP.features(t, z) * alive[:, None]
        V += f[:, :, None] * f[:, None, :] * dt; s += f * ((z1 - z - u * dt) * alive)[:, None]; used += u * u * dt * alive
        x = np.where(alive, x1, x); z = np.where(alive, z1, z); esc[alive & dyn.escaped(x)] = t + dt
        if (i + 1) % nb == 0:
            tt = t + dt; th = np.linalg.solve(V, s[..., None])[..., 0]; g = SP.dq_of(th, tt); se = sig * np.sqrt(np.einsum("ni,ni->n", g, np.linalg.solve(V, g[..., None])[..., 0]))
            lo, hi = (np.full(n, np.nan),) * 2
            if cert: c, G, r2, _ = SP.ellipsoid(V, s, R, np.zeros(4), sig, ALPHA); lo, hi = SP.q_interval(c, G, r2, tt, 40)
            H.append((SP.q_of(th, tt), se, lo, hi))
    q, se, lo, hi = (np.array(a).T for a in zip(*H)); A = 4 * th[:, 3] * th[:, 1]
    return dict(t=np.arange(1, q.shape[1] + 1) * block, q=q, se=se, lo=lo, hi=hi, esc=esc, energy=used, tc=-(4 * th[:, 3] * th[:, 0] + th[:, 2] ** 2) / np.where(A == 0, np.nan, A), th=th, V=V, s=s)


def summary(dyn, r, T, tc, kappa_star):
    ok = np.isinf(r["esc"]); q = dyn.q(T); f = lambda x: float(np.median(x[ok])); al = (r["q"] + Z95 * r["se"] < kappa_star ** 2) & (r["t"] >= 2)
    alc = (r["hi"] < dyn.q(0)); first = lambda a: np.where(a.any(1), r["t"][a.argmax(1)], np.inf)
    ta, qt = first(al), np.array([dyn.q(t) for t in r["t"]])
    return dict(n=len(ok), escaped=int((~ok).sum()), kappa_err=f(np.abs(np.sqrt(np.maximum(r["q"][:, -1], 0) / q) - 1)), tc_err=f(np.abs(r["tc"] - tc)), alarm_rate=float((np.isfinite(ta) & ok).mean()),
        anticipation=float(np.mean(np.where(np.isfinite(ta) & ok, tc - ta, 0.))), false_alarm_early=float(np.mean((al & (qt >= kappa_star ** 2)[None]).any(1))), cert_alarm=float(np.mean(alc.any(1) & ok)),
        cert_violation=float(np.mean(((r["lo"] > qt) | (r["hi"] < qt))[ok].any(1))), width=f(r["hi"][:, -1] - r["lo"][:, -1]), energy=float(r["energy"].mean()))
