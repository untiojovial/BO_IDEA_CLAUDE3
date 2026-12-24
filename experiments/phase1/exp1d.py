"""Exp 1D: safe active probing: positivity, price of safety, unknown baseline, nonlinear fold, symmetric bifurcations."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from tippingoed import probe as Pb, fold as F
from common import save

def setup(n=700, tc=20.0, H=2.0, c=1.0):
    t = (np.arange(n) + .5) * (tc - H) / n; s = tc - t
    return t, c * np.sqrt(s), c / (2 * np.sqrt(s)), (np.sqrt(s) if True else None)

def poly(t, d):
    x = 2 * (t - t[0]) / (t[-1] - t[0]) - 1
    return np.polynomial.legendre.legvander(x, d - 1) if d else np.zeros((len(t), 0))

def positivity(_):
    rng = np.random.default_rng(3); t, *_ = setup(400); bad = 0; mn = 1
    for i in range(200):
        k = np.exp(np.convolve(rng.standard_normal(500) * rng.uniform(.2, 3), np.ones(100) / 10, "valid")[:400] * .3)
        w = rng.standard_normal(400) * (rng.random(400) < rng.uniform(.05, 1))     # arbitrary sign/sparse sensitivity
        lam, x = Pb.top(Pb.info_operator(k, w, t)); 
        bad += x.min() < -1e-8 * x.max()
        u = rng.standard_normal(400); K = Pb.green(k, t)
        bad += np.any(np.abs(K @ u) > K @ np.abs(u) + 1e-12)
    # Schur criterion with c unknown: |u| never worse than u (Loewner)
    t, k, dk, dc = setup(400); K = Pb.green(k, t); worst = 0
    for i in range(300):
        u = np.convolve(rng.standard_normal(460), np.ones(rng.integers(1, 60)), "same")[:400]
        M = lambda u: np.array([[np.sum((a * (K @ u)) * (b * (K @ u))) for a in (dk, dc)] for b in (dk, dc)])
        D = M(np.abs(u)) - M(u); worst = min(worst, np.linalg.eigvalsh(D)[0] / np.trace(M(np.abs(u))))
    return dict(violations=int(bad), loewner_min_eig=worst)

def price(d):
    t, k, dk, _ = setup(); G = Pb.info_operator(k, dk, t, poly(t, d)); lam, x = Pb.top(G); s, us = Pb.safe_opt(G)
    # amplitude constraint |u|<=1 vs 0<=u<=1: alternating maximisation of a convex quadratic (vertex solutions)
    def bang(lo, rs=40):
        rng = np.random.default_rng(d); best = 0
        for r in range(rs):
            u = np.sign(x) if r == 0 else (np.sign(-x) if r == 1 else np.sign(np.convolve(rng.standard_normal(900), np.ones(rng.integers(3, 150)), "same")[:700]))
            u = np.where(u > 0, 1.0, lo)
            for _ in range(300):
                v = np.where(G @ u > 0, 1.0, lo)
                if np.array_equal(u, v): break
                u = v
            best = max(best, u @ G @ u)
        return best
    a, b = bang(-1.0), bang(0.0)
    per = {}
    for P, wd in ((2.0, .2), (2.0, 1.0), (6.0, 3.0)):
        u = Pb.pulse_train(t, P, wd); per[f"{P}/{wd}"] = float(u @ G @ u / (u @ u) / s)
    const = np.ones_like(t)
    return dict(baseline_dim=d, lam_free=lam, lam_safe=s, price_energy=lam / s, price_amplitude=a / b, sign_changes=int(np.sum(np.abs(np.diff(np.sign(x[np.abs(x) > 1e-6 * abs(x).max()]))) > 0)),
                pulses_over_safe_opt=per, constant_over_safe_opt=float(const @ G @ const / (const @ const) / s),
                u_safe=us[::7].tolist() if d in (0, 1, 3) else None, u_free=x[::7].tolist() if d in (0, 1, 3) else None, t=t[::7].tolist() if d in (0, 1, 3) else None)

def mc_no_free_probe(_):
    """Two hypotheses with adapted baselines: same LR law whatever the probe energy; twin control restores the gain."""
    rng = np.random.default_rng(5); T = 8.0; N = 800; dt = T / N; k1, k2, s = 1.0, 0.7, 0.05; out = {}
    for U in (0.0, 1.0, 10.0):
        n = 40000; z = rng.standard_normal(n) * s / np.sqrt(2 * k1); y = rng.standard_normal(n) * s / np.sqrt(2 * k1); m = 0.0; ll = np.zeros(n); lt = np.zeros(n)
        for i in range(N):
            u = U if (i * dt) % 2 < 1 else 0.0; h2 = (k2 - k1) * m          # baseline of hypothesis 2 absorbs the probe (h1=0)
            dW = rng.standard_normal(n) * np.sqrt(dt); dV = rng.standard_normal(n) * np.sqrt(dt)
            d = (-(k1 - k2) * z - h2) / s; ll += d * dW + d * d * dt / 2
            dc = (-(k1 - k2) * y - h2) / s; lt += dc * dV + dc * dc * dt / 2  # unprobed twin sharing the baseline
            z = z + (u - k1 * z) * dt + s * dW; y = y - k1 * y * dt + s * dV; m += (u - k1 * m) * dt
        out[str(U)] = dict(KL_single=ll.mean(), se=ll.std() / n ** .5, KL_twin=(ll + lt).mean())
    out["passive_formula"] = (k1 - k2) ** 2 * T / (4 * k1)
    return out

def nonlinear(eps):
    """Full nonlinear canonical fold: FP survival with/without probe and information on the curvature a (MC, coupled)."""
    z0, z1 = 5.0, 1.0; base = 1.0
    prob = {"none": lambda A: (lambda s: 0.0), "pulses+": lambda A: (lambda s: A if s % 1.0 < .3 else 0.0), "pulses+-": lambda A: (lambda s: (A if s % 2.0 < .3 else (-A if 1.0 <= s % 2.0 < 1.3 else 0.0)))}
    rows = []
    for name, A in (("none", 0), ("pulses+", 1.0), ("pulses+", 3.0), ("pulses+", 10.0), ("pulses+-", 1.0), ("pulses+-", 3.0)):
        u = prob[name](A); r = F.fokker_planck(eps, z0=z0, z1=z1, u=u, L=-6 if eps < .5 else -9, R=6 if A < 9 else 8, n=int(min(6000, max(1500, 900 / eps))), nt=9000 if eps < .15 else 4000)
        tau = r["tau"]; alive = r["S"]; m2 = r["mean"] ** 2 + r["var"]           # E X^2 | alive
        tt = 2 * tau / tau[-1] - 1; out = {}
        for d in (0, 1, 3, 6):
            B = np.polynomial.legendre.legvander(tt, d - 1) if d else np.zeros((len(tt), 0))
            w = np.sqrt(np.maximum(alive, 0)); y = m2 * w; X = B * w[:, None]
            res = y - (X @ np.linalg.lstsq(X, y, rcond=None)[0] if d else 0); out[d] = float((np.sum(res ** 2)) * (tau[1] - tau[0]) / eps ** 2)
        fl = float(np.trapezoid(r["varsq"], tau) / eps ** 2)
        E = float(np.trapezoid([u(s) ** 2 for s in tau], tau))
        rows.append(dict(eps=eps, probe=name, A=A, energy=E, P_escape=float(1 - alive[-1]), info_a_fluct=fl, info_a_mean_by_baseline_dim=out))
    return rows

def coupled(_):
    us = [lambda s: 0.0, lambda s: 1.0 * (s % 1 < .3), lambda s: 3.0 * (s % 1 < .3)]
    esc, x, viol = F.coupled_paths(1.0, us, z0=5.0, z1=-1.0, n=20000, seed=9, dt=4e-3)
    return dict(P_esc=[float(np.isfinite(e).mean()) for e in esc], order_violations=int(viol), per_path_worse=int(np.sum(esc[1] < esc[0]) + np.sum(esc[2] < esc[0])))

def symmetric(kind):
    rng = np.random.default_rng(17); n = 40000; dt = 5e-3; T = 20.0 if kind == "pitchfork" else 6.0; mu = 1.0; eps = .55; out = {}
    for A in (0.0, .15, .3, .45):
        x = np.zeros((2, n)); dead = np.zeros(n, bool)
        for i in range(int(T / dt)):
            s = i * dt; u = A if s % 2 < 1 else 0.0
            if kind == "pitchfork":
                f = -mu * x[0] + x[0] ** 3 + u; x[0] = np.where(dead, 9, x[0] + f * dt + eps * np.sqrt(dt) * rng.standard_normal(n)); dead |= np.abs(x[0]) > 2
            else:
                r2 = x[0] ** 2 + x[1] ** 2; fx = (-mu + r2) * x[0] - 2 * x[1] + u; fy = (-mu + r2) * x[1] + 2 * x[0]
                w = rng.standard_normal((2, n)); x = np.where(dead, 9, x + np.array([fx, fy]) * dt + eps * np.sqrt(dt) * w); dead |= (x ** 2).sum(0) > 4
        p = dead.mean(); out[str(A)] = [float(p), float(np.sqrt(p * (1 - p) / n))]
    return {kind: out}

if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        f1 = ex.submit(symmetric, "pitchfork"); f2 = ex.submit(symmetric, "hopf"); c = ex.submit(coupled, 0); mcf = ex.submit(mc_no_free_probe, 0); pos = ex.submit(positivity, 0)
        pr = list(ex.map(price, [0, 1, 2, 3, 4, 6, 9, 13])); nl = list(ex.map(nonlinear, [.1, .2, .4, .8]))
        save("exp1d", dict(positivity=pos.result(), price=pr, no_free_probe=mcf.result(), nonlinear=sum(nl, []), coupled=c.result(), symmetric={**f1.result(), **f2.result()}))
