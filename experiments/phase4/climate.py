"""Testbed 1: Stommel-Cessi box model scaled to the published AMOC early-warning calibration (synthetic protocol)."""
import sys, json, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from scipy.optimize import brentq
from tippingoed import safeprobe as SP, explicit as X, horizon as H
MU2 = 6.2; G = lambda y: y * (1 + MU2 * (1 - y) ** 2); YF = brentq(lambda y: 1 + MU2 * (1 - y) * (1 - 3 * y), .2, .6); PF = G(YF); A = abs(MU2 * (6 * YF - 4)) / 2
AL0, TAUR, T0, TNOW, T00 = 2.34, 133., 1924., 2020., 1870.; EPS = float(np.sqrt(.29 * (2.34 / 2.82) * 133 / 2.82)); DP = .2; TS = np.sqrt(A * DP / AL0)
a, nu = A / TS, DP / TAUR / TS; k = (a * nu) ** (1 / 3); TC = T0 + TAUR


def cessi(n, eps, t0, t1, dt, rng, ramp=lambda t: DP * min(1, 1 - (t - T0) / TAUR), x0=None, keep=None):
    """x = y_f - y ; tipping is x -> negative. Returns final x, escape times and (optional) regression statistics from T0 on."""
    sig = eps * np.sqrt(nu / a); mu0 = ramp(t0); xs = brentq(lambda x: (PF - G(YF - x)) - mu0, 0, YF); kap = 2 * np.sqrt(AL0)
    x = xs + sig / np.sqrt(2 * kap) * rng.standard_normal(n) if x0 is None else x0.copy(); esc = np.full(n, np.inf); N = int(round((t1 - t0) / dt))
    V = np.repeat(1e-10 * np.eye(4)[None], n, 0); s = np.zeros((n, 4)); out = {}
    for i in range(N):
        t = t0 + i * dt; al = np.isinf(esc); xn = x + (ramp(t) - (PF - G(YF - x))) / TS * dt + sig * np.sqrt(dt) * rng.standard_normal(n)
        if keep == "stats" and t >= T0:
            f = SP.features(t - TNOW, x) * al[:, None]; V += f[:, :, None] * f[:, None, :] * dt; s += f * ((xn - x) * al)[:, None]
        x = np.where(al, xn, x); esc[al & (x < -.35)] = t
    return x, esc, sig, V, s


def band(V, s, sig, grid):
    """pointwise 95% confidence set for the zero of q: {t : |qhat(t)| <= 1.96 se(t)} on the grid (years from now)."""
    th = np.linalg.solve(V, s[..., None])[..., 0]; Vi = np.linalg.inv(V); I = np.empty((len(th), len(grid)), bool)
    for j, t in enumerate(grid):
        g = SP.dq_of(th, t); I[:, j] = SP.q_of(th, t) <= 1.96 * sig * np.sqrt(np.einsum("ni,nij,nj->n", g, Vi, g))
        I[:, j] &= SP.q_of(th, t) >= -1.96 * sig * np.sqrt(np.einsum("ni,nij,nj->n", g, Vi, g))
    return th, I


def h11(seed, n):
    rng = np.random.default_rng(seed); x, esc, sig, V, s = cessi(n, EPS, T00, TNOW, 1 / 60, rng, keep="stats"); ok = np.isinf(esc); Hh = TC - TNOW
    grid = np.arange(0, 400.5, 1.); th, I = band(V[ok], s[ok], sig, grid); L = I.sum(1) * 1.; bounded = ~I[:, -1] & (L > 0); tc_hat = -SP.q_of(th, 0) / (4 * th[:, 3] * th[:, 1])
    cov = lambda h: float(I[:, int(round(h))].mean()); out = dict(n=int(ok.sum()), escaped=int((~ok).sum()), H=Hh, cover_linear=cov(Hh), band_bounded=float(bounded.mean()), band_median_length=float(np.median(L)),
        tc_hat_quantiles=[float(v) for v in np.nanquantile(tc_hat + TNOW, [.05, .25, .5, .75, .95])], negative_ramp=float((th[:, 1] < 0).mean()), rows=[])
    for m in (.05, .1, .25, .4, .5):
        lo, hi = H.interval(1., 1., m); out["rows"].append(dict(m=m, H_minus=lo * Hh, H_plus=hi * Hh, honest_length_min=.95 * (hi - lo) * Hh, cover_early=cov(lo * Hh), cover_late=cov(min(hi * Hh, 400))))
    return out


def h12(seed, n):
    """variance at the true fold among surviving paths / Airy value / surrogate value"""
    rows = []
    for j, eps in enumerate((.1, .2, .4)):
        rng = np.random.default_rng(seed + j); dt = .01 / k; t0 = TC - 9 / k; x, esc, sig, *_ = cessi(n, eps, t0, TC, dt, rng, x0=None)
        ok = np.isinf(esc); v = x[ok].var() / (sig ** 2 / k); rows.append(dict(eps=eps, n=int(ok.sum()), var=float(v), se=float(v * np.sqrt(2 / ok.sum())), airy=0.29193272, surrogate=0.46944647))
    return rows


def h13(seed, n):
    """best test (known curves) between the collapsing ramp and the certified three-piece plateau; N_rem = 60."""
    N = 59.7; cert = {r["m"]: r for r in json.load(open(pathlib.Path(__file__).parents[2] / "results/arb_certificates.json"))["plateau_table"]}; rows = []
    for j, m in enumerate((.1, .2, .3)):
        r = cert[m]; P = X.bang_path(m, float(r["e"]), float(r["t1"])); L = P[-1][0] + P[-1][1]; h = 4e-4 * 2; tau = np.arange(int(L / h), 0, -1) * h; d = np.zeros_like(tau)
        for a0, ln, d0, p0, c in P: q = (tau >= a0) & (tau <= a0 + ln); w = tau[q] - a0; d[q] = d0 + p0 * w + c * w * w / 2
        k0, k1 = N * np.sqrt(1 + tau), N * np.sqrt(np.maximum(1 + tau + d, 0)); err = 0
        for hyp, kk in enumerate((k0, k1)):
            rng = np.random.default_rng(seed + 10 * j + hyp); y = rng.standard_normal(n) / np.sqrt(2 * k0[0]); ll = np.zeros(n)
            for i in range(len(tau)): dw = np.sqrt(h) * rng.standard_normal(n); dy = -kk[i] * y * h + dw; ll += (k1[i] - k0[i]) * y * dy + (k1[i] ** 2 - k0[i] ** 2) * y * y * h / 2; y = y + dy     # log dP0/dP1
            err += float((ll <= 0).mean() if hyp == 0 else (ll > 0).mean())
        KL = N * r["Phi"]["upper"]; rows.append(dict(m=m, KL_bound=KL, error_sum=err, se=float(np.sqrt(.5 / n)), bound_BH=float(.5 * np.exp(-KL)), bound_Pinsker=float(max(0, 1 - np.sqrt(KL / 2)))))
    return rows
