"""Testbed 3b: May grazing model approaching its fold versus a resilient non-normal twin with exactly the same variance path."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from scipy.optimize import brentq
from scipy.stats import rankdata
from tippingoed import mask as MK
K_, SIG, T, DT = 10., .05, 400., .02; f = lambda x, c: x * (1 - x / K_) - c * x * x / (1 + x * x); fx = lambda x, c: 1 - 2 * x / K_ - c * 2 * x / (1 + x * x) ** 2
XS = np.linspace(2., 9.9, 200001); CS = (1 - XS / K_) * (1 + XS ** 2) / XS; CF = float(CS.max()); C0, C1 = .70 * CF, .965 * CF
c_of = lambda t: C0 + (C1 - C0) * t / T


def slow():
    n = int(T / DT); x = np.empty(n + 1); x[0] = brentq(lambda y: f(y, C0), XS[CS.argmax()], 9.99); kap = np.empty(n + 1)
    for i in range(n): kap[i] = -fx(x[i], c_of(i * DT)); x[i + 1] = x[i] + f(x[i], c_of(i * DT)) * DT
    kap[n] = -fx(x[n], c_of(T)); return x, kap


def auc(a, b): r = rankdata(np.r_[a, b]); return float((r[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b)))


def kendall(Y):
    n = Y.shape[1]; s = 0
    for i in range(n - 1): s = s + np.sign(Y[:, i + 1:] - Y[:, i:i + 1]).sum(1)
    return s / (n * (n - 1) / 2)


def ews(Z, win=.5, m=40):
    """Kendall trend of rolling variance and lag-1 autocorrelation (unit sampling), window = half of the record."""
    n = Z.shape[1]; w = int(win * n); st = np.linspace(0, n - w, m).astype(int); va, ac = [], []
    for a in st: S = Z[:, a:a + w]; S = S - S.mean(1, keepdims=True); v = (S * S).mean(1); va.append(v); ac.append((S[:, 1:] * S[:, :-1]).mean(1) / v)
    return kendall(np.array(va).T), kendall(np.array(ac).T), va[-1], ac[-1]


def simulate(kind, n, u, rng, xs, kap, lam, g):
    N = len(xs) - 1; sq = SIG * np.sqrt(DT); z = SIG / np.sqrt(2 * kap[0]) * rng.standard_normal(n); every = int(1 / DT); out = []
    if kind == "twin":                                                        # stationary start of (Z,W) with the exact covariance (sigma=1 units)
        p0 = np.sqrt((lam - kap[0]) / (2 * kap[0]) / (4 * lam ** 2)); r0 = 1 / (2 * lam); z1 = z / SIG; W = p0 * 2 * kap[0] * z1 + np.sqrt(r0 - p0 ** 2 * 2 * kap[0]) * rng.standard_normal(n)
    x = xs[0] + z; ll = np.zeros(n); What = z / SIG * np.sqrt((lam - kap[0]) / (2 * kap[0]) / (4 * lam ** 2)) * 2 * kap[0]; S = 1 / (2 * lam) - (lam - kap[0]) / (2 * kap[0]) / (4 * lam ** 2) * 2 * kap[0]
    for i in range(N):
        if i % every == 0: out.append(z.copy())
        e = sq * rng.standard_normal(n)
        if kind == "may": x1 = x + (f(x, c_of(i * DT)) + u[i]) * DT + e; z1 = x1 - xs[i + 1]; x = x1
        elif kind == "null": z1 = z + (-kap[0] * z + u[i]) * DT + e
        else: z1 = z + (-lam * z + SIG * g[i] * W + u[i]) * DT + e; W = W - lam * W * DT + np.sqrt(DT) * rng.standard_normal(n)
        dz = (z1 - z) / SIG; ba = (-kap[i] * z + u[i]) / SIG; bb = (-lam * z + u[i]) / SIG + g[i] * What                  # innovations form of the mask (Kalman-Bucy)
        ll += (ba - bb) * (dz - (ba + bb) / 2 * DT); What = What - lam * What * DT + S * g[i] * (dz - bb * DT); S = S + (-2 * lam * S + 1 - (S * g[i]) ** 2) * DT; z = z1
    return np.array(out).T, ll


def experiment(seed, n, u0):
    xs, kap = slow(); lam = 1.05 * kap[0]; tt = np.arange(len(kap)) * DT; m = 4001; t, _, _, _, g = MK.gamma_exact(lambda s: float(np.interp(s, tt, kap)), lam, T, m); g = np.interp(tt, t, g)
    on = ((tt % 20.) < 10.) * u0 * SIG; zero = np.zeros_like(tt); R = {}; res = dict(CF=CF, kappa0=float(kap[0]), kappaT=float(kap[-1]), lam=float(lam), n=n)
    for j, kd in enumerate(("may", "twin", "null")): R[kd] = simulate(kd, n, zero, np.random.default_rng(seed + j), xs, kap, lam, g)
    E = {kd: ews(R[kd][0]) for kd in R}
    for q, nm in enumerate(("variance_trend", "ac1_trend", "variance_last", "ac1_last")):
        th = np.quantile(E["null"][q], .95); res[nm] = dict(alarm_may=float((E["may"][q] > th).mean()), alarm_twin=float((E["twin"][q] > th).mean()), auc_may_vs_twin=auc(E["may"][q], E["twin"][q]))
    L = {kd: simulate(kd, n, on, np.random.default_rng(seed + 10 + j), xs, kap, lam, g)[1] for j, kd in enumerate(("may", "twin"))}
    res["variance_ratio_end"] = float(R["twin"][0][:, -40:].var() / R["may"][0][:, -40:].var()); res["growth"] = float(R["may"][0][:, -40:].var() / R["may"][0][:, :40].var())
    res["LR_passive"] = dict(auc=auc(R["may"][1], R["twin"][1]), KL_may=float(R["may"][1].mean()), errors=float((R["may"][1] <= 0).mean() + (R["twin"][1] > 0).mean()))
    res["LR_active"] = dict(auc=auc(L["may"], L["twin"]), KL_may=float(L["may"].mean()), errors=float((L["may"] <= 0).mean() + (L["twin"] > 0).mean()), u0_over_sigma=u0)
    return res
