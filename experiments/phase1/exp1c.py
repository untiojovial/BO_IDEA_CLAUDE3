"""Exp 1C: non-normal masks."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from scipy.linalg import solve_discrete_are, solve_continuous_lyapunov, expm
from tippingoed import mask as K
from common import save

def kl_discrete(kappa, lam, eta, s2, D, n=4000):
    """per-sample KL of AR(1) (OU kappa, unit sigma, step D) vs sampled mask with noise power s2, by spectra."""
    w = (np.arange(n) + .5) * np.pi / n
    v1 = 1 / (2 * kappa); r = np.exp(-kappa * D); S1 = v1 * (1 - r * r) / (1 - 2 * r * np.cos(w) + r * r)
    g2 = eta ** 2 - lam ** 2; v = (lam ** 2 + eta ** 2) / (4 * lam ** 3)
    j = np.arange(1, int(40 / (lam * D)) + 2); C = np.exp(-lam * D * j) * (v + D * j * g2 / (4 * lam ** 2))
    S2 = s2 * (v + 2 * np.cos(np.outer(w, j)) @ C); q = S1 / S2
    return 0.5 * np.mean(q - 1 - np.log(q))

rows = []
for x in (.95, .9, .8, .7, .5, .3, .1, .03, .01):
    e, r = K.best_mask(x, 1.0); ev = K.eta_variance_match(x, 1.0)
    # robustness: are two different poles ever better? (grid over l1 in [1,4], l2 in[1,8], eta>=l2)
    best = min((K.kl_rate_ou_vs_mask(x, a, b, f * b), a, b, f) for a in np.linspace(1, 4, 31) for b in np.linspace(1, 8, 36) for f in np.geomspace(1, 60 / x ** .34, 160))
    rows.append(dict(kappa_over_lambda=x, eta_opt=e, rate_opt=r, eta_var=ev, rate_var=K.kl_rate_ou_vs_mask(x, 1, 1, ev),
                     quartic=(1 - x) ** 4 / 16, small_kappa=3 / 8 * (2 / x) ** (1 / 3), grid_best=best, ordinary_change_rate=(1 - x) ** 2 / (4 * x),
                     T_unmask_5pct_relax=np.log(5) / r))
# exact variance matching along a fold path and KL on path space vs quasi-stationary integral
lam = 2.2; kap = lambda t: 2 * np.sqrt(max(1 - t / 40, 0)) if t <= 40 else 0.0
t, g, rate, kl = K.kl_path(kap, lam, 36.0, 36001)
qs = np.array([K.kl_rate_ou_vs_mask(kap(s), lam, lam, np.hypot(lam, gg)) for s, gg in zip(t[::100], g[::100])])
_, kk, v, p, gg = K.gamma_exact(kap, lam, 36.0, 36001)
# independent check of variance matching by integrating the 2x2 Lyapunov ODE with the constructed gamma
P = np.array([[v[0], p[0]], [p[0], 1 / (2 * lam)]]); h = t[1] - t[0]; err = 0
for i in range(0, len(t) - 2, 2):
    def L(P, G): A = np.array([[-lam, G], [0, -lam]]); return A @ P + P @ A.T + np.eye(2)
    a = L(P, g[i]); b = L(P + h * a, g[i + 1]); c = L(P + h * b, g[i + 1]); d = L(P + 2 * h * c, g[i + 2]); P = P + h / 3 * (a + 2 * b + 2 * c + d)
    err = max(err, abs(P[0, 0] - v[i + 2]) / v[i + 2])
# F7: lag autocorrelation with common sigma: always strictly below; with free sigma: exact match of var and lag-1
lags = np.geomspace(.01, 30, 200); worst = -np.inf
for x in np.linspace(.02, .98, 25):
    for a in np.linspace(1, 3, 9):
        for b in np.linspace(a, 6, 9):
            if b - a < 1e-9:
                eta2 = 2 * a ** 3 / x - a * a; vv = 1 / (2 * x); rho = np.exp(-a * lags) * (1 + lags * (eta2 - a * a) / (4 * a * a) / vv)
            else:
                A = (b - x) / (b - a); rho = A * np.exp(-a * lags) + (1 - A) * np.exp(-b * lags)
            worst = max(worst, np.max(rho / np.exp(-x * lags) - 1))
disc = []
for x in (.9, .7, .5, .3, .1):
    for D in (.1, .5, 1.0):
        sol = K.lag1_match(x, D)
        row = dict(kappa=x, Delta=D, matchable=sol is not None, criterion=x >= 1 - np.log(1 + D) / D)
        if sol:
            eta, s2 = sol; kd = kl_discrete(x, 1, eta, s2, D)
            row.update(eta=eta, sigma2_ratio=s2, lag1_err=K.rho_double_pole(eta, D) - np.exp(-x * D), kl_per_sample=kd, samples_needed_5pct=np.log(5) / kd)
        disc.append(row)
# probing: deterministic mean difference, whitened by the mask innovations filter -> active KL per E/sigma^2 for a long pulse (constant u)
act = []
for x in (.9, .7, .5):
    e, r = K.best_mask(x, 1.0)
    # constant u: response u/kappa vs u/lam ; dc gain of whitening filter lam^2/eta
    act.append(dict(kappa=x, active_rate_per_u2_over_sigma2=0.5 * ((1 / x - 1) / e) ** 2, passive_rate=r))
save("exp1c", dict(rows=rows, path=dict(lam=lam, T=36, KL=float(kl[-1]), KL_qs=float(np.trapezoid(qs, t[::100])), var_match_rel_err=err,
     gamma_range=[float(g.min()), float(g.max())], variance_growth=float(v[-1] / v[0])), lag_excess_max=worst, discrete=disc, active=act))
