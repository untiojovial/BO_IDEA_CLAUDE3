"""Numerical falsification of every closed form BEFORE it is proved in docs/THEORY.md."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from mpmath import mp, mpf, quad, airyai, log, pi, acosh, besselk, exp, sqrt, inf, mpc, e as E1
from tippingoed import explicit as X, mask as K, horizon as H, fold as F, surrogate as S
from common import save
mp.dps = 30; out = {}
# ln 3 identity and the two intermediate steps of its proof
I4 = quad(lambda x: airyai(x) ** 4, [0, 1, 3, 8, 16]); out["int_Ai4"] = [float(I4), float(log(3) / (24 * pi ** 2)), float(abs(I4 - log(3) / (24 * pi ** 2)))]
out["laplace_step"] = float(abs(quad(lambda s: exp(-2 * s) / sqrt(s * (s + 2)), [0, .1, 1, 10, inf]) - exp(2) * besselk(0, 2)))
out["gauss_step"] = float(abs(quad(lambda R: exp(-1.3 * R * R) / sqrt(1.69 + R * R), [0, 1, 4, 12]) - exp(mpf(1.3) ** 3 / 2) * besselk(0, mpf(1.3) ** 3 / 2) / 2))
# T1: explicit three-piece path versus the convex optimum
rows = []
for m in (.05, .1, .15, .2, .3, .4):
    e, t1, v = X.best_bang(m); p, t, d = H.phi(m); rows.append(dict(m=m, e=e, t1=t1, explicit=v, socp_exact_metric=H.kl_qs_exact(1, t, d)))
out["explicit_paths"] = rows
C1 = quad(lambda x: (x - x * x / 2) ** 2 * x ** mpf("-1.5"), [0, 1]); s2 = 1 / sqrt(mpf(2))
C1 += quad(lambda y: (-mpf(1) / 2 + y * y / 2) ** 2 * (1 + y) ** mpf("-1.5"), [0, s2]) + quad(lambda y: (-mpf(1) / 4 + y * s2 - y * y / 2) ** 2 * (1 + s2 + y) ** mpf("-1.5"), [0, s2])
out["C1"] = float(C1)
# v <= 1/(2 kappa) for nonincreasing kappa with stationary start; finite-delta two-point KL bound
c, tc, Hh = 1., 20., .5; bad = 0
for d in (.1, .5, 2.):
    kl = quad(lambda s: (sqrt(s + d) - sqrt(s)) ** 2 / 2 * S.variance_exact(c, s, tc, 1 / (2 * c * sqrt(mpf(tc)))), [Hh, 2, 8, tc]); bad = max(bad, float(kl / (mpf(d) ** 2 / 2 * S.fisher_qs(c, tc, Hh)[0])))
out["two_point_KL_over_bound_max"] = bad
# T3: Cauchy-Schwarz lower bound and explicit mask
rng = np.random.default_rng(0); r = 1e9
for _ in range(200000 // 100):
    k = rng.uniform(.01, 1, 100); l1 = k + rng.exponential(1, 100); l2 = l1 + rng.exponential(1, 100); et = l2 + rng.exponential(2, 100)
    r = min(r, np.min(K.kl_rate_ou_vs_mask(k, l1, l2, et) / ((l1 - k) ** 2 * (l2 - k) ** 2 / (4 * k * (et + k) ** 2))))
out["mask_lower_bound_min_ratio"] = float(r)
out["mask_closed"] = [dict(kappa=x, eta=X.mask_closed(x, 1.)[0], closed=X.mask_closed(x, 1.)[1], formula=K.kl_rate_ou_vs_mask(x, 1, 1, X.mask_closed(x, 1.)[0]), optimum=K.best_mask(x, 1.)[1]) for x in (.9, .7, .5, .3)]
# T4e: pulse efficiency by direct integration
def eff(k, d, P, n=20000):
    h = P / n; t = (np.arange(n) + .5) * h; m = 0.; 
    for rep in range(int(12 / (k * P)) + 2):
        M = np.empty(n); a = np.exp(-k * h)
        for i in range(n): m = m * a + (1 - a) / k * (t[i] < d); M[i] = m
    return np.mean(M ** 2) / (d / P) * k * k
out["pulse_efficiency"] = [[k, d, P, eff(k, d, P), X.pulse_efficiency(k, d, P)] for k, d, P in ((1., .2, 2.), (1., 1., 2.), (3., .1, 1.))]
# constant-kappa optimal waveform eigenvalue
from scipy.optimize import brentq
from tippingoed import probe as Pb
T, k = 5., .8; n = 900; t = (np.arange(n) + .5) * T / n; lam = Pb.top(Pb.info_operator(np.full(n, k), np.ones(n), t))[0]
om = brentq(lambda w: w / np.tan(w * T) + k, np.pi / (2 * T) + 1e-9, np.pi / T - 1e-9); out["sine_eigenvalue"] = [lam, 1 / (k * k + om * om)]
save("check_theory", out, "phase2")
for a, b in out.items(): print(a, b)
