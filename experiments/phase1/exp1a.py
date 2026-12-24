"""Exp 1A: Girsanov, Kibble-Zurek, Schur (c,t_c), true fold, Kramers censoring."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from mpmath import mp, mpf, nstr, log, sqrt, quad, linspace
from tippingoed import surrogate as S, fold as F
from common import save
mp.dps = 45

def fish(h):
    # c=1 (tau_KZ units), t_c=20
    a, b, d = S.fisher_exact(1, 20, h); q = S.fisher_qs(1, 20, h)
    return dict(H=float(h), I_exact=nstr(a, 25), schur_exact=nstr(a - b * b / d, 25),
                I_qs=nstr(q[0], 25), schur_qs=nstr(S.schur_qs(1, 20, h), 25))

def fp(a):
    eps, z0, L, R, n = a
    r = F.fokker_planck(eps, z0=z0, z1=-8.0, nt=5000, n=n, L=L, R=R)
    i = int(np.argmin(abs(r["z"]))); E = np.trapezoid(r["S"], r["tau"]); j = np.searchsorted(-r["S"], -0.5)
    q = eps ** 2 / (4 * np.pi * np.log(2))
    return dict(eps=eps, z0=z0, n=n, var_at_fold_over_eps2=r["var"][i] / eps**2, survival_at_fold=r["S"][i], mean_escape_z=float(z0 - E),
                median_escape_z=float(r["z"][min(j, len(r["z"]) - 1)]), kramers_median_z=float((3 * eps**2 / 8 * np.log(q)) ** (2 / 3)) if q > 1 else None,
                total_info_times_eps2=float(E))

def sigma_check(_):
    # F1: KL by quadrature vs Monte Carlo log-likelihood ratio for two sigmas
    c1, c2, tc, H = 1.0, 1.25, 6.0, 0.5
    kl = S.kl_surrogate_c(c1, c2, tc, H); res = {}
    for sig in (0.1, 7.0):
        rng = np.random.default_rng(11); n = 60000; N = 800; dt = (tc - H) / N
        y = rng.standard_normal(n) * sig / np.sqrt(2 * c1 * np.sqrt(tc)); ll = np.zeros(n)
        for i in range(N):
            s = np.sqrt(tc - (i + .5) * dt); dW = rng.standard_normal(n) * np.sqrt(dt)
            d = (c1 - c2) * s * y / sig; ll += -d * dW + 0.5 * d * d * dt   # log dP1/dP2 (sign irrelevant to mean)
            y = y - c1 * s * y * dt + sig * dW
        res[str(sig)] = [ll.mean(), ll.std() / np.sqrt(n)]
    return dict(quadrature=float(kl), mc=res)

if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex:
        f = ex.map(fish, [mpf(x) for x in ("1", "0.1", "0.01", "1e-4", "1e-6", "1e-8")])
        g = ex.map(fp, [(.05, 5, -4, 3.2, 9000), (.1, 5, -4, 3.2, 3000), (.1, 5, -4, 3.2, 6000), (.2, 6, -5, 4.5, 3000), (.4, 6, -7, 5, 2500), (.8, 8, -9, 7, 2500), (1.5, 14, -12, 11, 2500), (3., 20, -16, 15, 2500), (5., 30, -20, 22, 2500), (10., 60, -40, 45, 3000), (20., 140, -80, 95, 4000)]); s = ex.submit(sigma_check, 0)
        fish_rows, fp_rows, sig = list(f), list(g), s.result()
    V, JA = F.lna_profile()
    from scipy.optimize import brentq
    zs = brentq(lambda z: z * z * JA(z) - 1, .5, 5)
    zsur = brentq(lambda h: h * h * float(S.J(h)) / 4 - 1, 1, 5)
    slope = (mpf(fish_rows[-1]["schur_exact"]) - mpf(fish_rows[-2]["schur_exact"])) / log(100)
    save("exp1a", dict(
        F1_sigma=sig, F2_F3_fisher=fish_rows, schur_log_slope=float(slope), predicted_log_slope=float(S.w0() / 4),
        w0=nstr(S.w0(), 30), J_constant=nstr(S.J_constant(), 30),
        J_check=[[h, nstr(S.J(h), 20), nstr(S.w0() * (log(1 / mpf(h)) + S.J_constant()), 20)] for h in (1e-3, 1e-6)],
        V0_closed=nstr(F.V0_closed(), 30), V0_ode=V(0.0), surrogate_over_true=nstr(S.w0() / mpf(2) ** (mpf(2) / 3) / F.V0_closed(), 20),
        JA0=JA(0.0), JA=[[z, JA(z), 1 / (2 * np.sqrt(z))] for z in (10, 5, 2, 1, .5, .1, .01)],
        zstar_fold=zs, zstar_qs=2 ** (2 / 3), hstar_surrogate=zsur, hstar_surrogate_in_fold_units=zsur * 2 ** (-2 / 3), F4_F5_fp=fp_rows))
