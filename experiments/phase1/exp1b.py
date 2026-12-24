"""Exp 1B: fold vs slow plateau (nonparametric)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from tippingoed import horizon as Hz, surrogate as S
from common import save

def one(m):
    p, t, d = Hz.phi(m, n=1400); p2, *_ = Hz.phi(m, n=700)
    return dict(m=m, Phi=p, Phi_coarse=p2, ratio_exact_metric=(Hz.kl_qs_exact(1, t, d) / p) if p > 1e-7 else None, scaled=p * m ** 1.5,
                N_rem_needed_5pct=(np.log(5) / p) if p > 1e-7 else None)

def limit(n):
    """C_inf = lim m^{3/2} Phi(m): the scaled problem at m = 0."""
    return Hz.phi(1e-14, n=n)[0] * 1e-14 ** 1.5

def amoc():
    # preprint arXiv:2304.09160 moment fit: -A*lambda0=2.34 /yr^2, tau_r=133 yr, t0=1924, t_c=2057; observation until 2020
    q0, tau, t0, tc, T = 4 * 2.34, 133.0, 1924, 2057, 2020
    r = q0 / tau; H = tc - T; qT = r * H; kT = np.sqrt(qT); N = kT * H; c = np.sqrt(r)
    I1 = float(S.fisher_qs(c, tau, H)[0]); I2 = float(S.schur_qs(c, tau, H))
    base = 54.0; k0 = np.sqrt(q0)      # stationary baseline 1870-1924 adds information on q0
    # parameters (q0,t_c) with ramp start known: kappa=sqrt(q0 (tc-t)/(tc-t0)); numerical Fisher in quasi-stationary metric
    t = np.linspace(t0, T, 200001); s = tc - t; k = np.sqrt(q0 * s / tau); dq = k / (2 * q0); dt = k / 2 * (1 / s - 1 / tau)
    w = 1 / (2 * k); g = lambda f: np.trapezoid(f * w, t)
    A = np.array([[g(dt * dt), g(dt * dq)], [g(dt * dq), g(dq * dq) + base * (1 / (4 * q0)) / (2 * k0)]])
    I3 = A[0, 0] - A[0, 1] ** 2 / A[1, 1]
    kl_record = {str(m): N * Hz.phi(m, record=(T - t0) / H, n=400)[0] for m in (1e-4, 1e-2, .05, .1, .2)}
    M50 = r / (2 * H); li = Hz.interval(qT, r, 0.999999 * M50)
    return dict(kappa_T=kT, H=H, N_rem=N, sd_tc_c_known=I1 ** -.5, sd_tc_c_unknown=I2 ** -.5, sd_tc_with_baseline=I3 ** -.5,
                kl_least_favourable_by_m=kl_record, kl_needed_5pct=np.log(5), record_over_H=(T - t0) / H, M_deterministic=M50, interval_at_threshold_over_H=[li[0] / H, li[1] / H])

if __name__ == "__main__":
    ms = [.5, .45, .4, .35, .3, .25, .2, .15, .1, .07, .05, .03, .02, .01, .005, .002, .001, 1e-4, 1e-5, 1e-6]
    with ProcessPoolExecutor(4) as ex:
        a = ex.submit(amoc); l = ex.submit(limit, 1400); l2 = ex.submit(limit, 700); rows = list(ex.map(one, ms))
        out = dict(rows=rows, C_inf=l.result(), C_inf_coarse=l2.result(), amoc=a.result())
    save("exp1b", out)
