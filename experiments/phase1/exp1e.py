"""Exp 1E: anytime-valid certificate and SAFE-PROBE-OED on the nonlinear fold with unknown (mu, offset, a)."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from tippingoed import safeprobe as SP
from common import save
a, nu, tc, b = 1.0, 0.25, 16.0, 0.7                     # mu(t)=nu (tc-t), X=Z-b
TH = (nu * tc - a * b * b, -nu, 2 * a * b, a); T = 10.0
def run(p):
    pol, sig, seed = p; n = 240
    r = SP.simulate(pol, n, sig, T, TH, seed=seed, E=10.0, U=6.0, prior_sd=(10, 2, 5, 3)); ok = np.isinf(r["esc"]); q = SP.q_of(np.array(TH), T)
    f = lambda x: float(np.median(x[ok]))
    return dict(policy=pol, sigma=sig, n=n, seed=seed, violated=int(r["violated"].sum()), escaped=int((~ok).sum()), energy=float(r["energy"].mean()),
        q_true=q, rel_rmse_kappa=float(np.sqrt(np.median((np.sqrt(np.maximum(r["q_hat"][ok], 0)) / np.sqrt(q) - 1) ** 2))), width_q=f(r["q_hi"] - r["q_lo"]),
        q_cover=float(np.mean((r["q_lo"][ok] <= q) & (q <= r["q_hi"][ok]))), med_abs_err_tc=f(np.abs(r["tc_hat"] - tc)), med_abs_err_a=f(np.abs(r["a_hat"] - a)),
        certified_loss=float(np.mean(r["q_hi"][ok] < SP.q_of(np.array(TH), 0.0))))
if __name__ == "__main__":
    jobs = [(p, s, 100 + i) for i, (p, s) in enumerate([(p, s) for s in (.05, .1, .2) for p in ("passive", "periodic", "symmetric", "constant", "safe")])]
    with ProcessPoolExecutor(4) as ex: rows = list(ex.map(run, jobs))
    save("exp1e", dict(rows=rows, total_violation_rate=sum(r["violated"] for r in rows) / sum(r["n"] for r in rows), alpha=.05))
