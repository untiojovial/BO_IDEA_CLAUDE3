"""Does the estimator of real_index.py recover known parameters, and is the likelihood ratio calibrated?  Synthetic data only."""
import sys, pathlib; sys.path[:0] = [str(pathlib.Path(__file__).parent), str(pathlib.Path(__file__).parents[1])]
import numpy as np, real_index as R
from common import save
n, reps = 1164, 60; B = R.natural_basis(n, 5); rng = np.random.default_rng(1); k0, kT = 3.06, 1.9; E, LA, L0 = [], [], []
for _ in range(reps):
    X = R.draw(np.log([k0 ** 2, kT ** 2]), .3, np.sin(np.linspace(0, 3, n)), rng); a = R.fit(X, B); E.append(R.stats(a.x, n)[:3]); LA.append(2 * (R.fit(X, B, True).fun - a.fun))
    Z = R.draw(np.log([9, 9.]), .3, np.zeros(n), rng); L0.append(2 * (R.fit(Z, B, True).fun - R.fit(Z, B).fun))
save("estimator_check", dict(n=n, replicates=reps, true=[k0, kT, (k0 ** 2 - kT ** 2) / ((n - 1) * R.DT)], median=np.median(E, 0).tolist(), sd=np.std(E, 0).tolist(), names=["kappa0", "kappaT", "r"], LR_null_mean=np.mean(L0), LR_null_q95=np.quantile(L0, .95), LR_alt_median=np.median(LA)), "phase5")
