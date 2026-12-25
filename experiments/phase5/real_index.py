"""Exploratory analysis of the SST-based AMOC index (docs/PROTOCOL_REAL_DATA.md, written before opening the data).  NOT a forecast.
Usage: real_index.py          uses the monthly means in data/sst_monthly_means.csv
       real_index.py <dir>    recomputes them first from the raw fields downloaded by fetch.py (needs netCDF4)"""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from common import save, ROOT
DT, SEED, NB = 1 / 12, 2026122500, 200
CSV = ROOT / "data/sst_monthly_means.csv"


def indices(raw):
    """(year, {name: (subpolar box mean, global mean)}) with area weights; HadISST ice flag -1000 -> -1.8 C."""
    import netCDF4 as nc
    raw = pathlib.Path(raw)
    d = nc.Dataset(raw / "had.nc"); s = d["sst"]; la, lo = d["latitude"][:].data, d["longitude"][:].data; out = {}
    def means(a, la, lo): w = np.cos(np.deg2rad(la))[:, None] * ~np.ma.getmaskarray(a); a = np.ma.filled(a, 0.); lo = (lo + 180) % 360 - 180; b = ((la >= 46) & (la <= 61))[:, None] & ((lo >= -55) & (lo <= -20)); return (a * w * b).sum() / (w * b).sum(), (a * w).sum() / w.sum()
    def had(i): a = s[i]; return np.ma.where(a < -100, -1.8, a)
    out["had"] = np.array([means(had(i), la, lo) for i in range(s.shape[0])]); f = sorted((raw / "er").glob("*.nc")); e = nc.Dataset(f[0]); la, lo = e["lat"][:].data, e["lon"][:].data
    out["er"] = np.array([means(nc.Dataset(p)["sst"][0, 0], la, lo) for p in f]); 
    for k, v in out.items():                                # a truncated download once produced a global mean of 2.4 C
        assert np.abs(np.diff(v[:, 1])).max() < .6 and np.ptp(v[:, 1]) < 5, f"{k}: implausible global mean, check the files"
    with open(CSV, "w") as f:
        f.write("dataset,year,month,subpolar_box_degC,global_degC\n")
        for k, v in out.items(): f.writelines(f"{k},{1870 + i // 12},{i % 12 + 1},{a:.10g},{b:.10g}\n" for i, (a, b) in enumerate(v))


def load():
    t = np.genfromtxt(CSV, delimiter=",", skip_header=1, dtype=None, encoding=None); return {k: np.array([[r[3], r[4]] for r in t if r[0] == k]) for k in ("had", "er")}


def natural_basis(n, df):
    x = np.linspace(0, 1, n); k = np.linspace(0, 1, df); return np.stack([CubicSpline(k, np.eye(df)[j], bc_type="natural")(x) for j in range(df)], 1)


def nll(p, X, B):
    """restricted likelihood; q linear between q0=exp(p[0]) and qT=exp(p[-1]); baseline and sigma profiled out"""
    n = len(X); q = np.linspace(np.exp(p[0]), np.exp(p[-1]), n); k = np.sqrt(q); r = np.exp(-k[:-1] * DT); v = np.r_[1 / (2 * k[0]), (1 - r * r) / (2 * k[:-1])]; w = 1 / np.sqrt(v)
    wh = lambda A: np.concatenate([A[:1] * w[0], (A[1:] - r.reshape(-1, *[1] * (A.ndim - 1)) * A[:-1]) * w[1:].reshape(-1, *[1] * (A.ndim - 1))])
    Y, C = wh(X), wh(B); Q, R = np.linalg.qr(C); e = Y - Q @ (Q.T @ Y); s2 = e @ e / (n - B.shape[1])
    return .5 * ((n - B.shape[1]) * np.log(s2) + np.log(v).sum()) + np.log(np.abs(np.diag(R))).sum(), s2, e, np.linalg.solve(R, Q.T @ Y)


def fit(X, B, null=False):
    f = lambda p: nll(np.clip(p, -6, 9), X, B)[0]; st = [[2.], [4.]] if null else [[2., 1.], [3., 3.], [1., 2.]]
    return min((minimize(f, s, method="Nelder-Mead", options=dict(xatol=1e-4, fatol=1e-6, maxiter=400)) for s in st), key=lambda o: o.fun)


def draw(p, s2, mean, rng):
    n = len(mean); k = np.sqrt(np.linspace(np.exp(p[0]), np.exp(p[-1]), n)); r = np.exp(-k[:-1] * DT); sd = np.sqrt(s2 * (1 - r * r) / (2 * k[:-1])); y = np.empty(n); y[0] = np.sqrt(s2 / (2 * k[0])) * rng.standard_normal(); z = rng.standard_normal(n)
    for i in range(n - 1): y[i + 1] = r[i] * y[i] + sd[i] * z[i]
    return mean + y


def stats(p, n): q0, qT = np.exp(p[0]), np.exp(p[-1]); r = (q0 - qT) / ((n - 1) * DT); H = qT / r if r > 0 else np.inf; return [np.sqrt(q0), np.sqrt(qT), r, H, np.sqrt(qT) * H]


def analyse(job):
    name, X, df, seed = job; n = len(X); B = natural_basis(n, df); a, o = fit(X, B), fit(X, B, True); LR = 2 * (o.fun - a.fun); _, s2, e, be = nll(a.x, X, B); _, s20, _, be0 = nll(o.x, X, B); rng = np.random.default_rng(seed); bs, lr = [], []
    for _ in range(NB):
        Y = draw(a.x, s2, B @ be, rng); bs.append(stats(fit(Y, B).x, n)); Z = draw(o.x, s20, B @ be0, rng); lr.append(2 * (fit(Z, B, True).fun - fit(Z, B).fun))
    bs = np.array(bs); est = stats(a.x, n); u = e - e.mean(); ac = [float((u[h:] * u[:-h]).sum() / (u @ u)) for h in (1, 2, 3)]; fin = lambda v: None if not np.isfinite(v) else float(v); qs = lambda j: [fin(np.quantile(bs[:, j], c, method="lower" if c < .5 else "higher")) for c in (.025, .975)]
    return dict(config=name, n=n, baseline_df=df, kappa0=est[0], kappaT=est[1], r=est[2], H=fin(est[3]), N=fin(est[4]), kappaT_ci=qs(1), r_ci=qs(2), H_ci=qs(3), N_ci=qs(4), LR=float(LR), p_value=float((1 + (np.array(lr) >= LR).sum()) / (NB + 1)), boot_no_ramp=float((bs[:, 2] <= 0).mean()), innovation_acf=ac)


if __name__ == "__main__":
    if len(sys.argv) > 1: indices(sys.argv[1])
    I = load(); jobs = []
    def series(ds, gm, a, b): z = I[ds]; x = z[:, 0] - gm * z[:, 1]; x = x - np.array([x[m::12].mean() for m in range(12)])[np.arange(len(x)) % 12]; return x[(a - 1870) * 12: (b - 1870 + 1) * 12]
    for ds in ("had", "er"):
        for gm in (2, 1): jobs.append((f"{ds}, -{gm}xGM, 1924-2020, df 5", series(ds, gm, 1924, 2020), 5))
        jobs += [(f"{ds}, -2xGM, 1924-2020, df {d}", series(ds, 2, 1924, 2020), d) for d in (3, 9)]; jobs += [(f"{ds}, -2xGM, {a}-{'2020' if b == 2020 else 'latest'}, df 5", series(ds, 2, a, b), 5) for a, b in ((1870, 2020), (1924, 2100))]
    with ProcessPoolExecutor(4) as ex: rows = list(ex.map(analyse, [(*j, SEED + i) for i, j in enumerate(jobs)]))
    save("real_index", dict(preregistered_in_phase4=False, months={k: len(v) for k, v in I.items()}, bootstrap=NB, seed=SEED, rows=rows), "phase5")
    for r in rows: print(r["config"], "| k0 %.2f kT %.2f %s | r %.3f [%.3f, %.3f] | H %s %s | N %s | p %.3f | acf %s" % (r["kappa0"], r["kappaT"], np.round(r["kappaT_ci"], 2), r["r"], *r["r_ci"], r["H"] and round(r["H"]), r["H_ci"], r["N"] and round(r["N"]), r["p_value"], np.round(r["innovation_acf"], 2)))
