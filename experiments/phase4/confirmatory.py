"""Confirmatory campaign.  Usage: confirmatory.py <part> [dev].  Frozen by docs/PROTOCOL_EXPERIMENTS.md (SHA-256 of this file and its inputs)."""
import sys, json, pathlib, time; sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); sys.path.insert(0, str(pathlib.Path(__file__).parent))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from common import save
from tippingoed.testbeds import NormalForm, WilsonCowan, Voltage, run, summary
DEV = len(sys.argv) > 2; S0 = 7000 if DEV else 2026122400; NP = 120 if DEV else 600; sub = "phase4_dev" if DEV else "phase4"
CELLS = {"nf": (lambda: NormalForm(.3), 12., 25., 16., (10., 60., 160., 360., 640.)), "wc": (lambda: WilsonCowan(.06), 12., 4., 16., (.3, 1.5, 4., 8.)), "volt": (lambda: Voltage(.04), 10., 5., None, (.2, 1., 3., 9.))}
POL = ("passive", "periodic", "symmetric", "adhoc", "safe")


def cell(p):
    c, j, E, pol = p; mk, T, U, tc, _ = CELLS[c]; d = mk(); tc = tc or d.tc
    r = run(d, pol, NP, T, E=E, U=U, seed=S0 + 100 * list(CELLS).index(c) + j); return {k: (None if isinstance(v, float) and v != v else v) for k, v in dict(testbed=c, energy_budget=E, policy=pol, T=T, tc=float(tc), kappa0=float(np.sqrt(d.q(0))), kappaT=float(np.sqrt(d.q(T))), **summary(d, r, T, tc, .75 * np.sqrt(d.q(0)))).items()}


def baseline():
    """free baseline fixed before the draw: deterministic versus randomised safe probes (Theorem 4C)"""
    k1, k2, T, dt, n = 1., .6, 10., .01, 2000 if DEV else 20000; N, nb = int(T / dt), int(1 / dt); rows = []
    for name in ("deterministic", "randomised"):
        for A in (0., 3., 6.):
            pr = lambda rng: (rng.random((n, 10)) < .5) if name == "randomised" else np.repeat((np.arange(10) % 2 == 0)[None], n, 0)
            m = np.zeros(N + 1); mean_u = lambda i: A * (.5 if name == "randomised" else float((i // nb) % 2 == 0))
            for i in range(N): m[i + 1] = m[i] + (-k1 * m[i] + mean_u(i)) * dt          # exact mean under hypothesis 1
            L = []
            for hyp in (0, 1):
                rng = np.random.default_rng(S0 + 900 + hyp); B = pr(rng); rng = np.random.default_rng(S0 + 910 + hyp); x = rng.standard_normal(n) / np.sqrt(2 * k1); l = np.zeros(n)
                for i in range(N):
                    b1 = -k1 * x; b2 = -k2 * x + (k2 - k1) * m[i]; u = A * B[:, i // nb]; dw = np.sqrt(dt) * rng.standard_normal(n); dx = ((b1, b2)[hyp] + u) * dt + dw; l += (b1 - b2) * (dx - u * dt - (b1 + b2) / 2 * dt); x = x + dx
                L.append(l)
            rows.append(dict(policy=name, A=A, KL=float(L[0].mean()), KL_se=float(L[0].std() / n ** .5), error_sum=float((L[0] <= 0).mean() + (L[1] > 0).mean())))
    return rows


if __name__ == "__main__":
    part = sys.argv[1]; t0 = time.time()
    if part in CELLS:
        jobs = [(part, j, E, p) for j, E in enumerate(CELLS[part][4]) for p in POL]; jobs.sort(key=lambda q: q[3] != "safe")
        with ProcessPoolExecutor(4) as ex: rows = list(ex.map(cell, jobs))
        rows.sort(key=lambda r: (r["energy_budget"], POL.index(r["policy"]))); save(f"probe_{part}", dict(seed0=S0, n=NP, rows=rows), sub)
    elif part == "climate":
        import climate as C
        n = 300 if DEV else 2000; save("climate", dict(seed0=S0, eps=C.EPS, k_per_year=float(C.k), time_scale_years=float(C.TS), h11=C.h11(S0 + 500, n), h12=C.h12(S0 + 510, 2000 if DEV else 20000), h13=C.h13(S0 + 520, 1000 if DEV else 8000)), sub)
    elif part == "masks":
        import masks as M
        n = 300 if DEV else 2000; save("masks", dict(seed0=S0, low=M.experiment(S0 + 600, n, .3), high=M.experiment(S0 + 650, n, 1.)), sub)
    elif part == "baseline": save("baseline", dict(seed0=S0, rows=baseline()), sub)
    print(part, round(time.time() - t0, 1), "s")
