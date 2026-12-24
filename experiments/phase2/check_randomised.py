"""Free baseline h(t): for ANY non-anticipative policy the least-favourable KL is (1/2 sigma^2) int (dk)^2 Var_1(X_t) dt.
Deterministic open-loop probes leave Var unchanged; randomised and feedback probes do not."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from common import save
k1, k2, sig, T, dt, n = 1.0, .6, 1.0, 10.0, .01, 20000; N = int(T / dt); nb = int(1 / dt); rows = []
def policy(name, A, rng):
    B = rng.random((n, 10)) < .5
    if name == "deterministic": return lambda i, x, m: np.full(n, A * ((i // nb) % 2 == 0))
    if name == "on/off randomised (safe)": return lambda i, x, m: A * B[:, i // nb]
    if name == "random sign": return lambda i, x, m: A * (2. * B[:, i // nb] - 1)
    if name == "destabilising feedback": return lambda i, x, m: .8 * x * (A > 0)
for name in ("deterministic", "on/off randomised (safe)", "random sign", "destabilising feedback"):
    for A in (0., 2., 6.):
        out = []
        for hyp in (1, 2):                                   # data under hypothesis 1 (h1=0) and 2 (h2 = (k2-k1) E_1 X)
            if hyp == 1:                                     # first pass estimates E_1 X_t with independent noise
                rng = np.random.default_rng(10); f = policy(name, A, rng); x = rng.standard_normal(n) * sig / np.sqrt(2 * k1); m = np.empty(N); v = np.empty(N)
                for i in range(N): m[i] = x.mean(); v[i] = x.var(); x = x + (-k1 * x + f(i, x, m[i])) * dt + sig * np.sqrt(dt) * rng.standard_normal(n)
            rng = np.random.default_rng(20 + hyp); f = policy(name, A, rng); x = rng.standard_normal(n) * sig / np.sqrt(2 * k1); L = np.zeros(n)
            for i in range(N):
                b1 = -k1 * x; b2 = -k2 * x + (k2 - k1) * m[i]; u = f(i, x, m[i]); dx = ((b1 if hyp == 1 else b2) + u) * dt + sig * np.sqrt(dt) * rng.standard_normal(n)
                L += (b1 - b2) * (dx - u * dt - (b1 + b2) / 2 * dt) / sig ** 2; x = x + dx
            out.append(L)
        kl = out[0].mean(); th = .5 * (k1 - k2) ** 2 * v.sum() * dt / sig ** 2
        err = (out[0] <= 0).mean() + (out[1] > 0).mean()
        rows.append(dict(policy=name, A=A, KL_mc=float(kl), se=float(out[0].std() / n ** .5), KL_formula=float(th), sum_of_errors=float(err))); print(rows[-1])
save("check_randomised", dict(k1=k1, k2=k2, T=T, n=n, rows=rows), "phase2")
