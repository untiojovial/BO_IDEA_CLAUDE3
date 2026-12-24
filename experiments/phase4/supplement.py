"""NOT pre-registered (written after seeing that no passive path escaped in the frozen campaign): N2 in a regime with real escapes."""
import sys, pathlib; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
import numpy as np
from concurrent.futures import ProcessPoolExecutor
from common import save
from tippingoed.testbeds import NormalForm, WilsonCowan, run
C = {"nf": (lambda: NormalForm(1.1), 13., 160., 25.), "wc": (lambda: WilsonCowan(.28), 15., 4., 4.)}
def job(p): c, pol = p; mk, T, E, U = C[c]; r = run(mk(), pol, 1000, T, E=E, U=U, seed=2026124001, cert=False); return c, pol, r["esc"]
if __name__ == "__main__":
    with ProcessPoolExecutor(4) as ex: R = {(c, p): e for c, p, e in ex.map(job, [(c, p) for p in ("safe", "passive", "periodic", "symmetric", "adhoc") for c in C])}
    rows = [dict(testbed=c, policy=p, n=len(e), escaped=int(np.isfinite(e).sum()), earlier_than_passive=int((e < R[c, "passive"] - 1e-9).sum())) for (c, p), e in R.items()]
    save("supplement", dict(preregistered=False, rows=rows), "phase4"); [print(r) for r in rows]
