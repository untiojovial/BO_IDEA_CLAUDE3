import numpy as np
from tippingoed import safeprobe as SP
TH = (4 - .49, -.25, 1.4, 1.0)


def test_drift_is_linear_and_q_is_resilience():
    t, z = 3.0, 2.2; x = z - .7; assert abs(SP.features(t, np.array([z]))[0] @ np.array(TH) - (.25 * (16 - t) - x * x)) < 1e-12
    assert abs(SP.q_of(np.array(TH), t) - 4 * .25 * (16 - t)) < 1e-12


def test_coverage_and_budget_and_sign():
    for pol in ("periodic", "safe"):
        r = SP.simulate(pol, 60, .2, 6., TH, seed=2, E=6., U=6., prior_sd=(10, 2, 5, 3), dt=1e-2)
        assert r["violated"].mean() <= .05 and r["energy"].max() <= 6 + 1e-9 and r["last_plan"].min() >= 0


def test_certificate_q_interval_contains_truth():
    r = SP.simulate("symmetric", 60, .05, 6., TH, seed=3, E=10., prior_sd=(10, 2, 5, 3), dt=1e-2)
    q = SP.q_of(np.array(TH), 6.); assert np.mean((r["q_lo"] <= q) & (q <= r["q_hi"])) >= .95


def test_q_interval_is_an_outer_and_tight_bound():
    """Regression for K16: the range of q over the ellipsoid must contain every sampled point and be nearly attained."""
    rng = np.random.default_rng(0)
    for _ in range(40):
        A = rng.standard_normal((4, 4)) * rng.uniform(.1, 3, 4); G = A @ A.T + 1e-3 * np.eye(4); c = rng.standard_normal(4) * 3; r2 = rng.uniform(.1, 20); t = rng.uniform(0, 10)
        lo, hi = SP.q_interval(c[None], G[None], np.array([r2]), t); L = np.linalg.cholesky(np.linalg.inv(G)); y = rng.standard_normal((60000, 4)); y /= np.linalg.norm(y, axis=1)[:, None]
        q = SP.q_of(c + np.sqrt(r2) * y @ L.T, t); assert lo[0] <= q.min() + 1e-9 and hi[0] >= q.max() - 1e-9
        assert (hi[0] - lo[0]) <= 1.25 * (q.max() - q.min())
