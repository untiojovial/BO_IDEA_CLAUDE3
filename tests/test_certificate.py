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
