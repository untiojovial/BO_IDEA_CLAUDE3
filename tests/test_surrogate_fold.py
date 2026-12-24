from mpmath import mp, mpf, sqrt, log, quad
import numpy as np, pytest
from tippingoed import surrogate as S, fold as F


@pytest.fixture(autouse=True)
def _dps():
    mp.dps = 40


def test_sigma_invariance_pathwise():
    """The log likelihood ratio is the same random variable for every sigma (same noise)."""
    out = []
    for sig in (0.1, 7.0):
        rng = np.random.default_rng(1); y = sig * rng.standard_normal(500); ll = 0
        for _ in range(200):
            dW = rng.standard_normal(500) * .1; d = -0.3 * y / sig; ll = ll + d * dW + d * d * .005; y = y - y * .01 + sig * dW
        out.append(ll)
    assert np.allclose(out[0], out[1], rtol=0, atol=1e-10)


def test_qs_fisher_closed_forms():
    c, tc, H = mpf("1.7"), mpf(9), mpf("0.3"); k = lambda s: c * sqrt(s)
    itt, itc, icc = S.fisher_qs(c, tc, H)
    q = lambda f: quad(f, [H, 1, 3, tc])
    assert abs(itt - q(lambda s: (c / (2 * sqrt(s))) ** 2 / (2 * k(s)))) < mpf(10) ** -25
    assert abs(itc - q(lambda s: c / 2 / (2 * k(s)))) < mpf(10) ** -25
    assert abs(icc - q(lambda s: s / (2 * k(s)))) < mpf(10) ** -25
    assert abs(S.schur_qs(c, tc, H) - (itt - itc ** 2 / icc)) < mpf(10) ** -30


def test_surrogate_ceiling_and_log_constant():
    assert abs(S.w(0) - S.w0()) < mpf(10) ** -35
    h = mpf("1e-5")
    assert abs(S.J(h) - S.w0() * (log(1 / h) + S.J_constant())) < 1e-4


def test_true_fold_ceiling_is_not_the_surrogate_one():
    V, J = F.lna_profile()
    assert abs(V(0.0) - float(F.V0_closed())) < 1e-8
    assert abs(float(S.w0() / mpf(2) ** (mpf(2) / 3) / F.V0_closed()) - 1.60806388978883) < 1e-12
    assert abs(J(0.0) - 0.60335480) < 1e-6            # finite information at the fold


def test_fokker_planck_matches_airy_variance():
    r = F.fokker_planck(0.1, z0=5, z1=-1, L=-4, R=3.2, n=6000, nt=2500)
    i = np.argmin(abs(r["z"])); assert abs(r["var"][i] / .01 / float(F.V0_closed()) - 1) < 0.01


def test_riccati_flow_is_monotone_and_exact():
    x = np.linspace(-3, 50, 400)
    for m in (1.3, 0.0, -0.7):
        y, dead = F.riccati_step(x, m, 0.1); assert np.all(np.diff(y[~dead]) > 0)
    y, _ = F.riccati_step(np.array([0.2]), 1.0, 0.5); assert abs(y[0] - np.tanh(0.5 + np.arctanh(0.2))) < 1e-14


def test_safe_probe_never_accelerates_escape():
    esc, _, viol = F.coupled_paths(1.0, [lambda s: 0.0, lambda s: 2.0 * (s % 1 < .3)], z0=3, z1=-3, n=3000, dt=5e-3)
    assert viol == 0 and np.all(esc[1] >= esc[0]) and np.isfinite(esc[0]).mean() > .9
