import numpy as np
from tippingoed import horizon as H, mask as K, probe as P


def test_fifty_percent_rule_threshold():
    assert H.phi(0.5)[0] == 0 and H.phi(0.3)[0] > 1e-6
    lo, hi = H.interval(1.0, 1.0, 0.4999999); assert abs(lo / 1.0 - 2 * (2 ** .5 - 1)) < 1e-3 and abs(hi - 2) < 3e-3
    assert np.isinf(H.interval(1.0, 1.0, 0.51)[1])


def test_phi_grid_convergence():
    a, b = H.phi(.1, n=700)[0], H.phi(.1, n=1400)[0]; assert abs(a / b - 1) < 1e-3


def test_mask_kl_rate_against_spectral_integral():
    k, l1, l2, e = .4, 1., 1.7, 2.3
    w = np.tan((np.arange(400000) + .5) / 400000 * np.pi / 2); J = (1 + w * w) * np.pi / 2 / 400000
    r = (w ** 2 + l1 ** 2) * (w ** 2 + l2 ** 2) / ((w ** 2 + e ** 2) * (w ** 2 + k ** 2))
    assert abs(np.sum((r - 1 - np.log(r)) * J) / (2 * np.pi) - K.kl_rate_ou_vs_mask(k, l1, l2, e)) < 1e-5
    assert abs(np.sum((1 / r - 1 + np.log(r)) * J) / (2 * np.pi) - K.kl_rate_mask_vs_ou(k, l1, l2, e)) < 1e-5


def test_quartic_law():
    for x in (.98, .99): assert abs(K.best_mask(x, 1.)[1] / ((1 - x) ** 4 / 16) - 1) < 3 * (1 - x)


def test_exact_variance_mask_and_kalman_kl():
    kap = lambda t: 2 * np.sqrt(1 - t / 40); t, g, rate, kl = K.kl_path(kap, 2.2, 10., 4001)
    qs = K.kl_rate_ou_vs_mask(kap(10.), 2.2, 2.2, np.hypot(2.2, g[-1])); assert abs(rate[-1] / qs - 1) < .25 and np.all(np.isfinite(g))


def test_lag1_match_criterion():
    assert K.lag1_match(.3, 1.0) is None
    eta, s2 = K.lag1_match(.5, 1.0); assert abs(K.rho_double_pole(eta, 1.0) - np.exp(-.5)) < 1e-14


def setup(n=300):
    t = (np.arange(n) + .5) * 18 / n; s = 20 - t; return t, np.sqrt(s), 1 / (2 * np.sqrt(s))


def test_safety_is_free_with_known_baseline():
    t, k, dk = setup(120); M = P.info_operator(k, dk, t); lam, x = P.top(M); v = np.ones(120)
    for _ in range(4000): v = M @ v; v /= np.linalg.norm(v)
    # eigh cannot resolve signs below 1e-16; the power iteration of a positive kernel stays strictly positive
    assert v.min() > 0 and np.abs(v - x).max() < 1e-8
    rng = np.random.default_rng(0); G = P.green(k, t)
    for _ in range(20):
        u = rng.standard_normal(len(t)); assert np.all(np.abs(G @ u) <= G @ np.abs(u) + 1e-12)


def test_price_of_safety_at_most_two():
    t, k, dk = setup(); x = 2 * (t - t[0]) / (t[-1] - t[0]) - 1
    for d in (1, 3, 6, 12):
        G = P.info_operator(k, dk, t, np.polynomial.legendre.legvander(x, d - 1)); lam, v = P.top(G)
        p = np.maximum(v, 0); q = np.maximum(-v, 0); w = p if p @ p > q @ q else q
        assert w @ G @ w / (w @ w) >= lam / 2 - 1e-12 and P.safe_opt(G)[0] <= lam + 1e-12


def test_unknown_baseline_absorbs_every_probe():
    t, k, dk = setup(120); G = P.info_operator(k, dk, t, np.eye(120)); assert np.abs(G).max() < 1e-20
