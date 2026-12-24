"""Non-normal masks: strictly stable 2D triangular systems whose scalar projection imitates a fold."""
import numpy as np


def kl_rate_ou_vs_mask(kappa, l1, l2, eta):
    """Exact KL rate (per unit time) of OU(kappa) relative to the projection with poles l1,l2, zero eta
    (common sigma): innovations formula."""
    b1 = l1 + l2 - eta - kappa; b0 = l1 * l2 - eta * kappa
    return (b1 ** 2 * eta * kappa + b0 ** 2) / (4 * eta * kappa * (eta + kappa))


def kl_rate_mask_vs_ou(kappa, l1, l2, eta):
    b1 = eta + kappa - l1 - l2; b0 = eta * kappa - l1 * l2
    return (b1 ** 2 * l1 * l2 + b0 ** 2) / (4 * l1 * l2 * (l1 + l2))


def eta_variance_match(kappa, lam):
    """zero of the equal-eigenvalue mask with variance sigma^2/(2 kappa)."""
    return lam * np.sqrt(2 * lam / kappa - 1)


def best_mask(kappa, lam):
    from scipy.optimize import minimize_scalar
    r = minimize_scalar(lambda e: kl_rate_ou_vs_mask(kappa, lam, lam, e), bounds=(lam, 60 * lam * (lam / kappa)),
                        method="bounded", options=dict(xatol=1e-12))
    return r.x, r.fun


def gamma_exact(kappa, lam, T, n=20001):
    """Coupling gamma(t) (sigma=1 on both channels) whose Z-variance equals v_kappa(t) for all t.
    P = p^2, p=Cov(Z,W):  P' + 4 lam P = (lam - kappa) v / lam."""
    t = np.linspace(0, T, n); h = t[1] - t[0]
    k = np.array([kappa(s) for s in t])
    v = np.empty(n); P = np.empty(n)
    v[0] = 1 / (2 * k[0]); P[0] = (lam - k[0]) * v[0] / (4 * lam ** 2)
    kf = lambda s: kappa(s)
    def f(s, y):
        ks = kf(s); return np.array([-2 * ks * y[0] + 1, -4 * lam * y[1] + (lam - ks) * y[0] / lam])
    y = np.array([v[0], P[0]])
    for i in range(n - 1):
        s = t[i]; a = f(s, y); b = f(s + h / 2, y + h / 2 * a); c = f(s + h / 2, y + h / 2 * b); d = f(s + h, y + h * c)
        y = y + h / 6 * (a + 2 * b + 2 * c + d); v[i + 1], P[i + 1] = y
    p = np.sqrt(np.maximum(P, 0))
    g = (lam - k) * v / np.where(p > 0, p, np.nan)
    return t, k, v, p, g


def kl_path(kappa, lam, T, n=20001):
    """KL(P_fold-OU || P_mask) on [0,T] by the Kalman-Bucy filter of the mask driven by the OU law."""
    t, k, v, p, g = gamma_exact(kappa, lam, T, n)
    h = t[1] - t[0]
    # filter for W given Z under the mask: S' = -2 lam S + 1 - g^2 S^2 ; What' = -lam What + S g (dZ - (-lam Z + g What)dt)
    # joint second moments of (Z, What) under OU(kappa): M11=v, M12, M22 ; drift gap e=(k-lam) Z + g What
    S = np.empty(n); M12 = np.empty(n); M22 = np.empty(n); rate = np.empty(n)
    S[0] = 1 / (2 * lam) - p[0] ** 2 / v[0]; b = p[0] / v[0]; M12[0] = b * v[0]; M22[0] = b * b * v[0]
    gi = lambda s: np.interp(s, t, g); ki = lambda s: np.interp(s, t, k); vi = lambda s: np.interp(s, t, v)
    def f(s, y):
        S_, a, b_ = y; G = gi(s); K = ki(s); vv = vi(s); L = S_ * G
        # dWhat = (-lam - L G) What dt + L (lam - K) Z dt + L dW
        A = -lam - L * G; B = L * (lam - K)
        return np.array([-2 * lam * S_ + 1 - L * L, -K * a + A * a + B * vv + L, 2 * A * b_ + 2 * B * a + L * L])
    y = np.array([S[0], M12[0], M22[0]])
    for i in range(n):
        e2 = (k[i] - lam) ** 2 * v[i] + 2 * (k[i] - lam) * g[i] * y[1] + g[i] ** 2 * y[2]
        rate[i] = e2 / 2; S[i], M12[i], M22[i] = y
        if i < n - 1:
            s = t[i]; a = f(s, y); b = f(s + h / 2, y + h / 2 * a); c = f(s + h / 2, y + h / 2 * b); d = f(s + h, y + h * c)
            y = y + h / 6 * (a + 2 * b + 2 * c + d)
    return t, g, rate, np.r_[0, np.cumsum((rate[1:] + rate[:-1]) * h / 2)]


def rho_double_pole(eta, D, lam=1.0):
    g2 = eta ** 2 - lam ** 2
    v = (lam ** 2 + eta ** 2) / (4 * lam ** 3)
    return np.exp(-lam * D) * (1 + D * g2 / (4 * lam ** 2) / v)


def lag1_match(kappa, D, lam=1.0):
    """Match variance AND lag-D autocorrelation when sigma is free (sampled data): solve rho_mask(D)=exp(-kappa D)
    for eta and rescale sigma.  Possible iff exp(-kappa D) < exp(-lam D)(1+lam D); returns None otherwise."""
    y = (np.exp((lam - kappa) * D) - 1) / (lam * D)      # = (eta^2-lam^2)/(eta^2+lam^2)
    if y >= 1:
        return None
    eta = lam * np.sqrt((1 + y) / (1 - y))
    v = (lam ** 2 + eta ** 2) / (4 * lam ** 3)
    return eta, 1 / (2 * kappa) / v
