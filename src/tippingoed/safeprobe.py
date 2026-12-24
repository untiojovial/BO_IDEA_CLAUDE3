"""SAFE-PROBE-OED on the nonlinear fold with unknown forcing (mu0, mu1), sensor offset b and curvature a.

Observed Z = X + b obeys dZ = (th0 + th1 t + th2 Z - a Z^2 + u) dt + sigma dW, linear in th = (th0, th1, th2, a), with
q(t) = kappa(t)^2 = 4 a (th0 + th1 t) + th2^2.  All probes are predictable and nonnegative, hence pathwise safe."""
import numpy as np

DIM = 4


def features(t, z):
    return np.stack([np.ones_like(z), np.full_like(z, t), z, -z * z], -1)


def q_of(th, t):
    return 4 * th[..., 3] * (th[..., 0] + th[..., 1] * t) + th[..., 2] ** 2


def dq_of(th, t):
    return np.stack([4 * th[..., 3], 4 * th[..., 3] * t, 2 * th[..., 2], 4 * (th[..., 0] + th[..., 1] * t)], -1)


def ellipsoid(V, s, R, th0, sigma, alpha):
    """{th : |th-c|_G^2 <= rho2}, G=V-R: exact level set of the Gaussian-mixture martingale."""
    G = V - R
    b = s + R @ th0
    thv = np.linalg.solve(V, b[..., None])[..., 0]
    lev = sigma ** 2 * (2 * np.log(1 / alpha) + np.linalg.slogdet(V)[1] - np.linalg.slogdet(R)[1])
    G = G + 1e-12 * np.trace(G, axis1=-2, axis2=-1)[..., None, None] * np.eye(DIM)
    c = np.linalg.solve(G, s[..., None])[..., 0]
    rho2 = lev - np.einsum("...i,...i", thv, b) + th0 @ R @ th0 + np.einsum("...i,...i", c, s)
    return c, G, np.maximum(rho2, 0), thv


def q_interval(c, G, rho2, t, iters=60):
    """Exact range of the quadratic q(t) over {|th-c|_G^2 <= rho2} by the trust-region dual (S-lemma).  Weak duality makes the
    returned interval an OUTER bound for any multiplier, so numerical error can only make it slightly wider."""
    Q = np.zeros(G.shape); Q[..., 0, 3] = Q[..., 3, 0] = 2.; Q[..., 1, 3] = Q[..., 3, 1] = 2. * t; Q[..., 2, 2] = 1.
    w, E = np.linalg.eigh(G); M = E * np.sqrt(np.maximum(rho2, 0))[..., None, None] / np.sqrt(np.maximum(w, 1e-300))[..., None, :]   # th = c + M y, |y| <= 1
    B = np.swapaxes(M, -1, -2) @ Q @ M; b = np.einsum("...ji,...jk,...k", M, Q, c); q0 = q_of(c, t); out = []
    for sg in (-1, 1):
        be, P = np.linalg.eigh(sg * B); bb = np.einsum("...ji,...j", P, b); top = np.maximum(be[..., -1], 0); nb = np.linalg.norm(b, axis=-1)
        lo = top + 1e-12 * (top + nb + 1e-30); hi = top + nb + 1e-30                      # optimum lies in (top, top+|b|]
        for _ in range(iters):
            mid = (lo + hi) / 2; big = (bb ** 2 / (mid[..., None] - be) ** 2).sum(-1) > 1; lo = np.where(big, mid, lo); hi = np.where(big, hi, mid)
        out.append(q0 + sg * (hi + (bb ** 2 / np.maximum(hi[..., None] - be, 1e-300)).sum(-1)))
    return out


def allocate(y, E, U, h):
    """projection-type step: u = min(U, lam*y_+) with int u^2 = E (or the cap everywhere if E is not binding)."""
    y = np.maximum(y, 0); y = y / np.maximum(y.max(-1, keepdims=True), 1e-300)
    lo = np.zeros(y.shape[0]); hi = np.full(y.shape[0], 1e6)
    for _ in range(45):
        lam = np.sqrt((lo + 1e-12) * hi); e = (np.minimum(U, lam[:, None] * y) ** 2).sum(-1) * h
        lo = np.where(e < E, lam, lo); hi = np.where(e < E, hi, lam)
    return np.minimum(U, lo[:, None] * y)


def plan(z, t, thh, V, E, U, T, target, ng=60, outer=40, inner=1, damp=0.6):
    """Receding-horizon safe c-optimal design for q(target).  For each path: predicted slow path zbar and response kernel
    K from the current estimate; alternate the c-optimal dual vector v=(V+M(u))^{-1}g and the convex-quadratic ascent in u>=0."""
    n = len(z); h = (T - t) / ng; tg = t + (np.arange(ng) + .5) * h; zb = np.empty((n, ng)); x = z.copy()
    for k in range(ng):
        for _ in range(8):
            x = np.clip(x + (thh[:, 0] + thh[:, 1] * tg[k] + thh[:, 2] * x - thh[:, 3] * x * x) * h / 8, z - 6, z + 6)
        zb[:, k] = x
    kap = np.clip(2 * thh[:, 3:4] * zb - thh[:, 2:3], 0.05, 50)
    A = (np.cumsum(kap, 1) - kap / 2) * h
    K = np.exp(-np.maximum(A[:, :, None] - A[:, None, :], 0)) * np.tril(np.ones((ng, ng))) * h
    K[:, np.arange(ng), np.arange(ng)] *= .5
    f0 = np.stack([np.ones((n, ng)), np.repeat(tg[None], n, 0), zb, -zb * zb], -1)
    g = dq_of(thh, target); u = allocate(np.ones((n, ng)), E, U, h)
    best = np.full(n, np.inf); ub = u.copy()
    starts = [np.ones((n, ng)), np.repeat((np.arange(ng) > ng * .6)[None] * 1.0, n, 0), np.repeat(((np.arange(ng) // 6) % 2 == 0)[None] * 1.0, n, 0)]
    for u0 in starts:
        u = allocate(u0, E, U, h)
        for _ in range(outer):
            m = np.einsum("nij,nj->ni", K, u); f = f0.copy(); f[..., 2] += m; f[..., 3] -= 2 * zb * m + m * m
            W = V + np.einsum("nki,nkj->nij", f, f) * h; v = np.linalg.solve(W, g[..., None])[..., 0]; crit = np.einsum("ni,ni->n", g, v)
            imp = crit < best; best = np.where(imp, crit, best); ub[imp] = u[imp]
            for _ in range(inner):
                e = v[:, 2:3] - 2 * v[:, 3:4] * (zb + m)          # d(v.f)/dm
                r = np.einsum("nki,ni->nk", f, v) * e
                y = np.maximum(np.einsum("nij,ni->nj", K, r), 0); y = y / np.maximum(y.max(-1, keepdims=True), 1e-300)
                w = u / np.maximum(u.max(-1, keepdims=True), 1e-300)
                u = allocate(damp * w + (1 - damp) * y + 1e-9, E, U, h)
                m = np.einsum("nij,nj->ni", K, u); f = f0.copy(); f[..., 2] += m; f[..., 3] -= 2 * zb * m + m * m
        m = np.einsum("nij,nj->ni", K, u); f = f0.copy(); f[..., 2] += m; f[..., 3] -= 2 * zb * m + m * m
        crit = np.einsum("ni,ni->n", g, np.linalg.solve(V + np.einsum("nki,nkj->nij", f, f) * h, g[..., None])[..., 0])
        imp = crit < best; best = np.where(imp, crit, best); ub[imp] = u[imp]
    return ub, h


def simulate(policy, n, sigma, T, th, dt=5e-3, block=1.0, E=10.0, U=6.0, alpha=.05, seed=0, z_abs=-6.0, prior_sd=None,
             target_t=None, period=1.0, width=.1, th_guess=None):
    """policy in {passive, periodic, symmetric, constant, safe}; E is the TOTAL energy budget of the run.  th = true parameter.
    'safe' spends its first block on a constant pilot probe (energy share block/T) and then replans every block."""
    rng = np.random.default_rng(seed); th = np.asarray(th, float); N = int(round(T / dt)); nb = int(round(block / dt))
    q0 = q_of(th, 0.0); z = np.full(n, (th[2] + np.sqrt(q0)) / (2 * th[3])) + sigma / np.sqrt(2 * np.sqrt(q0)) * rng.standard_normal(n)
    sd = np.ones(DIM) if prior_sd is None else np.asarray(prior_sd, float)
    R = np.diag((sigma / sd) ** 2)                                  # mixture N(0, diag(sd^2))
    V = np.repeat(R[None], n, 0); s = np.zeros((n, DIM)); esc = np.full(n, np.inf); bad = np.zeros(n, bool)
    ldR = np.linalg.slogdet(R)[1]; target_t = T if target_t is None else target_t; used = np.zeros(n); th0 = np.zeros(DIM); pat = np.zeros((n, nb))
    tp = np.arange(N) * dt; on = ((tp % period) < width * period - 1e-12).astype(float)
    per = on * min(U, np.sqrt(E / (on.sum() * dt))); sym = per * np.where((tp + 1e-9) // period % 2 == 0, 1.0, -1.0)
    fixed = dict(passive=np.zeros(N), periodic=per, symmetric=sym, constant=np.full(N, min(U, np.sqrt(E / T))))
    for i in range(N):
        t = i * dt; alive = esc == np.inf
        if policy == "safe" and i % nb == 0:
            if i == 0:
                pat[:] = min(U, np.sqrt(E / T)); pat[:, nb // 2:] = 0
            else:
                thh = np.linalg.solve(V, s[..., None])[..., 0]; thh[:, 3] = np.clip(thh[:, 3], .05, 50)
                left = np.maximum(E - used, 0.0)
                if left.max() > 1e-9:
                    pl, h = plan(z, t, thh, V, left, U, T, target_t); idx = np.minimum(((np.arange(nb) + .5) * dt / h).astype(int), pl.shape[1] - 1); pat = pl[:, idx]
                else: pat[:] = 0
        u = pat[:, i % nb] if policy == "safe" else np.full(n, fixed[policy][i])
        if policy == "safe": u = np.minimum(u, np.sqrt(np.maximum(E - used, 0) / dt))   # never exceed the budget
        f = features(t, z); dz = (f @ th + u) * dt + sigma * np.sqrt(dt) * rng.standard_normal(n)
        f = f * alive[:, None]; V += f[:, :, None] * f[:, None, :] * dt; s += f * ((dz - u * dt) * alive)[:, None]; used += u ** 2 * dt * alive
        z = np.where(alive, z + dz, z); esc[alive & (z < z_abs)] = t + dt
        if i % 20 == 19:                    # adversarial stopping: any violation at any checked time counts
            G = V - R; vb = np.linalg.solve(V, s[..., None])[..., 0]
            stat = np.einsum("i,nij,j->n", th, G, th) - 2 * s @ th + np.einsum("ni,ni->n", vb, s)
            bad |= stat > sigma ** 2 * (2 * np.log(1 / alpha) + np.linalg.slogdet(V)[1] - ldR)
    c, G, rho2, thv = ellipsoid(V, s, R, th0, sigma, alpha); lo, hi = q_interval(c, G, rho2, target_t)
    qh = q_of(thv, target_t); A = 4 * thv[:, 3] * thv[:, 1]; tc = -(4 * thv[:, 3] * thv[:, 0] + thv[:, 2] ** 2) / np.where(A == 0, np.nan, A)
    return dict(esc=esc, violated=bad, q_lo=lo, q_hi=hi, q_hat=qh, tc_hat=tc, a_hat=thv[:, 3], energy=used, V=V, last_plan=pat)
