"""Rigorous ball-arithmetic certificates (python-flint / Arb).  Everything here is an enclosure, not an estimate."""
import sys, pathlib, json; sys.path.insert(0, str(pathlib.Path(__file__).parents[1]))
from fractions import Fraction as Fr
from flint import arb, acb, ctx, fmpq
ctx.dps = 30
Q = lambda x: arb(fmpq(Fr(x).numerator, Fr(x).denominator))
def rec(x, digits=12):
    lo, hi = x.lower(), x.upper(); return dict(mid=float(x.mid()), rad=float(x.rad()) * (1 + 1e-12), lower=float(lo), upper=float(hi), ball=x.str(digits))
def integ(f, a, b): r = acb.integral(f, acb(a), acb(b)); assert r.imag.contains(0); return r.real
out = {}; pi = arb.pi(); ln = lambda x: arb(x).log()
ai = lambda z: acb(z).airy_ai().real; aip = lambda z: acb(z).airy_ai(1).real

# --- constants
g53 = Q("5/3").gamma(); w0 = Q("3/4") ** Q("2/3") * g53; out["Gamma_5_3"] = rec(g53); out["surrogate_ceiling_w0"] = rec(w0)
I4 = ln(3) / (24 * pi ** 2); Z0 = 12; direct = integ(lambda z, a: z.airy_ai() ** 4, 0, Z0); tail = ai(Z0) ** 4 / (4 * arb(Z0).sqrt())
assert direct.lower() <= I4.upper() and (direct + tail).upper() >= I4.lower(); out["int_Ai4"] = rec(I4); out["int_Ai4_direct_gap"] = rec(I4 - direct)
V0 = I4 / ai(0) ** 4; out["fold_variance_V0"] = rec(V0); out["surrogate_over_true"] = rec(Q("3/8") ** Q("2/3") * g53 / V0)
C = Q("2/3") * (pi / arb(3).sqrt() - arb.const_euler() - ln(Q("4/3"))); out["log_law_C"] = rec(C)
out["kramers_eps_min"] = rec((4 * pi * ln(2)).sqrt()); out["log5"] = rec(ln(5))
s2 = 1 / arb(2).sqrt(); y1 = 1 + s2; b = 1 + 2 * s2
P = lambda y: Q("2/3") * y * y.sqrt() - Q("2/5") * y ** 2 * y.sqrt() + Q("1/14") * y ** 3 * y.sqrt()
C1 = P(y1) + integ(lambda z, a: (acb(b) - z) ** 4 / 4 / (z * z.sqrt(analytic=a)), y1, b); out["C1"] = rec(C1)

# --- J_A: F = 4 xi'^2 V positive, decreasing and convex (THEORY 2B) => trapezoid >= integral >= midpoint
def F(z):
    z = arb(z); A = ai(z); xi = -aip(z) / A; L = 5 / (z + 1).sqrt(); e = z + L; r = (ai(e) / A) ** 4
    V = integ(lambda x, a: (x.airy_ai() / acb(A)) ** 4, z, e); V = V + r * arb(1) / (8 * e.sqrt()) + arb(0, 1) * (r / (8 * e.sqrt())).upper()   # tail in [0, r/(4 sqrt e)]
    return 4 * (xi * xi - z) ** 2 * V
ctx.dps = 25
def J_between(nodes):
    f = [F(Q(n)) for n in nodes]; up = arb(0); lo = arb(0)
    for i in range(len(nodes) - 1):
        h = Q(nodes[i + 1] - nodes[i]); up += h * (f[i] + f[i + 1]) / 2; lo += h * F(Q((nodes[i] + nodes[i + 1]) / 2))
    return lo, up
zl, zu = Fr("1.71367"), Fr("1.71371")
n1 = [zl * i / 1000 for i in range(1001)]; n2 = [zl, zu]; n3 = [zu]; 
while n3[-1] < 4000: n3.append(n3[-1] + Fr(round(100000 * (0.0012 + 0.0012 * float(n3[-1]))), 100000))
Zb = n3[-1]; a1, b1 = J_between(n1); a2, b2 = J_between(n2); a3, b3 = J_between(n3); z = Q(Zb)
tl, tu = 1 / (2 * z.sqrt()) - Q("11/64") / z ** 2, 1 / (2 * z.sqrt())
hull = lambda lo, hi: arb((lo + hi) / 2) + arb(0, 1) * ((hi - lo) / 2).upper()
J0 = hull((a1 + a2 + a3 + tl).lower(), (b1 + b2 + b3 + tu).upper()); out["J_A_0"] = rec(J0, 8)
Jl = hull((a2 + a3 + tl).lower(), (b2 + b3 + tu).upper()); Ju = hull((a3 + tl).lower(), (b3 + tu).upper())
assert (Q(zl) ** 2 * Jl < 1) and (Q(zu) ** 2 * Ju > 1) and (J0 < 1); out["z_star"] = dict(lower=float(zl), upper=float(zu), g_lower=rec(Q(zl) ** 2 * Jl, 8), g_upper=rec(Q(zu) ** 2 * Ju, 8))

# --- Theorem 1B(c): certified three-piece plateaus
ctx.dps = 25; rows = []
for m_, e_, t_ in (("1/20", "1.417", "15.16"), ("1/10", "0.578", "6.40"), ("3/20", "0.300", "3.603"), ("1/5", "0.1667", "2.254"), ("3/10", "0.0498", "0.961"), ("2/5", "0.00937", "0.3494")):
    m, e, t1 = Q(m_), Q(e_), Q(t_); p0 = -1 + (2 * m * (1 + e)).sqrt(); d1 = e + p0 * t1 + m * t1 ** 2 / 2; p1 = p0 + m * t1
    f = d1 + p1 * abs(p1) / (2 * m); assert f > 0 or f < 0; s = -1 if f > 0 else 1
    B, Cc = 2 * s * p1, p1 * p1 / (2 * m) + s * d1; x = (-B + (B * B - 4 * m * Cc).sqrt()) / (2 * m); y = x + s * p1 / m; assert x > 0 and y > 0
    d2 = d1 + p1 * x + s * m * x * x / 2; p2 = p1 + s * m * x; tot = arb(0)
    for a0, L, d, p, c in ((arb(0), t1, e, p0, m), (t1, x, d1, p1, s * m), (t1 + x, y, d2, p2, -s * m)):
        K = 400
        for i in range(K):                                       # q1 > 0 on the whole piece, by interval evaluation
            u = L * (arb(2 * i + 1) / (2 * K) + arb(0, 1) / (2 * K)); assert 1 + a0 + u + d + p * u + c * u * u / 2 > 0
        def g(u, an, a0=a0, d=d, p=p, c=c):
            q0 = 1 + acb(a0) + u; q1 = q0 + acb(d) + acb(p) * u + acb(c) * u * u / 2; r0 = q0.sqrt(analytic=an); return (q1.sqrt(analytic=an) - r0) ** 2 / (4 * r0)
        tot += integ(g, 0, L)
    rows.append(dict(m=float(Fr(m_)), e=e_, t1=t_, Phi=rec(tot), N_required=rec(ln(5) / tot, 8), crude_bound=float((C1 / 4 * (1 - (2 * m).sqrt()) ** Q("7/2") / m ** Q("3/2")).mid())))
out["plateau_table"] = rows
# exact rational witness of a mask with identical variance and lag-Delta correlation is checked in Lean; here the KL-rate table
rows = []
for k_ in ("9/10", "7/10", "1/2", "3/10", "1/10"):
    k = Q(k_); r = ((1 - k) ** 2 + 1).sqrt(); R = (1 - k) ** 4 / (4 * k * (1 + r) ** 2); rows.append(dict(kappa=float(Fr(k_)), eta=rec(1 - k + r), rate=rec(R), relaxation_times_needed=rec(ln(5) / R, 8), ou_rate=float(((1 - k) ** 2 / (4 * k)).mid())))
out["mask_table"] = rows
p = pathlib.Path(__file__).parents[2] / "results" / "arb_certificates.json"; p.write_text(json.dumps(out, indent=1))
for a, v in out.items(): print(a, v["ball"] if isinstance(v, dict) and "ball" in v else v)
