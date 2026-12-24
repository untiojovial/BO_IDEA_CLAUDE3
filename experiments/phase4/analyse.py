"""Pre-registered decisions (docs/PROTOCOL_EXPERIMENTS.md).  Reads results/phase4/*.json, writes results/phase4/decisions.json."""
import sys, json, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parents[1])); from common import save, ROOT
sub = "phase4_dev" if len(sys.argv) > 1 else "phase4"; L = lambda n: json.load(open(ROOT / "results" / sub / f"{n}.json"))
P = {c: L(f"probe_{c}")["rows"] for c in ("nf", "wc", "volt")}; cl, ma, ba = L("climate"), L("masks"), L("baseline")["rows"]; D = []
def add(h, ok, detail): D.append(dict(hypothesis=h, holds=bool(ok), detail=detail))
def g(c, E, pol, k): return next(r[k] for r in P[c] if r["energy_budget"] == E and r["policy"] == pol)
cells = [(c, E) for c in P for E in sorted({r["energy_budget"] for r in P[c]})]
r = [abs(x["var"] / x["airy"] - 1) for x in cl["h12"]]; s = [abs(x["var"] / x["surrogate"] - 1) for x in cl["h12"]]; add("C1", max(r) <= .10 and min(s) >= .30, dict(max_dev_airy=max(r), min_dev_surrogate=min(s)))
add("C2", all(x["error_sum"] >= x["bound_Pinsker"] - 3 * x["se"] for x in cl["h13"]), [(x["m"], x["error_sum"], x["bound_Pinsker"], x["se"]) for x in cl["h13"]])
add("C3", cl["h11"]["cover_linear"] >= .90 and cl["h11"]["band_bounded"] >= .5, dict(cover=cl["h11"]["cover_linear"], bounded=cl["h11"]["band_bounded"]))
w = [g(c, E, "safe", "kappa_err") < g(c, E, "periodic", "kappa_err") for c, E in cells]; add("N1", sum(w) >= 11, dict(wins=sum(w), cells=len(w)))
w = [max(g(c, E, "safe", "escaped"), g(c, E, "periodic", "escaped")) <= g(c, E, "passive", "escaped") for c, E in cells]; add("N2", all(w), dict(cells_ok=sum(w), cells=len(w)))
n = g("nf", 640., "adhoc", "n"); add("N3", g("nf", 640., "adhoc", "escaped") / n >= .10 and g("nf", 640., "symmetric", "escaped") > g("nf", 640., "safe", "escaped"), {p: g("nf", 640., p, "escaped") / n for p in ("passive", "periodic", "symmetric", "adhoc", "safe")})
add("N4", g("nf", 360., "safe", "kappa_err") > g("nf", 360., "symmetric", "kappa_err") and g("volt", 9., "safe", "kappa_err") > g("volt", 9., "symmetric", "kappa_err"), dict(nf=[g("nf", 360., p, "kappa_err") for p in ("safe", "symmetric")], volt=[g("volt", 9., p, "kappa_err") for p in ("safe", "symmetric")]))
w = [g(c, E, "safe", "anticipation") >= g(c, E, "passive", "anticipation") for c, E in cells]; add("N5", sum(w) >= 10, dict(wins=sum(w), cells=len(w)))
v = {c: max(r["cert_violation"] for r in P[c] if r["kappa_err"] is not None) for c in P}; add("N6", max(v["nf"], v["volt"]) <= .05, v)
lo, hi = ma["low"], ma["high"]; add("M1", lo["variance_trend"]["alarm_twin"] >= lo["variance_trend"]["alarm_may"] - .05 and .35 <= lo["variance_trend"]["auc_may_vs_twin"] <= .60, lo["variance_trend"])
add("M2", lo["LR_passive"]["auc"] >= .80, lo["LR_passive"]); add("M3", hi["LR_active"]["auc"] >= .97, hi["LR_active"])
b = {(r["policy"], r["A"]): r["error_sum"] for r in ba}; add("B1", abs(b["deterministic", 6.] - b["deterministic", 0.]) <= .02 and b["randomised", 6.] <= .25, {f"{p}_{A:g}": e for (p, A), e in b.items()})
save("decisions", D, sub); [print(d["hypothesis"], "SE CUMPLE" if d["holds"] else "FALLA", d["detail"]) for d in D]
