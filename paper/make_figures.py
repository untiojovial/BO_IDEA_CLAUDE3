"""Vector figures of the manuscript, from results/*.json and the library only."""
import sys, json, pathlib, logging; logging.getLogger('fontTools').setLevel(logging.ERROR); R = pathlib.Path(__file__).resolve().parents[1]; sys.path[:0] = [str(R / "experiments"), str(R / "experiments/phase4")]
import numpy as np, matplotlib; matplotlib.use("pdf"); import matplotlib.pyplot as plt
from tippingoed import fold as F, surrogate as S, horizon as H, safeprobe as SP
from mpmath import mp; mp.dps = 20
INK, SEC, GRID, BLUE, ORANGE, AQUA, YELL = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230", "#00b894", "#f2a600"
plt.rcParams.update({"font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "cm", "font.size": 8, "axes.edgecolor": "#bdbdbd", "axes.linewidth": .7, "axes.labelcolor": INK, "text.color": INK, "xtick.color": SEC, "ytick.color": SEC,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": GRID, "grid.linewidth": .6, "axes.axisbelow": True, "lines.linewidth": 1.7, "lines.solid_capstyle": "round", "legend.frameon": False, "legend.fontsize": 7.2, "pdf.fonttype": 42, "axes.titlesize": 8.5, "axes.titlelocation": "left"})
J = lambda p: json.load(open(R / "results" / f"{p}.json")); arb, cl, ma, ba = J("arb_certificates"), J("phase4/climate"), J("phase4/masks"), J("phase4/baseline")["rows"]
def save(f, n): f.savefig(R / "paper/figures" / f"{n}.pdf", bbox_inches="tight", pad_inches=.03, metadata={"CreationDate": None}); f.savefig(pathlib.Path(sys.argv[sys.argv.index("--png") + 1]) / f"{n}.png", dpi=130, bbox_inches="tight") if "--png" in sys.argv else None; plt.close(f)

# 1. ceiling
V, JA = F.lna_profile(); z = np.concatenate([np.linspace(0, 1, 41), np.linspace(1, 5, 41)[1:]]); f, (a, b) = plt.subplots(1, 2, figsize=(6.7, 2.65)); c23 = 2 ** (-2 / 3)
sur = np.array([c23 * float(S.w(2 ** (2 / 3) * max(x, 1e-12))) for x in z]); a.plot(z, sur, color=ORANGE); a.plot(z, [V(x) for x in z], color=BLUE); zz = np.linspace(.18, 5, 200); a.plot(zz, 1 / (4 * np.sqrt(zz)), color=SEC, lw=1.1, ls=(0, (5, 3)))
v = cl["h12"]; a.errorbar([0] * len(v), [r["var"] for r in v], yerr=[2 * r["se"] for r in v], fmt="o", ms=5, mfc=BLUE, mec="white", mew=1, ecolor=BLUE, clip_on=False, zorder=5)
a.set(xlim=(5, 0), ylim=(0, .62), xlabel=r"distance to the fold  $z=k(t_c-t)$", title="(a) variance, units of $\\sigma^2/k$"); a.text(1.55, .335, "linear surrogate", ha="right"); a.text(.12, .115, "true fold (Airy)", ha="right"); a.text(.62, .55, "quasi-static", ha="right", color=SEC)
x = np.logspace(-3, 1, 61); b.plot(x, [2 ** (4 / 3) / 4 * float(S.J(2 ** (2 / 3) * t)) for t in x], color=ORANGE); b.plot(x, [JA(t) for t in x], color=BLUE); q = x[x > .07]; b.plot(q, 1 / (2 * np.sqrt(q)), color=SEC, lw=1.1, ls=(0, (5, 3)))
b.set(xscale="log", xlim=(10, 1e-3), ylim=(0, 3.4), xlabel=r"distance to the fold  $z$ (log scale)", title="(b) information on $t_c$, units of $k^2$"); b.text(.03, 2.35, "linear surrogate\n(diverges)", ha="right"); b.text(.0012, .72, "true fold: 0.6034", ha="right"); b.text(.19, 1.62, "quasi-static", ha="right", color=SEC)
f.tight_layout(w_pad=2); save(f, "ceiling")

# 2. fold versus plateau
f, (a, b) = plt.subplots(1, 2, figsize=(6.7, 2.7)); p = np.linspace(-1.2, 0, 2); a.plot(p, 1 - p, color=INK); s = np.linspace(0, 2.6, 300)
for m, col in ((.5, BLUE),): lo = np.maximum(1 - s - m * s * s / 2, 0); hi = 1 - s + m * s * s / 2; hi = np.where(s < 1 / m, hi, 1 - 1 / (2 * m)); a.fill_between(s, lo, hi, color=BLUE, alpha=.10, lw=0); a.plot(s[lo > 0], lo[lo > 0], color=ORANGE); a.plot(s, hi, color=BLUE); a.plot([0, 1], [1, 0], color=SEC, lw=1.1, ls=(0, (5, 3)))
a.axhline(0, color=SEC, lw=.8); a.axvline(0, color=SEC, lw=.8); a.set(xlim=(-1.2, 2.6), ylim=(-.28, 2.25), xlabel="time from the present, in units of $H$", title="(a) one past, all futures with $m=1/2$"); a.text(.08, 2.02, "present", color=SEC); a.text(1.55, .14, "never tips"); a.text(.86, -.19, "earliest", ha="right"); a.text(.97, -.19, "extrapolated", color=SEC); a.text(-.55, 1.12, "observed", ha="right"); a.set_ylabel("squared resilience $q/q_T$")
t = arb["plateau_table"]; m = [r["m"] for r in t]; n = [r["N_required"]["mid"] for r in t]; b.plot(m, n, "-o", color=BLUE, ms=5, mec="white", mew=1); b.axvspan(.5, .6, color=ORANGE, alpha=.14, lw=0); NA = 2 * (cl["k_per_year"] * cl["h11"]["H"]) ** 1.5; b.axhline(NA, color=SEC, lw=1.1, ls=(0, (5, 3)))
b.set(yscale="log", xlim=(0, .6), ylim=(5, 3e7), xlabel=r"relative change of ramp rate allowed, $m=MH/r$", title="(b) memories needed, total error 10%"); b.text(.55, 1.2e4, "impossible", rotation=90, ha="center", va="center"); b.text(.03, 1.5e5, "certified lower\nbound on $\\kappa_T H$"); b.text(.49, 105, f"AMOC-scaled example: {NA:.0f}", ha="right", color=SEC); f.tight_layout(w_pad=2); save(f, "plateau")

# 3. masks
f, (a, b) = plt.subplots(1, 2, figsize=(6.7, 2.7), gridspec_kw=dict(width_ratios=[1.1, 1])); k = np.linspace(.05, .985, 200); r = np.sqrt((1 - k) ** 2 + 1); eta = 1 - k + r
a.plot(k, (1 - k) ** 2 / (2 * eta ** 2 * k ** 2), color=AQUA, label=r'probe $u_0=\sigma\sqrt{\lambda}$ vs the mask'); a.plot(k, (1 - k) ** 2 / (4 * k), color=ORANGE, label='passive vs a resilient OU'); a.plot(k, (1 - k) ** 4 / (4 * k * (1 + r) ** 2), color=BLUE, label='passive vs a near-optimal mask'); a.legend(loc='lower right', borderaxespad=.2, handlelength=1.4)
a.set(yscale="log", xlim=(1, 0), ylim=(1e-9, 40), xlabel=r"resilience ratio $\kappa/\lambda$", title=r"(a) evidence per relaxation time");
A, B = ma["low"], ma["high"]; it = [("variance trend", A["variance_trend"]["auc_may_vs_twin"], ORANGE), ("AR(1) trend", A["ac1_trend"]["auc_may_vs_twin"], ORANGE), ("AR(1), last window", A["ac1_last"]["auc_may_vs_twin"], ORANGE), ("Kalman–Bucy, passive", A["LR_passive"]["auc"], BLUE), (r"Kalman–Bucy, $0.3\sigma$ probe", A["LR_active"]["auc"], BLUE), (r"Kalman–Bucy, $\sigma$ probe", B["LR_active"]["auc"], BLUE)]
for i, (n_, v_, c_) in enumerate(it[::-1]): b.plot([.5, v_], [i, i], color=c_, lw=1.7); b.plot(v_, i, "o", color=c_, ms=6, mec="white", mew=1); b.text(max(v_, .5) + .025, i, f"{v_:.2f}", va="center", fontsize=7.2)
b.set_yticks(range(len(it)), [q[0] for q in it[::-1]], color=INK); b.axvline(.5, color=SEC, lw=.8); b.grid(axis="y", visible=False); b.set(xlim=(.42, 1.1), xlabel="AUC, true fold against masked twin", title="(b) detectors"); f.tight_layout(w_pad=1.5); save(f, "masks")

# 4. probes
f, (a, b, c) = plt.subplots(1, 3, figsize=(6.9, 2.75)); th = np.array((4 - .49, -.25, 1.4, 1.)); T = 12.; z0 = np.array([(th[2] + np.sqrt(SP.q_of(th, 0.))) / 2]); R0 = np.diag((.3 / np.array((10, 2, 5, 3))) ** 2)
u, h = SP.plan(z0, 0., th[None], R0[None], np.array([60.]), 25., T, T, ng=120); tt = (np.arange(120) + .5) * h; a.fill_between(tt, 0, u[0], color=BLUE, alpha=.10, lw=0, step="mid"); a.step(tt, u[0], where="mid", color=BLUE); amp = np.sqrt(60 / 1.2); tp = np.arange(0, T, .02); a.plot(tp, np.where(tp % 1 < .1, amp, 0), color=AQUA, lw=.9)
a.set(xlim=(0, T), ylim=(0, 1.08 * float(u[0].max())), xlabel="time", title="(a) safe probes, equal energy"); a.text(2.1, 7.6, "periodic", ha="left"); a.text(3.4, 9.2, "optimal (oracle)", ha="left")
P = J("phase4/probe_nf")["rows"]; pol = [("passive", SEC, "passive", "s"), ("periodic", AQUA, "periodic, safe", "D"), ("symmetric", ORANGE, "symmetric", "^"), ("adhoc", YELL, "towards the fold", "v"), ("safe", BLUE, "SAFE-PROBE-OED", "o")]
for p_, col, lab, mk in pol:
    rr = [r for r in P if r["policy"] == p_]; b.plot([r["energy_budget"] for r in rr if r["kappa_err"] is not None], [r["kappa_err"] for r in rr if r["kappa_err"] is not None], marker=mk, color=col, ms=5, mec="white", mew=.8, label=lab); c.plot([r["energy_budget"] for r in rr], [100 * r["escaped"] / r["n"] for r in rr], marker=mk, color=col, ms=5, mec="white", mew=.8, clip_on=False)
b.set(xscale="log", ylim=(0, .42), xlabel="probe energy $E$", title=r"(b) error of $\hat\kappa(T)$"); c.set(xscale="log", ylim=(0, 100), xlabel="probe energy $E$", title="(c) premature tipping, %"); f.legend(*b.get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(.5, -.06), columnspacing=1.2, handlelength=1.6); f.tight_layout(w_pad=1.2, rect=(0, .05, 1, 1)); save(f, "probes")

# 5. baseline
f, (a, b) = plt.subplots(1, 2, figsize=(6.7, 2.55))
for p_, col, lab, y in (("deterministic", ORANGE, "deterministic", .672), ("randomised", BLUE, "randomised on/off, safe", .27)): rr = [r for r in ba if r["policy"] == p_]; a.plot([r["A"] for r in rr], [r["error_sum"] for r in rr], "-o", color=col, ms=5.5, mec="white", mew=1); a.text(5.9 if p_[0] == "d" else 3.1, y, lab, ha="right")
a.set(ylim=(0, .8), xlabel=r"probe amplitude $A/\sigma$", title="(a) free baseline: sum of error probabilities")
D = J("phase1/exp1d")["price"]; d = [r["baseline_dim"] for r in D]
for key, col, lab, B_, y in (("price_energy", BLUE, "energy budget", 2, 1.45), ("price_amplitude", ORANGE, "amplitude budget", 4, 3.35)): b.plot(d, [r[key] for r in D], "-o", color=col, ms=5, mec="white", mew=1); b.axhline(B_, color=SEC, lw=1.1, ls=(0, (5, 3))); b.text(13, y, lab, ha="right"); b.text(.1 if B_ == 4 else 13, B_ + .08, f"bound {B_}", color=SEC, ha="left" if B_ == 4 else "right")
b.set(ylim=(.8, 4.5), xlabel="dimension of the unknown baseline", title="(b) price of safety"); f.tight_layout(w_pad=2); save(f, "baseline"); print("figures ok")
