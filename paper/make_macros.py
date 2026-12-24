"""Every number of the manuscript: results/*.json -> paper/generated/*.tex.  Imported by check_numbers.py."""
import sys, json, math, pathlib
R = pathlib.Path(__file__).resolve().parents[1]; OUT = R / "paper/generated"; J = lambda p: json.load(open(R / "results" / f"{p}.json"))


def fx(v, d): return f"{v:.{d}f}"
def sci(v, d=2):
    if 1e-3 <= abs(v) < 1e4: return f"{v:.{max(0, d - math.floor(math.log10(abs(v))))}f}"
    e = math.floor(math.log10(abs(v))); return rf"{v / 10 ** e:.{d}f}\times 10^{{{e}}}"
def trunc(v, d): return f"{math.floor(v * 10 ** d) / 10 ** d:.{d}f}"
def ceil_(v, s):                                        # round up / down to s significant digits: keeps a certified bound a bound
    q = 10 ** (math.floor(math.log10(v)) - s + 1); return math.ceil(v / q) * q
def big(v, s=3): q = 10 ** (math.floor(math.log10(v)) - s + 1); w = math.floor(v / q) * q; return f"{int(w):,}".replace(",", r"\,") if w >= 100 else f"{w:.1f}"


def build():
    A, C, M, B, D, S, L = J("arb_certificates"), J("phase4/climate"), J("phase4/masks"), J("phase4/baseline")["rows"], J("phase4/decisions"), J("phase4/supplement")["rows"], J("lean_status")
    P = {c: J(f"phase4/probe_{c}") for c in ("nf", "wc", "volt")}; E1 = J("phase1/exp1d")["price"]; CR = J("phase2/check_randomised")["rows"]; m = {}; mid = lambda k: A[k]["mid"]
    # certified constants
    m.update(Gfive=trunc(mid("Gamma_5_3"), 6), Wzero=trunc(mid("surrogate_ceiling_w0"), 6), Vzero=trunc(mid("fold_variance_V0"), 6), SurRatio=trunc(mid("surrogate_over_true"), 4), SurPct=fx(100 * (mid("surrogate_over_true") - 1), 0), LogC=trunc(mid("log_law_C"), 6),
             EpsKr=trunc(mid("kramers_eps_min"), 4), Cone=trunc(mid("C1"), 5), JA=fx(mid("J_A_0"), 6), JArad=sci(ceil_(A["J_A_0"]["rad"], 2), 1), Zstar=fx(A["z_star"]["lower"], 4), ZstarLo=f"{A['z_star']['lower']:.5f}", ZstarHi=f"{A['z_star']['upper']:.5f}", SurCan=fx(C["h12"][0]["surrogate"], 4), AiryCan=fx(C["h12"][0]["airy"], 4))
    pl = {r["m"]: r for r in A["plateau_table"]}
    m.update(NreqLow=fx(pl[.05]["N_required"]["mid"], 0), NreqTen=big(pl[.1]["N_required"]["lower"]), NreqTwenty=big(pl[.2]["N_required"]["lower"], 2), NreqThirty=big(pl[.3]["N_required"]["lower"], 2), NreqForty=sci(pl[.4]["N_required"]["lower"], 1))
    # climate
    h = C["h11"]; r = {q["m"]: q for q in h["rows"]}; z = C["k_per_year"] * h["H"]
    m.update(ClimH=fx(h["H"], 0), ClimK=fx(C["k_per_year"], 2), ClimEps=fx(C["eps"], 2), ClimZ=fx(z, 1), ClimN=fx(2 * z ** 1.5, 0), ClimTS=fx(C["time_scale_years"], 2), ClimCover=fx(100 * h["cover_linear"], 1), ClimBounded=fx(100 * h["band_bounded"], 0), ClimLen=fx(h["band_median_length"], 0), ClimPaths=str(h["n"]), ClimEsc=str(h["escaped"]),
             HonLow=fx(r[.1]["honest_length_min"], 1), HonMid=fx(r[.25]["honest_length_min"], 1), HonHigh=fx(r[.4]["honest_length_min"], 0), HonHalf=fx(r[.5]["honest_length_min"], 0), ClimSkill=fx(A["z_star"]["lower"] / C["k_per_year"], 1))
    d = {q["hypothesis"]: q["detail"] for q in D}
    m.update(AiryDev=fx(100 * d["C1"]["max_dev_airy"], 1), SurDev=fx(100 * d["C1"]["min_dev_surrogate"], 0), HypTotal=str(len(D)), HypHold=str(sum(q["holds"] for q in D)))
    for k, q in zip(("Ten", "Twenty", "Thirty"), C["h13"]): m["LR" + k], m["LRb" + k] = fx(q["error_sum"], 3), trunc(q["bound_Pinsker"], 3)
    # masks
    lo, hi = M["low"], M["high"]; pc = lambda v: fx(100 * v, 0)
    m.update(MaskVarMay=pc(lo["variance_trend"]["alarm_may"]), MaskVarTwin=pc(lo["variance_trend"]["alarm_twin"]), MaskVarAUC=fx(lo["variance_trend"]["auc_may_vs_twin"], 2), MaskAcAUC=fx(lo["ac1_trend"]["auc_may_vs_twin"], 2), MaskAcLast=fx(lo["ac1_last"]["auc_may_vs_twin"], 2), MaskPass=fx(lo["LR_passive"]["auc"], 2), MaskPassKL=fx(lo["LR_passive"]["KL_may"], 2),
             MaskPassErr=fx(lo["LR_passive"]["errors"], 2), MaskSmall=fx(lo["LR_active"]["auc"], 2), MaskAct=trunc(hi["LR_active"]["auc"], 4), MaskActKL=fx(hi["LR_active"]["KL_may"], 1), MaskActErr=fx(hi["LR_active"]["errors"], 3), MaskGrowth=fx(lo["growth"], 1), MaskRatio=fx(lo["variance_ratio_end"], 2), MaskN=str(lo["n"]), MaskKo=fx(lo["kappa0"], 2), MaskKT=fx(lo["kappaT"], 2), MaskLam=fx(lo["lam"], 2))
    # free baseline
    g = {(q["policy"], q["A"]): q for q in B}; m.update(BaseDet=fx(g["deterministic", 6.]["error_sum"], 3), BaseRnd=fx(g["randomised", 6.]["error_sum"], 3), BaseRndMid=fx(g["randomised", 3.]["error_sum"], 3), BaseKLdet=fx(g["deterministic", 0.]["KL"], 2), BaseKLrnd=fx(g["randomised", 6.]["KL"], 2))
    c = {(q["policy"], q["A"]): q for q in CR}; m.update(RndSignKL=fx(c["random sign", 6.]["KL_mc"], 1), RndSignErr=fx(c["random sign", 6.]["sum_of_errors"], 3), FbKL=fx(c["destabilising feedback", 6.]["KL_mc"], 2)); m.update(PriceE=fx(max(q["price_energy"] for q in E1), 2), PriceA=fx(max(q["price_amplitude"] for q in E1), 2), PriceDim=str(max(q["baseline_dim"] for q in E1)))
    # probes
    cell = lambda c, E, p: next(q for q in P[c]["rows"] if q["energy_budget"] == E and q["policy"] == p); Em = {c: max(q["energy_budget"] for q in P[c]["rows"]) for c in P}
    allc = [(c, E) for c in P for E in sorted({q["energy_budget"] for q in P[c]["rows"]})]; red = [1 - cell(c, E, "safe")["kappa_err"] / cell(c, E, "periodic")["kappa_err"] for c, E in allc]
    m.update(Cells=str(len(allc)), PathsCell=str(P["nf"]["n"]), RedMin=fx(100 * min(red), 0), RedMed=fx(100 * sorted(red)[len(red) // 2], 0), RedMax=fx(100 * max(red), 0), SafeEsc=str(sum(cell(c, E, "safe")["escaped"] for c, E in allc)), PassEsc=str(sum(cell(c, E, "passive")["escaped"] for c, E in allc)),
             AdhocMid=str(cell("nf", 360., "adhoc")["escaped"]), AdhocMax=str(cell("nf", 640., "adhoc")["escaped"]), SymMax=str(cell("nf", 640., "symmetric")["escaped"]), RatNF=fx(d["N4"]["nf"][0] / d["N4"]["nf"][1], 1), RatVolt=fx(d["N4"]["volt"][0] / d["N4"]["volt"][1], 1), RatMax=fx(max(cell("nf", 640., "safe")["kappa_err"] / cell("nf", 640., "symmetric")["kappa_err"], d["N4"]["nf"][0] / d["N4"]["nf"][1]), 1),
             CertSafe=pc(cell("nf", 640., "safe")["cert_alarm"]), CertSym=pc(cell("nf", 640., "symmetric")["cert_alarm"]), AntSafe=fx(cell("nf", 640., "safe")["anticipation"], 1), AntPass=fx(cell("nf", 640., "passive")["anticipation"], 1), VioMax=fx(100 * max(q["cert_violation"] or 0 for c in ("nf", "volt") for q in P[c]["rows"]), 1), WcTc=fx(cell("wc", 8., "safe")["tc_err"], 0), WcTcPass=fx(cell("wc", 8., "passive")["tc_err"], 0))
    s = {(q["testbed"], q["policy"]): q for q in S}; m.update(SupN=str(S[0]["n"]), SupSafe=str(s["nf", "safe"]["escaped"]), SupPass=str(s["nf", "passive"]["escaped"]), SupPer=str(s["nf", "periodic"]["escaped"]), SupSym=str(s["nf", "symmetric"]["escaped"]), SupAd=str(s["nf", "adhoc"]["escaped"]), SupBad=str(sum(s[c, p]["earlier_than_passive"] for c in ("nf", "wc") for p in ("safe", "periodic"))), LeanN=str(L["theorems"]))
    # model parameters, read from the frozen code
    sys.path[:0] = [str(R / "experiments"), str(R / "experiments/phase4"), str(R / "src")]
    import confirmatory as F, climate as K, masks as Q; g_ = lambda v: f"{v:g}"; nf, wc, vo = (F.CELLS[c][0]() for c in ("nf", "wc", "volt"))
    m.update(NfSig=g_(nf.sigma), NfNu=g_(nf.nu), NfTc=g_(nf.tc), NfB=g_(nf.b), NfT=g_(F.CELLS["nf"][1]), NfU=g_(F.CELLS["nf"][2]), VoX=g_(vo.par[1]), VoTau=g_(vo.par[2]), VoQ=g_(vo.par[3]), VoQd=g_(vo.par[4]), VoSig=g_(vo.sigma), VoT=g_(F.CELLS["volt"][1]), WcSig=g_(wc.sigma), WcEE=g_(wc.wee), WcEI=g_(wc.wei), WcIE=g_(wc.wie), WcII=g_(wc.wii), WcTe=g_(wc.the), WcTi=g_(wc.thi), WcTau=g_(wc.taui),
             MayK=g_(Q.K_), MaySig=g_(Q.SIG), MayT=g_(Q.T), MayLo=g_(Q.C0 / Q.CF), MayHi=g_(Q.C1 / Q.CF), CesMu=g_(K.MU2), CesDp=g_(K.DP), CesTau=g_(K.TAUR), CesT=g_(K.T0), CesNow=g_(K.TNOW), CesAL=g_(K.AL0), Seed=str(P["nf"]["seed0"]))
    # real index (exploratory)
    RI = J("phase5/real_index"); Q_ = RI["rows"]; sg = [q for q in Q_ if q["p_value"] < .05]; by = {q["config"]: q for q in Q_}; end = lambda ds, lat: 1870 + RI["months"][ds] / 12 if lat else 2021.
    sh = lambda ds: end(ds, 1) + by[f"{ds}, -2xGM, 1924-latest, df 5"]["H"] - end(ds, 0) - by[f"{ds}, -2xGM, 1924-2020, df 5"]["H"]; nq = pl[.1]["N_required"]["lower"]
    m.update(RealRows=str(len(Q_)), RealSig=str(len(sg)), RealNmax=fx(max(q["N"] for q in sg), 0), RealNover=str(sum(q["N_ci"][1] is None or q["N_ci"][1] > nq for q in sg)), RealHmax=fx(max(q["H"] for q in sg), 0), RealHciMin=fx(min(q["H_ci"][1] for q in sg), 0), RealHciMax=fx(max(q["H_ci"][1] for q in sg), 0), RealShiftHad=fx(sh("had"), 0), RealShiftEr=fx(sh("er"), 0), RealBoot=str(RI["bootstrap"]), RealP=fx(max(q["p_value"] for q in sg), 2), RealPns=fx(max(q["p_value"] for q in Q_), 2), RealAcf=fx(max(abs(v) for q in Q_ for v in q["innovation_acf"]), 2))
    def lo_(v, d): return r"\infty" if v is None else (f"<{10 ** -d:.{d}f}" if d and v < 10 ** -d else ("<1" if not d and v < 1 else f"{v:.{d}f}"))
    t5 = ""
    for q in Q_:
        ds, gm, per, df = [x.strip() for x in q["config"].split(",")]; t5 += f"{dict(had='HadISST1', er='ERSSTv5')[ds]} & ${gm[1]}$ & {per.replace('-', '--')} & ${df[3:]}$ & ${q['kappa0']:.1f}$ & ${lo_(q['kappaT'], 1)}$ & ${lo_(q['H'], 0)}$ & $[{lo_(q['H_ci'][0], 0)},\\,{lo_(q['H_ci'][1], 0)}]$ & ${lo_(q['N'], 0)}$ & ${'<0.01' if q['p_value'] < .01 else fx(q['p_value'], 2)}$ " + r"\\" + "\n"
    mac = "% generated by paper/make_macros.py -- do not edit\n" + "".join(rf"\newcommand{{\{k}}}{{{v}}}" + "\n" for k, v in sorted(m.items()))
    # tables
    t1 = "".join(rf"${q['m']}$ & ${q['e']}$ & ${q['t1']}$ & ${sci(ceil_(q['Phi']['upper'], 4), 3)}$ & ${big(q['N_required']['lower'], 3) if q['m'] < .35 else sci(q['N_required']['lower'], 2)}$ \\" + "\n" for q in A["plateau_table"])
    t2 = "".join(rf"${q['m']}$ & ${q['H_minus'] / h['H']:.3f}$ & ${q['H_plus'] / h['H']:.3f}$ & ${q['H_minus']:.1f}$ & ${q['H_plus']:.1f}$ & ${q['honest_length_min']:.1f}$ \\" + "\n" for q in h["rows"])
    nm = dict(nf="Normal form", wc="Neural mass", volt="Grid voltage"); pn = ("passive", "periodic", "safe", "symmetric", "adhoc"); t3 = ""
    for c in ("nf", "wc", "volt"):
        Es = sorted({q["energy_budget"] for q in P[c]["rows"]})
        for i, E in enumerate(Es):
            v = [cell(c, E, p) for p in pn]; t3 += f"{nm[c] if i == 0 else ''} & ${E:g}$ & " + " & ".join("--" if q["kappa_err"] is None else f"${q['kappa_err']:.3f}$" for q in v) + " & " + " & ".join(f"${q['escaped']}$" for q in (v[2], v[3], v[4])) + f" & ${v[0]['anticipation']:.1f}$ & ${v[2]['anticipation']:.1f}$" + r" \\" + "\n"
        t3 += r"\addlinespace" + "\n" if c != "volt" else ""
    text = dict(C1="Variance at the fold is the Airy value, not the surrogate one", C2="The certified plateau is as undetectable as the bound says", C3="Parametric band: valid for the linear ramp, asserts a finite date", N1="Safe design beats safe periodic pulses on $\\kappa(T)$", N2="Safe policies add no escapes", N3="Pushing towards the fold causes escapes", N4="\\emph{Against us}: symmetric probing is more informative at high energy", N5="Safe design warns at least as early as passive", N6="Confidence sequence respects $\\alpha$", M1="Variance trend cannot tell the fold from its mask", M2="Kalman--Bucy innovations can", M3="A safe probe breaks the mask", B1="Free baseline: deterministic probes useless, randomised ones not")
    val = dict(C1=rf"max.\ deviation {m['AiryDev']}\% / min.\ {m['SurDev']}\%", C2=f"${m['LRTen']},{m['LRTwenty']},{m['LRThirty']}$ vs ${m['LRbTen']},{m['LRbTwenty']},{m['LRbThirty']}$", C3=rf"coverage {m['ClimCover']}\%; {m['ClimBounded']}\% bounded", N1=f"{d['N1']['wins']}/{d['N1']['cells']} cells", N2=f"{d['N2']['cells_ok']}/{d['N2']['cells']} cells", N3=rf"{pc(d['N3']['adhoc'])}\% ad hoc, {fx(100 * d['N3']['symmetric'], 1)}\% symmetric", N4=f"error ratio ${m['RatNF']}$, ${m['RatVolt']}$", N5=f"{d['N5']['wins']}/{d['N5']['cells']} cells", N6=rf"max.\ {m['VioMax']}\%", M1=f"AUC ${m['MaskVarAUC']}$", M2=f"AUC ${m['MaskPass']}$", M3=f"AUC ${m['MaskAct']}$", B1=f"errors ${m['BaseDet']}$ vs ${m['BaseRnd']}$")
    t4 = "".join(f"{q['hypothesis']} & {text[q['hypothesis']]} & {val[q['hypothesis']]} & {'holds' if q['holds'] else 'FAILS'} " + r"\\" + "\n" for q in D)
    return {"macros.tex": mac, "tab_plateau.tex": t1, "tab_climate.tex": t2, "tab_probe.tex": t3, "tab_hyp.tex": t4, "tab_real.tex": t5}


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True); [(OUT / k).write_text(v) for k, v in build().items()]; print("ok")
