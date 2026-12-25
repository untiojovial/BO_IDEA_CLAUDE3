"""Consistency gate for the manuscript.  Fails (exit 1) if a number, citation, reference or Lean name is not backed by its source."""
import re, sys, subprocess, pathlib, json
sys.path.insert(0, str(pathlib.Path(__file__).parent)); import make_macros as MM
P = pathlib.Path(__file__).parent; R = P.parent; tex = (P / "main.tex").read_text(); bad = []
def need(ok, msg): print(("ok   " if ok else "FAIL ") + msg); bad.extend([] if ok else [msg])
new = MM.build()                                                           # 1. generated files equal a fresh build from results/*.json
for k, v in new.items(): need((P / "generated" / k).read_text() == v, f"generated/{k} matches results/")
defs = set(re.findall(r"\\newcommand\{\\(\w+)\}", new["macros.tex"])); body = tex[tex.index(r"\begin{document}"):]
used = {m for m in re.findall(r"\\([A-Za-z]+)", tex) if m in defs}; print("     macros:", len(defs), "defined,", len(used), "used in the text")
clean = re.sub(r"%.*|\\(cite\w*|ref|eqref|label|includegraphics|tabinput|bibliography\w*)(\[[^]]*\])*\{[^}]*\}", " ", body)
dec = re.findall(r"(?<![\w.])\d+\.\d+", clean); need(not dec, f"no hand-typed decimal number in the text {dec}")   # 2.
big = [x for x in re.findall(r"(?<![\w.\\{/^])\d{3,}(?!\w)", clean) if x not in ("256", "1870", "2003", "2020", "2026")]; need(not big, f"no hand-typed integer above 99 {big}")
bib = set(re.findall(r"@\w+\{(\w+),", (P / "references.bib").read_text())); cites = {c.strip() for g in re.findall(r"\\cite\w*(?:\[[^]]*\])*\{([^}]*)\}", tex) for c in g.split(",")}
need(cites == bib, f"citations = bibliography; missing {cites - bib}, unused {bib - cites}")                       # 3.
lab, ref = set(re.findall(r"\\label\{([^}]*)\}", tex)), set(re.findall(r"\\(?:eq)?ref\{([^}]*)\}", tex)); need(ref <= lab, f"all references resolve {ref - lab}")
src = "".join(f.read_text() for f in (R / "lean/TippingOED").glob("*.lean")); names = {n.replace(r"\_", "_") for n in re.findall(r"\\texttt\{([^}]*)\}", tex[tex.index(r"\label{tab:lean}"):tex.index(r"\label{app:sim}")])}
miss = [n for n in names if not re.search(rf"theorem {re.escape(n)}\b", src)]; need(not miss, f"{len(names)} Lean names exist in the sources {miss}")        # 4.
need(not re.search(r"\bsorry\b|^axiom\b", re.sub(r"/-.*?-/|--.*", "", src, flags=re.S), re.M), "no sorry / axiom in the Lean sources")
ab = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)[1]; ab = re.sub(r"\\Cells|\\SurPct", "13", ab); w = len(re.sub(r"\\[A-Za-z]+|[{}~$\\]", " ", ab).split()); need(w <= 250, f"abstract has {w} words (max 250)")   # 5.
if (P / "main.log").exists():
    log = (P / "main.log").read_text(errors="ignore"); n = int(re.search(r"Output written on main\.pdf \((\d+) pages", log)[1]); need(24 <= n <= 34, f"{n} pages (24-34)")
    need(not re.search(r"undefined references|Citation .* undefined|multiply defined", log), "no undefined references in the log")
    ov = [float(x) for x in re.findall(r"Overfull \\hbox \(([\d.]+)pt", log)]; need(max(ov, default=0) < 5, f"overfull boxes {ov}")
fz = subprocess.run([sys.executable, str(R / "experiments/phase4/freeze.py"), "check"], capture_output=True, text=True); need("FREEZE OK" in fz.stdout, "frozen protocol untouched")   # 6.
fig = [f for f in re.findall(r"\\includegraphics\[[^]]*\]\{([^}]*)\}", tex) if not (P / "figures" / f).exists()]; need(not fig, "all figures exist")
print("CHECK_NUMBERS", "FAILED" if bad else "OK"); sys.exit(bool(bad))
