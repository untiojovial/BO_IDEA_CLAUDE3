"""freeze.py write | freeze.py check : SHA-256 of the protocol and of all code the confirmatory campaign executes."""
import sys, json, hashlib, pathlib
R = pathlib.Path(__file__).parents[2]; F = R / "results/phase4/FREEZE.json"
files = ["docs/PROTOCOL_EXPERIMENTS.md", "results/arb_certificates.json", "uv.lock", "experiments/common.py"] + [f"experiments/phase4/{x}.py" for x in ("confirmatory", "climate", "masks", "analyse")] + [f"src/tippingoed/{x}.py" for x in ("safeprobe", "testbeds", "mask", "horizon", "explicit")]
h = {f: hashlib.sha256((R / f).read_bytes()).hexdigest() for f in files}
if sys.argv[1] == "write": assert not F.exists(), "already frozen"; F.parent.mkdir(parents=True, exist_ok=True); F.write_text(json.dumps(h, indent=1) + "\n"); print("frozen", len(h))
else: old = json.loads(F.read_text()); bad = [f for f in h if h[f] != old.get(f)]; print("FREEZE OK" if not bad else f"CHANGED: {bad}"); sys.exit(bool(bad))
