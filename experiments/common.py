import json, pathlib, time
ROOT = pathlib.Path(__file__).resolve().parents[1]
def save(name, obj, sub="phase1"):
    p = ROOT / "results" / sub / f"{name}.json"; p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(obj, indent=1, default=float) + "\n"); print("->", p.relative_to(ROOT))
