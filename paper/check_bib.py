"""Every DOI in references.bib exists and its registered title, year and first author match the entry (OpenAlex; needs network).
It checks the metadata only: what was read in the original is recorded in docs/PRIORITY_AUDIT.md and SUBMISSION_CHECKLIST.md."""
import re, json, pathlib, unicodedata, difflib, urllib.request, urllib.parse
from concurrent.futures import ThreadPoolExecutor
T = (pathlib.Path(__file__).parent / "references.bib").read_text(); TEX = {r"\ss": "ss", r"\o": "o", r"\l": "l", r"\i": "i", r"\ae": "ae"}


def norm(s):
    for a, b in TEX.items(): s = re.sub(re.escape(a) + r"(?![A-Za-z])", b, s)
    s = re.sub(r"<[^>]+>|\\[A-Za-z]+(?![A-Za-z])|\\.|[{}$]", "", s).replace("ß", "ss").replace("ø", "o"); return re.sub(r"[^a-z0-9]+", " ", unicodedata.normalize("NFKD", s).encode("ascii", "ignore").decode().lower()).strip()


def field(e, k):
    m = re.search(rf"\b{k}\s*=\s*\{{", e)
    if not m: return ""
    d, i = 1, m.end()
    while d: d += {"{": 1, "}": -1}.get(e[i], 0); i += 1
    return e[m.end():i - 1]


def check(e):
    key = re.match(r"\w+\{([^,]+)", e)[1]; doi = field(e, "doi")
    if not doi: return key, "no DOI", ""
    for _ in range(3):
        try: w = json.load(urllib.request.urlopen(urllib.request.Request("https://api.openalex.org/works/doi:" + urllib.parse.quote(doi.replace("\\", ""), safe="/"), headers={"User-Agent": "bibcheck/1.0"}), timeout=20)); break
        except OSError as x: w = {"err": str(x)}
    if "err" in w: return key, "NOT FOUND", w["err"]
    a, b = norm(field(e, "title")), norm(w["title"] or ""); sim = difflib.SequenceMatcher(None, a, b).ratio(); first = norm(re.split(r"\s+and\s+", field(e, "author"))[0].split(",")[0]); reg = " ".join(norm(x["author"]["display_name"]) for x in w["authorships"]); bad = []
    if sim < .8 and not (b and (a.startswith(b) or b.startswith(a))): bad.append(f"title: {w['title']}")
    if abs(int(field(e, "year")) - (w["publication_year"] or 0)) > 1: bad.append(f"year: {w['publication_year']}")
    if first.split()[-1] not in reg: bad.append(f"first author: {reg[:60]}")
    return key, "CHECK" if bad else "ok", "; ".join(bad)


if __name__ == "__main__":
    with ThreadPoolExecutor(6) as ex: R = list(ex.map(check, [x for x in re.split(r"^@", T, flags=re.M)[1:]]))
    for k, s, d in R:
        if s != "ok": print(f"{s:9s} {k}  {d}")
    print(f"{len(R)} entries, {sum(s == 'ok' for _, s, _ in R)} match, {sum(s == 'no DOI' for _, s, _ in R)} without DOI")
