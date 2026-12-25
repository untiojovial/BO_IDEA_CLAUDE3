"""Download the raw SST fields and check them.  Usage: uv run --with netCDF4 python experiments/phase5/fetch.py <dir>   (about 0.9 GB unpacked)
Every ERSSTv5 file is compared in size with the server listing: truncated downloads once produced a wrong result (docs/ERRATA_AND_KILLS.md)."""
import sys, re, gzip, shutil, pathlib, urllib.request as U
from concurrent.futures import ThreadPoolExecutor
HAD = "https://www.metoffice.gov.uk/hadobs/hadisst/data/HadISST_sst.nc.gz"; ER = "https://www.ncei.noaa.gov/pub/data/cmb/ersst/v5/netcdf/"; LAST = 202611


def get(url, path, size, tries=3):
    for k in range(tries):
        try:
            with U.urlopen(url, timeout=60) as r, open(path, "wb") as f: shutil.copyfileobj(r, f)
        except OSError as e: print("retry", path.name, e)
        if path.exists() and path.stat().st_size == size: return 1
    raise SystemExit(f"{path.name}: size differs from the server after {tries} attempts")


if __name__ == "__main__":
    D = pathlib.Path(sys.argv[1]); (D / "er").mkdir(parents=True, exist_ok=True)
    with U.urlopen(ER, timeout=60) as r: idx = r.read().decode()
    want = {a: int(b) for a, b in re.findall(r'ersst\.v5\.(\d{6})\.nc</a></td>\s*<td align="right">[^<]*</td>\s*<td align="right">(\d+)</td>', idx) if 187001 <= int(a) <= LAST}
    todo = [a for a, b in want.items() if not (p := D / "er" / f"{a}.nc").exists() or p.stat().st_size != b]
    with ThreadPoolExecutor(4) as ex: list(ex.map(lambda a: get(f"{ER}ersst.v5.{a}.nc", D / "er" / f"{a}.nc", want[a]), todo))
    with U.urlopen(U.Request(HAD, method="HEAD"), timeout=60) as r: n = int(r.headers["Content-Length"])
    z = D / "had.nc.gz"
    if not z.exists() or z.stat().st_size != n: get(HAD, z, n); (D / "had.nc").unlink(missing_ok=True)
    if not (D / "had.nc").exists():
        with gzip.open(z) as a, open(D / "had.nc", "wb") as b: shutil.copyfileobj(a, b)
    print(f"ERSSTv5: {len(want)} files, {len(todo)} downloaded now; HadISST1: {n} bytes; all sizes match the server")
