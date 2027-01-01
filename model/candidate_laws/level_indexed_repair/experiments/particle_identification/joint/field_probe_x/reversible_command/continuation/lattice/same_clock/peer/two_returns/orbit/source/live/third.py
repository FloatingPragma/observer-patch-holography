"""Move the grant once more, keeping the registration, stocks and openings."""

from gzip import compress, decompress
from pathlib import Path
from hashlib import sha256
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "acquire.py"))
F = M["F"]


def additional():
    base, ids, _ = F["OPT"]["DRIVE"]["mount"](5, 1, "flight", "V-first")
    original = json.loads(decompress((HERE / "shift.json.gz").read_bytes()))
    for sites, q, g, chart, runs in original:
        f, u = sites[5], sites[0 if q else 2]
        a, lookup = F["REG"]["register"](base, ids, readers=(u, f))
        run, c = M["release"](a, lookup, sites, q, g + 2, False)
        assert c == chart
        assert (run, c) == M["release"](a, lookup, sites, q, g + 2, True)
        run["marks"].reverse()  # store F first, then U
        yield run


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record creates a new archive.")
    path = HERE / "third.json.gz"
    raw = json.dumps(list(additional()), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
