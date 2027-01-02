"""Run one arm ordering without a forced timing tie on each complete sphere."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
LIMITS = run_path(str(HERE / "limits.py"))


def capture(level):
    a, _, _ = LAB["mount"](level, False)
    near = {u: a.near[u].tolist() for u in range(a.sink) if a.active[u]}
    design, _ = LIMITS["control"](near, a.sink)
    for u, (door, row) in design.items():
        a.hand[u] = door
        a.priority[u, :len(row)] = row
    bank, sites = LAB["LAB"]["settle"](a)
    return [level, a.sources, a.sink, bank.fingerprint(), sites]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    data = [capture(n) for n in (0, 1)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "order.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(file.read_bytes())
    print(len(raw), file.stat().st_size, sha256(raw).hexdigest())
