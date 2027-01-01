"""Reproduce the two induced trees, independent surveys and passive reply counts."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
M = run_path(str(HERE.parent / "mixed_native.py"))
LAB = M["LAB"]


def serial(parent, sites, reverse):
    # As in mixed_native.serial, retain every recorded grant position at 7.
    size = R["Q"] + 3
    b = LAB["reserve"](parent, {7: size})
    start = parent.credit + parent.debit
    positions = []
    for _ in range(size):
        version = int(b.credit[7] + b.debit[7])
        LAB["advance_reserved"](b, {7: 1}, reverse=reverse)
        assert b.settled and b.funding_log[7, version] == (1,)
        assert all(b.stock[u] == 1 for u in sites)
        positions.append(version - int(start[7]))
    assert not b.remaining and b.stock[640] - parent.stock[640] == size
    return [positions, [b.words(u)[start[u] :].tobytes().hex() for u in sites]]


def capture():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == R["PLAN"]
    cases = list(R["cases"]())
    rows = json.loads(M["E"]["acquire"](cases))
    out = []
    for row, case in zip(rows, cases, strict=True):
        sites = case[-1]
        parent = M["settled"](row, case)
        surveys = []
        for q in (R["Q"], R["Q"] - 1):
            for h in R["CORE"]:
                words = M["buy"](parent, sites, h, q, False)
                assert words == M["buy"](parent, sites, h, q, True)
                surveys.append([q, h, words])
        signal = serial(parent, sites, False)
        assert signal == serial(parent, sites, True)
        out.append([row, surveys, signal])
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive once.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(
        len(json.loads(raw)),
        "native comparisons, both traversals",
        sha256(raw).hexdigest(),
    )
