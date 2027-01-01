"""Reproduce the one-at-a-time experiment with two traversal orders."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE.parent / "acquire.py"))
R, M, LAB = H["R"], H["M"], H["LAB"]
PLAN = "e2ed36ba7fe8eda295b68b4d1552183cb5d00bf8b5d4e584936b49e616c8c100"


def probe(parent, sites, rev):
    b = LAB["reserve"](parent, {0: 144})
    cut = parent.credit + parent.debit
    points = []
    for _ in range(144):
        i = int(b.credit[0] + b.debit[0])
        LAB["advance_reserved"](b, {0: 1}, reverse=rev)
        assert b.settled and b.funding_log[0, i] == (1,)
        assert all(b.stock[u] == 1 for u in sites)
        points.append(i - int(cut[0]))
    assert not b.remaining and b.stock[640] - parent.stock[640] == 144
    return [points, [b.words(u)[cut[u] :].tobytes().hex() for u in sites]]


def capture():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    cases = [
        (s, r, k, R["BASE"] + extra)
        for s, r in ((1477, False), (1901, False), (1901, True))
        for k, extra in R["EXTRA"].items()
    ]
    rows = json.loads(M["E"]["acquire"](cases))
    out = []
    for case, row in zip(cases, rows, strict=True):
        sites = case[-1]
        parent = M["settled"](row, case)
        test = probe(parent, sites, False)
        assert test == probe(parent, sites, True)
        future = None
        if case[0] == 1901:
            future = H["serial"](parent, sites, False)
            assert future == H["serial"](parent, sites, True)
        out.append([row, test, future])
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record saves the first acquisition.")
    raw = capture()
    archive = HERE / "probe.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(archive.read_bytes())
    print("Six paired trials and two traversals", sha256(raw).hexdigest())
