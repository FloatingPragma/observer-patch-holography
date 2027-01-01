"""Capture two services of the reference law at the same cleared opening."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
M = run_path(str(HERE.parents[1] / "mixed_native.py"))
LAB = M["LAB"]


def serial(parent, sites, reverse):
    n = R["Q"]
    b = LAB["reserve"](parent, {7: n})
    cut = parent.credit + parent.debit
    marks = []
    for _ in range(n):
        i = int(b.credit[7] + b.debit[7])
        LAB["advance_reserved"](b, {7: 1}, reverse=reverse)
        assert b.settled and b.funding_log[7, i] == (1,)
        assert all(b.stock[u] == 1 for u in sites)
        marks.append(i - int(cut[7]))
    assert not b.remaining and b.stock[640] - parent.stock[640] == n
    return [marks, [b.words(u)[cut[u] :].tobytes().hex() for u in sites]]


def capture():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == R["PLAN"]
    cases = [(1477, False, k, R["BASE"] + v) for k, v in R["EXTRA"].items()]
    rows = json.loads(M["E"]["acquire"](cases))
    out = []
    for case, row in zip(cases, rows, strict=True):
        sites = case[-1]
        b = M["settled"](row, case)
        survey = M["buy"](b, sites, 0, R["Q"], False)
        assert survey == M["buy"](b, sites, 0, R["Q"], True)
        trial = serial(b, sites, False)
        assert trial == serial(b, sites, True)
        out.append([row, survey, trial])
    return json.dumps(out, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture()
    archive = HERE / "books.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert sha256(raw).hexdigest() == R["DIGEST"]
    assert raw == decompress(archive.read_bytes())
    print("Both apertures and both traversals", sha256(raw).hexdigest())
