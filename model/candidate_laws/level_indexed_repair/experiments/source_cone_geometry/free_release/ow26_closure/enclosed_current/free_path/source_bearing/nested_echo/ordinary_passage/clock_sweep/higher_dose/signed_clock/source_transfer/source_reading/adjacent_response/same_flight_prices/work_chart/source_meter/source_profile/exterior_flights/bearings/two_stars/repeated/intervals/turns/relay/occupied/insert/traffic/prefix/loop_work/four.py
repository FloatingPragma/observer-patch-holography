"""Buy at U52. Change 7's funding five direct replies later."""
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
BASE, LAB, step = A["BASE"], A["LAB"], A["step"]
SIX = (16, 33, 7, 18, 35, 52)


def panel(cut, rest, src, rev, late):
    books = {}
    initial = int(cut.credit[16]+cut.debit[16])
    seen = int((cut.words(16) == 5).sum())
    for u in (None, *SIX):
        buy = {} if u is None else {u: 4}
        b = LAB["A"]["reserve"](cut, {**buy, 7: buy.get(7, 0)+late})
        step(b, {**rest, **buy}, limit=2, reverse=rev)
        while int((b.words(16) == 5).sum()) < seen+5:
            assert not b.settled
            step(b, limit=1, reverse=rev)
        assert int((b.words(16) == 5).sum()) == seen+5 and b.words(16)[-1] == 5
        trigger = b.words(16)[initial:].tobytes().hex()
        if u is None:
            before = {str(v): b.words(v)[int(src.credit[v]+src.debit[v]):].tobytes().hex()
                      for v in SIX}
        step(b, {7: late}, reverse=rev)
        assert b.settled and not b.remaining
        words = {str(v): b.words(v)[int(cut.credit[v]+cut.debit[v]):].tobytes().hex()
                 for v in SIX}
        books[str(u)] = dict(words=words, trigger=trigger)
    return dict(books=books, before=before)


def capture():
    scans = {False: {}, True: {}}
    for a, rev, name, src, _ in BASE["S"]["sources"]():
        if name not in LAB["SHORT"]:
            continue
        cut, rest = A["prepare"](src, range(a.sink+1), rev, 1, 1, 0)
        scans[rev][name] = [panel(cut, rest, src, rev, late) for late in (0, 1)]
        print(name, rev, flush=True)
    assert scans[False] == scans[True] and set(scans[False]) == LAB["SHORT"]
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "four.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
