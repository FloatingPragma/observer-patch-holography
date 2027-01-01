"""Pay 14 and 48 before or after 16's 86th payment through door zero."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
BASE, LAB, step = A["BASE"], A["LAB"], A["step"]
reserve = LAB["A"]["reserve"]


def cut(src, ids, rev, early):
    b, grants = A["prepare"](src, ids, rev, early, 1, 0)
    step(b, grants, limit=10, reverse=rev)
    assert b.credit[ids[16]] == 256+early and b.credit[ids[29]] == 239
    assert (b.hand[14], b.stock[14]) == (1, 3)
    return b


def finish(base, ids, rev, x, y):
    b = reserve(base, {14: 1, 48: 1})
    step(b, {14: x, 48: y}, limit=2, reverse=rev)
    assert b.credit[ids[16]] == base.credit[ids[16]]+3 and b.words(ids[16])[-1] == 5
    stop = {str(u): int(b.credit[ids[u]] + b.debit[ids[u]]) for u in (16, 29)}
    step(b, {14: 1-x, 48: 1-y}, reverse=rev)
    assert b.settled and not b.remaining
    return b, stop


def bills(base, rev, x, y, blank):
    # Reproduce the chosen grants through U58, then pay each buyer on a fresh copy.
    cut = reserve(base, {14: 1, 48: 1})
    step(cut, {14: x, 48: y}, limit=2, reverse=rev)
    output = {}
    for u in (16, 29):
        b = reserve(cut, {u: 6})
        step(b, {14: 1-x, 48: 1-y, u: 6}, reverse=rev)
        assert b.settled and not b.remaining
        output[str(u)] = [int(b.debit[v]-blank.debit[v]) for v in (16, 29)]
    return output


def capture():
    scans = {False: {}, True: {}}
    for native, tagged in zip(BASE["S"]["sources"](), BASE["peer_sources"](29), strict=True):
        a, rev, name, src, _ = native
        ids, order, label, peer = tagged
        assert (name, rev) == (label, order)
        if name not in LAB["SHORT"]:
            continue
        plain = range(a.sink+1)
        records = {}
        for e in (0, 1):
            base, other = cut(src, plain, rev, e), cut(peer, ids, rev, e)
            BASE["same_books"](base, other, ids)
            initial = {str(u): int(base.credit[u]+base.debit[u]) for u in (16, 29)}
            costs, endings = {}, {}
            for x, y in product((0, 1), repeat=2):
                b, stop = finish(base, plain, rev, x, y)
                twin, end = finish(other, ids, rev, x, y)
                assert stop == end
                BASE["same_books"](b, twin, ids)
                for attr in ("sent", "hand", "stock"):
                    data = getattr(b, attr).tobytes()
                    assert endings.setdefault(attr, data) == data
                charges = bills(base, rev, x, y, b)
                assert costs.setdefault("reference", charges) == charges
                journal = {str(u): list(islice(twin.journal(ids[u]), end[str(u)]+1))
                           for u in (16, 29)}
                records[f"{e}/{x}/{y}"] = dict(initial=initial, journal=journal, charges=charges,
                    words=BASE["S"]["P"]["suffix"](b, src.credit+src.debit),
                    loss=int(b.stock[-1]-src.stock[-1]))
        scans[rev][name] = records
        print(name, rev, flush=True)
    assert scans[False] == scans[True] and set(scans[False]) == LAB["SHORT"]
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "earlier.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
