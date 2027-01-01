"""Two registrations of the same observer during a change of the earlier supply."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
R = run_path(str(HERE.parent / "read.py"))
step, reserve, index = A["step"], A["reserve"], A["index"]
SITES = (14, 16, 29, 48, 54, 75)
BUDGET = A["BUDGET"] + Counter({14: 1, 48: 1})


def cut57(cut, rev, e, grants):
    b = reserve(cut, BUDGET)
    step(b, {54: 1, **grants}, limit=10, reverse=rev)
    assert b.credit[0] == 256+e and b.words(0)[-1] == 5
    assert b.sent[0, 0] == 85 and b.sent[29, 1] == 91
    return b


def through95(b, rev, x, y):
    t = reserve(b, {})
    step(t, {14: x, 48: y}, limit=2, reverse=rev)
    assert t.credit[0] == b.credit[0]+3 and t.words(0)[-1] == 5
    step(t, {14: 1-x, 48: 1-y}, limit=6, reverse=rev)
    assert t.credit[0] == b.credit[0]+12 and t.sent[29, 1] == 95
    return t


def acquire():
    raw = R["data"]()
    records = {}
    same = A["BASE"]["same_books"]
    sources = A["BASE"]["peer_sources"]
    for one, two in zip(sources(29), sources(75), strict=True):
        ids, rev, name, src = one
        if name not in raw:
            continue
        assert two[1:3] == (rev, name) and np.array_equal(ids, two[0])
        unchanged = np.arange(src.a.sink + 1)
        same(src, two[3], unchanged)
        for e in (0, 1):
            cuts = [A["prepare"](origin, ids, rev, e, 48) for origin in (src, two[3])]
            same(*cuts, unchanged)
            cases = {}
            reference = {}
            for s, m, z in product(range(3), range(3), range(2)):
                prior = raw[name][f"48/{e}"]["arms"][f"{s}/{m}/{z}"]
                grants = Counter({48: s, 75: m, 81: z})
                starts = [cut57(c, rev, e, grants) for c in cuts]
                for u in (16, 75):
                    v = ids[u]
                    expected = prior["journals"][str(u)]
                    length = len(expected["events"])
                    i = index(cuts[1], v)
                    assert A["journal"](starts[1], v, i, i + length) == expected
                for x, y in product(range(2), repeat=2):
                    first, second = [through95(b, rev, x, y) for b in starts]
                    same(first, second, unchanged)
                    row = {}
                    for peer, t in [(29, first), (75, second)]:
                        for u in (16, peer):
                            site = ids[u]
                            row[f"{u}/{peer}"] = A["journal"](
                                t, site, index(cuts[0], site), index(t, site))
                    row["words"] = {str(u): first.words(ids[u])[
                        index(cuts[0], ids[u]):].tobytes().hex() for u in SITES}
                    row["split"] = {str(u): index(starts[0], ids[u])-index(cuts[0], ids[u])
                                    for u in SITES}
                    for t in first, second:
                        step(t, A["BUDGET"]-grants, reverse=rev)
                        assert t.settled and not t.remaining
                        for attr in ("stock", "hand", "sent"):
                            data = getattr(t, attr).tobytes()
                            assert reference.setdefault(attr, data) == data
                    same(first, second, unchanged)
                    cases[f"{s}/{m}/{z}/{x}/{y}"] = row
            assert records.setdefault(name, {}).setdefault(str(e), cases) == cases
            print(name, rev, e, len(cases), flush=True)
    assert set(records) == set(raw)
    return A["dump"](records)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create the archive once.")
    raw = acquire()
    path = HERE / "contacts.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0, compresslevel=4))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
