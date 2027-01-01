"""Two paths from 75 and a separate registration at 7 on the same ordinary books."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
BASE, LAB, step = A["BASE"], A["LAB"], A["step"]
reserve = LAB["A"]["reserve"]
BUDGET = Counter({48: 2, 75: 2, 81: 1})
LOCAL = (0, 7, 16, 18, 29, 33, 48, 54, 75, 81)


def dump(obj):
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()


def prepare(src, ids, reverse, early, k):
    # Remap the two late purchases as well as the earlier pilot when 54 is enrolled.
    extra = {52: 1, 54: 1}
    b, _, _ = LAB["prepare"](src, ids, reverse, early, extra, 51, grant33=k)
    step(b, {int(ids[52]): 1}, limit=2, reverse=reverse)
    assert b.credit[ids[16]] == 241+early and b.words(ids[16])[-1] == 5
    return b


def index(b, u):
    return int(b.credit[u]+b.debit[u])


def run(cut, ids, rev, e, s, m, z):
    b = reserve(cut, BUDGET)
    u = ids[16]
    now = Counter({48: s, 75: m, 81: z})
    step(b, {**now, int(ids[54]): 1}, limit=1, reverse=rev)
    for _ in range(12):
        word = b.words(u)
        if b.credit[u] > 246+e and 3 in word[index(cut, u):]:
            seen = 241+e
            for c in word[index(cut, u):]:
                seen += int(c >= 3)
                if seen > 246+e and c == 3:
                    break
            else:
                step(b, limit=1, reverse=rev)
                continue
            break
        step(b, limit=1, reverse=rev)
    else:
        raise AssertionError("The balancing trigger did not arrive.")
    stop = {str(v): index(b, ids[v]) for v in LOCAL}
    step(b, BUDGET-now, reverse=rev)
    assert b.settled and not b.remaining
    return b, stop


def journal(b, site, first, stop):
    rows = list(islice(b.journal(site), stop+1))
    assert len(rows) == stop+1 and rows[-1]["version"] == stop
    return {"prefix": sha256(dump(rows[:first+1])).hexdigest(), "events": rows[first+1:]}


def capture():
    results = {}
    for native, reg16, reg7 in zip(BASE["S"]["sources"](), BASE["peer_sources"](75),
                                  BASE["peer_sources"](7, anchor=54), strict=True):
        a, rev, name, src, _ = native
        if name not in LAB["SHORT"]:
            continue
        assert all((x[1], x[2]) == (rev, name) for x in (reg16, reg7))
        panels = [(range(a.sink+1), src)] + [(x[0], x[3]) for x in (reg16, reg7)]
        for ids, peer in panels[1:]:
            BASE["same_books"](src, peer, ids)
        records = {}
        for k, e in product((25, 26, 48), (0, 1)):
            cuts = [(ids, prepare(bank, ids, rev, e, k)) for ids, bank in panels]
            base = cuts[0][1]
            for ids, peer in cuts[1:]:
                BASE["same_books"](base, peer, ids)
            opening = {str(u): [int(base.credit[u]), int(base.debit[u]),
                                int(base.stock[u]), int(base.hand[u])] for u in LOCAL}
            endings = {}
            arms = {}
            for s, m, z in product(range(3), range(3), range(2)):
                trials = [run(c, ids, rev, e, s, m, z) for ids, c in cuts]
                b, stop = trials[0]
                for (ids, _), (peer, until) in zip(cuts[1:], trials[1:], strict=True):
                    assert stop == until
                    BASE["same_books"](b, peer, ids)
                for attr in ("sent", "stock", "hand"):
                    raw = getattr(b, attr).tobytes()
                    assert endings.setdefault(attr, raw) == raw
                words = {str(u): b.words(u)[index(base, u):stop[str(u)]].tobytes().hex()
                         for u in LOCAL}
                journals = {str(u): journal(trials[j][0], cuts[j][0][u], index(base, u), stop[str(u)])
                            for j, pair in [(1, (16, 75)), (2, (7, 54))] for u in pair}
                row = dict(words=words, journals=journals)
                if k == 48:
                    row["all"] = dict(words=BASE["S"]["P"]["suffix"](b, src.credit+src.debit),
                                      loss=int(b.stock[-1]-src.stock[-1]))
                arms[f"{s}/{m}/{z}"] = row
            records[f"{k}/{e}"] = dict(opening=opening, arms=arms)
            print(name, rev, k, e, flush=True)
        assert results.setdefault(name, records) == records
    assert set(results) == LAB["SHORT"]
    return dump(results)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
