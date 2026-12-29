"""Send a number of source-clock receipts and an ordered preparation on one free grant."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
N = run_path(
    str(
        PI
        / "propagation/ordinary_front/single_issue/unprepared/concurrent_clock/search.py"
    )
)
RADAR = run_path(str(PI / "propagation/ordinary_front/radar/acquire.py"))
BASE = N["BASE"]
reserve, admit = (N["CONT"][k] for k in ("reserve", "admit"))


def run():
    original, route, names = N["specimen"]()
    src, dst = route[0], route[-1]
    mesh, ids = RADAR["listen_at"](original.a, dst, src)
    ids = [int(i) for i in ids]
    old = {v: i for i, v in enumerate(ids)}
    bank = BASE["Settlement"](mesh)
    bank.advance(limit=int(original.progress[0]))
    for i in np.flatnonzero(original.a.active):
        assert bank.words(ids[i]).tobytes() == original.words(i).tobytes()
    assert np.array_equal(bank.stock[ids], original.stock)
    assert np.array_equal(bank.hand[ids], original.hand)
    assert (src, dst) == (1459, 3432) and (ids[dst], mesh.bea) == (0, ids[src])
    sources = tuple(int(u) for u in original.near[src] if u != route[1])
    touched = set(route) | set(sources)
    for u in sources:
        touched.update(map(int, original.near[u]))
    assert all(set(original.near[u]) & set(route) == {src} for u in sources)
    sink = mesh.sink
    dummy = next(
        u
        for u in range(50, src)
        if original.a.active[u]
        and u not in touched
        and sink not in original.near[u]
        and set(original.near[u]).isdisjoint(touched)
    )
    by_name = {n: u for u, n in names.items()}
    path = [ids[u] for u in route]
    home, target = path[0], path[-1]
    natural = N["NATIVE"]["load"](N["NATIVE"]["ENSEMBLE"])["1480"]["lastWalk"][330:349]
    assert len(natural) == len(route) - 1
    close = next(int(u) for u in original.near[dst] if u not in route)

    def ticket(b, u):
        t = BASE["pay"](b, ids[u])
        assert t and t[1] is not None
        return [by_name[t[0]], by_name[t[1]], *t[2:]]

    def mark(b):
        side = 0
        return int(b.front[side, int(b.credit[target]) - 1])

    def turns(child, donors):
        if donors:
            admit(child, [ids[u] for u in donors for _ in range(3)], limit=0)
        paid = []
        for donor in donors:
            turn = [ticket(child, donor) for _ in range(3)]
            assert {t[1] for t in turn} == set(original.near[donor])
            for t in turn:
                v = ids[t[1]]
                child.stock[v] -= 1
                child.stock[sink] += 1
            paid += turn
        return paid

    def actual(b, live, later=()):
        before = int(b.debit.sum())
        receipts = []
        written = []
        if not live:
            b.stock[home] -= 1
            b.stock[sink] += 1
            b.advance()
            assert b.settled and int(b.debit.sum()) == before
        else:
            for (u, v), ref in zip(zip(path, path[1:]), natural, strict=True):
                previous = int(b.debit[u])
                for _ in range(3):
                    if b.debit[u] != previous:
                        break
                    b.advance(limit=1)
                w = int(b.words(u)[-1])
                assert int(b.debit[u]) == previous + 1 and b.near[u, w & 7] == v
                reading = [
                    names[old[u]],
                    names[old[v]],
                    w,
                    int(b.words(v)[-1]),
                    int(b.debit[u]),
                    int(b.credit[v]),
                ]
                assert reading == ref
                receipts.append([old[u], old[v], *reading[2:]])
                if u == home and later:
                    assert v == ids[1582] and b.credit[v] == 803 and b.stock[v] == 2
                    written = turns(b, later)
                    assert b.stock[v] == 2
            assert int(b.debit.sum()) - before == 19 + len(written)
        endpoint = dict(
            credit=int(b.credit[target]),
            report=mark(b),
            flight=receipts,
            later=written,
            finalSource=int(b.credit[home]),
        )
        if live:
            endpoint["onward"] = ticket(b, dst)
        else:
            assert BASE["pay"](b, target) is None
        cut = reserve(b, [ids[close]] * 4)
        admit(cut, [ids[close]] * 3, limit=0)
        endpoint["closing"] = [ticket(cut, close) for _ in range(3)]
        endpoint["closeReport"] = mark(cut)
        return endpoint

    trials = {}
    for m in range(4):
        a, b = sources
        group = None
        for rev in (False, True):
            order = ([b, a] if rev else [a, b]) + [a] * m + [dummy] * (3 - m)
            doses = Counter({ids[u]: 3 * n for u, n in Counter(order).items()})
            doses[ids[dummy]] += 1  # unspent journal reservation
            child = reserve(bank, doses)
            prep = turns(child, order)
            assert np.array_equal(child.stock[:-1], bank.stock[:-1])
            assert np.array_equal(child.hand, bank.hand)
            for u in path[1:]:
                assert child.words(u).tobytes() == bank.words(u).tobytes()
            carried = (
                "stock",
                "hand",
                "mask",
                "sent",
                "debit",
                "credit",
                "known",
                "page",
                "offer",
                "ack",
                "first",
                "direct",
                "progress",
            )
            if group is None:
                group = {k: getattr(child, k).copy() for k in carried}
            else:
                for k, expected in group.items():
                    assert np.array_equal(expected, getattr(child, k)), k
            date = int(child.credit[home])
            cut_prefix = child.words(home)[len(bank.words(home)) :].tobytes().hex()
            live = actual(reserve(child, []), True)
            dark = actual(reserve(child, []), False)
            trials[f"{m}/{int(rev)}"] = dict(
                prep=prep, sourcePrefix=cut_prefix, date=date, live=live, dark=dark
            )
    delayed = {}
    for m in range(4):
        a, b = sources
        child = reserve(bank, {ids[a]: 12, ids[b]: 3, ids[dummy]: 1})
        before = turns(child, [a, b] + [a] * m)
        date = int(child.credit[home])
        result = actual(child, True, [a] * (3 - m))
        assert result["finalSource"] == 1021 and result["report"] == date
        delayed[m] = dict(prep=before, date=date, live=result)
    stations = set(route) | {*sources, dummy, close}
    for u in tuple(stations):
        stations.update(map(int, original.near[u]))
    stations.discard(sink)
    return dict(
        source=src,
        target=dst,
        route=route,
        donors=sources,
        dummy=dummy,
        closer=close,
        sourceCredit=int(bank.credit[home]),
        targetCredit=int(bank.credit[target]),
        initialReport=mark(bank),
        trials=trials,
        delayed=delayed,
        names={u: names[u] for u in stations},
        near={u: [int(v) for v in original.near[u]] for u in stations},
        priority={u: [int(v) for v in original.priority[u]] for u in stations},
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Replayed 8 matched source enrollments, 8 parked controls, 4 delayed writes and all positive closes."
    )
