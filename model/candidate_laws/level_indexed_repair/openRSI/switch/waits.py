"""Check which turn and clock calibrations agree on two marked returns."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

BANK = Path(__file__).resolve().parents[2] / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/"
    "signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/"
    "work_chart/turnaround/interval_clocks/carried_source/exterior_balance/three_readers"
)
DIGEST = {
    "past": "05735ecc6b77cfaafb056f2a97cfa0af45ada19e80564a2608cd3f32148b9686",
    "census": "b5adaac7ce054f88376494fd1877def37bb3572b4c0e167dc29261a88a7b0676",
    "visits": "4f3b743c2155055d666134f53719d360673adca010a52c9d33a66879984385ea",
}
LONG = (143, 174, 178, 225)
SHORT = (219, 264, 319)
PANEL = (135, 170, 174, 178, 219)


def load(name):
    raw = (BANK / (name + ".json.gz")).read_bytes()
    assert sha256(raw).hexdigest() == DIGEST[name]
    return json.loads(decompress(raw))


def opening(old):
    """Reconstruct passive marks at launch by matching issues and receipts."""
    books = {int(k): deque(bytes.fromhex(v[2])) for k, v in old.items()}
    marks = defaultdict(Counter)
    sent = defaultdict(deque)
    while any(books.values()):
        advanced = False
        for u, journal in books.items():
            near, priority, _ = old[str(u)]
            while journal:
                op = journal[0] & 7
                if op < 3:
                    v = near[op]
                    if v != 6452:
                        sent[u, v].append(marks[u].copy())
                else:
                    v = priority[op - 3]
                    if not sent[v, u]:
                        break
                    marks[u] |= sent[v, u].popleft()
                    marks[u][u] += 1
                journal.popleft()
                advanced = True
        assert advanced
    assert not any(sent.values())
    return marks


def trace(roster, old, trial, extra, buyer):
    """One funded unit. Follow every issue to its matching recorded receipt."""
    name = str(buyer)
    assert trial["purchase"] == [buyer, len(old[name][2]) // 2, 1]
    books = {
        int(k): deque(bytes.fromhex(extra.get(k, word)))
        for k, word in trial["books"].items()
    }
    path = [buyer]
    while books.get(path[-1]):
        u = path[-1]
        issue = books[u].popleft()
        assert issue & 7 < 3
        v = roster[str(u)][0][issue & 7]
        path.append(v)
        if v == 6452:
            break
        receipt = books[v].popleft()
        assert receipt & 7 >= 3 and issue >> 3 == receipt >> 3
        assert roster[str(v)][1][(receipt & 7) - 3] == u
    assert not any(books.values())
    return path


def inspect(paths, arm, old, trials, labels):
    start = opening(old)
    price_mark = 114 if arm == "parked" else 113
    reports = {}
    for h, path in paths.items():
        record = trials[str(h)]
        words = record["books"] | labels[str(h)]
        seen = defaultdict(list)
        incoming = defaultdict(list)
        carried = start[h].copy()
        visits = Counter()
        for u, v in zip(path, path[1:]):
            if v == 6452:
                break
            incoming[v].append((u, carried[u], carried[0], carried[25]))
            carried |= start[v]
            visits[v] += 1
            carried[v] = start[v][v] + visits[v]
            if v in (46, 69, 215):
                seen[v].append(carried.copy())
        for u in (46, 215):
            reports[h, u] = [(r[u], r[0], r[25]) for r in seen[u]]
        assert [list(row) for row in reports[h, 46]] == record["readings"]["46"]
        if h in PANEL:
            assert words["46"] == "0d090c0a0b08"
            assert reports[h, 46] == [
                (90, 153, 110),
                (91, 153, 110),
                (92, 156, price_mark),
            ]
            assert incoming[46] == [
                (71, 57, 153, 110),
                (31, 105, 153, 110),
                (27, 116, 156, price_mark),
            ]
        if h == 178:
            assert [r[69] for r in seen[69]] == [47, 48, 49]
        if h in (178, 219):
            assert incoming[215] == [
                (170, 17, 156, price_mark),
                (260, 5, 156, price_mark),
                (264, 6, 156, price_mark),
            ]
        if h in LONG + SHORT:
            assert words["215"] == "0b0a0c080d09"
            assert reports[h, 215] == [(j, 156, price_mark) for j in (8, 9, 10)]
            reports[h] = seen[215]
            assert reports[h][0][268] == (0 if h in LONG else 2)

    # Can one extra reporter predict which class applies at 215?
    for n in (1, 2, 3):

        def projections(group, u):
            return {tuple(row[u] for row in reports[h][:n]) for h in group}

        separating = {
            u
            for u in map(int, trials)
            if projections(LONG, u).isdisjoint(projections(SHORT, u))
        }
        expected = {174, 219, 268}
        if n == 3:
            expected.update({135, 170})
        assert separating == expected
    print(arm, "marked returns and alternative reporter classes verified")


def records():
    data, labels, past = load("census"), load("visits"), load("past")
    sets = {}
    for arm, trials in data["trials"].items():
        assert len(trials) == 168
        old = past["at25/" + arm]
        sets[arm] = {
            int(h): trace(data["roster"], old, trial, labels[arm][h], int(h))
            for h, trial in trials.items()
        }
    chosen = {
        h: p
        for h, p in sets["original"].items()
        if 5 not in p and 27 in p and p == sets["parked"][h] == sets["replaced"][h]
    }
    assert len(chosen) == 17
    for arm in ("original", "parked", "replaced"):
        inspect(chosen, arm, past["at25/" + arm], data["trials"][arm], labels[arm])
    loops = {}
    for h, p in chosen.items():
        first, j, k = [i for i, v in enumerate(p) if v == 46]
        assert p[first - 1 : j + 2] == [71, 46, 31, 46, 27]
        loops[h] = p[j : k + 1]
    return loops


def steps(p, start=0, end=None):
    terms = Counter()
    for k in range(start, len(p) - 1 if end is None else end):
        a, b = p[k : k + 2]
        terms[a, b] += 1
        terms[p[k - 1] if k else 31, a, b] += 1
    return terms


def combine(*terms):
    # Counter addition would discard negative coefficients.
    result = Counter()
    for weight, vector in terms:
        result.update({t: weight * v for t, v in vector.items()})
    return result


def lower(vector, flights, pairs=()):
    assert {k: v for k, v in vector.items() if v < 0} == {k: -1 for k in pairs}
    assert all(vector[k[::-1]] == 1 for k in pairs)
    assert sum(c for k, c in vector.items() if len(k) == 2) == flights


DIRECTED = {
    (98, 133, 98): 38,
    (131, 170, 135): 22,
    (133, 168, 133): 34,
    (168, 131, 96): 30,
    (170, 135, 170): 4,
    (170, 215, 170): 20,
    (174, 143, 174): 4,
    (215, 170, 131): 6,
    (215, 264, 215): 16,
    (219, 174, 135): 6,
    (264, 219, 264): 14,
}
SYMMETRIC = {
    (96, 131, 168): 30,
    (98, 133, 98): 68,
    (131, 170, 135): 11,
    (133, 168, 133): 64,
    (135, 174, 219): 6,
    (170, 135, 170): 4,
    (170, 215, 170): 9,
    (174, 143, 174): 4,
    (215, 264, 215): 5,
    (264, 219, 264): 3,
}


def price(vector, waits, symmetric):
    def charge(k):
        if len(k) == 2:
            return 1
        key = min(k, k[::-1]) if symmetric else k
        return waits.get(key, 0)

    return sum(count * charge(k) for k, count in vector.items())


def proof(loops):
    d = {h: steps(p) for h, p in loops.items()}
    e = {}
    for h in LONG + SHORT:
        p = loops[h]
        _, i, j = [k for k, u in enumerate(p) if u == 215]
        e[h] = steps(p, i, j)
    for group in (LONG, SHORT):
        assert all(
            combine((1, d[h]), (-1, e[h]))
            == combine((1, d[group[0]]), (-1, e[group[0]]))
            for h in group
        )
    delta = combine((1, e[178]), (-1, e[219]))
    first = combine((2, delta), (2, d[219]), (-1, d[178]), (-1, d[170]))
    pairs = ((131, 170, 135), (215, 170, 131))
    lower(first, 24, pairs)
    second = combine((2, delta), (2, d[219]), (-2, d[170]), (1, d[135]), (-1, d[174]))
    lower(second, 34, pairs + ((219, 174, 135),))

    p = loops[178]
    a, b, c = [i for i, u in enumerate(p) if u == 69]
    assert (a, b, c) == (3, 39, 45)
    x, y = steps(p, a, b), steps(p, b, c)
    lower(
        combine(
            (1, x), (1, d[135]), (-1, d[170]), (1, d[219]), (-1, d[178]), (1, delta)
        ),
        42,
    )
    lower(y, 6)
    lower(combine((1, d[178]), (-1, x), (-1, y)), 6)

    for rev, waits, total, left, right, last in (
        (False, DIRECTED, 54, 18, 18, 6),
        (True, SYMMETRIC, 84, 24, 7, 36),
    ):
        assert all(value >= 0 for value in waits.values())
        assert {price(v, waits, rev) for v in d.values()} == {total}
        assert {price(e[h], waits, rev) for h in LONG} == {left}
        assert {price(e[h], waits, rev) for h in SHORT} == {right}
        assert price(x, waits, rev) == 42 and price(y, waits, rev) == last
        print(
            "Symmetric:", rev, "D, long E, short E, X, Y:", total, left, right, 42, last
        )

    # Any nonnegative extra delays in these three places control X, Y and the remainder.
    for turn, gains in (
        ((44, 69, 98), (1, 0)),
        ((133, 98, 69), (0, 1)),
        ((31, 46, 27), (0, 0)),
    ):
        assert {v[turn] for v in d.values()} == {1}
        assert all(not v[turn] for v in e.values())
        assert (x[turn], y[turn]) == gains


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    proof(records())
