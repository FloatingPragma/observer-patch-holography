"""Cross-observer predictions from the parts of the trips outside a common interval."""
from collections import Counter
from fractions import Fraction as Q
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "prices.py"))
STATIONS = (4300, 5170, 4720)
SERIES = ((3321, 3506, 3697), (3142, 3323, 3508, 3699), (4085, 4290))


def flags(path):
    """Use only the first issue observed at the worker on this release."""
    first = {}
    result = [0]  # The grant has no payer.
    for i, (v, w) in enumerate(zip(path, path[1:])):
        ref = first.setdefault(v, w)
        if i:
            u = path[i-1]
            result.append(int(len({u, w, ref}) == 3))
    return result


def shared(paths, releases):
    fixed, values = {}, {}
    for h in releases:
        p = paths[h]
        marked = flags(p)
        ids = {v: P["positions"](p, v) for v in STATIONS}
        start = max(indices[2] for indices in ids.values())
        end = min(indices[3] for indices in ids.values())
        assert start < end
        for v, (_, a, b, c, *_) in ids.items():
            # Include the previous payer at each start. The central
            # interval [start,end] is common to all three on this release.
            outside = (p[a-1:b+1], p[b-1:start+1], p[end-1:c+1])
            assert fixed.setdefault(v, outside) == outside
            values[v, h] = (b-a, sum(marked[a:b]), c-b, sum(marked[b:c]))
    return values


def matched_contacts(paths, x, y):
    for v in STATIONS:
        def directed(h):
            p = paths[h]
            _, a, b, c, *_ = P["positions"](p, v)
            return [Counter(zip(p[i:j], p[i+1:j+1])) for i, j in ((a, b), (b, c))]
        assert directed(x) == directed(y)


def level_four():
    groups = run_path(str(HERE / "ring.py"))["panels"]()
    delta = []
    for _, routes in groups:
        assert all(sum(flags(routes["loop", j])) == 1 for j in (0, 1))
        for key, route in routes.items():
            backs = sum(u == w for u, w in zip(route, route[2:]))
            if key[0] == "tree":
                turns = sum(flags(route))
                assert backs == turns+1
                delta.append(turns-1)
            else:
                assert not backs
    assert delta == [224, 328, 0, 1]
    return Q(4, max(delta)-min(delta))


def check():
    raw = decompress(P["LOOPS"]["PATHS"].read_bytes())
    assert sha256(raw).hexdigest() == P["LOOPS"]["DIGEST"]
    paths = {p[0]: p for p in json.loads(raw)}
    panel = {h: p for h, p in paths.items() if len(P["positions"](p, P["B"])) >= 6}
    for trials in P["equal_packets"](panel):
        books = {h: {v: row for v, *row in entries} for h, entries in trials}
        for group in SERIES:
            for v in STATIONS:
                assert all(books[h][v] == books[group[0]][v] for h in group)

    first = {}
    for p in paths.values():
        doors = {}
        for v, w in zip(p, p[1:]):
            doors.setdefault(v, w)
        assert all(first.setdefault(v, w) == w for v, w in doors.items())
    for p in panel.values():
        a, b = (P["positions"](p, v) for v in (5170, 4720))
        m = flags(p)

        def leg(i, j):
            left, right = sorted((i, j))
            return i < j, m[left:right]

        assert leg(a[2], b[2]) == leg(a[5], b[5])
        assert leg(a[1], b[2]) == leg(a[4], b[5])
        assert leg(a[1], a[2]) == leg(a[4], a[5])

    for h, reference in ((3142, (142, 42, 74, 16)), (5873, (44, 8, 62, 18))):
        p = paths[h]
        m = flags(p)
        i, j, _, k = P["positions"](p, P["B"])[2:6]
        assert (j-i, sum(m[i:j]), k-j, sum(m[j:k])) == reference

    for group in SERIES:
        v = shared(paths, group)
        if group == SERIES[1]:
            continue
        x, y = group[:2]
        matched_contacts(paths, x, y)
        for u, pair in zip(STATIONS, ((2, 0), (4, 2), (34, 7)), strict=True):
            assert v[u, x][:2] == v[u, y][:2] == pair
            assert v[u, x][2] == v[u, y][2]
            assert v[u, x][3] - v[u, y][3] == 2
    return len(panel), sum(map(len, SERIES)), level_four()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Repeated legs, matched releases and open Level 4 limit", check())
