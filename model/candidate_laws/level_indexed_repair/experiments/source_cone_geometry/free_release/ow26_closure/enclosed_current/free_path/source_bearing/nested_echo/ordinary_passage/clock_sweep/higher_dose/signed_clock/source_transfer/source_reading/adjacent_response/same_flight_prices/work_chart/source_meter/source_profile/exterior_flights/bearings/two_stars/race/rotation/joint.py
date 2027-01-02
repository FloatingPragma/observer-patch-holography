"""One turn table, three readers, separate copies carrying 8's report."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "matched.py"))
S = M["S"]
T = run_path(str(HERE / "timing.py"))
DIGEST = "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea"


def intervals(i, path):
    x, y, z = i[:3]
    return tuple(path[x - 1 : y + 1]), tuple(path[y - 1 : z + 1])


def forecasts(path, indices, books=None):
    """Credit 54 belongs to the setup. New credits are exactly earlier visits."""
    for h in S["READERS"]:
        i = indices[h]
        x, y, z = i[:3]
        report = 54 + path[1:y].count(8)
        if books is not None:
            delivered = books[str(h)][0]
            assert [max(54, m) for m in delivered] == [
                54 + path[1:j].count(8) for j in i
            ]
            report = max(54, delivered[1])
        key = (h, path[x - 1], path[y - 1], report)
        p, later = intervals(i, path)
        assert S["PREDICT"][key] == (
            path[z - 1],
            T["duration"](p, S["WAITS"]),
            T["duration"](later, S["WAITS"]),
        )


def bound(b, examples):
    # Transfer only the ratio within each pair on this reader's own clock.
    trials = [(65, (10,), (12,)), (3, (12,), (36,)), (65, (92,), (166, 92))]
    net = Counter()
    for h, left, right in trials:

        def pair(key):
            path, data = examples[key]
            end = 97 if h == 3 else 45
            journal = b["through"](data[str(h)][1], end)
            return journal, intervals(b["indices"](path)[h], path)

        j, first = pair(left)
        k, second = pair(right)
        assert j == k
        assert sum(x == y for x, y in zip(first, second, strict=True)) == 1
        for x, y in zip(first, second, strict=True):
            net.update(T["turns"](y))
            net.subtract(T["turns"](x))
    flights = Counter()
    for (_, i, j), c in net.items():
        flights[i, j] += c
    assert +net == {(8, 21, 8): 1} and not +flights
    assert (-net).total() == 33 and (-flights).total() == 32
    assert max(S["WAITS"].values()) == 32 and min(S["WAITS"].values()) >= 0
    # Check the two nestings, including the repeated first intervals.
    dates = {}
    for launch, outer, inner in [(12, 3, 65), (36, 65, 3)]:
        path, _ = examples[launch,]
        ids = b["indices"](path)
        assert ids[outer][1] < ids[inner][0] < ids[inner][2] < ids[outer][2]
        for h in [3, 65]:
            p, later = intervals(ids[h], path)
            assert dates.setdefault(h, p) == p
            if h == 3:
                # The earlier bit table fails the second comparison at 3.
                assert (
                    T["duration"](later, T["FIXED"]["BIT"]) == {12: 38, 36: 10}[launch]
                )


def check(b, contacts, donors, baseline, prior, sink):
    assert sha256((HERE / "shared.py").read_bytes()).hexdigest() == M["PLAN"]
    neighbours, cases = b["Z"]["load"]("rotation/matched.json.gz", DIGEST)
    roster = {int(k): v for k, v in neighbours.items()}
    examples = {}
    count = 0
    classes = set()
    routes = set()
    spans = set()
    for setup in ((), (166,), *S["SETUPS"]):
        steps, shots = cases[",".join(map(str, setup))]
        for h, w in zip(setup, steps, strict=True):
            assert not w.keys() & {"3", "8", "21", "65"}
            contacts(w, roster, h, sink)
        fresh = setup in S["SETUPS"]
        if fresh:
            assert sorted(map(int, shots)) == donors
        for u, (w, books) in shots.items():
            path = contacts(w, roster, int(u), sink)
            assert b["score"](path, books["65"][0]) == "correct"
            ids = b["indices"](path)
            forecasts(path, ids, books)
            if fresh:
                count += 1
                routes.add(tuple(path))
                dates = sorted(j for v in ids.values() for j in v[:3])
                spans.add(tuple(path[dates[0] : dates[-1] + 1]))
                for h, v in ids.items():
                    classes.add(
                        (
                            h,
                            path[v[0] - 1],
                            path[v[1] - 1],
                            max(54, books[str(h)][0][1]),
                        )
                    )
            else:
                ref = prior["166"][1] if setup else baseline
                assert [w, books["65"][0]] == ref[u]
                examples[(*setup, int(u))] = path, books
    assert count == 165 and classes == set(S["PREDICT"])
    bound(b, examples)
    print(count, "matched tests of the three readers, 32-flight lower bound")
    return routes, spans
