"""Read three nested receipt triples and test a prediction at 65."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE.parent / "curvature.py"))
F = Z["F"]
READERS = (21, 65, 3)
ROOTS = (8, 38, 42)
LABELS = ("3,3,0,0,0", "4,0,1,0,1", "4,1,1,0,0")
MARKS = {54: (21, 3, 65), 55: (3, 65, 21), 56: (65, 21, 3)}
SAMPLE = "e970cdcd8da95d2bc461c12a15cdc5c80559c62b818d740b004e098de33d4893"
BROAD = "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534"
PREFIX = "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9"
TRIPLES = {
    21: (
        38,
        (8, 36, 38),
        36,
        (20, 22, 22),
        38,
        ((35, 35, 38), (36, 36, 37), (35, 35, 38)),
    ),
    65: (
        43,
        (40, 92, 42),
        92,
        (23, 26, 26),
        42,
        ((65, 66, 68), (65, 66, 68), (66, 66, 67)),
    ),
    3: (
        95,
        (10, 0, 8),
        16,
        (81, 82, 82),
        10,
        ((84, 84, 84), (84, 84, 84), (84, 84, 85)),
    ),
}
FLIGHTS = {
    8: (2, 38, 8, 22, 10, 2),
    38: (2, 2, 8, 30, 10, 10),
    42: (2, 20, 8, 2, 10, 28),
}


def route(root, words, roster, sink):
    return F["R"]["route"](root, words, roster, sink)[0]


def indices(path):
    return {h: [i for i, v in enumerate(path) if i and v == h] for h in READERS}


def through(journal, n):
    pos = next(
        i
        for i, e in enumerate(journal)
        if e["kind"] == "credit" and e["clock"]["credit"] == n
    )
    return journal[: pos + 1]


def prices(path):
    # Record the entire incident history since the fixed opening, including
    # each site's own funding. A transfer may depend on both endpoint books.
    prefix = {h: () for h in path}
    prefix[path[0]] = ("grant",)
    steps = []
    for u, v in zip(path, path[1:]):
        sent = (u, v)
        steps.append(("wait", u, prefix[u]))
        steps.append(("flight", sent, prefix[u], prefix[v]))
        prefix[u] += (sent,)
        prefix[v] += (sent,)
    return steps


def clocks(runs, paths):
    common = {}
    net = Counter()
    references = Counter()
    for i, root in enumerate(ROOTS):
        run = runs[str(root)]
        path = paths[root]
        cuts = indices(path)
        # A common grant starts one chain. Its order is reconstructed from
        # contact ordinals and local sequences, with no service times.
        order = READERS[i:] + READERS[:i]
        events = sorted((j, h) for h in READERS for j in cuts[h][:3])
        assert [h for j, h in events] == [x for h in order for x in (h, h)] + list(
            reversed(order)
        )
        steps = prices(path)
        sizes = []
        for h in READERS:
            start, payers, peer, reports, control, changed = TRIPLES[h]
            a, b, c = cuts[h][:3]
            assert tuple(path[j - 1] for j in (a, b, c)) == payers
            sizes.extend([b - a, c - b])
            ordinary = through(run["ordinary"][str(h)], start + 2)
            assert common.setdefault(h, ordinary) == ordinary
            for who, expected in ((peer, reports), (control, changed[i])):
                book, other = run["peer"][str(who)]
                readings = through(book, start + 2)
                measured = tuple(
                    e["latestForeignCredit"] for e in readings if e["kind"] == "credit"
                )[-3:]
                assert measured == expected
                if who == peer:
                    assert common.setdefault((h, peer), readings) == readings
                    # The matching peer agrees through its reported receipt.
                    prefix = through(other, measured[-1])
                    assert common.setdefault((peer, h), prefix) == prefix
            first = steps[2 * a : 2 * b]
            second = steps[2 * b : 2 * c]
            assert common.setdefault(("reference", h), first) == first
            if h == order[0]:
                net.update(second)
                references.update(first)
            if h == order[-1]:
                net.subtract(second)

            # A sharp family of prices adds n to exactly the three reference starts.
            def extra(span):
                return sum(
                    turn in span
                    for turn in (("wait", v, ((TRIPLES[v][1][0], v),)) for v in READERS)
                )

            assert extra(first) == 1
            assert extra(second) == 2 - order.index(h)
        assert tuple(sizes) == FLIGHTS[root]
    net.subtract(references)
    net.subtract(references)
    assert min(net.values()) >= 0
    for kind in ("flight", "wait"):
        assert sum(n for k, n in net.items() if k[0] == kind) == 50


def score(path, marks):
    ids = indices(path)
    assert len(ids[65]) == len(marks)
    if min(map(len, ids.values())) < 3:
        return "incomplete"
    if len(marks) < 2 or marks[1] not in MARKS:
        return "no forecast"
    ends = sorted((v[2], h) for h, v in ids.items())
    if ids[65][1] >= ends[0][0]:
        return "late"
    if tuple(h for _, h in ends) != MARKS[marks[1]]:
        return "wrong"
    return "correct"


def check():
    panels = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])
    sample = Z["load"]("rotation/sample.json.gz", SAMPLE)
    menu = Z["load"]("rotation/launches.json.gz", BROAD)
    assert set(sample) == set(menu) == set(LABELS)
    for label in LABELS:
        panel = panels[label]
        sink = panel["sink"]
        active, occupied, roster, rows = menu[label]
        assert active == 6426 and len(occupied) == 161
        assert set(occupied) == {int(h) for h, v in panel["opening"].items() if v[0]}
        assert set(map(int, rows)) == set(occupied) - set(READERS)
        assert all(panel["roster"][u] == v for u, v in roster.items())
        mapping = {int(h): v for h, v in roster.items()}
        counts, forecasts = Counter(), Counter()
        changed = []
        selected = {}
        for u, (words, marks) in rows.items():
            path = route(int(u), words, mapping, sink)
            result = score(path, marks)
            counts[result] += 1
            if result == "correct":
                forecasts[marks[1]] += 1
                if marks[0] != marks[1]:
                    changed.append(int(u))
            if int(u) in ROOTS:
                assert sample[label][u]["books"] == words
                selected[int(u)] = path
        print(label, counts, forecasts)
        if label == F["LONG"]:
            assert counts == {"incomplete": 158}
            assert Counter(tuple(m) for w, m in rows.values()) == {
                (): 151,
                (56, 57): 6,
                (57,): 1,
            }
        else:
            assert counts == {"incomplete": 125, "correct": 33}
            assert forecasts == {54: 15, 55: 1, 56: 17} and changed == [92]
            assert rows["92"][1][:2] == [54, 56]
            assert all(m == [] for w, m in rows.values() if len(m) < 2)
            clocks(sample[label], selected)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
