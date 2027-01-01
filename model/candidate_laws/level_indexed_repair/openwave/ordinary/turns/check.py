"""Exact timing certificates from W's recorded single-grant paths."""

from collections import Counter, defaultdict, deque
import csv
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SOURCE = (
    HERE.parents[2]
    / "experiments/source_cone_geometry/free_release/ow26_closure"
    / "source_normalization/clock_readout"
)
READER = run_path(str(SOURCE / "read.py"))
W = READER["W"]


def walk(shot, roster):
    """Decode the measured endpoints without using the predicted path."""
    books = {int(k): deque(bytes.fromhex(v)) for k, v in shot["books"].items()}
    start = READER["measured"](shot["close"], W, roster)
    assert start == bytes(books.get(W, ()))
    path = [W]
    while books.get(u := path[-1]):
        tag, door = divmod(books[u].popleft(), 8)
        assert door < 3
        v = roster[str(u)]["doors"][door]
        got, slot = divmod(books[v].popleft(), 8)
        assert got == tag and 3 <= slot < 6
        assert roster[str(v)]["incoming"][slot - 3] == u
        path.append(v)
    assert not any(books.values())
    return tuple(path)


def read():
    raw = decompress((SOURCE / "sealed.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "fc1264be3c77f1870260108a27bfc10fa319ba7ac5d3efe299baf58844c2f196"
    )
    READER["check"]()
    sealed = READER["load"](SOURCE / "sealed.json.gz")
    roster = sealed["roster"]
    panel = READER["load"](SOURCE.parent / "books.json.gz")
    bills = defaultdict(set)
    examples = defaultdict(list)
    probes = {}
    for label, case in sealed["cases"].items():
        jobs = panel["cases"][label]["adaptive"]
        bill = READER["price"](jobs, panel["roster"])
        for j, shot in enumerate(case["shots"], 1):
            p = walk(shot, roster)
            probes[label, j] = p
            cuts = [i for i, u in enumerate(p) if u == W]
            for n, (a, b) in enumerate(pairwise(cuts), 1):
                trip = p[a : b + 1]
                examples[trip].append((label, j, n))
                bills[bill].add(trip)
    assert len(probes) == 255 and sum(len(p) - 1 for p in probes.values()) == 2615
    assert sum(map(len, examples.values())) == 150
    paths = sorted(examples, key=lambda p: (len(p), p))
    assert len(paths) == 21
    ids = {t: i for i, p in enumerate(paths) for t in examples[p]}
    assert [
        ids[k]
        for k in (
            ("01", 17, 1),
            ("12", 12, 1),
            ("0", 12, 1),
            ("donor 2 plus ", 9, 1),
            ("01", 9, 1),
            ("donor 1 plus 2", 9, 1),
            ("donor 1 plus ", 12, 1),
        )
    ] == [0, 3, 12, 20, 10, 19, 15]
    assert ids["012", 15, 2] == 14 and ids["2", 12, 1] == 16
    assert ids["blank", 17, 1] == 3 and ids["blank", 14, 1] == 0
    for i, p in enumerate(paths):
        print(
            i, len(p) - 1, "contacts", len(examples[p]), "occurrences", examples[p][0]
        )
    return paths, bills, probes


def short(u):
    if u == W:
        return "W"
    return str(u) if u < 1000 else str(u)[-3:]


def steps(p):
    # The launch has its own directed cost. Every other contact carries
    # the preceding incoming address, including any turn at W.
    return [(p[0], p[1])] + [p[i - 1 : i + 2] for i in range(1, len(p) - 1)]


def tables(paths):
    names = {u: short(u) for p in paths for u in p}
    lookup = {s: u for u, s in names.items()}
    assert len(lookup) == len(names)
    domain = set().union(*(steps(p) for p in paths))
    assert len(domain) == 126
    result = defaultdict(dict)
    with (HERE / "durations.csv").open() as stream:
        reader = csv.reader(stream)
        columns = next(reader)[3:]
        for a, b, c, *values in reader:
            t = tuple(lookup[key] for key in (a, b, c))
            assert t in domain and t[1] != W
            for key, value in zip(columns, values, strict=True):
                assert t not in result[key] and int(value) >= 1
                result[key][t] = int(value)
    return result


def duration(p, table):
    return sum(table.get(k, 1) for k in steps(p))


def lower(paths, longer, shorter, count):
    assert len(longer) == len(shorter)
    plus = Counter(k for i in longer for k in steps(paths[i]))
    minus = Counter(k for i in shorter for k in steps(paths[i]))
    assert sum((plus - minus).values()) == count
    assert minus - plus == {paths[0]: 1}
    assert tuple(map(short, paths[0])) == ("W", "049", "W")


def rank(rows):
    pivots = {}
    for row in rows:
        v = dict(row)
        while v:
            k = min(v)
            if k not in pivots:
                pivots[k] = v
                break
            scale = Fraction(v[k], pivots[k][k])
            for j, x in pivots[k].items():
                v[j] = v.get(j, 0) - scale * x
                if v[j] == 0:
                    del v[j]
    return len(pivots)


def check():
    paths, bills, probes = read()
    costs = tables(paths)
    for long, short_ids, count in (
        ([20], [0], 73),
        ([10, 19], [0, 3], 91),
        ([10, 15, 19], [0, 3, 12], 97),
    ):
        lower(paths, long, short_ids, count)
    for cap, lo, hi in [(1, 2, 74), (55, 56, 74), (79, 80, 86), (97, 98, 98)]:
        table = {} if cap == 1 else costs[f"all{cap}"]
        assert max(table.values(), default=1) == cap
        times = [duration(p, table) for p in paths]
        assert (min(times), max(times)) == (lo, hi)
        assert hi - lo == max(0, 73 - cap, Fraction(91 - cap, 2), Fraction(97 - cap, 3))
        print("cap", cap, "range", lo, hi)

    for bill, size, cap, long, short_ids in (
        (3, 10, 33, [14], [0]),
        (4, 16, 91, [10, 19], [0, 3]),
        (5, 10, 43, [16], [0]),
        (6, 6, 3, [3], [0]),
    ):
        sample = bills[bill]
        assert len(sample) == size
        assert all(paths[i] in sample for i in long + short_ids)
        lower(paths, long, short_ids, cap)
        table = costs[f"bill{bill}"]
        assert max(table.values()) == cap
        assert {duration(p, table) for p in sample} == {cap + 1}
        print("bill", bill, "classes", size, "least cap", cap)

    # Keep the incoming door at W on the cumulative probes.
    for (label, j), p in probes.items():
        cuts = [i for i, u in enumerate(p) if u == W]
        for n, stop in enumerate(cuts[1:], 1):
            route = p[: stop + 1]
            assert duration(route, costs["all97"]) == 98 * n
            assert sum(t[1] == W for t in steps(route)[1:]) == n - 1
        if label in ("012", "donor 1 plus 0,2") and j in (9, 12):
            assert len(cuts) - 1 == (3 if j == 9 else 2)
            assert (
                cuts[-1]
                == {
                    ("012", 9): 8,
                    ("012", 12): 6,
                    ("donor 1 plus 0,2", 9): 42,
                    ("donor 1 plus 0,2", 12): 4,
                }[label, j]
            )

    # Two independent exact balances for fixed contact times. Varying
    # only the internal turns already gives full row rank.
    edges = [Counter(pairwise(p)) for p in paths]
    assert len(set().union(*edges)) == 92
    assert rank(edges) == 19
    assert rank([Counter(steps(p)[1:]) for p in paths]) == 21
    for left, right in (
        ([17, 12, 3], [10, 9, 16]),
        ([19, 14, 11], [18, 15, 13]),
    ):
        assert sum((edges[i] for i in left), Counter()) == sum(
            (edges[i] for i in right), Counter()
        )
    print("Contact rank 19, internal turn rank 21, all 150 cumulative returns checked")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
