"""Compare cumulative paired local words to two independent corrective flights."""

from collections import Counter, defaultdict
from copy import deepcopy
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
load = BASE["load"]
C, V, DRIVER = 389, 390, 153
CUTS = (1, 8, 32, 128, 512)


def openings(chart, sink):
    previous = load(HERE.parent / "books.json.gz")["1478"]
    doors = dict(
        zip(sorted(chart), bytes.fromhex(previous["survey"]["ballots"]), strict=True)
    )
    raw = defaultdict(bytearray)
    for u, d in doors.items():
        BASE["ticket"](chart, sink, raw, u, d)
    BASE["match"](raw, previous["survey"]["books"])
    b = BASE["CounterBook"](chart, sink, doors)
    near = chart[C][0]
    b.setup(1, near[doors[C] :] + near[: doors[C]], previous["1"]["setup"])
    prior = [
        b.flight(u, row)
        for u, row in zip((148, 153), previous["1"]["science"][:2], strict=True)
    ]
    assert prior[0][-1] == sink and prior[1][-1] == 83
    assert set(b.stock.values()) == {1}
    copies = {}
    for label in ("bypass", "issue"):
        pre = deepcopy(b)
        ref = previous["late"][label]
        pre.fund(C if label == "issue" else V, ref["funded"])
        raw = defaultdict(bytearray)
        if label == "issue":
            assert pre.pay(raw, C) == V
        BASE["match"](raw, ref["local"])
        route = pre.walk(V, ref["clearance"])
        assert C not in route and route[-1] == sink and len(route) == 26
        assert set(pre.stock.values()) == {1}
        copies[label] = pre
    left, right = copies.values()
    assert {u for u in chart if left.doors[u] != right.doors[u]} == {C}
    assert chart[C][0][left.doors[C]] == V
    assert right.doors[C] == (left.doors[C] + 1) % 3
    return copies


def hist(book):
    return Counter((int(u), d) for u, h in book.items() for d in bytes.fromhex(h))


def packed(homes, rows):
    assert len(rows) == len(homes)
    output = Counter()
    for u, bins in zip(homes, rows, strict=True):
        assert len(bins) == 6 and all(isinstance(n, int) and n >= 0 for n in bins)
        for d, n in enumerate(bins):
            if n:
                output[u, d] = n
    return output


def check_pairs(chart, sink, record):
    for u, (exits, _) in chart.items():
        for d, v in enumerate(exits):
            if v != sink:
                assert record[u, d] == record[v, 3 + chart[v][1].index(u)]


def free_block(b, dates):
    # With one resident at every working home a single surplus cannot stop
    # at any of them. Trace it from the actual donor until an absorbing door.
    predicted = Counter()
    for date in dates:
        assert b.dates[DRIVER] == date
        u = DRIVER
        while u != b.sink:
            d = b.doors[u]
            v = b.chart[u][0][d]
            b.doors[u] = (d + 1) % 3
            predicted[u, d] += 1
            b.dates[u] += 1
            if v != b.sink:
                predicted[v, 3 + b.chart[v][1].index(u)] += 1
                b.dates[v] += 1
            u = v
    return predicted


def issues(counter):
    return sum(n for (u, d), n in counter.items() if d < 3)


def got(counter, u):
    return sum(counter[u, d] for d in (3, 4, 5))


def audit():
    parent = load(HERE.parents[1] / "books.json.gz")
    chart = {int(u): v for u, v in parent["chart"].items()}
    sink = parent["sink"]
    banks = openings(chart, sink)
    archive = load(HERE / "books.json.gz")
    homes = archive["homes"]
    assert homes == sorted(chart)
    assert set(archive) == {"homes", "issue", "bypass"}
    skips = Counter({(C, chart[C][0].index(V)): 1, (V, 3 + chart[V][1].index(C)): 1})
    cumulative = {k: Counter() for k in banks}
    answers = {}
    start = 0
    for n in CUTS:
        correction, ends, following = {}, {}, {}
        for k, b in banks.items():
            row = archive[k][str(n)]
            assert len(row["dates"]) == n - start
            bins = packed(homes, row["counts"])
            assert bins == free_block(b, row["dates"])
            check_pairs(chart, sink, bins)
            cumulative[k].update(bins)
            fork = deepcopy(b)
            u = C if k == "bypass" else V
            p = fork.flight(u, row["correction"])
            assert p[-1] == sink
            correction[k] = hist(row["correction"]["books"])
            check_pairs(chart, sink, correction[k])
            ends[k] = fork.doors.copy()
            following[k] = fork.flight(148, row["held"])
            assert following[k][-1] == sink
        assert (
            ends["bypass"] == ends["issue"]
            and following["bypass"] == following["issue"]
        )
        # Includes all six types of local words, and each individually observed
        # terminal issue. Actual corrective records are read after the science.
        for u in homes:
            for d in range(6):
                change = cumulative["issue"][u, d] - cumulative["bypass"][u, d]
                explained = (
                    correction["bypass"][u, d] - correction["issue"][u, d] - skips[u, d]
                )
                assert change == explained
        terminal = []
        for counter in cumulative.values():
            arrivals = Counter(
                {
                    (u, d): counter[u, d]
                    for u in homes
                    for d, v in enumerate(chart[u][0])
                    if v == sink
                }
            )
            assert sum(arrivals.values()) == n
            terminal.append(arrivals)
        assert (
            sum((terminal[0] - terminal[1]).values())
            == sum((terminal[1] - terminal[0]).values())
            <= 1
        )
        answers[n] = {
            "science": [issues(cumulative[k]) for k in banks],
            "at148": [got(cumulative[k], 148) for k in banks],
            "corrections": [issues(correction[k]) for k in banks],
            "corrective148": [got(correction[k], 148) for k in banks],
            "relocations": sum((terminal[0] - terminal[1]).values()),
            "held": len(following["issue"]) - 1,
        }
        start = n
    return answers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n, row in audit().items():
        print(n, row)
