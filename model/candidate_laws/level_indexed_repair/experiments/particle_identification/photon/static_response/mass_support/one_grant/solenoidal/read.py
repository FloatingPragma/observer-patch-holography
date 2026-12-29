"""Verify the two oriented currents, independently calibrated signed bids and held probes."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
CHARGE = HERE.parents[4] / "charge"


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def signed(n):
    return (n + 1) % 3 - 1


def check():
    d = load(HERE / "books.json.gz")
    old = load(HERE.parent / "level202.json.gz")
    names, chart = d["names"], d["chart"]
    assert names[:15] == old["names"]
    fixed, _ = run_path(str(CHARGE / "read.py"))["calibrate"](
        load(CHARGE / "books.json.gz")
    )
    q = [signed(fixed.get(u, 0)) for u in names]
    assert q[:12] == [0, -1, 0, 1, 0, -1, -1, 0, 0, 0, 0, 0]

    def tickets(book):
        sent, got = Counter(), Counter()
        assert len(dict(book)) == len(book)
        for u, s in book:
            for k in bytes.fromhex(s):
                assert k < 6
                if k < 3:
                    sent[u, chart[u][0][k]] += 1
                else:
                    got[chart[u][1][k - 3], u] += 1
        assert sent == got
        return sent

    def quote(u, bid):
        status, words = bid
        assert status in (0, 8) and len(words) == 2
        (side,) = bytes.fromhex(dict(words)[u])
        v = chart[u][0][side]
        assert tickets(words) == {(u, v): 1}
        return int(status == 8), side

    def read_inventory(u, bid):
        price, side = quote(u, bid)
        assert price == 1  # one resident, zero surplus at these cuts
        dirs = chart[u][0]
        return signed(q[u] + sum(q[u] - q[v] for v in dirs[:side]))

    all_routes = {}
    traces = {}
    clocks = []
    directed = ([0, 5, 4, 3, 2, 1, 0], [0, 1, 2, 3, 4, 5, 0])
    for opening in range(3):
        case = d["cases"][str(opening)]
        path = [0]
        for loop in directed[opening:]:
            path.extend(loop[1:])
        path.append(6)

        # Rebuild each local word in sequence, including interspersed motor
        # receipts on the exterior catcher. The reference clock is science-first.
        def read_path(words, part, supplement=None):
            trail = [[] for _ in names]
            for u, v in zip(part, part[1:]):
                trail[u].append(chart[u][0].index(v))
                trail[v].append(3 + chart[v][1].index(u))
            obs = [[] for _ in names]
            for u, t in words:
                for k in bytes.fromhex(t):
                    if u == 12 or (k >= 3 and chart[u][1][k - 3] == 12):
                        continue
                    obs[u].append(k)
            assert trail == obs
            assert tickets(words).total() == len(part) - 1 + (supplement or 0)

        trace = {}
        for s, cut in case["cuts"].items():
            step = int(s)
            part = path[: 1 + step - 6 * opening]
            read_path(cut["science_and_clock"], part, 3 * step)
            trace[step] = tuple(
                read_inventory(i, b) for i, b in zip((2, 3), cut["bids"], strict=True)
            )
            for i, b in zip((1, 3, 8), cut["blank"], strict=True):
                assert quote(i, b)[0] == 1
            first = tickets(cut["probe"]["question"])
            ((edge, n),) = first.items()
            expected = (1, 3, 8)[min(step // 6, 2)]
            assert edge == (2, expected) and n == 1
            for i, b in zip((1, 3, 8), cut["probe"]["prices"], strict=True):
                price, side = quote(i, b)
                blank = cut["blank"][(1, 3, 8).index(i)]
                assert quote(i, blank)[1] == side
                assert price == int(i != expected)
        read_path(case["closing"], path, 48)
        clocks.append(dict(case["closing"])[6])
        rays = []
        for i, words in enumerate(case["probes"]):
            probe = [0, 5, 11] if i == 0 else [i, i + 6]
            read_path(words, probe)
            rays.append(words)
        all_routes[opening] = rays
        traces[opening] = trace
    assert all(cl == clocks[0] for cl in clocks)
    assert all(r == all_routes[0] for r in all_routes.values())
    h = OLD["roots"]().index((0,) * 6)
    orig = old["books"][old["runs"]["science-first"][6 * h]]
    closed = dict(d["cases"]["0"]["closing"])
    assert all(closed.get(i, "") == words for i, words in enumerate(orig))
    assert sum(1 for k in bytes.fromhex(clocks[0]) if chart[6][1][k - 3] == 12) == 16
    assert [chart[6][1][k - 3] for k in bytes.fromhex(clocks[0])] == [12] * 13 + [0] + [
        12
    ] * 3
    two = traces[0]
    result = []
    for i, loop in enumerate(directed):
        current = Counter(zip(loop, loop[1:]))
        incoming = Counter(v for u, v in current.elements())
        outgoing = Counter(u for u, v in current.elements())
        assert incoming == outgoing == Counter(range(6))
        # Weigh each paid receipt by its independently calibrated receptor.
        localized = Counter()
        for u, v in current.elements():
            localized[u] -= q[v]
            localized[v] += q[v]
        measured = tuple(
            signed(b - a) for a, b in zip(two[6 * i], two[6 * (i + 1)], strict=True)
        )
        assert measured == tuple(signed(localized[u]) for u in (2, 3))
        result.append(measured)
    assert result == [(1, 1), (-1, 1)]
    assert len({((a - b) % 3, (a + b) % 3) for a in range(3) for b in range(3)}) == 9
    # A delayed fresh admission with the surveyed ready doors reproduces the
    # local post-lap measurement at the same clock mark.
    for opening, trace in traces.items():
        assert all(value == two[t] for t, value in trace.items())
    result2 = run_path(str(HERE / "balance.py"))["verify"](
        d, old, OLD, q, tickets, quote
    )
    return result, result2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(
        "Two signed lap readings",
        check(),
        ". Three matched captures and 18 closing probes.",
    )
