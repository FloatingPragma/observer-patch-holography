"""Check the two waits at 110 using only matched payments and observer books."""

from collections import Counter
from fractions import Fraction as F
from graphlib import TopologicalSorter
from hashlib import sha256
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
DIAL = HERE.parent
MARK = run_path(str(DIAL / "marks/check.py"))
FORK = run_path(str(DIAL / "fork/check.py"))
RECT = run_path(str(DIAL / "rectangle.py"))
add = FORK["add"]
R = FORK["R"]
rt = FORK["rt"]
PAIRS = ((110, 79), (108, 79), (170, 147), (56, 147), (110, 147), (4, 75), (4, 227))


def passive(full, pred, records):
    """Compare every registered entry in both directions, including the opening."""
    assert set(records) == {f"{u}-{v}" for u, v in PAIRS}
    order = list(TopologicalSorter(pred).static_order())
    for source in {v for pair in PAIRS for v in pair}:
        values = {}
        for event in order:
            u, i = event
            values[event] = max((values[p] for p in pred[event]), default=0) + int(
                u == source and full[u][i][0]
            )
        for u, v in PAIRS:
            if source in (u, v):
                other = v if u == source else u
                trace = [
                    values[other, i] for i, (inc, _) in enumerate(full[other]) if inc
                ]
                assert records[f"{u}-{v}"][str(other)] == trace


def counts(full, pred, edges, iv, arm, records):
    """All 241 possible writers, even if not together available in one run."""
    credits = [(110, i) for i, (inc, _) in enumerate(full[110]) if inc]
    assert len(credits) == 31

    def latest(n):
        past = MARK["R"]["reached"](pred, credits[n - 1])
        return Counter(u for u, i in past if full[u][i][0])

    def gain(i):
        return latest(i + 1) - latest(i)

    assert len(full) == 241
    # The same two issues are separated by a new receipt only on the later trip.
    stop79 = [j for j, (inc, _) in enumerate(full[79]) if inc]
    j, k = stop79[34], stop79[45]
    assert tuple(full[79][j - 1 : j + 3]) == ((1, 52), (1, 110), (0, 108), (0, 110))
    assert tuple(full[79][k : k + 4]) == ((1, 110), (0, 108), (1, 108), (0, 110))
    short, long = gain(21), gain(30)
    assert long == {79: 2, 108: 1, 110: 1}
    assert long - short == {108: 1} and short[79] == 3
    direct = records["110-79"]["110"]
    assert [direct[i - 1] for i in (21, 22, 30, 31)] == [32, 35, 45, 47]
    assert [records["110-79"]["79"][i - 1] for i in (35, 46, 47)] == [21, 30, 30]
    assert records["108-79"]["108"][39] == 46
    assert records["108-79"]["79"][45:47] == [39, 40]
    walks = [
        [(110, 21), (79, 35), (110, 22)],
        [(110, 30), (79, 46), (108, 40), (79, 47), (110, 31)],
        [(110, 13), (147, 5), (110, 14)],
    ]
    for path in walks:
        assert all((a, b) in edges for a, b in zip(path, path[1:]))
    assert iv(110, 21, 22) == iv(79, 46, 47) == 1
    assert iv(110, 30, 31) == 2
    assert iv(110, 15, 16) == 3
    i = 12 if arm == "A" else 16
    assert gain(i) + gain(23) >= Counter({110: 2, 79: 2, 108: 3})
    total = gain(15) + sum([gain(i) + gain(23)] * 3 + [short] * 5, Counter())
    assert all(total[s] >= 12 * long[s] for s in full)
    assert [total[s] for s in (79, 108, 110)] == [24, 12, 12]
    assert F(24 - 17, 24 + 17) == F(7, 41)


def polygon(pred, raw, rc, cold):
    """Check every extremal B witness on the entire partial order."""
    data = json.loads((HERE / "vertices.json").read_text())
    assert [(x, y) for x, y, _ in data] == [(1, 0), (4, 0), (4, 1), (2, 3), (1, 3)]
    for x, y, entries in data:
        # The shared weak-date solver defaults to a price of four.
        costs = {(u, v): 4 * w for u, v, w in entries}
        assert len(costs) == len(entries) and min(costs.values()) >= 0
        (dates,) = RECT["common_dates"](pred, raw, cold, [costs])

        def gap(i, j):
            return dates[rc[110, j]] - dates[rc[110, i]]

        assert (gap(21, 22), gap(12, 13), gap(13, 14)) == (8, 8 * x, 8 * y)
    # For q=x/y intersect the open polygon with that ray.
    for q, lo, hi in [(2, F(1, 2), F(5, 3)), (23, F(1, 23), F(4, 23))]:
        assert lo == F(1, q)
        assert hi == min(F(4, q), F(5, q + 1), F(3))
    assert (F(3, 14) - F(27, 161)) / 2 == F(15, 644)


def compare(panel, arm, records, full, graph):
    pred, succ, rc, raw, cold = RECT["EDGE"]["expanded"](panel)
    named = {event: k for k, event in rc.items()}
    assert len(named) == len(rc)
    edges = sorted((named[a], named[b]) for a, b in raw)
    iv, zero, _, impose = FORK["quotient"](edges)
    basis = {}
    path, roots = RECT["CLOSE"]["forest"](raw, basis)
    assert len(set(roots.values())) == 1 and set(path) == set(named)
    RECT["CLOSE"]["fit"](pred, succ, raw, path, roots, signs=(0,))

    def span(u, i, j):
        return add(path[rc[u, j]], path[rc[u, i]], -1)

    def equals(form, n):
        # zero() works on perturbations about the unit-per-direction witness.
        assert sum(form.values()) == 2 * n
        assert zero(add(form, R, -n))

    x, y = span(110, 12, 13), span(110, 13, 14)
    equals(add(y, rt(110, 147), -1), 0)
    equals(add(add(y, rt(147, 184)), rt(184, 145)), 3)
    equals(add(x, span(147, 5, 6)), 8)
    equals(add(y, span(147, 7, 8)), 6)
    equals(add(span(147, 8, 9), y, -1), 1)
    assert iv(147, 6, 7) == 12 and iv(147, 7, 9) == 7
    equals(
        add(
            span(110, 12 if arm == "A" else 16, 13 if arm == "A" else 17),
            span(110, 23, 24),
        ),
        3,
    )
    if arm == "B":
        assert len(pred) == 9801 and len(edges) == 4801
        assert iv(110, 12, 15) == 5
        equals(add(x, span(110, 16, 17), -1), 1)
        equals(add(x, span(110, 23, 24)), 4)
        polygon(pred, raw, rc, cold)
    counts(full, graph, edges, iv, arm, records)

    # The same clocks at both ends of [7,9] agree on the outer duration.
    assert records["170-147"]["147"][5:9] == [18, 28, 33, 34]
    assert records["56-147"]["147"][6:9] == [30, 33, 34]
    assert records["110-147"]["147"][6:9] == [19, 19, 22]
    assert records["110-147"]["110"][11:14] == [2, 2, 5]
    assert [iv(170, 18, 28), iv(170, 28, 33), iv(170, 33, 34)] == [12, 4, 3]
    assert [iv(56, 30, 33), iv(56, 33, 34)] == [5, 2]
    # Change of report age over the same receiver interval differs by R.
    r = span(147, 7, 8)
    equals(add(add(r, span(170, 28, 33), -1), add(r, span(56, 30, 33), -1), -1), 1)

    # Control at 4 under the additional equal-round hypothesis.
    assert [records["4-75"]["4"][i - 1] for i in (8, 10, 11)] == [44, 70, 80]
    assert [records["4-227"]["4"][i - 1] for i in (9, 11, 12)] == [3, 6, 9]
    assert [iv(75, 44, 70), iv(75, 70, 80), iv(227, 3, 6), iv(227, 6, 9)] == [
        23,
        10,
        15,
        19,
    ]
    pairs = {(a[0], b[0]) for a, b in edges}
    for u, v in sorted(pairs):
        if u < v and (v, u) in pairs:
            impose(rt(u, v))
    assert iv(4, 10, 11) is None
    a, b, c = iv(4, 8, 10), iv(4, 9, 10), iv(4, 9, 12)
    result = F(10 * a, 23), F(15 * c, 34) - b
    assert result == ((10, F(355, 34)) if arm == "A" else (F(240, 23), 9))


def check():
    assert __debug__
    prior = MARK["READ"]["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    original = decompress((DIAL / "marks/records.json.gz").read_bytes())
    assert (
        sha256(original).hexdigest()
        == "b58efe652eb17cc26bb86dfa70ba63d88122272a84db4086db84bdef3cfd852e"
    )
    initial = json.loads(original)
    records = json.loads((HERE / "registrations.json").read_text())
    assert records["0"] == records["1"]
    panels = list(MARK["R"]["H"]["panels"]())
    for mode in ("0", "1"):
        for i, arm in enumerate(("A", "B"), 2):
            opening = initial[mode]["opening"][arm]
            full, graph = MARK["books"](
                panels[i], prior[mode][arm], opening, mode == "1", arm
            )
            traces = {p: r[arm] for p, r in records[mode].items()}
            passive(full, graph, traces)
            panel = MARK["READ"]["panel"](prior[mode][arm], panels[i], mode == "1", arm)
            compare(panel, arm, traces, full, graph)
            print(
                arm,
                mode,
                "Seven native pairs and clock constraints agree with the replay.",
                flush=True,
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
