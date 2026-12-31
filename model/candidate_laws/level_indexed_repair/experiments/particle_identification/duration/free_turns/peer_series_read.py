"""Transfer a differential duration between two clocks on a single paid flight."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import sys

D = run_path(str(Path(__file__).with_name("peer_phase_read.py")))
K, L, W, V, P, Z, X, Y, MEET = (D[k] for k in ("K", "L", "W", "V", "P", "Z", "X", "Y", "MEET"))
path, span, panels = (D[k] for k in ("path", "span", "panels"))
PINS = {
    "double": "baf60aef89584eaf23ca02ca624082b0b9466d24c2329fadacd9ac8958b720d0",
    "move": "9bf006be38c98fa033bb1b6efb3aa114dcbe00848b1bb2c440bd0daaa0581b99",
    "fourth": "39d8e2b8780be1556f004d1675725a4c953c2ec276940952f4f323fda42fd177",
    "series": "8ff88d2cfdc5b767d52f4ff52120abaa80c942e44545d84ff4ec2433d8e06f3b",
    "refit": "f1213e53dfe6b176f5d3f419d4426f434e463b71759b23248b8b253b328de847",
}
GATE, END = (176, 221, 1), (178, 225, 1)
U, VEND = (264, 215, 1), (260, 215, 1)
START, BACK = (170, 135, 1), (100, 135, 1)


def mounted(row, grants):
    assert row["grants"] == grants
    assert row["fill"] == [[266, 0, 1]]
    # The prepayment before mounting is at the empty contact, page zero.
    return dict(row, grants=row["fill"] + grants)


def clocks(chart, cases, times):
    units, paired = {}, {}
    for m in range(17, 21):
        row = mounted(cases["move"][f"solo/{m}"], [[264, 8, 1]])
        units[m] = path(panels(chart, row), U, VEND)
    assert [len(cases[k]) for k in ("double", "move", "fourth")] == [16, 20, 8]
    for name in ("double", "move", "fourth"):
        first, extra = name == "double", name == "fourth"
        for j in range(5, 7 if extra else 9):
            n = j+int(extra)
            match = 19 - int(first) - int(j == 7) + int(extra)
            for m in range(17, 21):
                row = mounted(cases[name][f"{j}/{m}"], [[221, 13, 3], [44, 148 if first else 146, 1]])
                adj = panels(chart, row)
                opening = K["opening"]
                if first:
                    # The expected meeting at 174 failed on every opening.
                    opening(chart, row, 174, 143, (135,), 135, (219,))
                    opening(chart, row, 135, 170, 174, (174,), (100,))
                else:
                    opening(chart, row, 174, 135, 143, (135,), (219,))
                opening(chart, row, 16, 7, 29, (7,))
                intake = (221, 225) if m == match else (225 if m < match else 221,)
                opening(chart, row, 178, 221, (221,), 221, (139,), *intake, (225,))
                assert path(adj, X, Y) == times[n]
                assert path(adj, U, VEND) == units[m]
                if m != match:
                    continue
                left = span(adj, GATE, X, Y, MEET, (221, 178, 3), END)
                right = span(adj, GATE, U, VEND, (225, 178, 1), END)
                assert left >= times[n] and right >= units[m]
                paired[name, j] = n, m, left-times[n], right-units[m]

    # Subtract two equalities of durations at a time. Every term outside
    # the two clocks cancels, including the late change of payer at 221.
    def compare(a, b):
        n, m, *rest = paired[a]
        assert paired[b] == (n+1, m+1, *rest)
        return m

    assert compare(("double", 7), ("double", 8)) == 17
    assert compare(("move", 7), ("move", 8)) == 18
    for j in (5, 6):
        assert compare(("move", j), ("fourth", j)) == 19
    return units


def assay(chart, row, *, close=False, extra=False):
    """Match the withdrawal tests to numbered receipts in one delivered route."""
    chart = D["roster"](chart)
    follow = W["C"]["R"]["follow"]
    route = follow(chart, row["books"], 170)
    stops = [START, U, VEND, X, Y, BACK]
    if close:
        stops.extend([(170, 135, 2), (264, 215, 2)])
    if extra:
        stops[2:2] = [(217, 172, 1), (211, 166, 1)]
        stops.extend([(217, 172, 2), (211, 166, 2)])
    index, offsets = 0, {135: 45, 215: 15, 52: 77, 172: 12, 166: 24}
    assert len(row["cuts"]) == len(stops)
    occurrences = Counter()
    marks = {}
    for i, pair in enumerate(zip(route, route[1:]), 1):
        occurrences[pair] += 1
        marks[(*pair, occurrences[pair])] = i
    for mark in stops:
        _, b, _ = mark
        assert marks[mark] > index
        index = marks[mark]
        visit = route[:index+1].count(b)
        cut = row["cuts"][f"{b}/{visit}"]
        pre, arms = cut["prefix"], cut["arms"]
        assert follow(chart, pre, 170) == route[:index+1]
        version = offsets[b]+len(bytes.fromhex(pre[str(b)]))
        assert cut["home"] == b and cut["version"] == version
        ticket = [b, version, 1]
        original = arms["original"]
        assert W["join"](pre, original["suffix"]) == row["books"]
        assert arms["parked"]["suffix"] == {} and original["suffix"]
        assert arms["replaced"]["suffix"] == original["suffix"]
        assert set(arms) == {"original", "parked", "replaced"}
        for mode, arm in arms.items():
            assert arm["parked"] == (None if mode == "original" else ticket)
            assert arm["replacement"] == (ticket if mode == "replaced" else None)
            price = arm["price"]
            assert price["bids"] == [[ticket] if mode == "parked" else [],
                                     [[b, version+1, 1]], [[b, version+2, 1]]]
            assert price["books"] == original["price"]["books"]
            sent, _, _ = W["C"]["R"]["local_clocks"](chart, price["books"])
            assert set(sent) == {(b, v) for v in chart[b][0]}
            assert len(price["books"][str(b)]) == 6
            W["C"]["R"]["local_clocks"](chart, W["join"](W["join"](row["paid"], pre), price["books"]))
    return index


def flights(chart, cases, times, units):
    assert len(cases["series"]) == len(cases["refit"]) == 16
    outside = offset = None
    for n in range(10, 14):
        for m in range(17, 21):
            key = f"{n}/{m}"
            old = cases["series"][key]
            fixed = cases["refit"][key]
            assert old["paid"]["172"] == "0204" and fixed["paid"]["172"] == "030204"
            assert fixed["actions"][0][0][0] == 133 and fixed["actions"][0][1] == 172
            assert old["cuts"]["135/2"]["prefix"] == fixed["cuts"]["135/2"]["prefix"]
            assert old["books"] != fixed["books"]
            for row in (old, fixed):
                adj = panels(chart, mounted(row, [[170, 33, 1]]))
                total = span(adj, START, U, VEND, X, Y, BACK)
                assert sum(total.values()) == assay(chart, row)-1
                K["opening"](chart, row, 135, 170, (174,), 100)
                t, q = path(adj, X, Y), path(adj, U, VEND)
                assert t == times[n] and total >= t+q
                residual = total-t-q
                if outside is None:
                    outside = residual
                assert outside == residual
                if row is fixed:
                    assert q == units[m]
                else:
                    delta = V["diff"](q, units[m])
                    assert Counter(delta.values()) == {1: 4, -1: 4}
                    assert all(172 in (label[1], label[3]) for label in delta)
                    if offset is None:
                        offset = delta
                    assert delta == offset


def reading(chart, words):
    """Call only homes that the previous payment positively identifies."""
    def hear(home, payer):
        tape = bytes.fromhex(words[str(home)])
        out, incoming = chart[home]
        assert tape[0] == 3+incoming.index(payer)
        return tape, out

    def before_return(home, payer):
        tape, out = hear(home, payer)
        cut = tape.index(out.index(payer))
        return [out[t] for t in tape[:cut] if t < 3]

    # 184 sends directly to 231 on the shortest route. No need to
    # infer that a silent 145 was listening.
    tape, out = hear(184, 147)
    first = out[tape[1]]
    assert first in (145, 231)
    n = 0 if first == 231 else 1 + len(before_return(145, 184))
    branch = before_return(205, 164)
    m = len(branch)
    if 160 in branch:
        m += len(before_return(160, 205))
    return n + m


def visible(chart, cases):
    for group in ("series", "refit"):
        reports = cases[group]
        for home in ("135", "215", "52"):
            assert len({r["books"][home] for r in reports.values()}) == 1
        results = Counter()
        for key, row in reports.items():
            n, m = map(int, key.split("/"))
            for words in (row["cuts"]["135/2"]["prefix"], row["books"]):
                # No preparation, timing labels, setting or elapsed silence.
                panel = {h: words[h] for h in ("184", "145", "205", "160") if h in words}
                assert reading(chart, panel) == (n-10)+(m-17)
            results[reading(chart, panel)] += 1
        assert [results[i] for i in range(7)] == [1, 2, 3, 4, 3, 2, 1]


def check():
    chart, *_ = Z["inputs"]()
    times = D["earlier"](chart)
    cases = {k: P["new_cases"](chart, k, pin) for k, pin in PINS.items()}
    units = clocks(chart, cases, times)
    flights(chart, cases, times, units)
    visible(chart, cases)
    print("Three increments at 215. Two clocks on each of 32 flights. All 192 work comparisons.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        sys.exit("Enable assertions. No arguments needed.")
    check()
