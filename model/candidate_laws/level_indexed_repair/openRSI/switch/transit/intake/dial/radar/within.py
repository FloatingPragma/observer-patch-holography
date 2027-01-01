"""Test the two dispatches on independent grants within one opening."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dispatch.py"))
EXTRA = (0, 5, 12, 14, 25, 27, 46)
OLD = {(0, 5), (12, 14), (25, 27)}
PAIRS = set(combinations(EXTRA, 2)) - OLD


def acquire():
    lab = run_path(str(HERE / "dispatch_acquire.py"))
    grants = {
        f"fresh7-{u}-{v}": (
            (46, 14, 1),
            *((None, t, 7) for t in lab["BUYERS"]),
            (None, u, 1),
            (None, v, 1),
        )
        for u, v in sorted(PAIRS)
    }
    rows = {}
    lab["take"](
        rows,
        "B",
        lab["SET"]["SOURCE"]["B"],
        grants,
        None,
        ((170, 131), (50, 131), (170, 71), (170, 77), (106, 131)),
    )
    body = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "within.json.gz"
    if not path.exists():
        with path.open("xb") as f:
            f.write(compress(body, mtime=0))
    assert decompress(path.read_bytes()) == body
    print(len(rows), sha256(body).hexdigest())


D["DIGESTS"]["within"] = (
    "77ee7b178b2f291b239bbe1005a43ab833cb3a14ba48326e401a4b501d74307c",
    18,
)
PAIRED = ((10, 13), (17, 21), (28, 33))
EXPECTED = ((60, 48, 46, 60), (85, 68, 68, 84), (121, 101, 100, 120))


def observe(w, marks):
    a = [i for i, v in enumerate([u for inc, u in w[131] if inc], 24) if v == 170]
    b = [i for i, v in enumerate([u for inc, u in w[170] if inc], 17) if v == 135]
    pair = marks["131"]
    return tuple(
        (a[i - 1], b[j - 1], pair["131"][a[i - 1] - 24], pair["170"][b[j - 1] - 17])
        for i, j in PAIRED
    )


def dates(row, c):
    a, b, low, _ = row[:4]

    def prefix(x):
        return 12 * (x[0] + x[1]) + 30 * x[2] + c * x[3]

    origin = 105 + 2 * (low[9] >= 13)
    return (
        [prefix(t) + 46 * i + origin for i, t in enumerate(a)],
        [prefix(t) + 40 * j for j, t in enumerate(b, 1)],
    )


def gaps(row, c):
    x, y = dates(row, c)
    low, high = row[2:4]
    for timetable in (x, y):
        yield from (t - s for s, t in zip(timetable, timetable[1:]))
    for i, (s, t) in enumerate(zip(low, high, strict=True)):
        if s:
            yield x[i] - y[s - 1]
        if t:
            yield y[t - 1] - x[i]


def limit(row):
    # Prefix lengths are nondecreasing on every ordered pair.
    for v, w in zip(gaps(row, 21), gaps(row, 22), strict=True):
        assert w > 0 and 0 <= v <= w


def signs(row, w, sink):
    """Give quarter-unit dispatch dates and test full ancestry at frozen pulse dates."""
    from graphlib import TopologicalSorter

    graph = D["N"]["R"]["H"]["graph"](w, sink)

    def places(u, entry):
        return [(u, i) for i, e in enumerate(w[u]) if e == entry]

    x, y = dates(row, 30)
    assert x[16] - y[20] == 1 and x[27] < y[32]
    marks = dict(zip(places(131, (1, 170)), (4 * t for t in x), strict=True))
    marks.update(zip(places(170, (1, 135)), (4 * t for t in y), strict=True))
    send = places(170, (0, 131))
    marks[send[16]] = 4 * x[16] - 2
    order = list(TopologicalSorter(graph).static_order())
    for duration in (1, 2, 3):
        marks[send[27]] = 4 * x[27] - duration
        latest = {}
        for event in order:
            before = max((latest[parent] for parent in graph[event]), default=-1)
            if event in marks:
                assert before < marks[event]
            latest[event] = marks.get(event, before)


def check_ratios(w, row, readings, spans):
    """Both candidates give RA < RB < 7/3, contradicting the required ordering."""
    a, b, low, _ = row
    assert low[1] == 3 and a[1] == b[2] == (30, 11, 40, 44)

    def intervals(index):
        x, y, z = (r[index] for r in readings)
        return y - x, z - y

    left, right = intervals(0), intervals(1)
    assert (left, right) == ((25, 36), (20, 33))
    path_a = spans(w, 131, 170, (10, 17, 28))
    path_b = spans(w, 170, 135, (13, 21, 33))
    assert path_a == (42, 74, 116) and path_b == (40, 78, 118)
    for (x, y), (s, t) in ((left, right), (path_a[:2], path_b[:2])):
        assert y * s < t * x and 3 * t < 7 * s


def intervals(w, spans, home, payer, stops):
    """Count receipts, issues and longest payment paths between actual pulses."""
    points = []
    receipts = pulse = 0
    for pos, (incoming, sender) in enumerate(w[home], 1):
        if incoming:
            receipts += 1
            if sender == payer:
                pulse += 1
                if pulse in stops:
                    points.append((receipts, pos - receipts))
    assert len(points) == len(stops) == 4
    counts = tuple(
        tuple(t - s for s, t in zip(values, values[1:]))
        for values in zip(*points, strict=True)
    )
    left = spans(w, home, payer, stops[:3])
    right = spans(w, home, payer, stops[1:])
    assert left[1] == right[0]
    return (*counts, (left[0], left[1], right[1]))


def from_last(w, sink, row):
    """Select the four stops on completed books, without a shared starting mark."""

    def back(home, payer, offsets):
        total = w[home].count((1, payer))
        return tuple(total - n for n in offsets)

    a = back(131, 170, (15, 3, 1, 0))
    b = back(170, 135, (16, 3, 1, 0))
    assert a == (17, 29, 31, 32) and b == (21, 34, 36, 37)
    # All payments between observers are matched internally. The two earliest
    # stops each already reach a post-cut entry on both readers' books.
    issues = Counter(
        (u, v) for u, word in w.items() for inc, v in word if not inc and v != sink
    )
    receipts = Counter((v, u) for u, word in w.items() for inc, v in word if inc)
    assert issues == receipts and len(w) == 319
    low, high = row[2:]
    assert low[a[0] - 1] == b[0] and high[0] == 3 < b[0]
    # Negative control. Move only 170's penultimate stop one payment earlier.
    changed = D["differences"](w, a[-2], b[-2] - 1)
    assert 114 <= len(changed) <= 196
    return a, b, len(changed)


def all_histories(w, spans, a, b):
    """No fixed nonnegative clock weights at either home, even within one trial."""
    for i, j in zip(a, b, strict=True):
        assert not D["differences"](w, i, j)
    ar, ai, ap = intervals(w, spans, 131, 170, a)
    br, bi, bp = intervals(w, spans, 170, 135, b)
    assert ar == ai == (39, 6, 3)
    assert br == (35, 6, 3) and bi == (36, 6, 3)
    # Delta_2 = 2 Delta_3 forces identical weights on the two paths.
    assert ap == bp and ap[1] != 2 * ap[2]
    # Then 12 Delta_3 - Delta_1 = Q has only nonpositive coefficients.
    assert [12 * v[2] - v[0] for v in (ar, ai, br, bi)] == [-3, -3, 1, 0]


def issue_control(spans, expected):
    """Opening A. Test the single issue and then omit its price entirely."""
    key = "A/paired7-44-71"
    w, r, marks = next((w, r, m) for k, w, r, m in D["panels"]("paired") if k == key)
    row = D["projection"](w, r, marks)
    assert json.loads(json.dumps(row)) == expected
    a, b, low, high = row
    assert w[71][268] == (0, 100) and high[19] == 24
    assert a[19] == (204, 136, 260, 268) and b[23] == (204, 136, 260, 269)
    assert D["differences"](w, 20, 24) == {71, 100, 135}
    for i, j in ((13, 16), (14, 17), (17, 21), (22, 26)):
        assert a[i - 1] == b[j - 1] and low[i - 1] == j
        assert len(D["differences"](w, i, j)) == (43 if i == 22 else 0)
    for u, v, stops, counts in (
        (131, 170, (13, 14, 17, 20), ((11, 11), (11, 10), (18, 16))),
        (170, 135, (16, 17, 21, 24), ((10, 10), (10, 10), (18, 18))),
    ):
        assert tuple(x[1:] for x in intervals(w, spans, u, v, stops)) == counts

    def contrast(triple):
        x, y, z = triple
        return -7 * x - 2 * y + 3 * z

    left = intervals(w, spans, 131, 170, (13, 14, 17, 22))
    right = intervals(w, spans, 170, 135, (16, 17, 21, 26))
    assert [contrast(x) for x in left] == [-2, -2, 0]
    assert [contrast(x) for x in right] == [5, 8, 0]


def check_purchase():
    spans = run_path(str(HERE.parent / "returns/peer/relay/contact/paths.py"))["spans"]
    earlier = D["archive"]("compared", D["SUMMARY"])
    for group in earlier.values():
        for row in group.values():
            limit(row)
    test = earlier["paired"]["A/paired7-44-71"]
    issue_control(spans, test)
    for c in (21, 22):
        x, y = dates(test, c)
        assert y[23] - x[19] == c - 21
    # Selection on six earlier records. The fresh test excludes all these pairs.
    for group, tag in (("final", "long7"), ("paired", "paired7")):
        cases = ("12", "27", "46") if group == "final" else ("0-5", "12-14", "25-27")
        for case in cases:
            a, b, low, high = earlier[group]["B/" + tag + "-" + case]
            assert (high[9], low[16], low[27]) == (13, 21, 32)
            assert all(a[i - 1] == b[j - 1] for i, j in PAIRED)
    seen = set()
    tied = Counter()
    shifted = []
    for key, w, r, marks in D["panels"]("within"):
        pair = tuple(map(int, key.split("-")[1:]))
        seen.add(pair)
        row = D["projection"](w, r, marks)
        a, b, low, high = row
        limit(row)
        left, right, changed = from_last(w, r["sink"], row)
        shifted.append(changed)
        all_histories(w, spans, left, right)
        assert observe(w, marks) == EXPECTED
        assert (high[9], low[16], low[27]) == (13, 21, 32)
        assert a[9] == b[12] and a[16] == b[20]
        tied[a[27] == b[32]] += 1
        assert (a[27] == b[32]) == (46 not in pair)
        if 46 not in pair:
            check_ratios(w, row, observe(w, marks), spans)
        if 46 in pair:
            signs(row, w, r["sink"])
        if pair in ((0, 12), (0, 46)):
            assert tuple(marks[str(u)]["131"][121 - 24] for u in (50, 106)) == (
                227,
                120,
            )
            assert tuple(marks[str(u)]["170"][101 - 17] for u in (77, 71)) == (179, 216)
            assert b[32] == (270, 190, 334, 336)
            assert a[27] == (270, 190, 334, 336 - (46 in pair))
            assert w[71][335] == (0, 100)
            if 46 in pair:
                for c in (21, 26, 30):
                    x, y = dates(row, c)
                    assert x[27] - y[32] == 27 - c and x[16] - y[20] == 1
    assert (min(shifted), max(shifted)) == (114, 196)
    assert seen == PAIRS and tied == {False: 6, True: 12}
    print(len(seen), "new trials with all six endpoints and reciprocal marks", tied)
    run_path(str(HERE / "balance.py"))["check"]()
    for script in ("check.py", "control.py", "phases.py", "relay.py", "spacing.py"):
        run_path(str(HERE / "inquiry" / script))["check"]()


def check_gateway_clocks():
    for name in ("gateway/check", "gateway/visits", "gateway/watches"):
        run_path(str(HERE / f"inquiry/{name}.py"))["check"]()


def check_gateway_groups():
    run_path(str(HERE / "inquiry/gateway/groups.py"))["check"]()


def check_gateway_services():
    for name in ("gateway/service_times", "gateway/four"):
        run_path(str(HERE / f"inquiry/{name}.py"))["check"]()


def check_gateway_returns():
    for name in ("gateway/ring", "gateway/nested"):
        run_path(str(HERE / f"inquiry/{name}.py"))["check"]()


def check_clock_arrivals():
    for name in (
        "arrival/read",
        "arrival/return_path",
        "arrival/orders",
        "arrival/ledger",
        "arrival/flip",
        "arrival/contrast",
        "arrival/side",
        "arrival/spans",
        "arrival/threshold",
    ):
        run_path(str(HERE / f"inquiry/{name}.py"))["check"]()


def check():
    check_purchase()
    check_gateway_clocks()
    check_gateway_groups()
    check_gateway_services()
    check_gateway_returns()
    check_clock_arrivals()
    run_path(str(HERE / "inquiry/arrival/waits.py"))["check"]()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit(
            "Enable assertions. Use --acquire to run the native purchases."
        )
    if sys.argv[1:]:
        acquire()
    check()
