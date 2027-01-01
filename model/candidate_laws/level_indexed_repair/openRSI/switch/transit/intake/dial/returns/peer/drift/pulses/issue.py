"""Which outgoing entry at 71 must contribute to two observers' pulse dates?"""

from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

W = run_path(str(Path(__file__).resolve().parents[4] / "radar/within.py"))
D = W["D"]
EARLIER = "88b80433f13e6611850e16483a3778e2e8cf3989a9743e1500f12b10839faea9"


def width(row, p, q, c):
    """Width of the offset interval in integer units. No rounding."""
    a, b, low, high = row[:4]
    assert len(a) == len(low) == len(high)

    def value(t):
        return 10000 * sum(t[:3]) + c * t[3]

    x = [p * i + value(t) for i, t in enumerate(a)]
    y = [q * j + value(t) for j, t in enumerate(b, 1)]
    assert all(t < u for z in (x, y) for t, u in zip(z, z[1:]))
    lower = max(y[j - 1] - x[i] for i, j in enumerate(low) if j)
    upper = min(y[j - 1] - x[i] for i, j in enumerate(high) if j)
    return upper - lower


def receipt_lengths(row, w):
    post = [0, *accumulate(incoming for incoming, _ in w[71])]

    def replace(z):
        return [(*t[:3], post[t[3]]) for t in z]

    return replace(row[0]), replace(row[1]), *row[2:4]


def dispatch_bounds(w, sink):
    """Check latest ancestors and earliest descendants in BOTH pulse trains."""
    graph = D["N"]["R"]["H"]["graph"](w, sink)

    def places(u, entry):
        return [(u, i) for i, e in enumerate(w[u]) if e == entry]

    def past(event):
        seen = set()
        stack = [event]
        while stack:
            for parent in graph[stack.pop()]:
                if parent not in seen:
                    stack.append(parent)
                    seen.add(parent)
        return seen

    a = places(131, (1, 170))
    b = places(170, (1, 135))
    send = places(170, (0, 131))
    for i, j in ((17, 21), (28, 32)):
        issue = send[i - 1]
        ancestors = past(issue)
        for train, n in ((a, i - 1), (b, j)):
            assert train[n - 1] in ancestors and train[n] not in ancestors
            assert issue in past(train[n]) and issue not in past(train[n - 1])


def lower_witness(earlier):
    key = "A/paired7-44-71"
    w, r, marks = next((w, r, m) for k, w, r, m in D["panels"]("paired") if k == key)
    row = D["projection"](w, r, marks)
    assert json.loads(json.dumps(row)) == earlier["paired"][key][:4]
    D["tie"](row, 17, 21, "B")
    D["tie"](row, 24, 29, "B")
    a, b, _, high = row
    assert high[19] == 24
    assert a[19] == (204, 136, 260, 268)
    assert b[23] == (204, 136, 260, 269)
    assert w[71][268] == (0, 100)
    credits = receipt_lengths(row, w)
    assert credits[0][19] == credits[1][23] == (204, 136, 260, 127)


def check():
    assert D["READERS"] == (77, 106, 50, 71)
    earlier = D["archive"]("compared", EARLIER)
    all_rows = {}
    for group, cases in earlier.items():
        for key, row in cases.items():
            prep = D["setting"](group, key)
            assert all_rows.setdefault(prep, row[:4]) == row[:4]
    assert len(all_rows) == 3257
    for i, j, first in ((10, 13, "A"), (17, 21, "B"), (23, 28, "A")):
        D["tie"](earlier["0"]["B/7"], i, j, first)
    lower_witness(earlier)

    seen = set()
    tied = set()
    for key, w, r, marks in D["panels"]("within"):
        pair = tuple(map(int, key.split("-")[1:]))
        assert key == "B/fresh7-%d-%d" % pair
        seen.add(pair)
        prep = D["setting"]("paired", key.replace("fresh", "paired"))
        assert prep not in all_rows
        row = D["projection"](w, r, marks)
        all_rows[prep] = row
        credit = receipt_lengths(row, w)
        assert width(credit, 23, 20, 10000) > 0
        if credit[0][27] == credit[1][32]:
            tied.add(pair)
        if 46 in pair:
            a, b, low, high = row
            assert W["observe"](w, marks) == W["EXPECTED"]
            D["tie"](row, 10, 13, "A")
            D["tie"](row, 17, 21, "B")
            assert (high[15], low[27], high[26]) == (20, 32, 33)
            dispatch_bounds(w, r["sink"])
            if pair != (0, 46):
                assert sum(b[32][:3]) - sum(a[27][:3]) >= 17
                assert b[32][3] > a[27][3]
        if pair == (0, 46):
            D["tie"](row, 2, 3, "B")
            # Keep every entry except issues from 71 to 100.
            kept = [0, *accumulate(e != (0, 100) for e in w[71])]

            def reduced(t):
                return (*t[:3], kept[t[3]])

            local = ([reduced(t) for t in a], [reduced(t) for t in b], low, high)
            assert width(local, 8, 7, 10000) == width(local, 5, 4, 10000) == 0
            assert width(local, 23, 20, 10000) > 0
            assert a[27] == (270, 190, 334, 335)
            assert b[32] == (270, 190, 334, 336)
            assert w[71][335] == (0, 100)
            assert credit[0][27] == credit[1][32] == (270, 190, 334, 161)
    assert seen == W["PAIRS"] and len(seen) == 18
    assert tied == {pair for pair in seen if 46 not in pair} | {(0, 46)}
    assert len(all_rows) == 3275
    print(
        len(all_rows),
        "settings. Receipt-only at 71 fits all 18 new trials,",
        len(tied),
        "last ties.",
    )
    for p, q, c in ((8, 7, 3), (7, 6, 3), (23, 20, 10), (46, 40, 19)):
        least = min(width(row, p, q, c) for row in all_rows.values())
        print((p, q, c), "minimum offset width", least)
        if c == 3 * (p - q):
            assert least == 0
        else:
            assert least > 0 and c > 3 * (p - q)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
