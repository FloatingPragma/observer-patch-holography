"""Use paired reader marks, job purchases and matched deliveries to price a reply."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
DIGEST = {
    "books": "5dd029da6ac37d91d3a2f2e90e69193bd98f972e63b1e9eee416349881e9a053",
    "double": "3006295de7e2436cb6062c8c38fd51ecf358e495055753aacdf901234d1f7905",
}


def archive(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    return json.loads(raw)


def changes(a, b):
    return [(i, x, y) for i, (x, y) in enumerate(zip(a, b, strict=True), 1) if x != y]


def reading(lab, run, q, grant=0):
    p, h, d, s, x, f, y = lab["sites"]
    chart = lab["chart"]
    groups = {
        str(u): bytes.fromhex(run["words"][str(u)]).split(R["TRIPLE"])
        for u in (p, h, d)
    }
    closes = [0]
    for g in groups[str(h)][:94]:
        closes.append(closes[-1] + len(g))
    outward, back = run["marks"]
    m = back[closes[q] - 1]
    assert m > back[closes[q - 1] - 1]
    assert outward[m - 1] == closes[q - 3]
    # Find the first Y receipt carrying the H close, using one-based ordinals.
    answer = bisect_left(outward, closes[q]) + 1
    when = bisect_left(closes, outward[answer - 1])
    assert closes[when] == outward[answer - 1]

    def paid(u, v):
        return int(3 + chart[str(u)][1].index(v) in groups[str(u)][q])

    n = paid(p, f) + paid(d, f)
    # While P and D pay each turn, F's incoming and outgoing blocks alternate.
    word = bytes.fromhex(run["words"][str(f)])
    incoming, outgoing = [], []
    for charge, block in groupby(word, lambda op: op >= 3):
        (incoming if charge else outgoing).append(tuple(block))
        if len(outgoing) == q:
            break
    assert len(incoming) == len(outgoing) == q

    def src(t):
        return {chart[str(f)][1][i - 3] for i in incoming[t - 1]}

    def dst(t):
        return {chart[str(f)][0][i] for i in outgoing[t - 1]}

    assert src(q - 1) == {p, d, y} and src(q) == {p, d}
    assert dst(q - 1) == {p, d, y}
    assert len(dst(q)) == len(outgoing[q - 1]) == 2 + grant
    assert (p in dst(q)) == paid(p, f) and (d in dst(q)) == paid(d, f)
    assert outward[m] == closes[q - 2]
    if y in dst(q):
        assert outward[m + 1] == closes[q - 1]
    assert answer - m == 2 + int(y in dst(q))
    assert answer - m == 4 + grant - n
    return m, answer - m, when - q, closes[q], closes[q - 3]


def controls(first, second, late):
    histogram = Counter()
    marks = 0
    for key, run in late["runs"].items():
        p, h, d, s, x, f, y = late["sites"]
        pair = key[:2]
        prior = (first if pair[0] in "FY" else second)["runs"][pair + "21"]
        prices = prior["bills"]
        outward, back = run["marks"]
        turns = bytes.fromhex(run["words"][str(h)]).split(R["TRIPLE"])
        rows = []
        for q in range(61, 93):
            i = sum(map(len, turns[:q]))
            if back[i - 1] == back[i - 1 - len(turns[q - 1])]:
                continue
            r = reading(late, run, q)
            rows.append(r)
            histogram[r[1]] += 1
            if q <= 68:
                # Earlier P prices shifted four full periods, new D prices.
                bp = R["price"](prices, q - 32) - R["price"](prices, q - 33)
                bd = R["price"](run["bills"], q) - R["price"](run["bills"], q - 1)

                def other(u):
                    g = bytes.fromhex(run["words"][str(u)]).split(R["TRIPLE"])[q]
                    return sum(late["chart"][str(u)][1][op - 3] != f for op in g)

                assert bp + bd + other(p) + other(d) - 2 == r[1]
                marks += 1
        assert len(rows) == 8
        assert rows[-1][0] - rows[0][0] == 21
        assert rows[-1][-1] - rows[0][-2] in (54, 55)
        if p == 662994 and key == "FS56":
            assert rows[0][0] == 45 and rows[-1][0] == 66
            assert (rows[0][-2], rows[-1][-1]) == (125, 180)
    assert marks == 16
    return histogram


def crossing(lab, run):
    """At F locate the two receipts of each sender bracketing Y's launches."""
    p, h, d, s, x, f, y = lab["sites"]
    chart = lab["chart"]
    w = bytes.fromhex(run["words"][str(f)])

    def positions(code):
        return [j for j, op in enumerate(w, 1) if op == code]

    sends = positions(chart[str(f)][0].index(y))
    order = []
    for u in (p, d):
        receives = positions(3 + chart[str(f)][1].index(u))
        # Every Y receipt comes from F. Compare its launch to the matched intake.
        order.append(
            tuple(sends[i - 1] < receives[j - 1] for i, j in ((51, 67), (66, 83)))
        )
    assert order[0] == order[1]
    return order[0]


def audit(lab, ref, site, double):
    p, h, d, s, x, f, y = lab["sites"]
    assert lab["sites"] == ref["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    total = 0
    for pair, q in zip(("FS", "VS"), ((65, 66), (66, 68))[site], strict=True):
        if double and q != 66:
            continue
        early, late = trials = [lab["runs"][pair + key] for key in ("early", "late")]
        for kind in ("early", "late"):
            total += R["replay"](lab, chart, pair + kind, {}, echo=q, double=double)
        base = reading(ref, ref["runs"][pair + "56"], q)
        assert base[1] == (2 if q == 66 else 3)
        for t in (66, 82) if double else (q,):
            for n, run in enumerate(trials):
                grant = int(n == int(t == 82))
                m, elapsed, extra, _, _ = reading(lab, run, t, grant)
                if q == 66:
                    assert (m, elapsed, extra) == (
                        49 if t == 66 else 64,
                        2 + grant,
                        grant,
                    )
                else:
                    assert (m, elapsed, extra) == (base[0], 3, 0)
        diff = {
            u
            for u in early["words"].keys() | late["words"].keys()
            if early["words"].get(u) != late["words"].get(u)
        }
        assert early["marks"][1] == late["marks"][1]
        movement = changes(early["marks"][0], late["marks"][0])
        if q == 66:
            assert diff == {str(f)} and early["bills"] == late["bills"]
            expected = (
                [(51, 134, 137), (66, 172, 169)]
                if not site
                else [(51, 135, 136), (66, 171, 169)]
            )
            assert movement == expected[: 1 + int(double)]
            if double:
                assert crossing(lab, early) == (True, False)
                assert crossing(lab, late) == (False, True)
        else:
            assert not movement and diff == {str(f), str(p if site else d)}

            def purchases(run, t):
                return tuple(v.count("1") for v in run["bills"][str(t)]["requests"])

            for t in (q - 1, q, q + 1):
                change = tuple(
                    b - a
                    for a, b in zip(
                        purchases(early, t), purchases(late, t), strict=True
                    )
                )
                assert change == (((1, 0) if site else (0, 1)) if t == q else (0, 0))
    return total


def check():
    counts = Counter()
    total = 0
    for j, (first, second, late, single, double) in enumerate(
        zip(
            R["archive"](),
            R["archive"]("second"),
            R["archive"]("later"),
            archive("books"),
            archive("double"),
            strict=True,
        )
    ):
        counts.update(controls(first, second, late))
        total += audit(single, late, j, False) + audit(double, late, j, True)
    return total, counts[2], counts[3]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
