"""Check cumulative clock readings, causal enclosures and a calibrated reply."""

from fractions import Fraction as Q
from math import lcm
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "check.py"))
C = W["C"]
P = run_path(str(HERE.parent.parent / "feedback/paired.py"))
WEIGHT = Q(1, 2)


def counts(word):
    return sum(x < 0 for x in word), sum(x > 0 for x in word)


def enclosure(raw, count):
    s, g, r = [P["local"](raw, u) for u in (1932, 1945, 1950)]

    def positions(word, payment):
        return [i for i, x in enumerate(word) if x == payment]

    def previous_receipt(word, j):
        return max(i for i in range(j) if word[i] < 0)

    # From the first captured pilot receipt (400) to the one triggering the
    # last reply. The latter reply reaches 1945 before its next normal issue.
    rc = positions(r, -1945)
    ack = positions(r, 1945)
    replies = positions(g, -1950)
    assert len(ack) == len(replies) == count
    dates = [sum(t < j for t in rc) + 399 for j in ack]
    assert dates == [437 + 20 * k for k in range(count)]
    last = rc[dates[-1] - 400]
    assert rc[0] < last < ack[-1]
    a = previous_receipt(g, positions(g, 1950)[0])
    assert g[a] == -1932 and replies[-1] > a
    inner = counts(r[rc[0] + 1 : last + 1])
    outer = counts(g[a + 1 : replies[-1] + 1])
    # A second pair of paid boundaries dates the last relay 1932.
    second = positions(s, 1945)[1]
    prior = previous_receipt(s, second)
    pilot_receipt = positions(g, -1932)[1]
    after = replies[-1] + 1
    assert g[after] == 1932
    seq = g[: after + 1].count(1932) - 1
    last_at_s = positions(s, -1945)[seq]
    assert prior < second < last_at_s and pilot_receipt < replies[-1] < after
    enclosed = counts(g[pilot_receipt + 1 : replies[-1] + 1])
    enclosing = counts(s[prior + 1 : last_at_s + 1])
    return inner, outer, enclosed, enclosing


def instrument_reading(raw, plain, fixed):
    original, _ = C["signed"](plain, False)
    logs, pairs = C["signed"](raw, False)
    event_dates = {}
    scale = (
        lcm(
            *(
                sum(2 if side == "in" else 1 for side, _, _ in w)
                for w in W["LOG"].values()
            )
        )
        * 5000
    )
    assert scale == 12600000
    for u, word in original.items():
        block = W["LOG"][u]
        unit = 2 * scale // sum(2 if e[0] == "in" else 1 for e in block)
        pending = len(block) - 1 - max(j for j, e in enumerate(block) if e[0] == "in")
        previous = -pending * unit
        charge = 0
        for i, (side, peer, k) in enumerate(word):
            if side == "in":
                charge += 2 * unit
                previous = charge
                pending = 0
            else:
                charge += unit
                pending += 1
            event_dates[u, i] = 8 * (fixed[u] + previous + pending)

    def extra(u, side, peer):
        return (u == 1950 and side == "out") or (peer == 1950 and side == "in")

    actual = {}
    extra_receipts = []
    for u in [1950, *[v for v in logs if v != 1950]]:
        pos = 0
        last = None
        for i, (side, peer, detail) in enumerate(logs[u]):
            if not extra(u, side, peer):
                assert original[u][pos] == (side, peer, detail)
                date = event_dates[u, pos]
                pos += 1
            elif u == 1950:
                assert last is not None
                date = last + 1
            else:
                issue = pairs[u, i]
                assert issue in actual
                date = (
                    max(last if last is not None else actual[issue], actual[issue]) + 1
                )
                if u == 1945:
                    extra_receipts.append(date)
            assert last is None or date > last
            last = actual[u, i] = date
        assert pos == len(original.get(u, []))
    assert all(actual[rx] > actual[tx] for rx, tx in pairs.items())
    pilot = [
        actual[1950, i]
        for i, (s, p, _) in enumerate(logs[1950])
        if (s, p) == ("in", 1945)
    ]
    assert set(b - a for a, b in zip(pilot, pilot[1:])) == {8 * scale}
    assert set(event_dates) == {
        (u, i) for u, w in original.items() for i in range(len(w))
    }
    return len(pairs), len(event_dates), len(extra_receipts)


def main():
    raw = C["load"](HERE / "marks.json.gz")
    baseline = {
        u: w * 150
        for u, w in C["load"](HERE.parent.parent / "feedback/period.json.gz").items()
    }
    fixed = W["certificates"](WEIGHT, books=C["load"](HERE.parent / "held.json.gz"))
    totals = {u: counts(P["local"](baseline, u)) for u in (1932, 1945, 1950, 62737)}
    assert totals == {
        1932: (450, 450),
        1945: (150, 900),
        1950: (300, 0),
        62737: (450, 450),
    }
    assert P["local"](baseline, 62737).count(62742) == 150
    known = {
        3: ((77, 6), (42, 234), (41, 228), (115, 117)),
        10: ((217, 27), (119, 654), (118, 648), (325, 327)),
    }
    for n in (1, 2, 3, 10):
        trial = baseline | raw[str(n)]
        readings = enclosure(trial, n)
        if n <= 2:
            # This same exact certificate also exhibits feasible station origins.
            assert (
                W["certificates"](WEIGHT, books=trial, frozen=fixed)[0]
                == 171000 + n * 3
            )
        else:
            assert readings == known[n]
            inner, outer, other, wrap = readings

            def duration(span, rate):
                return rate * (span[0] + WEIGHT * span[1])

            d = duration(inner, 1) - duration(outer, Q(1, 2))
            assert d == Q(1, 2) if n == 3 else d == Q(15, 2)
            assert duration(other, Q(1, 2)) > duration(wrap, Q(4, 9))
        result = instrument_reading(trial, baseline, fixed)
        assert result == (171000 + n * 3, 342000, n)
        print(n, "replies:", readings, "corrected dating:", result, flush=True)

    # The three-reply strict inequalities simplify exactly to
    # 36w² < 7 and 18w² > 8. Either contradicts the other.
    def product(left, right):
        a, b = left
        c, d = right
        return a * c, a * d + b * c, b * d

    def subtract(a, b):
        return tuple(v - w for v, w in zip(a, b, strict=True))

    inner, outer, other, wrap = known[3]
    assert subtract(product(inner, (1, 6)), product(outer, (2, 0))) == (-7, 0, 36)
    assert subtract(product(other, (3, 3)), product(wrap, (1, 6))) == (8, 0, -18)
    assert Q(7, 36) < Q(8, 18)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
