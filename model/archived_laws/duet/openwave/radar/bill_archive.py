"""Read the next holder answer on two previously recorded free releases."""

from collections import Counter
from functools import cache
import json
from math import asinh, ceil, expm1, floor, log, log1p, sinh, sqrt

from scipy.stats import beta, fisher_exact

from ..calorimeter.flight import OUT
from ..impulse import bias, flights, read

TURN = 64 * asinh(sqrt(6 / 25) * sinh(1 / 32))


def summary(counts, bill):
    def group(move):
        yes = counts[move, 1]
        return [yes, yes + counts[move, 0]]

    (h, nh), (m, nm) = group(0), group(1)
    estimate = 32 * log((m / nm) / (h / nh))
    return dict(
        hold=[h, nh],
        move=[m, nm],
        estimate=estimate,
        nearest=2 * round((estimate - 1) / 2) + 1,
        expected_bill=bill,
    )


def candidates(interval, width):
    lo, hi = interval
    return [i for i in range(ceil(lo - width), floor(hi + width) + 1) if i % 2]


def first(table, word, after, sign):
    """First joint approval on 0-1 with enough for the largest of the three bills."""
    stock = [18 if j in flights.STAR else 6 for j in range(20)]
    for i, code in enumerate(word):
        k, replies = divmod(code, 32)
        op, homes = table[k]
        if replies + 1 != 1 << len(homes):
            continue
        if op.kind == "reserve":
            a, b = homes[:: 1 - 2 * op.choice]
            if stock[a] > 6:
                stock[a] -= 1
                stock[b] += 1
        if op.kind != "load" or homes != (0, 1) or min(stock[:2]) < 9:
            continue
        if op.choice == int(sign < 0):
            assert i + 1 == len(word)
            return 1, after
        # The hold leaves the sign at 0. Include waits and nonload questions.
        for later in word[i + 1 :]:
            actors = table[later // 32][1]
            if 0 in actors:
                assert actors[0] == 0
                return 0, later & 1
        raise AssertionError("missing answer after hold")
    return None


def flight_panels():
    table = flights.settings()
    panels = []
    for q, st, runs in read.books():
        if q != 18:
            continue
        counts = Counter(
            first(table, word, answer, 1 - 2 * (i % 2))
            for i, (word, answer) in enumerate(runs)
        )
        row = summary(counts, 1 + 2 * st)
        h, nh = row["hold"]
        m, nm = row["move"]
        assert counts[None] + nh + nm == len(runs)
        tail = 0.01 / 12  # three panels, two rates each, two tails

        def bounds(y, n):
            return beta.ppf(tail, y, n - y + 1), beta.isf(tail, y + 1, n - y)

        hl, hu = bounds(h, nh)
        ml, mu = bounds(m, nm)
        interval = [32 * log(ml / hu), 32 * log(mu / hl)]
        exact = fisher_exact([[h, nh - h], [m, nm - m]])
        panels.append(
            dict(
                st=st,
                missed=counts[None],
                **row,
                interval=interval,
                upper_candidates=candidates(interval, 0),
                fisher_equal=float(exact.pvalue),
            )
        )
    return panels


@cache
def repeated():
    """Follow the sign launched at 0 until strict, updating its address on each move."""
    counts = {1: Counter(), -1: Counter()}
    offers = runs = 0
    for sign, rows, _ in bias.trials(bias.DIR / "free_age/release.json.gz", bias.SMALL):
        runs += 1
        offers += len(rows)
        home = 0
        pending = None
        for kind, k, bit, mask, status, *_ in rows:
            actors = (bias.FACES if kind == 1 else bias.PAIRS)[k]
            if home not in actors:
                continue
            side = actors.index(home)
            if pending:
                pool, move = pending
                counts[pool][move, (mask >> side) & 1] += 1
                pending = None
            if OUT[status] == "odd":
                assert kind == 0 and mask == 3
                move = int(2 * bit - 1 == (2 * side - 1) * sign)
                pending = (1 if home == 0 else -1, move)
                if move:
                    home = actors[1 - side]
        assert pending is None and OUT[rows[-1][4]] == "strict"
    assert (offers, runs) == (806997, 6144)
    return counts


def sequential(counts, bill):
    """Invert two one-sided test products. No independence of successive turns."""
    row = summary(counts, bill)
    h, nh = row["hold"]
    m, nm = row["move"]
    window, log_equal = [], []
    a = 0.8
    for stake in (5 / 64, -5 / 64):
        base = (
            m * log1p(stake * (1 - a))
            + (nm - m) * log1p(-stake * a)
            + (nh - h) * log1p(stake * a)
        )
        log_equal.append(base + h * log1p(stake * (a - 1)))
        k = a - expm1((log(400) - base) / h) / stake
        assert 0.5 < k < 2
        window.append(32 * log(k))
    assert window[0] < window[1]
    return dict(
        **row,
        score_window=window,
        log_equal=log_equal,
        candidates=candidates(window, TURN),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    flight = flight_panels()
    age = [sequential(counts, bill) for bill, counts in repeated().items()]
    assert [r["st"] for r in flight] == [1, -1, 0]
    assert [r["nearest"] for r in flight] == [3, -3, 3]
    assert [r["nearest"] for r in age] == [1, -1]
    for r in flight:
        assert r["expected_bill"] in r["upper_candidates"]
        assert len(r["upper_candidates"]) > 1
    assert [r["candidates"] for r in age] == [[-1, 1, 3], [-3, -1, 1]]
    return dict(flight=flight, free_age=age)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
