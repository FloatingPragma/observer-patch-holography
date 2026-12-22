"""Infer a gap from two account balances. Clock readings are held separately."""

from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from math import asin, acos, cos, log, pi, sin, sqrt

from scipy.stats import beta

from . import predict, read

DELAYS = sorted({n for j in range(1, 10) for n in (2**j - 1, 2**j)})
COUNT = 4096


def cash_interval(paid):
    """Simultaneous two-sided Clopper-Pearson. Cover even the censored tail."""
    tail = 0.01 / (2 * 18)
    if not 0 <= paid <= COUNT:
        raise ValueError("Invalid payment count")
    lower = beta.ppf(tail, paid, COUNT - paid + 1) if paid else 0.0
    upper = beta.isf(tail, paid + 1, COUNT - paid) if paid < COUNT else 1.0
    if lower > pi / 4:
        raise ValueError("Payments incompatible with the lottery response")
    angles = (asin(4 * lower / pi), asin(min(1, 4 * (upper + 1 / 513) / pi)))
    return (float(lower), float(upper)), angles


def clock_interval(counts):
    eps = sqrt(2 * log(2 * 18 * len(DELAYS) / 0.01) / 65536)
    bands = [(0.0, pi)]
    for n, k in zip(DELAYS, counts, strict=True):
        expected = 2 * k / 65536 - 1
        left = acos(min(1, expected + eps))
        right = acos(max(-1, expected - eps))
        keep = []
        for j in range(n):
            x, y = (pi - right, pi - left) if j % 2 else (left, right)
            for a, b in bands:
                l = max(a, (j * pi + x) / n - 1e-12)
                r = min(b, (j * pi + y) / n + 1e-12)
                if l <= r:
                    if keep and l <= keep[-1][1]:
                        keep[-1] = (keep[-1][0], max(r, keep[-1][1]))
                    else:
                        keep.append((l, r))
        bands = keep
    if len(bands) != 1:
        raise ValueError(f"Unresolved clock {bands}")
    return bands[0]


def subtract(first, ref):
    def residual(a, b):
        return 32 * asin(sqrt(max(0.0, sin(a / 32) ** 2 - sin(b / 32) ** 2)))

    if first[1] < ref[0]:
        raise ValueError("Reference above entire moving band")
    return residual(first[0], ref[1]), residual(first[1], ref[0])


def overlap(a, b):
    return min(a[1], b[1]) >= max(a[0], b[0])


def balance_only(receipts):
    """Receipts contain only the two net changes between debit and final repayment."""
    assert len(receipts) == COUNT
    assert all(r in ([0, 0], [-1, 1]) for r in receipts)
    paid = sum(r[1] for r in receipts)
    freq, gap = cash_interval(paid)
    return dict(paid=paid, probability=freq, cash=gap)


@cache
def hops(dest):
    adj = predict.contacts()[0]
    dist = {dest: 0}
    queue = [dest]
    for v in queue:
        for i in adj[v]:
            if i not in dist:
                dist[int(i)] = dist[v] + 1
                queue.append(int(i))
    return dist


def audit(prep, d, records):
    """Check all ordinary transfers against their shared packets, independent of the meter."""
    adj = predict.contacts()[0]
    field = set()
    levels = [20 if d == 16 else 6] * 20
    levels[5] += 1

    def move(row, prices):
        status, a, b, before, answers, after = row
        i, j = sorted((a, b))
        assert status == "transferred" and j in adj[i] and prices[a] > 6
        read.approved(answers)
        electric = int((i, j) in field)
        assert before == [1, 1, prices[i], prices[j], electric]
        prices[a] -= 1
        prices[b] += 1
        assert after == [1, 1, prices[i], prices[j], electric]
        return len(answers) - 1

    offers = prep["offers"]
    if d:
        assert len(offers) == 11
        for kind, i, j, before, answers, after in offers[:10]:
            assert i < j and j in adj[i] and kind == "strict"
            assert before == [0, 2, levels[i], levels[j], 0]
            levels[i], levels[j] = levels[j] + 1, levels[i] + 1
            assert after == [1, 1, levels[i], levels[j], 1]
            read.approved(answers, True)
            field.add((i, j))
        assert len({j for pair in field for j in pair}) == 20
        move(offers[-1], levels)
    else:
        assert not offers
    assert levels == prep["prices"]
    assert all(q - 6 - (i == 5) + int(d != 0) == d for i, q in enumerate(levels))
    retries = count = censored = 0
    for n, odd, site, path, receipt, back in records:
        assert 0 <= n <= 256 and odd in (0, 1) and 0 <= site < 20
        if n == 0:
            censored += 1
            assert odd == 0 and site == 5
        cash = levels.copy()
        cash[5] -= 1
        cash[site] += 1
        dist = hops(19 if odd else 5)
        for row in path:
            assert row[1] == site and row[2] == min(
                j for j in adj[site] if dist[j] < dist[site]
            )
            retries += move(row, cash)
            site = row[2]
            count += 1
        assert dist[site] == 0
        assert receipt == [cash[i] - levels[i] for i in (5, 19)] == [-odd, odd]
        if odd:
            assert back[1:3] == [19, 5]
            retries += move(back, cash)
            count += 1
        else:
            assert back is None
        assert cash == levels
    return dict(censored=censored, transfers=count, waits=retries)


def evaluate(rows):
    panels = {}
    linear = []
    for d, split, mode, prep, counts, records in rows:
        result = balance_only([r[4] for r in records])
        clock = clock_interval(counts)
        lower, upper = result["probability"]
        if clock[0] > 0:
            linear.append((lower / clock[1], upper / clock[0]))
        result.update(
            d=d,
            split=split,
            mode=mode,
            clock=clock,
            agrees=overlap(clock, result["cash"]),
            **audit(prep, d, records),
        )
        panels[d, split, mode] = result
    assert len(rows) == len(panels) == 18
    residuals = []
    for d, split in product((0, 2, 16), (4, 8)):
        rest = panels[d, split, 0]
        signal, ref = panels[d, split, 1], panels[d, 0, 1]
        cash = subtract(signal["cash"], ref["cash"])
        clock = subtract(signal["clock"], ref["clock"])
        residuals.append(
            dict(
                d=d,
                split=split,
                cash=cash,
                clock=clock,
                rest_cash=rest["cash"],
                rest_clock=rest["clock"],
                cash_agrees=overlap(cash, rest["clock"]),
                clock_agrees=overlap(clock, rest["clock"]),
            )
        )
    return dict(
        panels=list(panels.values()),
        residuals=residuals,
        linear_lower=max(a for a, b in linear),
        linear_upper=min(b for a, b in linear),
    )


def report():
    raw = gzip.decompress((read.BASE / "meter.json.gz").read_bytes())
    return dict(sha256=sha256(raw).hexdigest(), **evaluate(json.loads(raw)))


def main():
    if not __debug__:
        raise RuntimeError("Enable custody checks")
    result = json.loads(json.dumps(report(), allow_nan=False))
    path = read.BASE / "weigh.json"
    if path.exists():
        read.compare(result, json.loads(path.read_bytes()))
    else:
        with path.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    for p in result["panels"]:
        print(
            p["d"], p["split"], p["mode"], p["paid"], p["cash"], p["clock"], p["agrees"]
        )
    for r in result["residuals"]:
        print(r)
    print("linear", result["linear_lower"], result["linear_upper"])
    print(
        {
            k: sum(p[k] for p in result["panels"])
            for k in ("censored", "transfers", "waits")
        }
    )


if __name__ == "__main__":
    main()
