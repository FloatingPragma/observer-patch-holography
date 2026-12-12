"""Price arbitrary charged products on the complete enrolled component."""

from fractions import Fraction as F
from itertools import combinations
from math import comb

from ...row_13.charged_floor.measure import exact, template
from ...row_13.contrast_floor.measure import gap, root
from ...row_13.released_field.complete_sphere import require


def partitions(xs):
    if not xs:
        yield ()
        return
    for a, b in combinations(xs[1:], 2):
        for tail in partitions(tuple(i for i in xs[1:] if i != a and i != b)):
            yield ((xs[0], a, b),) + tail


def minimum(R, n, clearance, distance):
    """R is integral, in units 1/n.  All search prices are in units 1/(108 n)."""

    def eligible(p):
        return [v for v, d in enumerate(distance[p]) if d >= clearance]

    def price(p, t):
        return 6 * sum(R[p, x] for x in t) + 2 * sum(R[x, y] for x, y in combinations(t, 2))

    def caps(p):
        xs = eligible(p)
        return {v: 6 * R[p, v] + sum(sorted(R[v, w] for w in xs if v != w)[:2]) for v in xs}

    # A feasible upper bound from the nine cheapest individual lower bounds.
    # The subsequent proof searches every set whose exact price might tie it.
    def seed(p):
        h = caps(p)
        low = tuple(sorted(h, key=h.get)[:9])
        return min(sum(price(p, t) for t in ts) for ts in partitions(low))

    threshold = min(map(seed, range(len(R))))
    census, winners, count = [], [], 0
    for p in range(len(R)):
        h = caps(p)
        low = sorted(h.values())
        H = sum(low[:9])
        count += comb(len(h), 9) * 280
        row = [p, len(h), H, 0, 0]
        census.append(row)
        if H > threshold:
            continue

        # Each triple's price in excess of its three caps is nonnegative.
        # Also, the two other triples require six more distinct owners.
        kept = []
        for t in combinations(h, 3):
            a = price(p, t)
            excess = a - sum(h[i] for i in t)
            require(excess >= 0, "Negative slack")
            if H + excess <= threshold and a + sum(low[:6]) <= threshold:
                kept.append((a, t, set(t)))
        row[3] = len(kept)
        kept.sort()
        for i, (a, t, A) in enumerate(kept):
            if 3 * a > threshold:
                break
            for j, (b, u, B) in enumerate(kept[i + 1 :], i + 1):
                if a + 2 * b > threshold:
                    break
                if A & B:
                    continue
                for c, v, C in kept[j + 1 :]:
                    if a + b + c > threshold:
                        break
                    if (A | B) & C:
                        continue
                    winners.append((a + b + c, t + u + v + (p,)))
                    row[4] += 1
    price0 = min(a for a, _ in winners)
    return {
        "minimum_distance": clearance,
        "layouts": count,
        "upper_search_numerator": threshold,
        "denominator": 108 * n,
        "minimum_work": F(price0, 108 * n),
        "minimizers": [t for a, t in winners if a == price0],
        "per_probe": census,
    }


def compare(m, distance, receipts, detector):
    d = m.exact.diagonal()
    R = d[:, None] + d[None, :] - 2 * m.exact
    require(R.min() == 0 and R.max() < 6 * m.den, "Resistance cap")
    require((gap() == 1).sum() == 648, "Assignment spectrum")
    q = template()
    for sector, k in (("neutral", 0), ("positive", 3)):
        actual = detector[sector]
        require(
            F(actual["deficit_upper"]["value"]) <= F(1, 10**6)
            and F(actual["original_work"]["value"]) == F(receipts[k]["released_work"]),
            "Actual exchange calibration",
        )

    results = []
    for clearance in (1, 2):
        result = minimum(R, m.den, clearance, distance)
        f = result["minimum_work"]
        for placement in result["minimizers"]:
            require(exact(placement, q, m) == f, "Direct charge distribution")
        prices = []
        for deficit in (F(1, 10**6), F(1, 2000)):
            uniform = root(f * (1 - deficit / 3))
            rest = root(12 * deficit / 3, up=True)
            require(0 <= rest < uniform, "Positive square")
            price = (uniform - rest) ** 2
            prices.append(
                {
                    "required_score": 8 - deficit,
                    "lower_work": price,
                    "neutral_input_gaps": [price - F(x["released_work"]) for x in receipts[::2]],
                }
            )
        result["signal_bounds"] = prices
        results.append(result)
    return results
