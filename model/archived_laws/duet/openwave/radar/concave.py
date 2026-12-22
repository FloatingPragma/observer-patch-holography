"""Neutral first-arrival clocks versus four immediate work contrasts on Duet."""

from fractions import Fraction as F
from itertools import pairwise
import json

from ..calorimeter import chart


def shells(neighbours, distance):
    """Count inward and outward contacts at every choice of centre."""
    reference = None
    for d in distance:
        sizes = [d.count(i) for i in range(6)]
        inward, outward = [], []
        for i in range(6):
            rows = set()
            for j, peers in enumerate(neighbours):
                if d[j] != i:
                    continue
                delta = [d[h] - i for h in peers]
                assert max(map(abs, delta)) <= 1
                rows.add((delta.count(-1), delta.count(1)))
            ((a, b),) = rows
            inward.append(a)
            outward.append(b)
        assert all(
            sizes[i] * inward[i] == sizes[i - 1] * outward[i - 1] for i in range(1, 6)
        )
        assert min(inward[1:]) > 0
        if reference is None:
            reference = sizes, inward, outward
        assert reference == (sizes, inward, outward)
    return reference


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    _, _, nb, d = chart.contacts()
    n, a, b = shells(nb, d)
    # Sum the writer's simple paths, independently of the clock increments.
    L, _ = chart.algebra(d)
    count, total, net = chart.routes(nb, L, 2, 0)
    assert count == 589
    work = []
    for i, (x, y) in enumerate(chart.PROBES, 1):
        assert (d[0][x], d[0][y]) == (i, i + 1)
        assert d[2][x] == d[2][y] and y in nb[x]
        work.append(F(net[x][y], total))
    assert work == [F(i, 60) for i in (8, 5, 2, 1)]

    def solve(u):
        # u[i] = E[f(T_i)-f(T_i-1)] / kappa. Index zero is unused.
        r = [F(0)]
        for i in range(1, 6):
            tail = sum(n[j] * u[j] for j in range(i, 6))
            r.append(r[-1] + F(tail, n[i] * a[i]))
        for i in range(1, 6):
            assert a[i] * (r[i] - r[i - 1]) - b[i] * (r[min(5, i + 1)] - r[i]) == u[i]
        return r

    mean = solve([1] * 6)
    assert [x / 20 for x in differences(mean)] == work
    discount = solve(list(map(F, chart.clock(nb, d))))
    assert discount == [1 - F(h) for h in chart.clock(nb, d)]
    convex = solve(mean)
    fitted = [0] + [1 / (1 - x / 20) for x in mean[1:]]

    def check(r, direction):
        slopes = [x / y for x, y in zip(differences(r), work, strict=True)]
        inverse = differences([-1 / x for x in r[1:]], offset=0)
        strength = [x / y for x, y in zip(work, inverse, strict=True)]
        assert all(x > 0 for x in slopes)
        if direction == "flat":
            assert slopes == [20] * 4
        elif direction == "down":
            assert all(x > y for x, y in pairwise(slopes))
        else:
            assert all(x < y for x, y in pairwise(slopes))
        if direction in ("flat", "down"):
            assert all(x < y for x, y in pairwise(strength))
        if direction == "fit":
            assert strength == [1] * 4
        return dict(
            ranges=list(map(str, r[1:])),
            slopes=list(map(str, slopes)),
            strength=list(map(str, strength)),
        )

    return dict(
        sizes=n,
        inward=a,
        outward=b,
        work=list(map(str, work)),
        mean=check(mean, "flat"),
        discount=check(discount, "down"),
        convex=check(convex, "up"),
        fitted=check(fitted, "fit"),
    )


def differences(r, offset=1):
    return [y - x for x, y in pairwise(r[offset:])]


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
