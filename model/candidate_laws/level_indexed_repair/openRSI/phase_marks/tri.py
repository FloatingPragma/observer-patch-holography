"""Independent exact rational examples for TRIANGLE.md. No measured flights."""

from fractions import Fraction as Q

A = {"B": 1, "C": 4, "D": 1}
D = Q(1, 64)


def coordinates(positive, u):
    if positive:
        # u=phi, F=(1-phi/8)^2, p=2/(8-phi)^2.
        assert 0 < u < 8
        return u, Q(8, 3) * ((1 - u / 8) ** -3 - 1)
    # u=G, F=(1-phi/10)^(1/3), p=-2/[9(10-phi)^2].
    assert 0 < u < 30
    return 10 * (1 - (1 - u / 30) ** 3), u


def check(positive):
    def residual(leg, u, v):
        x, q = coordinates(positive, u)
        y, r = coordinates(positive, v)
        if leg == "DC":
            return r - q
        if leg == "CD":
            return r - 4 * q
        assert v > u
        return A[leg[1]] * r - A[leg[0]] * q - D * x * y / (y - x)

    def flight(leg, emission):
        u = Q(emission)
        if leg == "DC":
            assert residual(leg, u, u) == 0
            return u, u
        if leg == "CD" and not positive:
            assert residual(leg, u, 4 * u) == 0
            return 4 * u, 4 * u
        scale = 10**8
        lo, hi = int(u * scale), (7 if positive else 29) * scale
        assert u * scale == lo
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if residual(leg, u, Q(mid, scale)) > 0:
                hi = mid
            else:
                lo = mid
        a, b = Q(lo, scale), Q(hi, scale)
        assert u < a and residual(leg, u, a) <= 0 < residual(leg, u, b)
        return a, b

    def route(legs, times, after):
        times = list(map(Q, times))
        assert len(legs) == len(times) + 1 and times
        a, b = flight(legs[:2], times[0])
        for u, p, q in zip(times[1:], legs[1:-1], legs[2:], strict=True):
            assert u > b if after else u < a
            a, b = flight(p + q, u)
        return a, b

    plus, minus = (
        ("1.0001 1.00415 2.44175", "1 1.0988 1.0987")
        if positive
        else ("1 1.00519 4.02075", "1.00001 1.13314 1.13315")
    )
    plus, minus = plus.split(), minus.split()
    assert (Q(plus[0]) - Q(minus[0])) * (1 if positive else -1) > 0
    p = route("BCDB", plus, positive)
    m = route("BDCB", minus, not positive)
    assert p[1] < m[0] if positive else m[1] < p[0]
    print("positive" if positive else "negative", "plus, minus returns", p, m)

    def control(early):
        start = Q("0.1" if early else ("4.5" if positive else "6.5"))
        delta = Q("0.001")
        long_trip = route("DCD", [start, start - delta], False)
        sends = [start + delta]
        for leg in ["DB", "BD"] * 4:
            sends.append(flight(leg, sends[-1])[1] + delta)
        short_trips = route("DBDBDBDBD", sends[:-1], True)
        assert short_trips[1] < long_trip[0]
        if early:
            assert long_trip[1] < Q("0.5")
            assert flight("DB", "0.5")[1] < 1
        else:
            marker = "3.5" if positive else "5"
            assert max(p[1], m[1]) < Q(marker)
            assert flight("BD", marker)[1] < start
        print(
            "early" if early else "late",
            "four loops inside one",
            short_trips,
            long_trip,
        )

    control(True)
    control(False)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check(True)
    check(False)
