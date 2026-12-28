"""Exact arithmetic for recoil, held predictions and finite radar date intervals."""

from fractions import Fraction as F
from math import isqrt

ANCHOR = F("0.511")


def scatter(mass, before, energy):
    after = before + 2 * energy / mass
    outgoing = energy / (before * after)
    h0, p0 = mass * (before + 1 / before) / 2, mass * (before - 1 / before) / 2
    h1, p1 = mass * (after + 1 / after) / 2, mass * (after - 1 / after) / 2
    assert h0 + energy == h1 + outgoing
    assert p0 + energy == p1 - outgoing
    return after, outgoing


def sqrt_bounds(value):
    denom = 10**14
    n = isqrt(value.numerator * denom**2 // value.denominator)
    lo, hi = F(n, denom), F(n + 1, denom)
    assert lo**2 <= value < hi**2
    return lo, hi


def coast(send_ticks, return_ticks):
    """Each measured interval is uncertain by at most one common-clock tick."""
    assert send_ticks > 1 and return_ticks > 1
    return (
        sqrt_bounds(F(return_ticks - 1, send_ticks + 1))[0],
        sqrt_bounds(F(return_ticks + 1, send_ticks - 1))[1],
    )


def increment(pre, post):
    return post[0] - pre[1], post[1] - pre[0]


def example():
    # Light recoils can read either a previously drifting or a resting target.
    m, beam = F(3, 2), F(1, 2)
    before = F(3, 4)
    first, back = scatter(m, before, beam)
    assert first == F(17, 12) and back == F(8, 17)
    assert m * (first - before) / 2 == beam
    first, back = scatter(m, F(1), beam)
    second, _ = scatter(m, F(1), back)
    assert (first**2, second**2) == (F(25, 9), F(49, 25))
    assert second == 2 - 1 / first
    # A source mixture with the same mean as another line transfers the mean kick.
    electron, other = F(1, 2), F(5, 2)
    inputs = (F(1, 8), F(3, 8))
    De = [scatter(electron, F(1), e)[0] for e in inputs]
    Db = [scatter(other, F(1), e)[0] for e in inputs]
    ratio = (sum(De) - 2) / (sum(Db) - 2)
    assert ratio == other / electron == 5
    reference, _ = scatter(electron, F(1), F(1, 4))
    assert (reference - 1) / (sum(Db) / 2 - 1) == ratio
    # The nonlinearity of sqrt means "average then take sqrt" fails on this menu.
    assert sum(x * x for x in De) / 2 > (sum(De) / 2) ** 2
    assert sum(x * x for x in Db) / 2 > (sum(Db) / 2) ** 2
    # For E2 = 3/4, withhold the second target's echo stretch.
    new_e, _ = scatter(electron, F(1), F(3, 4))
    forecast = (1 + (new_e - 1) / ratio) ** 2
    assert forecast == F(64, 25)
    new_b, _ = scatter(other, F(1), F(3, 4))
    assert new_b**2 == forecast
    # Equal emissions with energy-dependent enrollment defeat the same-beam assumption.
    selected, _ = scatter(other, F(1), max(inputs))
    assert (reference - 1) / (selected - 1) == F(10, 3)


def design():
    # The benchmark values below choose the required resolution. They are not data.
    S = 128_000_000
    pre = coast(S, S)
    ref = increment(pre, coast(S, 4 * S))
    for m in map(F, ("938.3", "939.6")):
        D = 1 + ANCHOR / m
        ticks = round(S * D**2)
        tested = increment(pre, coast(S, ticks))
        assert tested[0] > 0
        lo, hi = ANCHOR * ref[0] / tested[1], ANCHOR * ref[1] / tested[0]
        assert m - F("0.05") < lo <= m <= hi < m + F("0.05")
        print(
            f"{float(m):.1f} MeV, simulated return interval {ticks:,} and "
            f"outward mass bounds {lo * 1000 // 1 / 1000:.3f} to {-((-hi * 1000) // 1) / 1000:.3f} MeV"
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    example()
    design()
