"""Check both relay apertures, the spherical bound and timing countercontrols."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin, factorial, pi, sin

from . import aperture_survey as m


def test_signed_routes_and_thresholds():
    raw = m.OUT.read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "9808db52089d62e9969969794ca99806fa7b0ed1ac98d407c44b6ebb9d47f167"
    )
    data = json.loads(raw)
    assert m.replay(data["rows"]) == data
    assert (len(data["rows"]), data["openings"]) == (106, 12)
    adj = {i: set(peers) - {None} for i, _, *peers in data["rows"]}
    # Independent shortest-path check, including all possible off-ring shortcuts.
    for ring in m.RINGS:
        n = len(ring) // 2
        for i, start in enumerate(ring):
            seen = {start}
            for k in range(1, n + 1):
                assert all(i in adj[j] for i in seen for j in adj[i])
                seen |= set.union(*(adj[v] for v in seen))
                assert seen.intersection(ring) == {
                    ring[(i + t) % (2 * n)] for t in range(-k, k + 1)
                }


def test_opposite_clock_bound():
    # sin(pi/12)^2 = (2-sqrt(3))/4
    a, b = F("0.258819"), F("0.258820")
    assert (2 - 4 * b * b) ** 2 < 3 < (2 - 4 * a * a) ** 2
    assert 5 * a > F("1.29409") and 1 - 1 / (5 * a) > F(".22725")
    # R >= 2.027 would force sin(5x)/sin(x) too large even at x = 1/(2R).
    x = F(500, 2027)
    u = (x - x**3 / 6 + x**5 / 120) ** 2
    assert u < F(1, 4)
    assert a * (5 - 20 * u + 16 * u * u) > 1


def trig(x, parity):
    # Consecutive Taylor sums enclose sin (1) or cos (0) at the positive arguments used here.
    terms = [
        (-1) ** k * x ** (2 * k + parity) / factorial(2 * k + parity) for k in range(11)
    ]
    return sum(terms[:-1]), sum(terms)


def test_held_thresholds():
    data = json.loads(m.OUT.read_bytes())
    assert data["common_with_3320_through_four"] == {
        "3354": [3348, 3371, 3374],
        "3359": [3348, 3371],
    }
    # A route shorter than eight would meet at unequal or earlier ages in these histories.
    # Bound sin(gain*pi/14)/sin(5*pi/14) from above, with 2.3% optical slack.
    x = F("3.14160") / 14
    y = F("3.14159") / 14
    assert trig(F(1023, 977) * x, 1)[1] < F(".258819") * trig(5 * y, 1)[0]
    assert F("3.14160") * F("2.027") < F("6.37")


def test_fixed_volume_bound():
    lo, hi = F("3.14159"), F("3.14160")
    radius = F("2.027")

    def span(t):
        a, b = trig(2 * t, 1)
        return 2 * t - b, 2 * t - a

    def cot_upper(t):
        return trig(t, 0)[1] / trig(t, 1)[0]

    small, large = F("1.139"), F("1.140")
    assert span(small)[1] * radius**3 < 125 / hi**2
    assert span(large)[0] * radius**3 > 125 / lo**2
    z = F(".9")
    assert span(F("1.3"))[1] < lo * z**3
    assert 3 * hi * max(z * cot_upper(small), cot_upper(F("1.3"))) < 4
    assert 4 * hi * radius**2 * trig(large, 1)[1] ** 2 - 100 / hi < F("10.8")
    # Log 5 from the positive power series for twice atanh(2/3).
    log_lower = sum(2 * F(2, 3) ** k / k for k in range(1, 23, 2))
    assert log_lower - F("10.8") / 8 > F(".259")


def test_controls_on_the_long_ring():
    # All twelve pair thresholds on the long ring, by cyclic separation.
    for r in (1.61, 1.9, 2.02629):
        s = min(1.0, sin(0.5 / r) / sin(pi / 12))
        for j in range(1, 7):
            d = 2 * r * asin(s * sin(j * pi / 12))
            assert j - 1 < d <= j + 1e-12
    # A flat regular polygon can match with a small extra delivery allowance.
    lag = []
    for j in range(1, 7):
        d = sin(j * pi / 12) / sin(pi / 12)
        wait = max(0.0, j - 1 + 0.0001 - d)
        assert j - 1 < d + wait <= j
        lag.append(wait)
    assert 1.13629 < max(lag) < 1.1364
