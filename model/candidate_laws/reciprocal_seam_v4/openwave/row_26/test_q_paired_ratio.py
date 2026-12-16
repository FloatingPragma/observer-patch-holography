"""Conditional clock and area tests. The angles here are detector controls."""

from cmath import exp, phase
from fractions import Fraction as F
from itertools import product
from math import asin, log, pi, sqrt, tau

import pytest
from flint import arb

from ...dynamics import RATE, Sector
from . import q_release


def test_integer_exit_on_the_two_rims():
    p, h, panel, ids = q_release.apparatus()
    g = p.chart
    registered = {r[0]: r[1:4] for r in p.reg["local_rows"]}
    q = tuple(p.reg["panels"]["Q"]["tap"])
    bk = h["B"], h["K"]
    alternative = (1597177458, 1597177470)
    first, second = [], []
    for i in ids:
        e = q_release.sharp(h, panel, i, False)
        f, z = q_release.fb.step(g, (e, [F()] * len(g.area)))
        first.append(f)
        second.append(q_release.fb.step(g, (f, z))[0])
        # On the only alternative at Q test all five neighbour pilots.
        pilots = sorted({j for _, j in q_release.perimeter(g, g.index[q[::-1]])})
        readings = []
        for pilot in pilots:
            drive = f.copy()
            for dart in g.boundary[pilot]:
                q_release.fb.add(drive, dart, 1)
            readings.append(q_release.fb.step(g, (drive, z))[0][alternative])
        assert sorted(45 * v for v in readings) == [-14, -5, 0, 2, 22]

    for tap in (q, bk):
        rim = {a for a, _ in g.boundary[g.index[tap[::-1]]]}
        links = {
            tuple(sorted((u, v)))
            for u in rim
            for v in g.rows[u]
            if v > 0 and u in g.rows[v]
        }
        local = {
            (u, v)
            for u, v in links
            if v in registered.get(u, ()) and u in registered.get(v, ())
        }
        initial = {d for d in links if all(f[d].denominator == 1 for f in first)}
        final = {d for d in links if all(f[d].denominator == 1 for f in second)}
        if tap == q:
            assert len(links) == len(local) == 11 and len(initial) == 7
            assert final == {alternative} and alternative in initial
        else:
            assert len(links) == 12 and len(local) == 10
            assert initial == {(1597177765, 1597177773)} and initial <= local
            assert final == set()


def signed(angle, gain):
    """Two arrival probabilities, with and without a final coherent visit."""
    z = gain * exp(2j * angle)
    return (1 - z.real) / 2, (1 + z.imag) / 2


def angle_at_stop(start, end):
    def fringe(p, extra):
        return complex(1 - 2 * p, 2 * extra - 1)

    z = fringe(*end) * fringe(*start).conjugate()
    if not z or not phase(z):
        raise ValueError("No nonzero phase on the specified open branch")
    return (phase(z) % tau) / 2


def test_move_the_extra_visit_to_entry_and_erase_the_fringe():
    # The actual zero link readings and frozen exteriors on all four
    # words are checked in row_27/test_q_paired_hand.py. No moving
    # field is assumed in this parked control.
    for link in (q_release.CLOCK, (1597177765, 1597177773)):
        a, b = link
        hand = Sector([link], {a: 4, b: 0}, [0])
        prepared = hand.evolve(1)
        for n in range(4):
            direct = hand.distribution(n)[(0, 4)]
            early = hand.distribution(n, prepared)[(0, 4)]
            late = hand.distribution(n + 1)[(0, 4)]
            assert early == pytest.approx(late, rel=0, abs=1e-14)
            assert (direct, early) == pytest.approx(signed(n * RATE, 1), abs=1e-14)
            p2, p3 = [hand.distribution(n, hand.evolve(k))[(0, 4)] for k in (2, 3)]
            assert early + p3 == pytest.approx(1, abs=1e-14)
            assert direct + p2 == pytest.approx(1, abs=1e-14)
            # A sharp intermediate record gives an equal mixture even when
            # the two phases would predict opposite definite outcomes.
            marked = sum(
                weight * hand.distribution(n, arm)[(0, 4)]
                for weight, arm in zip(
                    abs(prepared) ** 2, ([1, 0], [0, 1]), strict=True
                )
            )
            assert marked == pytest.approx(0.5, abs=1e-14)
            if n in (1, 3):
                assert abs(early - marked) > 0.49


def test_four_visits_reject_additive_offsets_but_accept_a_phase_slip():
    def read(theta, bias, gain):
        p0, p1, p2, p3 = (
            bias - (gain * exp(2j * (theta + k * RATE))).real / 2 for k in range(4)
        )
        assert p0 + p2 == pytest.approx(p1 + p3, abs=1e-14)
        assert 0 <= min(p0, p1, p2, p3) <= max(p0, p1, p2, p3) <= 1
        return complex(p2 - p0, p1 - p3)

    gain = 0.9 * exp(0.12j)
    start = read(0, 0.47, gain)
    for shift in (0.0, 0.06):
        end = read(0.8, 0.53, gain * exp(2j * shift))
        inferred = phase(end * start.conjugate()) / 2
        assert inferred == pytest.approx(0.8 + shift, abs=1e-14)


def test_clock_cross_ratios_and_unidentifiable_site_drift():
    # Q and BK, column order AD, AC, BD, BC. Change the common exposure
    # several ways, including a turn beyond the unsigned half-period.
    durations = [(1.1, 0.6, 0.72, 1.2), (0.9, 1.25, 0.96, 1.2)]
    target = [a / b for a, b in zip(*durations, strict=True)]
    for exposure in ((1, 1, 1, 1), (0.42, 1.63, 1.38, 0.61)):
        clock = []
        for rate, gain, row in zip(
            (1.25, 1.1), (0.8 + 0.45j, -0.95j), durations, strict=True
        ):
            turns = []
            for n, common in zip(row, exposure, strict=True):
                value = rate * common * n
                assert 0 < value < pi
                record = signed(value, gain)
                assert signed(value + pi, gain) == pytest.approx(record, abs=1e-14)
                turns.append(angle_at_stop(signed(0, gain), record))
                # Unit durations with a separate rate for every word
                # have the same readings on this instrument.
                assert signed(rate * n * common, gain) == pytest.approx(record)
            clock.append(turns)
        ratios = [a / b for a, b in zip(*clock, strict=True)]
        assert [r / ratios[0] for r in ratios] == pytest.approx(
            [r / target[0] for r in target], rel=1e-13
        )
    with pytest.raises(ValueError, match="phase"):
        angle_at_stop(signed(0, 0), signed(RATE, 0))


def test_weighted_means_require_a_strict_clock_order():
    # r is the Q/BK duration ratio up to a common factor. Weights
    # include the unknown BK area. Group X precedes group Y here.
    def area(ratios, weights):
        return sum(a * a * w for a, w in zip(ratios, weights, strict=True))

    for a, b, c, d in product((1, 2, 7), repeat=4):
        for weights in ((1, 11), (11, 1)):
            qx, qy = area((a, b), weights), area((c, d), weights[::-1])
            if qx < qy:
                assert min(a, b) < max(c, d)
            if min(a, b) >= max(c, d):
                continue
            # Put nearly all of each positive area on the desired extreme.
            x = area(sorted((a, b)), (100, 1))
            y = area(sorted((c, d)), (1, 100))
            assert x < y
            scale = (1 + F(y, x)) / 2
            assert scale > 1 and scale * x < y
    # The equal-ratio boundary fails strict stationarity.
    assert area((1, 1), (1, 2)) == area((1, 1), (2, 1))


def test_stationarity_cost_bound_and_its_saturating_case():
    # Exact word weights, unequal clocks and branch-independent transmission.
    for t, u in product((F(1, 10), F(1, 3), F(7, 10)), repeat=2):
        x, y = (1 - t) / (1 + t), (1 + u) / (1 - u)
        mean = (t + u) / 2
        limit = ((1 + mean) / (1 - mean)) ** 2
        assert y / x >= limit
        assert (y / x == limit) is (t == u)


def test_clock_tolerance_floor():
    # The error in the angle is half the sum of two argument errors.
    delta = F(18, 10**6)
    assert 19254 < log(2) / (2 * delta) < 19255
    err = asin(2 * sqrt(2) * 0.0005 / 0.9)
    assert 0.00157134 < err < 0.00157136
    # Enclose the rounded numerical claim independently.
    a = (arb(2).sqrt() / 900).asin()
    c = ((arb.pi() / 4 + a) / (arb.pi() / 4 - a)) ** 2
    cap = c * 1000018 / 999982
    floor = arb(2).log() * (cap + 1) / (2 * (cap - 1))
    assert arb("86.22539") < floor < arb("86.22540")
