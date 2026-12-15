"""Use the actual incidence, a full mirror train and rational field evolution."""

from fractions import Fraction as Q
import json
from math import atan, degrees, sqrt

from . import fork_light as trial

REC = json.loads(trial.OUT.read_bytes())
READ = trial.cached(REC["ports"])
G, P = trial.G, trial.P


def test_local_chart_and_booked_comparison():
    assert trial.experiment(READ) == REC
    assert REC["area_FHXY"] == [16, 1, 1, 1]
    assert len(REC["ports"]) == 60
    # Verify the full cut by removing leaves without face information.
    gone = set()
    for i in (0, 5, 1, 2, 4, 3):
        a = trial.FORK[i]
        assert len({b for b, on in READ(a).values() if on} - gone) == 1
        gone.add(a)
    # Two routes for whole, booked equal-charge swaps. Waits and
    # operation durations here are supplied, one swap per record.
    for route in [(G, 1549354375, 1549354372, P), (G, 1549354418, 1549354419, P)]:
        path = route + route[-2::-1]
        stocks = {a: 1 for a in route}
        stocks[G] = 2
        for k, (a, b) in enumerate(zip(path[:-1], path[1:], strict=True), 1):
            assert (b, True) in READ(a).values()
            stocks[a], stocks[b] = stocks[b], stocks[a]
            assert (stocks[P] == 2) == (k == 3)
            assert (stocks[G] == 2) == (k == 6)


def replay(mirror, gamma, extra, area_f=16, h=Q(1, 3)):
    """Any one exterior completion suffices. Test two very different ones."""
    _, _, _, incidence = trial.chart(READ)
    # Complete the truncated incidence at each outer link with a common
    # face or one private face per link. These are algebra controls only.
    area = [area_f, 1, 1, 1, 7]
    sides = {}
    for seam, row in incidence.items():
        pair = [k for k in range(4) if row[k]]
        if not pair:
            continue
        if len(pair) == 1:
            if extra:
                area.append(2)
            pair.append(len(area) - 1)
        sides[seam] = pair if row[pair[0]] == 1 else pair[::-1]

    # All test seams point from the smaller name except at P.
    def local(a, port):
        b = READ(a)[port][0]
        if a < b:
            return sides[a, port]
        return sides[b, trial.OTHER[port]][::-1]

    def inject(arm, x):
        i, j = arm
        flux[i] += x
        flux[j] -= x

    def electric(arm):
        i, j = arm
        return q[i] - q[j]

    flux = [Q(0)] * len(area)
    q = flux.copy()
    inject(local(G, 3), 1)
    trace = []
    for _ in range(4):
        for arm in sides.values():
            inject(arm, -h * electric(arm))
        q = [v + h * f / a for v, f, a in zip(q, flux, area, strict=True)]
        arm = local(P, mirror)
        inject(arm, gamma * electric(arm))
        assert sum(flux) == 0
        trace.append(
            [electric(local(G, 3)), *[electric(local(P, p)) for p in (8, 0, 2)]]
        )
    return trace


def test_bearing_and_turn():
    trace = replay(8, 0, True)
    assert trace[0] == [Q(17, 48), 0, Q(1, 3), Q(-1, 3)]
    assert trace[1][1:] == [Q(-1, 216), Q(175, 432), Q(-173, 432)]
    x, y, z = trace[1][1:]
    assert sum((x, y, z)) == 0
    assert abs(degrees(atan(sqrt(3) * x / (y - z))) + 0.5703214) < 1e-7
    assert all(not any(r) for r in replay(8, 1, True, h=0))


def test_echoes_and_prediction():
    for extra in (True, False):
        for strength in (Q(1), Q(-3, 7)):
            for f in (16, 8):
                off = replay(8, 0, extra, f)
                echoes = {}
                for p in (8, 0, 2):
                    on = replay(p, strength, extra, f)
                    echoes[p] = [a[0] - b[0] for a, b in zip(on, off, strict=True)]
                assert echoes[0][:2] == echoes[2][:2] == [0, strength / 9]
                assert echoes[8][:3] == [0] * 3
                assert trial.held(echoes[0][1], echoes[0][2], echoes[2][2]) == (
                    f,
                    echoes[8][3],
                )
                assert echoes[8][3] == strength * Q(2, 27 * f) ** 2
                if strength == 1 and f == 16:
                    assert [echoes[p][2] for p in (0, 2)] == [Q(223, 648), Q(221, 648)]
                    assert echoes[8][3] == Q(REC["prediction_8_at_4"]) == Q(1, 46656)


def test_resolution():
    e = Q(1, 10**6)
    for sign in (-1, 1):
        area, late = trial.held(
            Q(1, 9) + sign * e, Q(223, 648) - sign * e, Q(221, 648) + sign * e
        )
        assert 15.989 < area < 16.011
        assert 2.14e-5 < late < 2.147e-5
