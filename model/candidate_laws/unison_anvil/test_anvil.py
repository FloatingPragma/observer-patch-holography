"""Crossings, finite recoil and what is identifiable from the scalar readings."""

import math
import pytest
import numpy as np
from ..unison_loom.circuit_work.release import compare
from ..unison_return_field.replay import two
from ..unison import observer
from ..unison_aperture.inverse import obs, solve
from . import collision, law, ledger, moving, pressure, weigh


def test_first_recoil_and_clocks():
    # A fresh body and two perpendicular response channels.
    p = 0.75
    R = 1.0
    m = 0.5
    U = math.hypot(m, p)
    a, b, _ = np.eye(3)
    y = collision.scatter(-p * a, U + R, m, R * R, b)
    collision.audit(-p * a, U + R, m, R * R, b, y)
    V = math.hypot(y, m)
    assert V == pytest.approx((U * R + m * m) / (U + R))
    assert U + R == pytest.approx(V + np.linalg.norm([p, y, R]))
    r, t = obs(R), obs(0)
    w = weigh.scalar(obs(p), obs(y), r, t)
    assert w.admits(m)
    assert weigh.sums(obs(U), obs(V), r, t).admits(m)
    other = weigh.scalar(obs(p), obs(y), r, obs(-0.5))
    assert other is None or not other.admits(m)
    assert weigh.scalar(obs(0), obs(0), r, t) is None


def test_trapped_and_grazing():
    # Co-moving target and incident signal, no elastic exit to the side.
    a, b, _ = np.eye(3)
    P = -1.5 * a
    S = 1.5 * math.sqrt(2)
    assert collision.scatter(P, S, 0.5, 1, b) is None
    collision.audit(P, S, 0.5, 1, b, None)
    with pytest.raises(ArithmeticError):
        collision.audit(np.zeros(3), 1.5, 0.5, 1, b, None)


def test_loaded_instrument():
    # A nonzero stored pressure, with the charge energy hidden from
    # the scale. Neither the pressure nor the weight is a fit.
    p, m = 1.2, 0.43
    a, b, _ = np.eye(3)
    history = np.array([0.08, 0.12, 0.17])
    body = math.hypot(1, *history)
    energy = math.hypot(p, m)
    y = collision.scatter(-history - p * a, body + energy, m, 1, b)
    solution = [obs(x) for x in (1, 0, 0, 0)]
    P = [obs(x) for x in history]
    mass, reset, U, V = moving.moving(solution, P, obs(body - 1), 0, 1, obs(p), obs(y))
    assert mass.admits(m) and U.admits(energy) and V.admits(math.hypot(m, y))
    assert reset is None or not reset.admits(m)


def test_two_homes_reverse_exchange():
    a, b, _ = collision.axis("flat")
    x = np.array([0.5, 0.2, 0.1])
    y = np.array([0.75, -0.1, 0.2])
    A, B = x.copy(), y.copy()
    h, w = collision.exchange(A, B, 1, 1.7, a, b, True)
    assert abs(h) > 0.01 and abs(w) > 0.01
    g, v = collision.exchange(A, B, 1, 1.7, a, b, True)
    np.testing.assert_allclose([g, v], [-h, -w], atol=1e-12)
    np.testing.assert_allclose([A, B], [x, y], atol=1e-12)


@pytest.mark.parametrize("arm", ["flat", "three"])
def test_identify_from_work(arm):
    A = collision.axis(arm)
    eq = []
    for p in ([1, 1, 0], [0, 2, 1], [1, 0, 1], [2, 1, 2]):
        w = math.hypot(1, *list(np.array(p) @ A)) - 1
        eq.append(pressure.calibration([obs(x) for x in p], obs(w)))
    result = solve(eq)
    assert result is not None
    R, x, y, z = result
    assert R.admits(1)
    assert all(v.admits(-0.5 if arm == "flat" else 0) for v in (x, y, z))
    det = 1 + 2 * x * y * z - x * x - y * y - z * z
    assert det.admits(0 if arm == "flat" else 1)
    assert solve([eq[0]] * 4) is None


def test_home_delivery_and_tamper():
    args = ("loom", 1, 63192, "three")
    sample = law.trial(*args, mode="release")
    other = law.trial(*args, mode="release", reverse=True)
    compare(sample, other, hands=True)
    assert two(sample) == two(other)
    info, tape = observer.delivered(*sample, who=0, corner_bundle=True)[:2]
    result, _ = pressure.read(info, tape, "loom", "three", mode="release")
    c = result["counts"]
    assert c["identified"] == c["rank3"] > 0
    assert c.get("miss", 0) == 0 and c["match"] > 0
    f = result["flow"]
    assert f["captures"] > 0 and f["emissions"] > 0 and f["reassignments"] > 0
    # Change one copy only. Check both components of the control and both
    # clocks, including a port with no forecast on this mark.
    for column, reason in [
        (84, "brake settings"),
        (85, "brake settings"),
        (90, "clock taps"),
        (93, "clock taps"),
        (105, "contact energy"),
    ]:
        lab = tape["lab"].copy()
        lab[-1, 0, column - law.width("release")] += 100
        with pytest.raises(ArithmeticError, match=reason):
            ledger.audit(info, dict(tape, lab=lab), "release", "loom")
