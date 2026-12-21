"""What a closed analyzer path predicts and what can imitate it."""

import math
import numpy as np
import pytest

from ...unison import observer
from ...unison_aperture import law as base
from ...unison_aperture.watch import bridge
from ...unison_counterflow.node import obs
from ...unison_loom.circuit_work.release import compare
from ...unison_return_field.replay import two
from . import law, balance, reader, routes, table


def matrix(q):
    a, b, c, d = q
    return (a * law.I - 1j * np.einsum("i,ijk->jk", [b, c, d], law.AXES)) / math.hypot(
        *q
    )


def test_orientation_table_and_continuations():
    assert table.distinguish() == [2, 34, 48]
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            u = law.rotor(i, j, "native", check=True)
            np.testing.assert_allclose(law.rotor(j, i, "native") @ u, law.I, atol=1e-14)
            for arm in law.ARMS:
                gate = law.rotor(i, j, arm)
                for q in routes.ALL:
                    next_q = routes.update(q, i, j, arm)
                    assert next_q in routes.ALL
                    np.testing.assert_allclose(
                        matrix(next_q), gate @ matrix(q), atol=1e-13
                    )
            for arm, sign in [
                ("circle", -1),
                ("double", 1),
                ("alternate", -1),
                ("grouped", 1),
            ]:
                np.testing.assert_allclose(
                    law.rotor(i, j, arm), sign * law.I, atol=1e-13
                )


@pytest.mark.parametrize("a,b", [(1e-3, 20), (5, 0.1)])
def test_comparator_and_probe_through_gain(a, b):
    signal = np.diag(np.sqrt([a, b])).astype(complex)
    for q in routes.ALL:
        meter = bridge.pair(signal)
        law.rotate(meter, signal, matrix(q), True)
        assert bool(law.prefers_other(meter)) == (q[0] < 0)
        # Compare rotation on entry with rotation after a gain and reflection.
        after = bridge.pair(signal)
        gain = np.array([0.75, 1 / 0.75])
        for probes in (meter, after):
            x = 0.8 * (a * gain[0] ** 2 - b) / (a * gain[0] ** 2 + b)
            bridge.run(probes, signal, 0.8, x, gain, False)
            bridge.turn(probes)
        final = (signal * gain[:, None])[::-1]
        law.rotate(after, final, matrix(q), False)
        np.testing.assert_allclose(after, meter, atol=1e-11)


def test_time_and_two_pressure_inversions():
    # A clock interval fixes the mass without either pressure.
    m = 0.5
    p = 1.2
    energy = math.hypot(m, p)
    charge = -1
    d = 0.2
    opening = -0.7
    closing = opening - charge * d
    incident = energy + (opening**2 - closing**2) / 2
    y = math.sqrt(incident**2 - m * m)
    t = d * (energy + incident) / (p + y)
    measured = balance.reweigh(*map(obs, (p, y, opening, closing)))
    assert measured.admits(m)
    assert balance.reweigh(*map(obs, (p, p, opening, opening))) is None
    out = balance.launch(*map(obs, (t, d, opening, closing)), charge, obs(m))
    assert out[0].admits(incident) and out[1].admits(y)
    assert reader.forecast(energy, p, 0.5, charge, 0.0, 1, False)[0] == 1
    assert reader.forecast(energy, p, 0.5, charge, 0.0, 1, True)[0] == -1


def test_order_on_one_booking():
    args = ("spindle", 1, 63192)
    arms = {arm: law.trial(*args, arm) for arm in table.ORDER_ARMS}
    table.check_order(*args, arms)
    # The two pairwise equalities alone allow a switch that ignores the order.
    unchanged = dict(arms, circle=arms["double"], alternate=arms["grouped"])
    with pytest.raises(ArithmeticError, match="no current reversal"):
        table.check_order(*args, unchanged)


@pytest.mark.parametrize("arm,choice", [("native", "active"), ("blind", "disabled")])
def test_delivery_and_alternative(arm, choice):
    args = ("spindle", 1, 63192, arm)
    primary = law.trial(*args)
    alternative = base.trial(*args, apparatus=table.Table)
    compare(primary, alternative, hands=True)
    assert two(primary) == two(alternative)
    info, tape = observer.delivered(*primary, who=0, corner_bundle=True)[:2]
    result, _ = reader.read(info, tape, "spindle", arm)
    c = result["counts"]
    assert c[choice] == c["issued"] > 0
    assert c["ordinary_match"] == c["ordinary"] > 0
    assert c["unresolved"] > 0
    r = result["reunion"]["counts"]
    assert r["agree"] == r["weighed"] == r["single"] == r["issued"] > 0


def test_visibility_and_relative_phase():
    row = np.zeros(26)
    row[11] = 1000000
    taps = np.array([1000000, 0, -1000000, 0])
    assert not routes.inspect({routes.ZERO}, row, taps)
    assert routes.inspect({(-1, 0, 0, 0)}, row, taps)
    assert not routes.inspect({(-1, 0, 0, 0)}, row, [1000000, 0, -1000001, 0])
    # Same complex product, but the second case loses reference visibility.
    qs = {(-1, 1, 1, 1)}
    assert routes.inspect(qs, row, [1000000, 0, -500000, -500000])
    assert not routes.inspect(qs, row, [800000, 0, -625000, -625000])
