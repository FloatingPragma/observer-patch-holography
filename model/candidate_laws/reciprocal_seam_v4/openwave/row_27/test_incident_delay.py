"""Two real field bins versus two material durations on the same tree."""

import json
import sympy as sp

from . import incident_return as trial


def test_two_aperture_null_and_one_write_delay():
    weight, lap, s, readers, seams, _ = trial.light.chart()
    near = 3 * readers["P0"]
    far = 216 * readers["P8"]
    # A missing outside neighbour contributes to the diagonal only.
    for i, x in enumerate(far):
        if x:
            assert sum(lap[i, :]) == 0
    first = weight * far
    second = first + weight * (far - lap * first / 3)
    assert (s.T * first)[0] == 0 and (s.T * second)[0] == -1
    ordinary = weight * near
    assert (s.T * ordinary)[0] == 1
    null = second + ordinary
    late = weight * (far + near)
    for q in (first, second, null, late):
        assert all(x.is_integer for x in q)
    assert seams.T * null == sp.zeros(7, 1)
    assert seams.T * late == sp.Matrix(trial.ports()["P0"])


def test_return_field_bins_and_material_control():
    weight, lap, s, readers, _, _ = trial.light.chart()
    # Subtract a copy holding the material fixed. Any incoming memory cancels.
    impulse = readers["P0"].T * trial.light.propagate(weight, lap, s, 0, s, 2)
    assert list(impulse) == [sp.Rational(1, 3), sp.Rational(175, 432)]
    for t in (-1, 0, 1):
        out = readers["P0"].T * trial.light.propagate(weight, lap, s, t, 0 * s, 2)
        assert [out[0], out[1] - out[0]] == list(-4 * t * impulse / 3)
    delay = (impulse[0] + 2 * impulse[1]) / sum(impulse)
    assert delay == sp.Rational(494, 319)
    receipt = json.loads(trial.OUT.read_bytes())
    assert receipt["marks"] == [4, 5, 8, 9]
    k = receipt["signed_reply"]
    for sign in (-1, 1):

        def tap(i):
            return sp.Rational(8 * k[i][0] + sign * k[i][1], 8 * receipt["scale"])

        assert tap(0) > sp.Rational(79, 10**6)
        assert tap(3) > tap(2) > sp.Rational(8, 1000)
        assert (
            abs(tap(3) / (tap(3) + tap(2)) - receipt["late_fraction"][(sign + 1) // 2])
            < 1e-10
        )
        # An independent half-late mixture requires no linear response
        # assumption on the matter stage. Only the timing lottery is mixed.
        epsilon = sp.Rational(1, 1000000)
        assert 2 * epsilon / (tap(2) - epsilon) < sp.Rational(1, 3900)
