"""Check both counterpropagating legs, including the phase intervention."""

import numpy as np
from scipy.optimize import root

from .. import charged_flight, clock
from . import pairs, records, check, detector


def test_published_detector_certificate():
    from . import interval

    # Both the inward square and the continuous divided difference must pass.
    interval.certify()


def test_common_box():
    key = "L2-6093"
    info, tape, signs = charged_flight.delivery(key)
    rows, _, _, send, link, tail = records.route(info, tape, signs)
    terms = records.spectrum(rows, send, link, tail)
    ids, other = check.independent(info, tape, signs)
    np.testing.assert_array_equal(
        ids, np.column_stack([rows[k] for k in ("write", "origin", "end")])
    )
    np.testing.assert_allclose(terms, other, atol=1.0e-9, rtol=0)
    data = dict(
        terms=terms,
        booking=np.repeat(key, len(rows)),
        write=rows["write"],
        source=rows["origin"],
        end=rows["end"],
    )
    both = pairs.reciprocal(data)
    np.testing.assert_array_equal(rows["write"][both[:, 0]], rows["write"][both[:, 1]])
    np.testing.assert_array_equal(rows["origin"][both], rows["end"][both[:, ::-1]])
    assert len(both) == 73
    xy, passed, gain = pairs.solve(terms[both], rows["end"][both] % 2, 3e-7)
    witness = np.flatnonzero(passed & (gain.max(axis=1) > 0.1))[0]
    i = both[witness]
    assert set(rows["end"][i]) == {213, 215}
    assert (rows["write"][i] == 48).all()

    # Direct five-dimensional propagation, including both detector choices.
    def rotation(a):
        u = np.eye(5, dtype=complex)
        u[:3, :3] = clock.AXIS + np.exp(-1j * a) * (np.eye(3) - clock.AXIS)
        u[3:, 3:] *= np.exp(-1j * clock.RHO * a)
        return u

    def prob(a, b, d, c):
        op = (
            rotation(c)
            @ tail[i]
            @ rotation(d)
            @ link[i]
            @ rotation(b)
            @ send[i]
            @ rotation(a)
        )
        hand = op @ clock.reader.RESET
        phase = np.where(rows["end"][i] % 2, -1j, 1.0)
        return (
            abs(
                hand[:, 0, None]
                + hand[:, 3, None] * np.column_stack([phase, 1 - 1j - phase])
            )
            ** 2
            / 2
        )

    ordinary = prob(clock.LOW, 0, 0, 0)

    def discrepancy(z):
        a, b = z
        return prob(a, b, clock.LOW / 2 - b, clock.LOW / 2 - a) - ordinary

    solution = root(lambda z: discrepancy(z)[:, 0], [0.14, 0.18])
    assert solution.success
    np.testing.assert_allclose(solution.x, xy[witness], atol=1.0e-9)
    diff = discrepancy(solution.x)
    np.testing.assert_allclose(diff[:, 0], 0.0, atol=1.0e-11)
    assert (abs(diff[:, 1]) > gain[witness]).all()
    legs, nominal, predicted, pad = detector.predict(data, 3e-7)
    for k, j in enumerate(i):
        (pos,) = np.flatnonzero(legs == j)
        assert abs(nominal[pos] - ordinary[k, 1]) < 1.0e-12
        assert abs(predicted[pos] - ordinary[k, 1] - diff[k, 1]) < pad[pos]
    # The unperturbed corner is outside the open square.
    keep, _, _ = pairs.certify(terms[both], np.zeros_like(xy), 3e-7)
    assert not keep.any()


def test_bet_on_interval():
    for target in (0.05, 0.32, 0.49, 0.93):

        def factor(y):
            return np.exp(
                detector.bet(np.array([y]), np.array([target]), np.array([0.4]), 0.08)
            )

        for p in (0.32, 0.39, 0.48):
            assert p * factor(True) + (1 - p) * factor(False) <= 1 + 1e-14
