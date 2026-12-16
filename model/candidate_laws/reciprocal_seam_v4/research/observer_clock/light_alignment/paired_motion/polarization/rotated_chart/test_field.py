"""Check both probe locations by propagating the charge forward."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from ... import survey
from .. import transport
from . import chart, field, turn


@pytest.fixture(scope="module")
def observed():
    ports = transport.build(survey.recover(), True)
    centre, = np.flatnonzero(ports.reports == 5854)
    return chart.restrict(ports, centre, chart.actions(ports))


def test_forward_excess_and_zero_slope(observed):
    ports, images = observed
    time = field.PILOT[0]
    for vector in (True, False):
        data, prices, readers = field.instrument(ports, 5854, vector)
        derivative = field.slope(data, prices, readers, time)
        step = 1/4096
        plus, minus = [field.generator(data, prices, x) for x in (step, -step)]
        y = turn.act(images[4], transport.AXES[1])
        assert np.max(abs(plus @ y-y @ minus)) < 1e-13

        def excess(h):
            out = expm_multiply(-1j*time*h, readers[:, :2] @ field.TAGS)
            rates = abs(readers.conj().T @ out)**2
            return rates.reshape(2, 2, 2).mean(axis=1)

        # The filled inventory is identical for the two inputs at each phase.
        difference = (excess(plus)-excess(minus))/(2*step)
        np.testing.assert_allclose(difference, derivative, rtol=0, atol=1e-8)
        np.testing.assert_allclose(derivative[0], 0., atol=1e-12)
        expected = [-.0003812339613, .0003812339613] if vector else [0., 0.]
        np.testing.assert_allclose(derivative[1], expected, atol=1e-12)
        if not vector:
            local = excess(field.generator(data, prices, field.RESERVED[1]))
            np.testing.assert_allclose(local[:, 0], local[:, 1], atol=1e-13)


def test_empty_and_occupied_paths_with_rephasing(observed):
    ports, _ = observed
    # Keep one full star, with every omitted direction reflected.
    centre, = np.flatnonzero(ports.reports == 5854)
    keep = np.sort(np.r_[centre, ports.targets[centre]])
    n = len(keep)
    targets = np.tile(np.r_[n:2*n, :n][:, None], (1, len(ports.weights)))
    for a, i in enumerate(keep):
        for k, j in enumerate(ports.targets[i]):
            if j in keep:
                b = np.searchsorted(keep, j)
                targets[a, k], targets[b+n, k] = b, a+n
    star = transport.Ports(ports.reports[keep], ports.positions[keep], ports.directions,
                           ports.weights, targets)
    data, prices, readers = field.instrument(star, 5854)
    h0 = field.generator(data, prices, 0.)
    values, basis = np.linalg.eigh(h0.toarray())
    occupied = basis[:, values < 0]
    time, beta = field.RESERVED
    h = field.generator(data, prices, beta)
    assert np.max(abs(h-h0)) > 1e-5
    actual = field.probabilities(h, time, occupied, readers)
    u = expm(-1j*time*h.toarray())
    for k, tag in enumerate(field.TAGS.T):
        seats = np.column_stack((occupied, readers[:, :2] @ tag))
        rates = np.sum(abs(readers.conj().T @ u @ seats)**2, axis=1)
        np.testing.assert_allclose(rates.reshape(2, 2).mean(axis=1), actual[:, k],
                                   rtol=0, atol=1e-12)

    phase = diags(np.exp(1j*np.random.default_rng(42).normal(size=len(values))))
    transformed = field.probabilities(phase @ h @ phase.conj().T, time, phase @ occupied,
                                      phase @ readers)
    np.testing.assert_allclose(transformed, actual, rtol=0, atol=1e-12)
    wrong = field.probabilities(phase @ h @ phase.conj().T, time, occupied, readers)
    assert np.max(abs(wrong-actual)) > .01
