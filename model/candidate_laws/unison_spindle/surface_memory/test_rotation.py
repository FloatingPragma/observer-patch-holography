"""Independent checks for the two-meter rotation experiment."""
import json

import numpy as np
import pytest

from ...unison_loom import balance
from .. import clock_trial as trial
from . import reports, rotation


@pytest.fixture(scope='module')
def archive():
    base = trial.ROOTS['spindle']
    entry = json.loads((base/'manifest.json').read_bytes())['L2-9093']
    return trial.read(base, 'L2-9093', entry)


def test_second_meter_is_a_difference_on_the_right_reports(archive):
    info, tape, signs = archive
    t, row = rotation.read(info, tape)
    assert 0 < row['complete'] < row['eligible']
    basis = reports.layout(info)
    _, _, flux, _, _, _, opening, closing, z, _ = balance.observations(info, tape, signs)
    # Whole groups stay together, even when individual frequencies coincide.
    keep = np.array([np.isin(basis.k, t.k)]).ravel()
    np.testing.assert_array_equal(basis.k[keep], t.k)
    w = basis.seams[:, keep]
    for j in range(4):
        for i, time in enumerate(t.rows[j]+reports.CUT):
            before = (closing[time-1]+opening[time])/2
            after = (closing[time]+opening[time+1])/2
            change = (flux[time]-(after-before))@w[:, i]
            assert change/(reports.H*t.k[i]) == pytest.approx(t.electric[j, i], abs=1.e-10)
            assert z[time]@t.corners[:, i] == pytest.approx(t.loop[j, i], abs=1.e-10)


def test_propagated_variance_from_individual_meter_coefficients(archive):
    info, tape, _ = archive
    t, _ = rotation.read(info, tape)
    weights = np.sin(np.arange(t.rows.size)).reshape(t.rows.shape)
    # Assemble the two sums on physical meter columns, allowing repeated columns.
    basis = reports.layout(info)
    w = basis.seams[:, np.isin(basis.k, t.k)]
    a = np.zeros((reports.CUT, len(t.corners)))
    b = np.zeros((reports.CUT+1, len(w)))
    c = np.zeros_like(b)
    for (j, i), time in np.ndenumerate(t.rows):
        a[time] += t.corners[:, i]*weights[j, i]
        col = w[:, i]*weights[j, i]/(2*reports.H*t.k[i])
        b[time] += col
        b[time+1] -= col
        c[time-1] += col
        c[time] -= col
    expected = [reports.ALPHA*np.sum(a*a)/reports.S, np.sum(b*b+c*c)/reports.S]
    np.testing.assert_allclose(rotation.variance(t, weights), expected, rtol=1.e-11)


def test_signed_slopes_by_joint_regression(archive):
    info, tape, _ = archive
    t, _ = rotation.read(info, tape)
    for j in range(4):
        y = np.column_stack((t.loop[j], t.electric[j]))
        beta = np.linalg.lstsq(np.column_stack((t.p, t.x)), y, rcond=None)[0]
        fit = rotation.slopes([t], j)
        np.testing.assert_allclose(fit['slope'], beta[j % 2]*(1, -1, -1, 1)[j])
        assert fit['omit_min'] is None
    assert rotation.slopes([], 0) is None


def test_endpoint_is_hidden_until_the_next_opening(archive):
    info, tape, _ = archive
    full, _ = rotation.read(info, tape)
    stop = reports.CUT+int(full.rows.max())+1
    short, audit = rotation.read(info, {k:v[:stop] for k, v in tape.items()})
    assert audit['complete'] == int((full.rows[-1] < full.rows.max()).sum())
    assert short.rows.max() < full.rows.max()
    other = {k:v.copy() for k, v in tape.items()}
    other['rate'][reports.CUT:] *= -1
    flipped, _ = rotation.read(info, other)
    for key in ('direct', 'reverse', 'x', 'p', 'rows', 'electric'):
        np.testing.assert_array_equal(getattr(full, key), getattr(flipped, key))
    np.testing.assert_array_equal(full.loop, -flipped.loop)


def test_new_sample_is_separate():
    assert not set(rotation.KEYS).intersection(rotation.FIRST_KEYS)
    assert len(set(rotation.KEYS)) == 96
