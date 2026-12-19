"""Cross-check the information cut and the two separate observation channels."""
import base64
from dataclasses import replace
from hashlib import sha256
import json
import zlib

import numpy as np
import pytest

from ...chime import sphere
from ...unison_loom import balance
from .. import clock_trial as trial
from . import boundary, forecast, reports, score


@pytest.fixture(scope='module')
def delivered():
    base = trial.ROOTS['spindle']
    key = 'L2-9093'
    entry = json.loads((base/'manifest.json').read_bytes())[key]
    return trial.read(base, key, entry)


def test_forecast_when_the_suffix_does_not_exist(delivered):
    info, tape, _ = delivered
    full = forecast.predict(reports.prefix(info, tape))
    h = reports.CUT
    # Physically remove all later transfers, meters, settlement and even the duration.
    raw = sphere._codes(info)[:, :3*h].tobytes()
    visible = {k:info[k] for k in ('partners', 'faces', 'neighbors')}
    visible.update(records=base64.b64encode(zlib.compress(raw)).decode(),
                   records_sha256=sha256(raw).hexdigest())
    cut = {k:v[:h].copy() for k, v in tape.items()}
    actual = forecast.predict(reports.prefix(visible, cut))
    for name in vars(actual):
        np.testing.assert_array_equal(getattr(full, name), getattr(actual, name))
    missing = score.evaluate(visible, cut)
    assert all(r['scheduled'] > 0 and not r['observed'] for r in missing['panels'].values())
    assert score.evaluate(visible, {'rate':cut['rate'][:-1]})['status'] == 'short'
    assert score.evaluate(info, tape)['panels']['all_half']['observed'] > 0


def test_bad_calibration_stays_ungraded(delivered):
    info, tape, _ = delivered
    data = reports.prefix(info, tape)
    assert forecast.predict(replace(data, closing=0*data.closing)) is None
    assert forecast.predict(replace(data, loop=-data.loop)) is None
    with pytest.raises(ValueError):
        forecast.predict(reports.prefix(info, tape, 25))


def test_independent_seam_and_corner_projections(delivered):
    info, tape, signs = delivered
    data = reports.prefix(info, tape)
    basis = data.basis
    _, _, flux, _, _, _, opening, closing, z, force = balance.observations(info, tape, signs)
    w = basis.seams
    np.testing.assert_allclose(w.T@w, np.eye(len(basis.k)), atol=1.e-12)
    np.testing.assert_allclose(force.T@w, reports.H*basis.k*basis.corners, atol=1.e-12)
    np.testing.assert_allclose(flux[:reports.CUT]@w, data.drive, atol=1.e-12)
    np.testing.assert_allclose(z[:reports.CUT]@basis.corners, data.loop, atol=1.e-12)
    np.testing.assert_allclose((opening-closing)[:reports.CUT]@w, data.opening-data.closing,
                               atol=1.e-12)


def test_sequential_filter_equals_joint_segment():
    k, st, q, r, noise = 2., .55, .4, .94, 1.6
    y = np.array([-.7, .4, 1., -2., 3., 1.])
    drive = np.array([1., 0., -1., 1., -1., 0.])
    start = (.3, -.5, .82, .2, 1.2)
    state, score_sum = start, 0.
    for jump, answer in zip(drive, y, strict=True):
        state, ll = forecast.update(state, k*st, k, jump, answer, noise, q, r)
        score_sum += ll
    joint = boundary.joint(y, drive, k, st, q, r, noise, start)
    assert score_sum == pytest.approx(joint, abs=1.e-12)


def test_first_hidden_opening_precedes_the_next_transfer():
    k, u, r, x, p = 2., 1.2, .95, .7, .2
    direct = forecast.trajectory(k, u, r, x, p, [0., 0.])
    forced = forecast.trajectory(k, u, r, 0., 0., [1., -1.])
    carried = forecast.trajectory(k, u, r, x, p, [1., -1.])
    np.testing.assert_allclose(carried, direct+forced, atol=1.e-13)
    assert direct[0] == u*x
    assert forced[0] == 0.
    assert forced[1] == u*reports.H


def test_covariance_combines_only_simultaneous_readings():
    class Meters:
        corners = np.array([[1., 1., 1.], [1., -1., 0.]])

    y = np.array([1., 3., 2.])
    a = np.array([.5, 2., 1.])
    b = np.array([0., .5, 2.])
    columns = np.arange(3)
    v = 4*reports.ALPHA/reports.S
    for t, expected in [([1, 1, 1], 2.), ([1, 1, 2], 6.)]:
        gain, var = score.contrast(Meters, y, a, b, np.array(t), columns)
        assert gain == pytest.approx(np.sum((y-b)**2-(y-a)**2))
        assert var == pytest.approx(v*expected)


def test_reported_totals():
    result = json.loads(score.RECEIPT.read_bytes())
    rows = result['records']
    assert list(rows) == score.KEYS
    assert len(rows) == result['starts'] == 64
    assert sum(r['status'] == 'short' for r in rows.values()) == result['short']
    assert sum(r['status'] == 'calibration' for r in rows.values()) == result['failed']
    for panel, summary in score.summarize(rows).items():
        report = result['panels'][panel]
        for key in ('starts', 'scheduled', 'observed'):
            assert report[key] == summary[key]
        for control in score.CONTROLS:
            for name, stats in summary['tests'][control].items():
                for key, value in stats.items():
                    assert report['tests'][control][name][key] == pytest.approx(value, abs=1.e-9)
