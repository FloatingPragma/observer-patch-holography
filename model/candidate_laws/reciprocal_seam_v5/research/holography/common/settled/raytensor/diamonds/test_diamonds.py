"""Check the first-response reader without fitting a lapse, a source or a bearing."""

import json
from math import cosh, exp, log, pi, sinh, sqrt
import os
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

from .....seeded_replay import check_draws
from . import contacts as c, experiment as e, reading as r


def test_replay():
    saved = json.loads(e.OUTPUT.read_bytes())
    fresh = json.loads(e.render(e.run()))
    # Only the separate held calibration can redraw. Every empty interval stays fixed.
    assert saved["empty"] == fresh["empty"]
    check_draws(saved, fresh, "0545d6c3a69bc161f4a637b6d144031d2c078a62083e6ff52ee7a05b89edebcb")
    check_displaced(fresh["held"])


def test_collider():
    root = os.getenv("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to repeat the two probe comparisons")
    tables = c.collider(Path(root))
    np.testing.assert_allclose(tables[0], tables[1], rtol=0, atol=1e-12)
    assert np.max(abs(tables[2] - tables[0])) > 0.10
    assert np.max(abs(tables[3] - tables[0])) > 0.07
    assert tables[0, 5, 5] > tables[2, 5, 5] > tables[3, 5, 5]


def test_two_kinds_of_return():
    # Build both instruments directly on the OPH generator in native owner order.
    # Each possible tracer position has the same price, even at the junction.
    reg = c.path.p.law
    for label, other, fields, price in [(4, 0, c.FIELDS, 2), (5, 1, [-2]*7, 28)]:
        start = {h: (other if h != c.path.D else label) for h in c.path.HOMES}
        sector = reg.Sector(c.path.EDGES, start, list(fields))
        assert len(sector.words) == 8
        np.testing.assert_allclose(sector.electric, price/108, rtol=0, atol=1e-14)
        order = np.argsort([c.path.HOMES.index(sector.owners[row.index(label)])
                            for row in map(tuple, sector.words)])
        for k, (i, j) in enumerate(c.programs()["edges"]):
            basis = np.eye(8)[i] - np.eye(8)[j]
            expected = price/108 * np.eye(8) + pi/4 * np.outer(basis, basis)
            actual = sector._generator((k,))[np.ix_(order, order)]
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13)


def test_integral():
    # Integrate directly over the direction cosine of a uniform scatter location.
    # No ellipsoid coordinates are used here.
    for s2 in (0.36, 0.75, 1.0):
        radius = sqrt(1 - s2)
        for t in (1, 2):
            def section(h):
                if radius == 0:
                    return (sinh(h) / cosh(h))**3

                def density(x):
                    threshold = (1 - cosh(h)*sqrt(s2*(1 - x*x))) / (x * radius)
                    return 1.5*x*x * (1 - max(-1, min(1, threshold)))

                # Along the polar line the endpoints follow by velocity addition.
                u = sinh(h) / cosh(h)
                a, b = abs((radius-u)/(1-radius*u)), (radius+u)/(1+radius*u)
                return quad(density, 0, 1, points=[a, b], epsabs=1e-12)[0]

            integral = 2*quad(section, 0, t*log(2)/2, epsabs=1e-12)[0]
            assert abs(integral - e.content(s2, t)) < 1e-11


def test_literal():
    trial = json.loads(e.OUTPUT.read_bytes())["literal"]
    expected = 512 * e.content(0.75, 1)
    n = trial["intervals"]
    q = r.displaced(1)[0][0]/2
    assert abs(trial["eligible"] / n - expected) < 0.10
    assert abs(trial["empty"]/n - exp(-expected*q*q)) < 0.03
    assert abs(trial["copied_empty"]/n - exp(-expected*q)) < 0.03
    assert trial["admissions"] >= 4 * trial["eligible"]
    assert trial["local_loss"] and trial["central_loss"]


def test_unlabelled_durations():
    counts = r.data()
    for (i, j, mode, full), row in zip(e.tests(), counts, strict=True):
        expected = 1 - c.POINTS[j] @ c.POINTS[j]
        for arm in row:
            width, factor = r.decode(arm)
            assert width[0] <= expected <= width[2]
            assert max(abs(width - width[1])) < 1.5e-7
            assert max(abs(factor - factor[1])) < 4.1e-7
    assert r.compare().all()
    with pytest.raises(ValueError):
        r.decode([0, 0, 0])
    with pytest.raises(ValueError):
        r.decode([e.N//2, e.N//16, e.N//2])


def test_off_centre():
    check_displaced(json.loads(e.OUTPUT.read_bytes())["held"])


def check_displaced(held):
    counts = r.data()
    full = r.relative(counts[62], counts[63])
    ordinary, fisher = r.displaced(1)
    assert 6.80e-7 < ordinary[0] - fisher[0] < 6.82e-7
    assert np.all(full[:, :2, 0] < ordinary[:, None])
    assert np.all(full[:, :2, 2] > ordinary[:, None])
    assert np.all(full[:, :2, 0] > fisher[:, None])
    assert abs(full[:, :2].mean(axis=0) - 1).max() < 1.5e-8
    # The copied control is normalized at a fair input. It fails on the contrast.
    for j in (60, 62):
        observed = r.relative(counts[j], counts[j+1])
        d = r.difference(observed)
        assert np.all(d[:2, 0] > d[2, 2])
    for k, row in enumerate(held):
        for other in (2*r.forecast.aperture(row, 0.75, "angle"),
                      4*r.forecast.costbox(row["clock"]["pairs"])**2/0.75):
            assert r.contains(full[k, :2], other)
            assert other[0] > fisher[k]
    ordinary, fisher = r.displaced(7/128)
    small = r.relative(counts[60], counts[61])
    for candidate in (ordinary, fisher):
        assert np.all(small[:, :2, 0] < candidate[:, None])
        assert np.all(small[:, :2, 2] > candidate[:, None])


def test_ten_sources_and_holdouts():
    shots = r.data()[:55].reshape(11, 5, 2, 3)
    with pytest.raises(ValueError):
        r.predict(shots)
    prediction = r.predict(shots[:10])
    held = np.array([r.normal(shots[-1]), r.projection(shots[-1, -1], sqrt(1-3*(7/16)**2))])
    assert r.contains(prediction, held) and np.all(prediction[:, 0] > 0)
    # Reveal direction and the held cuts only for the score.
    for setting, row in zip(e.reader.panel.settings(), shots, strict=True):
        t, x, y, _ = map(float, setting.normal)
        contraction = (t + 0.6*x + 0.8*y)**2
        bounds = r.normal(row)
        assert bounds[0] < contraction < bounds[2]
    # The held XY tilt uses opposite signs on X and Y.
    assert held[1, 0] < (49/80)**2 < held[1, 2]
