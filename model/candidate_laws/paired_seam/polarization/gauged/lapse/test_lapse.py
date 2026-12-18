"""Tests of local clocks and independent ways of changing a source."""

from dataclasses import replace

import numpy as np
import pytest
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

from .....reciprocal_seam_v6.geometry import load_sphere
from ....reader import Band
from ...law import hopping
from ..contact import panel
from ..timing.reader import local_advance, ratio
from .held import observe as held_train
from .path import HOMES, compare, energy_control, launch, observe, system
from .reader import infer_mixing, network, reconstruct
from .spheres import clock_rates, compare_sphere, exposure, ratios, word


def test_a_moving_source_and_the_unchanged_control():
    control = compare(0.)
    changed = compare(1.)
    for r in (control, changed):
        m = r["single_preparation_mixing"]
        assert 11.998 < m.low < 12 < m.high < 12.002
        clocks = r["same_home_comparison"]
        phases = clocks["weak_over_colour"]
        assert 1.499 < phases.low < 1.5 < phases.high < 1.501
        expected = 1.5**2*(1.25**2 if r["strength"] else 1.)
        transfer = clocks["relative_transfer_per_squared_tilt"]
        assert expected-.01 < transfer.low < expected < transfer.high < expected+.01
        s = r["inferred_strength"]
        assert s.low <= r["strength"] <= s.high and s.high-s.low < .002
    predicted = changed["weak_source_prediction"]
    assert .20 < predicted.low < predicted.high < .22
    assert changed["weak_source_reading"].high < changed["comparisons"][2].low
    assert control["weak_source_reading"].low > predicted.high
    for rate in control["relative_to_zero"]:
        assert rate.low <= 1 <= rate.high
    slow, other = changed["relative_to_zero"][1:]
    assert slow.low <= 1 <= slow.high
    assert 1.498 < other.low < 1.5 < other.high < 1.502
    assert other.low > control["relative_to_zero"][2].high
    # Matched appointment, distinct electric costs. The global control on
    # timings is stronger than initial slopes and holds at every delay.
    t = panel(hopping(load_sphere(1)), HOMES, 1)
    h = system(t, 0.)
    a = observe(h, 0, False, .0016)
    b = observe(h, 0, True, .0016)
    np.testing.assert_allclose(a.tilt, b.tilt, atol=1e-12, rtol=0)
    np.testing.assert_allclose(a.loss, b.loss, atol=1e-12, rtol=0)
    # Both launches have zero initial cost. When the four occupations can
    # separate, the changed interaction also alters the later return.
    initial = changed["records"][0][0]
    for data in (initial, a):
        measured = local_advance(data.tilt, 1e-10)
        assert measured.low < 12*.0016 < measured.high
    assert np.max(abs(np.subtract(initial.tilt, a.tilt))) > 1e-5
    h = system(t, 1.)
    c = observe(h, 0, True, .0016)
    assert np.max(abs(np.subtract(c.tilt, b.tilt))) > .12
    with pytest.raises(ValueError):
        observe(h, 1, True, .03)


def test_gauss_words_move_and_the_probe_does_not_read_the_source_label():
    t = panel(hopping(load_sphere(1)), HOMES, 1)
    h = system(t, 1.)
    assert h.shape == (6**5, 6**5)
    assert np.max(abs((h-h.getH()).data), initial=0.) < 1e-14
    start = np.zeros(h.shape[0])
    start[launch(0, True)] = 1.
    end = expm_multiply(-.31j*h, start)
    assert np.linalg.norm(end.reshape(6, -1)[:2]) > .01
    train = observe(h, 0, True, .0017)
    same = observe(h, 0, True, .0017, 2)
    np.testing.assert_allclose(train.tilt, same.tilt, atol=1e-12, rtol=0)
    np.testing.assert_allclose(train.loss, same.loss, atol=1e-12, rtol=0)
    weak = observe(h, 0, True, .0017, 3)
    assert np.max(abs(np.subtract(train.tilt, weak.tilt))) > .1


def test_an_energy_change_at_fixed_initial_flux():
    t = panel(hopping(load_sphere(1)), HOMES, 1)
    for strength in (0., 1.):
        h = system(t, strength)
        out = energy_control(h)
        a, b = out["energy"]
        assert abs(b-a-72) < 1e-12
        assert out["initial_tilt_slope"] == [24., 24.]
        assert abs(np.diff(out["early_loss"])[0]) < 1e-14
        first, second = out["later_tilt"]
        if strength:
            assert 2e-6 < second-first < 3e-6
        else:
            assert abs(second-first) < 1e-11

    # Independent parity product preparation and direct Taylor steps.
    column = np.eye(6)[:, 4:5]
    for _ in range(4):
        column = np.vstack((column, column, np.zeros((4*len(column), 1))))/np.sqrt(2.)
    for _ in range(32):
        term = column
        for k in range(1, 23):
            term = (-.5j/(32*k))*(h @ term)
            column = column + term
    pair = column.reshape(-1, 6)[:, 4:]
    checked = (np.linalg.norm(pair[:, 0]+1j*pair[:, 1])**2
               - np.linalg.norm(pair[:, 0]-1j*pair[:, 1])**2)/2
    assert abs(second-checked) < 1e-11


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_direct_full_spin_detector_excluded_from_the_reconstruction(level):
    g = load_sphere(level)
    t = hopping(g)
    base, changed = [held_train(t, clock_rates(g, word(g, split), 1.), 0, tick).read(1e-10)
                     for split, tick in ((False, .0147), (True, .0154))]
    observation = ratio(changed, base)
    for held in (True, False):
        out = compare_sphere(level, held=held)
        mixing = out["single_preparation_mixing"]
        assert 11.999997 < mixing.low < 12 < mixing.high < 12.000003
        assert out["largest_width"] < .029
        assert out["relative_to_zero"][2].low > 1.49
        prediction = out["held_zero"]
        assert 1.346 < prediction.low < prediction.high < 1.352
        assert prediction.low < observation.high and prediction.high > observation.low
        null = compare_sphere(level, 0., held=held)
        assert null["held_zero"].low < 1 < null["held_zero"].high < prediction.low


def test_root_check_excludes_a_pure_change_of_the_local_parity_coefficient():
    g = load_sphere(1)
    p, _ = network(hopping(g), 2)
    rates = clock_rates(g, word(g, True), 1.)
    # If only the parity term is multiplied by the site rate, escape
    # stays unchanged. All measured ratios become inverse rate squares.
    reports = [Band(1/d**2-1e-6, 1/d**2+1e-6) for d in rates]
    _, prediction = reconstruct(p, reports[1:])
    assert prediction.high < 1.001 < 2.24 < reports[0].low


def test_one_home_unit_and_resolution():
    g = load_sphere(1)
    t = hopping(g)
    p, total = network(t, 2)
    rng = np.random.default_rng(1284)
    d = rng.uniform(.53, 1., size=t.shape[0]//2)
    ideal = (p @ d)/d
    for m in (5.7, 11., 13.2):
        row = [Band(z*.99999, z*1.00001) for z in ideal*total/m**2]
        found = infer_mixing(p, total, row)
        assert m-.0001 < found.low < m < found.high < m+.0001
    data = [Band(x-1e-7, x+1e-7) for x in ideal[1:]]
    rates, root = reconstruct(p, data)
    assert root.low < ideal[0] < root.high
    assert all(r.low <= value <= r.high for r, value in zip(rates, d/d[0], strict=True))
    with pytest.raises(ValueError, match="unresolved"):
        reconstruct(p, [Band(.01, 2.)]*len(data))
    with pytest.raises(ValueError):
        reconstruct(p, data[:-1])
    with pytest.raises(ValueError):
        network(csr_matrix((4, 4)), 2)
    with pytest.raises(ValueError):
        ratios(d, p, total, replace(exposure(g, t), derivative_error=1.))
    with pytest.raises(ValueError):
        compare_sphere(4, radius=1e-10)
    with pytest.raises(ValueError):
        clock_rates(g, word(g, True), -1.)
