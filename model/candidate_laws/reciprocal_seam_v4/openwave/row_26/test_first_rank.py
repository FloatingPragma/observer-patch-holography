"""Independent checks of the two complex inputs and the terminal score gradients."""

from itertools import product
import json

import numpy as np
import pytest

from . import first_rank as f
from . import source_metric as source
from . import spot_metric as m


def test_receipt():
    assert f.report() == json.loads(f.OUT.read_text())


@pytest.mark.parametrize("tag,j", f.CASES)
def test_two_shared_inputs(tag, j):
    # Infer the two rows in the uniform-colour control. The same kernel
    # must kill all right-output amplitudes for *each* ordered GH word.
    s = m.chart(3, 3, tag, 0)
    a, where = m.starts(s, tag, 3, 3)
    for t in range(1, 6):
        a = m.evolve_step(s, s.layers[t % 5], a)
        if t == 1:
            u = a[where == 3]
    v = a[where == 2]
    _, vals, vh = np.linalg.svd(np.vstack((u, v)))
    assert min(vals) > 0.1
    null = vh.conj().T[:, 2:]
    for g, h in product((1, 2, 3), repeat=2):
        s = m.chart(g, h, tag, j)
        a, where = m.starts(s, tag, g, h)
        a = a @ null
        for t in range(1, 12):
            a = m.evolve_step(s, s.layers[t % 5], a)
            if t in (8, 9, 10):
                assert np.linalg.norm(a[np.isin(where, [3, 6, 7, 8])]) < 1e-13
            if t == 11:
                assert np.linalg.norm(a[where == 3]) > 0.01


def axial(forms):
    """Differentiate raw quartic masses exactly from 13 focus settings."""
    step, h = 0.018, 1 / 24
    rows = np.vstack([np.zeros(3), *(k * np.eye(3) for k in (-2, -1, 1, 2))])
    launches = np.array([m.feature(m.CENTRE + step * x) for x in rows])
    gain = np.sum(abs(launches @ m.settings()) ** 2, axis=1)
    assert np.max(gain) < 100
    arms = []
    for arm in (-1, 1):
        mass = np.einsum(
            "xi,aij,xj->xa", launches, forms[0] + arm * h * forms[1], launches
        )
        rates = mass / mass.sum(1)[:, None]
        calibrated = rates * gain[:, None]
        a, b, c, d = np.split(calibrated[1:], 4)
        arms.append(np.vstack([calibrated[0], (a - 8 * b + 8 * c - d) / (12 * step)]))
    base, slope = (arms[1] + arms[0]) / 2, (arms[1] - arms[0]) / (2 * h)
    return ((slope[1:] - base[1:] * (slope[0] / base[0])) / base[0]).T


@pytest.mark.parametrize("case", json.loads(f.OUT.read_text())["cases"])
def test_finite_positions(case):
    for t, forms in m.panels(case["tag"], case["initial_GH"], range(9, 13)).items():
        a = axial(forms)
        np.testing.assert_allclose(a, source.records(forms)[4], atol=1e-9, rtol=0)
        if t == 12:
            val = np.linalg.det(a[[2, 3, 6]])
            assert abs(val - case["cdg_12"]) < 1e-9
        else:
            val = np.linalg.det(a[[3, 6]][:, [2, 0]])
            assert abs(val - case["dg_zx_9_10_11"][t - 9]) < 1e-9
            assert np.linalg.svd(a, compute_uv=False)[-1] < 1e-9
        if t in (9, 10):
            edited = forms.copy()
            if t == 9:
                edited[:, 3] /= 2
                edited[:, 0] += edited[:, 3]
                control = np.linalg.det(axial(edited)[[0, 3, 6]])
                assert abs(control - case["half_d_to_a_9"]) < 1e-9
            else:
                edited[:, 3] += edited[:, 0]
                control = np.linalg.det(axial(np.delete(edited, 0, axis=1))[[2, 5, 6]])
                assert abs(control - case["d_with_a_10"]) < 1e-9
