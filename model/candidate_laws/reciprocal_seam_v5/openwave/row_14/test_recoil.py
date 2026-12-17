"""A split release fails the even recoil sign on each arm of the World guide."""

import json
from pathlib import Path

import numpy as np

from . import recoil as m


def test_split_recoil():
    result = m.report()
    path = Path(m.__file__)
    stored = json.loads(path.with_suffix(".json").read_bytes())
    launch = json.loads(path.with_name("uniform.json").read_bytes())
    unit = result["unit"]
    for key in result.keys() - {"N", "P"}:
        assert result[key] == stored[key]
    for key in ("manifest", "homes", "unit", "width"):
        assert result[key] == launch[key]
    assert m.pencil_error() < 4e-6 < m.pencil_error(m.u.WIDTH // 2)
    assert np.all(np.array(m.FLOORS) > 4e-6 * np.array(m.NORMS))
    copy, gradient, margin = [], [], []
    for arm in ("N", "P"):
        for key, item in result[arm].items():
            np.testing.assert_allclose(item, stored[arm][key], atol=4, rtol=0)
        data = {key: np.asarray(x) / unit for key, x in result[arm].items()}
        baseline = data["baseline"]
        np.testing.assert_allclose(
            baseline[:, 0], np.array(launch[arm]["action"]) / unit, rtol=0, atol=1e-7
        )
        shells = np.asarray(launch[arm]["shells"]) / unit
        np.testing.assert_allclose(
            baseline[:, 3:], shells[:, [0, 4]], rtol=0, atol=1e-7
        )
        assert min(data["floor_observed"] - m.FLOORS) > 0
        split, coherent, mixed = data["copy_change"]
        assert np.max(abs(mixed)) < 1e-7
        assert split[0].max() < -0.065 and coherent[0].min() > 0.085
        assert split[1].max() < -0.012 and coherent[1].min() > 0.014
        assert split[3, 2] < -0.0022 and split[4, 2] > 0.006
        if arm == "N":
            assert baseline[0, 3] + split[3, 2] > 0.009
            assert baseline[0, 4] + split[4, 2] < -0.03
        copy.append(split[0])
        gradient.append(data["radial_second"][0])
        margin.append(2 * 4e-6 * m.NORMS[0] * data["radial_norm_squared"])
    # Common errors on the two unperturbed and two perturbed price estimates.
    delta = copy[0] - copy[1]
    err = 4 * (0.003 + 2 * m.u.cost_error() * m.NORMS[0])
    assert delta[0] > err and delta[1] < -err
    # The independent radial probes also give opposite N-minus-P responses.
    diff = gradient[0] - gradient[1]
    error = sum(margin)
    assert diff[0] > error[0] and diff[1] < -error[1]


def test_constant_phase_and_readout_identity():
    # Independent two-layout check of the sign, colour trace and factor of two.
    n = 10
    f = np.eye(n)
    f[0, 5] = f[5, 0] = 0.5
    state = np.zeros(n, complex)
    state[[0, 5]] = (1, (3 + 4j) / 5)
    rho = np.outer(state, state.conj()) / 2
    c = (f * rho.T).reshape(2, 5, 2, 5).sum((1, 3)).real
    lap = np.diag(c.sum(1)) - c
    for angle in (0.0, 0.5, np.pi):
        z = np.exp(1j * np.array([0.2, 0.2 + angle]))
        pred = -(z.conj() @ lap @ z).real

        def read(z):
            v = state * np.repeat(z, 5)
            return (v.conj() @ f @ v).real / 2

        actual = (read(z) + read(z.conj())) / 2 - 1.3
        assert abs(pred - actual) < 1e-12
    assert abs(pred / 2 - (1 - 1.3)) < 1e-12
