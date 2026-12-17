"""Independent normal-mode calculation of the two phase calibrations."""

import json

import numpy as np
import pytest

from . import phase_source as source
from . import phase_transfer as predict


def saved(name):
    return json.loads((source.HERE / f"{name}.json").read_bytes())


def test_certified_input_and_filters():
    data = source.prepare()
    assert data == saved("phase_records")
    assert "25-66" not in data["sources"]
    assert len(data["target_initial"]) == 2
    forecasts = predict.report(data, saved("phase_filters"))
    assert forecasts == saved("phase_prediction")
    for row in data["sources"].values():
        # Build the filters *before* revealing either preparation.
        fit = predict.propose({k: v for k, v in row.items() if k != "signals"})
        assert sum(fit.values()) == 0
        rerun = predict.predict(row, data["target_initial"], data["unit"], fit)
        assert rerun["probability_error_upper"] < 0.00055
        with pytest.raises(ValueError, match="Inconsistent calibration"):
            predict.certify(row, [data["unit"]] * 2, data["unit"], fit)


def operators():
    board = saved("history")["experiment"]
    l, r = np.asarray(board["faces"]).T
    area = np.array(board["corners"]) / 6
    c = (np.eye(len(area))[l] - np.eye(len(area))[r]) / np.sqrt(area)
    w, u = np.linalg.eigh(c.T @ c)
    w = w[1:]
    return board["seams"], w, c @ u[:, 1:]


def test_phase_quadrature_and_held_comparisons():
    records = saved("phase_records")
    forecasts = saved("phase_prediction")["observers"]
    prior = saved("probabilities")["vacuum"]
    (s1, s2, t, _), w, b = operators()
    assert w.min() > 1 and w.max() < 9
    omega = np.sqrt(w * (1 - w / 36))
    phi = 2 * np.arcsin(np.sqrt(w) / 6)

    def detector(s, n):
        angle = np.outer(np.arange(n + 1), phi)
        weight = b[s] ** 2 / w / (4 * omega)
        theta = (
            np.sin(angle) @ weight + np.arange(n + 1) * (1 - np.sum(b[s] ** 2 / w)) / 12
        )
        gamma = (1 - np.cos(angle)) * weight
        return theta, {
            "vacuum": gamma.sum(axis=1),
            "changed": gamma @ (2 - np.cos(7 * phi)),
        }

    def clicks(theta, gamma):
        z = np.exp(-gamma - 1j * theta)
        return np.column_stack(((1 + z.real) / 2, (1 - z.imag) / 2))

    theta, held = detector(t, 32)
    np.testing.assert_allclose(
        clicks(theta, held["vacuum"]), prior[str(t)], atol=1e-12, rtol=0
    )
    for name, s in zip(("1-3", "10-11"), (s1, s2), strict=True):
        inp = records["sources"][name]
        proposal = forecasts[name]
        ang, gam = detector(s, 1056)
        np.testing.assert_allclose(
            clicks(ang, gam["vacuum"]), prior[str(s)], atol=5e-13, rtol=0
        )
        np.testing.assert_allclose(
            np.diff(ang) * 12, np.asarray(inp["self"][:-1]) / 1e16, atol=6e-13, rtol=0
        )
        # Recover the cross increments from the two pairs, conditioning on the
        # target word and reading both axes on separately prepared copies.
        n = len(inp["mixed"])
        chi = (
            np.sin(np.outer(np.arange(n + 1), phi)) @ (b[s] * b[t] / w / (2 * omega))
            - np.arange(n + 1) * np.sum(b[s] * b[t] / w) / 6
        )
        words = []
        for bit in (0, 1):
            joint = clicks(ang[: n + 1] + bit * chi, gam["vacuum"][: n + 1]) / 2
            words.append(4 * joint[:, 0] - 1 - 1j * (4 * joint[:, 1] - 1))
        z = words[1] / words[0]
        steps = -6 * np.angle(z[1:] / z[:-1])
        np.testing.assert_allclose(
            steps, np.array(inp["mixed"]) / 1e16, atol=1e-13, rtol=0
        )
        lo, hi = np.array(proposal["mixed_537"]) / 1e9
        actual = (b[s] * b[t]) @ np.cos(537 * phi)
        assert lo < actual < hi
        assert not lo <= -actual <= hi
        assert not lo <= 0 <= hi
        for prep in held:
            np.testing.assert_allclose(
                gam[prep], np.asarray(inp["signals"][prep]) / 1e16, atol=1e-13, rtol=0
            )
            target = clicks(theta, held[prep])[1:]
            limits = np.asarray(proposal["signals"][prep]) / 1e9
            assert np.all(target > limits[:, :, 0]) and np.all(target < limits[:, :, 1])
        assert (
            proposal["signals"]["vacuum"][-1][1][0]
            > proposal["signals"]["changed"][-1][1][1]
        )


def test_phase_reversal_is_invisible_in_a_single_prediction():
    data = saved("phase_records")
    coeff = saved("phase_filters")
    for name, row in data["sources"].items():
        original = saved("phase_prediction")["observers"][name]
        row["mixed"] = [-v for v in row["mixed"]]
        a = {int(k): -v for k, v in coeff[name].items()}
        flipped = predict.predict(row, data["target_initial"], data["unit"], a)
        assert flipped["signals"] == original["signals"]
        assert flipped["mixed_537"] == [-v for v in original["mixed_537"][::-1]]
