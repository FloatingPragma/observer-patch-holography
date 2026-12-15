"""Independent spin amplitudes, field contrasts and frozen routing tests."""

from itertools import product
import json

import numpy as np

from . import cone_selector as c


def panels():
    return np.vstack([np.eye(3), -np.eye(3)]), np.array(
        list(product((-1, 1), repeat=3))
    ) / np.sqrt(3)


def test_sign_is_sufficient_for_every_direction():
    x, y = panels()
    for d in range(1, 5):
        for axes in (x, y):
            u = c.caps.states(axes, d)
            np.testing.assert_allclose(
                u.conj().T @ u * d / len(axes), np.eye(d), atol=2e-14, rtol=0
            )
        j = c.caps.joint(x, y, d)
        np.testing.assert_allclose(
            j[:, :4] + j[:, ::-1][:, :4], 1 / 24, atol=2e-15, rtol=0
        )
        for mask in (x @ y.T < 0, x @ y.T > 0):
            assert np.ptp(j[mask]) < 2e-15
    # Rotating one panel preserves the POVMs but breaks conditional address balance.
    z = y.copy()
    z[:, :2] = z[:, :2] @ np.array([[1, 1], [-1, 1]]) / np.sqrt(2)
    j = c.caps.joint(x, z, 3)
    assert np.ptp(j[0, :4] + j[0, ::-1][:4]) > 0.02


def test_echo_train():
    # Only first nonzero contrasts need the chart. Longer background tails cancel.
    taps, scale, lap, _ = c.ports()
    h, v, w, laplacian = (
        np.array(u, float) for u in (taps[:, 0], taps[:, 3], scale, lap)
    )
    tags = np.array(list(product((-1, 1), repeat=4)))
    sources = np.repeat(tags, 4, axis=0)
    vacancy = np.tile(np.array([2, 1, 0, 0]), len(tags))
    ig = np.zeros_like(h)
    ig[2], ig[1] = 1, -1
    inward = -(ig * vacancy + h * np.tile([1, 1, 1, 0], len(tags)))
    for i, data in enumerate(c.fronts().values(), 1):
        monitor = np.array(taps[:, i], float)
        for gain, wait in ((1, 0), (0.5, 2)):
            field = np.zeros_like(inward)
            flux = np.zeros_like(field)
            trace = []
            turns = []
            for n in range(1, 12 + wait):
                if n in (2, 4):
                    flux += v * sources[:, n // 2 - 1]
                if n == 6:
                    flux += h * sources[:, 2]
                flux -= (inward + laplacian @ field) / 3
                field += w @ flux
                trace.append((h.T @ field).ravel())
                turns.append((monitor.T @ field).ravel())
                if n >= 6 + wait:
                    flux += gain * monitor * sources[:, 3] * turns[-1 - wait]
            # Vary all four raw signs and compare within each vacancy separately.
            records = np.array(trace).reshape(len(trace), len(tags), 4)
            for i_tag, age in enumerate((3, 5, 5 + data["back"] + wait)):
                weights = tags[:, i_tag] if i_tag < 2 else tags[:, 2] * tags[:, 3]
                signal = np.einsum("nkv,k->nv", records, weights) / len(tags)
                np.testing.assert_allclose(signal[: age - 1], 0, atol=2e-13)
                expected = (
                    1 / 54 if i_tag < 2 else gain * float(c.sp.Rational(data["echo"]))
                )
                np.testing.assert_allclose(
                    signal[age - 1], expected, rtol=0, atol=2e-13
                )


def test_held_routing_and_receipt():
    out = json.loads(c.OUT.read_text())
    now = c.report()
    for field in ("blank", "plus", "minus"):
        for key, row in now.pop(field).items():
            np.testing.assert_allclose(row, out[field][key], atol=2e-12, rtol=0)
        out.pop(field)
    for name in (
        "opposite_given_vacancy_blank",
        "coefficient_H_minus_I",
        "sign_gate_fractional_change",
    ):
        np.testing.assert_allclose(now[name], out[name], atol=2e-12, rtol=0)
        del out[name]
    assert {key: now[key] for key in out} == out
    assert abs(now["sign_gate_fractional_change"] + 1.45714407232308e-5) < 1e-15
    assert now["balanced_uncorrected_V3_wait_two"] == 0.25
    assert abs(now["coefficient_H_minus_I"] - 0.00566) < 1e-5
    # Arbitrary non-antipodal frozen routing. Direct spinor and vacancy probabilities.
    x, y = panels()
    routing = (x @ y.T < 0) * (np.arange(48).reshape(6, 8) % 7) / 7
    per_dimension = np.array(
        [np.sum(routing * c.caps.joint(x, y, d)) for d in range(1, 5)]
    )
    per_sector = np.array(c.caps.SPLIT, float) @ per_dimension
    prior = c.face_scale.channel() * np.array(c.caps.BASE, float)
    rates = prior @ per_sector / prior.sum(axis=1)
    target = float((np.array(c.CHANGE, float) @ per_sector)[0])
    assert abs(target) > 1e-6
    assert abs((rates[2] - rates[0]) * now["coefficient_H_minus_I"] - target) < 2e-14
