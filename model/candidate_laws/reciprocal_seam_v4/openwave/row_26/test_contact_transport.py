"""Check the three-phase inversion against the local generators and a held pulse."""

import json

import numpy as np
import pytest
from scipy.linalg import expm

from . import contact_transport as c

r = c.r


@pytest.fixture(scope="module")
def key():
    return r.v.find(r.md.GROUP)[0]


@pytest.mark.parametrize("field", (0, -1))
def test_held_rates_and_full_columns(key, field):
    _, s, gates, lower, state = r.md.second.apparatus(key, field)
    profile = np.array([0.5, -0.5, 1, 0.3, -0.75, 0.8])
    gradient = lower @ profile
    for layer, gate in zip(s.layers, gates, strict=True):
        h = s._generator(layer)
        expected = -h * (gradient[:, None] - gradient[None, :]) ** 2
        spatial = np.zeros_like(gate)
        for e in layer:
            i, j = s.edges[e]
            swap, k, pulse, sensitivity = c.reader(s, gate, e)
            bare = h - s._generator([b for b in layer if b != e])
            assert np.linalg.norm(swap - bare) < 1e-11
            assert sensitivity > 0.49999
            spatial += k * (profile[i] - profile[j]) ** 2
            plus, minus = c.terminal(s, gate, e)
            assert np.linalg.norm(pulse - (plus - minus) / 2) < 1e-11
        assert np.linalg.norm(spatial - expected) < 1e-11

    # Independent single-endpoint trial. No phase reaches receiver 4
    # before the chosen B contact or when 24 is absent.
    a, b = gates
    vacancy_at_2 = np.asarray(s.words)[:, 2] == 0
    pilot = a @ state[:, 1]
    assert abs(np.linalg.norm(pilot[vacancy_at_2]) ** 2 - 0.5) < 1e-12
    incoming = a @ b @ a @ state[:, 1:]
    idle = expm(-1j * s._generator([2, 4]))
    twin = r.ARMS["twinA"]

    def pulse(gate, rho):
        readings = []
        for j in (1, -1):
            rotated = np.where(lower[:, 2], 1j * j, 1)[:, None] * incoming
            selected = (gate @ rotated)[lower[:, 4] == 1]
            readings.append(np.trace(selected @ rho @ selected.conj().T).real)
        return np.array(readings)

    assert abs(np.diff(pulse(np.eye(len(a)), twin)).item()) < 1e-12
    assert abs(np.diff(pulse(idle, twin)).item()) < 1e-12
    # Holding the charged rotations resonant changes the signed receiver contrast.
    resonant = expm(-1j * (s._generator(s.layers[1]) - np.diag(s.electric)))
    assert abs(np.diff(pulse(resonant, twin) - pulse(b, twin)).item()) > 0.004


@pytest.mark.parametrize("field", (0, -1))
def test_record_and_opposite_signs(key, field):
    receipt = json.loads(c.OUT.read_text())
    assert receipt["manifest_sha256"] == r.v.o.ci.g.PIN
    actual = c.clean(c.study(key, field))
    saved = receipt["fields"][str(field)]
    for name in (
        "min_sensitivity",
        "delayed_stiffness",
        "tilt_stiffness",
        "tilt_exposure",
    ):
        np.testing.assert_allclose(actual[name], saved[name], atol=1e-9, rtol=0)
    for name, rates in actual["trials"].items():
        for key_name, numbers in rates.items():
            np.testing.assert_allclose(
                numbers, saved["trials"][name][key_name], atol=1e-9
            )
        plus, minus = rates["write4_receiver4"]
        assert abs((plus - minus) / 2 - rates["half_difference"][3]) < 1e-9
    assert min(actual["tilt_exposure"]) > 0.03
    assert max(actual["tilt_stiffness"]) < -0.05
    np.testing.assert_array_equal(
        np.sign(actual["delayed_stiffness"]), [1, 1, -1, 1, -1]
    )
    x, y = (actual["trials"][t] for t in ("twinA", "twinB"))
    np.testing.assert_allclose(
        x["delayed_excess"], y["delayed_excess"], atol=3e-8, rtol=0
    )
    assert x["half_difference"][3] < -0.04
    assert y["half_difference"][3] > 0.009
