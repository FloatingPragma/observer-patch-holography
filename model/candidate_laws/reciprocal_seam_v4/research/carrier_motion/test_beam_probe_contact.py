"""Independent two-path check at V including both extra electric phases."""

import json
from hashlib import sha256

import numpy as np

from . import beam_probe as p


def amplitude(chi, e=1 / 108, coherence=1):
    g = np.pi / 4
    r = np.hypot(g, e / 2)
    h = np.exp(-1j * (g + e / 2))
    z = 1j * np.sin(r) / r
    a = h * (np.cos(r) + z * e / 2)
    b = h * (np.cos(r) - z * e / 2)
    t = h * g * z
    s = 1 / 3 + 3 * chi / 4
    cross = abs(a) ** 2 * b.conjugate() * np.exp(2j * e) * (1 - (1 + 1j) * s)
    one = abs(t) ** 2 * (abs(a) ** 2 + abs(a * b) ** 2 + 2 * coherence * cross.real)
    return abs(t) ** 2, abs(t) ** 4, one


def test_overlap():
    eye = np.eye(27)
    X, Y = [eye.reshape(3, 3, 3, 27).swapaxes(0, k).reshape(27, 27) for k in (1, 2)]
    J = -0.25j * (X @ Y - Y @ X)
    v = (eye + 1j * Y) @ (eye + 1j * X) @ (eye + 1j * Y) / (1 + 1j) ** 3
    for chi in (-1 / 24, 0, 1 / 24):
        R = eye / 27 + chi * J / np.trace(J @ J)
        assert abs(np.trace(R @ J) - chi) < 1e-14
        for k in range(3):
            # Tracing any one of the three erases the signed difference.
            assert (
                np.max(abs(np.trace(J.reshape((3,) * 6), axis1=k, axis2=k + 3))) < 1e-14
            )
        s = np.trace((eye - X) @ v @ R @ v.conj().T) / 2
        assert abs(s - (1 / 3 + 3 * chi / 4)) < 1e-14


def test_vh_charge():
    raw = json.loads((p.HERE / "beam_probe_contact.json").read_bytes())
    assert raw["parent_rates_sha256"] == sha256(p.RAW.read_bytes()).hexdigest()
    assert raw["manifest_sha256"] == json.loads(p.RAW.read_bytes())["manifest_sha256"]
    for chi, observed in zip((-1 / 24, 0, 1 / 24), raw["records"], strict=True):
        first, both, one = amplitude(chi)
        total = both + one
        expected = (
            [[0, 0, 0]] * 2
            + [[first, 0, first]] * 2
            + [[first, both, first], [total, both, total]]
        )
        assert np.max(abs(np.array(expected) - observed)) < 5.1e-13
        for ctl in ({"e": 0}, {"coherence": 0}):
            assert abs(amplitude(chi, **ctl)[2] - amplitude(0, **ctl)[2]) < 1e-14
    assert 0.00090746 < raw["records"][2][-1][0] - raw["records"][0][-1][0] < 0.00090747


def test_displacement_in_two_calibrated_frames():
    header = json.loads((p.HERE / "beam_probe_contact.json").read_bytes())
    chart = json.loads((p.HERE / "compass_forecast.json").read_bytes())
    assert header["manifest_sha256"] == chart["manifest_sha256"]
    assert (
        chart["signals_sha256"]
        == sha256((p.HERE / "compass_signals.json").read_bytes()).hexdigest()
    )
    i, j = [chart["order"].index(x) for x in "VH"]

    def conditional(rows):
        occupied, both, _ = rows[-1]
        return (occupied - both) / (1 - both)

    minus, blank, plus = map(conditional, header["records"])
    assert abs(minus + plus - 2 * blank) < 2e-12
    assert abs(plus - minus - 0.00120994363) < 1e-11
    shifts = {}
    for receiver in ("P", "T"):
        rows = chart["surveys"][receiver]
        q = np.array(rows["positions"])
        shifts[receiver] = (plus - minus) * (q[i] - q[j])
        assert (
            abs(np.dot(q[i] - q[j], q[i] - q[j]) - 1) < rows["bounds"][i][j] <= 0.00012
        )
    rot = np.array(chart["T_to_P"]["matrix"])
    assert np.linalg.norm(shifts["P"] - shifts["T"] @ rot) < 5e-10
