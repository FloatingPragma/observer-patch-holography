"""Check both transfer branches, the phase reference and finite-band bounds."""

import json

import numpy as np

from . import scale_probe as s


DATA = json.loads(s.OUT.read_bytes())


def curves(name):
    panels = DATA["trials"][name]
    return tuple(
        s.normalized(np.array(panels[k]).reshape(-1, 2, 2, 2, 2) / DATA["unit"])
        for k in ("live", "parked")
    )


def test_replay():
    computed = s.read()
    for key in DATA:
        if key != "trials":
            assert computed[key] == DATA[key]
    for key, settings in DATA["trials"].items():
        for name, a in settings.items():
            b = np.array(computed["trials"][key][name])
            assert abs(np.array(a) - b).max() < 300
            # Live probabilities include both channels. Parking uses two experiments.
            totals = b.reshape(-1, 2, 2, 2, 2).sum(axis=(3, 4))
            if name == "live":
                totals = totals.sum(axis=1)
            assert totals.max() <= DATA["unit"] + 4 and b.min() >= 0


def test_independent_return_amplitudes():
    # No sign histories or phase-shift gates. Launch the stopped exchange
    # components individually and compute their return to the source.
    _, q, _ = s.c.inputs(False)
    g = s.c.h.s.Guide()
    mask, sweep = s.c.sweep(g, 4)
    x = np.zeros(len(mask), complex)
    x[mask], lam = s.c.line(sweep, q)
    v = g.gates[8][0] @ x
    live, parked = curves("base")
    for i, k in enumerate((5, 1)):
        active, u = s.c.sweep(g, k)
        t = v[active] / np.linalg.norm(v[active])
        y = t.copy()
        for n in s.STOPS:
            assert abs(np.vdot(t, y) - live[n, i]) < 1e-9
            assert abs(parked[n, i] - np.exp(-1j * n * s.CHARGES[i] ** 2 / 3)) < 1e-9
            y = (u @ y) / lam


def test_phase_controls():
    x, r = curves("base")
    for label, bias, quadratic in [("charge", 0.2, 0), ("quadratic", 0, 0.15)]:
        a, b = curves(label)
        assert np.max(abs(a / b - x / r)) < 1e-9
        assert (
            np.max(
                abs(
                    s.balanced(a)
                    - s.balanced(x) * np.exp(-1j * np.arange(33) * 4 * quadratic / 3)
                )
            )
            < 1e-9
        )
        assert abs(a[1, 0] / x[1, 0] - np.exp(-1j * (bias + quadratic))) < 1e-8
    a, b = curves("neighbour")
    assert abs(b[1, 0] - r[1, 0]) < 1e-9
    assert abs(s.balanced(a)[1] - s.balanced(x)[1]) > 0.16
    assert np.min(abs(b)) < 0.1


def test_windows():
    live, blank = curves("base")
    z = live / blank

    def f(size, center, channel):
        n = np.arange(1, size)
        return (
            size + 2 * np.real(((size - n) * np.exp(1j * n * center)) @ z[n, channel])
        ) / size**2

    x = 0.165
    assert (1 / (25 * np.sin(x))) ** 2 < 0.060
    assert ((x - np.pi / 25) / np.sin(x)) ** 2 < 0.060
    assert (np.sin(2.5) / (25 * np.sin(0.1))) ** 2 < 0.060
    assert (np.sin(1.2) / (12 * np.sin(0.1))) ** 2 > 0.605
    raw = 4 * np.sqrt(2) * 1e-6
    base = s.phasors(
        np.array(DATA["trials"]["base"]["live"]).reshape(-1, 2, 2, 2, 2) / DATA["unit"]
    )
    assert min(abs(base[0])) > 0.0696
    err = 0.0002
    assert (2 * raw / (0.0696 - raw) + 2 * raw / (1 - raw)) / (
        1 - 2 * raw / (1 - raw)
    ) < err
    assert (f(25, 0, 1) - err - 0.060) / 0.940 > 0.238
    assert (f(12, 0, 0) + err) / 0.605 < 0.154
    assert (f(25, 1, 0) - err - 0.060) / 0.940 > 0.196
    assert (f(12, 1, 1) + err) / 0.605 < 0.191
    moment = s.balanced(z)
    u = (33 + 2 * np.arange(32, 0, -1) @ (abs(moment[1:]) + 5 * err)) / 33**2
    assert u < 0.047
