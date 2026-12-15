"""Independent occupation and field checks for the two reply apertures."""

import json

from flint import ctx
import numpy as np
import sympy as sp

from ..row_26 import probe_paths as path
from . import angular_ports as a


def test_field_apertures_and_extra_sensor():
    weight, lap, source, ports = a.chart()
    s, h = source.columnspace()
    # Arbitrary terminal charge change after the parked-launch subtraction.
    t, x = sp.symbols("t x")
    field = 4 * t * s + x * h
    q = weight * (-field / 3)
    j, p, g = (ports[k].T for k in ("J2", "P0", "P8"))
    assert (j * q)[0] == -t / 36
    assert sp.expand((p * q)[0]) == -4 * t / 9 - x / 9
    assert g * q == sp.zeros(1, 1)
    second = q + weight * (-2 * field - lap * q) / 3
    assert sp.expand((g * second - (p - 20 * j) * q / 18)[0]) == 0
    assert a.calibration()[:2, :].det() == sp.Rational(1, 144)
    # Isolated final contact, directly exponentiating its two-state generator.
    for label, charge in ((1, 1), (5, -3)):
        assert a.control(charge) < -1e-5
        for start in (-1, 0, 1):
            H, V = a.j.d.H, a.j.d.V
            tree = a.j.Sector([(H, V)], {H: label, V: 0}, [start])
            assert tree.fluxes[1][0] - start == -charge
            assert abs(abs(tree.evolve(1)[1]) ** 2 - a.exchange(charge, start)) < 1e-13


def test_terminal_distribution_from_all_paths(monkeypatch):
    old = path.field
    # Trace both leaves on the same nine visits. Do not use the 5/8 shortcut.
    with ctx.workprec(144):
        rates = path.parameters()
        answer = []
        for sign in (1, -1):

            def changed(word, link, sigma=sign):
                return old(word, link) + sigma * ((link == "GH") - (link == "GI"))

            monkeypatch.setattr(path, "field", changed)
            terminal = list(path.walks())[-1]
            probs = dict(path.predictions(terminal, rates))
            answer.append(
                np.array(
                    [
                        [
                            float(
                                sum(
                                    value[i]
                                    for mask, value in probs.items()
                                    if label in mask
                                )
                            )
                            for i in (5, 6)
                        ]
                        for label in ("H", "I")
                    ]
                )
            )
        odd = (answer[0] - answer[1]) / 2
    data = a.report()
    saved = json.loads(a.OUT.read_text())
    assert data["transfer"] == saved["transfer"]
    for key, dial in (("low", -0.125), ("high", 0.125)):
        h, i = odd @ [1, dial]
        row = data[key]
        np.testing.assert_allclose([row["H"], row["T"]], [h, h - i], atol=3e-12, rtol=0)
        for k in row:
            assert abs(row[k] - saved[key][k]) < 1e-11
        assert row["J2"] > 0.00111 and 0 < row["contrast"] < 0.23
        assert abs((row["P0"] - 20 * row["J2"]) / 18 - row["P8"]) < 1e-15
    assert data["difference"] < -8.51e-5
    eps = 2e-8
    assert 2 * (1 / 16 + 1.23) * eps / (0.00111 - eps) < 8.51e-5
