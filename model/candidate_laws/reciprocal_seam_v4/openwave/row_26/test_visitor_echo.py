"""Original Sector and two-path predictions on the same records."""

import json
import numpy as np
from scipy.linalg import expm
from . import visitor_echo as v
from .probe_guide import open_guide, registration, effect


def test_six_holder_and_two_path_operators():
    for sheet in registration().values():
        for j in range(2, 6):
            for label, field in ((1, 0), (5, 0), (1, 3)):
                op, (stop, _, _, _, _) = v.visit(sheet, j, label, field)
                s, _, x, labels = open_guide(sheet, [j], [label], field)
                legs = [expm(-1j * s._generator(layer)) for layer in s.layers]
                for t in range(stop):
                    x = legs[t % 3] @ x
                assert np.max(abs(effect(x, labels[:, -1] == label) - op)) < 1e-13
                assert np.max(abs(x.conj().T @ x - v.ID)) < 1e-13


def test_holds_and_angular_control():
    d = v.receipt()
    saved = json.loads(v.OUT.read_text())
    assert d["manifest"] == saved["manifest"]
    for k, g in d["guides"].items():
        for x, y in zip(
            g["observations"], saved["guides"][k]["observations"], strict=True
        ):
            np.testing.assert_allclose(
                x["difference_in_C"], y["difference_in_C"], rtol=0, atol=2e-13
            )
            assert x["q_gain"] < 20.49 and x["determinant"] > 0.0137
            assert x["writes"][1] - x["writes"][0] == 3
            wanted = np.array([0, 0.5, 0, 32 / 21]) + int(
                x["site"] in (3, 4)
            ) * np.array([1, 0, 0, 1])
            assert np.max(abs(x["inferred_q_in_C"] - wanted)) < 1e-11
        # Enclosing balls predict two inward shifts of the same positive sign.
        for f, r in g["sum_of_inward_shifts_FR_in_C"]:
            assert f < -2 and r > 0.6
        assert (
            np.max(
                abs(
                    np.subtract(
                        g["from_2_to_4_in_C"], g["observations"][2]["difference_in_C"]
                    )
                )
            )
            < 1e-11
        )


def test_changing_pressure_matters():
    _, (_, _, parts, local, h) = v.visit(registration()["1235"], 3, 1)
    w = v.ID + parts[1] - parts[0]
    assert not np.any(w - 1.5 * local + h)
    assert np.max(abs(w - 1.5 * local)) > 0.1
    # Without the relative electric phase both charges give the same row.
    z = v.meter(0, 0)[1]
    assert np.max(abs(z - [0, -0.25])) < 2e-15
