"""Check the branch decoder separately from the four-location forecast."""

import json

import numpy as np
import pytest

from . import star_lines as s


def test_price_and_held_lines():
    trial = s.report()
    saved = json.loads(s.OUT.read_bytes())
    assert trial["visits"] == saved["visits"] == list(range(2, 69, 3))
    assert trial["loop"] == saved["loop"]
    assert abs(trial["chi"] - 1 / 108) < 1e-12
    assert abs(saved["chi"] - trial["chi"]) < 1e-12
    np.testing.assert_allclose(saved["fringe"], trial["fringe"], rtol=0, atol=1e-12)
    for name, case in trial["cases"].items():
        rates = np.array(case["conditional"])
        np.testing.assert_allclose(
            rates, saved["cases"][name]["conditional"], rtol=0, atol=1e-11
        )
        for odd, kind in enumerate(("symmetric", "alternating")):
            item = case[kind]
            for key in item:
                np.testing.assert_allclose(
                    item[key], saved["cases"][name][kind][key], rtol=0, atol=1e-9
                )
            assert item["sigma_min"] > 0.045 and item["condition"] < 4.72
            # Remove both early visits, corrupt gain and offset on remaining data.
            gain = 0.6 * rates + 0.2
            gain[:, :2] = 0
            line = s.READER[2 * odd] @ gain
            y = s.timing(line)[0]
            np.testing.assert_allclose(y, item["predicted"], atol=1e-10, rtol=0)
            assert np.min(abs(np.diff(np.cos(y)))) > 0.09
            assert y[0] > 0.38 and y[-1] < 3.089
        late = case["equal_increment_check"]
        if name == "lower":
            assert abs(late["chi"] - trial["chi"]) < 1e-12
            assert abs(late["angle"] + np.angle(1j * complex(*trial["fringe"]))) < 1e-12
            assert np.max(abs(rates[:, 0] - late["stay"])) < 1e-12
        else:
            assert late["chi"] is None and late["stay"] < 0.497
    # The model predicts a genuinely later change under the hidden fee.
    for kind in ("symmetric", "alternating"):
        low = [trial["cases"][key][kind]["observed"][0] for key in ("extra", "opposed")]
        assert low[0] - low[1] > 0.023
    e = 1e-8
    err = 10 * np.sqrt(48) * e
    assert 2 * 4.72 * err / (0.045 - err) < 0.000146


def test_fringe_sign_and_blind_controls():
    cases = json.loads(s.OUT.read_bytes())["cases"]
    ref = np.array(cases["lower"]["conditional"])
    chi, z = s.price(0.4 * ref + 0.3)
    assert abs(chi - 1 / 108) < 1e-12
    v = np.hypot(s.G, 4 * chi)
    a = np.cos(v) - 4j * chi * np.sin(v) / v
    b = 1j * s.G * np.sin(v) / v
    expected = (a**2 * np.exp(2j * (s.G - 4 * chi))) * (
        b**2 * a.conjugate() ** 2
    ).conjugate()
    assert abs(z - 0.4 * expected) < 1e-12
    assert abs(expected) > 0.124
    assert abs(np.imag(expected)) > 0.12
    # Incoherent route: neither quadrature carries a phase.
    with pytest.raises(ValueError, match="fringe"):
        s.price(np.full((4, 2), 0.312738597456))
    names, _ = s.registration()
    np.testing.assert_allclose(
        s.raw(names, 5, 0, extra=1 / 27), ref, atol=1e-12, rtol=0
    )
    dif = np.array(cases["opposed"]["conditional"]) - cases["reverse"]["conditional"]
    np.testing.assert_allclose(s.READER @ dif, 0, atol=1e-12, rtol=0)
    np.testing.assert_allclose(dif[:, :2], 0, atol=1e-12, rtol=0)
    assert dif[1, 2] > 0.021 and dif[1, 14] < -0.5006
    np.testing.assert_allclose(
        s.prediction(0, 5, 0, 0), s.prediction(0, 5, 0, 1), atol=1e-12
    )
    for odd in (0, 1):
        np.testing.assert_allclose(
            s.prediction(-chi, 5, 0, odd), s.prediction(chi, 5, 0, 1 - odd), atol=1e-12
        )
