"""The primary archive, the angular meter and a numerical settlement replay."""

import json
import numpy as np
import pytest
from . import law, acquire as A, read, score


def test_impulse_and_sign():
    rng = np.random.default_rng(2468)
    m = rng.normal(size=256)
    errors = rng.normal(size=(2, 256))
    probe = law.power(m, errors)
    expected = np.sign(errors[0] - errors[1])
    for f in (-1, 0, 1):
        y = law.scatter(m, np.full(256, f), probe)
        np.testing.assert_array_equal(np.sign(y[1]), expected)
        np.testing.assert_allclose(
            m * m + probe[2] ** 2,
            (m + f) ** 2 + (y * y).sum(axis=0),
            atol=1e-12,
            rtol=0,
        )
    with pytest.raises(ValueError):
        law.scatter(m, np.full(256, 2), probe)
    with pytest.raises(ArithmeticError):
        law.power(m, np.ones((2, 256)))


def test_independent_meter_and_signs():
    pred = read.forecast()
    saved = json.loads((A.HERE / "forecast.json").read_text())
    assert pred["receipt"] == saved["receipt"] and pred["random"] == saved["random"]
    assert len(pred["panels"]) == 8
    for key, panel in pred["panels"].items():
        for name, observed in panel["work"].items():
            assert observed["hit"] and observed["separates"] and observed["idle"]
            np.testing.assert_allclose(
                observed["active"],
                saved["panels"][key]["work"][name]["active"],
                atol=1e-10,
                rtol=0,
            )
        for site, m in panel["on"].items():
            assert m["slope_hit"] is (None if key.endswith("/2") else True)
            np.testing.assert_allclose(
                m["native"],
                saved["panels"][key]["on"][site]["native"],
                atol=1e-10,
                rtol=0,
            )
    actual = score.score()
    saved = json.loads((A.HERE / "score.json").read_text())
    assert (
        actual["receipt"] == saved["receipt"]
        and actual["forecast"] == saved["forecast"]
    )
    assert len(actual["native"]) == 8
    for k, panel in actual["native"].items():
        for site, check in panel.items():
            assert (
                check["overlap"]
                and check["observed"] == saved["native"][k][site]["observed"]
            )
    assert actual["excluded_first_pair"] == [[0, 1], [0, 1]]
    for name, stats in actual["paired"].items():
        assert stats["n"] == 255
        assert stats["agrees"] and stats["changed"] == saved["paired"][name]["changed"]
    for k, slope in actual["nats"].items():
        assert slope[0] > 0.11
        np.testing.assert_allclose(slope, saved["nats"][k], rtol=0, atol=1e-10)


def test_visibility_and_branch_fail_closed():
    for band in ([[0.45, 0.46], [0.45, 0.46]], [[0.25, 0.26], [0.03, 0.04]]):
        with pytest.raises(ValueError):
            read.meter(band, 1.0)


@pytest.mark.parametrize("ctrl", [False, True])
def test_fresh_full_settlement(ctrl):
    arm = ("long", 2, "cos", A.N, ctrl)
    rec = []
    for late in (True, False):
        seed, settings = A.settings(arm, [0.5, 0.5])
        actual = law.simulate(0, seed, late=late, **settings)
        law.audit(*actual)
        i, t, h, _ = law.deliver(*actual, 13)
        read.check_path((i, t, h), "long", 2, "cos", ctrl)
        rec.append(h)
    np.testing.assert_array_equal(*rec)
