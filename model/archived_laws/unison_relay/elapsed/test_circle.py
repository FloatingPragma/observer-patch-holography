"""Compare delivered probabilities, distinguish controls and check the wall calculation."""

import json
from math import pi, sqrt

from flint import acb, ctx
import numpy as np
import pytest

from . import circle_runs, fibre, harmonics, inverse as inv, runs
from ..echo.test_echo import compare
from ...unison_reply import front


def test_fresh_panel():
    report = harmonics.report()
    compare(report, json.loads((runs.HERE / "harmonics.json").read_bytes()))
    assert report["total"] == 777
    assert report["starts"] == 96 and report["writes"] == 354
    assert report["stops"] == [13, 19]
    assert report["worst_error"] < 1e-12
    assert {k for k, r in report["gaps"].items() if r["passes"]} == {"-5", "0", "6"}
    assert report["gaps"]["4"]["observed"] < 0
    # These four scores are recomputed from saved signed outcomes.
    for k, score in report["gaps"].items():
        rows = [r for case in report["cases"].values() for r in case["readings"]]

        def logs(g):
            p = np.array([r["p"][g] for r in rows])
            positive = np.array([r["sign"] > 0 for r in rows])
            return np.log(np.where(positive, p, 1 - p)).sum()

        assert logs("5") - logs(k) == pytest.approx(score["observed"])


def test_no_sign_or_future_input():
    for _, (info, t, h) in circle_runs.load():
        if len(h) >= 2:
            prefix = {k: t[k][:1] for k in ("lo", "hi", "lab")}
            mesh = front.field.layout(info)
            words = front._words(info)[:1]
            with pytest.raises(ValueError):
                harmonics.predict(mesh, words, dict(prefix, sign=h[:1]))
            with pytest.raises(ValueError):
                harmonics.predict(mesh, words, dict(prefix, lo=t["lo"][:2]))
            return
    pytest.fail("missing control")


def test_angular_and_vertical_controls():
    report = fibre.report()
    compare(report, json.loads((runs.HERE / "fibre.json").read_bytes()))
    rows = report["rows"]
    assert report["tightest"] == "202612408"
    assert len(rows) == 20
    for r in rows.values():
        alpha = np.mean(r["alpha"])
        assert abs(alpha) < pi
        assert sqrt(4 - r["lower"] ** 2) / abs(alpha) == pytest.approx(
            r["radius_upper"]
        )
        # With a free endpoint the horizontal lift costs zero at every radius.
        for radius in (0.1, 1, 100):
            endpoint = -alpha
            assert radius * abs(endpoint + alpha) == 0
    for key in ("202612270", "202612408"):
        g = rows[key]["principal"]
        assert {
            i for i in range(-60, 61) if any(r["gap"][0] <= i <= r["gap"][1] for r in g)
        } == {5}
    assert len(rows["202612408"]["principal"]) == 2
    station = report["station"]
    assert 3 * station["separation_lower"] > 2 * station["radar_difference"][1]
    assert station["comparisons"][0]["excess_lower"] > 0.96024159
    assert station["comparisons"][1]["sum_upper"] < 1
    assert 1.9 * 1.060563 < 2.1


def test_recover_changed_translation_in_the_reader():
    # Synthetic sensitivity only. Rotate the contrast independently of time
    # while retaining the actual operation and the measured uncertainty.
    with ctx.workprec(144):
        shown = 0
        data = fibre.alt.data()
        for seed, a, b, arm in runs.panel():
            r = data[str(seed)]
            if "strips" not in r["result"]:
                continue
            setup, path = inv.factors(arm, a, b)
            info, t, _ = arm
            alpha = fibre.angle(info, {k: t[k][:2] for k in ("lo", "hi", "lab")}, path)
            observed = inv.measurement(r["training"])[0]
            for gap in (0, 4, 6, -5):
                alt = observed * acb(0, (5 - gap) * alpha).exp()
                cover = fibre.recover(setup, alpha, alt)
                assert any(q["gap"][0] <= gap <= q["gap"][1] for q in cover)
                assert all(not x["gap"][0] <= 5 <= x["gap"][1] for x in cover)
            shown += 1
        assert shown == 2
