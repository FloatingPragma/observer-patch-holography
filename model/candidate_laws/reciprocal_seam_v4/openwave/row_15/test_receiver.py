"""Check energy distinguishability on independent dilations and the native release."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import receiver as r


SAVED = json.loads(Path(r.__file__).with_suffix(".json").read_bytes())


def test_native():
    check(r.read(), SAVED)
    a, b, c, d = SAVED["records"]
    assert a["pairs"][-1]["bound"]["width"] > 13.71
    assert b["pairs"][-1]["gap"] > 0 > c["pairs"][-1]["gap"]
    assert d["pairs"][-1]["bound"]["rms"] > 1.76


def test_prices_and_independent_charge():
    from ..row_14 import class_charge as q
    from ..row_14 import fragment_shape as f

    fixed = json.loads(Path(q.__file__).with_suffix(".json").read_bytes())
    for rec in SAVED["records"]:
        obs = rec["final"]
        h = (
            np.asarray(obs["squares"]).sum(1) / 108
            + np.asarray(obs["odd"]).sum(1) * np.pi / 2
        )
        assert np.allclose(h, obs["price"], rtol=0, atol=1e-13)
        if rec["count"] in (52, 64):
            bank = fixed["series"][str(rec["count"])]["banks"]["fixed"]
            np.testing.assert_allclose(
                np.array(bank[:6]) / f.UNIT, obs["charge"], rtol=0, atol=1e-10
            )


def test_general_coherent_channel():
    rng = np.random.default_rng(54)
    for _ in range(32):
        # A common isometry with entangled material and receiver outputs.
        a, b = np.linalg.qr(rng.normal(size=(60, 2)) + 1j * rng.normal(size=(60, 2)))[
            0
        ].T.reshape(2, 5, 12)

        def reduced(x):
            return x @ x.conj().T

        x, y = [(a + z * b) / np.sqrt(2) for z in (1, -1)]
        odd = [r.copy_odd(x, x), r.copy_odd(y, y), r.copy_odd(x, y)]
        vis2 = np.trace((reduced(x) - reduced(y)) @ (reduced(x) - reduced(y))).real / 2
        va, vb = abs(a).T ** 2, abs(b).T ** 2
        p, q = va.sum(1), vb.sum(1)
        levels = np.linspace(-0.2, 1.1, 12) ** 3
        aa, bb = levels @ p, levels @ q
        budget = r.lower(aa - bb, odd, 0.0, 0.0)
        assert abs(vis2 - budget["visibility2"]) < 1e-12
        assert np.sqrt(vis2) <= np.sum(np.sqrt(p * q)) + 1e-12
        assert budget["width"] <= np.ptp(levels) + 1e-12
        assert (
            budget["rms"]
            <= max(np.sqrt((levels - aa) ** 2 @ p), np.sqrt((levels - bb) ** 2 @ q))
            + 1e-12
        )


def test_tight_prices():
    # Two pointer levels and interchanged output weights saturate both bounds.
    a, b = np.eye(2)
    for theta in (0.0, 0.17, 0.41, 0.73):
        c, s = np.cos(theta), np.sin(theta)
        rates = r.ports(a, b, 2 * c * s)
        limits = r.lower(c * c - s * s, rates, 0.0, 0.0)
        assert abs(limits["width"] - 1) < 1e-12
        assert abs(limits["rms"] - c * s) < 1e-12
    assert r.lower(0.01, [0, 0, 0.5], 0, 0)["excluded"]
    assert r.lower(0.01, [0, 0, 0.5], 0.001, 0.01)["width"] == 0
    with pytest.raises(ValueError):
        r.lower(0.01, [0, 0, 0.56], 0.01, 0)
