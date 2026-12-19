"""Offline checks of the source alignment, support and likelihoods."""

from hashlib import sha256
import json
from math import cosh, exp, fsum, log, prod

import numpy as np
import pytest
from scipy.stats import ncx2

from .. import records
from . import extract, forecast, read


def test_complete_small_delivery():
    root = extract.HERE.parent / "circulation" / "fresh"
    key = "shuttle/L1-990073/quiet"
    case = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    info, tape, _, seals = records.receive(root, key, case)
    assert seals == json.loads((root / "receipts.json").read_bytes())[key]
    data = extract.extract(info, tape, 16)
    y = data.pop("rates")
    band = forecast.bands(info, data["chosen"])
    native = forecast.predict(**data, method="native")
    independent = forecast.predict(**data, method="independent")
    for name in native:
        np.testing.assert_allclose(native[name], independent[name], atol=1e-10, rtol=0)
    scores = read.score(y, data["chosen"], band, **native)
    assert scores["signs"] > 0
    assert max(scores["unchanged"].values()) < 1e-10
    assert scores["adjacent"]["apart"] > 0

    # Flip only the gain argument at the first selected source label,
    # exchange the forecast columns and leave all actual readings untouched.
    j = np.flatnonzero(np.any(data["chosen"][1:-2], axis=1))[0] + 1
    data["gains"][j] -= data["chosen"][j]
    data["chosen"][j] *= -1
    opposite = forecast.predict(**data, method="native")
    np.testing.assert_array_equal(
        native["toggles"][j - 1], opposite["toggles"][j - 1, ::-1]
    )


def test_radial_and_sign_mixture():
    r2 = np.array([1.0, 2.0, 3.0, 4.0, 5.0, 6.0])
    p, q = np.arange(6.0), np.arange(5.0, -1.0, -1.0)
    a, b = (ncx2.logpdf(r2 / 3, 2, x / 3) for x in (p, q))
    assert read.radial(r2, p, q) == pytest.approx((a - b).sum(), abs=1e-12)
    x = np.array([0.1, -0.2, 0.15, -0.03, 0, 0.2, 0.2, -0.4, -0.1])
    active = np.arange(len(x)) != 2
    alternatives = []
    for start in range(3):
        for j in range(-4, 6):
            for sign in (-1, 1):
                factors = []
                for i in range(start, len(x), 3):
                    z = x[i] * sign / 2**j
                    if active[i]:
                        factors.append(
                            1 / 16 if i == 8 else (1 + 15 * exp(z) / cosh(z)) / 16
                        )
                alternatives.append(prod(factors))
    expected = log(fsum(alternatives) / len(alternatives))
    assert read.fair(x, active, [8]) == pytest.approx(expected, abs=1e-13)


def test_six_summaries():
    data = json.loads((extract.HERE / "results.json").read_bytes())
    assert (
        data["plan"]
        == extract.PLAN
        == sha256((extract.HERE / "PLAN.md").read_bytes()).hexdigest()
    )
    assert tuple(data["histories"]) == extract.NAMES
    assert data["labels"] == extract.END
    assert data["cutoff"] == pytest.approx(log(3600))
    for name, (key, pin) in zip(extract.NAMES, extract.PINS, strict=True):
        row = data["histories"][name]
        manifest = (pin / "manifest.json").read_bytes()
        assert row["manifest"] == sha256(manifest).hexdigest()
        assert row["writes"] == json.loads(manifest)["cases"][key]["writes"]
        for seal in json.loads((pin / "receipts.json").read_bytes())[key]:
            assert seal["active_sha256"] == row["active"]
        assert row["signs"] >= row["labels"] > 0
        assert max(row["unchanged"].values()) < 1e-8
        for test in ["measured", "predicted", "log_ratio"]:
            assert row["incident"][test] + row["adjacent"][test] == pytest.approx(
                row["reversal"][test], abs=1e-8
            )
        for check in row["sensitivity"].values():
            assert check["max_power"] < 1e-3
            for key in ["reversal", "cumulative"]:
                assert abs(check[key] - row[key]["log_ratio"]) < 1e-3
