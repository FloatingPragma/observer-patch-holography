"""Check signed balances, selection, common-meter counts and the power controls."""

import json

import numpy as np
from scipy.stats import chi2
from .end import HERE, ROOT, PIN, records


def test_accounting():
    data = json.loads((HERE / "split.json").read_bytes())
    assert data["manifest"] == PIN == records.booking.digest(ROOT / "manifest.json")
    assert data["plan"] == records.booking.digest(HERE / "SPLIT.md")
    measurement = json.loads((HERE / "results.json").read_bytes())
    assert data["cases"].keys() == measurement["cases"].keys()
    groups = []
    for key, info, tape in records.cases(ROOT):
        _, name, side = key.split("/")
        row = data["cases"][name][side]
        book = measurement["cases"][name]
        assert book[side]["writes"] == info["passes"]
        direction = 1 if side == book["contrast"]["more"] else -1
        weight = 6 / np.bincount(np.ravel(info["faces"]))
        last = weight @ (5 - tape["rate"][-1, :, 0] - tape["rate"][-1, :, 2]) / 5
        np.testing.assert_allclose(last, row["last_seen"])
        np.testing.assert_allclose(6 * np.sum(weight**2) / 25, row["last_variance"])
        for v in row["estimates"].values():
            assert v["df"] == info["passes"] - (side == "b")
            lhs = sum(
                v[k]
                for k in (
                    "central",
                    "other",
                    "potential",
                    "correction",
                    "negative_remainder",
                )
            )
            np.testing.assert_allclose(v["work"] + v["initial"], lhs, atol=1e-9)
            assert v["worst_balance"] < 1e-9
        groups.append((direction, row))
    pooled = data["pooled"]
    assert len(groups) == 32
    np.testing.assert_allclose(
        pooled["last_seen"], sum(s * r["last_seen"] for s, r in groups) / 16
    )
    np.testing.assert_allclose(
        pooled["last_se"] ** 2, sum(r["last_variance"] for s, r in groups) / 256
    )
    for method in ("law", "reader", "shift"):
        result = pooled[method]
        estimates = [(s, r["estimates"][method]) for s, r in groups]
        assert sum(a["df"] for _, a in estimates) == result["df"] == 2356
        for k in (
            "central",
            "other",
            "potential",
            "correction",
            "negative_remainder",
            "work",
            "last_prediction",
        ):
            np.testing.assert_allclose(
                result[k], sum(s * a[k] for s, a in estimates) / 16, atol=1e-12
            )
        q = sum(a["square"] for _, a in estimates)
        np.testing.assert_allclose(q, result["chi2"])
        np.testing.assert_allclose(
            result["tail"], 2 * min(chi2.cdf(q, 2356), chi2.sf(q, 2356))
        )
        if method != "law":
            distance = np.sqrt(sum(a["separation2"] for _, a in estimates))
            np.testing.assert_allclose(
                result["observed_margin"], (q - pooled["law"]["chi2"]) / (2 * distance)
            )
            np.testing.assert_allclose(result["expected_margin"], distance / 2)
            assert result["unstable"] == sum(
                a["max_difference"] > 1e-7 for _, a in estimates
            )
