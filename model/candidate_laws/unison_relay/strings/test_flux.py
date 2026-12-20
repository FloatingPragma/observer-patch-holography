"""Post-score audit of the proposed principal integer, independent of link prediction."""

import json
import numpy as np
from ..echo.test_echo import compare
from . import flux, runs, scalar


def test_all_sectors():
    r = flux.report()
    compare(r, json.loads((runs.HERE / "flux.json").read_bytes()))
    assert r["paths"]["changes"] == 0 and r["paths"]["opening"] == {"0": 7}
    assert r["paths"]["margin"] > 1
    assert r["first"]["changes"] == 101 and r["repeat"]["changes"] == 102
    for key in ("first", "repeat"):
        assert r[key]["changed"] == 44
        assert r[key]["determinant_error"] < 1e-11
        assert r[key]["margin"] > 0.0005
        assert abs(r[key]["error_rms"] - np.sqrt(3)) < 0.02


def test_branch_crossings_by_separate_instrument():
    # Use input errors here only to check the reported predictions. No links
    # or contact words in this calculation. Sum the actual electric readings.
    r = json.loads((runs.HERE / "flux.json").read_bytes())
    for key, module in (("first", flux.random_runs), ("repeat", flux.validation_runs)):
        for (name, (i, t, h)), row in zip(module.load(), r[key]["rows"], strict=True):
            assert name == row["key"]
            if not len(h):
                assert not row["flux"]
                continue
            _, b, _ = scalar.layout(i)
            rng = np.random.default_rng(int(name))
            rng.integers(7, size=20)
            rng.permutation(20)
            z = (t["lo"][0] - t["hi"][0]) / (2 * np.sqrt(3))
            for j in range(len(h)):
                # The unwrapped sum vanishes. Each time a single corner
                # leaves its branch it contributes an integer with the opposite sign.
                total = -np.floor((z @ b + np.pi) / (2 * np.pi)).sum()
                assert total == row["flux"][j]
                rng.normal(size=(2, 30))
                rng.normal(size=(12, 4))
                z += (t["close"][j] - np.sqrt(3) * rng.normal(size=30)) / 3
