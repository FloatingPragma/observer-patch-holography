"""Check the two paths, endpoint evidence and the opening-difference covariance."""

import json

import numpy as np
import pytest

from . import read, single

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def test_response():
    actual = read.report()
    result = json.loads((read.HERE / "results.json").read_bytes())
    for arm, home, arrival in (("out", 53, 4), ("back", 131, 16)):
        r = actual[arm]
        assert r["station"]["home"] == home
        assert r["station"]["closing"] == arrival
        assert r["station"]["previous"] == 0
        assert r["front"]["thresholds"]["1e-12"]["delays"] == [480]
        assert r["front"]["thresholds"] == result[arm]["front"]["thresholds"]
        assert max(r["force_error"], r["surface_error"]) < 1e-9
        for aperture in ("pooled", "local"):
            for k in ("earlier", "later"):
                assert r[aperture]["window"][k]["score"] == pytest.approx(
                    result[arm][aperture]["window"][k]["score"], abs=1.0e-8
                )
    assert actual["out"]["station"]["appointment"] == 14
    assert actual["out"]["station"]["word"] is None
    assert actual["out"]["station"]["transfer"] == 14
    assert actual["back"]["station"]["transfer"] is None
    assert actual["back"]["sender"]["closing"] == 17
    near = np.asarray(actual["separation"]).min(axis=1) == 2
    np.testing.assert_array_equal(np.asarray(actual["out"]["edges"])[near], [398, 400])
    assert all(
        131 in pair
        for pair, keep in zip(actual["launch_endpoints"], near, strict=True)
        if keep
    )


def test_second_gls():
    # Independently use the analytic sine basis and spatial normal equations.
    op, _, (gain, opening, loop, model) = single.actual("A")
    ref = json.loads((read.HERE / "single.json").read_bytes())
    for arm, t in (("out", np.arange(3, 13)), ("back", np.arange(14, 77))):
        y = opening[t + 1] - opening[t] - gain[t]
        angles = np.pi * np.arange(1, len(t) + 1) / (len(t) + 1)
        sines = np.sqrt(2 / (len(t) + 1)) * np.sin(
            angles[:, None] * np.arange(1, len(t) + 1)
        )
        for name, k in (("earlier", -1), ("later", 1)):
            target = (model[t] - model[t + k]) @ op.T
            # (aI+cKKᵀ)^−1 K = K(aI+cKᵀK)^−1.
            rhs = sines @ (model[t] - model[t + k])
            gram = 39 / 25 * (op.T @ op)
            z = np.stack(
                [
                    np.linalg.solve(gram + 6 * (1 - np.cos(a)) * np.eye(len(row)), row)
                    for a, row in zip(angles, rhs, strict=True)
                ]
            )
            w = sines @ z @ op.T
            sigma = np.sqrt(
                3 * np.sum(np.diff(w, axis=0, prepend=0.0, append=0.0) ** 2)
                + 39 / 25 * np.sum((w @ op) ** 2)
            )
            assert np.sum(w * target) == pytest.approx(sigma**2)
            row = ref[arm]["all"]["window"][name]
            for offset, key in ((k, "shift_residual"), (0, "same_residual")):
                score = np.sum(w * (y - loop[t + offset] @ op.T)) / sigma
                assert score == pytest.approx(row[key], abs=1.0e-8)
            assert 0 < row["partial_shift_below_three"] < 0.3
    with pytest.raises(ValueError):
        single.compare(op, np.arange(0, 14), gain, opening, loop, model, 1)
