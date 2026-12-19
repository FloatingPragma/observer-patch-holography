"""Verify cross-price uncertainties and scan every interval independently."""

from itertools import product
import json
import numpy as np

from ...unison_loom import balance
from . import read, model
from .read import work, prices


def check_pair(mesh, f, y, z, x, K, weights):
    # Independently turn a signed sum of both prices into electrical coefficients.
    a, b = weights
    point = b[:, None] * f / 12.0
    point[:-1] += ((2 * a + b)[:, None] * f)[1:] / 12
    free = a @ (f * f).sum(1) / 12
    r = prices.combine(prices.kick_matrix(mesh), y, z, f, point, free)
    w = weights.ravel()
    np.testing.assert_allclose(
        [r["value"], r["se"] ** 2], [np.sum(weights * x), w @ K @ w], atol=1e-8
    )


def test_signs():
    data = json.loads((read.HERE / "read.json").read_bytes())
    extra = json.loads((read.HERE / "model.json").read_bytes())
    assert (
        data["manifest"]
        == extra["manifest"]
        == work.records.booking.digest(work.ROOT / "manifest.json")
    )
    count = 0
    for name, info, tape in work.records.cases(work.ROOT):
        _, f, mesh = work.currents(info, tape)
        y, z = prices.instruments(tape)
        x, K, e, j, _ = read.paired(mesh, f, y, z)
        assert j == 319
        D = balance.design(info)[0][[0, j]]
        np.testing.assert_allclose(
            e, (D @ y.T - np.cumsum(D @ f.T, axis=1)) / 3, atol=1e-8
        )
        check_pair(mesh, f, y, z, x, K, e)
        plus, minus = read.split(x, K, e)
        np.testing.assert_allclose((plus + minus) / 2, x, atol=1e-8)
        # Brute-force sums avoid cumulative subtraction at the scan boundaries.
        T = len(f)
        best = np.zeros(4)
        for i in range(T):
            for k in range(i + 1, T + 1):
                count += 1
                v = x[:, i:k].sum(1)
                var = np.array([K[s + i : s + k, s + i : s + k].sum() for s in (0, T)])
                score = -v / np.sqrt(np.maximum(var, 1.0e-14))
                best = np.maximum(
                    best, [*score, min(score), min(score) if k == i + 1 else 0.0]
                )
        top = data["cases"][name]["intervals"]
        np.testing.assert_allclose(
            best,
            [
                top["first"]["first"]["z"],
                top["mid"]["mid"]["z"],
                *[
                    min(top[q][p]["z"] for p in read.ENDPOINTS)
                    for q in ("both", "single")
                ],
            ],
            atol=1e-8,
        )

        row = extra["cases"][name]
        w = np.array(row["weights"])
        n = model.N
        x, K, *_ = read.paired(mesh, f[:n], y[:n], z[:n])
        # Recheck the forecast without work meters and the direct opening
        # endpoint from consecutive opening averages alone.
        d = tape["lo"][0] - tape["hi"][0]
        prediction = model.predict(info, d, f[:n], alternate=True)
        np.testing.assert_allclose(prediction, row["predictions"], atol=1e-8)
        variance = K.diagonal().reshape(2, n).sum(axis=0)
        np.testing.assert_allclose(
            w * variance, np.maximum(0, -prediction.max(axis=0)), atol=1e-8
        )
        opening = (tape["lo"][: n + 1] + tape["hi"][: n + 1]) / 2
        opening[0] = 0
        for key, pair in zip(
            read.ENDPOINTS, (2 * opening[:-1] + f[:n], opening[:-1] + opening[1:])
        ):
            expected = np.sum((w[:, None] * f[:n]) * pair) / 12
            np.testing.assert_allclose(
                row["opening"][key]["value"], expected, atol=1e-8
            )
        upper = row["joint"]["upper"]
        np.testing.assert_allclose(upper["value"], w @ x.max(axis=0), atol=1e-8)
        assert row["selected"] == (np.flatnonzero(w) + 1).tolist()
        for choice in product((0, 1), repeat=len(row["selected"])):
            weights = np.zeros_like(x)
            ix = np.flatnonzero(w)
            weights[np.array(choice, int), ix] = w[ix]
            check_pair(mesh, f[:n], y[:n], z[:n], x, K, weights)
            assert (weights * x).sum() <= upper["value"] + 1e-9
            assert weights.ravel() @ K @ weights.ravel() <= upper["se"] ** 2 + 1e-9
    assert count == data["count"] == 27661
