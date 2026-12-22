"""Stored order limits and synthetic sensitivity checks on the block algebra."""

from hashlib import sha256
import json

import numpy as np
import pytest
from scipy.special import gammaincc

from . import audit_order, order

HERE = order.read.HERE


def test_report():
    data = json.loads((HERE / "order.json").read_bytes())
    assert data["plan"] == sha256((HERE / "ORDER_PLAN.md").read_bytes()).hexdigest()
    assert data["alpha"] == order.ALPHA == 0.01 / 70
    bands = [
        (False, [1, 3]),
        (False, [1, 8]),
        (False, [1, 15]),
        (True, [1, 3]),
        (True, [4, 8]),
        (True, [9, 11]),
        (True, [12, 15]),
    ]
    omitted = tested = checks = 0
    for name, folder, expected in [
        ("long", "level3", [8, 18, 27, 6, 11, 7, 10]),
        ("short", "level3_repeat", [2, 5, 4, 2, 3, 2, 2]),
    ]:
        manifest = (HERE.parent / "circulation" / folder / "manifest.json").read_bytes()
        assert data[name + "_digest"] == sha256(manifest).hexdigest()
        (case,) = json.loads(manifest)["cases"].values()
        assert [row["lower"] for row in data[name]] == expected
        for row, (scalar, pair) in zip(data[name], bands, strict=True):
            assert row["scalar"] == scalar and row["modes"] == pair
            count = pair[1] - pair[0] + 1
            r = 1 if scalar else count
            groups = count if scalar else 1
            assert row["lower"] == max(p["lower"] for p in row["panels"])
            for p, length in zip(row["panels"], (4, 8, 16, 32, 64), strict=True):
                rows = groups * ((case["writes"] - 31) // length)
                nuisance = groups + r * length
                assert p["length"] == length and p["block_rows"] == rows
                if rows <= nuisance:
                    omitted += 1
                    assert "skip" in p and p["lower"] == 0 and "checks" not in p
                    continue
                tested += 1
                n, m = rows - nuisance, r * (length + 1)
                assert (p["remaining"], p["removed"], p["columns"]) == (n, nuisance, m)
                size = min(n, m)
                assert len(p["checks"]) == min(size, p["lower"] + 1)
                previous = np.inf
                for d, t in enumerate(p["checks"]):
                    checks += 1
                    assert t["d"] == d and 0 <= t["power"] <= previous
                    previous = t["power"]
                    assert t["df"] == (size - d) * max(n, m)
                    tail = gammaincc(t["df"] / 2, t["power"] / 2)
                    np.testing.assert_allclose(t["tail"], tail, rtol=1e-10, atol=1e-280)
                    assert (tail < order.ALPHA) == (d < p["lower"])
    assert (tested, omitted, checks) == (50, 20, 350)


def blocks(rng, state, scalar, length=8, n=84, modes=3):
    """Exact balance, shared input map and controlled block-start dimension."""
    shape = (n, modes, length)
    j = rng.normal(size=shape)
    width = length if scalar else modes * length
    impulses = j.reshape(-1, width)
    driven = impulses @ rng.normal(size=(width, width))
    initial = rng.normal(size=(len(impulses), state))
    response = 15 * initial @ rng.normal(size=(state, width))
    h = (driven + response).reshape(shape) + rng.normal(size=(modes, length))
    # Chronological opening signal for each step. A fixed initial
    # value per channel is allowed as an affine offset.
    y = np.zeros(shape)
    y += rng.normal(size=(modes, 1))
    y[:, :, 1:] += np.cumsum((j + h)[:, :, :-1], axis=2)
    return [x.transpose(0, 2, 1).reshape(-1, modes) for x in (y, h, j)]


@pytest.mark.parametrize("scalar", [True, False])
@pytest.mark.parametrize("state", [0, 2, 4])
def test_known_block_dimension(scalar, state):
    rng = np.random.default_rng(201 + state)
    y, h, j = blocks(rng, state, scalar)
    cov = 0.6 * np.eye(3) if scalar else np.eye(3) * 0.5 + 0.1
    # Independent readings of the signal. The channels of one force
    # reading can be correlated in the coupled comparison.
    y = y + rng.normal(size=y.shape) * np.sqrt(3)
    h = h + rng.normal(size=h.shape) @ np.linalg.cholesky(cov).T
    data = order.extract((y, h, j, cov), 0, 3, scalar)
    p = order.panel(data, 8, scalar)
    assert p["lower"] == state
    var, basis = np.linalg.eigh(cov)
    rotated = tuple(x @ basis for x in (y, h, j))
    audit_order.check_block(8, scalar, rotated, var, p)
    # A common orthogonal rotation changes neither memory nor power.
    W = np.linalg.qr(rng.normal(size=(3, 3)))[0]
    other = order.extract((y @ W, h @ W, j @ W, W.T @ cov @ W), 0, 3, scalar)
    q = order.panel(other, 8, scalar)
    np.testing.assert_allclose(
        [z["power"] for z in p["checks"]], [z["power"] for z in q["checks"]]
    )


def test_projection_and_exclusions():
    rng = np.random.default_rng(117)
    y, h, j = blocks(rng, 0, True)
    cov = 0.6 * np.eye(3)
    # Purely driven signal vanishes after projection. An unrelated
    # current cannot account for the same driven waveform.
    assert order.panel((y, h, j, cov), 8, False)["lower"] == 0
    wrong = rng.normal(size=j.shape)
    assert order.panel((y, h, wrong, cov), 8, False)["lower"] > 0
    # A change normal to the whitened balance subspace with coefficients
    # -3, +3 and -variance contributes no fictitious state.
    delta = 100 * rng.normal(size=y[::8].shape)
    y[::8] -= 3 * delta
    y[1::8] += 3 * delta
    h[::8] -= 0.6 * delta
    assert order.panel((y, h, j, cov), 8, False)["lower"] == 0
    # Shared scalar tests require equal covariance in all directions.
    with pytest.raises(AssertionError):
        order.extract((y, h, j, cov + 0.01), 0, 3, True)
    assert "skip" in order.panel((y[:24], h[:24], j[:24], cov), 8, False)


def test_rank_deficient_input():
    rng = np.random.default_rng(144)
    current = rng.normal(size=(40, 3))
    X = np.column_stack([np.ones(40), current, current[:, 0] - current[:, 2]])
    table = X @ rng.normal(size=(5, 10))
    result = order.rank_test(table, X)
    assert (result["removed"], result["lower"]) == (4, 0)
    empty = order.rank_test(table, np.eye(40))
    assert empty["remaining"] == 0 and not empty["checks"]
