"""Controls for the three local flags. Do not condition the return rates."""

import json
import numpy as np
import pytest

from . import local_gain as g

r = g.r
RECEIPT = json.loads(g.OUT.read_text())


@pytest.fixture(scope="module")
def key():
    k, homes = r.v.find(r.md.GROUP)
    assert homes[list(g.SITES)].tolist() == RECEIPT["readers"]
    assert RECEIPT["manifest_sha256"] == r.v.o.ci.g.PIN
    return k


@pytest.fixture(scope="module", params=(0, -1))
def data(key, request):
    field = request.param
    return field, list(g.monitor(key, field)), RECEIPT["fields"][str(field)]


def test_full_accounting_and_early_ambiguity(data):
    _, steps, record = data
    for t, (odd, even, timeout) in enumerate(steps, start=1):
        assert len(timeout) == 7**t
        all_rows = np.concatenate([list(odd.values()), list(even.values()), timeout])
        np.testing.assert_allclose(all_rows.sum(axis=0), np.eye(3), atol=1e-12)
        assert np.max(abs(r.S @ all_rows @ r.Q)) < 1e-12
        assert np.max(abs(np.array(list(odd.values())) @ r.S)) < 1e-12
        if t <= 2:
            # All words before the sign are insensitive to the launch.
            unsplit = [odd[s] + even[s] for s in odd]
            assert np.max(abs(g.calibrated(np.concatenate([unsplit, timeout])))) < 1e-12
            for name, effect in odd.items():
                row = g.calibrated([effect])[0]
                direction = [1, 0, 0, 1]
                if name in ("30", "70"):
                    direction = [1, -np.sqrt(3) / 2, -np.sqrt(3) / 4, 0.25]
                np.testing.assert_allclose(row / row[0], direction, atol=1e-12)
    twin = (r.X - 2 * r.Y) / np.sqrt(5)
    probs = [
        np.trace(steps[2][0]["350"] @ r.Q @ (np.eye(2) + j * twin) @ r.Q.T).real / 2
        for j in (1, -1)
    ]
    np.testing.assert_allclose(probs, record["twin_350"], atol=1e-12)
    assert probs[1] - probs[0] > 0.00173


def test_tomography_and_positive_separator(data):
    field, steps, record = data
    odd, even, timeout = steps[2]
    read = np.array([odd[s] for s in g.READ])
    rows = g.calibrated(read)
    np.testing.assert_allclose(rows, record["four_rows"], atol=1e-12)
    assert np.linalg.norm(np.linalg.inv(rows), np.inf) < 1226
    assert np.linalg.svd(g.calibrated(timeout), compute_uv=False)[-1] > 0.00161
    for rho in r.ARMS.values():
        rates = np.trace(read @ rho, axis1=1, axis2=2).real
        expected = r.coordinates(r.Q.T @ rho @ r.Q)
        np.testing.assert_allclose(np.linalg.solve(rows, rates), expected, atol=1e-11)
    assert (
        np.min((r.S @ np.concatenate([list(even.values()), timeout]) @ r.S).real)
        > 0.00019
    )
    early = g.calibrated(list(odd.values()))
    assert min(early[:, 0]) > 0.00012
    assert min(early[:, 1:] @ g.SEPARATE[field] / early[:, 0]) > 0.019


def test_common_positive_meter(data):
    _, steps, record = data
    effects = np.array([steps[3][0][s] for s in g.SCORE])
    rows = g.calibrated(effects)
    np.testing.assert_allclose(rows, record["score_rows"], atol=1e-12)
    assert RECEIPT["scored"] == list(g.SCORE)
    prob = np.array(RECEIPT["accept"])
    assert np.all((prob > 0) & (prob < 1))
    assert 400 * prob.sum() < 1185
    # Full three-slot operator, independent of the inversion from pilots.
    click = np.einsum("i,ijk->jk", prob, effects)
    np.testing.assert_allclose(400 * click, np.eye(3) - r.pure(r.S), atol=2e-11, rtol=0)


def test_hidden_extra_measurement_changes_the_word(key, data):
    field, steps, _ = data
    _, _, gates, lower, basis = r.md.second.apparatus(key, field)
    u, stock = gates[1] @ gates[0], basis[:, 1:]
    local = lower[:, g.SITES] @ [4, 2, 1]
    others = lower[:, [1, 4, 5]] @ [4, 2, 1]
    amp = stock
    for digit in (3, 5):
        amp = (u @ amp) * (local == digit)[:, None]
    odd = r.Q[:, 0] @ stock.T @ u
    projected = (
        sum(np.linalg.norm(odd @ (amp * (others == j)[:, None])) ** 2 for j in range(8))
        / 3
    )
    local_only = np.trace(steps[2][0]["350"]).real / 3
    assert 0.00035 < local_only - projected < 0.00036
