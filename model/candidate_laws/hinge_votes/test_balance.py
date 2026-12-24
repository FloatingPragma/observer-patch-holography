"""Audit the local field identity against complete releases and exact replies."""

from itertools import product
import json
from pathlib import Path
import numpy as np
from flint import arb, fmpq as Q
import pytest
from ..hinge import law
from ..hinge.screen import Screen
from . import kernel, balance, balance_trial

RECORDS = json.loads(Path(__file__).with_name("balance.json").read_text())


@pytest.mark.parametrize("record", RECORDS, ids=lambda r: str(r["level"]))
def test_observers(record):
    if balance_trial.run(record["level"]) != record:
        pytest.fail("Changed observer comparison")
    for row in record["runs"]:
        assert row["forecasts"] == 7 * record["homes"]
        low, high, blind = row["histories"]
        assert sum(count for _, _, count in low["lengths"]) == record["homes"]
        assert high["lengths"] == [["complete", 9, record["homes"]]]
        assert blind["omit_first"] and not blind["calibrations"]
        assert blind["lengths"] == high["lengths"]
        if record["level"] < 3:
            assert row["excluded"] == row["forecasts"]
            assert set(row["changes"]) == {"increase", "decrease"}
        elif row["source"] is None:
            assert row["excluded"] == 0 and row["changes"] == {"small": 7}
        else:
            assert 0 < row["excluded"] < 7


def test_exact_field():
    # Keep only receipts for the reader. Independently inspect the unrounded
    # local square in this audit, outside the two observer calculations.
    s = Screen(0)
    op = law.opening(s, 14130419)
    replay = kernel.independent(s, op, 0, None)
    full = np.stack([next(replay).copy() for _ in range(4)])
    data = full[:, :, :, :3]
    for home in range(len(s.homes)):
        x, y = balance.contacts(s, home, data)
        expected, basis, delta = balance.predict(x[:3], y[:3])
        assert np.array_equal(expected, y[3])
        z = x[2, :, 0] + y[3, :, 0]
        assert basis.excludes(z)
        assert delta == basis.change(17 * z)
        square = (full[:, home] ** 2).sum(axis=(1, 2))
        assert delta == (square[2] - square[0]) / (5 * sum(y[0, :, 0] ** 2))
        # Recover the exterior term instead by transporting peer responses.
        external = 0
        for k, j in enumerate(s.across[home]):
            peer = int(s.back[home, k])
            a, b = balance.contacts(s, j, data)
            column = a[1, :, peer] + b[2, :, peer]
            idx = (peer + k + 1 - np.arange(3)) % 3
            external = external + int(np.sign(x[0, 0, k])) * column[idx]
        assert np.array_equal(
            external, (x[2] + x[0]).sum(axis=1) - 3 * (x[0, :, 0] + y[1, :, 0])
        )


def test_rank_loss():
    # Uniform launch and two uniform columns. The turn is invisible.
    q = np.full(3, Q(2), dtype=object)
    incident = np.full(3, arb(6), dtype=object)
    direction = np.full(3, arb(Q(1, 3)), dtype=object)
    history, first, status = balance.infer(
        q, [incident] * 2, [direction] * 2, arb(Q(36, 5))
    )
    assert first and status == "rank" and len(history) == 1 and history[0].contains(1)
    basis = balance.Directions(incident, incident, incident)
    assert basis.change(direction) is None
    with pytest.raises(ValueError, match="Missing"):
        balance.predict([q], [q])


def test_median():
    z = np.array([5, -2, 8], dtype=object)
    x = np.arange(9).reshape(3, 3).astype(object)
    e = Q(1, 256)
    for k in range(3):
        y = z[:, None] - x + np.array([-e, 0, e])
        y[:, k] = [1000, -1000, 3]
        assert max(abs(balance.correct(x, y) - z)) <= e


def test_all_first_sums():
    for opening in product((2, 3), repeat=6):
        q = np.array(opening[:3], dtype=object)
        received = np.tile(q[:, None], (1, 3))
        np.fill_diagonal(received, opening[3:])
        direct = Q(
            int(2 * (q @ q) + sum(v**2 for v in received.flat)), int(5 * (q @ q))
        )
        for signs in product((-1, 1), repeat=3):
            assert (
                balance.launch_ratio(q, received @ np.array(signs, dtype=object))
                == direct
            )
    with pytest.raises(ValueError, match="Inconsistent"):
        balance.launch_ratio([2] * 3, [1] * 3)


def test_invalid_interval():
    invalid = arb("nan")
    assert not balance_trial.consistent(invalid, Q(2))
    assert not balance_trial.consistent(Q(1), invalid)
    jitter = arb(0, Q(1, 2**49))
    assert balance_trial.consistent(jitter * jitter, 0)
    assert not balance_trial.consistent(jitter * jitter, 1)
