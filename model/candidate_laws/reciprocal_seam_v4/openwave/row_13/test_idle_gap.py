"""Check every cut coefficient, then replay with the full five-colour basis."""

from itertools import permutations, product
import json

import numpy as np
import pytest

from . import idle_gap as trial

DATA = json.loads(trial.OUT.read_bytes())


def test_arbitrary_spacings():
    # Right-aligned nine with each surplus vacancy initially in the prefix.
    # Moving one to rank j adds the jth coefficient, even at a wall.
    for side, charges in (("N", (-1, 2, -1)), ("P", (2, 2, -1))):
        for order in set(permutations(charges)):
            packed = []
            for blocks in product(*(set(permutations((1, 1, z - 2))) for z in order)):
                field = np.cumsum(sum(blocks, ())) - sum(order)
                change = field**2 - sum(order) ** 2
                packed.append(3 * sum(order) ** 2 + field @ field)
                if side == "N":
                    assert min(change) >= 0 and min(change[2], change[5]) >= 1
                elif order == charges:
                    assert max(change) <= 0 and change[2] == change[5] == -8
            if side == "N":
                assert min(packed) == 12
            elif order == charges:
                assert max(packed) == 56


def lower(row):
    a, b, x, y = np.array(row) / trial.SCALE
    m = (a + b) / 2
    return m - np.linalg.norm([a - m, x - m, y - m])


@pytest.mark.parametrize("side", "NP")
def test_registered_prices(side, monkeypatch):
    homes, slots = trial.gap.first.d.launch.n.chart()
    assert DATA["release"] == homes[446:] and DATA["stop"] == 26
    assert DATA["arrival"] == [homes[i] for i in trial.gap.END]
    assert not np.isin(slots[437:], [5, 7]).any()
    ops, support, _ = trial.packed.cone(slots)
    # Recover the two actual input columns only once for both propagators.
    source = trial.lines.N_PHASE if side == "N" else trial.lines.P_PHASE
    data, x = trial.lines.lines(side, json.loads(source.read_bytes()))
    monkeypatch.setattr(trial.lines, "lines", lambda *_: (data, x))
    record = trial.analyse(side, ops, support)
    assert record["least"] == DATA[side]["least"] == (12 if side == "N" else 29)
    assert (
        record["tagged_least"]
        == DATA[side]["tagged_least"]
        == (12 if side == "N" else 30)
    )
    g, _ = trial.packed.t.f.panel(side)
    even = np.linalg.multi_dot([(np.eye(5) + g.signs[i]) / 2 for i in (4, 2, 0)])

    # Direct left-to-right electric sum with companion and prefix included.
    def price(w):
        stock = np.array([0, 1, 0, 0, 0, -3])[w]
        return ((stock.cumsum(axis=1) - 3 * (side == "P")) ** 2).sum(1) + (
            456 - w.shape[1] - 444
        ) * 9 * (side == "P")

    def groups(w):
        stock = np.array([0, 1, 0, 0, 0, -3])[w[w != 0].reshape(-1, 3, 3)]
        valid = (stock == 1).sum(2) == 2
        return valid.all(1), np.argmax(
            stock.min(2) == (0 if side == "N" else -3), axis=1
        ) + 1

    valid, order = groups(data[0])
    arm = []
    for row in record["tests"]:
        accept = (
            valid
            & (order == (2 if side == "N" else 3))
            & (price(data[0]) == row["launch"])
        )
        arm.append((even @ x) * accept[:, None, None])
    monkeypatch.setattr(
        trial.lines, "lines", lambda *_: (data, np.concatenate(arm, axis=-1))
    )
    w, y, _, _ = trial.packed.propagate(side, ops, support)
    valid, order = groups(w)
    for i, row in enumerate(record["tests"]):
        keep = valid & (order == row["minority_rank"]) & (price(w) == row["terminal"])
        transfer = even @ y[keep, :, 2 * i : 2 * i + 2]
        direct = trial.packed.probes(trial.packed.t.gram(transfer))
        np.testing.assert_allclose(
            np.array(direct) / trial.packed.SCALE,
            np.array(row["joint"]) / trial.SCALE,
            rtol=0,
            atol=1e-15,
        )
        saved = DATA[side]["tests"][i]
        for key in (
            "launch",
            "terminal",
            "minority_rank",
            "rank_columns",
            "terminal_orders",
        ):
            assert row[key] == saved[key]
        for key in ("joint", "initial"):
            np.testing.assert_allclose(
                np.array(row[key]) / trial.SCALE,
                np.array(saved[key]) / trial.SCALE,
                rtol=0,
                atol=1e-14 if key == "joint" else 1e-8,
            )
        assert abs(row["transfer_norm"] - saved["transfer_norm"]) < 1e-10
        assert row["transfer_norm"] < 0.0014
        if side == "P" and i == 1:
            assert row["terminal_orders"] == 1
            p = row["joint"][0] / trial.SCALE
            floor = 9e-11
        else:
            p = lower(row["joint"])
            floor = ([1.8e-10, 6.9e-10] if side == "N" else [4.2e-11])[i]
        assert (np.sqrt(p - 4e-14) - 0.0014 * 1e-5) ** 2 > floor
