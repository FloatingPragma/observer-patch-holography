"""Independent layout expansion and held trial checks for the early charge bit."""

import json
from math import comb
from pathlib import Path

import numpy as np

from ...runner import check
from . import charge_anchor as c

DATA = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(c.read(), DATA)


def test_blind_answer_and_limits():
    ages = DATA["ages"]
    assert ages == [0, 52, 56, 60, 64, 68, 72, 76, 80]
    for mode, trial in DATA["trials"].items():
        scores = []
        for source in ("N", "P", "restart"):
            record = trial[source]
            p = record["released"]
            assert 1 >= record["early"] >= record["early_and_return"] >= p > 2.9e-5
            raw = np.array(record["joint"])
            assert raw.min() > 0 and max(raw.sum(1)) < p
            scores.append((raw[:, 1] - raw[:, 0]) / p)
        # 1e-10 uncertainty per joint count probability and on the denominator.
        # Each normalized rate moves by less than 7e-6, including rounding.
        assert 2e-10 / (2.9e-5 - 1e-10) < 7e-6
        n, p, restart = scores
        assert restart.max() < -0.001
        if mode == "pooled":
            assert max(p.max(), n.max()) < -0.009
            continue
        assert n[0] < -0.017 and p[0] > 0.008
        assert min(n[1:6]) > 0.00016 and max(p[1:6]) < -0.0025
        assert n[6] < -0.00006 and p[8] > 0.00059
        # Correct if the guess inverts a conclusive answer. A fair coin otherwise.
        gain = (n - p) / 4
        assert min(gain[1:8]) > 0.00005 + 7e-6
        assert min(gain[1:6]) > 0.00067 + 7e-6
        assert gain[8] < -0.00038 - 7e-6


def test_by_occupied_ranks():
    data, launch = c.p.layout()
    base = c.p.prepare(data, launch)[0]
    w = c.p.e.m.sector(12)[0][0]
    ids = data[2].searchsorted(np.where(w == 4, 0, w) @ data[1])
    orders = w[w != 0].reshape(len(w), 10)
    triples = orders[:, :9].reshape(-1, 3, 3)
    ok = ((triples == 1).sum(2) == 2).all(1) & ((w[:, 10:] != 0).sum(1) == 1)
    swaps, _ = c.p.e.projection()
    even = np.eye(5)
    for j in (0, 2, 4):
        even = even @ (np.eye(5) + swaps[j]) / 2

    def selected(side, first, v):
        mask = ok & (orders[:, -1] == 4 + side)
        if first:
            mask &= (triples[:, 0] == 4 + side).any(1)
        assert mask.sum() == (540 if first else 1620)
        return (even @ v.reshape(-1, 5, 6)[ids[mask]]).reshape(-1, 6) / np.sqrt(6)

    # Four physical Z passes, expanded directly, then independent free flight.
    step = c.p.advance(data)
    v = base.copy()
    delayed = base / 16
    for j in range(1, 5):
        for k in range(4):
            step(v, k)
        delayed += comb(4, j) * np.exp(1j * 1.82 * j) * v / 16
    terminal = delayed.copy()
    for n in range(60):
        step(terminal, n)
    for mode in ("first", "pooled"):
        for j, source in enumerate(("N", "P")):
            record = DATA["trials"][mode][source]
            x = selected(j, mode == "first", base)
            returned = x.conj().T @ x

            def rate(v):
                return np.linalg.norm(v) ** 2 / 6

            assert abs(rate(x) - record["early"]) < 1e-14
            assert abs(rate(returned) - record["early_and_return"]) < 1e-14
            assert abs(rate(delayed @ returned) - record["released"]) < 1e-14
            for side in (0, 1):
                joint = rate(selected(side, mode == "first", terminal @ returned))
                assert (
                    abs(joint - record["joint"][DATA["ages"].index(60)][side]) < 1e-14
                )
