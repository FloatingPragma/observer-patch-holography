from copy import deepcopy

import numpy as np
import pytest

from . import read, run
from ...duet_watch.balance.check import transfers


def test_withheld_counts_and_reversals():
    rows = read.records()
    forecasts = [read.forecast([b["slots"][:6] for b in a["books"]]) for a in rows]
    outcomes = []
    face_homes = run.run.Joint(np.ones(20, int)).face_homes
    for row, pred in zip(rows, forecasts, strict=True):
        books = row["books"]
        i, masks, k = books[5]["ready"]
        masks = bytes.fromhex(masks)
        assert len(masks) == run.REPEATS and max(masks) < 32
        assert sum((m >> face_homes[i].index(5)) & 1 for m in masks) == k
        w = read.audit(books, pred)
        assert (pred["angular"][1] < w) == (w >= 20)
        assert pred["amount"][1] - pred["amount"][0] < 0.59
        if "measured" in row["receipts"]:
            assert w == transfers(row["receipts"]["measured"]) == 20
            assert pred["angular"][1] < 19.86 < 19.90 < pred["amount"][0]
        outcomes.append(w)
    assert sorted(outcomes) == [7, 7, 20, 20, 20, 32, 32]

    wrong = deepcopy(rows[0]["books"])
    for book in wrong:
        book["slots"][6:] = book["slots"][:2]
    with pytest.raises(ValueError, match="held turn"):
        read.audit(wrong, forecasts[0])
    with pytest.raises(ValueError, match="Unresolved current"):
        read.forecast([b["slots"][:1] * 6 for b in wrong])


def formula(p, w, t, n):
    length = p / np.sqrt(6)
    b = p * w / 128
    r = np.sqrt(1 - 3 * length**2 - b**2)
    d = b**2 + 2 * length**2 * np.sin(t / 2) ** 2
    angle = 2 * np.arcsin(np.sqrt(d))
    coeff = r * b * length**2 * np.sin(t) / (d * (1 - d))
    return coeff * (1 + (-1) ** n) * (1 - np.cos(n * angle))


def test_direct_exchange_and_exact_current():
    assert 2 * (96 * 0.75 * np.sin(0.075) / np.sqrt(3)) ** -16 < 3e-8
    for floor, w in [(6, 0), (6, 20), (20, 32)]:
        rng = np.random.default_rng(floor + w)
        edges = [(i, j, 1) for i, j in run.source.matching(rng)]
        sim, _ = run.run.prepare(
            rng, edges, np.full(20, floor), 5, w, law=run.run.Joint
        )
        p = np.exp((np.sqrt(5) - 3) / 32 - (floor - 4) / 64)
        v = sim.directions()
        for t in run.TURNS:
            phases = run.run.twist(t)
            direction = np.sign(phases.imag)
            for sign in (-1, 1):
                x = run.launch(sign)
                for n in range(13):
                    j = (direction * abs(x[:, :3]) ** 2).sum()
                    assert abs(j - sign * formula(p, w, t, n)) < 1e-13
                    x = run.run.step(x, v, phases)
            prob = run.law(v, t, 1).reshape(20, 5)
            delays = run.delays()
            predicted = formula(p, w, t, np.arange(len(delays))) @ delays
            assert abs((direction * prob[:, :3]).sum() - predicted) < 1e-12


def test_entire_book_against_the_finite_delay_prediction():
    delays = run.delays()
    for row in read.records():
        books = row["books"]
        h = next(b for b in books if "offers" in b)
        spare = transfers(h["offers"][1])
        w = transfers(h["offers"][2]) - spare
        p = np.exp((np.sqrt(5) - 3) / 32 - (spare + 1) / 64)
        pairs = read.signed([b["slots"] for b in books])
        for t, pair in zip(run.TURNS, pairs, strict=True):
            current = formula(p, w, t, np.arange(len(delays))) @ delays
            assert np.max(abs(pair - current * np.array([1, -1]))) < read.SINGLE
            assert abs((pair[0] - pair[1]) / 2 - current) < read.CONTRAST
