"""Independent exact path and detector checks on the two hidden World deliveries."""

import json
from fractions import Fraction as F
from itertools import product
from math import exp

import numpy as np

from . import route_prefix as journal
from . import untagged as m

EPS = 0.0004
LINKS = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))


def path(label, word):
    """Integer real and imaginary numerators. Initial norm squared two."""
    p = [
        int(i == label * 2) + (1 if label == 2 else -1) * int(i == 2 * label + 1)
        for i in range(8)
    ]
    q = [0] * 8
    for edge in word:
        a, b = LINKS[edge]
        x, y = p[a] - p[b], q[a] - q[b]
        p = [2 * i for i in p]
        q = [2 * i for i in q]
        p[a] -= x - y
        p[b] += x - y
        q[a] -= x + y
        q[b] += x + y
    return p, q


def test_exact_word_and_coherent_counterexample():
    report = json.loads(m.OUT.read_bytes())
    seats = [1600534000 + i for i in (782, 777, 730, 731, 728, 776, 729, 550)]
    assert report["seats"] == seats
    assert [(seats[a] - 1600534000, seats[b] - 1600534000) for a, b in LINKS] == list(
        m.echo.path.EDGES
    )
    phases = []
    for r, route in enumerate(m.ROUTES):
        first = report["words"][route] + [0, 2, 4, 6]
        assert len(first) == 58
        phases.append(
            [
                [x + y for x, y in zip(a, b, strict=True)]
                for a, b in zip(path(0, first), path(1, first), strict=True)
            ]
        )
        for s, name in enumerate(m.READERS):
            word = first + [
                i for i in reversed(report["words"][name]) for _ in range(3)
            ]
            for j in range(3):
                p, q = path(j, word)
                for k, row in enumerate(report["pair_tables_eighths"][s]):
                    mass = sum(p[i] ** 2 + q[i] ** 2 for i in (2 * k, 2 * k + 1))
                    assert 8 * mass == row[3 * r + j] * 2 * 4 ** len(word)
    assert phases[0] == phases[1]


def test_public_replay_and_held_prediction():
    d = json.loads(m.OUT.read_bytes())
    assert d["offers_per_bank"] == m.N and d["seed"] == m.SEED
    assert np.array_equal(d["pair_tables_eighths"], m.native())
    _, weights, gain = m.tickets()
    assert d["tickets_24"] == weights.tolist()
    assert np.max(abs(gain)) < 1
    tables = np.array(d["pair_tables_eighths"]) / 8
    assert 1024 * exp(-2 * m.N * EPS**2) < 5e-7
    for (mode, sign, p), c in zip(m.preparations(), d["cases"], strict=True):
        assert (mode, sign) == (c["mode"], c["sign"])
        assert np.array_equal(c["preparation"], p)
        freq = np.array(c["sharp"]) / m.N
        assert np.max(abs(freq - tables @ p.flatten())) < EPS
        estimate = m.recover(freq[:2])
        assert np.max(abs(estimate - p)) < 4 * EPS
        assert estimate.tolist() == c["recovered"]
        pred = tables[2] @ estimate.flatten()
        assert np.max(abs(pred - freq[2])) < EPS * (1 + 4 * tables[2].sum(axis=1).max())
        assert pred.tolist() == c["prediction_minus"]
        for i, row in enumerate(c["apertures"]):
            active = p[:, :2].sum(axis=1) - p[:, 2]
            target = (1 + weights[i] @ active / m.e.DEN) / 2
            for name in ("calibrated", "guessed"):
                data = row[name]
                assert sum(data["answers"]) == m.N
                err = abs(sum(data["answers"][:2]) / m.N - target)
                if name == "calibrated":
                    assert err < EPS
                else:
                    assert err > 2 * EPS


def test_two_inverse_limit():
    # Exhaust first question and any next question conditional on its four outcomes.
    tables = json.loads(m.OUT.read_bytes())["pair_tables_eighths"]
    record = json.loads(journal.OUT.read_bytes())
    centre, plus = record["tickets_24"][0]
    assert plus == 0 and centre * 8 > 1 << 24
    for first in range(2):
        for second in product(range(2), repeat=4):
            total = [0] * 3
            for i, j in product(range(4), repeat=2):
                counts = [
                    x * y
                    for x, y in zip(tables[first][i], tables[second[i]][j], strict=True)
                ]
                # Only the true centre and the disclosed letter may have nonzero likelihood.
                for k in range(3):
                    if sum(counts) == counts[k]:
                        total[k] += counts[k]
            assert max(total) <= 8  # out of 64


def test_full_journal():
    d = json.loads(journal.OUT.read_bytes())
    assert journal.report() == d
    sharp = json.loads(m.OUT.read_bytes())
    rules = [[F(v) for v in row] for row in d["rules"]]
    law = journal.exact(sharp["pair_tables_eighths"], rules)
    for i, row in enumerate(law):
        for k, weight in enumerate(d["tickets_24"], 1):
            assert sum(row[:k]) == F(weight[i // 3], 1 << 24)
    weights = np.array(d["tickets_24"]) / (1 << 24)
    for (mode, sign, p), rec in zip(m.preparations(), d["banks"], strict=True):
        assert (mode, sign) == (rec["mode"], rec["sign"])
        assert sum(rec["abc"]) == m.N
        freq = np.array(rec["disclosures"]).cumsum(axis=0) / m.N
        assert freq[-1].sum() + rec["waiting"] / m.N == 1
        assert np.max(abs(freq - weights @ p)) < EPS
