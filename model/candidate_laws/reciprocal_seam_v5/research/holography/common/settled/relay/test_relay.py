"""Finite-law, transcript, release, metric, and negative-control checks."""

import json
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import isclose, log, pi, sin, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.optimize import brentq

from . import archive, check, pair, round_ball, signal

HERE = archive.HERE


def filed(name):
    return json.loads((HERE / (name + ".json")).read_bytes())


def test_receipts():
    doc = filed("receipt")
    assert archive.inputs() == doc["inputs"]
    assert list(archive.stream.PANEL) == doc["receivers"]
    data = np.load(HERE / "examples.npz", allow_pickle=False)
    assert check.census("fork", data["fork"]) == doc["fork"]
    for k in ("1", "2", "3"):
        for d in data[k]:
            check.verify(k, d)
    # Invert a terminal answer and destroy a signed agreement.
    for item in ("end", "field"):
        g = data["fork"][0].copy()
        if item == "end":
            g["offer"]["end"][0] = 1
        else:
            g["field"][0, np.argmax(g[0]["offer"]["rank"])] += 1
        with pytest.raises(AssertionError):
            check.verify("fork", g)


def test_selection_cannot_use_the_answer():
    # Only the incoming half of each new receiving contact is observable in advance.
    # All other slots, outputs, transfer fields, and terminal answers can be erased.
    for k, data in np.load(HERE / "examples.npz", allow_pickle=False).items():
        for g in data[:16]:
            orig = g["index"].tolist()
            remap = {name: j for j, name in enumerate(orig)}
            peer = np.array(
                [[remap.get(i, -1) for i in row] for row in g["peer"].tolist()]
            )
            a, f = g["offer"].copy(), g["field"].copy()
            a["end"] = 255
            for count, (i, j) in enumerate(check.topology(k)):
                s, t = (
                    np.nonzero(peer[i] == j)[0].item(),
                    np.nonzero(peer[j] == i)[0].item(),
                )
                f[i, s] = f[j, t] = -127
                a["pair"][i, s] = int(a["pair"][i, s]) & 3 if not count else 15
                a["pair"][j, t] &= 3
            found = dict(archive.select(g["joined"], peer, a, f))
            assert list(range(len(g))) in found[k].tolist()


def test_relay_conditional_odds_from_the_kernel():
    for length, bg, far in product(range(1, 4), (0, 2), (1, 4, 5)):
        first = 4 if bg == 0 else 5
        if first == far:
            continue
        state = check.dynamics.primary(
            [first] + [3 * bg] * length + [far],
            check.topology(str(length)),
            [0] * (length + 1),
        )
        mass = Counter()
        hidden = Counter()
        for (_word, flux, tape), amp in state.items():
            assert not any(flux[:-1])
            code = "ready" if tape[-1][2] == 1 else ("stay" if not flux[-1] else "move")
            p = F(1, 2 ** sum(t[2] != t[3] for t in tape))
            assert isclose(float(p), abs(amp) ** 2)
            mass[code] += p
            if code == "stay":
                hidden[p] += 1
        r = F(1, 2**length)
        assert mass == {"ready": r, "stay": (1 - r) / 2, "move": (1 - r) / 2}
        assert mass["ready"] / (1 - mass["move"]) == F(2, 2**length + 1)
        assert sorted(hidden) == [F(1, 2**i) for i in range(length + 1, 1, -1)]


def test_full_entropy_and_source():
    data = signal.companion()
    assert json.loads(json.dumps(data)) == filed("signal")
    for bg in (0, 2):
        full = signal.fresh(bg)
        assert sorted(Counter(w for p, w in full.values()).values()) == [1, 1, 2]
        reduced = signal.fresh(bg, True)
        assert set(reduced) == {0, 1, 3}
        assert sorted(p for p, _ in reduced.values()) == [F(1, 4), F(1, 4), F(1, 2)]
        assert len({w for _, w in reduced.values()}) == 3

    def h(v):
        return -sum(x * log(x) for x in (v[0] + v[2], v[1], v[3]))

    for i, j in product(range(4), repeat=2):
        diff = np.eye(4)[i] - np.eye(4)[j]
        slope = (h(0.25 + diff * 1e-6) - h(0.25 - diff * 1e-6)) / 2e-6
        assert abs(slope + log(2) * (diff[0] + diff[2])) < 3e-10
    assert data["one_visit"]["inside"]["deficit"] > 0
    assert data["one_visit"]["outside"]["deficit"] == 0


def test_incident_control_and_stops():
    data = pair.trials()
    assert data == filed("pair")
    for label in ("1", "5"):
        d = data[label]
        raw = d["probabilities"]
        assert raw["matched"][:2] == raw["matched"][2:]
        assert len(set(raw["mark"])) == 1
        assert len(set(raw["no_stop"])) > 2
        assert len(set(raw["two_visits"])) > 2
        # For all three independent differences, including internal changes.
        for i in range(1, 4):
            delta = raw["matched"][i] - raw["matched"][0]
            assert (
                abs(log(2) * (i % 2) + d["entropy_over_drop_primary"] * delta) < 3e-12
            )


def test_round_metric_and_independent_quadrature():
    data = round_ball.compute()
    assert data == filed("round")

    def volume(a, L):
        return quad(lambda r: 4 * pi * (a * sin(r / a)) ** 2, 0, L)[0]

    def area(x, L):
        a = 2 * sqrt(1 - x)
        return 4 * pi * (a * sin(L / a)) ** 2

    for row in data["matched_balls"]:
        L = row["reference_length"]
        V = row["volume"]

        def matched(x, V=V, L=L):
            l = brentq(
                lambda r: volume(2 * sqrt(1 - x), r) - V, L / 2, 1.1 * L, xtol=1e-15
            )
            return area(x, l)

        assert abs(volume(sqrt(2), L) - V) < 1e-13
        assert abs(matched(0.6) - row["3/5"]["area"]) < 1e-12
        assert (
            abs((matched(0.50001) - matched(0.49999)) / 2e-5 - row["area_derivative"])
            < 1e-8
        )
    assert (
        data["aperture"]["1"]["relative_drop"]
        > data["aperture"]["largest_relative_drop"]
    )
    # Local exterior coordinate law. Differences of the four AC path rates
    # have rank three under history selection and one under initial changes.
    e = np.vstack([np.eye(3), -np.ones(3)])
    assert np.linalg.matrix_rank(e) == 3
    Q = np.array([[0.5, 0.5, 0, 0], [0, 0, 0.5, 0.5]])
    assert np.linalg.matrix_rank(Q[0:1] - Q[1:2]) == 1
    for x in (0.4, 0.5, 0.6):
        y = np.array([0.1, 0.2, 0.3, 0.4])
        derivative = (1 - x) * e
        fisher = derivative.T @ np.diag(1 / ((1 - x) * y)) @ derivative
        root = np.diag(1 / np.sqrt((1 - x) * y)) @ derivative
        assert np.allclose(fisher, root.T @ root)


def test_receiver_and_regional_entropy_are_the_same():
    from . import modular

    assert modular.control() == filed("modular")
    m, k, H = modular.operators()
    for weights in product(range(5), repeat=4):
        if sum(weights) != 4:
            continue
        a, b, c, d = np.array(weights) / 4
        actual = modular.compress((a, b, c, d))
        assert np.allclose(actual, np.diag([a + c, b, d]), atol=2e-15, rtol=0)
        assert np.isclose(
            np.trace(k @ (actual - m)), 4 * log(2) / pi * np.trace(H @ (actual - m))
        )
    assert isclose(modular.control()["coherent_energy_slope"], -pi / 2)
    assert not modular.control()["coherent_entropy_slope"]


def test_interior_register_from_a_second_measured_exchange():
    from . import modular

    labels = [(4, 0), (0, 4)]
    s = np.array([0.5, 0.25, 0.25])
    assert np.allclose(s, np.diag(modular.compress()))
    for pair_labels in labels:
        sector = signal.dynamics.Sector(
            [signal.INSIDE], dict(zip(signal.INSIDE, pair_labels, strict=True)), [0]
        )
        for t in (1, 3):
            assert np.allclose(abs(sector.evolve(t)) ** 2, [0.5, 0.5])
        assert np.allclose(abs(sector.evolve(2)) ** 2, [0, 1])

    # The extra recorded exchange adds four inside words. At fixed inside
    # fraction all AC completions are counted, even with a silent BD output.
    def total(x):
        p = np.array([1 - x] + [x / 4] * 4)
        return -p @ np.log(p) + (1 - x) * log(4)

    assert isclose(total(0.5), log(8))
    assert total(0.5) > max(total(0.4), total(0.6))
