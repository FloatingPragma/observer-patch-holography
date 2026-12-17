"""Independent arithmetic checks and replay of the eight named coherent copies."""

import json
from fractions import Fraction as F
from itertools import combinations

import numpy as np
from scipy.linalg import expm

from .....openwave.echo import pilot
from . import echoes as e


def test_receipt():
    report = e.report()
    assert json.loads(json.dumps(report)) == json.loads(
        (e.HERE / "result.json").read_bytes()
    )
    assert report["detours"]["same_first_contact_start_period_pairs"] == 6
    assert len(report["guided"]["varying_squared_chords"]) == 44


def test_interventions():
    # Propagate both output branches separately, with no layer reset.
    panel, bank = e.load()
    paths = {tuple(row[0]): row[1:] for row in panel["returns"]}
    for trial in e.paired(bank)["witness"]:
        for path in trial["paths"]:
            first, period, mark, joint, changed, prob, contrast, visits = paths[path]
            chain = pilot.chain(tuple(x + panel["short_address_base"] for x in path))
            word = [5] + [1] * (len(path) - 1)
            [(arm, w)] = pilot.v5.primary(word, chain, [0] * len(chain)).items()
            assert w == 1 and arm[0] == tuple(word)
            system = pilot.v5.Sector(chain, dict(enumerate(word)), arm[1])
            layers = system.layers
            gates = [expm(-1j * system._generator(k)) for k in layers]
            assert len(gates) == period
            i = system.words.index(tuple(word))
            j = system.words.index(tuple(reversed(word)))
            u = np.eye(len(path), dtype=complex)[:, i]
            on = off = None
            active = []
            for t in range(1, changed + 1):
                idx = (t - 1) % period
                if any(0 in chain[z] for z in layers[idx]):
                    active.append(t)
                u = gates[idx] @ u
                if t < mark:
                    assert abs(u[j]) < 1e-11
                    continue
                if t == mark:
                    assert abs(u[j]) > 1e-7
                    on = np.zeros_like(u)
                    on[j] = u[j]
                    off = u - on
                else:
                    on = gates[idx] @ on
                    off = gates[idx] @ off
                shift = abs(on[i]) ** 2 + abs(off[i]) ** 2 - abs(u[i]) ** 2
                if t < changed:
                    assert abs(shift) < 1e-12 and abs(on[i]) < 1e-11
            assert active[0] == first and active[-1] == changed == joint
            assert len(active) == 1 + visits
            assert abs(shift - contrast) < 1e-12 and abs(abs(on[i]) ** 2 - prob) < 1e-12
            assert abs(shift) > 0.000647


def test_clock_controls():
    for row in e.controls():
        q = F(row["q"])
        z = row["z"]
        assert abs(float(q) ** z - float(F(row["q_power_z"]))) < 1e-11
        for h in [-0.2, -0.05, 0.05, 0.2]:
            from math import exp

            def gap(a, b, h=h):
                return (exp(-h * a) - exp(-h * b)) / h

            score = gap(5, 9) * gap(6, z) / (gap(4, 8) * gap(5, 9))
            assert (score > 1) == (float(q) < exp(-h))
        assert (z > 10) == (q < 1)
    # The eighth delay alone falsifies an exact flat calibration if raised by one.
    assert F((9 - 5) * (11 - 6), (8 - 4) * (9 - 5)) == F(5, 4)


def test_censored():
    data = e.censored(e.load()[1])
    for key in ("expanding_q_min", "contracting_q_max"):
        b = data[key]
        for i, q in enumerate(map(F, b["bracket"])):

            def travel(m, q=q):
                return (1 - q**m) / (1 - q)

            good = all(
                n * travel(m - 1) < m * travel(n)
                for n in range(1, 13)
                for m in range(1, 13)
            )
            assert good == (b["left_feasible"] if i == 0 else not b["left_feasible"])
    for row in data["examples"]:
        q = F(row["q"])
        step = F(row["link_roundtrip"])
        for m in range(1, 13):
            assert (
                sum(q**j for j in range(m - 1)) < m * step < sum(q**j for j in range(m))
            )


def test_direct_ties():
    panel, bank = e.load()
    result = e.direct(bank)

    def dist(i, j):
        return panel["distance"][panel["sites"].index(i)][panel["sites"].index(j)]

    assert len({x for pair in e.PAIRS for x in pair}) == 10
    for (a, b), (c, d) in combinations(e.PAIRS, 2):
        assert (dist(a, c) == dist(a, d) and dist(b, c) == dist(b, d)) or (
            dist(c, a) == dist(c, b) and dist(d, a) == dist(d, b)
        )
    assert len(result["senders_targets_and_tied_visits"]) == 10
