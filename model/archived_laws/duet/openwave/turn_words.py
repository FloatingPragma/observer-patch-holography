"""Exact doublet word obstruction and two recorded-path controls on Duet L0."""

from copy import deepcopy
from itertools import product
import json
from math import log10, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..quantum.instrument import Branch, event, pair_branches
from ..receipts import same
from . import rotation
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
PORTS = (0, 1, 5)


def check(a, b):
    np.testing.assert_allclose(a, b, atol=1e-12, rtol=0)


def certificate(graph):
    """Check the exact small residue matrices in the all-length proof."""
    assert sorted(set(graph[0].port)) == list(PORTS)
    g = (1 - sqrt(5)) / 2
    vectors = np.array([[0, 1, g], [1, g, 0], [g, 0, 1]])
    check(vectors / sqrt(1 + g**2), d.ports.M[list(PORTS)])
    # The ideal calculation uses these algebraic matrices in the port frame.
    # Verify both signs of the actual native rotations in the energy frame.
    basis = d.FRAME[3:, 3:]
    check(basis.conj().T @ basis, np.eye(2))
    for port, v in zip(PORTS, vectors, strict=True):
        x, y, z = v / sqrt(1 + g**2)
        q = np.array([[1 + z, x - 1j * y], [x + 1j * y, 1 - z]]) / 2
        check(q, d.ports.Q[port, 3:, 3:])
        for sign in (-1, 1):
            step = d.pulse(port, sign * pi / 6)[3:, 3:]
            for k in range(1, 13):
                ideal = np.eye(2) + np.expm1(-1j * sign * k * pi / 6) * q
                check(np.linalg.matrix_power(step, k), basis.conj().T @ ideal @ basis)
    # In residue characteristic 5, g=3 and i is either square root of -1.
    residue = {}
    for i in (2, 3):
        rows = {}
        for port, (x, y, z) in zip(
            PORTS, [(0, 1, 3), (1, 3, 0), (3, 0, 1)], strict=True
        ):
            m = np.array([[z, x - i * y], [x + i * y, -z]], int) % 5
            assert m.any() and not ((m @ m) % 5).any()
            rows[port] = m
        for p, q in product(PORTS, repeat=2):
            if p != q:
                assert np.trace(rows[p] @ rows[q]) % 5 == 1
        residue[str(i)] = [rows[p].tolist() for p in PORTS]
    return dict(ports=list(PORTS), nilpotents=residue, distinct_pair_trace_mod_5=1)


class Record:
    """An exact positive prefix, ordered by overlaps between successive contacts."""

    def __init__(self, sim):
        self.sim = sim
        self.rows = []
        self.ticks = [0] * 20

    def ask(self, op, key, outcome, keep=None):
        homes = self.sim.actors(op)
        if self.rows:
            assert set(homes).intersection(self.rows[-1][0])
        row, answers = self.sim.compare(op, Branch(key))
        assert row["outcome"] == outcome
        for h, a in zip(homes, answers[: len(homes)], strict=True):
            self.ticks[h] += int(a["answer"] == "ready")
        weight = d.OFFER_WEIGHTS[("load", "face", "reserve").index(op.kind)] / 60
        for answer, k in zip(answers[:keep], key[:keep], strict=True):
            weight *= answer["probabilities"][k]
        assert weight > 0
        self.rows.append((homes, weight))
        return row

    def log_probability(self):
        active = set()
        result = 0.0
        for homes, p in reversed(self.rows):
            active.update(homes)
            result += log10(p / float(touch(self.sim, active)))
        return result

    def detector(self, op, receiver):
        """Score the last odd transfer over all work and phase outcomes."""
        phase = np.zeros(5)
        for w in range(3):
            arm = deepcopy(self.sim)
            row, answers = arm.compare(op, Branch((0, 0, w)))
            assert row["outcome"] == "odd" and answers[3]["home"] == receiver
            phase += answers[2]["probabilities"][w] * np.array(
                answers[3]["probabilities"]
            )
        check(phase.sum(), 1)
        # The score ends before selecting the work or phase. Use a fresh copy.
        score = deepcopy(self)
        score.ask(op, (0, 0), "odd", keep=2)
        return dict(
            phase=phase.tolist(),
            ticks={str(h): t for h, t in enumerate(score.ticks) if t},
            log10_probability=score.log_probability(),
        )


def near_miss(graph, driven):
    sim, _ = rotation.opening(graph, rotation.Z, False)
    history = Record(sim)
    word = (
        [(1, 1), (6, 0)] * 7 if driven else [(6, 1), (6, 0)] * 3 + [(1, 1), (1, 0)] * 4
    )
    if not driven:
        history.ask(event(sim, (0, 6), 1), (1, 0), "waiting")
    net = np.eye(2, dtype=complex)
    for partner, bit in word:
        op = event(sim, (0, partner), bit)
        row = history.ask(op, (0, 0), "quiet")
        assert row["port"] == (1 if partner == 1 else 0)
        net = d.pulse(row["port"], (2 * bit - 1) * pi / 6)[3:, 3:] @ net
    if driven:
        history.ask(event(sim, (0, 1), 1), (1, 0), "waiting")
    check(np.linalg.det(net), 1)
    if driven:
        c = np.cos(pi / 12) ** 2 - np.sin(pi / 12) ** 2 / sqrt(5)
        check(np.trace(net) / 2, np.cos(7 * np.arccos(c)))
        assert -1 < (np.trace(net) / 2).real < -0.999
    else:
        check(net, np.eye(2))
    # The receiving single at 2 no longer participates. Sum both its tags.
    history.ask(event(sim, (1, 2), 0), (0, 0), "odd", keep=2)
    detector = history.detector(event(sim, (0, 1), 0), 1)
    turn = d.pulse(1, -pi / 6)[3:, 3:]
    check(detector["phase"][4], abs((turn @ net)[1, 0]) ** 2)
    return dict(
        half_trace=float(np.trace(net).real / 2),
        transverse_loss=float(abs(net[1, 0]) ** 2),
        **detector,
    )


def opposite_port(graph, pairs):
    """Changed apparatus only. Supply the missing port on negative quiet pulses."""
    tests = []
    for opposite in (False, True):
        initial = (rotation.TRIPLET_AXIS + rotation.Z) / sqrt(2)
        sim, _ = rotation.opening(deepcopy(graph), initial, False)
        history = Record(sim)
        net = np.eye(5, dtype=complex)
        for _ in range(pairs):
            for bit in (1, 0):
                op = event(sim, (0, 1), bit)
                assert sim.mesh.port[op.index] == 1
                if opposite and not bit:
                    sim.mesh.port[op.index] = d.ports.OPPOSITE[1]
                row = history.ask(op, (0, 0), "quiet")
                sim.mesh.port[op.index] = 1
                net = d.pulse(row["port"], row["angle"]) @ net
        check(net[:, 0], rotation.TRIPLET_AXIS)
        check(net[3:, 3:], (-1 if opposite and pairs == 6 else 1) * np.eye(2))
        history.ask(event(sim, (1, 2), 0), (0, 0), "odd", keep=2)
        score = history.detector(event(sim, (0, 1), 0), 1)
        score["contrast"] = score["phase"][0] - score["phase"][3]
        tests.append(score)
    native, changed = tests
    assert native["ticks"] == changed["ticks"] and abs(native["contrast"]) > 0.01
    check(native["log10_probability"], changed["log10_probability"])
    check(changed["contrast"] / native["contrast"], (-1) ** (pairs // 6))
    return dict(pairs=pairs, native=native, added_port=changed)


def exchange(graph, tag):
    loads = np.ones(20, int)
    loads[:2] = 2
    sim = d.ExponentialRepair(loads, *graph)
    sim.hands[:] = rotation.E[4]
    history = Record(sim)
    paths = {0: [0], 1: [1]}
    face = d.Opportunity("face", 0, 0)
    assert sim.actors(face) == (0, 1, 2, 3, 4)
    answers = []
    for lap in (1, 2):
        for a, b in ((1, 2), (2, 3), (3, 4), (0, 1), (4, 0)):
            assert sim.load[a] == 2 and sim.load[b] == 1
            if a == 0:
                # Connect the disjoint 3–4 and 0–1 exchanges by one shared wait.
                history.ask(face, (1,) * 5, "waiting")
            op = event(sim, sorted((a, b)), int(a > b))
            if a == 4:
                score = history.detector(op, 4)
                # Compare all local outgoing density operators, not only the
                # probability of the phase score. Reverse the scalar on this
                # crossing for a sign per exchange.
                branches, _ = pair_branches(sim, op)
                ray = np.kron(sim.hands[0], sim.hands[4])
                fine = np.zeros((3, 5))
                for key, matrix in branches.items():
                    if key[:2] == (0, 0):
                        x = matrix @ ray
                        check(np.outer(-x, -x.conj()), np.outer(x, x.conj()))
                        fine[key[2:]] = np.vdot(x, x).real
                check(fine.sum(axis=0) / fine.sum(), score["phase"])
            history.ask(op, (0, 0, 2, tag if a == 0 else 4), "odd")
            path = paths.pop(a)
            path.append(b)
            paths[b] = path
        at_home = [paths[i][0] for i in (0, 1)]
        assert at_home == ([1, 0] if lap == 1 else [0, 1])
        history.ask(face, (0,) * 5, "released")
        paid = sim.reserve2[:5].tolist()
        assert paid == [44, 37, 37, 37, 35]
        for a, b, n in ((0, 4, 3), (0, 1, 3), (1, 2, 2), (2, 3, 1)):
            for _ in range(n):
                history.ask(event(sim, (a, b), 0, "reserve"), (0, 0), "transferred")
        assert np.array_equal(sim.load, loads) and not sim.electric.any()
        assert np.all(sim.reserve2 == d.INITIAL2)
        sim.check()
        answers.append(
            dict(
                lap=lap,
                origins=at_home,
                detector=score,
                after_refund_ticks=history.ticks[:5],
                log10_refunded_prefix=history.log_probability(),
            )
        )
    return dict(tag=tag, paths=[paths[h] for h in (0, 1)], laps=answers)


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    proof = certificate(graph)
    reference, driven = [near_miss(graph, flag) for flag in (False, True)]
    assert reference["ticks"] == driven["ticks"]
    assert driven["phase"][4] - reference["phase"][4] > 0.014
    positive, negative = [exchange(graph, tag) for tag in (0, 3)]
    for a, b in zip(positive["laps"], negative["laps"], strict=True):
        p, q = a["detector"], b["detector"]
        assert p["ticks"] == q["ticks"]
        check(p["log10_probability"], q["log10_probability"])
        check([p["phase"][0], p["phase"][3]], [q["phase"][3], q["phase"][0]])
        assert p["phase"][0] - p["phase"][3] > 0.47
    return dict(
        proof=proof,
        reference=reference,
        driven=driven,
        changed_apparatus=[opposite_port(graph, n) for n in (6, 12)],
        exchange=[positive, negative],
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(RECEIPT.read_text(encoding="utf-8"))):
        raise ValueError("Native turn comparison changed")
    return actual


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
