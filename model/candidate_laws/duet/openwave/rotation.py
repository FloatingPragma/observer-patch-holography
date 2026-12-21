"""Native Duet polar and relative-phase controls on matched comparison tapes."""

from copy import deepcopy
from itertools import product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")
E = np.eye(5, dtype=complex)
TRIPLET_AXIS = E[:, 0]
Z = E[:, 3]
POLAR_RAYS = ((E[:, 3] + E[:, 4]) / sqrt(2), (E[:, 3] + 1j * E[:, 4]) / sqrt(2), E[:, 3])
POLAR_OPPOSITES = ((E[:, 3] - E[:, 4]) / sqrt(2), (E[:, 3] - 1j * E[:, 4]) / sqrt(2), E[:, 4])
# All settings are native material addresses with both-ready outcomes.
# The third compensates the known terminal turn.
POLAR_SETTINGS = (None, (0, 6, 0), (0, 1, 1))


class Branch:
    """Select a positive Kraus branch for calculation, never sample a detector."""

    def __init__(self, choices):
        self.choices = iter(choices)

    def choice(self, size, p):
        result = next(self.choices, None)
        if result is None:
            result = int(np.argmax(p))
        assert 0 <= result < size and p[result] > 0
        return result


def contact(law, a, b, choice, records, tail=(), kind="load"):
    ix = law.mesh.pair.tolist().index([a, b])
    event = duet.Opportunity(kind, ix, choice)
    row, replies = law.compare(event, Branch((0, 0, *tail)))
    records.append(dict(row, homes=list(law.actors(event)), quantum=replies))
    return row, replies


def opening(graph, hand, charged):
    loads = np.ones(20, int)
    loads[0 if charged else 2] = 0
    loads[4] = 2
    law = duet.ExponentialRepair(loads, *graph)
    law.hands[:] = Z
    law.reserve2[6] = duet.MINIMUM2
    if not charged:
        law.hands[0] = hand.copy()
        law.reserve2[:3] = [37, 39, 38]
    law.energy2 = law.total()
    records = []
    if charged:
        assert np.allclose(hand, (TRIPLET_AXIS + Z) / sqrt(2))
        # Actual earlier odd move creates e(0,1)=+1 and its native
        # receiver-0 outcome 0 prepares a coherent reference ray.
        row, replies = contact(law, 0, 1, 1, records, (2, 0))
        assert row["outcome"] == "odd" and row["after"]["electric"] == [1]
        assert replies[-1]["home"] == 0 and replies[-1]["answer"] == 0
        np.testing.assert_allclose(abs(np.vdot(hand, law.hands[0])), 1, atol=1e-12, rtol=0)
        row, _ = contact(law, 1, 2, 1, records)
        assert row["after"]["load"] == [1, 0]
    assert law.load[0] == law.load[1] == 1 and law.load[2] == 0
    assert law.reserve2[0] == 37
    return law, records


def finish(law, records):
    """A conditional continuation through consent, stable faces and delivery."""
    row, _ = contact(law, 0, 4, 1, records)
    assert row["outcome"] == "strict" and np.all(law.load == 1)
    while True:
        active = np.flatnonzero(2 * np.abs(law.cycles.T @ law.electric) > np.sum(law.cycles**2, axis=0))
        if not len(active):
            break
        event = duet.Opportunity("face", int(active[0]), 0)
        row, replies = law.compare(event, Branch((0,) * len(law.actors(event))))
        assert row["outcome"] == "released"
        records.append(dict(row, homes=list(law.actors(event)), quantum=replies))
    neighbors = [[] for _ in range(law.mesh.n)]
    for a, b in law.mesh.pair:
        neighbors[a].append(b)
        neighbors[b].append(a)
    received = [set() for _ in neighbors]
    for k, row in enumerate(records):
        for home in row["homes"]:
            received[home].add(k)
    versions = 0
    while not all(len(j) == len(records) for j in received):
        received = [j.union(*(received[h] for h in neighbors[i])) for i, j in enumerate(received)]
        versions += 1
    law.check()
    return versions


def native(graph, hand, signs, polar=None, charged=False, extra_ready=0):
    """Marginalise native receiving work, on an explicit conditional tape."""
    law, records = opening(graph, hand, charged)
    start = len(records)
    for sign in signs:
        row, _ = contact(law, 0, 1, (1 + sign) // 2, records)
        assert row["outcome"] == "quiet" and row["before"] == row["after"]
    for _ in range(extra_ready):
        row, _ = contact(law, 0, 6, 1, records, kind="reserve")
        assert row["outcome"] == "empty_reserve"
    if polar is not None:
        row, _ = contact(law, *polar, records)
        assert row["before"] == row["after"]
    # Move vacancy 2 into home 1 without touching the source at 0.
    row, _ = contact(law, 1, 2, 0, records)
    assert row["after"]["load"] == [0, 1] and law.reserve2[1] == 37
    phase = np.zeros(5)
    work = np.zeros(3)
    for choice in range(3):
        arm = deepcopy(law)
        tape = list(records)
        row, replies = contact(arm, 0, 1, 0, tape, (choice,))
        assert row["outcome"] == "odd" and row["before"]["electric"] == [int(charged)]
        assert row["after"]["load"] == [0, 1]
        assert replies[-2]["kind"] == "work" and replies[-1]["analyser"] == "native"
        assert replies[-1]["home"] == 1
        work[choice] = replies[-2]["probabilities"][choice]
        phase += work[choice] * np.array(replies[-1]["probabilities"])
        source_ticks = sum(
            q["home"] == 0 and q["kind"] == "readiness" and q["answer"] == "ready"
            for entry in tape[start:]
            for q in entry["quantum"]
        )
        assert source_ticks == len(signs) + extra_ready + (polar is not None) + 1
        receiver_ticks = sum(
            q["home"] == 1 and q["kind"] == "readiness" and q["answer"] == "ready"
            for entry in tape[start:]
            for q in entry["quantum"]
        )
        assert receiver_ticks == len(signs) + 2 + (polar is not None and polar[1] == 1)
        versions = finish(arm, tape)
    np.testing.assert_allclose([work.sum(), phase.sum()], 1, atol=1e-12, rtol=0)
    return phase, work, source_ticks, receiver_ticks, versions


def polar_panel(graph):
    # Supply the six equal-price rays as detector calibrations. The scored
    # replies are native outcome 4 after the separate settings above.
    axes = []
    for setting in POLAR_SETTINGS:
        axis = []
        for plus, minus in zip(POLAR_RAYS, POLAR_OPPOSITES, strict=True):
            a = native(graph, plus, (), setting)[0][4]
            b = native(graph, minus, (), setting)[0][4]
            np.testing.assert_allclose(a + b, 1, atol=1e-12, rtol=0)
            axis.append(a - b)
        axes.append(axis)
    axes = np.array(axes)
    singular = np.linalg.svd(axes, compute_uv=False)
    assert singular[-1] > 0.1
    # Home 0's declared axial port-1 doublet has its axis perpendicular to Z.
    # A held transverse ray E3 was calibrated, but these later turn words
    # were not used in fitting the receiver axes.
    rows = []
    for turns in (0, 1, 3, 6, 12, 24):
        outcomes = [native(graph, Z, (1,) * turns, setting) for setting in POLAR_SETTINGS]
        probabilities = [outcome[0][4] for outcome in outcomes]
        bloch = np.linalg.solve(axes, 2 * np.array(probabilities) - 1)
        overlap = (1 + bloch[2]) / 2
        np.testing.assert_allclose(overlap, np.cos(turns * pi / 12) ** 2, atol=1e-12, rtol=0)
        rows.append(
            dict(
                turns=turns,
                port_angle=round(turns * pi / 6, 12),
                p4_by_setting=round_array(probabilities),
                source_ticks_by_setting=[outcome[2] for outcome in outcomes],
                receiver_ticks_by_setting=[outcome[3] for outcome in outcomes],
                reconstructed_bloch=round_array(bloch),
                transverse_return=round(float(overlap), 12),
            )
        )
    return dict(calibrated_axes=round_array(axes), singular_values=round_array(singular), trials=rows)


def interferometer(graph):
    # Derive the axial eigenrays from its explicitly declared projector.
    q = duet.FRAME.conj().T @ duet.ports.Q[1] @ duet.FRAME
    values, vectors = np.linalg.eigh(q[3:, 3:])
    rows = []
    for i, turns in product(range(2), (6, 12, 24)):
        spinor = np.r_[np.zeros(3), vectors[:, i]]
        reference = (1, -1) * (turns // 2)
        signals = []
        for word in (reference, (1,) * turns):
            phases = [
                native(graph, (TRIPLET_AXIS + probe * spinor) / sqrt(2), word)[0] for probe in (1, 1j)
            ]
            signals.append(complex(phases[0][0] - phases[0][3], -(phases[1][0] - phases[1][3])))
        assert abs(signals[0]) > 0.01
        ratio = signals[1] / signals[0]
        expected = np.exp(-1j * turns * pi / 6 * values[i])
        np.testing.assert_allclose(ratio, expected, atol=1e-12, rtol=0)
        rows.append(
            dict(
                axial_projector_value=int(round(values[i])),
                turns=turns,
                source_ticks=turns + 1,
                receiver_ticks=turns + 2,
                control=complex_pair(signals[0]),
                driven=complex_pair(signals[1]),
                phase_ratio=complex_pair(ratio),
            )
        )
    return rows


def charge_panel(graph):
    # The work detector supplies visibility for the two occupied energy
    # sectors, and one actual empty reserve answer supplies an independent
    # phase setting with the same path and no extra port rotation.
    floor = (1 - duet.STRENGTH) / 3
    damp = 2 * sqrt(floor * (floor + duet.STRENGTH)) + floor
    angle = -duet.BETA * duet.GAMMA
    hand = (TRIPLET_AXIS + Z) / sqrt(2)
    rows = []
    for turns in (0, 12, 24):
        references = {}
        words = [("balanced", (1, -1) * (turns // 2))]
        if turns:
            words.append(("driven", (1,) * turns))
        results = {}
        for label, word in words:
            for charge in (False, True):
                contrasts = []
                probabilities = []
                source_ticks = []
                receiver_ticks = []
                for extra in (0, 1):
                    phase, work, n, m, versions = native(
                        graph, hand, word, charged=charge, extra_ready=extra
                    )
                    a = (work[0] - floor) / duet.STRENGTH
                    b = (work[2] - floor) / duet.STRENGTH
                    np.testing.assert_allclose(a + b, 1, atol=1e-12, rtol=0)
                    contrasts.append((phase[0] - phase[3]) / (2 * sqrt(a * b) * damp))
                    probabilities.append(phase)
                    source_ticks.append(n)
                    receiver_ticks.append(m)
                z = complex((contrasts[1] - contrasts[0] * np.cos(angle)) / np.sin(angle), contrasts[0])
                results[label, charge] = np.array(probabilities)
                if charge:
                    ratio = z / references[label]
                    np.testing.assert_allclose(ratio, np.exp(-5j / 18), atol=1e-12, rtol=0)
                    np.testing.assert_allclose(
                        results[label, True][:, 4], results[label, False][:, 4], atol=1e-12, rtol=0
                    )
                else:
                    references[label] = z
                    ratio = 1
                rows.append(
                    dict(
                        turns=turns,
                        word=label,
                        charged=int(charge),
                        source_ticks=source_ticks,
                        receiver_ticks=receiver_ticks,
                        terminal_probabilities=round_array(probabilities),
                        normalized_amplitude=complex_pair(z),
                        charge_ratio=complex_pair(ratio),
                        complete_delivery_versions=versions,
                    )
                )
        # Both the charged and uncharged arms return the same phase and
        # polarization for the complete axial winding as the hold.
        if turns:
            for charge in (False, True):
                np.testing.assert_allclose(
                    results["balanced", charge], results["driven", charge], atol=1e-12, rtol=0
                )
    return rows


def round_array(value):
    return np.round(value, 12).tolist()


def complex_pair(value):
    return round_array([complex(value).real, complex(value).imag])


def collect():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled")
    graph = duet.graph()
    ports = sorted(set(map(int, graph[0].port)))
    assert ports == [0, 1, 5]
    assert all(duet.ports.OPPOSITE[k] not in ports for k in ports)
    step = duet.pulse(1, pi / 6)
    np.testing.assert_allclose(step @ TRIPLET_AXIS, TRIPLET_AXIS, atol=1e-12, rtol=0)
    doublet = []
    for turns in (6, 12, 24):
        theta = turns * pi / 6
        u = np.linalg.matrix_power(step[3:, 3:], turns)
        centre = np.exp(-1j * theta / 2)
        spin = u / centre
        np.testing.assert_allclose(np.linalg.det(spin), 1, atol=1e-12, rtol=0)
        if turns in (12, 24):
            np.testing.assert_allclose(spin, np.eye(2) * (-1) ** (turns // 12), atol=1e-12, rtol=0)
            np.testing.assert_allclose(u, np.eye(2), atol=1e-12, rtol=0)
        doublet.append(
            dict(
                turns=turns,
                centre=complex_pair(centre),
                spin_trace=complex_pair(np.trace(spin) / 2),
                full_trace=complex_pair(np.trace(u) / 2),
            )
        )
    return dict(
        material_ports=ports,
        factorisation=doublet,
        polar=polar_panel(graph),
        phase=interferometer(graph),
        charge=charge_panel(graph),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Rotation comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
