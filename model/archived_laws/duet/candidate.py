"""Duet. Exponential reciprocal repair on the complete 20-home sphere.

The integer comparisons, five-level instruments and proposal lottery are
the original ExponentialRepair operations. See SPEC.md for the active settings.
"""

from dataclasses import dataclass
from math import pi, sqrt

import numpy as np

from model.candidate_laws.chime import ports, sphere
from model.candidate_laws.unison import candidate as unison
from model.candidate_laws.unison_loom import reader

NAME = "duet"
OFFER_WEIGHTS = (0.65, 0.25, 0.10)

MINIMUM2 = 6  # leave enough total price for every declared hand energy
INITIAL2 = MINIMUM2 + 32

GAMMA = (3 + sqrt(5)) / 2

HAND_ENERGIES = ((0, 0), (1, 0), (1, 0), (0, 1), (0, 1))

G = ports.H[1] + ports.H[ports.OPPOSITE[1]]
G[3:, 3:] += (1 + GAMMA) * np.eye(2)
SCORES, FRAME = np.linalg.eigh(G)
np.testing.assert_allclose(SCORES, [0, 1, 1, GAMMA, GAMMA], atol=1e-12, rtol=0)

BETA = 1 / 16  # declared inverse price unit; no fit

LEVELS = (0, 1, 3)
GROUP = np.array([0, 1, 1, 3, 3])
STRENGTH = 0.6
PARAMETERS = {
    "beta": {"value": BETA, "quantity": "inverse work unit", "provenance": "designed"},
    "minimum2": {"value": MINIMUM2, "quantity": "reserve floor in half units", "provenance": "designed"},
    "offers": {
        "value": OFFER_WEIGHTS,
        "quantity": "load, face and reserve probabilities",
        "provenance": "designed",
    },
    "strength": {
        "value": STRENGTH,
        "quantity": "receiving work meter contrast",
        "provenance": "designed",
    },
    "turn": {"value": "pi/6", "quantity": "unsigned port angle", "provenance": "designed"},
    "upper_score": {"value": "(3+sqrt(5))/2", "quantity": "doublet score", "provenance": "designed"},
}

OPENING = FRAME.conj().T @ (np.array([1, 0, 0, 1, 0], complex) / sqrt(2))
DOUBLET = np.diag([0, 0, 0, 1, 1])
STRICT_SIGN = np.eye(25) - 2 * np.kron(DOUBLET, DOUBLET)


def graph():
    faces = sphere.sphere(0).tolist()
    info = dict(level=0, faces=faces, neighbors=sphere.adjacency(faces), ballots=list(range(len(faces))))
    info["partners"] = unison.appointments(info)[0]
    mesh = reader.layout(info)
    left, right = mesh.pair.T
    divergence = np.zeros((mesh.n, len(mesh.pair)), int)
    divergence[left, np.arange(len(left))] = 1
    divergence[right, np.arange(len(right))] = -1
    cycles = np.zeros((len(mesh.pair), mesh.corners), int)
    for corners, ids, backwards in mesh.rings:
        cycles[ids, corners[:, None]] = np.where(backwards, -1, 1)
    np.testing.assert_array_equal(divergence @ cycles, 0)
    rank_d = int(np.linalg.matrix_rank(divergence))
    rank_c = int(np.linalg.matrix_rank(cycles))
    assert rank_d + rank_c == len(left)
    assert np.linalg.matrix_rank(np.vstack([divergence, cycles.T])) == len(left)
    return mesh, divergence, cycles


def pulse(port, angle):
    return FRAME.conj().T @ ports.pulse(port, angle) @ FRAME


def balanced(a, b, winner):
    total = a + b
    x = total // 2 + (total % 2) * winner
    return x, total - x


@dataclass(frozen=True)
class Opportunity:
    kind: str
    index: int
    choice: int


class LocalRepair:
    def __init__(self, loads, mesh, divergence, cycles):
        self.mesh = mesh
        self.divergence = divergence
        self.cycles = cycles
        self.load = np.asarray(loads, dtype=int).copy()
        self.initial = self.load.copy()
        self.electric = np.zeros(len(mesh.pair), int)
        self.reserve2 = np.full(mesh.n, INITIAL2, int)
        self.energy2 = self.total()
        self.face_edges = [np.flatnonzero(c) for c in cycles.T]
        self.face_homes = [
            tuple(sorted(set(map(int, mesh.pair[edges].ravel())))) for edges in self.face_edges
        ]

    def total(self):
        return int(
            self.reserve2.sum() + 2 * np.sum((self.load - 1) ** 2) + 2 * (self.electric @ self.electric)
        )

    def check(self):
        assert self.total() == self.energy2
        np.testing.assert_array_equal(self.divergence @ self.electric, self.load - self.initial)
        assert self.reserve2.min() >= MINIMUM2
        assert np.all((0 <= self.load) & (self.load <= 2))

    def actors(self, opportunity):
        if opportunity.kind == "face":
            return self.face_homes[opportunity.index]
        return tuple(map(int, self.mesh.pair[opportunity.index]))

    def snapshot(self, opportunity):
        actors = list(self.actors(opportunity))
        edges = self.face_edges[opportunity.index] if opportunity.kind == "face" else [opportunity.index]
        return dict(
            load=self.load[actors].tolist(),
            reserve2=self.reserve2[actors].tolist(),
            electric=self.electric[edges].tolist(),
        )

    def load_branch(self, index, winner):
        a, b = self.mesh.pair[index]
        first, second = int(self.load[a]), int(self.load[b])
        x, y = balanced(first, second, winner)
        gain = x - first
        old_e = int(self.electric[index])
        e = old_e + gain
        field_change = e**2 - old_e**2
        if gain:
            # Co-transport the live-load price and the portable resource.
            a_budget, b_budget = self.reserve2[b], self.reserve2[a]
            first, second = second, first
        else:
            a_budget, b_budget = self.reserve2[a], self.reserve2[b]
        a_budget -= 2 * ((x - 1) ** 2 - (first - 1) ** 2) + field_change
        b_budget -= 2 * ((y - 1) ** 2 - (second - 1) ** 2) + field_change
        return x, y, e, int(a_budget), int(b_budget)

    def apply(self, opportunity):
        before = self.snapshot(opportunity)
        index, choice = opportunity.index, opportunity.choice
        if opportunity.kind == "load":
            a, b = self.actors(opportunity)
            branches = [self.load_branch(index, bit) for bit in (0, 1)]
            if self.load[a] == self.load[b]:
                outcome = "quiet"
            elif (
                min(branch[3] for branch in branches) < MINIMUM2
                or min(branch[4] for branch in branches) < MINIMUM2
            ):
                outcome = "insufficient_reserve"
            else:
                x, y, e, qa, qb = branches[choice]
                self.load[a], self.load[b] = x, y
                self.reserve2[a], self.reserve2[b] = qa, qb
                self.electric[index] = e
                outcome = "strict" if abs(before["load"][0] - before["load"][1]) == 2 else "odd"
        elif opportunity.kind == "face":
            cycle = self.cycles[:, index]
            contrast = int(cycle @ self.electric)
            work = 2 * abs(contrast) - int(cycle @ cycle)
            if work > 0:
                self.electric -= int(np.sign(contrast)) * cycle
                recipient = self.actors(opportunity)[choice]
                self.reserve2[recipient] += 2 * work
                outcome = "released"
            else:
                outcome = "stable"
        elif opportunity.kind == "reserve":
            a, b = self.actors(opportunity)
            if choice:
                a, b = b, a
            if self.reserve2[a] > MINIMUM2:
                self.reserve2[a] -= 1
                self.reserve2[b] += 1
                outcome = "transferred"
            else:
                outcome = "empty_reserve"
        else:
            raise ValueError(f"Unknown opportunity {opportunity.kind!r}")
        self.check()
        return dict(
            kind=opportunity.kind,
            index=index,
            choice=choice,
            before=before,
            after=self.snapshot(opportunity),
            outcome=outcome,
        )


def proposal(rng, law):
    """Select an opportunity, then use only the touched registers for eligibility."""
    kind = rng.choice(("load", "face", "reserve"), p=OFFER_WEIGHTS)
    index = int(rng.integers(law.cycles.shape[1] if kind == "face" else len(law.mesh.pair)))
    count = len(law.face_homes[index]) if kind == "face" else 2
    return Opportunity(str(kind), index, int(rng.integers(count)))


def basis(home):
    """Complete sharp phase analyser on the locally carried comparison code."""
    out = np.eye(5, dtype=complex)
    phase = 1 if home % 2 == 0 else 1j
    out[:, 0] = (np.eye(5)[0] + phase * np.eye(5)[3]) / sqrt(2)
    out[:, 3] = (np.eye(5)[0] - phase * np.eye(5)[3]) / sqrt(2)
    return out


class ExponentialRepair(LocalRepair):
    def __init__(self, loads, mesh, divergence, cycles, meter_each_contact=False, readiness=True):
        super().__init__(loads, mesh, divergence, cycles)
        self.hands = np.tile(OPENING, (mesh.n, 1))
        self.meter_each_contact = meter_each_contact
        self.readiness = readiness

    def store_levels(self, home):
        """The independently readable store energies, in [half-units, gamma] labels."""
        return [(int(self.reserve2[home]) - 2 * a, -b) for a, b in HAND_ENERGIES]

    def budget_check(self):
        for home in range(self.mesh.n):
            levels = self.store_levels(home)
            for (a, b), (n, m) in zip(HAND_ENERGIES, levels, strict=True):
                assert 2 * a + n == self.reserve2[home] and b + m == 0
                assert n / 2 + m * GAMMA >= 0

    def measure(self, spec, probabilities, choices, rng, recorded):
        probabilities = np.maximum(np.asarray(probabilities, float), 0)
        np.testing.assert_allclose(probabilities.sum(), 1, atol=1e-12, rtol=0)
        probabilities /= probabilities.sum()
        if recorded is None:
            i = int(rng.choice(len(choices), p=probabilities))
        else:
            i = choices.index(recorded[len(spec)]["answer"])
        spec.append(dict(answer=choices[i], probabilities=probabilities.tolist()))
        return i, probabilities[i]

    def readiness_spec(self):
        return dict(readiness_rule="exponential", beta=BETA)

    def readiness_amplitudes(self, levels):
        store = np.array([n / 2 + m * GAMMA for n, m in levels])
        assert store.min() >= 0
        ready = np.exp(-BETA * store)
        # One complex store comparison; the successful reading also ticks
        # the local relative phase. The global Q-dependent phase cancels.
        return ready, (np.sqrt(ready) * np.exp(1j * BETA * store), np.sqrt(1 - ready))

    def readiness_prices(self, home, store_levels):
        return store_levels, {}

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        before = self.snapshot(event)
        readouts = []
        if self.readiness:
            allowed = True
            for home in self.actors(event):
                levels = self.store_levels(home)
                prices, context = self.readiness_prices(home, levels)
                available, amplitudes = self.readiness_amplitudes(prices)
                probability = float(abs(self.hands[home]) ** 2 @ available)
                i, actual = self.measure(
                    readouts, (probability, 1 - probability), ["ready", "wait"], rng, recorded_choices
                )
                self.hands[home] *= amplitudes[i] / sqrt(actual)
                # Prevent accumulated floating roundoff, particularly for
                # repeated low-probability wait outcomes in a fixed sector.
                self.hands[home] /= np.linalg.norm(self.hands[home])
                allowed = allowed and i == 0
                readouts[-1].update(kind="readiness", home=home, store_levels=levels, **context)
            if not allowed:
                self.check()
                self.budget_check()
                if recorded_choices is not None:
                    assert len(readouts) == len(recorded_choices)
                return dict(
                    kind=event.kind,
                    index=event.index,
                    choice=event.choice,
                    before=before,
                    after=before,
                    outcome="waiting",
                ), readouts
        record = self.apply(event)
        if event.kind != "load" or record["outcome"] == "insufficient_reserve":
            self.budget_check()
            if recorded_choices is not None:
                assert len(readouts) == len(recorded_choices)
            return record, readouts

        a, b = self.actors(event)
        # Angle and sign are known native comparison settings. No extra free
        # turn is inserted. The field transporter reads the recorded incoming
        # central integer and acts in both blocks with opposite phases.
        angle = (2 * event.choice - 1) * pi / 6
        port = int(self.mesh.port[event.index])
        turn = pulse(port, angle)
        e = before["electric"][0]
        link = np.diag(np.exp(1j * e * np.array([1 / 3, 1 / 3, 1 / 3, -1 / 2, -1 / 2]) / 3))
        pair = np.kron(self.hands[a], self.hands[b])
        if record["outcome"] == "strict":
            pair = STRICT_SIGN @ pair
        pair = (np.kron(turn, turn.conj().T) @ pair).reshape(5, 5)
        if record["after"]["load"][0] != before["load"][0]:
            pair = link.conj().T @ pair.T @ link.T

        # Each store has its own three-outcome calibrated noisy energy
        # detector. Compare reading at every contact with reading only at
        # the native receiving-single event, with the same port dynamics.
        readers = [before["load"][k] != 1 and record["after"]["load"][k] == 1 for k in (0, 1)]
        for axis, home in enumerate((a, b)):
            if not self.meter_each_contact and not readers[axis]:
                continue
            marginal = np.sum(abs(pair) ** 2, axis=1 - axis)
            weights = [(1 - STRENGTH) / 3 + STRENGTH * marginal[GROUP == k].sum() for k in LEVELS]
            i, probability = self.measure(readouts, weights, list(LEVELS), rng, recorded_choices)
            k = LEVELS[i]
            effect = np.sqrt((1 - STRENGTH) / 3 + STRENGTH * (GROUP == k))
            pair *= effect[:, None] if axis == 0 else effect[None, :]
            pair /= sqrt(probability)
            readouts[-1].update(
                kind="work", home=home, store_levels=[self.store_levels(home)[k] for k in LEVELS]
            )

        # A receiving single is read once. In a strict repair both outputs
        # are read in complete rank-one analysers, so the two outgoing
        # codes factor. The collapsed ray is retained; there is no reset.
        for axis, home in enumerate((a, b)):
            if not readers[axis]:
                continue
            if isinstance(analyser_override, dict):
                calibrated = home in analyser_override
                analyser = analyser_override.get(home, basis(home))
            else:
                calibrated = analyser_override is not None and analyser_override[0] == home
                analyser = analyser_override[1] if calibrated else basis(home)
            np.testing.assert_allclose(analyser.conj().T @ analyser, np.eye(5), atol=1e-12, rtol=0)
            transformed = analyser.conj().T @ pair if axis == 0 else pair @ analyser.conj()
            weights = np.sum(abs(transformed) ** 2, axis=1 - axis)
            i, probability = self.measure(readouts, weights, list(range(5)), rng, recorded_choices)
            if axis == 0:
                pair = np.outer(analyser[:, i], transformed[i] / sqrt(probability))
            else:
                pair = np.outer(transformed[:, i] / sqrt(probability), analyser[:, i])
            readouts[-1].update(
                kind="phase", home=home, analyser="path_calibrated" if calibrated else "native"
            )

        u, singular, v = np.linalg.svd(pair, full_matrices=False)
        np.testing.assert_allclose(singular, [1, 0, 0, 0, 0], rtol=0, atol=2e-12)
        self.hands[a], self.hands[b] = u[:, 0], v[0]
        record.update(port=port, angle=angle)
        self.budget_check()
        if recorded_choices is not None:
            assert len(readouts) == len(recorded_choices)
        return record, readouts
