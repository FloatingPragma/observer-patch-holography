"""Read a persistent neighbour label using only two lags of the local tick record."""

from collections import Counter
from itertools import combinations_with_replacement, product
import json
from math import exp, pi, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event, pair_branches
from ..receipts import same
from . import outside_tick, two_clocks
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
B = law.BETA
R = exp(-B / 2)
ALPHA = np.exp(-B * np.array([3, 3.5, 4]))
G = np.array([0, 1, 1, law.GAMMA, law.GAMMA])
FACTOR = np.exp(B * G)
TRIPLET = np.array([1, 1, 1, 0, 0]) / 3
LABELS = ("T", "D")


def background(label):
    """Stationary marginal on a neighbour before an offer that touches the listener."""
    prior = (G == law.GAMMA) if label == "D" else (G < law.GAMMA)
    weights = prior / FACTOR
    return weights / weights.sum()


def formula(n, m, tilt, label):
    """Per offer, subtract the next ready baseline. No filtering on the first answers."""
    h = ALPHA[n] * FACTOR[:3]
    b = ALPHA[m] * (background(label) @ FACTOR)
    second = h @ h / 3
    return np.array(
        [
            -b * tilt * (h[1] - h[0]) ** 2 / 3,
            b * second * (R - 1) if m else 0,
            b * second * (1 / R - 1) if n else 0,
        ]
    )


def instruments(graph):
    """Check every admissible price pair against the full executable pair maps."""
    sim = two_clocks.opening(graph, 4)
    assert sim.apply(event(sim, (0, 1), 0))["outcome"] == "strict"
    tilts = {0: 6 * (2 - sqrt(3)) / 25, 5: 6 * (2 - sqrt(3)) / 25, 1: 0.0}
    # The three tests use the listener as the upper address. Reversing the
    # address order interchanges the two equiprobable load settings.
    checked = 0
    for peer, home in ((1, 2), (1, 5), (6, 16)):
        op = event(sim, (peer, home), 0)
        port = int(sim.mesh.port[op.index])
        for s in (-1, 1):
            turn = law.pulse(port, s * pi / 6)
            two_clocks.check(np.linalg.norm(turn[1:3, 0]) ** 2, tilts[port])
        for n, m in product(range(3), repeat=2):
            if n + m > 2:
                continue
            sim.reserve2.fill(6)
            sim.reserve2[[home, peer, 0]] += [n, m, 2 - n - m]
            sim.check()
            weights = np.stack(
                [np.kron(background(label), TRIPLET) for label in LABELS]
            )
            gains = np.zeros((2, 3))
            for kind, bit in product(("load", "reserve"), (0, 1)):
                ops, row = pair_branches(sim, event(sim, (peer, home), bit, kind))
                gain = np.zeros(25)
                for key, matrix in ops.items():
                    new = n if any(key) else row["after"]["reserve2"][1] - 6
                    gain += np.tile(ALPHA[new] * FACTOR, 5) @ abs(matrix) ** 2
                baseline = ALPHA[n] * (TRIPLET @ FACTOR)
                change = weights @ gain - baseline
                if kind == "load":
                    gains[:, 0] += change / 2
                else:
                    gains[:, 1 + bit] = change
            two_clocks.check(
                gains, [formula(n, m, tilts[port], label) for label in LABELS]
            )
            checked += 2
    assert checked == 36
    return tilts, checked


def late_edges(graph, tilts):
    sim = two_clocks.opening(graph, 4)
    assert touch(sim, {2}) * 600 == 82.5
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    counts = Counter(
        (pair.count(2), pair.count(1))
        for pair in combinations_with_replacement(range(20), 2)
    )
    assert sum(counts.values()) == 210
    norm = sum(c * ALPHA[n] for (n, m), c in counts.items())
    out = {}
    for port, tilt in tilts.items():
        out[port] = {}
        for label in LABELS:
            weighted = (
                sum(
                    c * ALPHA[n] * formula(n, m, tilt, label)
                    for (n, m), c in counts.items()
                )
                / norm
            )
            load, received, sent = weighted * np.array([13, 1, 1]) / 82.5
            # Pair every accepted outward direction with its reverse.
            two_clocks.check(received, -sent / R)
            assert sent > 0 > received + sent
            out[port][label] = np.array([load, received + sent])
        gap = out[port]["D"] - out[port]["T"]
        assert gap[1] < 0 and (gap[0] == 0 if port == 1 else gap[0] < 0)
    return out


def listener(graph, edge, baseline, home, source, mix):
    mesh = graph[0]
    neighbours = {
        int(sum(pair) - home): int(mesh.port[i])
        for i, pair in enumerate(mesh.pair)
        if home in pair
    }
    assert 0 not in neighbours and sorted(neighbours.values()) == [0, 1, 5]
    # All other neighbours have fixed D in these openings.
    if source == 1:
        assert not set(neighbours).intersection([2, 5])
    scores = []
    for label in LABELS:
        scores.append(
            sum(
                edge[port][label if h == source else "D"]
                for h, port in neighbours.items()
            )
        )
    by_label = baseline + np.sum(scores, axis=1)
    gap = (scores[1] - scores[0]) * (mix[0] - mix[1])
    means = (1 - mix) * by_label[0] + mix * by_label[1]
    two_clocks.check(means[0] - means[1], gap.sum())
    if source in neighbours:
        assert by_label[0] > by_label[1]
    else:
        assert by_label[0] == by_label[1]
    return dict(
        home=home,
        port=neighbours.get(source),
        one=baseline,
        two_given_T_D=by_label.tolist(),
        two=means.tolist(),
        load=float(gap[0]),
        reserve=float(gap[1]),
        contrast=float(gap.sum()),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = law.graph()
    tilts, checks = instruments(graph)
    edge = late_edges(graph, tilts)
    early = two_clocks.verify()
    one = early["stationary"]["triplet"]
    upper = np.array([arm["upper"] for arm in early["release"]["arms"]])
    _, _, tags = outside_tick.start(graph)
    # The only possible change of a neighbour label in the phase trial is at 6.
    weights = np.array([0.5, 0, 0, 0.5, 1])
    phase = tags.mean(axis=1).sum(axis=1) @ weights
    two_clocks.check(tags.sum(axis=3)[0], tags.sum(axis=3)[1])
    panels = [listener(graph, edge, one, j, 1, upper) for j in (2, 5)]
    controls = [listener(graph, edge, one, j, 6, phase) for j in (15, 16, 5, 13)]
    for row in panels:
        assert -5.05e-7 < row["contrast"] < -5.04e-7
    two_clocks.check(panels[0]["two_given_T_D"], panels[1]["two_given_T_D"])
    assert controls[0]["load"] > 0 and controls[1]["load"] == 0
    assert controls[0]["reserve"] == controls[1]["reserve"] > 0
    assert controls[2]["contrast"] == controls[3]["contrast"] == 0
    return dict(
        price_label_port_checks=checks,
        upper=upper.tolist(),
        phase=phase.tolist(),
        listeners=panels,
        controls=controls,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Late two-question comparison changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
