"""Positive post-launch thinning with two signs from a hidden v5 pilot."""

import json
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import sqrt
from pathlib import Path

import numpy as np

from ..scatter import path, phase
from . import panel

WORDS = (
    (),
    (417, 318, 447, 595, 1019, 1557, 716, 1776, 1736, 1546, 1909, 1713),
    (546, 1040, 977, 942, 1691, 222, 1289, 882, 1842),
)
BASE = ((0, 0, 128), (90, -81, 33), (-110, -46, -34))
AXES = sorted(
    {
        tuple(i * j for i, j in zip(a, s, strict=True))
        for b in BASE
        for a in permutations(b)
        for s in product((-1, 1), repeat=3)
    }
)
# Receiver in sixteenths -> supports of exact nonnegative ten-column solutions.
SUPPORT = {
    (0, 0, 0): [
        (3, 77),
        (3, 89),
        (6, 88),
        (11, 98),
        (18, 31),
        (30, 79),
        (34, 60),
        (39, 53),
        (47, 62),
        (70, 83),
    ],
    (3, 3, 11): [
        (28, 90),
        (36, 60),
        (38, 98),
        (41, 66),
        (48, 72),
        (51, 73),
        (58, 70),
        (59, 74),
        (60, 64),
        (66, 89),
    ],
    (5, 5, 11): [
        (28, 82),
        (30, 60),
        (30, 92),
        (34, 58),
        (38, 90),
        (51, 84),
        (59, 74),
        (60, 72),
        (66, 89),
        (66, 100),
    ],
    (7, 7, 7): [
        (4, 82),
        (20, 92),
        (22, 100),
        (58, 97),
        (60, 73),
        (60, 94),
        (67, 82),
        (68, 91),
        (74, 76),
        (90, 96),
    ],
    (0, 0, 12): [
        (6, 80),
        (14, 72),
        (20, 30),
        (30, 88),
        (36, 59),
        (38, 58),
        (44, 66),
        (44, 68),
        (47, 64),
        (51, 73),
    ],
    (0, 8, 8): [
        (5, 58),
        (24, 82),
        (28, 60),
        (32, 58),
        (38, 59),
        (40, 56),
        (44, 68),
        (47, 66),
        (48, 96),
        (51, 52),
    ],
}
P = F(7, 32)
TICKET_SEED = 202612171437
REPEATS = 32


def poly(c, l, m):
    return np.array(
        [c, *l, *np.diag(m), m[0, 1] + m[1, 0], m[0, 2] + m[2, 0], m[1, 2] + m[2, 1]],
        dtype=object,
    )


@cache
def mixture(rep):
    """Rational settings probabilities and detector indices. No hidden label."""
    x = np.array([F(int(t), 16) for t in rep], dtype=object)
    z = x @ x
    target = poly(4 - z, 6 * x, 3 * np.outer(x, x) - (1 - z) * np.eye(3, dtype=object))
    cols = []
    for i, j in SUPPORT[rep]:
        a, b = (np.array([F(h, 128) for h in AXES[k]], dtype=object) for k in (i, j))
        cols.append(poly(F(1), a + b, np.outer(a, b)))
    mat = np.array(cols, dtype=object).T
    weight = panel.interval.inverse(mat) @ target
    assert min(weight) > 0 and sum(weight) == 4 - z and (mat @ weight == target).all()
    return tuple((d / 4, i, j) for d, (i, j) in zip(weight, SUPPORT[rep], strict=True))


def settings(x):
    t = np.rint(16 * np.asarray(x)).astype(int)
    assert np.max(abs(t / 16 - x)) < 1e-12
    order = np.argsort(abs(t))
    rep = tuple(abs(t[order]))

    def axis(index):
        a = np.empty(3, dtype=int)
        a[order] = AXES[index]
        return AXES.index(tuple(a * np.where(t < 0, -1, 1)))

    return [(d, axis(i), axis(j)) for d, i, j in mixture(rep)]


def accept(x, sign, ticket):
    """One accepted proposal requires two positive signs. ticket is uniform in [0,1)."""
    for weight, i, j in settings(x):
        if ticket < weight:
            left, right = sign(i), sign(j)
            return left == right == 1
        ticket -= weight
    return False


def axes():
    """Generate proper high-bit rotations with two exact words, then allow sign reversal."""
    x = path.move(0, 2) + path.move(1, 3)
    z = path.phase(2) + path.phase(3)
    low_x = (path.move(0, 1) + path.move(2, 3)) * 2
    low_z = (path.phase(1) + path.phase(3)) * 2
    low = ((), low_x, low_z, low_x + low_z)
    px = np.array([[0, 1], [1, 0]])
    pz = np.diag([1, -1])
    pauli = np.array([px, 1j * px @ pz, pz])

    def logical(seq):
        op = phase.raw(seq) @ path.BASIS
        u = path.BASIS.T @ op
        np.testing.assert_allclose(op, path.BASIS @ u, rtol=0, atol=2e-12)
        return u

    for seq, target in zip(low, [np.eye(2), px, pz, pz @ px], strict=True):
        err = logical(seq) @ np.kron(np.eye(2), target.conj().T)
        np.testing.assert_allclose(err, err[0, 0] * np.eye(4), atol=2e-12, rtol=0)
    spins = np.array([np.kron(p, np.eye(2)) for p in pauli])
    gen = []
    for seq in [x, z]:
        u = logical(seq)
        op = u.conj().T @ spins @ u
        rot = np.rint(np.einsum("aij,bji->ab", op, spins).real / 4).astype(int)
        np.testing.assert_allclose(
            op, np.einsum("ab,bij->aij", rot, spins), atol=2e-12, rtol=0
        )
        gen.append((seq, rot))
    group = {tuple(np.eye(3, dtype=int).flat): ()}
    for _ in range(8):
        for key, prog in list(group.items()):
            for seq, rot in gen:
                group.setdefault(
                    tuple((rot @ np.array(key).reshape(3, 3)).flat), prog + seq
                )
    assert len(group) == 24
    book = {}
    for b, codes in zip(BASE, WORDS, strict=True):
        seq = phase.word(codes)
        u = logical(seq)
        op = u.conj().T @ spins[2] @ u
        avg = sum(logical(t).conj().T @ op @ logical(t) for t in low) / 4
        np.testing.assert_allclose(
            avg, np.einsum("a,aij->ij", b, spins) / 128, atol=2e-12, rtol=0
        )
        for key, prog in group.items():
            for sense in [1, -1]:
                vec = tuple(sense * np.array(b) @ np.array(key).reshape(3, 3))
                book.setdefault(vec, (prog, seq, sense))
    assert sorted(book) == AXES
    return group, low, [book[a] for a in AXES]


def probabilities(nodes):
    """Evaluate every analyzer on physical preparations of all signed settings."""
    group, low, analyzers = axes()
    pilots = {}
    for raw in panel.native():
        launch = phase.raw(phase.word(raw["codes"])) @ path.prepare()
        for key, prog in group.items():
            goal = tuple(np.array(key).reshape(3, 3) @ raw["signed_sixteenths"])
            pilots.setdefault(goal, phase.raw(prog) @ launch)
    assert len(pilots) == 57
    v = np.stack([pilots[tuple(np.rint(16 * a).astype(int))] for a in nodes], axis=1)
    q = []
    costs = []
    for prog, seq, sense in analyzers:
        outcomes = []
        for flip in low:
            k = prog + flip + seq
            t = phase.raw(k) @ v
            outcomes.append(np.sum(abs(t[:4] if sense > 0 else t[4:]) ** 2, axis=0))
            costs.append(len(k))
        q.append(np.mean(outcomes, axis=0))
    np.testing.assert_allclose(
        q, (1 + np.array(AXES) @ nodes.T / 128) / 2, atol=2e-12, rtol=0
    )
    return np.array(q), max(costs)


def gate(x, prob):
    return sum(float(d) * prob[i] * prob[j] for d, i, j in settings(x))


def check():
    nodes, w, _ = panel.design()
    prob, cost = probabilities(nodes)
    extra = np.vstack(
        [np.eye(3) * 0.75, -np.eye(3) * 0.75, [0.5, 0.5, 0], [-0.5, -0.5, 0]]
    )
    queries = np.vstack([nodes, extra])
    rates = np.stack([gate(x, prob) for x in queries])
    np.testing.assert_allclose(rates @ w, float(P), atol=2e-12, rtol=0)
    accepted = rates * w / float(P)
    np.testing.assert_allclose(
        accepted, panel.transition(queries, nodes, w), atol=2e-12, rtol=0
    )
    # Full centred post-launch sum from the one-step and dipole comparisons.
    green = 28 / 27 * (accepted - w) + 28 / 45 * (queries @ nodes.T) * w
    np.testing.assert_allclose(
        green * 16 / (3 * np.pi),
        panel.probe(queries, nodes, w, panel.visit(nodes, w)),
        atol=2e-12,
        rtol=0,
    )
    # A blind proposal that resamples the station between signs.
    bad = np.stack(
        [
            sum(float(d) * (prob[i] @ w) * prob[j] for d, i, j in settings(x))
            for x in nodes
        ]
    )
    dist = np.max((abs(bad * w / (bad @ w)[:, None] - accepted[:57])).sum(axis=1) / 2)
    return prob, cost, float(dist)


def sample(rng, counts, x, prob):
    """Aggregate signs by orientation and analyzer pair. Both signs always read on a pair."""
    pairs = [*settings(x), *settings(-x)]
    weights = np.array([float(t) / 2 for t, _, _ in pairs])
    blocks = rng.multinomial(counts, np.r_[weights, max(0, 1 - weights.sum())])
    assert np.array_equal(blocks.sum(axis=-1), counts)
    total = np.zeros_like(counts)
    for k, (_, i, j) in enumerate(pairs):
        first = rng.binomial(blocks[:, :, k], prob[i, :, None])
        total += rng.binomial(first, prob[j, :, None])
        # Both signs are obtained even when the first comparison fails.
        rng.binomial(blocks[:, :, k] - first, prob[j, :, None])
    return total


def measured(prob):
    """Fresh gate tickets for the saved reversed XY activations, using stratified counts."""
    data = json.loads(Path(__file__).with_name("receipt.json").read_text())
    reg = panel.sky.registration()
    assert all(data[k] == reg[k] for k in ("manifest", "extract"))
    _, w, _ = panel.design()
    rng = np.random.default_rng(TICKET_SEED)
    out = {}
    for name in ("ray", "mixture"):
        frame = data[name]["frames"][-1]
        n = frame["trials_per_cell"]
        d = float(F(frame["gain"]))
        bank = np.array(frame["second_bank"])
        gamma = float(F(frame["normal"][0]))
        lim = min(1, d * (gamma + sqrt(gamma**2 - 1)))
        results = []
        for x in (np.zeros(3), np.array([0.5, 0.5, 0])):
            rate = (gate(x, prob) + gate(-x, prob)) / 2
            # Independent coin for the two orientations for every sign pair.
            admitted = sample(rng, REPEATS * bank, x, prob)

            def difference(b):
                return b[:, 0] - b[:, 1] + b[:, 3] - b[:, 4]

            factor = 168 * 18 / d**2
            y = (difference(admitted) / (float(P) * REPEATS) - difference(bank)) / n
            estimate = factor * w @ y
            second = (rate / float(P) - 1) ** 2 + rate * (1 - rate) / (
                REPEATS * float(P) ** 2
            )
            var = factor**2 * lim**2 * (w**2 @ second) / n
            peak = 2 * factor * max(w) * (1 / float(P) - 1) / n
            err = sqrt(2 * 26 * var) + 2 * 26 * peak / 3
            results.append((float(estimate), float(err)))
        out[name] = results
    return out


if __name__ == "__main__":
    p, cost, error = check()
    print("maximum final analyzer visits", cost, "independent-station max TV", error)
    print(measured(p))
