"""Reconstruct pair polarization correlations from a neutral face payment."""

from itertools import product
import json
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from ..quiet_arms import PAULI
from . import timed_pair as gate, tetrahedron

GRID = list(product((0, 4, 8), repeat=2))
HELD = ((1, 2), (5, 3), (9, 7))
MIX = (
    ((1, 2, 3), (3, -1, 2)),
    ((-2, 3, 1), (1, 1, -2)),
    ((0, 0, -1), (-3, 2, 1)),
    ((1, -2, 0), (2, 0, 1)),
)
WEIGHTS = np.arange(1, 5) / 10
L = np.array([1.0, 3.0]) / 4
D = np.array([-1.0, 1.0]) / 4


def unit(x):
    return np.array(x) / np.linalg.norm(x)


def single(n, t):
    """Pull the observed tag axis through n signed turns and the final setting t."""
    q = gate.turn(1, t)[3:, 3:] @ np.linalg.matrix_power(gate.turn(5, 1)[3:, 3:], n)
    z = q.conj().T @ np.diag([-1, 1]) @ q
    return np.einsum("ij,kji->k", z, PAULI).real / 2


def feature(pair, f, report=False):
    n, m = pair
    result = np.zeros(16)
    for t in (-1, 1):
        a, b = single(n, t), single(-m, -t)
        result += (
            (t if report else 1)
            * np.r_[
                L @ f @ L,
                (D @ f @ L) * a,
                (L @ f @ D) * b,
                (D @ f @ D) * np.outer(a, b).ravel(),
            ]
            / 2
        )
    return result


def prepare(pair, rays):
    """Independent native replay. Orientation at 0 is positive, at 2 negative."""
    loads = np.ones(20, int)
    loads[0], loads[2] = 2, 0
    sim = law.ExponentialRepair(loads, *law.graph())
    sim.reserve2[:] = 6
    sim.reserve2[[0, 2, 3, 4]] = 7
    sim.hands[:] = np.eye(5)[4]
    sim.energy2 = sim.total()
    sim.check()
    weight = 1.0
    for i, (a, b) in enumerate(((0, 4), (2, 3))):
        charge = 1 - 2 * i
        ray = np.linalg.eigh(np.einsum("k,kij->ij", unit(rays[i]), PAULI))[1][:, 1]
        sim.hands[a] = gate.turn(5, charge) @ np.r_[np.zeros(3), ray]
        for _ in range(pair[i]):
            row, answers = sim.compare(event(sim, (a, b), 1 - i), Branch((0, 0)))
            assert row["outcome"] == "odd" and len(answers) == 2 and row["port"] == 5
            assert sim.load[a] == 1 + charge
        row, answers = sim.compare(event(sim, (a, b), i), Branch((0, 0, 0, 4)))
        assert row["outcome"] == "odd" and sim.load[b] == 1 + charge
        assert answers[-1]["answer"] == 4 and row["port"] == 5
        weight *= answers[-1]["probabilities"][4]
    assert np.all(sim.reserve2 == 6)
    return sim, weight


def receipt(trial, answers, kind="reserve", choice=0):
    """Score the face payment at home 1. Hide the outcome of the prior 3→8 offer."""
    from copy import deepcopy

    assert list(trial.reserve2[[3, 8]]) == [7, 6]
    total = 0.0
    for tag, partner in product((0, 3, 4), repeat=2):
        mass = answers[-2]["probabilities"][tag] * answers[-1]["probabilities"][partner]
        for bits in product((0, 1), repeat=2):
            active = deepcopy(trial)
            active.hands[3] = law.basis(3)[:, tag]
            active.hands[4] = law.basis(4)[:, partner]
            row, read = active.compare(
                event(active, (3, 8), choice, kind), Branch(bits)
            )
            w = np.prod(
                [a["probabilities"][b] for a, b in zip(read, bits, strict=True)]
            )
            if row["outcome"] == "transferred":
                assert not any(bits) and active.reserve2[8] == 7
            paid, meters = active.compare(
                law.Opportunity("face", 0, 1), Branch((0,) * 5)
            )
            assert paid["outcome"] == "released" and active.reserve2[1] == 8
            total += mass * w * np.prod([r["probabilities"][0] for r in meters])
    return total


def extra(quiet=False):
    shared = sum(
        w for op, w in gate.SLOTS.items() if {3, 4} <= set(gate.GRAPH.actors(op))
    )
    touch = sum(
        w for op, w in gate.SLOTS.items() if {3, 4}.intersection(gate.GRAPH.actors(op))
    )
    assert (shared, touch) == (80, 250)
    assert (
        sum(w for op, w in gate.SLOTS.items() if op.kind == "face" and op.index == 0)
        == 25
    )
    rates = np.exp((np.array([0.0, law.GAMMA]) - 3.5) / 16)
    p = np.exp((law.GAMMA - 3) / 16)
    if quiet:
        u = rates.copy()
        mix = 1 - abs(gate.turn(0, 1)[0, 0]) ** 2
        u[0] += p * rates[0] ** 2 * mix * np.expm1(1 / 16)
        return np.outer(u, rates) * p**3
    return np.outer(rates * (1 + rates * p * np.expm1(1 / 32)), rates) * p**3


def measurements(pair, rays, responses):
    from copy import deepcopy

    sim, weight = prepare(pair, rays)
    values = []
    for choice in (0, 1):
        trial = deepcopy(sim)
        op = event(trial, (3, 4), choice)
        row, answers = trial.compare(op, Branch((0, 0)))
        assert row["outcome"] == "strict" and row["port"] == 1
        assert np.flatnonzero(abs(trial.cycles.T @ trial.electric) > 2).tolist() == [0]
        assert np.all(trial.load == 1)
        axes = []
        for reader in answers[-2:]:
            p = reader["probabilities"][4]
            tetrahedron.check(sum(reader["probabilities"][1:3]), 0)
            axes.append(np.array([0.5 * (1 - p), 0.5 * (1 + p)]))
        # Given the upper launch the work filter is scalar. The two sharp
        # marginals factor. Erase their results in the continuation.
        cells = [axes[0] @ f @ axes[1] for f in responses]
        if pair == (0, 0):
            cells.append(receipt(trial, answers))
            tetrahedron.check(cells[-1], axes[0] @ extra() @ axes[1])
            cells.append(np.mean([receipt(trial, answers, "load", k) for k in (0, 1)]))
            tetrahedron.check(cells[-1], axes[0] @ extra(True) @ axes[1])
        else:
            cells.extend((0.0, 0.0))
        values.append(cells)
    return np.r_[np.mean(values, axis=0), (values[0][0] - values[1][0]) / 2], weight


def native(pairs, responses):
    outputs = []
    post = []
    for pair in pairs:
        samples, fractions = zip(
            *(measurements(pair, rays, responses) for rays in MIX), strict=True
        )
        tetrahedron.check(fractions, fractions[0])
        outputs.append(WEIGHTS @ np.array(samples))
        post.append(fractions[0])
    return np.array(outputs), min(post)


def target():
    """Withheld during decoding. The 15 polarization moments of the mixture."""
    x, y = np.array([[unit(a), unit(b)] for a, b in MIX]).transpose(1, 0, 2)
    return np.r_[
        WEIGHTS @ x, WEIGHTS @ y, np.einsum("k,ki,kj->ij", WEIGHTS, x, y).ravel()
    ]


def design(fs, report=False):
    rows = [feature(pair, f) for pair in GRID for f in fs[:2]]
    rows.append(feature((0, 0), fs[0] if report else extra(True), report))
    return np.array(rows)


def decode(fs, observed, report=False):
    rows = design(fs, report)
    a = rows[:, 1:]
    lhs = np.linalg.pinv(a)
    err = np.linalg.norm(lhs @ a - np.eye(15), np.inf)
    gain = np.linalg.norm(lhs, np.inf)
    y = np.r_[observed[:, :2].ravel(), observed[0, 5 if report else 4]]
    estimate = lhs @ (y - rows[:, 0])
    return estimate, gain, err


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    fs = [gate.solve(k)[0] for k in ("first", "ticks", "race")]
    controls = np.array([[L @ f @ D, D @ f @ D] for f in fs[:2]])
    trial, weight = native(GRID, fs)
    estimate, gain, err = decode(fs, trial)
    true = target()
    tetrahedron.check(estimate, true)
    tetrahedron.check(decode(fs, trial, True)[0], true)
    tetrahedron.check(feature((0, 0), extra()) @ np.r_[1, estimate], trial[0, 3])
    # Exchanging opposite marginal biases along axis 5 leaves all 18
    # timing means invariant. A prior offer to 8 separates them.
    g = (1 - np.sqrt(5)) / 2
    axis = unit([g, 0, 1])
    invisible = np.r_[axis, -axis, np.zeros(9)]
    plan = design(fs)[:, 1:]
    tetrahedron.check(plan[:-1] @ invisible, 0)
    lift = abs(plan[-1] @ invisible)
    assert lift > 4e-4
    predicted = []
    shuffled = []
    mixed = np.r_[true[:6], np.outer(true[:3], true[3:6]).ravel()]
    for pair in HELD:
        features = np.array([feature(pair, f) for f in fs])
        predicted.append(features @ np.r_[1, estimate])
        shuffled.append(features @ np.r_[1, mixed])
    observed, other = native(HELD, fs)
    tetrahedron.check(predicted, observed[:, :3])
    return dict(
        det=float(np.linalg.det(controls)),
        min_fraction=float(min(weight, other)),
        gains=float(gain),
        residual=float(err),
        lift=float(lift),
        extra=float(trial[0, 3]),
        quiet=float(trial[0, 4]),
        singular=np.linalg.svd(plan[:-1], compute_uv=False).tolist(),
        full_min=float(np.linalg.svd(plan, compute_uv=False)[-1]),
        reconstructed=estimate.tolist(),
        error=float(np.max(abs(estimate - true))),
        held=np.array(predicted).tolist(),
        shuffled=np.array(shuffled).tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
