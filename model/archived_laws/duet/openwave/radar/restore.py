"""Positive native words with bounded distortion on Duet's full hand."""

import json
from pathlib import Path

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from ... import candidate as law
from ...quantum.instrument import Branch, event
from .. import central, current
from ..flight.certificate import adj, geometric

WORDS = Path(__file__).with_name("restore_words.json")


def letters():
    """Triplet maps normalized to unit absolute determinant, and doublet log gains."""
    _, _, turns, (ground, raised, _) = geometric()
    gamma = (3 + arb(5).sqrt()) / 2
    maps, gains = {}, {}
    for mark in "RW":

        def amplitude(g):
            x = (arb(7) / 2 - g) / 16
            return acb(-x / 2, x).exp() if mark == "R" else acb((1 - (-x).exp()).sqrt())

        a, b, d = (amplitude(g) for g in (0, 1, gamma))
        scale = ((abs(a).log() + 2 * abs(b).log()) / 3).exp()
        maps[mark] = (ground * a + raised * b) * (1 / scale)
        gains[mark] = (abs(d) / scale).log()
    # Work in three Cartesian coordinates. The auxiliary fourth row is discarded.
    for port, (negative, _) in turns.items():
        maps[str(port)] = negative * maps["R"]
    triplet = {
        letter: acb_mat([[op[i, j] for j in range(3)] for i in range(3)])
        for letter, op in maps.items()
    }
    assert gains["R"] > 0 > gains["W"]
    u = arb(1) / 32
    v = (((1 - (-arb(7) / 32).exp()) / (1 - (-arb(5) / 32).exp())).log()) / 2
    # With just the axial port these positive increments cannot cancel.
    assert 3 * u - gains["R"] > arb(".032") and -3 * v - gains["W"] > arb(".032")
    return triplet, gains


def coordinates(word, maps):
    """Trace excess and eight Hilbert-Schmidt coordinates after centering."""
    product = maps[word[0]]
    for letter in word[1:]:
        product = maps[letter] * product
    assert abs(abs(product.det()) - 1) < arb("1e-35")
    E = adj(product) * product
    a, b, c = (E[i, i].real for i in range(3))
    mean = (a + b + c) / 3
    excess = mean - 1
    assert arb(".0025") < excess < arb(".035")
    coords = [(a - b) / arb(2).sqrt(), (a + b - 2 * c) / arb(6).sqrt()]
    for i, j in [(0, 1), (1, 2), (2, 0)]:
        coords.extend([x * arb(2).sqrt() for x in (E[i, j].real, E[i, j].imag)])
    return excess, [v / excess for v in coords]


def check_bank(lines, ready, maps, gains):
    """Solve eight simultaneous equations along each signed coordinate axis."""
    assert len(lines) == 16
    words = sorted(set(" ".join(lines).split()))
    assert all(len(w) == ready + 3 and w.count("W") == 3 for w in words)
    measured = {w: coordinates(w, maps) for w in words}
    radii = []
    for index, line in enumerate(lines):
        cols = [measured[w][1] for w in line.split()]
        assert len(cols) == 8
        axis, sense = divmod(index, 2)
        rhs = arb_mat([[(1 - 2 * sense) * int(i == axis)] for i in range(8)])
        system = arb_mat(cols).transpose()
        assert abs(system.det()) > 0
        x = system.solve(rhs)
        assert all(x[i, 0] > 0 for i in range(8))
        radius = 1 / sum(x[i, 0] for i in range(8))
        assert radius > 9
        radii.append(float(radius))
    shift = ready * gains["R"] + 3 * gains["W"]
    assert 0 < (1 if ready == 27 else -1) * shift < arb(".056")
    excess = [float(e) for e, _ in measured.values()]
    return dict(
        ready=ready,
        waits=3,
        words=len(words),
        min_radius=min(radii),
        min_excess=min(excess),
        max_excess=max(excess),
        log_gain=float(shift),
    )


def native_maps(maps):
    """Compare each normalized Cartesian restriction with the implemented pulse."""
    graph = law.graph()
    sim = central.opening(graph)
    assert sim.reserve2[0] == 7 and law.BETA == 1 / 16
    _, (ready, wait) = sim.readiness_amplitudes(sim.store_levels(0))
    steps = {"R": np.diag(ready), "W": np.diag(wait)}
    for port in current.PEER:
        steps[str(port)] = law.pulse(port, -np.pi / 6) @ steps["R"]
    for key, step in steps.items():
        t = (law.FRAME @ step @ law.FRAME.conj().T)[:3, :3]
        t /= abs(np.linalg.det(t)) ** (1 / 3)
        exact = np.array(
            [[complex(maps[key][i, j]) for j in range(3)] for i in range(3)]
        )
        np.testing.assert_allclose(t, exact, rtol=0, atol=1e-13)
        d = step[3:, 3:]
        np.testing.assert_allclose(
            d.conj().T @ d, np.eye(2) * abs(np.linalg.det(d)), rtol=0, atol=1e-13
        )
    return graph, steps


def replay(word, graph, steps):
    """One long word per bank on the native opening. Then measure the hand at 1."""
    sim = central.opening(graph)
    vector = sim.hands[0].copy()
    probability = 1.0
    for c in word:
        k = int(c) if c.isdigit() else 1
        mask = (int(c == "W"), int(c == "R"))
        rec, ans = sim.compare(event(sim, (0, current.PEER[k]), 0), Branch(mask))
        assert rec["before"] == rec["after"] and len(ans) == 2
        assert rec["outcome"] == ("odd" if c.isdigit() else "waiting")
        if c.isdigit():
            assert rec["port"] == k
        probability *= ans[0]["probabilities"][mask[0]]
        vector = steps[c] @ vector
    assert abs(np.vdot(vector, vector).real / probability - 1) < 1e-12
    rec, _ = sim.compare(event(sim, (1, 2), 1), Branch((0, 0)))
    assert rec["outcome"] == "odd"
    rec, ans = sim.compare(event(sim, (0, 1), 0), Branch((0, 0, 1, 1)))
    assert rec["outcome"] == "strict" and ans[-1]["home"] == 1
    v = steps["1"] @ vector
    v[3:] *= -1
    weights = current.PHASE_WEIGHT * abs(law.basis(1).conj().T @ v) ** 2
    measured = ans[-1]["probabilities"]
    np.testing.assert_allclose(weights / weights.sum(), measured, rtol=0, atol=1e-12)
    return dict(word=word, phase_zero=float(measured[0]))


def completion():
    """Test the conditional twelve-setting dictionary and its order-two relations."""
    p = law.ports
    report = p._algebra()
    assert report["inner_rotations"] == 60
    # Work in the original port basis, with rotations carried as five-level lifts.
    generators = [
        p.pulse(j, -2 * np.pi / 5) @ p.pulse(i, 2 * np.pi / 5)
        for i, j in enumerate(p.OPPOSITE)
    ]
    identity = tuple(range(12))
    reps = {identity: p.IDENTITY}
    todo = [identity]
    while todo:
        first = todo.pop()
        for g in generators:
            u = g @ reps[first]
            h = u @ p.H @ u.conj().T
            perm = tuple(np.linalg.norm(h[:, None] - p.H, axis=(-1, -2)).argmin(axis=1))
            if perm not in reps:
                np.testing.assert_allclose(h, p.H[list(perm)], atol=1e-12, rtol=0)
                reps[perm] = u
                todo.append(perm)
    assert len(reps) == 60

    def compose(a, b):
        return tuple(a[j] for j in b)

    halves = [a for a in reps if a != identity and compose(a, a) == identity]
    assert len(halves) == 15
    conjugates = {tuple(np.array(g)[list(halves[0])][np.argsort(g)]) for g in reps}
    assert conjugates == set(halves)
    generated = {identity}
    todo = [identity]
    while todo:
        a = todo.pop()
        for b in halves:
            v = compose(a, b)
            if v not in generated:
                generated.add(v)
                todo.append(v)
    assert generated == set(reps)
    count = 0
    for a in halves:
        for b in halves:
            if a != b and compose(a, b) == compose(b, a):
                x, y = reps[a], reps[b]
                comm = x @ y @ x.conj().T @ y.conj().T
                np.testing.assert_allclose(
                    comm, np.diag([1, 1, 1, -1, -1]), atol=1e-12, rtol=0
                )
                count += 1
    assert count == 30
    return dict(turns=len(reps), half_turns=len(halves), ordered_pairs=count)


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    banks = json.loads(WORDS.read_text())
    with ctx.workprec(192):
        maps, gains = letters()
        reports = [
            check_bank(lines, n, maps, gains)
            for lines, n in zip(banks, (26, 27), strict=True)
        ]
        graph, steps = native_maps(maps)
    examples = [replay(lines[0].split()[0], graph, steps) for lines in banks]
    return dict(banks=reports, native=examples, completion=completion())


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
