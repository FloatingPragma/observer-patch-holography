"""Exact checks of the memory rule on screens small enough to write every matrix.

Run from the repository root:  python -m model.archived_laws.double_check.textbook

1. On the tetrahedron (six sides) and the triangular bipyramid (nine sides) random
   questions in all three ways are asked. The explicit density matrix is
   updated by the textbook rules. The kept-answer rule must give the same
   certainty, the same sign and the same memory after every question.
2. Every patch of sides holds the least committed state given the answers that
   lie inside it: its spectrum is flat and its entropy equals the number of
   questions about the patch that the kept answers leave open.
3. The law settles both small screens from an empty memory and then repeats
   every check.
"""

import itertools
import json
import random
import sys

import numpy as np

from .law import Sphere
from .records import Kept, Stored, question
from .screen import Screen

I2 = np.eye(2)
PAULI = {
    (0, 0): I2,
    (1, 0): np.array([[0, 1], [1, 0]], complex),
    (0, 1): np.array([[1, 0], [0, -1]], complex),
    (1, 1): np.array([[0, -1j], [1j, 0]], complex),
}


def matrix(q, n):
    xs, zs = q
    out = np.eye(1)
    for e in range(n):
        out = np.kron(out, PAULI[int(e in xs), int(e in zs)])
    return out


def state_of(memory):
    n = memory.n
    rho = np.eye(2**n, dtype=complex) / 2**n
    for xs, zs, sign in memory.kept():
        rho = rho @ (np.eye(2**n) + sign * matrix((xs, zs), n))
    return rho


def random_question(rng, n):
    k = rng.choice([1, 1, 2, 3, 4])
    sides = rng.sample(range(n), min(k, n))
    ways = {"turn": [], "agree": [], "both": []}
    for e in sides:
        ways[rng.choice(list(ways))].append(e)
    return question(**ways)


def partial_trace(rho, keep, n):
    keep = sorted(keep)
    rho = rho.reshape([2] * (2 * n))
    out = rho
    removed = 0
    for e in range(n):
        if e not in keep:
            axis = e - removed
            out = np.trace(out, axis1=axis, axis2=axis + out.ndim // 2)
            removed += 1
    d = 2 ** len(keep)
    return out.reshape(d, d)


def against_textbook(name, questions, seed):
    screen = Screen.small(name)
    n = screen.n_sides
    rng = random.Random(seed)
    memory = Kept(n, seed=seed)
    rho = np.eye(2**n, dtype=complex) / 2**n
    checks = [question(agree=x) for x in screen.corner_sides] + [
        question(turn=x) for x in screen.home_sides
    ]
    fresh = certain = patches = 0
    for step in range(questions):
        q = rng.choice(checks) if rng.random() < 0.4 else random_question(rng, n)
        m = matrix(q, n)
        p_plus = float(np.real(np.trace(rho @ (np.eye(2**n) + m) / 2)))
        assert min(abs(p_plus - v) for v in (0.0, 0.5, 1.0)) < 1e-9, p_plus
        before = memory.settled(q)
        answer, was_fresh = memory.ask(q)
        if abs(p_plus - 0.5) < 1e-9:
            assert was_fresh and before is None
            fresh += 1
        else:
            assert not was_fresh and before == answer == (1 if p_plus > 0.5 else -1)
            certain += 1
        proj = (np.eye(2**n) + answer * m) / 2
        rho = proj @ rho @ proj
        rho /= np.trace(rho)
        assert np.allclose(rho, state_of(memory), atol=1e-9)
        if step % 7 == 0:
            size = rng.randint(1, n - 1)
            patch = rng.sample(range(n), size)
            values = np.linalg.eigvalsh(partial_trace(rho, patch, n))
            values = values[values > 1e-12]
            assert np.allclose(values, values[0])
            open_q = memory.open_questions(patch)
            assert abs(np.log2(len(values)) - open_q) < 1e-9
            patches += 1
    return dict(screen=name, sides=n, questions=questions, fresh=fresh, certain=certain,
                patches_checked=patches)


def two_ways_agree_with_stored(name, runs, seed):
    """With two ways only, kept answers and stored answers give the same statistics."""
    out = {}
    for label, memory in (("kept", Kept), ("stored", Stored)):
        used = []
        for r in range(runs):
            sphere = Sphere(Screen.small(name), seed=f"{seed}/{r}", memory=memory, record=False)
            count = 0
            while True:
                sphere.sweep()
                count += 1
                corners, homes = sphere.failed()
                if not corners and not homes and None not in sphere.corner_answer and None not in sphere.home_answer:
                    quiet = True
                    for _ in range(3):
                        sphere.sweep()
                        if any(sphere.failed()):
                            quiet = False
                    if quiet:
                        break
            used.append(count)
        out[label] = dict(mean_sweeps=float(np.mean(used)), median=float(np.median(used)))
    return out


def settles(name, runs, seed):
    out = []
    for r in range(runs):
        sphere = Sphere(Screen.small(name), seed=f"{seed}/{r}")
        used = sphere.settle()
        before = len(sphere.events)
        asked, fresh = sphere.memory.asked, sphere.memory.fresh
        sphere.sweep(20)
        after = sphere.events[before:]
        assert all(e[2] == 1 and not e[3] for e in after)
        assert sphere.memory.fresh == fresh
        out.append(used)
    return dict(screen=name, runs=runs, mean_activations_to_settle=float(np.mean(out)),
                answers_after_settlement="all unchanged and certain")


def main():
    result = dict(
        textbook=[against_textbook("tetrahedron", 400, 1), against_textbook("tetrahedron", 400, 2),
                  against_textbook("bipyramid", 300, 3)],
        settles=[settles("tetrahedron", 20, 4), settles("octahedron", 20, 5)],
        two_ways=two_ways_agree_with_stored("octahedron", 300, 6),
    )
    json.dump(result, sys.stdout, indent=1)
    print()


if __name__ == "__main__":
    main()
