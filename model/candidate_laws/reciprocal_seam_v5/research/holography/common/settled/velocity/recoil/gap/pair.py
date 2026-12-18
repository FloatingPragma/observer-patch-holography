"""Freely release a negative and a vacancy. The combined word fixes every price."""

from dataclasses import dataclass
from math import prod

import numpy as np
from scipy.sparse import csr_matrix, kron

from .. import line
from . import source

SETTINGS = ((0, 0), (2, 0), (1, 0), (1, 56), (1, 112), (3, 0))


def launch(name, root=None):
    """Use the last outlet to leave a vacancy, then carry it back to site 1."""
    plan = source.plan(name)
    n = len(plan["indices"])+1
    drain = n+n//2-1
    plan["stock"][drain] = 0
    visit, = [v for v in plan["visits"] if v[:2] == [n-1, drain]]
    visit[-1] = 0
    before = len(plan["moves"])
    # Both orders on these last swaps have charge zero. Read the load
    # one left behind at the old vacancy on the right instead.
    plan["moves"].extend([plan["indices"][i], i+1, 0] for i in range(n-2, 0, -1))
    check = source.expected(plan)
    assert check["word"][:n] == [5, 0]+[4]*(n-2)
    assert [check["fields"][k] for k in plan["indices"]] == [-1-i%2 for i in range(n-1)]
    if root:
        plan["moves"][before:] = [move[:2] for move in plan["moves"][before:]]
        actual, = line.run(root, {"transfers": [plan]})
        assert actual["fields"] == check["fields"] and actual["word"] == check["word"]
        np.testing.assert_allclose(actual["weights"], check["weights"], atol=1e-13, rtol=0)
    return dict(drain=plan["homes"][drain], probability=round(prod(check["weights"]), 10),
                conditional=[round(v, 12) for v in check["weights"]])


@dataclass
class Release:
    turns: list
    charged: list
    neutral: list
    pulse: np.ndarray
    step: complex

    @property
    def n(self):
        return len(self.charged[0])

    def inputs(self):
        # The clock splitter also advances the orientation phase once.
        return np.stack([np.linalg.matrix_power(self.pulse, p)[:, 0]*[1, self.step**(w+1)]
                         for p, w in SETTINGS])

    def analysers(self, site):
        pulse, step = self.pulse, self.step
        if site % 2:
            pulse, step = pulse[::-1, ::-1], step.conjugate()
        return np.stack([np.linalg.matrix_power(pulse, p)[0]*[1, step**w] for p, w in SETTINGS])

    def evolve(self, stops):
        n = self.n
        a, b = np.eye(n, dtype=complex)[:, :2].T
        x = np.zeros((n*n, 2), dtype=complex)
        x[[1, n]] = np.eye(2)
        for t in range(1, max(stops)+1):
            for turn, left, right in zip(self.turns, self.charged, self.neutral, strict=True):
                x = turn @ x
                a, b = left @ a, right @ b
            if t in stops:
                y = x.reshape(n, n, 2)
                # Compare both orientations together at each receiving bond.
                j = np.arange(n-1)
                yield t, y, np.stack((y[j, j+1], y[j+1, j]), axis=1), a, b


def joint(charged, neutral, edges):
    """On separate edges the neutral exchange contributes only its rotation.
    On a common edge one whole swap acts on both. Drop impossible diagonals.
    """
    n = len(charged)
    step = kron(csr_matrix(charged), csr_matrix(neutral), format="lil")
    for j in range(n):
        step[j*n+j, :] = 0
    for j in edges:
        pair = [j*n+j+1, (j+1)*n+j]
        for k, row in enumerate(pair):
            step.rows[row] = list(pair)
            step.data[row] = list(charged[j+k, j:j+2])
    return step.tocsr()


def assemble(mark, charged, neutral):
    turns = [joint(c, a, [mark["order"][i] for i in group]) for c, a, group in zip(
        charged, neutral, line.sector(mark).layers, strict=True)]
    return turns


def material(name, n, mode="vacancy"):
    entry = source.entry(name, n)
    if mode == "vacancy":
        return entry, 0
    if mode == "doublet":
        return dict(entry, background=0), 4
    if mode == "balanced":
        return dict(entry, background=1, initial=[-2]*(n-1)), 2
    raise ValueError(mode)


def hardware(name, n, root=None, mode="vacancy"):
    mark, other = material(name, n, mode)
    q = source.Q
    assert q[other] == q[mark["background"]]
    vacancy = dict(mark, tag=other, initial=[0]*(n-1))
    pulse = dict(tag=5, background=other, initial=mark["initial"][:1], order=[0])
    jobs = [mark, vacancy, pulse]
    actual = list(line.collider(root, jobs)) if root else list(map(line.oph, jobs))
    charged, neutral, (split,) = actual
    f = mark["initial"][0]
    change = (f+q[other]-q[5])**2-f*f
    return Release(assemble(mark, charged, neutral), charged, neutral, split,
                   np.exp(-1j*change/108))
