"""Optional search for input multipliers. The replay uses no optimizer."""

import tempfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.optimize import linprog

from ..support import Meter, adjacency, regroup_index, sharp_words, source
from .pairs import Calendar, cases, compile_check, second, separated


def propose(lower=6.55):
    """Add cuts for a violating positive direction of A minus input prices."""
    data, g = source()
    m = Meter(g)
    with tempfile.TemporaryDirectory() as root:
        executable = Path(root) / "match"
        compile_check(executable)
        _, buf = second(
            executable, cases(g, m, data["positive"], Calendar(g, m), (None,))
        )
    words = list(sharp_words(1))
    maps = regroup_index(words)
    graph = np.zeros((81, 81))
    for j, ks in enumerate(adjacency(words)):
        graph[j, list(ks)] = 1
    tests = []
    for _, qs in separated(g, buf):
        if 5 + len(qs) / 27 <= lower:
            continue
        ix = defaultdict(dict)
        for q, v in qs.items():
            for k, z in maps[q]:
                ix[k][z] = v
        for h in ix.values():
            if 5 + len(h) / 27 <= lower:
                continue
            mat = graph[np.ix_(list(h), list(h))]
            if np.linalg.eigvalsh(mat)[-1] <= lower:
                continue
            inv = [[i for i in range(81) if (mask >> i) & 1] for mask in h.values()]
            tests.append((inv, mat))
    costs = np.full(81, 7.0)
    A = []
    B = []
    for _ in range(300):
        worst = 0
        for inv, mat in tests:
            mins = np.array([min(s, key=costs.__getitem__) for s in inv])
            eig, w = np.linalg.eigh(mat - np.diag(costs[mins]))
            worst = max(worst, eig[-1])
            if eig[-1] < 1e-6:
                continue
            z = w[:, -1]
            c = np.bincount(mins, weights=z * z, minlength=81)
            A.append(-c)
            B.append(-z @ mat @ z)
        if costs.mean() + worst < 6.909:
            return np.ceil((costs + worst) * 1000).astype(int).tolist()
        res = linprog(np.ones(81), A, B, bounds=(lower, 9.0))
        if not res.success:
            break
        costs = res.x
    raise ValueError("No trial within the search budget")


if __name__ == "__main__":
    print(propose())
