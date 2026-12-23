"""Audit only the deliveries. Forecast the compound word by an independent trace calculation."""

from argparse import ArgumentParser
import json
from hashlib import sha256
from math import fsum, log, sqrt
from pathlib import Path

import numpy as np

from ..return_vote.law import vertices
from . import memory, read


def chart():
    u = np.array(vertices, dtype=float)
    u[np.abs(u) == 2] *= (1 + sqrt(5)) / 4
    return u / np.linalg.norm(u, axis=1, keepdims=True)


def matrices():
    directions = chart()
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2

    def answers(axis):
        a, b = ((np.eye(2) + s * pauli[axis]) / 2 for s in (1, -1))
        first, last = np.kron(a, a), np.kron(b, b)
        return np.array([first, last, sym - first - last])

    x, y = answers(0), answers(1)
    p = (np.eye(2) + np.einsum("ai,ijk->ajk", directions, pauli)) / 2
    inputs = np.array([[sym @ np.kron(a, b) @ sym for b in p] for a in p])
    inputs /= np.trace(inputs, axis1=-2, axis2=-1)[:, :, None, None]
    plane = y[0] + y[1]
    result = {}
    for arm in memory.ARMS[1:]:
        kept = plane @ inputs @ plane
        if arm.endswith("reset"):
            kept = sum(t @ inputs @ t for t in y[:2])
        branch = np.stack([kept, y[2] @ inputs @ y[2]], axis=2)
        table = np.einsum(
            "abrij,kji->abrk", branch, y if arm.startswith("repeat") else x
        )
        if abs(table.imag).max() > 1e-12 or table.real.min() < -1e-12:
            raise ValueError("invalid joint forecast")
        prob = table.real
        prob[abs(prob) < 1e-13] = 0
        np.testing.assert_allclose(prob.sum(axis=(2, 3)), 1, rtol=0, atol=1e-13)
        result[arm] = prob
    return result


def compare(counts, p, q):
    hits = counts > 0
    if np.any(hits & (p == 0)):
        raise ValueError("excluded outcome")
    subset = hits & (q > 0)
    zeros = int(counts[q == 0].sum())
    score = fsum(counts[subset] * np.log(p[subset] / q[subset]))
    return dict(
        rival_zeros=zeros,
        finite_log_terms=score,
        threshold_met=bool(zeros or score >= log(1000)),
    )


def grade(root):
    trials = {key: np.zeros((12, 12, 2, 3), dtype=int) for key in memory.ARMS[1:]}
    for rows in read.preparations(root, memory.SEEDS, memory.ARMS):
        first = {}
        for arm, corner, u, v, (k, s) in rows:
            if arm == "ordinary":
                continue
            if first.setdefault(corner, s) != s:
                raise ValueError("first bit changed")
            if arm.startswith("repeat") and (k == 2) != (s < 0):
                raise ValueError("repeat failed")
            trials[arm][u, v, int(s < 0), k] += 1
    predictions = matrices()
    counts = trials["cross"].sum(axis=(2, 3))
    if counts.sum() != len(memory.SEEDS) * 12:
        raise ValueError("lost measurement")
    certain = np.all(chart()[:, None, :] * [-1, 1, -1] == chart()[None, :, :], axis=2)
    if certain.sum() != 12:
        raise ValueError("wrong axis")
    result = dict(
        manifest=sha256((root / "manifest.json").read_bytes()).hexdigest(),
        seeds=len(memory.SEEDS),
        trials=int(counts.sum()),
        missing=np.argwhere(counts == 0).tolist(),
        count_range=[int(counts.min()), int(counts.max())],
        certain=int(counts[certain].sum()),
    )
    for arm, n in trials.items():
        p = predictions[arm]
        if (n[p == 0] > 0).any():
            raise ValueError("impossible answer")
        np.testing.assert_array_equal(n.sum(axis=(2, 3)), counts)
        answer = dict(
            outcomes=n.sum(axis=(0, 1)).tolist(),
            certain=n[certain].sum(axis=0).tolist(),
        )
        if arm.startswith("cross"):
            other = predictions["cross" if arm.endswith("reset") else "cross_reset"]
            answer.update(
                all_test=compare(n, p, other),
                certain_test=compare(n[certain], p[certain], other[certain]),
            )
        result[arm] = answer
    return result


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(json.dumps(grade(opt.root), indent=2, allow_nan=False))
