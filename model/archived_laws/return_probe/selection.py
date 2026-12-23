"""Evaluate the selection theorem on the twelve observed frequencies and matched trials."""

import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..return_vote import law, run
from . import hardware, memory, read, sequential


def tables():
    """Input and joint forecasts. The live instrument never sees these tables."""
    directions = sequential.chart()
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
    sym = (np.eye(4) + np.eye(4)[[0, 2, 1, 3]]) / 2
    p = (np.eye(2) + np.einsum("ai,ijk->ajk", directions, pauli)) / 2
    atoms = np.array([np.kron(a, a) / 4 for a in p])
    north, south = [(np.eye(2) + s * pauli[1]) / 2 for s in (1, -1)]
    a, b = np.kron(north, north), np.kron(south, south)
    plane = a + b
    middle = sym - plane
    inputs = np.array([sym @ np.kron(i, j) @ sym for i in p for j in p])
    inputs /= np.trace(inputs, axis1=1, axis2=2)[:, None, None]

    def reader(states):
        prob = np.einsum("...ij,kji->...k", states, atoms)
        assert np.max(abs(prob.imag)) < 1e-13 and prob.real.min() > -1e-13
        results = prob.real
        results[abs(results) < 1e-13] = 0
        return results

    kept = plane @ inputs @ plane
    other = middle @ inputs @ middle
    reset = a @ inputs @ a + b @ inputs @ b
    return (
        reader(inputs),
        reader(np.stack([kept, other], axis=1)),
        reader(np.stack([reset, other], axis=1)),
    )


def mixture_test():
    before, kept, reset = tables()
    weight = kept[:, 0].sum(axis=1)
    certain = weight > 1 - 1e-12
    assert certain.sum() == 12
    assert np.linalg.matrix_rank(before, tol=1e-12) == 9
    assert np.linalg.matrix_rank(before[certain], tol=1e-12) == 4
    np.testing.assert_allclose(before[certain], kept[certain, 0], atol=1e-14)
    # This false instrument passes trace, positivity and all certain cases.
    false = kept.copy()
    false[~certain, 0] = (
        weight[~certain, None] * (1 + sequential.chart()[:, 1] ** 2) / 16
    )
    np.testing.assert_allclose(false.sum(axis=2), kept.sum(axis=2), atol=1e-14)
    np.testing.assert_array_equal(false[certain], kept[certain])
    # Projection onto the identifiable columns yields every linear mixture test.
    projection = before @ np.linalg.pinv(before, rcond=1e-12)
    residual = lambda p: p - projection @ p
    assert np.max(abs(residual(kept[:, 0]))) < 1e-13
    assert np.max(abs(residual(reset[:, 0]))) < 1e-13
    bad = residual(false[:, 0])
    _, direction = np.unravel_index(abs(bad).argmax(), bad.shape)
    coeff = bad[:, direction]
    positive = np.maximum(coeff, 0)
    negative = np.maximum(-coeff, 0)
    one = positive / positive.sum()
    two = negative / negative.sum()
    np.testing.assert_allclose(one @ before, two @ before, atol=1e-13, rtol=0)
    violation = (one - two) @ false[:, 0, direction]
    return float(violation)


def trial_book(root, seed, arm, receipt, plans, code):
    raw = gzip.decompress((root / arm / f"{seed}.json.gz").read_bytes())
    if sha256(raw).hexdigest() != receipt[arm]:
        raise ValueError("unrecognized report")
    return read.recover(json.loads(raw), plans, code)


def grade(root):
    _, desk = law.issue(next(run.screens()))
    plans = hardware.layout(desk)
    raw = (root / "manifest.json").read_bytes()
    receipt = json.loads(raw)
    if set(receipt) != {str(i) for i in memory.FRESH}:
        raise ValueError("incomplete sample")
    code = run.calibration()
    n = np.zeros((2, 144, 2, 12), dtype=int)
    for seed in memory.FRESH:
        arms = [
            trial_book(root, seed, arm, receipt[str(seed)], plans, code)
            for arm in memory.FOLLOW
        ]
        for corner, (_, left, _, right) in plans.items():
            first, second, (_, bit) = arms[0][corner]
            u, v = read.direction(second[left]), read.direction(second[right])
            for i in range(2):
                start, ends, (q, s) = arms[i][corner]
                if (start, ends) != (first, second) or s != bit:
                    raise ValueError("different earlier reports")
                if arms[i + 2][corner][2] != (q, s):
                    raise ValueError("public answer disagrees with witness")
                n[i, 12 * u + v, int(s < 0), q] += 1
    _, a, b = tables()
    certain = a[:, 0].sum(axis=1) > 1 - 1e-12
    counts = n[0].sum(axis=(1, 2))
    if counts.sum() != len(memory.FRESH) * 12:
        raise ValueError("incomplete trials")
    return dict(
        manifest=sha256(raw).hexdigest(),
        seeds=len(memory.FRESH),
        trials=int(counts.sum()),
        certain=int(counts[certain].sum()),
        missing=np.argwhere(counts == 0).flatten().tolist(),
        count_range=[int(counts.min()), int(counts.max())],
        balance=sequential.compare(n[0], a, b),
        reset=sequential.compare(n[1], b, a),
        balance_certain=sequential.compare(n[0][certain], a[certain], b[certain]),
        reset_certain=sequential.compare(n[1][certain], b[certain], a[certain]),
        false_rule_gap=mixture_test(),
    )


if __name__ == "__main__":
    from argparse import ArgumentParser

    cli = ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    opt = cli.parse_args()
    print(json.dumps(grade(opt.root), indent=2, allow_nan=False))
