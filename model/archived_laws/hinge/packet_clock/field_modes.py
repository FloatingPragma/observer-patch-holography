"""Recover the exceptional sector from even return sums and check its dimension."""

from collections import Counter
from hashlib import sha256
import json

from flint import fmpz_mat
import numpy as np
from scipy import sparse as sp

from .. import law
from ..run import targets
from ..screen import Screen
from .propagation import release, toggle


def read_column(x, y, h):
    """Align the changed frame, then use just the emitter's second echo for scale."""
    delta = x - y
    delta[:, h] = x[:, h] + y[:, h]
    scale = int(delta[0, h])
    if not scale or np.any((3 * delta) % scale):
        raise ValueError("Invalid return calibration")
    return 3 * delta // scale


def survey(s, seed, rule, reverse):
    digest = sha256()
    target = targets(s, rule)
    opening = law.opening(s, seed)
    rank = np.arange(s.n_corners)[::-1] if reverse else None

    def execute(op):
        arrivals = release(s, op, target, reverse, 4, digest)
        signs, _, counts = law.settle(
            s, op, target, root=7 if reverse else 0, rank=rank
        )
        state = law.start(s, counts.astype(object))
        for row in arrivals:
            state = law.step(s, signs, state)
            assert np.array_equal(state, row)
        return arrivals

    before = execute(opening)
    x = before[1::2].sum(axis=2)
    responses = np.empty((2, s.n_homes, s.n_homes), dtype=np.int64)
    for h in range(s.n_homes):
        after = execute(toggle(s, opening, h, range(3)))
        y = after[1::2].sum(axis=2)
        responses[:, :, h] = read_column(x, y, h)
    return responses, before[0], digest.hexdigest()


def exact_divide(x, d):
    x = x.tocsr()
    x.eliminate_zeros()
    if np.any(x.data % d):
        raise ValueError("Nonintegral field response")
    x.data //= d
    return x


def recover(responses):
    D, F = map(sp.csr_matrix, responses)
    I = sp.eye(D.shape[0], format="csr", dtype=np.int64)
    B = exact_divide(D - 3 * I, 2)
    C = exact_divide(F - 12 * D + 51 * I, 8)
    if (C - B @ B + 6 * I).nnz or (B - B.T).nnz:
        raise ValueError("Inconsistent two- and four-step responses")
    degree = np.diff(C.indptr)
    selected = np.flatnonzero(degree == 12)
    count, labels = sp.csgraph.connected_components(C[selected][:, selected])
    groups = [selected[labels == i] for i in range(count)]
    return B, groups, {str(k): int(v) for k, v in sorted(Counter(degree).items())}


def pair(B, ids):
    """Take a positive signing along the observed two-step star."""
    block = B[ids][:, ids].toarray()
    order = [0]
    frame = [1]
    while len(order) < 5:
        i = order[-1]
        j = next(j for j in range(5) if j not in order and block[i, j])
        order.append(j)
        frame.append(frame[-1] * block[i, j])
    cycle = np.roll(np.eye(5, dtype=int), 1, axis=0)
    assert np.array_equal(
        block[np.ix_(order, order)] * np.outer(frame, frame), cycle + cycle.T
    )
    signs = np.array([1, -1, 1, -1, 0])
    return ids[order], np.array(frame)[:, None] * np.column_stack(
        (signs, np.roll(signs, 1))
    )


def bound(B, groups, level):
    assert len(groups) == 12 and all(len(g) == 5 for g in groups)
    v = np.zeros((B.shape[0], 24), dtype=np.int64)
    for i, ids in enumerate(groups):
        indices, local = pair(B, ids)
        v[indices, 2 * i : 2 * i + 2] = local
    b = B @ v
    bb = B @ b
    if level == 2:
        w = -27 * v + 36 * b + 12 * bb - 8 * (B @ bb)
    else:
        w = 4 * bb - 6 * b - 9 * v
    # Bound before fixed-width matrix products, including the small-level polynomial.
    assert abs(B.data).max() == 1 and abs(B).sum(axis=1).max() <= 6
    assert abs(w).max() <= 2403 and len(w) <= 1280
    gram = w.T @ w
    defect = w.T @ (3 * w + B @ w)
    if level == 2:
        # Positive leading principal minors by exact integer determinants.
        m = -35 * defect - 2 * gram
        assert np.array_equal(m, m.T)
        minors = [int(fmpz_mat(m[:i, :i].tolist()).det()) for i in range(1, 25)]
        assert min(minors) > 0
        return dict(positive_minors=len(minors), determinant=str(minors[-1]))
    assert np.array_equal(
        gram, np.kron(np.eye(12, dtype=int), [[6236, -5011], [-5011, 6236]])
    )
    assert np.array_equal(
        defect, np.kron(np.eye(12, dtype=int), [[-658, 588], [588, -658]])
    )
    return dict(
        blocks=len(groups), gram=gram[:2, :2].tolist(), defect=defect[:2, :2].tolist()
    )


def trial(level, seed, rule, reverse):
    s = Screen(level)
    matrices, first, digest = survey(s, seed, rule, reverse)
    B, groups, degrees = recover(matrices)
    I = sp.eye(s.n_homes, dtype=np.int64, format="csr")
    A = sp.csr_matrix(
        (
            np.sign(first.ravel()).astype(np.int64),
            (np.repeat(np.arange(s.n_homes), 3), s.across.ravel()),
        ),
        shape=I.shape,
    )
    assert not (A @ A + 3 * I - B).nnz
    expected = [np.flatnonzero((s.homes == i).any(axis=1)) for i in range(12)]
    hits = sum(any(np.array_equal(g, r) for g in groups) for r in expected)
    result = dict(
        raw_sha256=digest,
        openings=s.n_homes + 1,
        degree=degrees,
        selected_components=sorted(map(len, groups)),
        corner_matches=hits,
    )
    if rule == "hinge" and level >= 2:
        assert hits == 12
        result.update(bound(B, groups, level))
    if level <= 1:
        poly = fmpz_mat((3 * I + B).toarray().tolist()).charpoly()
        result["factors"] = sorted(
            [[list(map(int, p.coeffs())), int(k)] for p, k in poly.factor()[1]]
        )
    return result


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    return {
        **{str(level): trial(level, 14130166, "hinge", False) for level in range(4)},
        "reversed": trial(2, 14130167, "hinge", True),
        "flat": trial(2, 14130166, "flat", False),
    }


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
