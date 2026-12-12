"""Decode a binary oriented patch at finite precision using a prior reciprocal survey."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json

import numpy as np
from scipy.optimize import linprog

from . import read

SCALE = 10**10
AGE_LIMIT = 64
MULT = 10**9


def dual(matrix, y=None):
    """Propose a direction only. All separating tests below are integral."""
    scale = min(SCALE, max(1, int(np.max(abs(matrix)))))
    mat = matrix.astype(float) / scale
    n = len(mat.T)
    objective = np.r_[np.zeros(n), 1]
    rows = np.column_stack([np.vstack([mat, -mat]), -np.ones(len(mat) * 2)])
    options = {"dual_feasibility_tolerance": 1e-9, "primal_feasibility_tolerance": 1e-9}
    if y is None:
        result = linprog(
            objective,
            rows,
            np.zeros(len(rows)),
            A_eq=[[1.0] * n + [0]],
            b_eq=[1],
            options=options,
        )
    else:
        result = linprog(
            objective,
            rows,
            np.r_[y, -y] / scale,
            bounds=[(0, 1)] * n + [(0, None)],
            options=options,
        )
    if not result.success:
        raise ValueError(result.message)
    left, right = np.split(result.ineqlin.marginals, 2)
    return np.rint((left - right) * MULT).astype(np.int64), result.x[:-1]


def check(matrix, target, err):
    # One witness either rejects this whole family of patches or forces a
    # specific binary subset for this choice of orientation and delay.
    w, x = dual(matrix, target)
    if np.max(abs(matrix)) > 10 * SCALE or np.max(abs(target)) > 100 * SCALE:
        raise ValueError("unsupported scale")

    def gap(u):
        z = u.astype(object)
        norm = int(sum(abs(z)))
        assert norm > 0
        projected = z @ matrix
        sep = int(z @ target - sum(max(0, int(v)) for v in projected))
        loss = min(map(abs, projected))
        return Q(sep, norm), Q(int(loss), norm)

    if np.any(w):
        bound, _ = gap(w)
        if bound > err:
            return None, bound
    selected = (x > 0.5).astype(np.int64)
    if max(abs(target - matrix @ selected)) > err:
        raise ValueError("no certified candidate")
    w, _ = dual(matrix * (2 * selected - 1))
    # Minimize the projection of the desired signed columns on the simplex.
    # The resulting direction exposes that one corner of the cube.
    if min(w.astype(object) @ (matrix * (2 * selected - 1))) < 0:
        w = -w
    if not np.any(w):
        raise ValueError("ambiguous within this resolution")
    bound, loss = gap(w)
    if bound + loss <= err:
        raise ValueError("ambiguous within this resolution")
    return selected, bound + loss


def solve(bank, length, observed, rounding):
    n = bank.shape[1]
    assert length == len(observed)
    err = rounding + n
    possible = []
    floor = None
    for age, sign in product(range(AGE_LIMIT + 1), [1, -1]):
        guess, separation = check(sign * bank[age : age + length], observed, err)
        if guess is not None:
            possible.append((age, sign, guess))
        floor = separation if floor is None else min(floor, separation)
    assert len(possible) == 1
    return *possible[0], floor


def table_digest(a):
    return sha256(a.astype("<i8").tobytes()).hexdigest()


def exercise(level):
    c = read.reach.charts(level)
    js = [j for j in range(c.faces) if j != 1]
    length = 2 * len(js)
    unit = 10 ** (6 if level == 1 else 3)
    # A single launch at the receiving rim calibrates all columns by reciprocity.
    direct = read.loop.readbacks(c.curl, c.areas, {1: 1}, js, AGE_LIMIT + length - 1)
    bank = np.array([[round(SCALE * v) for v in row] for row in direct], dtype=np.int64)
    reports = []
    for start, sign, patch in [
        (37, 1, [max(js, key=c.areas.__getitem__)]),
        (58, -1, [j for j in js if j % 2 == 0]),
    ]:
        # A fresh, oppositely directed measurement, with no prior clock label.
        remote = read.loop.readbacks(
            c.curl, c.areas, dict.fromkeys(patch, sign), [1], start + length - 1
        )
        obs = np.array(
            [unit * round((SCALE // unit) * v) for (v,) in remote[start:]],
            dtype=np.int64,
        )
        age, orientation, x, floor = solve(bank, length, obs, unit)
        recovered = [j for j, b in zip(js, x, strict=True) if b]
        assert (age, orientation, recovered) == (start, sign, patch)
        fraction = orientation * sum(c.areas[j] for j in recovered) / sum(c.areas)
        reports.append(
            dict(
                age=age,
                sign=orientation,
                faces=recovered,
                share=str(fraction),
                observed_sha256=table_digest(obs),
                error_divisions=unit + len(js),
                other_residual_above_divisions=int(floor) - 1,
            )
        )
    return dict(
        level=level,
        calibration_sha256=table_digest(bank),
        faces=len(js),
        retained=length,
        rounding=unit,
        alternatives=str(2 * (AGE_LIMIT + 1) * (2 ** len(js) - 1)),
        examples=reports,
    )


def record():
    assert (
        sha256((read.loop.RUNS / "manifest.json").read_bytes()).hexdigest()
        == read.loop.MANIFEST
    )
    return dict(
        complete_manifest_sha256=read.loop.MANIFEST,
        divisions=SCALE,
        max_age=AGE_LIMIT,
        results=[exercise(i) for i in (1, 2)],
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
