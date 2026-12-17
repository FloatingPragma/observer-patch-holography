"""Extra dates, independent gain eliminations and a fitted spherical alternative."""

import json
from itertools import combinations
from math import comb

import numpy as np
import sympy as sy
from flint import nmod_mat

from . import rail_trains as rt


def test_predictions():
    replay = rt.make()
    assert json.loads(json.dumps(replay)) == rt.ex.read("rail_trains")
    assert (
        replay["forecast_digest"]
        == "09eb0848aeba85e88f430398ae2fe70e1b517eb0a39682b24770be1eb43fa7c8"
    )
    assert len(replay["extra_rows"]) == 304 and replay["face_counts"][-1] == 329
    for n, cap, bound in [
        (12, "0.00003945", "8/59049"),
        (13, "0.000634", "392/177147"),
    ]:
        t = replay["returns"][str(n)]
        assert t["fixed_signs"] == 196 and t["max_radius"] == bound
        assert sy.Rational(t["max_error"]) < sy.Rational(cap)
    for name, r in replay["tailored"].items():
        assert r["ratios_read"][-1] == ("3/2" if name == "I" else "2/3")
        assert 80.38 < r["BK_endpoint_difference_abs"] < 80.39
        assert min(map(abs, r["next_monopole_at_four_contacts"])) > 0.01


def all_minors(B, p):
    """Exterior powers. At column k take each k-row cofactor expansion in a batch."""
    batch, rows, cols = B.shape
    old = {(): 0}
    Z = np.ones((batch, 1), dtype=np.int64)
    for j in range(cols):
        indices = np.array(list(combinations(range(rows), j + 1)))
        cur = {tuple(r): i for i, r in enumerate(indices.tolist())}
        V = np.zeros((batch, len(cur)), dtype=np.int64)
        for k in range(j + 1):
            keep = [old[a[:k] + a[k + 1 :]] for a in cur]
            V += (-1) ** (j - k) * Z[:, keep] * B[:, indices[:, k], j]
        Z, old = V % p, cur
    return Z


def test_second_prime_without_nullspace():
    # Use the first 36 readings as the information set. Clear those four
    # receivers before forming any equation for the last marks or BK.
    p = 1013
    _, K = rt.prior()
    K.extend(
        rt.ex.decode(rt.ex.read("rail_trains")["returns"][str(n)]["table"])
        for n in (12, 13)
    )
    parts = rt.blocks(K, 4, [10, 11, 12, 13, 7])
    A = nmod_mat(rt.modular(sy.Matrix.vstack(*(a[:9, :] for a in parts[:4])), p), p)
    C = nmod_mat(
        rt.modular(sy.Matrix.vstack(*(a[9:, :] for a in parts[:4]), parts[-1]), p), p
    )
    T = C * A.inv()
    assert int(A.det()) == 445
    L = np.zeros((14, 5, 10), dtype=np.int64)
    L[:, :4, :9] = -np.asarray(
        [[int(v) for v in r] for r in T.tolist()], dtype=np.int64
    ).reshape(14, 4, 9)
    L[:4, :4, 9] = np.eye(4, dtype=np.int64)
    L[4:, 4, :] = np.eye(10, dtype=np.int64)
    # An independent affine grid g0=1 with four other entries summing to at most 10.
    grid = np.array(
        [
            [1, i, j, k, l]
            for i in range(11)
            for j in range(11 - i)
            for k in range(11 - i - j)
            for l in range(11 - i - j - k)
        ]
    )
    assert len(grid) == comb(14, 10)
    rows = []
    for batch in np.array_split(grid, 12):
        blocks = np.einsum("ka,iaj->kij", batch, L) % p
        rows.extend(all_minors(blocks, p).tolist())
    assert nmod_mat(rows, p).rank() == 1001
