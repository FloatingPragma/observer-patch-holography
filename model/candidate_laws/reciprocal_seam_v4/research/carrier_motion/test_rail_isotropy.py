"""Independent polynomial evaluation and spherical positive control."""

import json
from itertools import combinations_with_replacement

import numpy as np
import sympy as sy
from flint import nmod_mat

from . import rail_isotropy as f


def test_replay():
    assert json.loads(json.dumps(f.make())) == f.read("rail_isotropy")


def test_direct_evaluation_on_degree_four_grid():
    _, H = f.returns()
    x = np.asarray(
        [
            np.bincount(p, minlength=9)
            for p in combinations_with_replacement(range(9), 4)
        ]
    )
    b = np.asarray(
        [x[:, i] * x[:, j] for i, j in combinations_with_replacement(range(9), 2)]
    )
    p = 1019
    a = np.asarray([f.modular(m, p) for m in H])
    y = np.einsum("si,tij,sj->ts", x, a, x) % p
    tests = (y[:, None, :] * b[None, :, :] % p).reshape(-1, len(x))
    assert nmod_mat(tests.tolist(), p).rank() == 495


def test_orthogonal_spherical_returns_can_pass():
    # Exact mixed apertures, same angular multiplicities through 13 visits.
    z = sy.eye(9)
    for i in range(8):
        z[i, i + 1] = 1
    D = sy.diag(0, *([2] * 3), *([6] * 5))
    step = sy.Rational(3, 2) * sy.eye(9) - sy.Rational(1, 60) * D
    h = []
    x = sy.eye(9)
    y = sy.zeros(9)
    for _ in range(13):
        h.append(z.T * x * z)
        y, x = x, step * x - y
    u = z.inv()[:, 1]
    v = z.inv()[:, 2]
    assert all((u.T * m * v)[0] == 0 and u.T * m * u == v.T * m * v for m in h)
    assert f.rank(f.coefficients(h), 4, 1009) < 495
    assert (2 * h[0] - h[1]).det() != 0
    assert sorted((h[0].inv() * (2 * h[0] - h[1])).eigenvals().values()) == [1, 3, 5]
