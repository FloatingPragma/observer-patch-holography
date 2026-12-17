"""Integer witnesses for the one-repeat and one-receiver comparisons.

A rank computed modulo a prime is used only as a lower bound. Exact
obstructions use commutation and integer annihilation, with no tolerance.
"""

import json
from itertools import combinations
from math import gcd

import numpy as np

from . import end_map as geometry
from . import end_tracks as motion
from .end_map import ENDS, NAMES
from .registration import digest

PRIME = 65537
METRIC = np.array([1] * 9 + [2] * 72, dtype=object)


def rank(table):
    p = PRIME
    x = np.asarray(np.array(table, dtype=object) % p, dtype=np.int64)
    pivot = 0
    for j in range(x.shape[1]):
        ok = np.flatnonzero(x[pivot:, j])
        if not len(ok):
            continue
        i = pivot + int(ok[0])
        x[[pivot, i]] = x[[i, pivot]]
        row = (pow(int(x[pivot, j]), -1, p) * x[pivot, j:]) % p
        x[pivot + 1 :, j:] = (x[pivot + 1 :, j:] - x[pivot + 1 :, j, None] * row) % p
        pivot += 1
        if pivot == len(x):
            break
    return pivot


def det(table):
    """Fraction-free elimination with exact row swaps."""
    x = np.array(table, dtype=object)
    sign = 1
    old = 1
    while len(x) > 1:
        rows = np.flatnonzero(x[:, 0])
        if not len(rows):
            return 0
        i = rows[0]
        if i:
            sign = -sign
            x[[0, i]] = x[[i, 0]]
        sub = x[0, 0] * x[1:, 1:] - x[1:, :1] * x[0, 1:]
        assert not (sub % old).any()
        old, x = x[0, 0], sub // old
    return sign * x[0, 0]


def polynomial_rows(p):
    # Hermitian polynomials in M and its adjoint. Every row commutes
    # with U, even after clearing the respective positive denominators.
    out = [motion.flatten(*p[0])]
    for a, b in p[1:5]:
        out.append(motion.flatten(a + a.T, b - b.T))
        out.append(motion.flatten(b + b.T, a.T - a))
    return np.array(out)


def witness(p, tests, steps):
    polynomials = polynomial_rows(p)
    constraints = (np.array(tests) * METRIC) @ polynomials.T
    r = rank(constraints)
    rows = []
    for v in constraints:
        if rank([*rows, v]) > len(rows):
            rows.append(v)
    assert r == len(rows)
    # Search small column minors for an integer relation that changes
    # the position. Check against all tests again over the integers.
    for used in combinations(range(9), r + 1):
        z = np.array(rows)[:, used]
        c = [(-1) ** i * det(np.delete(z, i, axis=1)) for i in range(r + 1)]
        change = np.array(c, dtype=object) @ polynomials[list(used)]
        delta = change[:9] @ steps
        if not delta.any() or ((np.array(tests) * METRIC) @ change).any():
            continue
        div = gcd(*c)
        coeff = [0] * 9
        for i, b in zip(used, c, strict=True):
            coeff[i] = int(b // div)
        diff = coeff @ polynomials
        assert not sum(diff[:9]) and (diff[:9] @ steps).any()
        verify_commutes(p[1], diff)
        return {
            "polynomial": coeff,
            "site_difference": diff[:9].tolist(),
            "coordinate_difference": (diff[:9] @ steps).tolist(),
        }
    raise ValueError("No exact indistinguishable pair")


def verify_commutes(step, diff):
    a, b = step
    c = np.zeros((9, 9), dtype=object)
    d = c.copy()
    c[motion.TRI] = diff[9:45]
    d[motion.TRI] = diff[45:]
    c = c + c.T + np.diag(diff[:9])
    d = d - d.T
    assert np.array_equal(a @ c - b @ d, c @ a - d @ b)
    assert np.array_equal(b @ c + a @ d, d @ a + c @ b)


def local_test(p, index, steps):
    short = motion.questions(p, index, 12, 7)
    after = np.array([motion.delayed(p, j, 1, 1) for j in range(9)])
    position = steps.T @ after
    # Seventy-seven equations including normalization. Inserting all
    # three first positions raises the rank by three at this horizon.
    first = rank(short)
    with_position = rank(np.vstack([short, position]))
    enough = rank(motion.questions(p, index, 13, 7))
    assert (first, with_position, enough) == (77, 80, 81)
    checks = [motion.flatten(*p[0])] + [
        motion.delayed(p, index, 0, d) for d in range(7)
    ]
    return {
        "through_12": first,
        "with_next_coordinates": with_position,
        "through_13": enough,
        "all_times_gap_up_to_six": witness(p, checks, steps),
    }


def ten(p, steps):
    # Effects on the input before one complete repeat. A question mark
    # is the later bit with an earlier same-end reading discarded.
    pre = {i + "-": 64 * motion.delayed(p, NAMES.index(i), 0, 0) for i in ENDS}
    post = {i + "+": motion.delayed(p, NAMES.index(i), 1, 1) for i in NAMES}
    other = {i + "?": motion.delayed(p, NAMES.index(i), 0, 1) for i in ENDS}
    unit = 64 * motion.flatten(*p[0])
    signals = {**pre, **{i + "+": post[i + "+"] for i in ENDS}, **other}
    m = np.array([signals[i] for i in motion.ONE])
    offset = motion.immediate(np.zeros(10, dtype=int))
    weights = motion.immediate(np.eye(10, dtype=int)) - offset
    assert np.array_equal(weights.T @ m + np.outer(offset, unit), list(post.values()))
    relation = {"F?": 2, "F+": -1, "A?": -2, "A-": 1}
    assert not sum(a * signals[k] for k, a in relation.items()).any()
    # These legal mixtures of the first fifteen ages at A attain
    # the rank bound. Hence the relation above is the only one.
    forward = motion.powers(geometry.repeat(geometry.run()["layers"]).T, 14)
    cases = np.array([motion.delayed(forward, 0, t, t) for t in range(15)])
    cases[:, 45:] *= -1
    observed = (cases * METRIC) @ np.array([unit, *signals.values()]).T
    assert rank(observed) == 15
    coeff = weights @ steps
    assert all(row.any() for row in coeff)
    joint = [i for i in motion.ONE if i in relation]
    assert joint == ["F+", "A?"]
    assert rank([coeff[motion.ONE.index(i)] for i in joint]) == 2
    # Any other representation adds a scalar multiple of this relation
    # in each coordinate. Outside its support all eight entries stay.
    return {
        "rank_with_normalization": 15,
        "sole_relation": relation,
        "ordered_settings": motion.ONE,
        "coordinate_weights": coeff.tolist(),
        "minimum_for_position": 10,
    }


def run():
    fit = geometry.run()
    steps = np.asarray(fit["integer_positions"], dtype=object)
    u = geometry.repeat(fit["layers"])
    p = motion.powers(u, 14)
    # Forward preparations: variable initial age at A, one optional
    # unread check there, then a further free interval. Conjugate
    # upper components to turn the row dyads into column dyads.
    prepared = motion.questions(motion.powers(u.T, 13), 0, 13, 8)[1:]
    prepared[:, 45:] *= -1
    assert rank(prepared) == 81
    passive = [motion.flatten(*p[0])] + [
        motion.delayed(p, NAMES.index(i), 0, 0) for i in ENDS
    ]
    return {
        "manifest_sha256": fit["manifest_sha256"],
        "input_sha256": digest(geometry.INPUT),
        "prime": PRIME,
        "forward_rank": 81,
        "one_repeat": ten(p, steps),
        "all_passive": witness(p, passive, steps),
        "individual": {i: local_test(p, NAMES.index(i), steps) for i in ENDS},
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
