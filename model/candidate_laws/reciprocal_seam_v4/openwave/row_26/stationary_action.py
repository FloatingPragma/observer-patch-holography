"""Integrated colour phase from one shared visit, on all stationary inputs."""

from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path
import numpy as np

from . import action_probe as action, one_visit

OUT = Path(__file__).with_suffix(".json")


def transfer():
    """Coefficients of x^a y^b in the permutation basis. Auxiliary index 6."""
    basis = list(permutations(range(6)))
    index = {p: i for i, p in enumerate(basis)}
    terms = {tuple(range(7)): np.ones((1, 1), complex)}
    for direction in (1, -1):
        for j in range(6)[::direction]:
            h = direction * (-1) ** j
            nxt = {}
            for word, p in terms.items():
                moved = list(word)
                moved[j], moved[6] = moved[6], moved[j]
                a, b = p.shape
                for w, identity, phase in [(tuple(moved), 0, 1), (word, 1, 1j * h)]:
                    buf = nxt.setdefault(
                        w, np.zeros((a + int(h == 1), b + int(h == -1)), complex)
                    )
                    u, v = identity * int(h == 1), identity * int(h == -1)
                    buf[u : u + a, v : v + b] += phase * p
            terms = nxt
    t = np.zeros((7, 7, len(basis)), complex)
    for word, p in terms.items():
        w = tuple(word[6] if a == 6 else a for a in word[:6])
        t[:, :, index[w]] += (3 if word[6] == 6 else 1) * p
    return t, basis


def endpoints(t, basis, mul, inv):
    # x=y=v/2. Only the scalar term in the permutation basis survives.
    start = np.zeros((13, 720), complex)
    for i, j in np.ndindex(7, 7):
        start[i + j] += t[i, j]
    assert not start[:, 1:].any()
    # x=v, y=0. Multiply the five linear turns in actual order.
    end = np.zeros((7, 720), complex)
    end[0, 0], end[1, 0] = 3, 1j
    for j in [1, 3, 0, 2, 4]:
        p = list(range(6))
        p[j], p[j + 1] = p[j + 1], p[j]
        col = mul[inv[basis.index(tuple(p))]]
        end[1:] += 1j * end[:-1, col]
    assert np.array_equal(end, t[:, 0])


def verify():
    t, basis = transfer()
    mul = action.table(basis)
    inv = np.argmin(mul, axis=1)
    endpoints(t, basis, mul, inv)
    assert action.L(t) <= 3 * 2**12
    # Polynomial products in the six-site permutation algebra.
    op = np.concatenate([t, t[:, :, inv].conj()]).reshape(98, 720)
    gram = np.zeros((13, 13, 720), complex)
    comm = np.zeros((14, 14, 720), complex)
    a, b = np.indices((7, 7))[:, :, :, None]
    for j, k in np.ndindex(7, 7):
        prod, adj = (op @ t[j, k][mul[inv]]).reshape(2, 7, 7, 720)
        gram[j : j + 7, k : k + 7] += adj
        # [(d_x-d_y) T, T], with both indices offset by one.
        comm[j : j + 7, k + 1 : k + 8] += (a - j) * prod
        comm[j + 1 : j + 8, k : k + 7] += (k - b) * prod
    assert not comm.any()
    assert not gram[:, :, 0].imag.any() and gram[:, :, 0].real.min() >= 0
    assert gram[0, 0, 0] == 9
    bound = sum(
        Fraction(int(action.L(gram[j, k, 1:])), 4 ** min(j, k))
        for j, k in np.ndindex(13, 13)
    )
    assert bound < 6
    return dict(
        coefficient_norm=int(action.L(t)),
        off_identity_bound=str(bound),
        gram_lower_bound=str(9 - bound),
    )


def read():
    seen = one_visit.read()
    # All rates scaled by 3456. Express K in units of pi.
    unit = seen["units_per_one"]
    rows = {}
    for name, row in seen["cases"].items():
        if name == "unmoved_marker_at_288":
            continue
        u, r, h = row["matches"]
        twice = 9 * unit + 2 * u - 8 * r - 8 * h
        assert twice == sum(row["observed_links"])
        rows[name] = str(Fraction(twice, 2 * unit))
    return dict(chart=seen["chart"], certificate=verify(), mean_phase_over_pi=rows)


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
