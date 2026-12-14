"""One local lower frequency bounds singlet weight on the full colour triple."""

from collections import defaultdict
from itertools import permutations
import json
from pathlib import Path

from mpmath import iv
import numpy as np

from . import transfer as m, quiet_stars as quiet


def test_native_single_bit():
    guide, launch, target, turns = m.model()
    present = np.array(guide.words)[:, 2] == 5
    v = np.eye(len(present))[:, launch]
    for turn in turns:
        v = turn @ v
    # At count three record just the lower bit on 179, then forget.
    marked = np.zeros((6, 6), complex)
    for choice in (present, ~present):
        t = (turns[0] @ (choice[:, None] * v))[present]
        marked += t.conj().T @ t
    assert np.linalg.norm(marked - 0.312550723397 * np.eye(6)) < 1e-11
    for turn in turns:
        v = turn @ v
        e = v[present].conj().T @ v[present]
        assert abs(e.trace().real / 6 - 0.433471185790) < 1e-11
        assert abs(e.sum().real / 6 - 0.421183358827) < 1e-11
    assert np.linalg.norm(v[target] - v[target[0], 0] * np.eye(6)) < 1e-12


def fields(w):
    a, _, c, d, e, f = [(0, 1, 1, 1, 0, -3)[i] for i in w]
    return (-c, -e, a + c + d, -d, -f)


def paths(calendar):
    """Distinct input tokens. Keep even the two paths of an identical pair."""
    g = iv.pi / 4
    chi = iv.mpf(1) / 108
    rows = [((5, 1, 2, 3, 0, 0), iv.mpc(1), False)]
    for n, layer in enumerate((*calendar, calendar[0])):
        rows = [
            (
                w,
                y
                * iv.exp(
                    -1j
                    * chi
                    * sum(x**2 for i, x in enumerate(fields(w)) if i not in layer)
                ),
                w[2] == 5 if n == len(calendar) else False,
            )
            for w, y, _ in rows
        ]
        for i in layer:
            a, b = m.EDGES[i]
            out = []
            for w, y, mark in rows:
                other = list(w)
                other[a], other[b] = w[b], w[a]
                u = tuple(other)
                f, t = fields(w)[i] ** 2, fields(u)[i] ** 2
                d = chi * (f - t) / 2
                omega = iv.sqrt(g**2 + d**2)
                z = y * iv.exp(-1j * (g + chi * (f + t) / 2))
                r = 1j * iv.sin(omega) / omega
                out.extend(
                    ((w, z * (iv.cos(omega) - d * r), mark), (u, z * g * r, mark))
                )
            rows = out
    return [(w, a, mark) for w, a, mark in rows if w[2] == 5]


def effect(rows, marked):
    # Combine paths only within a common terminal word of charges and mark.
    groups = defaultdict(list)
    for w, z, mark in rows:
        key = tuple(i if i in (0, 5) else 1 for i in w)
        perm = tuple(i - 1 for i in w if i in (1, 2, 3))
        groups[key, marked and mark].append((perm, z))
    # For each pair accumulate the coefficient multiplying P_left^T P_right.
    coeff = defaultdict(lambda: iv.mpc(0))
    for modes in groups.values():
        for left, a in modes:
            for right, b in modes:
                key = tuple(right[left.index(j)] for j in range(3))
                coeff[key] += iv.mpc(a.real, -a.imag) * b
    ids = np.arange(27).reshape(3, 3, 3)
    matrix = np.full((27, 27), iv.mpc(0), dtype=object)
    for key, c in coeff.items():
        for i, j in enumerate(ids.transpose(key).ravel()):
            matrix[i, j] += c
    return matrix


def certify(matrix):
    """Strict positive definiteness by interval Schur complements."""
    for j in range(27):
        pivot = matrix[j, j].real
        assert pivot > 0
        active = [k for k in range(j + 1, 27) if not abs(matrix[k, j]) == 0]
        for k in active:
            for col in active:
                matrix[k, col] -= matrix[k, j] * matrix[j, col] / pivot


def check(calendar, rate, floor, symmetric, marked):
    rows = paths(calendar)
    effect0 = effect(rows, False)
    mark = effect(rows, True)
    sign = np.zeros(27, int)
    for p in permutations(range(3)):
        sign[9 * p[0] + 3 * p[1] + p[2]] = (-1) ** sum(
            a > b for i, a in enumerate(p) for b in p[i + 1 :]
        )
    eye = np.eye(27, dtype=int)
    # The alternating ray is invariant under every permutation.
    singlet = (sign @ effect0 @ sign).real / 6
    assert abs(singlet - iv.mpf(rate)) < 1e-12
    assert abs(effect0[0, 0] - iv.mpf(symmetric)) < 1e-12
    for i, x in np.ndenumerate(mark):
        assert abs(x - int(eye[i]) * iv.mpf(marked)) < 1e-12
    for i, x in np.ndenumerate(effect0):
        effect0[i] = (
            x
            - int(eye[i]) * iv.mpf(floor)
            + int(sign[i[0]] * sign[i[1]]) * iv.mpf("0.12") / 6
        )
    certify(effect0)


def test_all_colour_words():
    saved = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
    assert saved["selections"][0]["sites"] == [177, 154, 179, 188, 157, 155]
    assert m.EDGES == ((0, 2), (1, 4), (0, 1), (0, 3), (1, 5))
    old = iv.dps
    try:
        iv.dps = 32
        check(
            m.LAYERS, "0.324988418525", "0.42118335", "0.421183358827", "0.312550723397"
        )
        arms = json.loads(quiet.OUT.read_bytes())["matches"]
        for row, order, sites, calendar, marks in (
            (
                arms[0],
                (0, 1, 2, 3, 4, 5),
                [4182, 4188, 4313, 4183, 4177, 4191],
                ((0, 1), (3,), (2,), (4,)),
                ("0.310384304164", "0.42074778", "0.433151011640", "0.312554680853"),
            ),
            (
                arms[1],
                (1, 0, 4, 5, 2, 3),
                [4655, 4653, 4654, 4652, 4650, 4645],
                ((0, 1), (4,), (2,), (3,)),
                ("0.350614121581", "0.40817266", "0.452117835900", "0.312546292402"),
            ),
        ):
            assert [row["sites"][j] for j in order] == sites
            assert "".join(row["stocks"][j] for j in order) == "LCCCVV"
            rank = dict(zip(quiet.EDGES, row["depths"], strict=True))
            depths = [rank[tuple(sorted([order[i], order[j]]))] for i, j in m.EDGES]
            assert np.argsort(depths).tolist() == [
                e for group in calendar for e in group
            ]
            check(calendar, *marks)
    finally:
        iv.dps = old
