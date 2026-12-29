"""Check both icosahedral frames and the corrected heralded settings exactly."""

import ast
from collections import Counter
from itertools import combinations, product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "witness.py"))
G, phi, one = OLD["Golden"], OLD["PHI"], OLD["ONE"]
dot, mul, apply = OLD["dot"], OLD["multiply"], OLD["apply"]
IDENTITY, C, R = OLD["IDENTITY"], OLD["C"], OLD["R"]


def conj(x):
    return G(x.a + x.b, -x.b)


def equiangular():
    faces = next(
        ast.literal_eval(n.value)
        for n in ast.parse((HERE.parents[3] / "screen.py").read_text()).body
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "FACES"
    )
    adjacent = {frozenset(p) for face in faces for p in combinations(face, 2)}
    d = (2 * phi - 1) / 5
    spatial = tuple(
        tuple(
            one if i == j else d if frozenset((i, j)) in adjacent else -d
            for j in range(6)
        )
        for i in range(6)
    )
    for idx, gram in enumerate(
        (spatial, tuple(tuple(conj(x) for x in row) for row in spatial))
    ):
        assert mul(gram, gram) == tuple(tuple(2 * x for x in row) for row in gram)
        for i, j in combinations(range(6), 2):
            assert gram[i][j] * gram[i][j] == one / 5
            values = []
            for k in set(range(6)) - {i, j}:
                triple = gram[i][j] * gram[j][k] * gram[k][i]
                no = 6 * one / 25 - 2 * triple
                values.append(no)
                if (i, j, k) in ((0, 1, 2), (0, 1, 4)):
                    positive = (k == 2) == (idx == 0)
                    assert triple == (d / 5 if positive else -d / 5)
            assert sum(values) == 24 * one / 25


def comparisons():
    x, y, z = zip(*IDENTITY)
    Rp = tuple(tuple(conj(v) for v in row) for row in R)
    r = apply

    def table(first, a, b, plane):
        def corr(p, q):
            u, v = (tuple(n[m] for m in plane) for n in (p, q))
            cross = u[0] * v[1] - u[1] * v[0]
            return one - dot(u, u) - dot(v, v) + 2 * cross * cross

        return [corr(p, q) for p, q in product((first, a), (first, b))]

    for phi_here, rotation in ((phi, R), (1 - phi, Rp)):
        assert table(x, r(rotation, y), r(C, r(rotation, z)), (0, 1)) == [
            -one,
            -phi_here / 4,
            -phi_here / 4,
            one / 2,
        ]
    # Same named port generators, changed analyzer programs: herald y, ask
    # x, then use C R' e_y at station A and R' e_x at B. Matrix products
    # act on column vectors from right to left.
    axes = [r(C, r(Rp, y)), r(Rp, x)]
    assert table(x, *axes, (0, 2)) == [-one, -phi / 4, -phi / 4, one / 2]

    reader = runpy.run_path(str(HERE.parent / "read.py"))
    w = OLD["WEIGHTS"]
    # Raw slot relabelling swaps y and z (u -> -u mod 3); raw k maps to -k.
    for panel in reader["load"]("herald.json.gz").values():
        E = Counter()
        prob = Counter()
        for tag, row in panel["cases"].items():
            (mark,) = reader["read_window"](
                panel, row["first"], (0, 0, 0), (2,), [row["prep"]]
            )
            if mark != 1:
                continue
            weight = w[-int(tag.split("/")[1]) % 3] / 2
            for name, window in row["choices"].items():
                a, b = map(int, name)
                slots = reader["read_window"](
                    panel,
                    window,
                    (a, b, 0),
                    (0, 1),
                    [row["prep"], row["first"]["books"]],
                )
                signs = [
                    1 - 2 * (u == 2 * s) for u, s in zip(slots, (a, b), strict=True)
                ]
                E[name] += weight * signs[0] * signs[1]
                for station, sign in enumerate(signs):
                    prob[name, station] += weight * int(sign < 0)
        assert [E[k] for k in ("00", "01", "10", "11")] == [
            -one,
            -phi / 4,
            -phi / 4,
            -phi / 2,
        ]
        for name in E:
            for station, setting in enumerate(map(int, name)):
                v = axes[station] if setting else x
                assert prob[name, station] == (v[0] * v[0] + v[2] * v[2]) / 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    equiangular()
    comparisons()
    print(
        "Verified opposite triple signs, the four-axis sum, both turn charts and the prior-y herald control."
    )
