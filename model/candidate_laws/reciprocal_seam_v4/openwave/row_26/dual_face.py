"""Direct face entropy and two volume readings on the same complete colour words."""

from itertools import combinations
import json
from pathlib import Path

import sympy as s

from . import three_balance as t

OUT = Path(__file__).with_suffix(".json")
R = s.Rational
STAR = R(8, 17)
HOLD = (R(127, 128), R(1), R(128, 127))
FACES = ((0, 1, 2), (0, 1, 3), (0, 2, 4), (0, 3, 4))
ALL = tuple((0, *j) for j in combinations(range(1, 6), 2))


def signals(face):
    return s.Matrix([1 if i in face else -1 for i in range(3)])


def dial(h):
    # Reciprocal stretches of one principal direction and the other two.
    g = STAR * (2 * h + 1 / h**2) / 3
    return 1 - 2 * g, 3 * STAR * (h - 1 / h**2) / 2


def ensemble(p, shift, chosen):
    """Classical probability changes only. Each column below is normalized."""
    weights = [
        p / 2 + (shift if face == chosen else -R(shift, 3) if face in FACES else 0)
        for face in ALL
    ] + [1 - 5 * p]
    assert min(weights) >= 0 and sum(weights) == 1
    u, z, _ = t.ensembles()
    v = s.Matrix.hstack(u[0] / 6, z[0] / s.sqrt(48))
    return v, weights


def observations(v, weights):
    probs = v.multiply_elementwise(v) * s.Matrix(weights)
    assert sum(probs) == 1
    # Accumulate the two comparisons separately on all common-name outcomes.
    g = s.zeros(3)
    same = dict.fromkeys(FACES, 0)
    for w, p in zip(t.pair.WORDS, probs, strict=True):
        x = s.eye(3)[[i - 1 for i in w], :]
        z = (x[:3, :] - x[[5, 4, 3], :]) / 2
        g += p * z * z.T
        for f in same:
            same[f] += p * sum(w[i] == w[j] for i, j in combinations(f, 2))
    return g, {f: 1 - R(4, 3) * val for f, val in same.items()}


def size(metric, face):
    # Direct Gram calculation of the triangle, using two oriented differences.
    diag = s.diag(*signals(face))
    diff = s.Matrix([[-1, 1, 0], [-1, 0, 1]]) * diag
    return (diff * metric * diff.T).det() / 4


def read(p, shift=0, chosen=FACES[0]):
    g, det = observations(*ensemble(p, shift, chosen))
    assert g.is_positive_definite
    inv = g.inv()
    rows = []
    for f, r in det.items():
        z = signals(f)
        assert r == 1 - R(2, 3) * (z.T * g * z)[0]
        dual = size(inv, f)
        assert dual == 3 * (1 - r) / (8 * g.det())
        rows.append(
            dict(
                face="".join(map(str, f)),
                determinant=str(r),
                area2=str(size(g, f)),
                dual_area2=str(dual),
            )
        )
    return dict(
        p=str(p),
        transfer=str(shift),
        gram=[list(map(str, row)) for row in g.tolist()],
        volume2=str(R(16, 9) * g.det()),
        dual_volume2=str(R(16, 9) / g.det()),
        faces=rows,
    )


def exchanged():
    # Interchange only 3 and 4 in the reference. The fixed pairing of
    # observers is unchanged when we compare the resulting word.
    v, weights = ensemble(R(1, 17), 0, FACES[0])
    g, p = observations(t.pair.swap(v, 3, 4), weights)
    assert p[FACES[0]] == 1 - 2 * STAR
    assert g.det() == STAR**3 * R(5, 8)
    return dict(
        gram=[list(map(str, row)) for row in g.tolist()],
        determinant012=str(p[FACES[0]]),
        dual_volume_ratio_squared=str(STAR**3 / g.det()),
    )


def report():
    control = [read(R(1, n)) for n in (17, 9)]
    runs = {}
    for pick in FACES:
        runs["".join(map(str, pick))] = [read(*dial(h), pick) for h in HOLD]
    return dict(
        chart=json.loads(t.OUT.read_bytes())["chart"],
        isotropic=control,
        swapped34=exchanged(),
        stretches=list(map(str, HOLD)),
        fixed=runs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
