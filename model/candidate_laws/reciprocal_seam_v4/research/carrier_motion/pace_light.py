"""Entry 1235. Use three unresolved field onsets to predict a material chart."""

import json
from fractions import Fraction
from itertools import pairwise, product
from math import lcm

import numpy as np

from . import dial_field as d
from . import dial_space as space

N = d.NAMES
TREE = tuple(N[i] + N[j] for i, j in d.SLOTS)
KEY = ("14", "52", "36")
TX = "135YW"


def routes():
    """Every three-edge route across the two banks of the open tree."""
    for a, b, c, e in product(TX, N, N, N):
        if len({a, b, c, e}) == 4 and all(
            x + y in TREE or y + x in TREE for x, y in pairwise(a + b + c + e)
        ):
            yield a + b + c + e


def block(matrix, x, y):
    i, j = N.index(x), N.index(y)
    return matrix[3 * i : 3 * i + 3, 3 * j : 3 * j + 3]


def stops(C, A, P):
    """Magnetic initial displacement A^-1 C^t f and zero initial electric.
    Each slice is exact with one denominator. Compute the first three."""
    w = lcm(*A)
    U = P * (w // np.array(A))
    first = U @ P.T
    second = 18 * w * first - (U @ C.T) @ (C @ U.T)
    B = U @ (C.T @ C)
    third = 243 * w * w * first - 36 * w * (B @ U.T) + (B * (w // np.array(A))) @ B.T
    return ((first, 3 * w), (second, 27 * w * w), (third, 243 * w**3))


def evidence():
    source, C, A, m, _ = d.window()
    P = d.components(m, C)
    amps = stops(C, A, P)
    rows = {}
    for path in routes():
        a, b, c, e = path
        energy = []
        for M, r in amps[:2]:
            U = block(M, e, a)
            assert np.array_equal(U.T, block(M, a, e))
            energy.append(Fraction(sum(int(u) ** 2 for u in U.flat), r * r))
        assert energy[1] > 0 and not block(amps[0][0], e, a).sum()

        # Calibration check independent of the range reconstruction.
        def faces(x):
            i = 3 * N.index(x)
            return set(np.flatnonzero(P[i : i + 3].any(axis=0)))

        def slot(x, y):
            i, j = 3 * N.index(x), 3 * N.index(y)
            (k,) = (
                k for k in range(i, i + 3) if m[k, 1] and m[k, 0] in m[j : j + 3, 0]
            )
            return k

        f = faces(a) & faces(e)
        k, h = slot(b, a), slot(c, e)
        assert f == set(np.flatnonzero(P[k] * P[h])) and len(f) <= 1
        assert bool(f) == bool(energy[0])
        # Each central transverse slot has precisely one zero partner.
        B = block(amps[0][0], b, c)
        transverse = np.delete(np.delete(B, slot(b, c) % 3, 0), slot(c, b) % 3, 1)
        assert (np.count_nonzero(transverse, axis=0) == 1).all()
        assert (np.count_nonzero(transverse, axis=1) == 1).all()
        rows[a + e] = {
            "path": path,
            "squared_norm": [str(x) for x in energy],
            "first": 1 if energy[0] else 2,
            "common_faces": len(f),
        }
    return source, rows, amps


def atlas():
    """Quotient proper edge colourings by fixing 12 and 23. No closure edge."""
    for v in product(range(3), repeat=len(TREE) - 2):
        colors = dict(zip(TREE, (0, 1, *v), strict=True))
        if any(
            len({k for edge, k in colors.items() if a in edge})
            != sum(a in edge for edge in TREE)
            for a in N
        ):
            continue
        steps = {"1": np.zeros(3, dtype=int)}
        for (a, b), k in colors.items():
            steps[b] = steps[a] + (1 if a in TX else -1) * np.eye(3, dtype=int)[k]

        def color(a, b, colors=colors):
            return colors[a + b if a + b in colors else b + a]

        word = {a + e: 1 + int(color(a, b) == color(c, e)) for a, b, c, e in routes()}
        yield word, np.stack([steps[x] for x in N])


def forecast(rows):
    charts = list(atlas())
    word = {s: rows[s]["first"] for s in KEY}
    [(pred, z)] = [(w, z) for w, z in charts if all(w[s] == t for s, t in word.items())]
    assert set(pred) == set(rows) and all(pred[s] == rows[s]["first"] for s in pred)
    assert len(charts) == len({tuple(w[s] for s in KEY) for w, _ in charts}) == 8
    assert len({space.distances(x)[0].tobytes() for _, x in charts}) == 8
    return z


def bands(amps, C, U):
    # Rational outer enclosure for both calibration boxes. The test
    # t=.515*d-.02 is rechecked by squaring positive bounds.
    out = {}
    for i, j in space.QT:
        a, b = N[i], N[j]
        for t, (M, r) in enumerate(amps, 1):
            B = block(M, a, b)
            assert np.array_equal(B.T, block(M, b, a))
            if B.any():
                break
        assert B.any()
        D = sorted(
            Fraction(int(C[i, j])) + h * int(U[i, j] - C[i, j])
            for h in (Fraction(346, 10000), Fraction(358, 10000))
        )
        lo, hi = D
        assert (200 * (t - 1) + 4) ** 2 < 103**2 * lo and 103**2 * hi <= (
            200 * t + 4
        ) ** 2
        out[a + b] = {
            "first": t,
            "squared_norm": str(Fraction(sum(int(v) ** 2 for v in B.flat), r * r)),
            "squared_range": [str(q) for q in D],
        }
    return out


def report():
    source, rows, amps = evidence()
    z = forecast(rows)
    C, U = space.distances(z)
    ruler = space.load("dial_space")
    assert ruler["source"] == source
    predicted = C + (1 - 2 / np.sqrt(5)) / 3 * (U - C)
    # Unseal the independent signed colour survey after the reconstruction.
    actual = space.control(space.survey_marks.survey(True))
    wrong = space.control(space.survey_marks.survey(False))
    np.testing.assert_allclose(actual, predicted, rtol=0, atol=1e-10)
    intervals = []
    for panel in ruler["panels"]:
        endpoints = np.asarray(panel["height_squared"])
        assert 0.0346 < endpoints[0] < endpoints[1] < 0.0358
        box = np.sort(C + endpoints[:, None, None] * (U - C), axis=0)
        assert (actual >= box[0] - 1e-10).all() and (actual <= box[1] + 1e-10).all()
        intervals.append(
            {
                "observer": panel["height_reference"],
                "height_squared": endpoints.tolist(),
                "max_interval_width": float((box[1] - box[0]).max()),
            }
        )
    assert C[7, 9] == U[7, 9] == 1
    control = {}
    for a, b in product("14", "XY"):
        q = block(amps[0][0], b, a)
        assert q.any()
        control[a + b] = {
            "first": 1,
            "squared_distance": float(predicted[N.index(a), N.index(b)]),
        }
    return {
        "question": "2a, 2b. Simulated stop comparisons, independent material calibration. No elapsed clock assumed.",
        "source": source,
        "order": N,
        "transmitters": TX,
        "contacts": TREE,
        "three_bits": KEY,
        "route_checks": rows,
        "all_pairs": bands(amps, C, U),
        "positions": z.tolist(),
        "coefficients_C": C.tolist(),
        "coefficients_U": U.tolist(),
        "height_tests": intervals,
        "survey_max_error": float(abs(actual - predicted).max()),
        "wrong_survey_count": int((abs(wrong - predicted) > 1e-10).sum() // 2),
        "crossed_ties": control,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
