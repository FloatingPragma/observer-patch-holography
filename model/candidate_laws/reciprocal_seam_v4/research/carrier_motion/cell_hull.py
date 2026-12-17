"""Volumes from scalar comparisons, with uncertain facets left undecided.

No embedding, supplied cell assignments or equal-volume assumption. The only
geometric hypothesis is the rank-three Euclidean response of the echo.
"""

import json
from itertools import combinations, pairwise, product

import numpy as np
from flint import arb, arb_mat, ctx

from . import cell_space as reader


def hull(n, volumes):
    """Enumerate sides of near-coplanar quadruples, including both limits."""
    indices = range(n)
    loose = [q for q, v in volumes.items() if v.contains(0)]
    if len(loose) > 12:
        raise ValueError("Unresolved facets exceed the comparison budget")
    fixed = {q: (1 if v > 0 else -1) for q, v in volumes.items() if q not in loose}
    # For each triangle test the oriented determinant of every other
    # point. All must be on the same side for a generic boundary face.
    tests = []
    for tri in combinations(indices, 3):
        tests.append(
            [
                (tuple(sorted((*tri, i))), (-1) ** sum(x > i for x in tri), i)
                for i in indices
                if i not in tri
            ]
        )
    candidates = []
    for completion in product([-1, 1], repeat=len(loose)):
        signs = fixed | dict(zip(loose, completion, strict=True))
        sums = [arb(0) for _ in indices]
        for test in tests:
            if len({signs[q] * orientation for q, orientation, _ in test}) == 1:
                for q, _, apex in test:
                    sums[apex] += abs(volumes[q])
        low = max(float(x.lower()) for x in sums)
        high = min(float(x.upper()) for x in sums)
        if low <= high + 2e-13:
            candidates.append((low, high))
    if not candidates:
        raise ValueError("Inconsistent geometric comparisons")
    return {
        "ambiguous_signs": len(loose),
        "possible_sign_tables_before_cones": 2 ** len(loose),
        "retained": len(candidates),
        "volume": [
            max(0, min(x for x, _ in candidates) - 1e-12),
            max(y for _, y in candidates) + 1e-12,
        ],
    }


def contrast_table(d, ref, prob=None, error=0.0):
    """Project any displacement on the three independent measured baselines."""
    h, *tips = ref
    projections = [[(d[h][j] - d[t][j]) / 2 for t in tips] for j in range(7)]

    def delta(i, j):
        return [y - x for x, y in zip(projections[i], projections[j], strict=True)]

    scale = arb_mat([delta(h, i) for i in tips]).det()
    if not scale > 0:
        raise ValueError("No reference volume")
    if prob is not None:
        # Constant offsets cancel. For each column, bound the support
        # of the l2 probability error by its centred column norm.
        columns = []
        for col in zip(*projections, strict=True):
            centre = sum(col) / 7
            z = [x - centre for x in col]
            allowance = (sum(x * x for x in z)).sqrt() * error
            columns.append(
                [
                    sum(arb(p) * x for x, p in zip(z, row, strict=True))
                    + arb(0, allowance.upper())
                    for row in prob
                ]
            )
        projections = list(zip(*columns, strict=True))
    return {
        quad: arb_mat([delta(quad[0], j) for j in quad[1:]]).det() / (6 * scale.sqrt())
        for quad in combinations(range(len(projections)), 4)
    }


def det3(a, b, c):
    x, y, z = a
    return int(
        x * (b[1] * c[2] - b[2] * c[1])
        + y * (b[2] * c[0] - b[0] * c[2])
        + z * (b[0] * c[1] - b[1] * c[0])
    )


def cone_units(x):
    """Cone from the first site. Use each supporting polygon only once."""
    from fractions import Fraction

    points = range(len(x))
    faces = set()
    for i, j, k in combinations(points, 3):
        s = [det3(x[j] - x[i], x[k] - x[i], y - x[i]) for y in x]
        if s[0] and min(s) * max(s) == 0:
            faces.add(tuple(i for i, v in enumerate(s) if v == 0))
    answer = {}
    for face in sorted(faces):
        subtotal = Fraction()
        # Each supporting edge may contain extra collinear markers.
        # Its extreme pair is the only one containing every such marker.
        for i, j in combinations(face, 2):
            s = {k: det3(x[i], x[j], x[k]) for k in face}
            if min(s.values()) * max(s.values()) or not any(s.values()):
                continue
            if any((x[k] - x[i]) @ (x[k] - x[j]) > 0 for k, v in s.items() if v == 0):
                continue
            subtotal += Fraction(abs(sum(s.values())), len(face))
        answer["".join(str(i + 1) for i in face)] = str(subtotal)
    return answer, sum(Fraction(q) for q in answer.values())


def discrete(d):
    """Add the finite palette premise only after the unsnapped comparison."""
    inv = 1 / arb(5).sqrt()
    palette = [(m + n * inv, m, n) for m in range(37) for n in range(-30, 31, 2)]
    palette.sort(key=lambda v: float(v[0]))
    assert all(y[0] - x[0] > arb(".00588") for x, y in pairwise(palette))
    coeff = np.zeros((7, 7, 2), dtype=np.int64)
    for i, j in combinations(range(7), 2):
        candidates = [(m, n) for x, m, n in palette if d[i][j].overlaps(x)]
        if len(candidates) != 1:
            raise ValueError("Finite direction calibration fails or is unresolved")
        coeff[i, j] = coeff[j, i] = candidates[0]
    # Twice the measured Gram, in the basis 1, 1/sqrt(5). Guess integral
    # coordinates, then insist that every entry holds in exact arithmetic.
    twice = coeff[:, 0, None, :] + coeff[None, 0, :, :] - coeff
    axes = [1, 2, 6]
    gram = twice[:, :, 0] + twice[:, :, 1] / np.sqrt(5)
    trial = np.linalg.solve(gram[np.ix_(axes, axes)], gram[axes, :]).T
    if np.max(abs(trial)) > 100:
        raise ValueError("Outside the integer certificate budget")
    x = np.rint(trial).astype(np.int64)
    for m in twice.transpose(2, 0, 1):
        if not np.array_equal(m, x @ m[np.ix_(axes, axes)] @ x.T):
            raise ValueError("The proposed integral chart fails a measured distance")
    g = arb_mat(
        [[(int(a) + int(b) * inv) / 2 for a, b in twice[i, axes]] for i in axes]
    )
    if not g.det() > 0:
        raise ValueError("Singular spatial comparison")
    cones, units = cone_units(x)
    total = (g.det().sqrt() / 6) * units.numerator / units.denominator
    return {
        "coefficients": coeff.tolist(),
        "basis": [1, 2, 3, 7],
        "integral_coordinates": x.tolist(),
        "cones_in_basis_tetrahedra": cones,
        "basis_gram_determinant": float(g.det()),
        "volume": [float(total.lower()) - 1e-13, float(total.upper()) + 1e-13],
    }


def read(panel, data, motion):
    er, _ = reader.errors(data)
    d = [[arb(0) for _ in range(7)] for _ in range(7)]
    z = reader.signed(panel["range_counts"], data["range_trials"])
    for (i, j), x in zip(data["pairs"], 3 * data["degree"] ** 2 * z / 128, strict=True):
        d[i][j] = d[j][i] = arb(x, er)
    # Choose a well-resolved basis from measured squared distances only.
    choices = []
    for q in combinations(range(7), 4):
        h, *t = q
        g = arb_mat([[(d[i][h] + d[j][h] - d[i][j]) / 2 for j in t] for i in t])
        choices.append((float(g.det().lower()), q))
    det, ref = max(choices)
    if det <= 0:
        raise ValueError("No resolved basis")
    guides = contrast_table(d, ref)
    path = contrast_table(
        d, ref, motion["probabilities"], motion["probability_l2_error"]
    )
    return {
        "observer": panel["observer"],
        "reference": [i + 1 for i in ref],
        "seven_markers": hull(7, guides),
        "with_common_finite_directions": discrete(d),
        "five_means": hull(5, path),
    }


def make():
    data = json.loads(reader.INSTRUMENT.read_bytes())
    raw = reader.make()
    with ctx.workprec(120):
        return {
            "source": data["source"],
            "scope": "Volumes of the convex hulls of all seven calibrated sites and five mean positions on separate unmonitored releases, in cubic material units. Same joint risk as the scalar comparison. A hull of means is distinct from a mean volume of monitored positions.",
            "panels": [
                read(panel, data, motion)
                for panel, motion in zip(data["panels"], raw["panels"], strict=True)
            ],
        }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
