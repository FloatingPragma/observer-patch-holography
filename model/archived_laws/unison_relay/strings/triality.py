"""Finite rotations on the eight remaining angular channels of Relay's bearing fit."""

from collections import Counter
from itertools import combinations_with_replacement, permutations, product
import json

import numpy as np

from ..exchange import bearing_runs as runs, chart
from ..radar import support

IDENTITY = tuple(range(12))


def compose(a, b):
    return tuple(a[i] for i in b)


def rotations(v, g):
    """A permutation preserving the Gram matrix is determined by one triangle."""
    faces = [
        (a, b, c)
        for a, b, c in permutations(range(12), 3)
        if min(g[a, b], g[b, c], g[c, a]) == support.C
    ]
    if len(faces) != 120:
        raise ValueError("triangle count")
    base = faces[0]
    ref = np.linalg.det(v[list(base)])
    if abs(ref) < 0.5:
        raise ValueError("degenerate triangle")
    proper = set()
    for target in faces:
        index = {tuple(row): i for i, row in enumerate(g[:, target])}
        if len(index) != 12:
            raise ValueError("ambiguous corner")
        p = tuple(index[tuple(row)] for row in g[:, base])
        np.testing.assert_array_equal(g[np.ix_(p, p)], g)
        if np.linalg.det(v[list(target)]) * ref > 0:
            proper.add(p)
    if len(proper) != 60:
        raise ValueError("rotation count")
    return sorted(proper)


def order(p):
    q = IDENTITY
    for n in range(1, 6):
        q = compose(q, p)
        if q == IDENTITY:
            return n
    raise ValueError("order")


def generators(group):
    for a, b in product(group, repeat=2):
        if (order(a), order(b), order(compose(a, b))) != (2, 3, 5):
            continue
        closure = {IDENTITY}
        while True:
            step = {compose(w, gen) for w in closure for gen in (a, b)}
            if step <= closure:
                break
            closure |= step
        if closure == set(group):
            return [list(a), list(b)]
    raise ValueError("no triangle presentation")


# a + b φ, where φ² = 1 + φ
def mul(x, y):
    a, b = x
    c, d = y
    return a * c + b * d, a * d + b * c + b * d


def characters(g, p):
    """Traces on the slow, even nonconstant, fast odd and remaining bands."""
    diag = Counter(g[i, j] for i, j in enumerate(p))
    f, opposite = diag[1], diag[-1]
    h = diag[support.C] - diag[-support.C]
    # The 3-dimensional projector is G/4.
    a, b = 5 * (f - opposite) - h, 2 * h
    if a % 20 or b % 20 or (f + opposite) % 2:
        raise ValueError("nonintegral character")
    slow = (a // 20, b // 20)
    even = ((f + opposite) // 2 - 1, 0)
    eight = (f - 1 - slow[0], -slow[1])
    fast = (eight[0] - even[0], eight[1])
    return slow, even, fast, eight


# 2 cos(2πj/n) for j = 0,...,floor(n/2).
PAIR = {
    1: ((2, 0),),
    2: ((2, 0), (-2, 0)),
    3: ((2, 0), (-1, 0)),
    5: ((2, 0), (-1, 1), (0, -1)),
}


def spin(n, chi):
    candidates = [
        x
        for x in combinations_with_replacement(range(len(PAIR[n])), 4)
        if tuple(sum(PAIR[n][j][k] for j in x) for k in (0, 1)) == chi
    ]
    if len(candidates) != 1 or candidates[0][0] != 0:
        raise ValueError("plane angles")
    x = candidates[0]
    # For odd order take the unique lift preserving order. For the
    # involution either sign works, and the two spectra coincide.
    signs = [sum(x) % 2] if n % 2 else [0, 1]
    vector = sorted((s * 2 * j) % (2 * n) for s in (-1, 1) for j in x)
    for shift in signs:
        if (sum(x) + n * shift) % 2:
            raise ValueError("lift order")
        for parity in (0, 1):
            weights = sorted(
                (sum(a * j for a, j in zip(e, x, strict=True)) + n * shift) % (2 * n)
                for e in product((-1, 1), repeat=4)
                if e.count(-1) % 2 == parity
            )
            if weights != vector:
                raise ValueError("unequal half-spin spectrum")
    return dict(
        plane_turn_numerators=list(x),
        allowed_lift_signs=[(-1) ** s for s in signs],
        common_exponents_mod_2n=vector,
    )


def exact(group, g, faces):
    homes = {frozenset(row) for row in faces}
    classes = Counter()
    for p in group:
        image = {f: frozenset(p[i] for i in f) for f in homes}
        if set(image.values()) != homes:
            raise ValueError("changed home set")
        fixed = sum(f == target for f, target in image.items())
        classes[(order(p), *characters(g, p), fixed)] += 1
    rows = []
    totals = [[0, 0] for _ in range(7)]
    for (n, slow, even, fast, eight, fixed), size in sorted(classes.items()):
        rows.append(
            dict(
                order=n,
                size=size,
                fixed_homes=fixed,
                slow=list(slow),
                five=list(even),
                other_three=list(fast),
                eight=list(eight),
                **spin(n, eight),
            )
        )
        moments = [mul(x, x) for x in (slow, even, fast, eight)]
        moments.append(mul(moments[-1], eight))
        moments.extend(mul((fixed, 0), x) for x in (even, fast))
        for total, moment in zip(totals, moments, strict=True):
            for k in range(2):
                total[k] += size * moment[k]
    if any(b or a % 60 for a, b in totals):
        raise ValueError("invariant rank")
    return dict(
        generators=generators(group),
        classes=rows,
        invariant_dimensions=dict(
            zip(
                (
                    "End_slow",
                    "End_five",
                    "End_other_three",
                    "End_eight",
                    "trilinear",
                    "five_in_homes",
                    "other_three_in_homes",
                ),
                [a // 60 for a, _ in totals],
                strict=True,
            )
        ),
    )


def response(group, g, delta, half):
    y, _, lap = chart.fit(delta[:, 0], delta[:, 1])
    _, basis = np.linalg.eigh(lap)
    sign = np.sign(basis[:, 0])
    measured = y * sign
    # Register the two nonzero signed corners of each positive launch.
    pulses = np.rint(3 * measured).astype(int)
    np.testing.assert_allclose(3 * measured, pulses, atol=1e-10, rtol=0)
    labels = {}
    for j, row in enumerate(pulses):
        if sorted(row.tolist()) != [-1] + [0] * 10 + [1]:
            raise ValueError("unit difference")
        for s in (-1, 1):
            labels[tuple(s * row)] = j, s
    if len(labels) != 48:
        raise ValueError("duplicate launch")
    # Compare only entries which are measured in both positions. Each
    # unrotated edge also has to be a measured launch to fix its orientation.
    electric = half[:, :, support.EDGES]
    count = 0
    residual = unsigned = 0.0
    for p in group:
        subset, image, orientation = [], [], []
        inverse = np.argsort(p)
        for j, row in enumerate(pulses):
            key = tuple(row[inverse])
            if key in labels:
                k, s = labels[key]
                subset.append(j)
                image.append(k)
                orientation.append(s)
        u = np.array(orientation)
        raw = electric[subset][:, :, subset]
        before = raw * u[:, None, None] * u[None, None, :]
        after = electric[image][:, :, image]
        if p != IDENTITY:
            count += after.size
            residual = max(residual, float(abs(before - after).max()))
            unsigned = max(unsigned, float(abs(raw - after).max()))
    # Check that the angular operator actually selects these subspaces.
    antipodes = np.eye(12)[g.argmin(axis=1)]
    slow = g / 4
    even = (np.eye(12) + antipodes) / 2 - np.ones((12, 12)) / 12
    fast = (np.eye(12) - antipodes) / 2 - slow
    err = max(
        abs(projector - (sign[:, None] * part) @ (sign[:, None] * part).T).max()
        for projector, part in zip(
            (slow, even, fast),
            (basis[:, 1:4], basis[:, 4:9], basis[:, 9:]),
            strict=True,
        )
    )
    singular = np.linalg.svd(y @ basis[:, 4:], compute_uv=False)
    if max(err, residual) > 1e-9:
        raise ValueError("failed covariance")
    return dict(
        projector_error=float(err),
        launch_singular_values=singular.tolist(),
        measured_rank=int((singular > 1e-8).sum()),
        rotated_close_entries=count,
        rotated_close_error=residual,
        ignoring_orientation_error=unsigned,
    )


def hand_panel():
    # Load the same signed pairs again, taking only the delivered hand channel.
    h = np.array(
        [
            hand[: support.LAST]
            for key, (_, _, hand) in runs.load()
            if key.startswith("sweep-")
        ]
    )
    return dict(
        active_first=int(np.count_nonzero(h[:, 0])),
        active_later_through_25=int(np.count_nonzero(h[:, 1:])),
        differing_paired_entries=int(np.count_nonzero(h[1::2] != h[::2])),
    )


def report():
    source, faces, delta, half, _ = support.histories()
    v, g, _, err = support.recover(delta)
    group = rotations(v, g)
    return dict(
        source=source,
        gram_error=err,
        rotations=len(group),
        response=response(group, g, delta, half),
        hand=hand_panel(),
        **exact(group, g, faces),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
