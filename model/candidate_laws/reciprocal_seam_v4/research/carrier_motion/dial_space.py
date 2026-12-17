"""Can the signed field comparison predict the two independent colour surveys?"""

import json
from collections import deque
from itertools import combinations

import numpy as np
from scipy.spatial import ConvexHull

from ...openwave.row_26 import survey_marks
from . import cell_space
from . import dial_field as d

N = d.NAMES
QT = tuple(combinations(range(10), 2))


def load(name):
    return json.loads((d.w.HERE / f"{name}.json").read_bytes())


def align(prompt, origin=0, omit=None):
    """Only signs and zeros. Incoming and outgoing order may differ at every station."""
    tab = np.sign(np.asarray(prompt).reshape(10, 3, 10, 3))
    graph = {}
    for i, j in QT:
        if omit == (i, j):
            continue
        cross = tab[i, :, j, :]
        if not np.array_equal(cross, tab[j, :, i, :].T):
            raise ValueError("Inconsistent reciprocal responses")
        for a, b, block in ((i, j, cross), (j, i, cross.T)):
            for c in range(3):
                if sorted(block[:, c].tolist()) == [-1, 1, 1]:
                    r = block[:, c].tolist().index(-1)
                    graph[a, b] = (r, c, block)
    # A two-slot leaf can be placed by a full-rank neighbour, without
    # completing its private transverse basis.
    edges = {tuple(sorted(x)) for x in graph}
    location = {origin: np.zeros(3, dtype=int)}
    frames = {origin: (1, np.arange(3))}
    queue = deque([origin])
    while queue:
        a = queue.popleft()
        sign, axes = frames[a]
        for (u, b), (r, c, block) in graph.items():
            if a != u:
                continue
            pos = location[a] + sign * np.eye(3, dtype=int)[axes[r]]
            if not np.array_equal(location.setdefault(b, pos), pos):
                raise ValueError("Contact loop does not close")
            if (b, a) not in graph:
                continue
            align = [None] * 3
            for j in range(3):
                if j == c:
                    align[j] = r
                else:
                    zero = np.flatnonzero(block[:, j] == 0)
                    if len(zero) != 1:
                        raise ValueError("Slot pairing unresolved")
                    align[j] = int(zero[0])
            if sorted(align) != [0, 1, 2]:
                raise ValueError("Incomplete comparison")
            candidate = axes[align]
            if b not in frames:
                frames[b] = (-sign, candidate)
                queue.append(b)
            if frames[b][0] != -sign or not np.array_equal(frames[b][1], candidate):
                raise ValueError("Handedness or slot mismatch")
    if len(location) != 10:
        raise ValueError("Unresolved marker")
    return np.stack([location[i] for i in range(10)]), sorted(
        N[i] + N[j] for i, j in edges
    )


def distances(z):
    v = z[:, None] - z[None]
    height = v.sum(-1) ** 2
    numerator = 3 * (v * v).sum(-1) - height
    assert not (numerator % 2).any()
    return numerator // 2, height


def control(survey):
    a = np.zeros((10, 10))
    for i, j in QT:
        a[i, j] = a[j, i] = survey[N[i] + N[j]]
    return a


def triads(d2):
    stars = d.contrasts(10)
    M = -stars @ d2 @ stars.T / 2
    diff = (stars[3] - stars[1]) / 5
    return {
        "star_gram": np.round(M, 10).tolist(),
        "star_rank": int(np.linalg.matrix_rank(M, tol=1e-9)),
        "shift_squared": float(-diff @ d2 @ diff / 2),
    }


def lever(panel, record):
    # Only the first two pooled measurements. No endpoint, standard,
    # direction or conditional range is opened here.
    from flint import arb

    p, q = panel["first_writes"][:2]
    epsilon = cell_space.errors(record)[0]

    def read(n):
        return arb(
            float(
                3 * record["degree"] ** 2 / 128 * (2 * n / record["range_trials"] - 1)
            ),
            epsilon,
        )

    x = read(p)
    h = 1 - (read(q) - x * (1 - x)) / (3 * x * x)
    return [float(h.lower()) - 1e-11, float(h.upper()) + 1e-11]


def shape(z, H):
    gram = np.eye(3) * (1.5 - 1.5 * H) + (1.5 * H - 0.5) * np.ones((3, 3))
    return z @ np.linalg.cholesky(gram)


def end_to_end():
    book = load("dial_field")
    raw = load("cell_probe")
    assert book["source"] == raw["source"]
    prompt = np.array(book["prompt_numerators"])
    nonzero = abs(prompt[prompt != 0])
    # Rooted at two independent trivalent homes. Open the direct YZ
    # response only after reconstructing the rest of the chart.
    result = []
    spectra = []
    for origin, p in zip((0, 5), raw["panels"], strict=True):
        z, e = align(prompt, origin, omit=(7, 9))
        signed, full = align(prompt, origin)
        if not np.array_equal(signed, z) or set(full) - set(e) != {"YZ"}:
            raise ValueError("Independent direct contact disagrees")
        C, U = distances(z)
        assert (C[6, 1], U[6, 1]) == (3, 0)
        h = lever(p, raw)
        ranges = np.sort(np.asarray([C + t * (U - C) for t in h]), axis=0)
        # The two active ends of YZ share a unit contact. Check its
        # colour signal directly in one direction on a separate copy.
        i, j = 7, 9
        mesh = load("dial_window")
        a, b = mesh["sites"][i], mesh["sites"][j]
        links = {x: r for x, *r in mesh["rows"]}
        slot = links[a].index(b)
        r = next(
            row
            for row in json.loads(d.guide_scale.OUT.read_bytes())["rows"]["1235"]
            if row[1] == a
        )
        assert r[12 + slot] != -128
        signs = survey_marks.signs(survey_marks.turn(r[3 + slot]))
        direct = float(-1.5 * survey_marks.cr.angles() @ signs)
        assert abs(direct - 1) < 1e-12
        # The unit step Gram follows from the port palette on the height box.
        g = (1 - 3 * np.array(h)) / 2
        choices = [
            v for v in (-1, -1 / np.sqrt(5), 1 / np.sqrt(5), 1) if g[1] <= v <= g[0]
        ]
        if len(choices) != 1:
            raise ValueError("Direction set does not resolve one inner product")
        H = (1 - 2 * choices[0]) / 3
        predicted = C + H * (U - C)
        spectra.append(predicted)
        before = shape(z, H)
        result.append(
            {
                "root": N[origin],
                "height_reference": p["observer"],
                "tree": e,
                "directions": z.tolist(),
                "direct_YZ": direct,
                "direct_signs": signs.tolist(),
                "height_squared": h,
                "range_intervals": {
                    N[i] + N[j]: ranges[:, i, j].tolist() for i, j in QT
                },
                "hull_cubic_material": float(ConvexHull(before).volume),
            }
        )
    np.testing.assert_allclose(*spectra, atol=1e-12)
    # Open the two independent previously recorded angular surveys last.
    actual = control(survey_marks.survey(True))
    alternative = control(survey_marks.survey(False))
    np.testing.assert_allclose(spectra[0], actual, rtol=0, atol=1e-11)
    for panel in result:
        for i, j in QT:
            l, h = panel["range_intervals"][N[i] + N[j]]
            assert l - 1e-10 <= actual[i, j] <= h + 1e-10
        panel["excluded_pairs_direct_source"] = [
            N[i] + N[j]
            for i, j in QT
            if abs(alternative[i, j] - spectra[0][i, j]) > 1e-9
        ]
    return {
        "source": book["source"],
        "scope": "Two transverse frames inferred from signs, plus either of two independent two-write calibrations of one height parameter. The direct extra edge checks closure, including the choice of polarity at Z. Contact length equality and additive transported displacement are hypotheses.",
        "min_nonzero_absolute_tap": float(nonzero.min() / book["prompt_denominator"]),
        "panels": result,
        "matched": triads(actual),
        "direct_source": triads(alternative),
        "direct_source_YZ_via_tree": float(alternative[7, 9]),
    }


if __name__ == "__main__":
    print(json.dumps(end_to_end(), indent=1, allow_nan=False))
