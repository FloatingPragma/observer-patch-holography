"""Two conditional spatial calibrations of the same local payments on Duet."""

from itertools import combinations
import json
from math import asin, exp, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as duet
from ..openwave.row_04 import pulse
from ..receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def bearings(records=None):
    """Use reported neighbour contacts. Check their reuse on the full law."""
    reports, delivery = pulse.delivered() if records is None else records
    edges = {tuple(sorted(homes)) for moved, homes, *_ in reports if not moved}
    assert delivery["recipients"] == 20 and len(edges) == 30
    graph = duet.graph()
    mesh, _, _ = graph
    assert edges == set(map(tuple, mesh.pair.tolist()))
    neighbours = [[j for j in range(20) if tuple(sorted((i, j))) in edges] for i in range(20)]
    assert all(len(row) == 3 for row in neighbours)
    laplace = 3 * np.eye(20)
    for i, j in edges:
        laplace[i, j] = laplace[j, i] = -1
    eig, modes = np.linalg.eigh(laplace)
    assert abs(eig[0]) < 1e-12 and eig[4] > 1
    np.testing.assert_allclose(eig[1:4], 3 - sqrt(5), atol=1e-12, rtol=0)
    n = modes[:, 1:4] * sqrt(20 / 3)
    np.testing.assert_allclose(np.linalg.norm(n, axis=1), 1, atol=1e-12, rtol=0)
    cosines = [n[i] @ n[j] for i, j in edges]
    np.testing.assert_allclose(cosines, sqrt(5) / 3, atol=1e-12, rtol=0)
    return graph, neighbours, n


def face_test(law, midpoints, pairs, n, curvature):
    """Use the same face membership question under both continuations."""
    k = sqrt(curvature)
    r2 = np.sum(midpoints**2, axis=1)
    rows = []
    for homes in law.face_homes:
        centre = np.mean(n[list(homes)], axis=0)
        c2 = centre @ centre
        angle = curvature * (midpoints @ centre) + np.sqrt((1 - curvature * r2) * (1 - curvature * c2))
        distances = np.arccos(angle) / k
        inside = np.array(
            [
                i in homes and j in homes and abs(r - 2 / 3) < 1e-12
                for (i, j), r in zip(pairs, r2, strict=True)
            ]
        )
        rim = (asin(k) - asin(k * sqrt(c2))) / k
        assert inside.sum() == 5 and rim > 0.27
        assert np.max(distances[inside]) < 0.22 < 0.27 < np.min(distances[~inside])
        rows.append([np.max(distances[inside]), np.min(distances[~inside]), rim])
    assert len(rows) == 12
    np.testing.assert_allclose(rows, np.tile(rows[0], (12, 1)), atol=1e-12, rtol=0)
    return dict(
        curvature=round(curvature, 12),
        farthest_inside=round(float(rows[0][0]), 10),
        nearest_outside=round(float(rows[0][1]), 10),
        to_rim=round(float(rows[0][2]), 10),
    )


def collect(records=None):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph, neighbours, n = bearings(records)
    law = duet.ExponentialRepair(np.ones(20, int), *graph)
    rates = []
    for half_units in [6, 7]:
        law.reserve2[:] = half_units
        rates.append(law.readiness_amplitudes(law.store_levels(0))[0][3])
    z = rates[1] / rates[0]
    assert abs(z - exp(-1 / 32)) < 1e-12
    pairs = list(combinations(range(20), 2))
    b = 1 - 4.5 * (1 - sqrt(5) / 3) ** 2
    midpoints = []
    closing = 0
    for i, j in pairs:
        p, d = (n[i] + n[j]) / 2, (n[i] - n[j]) / 2
        midpoints.append(p)
        moves = [(a, c, c == other) for a, other in ((i, j), (j, i)) for c in neighbours[a]]
        closing += sum(stop for _, _, stop in moves)
        steps = np.array([(n[c] - n[a]) / 2 for a, c, _ in moves])
        weights = np.array([z if stop else 1.0 for _, _, stop in moves])
        corrected = weights * [1 / z if stop else 1.0 for _, _, stop in moves]
        mean = np.average(steps, axis=0, weights=corrected)
        pp = np.outer(p, p)
        base = np.eye(3) - b * np.outer(d, d)
        for centred, k in [(False, b), (True, 1.0)]:
            x = steps - mean if centred else steps
            moment = 18 * x.T @ (corrected[:, None] * x) / sum(corrected)
            np.testing.assert_allclose(moment, base - k * pp, atol=1e-12, rtol=0)
        np.testing.assert_allclose(mean, -(3 - sqrt(5)) * p / 6, atol=1e-12, rtol=0)
    assert closing == 60
    midpoints = np.asarray(midpoints)
    radii, counts = np.unique(np.round(np.sum(midpoints**2, axis=1), 10), return_counts=True)
    assert counts.tolist() == [10, 30, 60, 60, 30]
    return dict(
        contacts_from=pulse.JOURNAL_HASH,
        pairs=len(pairs),
        directed_moves=6 * len(pairs),
        closing_moves=closing,
        relative_rate=round(float(z), 12),
        squared_radii=radii.tolist(),
        multiplicity=counts.tolist(),
        charts=[face_test(law, midpoints, pairs, n, k) for k in [b, 1.0]],
    )


def verify(records=None):
    result = collect(records)
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Duet geometry receipt changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
