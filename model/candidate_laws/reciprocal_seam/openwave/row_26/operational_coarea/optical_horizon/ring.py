"""Use identical outside transmitters and three signed seam paths on every mask."""

from collections import Counter
import math
import numpy as np
import sympy as sp

from ..consensus_code.instrument import require
from ..consensus_code.optics import edge, loop
from .probe import profiles, recover, run_probes

# Listed in opposite-corner order. The arrow gives the readout sign.
PATHS = {
    59: (
        ((40, 43), (46, 64), (31, 28)),
        ((57, 54), (39, 36), (11, 10)),
        ((76, 79), (27, 24), (3, 0)),
    ),
    22: (
        ((28, 31), (5, 7), (100, 4)),
        ((2, 17), (5, 7), (100, 4)),
        ((23, 20), (86, 87), (88, 244)),
    ),
}


def outside_path(chart, face, chain, support):
    seams = {edge(chart, i): i for i in range(chart.S)}
    result = []
    f = face
    for a, b in chain:
        i = seams[min(a, b), max(a, b)]
        sign = 1 if a < b else -1
        require(chart.C[i, f] == sign, "Changed seam orientation")
        f = int(chart.minus[i] if sign == 1 else chart.plus[i])
        result.append((i, sign, f))
    require(not (chart.C[:, f].T @ chart.C[:, support]).nnz, "Reference is illuminated")
    return result


def reconstruct(counts, scale, owners):
    """No mask, charge, face weight, face labels or graph as input."""
    signals = [recover(row, owners, scale) for row in counts]
    require(len({s[0] for s in signals}) == 1, "Inconsistent gain")
    rho = signals[0][0] / 4
    require(rho > 0, "No gain")
    pattern = [(s[1], s[1] - s[2]) for s in signals]
    multiplicities = Counter(pattern)
    require(sorted(multiplicities.values()) == [1, 2], "No unique first moment")
    single = next(i for i, p in enumerate(pattern) if multiplicities[p] == 1)
    double = (single + 1) % 3
    require(signals[double] == signals[(single + 2) % 3], "Pair disagreement")
    r, s = sp.Matrix(pattern[single]), sp.Matrix(pattern[double])
    zs = (5 * r + 2 * s) / (28 * rho)
    zd = (r + 6 * s) / (28 * rho)

    def metric(k, z, w, beta):
        _, _, _, xx, yy, plus = signals[k]
        xy = (plus - xx - yy) / 2
        return (
            sp.Matrix([[xx, xy], [xy, yy]])
            + rho * (beta * w * w.T - (4 + beta) * z * z.T)
        ) / 2

    return (
        single,
        rho,
        [(zs, metric(single, zs, zd, 2)), (zd, metric(double, zd, zs, 1))],
    )


def outside(chart, center, coords, markers, stepper, banks):
    # Sort by the signed circulation, invariant even when face numbers change.
    ring = sorted(set(coords) - set(markers), key=lambda f: loop(chart, f))
    scale, orders = profiles({f: coords[f] for f in ring})
    # x-y alone separates all three masks at the first exterior receiver.
    scale[1] = math.lcm(*(int(sp.denom(coords[g][0] - coords[g][1])) for g in ring))
    orders[:, 1] = [int((coords[g][0] - coords[g][1]) * scale[1]) for g in ring]
    scale = [1] + scale[:5]
    orders = np.column_stack((np.ones(len(ring), dtype=int), orders[:, :5]))
    shots = []
    for f, chain in zip(markers, PATHS[center], strict=True):
        path = outside_path(chart, f, chain, ring)
        shots.append(
            run_probes(chart, stepper, ring, scale, orders, path, banks).tolist()
        )
    calibration = dict(
        paths=PATHS[center],
        columns=("1", "x", "x−y", "x²", "y²", "(x+y)²"),
        scales=scale,
        loops=[loop(chart, f) for f in ring],
        orders=orders.tolist(),
    )
    return calibration, shots, reconstruct(shots, scale, chart.owners)
