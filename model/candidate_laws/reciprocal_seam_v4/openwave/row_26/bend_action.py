"""Four visits on the six occupied holders. Link momentum and vertex work."""

from pathlib import Path
import json
import numpy as np

from . import steady_strain

OUT = Path(__file__).with_suffix(".json")
HOLDERS = [288, 291, 290, 481, 483, 480]
MANIFEST = "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
# In units of the independently surveyed a along x and b along y.
DISPLACEMENTS = np.array([[1, -1], [1, -1], [1, 1], [-1, 1], [-1, 0]])
V = np.array([0, 0, -1 - 1j, 1 - 1j, 3 + 1j, 1 + 1j]) / 4


def launch(sign, phase=1):
    """One marker at 0 against the back-propagated terminal 5 mode."""
    return (np.eye(6)[0] + sign * phase * V) / np.sqrt(2)


def turn(x, e):
    """Ordinary registered exchange on a single marker, omitting common phase."""
    y = x.copy()
    v = (1 + 1j) * (x[e] - x[e + 1]) / 2
    y[e] -= v
    y[e + 1] += v
    return y


def edge(j, t):
    """Pair of holder j, or a virtual index on a wait. B first."""
    return j - (j - t) % 2


def raw(sign, phase=1):
    """Common-random-basis match probabilities. Each setting uses fresh copies."""
    # Keep squared norm 2 to preserve exact dyadic calculations.
    x = np.eye(6)[0] + sign * phase * V

    def same(y, e):
        diff = y[e] - y[e + 1]
        return (1 - (diff.real**2 + diff.imag**2) / 4) / 2

    pairs, triples = [], []
    for t in range(10):
        pairs.append([same(x, e) for e in range(t % 2, 5, 2)])
        if t < 4:
            row = []
            for j in range(1, 5):
                active = edge(j, t)
                row.append(same(turn(x, active), 2 * j - 1 - active))
            triples.append(row)
        for e in range(t % 2, 5, 2):
            x = turn(x, e)
    return dict(active=pairs, after_isolated=triples)


def reading(data):
    p = np.zeros((len(data["active"]), 5))
    for t, row in enumerate(data["active"]):
        p[t, t % 2 :: 2] = 1 - 2 * np.array(row)
    twice_second = 2 * (1 - 2 * np.array(data["after_isolated"]))
    d = p[:4]
    at_site = np.pad(d, ((0, 0), (0, 1))) + np.pad(d, ((0, 0), (1, 0)))
    q = at_site.copy()
    q[:, 1:-1] += twice_second
    # End scores are 2p even at a wait. The preceding B
    # preserves its own active pair sign until A starts.
    for t in range(4):
        q[t, [0, 5]] = 2 * p[t - t % 2, [0, 4]]
    x = q - at_site
    current = -np.diff(x, axis=1)
    for t in range(4):
        current[t, t % 2 :: 2] = 0
    stress = q[1:] - at_site[:-1] - at_site[1:]
    return p, q, current, stress


def combined_price(clock, vertex, flow):
    """Single linear response on active visits. Scale by pi/8 for radians.

    The arrays multiply q, T and J respectively. Test the first T only
    after a previous visit. An n-visit request uses n+6 active layers.
    """
    n = len(clock)
    if clock.shape != (n, 6) or vertex.shape != (n, 6) or flow.shape != (n, 5):
        raise ValueError("six holder and five link weights per visit required")
    if vertex[0].any():
        raise ValueError("a previous visit is needed")
    fields = np.zeros((3, n, 6))
    fields[0] = clock + vertex
    for t in range(n):
        for j in range(6):
            sigma = 1 if edge(j, t) == j - 1 else -1
            fields[2, t, j] = -sigma * fields[0, t, j]
            if sigma == 1 and j < 5:
                fields[2, t, j] -= 2 * flow[t, j]
    w = 4 * steady_strain.weights(fields, first="B")
    for t in range(1, n):
        for age in (t - 1, t):
            for j in range(6):
                e = edge(j, age)
                if 0 <= e < 5:
                    w[age, e] -= vertex[t, j]
    return w


def price(j, t, *, stress=True):
    """Coefficients on active prices for vertex stress or right-face current."""
    h = np.zeros((t + 1, 6))
    v = np.zeros_like(h)
    f = np.zeros((t + 1, 5))
    (v if stress else f)[t, j] = 1
    return combined_price(h, v, f)


# Display values from survey_kernel. The argument holds for any L < 0 < U.
HEIGHTS = (-0.32143827981938045, 0.0627077719328639)


def two_planes(clock, vertex, flow, *, heights=HEIGHTS):
    """A common profile translates holders and link midpoints together."""
    lower, upper = heights
    if not np.isfinite(heights).all() or not lower < 0 < upper:
        raise ValueError("two finite heights on opposite sides required")
    weights = np.array([upper, -lower]) / (upper - lower)
    return combined_price(
        *(np.tensordot(weights, x, axes=1) for x in (clock, vertex, flow))
    )


def arms(phase):
    data = [raw(s, phase) for s in (1, -1)]
    plus, minus = map(reading, data)
    _, q, current, stress = [a - b for a, b in zip(plus, minus, strict=True)]
    impulses = np.diff(np.pad(DISPLACEMENTS, ((1, 1), (0, 0))), axis=0)
    return dict(
        plus=data[0],
        minus=data[1],
        score=q.tolist(),
        flow=current.tolist(),
        vertex=stress.tolist(),
        support_on_material_ab=(stress[:, :, None] * impulses).tolist(),
    )


def report():
    return dict(
        holders=HOLDERS,
        release="20261203-electric-seams-v1",
        level=4,
        seed=2026120113,
        manifest_sha256=MANIFEST,
        displacements_ab=DISPLACEMENTS.tolist(),
        first="B",
        matched=arms(1),
        quadrature=arms(1j),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
