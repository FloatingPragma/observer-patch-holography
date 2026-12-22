"""Declared sector sources and the mean-edge convex reconstruction (stdlib)."""

from math import cos, pi, sin, sqrt

CENTER = 45 / 32
POLAR_GAIN = 9 / 160
BELT_GAIN = 9 / 640
REFERENCE = (0.4, -0.2, 0.0, 0.125, 0.0)
DELTAS = (-1 / 32, -1 / 64, 1 / 64, 1 / 32)


def lengths(a, b, d):
    return CENTER + POLAR_GAIN * a, CENTER + POLAR_GAIN * b, CENTER + BELT_GAIN * d


def reference_volume():
    return geometry(*lengths(*REFERENCE[:3]))[1]


def geometry(upper, lower, middle):
    radius = middle / (2 * sin(pi / 5))
    base = 5 * radius**2 * sin(2 * pi / 5) / 2
    areas = [sqrt(length**2 - middle**2 / 4) for length in (upper, lower, middle)]
    caps = [sqrt(length**2 - radius**2) for length in (upper, lower, middle)]
    area = 5 * sqrt(3) * middle**2 + 5 * middle / 2 * (sum(areas[:2]) - 2 * areas[2])
    volume = 5 * (3 + sqrt(5)) * middle**3 / 12 + base / 3 * (
        sum(caps[:2]) - 2 * caps[2]
    )
    return area, volume


def setting(arm, t):
    a, b, d, theta, hidden = REFERENCE
    if arm == "uniform":
        return (0.0,) * 5
    if arm == "parity":
        theta += t
    elif arm == "hidden":
        hidden += t
    elif arm in ("pole", "belt"):
        if arm == "pole":
            a += t
        else:
            d += t
        upper, _, middle = lengths(a, b, d)
        radius = middle / (2 * sin(pi / 5))
        base = 5 * radius**2 * sin(2 * pi / 5) / 2
        regular = 5 * (3 + sqrt(5)) * middle**3 / 12
        lower_height = (
            3 * (reference_volume() - regular) / base
            + 2 * sqrt(middle**2 - radius**2)
            - sqrt(upper**2 - radius**2)
        )
        assert lower_height > 0
        b = (sqrt(radius**2 + lower_height**2) - CENTER) / POLAR_GAIN
    elif arm != "ordinary":
        raise ValueError(arm)
    return a, b, d, theta, hidden


def arms():
    yield "ordinary", 0.0
    yield "uniform", 0.0
    for name in ("pole", "belt", "parity", "hidden"):
        for t in DELTAS:
            yield name, t


def group(edge):
    return 0 if 0 in edge else 1 if 3 in edge else 2


def basis(word, edges, visible):
    sign = [1 - 2 * ((word >> i) & 1) for i in range(12)]
    sums = [0, 0, 0]
    for a, b in edges:
        sums[group((a, b))] += sign[a] * sign[b]
    parity = 1 - 2 * (sum((word >> i) & 1 for i in visible) % 2)
    return (sums[0] / 5, sums[1] / 5, sums[2] / 20, parity, sign[4])


def compress(word, visible):
    return sum(((word >> i) & 1) << j for j, i in enumerate(visible))


def distribution(coefficients, features):
    return [
        (1 + sum(c * v for c, v in zip(coefficients, row, strict=True))) / 4096
        for row in features
    ]


def cap_vertices(upper, lower, middle):
    radius = middle / (2 * sin(pi / 5))
    height = sqrt(middle**2 - 4 * radius**2 * sin(pi / 10) ** 2) / 2
    points = []
    for offset, level in ((0, height), (1, -height)):
        for i in range(5):
            q = (2 * i + offset) * pi / 5
            points.append((radius * cos(q), radius * sin(q), level))
    points.extend(
        [
            (0, 0, height + sqrt(upper**2 - radius**2)),
            (0, 0, -height - sqrt(lower**2 - radius**2)),
        ]
    )
    return points
