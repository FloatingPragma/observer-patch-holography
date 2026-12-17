"""Check the point criterion, match the bearings and bound the tetrahedron ratios."""

import json
from itertools import combinations, permutations
from math import exp, sqrt

import numpy as np

from . import focus_source as src
from . import joined_motion as joint
from . import rim_reading as read
from .registration import HERE, digest

DATA = HERE / "rim_pairs.json"
EPS = 1e-8
PRODUCT = 6e-10
POSITION = 0.00004
PAIR = 0.000034


def verify_pairs(raw, surveys):
    n = raw["attempts"]
    assert n == 2**68
    matrix = np.zeros((10, 10))
    for count, (i, j) in zip(raw["products"], read.PAIRS, strict=True):
        g, h = surveys["C"]["idle"][i], surveys["D"]["idle"][j]
        m = (2 * count - n) / n
        s = 8 * (1 - 5 * m / (g * h))
        assert 0 <= count <= n and abs(8 - s) < 8.1
        assert (40 * PRODUCT + 8.1 * (g + h + EPS) * EPS) / (
            (g - EPS) * (h - EPS)
        ) < PAIR
        matrix[i, j] = matrix[j, i] = s
    assert max(abs(matrix.diagonal())) < 3e-6
    return matrix


def matching(s):
    # Infer the centre and match the other four without any coordinates.
    # A common additive offset at either cut cancels in the point model.
    labels = []
    for k in (0, 1):
        z = s[k::2, k::2]
        spread = np.ptp(z[~np.eye(5, dtype=bool)].reshape(5, 4), axis=1)
        candidates = np.flatnonzero(spread < 2 * PAIR)
        assert len(candidates) == 1 and np.sort(spread)[1] > 4 * PAIR
        labels.append(int(candidates[0]))
    assert labels[0] == labels[1]
    others = [i for i in range(5) if i != labels[0]]
    pairs = s[np.ix_([2 * i for i in others], [2 * i + 1 for i in others])]
    scores = sorted(
        (max(row[j] for row, j in zip(pairs, perm, strict=True)), perm)
        for perm in permutations(range(4))
    )
    assert scores[1][0] - scores[0][0] > 2 * PAIR
    return labels[0], list(scores[0][1]), scores[0][0], scores[1][0]


def size(vertices):
    edges = vertices[1:] - vertices[0]
    volume = abs(np.linalg.det(edges)) / 6
    area = sum(
        np.linalg.norm(np.cross(y - x, z - x)) / 2
        for x, y, z in combinations(vertices, 3)
    )
    # Singular values bound all edges stacked at any of the four vertices.
    smallest = min(
        np.linalg.svd(np.delete(vertices - v, k, axis=0), compute_uv=False)[-1]
        for k, v in enumerate(vertices)
    )
    return np.array([volume, area]), smallest


def geometry(result, s):
    y = np.array(result["points"]).reshape(5, 2, 3)
    c = result["centre"]
    a = np.delete(y, c, axis=0)
    vec = a - y[c]
    radii = np.linalg.norm(vec, axis=2)
    small, big = [size(a[:, k]) for k in (0, 1)]
    assert small[1] > 0.023 and big[1] > 0.046
    ratio = big[0] / small[0]
    relative = 2 * sqrt(3) * POSITION / np.array([small[1], big[1]])
    lo, hi = relative
    lower = ratio * ((1 - hi) / (1 + lo)) ** np.array([3, 2])
    upper = ratio * ((1 + hi) / (1 - lo)) ** np.array([3, 2])
    assert lower[0] > 7.78 and upper[0] < 8.23
    assert lower[1] > 3.92 and upper[1] < 4.08
    forecast = np.array(result["point_squares"])
    error = max(abs(np.array([s[i, j] for i, j in read.PAIRS]) - forecast))
    assert error < PAIR + 2 * POSITION * (2 * np.sqrt(forecast.max()) + 2 * POSITION)
    return {
        "max_pair_residual": error,
        "max_centre_motion": np.linalg.norm(y[c, 1] - y[c, 0]),
        "max_radius_error": abs(radii - [0.02, 0.04]).max(),
        "max_doubling_error": np.linalg.norm(vec[:, 1] - 2 * vec[:, 0], axis=1).max(),
        "inner_volume_area": small[0].tolist(),
        "outer_volume_area": big[0].tolist(),
        "ratios": ratio.tolist(),
        "lower": lower.tolist(),
        "upper": upper.tolist(),
    }


def make():
    data = json.loads(DATA.read_bytes())
    signs = json.loads(read.DATA.read_bytes())
    for k in ("manifest_sha256", "holders", "registration_sha256", "program_sha256"):
        assert signs[k] == data[k]
    assert data["forecast_sha256"] == digest(read.PLAN)
    plan = json.loads(read.PLAN.read_bytes())
    assert plan["signs_sha256"] == digest(read.DATA)
    assert sqrt(3) * 16.1 * EPS / (0.022 - EPS) / sqrt(1 - 2 * read.r.Q) < POSITION
    surveys = plan["surveys"]
    s = verify_pairs(data, surveys)
    centre, match, win, second = matching(s)
    assert all(g["centre"] == centre for g in surveys.values())
    assert match == list(range(4))
    d = src.matrix()
    u, b = joint.align(*(joint.points(d, src.ANCHORS[l], d) for l in "DC"))
    delta = np.array(surveys["D"]["points"]) @ u + b - surveys["C"]["points"]
    assert np.linalg.norm(delta, axis=1).max() < 2 * POSITION
    return {
        "manifest_sha256": data["manifest_sha256"],
        "forecast_sha256": digest(read.PLAN),
        "pairs_sha256": digest(DATA),
        "centre_zero_based": centre,
        "pairing": match,
        "first_and_second_cost": [win, second],
        "max_self": abs(s.diagonal()).max(),
        "max_frame_error": np.linalg.norm(delta, axis=1).max(),
        "sign_risk": 200 * exp(-(2**59) * (EPS - 1e-10) ** 2),
        "product_risk": 110 * exp(-(2**67) * (PRODUCT - 1e-12) ** 2),
        "geometry": {l: geometry(g, s) for l, g in surveys.items()},
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
