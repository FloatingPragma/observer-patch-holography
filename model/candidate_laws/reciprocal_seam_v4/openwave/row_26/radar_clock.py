"""Which endpoint clocks turn optical ranging into a fixed-volume area test?"""

from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

from flint import fmpz_mat
import numpy as np
import sympy as sp

from . import survey_rank as sr

OUT = Path(__file__).with_suffix(".json")
LAYOUT = "12356XY"
ORIGIN = "2"
CLOCKS = "156X"
CHORDS = ("12", "23")
FOUR = ("12", "16", "15", "2X")
STATIONS = "1356XY"
CLOCK_PATHS = ("21", "23", "2X", "2Y", "15", "16")
S = sqrt(5)
G = (1 + sr.H) * np.eye(3) - sr.H * np.ones((3, 3))
DET = (1 + sr.H) ** 2 * (1 - 2 * sr.H)
POINTS = {k: v - sr.points()[ORIGIN][1] for k, (_, v) in sr.points().items()}
PAIRS = tuple(sr.panel(LAYOUT)["weights"])
_, _w = sr.survey(LAYOUT)
WEIGHTS = {
    a + b: w for (a, b), w in zip(combinations(LAYOUT, 2), _w, strict=True) if w != 0
}
TIPS = np.array([20 + 8 * S, 10 + 4 * S, -(25 + 11 * S) / 4, (5 - S) / 4])
CROSS = np.array([40 + 16 * S, -10 - 4 * S, (55 + 21 * S) / 4, (5 - S) / 4])


TWO = np.array(
    [
        -(5 + 3 * S) / 2,
        -(15 + 5 * S) / 2,
        (25 + 11 * S) / 2,
        -(15 + 7 * S) / 2,
        (5 + S) / 2,
        -(5 + 3 * S) / 2,
        25 + 11 * S,
        5 + S,
    ]
)
ONE = np.array(
    [
        -5 - 2 * S,
        -(15 + 5 * S) / 2,
        -5 - S,
        (25 + 11 * S) / 2,
        -(15 + 7 * S) / 2,
        (5 + S) / 2,
        -(5 + 3 * S) / 2,
        (5 + S) / 2,
        30 + 12 * S,
    ]
)


def line(pair):
    a, b = pair
    return POINTS[b] - POINTS[a]


def square(pair):
    v = line(pair)
    return float(v @ G @ v)


def row(d):
    a, b, c = map(int, d)
    return [a * a, a * b, a * c, b * b, b * c, c * c]


def search(keys, vectors, endpoints=""):
    rows = {k: row(v) for k, v in zip(keys, vectors, strict=True)}
    target = [[1, 0, 0, 1, 0, 1], [0, 1, 1, 0, 1, 0]]
    base = []
    if endpoints:
        base = [list(map(int, POINTS[k])) + row(POINTS[k]) for k in endpoints]
        target = [[0] * 3 + r for r in target]
        rows = {k: [0] * 3 + r for k, r in rows.items()}
    for count in range(0, 5):
        ok = []
        for subset in combinations(keys, count):
            m = base + [rows[k] for k in subset]
            if fmpz_mat(m + target).rank() == fmpz_mat(m).rank():
                ok.append(subset)
        if ok:
            return ok
    raise ValueError("no four tests")


def layers():
    def sample(d):
        a, b, c = d
        return [1, a, b, c, a * a, a * b, a * c, b * b, b * c, c * c]

    matrix = sp.Matrix([sample(v) for v in POINTS.values()])
    assert matrix.rank() == 9
    hidden = sp.Matrix([0, 1, 1, 1, 1, 2, 2, 1, 2, 1])
    assert matrix * hidden == sp.zeros(10, 1)
    # Contrast with direct colour assignment of Z. Coordinates relative to 2.
    d = list(POINTS["Z"])
    phi = (1 + sp.sqrt(5)) / 2
    matrix[-1, :] = sp.Matrix(
        [sample((int(d[0]) - phi, int(d[1]) - phi, int(d[2]) - 2))]
    )
    return str(sp.expand(matrix.det()))


def read_clocks(echo):
    """Ratios on the six edges of a tree, normalized at 2."""
    clocks = {ORIGIN: 0.0}
    for path in CLOCK_PATHS:
        i, j = path
        clocks[j] = clocks[i] + (echo[path[::-1]] - echo[path]) / (2 * square(path))
    return clocks


def curvature(echo, radial):
    """Echo slopes use the first station's clock in each key."""
    clocks = read_clocks(echo)
    normal = {}
    reverse = []
    for pair in PAIRS:
        for k in (pair, pair[::-1]):
            if k in echo:
                normal[k] = echo[k] - 2 * square(pair) * clocks[k[0]]
        if (
            pair[::-1] in echo
            and pair not in CLOCK_PATHS
            and pair[::-1] not in CLOCK_PATHS
        ):
            reverse.append(abs(normal[pair] - normal[pair[::-1]]))
    t = sum(normal[k] * w for k, w in WEIGHTS.items())
    lap_origin = float(TIPS @ [clocks[k] for k in CLOCKS])
    q = [3 * ((echo[p] + echo[p[::-1]]) / 2 - radial[p]) / square(p) for p in CHORDS]
    lap = float(TWO @ ([clocks[k] for k in STATIONS] + q))
    opt = -6 * t / DET
    return dict(
        optical=opt,
        reciprocity=max(reverse, default=None),
        assumed_free=lap_origin,
        lap=lap,
        scalar=opt - 4 * lap,
        area=4 * pi * t / (5 * DET) + 8 * pi * lap / 15,
    )


def control(linear, q, section, move):
    """Unit radius. Build raw squared echoes from an optical normal metric."""

    def n(v):
        return float(linear @ v + v @ q @ v)

    clocks = {k: n(v) for k, v in POINTS.items()}
    echo = {}
    physical = {}
    for pair in PAIRS:
        a, b = pair
        u, v = POINTS[a], POINTS[b]
        # Physical orthonormal cross product of the calibrated vectors.
        bmat = np.linalg.cholesky(G)
        cross = np.cross(u @ bmat, v @ bmat)
        optical = 2 * (u - v) @ G @ (move[a] - move[b]) - cross @ section @ cross / 3
        d = square(pair)
        echo[pair] = optical + 2 * d * clocks[a]
        echo[pair[::-1]] = optical + 2 * d * clocks[b]
        # Simpson is exact through degree three.
        mean = (n(u) + 4 * n((u + v) / 2) + n(v)) / 6
        physical[pair] = optical + 2 * d * mean
    obs = curvature(echo, physical)

    # Two alternatives at the same blank, under different clock budgets.
    def chord(p):
        return 3 * ((echo[p] + echo[p[::-1]]) / 2 - physical[p]) / square(p)

    obs["one"] = float(ONE @ ([clocks[k] for k in "13456XYW"] + [chord("12")]))
    obs["four"] = float(CROSS @ [chord(p) for p in FOUR])
    assert max(abs(obs[k] - obs["lap"]) for k in ("one", "four")) < 1e-10
    truth = 2 * np.trace(section) - 8 * np.trace(np.linalg.solve(G, q))
    assert abs(obs["scalar"] - truth) < 1e-10 and obs["reciprocity"] < 1e-12
    return dict(
        physical_scalar=float(truth),
        clocks=clocks,
        echo=echo,
        proper={k: physical[k] for k in CHORDS},
        **obs,
    )


def cases():
    z = np.zeros(3)
    zero = np.zeros((3, 3))
    move = {
        k: np.array([i % 3 - 1, 1 - 2 * (i % 2), i / 4]) * 0.1
        for i, k in enumerate(sr.ALL)
    }
    # Geodesic centre, local static de Sitter derivative and a purely
    # conformal perturbation hidden at all endpoints.
    return dict(
        motion=control(z, zero, zero, move),
        de_sitter=control(z, -G / 2, -np.eye(3), move),
        hidden=control(np.ones(3), np.ones((3, 3)), zero, move),
        anisotropic=control(
            np.array([0.2, -0.6, 0.7]),
            np.diag([0.3, 0.2, -0.4]),
            np.array([[1, 0.1, -0.3], [0.1, -2, 0.8], [-0.3, 0.8, 1.2]]),
            move,
        ),
    )


def slopes():
    """The subset of directed timing settings used by the decoder."""
    return sorted(set(PAIRS) | set(CLOCK_PATHS) | {k[::-1] for k in CLOCK_PATHS})


def errors():
    # Exact linear propagation of independent worst-case marginal bounds.
    t = {k: 0.0 for k in slopes()}
    d = {k: 0.0 for k in CHORDS}
    out = {}
    for kind, table in (("half_echo", t), ("proper", d)):
        for k in table:
            table[k] = 1
            out.setdefault(kind, {})[k] = float(curvature(t, d)["area"])
            table[k] = 0
    return out


def report():
    return dict(
        manifest=json.loads(sr.OUT.read_text())["manifest"],
        raw_area_weights=errors(),
        visible_tip_sets=search(sr.ALL, POINTS.values()),
        visible_chord_sets=search(PAIRS, map(line, PAIRS)),
        minimum_with_clocks={
            keys: search(PAIRS, map(line, PAIRS), keys)
            for keys in (LAYOUT, LAYOUT + "4W", sr.ALL)
        },
        one_weights=ONE.tolist(),
        two_weights=TWO.tolist(),
        hidden_laplacian=30 + 12 * S,
        direct_det=layers(),
        tip_weights=TIPS.tolist(),
        four_weights=CROSS.tolist(),
        area_gain_optical=float(4 * pi / (5 * DET) * sum(map(abs, WEIGHTS.values()))),
        area_gain_clocks=float(8 * pi / 15 * abs(TIPS).sum()),
        area_gain_four=float(8 * pi / 15 * 3 * abs(CROSS).sum()),
        controls=cases(),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
