"""Shared native operators and declared independent clock/phase instruments."""

import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6]))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

EDGES = sorted(law.LABELLING)
WORD_SHOTS = 2**30
AXES = (
    np.array([[0, 1], [1, 0]], complex),
    np.array([[0, -1j], [1j, 0]], complex),
    np.diag([1.0, -1.0]),
)
POL = np.array([1 - 2 / 512, 1 / 512, 1 / 512])
C_VALUES = (0.5, 0.375, 0.625, -0.5, 0.0)
ELL = math.log(2 * 65536 / 0.01)


def protocol(name="protocol", paper="DESIGN"):
    data = json.loads((HERE / (name + ".json")).read_bytes())
    assert (
        data["sha256"]
        == hashlib.sha256((HERE / (paper + ".md")).read_bytes()).hexdigest()
    )
    return data


def entropy(p):
    return -sum(v * math.log(v) for v in p if v > 0)


def rho(c):
    out = np.diag([0.375, 0.125, 0.125, 0.375])
    out[0, 3] = out[3, 0] = 3 * c / 8
    return out


def detection(rng, chances, n):
    a = np.array(chances, float)
    a = a.clip(0)
    a /= a.sum()
    return rng.multinomial(n, a).tolist()


def echo_meter(x, y, kappa):
    a = (1 - kappa * (x * x + (1 - x) ** 2)) / 2
    b = (1 - kappa * (y * y + (1 - y) ** 2)) / 2
    cross = (1 - kappa * (x * y + (1 - x) * (1 - y))) / 2
    probs = [
        math.prod(
            p if label & bit else 1 - p for p, bit in ((a, 4), (b, 2), (cross, 1))
        )
        for label in range(8)
    ]
    return probs, 0.5 / (cross * (1 - a * b))


def clock(rng, stationary):
    kappa = 1 / 3 if stationary else sum(POL**2)
    prior = np.full(12, 0.5 if stationary else 1 / 64)
    if not stationary:
        prior[[1, 2]] = 0.5
    words = []
    ticks = []
    lengths = []
    for i, j in EDGES:
        p, length = echo_meter(prior[i], prior[j], kappa)
        counts = detection(rng, p, WORD_SHOTS)
        assert max(abs(a / WORD_SHOTS - b) for a, b in zip(counts, p)) < math.sqrt(
            ELL / (2 * WORD_SHOTS)
        )
        words.append(counts)
        ticks.append(int(rng.binomial(WORD_SHOTS, 0.5)))
        lengths.append(length)
    m = next(
        length
        for edge, length in zip(EDGES, lengths)
        if all(i not in (1, 2) for i in edge)
    )
    L = next(length for edge, length in zip(EDGES, lengths) if 1 in edge)
    cap_margin = L - 0.5 * m
    if stationary:
        assert max(lengths) - min(lengths) < 1e-12
        shape = dict(
            area=5 * math.sqrt(3) * m * m, volume=5 * (3 + math.sqrt(5)) / 12 * m**3
        )
    elif cap_margin < 0:
        # The two short polar edges cannot span even their one base edge.
        shape = None
    else:
        raise AssertionError(
            "coherent ordinary chart needs a separate direct convex check"
        )
    return dict(
        edges=EDGES,
        words=words,
        ticks=ticks,
        n=WORD_SHOTS,
        predicted_ranges=lengths,
        polar=L,
        belt=m,
        face_triangle_margin=2 * cap_margin,
        convex_shape=shape,
    )


def tr_distance(matrix):
    return float(sum(abs(np.linalg.eigvalsh((matrix + matrix.conj().T) / 2))) / 2)
