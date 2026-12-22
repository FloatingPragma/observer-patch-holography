"""Reconstruct the intrinsic angular ruler from native signed-spin tomography."""

import argparse
from itertools import combinations
import json
import math

from mpmath import iv
import numpy as np

from run import HERE, law

EDGES = sorted(law.LABELLING)
FACES = [
    f for f in combinations(range(12), 3) if all(e in EDGES for e in combinations(f, 2))
]
TRIALS = 2**36
ALLOCATION = 0.01 / 8192
GAIN = iv.pi * iv.sqrt(2) / 10
SPIN = np.array([1j * law.hat(v) for v in np.eye(3)])
PROJ = [(s @ s + s) / 2 for s in SPIN]


def bounds(x):
    return [math.floor(float(x.a) * 1e10) / 1e10, math.ceil(float(x.b) * 1e10) / 1e10]


def norm(x):
    return iv.sqrt(sum(z**2 for z in x))


def cosine_angle(x):
    return iv.atan2(iv.sqrt(1 - x**2), x)


def included(v, w):
    return cosine_angle(sum(a * b for a, b in zip(v, w)) / (norm(v) * norm(w)))


def read_spin(edge, sector, rng):
    ops = law.seam_kraus(edge, math.sqrt(2))
    s = slice(3 * sector, 3 * sector + 3)
    signed = np.zeros((3, 3))
    counts = []
    for i, initial in enumerate(PROJ):
        full = np.zeros((6, 6), complex)
        full[s, s] = initial
        target = law.channel(ops, full)[s, s]
        for j, (plus, spin) in enumerate(zip(PROJ, SPIN, strict=True)):
            pos = np.trace(plus @ target).real
            neg = np.trace((plus - spin) @ target).real
            p = np.clip([neg, 1 - neg - pos, pos], 0, 1)
            values = rng.multinomial(TRIALS, p / p.sum())
            signed[j, i] = (values[2] - values[0]) / TRIALS
            counts.append(values.tolist())
    error = math.sqrt(2 * math.log(2 / ALLOCATION) / TRIALS)
    mat = [
        [iv.mpf([signed[i, j] - error, signed[i, j] + error]) for j in range(3)]
        for i in range(3)
    ]
    cosine = (sum(mat[i][i] for i in range(3)) - 1) / 2
    # The observed principal branch is bounded away from both zero and pi.
    angle = cosine_angle(cosine)
    factor = angle / (2 * iv.sqrt(1 - cosine**2))
    vector = iv.matrix(
        [factor * (mat[j][i] - mat[i][j]) for i, j in ((1, 2), (2, 0), (0, 1))]
    )
    return vector, counts


def squared_exact(a, b):
    """Integer-pair norm after reducing both roots of x²=x+1 simultaneously."""
    vectors = law.port_vectors()[0]

    def coefficient(v):
        return (int(v), 0) if abs(v) <= 1 else (0, int(np.sign(v)))

    rational = golden = 0
    for x, y in zip(vectors[a], vectors[b], strict=True):
        ux, vx = coefficient(x)
        uy, vy = coefficient(y)
        u, v = ux - uy, vx - vy
        rational += u**2 + v**2
        golden += 2 * u * v + v**2
    return [rational, golden]


def collect(sector, rng):
    sums = {}
    counts = {}
    for a, b in EDGES:
        forward, counts[f"{a}>{b}"] = read_spin((a, b), sector, rng)
        reverse, counts[f"{b}>{a}"] = read_spin((b, a), sector, rng)
        sums[a, b] = -(forward + reverse) / GAIN

    def endpoint_sum(a, b):
        return sums[tuple(sorted((a, b)))]

    angles = {v: [] for v in range(12)}
    lengths = []
    positions = {}
    shared = {}
    for a, b, c in FACES:
        for v, u, w in ((a, b, c), (b, c, a), (c, a, b)):
            ab, ac, bc = endpoint_sum(v, u), endpoint_sum(v, w), endpoint_sum(u, w)
            x, y = bc - ac, bc - ab
            angles[v].append(included(x, y))
            lengths.extend((norm(x), norm(y)))
            positions.setdefault(v, (ab + ac - bc) / 2)
            if (v, u, w) == (1, 8, 9):
                shared = dict(
                    angle_radians=bounds(included(x, y)),
                    length_ratio=bounds(norm(x) / norm(y)),
                )
    deficits = [2 * iv.pi - sum(angles[v]) for v in range(12)]
    all_angles = [a for vs in angles.values() for a in vs]
    assert len(FACES) == 20 and all(len(v) == 5 for v in angles.values())
    for a in all_angles:
        assert a.a < iv.pi / 3 < a.b
    for length in lengths:
        assert length.a < 2 < length.b
    other = norm(positions[0] - positions[8])
    return dict(
        counts=counts,
        receiver_face=shared,
        length_envelope=[
            min(bounds(v)[0] for v in lengths),
            max(bounds(v)[1] for v in lengths),
        ],
        all_corner_angles=[
            min(bounds(v)[0] for v in all_angles),
            max(bounds(v)[1] for v in all_angles),
        ],
        vertex_deficits=[bounds(x) for x in deficits],
        total_deficit=bounds(sum(deficits)),
        nonedge_0_to_8=bounds(other),
    )


def execute():
    iv.dps = 40
    rng = np.random.default_rng(270819011)
    sectors = [collect(i, rng) for i in range(2)]
    assert all(squared_exact(a, b) == [4, 0] for a, b in EDGES)
    assert all(v["receiver_face"] for v in sectors)
    assert sectors[1]["nonedge_0_to_8"][1] < sectors[0]["nonedge_0_to_8"][0]
    return dict(
        seed=270819011,
        trials_per_signed_spin_axis=TRIALS,
        elementary_error=ALLOCATION,
        faces=FACES,
        edge_count=len(EDGES),
        exact_squared_edge_in_Z_phi=[4, 0],
        exact_squared_nonedge_in_Z_phi=squared_exact(0, 8),
        sectors=sectors,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument("--write", action="store_true")
    result = json.loads(json.dumps(execute()))
    archive = HERE / "ruler.json"
    if parser.parse_args().write:
        archive.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert result == json.loads(archive.read_text())
    print(
        "Verified signed-spin tomography on both orientations of all 30 seams in both triplets."
    )
