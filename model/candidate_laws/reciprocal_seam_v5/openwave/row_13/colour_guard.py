"""Six positive ranks on the registered nine, with an independently tested colour sector."""

import json
from hashlib import sha256
from itertools import combinations, permutations

import numpy as np

from ..baryons import end_watch, guide
from ..row_14 import profile
from .embedding import embedding

WORDS = np.array(sorted(set(permutations((0, 0, 1, 1, 2, 2)))), dtype=np.int64)


def sign(cols):
    a, b, c = WORDS[:, cols].T
    return np.sign((b - a) * (c - a) * (c - b))


def complement(cols):
    return [i for i in range(6) if i not in cols]


def certificate():
    """Exact integers in the 90 balanced words, including the Fourier overlap."""
    powers = WORDS @ WORDS.T % 3
    # Twice real and 2/sqrt(3) times imaginary part of the unnormalised matrix.
    a = np.array([2, -1, -1])[powers]
    b = np.array([0, 1, -1])[powers]
    assert np.array_equal(a.T @ b, b.T @ a)
    gram = a.T @ a + 3 * b.T @ b
    assert not (gram % 4).any()
    gram //= 4
    eye = np.eye(90, dtype=np.int64)
    high = gram @ (gram - 81 * eye) @ (gram - 243 * eye)
    assert not (high @ (gram - 729 * eye)).any()
    scale = 729 * (729 - 81) * (729 - 243)
    assert np.trace(high) == 5 * scale
    # The ten unnormalised determinant products have frame bound 72.
    det = np.stack(
        [
            sign([0, i, j]) * sign(complement([0, i, j]))
            for i, j in combinations(range(1, 6), 2)
        ],
        axis=1,
    )
    assert np.array_equal(scale * (det @ det.T), 72 * high)
    # Symmetrise the interleaved determinants independently in the three pairs.
    f = sign([0, 2, 4]) * sign([1, 3, 5])
    lookup = {tuple(w): i for i, w in enumerate(WORDS)}
    for j in (0, 2, 4):
        moved = WORDS.copy()
        moved[:, [j, j + 1]] = WORDS[:, [j + 1, j]]
        f = f + f[[lookup[tuple(w)] for w in moved]]
    assert f @ f == 1152 and np.array_equal(gram @ f, 729 * f)
    matched = (WORDS[:, ::2] == WORDS[:, 1::2]).all(axis=1)
    overlap = det.T @ f
    assert np.array_equal(
        3 * 1152 * (det[matched].T @ det[matched]), np.outer(overlap, overlap)
    )
    # Product overlap cap, including every one of the 31 unordered divisions.
    phi = np.zeros((3,) * 6, dtype=np.int64)
    phi[tuple(WORDS.T)] = f
    for m in (1, 2, 3):
        for cut in combinations(range(6), m):
            mat = phi.transpose([*cut, *complement(cut)]).reshape(3**m, -1)
            assert abs(mat @ mat.T).sum(axis=1).max() <= 576
    assert max(overlap**2) == 36 * 576
    return f, matched


def report():
    links, _, counts = guide.registration()
    active = sorted(range(8), key=lambda k: links[k, k + 1])
    sector = guide.v5.Sector(
        [(k, k + 1) for k in active], dict.fromkeys(range(9), 1), [0] * 8
    )
    layers = tuple(tuple(active[i] for i in row) for row in sector.layers)
    assert layers == end_watch.s.LAYERS
    ref = json.loads((profile.HERE / "profile.json").read_bytes())
    assert sha256(profile.ARCHIVE.read_bytes()).hexdigest() == ref["guide_sha256"]
    assert ref["manifest"] == guide.stream.PIN
    # Only v5 launch phases, on the registered and checked reduced operators.
    g = profile.source.guide(False)
    frame = embedding(g)
    f, matched = certificate()
    w = g.data[0]
    groups = ((w[:, :9] == 1).reshape(-1, 3, 3).sum(2) == 2).all(1)
    result = {
        "manifest": ref["manifest"],
        "holders": guide.PATH,
        "observer0": [row[0] for row in counts],
        "layers": layers,
        "unit": profile.UNIT,
        "columns": ["layout", "tags", "overlap", "end"],
    }
    for arm, held in (("N", 4), ("P", 5)):
        phase = ref[arm]["duration_and_phase"][1]
        x, z = profile.line(g, {"unit": ref["unit"], arm: {"phase": phase}}, arm, held)
        start = x
        readings = []
        for layer in layers:
            layout = x.reshape(-1, 5)
            colours = layout[groups] @ frame.T
            h = np.linalg.norm(colours) ** 2
            t = np.linalg.norm(colours[:, matched]) ** 2
            b = np.linalg.norm(colours @ f) ** 2 / 1152
            end = np.linalg.norm(layout[w[:, 0] == 9 - held]) ** 2
            assert abs(b - 3 * t) < 1e-12
            readings.append(profile.record([h, t, b, end]))
            x = g.layer(layer) @ x
        assert np.linalg.norm(x - z * start) < 1e-10
        result[arm] = readings
    return result


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
