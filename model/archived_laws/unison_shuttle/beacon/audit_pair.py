"""Check the eight simultaneous readings from the delivery at 1279.

Use the four archive roots in pair.py order. No fitted field or primary
reader enters the computation. Every contact is checked for a transfer
at its own home before deciding whether a corner is quiet.
"""

from hashlib import sha256
import json
from math import fsum, isclose, sqrt
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import norm

from ...chime import sphere
from ..transit import audit_carriers, audit_trail, surveys

HERE = Path(__file__).parent
TRIPS = HERE.parent / "transit"
LIMIT = float(norm.isf(0.01 / 64))
WIDE = float(norm.isf(0.01 / 120))
SEEDS = ("717002", "818010", "919006", "1020040")


def geometry(info):
    # Read each triangle boundary in its own orientation. Give the
    # first side by owner pair at each corner a positive ring sense.
    faces = info["faces"]
    sides = {}
    for i, row in enumerate(faces):
        for a, b in zip(row, row[1:] + row[:1], strict=True):
            sides.setdefault(tuple(sorted((a, b))), []).append((i, a, b))
    A = np.zeros((len(sides), max(map(max, faces)) + 1), dtype=np.int64)
    D = np.zeros((len(faces), len(sides)), dtype=np.int64)
    pair = []
    for e, key in enumerate(sorted(sides)):
        (i, a, b), (j, c, d) = sides[key]
        assert i < j and a == d and b == c
        pair.append((i, j))
        A[e, a], A[e, b] = 1, -1
        D[i, e], D[j, e] = 1, -1
    seen = set()
    for e in sorted(range(len(pair)), key=pair.__getitem__):
        for v in np.flatnonzero(A[e]):
            if v not in seen:
                A[:, v] *= A[e, v]
                seen.add(v)
    ring, div = csr_matrix(A), csr_matrix(D)
    assert (div @ ring).nnz == 0
    faces = np.asarray(faces)
    homes = [np.flatnonzero(np.any(faces == v, axis=1)) for v in range(A.shape[1])]
    assert all(len(h) in (5, 6) for h in homes)
    return ring, div, homes


def summary(contrast, squares, weights):
    digest = sha256(weights.astype("<i8").tobytes()).hexdigest()
    if not squares:
        return dict(squares=0, digest=digest)
    se = sqrt(3 * squares)
    z = contrast / se
    return dict(
        contrast=contrast,
        squares=squares,
        se=se,
        z=z,
        floor=3 * max(0, z - LIMIT) ** 2,
        wider_floor=3 * max(0, z - WIDE) ** 2,
        digest=digest,
    )


def passage(geometry, readings, words, tape, route, start, stop, sign):
    A, D, sites = geometry
    q, g, peers = readings
    labels = np.arange(start - 1, stop)
    length = len(labels)
    assert np.all(q[labels, route] == sign)
    # Path contrast on measured home divergences. Compute its variance
    # by the home graph Laplacian and compare with direct edge weights.
    h = np.tile(-np.bincount(route, minlength=len(peers)), (length, 1))
    h[np.arange(length), route] += length
    h *= sign
    assert not np.any(h.sum(axis=0))
    t, i = np.nonzero(h)
    coef = h[t, i]
    lap = 3 * coef - h[t[:, None], peers[i]].sum(axis=1)
    squares = int(coef @ lap)
    pw = (D.T @ h.T).T
    path = summary(fsum(coef * g[start - 1 : stop][t, i]), squares, pw)
    path["prediction"] = int(coef @ q[start - 1 : stop][t, i])
    assert int((pw**2).sum()) == squares
    # Opening labels start+1 to stop+1. The measured kicks and the
    # transfer filter refer to the intervening writes start+1 to stop.
    opening = (tape["lo"][start : stop + 1] + tape["hi"][start : stop + 1]) / 2
    assert isclose(
        float(np.sum(pw * opening)), path["contrast"], rel_tol=1e-10, abs_tol=1e-8
    )
    raw = tape["rate"][start:stop]
    z = (2 * raw[:, :, 1] - 3 * raw[:, :, 3]) / 5
    slots = words[:, start:stop]
    moved = np.any(slots // 27 != slots // 3 % 3, axis=2)
    quiet = np.column_stack([~moved[site].any(axis=0) for site in sites])
    visited = set(route)
    near = np.array([any(home in visited for home in site) for site in sites])
    sizes = np.array([len(site) for site in sites])
    amplitudes = -np.rint(2048 * z / sizes).astype(np.int64)
    amplitudes[~quiet] = 0
    change = (A.T @ np.diff(opening, axis=0).T).T

    def circulation(u):
        # Read per-ring curls of the measured changes. Count each opening
        # once in the error even where rings or consecutive changes overlap.
        contrast = fsum((u * change).ravel())
        force = (A @ u.T).T
        weights = np.zeros_like(pw)
        weights[:-1] -= force
        weights[1:] += force
        assert weights.shape == pw.shape
        assert not np.any(D @ weights.T) and not np.any(weights.sum(axis=0))
        assert not np.any((weights * pw).sum(axis=1))
        assert isclose(
            contrast, float(np.sum(weights * opening)), rel_tol=1e-10, abs_tol=1e-8
        )
        return summary(contrast, int((weights**2).sum()), weights)

    return dict(
        path=path,
        quiet=dict(**circulation(amplitudes), rings=int(quiet.sum())),
        near=dict(**circulation(amplitudes * near), rings=int(quiet[:, near].sum())),
    )


def measure(root, row, entries):
    info, tape, digest = surveys.open_survey(root, 1279)
    assert digest == row["manifest"]
    end = row["end"]
    _, parent, _, paths = audit_carriers.lineage(info, tape, end)
    assert sha256(parent.tobytes()).hexdigest() == row["parent"]
    words = sphere._codes(info).reshape(len(info["faces"]), info["passes"], 3)
    graph = geometry(info)
    readings = audit_trail.observations(info, tape, end)
    out = []
    for path, entry, meta in zip(paths, entries, row["passages"], strict=True):
        a, start, b, stop, sign, expected = path
        assert [
            audit_carriers.HOMES[a],
            start,
            audit_carriers.HOMES[b],
            stop,
            sign,
        ] == meta[:5]
        homes = entry["homes"]
        assert 1 <= start < stop < end and len(homes) == stop - start + 1
        assert (
            expected
            == entry["digest"]
            == sha256(np.asarray(homes, dtype="<i2").tobytes()).hexdigest()
        )
        out.append(passage(graph, readings, words, tape, homes, start, stop, sign))
    return out


def run(*roots):
    carriers = json.loads((TRIPS / "carriers.json").read_bytes())
    trail = json.loads((TRIPS / "trail.json").read_bytes())
    assert (
        trail["carriers"] == sha256((TRIPS / "carriers.json").read_bytes()).hexdigest()
    )
    data = {}
    for seed, root in zip(SEEDS, roots, strict=True):
        data[seed] = measure(
            root, carriers["histories"][seed], trail["histories"][seed]
        )
    return data


def verify(data):
    saved = json.loads((HERE / "pair.json").read_bytes())
    assert saved["plan"] == sha256((HERE / "PAIR_PLAN.md").read_bytes()).hexdigest()
    assert saved["trail"] == sha256((TRIPS / "trail.json").read_bytes()).hexdigest()
    assert isclose(saved["critical"], LIMIT, abs_tol=1e-11)
    assert isclose(saved["wider"], WIDE, abs_tol=1e-11)
    carriers = json.loads((TRIPS / "carriers.json").read_bytes())["histories"]
    assert set(data) == set(saved["histories"]) == set(SEEDS)
    assert sum(map(len, data.values())) == 8
    for seed, rows in data.items():
        error = 0.0
        for computed, report, trip in zip(
            rows, saved["histories"][seed], carriers[seed]["passages"], strict=True
        ):
            assert (
                report["manifest"] == carriers[seed]["manifest"]
                and report["trip"] == trip[:5]
            )
            for name in ("path", "quiet", "near"):
                for key, value in computed[name].items():
                    expected = report[name][key]
                    if (
                        key in ("squares", "prediction", "digest", "rings")
                        or value is None
                    ):
                        assert value == expected, (seed, name, key, value, expected)
                    else:
                        assert isclose(value, expected, rel_tol=1e-10, abs_tol=1e-8), (
                            seed,
                            name,
                            key,
                            value,
                            expected,
                        )
                        error = max(error, abs(value - expected))
        print(seed, len(rows), "paths at 1279, maximum absolute difference", error)


if __name__ == "__main__":
    verify(run(*map(Path, sys.argv[1:])))
