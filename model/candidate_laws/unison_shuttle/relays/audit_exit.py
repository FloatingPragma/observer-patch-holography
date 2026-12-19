"""Tied outlets and next-contact departures in the actual delivery at 1279.

From the repository root run

    python -m model.candidate_laws.unison_shuttle.relays.audit_exit \\
        ../temp/shuttle-20261219/energy/exit-audit \\
        ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007}

The closing reading and the following write never select an outlet pair.
"""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

from ...chime import sphere
from ..transit import audit_phase, surveys
from . import audit

INTS = ("t", "i", "q", "a", "b", "f", "J", "actual", "winner")
FLOATS = ("y", "past", "kick", "gradient", "next", "close")


def geometry(faces):
    adjacent = [dict() for _ in faces]
    edges = {}
    for home, (a, b, c) in enumerate(faces):
        for ends in ((a, b), (b, c), (c, a)):
            edges.setdefault(tuple(sorted(ends)), []).append(home)
    pairs = np.asarray([edges[k] for k in sorted(edges)])
    for e, (a, b) in enumerate(pairs.tolist()):
        assert a < b
        adjacent[a][b] = adjacent[b][a] = e
    D = coo_matrix(
        (
            np.tile([1, -1], len(pairs)),
            (pairs.ravel(), np.repeat(np.arange(len(pairs)), 2)),
        ),
        shape=(len(faces), len(pairs)),
    ).tocsr()
    near = []
    for i, row in enumerate(adjacent):
        assert len(row) == 3
        homes = set(row)
        for j in row:
            homes.update(adjacent[j])
        homes.remove(i)
        near.append(sorted(homes))
    return pairs, adjacent, near, D


def potential(D, q, opening, J):
    """Solve for the vertex potential with the last home fixed at zero."""
    rhs = q.astype(np.int32) - opening
    np.testing.assert_array_equal(D @ J.T, rhs.T)
    laplace = D @ D.T
    solver = splu(laplace[:-1, :-1].tocsc().astype(float))
    phi = np.zeros_like(rhs, dtype=float)
    for k, row in enumerate(rhs):
        phi[k, :-1] = solver.solve(row[:-1].astype(float))
    np.testing.assert_allclose(laplace @ phi.T, rhs.T, rtol=0, atol=1.0e-10)
    return phi


def outlets(q, adjacent, near, gain, J):
    for t, i in zip(*np.nonzero(q[1:-1]), strict=True):
        t = int(t) + 1
        i = int(i)
        if q[t, near[i]].any():
            continue
        charge = int(q[t, i])
        choices = {}
        for j, e in adjacent[i].items():
            direction = charge if i < j else -charge
            choices[e] = (
                direction * int(gain[t, e]),
                direction * int(J[t, e]),
                direction,
            )
        for a, b in combinations(sorted(choices), 2):
            if choices[a][:2] == choices[b][:2]:
                f, net, dir_a = choices[a]
                yield t, i, charge, a, b, f, net, dir_a, choices[b][-1]
                break


def exits(i, charge, a, b, order, words, close, adjacent):
    j = int(order[i, 0])
    edge = adjacent[i][j]
    if edge not in (a, b) or (charge if i < j else -charge) * close[edge] <= 0.5:
        return 0, 0
    # For an isolated sign this positive priority outranks either other
    # comparison at the recipient. Read and mirror the higher endpoint.
    low, high = sorted((i, j))
    assert order[high, 0] == low and order[low, 0] == high
    w = int(words[high, 0])
    v, u, y, x = (w // p % 3 for p in (27, 9, 3, 1))
    assert int(words[low, 0]) == 27 * u + 9 * v + 3 * x + y
    before, other, after, there = (u, v, x, y) if low == i else (v, u, y, x)
    assert (before, other) == (1 + charge, 1)
    assert (after, there) in ((1, 1 + charge), (1 + charge, 1))
    winner = 1 if edge == a else -1
    return winner if there == 1 + charge else 0, winner


def extract(info, tape):
    faces = info["faces"]
    pairs, adjacent, near, D = geometry(faces)
    ring, gain, _, _ = audit_phase.census(info, tape)
    assert not (D @ ring.T).nnz
    J = np.cumsum(gain, axis=0, dtype=np.int32)
    words = sphere._codes(info).reshape(len(faces), info["passes"], 3)
    opening = (words[:, 0, 0] // 27).astype(np.int8) - 1
    q = (words[:, :, -1].T // 3 % 3).astype(np.int8) - 1
    phi = potential(D, q, opening, J)
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    kick = -(ring.T @ ((2 / np.diff(ring.indptr))[:, None] * z.T)).T
    close = tape["close"]
    rows = []
    for t, i, charge, a, b, f, net, da, db in outlets(q, adjacent, near, gain, J):
        actual, winner = exits(
            i, charge, a, b, tape["lab"][t + 1], words[:, t + 1], close[t], adjacent
        )

        def contrast(values):
            return da * values[a] - db * values[b]

        def mean(k):
            return (contrast(tape["lo"][k]) + contrast(tape["hi"][k])) / 2

        va = phi[t, pairs[a, 0]] - phi[t, pairs[a, 1]]
        vb = phi[t, pairs[b, 0]] - phi[t, pairs[b, 1]]
        rows.append(
            (
                t + 1,
                i,
                charge,
                a,
                b,
                f,
                net,
                actual,
                winner,
                mean(t),
                contrast(close[t - 1]),
                contrast(kick[t]),
                da * va - db * vb,
                mean(t + 1),
                contrast(close[t]),
            )
        )
    return {
        name: np.fromiter(
            (r[i] for r in rows),
            count=len(rows),
            dtype="<i4" if name in INTS else "<f8",
        )
        for i, name in enumerate(INTS + FLOATS)
    }


def run(target, *roots):
    target.mkdir(exist_ok=True, parents=True)
    for path, (key, pin) in zip(roots, audit.PINS, strict=True):
        info, tape, digest = surveys.open_survey(path, 1279)
        assert sha256((pin / "manifest.json").read_bytes()).hexdigest() == digest
        seed = key.split("-")[1].split("/")[0]
        data = extract(info, tape)
        np.savez_compressed(target / (seed + ".npz"), **data)
        print(seed, len(data["t"]), "outlet pairs at 1279", digest, flush=True)
        del info, tape, data


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
