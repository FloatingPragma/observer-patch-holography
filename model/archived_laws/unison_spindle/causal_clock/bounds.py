"""Independent enclosures for the four comparisons. No mode or position arrays as inputs."""

import json
from itertools import combinations

from flint import arb, ctx
import numpy as np
from scipy.sparse.csgraph import shortest_path

from . import records as rec


def adjacency(faces):
    mat = np.zeros((162, 162), dtype=int)
    for face in faces:
        for i, j in combinations(face, 2):
            mat[i, j] = mat[j, i] = 1
    return mat


def inertia(adj, numerator):
    """Signs of consecutive leading minors give the LDL pivot signs without rounding."""
    degree = np.diag(adj.sum(0))
    a = (600000 * (degree - adj) - numerator * degree).tolist()
    negative, prev = 0, 1
    for i, row in enumerate(a):
        pivot = row[i]
        if not pivot:
            raise ArithmeticError("zero minor")
        negative += (pivot < 0) != (prev < 0)
        for j in range(i + 1, len(a)):
            r = a[j]
            for k in range(j, len(a)):
                t, rem = divmod(pivot * r[k] - row[j] * row[k], prev)
                if rem:
                    raise ArithmeticError("nonintegral elimination")
                r[k] = t
        prev = pivot
    return negative


def enclose(adj):
    br = [26780, 26781, 78319, 78320]
    counts = [inertia(adj, x) for x in br]
    if counts != [1, 4, 4, 9]:
        raise ValueError(counts)

    def phase(m):
        return ((arb(m) / 100000).sqrt() / 6).asin()

    a, b, c, d = map(phase, br)
    if not (
        (c * c - b * b).sqrt() > arb("0.12023")
        and (d * d - a * a).sqrt() < arb("0.12025")
    ):
        raise ArithmeticError("speed")
    return dict(cuts=br, scale=100000, counts=counts, lower="0.12023", upper="0.12025")


def gram(adj):
    """Build the Gram matrix from distances to the twelve old vertices."""
    original = np.where(adj.sum(1) == 5)[0]
    d = shortest_path(adj, indices=original, unweighted=True).astype(int)
    n = np.maximum(0, 4 - d).T.tolist()
    if len(original) != 12 or any(sum(row) != 4 for row in n):
        raise ValueError("wrong chart")
    s = 1 / arb(5).sqrt()
    cos = {0: arb(1), 4: s, 8: -s, 12: arb(-1)}
    g = [[cos[t] for t in row] for row in d[:, original].tolist()]

    def dot(i, j):
        return sum(
            a * b * g[u][v]
            for u, a in enumerate(n[i])
            if a
            for v, b in enumerate(n[j])
            if b
        )

    def norm(i, j):
        return dot(i, j) / (dot(i, i) * dot(j, j)).sqrt()

    return norm


def distance(dot, left, right):
    def length(f):
        return sum(dot(i, j) for i in f for j in f).sqrt()

    a, b = length(left), length(right)
    cross = sum(dot(i, j) for i in left for j in right) / (a * b)
    scale = (2 - 2 * cross).sqrt()

    def at(i):
        return (
            sum(dot(i, j) for j in left) / a - sum(dot(i, j) for j in right) / b
        ) / scale

    # A lower bound on the projection of every left point minus every right point.
    x = [at(i) for i in left]
    y = [at(i) for i in right]
    if not all(v > 0 for v in x) or not all(v < 0 for v in y):
        raise ArithmeticError("hulls may cross the plane")
    gaps = [u - v for u in x for v in y]
    lo = int(min(float(w) for w in gaps) * 10**6) - 1
    if not all(w * 10**6 > lo for w in gaps):
        raise ArithmeticError("gap")
    return lo


def audit():
    events = json.loads((rec.HERE / "records.json").read_bytes())["cases"]
    results = json.loads((rec.HERE / "replies.json").read_bytes())["results"]
    rows = {}
    with ctx.workprec(128):
        adj = None
        for name in results:
            key, idx = name.rsplit("-", 1)
            trip = events[key]["trips"][int(idx)]
            moves = trip["moves"]
            data = rec.HERE / "settlements" / name / "01"
            row = results[name]["arms"]["01"]
            if {f: rec.booking.digest(data / f) for f in rec.booking.FILES} != row[
                "files"
            ]:
                raise ValueError("different files")
            info, _, _, seals = rec.booking.receive(data)
            if seals != row["receipts"][:2]:
                raise ValueError("different receipt")
            faces = info["faces"]
            if adj is None:
                adj = adjacency(faces)
                speed = enclose(adj)
                dot = gram(adj)
            if not np.array_equal(adj, adjacency(faces)):
                raise ValueError("different layout")
            start, turn = moves[0][2], moves[trip["depth"]][2]
            duration = moves[-1][0] - moves[0][0] + 1
            lo = distance(dot, faces[start], faces[turn])
            if 2 * lo <= duration * 120250:
                raise ArithmeticError("no exclusion")
            rows[name] = dict(start=start, turn=turn, window=duration, microchord=lo)
    return dict(field=speed, tests=rows)


if __name__ == "__main__":
    out = audit()
    print(out)
    (rec.HERE / "bounds.json").write_text(json.dumps(out, indent=2) + "\n")
