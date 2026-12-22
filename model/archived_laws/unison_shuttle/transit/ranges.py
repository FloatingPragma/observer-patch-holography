"""Test the five anchored stations as clocked, direct-flight range detectors."""

from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import sqrt
from pathlib import Path
import sys

import numpy as np

from . import order, surveys
from ..current.read import layers
from ..cycles import paths

HERE = Path(__file__).parent
STATIONS = (0, 654, 572, 1204, 1019)
LABELS = (100, 200, 300, 400)
RADIUS = 21


def thresholds(word, stations):
    n = len(stations)
    hit = word[:, stations, None] & (1 << np.arange(n))
    if not np.all(hit[-1]):
        raise ValueError("threshold exceeds time window")
    if np.any((hit[:-1] != 0) & (hit[1:] == 0)):
        raise ValueError("dropped path")
    lag = np.argmax(hit != 0, axis=0) + 1
    np.fill_diagonal(lag, 0)
    return lag


def measure(info, tape):
    mesh, left, right, *_ = paths.arrangements(info, tape["lab"])
    groups = order.rings(info["faces"])
    out = []
    for label in LABELS:
        visits = {
            t: layers(mesh, left[t], right[t])
            for t in range(label - RADIUS, label + RADIUS)
        }
        # In the forward pass a bit identifies a sender. In the reverse
        # pass a bit identifies a receiver. Both final tables use i -> j.
        shifts = []
        for step in (1, -1):
            current = np.zeros(mesh.n, np.uint8)
            current[list(STATIONS)] = 1 << np.arange(len(STATIONS))
            rows = []
            for k in range(RADIUS):
                prior = current.copy()
                t = label + k if step > 0 else label - k - 1
                for block in visits[t][::step]:
                    a, b = mesh.pair[block].T
                    current[a] = current[b] = current[a] | current[b]
                for group in groups:
                    bits = np.bitwise_or.reduce(prior[group], axis=1)
                    np.bitwise_or.at(current, group, bits[:, None])
                rows.append(current.copy())
            shifts.append(thresholds(np.asarray(rows), list(STATIONS)))
        out.append((label, shifts[0].T, shifts[1]))
    return out


def cycles(panels, direction):
    # Edge i -> j of weight c requires rate_j > c * rate_i.
    edges = {}
    for panel in panels:
        for i, j in permutations(range(5), 2):
            f, p = (panel[k][i][j] for k in ("F", "P"))
            if direction == "expanding":
                a, b, x, y = i, j, p - 1, f
            else:
                a, b, x, y = j, i, f - 1, p
            gain = Fraction(x, y)
            if gain > edges.get((a, b), (0,))[0]:
                edges[a, b] = (
                    gain,
                    dict(
                        source=STATIONS[i],
                        receiver=STATIONS[j],
                        label=panel["label"],
                        f=f,
                        p=p,
                    ),
                )
    # Among simple cycles, choose a shortest strict contradiction and
    # within that length the largest exact factor.
    for length in range(2, 6):
        best = None
        for path in permutations(range(5), length):
            if path[0] != min(path):
                continue
            value = Fraction(1)
            links = []
            for i, j in zip(path, path[1:] + path[:1], strict=True):
                c, row = edges.get((i, j), (0, None))
                value *= c
                links.append(row)
            if value >= 1 and (best is None or value > best[0]):
                best = value, links
        if best:
            return dict(factor=[best[0].numerator, best[0].denominator], links=best[1])
    return None


def clock(panels):
    return {k: cycles(panels, k) for k in ("expanding", "contracting")}


def determinant(G):
    a, b, c = (int(x) for x in G[0])
    d, e = (int(x) for x in G[1, 1:])
    f = int(G[2, 2])
    return a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b


def tetra(mid, indices):
    D = mid[np.ix_(indices, indices)]
    values = []
    pd = True
    for corner in product((-1, 1), repeat=6):
        pert = np.zeros_like(D)
        pert[np.triu_indices(4, 1)] = corner
        S = (D + pert + pert.T) ** 2
        G = (S[:, 0, None] + S[None, 0, :] - S)[1:, 1:]
        v = determinant(G)
        values.append(v)
        pd = pd and G[0, 0] > 0 and G[0, 0] * G[1, 1] > G[0, 1] ** 2 and v > 0
    return dict(
        homes=[STATIONS[i] for i in indices],
        lower=min(values),
        upper=max(values),
        all_positive=bool(pd),
    )


def complete(mid):
    # Neither orientation sees the distance between stations 3 and 4.
    g = mid.astype(float) ** 2 / 4
    g[3, 4] = g[4, 3] = np.nan
    d = sqrt(g[0, 1])
    x = (g[0, 1] + g[0] - g[1]) / (2 * d)
    y2 = g[0, 2] - x[2] ** 2
    if y2 <= 0:
        return None
    y = (g[0, 2] + g[0] - g[2] - 2 * x[2] * x) / (2 * sqrt(y2))
    h = g[0] - x * x - y * y
    if min(h[3:]) < -1e-10:
        return None
    z = [0.0, 0.0, 0.0, sqrt(max(0, h[3])), sqrt(max(0, h[4]))]
    points = np.column_stack((x, y, z))
    return dict(
        points=points.tolist(),
        distances=[
            float(np.linalg.norm(points[3] - points[4] * [1, 1, k])) for k in (1, -1)
        ],
    )


def score(measurements):
    panels = []
    for label, f, p in measurements:
        mid = f + f.T - 1
        np.fill_diagonal(mid, 0)
        row = dict(
            label=label,
            F=f.tolist(),
            P=p.tolist(),
            unequal=int(np.count_nonzero(f != p)),
            worst=int(np.max(abs(f - p))),
            tetra=[tetra(mid, (0, *ids)) for ids in combinations(range(1, 5), 3)],
            prediction=complete(mid),
            withheld=[int(mid[3, 4] - 1) / 2, int(mid[3, 4] + 1) / 2],
        )
        row["clock"] = clock([row])
        panels.append(row)
    for i, panel in enumerate(panels):
        fit = panel["prediction"]
        if fit:
            fit["compatible"] = [
                [p["withheld"][0] < d <= p["withheld"][1] for d in fit["distances"]]
                for p in panels[i:]
            ]
    return dict(panels=panels, clock=clock(panels))


def run(*roots):
    out = dict(
        plan=sha256((HERE / "RANGES_PLAN.md").read_bytes()).hexdigest(),
        homes=list(STATIONS),
        histories={},
    )
    for root, (key, pin) in zip(roots, surveys.ARCHIVES, strict=True):
        info, tape, digest = surveys.open_survey(root, 0)
        if digest != sha256((pin / "manifest.json").read_bytes()).hexdigest():
            raise ValueError("wrong order")
        out["histories"][key.split("-")[1].split("/")[0]] = dict(
            manifest=digest, **score(measure(info, tape))
        )
        del info, tape
    return out


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
