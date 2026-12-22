"""A distributional lower limit on negative loop derivatives in one L3 survey."""

from itertools import product
import json
from math import ceil
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

from . import larger, neighbor
from .. import records

TRIALS = list(product((1, 1.5), (0.4, 0.6), (0.025, 0.1, 0.2)))
THRESHOLD = np.log(49 * len(TRIALS) / 0.01)


def observed(x, w, a):
    q = np.exp(w * w * neighbor.VAR / 2)
    if 0.2 * (q + (1 + q**4) / 2) >= 1:
        raise ArithmeticError("invalid factor")
    return q * np.sin(w * x) - (q**4 * np.sin(w * (2 * x - a)) + np.sin(w * a)) / 2


def score(y):
    x = y + 1 / 500
    results = []
    for w, a, b in TRIALS:
        log = float(np.log1p(-b * observed(x, w, a)).sum())
        count = max(0, ceil((log - THRESHOLD) / np.log1p(2 * b)))
        results.append(dict(w=w, a=a, b=b, log=log, count=count))
    count = max(z["count"] for z in results)
    return dict(negative=count, labels_lower=ceil(count / y.shape[1]), tests=results)


def topology(info):
    faces = np.array(info["faces"])
    i = faces.ravel()
    j = np.roll(faces, 1, axis=1).ravel()
    graph = csr_matrix((np.ones_like(i), (i, j)), shape=(642, 642))
    if connected_components(graph, directed=False)[0] != 1:
        raise ValueError("disconnected")
    degree = np.bincount(i)
    if not np.array_equal(graph.sum(1).A1, degree) or set(degree) != {5, 6}:
        raise ValueError("unexpected degree")
    if (graph != graph.T).nnz or graph.max() != 1 or graph.diagonal().any():
        raise ValueError("bad incidence")
    return np.bincount(degree).tolist()


def run(root):
    info, tape, manifest = neighbor.delivered(root)
    results = [
        dict(**fields, **score(y)) for fields, y in neighbor.samples(tape["rate"])
    ]
    if len(results) != 49:
        raise ValueError("wrong sample count")
    return dict(
        manifest=manifest,
        plan=records.booking.digest(larger.HERE / "SIGN_PLAN.md"),
        threshold=THRESHOLD,
        degrees=topology(info),
        results=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False))
