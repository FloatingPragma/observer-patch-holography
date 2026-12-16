"""Fixed-marginal controls, one-clock coincidence and the joint price."""

import json

import numpy as np

from . import single_stop as s

d = s.d


def compare(x):
    a = d.TAP
    keep = np.ones(len(x), bool)
    keep[a : a + 2] = False
    other = keep.copy()
    other[a + 2 : a + 4] = False
    p = 1 / (1 + np.vdot(x, x).real)
    F = d.forms(len(x))[1]
    price = -d.N * np.vdot(x, F @ x @ F.T).imag
    return {
        k: float(v)
        for k, v in dict(
            blank=p, both_outside=p * np.linalg.norm(x[keep][:, other]) ** 2, M=price
        ).items()
    }


def arms():
    e, f = d.evolution(360)[360].T
    u, v = d.evolution(360)[362].T
    yield (
        2 * (np.outer(e, f) - np.outer(u, v)) / 3,
        2 * np.exp(-1j * np.pi / 4) * (np.outer(u, f) - 1j * np.outer(e, v)) / 3,
    )
    x = s.packet(*d.source(1 / 80, [(0, 1)]), 360)
    left, weights, right = np.linalg.svd(x, full_matrices=False)
    yield x, x - 2 * weights[0] * np.outer(left[:, 0], right[0])


def report():
    return dict(
        appointment=360,
        N=d.N,
        scope="Unit load. Changed joint preparations, both separate marginals fixed.",
        rows=[[compare(x), compare(y)] for x, y in arms()],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
