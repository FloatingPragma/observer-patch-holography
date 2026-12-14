"""What can the other two active observers learn about a triple's branch?"""

from hashlib import sha256
import json
from math import exp, log
from pathlib import Path

import numpy as np

from . import live_source as live

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def encode(x):
    return np.rint(UNIT * np.asarray(x)).astype(int).tolist()


def tables(rho, start):
    """Joint branch and exterior sign, and independent common-chart matches."""
    patch = live.o.patch
    f = patch.d.setup(patch.a.layer_matrices())[0]
    triple = tuple(range(start, start + 3))
    left = tuple(i for i in range(5) if i not in triple)
    order = (triple if start == 1 else triple[::-1]) + left
    reshaped = rho.reshape((3,) * 10).transpose(order + tuple(5 + i for i in order))
    grid = reshaped.reshape(27, 9, 27, 9)
    odd = patch.a.ODD
    even = np.eye(9) - odd
    match = sum(np.kron(ray, ray) for ray in patch.d.v.settings()) / 4
    joint, held = [], []
    for h, n in zip(patch.d.branches(f), patch.RANKS, strict=True):
        outside = np.einsum("ij,jkil->kl", n * h, grid)
        a, b = (patch.a.mean(outside, e) for e in (even, odd))
        np.testing.assert_allclose(
            outside, a * even / 6 + b * odd / 3, rtol=0, atol=2e-14
        )
        joint.append([a, b])
        held.append(patch.a.mean(outside, match))
    return np.array(joint), np.array(held)


def entropy(p):
    return -p * np.log(p) - (1 - p) * np.log(1 - p)


def conditional(q):
    return entropy(q) + (1 - q) * log(6) + q * log(3)


def capacity(q):
    """Upper envelope allowing free priors for the three conditional rows."""
    a, b = min(q), max(q)
    if b - a < 1e-12:
        return 0.0
    slope = (entropy(b) - entropy(a)) / (b - a)
    c = 1 / (1 + exp(slope))
    assert a < c < b
    return entropy(c) - entropy(a) - slope * (c - a)


def summary(table):
    w = table.sum(axis=1)
    q = table[:, 1] / w
    return dict(
        odd_given_branch=encode(q),
        bulk=encode(-np.sum(table * np.log(table))),
        edge=encode(table.sum(0) @ np.log([6, 3])),
        outside_given_branch=encode(w @ conditional(q)),
        accessible=encode(entropy(w @ q) - w @ entropy(q)),
        free_prior_capacity=encode(capacity(q)),
    )


def read():
    src = json.loads(live.OUT.read_bytes())
    path = next(p for p in src["paths"] if p["level"] == 4)
    states, _ = live.inputs()
    result = []
    for i in range(3):
        rows = {}
        for name in ("reference", "one_percent", "uniform", "same_triples"):
            joint, match = tables(states[name], i)
            np.testing.assert_allclose(
                joint.sum(axis=1),
                np.array(src["trials"][name]["launch_branches"][i]) / src["unit"],
                rtol=0,
                atol=6e-11,
            )
            rows[name] = dict(
                joint=encode(joint), held_match=encode(match), **summary(joint)
            )
        a, b = (
            np.array(rows[name]["joint"]) / UNIT for name in ("reference", "uniform")
        )
        w = a.sum(axis=1)
        q = a[:, 1] / w
        f = (b - a).sum(axis=1)
        frozen = f @ conditional(q)
        recomputed = -np.sum((b - a) * np.log(a / w[:, None] / np.array([6, 3])))
        result.append(
            dict(
                triple=path["holders"][i : i + 3],
                outside=path["holders"][:i] + path["holders"][i + 3 :],
                fixed_slope=encode(frozen),
                updated_slope=encode(recomputed),
                bulk_slope=encode(-np.sum((b - a) * np.log(a))),
                edge_slope=encode((b - a).sum(0) @ np.log([6, 3])),
                readings=rows,
            )
        )
    return dict(
        source=path,
        live_source_sha256=sha256(live.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        regions=result,
        proper_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
