"""Infer a bound against a measurement followed by preparation, and count relative phases."""

import json

import numpy as np

from .transfer import HERE

# 160 conditional means plus 320 earlier comparisons, two components per mean.
LOG = np.log(4*480/.01)


def read(row):
    counts = np.asarray(row["counts"])
    assert np.all(counts.sum(axis=1) == row["n"]) and np.all(counts >= 0)
    pairs = counts[:, :-1].reshape(-1, 4, 4, 2)
    hits = pairs.sum(axis=(1, 2, 3))
    if not np.all(hits):
        raise ValueError("Unresolved pair")
    inverse = np.array([1, -1j, -1, 1j])
    signed = pairs[:, :, :, 0]-pairs[:, :, :, 1]
    z = (signed*inverse[:, None]*inverse[None, :]).sum(axis=(1, 2))/hits
    radius = np.sqrt(4*LOG/hits)+1e-8
    return z, radius, hits


def counts(near, extra, far, stop):
    """All compatible nonnegative counts, with the shared near-angle error counted once."""
    angles, errors = [], []
    for z, radius, _ in (near, extra, far):
        if (abs(z) <= radius).any():
            raise ValueError("An angle includes the origin")
        angles.append(np.angle(z))
        errors.append(np.arcsin(radius/abs(z)))
    a, b, d = (v[:, None] for v in angles)
    ea, eb, ed = (v[:, None] for v in errors)
    n = np.arange(stop+1)
    residual = np.angle(np.exp(1j*(d-a-n*(b-a))))
    bound = ed+abs(n-1)*ea+n*eb
    return [np.flatnonzero(ok) for ok in abs(residual) <= bound]


if __name__ == "__main__":
    for data in json.loads((HERE / "pair.json").read_bytes())["runs"]:
        out = {k: read(row) for k, row in data.items()}
        for name, (z, r, h) in out.items():
            print(name, h.min(), h.max(), (abs(z)-r).min(), (abs(z)+r).max(),
                  sum(abs(z)-r > .25))
        for n in (64, 1024):
            choices = counts(out["near"], out["extra"], out["far"], n)
            print(n, min(map(len, choices)), max(map(len, choices)),
                  sorted(set.intersection(*map(set, choices)))[:10])
