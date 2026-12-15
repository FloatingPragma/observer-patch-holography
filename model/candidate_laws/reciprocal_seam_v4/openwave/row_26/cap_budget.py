"""A finite code on the seven measured signs, tested at matched local counts."""

import json
from math import log
from pathlib import Path

import numpy as np

from . import guide_entropy as q

OUT = Path(__file__).with_suffix(".json")
CENTRE = "BCD"
REFERENCE = (7 + q.SIGNS.sum(axis=1) ** 2) // 8
# Half quiet and half uniform. Each of 128 words has weight REFERENCE/224.
SCALE = q.SCALE


def region(h):
    i = [q.g.ALL.index(k) for k in h]
    return (q.SIGNS[:, i] > 0) @ 2 ** np.arange(len(i))[::-1]


def code(h=CENTRE, extra=1):
    """Greedy packing from the reference only. No discarded copies."""
    group = np.repeat(region(h), extra)
    weight = np.repeat(REFERENCE, extra)
    terms = np.bincount(group, weights=weight).astype(int)
    quota = int(np.gcd.reduce(terms))
    index = np.full(len(group), -1)
    sizes = terms // quota
    cursor = 0
    for j, d in enumerate(sizes):
        used = np.zeros(d, int)
        for k in sorted(np.flatnonzero(group == j), key=lambda k: -weight[k]):
            fit = np.flatnonzero(used + weight[k] <= quota)
            if not len(fit):
                raise ValueError("insufficient outside records")
            bin_id = fit[0]
            used[bin_id] += weight[k]
            index[k] = cursor + bin_id
        assert np.all(used == quota)
        cursor += int(d)
    assert np.all(index >= 0)
    return index, sizes


def derivative(t):
    u = q.g.f.propagator(q.g.a.LAYERS, 5, t)
    return q.word_rates(u @ q.g.directions() @ u.conj().T)


def group_rates(y, key):
    return np.asarray(y) @ (key[:, None] == np.arange(key.max() + 1))


def receipt():
    idx, d = code()
    arms = {}
    for t in (5, 6):
        # Integer slopes divided by 128*7 are for the directions X/7,Y/7.
        dy = derivative(t)
        delta = group_rates(dy, region(CENTRE))
        dh = -(delta @ np.log(d / 28)) / 7
        arms[str(t)] = dict(
            sector=np.rint(128 * delta).astype(int).tolist(),
            refined=np.rint(128 * group_rates(dy, idx)).astype(int).tolist(),
            entropy=q.pack(dh),
            edge=q.pack(delta @ np.log(d) / 7),
            constant_dimension=q.pack(dh + delta.sum(axis=1) * log(16) / 7),
        )
    return dict(
        manifest_sha256=q.g.a.DATA["manifest_sha256"],
        letters=q.g.ALL,
        region=CENTRE,
        reference_denominator=224,
        reference=REFERENCE.tolist(),
        refined_index=idx.tolist(),
        dimensions=d.tolist(),
        scale=SCALE,
        slope_denominator=896,
        order=["X/7", "Y/7"],
        slopes=arms,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(receipt(), indent=2) + "\n")
