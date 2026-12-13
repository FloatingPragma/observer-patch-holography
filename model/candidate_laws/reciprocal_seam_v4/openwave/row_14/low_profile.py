"""Can one low input give all six terminal charge triples with three colour tags?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from ..row_13 import filtered_split as f
from . import two_ages as a

p = f.p
AGES = (52, 64)


def receiver():
    # In the five-dimensional singlet, all three even signs give one ray.
    swaps, det = p.e.projection()
    projector = np.eye(5)
    for j in (0, 2, 4):
        projector = projector @ (np.eye(5) + swaps[j]) / 2
    val, b = np.linalg.eigh(projector)
    np.testing.assert_allclose(val, [0, 0, 0, 0, 1], atol=1e-13, rtol=0)
    assert np.linalg.norm(projector @ det) < 1e-13
    return b[:, -1]


def frames(data, launch):
    base = p.prepare(data, launch)[0]
    joint = np.ascontiguousarray(np.hstack([base, f.filter_frame(data, base)]))
    step = p.advance(data)
    tag = receiver()
    hits = []
    for n in range(max(AGES) + 1):
        if n in AGES:
            hits.append(
                np.einsum("iwj,w->ij", joint.reshape(-1, 5, 12), tag) / np.sqrt(6)
            )
        if n < max(AGES):
            step(joint, n)
    return np.hstack(hits)


def outcomes(data, amplitudes):
    raw = p.e.m.sector(12)[0]
    w = raw[0]
    ids = data[2].searchsorted(np.where(w == 4, 0, w) @ data[1])
    for k in (0, 1):
        rows = a.layouts(raw, k)
        words = w[rows[:, 0]]
        interior = words[:, :10]
        blocks = interior[interior != 0].reshape(-1, 3, 3)
        scores, triples = a.scores(words)
        for j in range(3):
            subset = triples & (blocks[:, j] == 4 + k).any(axis=1)
            assert np.count_nonzero(subset) == 270
            x = amplitudes[ids[rows[subset]]].reshape(540, -1)
            charge = np.repeat(scores["enclosed2"][subset], 2)
            yield "NP"[k] + str(j + 1), x, charge


def inverse_check(x, target):
    """One calibrated operator across the four frames, with a fixed end report."""
    rows = []
    for at in (0, 1):
        v = x[at::2]
        u, s, h = np.linalg.svd(v, full_matrices=False)
        r = (h.conj().T * (np.sqrt(target) / s)) @ u.conj().T
        assert s[-1] - 2e-5 > np.sqrt(target)
        assert np.linalg.norm(r, ord=2) < 1
        assert np.linalg.norm(r @ v - np.sqrt(target) * np.eye(24)) < 1e-13
        rows.append(float(s[-1] ** 2))
    return rows


def sharp(x, q):
    effects = []
    for y in np.hsplit(x, 4):
        g = y.conj().T @ y
        h = y.conj().T @ (q[:, None] * y)
        bank = np.rint(p.UNIT * p.measure(np.stack([g, h]))).astype(np.int64)
        assert eigvalsh(g)[0] > 6e-6
        effects.append(dict(pass_rates=bank[0].tolist(), charge_means=bank[1].tolist()))
    return effects


def read(mounted=False):
    parent = Path(p.__file__).with_suffix(".json").read_bytes()
    extra = Path(f.__file__).with_suffix(".json").read_bytes()
    chart = p.e.m.route(12, mounted)
    prior, filtered = map(json.loads, (parent, extra))
    manifest = p.e.m.source(mounted)[0]["manifest_sha256"]
    assert all(prior[k] == v for k, v in chart.items())
    assert manifest == prior["manifest"] == filtered["manifest"]
    assert filtered["protected_sha256"] == sha256(parent).hexdigest()
    assert filtered["angle"] == f.ANGLE and filtered["passes"] == f.PASSES
    data, launch = p.layout()
    hits = list(outcomes(data, frames(data, launch)))
    records = {}
    for label, v, q in hits:
        records[label] = dict(
            minimum=inverse_check(v, 1e-7), flat_mean=float(q.mean()), banks=sharp(v, q)
        )
    joint = {}
    for offset, name in [(0, "N"), (3, "P")]:
        subset = hits[offset : offset + 3]
        v = np.vstack([a for _, a, _ in subset])
        q = np.rint(3 * np.concatenate([z for _, _, z in subset])).astype(int)
        for price in (-1, 2):
            grouped = v[q == price]
            joint[f"{name}{price:+d}"] = dict(
                per_address=len(grouped) // 2, minimum=inverse_check(grouped, 2e-7)
            )
    return dict(
        **chart,
        manifest=manifest,
        filtered_sha256=sha256(extra).hexdigest(),
        ages=list(AGES),
        order=["base52", "filtered52", "base64", "filtered64"],
        unit=p.UNIT,
        minority=records,
        interior_thirds=joint,
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
