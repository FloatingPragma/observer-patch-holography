"""Measure closed circuits responding to a single ancestor in the sealed survey."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ..cycles import prices
from ..transit import phase, surveys
from ...unison_loom import reader
from . import read

FIELDS = ("t", "src", "v", "gamma", "s", "d", "current", "now", "after", "prior")
HERE = read.HERE


def mask_ring(owners, signed):
    """Require exactly one ancestor in the union across all incident edges."""
    corner = np.full((len(owners), signed.shape[1]), -1, dtype=np.int32)
    by_v = signed.T.tocsr()
    sizes = np.diff(by_v.indptr)
    for size in np.unique(sizes):
        idx = np.flatnonzero(sizes == size)
        sides = by_v.indices[by_v.indptr[idx, None] + np.arange(size)]
        labels = owners[:, sides]
        first = np.where(labels == -1, owners.shape[1], labels).min(axis=2)
        last = labels.max(axis=2)
        corner[:, idx] = np.where((first == last) & (first >= 0), first, -1)
    return corner


def extract(info, tape, chunk=128):
    T = info["passes"]
    pair, ends, hops = read.geometry(info)
    a, b = pair.T
    mesh = reader.layout(info)
    ring = prices.kick_matrix(mesh)
    ring.data = np.sign(ring.data).astype(np.int16)
    assert np.array_equal(ring.indices.reshape(-1, 2), ends)
    words = sphere._codes(info).reshape(-1, T, 3).transpose(1, 0, 2)
    loads = words[:, :, 0] // 27
    close = (ring.T @ tape["close"].T).T
    all_g = np.empty(close.shape, dtype=np.int16)
    parts = []
    for first in range(0, T, chunk):
        idx = slice(first, first + chunk)
        lab = tape["lab"][idx]
        slots = (lab[:, a] == b[:, None]).argmax(2)
        w = words[idx][np.arange(len(lab))[:, None], a, slots].astype(np.int16)
        gains = w // 3 % 3 - w // 27
        all_g[idx] = (ring.T @ gains.T).T
        wins = tape["lo"][idx] > tape["hi"][idx]
        owners = np.empty(gains.shape, dtype=np.int32)
        sources, links = read.derivative(pair, lab, loads[idx], wins, owners)
        selected = mask_ring(owners, ring)
        diff = np.zeros_like(gains)
        diff[links[:, 0], links[:, 2]] = links[:, 3]
        gamma = (ring.T @ diff.T).T
        t, v = np.nonzero((selected >= 0) & (gamma != 0))
        src = selected[t, v]
        sig = 2 * wins[t, src].astype(int) - 1
        near = np.full((len(lab), len(hops)), 127, np.int8)
        for j, choices in enumerate(sources):
            sites = ends[choices].ravel()
            if len(sites):
                near[j] = hops[sites].min(0)
        parts.append(np.column_stack([t + first, src, v, gamma[t, v], sig, near[t, v]]))
    indices = np.concatenate(parts)
    indices = indices[indices[:, 0] > 0]
    t, src, v, g, s, d = (
        indices[np.lexsort(tuple(indices[:, :3].T[::-1]))].astype("<i4").T
    )
    prior = phase.prior(close, all_g.astype(np.int64))[t - 1, v]
    now = tape["rate"][t, v]
    after = np.zeros_like(now)
    ok = t + 1 < T
    after[ok] = tape["rate"][t[ok] + 1, v[ok]]
    return dict(
        t=t + 1,
        src=src,
        v=v,
        gamma=g,
        s=s,
        d=d,
        current=all_g[t, v].astype("<i4"),
        now=now,
        after=after,
        prior=prior,
    )


def digest(data):
    h = sha256()
    for key in FIELDS:
        dtype = "<f8" if key in ("now", "after", "prior") else "<i4"
        h.update(np.asarray(data[key], dtype=dtype).tobytes())
    return h.hexdigest()


def run(out, roots):
    records = {}
    for seed, root in zip(read.SEEDS, roots, strict=True):
        info, tape, manifest = surveys.open_survey(root, 0)
        assert (
            manifest
            == json.loads((HERE / "receipts.json").read_bytes())["histories"][seed][
                "manifest"
            ]
        )
        faces = np.asarray(info["faces"], dtype="<i4")
        if records:
            np.testing.assert_array_equal(faces, np.load(out / "faces.npy"))
        else:
            np.save(out / "faces.npy", faces)
        data = extract(info, tape)
        records[seed] = dict(
            manifest=manifest,
            writes=info["passes"],
            digest=digest(data),
            rows=len(data["v"]),
        )
        np.savez_compressed(out / (seed + "-ring.npz"), **data)
        print(seed, records[seed], file=sys.stderr, flush=True)
        del info, tape
    return dict(
        plan=sha256((HERE / "RING_PLAN.md").read_bytes()).hexdigest(),
        faces=sha256(faces.tobytes()).hexdigest(),
        histories=records,
    )


def load(seed):
    pin = json.loads((HERE / "loops.json").read_bytes())["histories"][seed]
    with np.load(HERE / (seed + "-ring.npz"), allow_pickle=False) as archive:
        data = dict(archive)
    assert digest(data) == pin["digest"]
    return pin["writes"], data


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]), map(Path, sys.argv[2:])), indent=1))
