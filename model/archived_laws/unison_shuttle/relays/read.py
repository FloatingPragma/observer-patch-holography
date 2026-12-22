"""Identify unambiguous descendants of fresh fair choices in a delivery at 0."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...chime import sphere
from ...unison_loom import reader
from ..journeys.survey import SEEDS
from ..transit import surveys

HERE = Path(__file__).parent
DTYPE = dict(
    t="<i4",
    src="<i4",
    e="<i4",
    delta="i1",
    s="i1",
    d="i1",
    f="i1",
    Y="<f8",
    Ynext="<f8",
    close="<f8",
)


def geometry(info):
    mesh = reader.layout(info)
    ends = np.array(
        [sorted(set(info["faces"][i]) & set(info["faces"][j])) for i, j in mesh.pair]
    )
    graph = csr_matrix((np.ones(len(ends)), ends.T), shape=(mesh.corners, mesh.corners))
    hops = shortest_path(graph, directed=False, unweighted=True)
    assert hops.max() < 127
    return mesh.pair, ends, hops.astype(np.int8)


def derivative(pair, lab, load, lower_wins, owners=None):
    """Two entries of each local split table, independent of selected signs.

    Rows have separate orders. A home with two possible ancestors is censored
    permanently, including at every later contact in this write.
    """
    a, b = pair.T
    left = (lab[:, a] == b[:, None]).argmax(2)
    right = (lab[:, b] == a[:, None]).argmax(2)
    source = (left == 0) & (right == 0) & ((load[:, a] + load[:, b]) % 2 == 1)
    sides = np.where(source, 0, lower_wins).astype(np.int8)
    # -1 is no source, -2 is a union of at least two different sources.
    ancestor = np.full(load.shape, -1, dtype=np.int32)
    slots = np.zeros_like(load, dtype=np.int8)
    # Column 0 gives the high winner at any selected contact. Column 1 gives low.
    table = np.repeat(load[:, :, None], 2, axis=2).astype(np.int8)
    left_to_read = left.size
    hits = []
    while left_to_read:
        t, e = np.nonzero((slots[:, a] == left) & (slots[:, b] == right))
        if not len(t):
            raise ValueError("contact order contains a cycle")
        i, j = a[e], b[e]
        p, q = ancestor[t, i], ancestor[t, j]
        both = np.where((p == -1) | (p == q), q, np.where(q == -1, p, -2))
        fresh = source[t, e]
        assert np.all(both[fresh] == -1)
        both[fresh] = e[fresh]
        if owners is not None:
            owners[t, e] = both
        ancestor[t, i] = ancestor[t, j] = both
        slots[t, i] += 1
        slots[t, j] += 1
        left_to_read -= len(e)
        keep = both != -2
        t, e, i, j, fresh, both = (x[keep] for x in (t, e, i, j, fresh, both))
        coin = np.repeat(sides[t, e, None], 2, axis=1)
        coin[fresh, 1] = 1
        low = table[t, i]
        total = low + table[t, j]
        after = (total + coin) // 2
        table[t, i], table[t, j] = after, total - after
        gain = after - low
        delta = gain[:, 1] - gain[:, 0]
        assert np.all(abs(delta) <= 1) and np.all(delta[both < 0] == 0)
        hit = delta != 0
        if hit.any():
            hits.append(
                np.column_stack(
                    [v[hit] for v in (t, both, e, delta, gain[:, 0], gain[:, 1])]
                )
            )
    assert np.all(slots == 3)
    return source, (np.concatenate(hits) if hits else np.empty((0, 6), dtype=int))


def extract(info, tape, chunk=128):
    pair, ends, hops = geometry(info)
    T = info["passes"]
    words = sphere._codes(info).reshape(-1, T, 3).transpose(1, 0, 2)
    load = words[:, :, 0] // 27
    assert "seed" not in info and np.all(load.sum(1) == len(load[0]))
    parts = []
    for first in range(1, T, chunk):
        idx = slice(first, first + chunk)
        order = tape["lo"][idx] > tape["hi"][idx]
        mask, hits = derivative(pair, tape["lab"][idx], load[idx], order)
        if not len(hits):
            continue
        t, src, e, delta, no, yes = hits.T
        s = 2 * order[t, src].astype(int) - 1
        near = np.full((len(mask), len(hops)), 127, np.int8)
        for j, choices in enumerate(mask):
            sites = ends[choices].ravel()
            if len(sites):
                near[j] = hops[sites].min(0)
        d = near[t[:, None], ends[e]].min(1)
        t = t + first
        i, j = pair[e].T
        slot = (tape["lab"][t, i] == j[:, None]).argmax(1)
        w = words[t, i, slot].astype(int)
        f = w // 3 % 3 - w // 27
        np.testing.assert_array_equal(f, np.where(s == 1, yes, no))
        assert np.count_nonzero(src == e) == mask.sum()
        y = (tape["lo"][t, e] + tape["hi"][t, e]) / 2
        ny = np.zeros_like(y)
        avail = t + 1 < T
        k, col = t[avail] + 1, e[avail]
        ny[avail] = (tape["lo"][k, col] + tape["hi"][k, col]) / 2
        parts.append((t + 1, src, e, delta, s, d, f, y, ny, tape["close"][t, e]))
    arrays = [np.concatenate(v) for v in zip(*parts, strict=True)]
    perm = np.lexsort(tuple(arrays[2::-1]))
    return {
        k: v[perm].astype(dt) for (k, dt), v in zip(DTYPE.items(), arrays, strict=True)
    }


def digest(data):
    h = sha256()
    for k, dt in DTYPE.items():
        h.update(np.asarray(data[k], dtype=dt).tobytes())
    return h.hexdigest()


def load(seed):
    pin = json.loads((HERE / "receipts.json").read_bytes())["histories"][seed]
    with np.load(HERE / (seed + ".npz"), allow_pickle=False) as arc:
        data = dict(arc)
    assert digest(data) == pin["digest"]
    return pin["writes"], data


def run(out, roots):
    base = json.loads((HERE.parent / "journeys" / "survey.json").read_bytes())[
        "histories"
    ]
    records = {}
    for seed, root in zip(SEEDS, roots, strict=True):
        info, tape, manifest = surveys.open_survey(root, 0)
        assert (
            base[seed]["manifest"] == manifest
            and base[seed]["closes"] == info["passes"]
        )
        data = extract(info, tape)
        records[seed] = dict(
            manifest=manifest,
            writes=info["passes"],
            digest=digest(data),
            sources=int(np.sum(data["src"] == data["e"])),
            targets=len(data["t"]),
        )
        np.savez_compressed(out / (seed + ".npz"), **data)
        print(seed, records[seed], file=sys.stderr, flush=True)
        del info, tape
    return dict(
        plans={
            key: sha256((HERE / key).read_bytes()).hexdigest()
            for key in ("PLAN.md", "CLOSE_PLAN.md")
        },
        histories=records,
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1]), map(Path, sys.argv[2:])), indent=1))
