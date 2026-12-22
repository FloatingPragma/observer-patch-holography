"""Extract measured ring responses from the independent 1279 deliveries.

From the repository root run

    python -m model.candidate_laws.unison_shuttle.relays.audit_ring \\
        ../temp/shuttle-20261219/energy/ring-audit \\
        ../runs/shuttle-L3-{717002,818010,919006,1020040,1130007}

Only the signed finite gain difference gamma uses the two-column table.
After the final label no following ring reading exists. Four zeros denote it.
"""

from collections import defaultdict, deque
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np

from ...chime import sphere
from ..transit import audit_phase, phase, surveys
from . import audit

NAMES = ("t", "src", "v", "gamma", "s", "d", "current")


def corner_map(ring):
    edges = ring.tocsc()
    assert np.all(np.diff(edges.indptr) == 2)
    sites = edges.indices.reshape(-1, 2)
    directions = edges.data.reshape(-1, 2).astype(int)
    assert np.all(abs(directions) == 1)
    graph = [[] for _ in range(ring.shape[0])]
    for a, b in sites.tolist():
        graph[a].append(b)
        graph[b].append(a)
    distances = np.full((len(graph), len(graph)), -1, dtype=int)
    for i, row in enumerate(distances):
        row[i] = 0
        queue = deque([i])
        while queue:
            v = queue.popleft()
            for j in graph[v]:
                if row[j] < 0:
                    row[j] = row[v] + 1
                    queue.append(j)
    assert np.all(distances >= 0)
    return sites, directions, np.minimum(distances[sites[:, 0]], distances[sites[:, 1]])


def unique(changes, owner, sites, directions, incident):
    # First find candidate corners from nonzero terms. Then check EVERY
    # edge of each ring, including mixed ancestors and zero responses.
    sums = defaultdict(int)
    for _, edge, delta, _, _ in changes:
        for v, orientation in zip(sites[edge], directions[edge], strict=True):
            sums[v] += orientation * delta
    out = []
    for v, gamma in sums.items():
        roots = {owner[e] for e in incident[v] if e in owner}
        if gamma and len(roots) == 1 and -1 not in roots:
            out.append((roots.pop(), v, gamma))
    return sorted(out)


def extract(info, tape):
    ends, by_home, _ = audit.topology(info["faces"])
    ring, gain, _, _ = audit_phase.census(info, tape)
    sites, directions, distance = corner_map(ring)
    incident = np.split(ring.indices, ring.indptr[1:-1])
    for e, (i, j) in enumerate(ends):
        assert set(sites[e]) == set(info["faces"][i]) & set(info["faces"][j])
    turns = (ring @ gain.T).T.astype(np.int32)
    history = phase.prior((ring @ tape["close"][:-1].T).T, turns[:-1])
    T = info["passes"]
    words = sphere._codes(info).reshape(len(by_home), T, 3)
    first = words[:, :, 0].T
    odd = (first // 27 + first // 9 % 3) % 2 == 1
    high = np.arange(len(by_home))
    data = []
    for k in range(1, T):
        order = tape["lab"][k]
        initial = order[:, 0]
        selected = np.flatnonzero(
            odd[k] & (high > initial) & (initial[initial] == high)
        )
        if not selected.size:
            continue
        sources = [by_home[j][initial[j]] for j in selected]
        lo, hi = tape["lo"][k], tape["hi"][k]
        changes, owner = audit.sensitivity(
            sources,
            order.tolist(),
            words[:, k],
            lo,
            hi,
            ends,
            by_home,
            with_ancestry=True,
        )
        assert all(f == gain[k, e] for _, e, _, _, f in changes)
        near = distance[sources].min(axis=0)
        for src, v, gamma in unique(changes, owner, sites, directions, incident):
            sign = 1 if lo[src] > hi[src] else -1
            data.append((k + 1, src, v, gamma, sign, near[v], turns[k, v]))
    columns = np.array(data, dtype="<i4").reshape(-1, len(NAMES)).T
    result = dict(zip(NAMES, columns, strict=True))
    t, v = result["t"], result["v"]
    now = np.asarray(tape["rate"][t - 1, v], dtype="<f8")
    after = np.zeros_like(now)
    use = t < T
    after[use] = tape["rate"][t[use], v[use]]
    return dict(
        **result, now=now, after=after, prior=np.asarray(history[t - 2, v], dtype="<f8")
    )


def run(target, *roots):
    target.mkdir(exist_ok=True, parents=True)
    faces = None
    for root, (key, pin) in zip(roots, audit.PINS, strict=True):
        info, tape, digest = surveys.open_survey(root, 1279)
        assert digest == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        seed = key.split("-")[1].split("/")[0]
        if faces is None:
            faces = np.asarray(info["faces"], dtype="<i4")
            np.save(target / "faces.npy", faces)
        np.testing.assert_array_equal(faces, info["faces"])
        data = extract(info, tape)
        np.savez_compressed(target / (seed + ".npz"), **data)
        print(seed, len(data["t"]), "rings at 1279", digest, flush=True)
        del info, tape, data


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
