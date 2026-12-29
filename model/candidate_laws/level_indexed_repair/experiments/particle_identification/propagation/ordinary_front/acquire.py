"""Read the first source bit from standard unmodified traffic and its erased twin."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
from engine import Settlement, prepare  # noqa: E402

RADIUS = 40
SERVICES = 48


def acquire():
    mesh = prepare(202, placement=1, seed=1477, stock=4)
    source = mesh.sources[0]
    assert mesh.mask[source] == 1 and source % 2 == 0
    dist = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        if dist[u] == RADIUS:
            continue
        for raw in mesh.near[u]:
            v = int(raw)
            if v != mesh.sink and v not in dist:
                dist[v] = dist[u] + 1
                queue.append(v)
    sites = sorted(dist)

    def name(u):
        return 2 * int(mesh.names[u // 2]) + u % 2 if 0 <= u < mesh.sink else None

    charts = {
        name(u): [
            [name(int(v)) for v in mesh.near[u]],
            [name(int(v)) for v in mesh.priority[u]],
        ]
        for u in sites
    }
    mask = mesh.mask.copy()
    mask[source] = 0
    result = {}
    stops = []
    for mode, trial in (("marked", mesh), ("erased", replace(mesh, mask=mask))):
        bank = Settlement(trial)
        endpoints = []
        for _ in range(SERVICES):
            bank.advance(limit=1)
            endpoints.append((bank.credit[sites] + bank.debit[sites]).tolist())
        assert int(bank.progress[0]) == SERVICES
        if mode == "marked":
            stops = endpoints
        else:
            assert stops == endpoints
        result[mode] = {name(u): bank.words(u).tobytes().hex() for u in sites}
    # The lengths at half-service cuts are recorded as increments. Native
    # service numbers establish a locality witness; the local books carry
    # the source and pilot observations.
    increments = np.diff(np.array([[0] * len(sites), *stops]), axis=0).T
    ends = {name(u): bytes(map(int, increments[i])).hex() for i, u in enumerate(sites)}
    return dict(
        source=name(source),
        sources=[name(u) for u in mesh.sources],
        collectors=[name(u) for u in range(mesh.sink) if not mesh.active[u]],
        radius=RADIUS,
        services=SERVICES,
        charts=charts,
        increments=ends,
        **result,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Verified the first 48 ordinary half-services on both source settings.")
