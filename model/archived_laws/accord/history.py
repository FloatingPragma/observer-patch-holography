"""Which events, covers and page arrivals can observer 0 reconstruct?"""

import gzip
from graphlib import TopologicalSorter
from hashlib import sha256
import json
from pathlib import Path

from .audit import PIN
from .runner import publish

HERE = Path(__file__).parent


def check(pages):
    events, parents = {}, {}
    for h, page in enumerate(pages):
        assert h == page["home"]
        prev = None
        for t, e in enumerate(page["records"], 1):
            a, b = [x // 12 for x in e["seam"]]
            assert a < b
            i, j = e["version"]
            assert (h, t) in ((a, i), (b, j))
            key = (a, i, b, j)
            assert e == pages[a]["records"][i - 1] == pages[b]["records"][j - 1]
            events[key] = e
            causes = parents.setdefault(key, set())
            if prev is not None:
                causes.add(prev)
            prev = key
    # Replay in a topological order. Its arbitrary choices give no elapsed time.
    ancestors = {}
    for idx, key in enumerate(TopologicalSorter(parents).static_order()):
        row = 1 << idx
        for p in parents[key]:
            row |= ancestors[p]
        ancestors[key] = row
    n = len(events)
    free = n * (n - 1) // 2 - sum(bits.bit_count() - 1 for bits in ancestors.values())
    assert n == 1710 and free > 0
    edges = {tuple(e["seam"]) for e in events.values()}
    assert len(edges) == 30
    homes = range(len(pages))
    distances = [[0 if i == j else 21 for i in homes] for j in homes]
    for a, b in edges:
        i, j = a // 12, b // 12
        distances[i][j] = distances[j][i] = 1
    for k in homes:
        for i in homes:
            for j in homes:
                distances[i][j] = min(
                    distances[i][j], distances[i][k] + distances[k][j]
                )
    # Reconstruct every receiver's imports using the actual publication routine.
    imports = publish([{"home": h} for h in homes], sorted(edges))
    arrival = [[row["arrival"] for row in receiver] for receiver in imports]
    assert arrival == distances and arrival[0] == [p["arrival"] for p in pages]
    patches = 0
    for a, b in edges:
        i, j = a // 12, b // 12
        for r in range(6):
            pool = {h for k in (i, j) for h in homes if arrival[k][h] <= r}
            ball = {h for h in homes if min(distances[i][h], distances[j][h]) <= r}
            assert pool == ball
            patches += 1
    high = json.loads((HERE / "audit.json").read_text())["terminal"][0]["p"]
    assert 0 < high < 1
    return dict(
        events=n, unordered=free, paired_pages=patches, terminal_high=round(high, 6)
    )


def verify():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    raw = gzip.decompress((HERE / "observer0.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == PIN
    return check(json.loads(raw)["result"]["delivered"])
