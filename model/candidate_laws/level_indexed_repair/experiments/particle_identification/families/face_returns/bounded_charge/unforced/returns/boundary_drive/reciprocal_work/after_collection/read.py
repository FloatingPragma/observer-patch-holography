"""Compare equal endpoint holdings before every pulse and all later paid currents."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import struct

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
BONDS = P["BONDS"]


def audit():
    old = P["audit"]()
    gates = P["load"](HERE.parent / "books.json.gz")["gates"]["253"]
    sites, rows, outlets = run_path(str(HERE.parents[4] / "outlet_fraction/read.py"))["graph"]()
    peers = {u: sorted(v for v in rows[u] if v in rows) for u in sites}
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {f"{u}/{k}" for u in BONDS[0] for k in (0, 1)}
    readings = {}
    for key, stages in data.items():
        source, free = map(int, key.split("/"))
        assert len(stages) == 5
        total = {u: [0, 0, 0] for u in sites}
        hand = dict(zip(sites, gates["hand"], strict=True))
        observed = []
        for stage, d in enumerate(stages):
            start = Counter({source: 128, 2388: 128}) if stage else Counter({3046: free})
            counts = struct.iter_unpack("<III", bytes.fromhex(d["paid"]))
            tally = dict(zip(sites, counts, strict=True))
            assert d["sink"] == start.total() == sum(tally[u][k] for u, k in outlets)
            for u in sites:
                n = sum(tally[u])
                full, rem = divmod(n, 3)
                assert tally[u] == tuple(full + ((k - hand[u]) % 3 < rem) for k in range(3))
                hand[u] = (hand[u] + rem) % 3
                inward = sum(tally[v][rows[v].index(u)] for v in peers[u])
                assert n - inward == start[u]
                total[u] = [x + y for x, y in zip(total[u], tally[u], strict=True)]
            words = {int(u): bytes.fromhex(w) for u, w in d["local"].items()}
            assert set(words) == set(P["WATCH"])
            currents = []
            for a, b in BONDS:
                for u, v in ((a, b), (b, a)):
                    sent = [x // 8 for x in words[u] if x % 8 == rows[u].index(v)]
                    received = [x // 8 for x in words[v] if x % 8 == 3 + peers[v].index(u)]
                    assert sent == received and len(sent) == tally[u][rows[u].index(v)]
                currents.append(tally[a][rows[a].index(b)] - tally[b][rows[b].index(a)])
            if stage in (1, 4):
                n = 128 if stage == 1 else 512
                earlier = old[True, 253, source, n, free][1]
                assert all(tuple(total[u]) == earlier[u] for u in sites)
            observed.append(tuple(currents))
        readings[source, free] = observed
    for source in BONDS[0]:
        off = readings[source, 0]
        on = readings[source, 1]
        marginal = [a[0] - b[0] for a, b in zip(on, off, strict=True)]
        assert marginal == [0, 0, 0, 1, 0 if source == 3225 else -1]
        print("Source", source, "marginal E current, flight then four later pulses", marginal)
    return readings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
