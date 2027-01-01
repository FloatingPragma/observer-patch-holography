"""Score a prediction at four neighbours before comparing the hidden reports."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "reports.py"))


def read(near, u, v, record):
    witnesses = sorted(i for w in (u, v) for i in near[w] if i != 40)
    i, words = record
    seen = dict(zip(witnesses, map(bytes.fromhex, words), strict=True))
    h = {}
    for j in (u, v):
        total = int(i == j)
        for w in near[j]:
            if w == 40:
                continue
            door = near[w].index(j)
            incoming = 3 + sorted(near[w]).index(j)
            total += seen[w].count(door) - seen[w].count(incoming)
        assert total in (0, 1)
        h[j] = total
    assert sum(h.values()) <= 1
    return h


def pair(near, u, v, trips):
    votes = []
    predict = {}
    for order in ((u, v), (v, u)):
        h = {}
        for i in order:
            rec = next(trips)
            assert rec[0] == i
            h[i] = read(near, u, v, rec)
        votes.append(h[u][u] * h[v][v] - h[u][v] * h[v][u])
        predict[i] = h[i][i]
    assert sum(votes) in (0, 2)
    return votes, predict


def main():
    raw = decompress((HERE / "continuous.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "bf96eb9c2770a332f5ae55a74b7a441e6c6583a68e796d8e50574b09b0444eca"
    )
    near, data = R["load"]()
    counts = Counter()
    for k, (idx, start, tape) in zip(
        range(0, R["N"], 512), json.loads(raw), strict=True
    ):
        assert idx == k and start == R["unpack"](data[k * 96 + 8 : k * 96 + 16])
        trips = iter(tape)
        for u, v in R["PAIRS"]:
            votes, predict = pair(near, u, v, trips)
            assert predict == {j: int(start[j] == 1) for j in (u, v)}
            assert sum(votes) == 2 * int(start[u] == start[v] == 1)
            counts[tuple(votes)] += 1
        assert next(trips, None) is None
    print("Ordered score pairs on 960 comparisons", counts)
    assert sum(counts.values()) == 960 and counts[1, -1] and counts[-1, 1]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
