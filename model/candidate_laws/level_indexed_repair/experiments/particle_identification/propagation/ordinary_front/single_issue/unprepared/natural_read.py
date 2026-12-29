"""Find uninterrupted graph geodesics in actual dated single-surplus histories."""

import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
door = run_path(str(PI / "levels.py"))["door"]


def examine(level, row):
    walks = row["lastWalk"]
    stations = [int(x[0]) for x in walks]
    last_i, last_r = {}, {}
    for i, (u, v, w, r, issue, receipt) in enumerate(walks):
        u = int(u)
        assert w & 7 < 3 and issue >= 1
        if u in last_i:
            assert issue == last_i[u] + 1
        last_i[u] = issue
        if v is None:
            assert i == len(walks) - 1 and r is None and receipt is None
            continue
        v = int(v)
        assert v == stations[i + 1] and door(level, u, w & 7)[0] == v
        assert 3 <= r & 7 < 6 and w >> 3 == r >> 3 and receipt >= 1
        if v in last_r:
            assert receipt == last_r[v] + 1
        last_r[v] = receipt
    lengths = []
    for i, u in enumerate(stations):
        seen = {u}
        layer = {u}
        n = 0
        for v in stations[i + 1 :]:
            layer = {door(level, x, k)[0] for x in layer for k in range(3)} - seen
            if v not in layer:
                # The deficit cannot decrease on subsequent single contacts.
                break
            seen.update(layer)
            n += 1
        lengths.append(n)
    peak = max(lengths, default=0)
    start = lengths.index(peak) if peak else 0
    n12 = sum(n >= 12 for n in lengths)
    possible = max(0, len(stations) - 12)
    print(
        level,
        "working transfers",
        max(0, len(stations) - 1),
        "12-contact shortest windows",
        n12,
        "/",
        possible,
        "longest",
        peak,
        "first start index",
        start,
        "first payer issue / last receiving credit",
        (walks[start][4], walks[start + peak - 1][5]) if peak else None,
    )
    return peak, n12, possible


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    rows = json.loads(
        gzip.decompress(
            (PI / "joint/pair_line/return_scan/natural/books.json.gz").read_bytes()
        )
    )
    rows.update(json.loads(gzip.decompress((HERE / "natural.json.gz").read_bytes())))
    for level in (0, 1, 2, 3, 4, 5, 202):
        examine(level, rows[str(level)])
    ensemble = json.loads(gzip.decompress((HERE / "seeds202.json.gz").read_bytes()))
    assert set(ensemble) == {str(seed) for seed in range(1478, 1493)}
    tally = []
    for seed in range(1477, 1493):
        row = rows["202"] if seed == 1477 else ensemble[str(seed)]
        print("seed", seed, end=" ")
        tally.append(examine(202, row))
    print(
        "Across the sixteen bounded tails:",
        sum(n for _, n, _ in tally),
        "of",
        sum(m for _, _, m in tally),
        "shortest twelve-contact windows;",
        sum(n > 0 for _, n, _ in tally),
        "histories contain one.",
    )
