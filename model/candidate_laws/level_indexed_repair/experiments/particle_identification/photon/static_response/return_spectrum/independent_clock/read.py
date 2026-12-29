"""Price both excursions in independent received ticks and recover all science tickets."""

import gzip
import json
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    for lv, orig in ((1, "small.json.gz"), (202, "books.json.gz")):
        base = load(HERE.parents[1] / orig)
        sites = base["sites"]
        oldpri = [
            [sites.index(v) if v in sites else None for v in base["chart"][str(u)][1]]
            for u in sites
        ]
        ports = [
            [sites.index(v) if v in sites else None for v in base["chart"][str(u)][0]]
            for u in sites
        ]
        data = load(HERE / f"level{lv}.json.gz")
        for key, arm in data.items():
            j, orientation, live, power = key.split("/")
            j = int(j)
            live = int(live)
            k = int(power) // 3
            if orientation == "unretired":
                assert arm["retired"] == [] and arm["turns"] == [[1, 0]]
                src = list(bytes.fromhex(arm["pages"]["0"]))
                assert oldpri[0][src[0] - 3] == 6
                outs = [ports[0][w] for w in src[1:]]
                assert outs == ([5, 1] if live else [5])
                for v in outs:
                    words = bytes.fromhex(arm["pages"][str(v)])
                    assert len(words) == 1 and oldpri[v][words[0] - 3] == 0
                continue
            assert len(arm["retired"]) == k * 3
            for idx, (v, c, d, stock, sink) in enumerate(arm["retired"]):
                assert sink == idx and stock >= 1 and v in (0, 12, 13)
                p = bytes.fromhex(arm["pages"][str(v)])[: c + d]
                assert sum(w >= 3 for w in p) == c and sum(w < 3 for w in p) == d
            expected = base["groups"]["far/0"][j] if live else {}
            assert len(arm["turns"]) == k and arm["launch"] == int(live and k > 0)
            pages = arm["pages"]
            pri = list(oldpri)
            pri[0] = arm["sourcePriority"]
            tickages = []
            returnages = []
            inputcounts = Counter()
            issued = Counter()
            for i, p in pages.items():
                u = int(i)
                remaining = []
                for w in bytes.fromhex(p):
                    if w < 3:
                        v = ports[u][w]
                        if u == 6 and issued[u, v] < k:
                            issued[u, v] += 1
                            continue
                        if u == 0:
                            tickages.append(inputcounts[0])
                        remaining.append(w)
                    else:
                        v = pri[u][w - 3]
                        if v == 6 and inputcounts[u] < k:
                            inputcounts[u] += 1
                            continue
                        if u == 0:
                            returnages.append(inputcounts[0])
                        remaining.append(3 + oldpri[u].index(v))
                assert bytes(remaining).hex() == expected.get(i, "")
            assert set(expected) <= set(pages)
            assert all(issued[6, v] == inputcounts[v] == k for v in (0, 12, 13))
            # The reservoir turns continue after the last admission on the
            # identical clock-only fork, independently of the target and receiver.
            if not live:
                assert all(d == 0 for c, d in arm["turns"])
                assert [c for c, d in arm["turns"]] == list(range(1, k + 1))
                continue
            if k:
                assert all(0 <= d <= len(tickages) for c, d in arm["turns"])
                assert tickages[:3] == [
                    min(k, t) for t in ((1, 6, 9) if j == 85 else (1, 4, 10))
                ]
            if k == 11 and orientation in ("first", "last"):
                arrivals = [6, 9] if j == 85 else [4, 10]
                assert returnages[:2] == [
                    v - int(orientation == "last") for v in arrivals
                ]
            if k == 3:
                assert tickages[:3] == [1, 3, 3]
        assert len(data) == 28
    print(
        "Both levels: same complete science words in 36 mixed or no-clock arms, with 12 clock-only controls."
    )
    print(
        "Successive science issues: 1,6,9 (5 then 3 ticks); held flight 1,4,10 (3 then 6 ticks)."
    )


if __name__ == "__main__":
    assert __debug__
    main()
