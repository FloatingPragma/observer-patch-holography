"""Check which complete inner books can distinguish a measured outer relocation."""

import argparse
from collections import Counter, deque
from functools import lru_cache
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
sys.path[:0] = [
    str(CUT),
    str(CUT / "shared"),
    str(CUT / "entropy_volume/material_probe"),
]
from read_probe import book, load, transfers  # noqa: E402
from measure import rims  # noqa: E402
from verify import counts  # noqa: E402


def opening(seed):
    archive = (
        CUT / "nested_sources" if seed == 1501 else CUT
    ) / f"books-202-{seed}.json.gz"
    data = load(archive)
    sites = {int(h): a for h, a in data["sites"].items()}
    pairs, sink = data["sourcePairs"], data["sink"]
    assert pairs == [[0, 3], [2, 9], [4, 13], [6, 1]]
    layers = list(rims(sites, sink))
    assert len(layers) == 9
    dist = {0: 0}
    todo = deque([0])
    while todo:
        h = todo.popleft()
        for v in sites[h]["near"]:
            if v in sites and v not in dist:
                dist[v] = dist[h] + 1
                todo.append(v)
    homes = sorted({h for pair in pairs for h in pair})
    location_books = []
    inventories = []
    currents = []
    for mask in range(16):
        source = [pair[(mask >> i) & 1] for i, pair in enumerate(pairs)]
        raw = data["modes"]["location"]["runs"][str(mask)]
        words = book(raw["words"])
        inventory = {
            h: sum(1 if (w & 7) < 3 else -1 for w in words.get(h, b"")) for h in homes
        }
        assert Counter(source) == Counter(inventory)
        location_books.append(words)
        inventories.append(inventory)
        currents.append(counts(raw, sites, source, sink))

    def inventory_inside(k, mask):
        region, rim = layers[k]
        paid = currents[mask]
        current = sum(
            paid.get((h, sites[h]["near"].index(v)), 0)
            - paid.get((v, sites[v]["near"].index(h)), 0)
            for h, v in rim
        )
        assert current == sum(inventories[mask][h] for h in homes if h in region)
        return current

    @lru_cache(maxsize=None)
    def reading(k, mask):
        region, rim = layers[k]
        boundary = {h for h, _ in rim} | {v for _, v in rim}
        pool = region | boundary
        words = location_books[mask]
        events = []
        for h, v in rim:
            for u, w in ((h, v), (v, h)):
                rows = transfers(words, sites, u, w)
                for ticket, issue, sc, receipt, rc in rows:
                    offset = sites[u]["credit"] + sites[u]["debit"]
                    events.append(
                        (
                            u,
                            w,
                            ticket,
                            issue,
                            sc,
                            receipt,
                            rc,
                            words[u][issue - offset - 1] >> 3,
                        )
                    )

        def pooled(stations):
            return tuple(words.get(h, b"") for h in sorted(stations))

        return tuple(events), pooled(boundary), pooled(pool)

    matches = []
    eligible = {}
    for k in range(1, len(layers)):
        eligible[k] = []
        for bit, (u, v) in enumerate(pairs):
            if min(dist[u], dist[v]) <= k + 1 or dist[u] == dist[v]:
                continue
            eligible[k].append(bit)
            for m in range(16):
                if m & (1 << bit):
                    continue
                n = m | (1 << bit)
                assert inventory_inside(k, m) == inventory_inside(k, n)
                separation = min(dist[u], dist[v])
                assert (
                    abs(
                        inventory_inside(separation, m)
                        - inventory_inside(separation, n)
                    )
                    == 1
                )
                assert sum(inventories[m].values()) == sum(inventories[n].values()) == 4
                equal = [x == y for x, y in zip(reading(k, m), reading(k, n))]
                assert equal[0] >= equal[1] >= equal[2]
                matches.append(dict(cut=k, bit=bit, masks=[m, n], same=equal))
    rectangles = []
    for k, bits in eligible.items():
        if k < 2:  # strictly positive, distinct nominal apertures 1 and k
            continue
        for i, j in combinations(bits, 2):
            for a in range(16):
                if a & (1 << i | 1 << j):
                    continue
                settings = [a, a | 1 << i, a | 1 << j, a | 1 << i | 1 << j]
                readings = [reading(k, m)[2] for m in settings]
                rectangles.append(
                    dict(
                        outerAperture=k,
                        switches=[i, j],
                        masks=settings,
                        sameAll=len(set(readings)) == 1,
                    )
                )
    # Independently metered central unit and bilateral boundary control.
    controls = []
    for mask in (0, 1):
        raw = data["modes"]["present"]["runs"][str(mask)]
        words = book(raw["words"])
        p = counts(raw, sites, [0] if mask else [], sink)
        d0 = sum(1 if w & 7 < 3 else -1 for w in words.get(0, b""))
        net = []
        for k in (1, 2):
            _, rim = layers[k]
            net.append(
                sum(
                    p.get((h, sites[h]["near"].index(v)), 0)
                    - p.get((v, sites[v]["near"].index(h)), 0)
                    for h, v in rim
                )
            )
        assert (mask, d0, net) == (mask, mask, [mask, mask])
        controls.append([mask, d0, net])
    fixed = [0, 4, 8, 12]
    budget = {m: [inventory_inside(k, m) for k in (1, 2, 4, 6, 8)] for m in fixed}
    for m, (q1, q2, q4, q6, q8) in budget.items():
        assert q1 == q2 == 1 and q8 == 4
        assert 4 - q6 == ((m >> 2) & 1) and 3 - q4 == ((m >> 3) & 1)
    assert len(matches) == 56 and len(rectangles) == 4
    assert sum(r["sameAll"] for r in rectangles) == (4 if seed == 1501 else 0)
    assert sum(v <= 3 for v in dist.values()) == 20
    example = [x for x in matches if x["cut"] == 1 and x["masks"] == [11, 15]]
    assert len(example) == 1 and all(example[0]["same"])
    return dict(
        orderOfPairComparisons=[
            "datedTickets",
            "bothBoundaryBooks",
            "allBooksThroughOuterWitnesses",
        ],
        comparisons=matches,
        rectangles=rectangles,
        centralFundingControl=controls,
        rawSourceDifferences={
            str(m): dict((str(h), inventories[m][h]) for h in homes) for m in fixed
        },
        enclosedAtCuts1_2_4_6_8={str(m): values for m, values in budget.items()},
        homesThroughCut2Witnesses=sum(v <= 3 for v in dist.values()),
        commonExample=[
            inventory_inside(1, 11),
            inventory_inside(1, 15),
            inventory_inside(6, 11),
            inventory_inside(6, 15),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires assertions")
    data = {str(seed): opening(seed) for seed in (1499, 1500, 1501)}
    path = HERE / "comparisons.json"
    raw = json.dumps(data, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for seed, d in data.items():
        ms = d["comparisons"]
        rect = d["rectangles"]
        print(
            seed,
            len(ms),
            [sum(row["same"][k] for row in ms) for k in range(3)],
            "two-aperture equal rectangles",
            sum(r["sameAll"] for r in rect),
            "/",
            len(rect),
        )
