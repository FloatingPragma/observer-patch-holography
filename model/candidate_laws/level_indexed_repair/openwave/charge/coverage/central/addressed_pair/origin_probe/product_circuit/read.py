"""Check the field-reversal and replacement controls on the two caught branches."""

import gzip
import json
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
C = (33358343, 33358338, 33363973, 33363974, 33363969, 33358336)
ENDS = (C[0], C[3])
RING = (32670721, 33358336, 33363969, 33360896, 32674305, 32676864)


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def read(root, *, verbose=True):
    archive = load(HERE / "circuit_books.json.gz")
    old = load(root / "books.json.gz")
    chart = {int(k): v for k, v in archive["chart"].items()}
    assert all(
        old["chart"][str(u)] == chart[u] for u in chart if str(u) in old["chart"]
    )
    rows = archive["trials"]
    assert len(rows) == 240
    expected = {}
    for key, row in rows.items():
        mount, priority, first, mask, direction, fresh = key.split("/")
        priority, first, mask, direction, fresh = map(
            int, (priority, first, mask, direction, fresh)
        )
        lo, hi = row["cuts"]
        glo, ghi = row["grant_cuts"]
        pair = "BA" if first else "AB"
        science = old["trials"][f"{priority}/{pair}/clear/0"]
        assert [step for _, _, step in row["words"][:lo]] == science["words"][
            : science["start"]
        ]
        assert lo == science["start"] == 7
        assert row["arrivals"] == (list(ENDS) if first else list(reversed(ENDS)))
        assert set(row["retained"]) == {c for i, c in enumerate(ENDS) if mask >> i & 1}
        ordered = []
        loads = Counter(dict.fromkeys((*RING, C[1], C[2]), 1))
        by_event = Counter((i, u) for i, u in row["grants"])
        withheld = Counter((i, v) for i, v in row["parked"])
        for i, (u, v, step) in enumerate(row["words"]):
            for h in ENDS:
                loads[h] -= withheld[i, h]
            assert set(step) == {str(u), str(v)}
            (side,) = bytes.fromhex(step[str(u)])
            (receipt,) = bytes.fromhex(step[str(v)])
            assert side < 3 and chart[u][side] == v
            assert receipt == 3 + sorted(
                set(chart[v]) - set(archive["drains"]), reverse=not priority
            ).index(u)
            for h in set(C) | set(RING):
                loads[h] += by_event[i, h]
            assert loads[u] >= 2
            loads[u] -= 1
            loads[v] += 1
            ordered.append((u, v))
        assert all(v >= 0 for v in loads.values())
        driven = Counter(ordered[lo:hi])
        net = tuple(
            driven[u, v] - driven[v, u] for u, v in zip(C, C[1:] + C[:1], strict=True)
        )
        assay_grants = Counter((i, u) for i, u in row["grants"][ghi:])
        prices = []
        for j, u in enumerate(ENDS):
            bids = row["bids"][str(u)]
            assert len(bids) == 3 and {v for v, c in bids} == set(chart[u])
            assert ordered[hi + 3 * j : hi + 3 * (j + 1)] == [(u, v) for v, c in bids]
            assert all(
                assay_grants[hi + 3 * j + t, u] == c for t, (v, c) in enumerate(bids)
            )
            prices.append(sum(c for v, c in bids))
        assert len(ordered) == hi + 6
        # All follow-up debits, credits and local bids agree when exchanging
        # the two separable origins or substituting two fresh local grants.
        signature = (row["words"][lo:], row["bids"], row["grants"][glo:])
        selected = (mount, priority, mask, direction)
        if selected in expected:
            assert signature == expected[selected]
        else:
            expected[selected] = signature
        if direction == 0:
            assert net == (0,) * 6 and ghi == glo
            assert prices == [4 - int(bool(mask & (1 << j))) for j in range(2)]
            continue
        if mount in ("matched", "extra"):
            assert net == (direction,) * 3 + (0,) * 3
        if mount == "balanced":
            assert sum(net) == 3 * direction
        table = {
            ("home", -1): (8, [2, 3]),
            ("home", 1): (10, [1, 2]),
            ("balanced", -1): (11, [2, 2]),
            ("balanced", 1): (7, [2, 2]),
            ("matched", -1): (21, [1, 1]),
            ("matched", 1): (7, [2, 2]),
            ("extra", -1): (25, [1, 2]),
            ("extra", 1): (16, [1, 2]),
        }
        bill, product_bids = table[mount, direction]
        assert ghi - glo == bill - mask.bit_count() and prices == product_bids
    if verbose:
        print(
            "240 exposures: the signed payment on every measured edge reverses; both real and replacement catches reproduce the reading."
        )
        print(
            "Two local three-job bills at + and − drive: 2/2 and 1/1. Extra complete turns at unchanged net current give 1/2 in both directions."
        )
    def totals(mount, direction):
        bids = expected[mount, 0, 3, direction][1]
        return tuple(sum(cost for _, cost in bids[str(u)]) for u in ENDS)

    return {m: [totals(m, direction) for direction in (1, -1)] for m in ("matched", "extra")}


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Use assertions and optionally the origin_probe directory.")
    read(Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else HERE.parent)
