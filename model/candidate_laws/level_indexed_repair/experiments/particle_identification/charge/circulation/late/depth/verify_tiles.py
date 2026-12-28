"""Local tiling, all 257 translations and a physical repeat of the source inquiry."""

from collections import Counter
from pathlib import Path
from functools import cache
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [
    str(HERE.parent),
    str(HERE.parents[7] / "experiments/mamenas_visser_formation"),
]
from check import load, calibrate, verify, local_reader, W, CATCH, DONORS  # noqa: E402
from read import solve  # noqa: E402
from reader import peer  # noqa: E402

BLOCK = 4**10
BASE = 15
OLD = (32677315, 33358365, 33360935)


def shift(tile):
    return 2 * (tile - BASE) * BLOCK


def collector(u, tile):
    return (u + shift(tile)) // 2 % 257 == 139


@cache
def doors(u):
    h, lane = divmod(u, 2)
    prefix, i = divmod(h, BLOCK)
    assert prefix == BASE
    out = []
    for k in range(3):
        # No root data. A call reaching the boundary would fail here.
        j, r = peer({}, 10, i, k)
        assert peer({}, 10, j, r) == (i, k)
        v = prefix * BLOCK + j
        assert peer({}, 202, h, k) == (v, r)
        out.append(2 * v + 1 - lane)
    return out


def charts(archive, tile):
    sites = set()
    for p, roster in enumerate(archive["rosters"]):
        for s, (targets, incoming) in roster.items():
            u = int(s)
            assert not collector(u, tile) and targets == doors(u)
            assert incoming == sorted(
                (v for v in targets if not collector(v, tile)), reverse=bool(p)
            )
            sites.update([u, *targets])
    return sites


def protected():
    with gzip.open(HERE.parents[3] / "outlets/full/books.json.gz", "rt") as f:
        seeds = json.load(f)["geometry"]["protectedSources"]
    assert len(seeds) == 5 and all(h * 2**53 % 4**202 == 0 for h in seeds)
    # These are the fixed face and dyadic fraction draws of placement 1.
    for n in (10, 11, 12, 13):
        locations = [h * 4**n // 4**202 for h in seeds]
        assert all(h // BLOCK != BASE for h in locations)
    assert min(locations) >= 16 * BLOCK
    assert min(seeds) > 273 * BLOCK
    for n in (10, 202):
        assert peer({}, n, 0, 1)[0] == 3


def rank_test(q):
    cols = sorted(q)
    rim = {v for u in cols for v in doors(u)}
    assert len(cols) == 36 and len(rim) == 52 and not rim.intersection(cols)
    residual = {v: sum(q.get(u, 0) for u in doors(v)) % 3 for v in rim}
    assert {v for v, z in residual.items() if z} == set(OLD)
    good = []
    for tile in range(BASE, BASE + 257):
        rows = [
            [int(u in doors(v)) for u in cols] for v in rim if not collector(v, tile)
        ]
        rows.extend([[int(v == u) for u in cols] for v in cols if collector(v, tile)])
        mode = solve(rows, len(cols))
        if mode:
            good.append(tile)
            assert all(mode)
    assert good == [BASE]
    return residual


def moved_book(book, delta):
    return {str(int(u) + delta): w for u, w in book.items()}


def compare(original, relocated, tile):
    delta = shift(tile)
    reports = []
    for key, test in relocated["cases"].items():
        src = original["cases"][key + "/0"]
        chart = relocated["rosters"][int(key[0])]
        roster = {
            str(int(u) + delta): [[v + delta for v in row] for row in data]
            for u, data in chart.items()
        }
        assert set(test["rows"]) == set(src["rows"])
        for name, trial in test["rows"].items():
            donor = int(name)
            other = src["rows"][name]
            old = [src["prep"]["books"], other["launch"]["books"], *other["probes"]]
            new = [test["prep"], trial["launch"], *trial["probes"]]
            assert len(old) == len(new) == 48
            assert (old == new) == (tile == 272)
            assert [b.get(str(W)) for b in old] == [b.get(str(W)) for b in new]
            assert chart[str(W)] == original["rosters"][int(key[0])][str(W)]
            words = [w for b in new for w in bytes.fromhex(b.get(str(W), "")) if w >= 3]
            assert local_reader(words) == ("serial", DONORS.index(donor))
            stocks = Counter(u + delta for u in src["parked"])
            last = {}
            for i, book in enumerate(new):
                grants = (
                    src["prep"]["grants"] if not i else [donor if i == 1 else CATCH]
                )
                step = dict(
                    grants=[g + delta for g in grants], books=moved_book(book, delta)
                )
                sent, lost = verify(step, roster, stocks, last)
                assert tile == 272 or not lost
                if i == 1:
                    actual = {
                        (u - delta, v - delta): n
                        for (u, v, tag), n in sent.items()
                        if tag == 0
                    }
                    ref = other["launch"]["books"]
                    edges = [
                        (int(u), doors(int(u))[k])
                        for u, z in ref.items()
                        for k in bytes.fromhex(z)
                        if k < 3
                    ]
                    assert len(edges) == 14 and Counter(edges) == actual
            reports.append(
                sum(w >= 3 for b in new for w in bytes.fromhex(b.get(str(OLD[1]), "")))
            )
    assert len(reports) == 24
    assert set(reports) == ({1, 2} if tile == 17 else {0})
    return Counter(reports)


def main():
    original = load(HERE.parent / "returns.json.gz")
    calibration = load(HERE.parents[2] / "books.json.gz")
    q, offsets = calibrate(calibration)
    protected()
    occupied = {u for c in original["cases"].values() for u in c["parked"]}
    occupied.update(u for c in original["cases"].values() for u in c["prep"]["grants"])
    occupied.update([CATCH, *DONORS])
    assert set(offsets) <= occupied
    region = charts(original, 15) | charts(calibration, 15)
    assert occupied <= region and len(region) == 243
    residual = rank_test(q)
    period = range(15, 272)

    def clear(s):
        return [t for t in period if not any(collector(u, t) for u in s)]

    assert clear(region)[0] == 17 and len(clear(region)) == 136
    for tile in (17, 272):
        relocated = load(HERE / f"tile{tile}.json.gz")
        footprint = charts(relocated, tile) | occupied
        if tile == 17:
            assert (
                len(footprint) == 181
                and len(clear(footprint)) == 146
                and tile in clear(footprint)
            )
            assert len(relocated["controls"]) == 6
            for i, panel in enumerate(relocated["controls"]):
                u = OLD[i % 3]
                assert len(panel) == 3
                for k, (price, side, n, cu, v, r, cv) in enumerate(panel):
                    assert (price, side, n, cu, v, cv) == (
                        k + 2,
                        k,
                        1,
                        0,
                        doors(u)[k],
                        1,
                    )
                    assert (
                        3 <= r < 6
                        and relocated["rosters"][i // 3][str(v)][1][r - 3] == u
                    )
                assert sum(q.get(row[4], 0) for row in panel) % 3 == residual[u] != 0
        print(tile, compare(original, relocated, tile))
    print(
        "Same 22nd-credit answer on 48 relocations. Ternary mode on 1 of 257 classes."
    )
    print("Residuals on reopened contacts:", [residual[u] for u in OLD])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
