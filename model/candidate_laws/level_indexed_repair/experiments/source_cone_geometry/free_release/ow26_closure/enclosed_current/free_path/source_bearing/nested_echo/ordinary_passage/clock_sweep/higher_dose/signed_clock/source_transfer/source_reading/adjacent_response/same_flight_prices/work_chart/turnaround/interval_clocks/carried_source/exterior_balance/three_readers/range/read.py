"""Compare the first three direct echoes at 16 with independent one-unit purchases."""

from collections import Counter
from itertools import permutations
from math import isclose, sqrt
from pathlib import Path
from runpy import run_path


def past_words(snapshot):
    """Prefix needed at each home by the four readers before launch."""
    tapes = {int(u): bytes.fromhex(row[2]) for u, row in snapshot.items()}
    issued = {}
    for u, word in tapes.items():
        counts = Counter()
        for i, x in enumerate(word, 1):
            assert 0 <= x < 6
            if x < 3:
                v = snapshot[str(u)][0][x]
                counts[v] += 1
                issued[u, v, counts[v]] = i
    limits = {}
    pending = [(u, len(tapes[u])) for u in (16, 33, 7, 29)]
    while pending:
        u, k = pending.pop()
        if limits.get(u, 0) >= k:
            continue
        limits[u] = k
        ordinal = Counter()
        for x in tapes[u][:k]:
            if x >= 3:
                v = snapshot[str(u)][1][x - 3]
                ordinal[v] += 1
                pending.append((v, issued[v, u, ordinal[v]]))
    return {u: tapes[u][:k] for u, k in limits.items()}


def verify_speed(ratio):
    """Smallest speed ceiling consistent with three equal intervals, no handling."""
    best = 1.0
    for first, middle, last in permutations((1, ratio, 1)):
        lengths = (first, middle, last)
        times = (1, 3, 5)
        long = times[lengths.index(ratio)]
        short = min(t for t, d in zip(times, lengths, strict=True) if d == 1)
        beta = (ratio - 1) / (long + short * ratio)
        # R gives constructive constant radial velocities for every target.
        radius = 1 / (1 - short * beta)
        speeds = [
            (radius - d) / (radius * t) for d, t in zip(lengths, times, strict=True)
        ]
        assert isclose(max(map(abs, speeds)), beta) and beta < 1
        if middle == ratio:
            assert isclose(beta, (ratio - 1) / (ratio + 3))
        best = min(best, beta)
    assert isclose(best, (ratio - 1) / (ratio + 5))


def verify_joint_speed():
    """Matched elapsed readings with unknown interval lengths, under prompt echoes."""
    r = sqrt(3)
    a, b = 2 - r, 8 + 2 * r
    beta = 2 * a / (b + sqrt(b * b - 4 * a * a))
    assert 0.02338567 < beta < 0.02338568
    y = (2 - 4 * beta) / (1 + beta)
    assert isclose(y, (r + (r + 2) * beta) / (1 - beta))
    # R1=R3=1, R2=y. Each arm is visited by only one echo.
    for short, long in [(1 + beta, r), (1 - beta, 2)]:
        speeds = [1 - short, (y - long * short) / (2 + y), (1 - short) / (3 + 2 * y)]
        assert isclose(max(map(abs, speeds)), beta)

    def gap(v):
        lo = (2 * sqrt(1 - v * v) - 2 * v) / (1 + v)
        return lo * lo - 3 * (1 + v) ** 2 - v * v * (2 + lo) ** 2

    assert gap(0.04631481) > 0 > gap(0.04631482)
    inward = (sqrt(1 + 4 * r) - 1 - r) / r
    assert 0.04829865 < inward < 0.04829866 and isclose(
        2 - 2 * inward, r * (1 + inward) ** 2
    )


def check(folder=Path(__file__).resolve().parent.parent):
    verify_joint_speed()
    panel = run_path(str(folder / "transfer.py"))
    past = panel["load"](folder / "past.json.gz")
    balance = panel["load"](folder.parent / "books.json.gz")["cuts"]["at25"]
    paths = {}
    echo = {}
    sites = (16, 33, 7, 29)
    for _, buyer, arm, price, path, start, case, _ in panel["panels"]():
        assert price == (3 if arm == "parked" else 2)
        paths[arm, buyer] = path
        if buyer == 16:
            assert case["purchase"] == [16, 172, 1]
            assert path[:7] == [16, 33, 16, 7, 16, 29, 16]
            assert start[16][16] == 86
            # Include the extra labels carried on these six transfers.
            echo[arm] = {
                h: case["books"][str(h)][: 12 if h == 16 else 4] for h in sites
            }
    assert len(paths) == 504
    # Check that this is the only order of three back-to-back direct replies.
    triples = [
        (arm, buyer, j)
        for (arm, buyer), path in paths.items()
        for j in range(len(path) - 6)
        if path[j : j + 7 : 2] == [16] * 4
    ]
    assert sorted(triples) == [(arm, 16, 0) for arm in sorted(balance)]
    common = past_words(past["at25/original"])
    assert len(common) == 124 and sum(map(len, common.values())) == 7528
    assert (len(common[25]), len(common[12])) == (220, 328)
    for arm, branch in balance.items():
        assert past_words(past["at25/" + arm]) == common
        assert echo[arm] == echo["original"]
        assert branch["intervention"] == (None if arm == "original" else [25, 221, 1])
        assert branch["replacement"] == ([25, 221, 1] if arm == "replaced" else None)
        assert branch["meters"][2]["purchases"][0] == [12, 330, 3]
        for meter in branch["meters"]:
            for home, pos, _ in meter["purchases"] + meter["custody"]:
                assert pos >= len(common.get(home, ()))
        prices = {u: Counter(paths[arm, u][:-1]) for u in (*sites, 5, 12)}

        def numerator(u, v):
            return prices[u][u] + prices[v][v] - prices[u][v] - prices[v][u]

        parked = arm == "parked"
        n = 4 if parked else 3
        assert [[numerator(i, j) for j in sites] for i in sites] == [
            [0, 1, n, 1],
            [1, 0, 3, 1],
            [n, 3, 0, 4],
            [1, 1, 4, 0],
        ]
        assert numerator(5, 12) == (2 if parked else 3)
        assert [prices[7][7], prices[7][16], prices[16][7], prices[16][16]] == (
            [6, 5, 4, 7] if parked else [7, 7, 4, 7]
        )
        gram = [
            [numerator(16, i) + numerator(16, j) - numerator(i, j) for j in (33, 29, 7)]
            for i in (33, 29, 7)
        ]
        assert gram == [[2, 1, n - 2], [1, 2, n - 3], [n - 2, n - 3, 2 * n]]
        a, b, c = gram
        det = (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        )
        assert det == (18 if parked else 16)
        verify_speed(sqrt(n))
    for buyer, k in zip(sites, (103, 102, 100, 98), strict=True):
        p, q = paths["original", buyer], paths["parked", buyer]
        assert p == paths["replaced", buyer]
        assert p[:k] == q[:k] and (p[k - 1], p[k], q[k]) == (38, 21, 61)
    print(
        "124 common prefixes, 7528 entries. First change after all three returns. Squared range numerators 1,3,1 vs 1,4,1."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
