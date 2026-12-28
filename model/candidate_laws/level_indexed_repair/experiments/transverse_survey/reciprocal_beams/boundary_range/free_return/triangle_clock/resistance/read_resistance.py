"""Read whole-graph balances, bilateral local returns and distance residuals."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path
from struct import iter_unpack
import sys

HERE = Path(__file__).resolve().parent
BOUNDARY = HERE.parents[2]
SIX = BOUNDARY / "six_receivers"
LEVEL = BOUNDARY.parents[2] / "local_service/screening/level202"
sys.path.insert(0, str(LEVEL))
from forecast import calibration  # noqa: E402

sys.path.insert(0, str(SIX / "range_test"))
from read_ranges import GATES, RING, enrolled_pairs, forecast, pair, stars  # noqa: E402

sys.path.insert(0, str(BOUNDARY / "free_return"))
from source_records import site_books  # noqa: E402
from read_modes import load  # noqa: E402

HOMES = RING + GATES
DOSES = (8, 64, 512)
PAIRS = list(combinations(HOMES, 2))


def numeric_columns(ids, edges, w, beta):
    source = load(HERE / "green-columns.json.gz")
    scale = source["scale"]
    assert scale > 0 and len(source["columns"]) == len(HOMES)
    approx, err = {}, {}
    for home, col in zip(HOMES, source["columns"], strict=True):
        assert len(col) == len(ids) and min(col) >= 0
        extended = [*col, 0]
        resid = max(
            abs(3 * value - sum(extended[j] for j in row) - scale * (h == home))
            for h, value, row in zip(ids, col, edges, strict=True)
        )
        for h in HOMES:
            i = ids.index(h)
            approx[h, home] = Q(col[i], scale)
            err[h, home] = Q(resid * w[i], scale * beta)
    return approx, err


def paired_words(sites, bank, accum, paid, donor, amount):
    issued, received = defaultdict(bytearray), defaultdict(bytearray)
    for name, tape in bank["words"].items():
        h = int(name)
        accum[h].extend(bytes.fromhex(tape))
        site = sites[h]
        hand = site["hand"]
        for symbol in accum[h]:
            side = symbol & 7
            if side < 3:
                assert side == hand
                hand = (hand + 1) % 3
                issued[h, site["near"][side]].append(symbol >> 3)
            else:
                v = site["priority"][side - 3]
                received[v, h].append(symbol >> 3)
        assert sum(len(issued[h, v]) for v in site["near"]) == paid[h]
        assert sum(len(received[v, h]) for v in site["priority"] if v >= 0) == paid[
            h
        ] - amount * (h == donor)
    # Check bytes of every issued and incoming ticket incident on a detector,
    # in their per-door order and on both real endpoints.
    for h in HOMES:
        for v in sites[h]["near"]:
            assert issued[h, v] == received[h, v] and issued[v, h] == received[v, h]


def verify_clearance(ids, edges, sites, counts, donor, amount):
    assert len(counts) == len(ids)
    arrivals = [0] * (len(ids) + 1)
    for i, (h, turns) in enumerate(zip(ids, counts, strict=True)):
        hand = sites[h]["hand"]
        for s, j in enumerate(edges[i]):
            arrivals[j] += turns // 3 + int((s - hand) % 3 < turns % 3)
    assert arrivals[-1] == amount
    assert all(
        counts[i] - arrivals[i] == amount * (h == donor) for i, h in enumerate(ids)
    )
    paid = dict(zip(ids, counts, strict=True))
    return paid


def clearance(ids, edges, sites, bank, donor, amount, accum):
    counts = [n for (n,) in iter_unpack("<H", bytes.fromhex(bank["issuesU16LE"]))]
    paid = verify_clearance(ids, edges, sites, counts, donor, amount)
    paired_words(sites, bank, accum, paid, donor, amount)
    return {h: paid[h] for h in HOMES}


def distances(response):
    return {
        pair(h, k): response[h, h] + response[k, k] - response[h, k] - response[k, h]
        for h, k in PAIRS
    }


def centered_pivots(d, homes):
    # Exact eliminations of the Gram matrix of displacements about homes[0].
    # A strictly positive pivot at every step gives an independent axis per row.
    origin, *others = homes
    gram = [
        [
            (d[pair(h, origin)] + d[pair(k, origin)] - (d[pair(h, k)] if h != k else 0))
            / 2
            for k in others
        ]
        for h in others
    ]
    pivots = []
    while gram:
        pivot = gram[0][0]
        pivots.append(pivot)
        if pivot <= 0:
            break
        gram = [
            [gram[i][j] - gram[i][0] * gram[0][j] / pivot for j in range(1, len(gram))]
            for i in range(1, len(gram))
        ]
    return pivots


def triangle_square(d, a, b, c):
    x, y, z = d[pair(a, b)], d[pair(a, c)], d[pair(b, c)]
    return (4 * x * y - (x + y - z) ** 2) / 16


def shapes(response, reference, err, amount):
    d = distances(response)
    ref = distances(reference)
    names = enrolled_pairs()
    checks = forecast({k: d[k] for k in names})
    assert not checks["compatible"]
    star_report = {}
    for h, near in stars():
        # L H = identity plus bounded rotor residue/N, one equation per donor.
        residual = {
            s: amount
            * (3 * response[h, s] - sum(response[v, s] for v in near) - int(h == s))
            for s in (h, *near)
        }
        assert max(map(abs, residual.values())) <= 2
        actual = 3 * sum(d[pair(h, v)] for v in near) - sum(
            d[pair(u, v)] for u, v in combinations(near, 2)
        )
        exact_error = (3 * residual[h] - sum(residual[v] for v in near)) / amount
        assert actual == 3 + exact_error and abs(exact_error) <= Q(12, amount)
        star_report[h] = str(actual)
    raw = distances(
        {(a, b): value - Q(int(a == b), 3) for (a, b), value in response.items()}
    )
    for h, near in stars():
        observed = 3 * sum(raw[pair(h, v)] for v in near) - sum(
            raw[pair(u, v)] for u, v in combinations(near, 2)
        )
        assert observed == Q(star_report[h]) - 4
        if amount > 12:
            assert observed < 0
    assert list(star_report.values()) == checks["centreResiduals"]
    error = max(
        abs(d[pair(h, k)] - ref[pair(h, k)])
        + sum(err[i, j] for i, j in ((h, h), (k, k), (h, k), (k, h)))
        for h, k in PAIRS
    )
    pivots = centered_pivots(d, HOMES)
    assert min(pivots) > 0 and len(pivots) == 11
    example = (13, 4, 15, 30, 47)
    five = centered_pivots(d, example)
    assert len(five) == 4 and min(five) > 0
    far = triangle_square(d, 13, 47, 51)
    near = triangle_square(d, 13, 4, 26)
    assert 0 < far < 9 * near
    return dict(
        farAreaSquared=str(far),
        nearAreaSquared=str(near),
        farToNearAreaSquaredRatio=str(far / near),
        stars=star_report,
        rawCreditOnlyStars={h: str(Q(v) - 4) for h, v in star_report.items()},
        allTwelveAffineDimension=len(pivots),
        fiveHomes=list(example),
        fiveGramPivots=list(map(str, five)),
        maximumDistanceErrorUpperNano=(error.numerator * 10**9 + error.denominator - 1)
        // error.denominator,
        maximumDirectedReciprocityGap=str(
            max(abs(response[a, b] - response[b, a]) for a, b in PAIRS)
        ),
        withheld13to51=str(d[pair(13, 51)]),
        enrolledSquaredResistance=[str(d[k]) for k in names],
    )


def bounded_area(d, error, a, b, c):
    sides = [d[pair(i, j)] for i, j in ((a, b), (a, c), (b, c))]
    x, y, z = [(v - error, v + error) for v in sides]
    assert x[0] > 0 and y[0] > 0
    lo, hi = x[0] + y[0] - z[1], x[1] + y[1] - z[0]
    smallest_square = 0 if lo <= 0 <= hi else min(lo * lo, hi * hi)
    largest_square = max(lo * lo, hi * hi)
    return (4 * x[0] * y[0] - largest_square) / 16, (
        4 * x[1] * y[1] - smallest_square
    ) / 16


def run():
    ids, edges, _, _, barrier, beta, _ = calibration()
    reference, eps = numeric_columns(ids, edges, barrier, beta)
    raw = load(HERE / "measured-books.json.gz")
    assert set(raw) == {"1501/0", "1502/0", "1502/3"}
    results = {}
    for key, entry in raw.items():
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        assert set(sites) == set(ids)
        sink = len(ids)
        indices = {h: i for i, h in enumerate(ids)}
        assert all(
            [indices.get(v, sink) for v in sites[h]["near"]] == edges[i]
            for i, h in enumerate(ids)
        )
        assert set(map(int, entry)) == set(HOMES)
        estimators = {amount: {} for amount in DOSES}
        snapshots = {}
        for s in HOMES:
            accum = defaultdict(bytearray)
            assert set(map(int, entry[str(s)])) == set(DOSES)
            for amt in DOSES:
                paid = clearance(
                    ids, edges, sites, entry[str(s)][str(amt)], s, amt, accum
                )
                for h in HOMES:
                    estimators[amt][h, s] = Q(paid[h], 3 * amt)
                if s == 13 and amt == DOSES[-1]:
                    snapshots = {
                        h: dict(
                            startCredit=sites[h]["credit"],
                            endCredit=sites[h]["credit"] + paid[h] - amt * (h == s),
                            issues=paid[h],
                        )
                        for h in (13, 47, 51)
                    }
        results[key] = {
            "localClocksFrom13": snapshots,
            "doses": {
                amt: shapes(est, reference, eps, amt) for amt, est in estimators.items()
            },
        }
    assert all(
        0 < row["doses"][512]["maximumDistanceErrorUpperNano"] < 4130000
        for row in results.values()
    )
    c = json.loads((SIX / "range_test/range-readings.json").read_text())
    assert set(c["instruments"]["1/2"]["centreResiduals"]) == {"0"}
    assert Q(c["instruments"]["1/2"]["sameInstrumentHeldSquared"]) == Q(3, 4)
    exact_distance_error = 4 * max(eps.values())
    approx = distances(reference)
    far = bounded_area(approx, exact_distance_error, 13, 47, 51)
    near = bounded_area(approx, exact_distance_error, 13, 4, 26)
    assert near[0] > 0 and far[0] > 0
    assert (
        Q(144834, 100000) ** 2
        < far[0] / near[1]
        <= far[1] / near[0]
        < Q(144837, 100000) ** 2
    )
    held = approx[pair(13, 51)]
    assert (
        Q(129327, 100000)
        < held - exact_distance_error
        < held + exact_distance_error
        < Q(129329, 100000)
    )
    return dict(
        farToNearAreaRatioCertified=["1.44834", "1.44837"],
        groundedHeldInterval=["1.29327", "1.29329"],
        enrolledPairs=enrolled_pairs(),
        doseData=results,
        ensembleLimitOfEachStar=3,
        priorSignatureStar=0,
        priorSignatureHeldSquared="3/4",
        numericGreenEntryEnclosureBelow=str(max(eps.values())),
        groundedHeldApprox=str(distances(reference)[pair(13, 51)]),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    path = HERE / "readings.json"
    raw = json.dumps(run(), indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "108 paid exposures, bilateral return clocks, thirty ranges and all exact star bounds verified."
    )
