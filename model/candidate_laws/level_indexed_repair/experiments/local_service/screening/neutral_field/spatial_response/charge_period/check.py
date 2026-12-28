"""Read funded and future contact windows independently of the native simulator."""

import argparse
from fractions import Fraction
import gzip
from itertools import combinations
import json
from math import lcm
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
paid = runpy.run_path(str(HERE.parent / "read.py"))
binary = runpy.run_path(str(HERE.parents[1] / "probe/fixed_sites/blind_meter/signed_parity.py"))
N = 38
DONOR = 28


def unpack(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def green_columns(doors):
    """Exact grounded response to each single-site source, verified by multiplication."""
    a = []
    for u, targets in enumerate(doors):
        row = [3 * (u == v) - targets.count(v) for v in range(N)]
        a.append(list(map(Fraction, row + [int(u == v) for v in range(N)])))
    for j in range(N):
        # The symmetric grounded Laplacian is positive definite: all pivots are positive.
        pivot = a[j][j]
        assert pivot > 0
        a[j] = [value / pivot for value in a[j]]
        for i, row in enumerate(a):
            factor = row[j]
            if i != j and factor:
                a[i] = [x - factor * y for x, y in zip(row, a[j], strict=True)]
    cols = list(zip(*(row[N:] for row in a), strict=True))
    for u, column in enumerate(cols):
        assert paid["laplace"](column, doors) == [int(u == v) for v in range(N)]
    return cols


def group_probes(book):
    doors, intake = book["doors"], book["intake"]
    basis = binary["parity_basis"](doors)["basisSupports"]
    trains, hands, bits = {}, {}, {}
    for case, tapes in book["trials"].items():
        routes, first, current = [], {}, {}
        for tape in tapes:
            assert len(first) < N
            stripped = [bytes(b % 8 for b in bytes.fromhex(w)).hex() for w in tape]
            route = paid["flight"](stripped, doors, intake)
            for code in route:
                u, side = divmod(code, 3)
                first.setdefault(u, side)
                assert current.get(u, side) == side
                current[u] = (side + 1) % 3
            routes.append(route)
        assert set(first) == set(range(N))
        trains[case] = routes
        hands[case] = [first[u] for u in range(N)]
        word = binary["signature"](doors, basis, hands[case])
        bits[case] = ((word >> 2) ^ (word >> 4)) & 1
    pairs = {}
    for x, y in combinations(trains, 2):
        difference = paid["first_difference"](trains[x], trains[y], doors)
        assert (difference is None) == (hands[x] == hands[y])
        pairs[x + y] = dict(firstDifference=difference, relativeParity=bits[x] ^ bits[y])
    lengths = {k: list(map(len, routes)) for k, routes in trains.items()}
    return hands, pairs, lengths


def read():
    book = unpack(HERE / "probes.json.gz")
    doors, intake = book["doors"], book["intake"]
    survey = unpack(HERE.parents[2] / "books-1879.json.gz")
    assert list(map(sorted, doors)) == list(map(sorted, survey["neighbours"]))
    columns = green_columns(survey["neighbours"])
    orders = [lcm(*(x.denominator for x in col)) for col in columns]
    assert [orders[u] for u in (22, DONOR, 35)] == [2160, 2160, 6480]
    period = orders[DONOR]
    full = [int(period * v) for v in columns[DONOR]]
    assert full[2] == 497 and paid["laplace"](full, doors) == [period * (u == DONOR) for u in range(N)]

    hands, pairs, lengths = group_probes(book)
    # Audit the original payload tickets separately after freezing the blind decisions.
    for tapes in book["trials"].values():
        for tape in tapes:
            paid["flight"](tape, doors, intake)
    sealed = unpack(HERE / "source-key.json.gz")
    assert set(hands) == set(sealed["trials"])
    opening = list(sealed["startingHands"])
    cold = paid["contacts"](sealed["cold"], doors, intake, opening)
    assert all(sum(r[:3]) > 0 and 4 + sum(r[3:]) - sum(r[:3]) == 1 for r in cold)
    paid["prove_forest"](doors, opening)
    counts, trials = {}, {}
    for key, trial in sealed["trials"].items():
        after = opening.copy()
        rows = paid["contacts"](trial["source"], doors, intake, after)
        dose = trial["dose"]
        assert all(sum(r[:3]) - sum(r[3:]) == dose * (u == DONOR) for u, r in enumerate(rows))
        assert hands[key] == after
        paid["prove_forest"](doors, after)
        sink_payments = sum(rows[u][s] for u, row in enumerate(doors) for s, v in enumerate(row) if v == N)
        assert sink_payments == dose
        counts[key] = rows
        trials[key] = dict(dose=dose, probePaymentsByFlight=lengths[key], collectorPayments=sink_payments,
                           donorIssues=sum(rows[DONOR][:3]), receiptsAt7From2=rows[7][3 + intake[7].index(2)],
                           finalCreditAt7=sum(cold[7][3:]) + sum(rows[7][3:]))
    assert sorted(t["dose"] for t in trials.values()) == [0, 1, 2159, 2160, 2161]
    for (x, y), answer in pairs.items():
        delta = trials[y]["dose"] - trials[x]["dose"]
        assert (answer["firstDifference"] is None) == (delta % period == 0)
        assert answer["relativeParity"] == delta % 2
        if delta % period == 0:
            assert abs(delta) == period
            for u, (a, b) in enumerate(zip(counts[x], counts[y], strict=True)):
                assert [b[s] - a[s] for s in range(3)] == [(delta // period) * full[u]] * 3
    return dict(exponent=lcm(*orders), singleDonorPeriods=orders, periodPaidOnEachDoor=full,
                openingCreditAt7=sum(cold[7][3:]), trials=trials, pairs=pairs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--blind-only", action="store_true")
    args = cli.parse_args()
    if args.blind_only:
        _, pairs, flights = group_probes(unpack(HERE / "probes.json.gz"))
        print("Identical future windows:", [p for p, r in pairs.items() if r["firstDifference"] is None])
        print("Flight lengths:", flights)
    else:
        result = read()
        raw = json.dumps(result, indent=2) + "\n"
        path = HERE / "readings.json"
        if args.record:
            path.write_text(raw)
        assert path.read_text() == raw
        print("Verified all 10 comparisons, 114 door differences per period pair, and exponent", result["exponent"])
