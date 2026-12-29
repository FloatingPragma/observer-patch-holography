"""Recover two components by annular reversal and check the missing joint reading."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SWITCH = HERE.parents[1]
lab = run_path(str(SWITCH / "read.py"))
read, cov = lab["read"], lab["cov"]
ARMS = ("core", "annulus", "both", "opposite")


def source_rows():
    old = read["load"](SWITCH / "books.json.gz")
    new = read["load"](HERE / "books.json.gz")
    assert old.keys().isdisjoint(new)
    combined = old | new
    remote = lab["lab"]
    fresh = read["load"](SWITCH.parents[2] / "fresh-remote-books.json.gz")
    rows, probes = {}, {}
    for seed in (1504, 1500, 1505):
        src = (
            remote["get_source"](seed) if seed == 1500 else fresh["sources"][str(seed)]
        )
        cold = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        cuts = list(read["rims"](cold, sink))
        gates = {v for _, v in cuts[8][1]}
        assert len(gates) == 40
        donors = lab["core"] + lab["ring"]
        cases = []
        probes[seed] = []
        for mask in range(16):
            prior = read["book"](src["modes"]["location"]["runs"][str(mask)]["words"])
            start = read["after_source"](cold, prior)
            arms = {}
            for arm in ARMS:
                raw = combined[f"{seed}/{mask}/{arm}"]
                early = read["book"](raw["early"])
                _, _, inner, outer, tickets = remote["measure"](
                    start, early, raw, cuts, gates
                )
                if arm == "both":
                    words = [
                        prior,
                        early,
                        *[read["book"](raw[k]) for k in ("probes", "late", "tasks")],
                    ]
                    station = cold[4]
                    contacts = [
                        station["priority"][(w & 7) - 3]
                        for book in words
                        for w in book.get(4, b"")
                        if (w & 7) >= 3
                    ]
                    at = 1901 - station["credit"]
                    probes[seed].append(
                        dict(
                            tickets=tuple(
                                tuple(tick) for tick, _, _ in sorted(tickets)
                            ),
                            finalCredit=station["credit"] + len(contacts),
                            absolute=contacts[at - 1]
                            if 0 < at <= len(contacts)
                            else None,
                            eighth=contacts[7] if len(contacts) >= 8 else None,
                        )
                    )
                before_late = read["after_source"](
                    read["after_source"](start, early), read["book"](raw["probes"])
                )
                first, _ = read["payments"](start, early)
                last, _ = read["payments"](before_late, read["book"](raw["late"]))
                early_nets, late_nets = [
                    [
                        sum(n * ((h == u) - (h == v)) for (u, v), n in flow.items())
                        for h in donors
                    ]
                    for flow in (first, last)
                ]
                for i, cap in enumerate((1, 1, 1, 1, 2, 4, 2, 0)):
                    assert min(early_nets[i], late_nets[i]) >= 0
                    assert early_nets[i] + late_nets[i] == cap
                out = sum(n for (u, v), n in first.items() if v in gates)
                assert out - 6 == outer
                assert inner == sum(early_nets[:4]) - 2
                assert outer - inner == sum(early_nets[4:]) - 4
                arms[arm] = (inner, outer, early_nets, late_nets)
            c, a = arms["core"][1], arms["annulus"][1]
            plus, minus = arms["both"], arms["opposite"]
            assert arms["core"][0] == c and arms["annulus"][0] == 0
            assert plus[0] == minus[0] == c and (plus[1], minus[1]) == (c + a, c - a)
            assert plus[2][:4] == minus[2][:4] == arms["core"][2][:4]
            assert plus[2][4:] == minus[3][4:] == arms["annulus"][2][4:]
            late_mask = sum(n * (1 << i) for i, n in enumerate(plus[3][:4]))
            assert late_mask == mask
            cases.append((int(c), int(a), int(plus[1]), int(minus[1])))
        rows[seed] = cases
    return rows, probes


def equal_pair_checks(rows):
    for left, right in product(rows, repeat=2):
        c, a, p, m = [x - y for x, y in zip(left, right, strict=True)]
        assert p * p + m * m == 2 * (c * c + a * a)
        assert p * p - m * m == 4 * c * a


def rank(matrix):
    """Exact Gaussian elimination on the 16 placement weights."""
    pivots = {}
    for vector in matrix:
        x = list(map(Q, vector))
        for i in sorted(pivots):
            if x[i]:
                x = [a - x[i] * b for a, b in zip(x, pivots[i], strict=True)]
        col = next((j for j, a in enumerate(x) if a), None)
        if col is not None:
            pivots[col] = [a / x[col] for a in x]
    return len(pivots)


def marginals(rows, probes):
    c, a, p, _ = zip(*rows, strict=True)
    eq = []
    for v in (c, a):
        for k in sorted(set(v)):
            eq.append([int(y == k) for y in v])

    def even(bits):
        return [int((m & bits).bit_count() % 2 == 0) for m in range(16)]

    for k in (1, 2):
        for subset in combinations(range(4), k):
            eq.append(even(sum(1 << i for i in subset)))
    # Deviations from a uniform exposure that preserve both component
    # histograms and all six joint two-donor switch distributions.
    u = (0, 0, 0, 0, -1, 1, 1, -1, 1, -1, -1, 1, 0, 0, 0, 0)
    v = (0, 0, -1, 1, 0, 0, 1, -1, 1, -1, 0, 0, -1, 1, 0, 0)

    def dot(x, y):
        return sum(a * b for a, b in zip(x, y, strict=True))

    assert rank(eq) == 14 and rank([u, v]) == 2
    assert all(dot(r, u) == dot(r, v) == 0 for r in eq)
    z2 = [z * z for z in p]
    triple = even(11)  # homes at bit positions 0, 1, 3
    assert [dot(z2, h) for h in (u, v)] == [-8, 0]
    assert [dot(triple, h) for h in (u, v)] == [-4, 0]
    assert cov(p, p) == Q(7, 2) and sum(c) == sum(a) == 0
    # If w=1/16+alpha*u+beta*v, nonnegative entries 4 and 5
    # force |alpha|<=1/16. Both endpoints occur at beta=0.
    assert (u[4], u[5], v[4], v[5]) == (-1, 1, 0, 0)
    extremes = {}
    for sign in (1, -1):
        weights = [Q(1 + sign * i, 16) for i in u]
        assert min(weights) >= 0 and sum(weights) == 1
        variance = dot(weights, z2)
        chance = dot(weights, triple)
        assert variance == Q(5, 2) + 2 * chance
        extremes[str(variance)] = dict(
            evenThreeLate=str(chance), exposureSixteenths=[int(16 * w) for w in weights]
        )
    assert set(extremes) == {"3", "4"}
    sufficient = []
    for subset in combinations(range(4), 3):
        extended = eq + [even(sum(1 << i for i in subset))]
        if rank(extended + [z2]) == rank(extended):
            sufficient.append([lab["core"][i] for i in subset])
    assert sufficient == [[0, 2, 6]]
    # All four full ticket IDs (payer, door, ordinal) together still
    # have the same distribution along either null direction.
    words = [row["tickets"] for row in probes]
    for word in set(words):
        indicator = [int(w == word) for w in words]
        assert dot(indicator, u) == dot(indicator, v) == 0
    # One local receipt at 4 detects exactly the source-mixing direction.
    assert all(row["absolute"] is not None for row in probes)
    single = [int(row["absolute"] == 13) for row in probes]
    assert [i for i, yes in enumerate(single) if yes] == [10]
    assert [dot(single, w) for w in (u, v)] == [-1, 0]
    return dict(
        jointProbeTicketWords=len(set(words)),
        localReading=dict(
            home=4,
            credit=1901,
            payer=13,
            sourcePlacement=10,
            reachableThreshold=[row["finalCredit"] for row in probes],
        ),
        extremes=extremes,
        rank=rank(eq),
        singleTripleSelections=sufficient,
        varianceContrast=[dot(z2, u), dot(z2, v)],
    )


def run():
    table, probes = source_rows()
    all_rows = [r for cases in table.values() for r in cases]
    equal_pair_checks(all_rows)
    result = {}
    for seed, rows in table.items():
        c, a, p, m = zip(*rows, strict=True)
        variances = [cov(x, x) for x in (c, a, p, m)]
        assert sum(variances[:2]) == sum(variances[2:]) / 2
        result[str(seed)] = dict(
            variance=list(map(str, variances)),
            covariance=str(cov(c, a)),
            values=[list(row) for row in rows],
            receiver4={
                k: [row[k] for row in probes[seed]]
                for k in ("finalCredit", "absolute", "eighth")
            },
        )
    # An empirical shortcut fitted on 1504 is tested again on 1505.
    # At an unreached credit retain both possible eventual answers.
    held = [r["absolute"] for r in probes[1505]]
    floor = Q(held.count(13), 16)
    ceiling = Q(held.count(13) + held.count(None), 16)
    possible = [3 + 8 * q for q in (floor, ceiling)]
    contrast = [r["eighth"] for r in probes[1505]]
    assert None not in contrast and 3 + 8 * Q(contrast.count(13), 16) == 5
    assert possible == [5, 7] and result["1505"]["variance"][2] == "1"
    data = dict(
        heldClockForecast=dict(
            absoluteRange=list(map(str, possible)), afterEight=5, measuredVariance=1
        ),
        arms=["core", "annulus", "both", "opposite"],
        uniform=result,
        pairChecks=len(all_rows) ** 2,
        matchedMarginals=marginals(table[1504], probes[1504]),
    )
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    data = run()
    expected = HERE / "readings.json"
    if args.record:
        expected.write_text(json.dumps(data, indent=2) + "\n")
    assert json.loads(expected.read_text()) == data
    print(
        {k: v["variance"] for k, v in data["uniform"].items()},
        data["pairChecks"],
        "ordered pairs",
    )
