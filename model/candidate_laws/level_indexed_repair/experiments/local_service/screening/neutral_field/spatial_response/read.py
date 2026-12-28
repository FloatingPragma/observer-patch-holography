"""Forecast the contact response, then score both endpoints and the later probe paths."""

import argparse
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from profiles import COLD_SEEDS, DOSES, WITNESSES, profiles, grants  # noqa: E402

contacts = runpy.run_path(str(HERE.parents[1] / "read.py"))["contacts"]
flight = runpy.run_path(str(HERE.parent / "probe/fixed_sites/paths/check.py"))[
    "measured_path"
]
N = 38


def laplace(f, doors):
    grounded = [*f, 0]
    return [3 * f[u] - sum(grounded[v] for v in row) for u, row in enumerate(doors)]


def product(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def calibration(doors):
    fs = profiles()
    response = {}
    for k in range(1, 6):
        f = fs[str(k)]
        assert sum(f) == 0 and f[2] == 1 and all(f[u] == 0 for u in WITNESSES)
        assert laplace(f, doors) == [k * x for x in f]
        response[str(k)] = [F(x, k) for x in f]
    for name, sgn in (("sum", 1), ("difference", -1)):
        response[name] = [
            (x + sgn * y) / 2 for x, y in zip(response["1"], response["5"], strict=True)
        ]
    for key, f in fs.items():
        assert laplace(response[key], doors) == f
        assert sum(f) == 0 and all(f[u] == 0 for u in WITNESSES)
    assert product(fs["1"], fs["5"]) == 0
    assert product(fs["1"], fs["1"]) == product(fs["5"], fs["5"]) == 48
    assert fs["difference"][2] == 0
    return response


def prove_forest(doors, next_side):
    """The last issue at each site points down a path to the collector."""
    for start in range(N):
        seen = set()
        u = start
        while u < N:
            assert u not in seen
            seen.add(u)
            u = doors[u][(next_side[u] - 1) % 3]


def probe_paths(arm, doors, intake, hands):
    start = hands.copy()
    seen = set()
    paths = []
    for tape in arm:
        assert len(seen) < N
        route = flight(tape, doors, intake)
        for code in route:
            u, side = divmod(code, 3)
            assert side == start[u]
            start[u] = (side + 1) % 3
            seen.add(u)
        paths.append(route)
    assert len(seen) == N
    return paths


def first_difference(a, b, doors):
    for i, (x, y) in enumerate(zip(a, b), 1):
        if x == y:
            continue
        for j, (u, v) in enumerate(zip(x, y), 1):
            if u != v:
                site = u // 3
                assert site == v // 3
                return dict(
                    flight=i,
                    payment=j,
                    payer=site,
                    payees=[doors[site][u % 3], doors[site][v % 3]],
                )
        raise AssertionError(
            "A full flight cannot be a strict prefix of a second valid flight."
        )
    assert len(a) == len(b)
    return None


def read_bank(bank, surveyed):
    doors, intake = bank["doors"], bank["intake"]
    assert [sorted(row) for row in doors] == surveyed
    fs = profiles()
    h = calibration(doors)
    opening = bank["startingHands"].copy()
    cold = contacts(bank["cold"], doors, intake, opening)
    assert all(
        sum(row[:3]) > 0 and 4 + sum(row[3:]) - sum(row[:3]) == 1 for row in cold
    )
    prove_forest(doors, opening)
    blank = probe_paths(bank["blank"], doors, intake, opening)
    out = {}
    total_probes = len(blank)
    for name, f in fs.items():
        answers = {}
        for dose in DOSES:
            measured = []
            phases = []
            trains = []
            for sign, arm in zip(
                (1, -1), bank["exposures"][name][str(dose)], strict=True
            ):
                deposits = grants(f, dose, sign)
                hands = opening.copy()
                rows = contacts(arm["drive"], doors, intake, hands)
                assert all(
                    sum(row[:3]) - sum(row[3:]) == deposits.get(u, 0)
                    for u, row in enumerate(rows)
                )
                prove_forest(doors, hands)
                measured.append(rows)
                phases.append(hands)
                trains.append(probe_paths(arm["probes"], doors, intake, hands))
                total_probes += len(trains[-1])
            full = all((dose * x).denominator == 1 for x in h[name])
            assert full == (phases[0] == phases[1])
            divergence = first_difference(*trains, doors)
            assert (divergence is None) == full
            ledger = {}
            for v in WITNESSES:
                slot = 3 + intake[v].index(2)
                counts = [arm[v][slot] for arm in measured]
                credits = [sum(cold[v][3:]) + sum(arm[v][3:]) for arm in measured]
                ledger[str(v)] = dict(receipts=counts, endCredits=credits)
            data = dict(
                predictedSameHands=full,
                differentSites=sum(a != b for a, b in zip(*phases, strict=True)),
                firstProbeDifference=divergence,
                witnesses=ledger,
            )
            if full:
                diff = [
                    [a - b for a, b in zip(x[:3], y[:3], strict=True)]
                    for x, y in zip(*measured, strict=True)
                ]
                assert all(
                    row == [dose * x] * 3 for row, x in zip(diff, h[name], strict=True)
                )
                scale = F(product(f, laplace(f, doors)), product(f, f))
                pooled = F(product(f, [row[0] for row in diff]), dose * product(f, f))
                if name in ("sum", "difference"):
                    assert (scale, pooled, scale * pooled) == (3, F(3, 5), F(9, 5))
                else:
                    assert (scale, pooled) == (int(name), F(1, int(name)))
                for item in ledger.values():
                    plus, minus = item["receipts"]
                    assert plus - minus == dose * h[name][2]
                data.update(
                    contactScale=str(scale),
                    normalizedResponse=str(pooled),
                    scaleTimesResponse=str(scale * pooled),
                )
            answers[str(dose)] = data
        out[name] = answers
    return dict(
        openingCredits={str(u): sum(cold[u][3:]) for u in WITNESSES},
        trials=out,
        totalProbeFlights=total_probes,
    )


def read():
    earlier = HERE.parents[1] / "books-1879.json.gz"
    chart = json.loads(gzip.decompress(earlier.read_bytes()))
    surveyed = [sorted(row) for row in chart["neighbours"]]
    results = {}
    for s in COLD_SEEDS:
        for pr in ("standard", "reversed"):
            path = HERE / f"books-{s}-{pr}.json.gz"
            results[f"{s}/{pr}"] = read_bank(
                json.loads(gzip.decompress(path.read_bytes())), surveyed
            )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    r = read()
    path = HERE / "readings.json"
    data = json.dumps(r, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
    print(
        "Checked",
        sum(len(d) for b in r.values() for d in b["trials"].values()),
        "paired drives and",
        sum(b["totalProbeFlights"] for b in r.values()),
        "free probe flights.",
    )
