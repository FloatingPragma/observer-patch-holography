"""Read all original-start, material, hole and filled-orbital records using standard Python."""

import gzip
from itertools import permutations, product
import json
from math import exp, log, log1p
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUDGET = 262144
ALPHA = 0.01
TAIL = log(2 * BUDGET / ALPHA)


def require(test, what):
    if not test:
        raise ValueError(what)


def counts(bins, n, total):
    require(
        len(bins) == n
        and all(type(c) is int and c >= 0 for c in bins)
        and sum(bins) == total,
        "invalid count denominator",
    )


def bounds(k, n):
    if not n:
        return [0.0, 1.0]
    if k == 0:
        return [0.0, 1 - exp(-TAIL / n)]
    if k == n:
        return [exp(-TAIL / n), 1.0]
    t = k / n

    def between(a, b, lower):
        for _ in range(33):
            p = (a + b) / 2
            dev = t * log(t / p) + (1 - t) * (log1p(-t) - log1p(-p))
            if (n * dev > TAIL) == lower:
                a = p
            else:
                b = p
        return a if lower else b

    return [between(0.0, t, True), between(t, 1.0, False)]


def prep(steps, n):
    for bank in steps:
        counts(bank, 8, n)
        n = sum(bank[1::2])
    return n


def determinant_weight(rays):
    if rays is None:
        return (1.0, 1.0)
    vol = 0.0
    for p in permutations(range(3)):
        inv = sum(p[i] > p[j] for i, j in ((0, 1), (0, 2), (1, 2)))
        vol += (-1) ** inv * rays[0][p[0]] * rays[1][p[1]] * rays[2][p[2]]
    d = vol**2 / 6
    first = (1 - sum(a * b for a, b in zip(rays[0], rays[1])) ** 2) / 2
    return d, d + (first - d) * 4**-15


def fidelity(histograms):
    """Each common qutrit basis contributes one pair-agreement count per equal pair."""
    low = high = point = 0.0
    for bins in histograms:
        n = sum(bins)
        any_equal = three = 0
        for (a, b, c), v in zip(product(range(3), repeat=3), bins):
            any_equal += v * (len({a, b, c}) < 3)
            three += v * (a == b == c)
        l1, h1 = bounds(any_equal, n)
        l3, h3 = bounds(three, n)
        low += l1 + 2 * l3
        high += h1 + 2 * h3
        point += (any_equal + 2 * three) / n if n else 0
    return {
        "signal": point,
        "fidelity": [max(0.0, 1 - high / 3), min(1.0, 1 - low / 6)],
    }


def terminal(record, n, dim, p_admit):
    steps, released, cohorts = record
    kept = prep(steps, n)
    lower, h = bounds(kept, n)
    require(lower - 1e-12 <= p_admit <= h + 1e-12, "original-start reference admission")
    counts(released, 8, kept)
    require(len(cohorts) == 8, "incomplete release histories")
    outcomes = [0] * dim
    accepted = []
    for n0, ledger in zip(released, cohorts):
        if not n0:
            require(ledger is None, "unlaunched branch was populated")
            accepted.append(0)
            continue
        first, second, sector, terminal = ledger
        counts(first, 8, n0)
        n1 = first[0] + first[4]
        counts(second, 8, n1)
        n2 = second[0] + second[4]
        counts(terminal, dim, n2)
        require(sector == ["0011", n2], "wrong holes/ejecta sector receipt")
        accepted.append(n2)
        outcomes = [a + b for a, b in zip(outcomes, terminal)]
    if kept:
        lo, hi = bounds(sum(accepted), kept)
        require(lo <= 1 / 16 <= hi, "two native material moves conditional on source")
    return outcomes, kept


def decode(raw):
    n = raw["starts"]
    require(n == 2**32 and len(raw["sources"]) == 23, "source coverage")
    report = {}
    tests = 0
    for key, source in raw["sources"].items():
        rays = source["rays"]
        d, a = determinant_weight(rays)
        for rejected in source["equal_refusal"] or []:
            require(
                prep(rejected, n) == 0, "three equal copies passed a negative contact"
            )
        pp = []
        for station in source["prepared_orbitals"]:
            bank = []
            for steps, logical in station:
                admitted = prep(steps, n)
                counts(logical, 27, admitted)
                lo, hi = bounds(admitted, n)
                require(
                    lo - 1e-12 <= a <= hi + 1e-12,
                    "prepared admissions violate signed projector model",
                )
                bank.append(logical)
            pp.append(fidelity(bank))
            tests += 12
        arms = {}
        for arm, stations in source["banks"].items():
            panels = []
            for lab in stations:
                clicks, kept = terminal(lab["exchange"], n, 4, a)
                moved = sum(clicks)
                holes = clicks[2] + clicks[3]
                material = clicks[1] + clicks[3]
                h = bounds(holes, moved)
                e = bounds(material, moved)
                expected = (
                    0.5
                    if arm == "orthogonal_blank"
                    else (1.0 if arm == "changed_empty_sign" else 0.0)
                )
                require(h[0] <= expected <= h[1], "blank change failed")
                patterns = [
                    terminal(lab["basis" + str(i)], n, 27, a)[0] for i in range(4)
                ]
                pol = fidelity(patterns)
                panels.append(
                    {
                        "admitted": kept,
                        "two_moves": moved,
                        "hole_minus": holes,
                        "ejecta_minus": material,
                        "hole_interval": h,
                        "ejecta_interval": e,
                        "filled_meter": pol,
                    }
                )
                tests += 20
            arms[arm] = panels
        data = {
            "exact_projector_admission": a,
            "initial_exterior_weight": d,
            "prepared_orbitals": pp,
            "arms": arms,
        }
        report[key] = data
    require(tests < BUDGET, "registered testing family exhausted")
    for panel in report["control/filled"]["arms"]["accompanied"]:
        require(
            panel["hole_minus"] == 0
            and panel["ejecta_minus"] == panel["two_moves"]
            and panel["filled_meter"]["fidelity"][0] > 0.999,
            "exact reference positive control",
        )
    donors = [v for k, v in report.items() if k != "control/filled"]
    fully = [
        (k, v)
        for k, v in report.items()
        if k != "control/filled"
        and min(s["fidelity"][0] for s in v["prepared_orbitals"]) > 0.95
    ]

    def rng(values):
        return [min(values), max(values)] if values else None

    return {
        "rows": report,
        "summary": {
            "donors": len(donors),
            "prepare_fidelity_above_95_in_both": len(fully),
            "native_admission_range": rng(
                [v["exact_projector_admission"] for v in donors]
            ),
            "two_moves_in_accompanied_all_donors": sum(
                station["two_moves"]
                for v in donors
                for station in v["arms"]["accompanied"]
            ),
            "hole_minus_in_accompanied_all_donors": sum(
                station["hole_minus"]
                for v in donors
                for station in v["arms"]["accompanied"]
            ),
            "ejecta_plus_in_accompanied_all_donors": sum(
                station["two_moves"] - station["ejecta_minus"]
                for v in donors
                for station in v["arms"]["accompanied"]
            ),
            "resolved_free_ejecta_change_both": sum(
                all(
                    f["ejecta_interval"][1] < c["ejecta_interval"][0]
                    for f, c in zip(v["arms"]["free"], v["arms"]["accompanied"])
                )
                for v in donors
            ),
            "resolved_free_filled_change_both": sum(
                all(
                    f["filled_meter"]["fidelity"][1] < c["filled_meter"]["fidelity"][0]
                    for f, c in zip(v["arms"]["free"], v["arms"]["accompanied"])
                )
                for v in donors
            ),
            "min_prepared_fidelity_both": min(
                min(s["fidelity"][0] for s in v["prepared_orbitals"]) for v in donors
            ),
            "diagnostic_binary_bounds_used_upper": tests,
            "familywise_coverage": 1 - ALPHA,
        },
    }


if __name__ == "__main__":
    with gzip.open(HERE / "counts.json.gz", "rt") as data:
        result = decode(json.load(data))
    require(
        result == json.loads((HERE / "results.json").read_text()),
        "published summary changed",
    )
    print(json.dumps(result["summary"], sort_keys=True))
