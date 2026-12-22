"""Independently recalculate held boundary, spectroscopy, range and flight headlines from records."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ELL = math.log(2 * 65536 / 0.01)


def read(name):
    return json.loads((HERE / name).read_bytes())


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def entropy(values):
    n = sum(values)
    return -sum(k / n * math.log(k / n) for k in values if k) if n else 0.0


def corr(row):
    return (row[0] + row[3] - row[1] - row[2]) / sum(row)


def mi(table):
    return entropy([sum(v) for v in zip(*table, strict=True)]) - sum(
        sum(r) * entropy(r) for r in table
    ) / sum(map(sum, table))


def same(a, b):
    return math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-10)


def clocks(d, steady):
    n = d["n"]
    eps = math.sqrt(ELL / (2 * n))
    edges = [tuple(k) for k in d["edges"]]
    check(len(edges) == len(set(edges)) == 30 and n == 2**30, "clock inventory")
    kval = 1 / 3 if steady else (1 - 2 / 512) ** 2 + 2 * (1 / 512) ** 2
    for (i, j), counts, ticks, stored in zip(
        edges, d["words"], d["ticks"], d["predicted_ranges"], strict=True
    ):
        s, t = [0.5 if steady or k in (1, 2) else 1 / 64 for k in (i, j)]
        aa = (1 - kval * (s * s + (1 - s) ** 2)) / 2
        bb = (1 - kval * (t * t + (1 - t) ** 2)) / 2
        xx = (1 - kval * (s * t + (1 - s) * (1 - t))) / 2
        chances = [
            math.prod(p if z & bit else 1 - p for p, bit in ((aa, 4), (bb, 2), (xx, 1)))
            for z in range(8)
        ]
        check(
            sum(counts) == n and abs(ticks / n - 0.5) < eps,
            "clock count and tick inventory",
        )
        check(
            all(abs(k / n - p) < eps for k, p in zip(counts, chances)),
            "physical three-bank clock frequencies",
        )
        active = sum(chances[k] for k in (1, 3, 5))
        check(same(stored, 0.5 / active), "native renewal range")
    if steady:
        L = 864 / 595
        check(
            all(same(length, L) for length in d["predicted_ranges"]),
            "common regular edge",
        )
        check(
            same(d["convex_shape"]["volume"], 5 * (3 + math.sqrt(5)) * L**3 / 12)
            and same(d["convex_shape"]["area"], 5 * math.sqrt(3) * L * L),
            "convex volume and area",
        )
    else:
        check(
            d["polar"] * 2 < d["belt"] and d["convex_shape"] is None,
            "coherent chart triangle violation",
        )


def steady():
    raw = read("stationary.json")
    p = {i["r"]: i for i in raw["panels"]}
    check(
        not set(raw["hidden_neighbors"]).intersection(raw["exterior_gateways"])
        and raw["hidden_neighbors"] == [2, 3, 5, 9, 11],
        "stationary insulating collar",
    )
    n = raw["histories"]
    rad = math.sqrt(ELL / (2 * n))
    for r, arm in p.items():
        clocks(arm["clock"], True)
        words = arm["exterior"]["observed"]
        sector = arm["exterior"]["paired_core"]
        check(sum(words) == sum(sector) == n, "outside and source inventories")
        for i, h in enumerate(words):
            pred = 0.5 * math.prod(5 / 12 if i & b else 7 / 12 for b in (1, 2))
            check(abs(h / n - pred) < rad, "r-independent adaptive native response")
        info = arm["illuminated"]
        q = info["decoded"]
        tr = info["audit"]
        check(
            [sum(j) for j in zip(*tr, strict=True)] == q and sum(q) == 2**20,
            "relay audit",
        )
        check(
            abs((q[0] + q[3]) / sum(q) - r) < math.sqrt(ELL / (2 * sum(q))) + 1e-6,
            "responsive illuminated control",
        )
    # Eliminate the hidden bit directly for every possible exterior test
    # event conditional on the remaining adjacent tag. Extremal tests are
    # the deterministic 0/1 acceptance vectors; random/adaptive testers
    # supply convex mixtures of those values after their records are fixed.
    for test in itertools.product((0, 1), repeat=2):
        values = [
            sum(
                q * test[i % 2]
                for i, q in enumerate([r / 2, (1 - r) / 2, (1 - r) / 2, r / 2])
            )
            for r in p
        ]
        check(max(values) == min(values), "trace of hidden sector")
    change = entropy([7, 1, 1, 7]) - entropy([5, 3, 3, 5])
    check(
        same(
            change,
            p[0.875]["source_tag_pair_entropy"] - p[0.625]["source_tag_pair_entropy"],
        ),
        "stationary finite entropy gap",
    )
    print(
        f"Stationary hidden source: measured regular area {p[0.75]['clock']['convex_shape']['area']:.9f}, volume {p[0.75]['clock']['convex_shape']['volume']:.9f}; entropy change {change:+.9f} nats."
    )
    a = read("paired.json")
    for arm in a["panels"]:
        tab = arm["table"]
        n = a["blocks_per_input"]
        check(all(sum(row) == n for row in tab), "paired control proposals")
        for row, shuffle, by_tag in zip(
            tab, arm["shuffled"], arm["truth_audit"], strict=True
        ):
            check(
                [sum(c) for c in zip(*by_tag)] == row, "paired control reconstruction"
            )
            check(
                sum(row) == sum(shuffle)
                and row[1] + row[3] == shuffle[1] + shuffle[3]
                and row[2] + row[3] == shuffle[2] + shuffle[3],
                "paired shuffle marginals",
            )
        check(
            same(mi(tab), arm["information"]) and mi(arm["shuffled"]) < 1e-4,
            "calibrated serial reader information",
        )
    v = {x["r"]: mi(x["table"]) for x in a["panels"]}
    print(
        f"Sharp interior illumination: acquired paired information changes {v[0.875] - v[0.625]:+.9f} nats at the same physical gateway."
    )


def coherent():
    d = read("coherence.json")
    n = d["shots"]
    b = 2 * math.sqrt(ELL / (2 * n))
    p = {}
    k = (1 - 2 / 512) ** 2 + 2 * (1 / 512) ** 2
    for arm in d["panels"]:
        c = arm["c"]
        clocks(arm["clock"], False)
        for readout in arm["readings"]:
            t = readout["pauli_counts"]
            s = readout["swaps"]
            expected = 0 if readout["arm"] == "booked" else c
            check(
                all(
                    sum(row) == n and min(row) >= 0
                    for row in [*t, s["counts"], s["shuffled"]]
                ),
                "tomography inventory",
            )
            for j, row in enumerate(t):
                pred = {0: 3 * expected / 4, 4: -3 * expected / 4, 8: 0.5}.get(j, 0.0)
                check(abs(corr(row) - pred) < b, "joint Pauli product")
            model = (5 / 16 + 9 * expected**2 / 32) * k**2
            check(abs(corr(s["counts"]) - model) < b, "synchronized two-copy purity")
            check(
                abs(corr(s["shuffled"]) - k * k / 4) < 2 * b, "unmatched SWAP pairing"
            )
        if c in (0.375, 0.625):
            t = arm["readings"][0]["pauli_counts"]
            fit = 2 * (corr(t[0]) - corr(t[4])) / 3
            p[c] = entropy([3 * (1 + fit) / 8, 3 * (1 - fit) / 8, 1 / 8, 1 / 8])
    trace_distance = 3 * (0.625 - 0.375) / 8
    check(
        same(trace_distance, d["gates"]["initial"])
        and all(
            x["native_distance"] < 2e-12 and same(x["unpinched"], trace_distance)
            for x in d["gates"]["tests"]
        ),
        "optimal records vs booked branches",
    )
    print(
        f"Paired phase readout: fitted entropy change {p[0.625] - p[0.375]:+.8f} nats; optimal pre-booking success {(1 + trace_distance) / 2:.6f}, booked success 0.500000."
    )


def flight():
    f = read("flight.json")
    cohorts = {}
    for row in f["runs"]:
        n = row["n"]
        check(n == 8192 and sum(row["protected_pair"]) == n, "flight exposures")
        check(
            len(row["events"]) == len(row["sector_branches"]) == 12, "completed sweeps"
        )
        for marks, tags in zip(row["events"], row["sector_branches"], strict=True):
            check(
                len(marks) == len(tags) == 30
                and all(sum(w) == n for w in [*marks, *tags]),
                "native flight branch records",
            )
        for q in row["flight"]:
            check(
                sum(q["sweep_first"]) == sum(q["tick_at_first_or_timeout"]) == q["n"],
                "return and timeout totals",
            )
            cohorts[row["c"], row["launched"], q["receiver"], q["stratum"]] = q
    for cc in (0.375, 0.625):
        for receiver in (8, 10):
            sham, launch = [cohorts[cc, on, receiver, "all"] for on in (False, True)]
            a, b = [sum(z["sweep_first"][1:5]) for z in (sham, launch)]
            n = sham["n"]
            eps = math.sqrt(ELL / n)
            check(b / n - a / n > eps, "held four-sweep launch control")
            print(
                f"c={cc}, gateway {receiver}: {a}/{n} sham, {b}/{n} launch responses by sweep four."
            )
    check(
        len(f["coupled"]) == 2 and all(x["n"] == 512 for x in f["coupled"]),
        "matched native flight comparison",
    )


def adaptive():
    d = read("adaptive.json")
    a, b = d["event_censuses"]
    control = d["control_censuses"]
    check(
        d["n"] == 2048
        and d["changed_shell_histories"] == 0
        and d["changed_interior_histories"] == 504,
        "coupled full-cell record comparison",
    )
    check(
        len(set(d["shell_sha256"])) == 1 and len(set(d["private_sha256"])) == 2,
        "complete boundary and private records",
    )
    inside = positive = 0
    for left, right, probe in zip(a, b, control, strict=True):
        for edge, x, y, z in zip(d["edges"], left, right, probe, strict=True):
            check(
                sum(x) == sum(y) == sum(z) == d["n"],
                "complete adaptive native branch census",
            )
            if set(edge).intersection((0, 8, 10)):
                check(x == y, "coupled exposed signs and branches")
                positive += 0 in edge and x != z
            else:
                inside += x != y
    check(
        inside > 0 and positive == d["changed_exposed_control_event_histograms"] > 0,
        "interior response and positive instrument control",
    )
    print(
        f"Six adaptive sweeps: {d['changed_shell_histories']}/{d['n']} outside records change; {d['changed_interior_histories']} private records change."
    )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--full", action="store_true")
    args = cli.parse_args()
    receipt = read("RECEIPT.json")
    for name, digest in receipt["study_files"].items():
        check(
            hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest,
            f"frozen study file {name}",
        )
    if args.full:
        for name, digest in receipt["rer_primary_inputs"].items():
            check(
                hashlib.sha256((HERE.parents[6] / name).read_bytes()).hexdigest()
                == digest,
                f"native RER source {name}",
            )
    for name, design in (
        ("protocol", "DESIGN"),
        ("stationary-protocol", "STATIONARY_DESIGN"),
        ("paired-protocol", "PAIRED_CONTROL"),
        ("adaptive-protocol", "ADAPTIVE_DESIGN"),
    ):
        check(
            hashlib.sha256((HERE / (design + ".md")).read_bytes()).hexdigest()
            == read(name + ".json")["sha256"],
            "prospective design hash",
        )
    steady()
    coherent()
    flight()
    adaptive()
    if args.full:
        for script in (
            "coherence",
            "stationary",
            "paired",
            "flight",
            "adaptive",
            "audit",
            "check_lean",
        ):
            subprocess.run(
                [sys.executable, "-B", str(HERE / (script + ".py"))],
                cwd=HERE,
                check=True,
            )
    print("All specified boundary checks passed.")


if __name__ == "__main__":
    main()
