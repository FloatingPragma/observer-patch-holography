"""Reconstruct switched-source currents and withheld probe readings from receipts."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
gate = run_path(str(HERE.parent / "read_gate.py"))
lab, read, cov = gate["lab"], gate["read"], gate["cvar"]
arms = ("baseline", "core", "annulus", "both", "coreReversed", "bothReversed")
core = (0, 2, 4, 6)
ring = (26, 30, 62, 64)


def check():
    histories = read["load"](HERE / "books.json.gz")
    fresh = read["load"](HERE.parents[2] / "fresh-remote-books.json.gz")
    results = {}
    for seed in (1504, 1500):
        src = fresh["sources"][str(seed)] if seed == 1504 else lab["get_source"](seed)
        sites = {int(h): s for h, s in src["sites"].items()}
        (sink,) = {v for s in sites.values() for v in s["near"] if v not in sites}
        cuts = list(read["rims"](sites, sink))
        receivers = {v for _, v in cuts[8][1]}
        depth = {}
        for i, (region, _) in enumerate(cuts):
            for h in region:
                depth.setdefault(h, i)
        cases = {arm: [] for arm in arms}
        classes = defaultdict(list)
        for mask in range(16):
            prior = read["book"](src["modes"]["location"]["runs"][str(mask)]["words"])
            base = read["after_source"](sites, prior)
            classes[tuple(prior.get(h, b"") for h in ring)].append(mask)
            for arm in arms:
                raw = histories[f"{seed}/{mask}/{arm}"]
                early = read["book"](raw["early"])
                _, _, inner, outer, tickets = lab["measure"](
                    base, early, raw, cuts, receivers
                )
                middle = read["after_source"](base, early)
                before_late = read["after_source"](middle, read["book"](raw["probes"]))
                first, _ = read["payments"](base, early)
                last, _ = read["payments"](before_late, read["book"](raw["late"]))
                nets = []
                for h, budget in zip(
                    core + ring, (1, 1, 1, 1, 2, 4, 2, 0), strict=True
                ):
                    a, b = [
                        sum(n * ((u == h) - (v == h)) for (u, v), n in f.items())
                        for f in (first, last)
                    ]
                    assert min(a, b) >= 0 and a + b == budget
                    nets.append(Q(a - b, 2))
                assert inner == sum(nets[:4]) and outer == sum(nets)
                inward = {
                    k[0]: int(depth[hit[0]] < depth[k[0]]) for k, _, hit in tickets
                }
                cases[arm].append((outer, nets, inward))
        outer = {arm: [c[0] for c in rows] for arm, rows in cases.items()}
        assert outer["baseline"] == [0] * 16
        assert sorted(outer["core"]) == sorted(outer["coreReversed"])
        assert (
            sum(outer["annulus"]) == 0 if seed == 1504 else outer["annulus"] == [1] * 16
        )
        var = {arm: cov(values, values) for arm, values in outer.items()}
        expected = (
            (0, 1, Q(5, 2), Q(7, 2), 1, Q(11, 2))
            if seed == 1504
            else (0, 1, 0, 1, 1, 1)
        )
        assert tuple(var.values()) == expected
        interactions = {}
        for core_arm, joint_arm in (("core", "both"), ("coreReversed", "bothReversed")):
            for m, (_, joint_marks, _) in enumerate(cases[joint_arm]):
                assert joint_marks[:4] == cases[core_arm][m][1][:4]
                assert joint_marks[4:] == cases["annulus"][m][1][4:]
                assert cases["baseline"][m][1][:4] == cases["annulus"][m][1][:4]
                assert cases["baseline"][m][1][4:] == cases[core_arm][m][1][4:]
            assert all(
                j + b == c + a
                for j, b, c, a in zip(
                    outer[joint_arm],
                    outer["baseline"],
                    outer[core_arm],
                    outer["annulus"],
                    strict=True,
                )
            )
            interaction = cov(outer[core_arm], outer["annulus"])
            assert (var[joint_arm] - var[core_arm] - var["annulus"]) == 2 * interaction
            probes = {}
            for h in sorted(cases["baseline"][0][2]):
                choices = {
                    arm: [c[2][h] for c in cases[arm]]
                    for arm in ("baseline", core_arm, "annulus", joint_arm)
                }
                failures = [
                    m
                    for m in range(16)
                    if choices[joint_arm][m] + choices["baseline"][m]
                    != choices[core_arm][m] + choices["annulus"][m]
                ]
                probes[h] = dict(
                    inwardCounts={k: sum(v) for k, v in choices.items()},
                    nonadditivePlacements=failures,
                )
            interactions[joint_arm] = dict(covariance=str(interaction), probes=probes)
        atom = [[row[1][i] for row in cases["core"]] for i in range(4)]
        grouped = [
            [sum(v[m] for m in group) for group in classes.values()] for v in atom
        ]
        atomic_cov = [cov(v, outer["annulus"]) for v in atom]
        if seed == 1504:
            assert grouped == [[0, 0, 0], [0, 1, -1], [4, -1, -3], [0, 1, -1]]
            assert atomic_cov == [0, Q(1, 4), -Q(1, 2), Q(1, 4)]
        else:
            assert atomic_cov == [0] * 4
        results[str(seed)] = dict(
            outerCurrents={
                arm: list(map(str, values)) for arm, values in outer.items()
            },
            outerVariances={arm: str(v) for arm, v in var.items()},
            armComparisons=interactions,
            coreHomes=list(core),
            annularHomes=list(ring),
            placementsByAnnularPrefix=list(classes.values()),
            coreSignedSumsByAnnularPrefix=[list(map(str, row)) for row in grouped],
            coreAnnularCovariances=list(map(str, atomic_cov)),
        )
    assert len(histories) == 192
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    dump = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(dump)
    assert dest.read_text() == dump
    print(
        "Outer currents, timing controls and individually launched probe records verified."
    )
