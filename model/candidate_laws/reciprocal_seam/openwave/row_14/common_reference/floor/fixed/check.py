"""Choosing a common return site before or after resolving the charge record."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import networkx as nx

from ....transfer_clock import read as clock
from .. import check as floor

HERE = Path(__file__).parent
OUTPUT = HERE / "fixed.json"
PIN = "ba53811801a777508a5778299eb9431b1a8729bb69bcfbf00f4f4b65c5e91810"
FOURTH = 47957859


def mean(values):
    return floor.mean(map(F, values))


check = floor.require
band = floor.band


def bank(g, sites, probes):
    """Replay a separately fixed opening on each of the four calibrated trees."""
    trees = g.subgraph(sites + probes)
    check(
        nx.is_tree(trees) and all(trees.degree(p) == 1 for p in probes), "four leaves"
    )
    beta, cal = clock.calibration(g, sorted(tuple(sorted(e)) for e in trees.edges))
    check(not any(beta.values()), "zero linear tilt")
    p = probes[0]
    core = trees.subgraph(sites + [p])
    route = nx.shortest_path(trees, p, FOURTH)
    for *slots, k in product(range(3), repeat=4):
        old, _ = clock.make(core, sites, p, slots, k)
        initial = {u: old.get(u, 0) for u in trees}
        E = clock.fields(trees, initial)
        new, d = clock.apply(initial, E, clock.path_word(route))
        check(
            not d
            and new[p] == 0
            and new[FOURTH] == 4
            and all(old[i] == new[i] for i in sites),
            "upper transfer",
        )
    readings = []
    for u in probes:
        t = trees.subgraph(sites + [u])
        z = clock.bank(t, sites, u, correction=beta)
        n = clock.check_labels(t, sites, u)
        # N minus P=6*resolved phase. Keep the full comparison in units of 1/18.
        gaps = [F(w[0]) * 108 for w in z["words"]]
        check(all(x.denominator == 1 for x in gaps), "phase grid")
        check(
            mean(gaps) / 18 == -F(z["mean_P_minus_N"]) == F(z["N"]) - F(z["P"]),
            "opening",
        )
        readings.append(
            dict(
                probe=u,
                words=n,
                N=z["N"],
                P=z["P"],
                N_minus_P=str(mean(gaps) / 18),
                min_visibility_ppm=z["minimum_visibility_ppm"],
                phase_108=list(map(int, gaps)),
            )
        )
    return dict(calibration=cal, upper_route=route, clocks=readings)


def decide(base, P, width):
    """One precommitted address, or a separate minimizing address per word."""
    prices = [mean(column) for column in zip(*P, strict=True)][:width]
    fixed = min(prices)
    conditional = mean([min(w[:width]) for w in P])
    check(fixed > conditional, "strict order of minimizations")
    return dict(
        count=width,
        fixed_index=prices.index(fixed),
        fixed=band(base - fixed),
        conditional=band(base - conditional),
        gain=band(fixed - conditional),
    )


def audit():
    raw = floor.OUTPUT.read_bytes()
    check(sha256(raw).hexdigest() == PIN, "prior receipt")
    src, owners, g = floor.survey()
    parent = json.loads(raw)
    result = dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        floor_sha256=PIN,
        fourth_owner=owners[FOURTH].key,
        scale=floor.SCALE,
        layouts=[],
    )
    both = []
    for w in parent["layouts"]:
        s, p = w["sites"], w["returns"]
        check(p[3] == FOURTH, "fourth site")
        nodes, G, _ = list(floor.geometry(s, owners, g))[-1]
        check(len(nodes) == w["cuts"][-1]["owners"], "distance five")
        neutral = [r for _, r in floor.prices(G, nodes, p, 0)]
        check(all(len(set(r)) == 1 for r in neutral), "neutral invariant")
        N = mean([r[0] for r in neutral])
        P = [r for _, r in floor.prices(G, nodes, p, 1)]
        z = bank(g, s, p[:4])
        opening = [
            list(x) for x in zip(*(r["phase_108"] for r in z["clocks"]), strict=True)
        ]
        cases = []
        for width in [3, 4, 8]:
            d = decide(N, P, width)
            check(
                d["fixed"][1] < 0 and (d["conditional"][1] < 0) == (width == 3),
                "floor signs",
            )
            if width in (3, 8):
                key = "gap_three" if width == 3 else "gap_eight"
                check(d["conditional"] == w["cuts"][-1][key], "prior floor")
            if width <= 4:
                # Neutral openings coincide. A higher N-P means a cheaper P.
                fixed = max(mean(column) for column in list(zip(*opening))[:width]) / 18
                flex = mean([max(r[:width]) for r in opening]) / 18
                check(fixed <= flex < 0, "opening signs")
                d["best_fixed_clock"] = str(fixed)
                d["best_conditional_clock"] = str(flex)
            cases.append(d)
        row = dict(
            sites=s,
            returns=p,
            neutral=band(N),
            positive=[band(mean(r)) for r in zip(*P)],
            cases=cases,
            **z,
        )
        result["layouts"].append(row)
        both.append((N, P, opening))
    # One identical word-to-site map on both layouts, without looking at outcome prices.
    check(
        result["layouts"][0]["returns"][:4] == result["layouts"][1]["returns"][:4],
        "shared settings",
    )
    result["shared"] = []
    for width in [3, 4]:
        where = [
            min(range(width), key=lambda j: i[j] + k[j])
            for i, k in zip(both[0][1], both[1][1], strict=True)
        ]
        scores = []
        for N, P, opening in both:
            cut = N - mean([r[j] for r, j in zip(P, where, strict=True)])
            phase = mean([r[j] for r, j in zip(opening, where, strict=True)]) / 18
            check((cut > 0) == (width == 4) and phase < 0, "common policy")
            scores.append(dict(cut=band(cut), clock=str(phase)))
        result["shared"].append(
            dict(
                count=width,
                indices=where,
                totals=[where.count(i) for i in range(width)],
                layouts=scores,
            )
        )
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    data = audit()
    raw = json.dumps(data, indent=1) + "\n"
    if args.create:
        with OUTPUT.open("x") as out:
            out.write(raw)
    else:
        check(OUTPUT.read_text() == raw, "receipt")
    for layout in data["layouts"]:
        print(layout["cases"])
    for rule in data["shared"]:
        print(rule["totals"], rule["layouts"])
