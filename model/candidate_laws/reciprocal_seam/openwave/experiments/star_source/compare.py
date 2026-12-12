"""A source built from four balanced sign reports and a separate neutral receiver."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...row_26.free_attraction.dipole.measure import detect
from ...row_26.free_attraction.dipole.study import pulse
from ...row_26.free_attraction.dipole.release import projective_line
from ....electric import CHARGE_THIRDS
from tools.strict_json import load as load_json
from .chart import (
    LEVEL,
    TREE,
    archive,
    enroll_graph,
    flat_patch,
    infinite,
    manifest,
    panel,
    potentials,
    projection,
    require,
    star,
)

HERE = Path(__file__).resolve().parent
SIGNS = [
    tuple(1 if k in plus else -1 for k in range(4))
    for plus in combinations(range(4), 2)
]
BANKS = tuple(
    [i for i, s in enumerate(SIGNS) if (s[0] == s[1]) == like] for like in (True, False)
)
RATE = 1 / 18


def decoder():
    counts = Counter(s[:2] for s in SIGNS)
    conditional = {
        (a, b): Counter(s[2] for s in SIGNS if s[:2] == (a, b)) for a, b in counts
    }
    loss = {h: 1 - Q(max(d.values()), counts[h]) for h, d in conditional.items()}
    charge = {h: 3 * abs(sum(h)) for h in counts}
    for h in counts:
        require(
            charge[h] == 6 - 12 * loss[h], "Wrong prediction from the frozen decoder"
        )
        require(len(conditional[h]) == counts[h] in (1, 2), "Unequal completions")
    for bank in BANKS:
        require(
            all(sum(SIGNS[j][k] for j in bank) == 0 for k in range(4)),
            "Single sign leak",
        )
    return dict(
        signs=SIGNS,
        banks=BANKS,
        near=[
            dict(
                signs=h,
                completions=n,
                error=str(loss[h]),
                absolute_charge_thirds=charge[h],
            )
            for h, n in sorted(counts.items())
        ],
        ordinary_error=str(sum(loss[s[:2]] for s in SIGNS) / 6),
    )


def choose():
    graph, reverse, enrolled = archive(LEVEL)
    near, far, _, _ = panel(graph, reverse, enrolled)
    full = enroll_graph(graph, np.ones_like(enrolled))

    def friend(x):
        d = shortest_path(full, indices=x, unweighted=True)
        return min((d[y], y) for y in range(len(d)) if d[y] >= 3 and all(enrolled[y]))[
            1
        ]

    hubs = [near, friend(near), far, friend(far)]
    sites = {int(i) for h in hubs for i in [h, *graph[h]]}
    require(len(sites) == 16, "Sources need disjoint stocks")
    coords = flat_patch(graph, reverse, near, 16)
    midway = np.array(coords[hubs[1]], float) / 2
    return (
        graph,
        reverse,
        enrolled,
        hubs,
        sites,
        {k: np.asarray(v) - midway for k, v in coords.items()},
    )


def inputs(graph, mask, hubs, sites, points):
    adj = enroll_graph(graph, mask)
    # Three independent two-hub voltage differences predict all six fields.
    # Each calibration is a legal three-colour source and one weak lower.
    base = [
        potentials(adj, hubs, [(k, 1) for k in graph[h]] + [(hubs[-1], -3)])
        for h in hubs[:-1]
    ]
    voltages = []
    costs = []
    for signs in SIGNS:
        # The demand of each positive site uses one colour on each tip.
        demands = [
            (v, q)
            for h, s in zip(hubs, signs, strict=True)
            for v, q in ([(h, -3)] if s == -1 else [(int(k), 1) for k in graph[h]])
        ]
        require(all(q in (-3, 1) for _, q in demands), "Illegal stock")
        v = potentials(adj, hubs, demands)
        compressed = potentials(
            adj, hubs, [(h, 3 * s) for h, s in zip(hubs, signs, strict=True)]
        )
        # Three unit tips give the distant field of three units at the hub.
        shifted = compressed.copy()
        shifted[[h for h, s in zip(hubs, signs, strict=True) if s == 1]] -= 1
        require(np.ptp(v - shifted) < 1e-9, "The local source reduction failed")
        a, b = adj.nonzero()
        energy = sum(q * v[x] for x, q in demands)
        require(
            abs(energy - (np.square(v[a] - v[b])).sum() / 2) < 1e-8,
            "Missing field energy",
        )
        costs.append(float(RATE * energy))
        voltages.append(v)
    results = []
    for center in sorted(points):
        tree = star(graph, mask, center)
        if not tree or sites.intersection(tree) or not set(tree) <= points.keys():
            continue
        r, inward, transverse = projection([points[i] for i in tree])
        if r < 2:
            continue
        supplied = []
        for v in voltages:
            flux = [float(v[tree[a]] - v[tree[b]]) for a, b in TREE]
            supplied.append(
                dict(radius=r, inward=inward, transverse=transverse, flux=flux)
            )
        require(
            max(
                abs(x + y)
                for u, v in zip(supplied, supplied[::-1], strict=True)
                for x, y in zip(u["flux"], v["flux"], strict=True)
            )
            < 1e-10,
            "Reversal",
        )
        for s, obs in zip(SIGNS, supplied, strict=True):
            calibration = [
                sum(s[i] * (base[i][tree[a]] - base[i][tree[b]]) for i in range(3))
                for a, b in TREE
            ]
            require(
                np.max(np.abs(np.array(calibration) - obs["flux"])) < 1e-9,
                "Source transfer failed",
            )
        results.append((center, tree, supplied))
    return costs, results


def difference(values):
    return float(
        np.mean([values[k] for k in BANKS[0]]) - np.mean([values[k] for k in BANKS[1]])
    )


def project(flux, rate=RATE):
    require(abs(sum(flux[:3])) < 1e-9, "Nonzero external charge at the detector")
    return 8 * rate * sqrt(sum(f * f for f in flux[:3]) / 6)


def complementary(values):
    return [(values[i] + values[-1 - i]) / 2 for i in range(3)]


def predict(values):
    # X and Y are the probabilities of first-pair and crossed-pair
    # agreement. Their two ordinary decoder error rates are (1-X)/2
    # and (1-Y)/2. The four sign marginals stay symmetric.
    a, b, c = complementary(values)
    for x, y in [(0, 0), (0, 1), (1, 0), (1 / 3, 1 / 3), (1 / 2, 1 / 3)]:
        law = [t / 2 for t in (x, y, 1 - x - y, 1 - x - y, y, x)]
        errors = [
            sum(p / 2 for p, s in zip(law, SIGNS, strict=True) if s[0] != s[j])
            for j in (1, 2)
        ]
        estimate = c + (a - c) * (1 - 2 * errors[0]) + (b - c) * (1 - 2 * errors[1])
        require(abs(estimate - np.dot(law, values)) < 1e-11, "Decoder to detector")
    return a - b, a - c, b - c


def result(data):
    rows = []
    for center, tree, bank in data:
        signals = [detect(row, rate=RATE) for row in bank]
        record = dict(home=center, r=bank[0]["radius"])
        record["isolated"] = difference([-project(p["flux"]) for p in bank])
        for key in ("calibrated", "raw", "force", "work", "transverse"):
            record[key] = difference([v["lower"][key] for v in signals])
        for key in ("upper", "unread", "ground"):
            record[key] = difference([v[key]["calibrated"] for v in signals])
        require(
            abs(record["upper"] + record["calibrated"]) < 1e-9
            and abs(record["unread"]) + abs(record["ground"]) < 1e-9,
            "Odd-field cancellation failed",
        )
        u, v, t = predict([line["lower"]["calibrated"] for line in signals])
        record["first"] = u
        record["second"] = v
        record["nuisance"] = t
        record["min_motion"] = min(u, v)
        record["max_motion"] = max(u, v)
        early, late, _ = predict([line["lower"]["work"] for line in signals])
        record["max_work"] = max(early, late)
        # Keep a fully specified representative all-sign detector bank.
        if not rows:
            example = dict(
                addresses=tree,
                inward=bank[0]["inward"],
                transverse=bank[0]["transverse"],
                flux=[r["flux"] for r in bank],
                readings=[
                    {
                        k: v[k]["calibrated"]
                        for k in ("lower", "upper", "unread", "ground")
                    }
                    for v in signals
                ],
            )
        rows.append(record)
    summary = {
        k: dict(
            min=min(row[k] for row in rows),
            max=max(row[k] for row in rows),
            positive=sum(row[k] > 1e-10 for row in rows),
            negative=sum(row[k] < -1e-10 for row in rows),
        )
        for k in rows[0]
        if k not in ("home", "r")
    }
    return dict(count=len(rows), summary=summary, example=example, rows=rows)


def radial():
    radii = (2, 4, 8, 16, 32, 64, 128, 256)
    d = {row["radius"]: row["flux"] for row in infinite([a + 1 for a in radii])}
    rows = []

    def shifts(r):
        f = np.array(d[r])
        bare = projective_line(np.zeros(9))[0]
        like = np.mean([projective_line(s * f)[0] for s in (-1, 1)], axis=0)
        return [project(f), *(bare - like).tolist()]

    for r in radii:
        x, y = shifts(r), shifts(r + 1)
        rows.append(
            dict(
                radius=r,
                projected_inward_work=x[0] - y[0],
                scaled_drops=[
                    float(r * (r + 1) * (a - b)) for a, b in zip(x, y, strict=True)
                ],
            )
        )
    return dict(
        rate=RATE,
        limit=6 * RATE / pi,
        order=["projected lower", "ground", "lower", "upper", "highest"],
        readings=rows,
    )


def switch_control(graph, mask, hubs, costs, results, data):
    """Equal preparation-averaged electric plus parity reading, before probe insertion."""
    a, k = np.where(mask)
    b = graph[a, k]
    parity = []
    for signs in SIGNS:
        stocks = np.full(len(graph), 4)
        for hub, s in zip(hubs, signs, strict=True):
            if s > 0:
                stocks[graph[hub]] = [1, 2, 3]
            else:
                stocks[hub] = 5
        require(np.asarray(CHARGE_THIRDS)[stocks].sum() == 0, "Unbalanced sharp word")
        # Every owner contains one single. Equal neighbours exchange trivially.
        # Unequal sharp stock words have zero swap overlap. Each bond appears twice.
        parity.append(float(np.sum(stocks[a] != stocks[b]) / 4))
    E = [
        x + y for x, y in zip(complementary(costs), complementary(parity), strict=True)
    ]
    require(E[1] < E[2] < E[0], "Ledger control needs three distinguishable energies")
    p = (E[2] - E[1]) / (E[0] - E[1])
    require(abs(p * E[0] + (1 - p) * E[1] - E[2]) < 1e-10, "Unequal ledger")
    # Measured A-C minus (1-p)(A-B) equals p A+(1-p)B-C.
    diff = [row["second"] - (1 - p) * row["first"] for row in results["rows"]]
    index = int(np.argmax(np.abs(diff)))
    home, tree, bank = data[index]
    observed = [pulse(ob, 4, RATE)["twice_shift_over_t_squared"] for ob in bank]
    seen = [(4 * y - x) / 3 for x, y in observed]
    direct = complementary(seen)
    require(
        abs(p * direct[0] + (1 - p) * direct[1] - direct[2] - diff[index]) < 1.1e-9,
        "Wrong arm prediction",
    )
    return dict(
        parity=parity,
        source_ledger=E,
        mixture_weight=p,
        largest_absolute_difference_home=home,
        largest_signed_difference=diff[index],
        min_absolute_difference=min(map(abs, diff)),
        example_pulses=observed,
        extrapolated_difference=p * direct[0] + (1 - p) * direct[1] - direct[2],
    )


def run():
    meta = manifest()
    graph, reverse, registered, hubs, sites, coords = choose()
    ans = dict(
        meta=meta,
        hubs=hubs,
        tips=graph[hubs].tolist(),
        source=decoder(),
        regular=radial(),
    )
    for tag, mask in (("registered", registered), ("full", np.ones_like(registered))):
        costs, data = inputs(graph, mask, hubs, sites, coords)
        measured = result(data)
        ans[tag] = dict(
            electric_energy=costs,
            electric_contrast=difference(costs),
            **measured,
            matched=switch_control(graph, mask, hubs, costs, measured, data),
        )
    return ans


def agree(a, b):
    if isinstance(a, dict):
        return (
            isinstance(b, dict)
            and set(a) == set(b)
            and all(agree(v, b[k]) for k, v in a.items())
        )
    if isinstance(a, (list, tuple)):
        return (
            isinstance(b, list)
            and len(a) == len(b)
            and all(agree(u, v) for u, v in zip(a, b, strict=True))
        )
    if isinstance(a, float):
        return type(b) is float and abs(a - b) < 1e-9
    return type(a) is type(b) and a == b


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    record = run()
    if args.verify:
        require(
            agree(record, load_json(HERE / "readings.json")),
            "Changed source, work or detector",
        )
        print(
            "All balanced source placements, angular lines and neutral detector records verified."
        )
    else:
        print(json.dumps(record, indent=2))
