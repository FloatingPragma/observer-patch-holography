"""Which joint exchange readings survive a record of the net work?"""

import argparse
import json
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from math import gcd, isqrt, lcm
from pathlib import Path

import networkx as nx
import numpy as np

from ..coherent_exit.overlap.common.attainable import arms
from ..coherent_exit.overlap.common.attainable.score import (
    RAW as DETECTOR,
    norm6,
    splitter,
)
from ..coherent_exit.overlap.pairs import chart
from ..coherent_exit.support import (
    HASH,
    MANIFEST,
    Meter,
    adjacency,
    kernel,
    require,
    sharp_words,
    source,
)
from ..uniform_release.measure import OLD, TIPS, columns, opening_tree

HERE = Path(__file__).resolve().parent
RAW = HERE / "receipt.json"
P = 34452571884915319
S = arms.SCALE
QUANTUM = 10**9
DETECTOR_HASH = "d9142d231c11025d18f67fbccae56faa36d5f93d9dc3362653c8d45775d9eb10"


PROGRAMS = {
    "gradient_release/impulses.json": "e44902a81e3275210e0fc065934b488f3a92f3b5a361a7ce7db8c5fbd17d167f",
    "uniform_release/word.json": "7a8d76c860bfc905162df77f142321d4aa8cd2744cf2f25589915b22c0b22ebc",
}


def opening(g, m, C, sizes):
    q = np.zeros(len(g), dtype=int)
    q[list(TIPS)] = 1
    q[[0, 9]] = -3
    v = m.exact @ q
    den = m.den
    require(den % P == 0 and gcd(P, lcm(18, *sizes)) == 1, "work modulus")
    D = np.array([[int(a == x) - int(b == x) for a, b in sorted(g.edges)] for x in g])
    require(not (D @ C).any(), "enrolled face boundaries")
    require(np.array_equal(D @ (D.T @ v), q.astype(object) * den), "opening field")
    return q, v


def tag(f, sites, q):
    return sum(f[a] * charge for a, charge in zip(sites, q, strict=True)) % P


def placements(g, f, sites, sector):
    """Keep every split where some joint reading could exceed seven."""
    words = list(sharp_words(sector))
    launch = {tag(f, sites, q) for q in words}
    require(len(launch) == 81, "launch signatures")
    diffs = {(a - b) % P for a in launch for b in launch}
    allowed = {
        k: {e for e in combinations(g, 2) if k * (f[e[0]] - f[e[1]]) % P in diffs}
        for k in (1, 4)
    }
    eligible = allowed[1] | allowed[4]
    retained = [
        t
        for t in combinations(g, 3)
        if sum(e in eligible for e in combinations(t, 2)) >= 2
    ]
    histogram = Counter()
    for groups in combinations(retained, 3):
        core = sum(groups, ())
        if len(set(core)) != 9 or nx.is_connected(g.subgraph(core)):
            continue
        # The probe adds the same constant to every receipt in this block.
        signatures = [tag(f, core, q[:9]) for q in words]
        counts = Counter((y - x) % P for y in signatures for x in launch)
        histogram[max(counts.values())] += 1
    require(max(histogram) <= 54, "split can exceed uniform projection bound")
    return dict(
        launch_signatures=len(launch),
        launch_differences=len(diffs),
        allowed_by_step={str(k): len(value) for k, value in allowed.items()},
        triples=retained,
        split_groups=sum(histogram.values()),
        maximum_support_histogram=sorted(histogram.items()),
        score_at_most=7,
    )


def price(e, b, C, sizes, steps):
    """Enclose expectation above the common vacuum in units of 1/S."""
    err = 11 + 30 * steps
    root = isqrt(norm6(e, b, C, sizes) // 6)
    return (max(0, root - err) ** 2 // (18 * S), (root + err + 1) ** 2 // (18 * S) + 1)


def prices(g, m, C, sizes, start, opening_q, v, routes):
    """Carry the signed opening, all 20 preparation steps and both bookings."""
    edges = sorted(g.edges)
    tree = opening_tree(g)
    q = np.array(list(sharp_words(1)))[[j for _, j, *_ in routes]]
    initial = opening_q[list(OLD)]
    kick = q @ columns(g, tree, start) - initial @ columns(g, tree, OLD)
    pre = json.loads((HERE.parent / "gradient_release/impulses.json").read_bytes())
    post = json.loads((HERE.parent / "uniform_release/word.json").read_bytes())
    require(start == post["addresses"], "launch addresses")
    before = np.array(pre["impulses"]) @ C.T
    after = np.array(post["post"]) @ C.T
    E = np.tile([(v[a] - v[b]) * S // m.den for a, b in edges], (len(q), 1))
    B = np.zeros((len(q), len(sizes)), dtype=np.int64)
    for t in range(-10, 11):
        if t <= 0:
            E -= S * (initial @ before[-t])
        if t == 0:
            E += S * kick
        if t >= 0:
            E += S * (q @ after[t])
        if t < 10:
            E, B = arms.advance(E, B, C, sizes)
    base = [price(e, b, C, sizes, 20) for e, b in zip(E, B, strict=True)]
    labels = [dict(zip(start, row, strict=True)) for row in q]
    result = {}
    elapsed = 20
    for block in (2, 3):
        for n, route in enumerate(routes):
            charges = labels[n]
            moves = route[block]
            require(len(set(sum(moves, []))) == 2 * len(moves), "matching")
            for a, b in moves:
                x, y = charges.pop(a, None), charges.pop(b, None)
                E[n, edges.index((a, b))] += S * ((y or 0) - (x or 0))
                if x is not None:
                    charges[b] = x
                if y is not None:
                    charges[a] = y
            lo, hi = price(E[n], B[n], C, sizes, elapsed)
            z, w = base[n]
            result.setdefault(route[0], []).append((z - hi, w - lo))
            require(z - hi >= -S // 10**6, "peak field allowance")
        if block == 2:
            for _ in range(2108):
                E, B = arms.advance(E, B, C, sizes)
            elapsed += 2108
    return result, labels


def sqrt_up(q):
    return F(isqrt(q.numerator * S * S // q.denominator) + 1, S)


def score(histories, graph, v, vis, tags):
    """Upper bounds on work readout and constructive two-level comparison."""
    start, gap = 183 * S // 1000, 436 * S // 1000
    require(
        all(
            0 <= start + x <= gap
            for row in histories.values()
            for pair in row
            for x in pair
        ),
        "controller range",
    )
    weights = sum(x * x for x in v.values())
    spread = F(2158, 10000)
    ceiling = bins = digital = total = lower = 0
    for i in v:
        for h in graph[i]:
            if h not in v:
                continue
            a, b = histories[i][-1]
            c, d = histories[h][-1]
            low = F(max(0, a - d, c - b), S)
            term = F(v[i] * v[h], weights)
            total += term
            ceiling += term * sqrt_up(4 * spread**2 / (4 * spread**2 + low**2))
            if low <= F(2, 25):
                bins += term
            if tags[i] == tags[h]:
                digital += term

            def overlap(x, y):
                u, w = x + start, y + start
                return F(isqrt(u * w) + isqrt((gap - u) * (gap - w)), gap)

            lower += term * min(overlap(a, d), overlap(b, c)) * vis
    require(max(bins, ceiling, digital) < 7 < lower, "split discrimination")
    return (
        total,
        dict(
            orthogonal_at_gap_above_008_upper=bins,
            work_residue_upper=digital,
            sigma_at_most_02158_upper=ceiling,
            two_levels_0_and_0436_lower=lower,
        ),
    )


def experiment(data, g, m, C, sizes, q, f):
    receipt = json.loads(DETECTOR.read_bytes())
    require(
        sha256(DETECTOR.read_bytes()).hexdigest() == DETECTOR_HASH
        and arms.steps() == receipt["sharp_sha256"],
        "split and detector",
    )
    trial = json.loads(arms.SRC.read_bytes())["positive"]
    require(trial["wait"] == 2108, "intervening comparisons")
    routes = trial["assignments"]
    start = data["positive"]["sites"]
    prices_by_i, labels = prices(g, m, C, sizes, start, q, f, routes)
    words = list(sharp_words(1))
    end = receipt["occupied"]
    require(not nx.is_connected(g.subgraph(end[:9])), "disconnected output")
    tags = {}
    for (i, j, *_), out in zip(routes, labels, strict=True):
        require(dict(zip(end, words[i], strict=True)) == out, "same charges")
        tags[i] = (tag(f, end, words[i]) - tag(f, start, words[j])) % P
    graph = adjacency(words)
    v, _, prob = splitter({i: j for i, j, *_ in routes}, graph)
    require(
        v == dict(receipt["weights"]) and prob == F(receipt["given_herald"]),
        "same controller",
    )
    total, bounds = score(prices_by_i, graph, v, F(receipt["visibility_lower"]), tags)
    require(total == F(receipt["score_upper"]), "all directed comparisons")
    mean = [sum(v[i] ** 2 * prices_by_i[i][-1][k] for i in v) for k in range(2)]
    weight = sum(x * x for x in v.values())
    return dict(
        detector_sha256=DETECTOR_HASH,
        routes_sha256=arms.steps(),
        price_scale=S,
        gain_after_first_and_second_by_output=sorted(prices_by_i.items()),
        selected_mean_gain=[mean[0] // weight, mean[1] // weight + 1],
        selected_distinct_residues=len(set(tags.values())),
        split_given_herald=str(prob),
        split_including_herald=str(prob / 108),
        score_scale=QUANTUM,
        score_bounds={
            key: -((-value * QUANTUM) // 1)
            if key.endswith("_upper")
            else value * QUANTUM // 1
            for key, value in {
                **bounds,
                "no_work_record_lower": F(receipt["score_lower"]),
                "no_work_record_upper": total,
                "route_record_upper": F(0),
                "two_levels_per_herald_lower": prob
                * bounds["two_levels_0_and_0436_lower"],
                "per_herald_upper": prob * total,
            }.items()
        },
    )


def run(archive=False):
    data, g = source(archive)
    for name, digest in PROGRAMS.items():
        require(
            sha256((HERE.parent / name).read_bytes()).hexdigest() == digest,
            "launch programme",
        )
    m = Meter(g)
    C, k = chart(g)
    require(
        sum(k) == 240 and max(k) <= 29 and abs(C).sum(axis=1).max() == 2,
        "grid error budget",
    )
    q, f = opening(g, m, C, k)
    result = dict(
        release=data["release"],
        level1_manifest_sha256=MANIFEST,
        sphere_sha256=data["sphere_sha256"],
        source_sha256=HASH,
        launch_programmes=PROGRAMS,
        quiet_and_booked_columns=kernel(),
        denominator=m.den,
        modulus=P,
        face_sizes=sorted(k),
        potential_modulus=[a % P for a in f],
    )
    for sector, key in enumerate(("neutral", "positive")):
        result[key] = placements(g, f, data[key]["sites"], sector)
    result["selected_positive"] = experiment(
        data, g, m, C.astype(np.int64), np.array(k), q, f
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", action="store_true")
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    results = run(args.archive)
    output = json.dumps(results, indent=1) + "\n"
    if args.create:
        with RAW.open("x") as file:
            file.write(output)
    else:
        require(output == RAW.read_text(), "receipt mismatch")
    print(results["selected_positive"]["score_bounds"])
