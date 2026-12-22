"""Independent count decoding, exact icosahedral moments and live route audit."""

import argparse
import hashlib
import itertools
import json
import math
import sys
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from importlib import import_module

import numpy as np
import sympy as sp
from scipy.stats import nbinom

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
sys.path.insert(0, str(ROOT))
law = import_module("model.candidate_laws.mamenas_visser.candidate")
CELL_SEAMS = import_module("model.executable_model.carrier").CELL_SEAMS


def paths(edges):
    d = [[None] * 12 for _ in range(12)]
    route = [[None] * 12 for _ in range(12)]
    for i in range(12):
        d[i][i] = 0
        route[i][i] = [i]
    for (i, j), v in edges.items():
        d[i][j] = d[j][i] = v
        route[i][j] = [i, j]
        route[j][i] = [j, i]
    for k, i, j in itertools.product(range(12), repeat=3):
        if d[i][k] is None or d[k][j] is None:
            continue
        cand = d[i][k] + d[k][j]
        if d[i][j] is None or cand < d[i][j]:
            d[i][j] = cand
            route[i][j] = route[i][k] + route[k][j][1:]
    return d, route


def bounds(x):
    return float(x[0]), float(x[1])


def times(x, y):
    pts = [a * b for a in x for b in y]
    return (min(pts), max(pts))


def plus(x, y):
    return (x[0] + y[0], x[1] + y[1])


def minus(x, y):
    return (x[0] - y[1], x[1] - y[0])


def det_bracket(q, low, high):
    origin, *vertices = q

    def squared(i, j):
        return low[i][j] ** 2, high[i][j] ** 2

    def dot(i, j):
        if i == j:
            return squared(origin, i)
        return times(
            (Q(1, 2), Q(1, 2)),
            minus(plus(squared(origin, i), squared(origin, j)), squared(i, j)),
        )

    i, j, k = vertices
    a, b, c = [dot(v, v) for v in vertices]
    x, y, z = dot(i, j), dot(i, k), dot(j, k)
    det = plus(times(a, times(b, c)), times((2, 2), times(x, times(y, z))))
    for d, v in ((a, z), (b, y), (c, x)):
        det = minus(det, times(d, times(v, v)))
    return det


def volume_survey(data):
    chart = data["radar"]
    exact, route = paths({e: Q(1) if min(e) < 2 else Q(5, 4) for e in CELL_SEAMS})
    cap = set(chart["region"])
    cases = []
    # Store outward arithmetic on all individual edge endpoints.
    bands = {}
    for t, panel in chart["chambers"].items():
        edges = [{}, {}]
        for key, record in panel["links"].items():
            e = tuple(map(int, key.split("-")))
            lb, ub = map(lambda v: Q(str(v)), record["distance_interval"])
            edges[0][e] = lb - Q(1, 10**8)
            edges[1][e] = ub + Q(1, 10**8)
        bands[t] = [paths(e)[0] for e in edges]
    for stations in itertools.combinations(range(12), 4):
        lo, hi = det_bracket(stations, exact, exact)
        assert lo == hi
        case = dict(
            stations=stations,
            gram=str(lo),
            inside=set(stations) <= cap,
            classification="negative" if lo < 0 else "positive" if lo > 0 else "flat",
        )
        if case["inside"]:
            case["measured_99"] = {
                t: bounds(det_bracket(stations, *lim)) for t, lim in bands.items()
            }
        cases.append(case)
    inside = [v for v in cases if v["inside"]]
    positive = [
        v
        for v in cases
        if v["classification"] == "positive" and v["stations"][:2] == (0, 1)
    ]
    witness = min(
        (v for v in inside if v["stations"][:2] == (0, 1)), key=lambda v: Q(v["gram"])
    )
    resolved = {t: sum(v["measured_99"][t][1] < 0 for v in inside) for t in bands}
    stats = dict(
        complete_cell=dict(Counter(v["classification"] for v in cases)),
        cap=dict(Counter(v["classification"] for v in inside)),
        cap_quartets=inside,
        negative_cap_determinants_resolved_at_99=resolved,
        cap_witness=witness,
        globally_positive_source_quartets=positive,
    )
    return stats, route, (witness["stations"], positive[0]["stations"])


def native_rate(edge):
    vec = law.port_vectors()[0].astype(float)
    vec /= np.linalg.norm(vec, axis=1)[:, None]
    r = law.seam_kraus((0, 1), math.sqrt(2))[0][:3, :3].real
    rates = []
    for a, b in ((0, 1), (1, 0)):
        for h in (1, 3, 5):

            def local(i):
                return (
                    np.r_[np.linalg.matrix_power(r, h)[:, (a, b)[i]], np.zeros(3)]
                    if i < 2
                    else np.r_[np.zeros(3), vec[i]]
                )

            left, right = [np.outer(local(i), local(i)) for i in edge]
            rate = (1 - law.probability(left, right)) / 2
            rates.append(rate)
    assert max(rates) - min(rates) < 1e-14
    return rates[0]


def one_route(rng, path, n):
    # Explicit individual link-open, origin-clock and return events.
    steps = path + path[-2::-1]
    edges = [tuple(sorted(e)) for e in zip(steps, steps[1:])]
    rates = np.array([native_rate(e) for e in edges])
    stage = np.zeros(n, int)
    ticks = np.zeros(n, int)
    visits = 0
    while True:
        active = np.flatnonzero(stage < len(edges))
        if not len(active):
            break
        clocks = rng.random(len(active)) < 0.5
        ticking = active[clocks]
        ticks[ticking] += rng.random(len(ticking)) < 0.5
        links = active[~clocks]
        stage[links] += rng.random(len(links)) < rates[stage[links]]
        visits += len(active)
    hist = np.bincount(ticks)
    theory = np.array([1.0])
    for p in rates:
        pmf = nbinom.pmf(np.arange(len(hist)), 1, p / (p + 0.5))
        theory = np.convolve(theory, pmf)[: len(hist)]
    gap = max(abs(np.cumsum(hist / n) - np.cumsum(theory)))
    limit = math.sqrt(math.log(2 * 12 / 0.01) / (2 * n))
    assert gap <= limit
    return dict(
        path=path,
        trials=n,
        individual_opportunities=visits,
        roundtrip_tick_histogram=hist.tolist(),
        observed_half_roundtrip=float(ticks.mean() / 2),
        expected=sum(0.5 / p for p in rates) / 2,
        cdf_distance=gap,
        simultaneous_99_dkw=limit,
    )


def exterior_check(data):
    branches = data["external_readers"]
    gains = branches["ordinary_calibrations"]
    decoded = {}
    for name in ("xy", "yx"):
        gain = sum(
            math.comb(4, h) / 16 * math.prod(v["yes"] / v["shots"] for v in row)
            for h, row in enumerate(gains[name])
        )
        rates = []
        for t in ("-0.125", "0.125"):
            counts = branches["sources"][t]["surveys"][name][
                "booking_rows_spin_columns"
            ]
            total = sum(map(sum, counts))
            rates.append(sum(row[3] for row in counts) / total)
        measured = -math.log(3) * (rates[1] - rates[0]) / (0.25 * gain)
        assert (
            abs(measured - branches["entropy_slopes"][name]["from_external_spin"])
            < 5.0e-9
        )
        decoded[name] = measured
    g = (1 + sp.sqrt(5)) / 2
    assert sp.simplify((1 + g**4) / (3 * (1 + g**2) ** 2) - sp.Rational(1, 5)) == 0
    assert sp.simplify(g**2 / (3 * (1 + g**2) ** 2) - sp.Rational(1, 15)) == 0
    return dict(
        terminal_slopes=decoded,
        icosahedral_fourth_moments=["1/5", "1/15"],
        unpolarized_joint_mark="1/10",
    )


def fine_record(data):
    parent = (HERE.parent / "heralded-balance.json").read_bytes()
    assert hashlib.sha256(parent).hexdigest() == data["incident_source_sha256"]
    enrolled = json.loads(parent)
    measured = {}
    for t, bank in zip(enrolled["perturbations"], enrolled["direct"]):
        fine = np.array(bank["terminal_detections_by_word"]).sum(axis=0)
        assert fine.trace() == 0
        p = fine[fine > 0] / fine.sum()
        entropy = -np.dot(p, np.log(p))
        reference = math.log(3) - sum(q * math.log(q) for q in (0.5 - t, 0.5 + t))
        measured[str(t)] = dict(
            conditional_fine_entropy=entropy, exact=reference, counts=fine.tolist()
        )
        coarse = np.array(bank["coarse_counts"]).ravel()
        values = coarse / coarse.sum()
        actual = np.array([1 / 6 - t / 3, 1 / 6 + t / 3, 1 / 6 + t / 3, 1 / 2 - t / 3])
        equilibrium = np.array([1 / 6, 1 / 6, 1 / 6, 1 / 2])
        # Include all four cells on each of three preparations in the 99% family.
        eps = math.sqrt(math.log(2 * 12 / 0.01) / (2 * coarse.sum()))
        entropy_lo = entropy_hi = 0.0
        for value in values:
            lo, hi = value - eps, value + eps
            assert 0 < lo < hi < 1
            f = [-lo * math.log(lo), -hi * math.log(hi)]
            entropy_lo += min(f)
            entropy_hi += 1 / math.e if lo <= 1 / math.e <= hi else max(f)
        measured[str(t)].update(
            coarse_entropy=-values @ np.log(values),
            coarse_entropy_99=[entropy_lo, entropy_hi],
            coarse_exact=-actual @ np.log(actual),
            exact_ceiling_gap=actual @ np.log(actual / equilibrium),
        )
    assert measured["0.125"]["exact"] == measured["-0.125"]["exact"]
    hi, lo = measured["0.125"], measured["-0.125"]
    measured["finite_coarse_entropy_contrast"] = dict(
        exact=hi["coarse_exact"] - lo["coarse_exact"],
        estimate=hi["coarse_entropy"] - lo["coarse_entropy"],
        simultaneous_99=[
            hi["coarse_entropy_99"][0] - lo["coarse_entropy_99"][1],
            hi["coarse_entropy_99"][1] - lo["coarse_entropy_99"][0],
        ],
    )
    assert measured["finite_coarse_entropy_contrast"]["simultaneous_99"][0] > 0
    return measured


def run():
    raw = (HERE / "receipts.json").read_bytes()
    data = json.loads(raw)
    survey, routes, selected = volume_survey(data)
    rng = np.random.default_rng(260421)
    timings = {}
    for q in selected:
        for a, b in itertools.combinations(q, 2):
            key = f"{a}-{b}"
            if key not in timings:
                timings[key] = one_route(rng, routes[a][b], 16384)
    return dict(
        receipts_sha256=hashlib.sha256(raw).hexdigest(),
        angular_check=exterior_check(data),
        complete_label_readers=fine_record(data),
        gram_survey=survey,
        independent_packet_routes=timings,
        route_seed=260421,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    output = json.loads(json.dumps(run(), default=float, allow_nan=False))
    path = HERE / "audit.json"
    if args.write:
        path.write_text(json.dumps(output, indent=2) + "\n")
    elif json.loads(path.read_text()) != output:
        raise ValueError("Audit differs from the recorded result")
    print("Independent optical, volume and packet audit verified.")
