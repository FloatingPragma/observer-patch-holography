"""Standalone offline source, all-pair geometry and held-clock reduction.

Requires Python, NumPy and SciPy only. Copy this file with portable_inputs.json
and results.json; it imports no OPH repository modules. Native source preparation
is a declared finite table input, independently re-reduced below. The repository
measure.py supplies the separate full native regeneration.
"""

import argparse
from fractions import Fraction as F
import hashlib
import json
from math import isclose, log, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def close(a, b, tolerance=2e-10):
    if isinstance(a, (list, tuple)):
        assert len(a) == len(b)
        for x, y in zip(a, b, strict=True):
            close(x, y, tolerance)
    else:
        assert isclose(float(a), float(b), rel_tol=1e-12, abs_tol=tolerance), (a, b)


def native_sources(data):
    words = data["source_words"]
    cells = data["returned_joint_head_cells"]
    partial = set(data["partial_head_labels"])
    assert len(words) == len(cells) == 448 and partial == {2, 4, 7, 9}
    gate = data["native_relay_tickets"]
    for orientation in (0, 1):
        for target in range(3):
            scores = [
                gate[orientation][m][0][target]
                if orientation == 0
                else gate[orientation][m][target][0]
                for m in range(11)
            ]
            assert scores[0] == 32
            assert sum(scores[m] for m in partial) == 32 * (1 + int(target == 1))
            assert all(scores[m] == 0 for m in range(11) if m not in {0, *partial})
    statistics, heads = {}, {}
    for name in ("original", "source"):
        weights = list(map(F, data["source_priors"][name]))
        assert len(weights) == len(words) and sum(weights) == 1 and min(weights) >= 0
        moments = [F(0)] * 4
        table = [F(0)] * 4
        for word, cell, weight in zip(words, cells, weights, strict=True):
            assert len(word) == 7 and sum(word[:4]) == 4
            assert all(m not in {0, *partial} for m in word[4:6])
            singles = sum(v == 1 for v in word[:4])
            flag = int(word[-1] in partial)
            if flag:
                assert singles >= 2
            for i, observable in enumerate(
                (int(word[-1] == 0), flag, singles, flag * singles)
            ):
                moments[i] += weight * observable
            table[cell] += weight
        assert moments == list(map(F, data["native_source_moments"][name]))
        statistics[name] = moments
        heads[name] = table
    assert heads["original"] == list(map(F, data["two_head_reference"][0]))
    assert heads["source"] == list(map(F, data["two_head_reference"][1]))
    t, u = heads["original"], heads["source"]
    left = [t[0] + t[1], t[2] + t[3]]
    right = [t[0] + t[2], t[1] + t[3]]
    assert u == [a * b for a in left for b in right]
    volume, chains = data["stations"], len(data["communicating_contacts"])

    def chance(profile, ordinary, addition):
        a, b, n, c = statistics[profile]
        return (
            a
            + b / 4
            + (c + b * ((chains - 1) * n + ordinary + addition)) / (4 * volume)
        )

    p, q = chance("original", 0, 0), chance("source", 0, 0)
    equivalent = 4 * volume * (q - p) / statistics["original"][1]
    assert equivalent == F(data["ordinary_equivalent_singles"])
    rates = {
        (d, name): chance(
            "source" if name == "repaired" else "original",
            equivalent if name == "ordinary_match" else 0,
            d,
        )
        for d in data["additions"]
        for name in ("unloaded", "repaired", "ordinary_match")
    }
    assert rates[0, "repaired"] == rates[0, "ordinary_match"]
    assert all(0 < p <= F(1, 2) for p in rates.values())
    return statistics, heads, rates


def graph_inputs(data):
    n = data["stations"]
    assert n == 960
    native = {tuple(sorted(edge)) for edge in data["native_edges"]}
    marks = {tuple(sorted(edge)) for edge in data["written_seams"]}
    paid = [tuple(edge) for edge in data["communicating_contacts"]]
    assert len(marks) == 24 and len(paid) == 8 and set(paid) <= marks <= native
    edges = sorted(native - marks)
    a, b = np.array(edges).T
    blank = csr_matrix(
        (np.ones(2 * len(edges), dtype=np.int64), (np.r_[a, b], np.r_[b, a])),
        shape=(n, n),
    )
    neighbors = [[] for _ in range(n)]
    blank_neighbors = [[] for _ in range(n)]
    for x, y in native:
        neighbors[x].append(y)
        neighbors[y].append(x)
    for x, y in edges:
        blank_neighbors[x].append(y)
        blank_neighbors[y].append(x)
    for rows in (neighbors, blank_neighbors):
        for row in rows:
            row.sort()
    base = dijkstra(blank, directed=False, unweighted=True)
    assert np.isfinite(base).all() and np.array_equal(base, base.astype(np.int16))
    base = base.astype(np.int16)
    endpoints = sorted({v for edge in marks for v in edge})
    assert len(endpoints) == 48
    clearance = base[endpoints].min(axis=0)
    exterior = np.flatnonzero(clearance >= 2)
    i, j = np.triu_indices(len(exterior), 1)
    return (
        blank,
        edges,
        paid,
        neighbors,
        blank_neighbors,
        base,
        clearance,
        exterior,
        exterior[i],
        exterior[j],
    )


def matrix_certificate(blank, edges, paid, cost, certificate):
    scale, price = certificate["scale"], certificate["paid_integer"]
    diameter = certificate["blank_hop_domain"][1]
    assert certificate["blank_hop_domain"] == [0, diameter]
    assert certificate["paid_edge_use_domain"] == [0, 8]
    assert price == round(cost * scale)
    candidates = sorted(
        (F(k) + m * cost, k * scale + m * price, k, m)
        for k in range(diameter + 1)
        for m in range(9)
    )
    for (x, a, *_), (y, b, *_) in zip(candidates[:-1], candidates[1:], strict=True):
        assert (x == y and a == b) or (x < y and a < b)
    lookup = {code: (k, m) for _, code, k, m in candidates}
    assert max(lookup) == certificate["maximum_candidate_integer"] < 2**52
    assert len(lookup) == certificate["candidate_lengths"]
    net = (blank * scale).tolil()
    for a, b in paid:
        net[a, b] = net[b, a] = price
    raw = dijkstra(net.tocsr(), directed=False)
    assert np.array_equal(raw, raw.astype(np.int64))
    values = raw.astype(np.int64)
    # Independent Bellman certificate: every nonsource vertex has a tight
    # predecessor and satisfies every edge inequality. Positive costs make
    # the tight chain terminate at the source, certifying the true minimum.
    adjacency = [[] for _ in range(len(values))]
    for a, b in edges:
        adjacency[a].append((b, scale))
        adjacency[b].append((a, scale))
    for a, b in paid:
        adjacency[a].append((b, price))
        adjacency[b].append((a, price))
    assert np.all(np.diag(values) == 0)
    for v, row in enumerate(adjacency):
        best = np.minimum.reduce([values[:, u] + w for u, w in row])
        mask = np.arange(len(values)) != v
        assert np.array_equal(best[mask], values[mask, v])
    codes = np.array(sorted(lookup), dtype=np.int64)
    rank = np.searchsorted(codes, values)
    assert np.array_equal(codes[rank], values)
    decode = np.array([lookup[int(v)] for v in codes], dtype=np.int16)
    return decode[rank, 0], decode[rank, 1]


def observable(k, m, U, V, neighbors):
    # Independent form: retain the three cross-range moments and degree;
    # do not reuse the repository's pre-subtracted five-column signature.
    out = np.zeros((len(U), 6), dtype=np.int32)
    for start, other in ((U, V), (V, U)):
        for slot in range(6):
            present = np.array([len(neighbors[int(u)]) > slot for u in start])
            dest = np.array([neighbors[int(u)][slot] for u in start[present]])
            x = k[other[present], dest].astype(np.int32)
            y = m[other[present], dest].astype(np.int32)
            out[present, 0] += x * x
            out[present, 1] += 2 * x * y
            out[present, 2] += y * y
    out[:, 3], out[:, 4] = k[U, V], m[U, V]
    out[:, 5] = np.array(
        [
            len(neighbors[int(u)]) + len(neighbors[int(v)])
            for u, v in zip(U, V, strict=True)
        ]
    )
    return out


def value(row, cost):
    a, b, c, x, y, degree = map(int, row)
    return (F(a) + b * cost + c * cost * cost - degree) / (
        F(x) + y * cost
    ) ** 2 - degree


def mean_check(expected, changes, weights):
    denominator = expected["grid_denominator"]
    lower = upper = 0
    count = int(weights.sum())
    for v, n in zip(changes, weights, strict=True):
        floor, rem = divmod(v.numerator * denominator, v.denominator)
        lower += int(n) * floor
        upper += int(n) * (floor + int(rem != 0))
    assert (str(lower), str(upper), count) == (
        expected["floor_weighted_sum"],
        expected["ceiling_weighted_sum"],
        expected["pairs"],
    )
    assert F(lower, count * denominator) == F(expected["exact_lower"])
    assert F(upper, count * denominator) == F(expected["exact_upper"])
    assert expected["outward_interval"] == [
        float(np.nextafter(float(F(lower, count * denominator)), -np.inf)),
        float(np.nextafter(float(F(upper, count * denominator)), np.inf)),
    ]


def census(data, receipt, graph, rates):
    blank, edges, paid, neighbors, _, base, clear, exterior, U, V = graph
    assert (
        exterior.tolist() == receipt["exterior_stations"]
        and len(U) == receipt["exterior_pairs"]
    )
    assert int(base.max()) == receipt["blank_diameter"]
    models = {}
    for rate in sorted(set(rates.values())):
        cost = 1 / rate
        k, m = matrix_certificate(
            blank, edges, paid, cost, receipt["exact_order_certificates"][str(cost)]
        )
        models[rate] = observable(k, m, U, V, neighbors)
    cheap = blank.astype(float).tolil()
    for a, b in paid:
        cheap[a, b] = cheap[b, a] = 2
    low = dijkstra(cheap.tocsr(), directed=False).astype(np.int16)
    blind = low == base
    quiet = blind[U, V].copy()
    for start, other in ((U, V), (V, U)):
        for slot in range(6):
            present = np.array([len(neighbors[int(u)]) > slot for u in start])
            dest = np.array([neighbors[int(u)][slot] for u in start[present]])
            quiet[present] &= blind[other[present], dest]
    controls = receipt["universal_invisibility"]
    assert (
        int(np.sum(np.triu(blind, 1)))
        == controls["all_unordered_station_distance_pairs"]
    )
    assert int(blind[U, V].sum()) == controls["exterior_distance_pairs"]
    assert int(quiet.sum()) == controls["exterior_release_pairs"]
    pair_clear = np.minimum(clear[U], clear[V])
    for report in receipt["reports"]:
        d, left, right = report["dose"], report["left"], report["right"]
        p, q = rates[d, left], rates[d, right]
        assert p == F(report["left_probability"]) and q == F(
            report["right_probability"]
        )
        grouped, inverse, weights = np.unique(
            np.c_[models[p], models[q]], axis=0, return_inverse=True, return_counts=True
        )
        changes = [value(row[:6], 1 / p) - value(row[6:], 1 / q) for row in grouped]
        sign_group = np.array([int(x > 0) - int(x < 0) for x in changes], dtype=np.int8)
        common_group = np.array(
            [
                F(int(row[3])) + int(row[4]) / p == F(int(row[9])) + int(row[10]) / q
                for row in grouped
            ]
        )
        signs, common = sign_group[inverse], common_group[inverse]
        for key, sign in (("inward", -1), ("outward", 1), ("silent", 0)):
            assert int(np.sum(signs == sign)) == report["release"][key]
        assert np.all(signs[quiet] == 0)
        assert int((~common).sum()) == report["distance_changed_pairs"]
        for tag, mask in (
            ("all_exterior_pairs", np.ones(len(U), bool)),
            ("common_initial_chord", common),
            ("not_universally_blind", ~quiet),
        ):
            expected = report["cohorts"][tag]
            assert [
                int(mask.sum()),
                int(np.sum(mask & (signs < 0))),
                int(np.sum(mask & (signs > 0))),
                int(np.sum(mask & (signs == 0))),
            ] == [expected[k] for k in ("pairs", "inward", "outward", "silent")]
            mean_check(
                expected["uniform_pair_signed_mean"],
                changes,
                np.bincount(inverse[mask], minlength=len(changes)),
            )
        for c, expected in report["preexisting_minimum_clearance_bins"].items():
            mask = pair_clear == int(c)
            assert [
                int(mask.sum()),
                int(np.sum(mask & (signs < 0))),
                int(np.sum(mask & (signs > 0))),
                int(np.sum(mask & (signs == 0))),
            ] == [expected[k] for k in ("pairs", "inward", "outward", "silent")]
            mean_check(
                expected["uniform_pair_signed_mean"],
                changes,
                np.bincount(inverse[mask], minlength=len(changes)),
            )
        for example in report["examples"].values():
            i = example["pair_index"]
            assert example["pair"] == [int(U[i]), int(V[i])]
            assert F(example["exact_change"]) == changes[inverse[i]]
            assert example["common_initial_chord"] == bool(common[i])
            assert example["clearance"] == int(min(clear[U[i]], clear[V[i]]))
    return models


def local_rates(data, name, dose, statistics, heads):
    bank = data["local_banks"]
    n = bank["local_shots"]
    family = bank["local_comparisons"]
    error = (
        sqrt(log(2 * family / data["protocol"]["local_risk"]) / (2 * n)) * (1 + 1e-12)
        + 1e-12
    )
    raw = bank["inputs"][name]
    for c in raw["four_head_counts"]:
        assert len(c) == 4 and sum(c) == n and min(c) >= 0
    assert all(0 <= c <= n for row in raw["pass_counts"] for c in row)
    assert all(0 <= c <= n for c in raw["target_partial"])
    lo, hi = bank["ordinary_challenge"]
    alpha = (dose - lo) / (hi - lo)
    rows = []
    for a, b in zip(*raw["pass_counts"], strict=True):
        center = ((1 - alpha) * a + alpha * b) / n
        e = (abs(1 - alpha) + abs(alpha)) * error + 1e-12
        rows.append([F(center - e), F(center + e)])
    result = {"two_dose": rows}
    if dose == 0:
        t, u = heads["original"], heads["source"]
        score = [-log(float(v)) for v in t]
        pivot = (max(score) + min(score)) / 2
        score = [s - pivot for s in score]
        gain = sum(float(y - x) * s for x, y, s in zip(t, u, score, strict=True))
        a, b = statistics["original"][:2]
        A, B = statistics["source"][:2]
        base, change = float(a + b / 4), float(A + B / 4 - a - b / 4)
        rows = []
        for counts, h in zip(
            raw["four_head_counts"], raw["target_partial"], strict=True
        ):
            charge = sum(
                (c / n - float(t0)) * s
                for c, t0, s in zip(counts, t, score, strict=True)
            )
            center = base + change * charge / gain + h / (4 * n)
            e = (
                abs(change) * error * sum(abs(s) for s in score) / gain
                + error / 4
                + 1e-12
            )
            rows.append([F(center - e), F(center + e)])
        result["joint_head_and_coincidence"] = rows
    return result


def release_band(bands):
    degree = len(bands) - 1
    numerators = [
        sum(x * x for x in side) - degree for side in zip(*bands[1:], strict=True)
    ]
    candidates = [n / (r * r) - degree for n in numerators for r in bands[0]]
    return min(candidates), max(candidates)


def complete_masks(start, end, base, paid):
    # Independent dictionary dynamic program, rather than copying the
    # repository's sixteen-endpoint array recursion.
    states = {(0, start): 0}
    result = {0: int(base[start, end])}
    for mask in range(256):
        positions = [(p, cost) for (m, p), cost in states.items() if m == mask]
        if positions:
            result[mask] = min(cost + int(base[p, end]) for p, cost in positions)
        for j, (a, b) in enumerate(paid):
            if mask >> j & 1:
                continue
            for x, y in ((a, b), (b, a)):
                candidate = min(
                    (cost + int(base[p, x]) for p, cost in positions), default=10000
                )
                key = (mask | (1 << j), y)
                if candidate < states.get(key, 10000):
                    states[key] = candidate
    return {
        mask: cost
        for mask, cost in result.items()
        if cost + 2 * mask.bit_count() <= base[start, end]
    }


def verify_clocks(data, receipt, graph, rates, statistics, heads):
    _, edges, paid, _, _, base, *_ = graph
    blank_set = set(edges)
    paid_index = {tuple(sorted(e)): i for i, e in enumerate(paid)}
    test = receipt["independent_clock_test"]
    n = test["completed_messages_per_candidate"]
    total_legs = test["total_paid_legs"]
    cap = data["protocol"]["stopping_time_applicability_cap_multiplier"] * n
    risk = data["protocol"]["exterior_clock_risk"]
    count_legs = 0
    assert (
        test["joint_local_and_clock_confidence_at_least"]
        == 1 - risk - data["protocol"]["local_risk"]
    )
    for witness in test["witnesses"]:
        links = witness["complete_candidate_stars"]
        for link in links:
            expected = complete_masks(link["start"], link["end"], base, paid)
            observed = {}
            for option in link["routes"]:
                mask = sum(1 << i for i in option["mask"])
                observed[mask] = option["blank"]
                walk = option["walk"]
                assert walk[0] == link["start"] and walk[-1] == link["end"]
                blank = 0
                traversed = []
                for a, b in zip(walk[:-1], walk[1:], strict=True):
                    edge = tuple(sorted((a, b)))
                    if edge in blank_set:
                        blank += 1
                    else:
                        traversed.append(paid_index[edge])
                assert blank == option["blank"] and sorted(traversed) == option["mask"]
            assert observed == expected
        predicted = {}
        measured = {}
        for name in (witness["left"], witness["right"]):
            banks = witness["receivers"][name]
            ranges = []
            exact = []
            for link, timing in zip(links, banks["routes"], strict=True):
                assert (link["start"], link["end"]) == (timing["start"], timing["end"])
                candidates = []
                truth = []
                for option, record in zip(
                    link["routes"], timing["routes"], strict=True
                ):
                    assert (
                        option["mask"] == record["mask"]
                        and option["blank"] == record["blank_hops"]
                    )
                    low = high = float(option["blank"])
                    ticks = n * option["blank"]
                    assert record["blank_clock_ticks"] == ticks
                    assert [v["contact"] for v in record["paid_legs"]] == option["mask"]
                    for leg in record["paid_legs"]:
                        count_legs += 1
                        assert leg["successes"] == n and leg["failures"] >= 0
                        trials = n + leg["failures"]
                        ticks += trials
                        assert (
                            trials == leg["clock_ticks"] <= cap
                            and not leg["applicability_cap_exceeded"]
                        )
                        p = n / trials
                        e = (
                            sqrt(log(2 * total_legs * cap / risk) / (2 * trials))
                            * (1 + 1e-12)
                            + 1e-13
                        )
                        close(e, leg["rate_radius"])
                        low += 1 / (p + e)
                        high += 1 / (p - e)
                    assert ticks == record["total_end_to_end_ticks"]
                    candidates.append((low, high))
                    truth.append(
                        F(option["blank"])
                        + len(option["mask"]) / rates[witness["dose"], name]
                    )
                ranges.append(
                    (min(x[0] for x in candidates), min(x[1] for x in candidates))
                )
                exact.append(min(truth))
            band = release_band(ranges)
            reduced = [float(band[0]) - 1e-9, float(band[1]) + 1e-9]
            close(reduced, banks["release_interval"])
            truth = release_band([(x, x) for x in exact])[0]
            assert truth == F(banks["exact_release"])
            measured[name] = reduced
            predicted[name] = {}
            for tag, ps in local_rates(
                data, name, witness["dose"], statistics, heads
            ).items():
                rr = []
                for link in links:
                    rr.append(
                        (
                            min(
                                F(o["blank"]) + sum(1 / ps[i][1] for i in o["mask"])
                                for o in link["routes"]
                            ),
                            min(
                                F(o["blank"]) + sum(1 / ps[i][0] for i in o["mask"])
                                for o in link["routes"]
                            ),
                        )
                    )
                interval = release_band(rr)
                assert interval[0] <= truth <= interval[1]
                predicted[name][tag] = [float(interval[0]), float(interval[1])]
                close(predicted[name][tag], witness["local_forecasts"][name][tag])
                assert max(float(interval[0]), reduced[0]) <= min(
                    float(interval[1]), reduced[1]
                )
        left, right = witness["left"], witness["right"]
        change = [
            measured[left][0] - measured[right][1],
            measured[left][1] - measured[right][0],
        ]
        close(change, witness["measured_change_interval"])
        exact_change = F(witness["receivers"][left]["exact_release"]) - F(
            witness["receivers"][right]["exact_release"]
        )
        assert exact_change == F(witness["exact_change"])
        assert change[0] <= exact_change <= change[1]
        assert witness["measured_nonzero"] == (change[0] > 0 or change[1] < 0)
        for tag in predicted[left]:
            close(
                [
                    predicted[left][tag][0] - predicted[right][tag][1],
                    predicted[left][tag][1] - predicted[right][tag][0],
                ],
                witness["local_change_predictions"][tag],
            )
        disabled = witness["paid_disabled_control"]
        clock_lengths = [F(int(base[x["start"], x["end"]])) for x in links]
        assert release_band([(x, x) for x in clock_lengths])[0] == F(
            disabled["exact_release"]
        )
        assert list(map(str, clock_lengths)) == disabled["blank_lengths"]
        assert [int(x) * n for x in clock_lengths] == disabled[
            "end_to_end_ticks_for_N_messages"
        ]
        assert F(witness["receivers"][left]["exact_release"]) - F(
            disabled["exact_release"]
        ) == F(disabled["active_left_minus_paid_disabled"])
        assert F(witness["receivers"][right]["exact_release"]) - F(
            disabled["exact_release"]
        ) == F(disabled["active_right_minus_paid_disabled"])
        assert (
            disabled["source_change_when_paid_disabled"]
            == disabled["ordinary_change_when_paid_disabled"]
            == 0
        )
    assert count_legs == total_legs


def main():
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, default=here / "portable_inputs.json")
    parser.add_argument("--receipt", type=Path, default=here / "results.json")
    args = parser.parse_args()
    raw = args.inputs.read_bytes()
    data = json.loads(raw)
    receipt = json.loads(args.receipt.read_text())
    assert hashlib.sha256(raw).hexdigest() == receipt["portable_inputs_sha256"]
    statistics, heads, rates = native_sources(data)
    graph = graph_inputs(data)
    census(data, receipt, graph, rates)
    verify_clocks(data, receipt, graph, rates, statistics, heads)
    means = [
        dict(
            dose=r["dose"],
            left=r["left"],
            right=r["right"],
            signed_mean=r["cohorts"]["all_exterior_pairs"]["uniform_pair_signed_mean"][
                "outward_interval"
            ],
        )
        for r in receipt["reports"]
        if (r["dose"], r["left"], r["right"])
        in ((0, "repaired", "unloaded"), (480, "repaired", "ordinary_match"))
    ]
    print(
        json.dumps(
            dict(
                verified=True,
                stations=data["stations"],
                exterior_stations=len(graph[-3]),
                exterior_pairs=receipt["exterior_pairs"],
                signed_means=means,
                held_clock_witnesses=len(
                    receipt["independent_clock_test"]["witnesses"]
                ),
                native_regeneration_scope="Offline reduction of declared raw native source/gate tables and observer counts; repository measure.py independently regenerates those native inputs.",
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
