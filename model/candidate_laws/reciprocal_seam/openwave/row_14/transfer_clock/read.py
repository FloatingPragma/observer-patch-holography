"""One free field record between two possible transfers of the same nine."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import sys

import networkx as nx

from ..camera_release import measure as cam
from .gate import apply, calibration, check, compare, fields, path_word, reference

HERE = Path(__file__).resolve().parent
BASIS = HERE.parent / "camera_release/record.json"
PIN = "65cb23cf38f6c7ad50a497b4b84a5dc16a1652e1a1bb845441c299422909d375"
M = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
FAR = 48006090
NEAR = 47957851


def make(tree, sites, p, slots, j):
    """The route is a reversible function of the four weak positions and exceptional pair."""
    weak = [sites[3 * k + x] for k, x in enumerate(slots)]
    others = [u for k, u in enumerate(weak) if k != j]
    route = []
    for a, b in zip((p, weak[j]), others, strict=True):
        route += path_word(nx.shortest_path(tree, a, b))
    labels = dict.fromkeys(tree, 1)
    labels[p] = 4
    for k, u in enumerate(weak):
        labels[u] = 4 if k == j else 5
    return labels, route


def bank(tree, sites, p, tilt=None, correction=None):
    check(nx.is_tree(tree) and tree.degree(p) == 1, "chosen tree")
    bins = Counter()
    words = []
    weight = total = base = final = F()
    low = 10**6
    seen = set()
    for slots in product(range(3), repeat=3):
        for j in range(3):
            labels, route = make(tree, sites, p, slots, j)
            x = fields(tree, labels)
            out, d = apply(labels, x, route)
            check(
                all(out[u] == (9 - k if k in (4, 5) else k) for u, k in labels.items()),
                "complement",
            )
            seen.add(tuple(out[u] for u in sites))
            y = fields(tree, out)
            check(all(y[e] == x[e] + d.get(e, 0) for e in x), "whole charged word")
            value = compare(x, d, tilt)
            back = compare(y, {e: -a for e, a in d.items()}, tilt)
            check(
                back.phase == -value.phase and back.square == value.square,
                "reverse clock",
            )
            signal = value.phase + sum(
                (correction or {}).get(e, 0) * a for e, a in d.items()
            )
            cost = -6 * signal
            prob = F([1, 4, 1][j], 162)
            weight += prob
            total += prob * cost
            base += prob * sum(a * a for a in x.values()) / 18
            final += prob * sum(a * a for a in y.values()) / 18
            low = min(low, value.visibility_ppm_lower)
            bins[signal] += prob
            words.append([str(value.phase), value.square, len(route)])
    check(weight == 1 and len(seen) == 81 and total == final - base, "contrasts")
    return dict(
        mean_P_minus_N=str(total),
        N=str(base),
        P=str(final),
        minimum_visibility_ppm=low,
        phase_probabilities=[[str(k), str(w)] for k, w in sorted(bins.items())],
        words=words,
    )


def check_labels(tree, sites, probe):
    """Track the full permutation, so coincident charges cannot hide a colour exchange."""
    pairs = cam.camera.singlet(((0, 1), (2, 3), (4, 5)))
    count = 0
    for slots in product(range(3), repeat=3):
        for j in range(3):
            labels, route = make(tree, sites, probe, slots, j)
            perm = {u: u for u in tree}
            for a, b in route:
                perm[a], perm[b] = perm[b], perm[a]
            colours = [u for u in sites if labels[u] == 1]
            check(
                len(colours) == 6 and all(perm[u] == u for u in colours), "fixed colour"
            )
            for row, sign in pairs.items():
                v = dict(zip(colours, row, strict=True))
                check(pairs[tuple(v[perm[u]] for u in colours)] == sign, "colour sign")
                count += 1
    check(count == 3888, "colour multiplicity")
    return count


def pair(graph, sites, orig, second, banks):
    route = nx.shortest_path(graph.subgraph(sites + [orig, second]), second, orig)
    held, _, reference_clock = reference(graph, route, 5)
    r = -6 * reference_clock.phase
    check(r == F(len(route) - 1, 2), "track time")
    changes = [F(banks[p]["mean_P_minus_N"]) for p in (orig, second)]
    # The shortest path lies on the two specified trees in both layouts.
    tree = graph.subgraph(sites + [orig, second])
    check(nx.is_tree(tree), "two probes")
    # Move the neutral upper to the new probe on the very same N preparation.
    # There is no change to any electric reading or any of the nine labels.
    for slots in product(range(3), repeat=3):
        for j in range(3):
            start, _ = make(tree.subgraph(sites + [orig]), sites, orig, slots, j)
            start[second] = 0
            x = fields(tree, start)
            end, d = apply(start, x, path_word(route))
            check(
                end[orig] == 0
                and end[second] == 4
                and not d
                and all(end[u] == start[u] for u in sites),
                "upper relocation",
            )
    readings = []
    for u in sites:
        total = sum(nx.shortest_path_length(tree, u, p) for p in [orig, second])
        readings.append((F(total, 2) - sum(changes)) / 2)
    bound = (r - sum(changes)) / 2
    check(min(readings) == bound, "point bound")
    return dict(
        path=route,
        balanced_at=held,
        visibility_ppm=reference_clock.visibility_ppm_lower,
        phase=str(reference_clock.phase),
        track_work=str(r),
        balanced_excess=str(bound),
        by_anchor=list(map(str, readings)),
    )


def port_prediction(graph, case, second):
    """Use the nine signed cut means. There is no phase or work input here."""
    sites = case["sites"]
    p = case["probe"]
    tree = graph.subgraph(sites + [p, second])
    means = list(map(F, case["P"]["mean_e"]))
    check(sum(means) == 1 and min(means) >= 0, "positive weights")
    lengths = [
        [nx.shortest_path_length(tree, u, t) for t in (p, second)] for u in sites
    ]
    prediction = sum(x * (b - a) / 2 for x, (a, b) in zip(means, lengths, strict=True))
    return dict(
        lengths=lengths,
        positive_weights=list(map(str, means)),
        predicted_shift=str(prediction),
    )


def obstruction(panels):
    """A body-only gap plus one exit offset per port must have mixed difference zero."""
    check(panels[0]["probes"] == panels[1]["probes"], "same external addresses")
    for label in ["far", "near"]:
        for k in ["path", "balanced_at", "phase", "track_work"]:
            check(panels[0][label][k] == panels[1][label][k], "same reference")
    costs = [[F(b["mean_P_minus_N"]) for b in r["banks"].values()] for r in panels]
    check(all(a == c for a, b, c in costs), "held control")
    mixed = (costs[1][1] - costs[1][0]) - (costs[0][1] - costs[0][0])
    e = mixed / 4
    gaps = [costs[0][0] - e, costs[1][0] + e]
    ports = [F(), costs[0][1] - costs[0][0] + 2 * e, F()]
    errors = [
        [x - y - z for x, z in zip(row, ports, strict=True)]
        for row, y in zip(costs, gaps, strict=True)
    ]
    check(e > 0 and set(sum(errors, [])) == {-e, e}, "sharp minimax")
    return dict(
        mixed=str(mixed),
        max_error_floor=str(e),
        fitted_gaps=list(map(str, gaps)),
        fitted_exit_offsets=list(map(str, ports)),
        attained_errors=[list(map(str, row)) for row in errors],
    )


def run():
    check(sha256(BASIS.read_bytes()).hexdigest() == PIN, "camera receipt")
    data = json.loads(BASIS.read_bytes())
    check(
        data["manifest_sha256"] == M
        and data["release"] == "20261203-electric-seams-v1"
        and data["run"] == "level202-r7904",
        "release",
    )
    chart = cam.camera.load_camera()
    graph = cam.inventory(chart)
    panels = []
    for w in data["layouts"]:
        sites = w["sites"]
        orig = w["probe"]
        check(
            w["offsets"] == [chart[t].key for t in sites + [orig]], "camera addresses"
        )
        check(w["selected_probability_per_probe"] == "1/3456", "herald")
        probes = [orig, FAR, NEAR]
        g = graph.subgraph(sites + probes)
        check(nx.is_tree(g), "tree")
        edges = sorted(tuple(sorted(e)) for e in g.edges)
        beta, tests = calibration(graph, edges)
        banks = {}
        for p in probes:
            tree = graph.subgraph(sites + [p])
            banks[p] = bank(tree, sites, p, correction=beta)
            banks[p]["resolved"] = check_labels(tree, sites, p)
            check(banks[p]["N"] == w["N"]["work"], "same neutral")
        check(banks[orig]["P"] == w["P"]["work"], "same positive")
        far = pair(graph, sites, orig, FAR, banks)
        near = pair(graph, sites, orig, NEAR, banks)
        check(
            F(far["balanced_excess"]) > 0 > F(near["balanced_excess"]),
            "reference check",
        )
        predictions = {}
        for q in [FAR, NEAR]:
            pred = port_prediction(graph, w, q)
            diff = F(banks[q]["mean_P_minus_N"]) - F(banks[orig]["mean_P_minus_N"])
            check(diff == F(pred["predicted_shift"]), "held port contrast")
            predictions[str(q)] = pred
        panels.append(
            dict(
                sites=sites,
                probes=[[t, chart[t].key] for t in probes],
                calibration=tests,
                from_cuts=predictions,
                banks={str(k): v for k, v in banks.items()},
                far=far,
                near=near,
            )
        )
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=M,
        camera_record_sha256=PIN,
        layouts=panels,
        shared_exit_fit=obstruction(panels),
    )


if __name__ == "__main__":
    result = run()
    target = HERE / "clock.json"
    blob = json.dumps(result, indent=1) + "\n"
    if "--create" in sys.argv:
        with target.open("x") as f:
            f.write(blob)
    check(target.read_text() == blob, "receipt")
    for v in result["layouts"]:
        print(
            [b["mean_P_minus_N"] for b in v["banks"].values()],
            v["far"]["balanced_excess"],
            v["near"]["balanced_excess"],
        )
