"""Independently reduce the six-level degree census and the two genuine three-outlet experiments."""

from collections import Counter
import hashlib
import json
import math
import struct
from zipfile import ZipFile


def refine(directory, antipodes, need):
    survey = json.loads((directory / "refinement-counts.json").read_bytes())
    need(
        survey["design_sha256"]
        == hashlib.sha256((directory / "REFINEMENT.md").read_bytes()).hexdigest(),
        "deep gate design",
    )
    result = {}
    by_labels = {}
    for entry in survey["files"].values():
        level = entry["level"]
        degrees = Counter()
        for key, n in entry["triples"]:
            cells = [(key >> (8 * i)) & 255 for i in range(3)]
            need(
                len({x & 15 for x in cells}) == 3
                and all(0 <= x >> 4 < 12 and 0 <= x & 15 < 12 for x in cells),
                "actual gateway triple",
            )
            degrees[sum(antipodes[x & 15] != x >> 4 for x in cells)] += n
        n = sum(degrees.values())
        need(
            n == 20 * 4**level and 3 * n == entry["actual_bytes"],
            "all deep cells enrolled",
        )
        result[str(level)] = {
            "cells": n,
            "degree_0_to_3": [degrees[j] for j in range(4)],
            "sha256": entry["archive_sha256"],
            "distinct_ordered_port_triples": len(entry["triples"]),
        }
        if level == 12:
            by_labels = {
                key: n
                for key, n in entry["triples"]
                if all(
                    antipodes[(key >> (8 * i)) & 15] != (key >> (8 * i + 4)) & 15
                    for i in range(3)
                )
            }
    need(
        set(result) == {"0", "1", "2", "6", "12", "13"}
        and sum(by_labels.values()) == 2,
        "registered natural junction population",
    )
    return result, by_labels


def check_room(room, anti, need):
    ids = room["members"]
    adj = {u: set() for u in ids}
    valid = set()
    hub = room["center"]
    inc = room["complete_incidence"]
    spokes = [ids[k] for k in room["spokes"]]
    for u in ids:
        for p, q, v, back, side in inc[str(u)]:
            if anti[p] == q:
                continue
            need(
                v in adj and inc[str(v)][back] == [q, p, u, side, back],
                "full reciprocal source-bearing component",
            )
            adj[u].add(v)
            if u < v:
                valid.add((12 * ids.index(u) + p, 12 * ids.index(v) + q))
    need(
        valid == set(map(tuple, room["local_edges"]))
        and len(valid) == len(ids) - 1
        and len(adj[hub]) == 3,
        "all real material directions",
    )
    parts = []
    for v in spokes:
        found = {v}
        pending = [v]
        while pending:
            for k in adj[pending.pop()] - found - {hub}:
                found.add(k)
                pending.append(k)
        parts.append(found)
    need(
        set.union(*parts) == set(ids) - {hub} and sum(map(len, parts)) == len(ids) - 1,
        "separate receiving arms after removing center",
    )
    central = inc[str(hub)]
    pattern = sum((p + (q << 4)) << (8 * j) for p, q, _, _, j in central)
    return {
        "address": hub,
        "component_cells": len(ids),
        "component_edges": len(valid),
        "outgoing_cells": spokes,
        "arm_sizes_without_central_cell": list(map(len, parts)),
        "central_local_gateway_ports": [a[0] for a in central],
        "central_remote_gateway_ports": [a[1] for a in central],
    }, pattern


def reduce(directory, anti, need, interval, add, weights):
    tree, patterns = refine(directory, anti, need)
    with (
        ZipFile(directory / "junctions.zip") as z,
        ZipFile(directory / "junction-records.zip") as record,
    ):
        g = json.loads(z.read("survey.json"))
        receipt = json.loads(record.read("source.json"))
        need(
            receipt["design_sha256"]
            == g["design_sha256"]
            == hashlib.sha256((directory / "JUNCTIONS.md").read_bytes()).hexdigest()
            and tree["12"]["sha256"] == g["source_sha256"],
            "natural junction geometry and exposures",
        )
        measured = []
        found = Counter()
        groups = {}
        sources = {}
        probes = 0
        max_clock = 0.0
        scheduled = 0
        expected = {"source.json"}
        budget = math.log(2 * 30000 / 0.01)
        for ch, room in enumerate(g["rooms"]):
            details, p = check_room(room, anti, need)
            found[p] += 1
            measured.append(details)
            count = struct.unpack_from("<ii", z.read(f"board{ch}.bin"))[1]
            for d in range(3):
                for c in (0, 1):
                    for src in (1, 2) if c else range(6):
                        for r in (0, 1):
                            key = f"{ch}-{c}-{d}-{src}-{r}"
                            expected.add(key)
                            raw = record.read(key)
                            n = len(raw) // 7
                            need(
                                len(raw) % 7 == 0
                                and n == (1024 if c else (4096 if src < 4 else 2048)),
                                "junction receiver enrollment",
                            )
                            labels = Counter(raw[::7])
                            hands = [list(raw[j::7]) for j in (5, 6)]
                            for i, w in enumerate(weights[src]):
                                lo, hi = interval(labels[i], n, budget)
                                need(lo <= w <= hi, "natural junction mixture weights")
                            times = [raw[j::7] for j in (1, 2, 3, 4)]
                            hist = [Counter(b) for b in times]
                            need(
                                all(set(h) <= set(range(1, 34)) for h in hist)
                                and all(max(h) < 16 for h in hands),
                                "receiving apparatus outputs",
                            )
                            for site in (0, 1):
                                for b in range(4):
                                    cal = g["reference_gaps"][b // 2]
                                    f = (math.cos, math.sin)[b % 2]
                                    omega = cal["angle"]
                                    forecast = (
                                        sum(
                                            v * (1 + f(min(t, 32) * omega)) / 2
                                            for t, v in hist[site].items()
                                        )
                                        / n
                                    )
                                    observed = (
                                        sum((y >> b) & 1 for y in hands[site]) / n
                                    )
                                    gap = abs(observed - forecast)
                                    max_clock = max(max_clock, gap)
                                    error = max(
                                        omega - cal["joint_99"][0],
                                        cal["joint_99"][1] - omega,
                                    )
                                    need(
                                        gap <= math.sqrt(budget / (2 * n)) + 16 * error,
                                        "unconditional material clock forecast at true junction",
                                    )
                                    probes += 1
                            ob = {}
                            for t in (4, 8, 16, 32):
                                for s in range(4):
                                    k = sum(v for w, v in hist[s].items() if w <= t)
                                    ob[s, t] = (k / n, *interval(k, n, budget))
                                for j in (0, 2):
                                    ao = bo = 0
                                    for a, b in zip(times[j], times[j + 1]):
                                        ao += a <= t < b
                                        bo += b <= t < a
                                    ia, ib = (
                                        interval(ao, n, budget),
                                        interval(bo, n, budget),
                                    )
                                    ob[j + 4, t] = (
                                        (ao - bo) / n,
                                        ia[0] - ib[1],
                                        ia[1] - ib[0],
                                    )
                            for s in range(4):
                                h = hist[s]
                                cums = [
                                    sum(v for u, v in h.items() if u <= t) / n
                                    for t in range(1, 32)
                                ]
                                e = math.sqrt(budget / (2 * n))
                                ob[s, 0] = (
                                    32 - sum(cums),
                                    32 - sum(min(1, v + e) for v in cums),
                                    32 - sum(max(0, v - e) for v in cums),
                                )
                            if c == 0 and src >= 4:
                                sources[key] = {
                                    "n": n,
                                    "first_time_counts_internal_A_B_polar_A_B": [
                                        [h[i] for i in range(1, 34)] for h in hist
                                    ],
                                }
                            groups[ch, c, d, src, r] = ob
                            scheduled += n * 32 * count
        need(
            found == patterns and set(record.namelist()) == expected,
            "both precise rare Y locations, all held exposures",
        )
        reports = {}
        for ch in range(2):
            for d in range(3):

                def read(c, s, r, mode, t):
                    return groups[ch, c, d, s, r][mode, t]

                cell = {}
                for method, ws in (
                    ("from_pure", [(i, s / 12) for i, s in enumerate((1, -1, -1, 1))]),
                    ("fresh", [(5, 1), (4, -1)]),
                ):
                    outcomes = {}
                    for j, label in (
                        (0, "internal_A"),
                        (1, "internal_B"),
                        (2, "polar_A"),
                        (3, "polar_B"),
                        (4, "internal_A_minus_B"),
                        (6, "polar_A_minus_B"),
                    ):
                        dif = {}
                        for t in (0, 4, 8, 16, 32) if j < 4 else (4, 8, 16, 32):
                            a = add(
                                [
                                    (s * sign, read(0, src, r, j, t))
                                    for src, s in ws
                                    for r, sign in ((0, -1), (1, 1))
                                ]
                            )
                            dif[str(t)] = a
                        outcomes[label] = dif
                    cell[method] = outcomes
                private = {}
                for c in (0, 1):
                    for src in (1, 2):
                        for j, name in (
                            (0, "internal_A"),
                            (1, "internal_B"),
                            (2, "polar_A"),
                            (3, "polar_B"),
                            (4, "outlet_imbalance"),
                        ):
                            private[f"{c}-{src}-{name}"] = {
                                str(t): add(
                                    [
                                        (1, read(c, src, 1, j, t)),
                                        (-1, read(c, src, 0, j, t)),
                                    ]
                                )
                                for t in (4, 8, 16, 32)
                            }
                for src in (1, 2):
                    for m in (
                        "internal_A",
                        "internal_B",
                        "polar_A",
                        "polar_B",
                        "outlet_imbalance",
                    ):
                        need(
                            all(
                                v["interval"][0] <= 0 <= v["interval"][1]
                                for v in private[f"1-{src}-{m}"].values()
                            ),
                            "physical isolated arm retained private response",
                        )
                cell["private_release"] = private
                reports[f"junction{ch}-emitter_slot{d}"] = cell
    return {
        "degree_census": tree,
        "actual_natural_junctions": measured,
        "native_and_cut_histories": receipt["histories"],
        "scheduled_comparisons": scheduled,
        "clock_probability_tests": probes,
        "maximum_clock_probability_residual": max_clock,
        "directions": reports,
        "all_mixture_first_time_counts": sources,
    }
