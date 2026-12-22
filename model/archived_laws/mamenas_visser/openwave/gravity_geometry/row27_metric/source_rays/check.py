"""Rebuild geometry, compare five local stations and test both material reference clocks."""

import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import confirm_read  # noqa: E402
import junction_read  # noqa: E402
import late_read  # noqa: E402

N = 81920
H = 32
LIMIT = 20000
LOG = math.log(2 * LIMIT / 0.01)
LABELS = ("left1", "right1", "left3", "right3", "transverse")
SOURCES = (
    (1, 0, 0, 0),
    (0, 1, 0, 0),
    (0, 0, 1, 0),
    (0, 0, 0, 1),
    (29 / 72, 19 / 72, 19 / 72, 5 / 72),
    (35 / 72, 13 / 72, 13 / 72, 11 / 72),
)


def need(x, msg):
    if not x:
        raise ValueError(msg)


def eps(n):
    return math.sqrt(LOG / (2 * n))


def interval(k, n, log_budget=LOG):
    """Chernoff inversion with an allocated upper and lower tail."""
    if not k:
        return [0.0, -math.expm1(-log_budget / n)]
    if k == n:
        return [math.exp(-log_budget / n), 1.0]
    phat = k / n

    def kl(q):
        return phat * math.log(phat / q) + (1 - phat) * (
            math.log1p(-phat) - math.log1p(-q)
        )

    lo, hi = 0.0, phat
    for _ in range(52):
        m = (lo + hi) / 2
        if kl(m) > log_budget / n:
            lo = m
        else:
            hi = m
    lower = lo
    lo, hi = phat, 1.0
    for _ in range(52):
        m = (lo + hi) / 2
        if kl(m) > log_budget / n:
            hi = m
        else:
            lo = m
    return [lower, hi]


def geometry(raw, g):
    anti = g["antipode"]
    need(
        len(anti) == 12 and all(anti[anti[i]] == i != anti[i] for i in range(12)),
        "involutive antipodes",
    )
    board = raw.read("board0.bin")
    cell_count, appointments = struct.unpack_from("<ii", board)
    indoor = [set() for _ in range(12)]
    for slot in range(30):
        a, b, kind = struct.unpack_from("<iii", board, 8 + 12 * cell_count * slot)
        need(0 <= a < b < 12 and kind == 12 * a + b, "ordinary internal seam labels")
        indoor[a].add(b)
        indoor[b].add(a)
    for p, adjacent in enumerate(indoor):
        covered = {p} | adjacent | set.union(*(indoor[x] for x in adjacent))
        need(
            len(adjacent) == 5 and set(range(12)) - covered == {anti[p]},
            "independent antipode from icosahedral incidence",
        )
    shifts = 8 + 12 * appointments + 8 * appointments
    p, q = g["rooms"][0]["transverse_ports"]
    need(p < q, "registered cut orientation")
    kind = 12 * (p % 12) + q % 12
    for s in (0, 1):
        rotation = struct.unpack_from(
            "<9d", board, shifts + 8 * 9 * ((kind * 9 + 8) * 2 + s)
        )
        need(
            max(abs(a - int(i % 4 == 0)) for i, a in enumerate(rotation)) < 1e-12,
            "both active reference cut rotations",
        )
    edges = list(struct.iter_unpack("<II", raw.read("gateway_ports.bin")))
    used = set()
    adj = [[] for _ in range(N)]
    ambient = [[] for _ in range(N)]
    for a, b in edges:
        x, y = a // 12, b // 12
        need(
            0 <= x < y < N and a not in used and b not in used, "reciprocal addressing"
        )
        used.update((a, b))
        ambient[x].append(y)
        ambient[y].append(x)
        if anti[a % 12] != b % 12:
            adj[x].append(y)
            adj[y].append(x)
    for name in ("L6.external", "L6.external2"):
        pairs = raw.read(name + ".bin")
        need(
            len(pairs) == 2 * len(edges)
            and pairs[::2] == pairs[1::2]
            and max(pairs) <= 15,
            "both observers' recorded signs",
        )
    need(
        all(len(set(v)) == len(v) == 3 for v in ambient),
        "three distinct surveyed gateways",
    )
    shape = Counter()
    degrees = Counter(map(len, adj))
    live = sum(k * v for k, v in degrees.items()) // 2
    components = {}
    covered = set()
    for root in range(N):
        if root in covered:
            continue
        group = {root}
        pending = [root]
        while pending:
            for v in adj[pending.pop()]:
                if v not in group:
                    group.add(v)
                    pending.append(v)
        covered.update(group)
        links = sum(len(adj[v]) for v in group) // 2
        need(
            links == len(group) - 1 and all(len(adj[v]) <= 2 for v in group),
            "transverse active branch or cycle exists",
        )
        shape[len(group)] += 1
        if len(group) >= 19:
            components[min(group)] = group
    need(
        len(edges) == 122880
        and live == 26548
        and len(components) == 8
        and {frozenset(x) for x in g["path_cells"]}
        == {frozenset(x) for x in components.values()},
        "twelve-link path population",
    )
    chambers = []
    for room in g["rooms"]:
        path = room["rail"]
        ids = room["members"]
        need(
            all(b in adj[a] for a, b in zip(path, path[1:]))
            and len(set(path)) == 19
            and path[0] < path[-1],
            "longitudinal direction survey",
        )
        mid = ids[room["launcher"]]
        side = ids[room["receivers"][4]]
        need(
            mid == path[9]
            and [ids[i] for i in room["receivers"][:4]]
            == [path[i] for i in (8, 10, 6, 12)]
            and [ids[i] for i in room["collars"]] == [path[7], path[11]],
            "new source and local receiver ordering",
        )
        need(
            side in ambient[mid]
            and side not in adj[mid]
            and side not in path
            and len(adj[side]) == 0
            and len(ids) == 20,
            "adjacent transverse station cut",
        )
        aa, bb = room["transverse_ports"]
        need(
            anti[aa % 12] == bb % 12 and {ids[aa // 12], ids[bb // 12]} == {side, mid},
            "both physical end labels on transverse cut",
        )
        chambers.append(
            {
                "launcher": mid,
                "collars": [ids[i] for i in room["collars"]],
                "station_addresses": [ids[q] for q in room["receivers"]],
                "component_cells": len(ids),
            }
        )
    return {
        "screen_cells": N,
        "recorded_reciprocal_gateways_per_sweep": len(edges),
        "sweeps_compared": 2,
        "material_links": live,
        "antipodal_links": len(edges) - live,
        "material_component_count": sum(shape.values()),
        "components_by_cell_count": {str(k): v for k, v in sorted(shape.items())},
        "material_degree_counts": {str(k): v for k, v in sorted(degrees.items())},
        "component_branch_points": 0,
        "component_cycles": 0,
        "geometry": chambers,
    }


def enrolled():
    jobs = {}
    for ch in range(2):
        for change in range(3):
            for side in range(2):
                for src in (range(6), (1, 2), (2,))[change]:
                    for rel in (1,) if change == 2 else (0, 1):
                        jobs[ch, change, side, src, rel] = (
                            (2048 if src < 4 else 1024),
                            1024,
                            512,
                        )[change]
    return jobs


def load_counts(ledger, g):
    pops = {}
    calibrations = []
    clock_bad = []
    curves = {}
    declared = enrolled()
    names = {"-".join(map(str, k)) for k in declared}
    need(
        set(ledger.namelist()) == names | {"source.json"}, "all controlled station arms"
    )
    for name in sorted(names):
        key = tuple(map(int, name.split("-")))
        ch, change, side, src, rel = key
        raw = ledger.read(name)
        n = declared[key]
        need(len(raw) == 17 * n, "complete receiver enrollment")
        hist = [[0] * (H + 2) for _ in range(11)]
        bits = [[0] * 4 for _ in range(5)]
        positive = [0, 0]
        labels = [0] * 4
        for row in struct.iter_unpack("17B", raw):
            labels[row[0]] += 1
            for j, t in enumerate(row[1:12]):
                need(1 <= t <= H + 1, "local first clock time or timeout")
                hist[j][t] += 1
            for station, word in enumerate(row[12:]):
                need(word < 16, "four independent clock observations")
                for b in range(4):
                    bits[station][b] += (word >> b) & 1
            pair = (row[3 + side] <= 16, row[4 - side] <= 16)
            positive[0] += pair == (True, False)
            positive[1] += pair == (False, True)
        for q, c in zip(SOURCES[src], labels):
            need(
                interval(c, n)[0] <= q <= interval(c, n)[1], "source label calibration"
            )
        bins = []
        for j, hh in enumerate(hist):
            cum = []
            total = 0
            for count in hh[1 : H + 1]:
                total += count
                cum.append(total)
            bins.append(cum)
        for station in range(5):
            for b in range(4):
                sp = b // 2
                quadrature = b % 2
                cal = g["reference_gaps"][sp]
                omega = cal["angle"]
                error = max(omega - cal["joint_99"][0], cal["joint_99"][1] - omega)
                fun = (math.cos, math.sin)[quadrature]
                freq = {min(t, H): 0 for t in range(1, H + 2)}
                for t in range(1, H + 2):
                    freq[min(t, H)] += hist[station][t] / n
                p = bits[station][b] / n

                def predict(extra):
                    return sum(
                        w * (1 + fun((t + extra) * omega)) / 2 for t, w in freq.items()
                    )

                shift = int(change == 2 and sp == 0)
                correct = predict(shift)
                band = (
                    eps(n)
                    + sum(t * w for t, w in freq.items()) * error / 2
                    + shift * error / 2
                )
                need(
                    abs(correct - p) <= band,
                    "local receiving clock phase contradicts stops",
                )
                calibrations.append(abs(correct - p))
                if shift:
                    clock_bad.append((abs(p - predict(0)) - band, name, station, b))
        pops[key] = {
            "n": n,
            "source_counts": labels,
            "hist": hist,
            "cdf": bins,
            "pair": positive,
            "hand": bits,
        }
        if not change and src >= 4:
            curves[name] = {
                "n": n,
                "label_counts": labels,
                "lower_and_upper_DKW_radius": eps(n),
                "first_internal_CDF_counts": bins[:5],
                "first_polarimeter_CDF_counts": bins[5:10],
                "first_shared_boundary_CDF_counts": bins[10],
                "four_Ramsey_yes_counts_per_station": bits,
            }
    worst = max(clock_bad)
    need(worst[0] > 0, "one-step clock error not detected")
    return (
        pops,
        curves,
        {
            "material_phase_comparisons": len(calibrations),
            "maximum_measured_minus_forecast_probability": max(calibrations),
            "one_extra_step_rejected_by_at_least": worst[0],
            "changed_clock_witness": [worst[1], LABELS[worst[2]], worst[3]],
        },
    )


def add(records):
    """Propagate simultaneous marginal bounds for any signed record combination."""
    mean = lo = hi = 0.0
    for w, (v, a, b) in records:
        mean += w * v
        lo += min(w * a, w * b)
        hi += max(w * a, w * b)
    return {"estimate": mean, "interval": [lo, hi]}


def measure(pop, j, kind):
    n = pop["n"]
    if kind == "mean":
        cdf = pop["cdf"][j]
        d = eps(n)
        return (
            H - sum(cdf[:-1]) / n,
            H - sum(min(1, x / n + d) for x in cdf[:-1]),
            H - sum(max(0, x / n - d) for x in cdf[:-1]),
        )
    if kind == "side":
        a, b = pop["pair"]
        ia, ib = interval(a, n), interval(b, n)
        return ((a - b) / n, ia[0] - ib[1], ia[1] - ib[0])
    t = {"p16": 16, "p32": 32}[kind]
    k = pop["cdf"][j][t - 1]
    return (k / n, *interval(k, n))


def summarize(pops):
    science = {}
    controls = {}
    max_native = actual_shared = trials = 0
    for key, p in pops.items():
        if key[1] != 1:
            max_native += p["cdf"][4][-1] + p["cdf"][9][-1]
            actual_shared += p["cdf"][10][-1]
            trials += p["n"]
    need(
        max_native == 0 and actual_shared > 0,
        "material isolation and recorded boundary comparison",
    )
    for ch in range(2):
        for side in range(2):
            key = f"ch{ch}-source_{('left', 'right')[side]}"
            block = {}

            def by(src, release, j, kind="p16", change=0):
                return measure(pops[ch, change, side, src, release], j, kind)

            for method, ws in (
                ("pure", [(k, sg / 12) for k, sg in enumerate((1, -1, -1, 1))]),
                ("new_mixtures", [(5, 1), (4, -1)]),
            ):
                record = {}
                for label, j, kind in (
                    ("near_internal", 2 + side, "p16"),
                    ("far_internal", 3 - side, "p16"),
                    ("near_polar", 7 + side, "p16"),
                    ("far_polar", 8 - side, "p16"),
                    ("near_minus_far", 0, "side"),
                    ("near_mean_stop", 2 + side, "mean"),
                    ("far_mean_stop", 3 - side, "mean"),
                ):
                    record[label] = {}
                    for r in (0, 1):
                        record[label][("sham", "release")[r]] = add(
                            [(w, by(src, r, j, kind)) for src, w in ws]
                        )
                    record[label]["private_interaction"] = add(
                        [
                            (w * o, by(src, r, j, kind))
                            for src, w in ws
                            for r, o in ((1, 1), (0, -1))
                        ]
                    )
                block[method] = record
            # Quiet sham is fixed forever, hence all low-mixture sham CDFs
            # (at any time, including after the experimental deadline) are <= 53/72.
            # All high weights are positive, so use independently counted pure sources.
            weighted = [(s, w) for s, w in enumerate(SOURCES[5])]
            st = 2 + side
            high32 = add([(w, by(s, 0, st, "p32")) for s, w in weighted])
            fresh = by(5, 0, st, "p32")
            block["sham_time_reparameterization"] = {
                "any_low_time_upper": 1 - SOURCES[4][2],
                "high_at_32_from_pure": high32,
                "high_at_32_fresh": {"estimate": fresh[0], "interval": list(fresh[1:])},
                "finite_exclusion": high32["interval"][0] > 1 - SOURCES[4][2],
            }
            # Give actual private transfer and unchanged ordinary reference on the quiet pair.
            ordinary = {}
            for src in (0, 1, 2, 3, 4, 5):
                ordinary[str(src)] = {}
                for name, j in (("near", st), ("far", 3 - side), ("transverse", 4)):
                    for t in ("p16", "p32"):
                        ordinary[str(src)][name + "_" + t] = add(
                            [(1, by(src, 1, j, t)), (-1, by(src, 0, j, t))]
                        )
            block["private_receiver_change"] = ordinary
            science[key] = block
            opened = {}
            for src in (1, 2):
                for z, j in (("internal", 4), ("polar", 9), ("shared", 10)):
                    opened[f"source{src}-{z}"] = add(
                        [(1, by(src, 1, j, "p32", 1)), (-1, by(src, 0, j, "p32", 1))]
                    )
            need(
                opened["source2-internal"]["interval"][0] > 0
                and opened["source2-polar"]["interval"][0] > 0,
                "transverse physical sensitivity control",
            )
            controls[key] = opened
    return science, {
        "native_and_clock_control_trials": trials,
        "transverse_internal_and_polar_hits": max_native,
        "any_boundary_hit_trials": actual_shared,
        "opened_gate_private_responses": controls,
    }


def run():
    def digest(p):
        return hashlib.sha256((HERE / p).read_bytes()).hexdigest()

    with ZipFile(HERE / "geometry.zip") as raw, ZipFile(HERE / "records.zip") as ledger:
        g = json.loads(raw.read("geometry.json"))
        src = json.loads(ledger.read("source.json"))
        need(
            digest("DESIGN.md") == g["design_sha256"] == src["protocol_sha256"]
            and src["geometry_sha256"] == digest("geometry.zip"),
            "bound preparation and receiver survey",
        )
        census = geometry(raw, g)
        pops, cdfs, clocks = load_counts(ledger, g)
        science, controls = summarize(pops)
        long_readout = late_read.test(HERE, need, interval)
        junctions = junction_read.reduce(
            HERE, g["antipode"], need, interval, add, SOURCES
        )
        confirm = confirm_read.reduce(HERE, g["reference_gaps"], need, interval, add)
        scheduled = 0
        for ch in range(2):
            count = struct.unpack_from("<ii", raw.read(f"board{ch}.bin"))[1]
            scheduled += sum(v["n"] for k, v in pops.items() if k[0] == ch) * H * count
        need(
            src["histories"] == sum(p["n"] for p in pops.values())
            and len(pops) * 130 < LIMIT,
            "declared confidence family",
        )
        return {
            "scope": "Mamenas–Visser registered Q=0 gateway geometry at all six archived levels. Native source propagation and stopped local clocks tested on level six and both level-twelve three-way junctions. OW-27 remains open for a metric-coupled ray and clock.",
            "records_sha256": digest("records.zip"),
            "geometry_sha256": digest("geometry.zip"),
            "histories": src["histories"],
            "total_simulated_histories": src["histories"]
            + long_readout["histories"]
            + junctions["native_and_cut_histories"]
            + confirm["histories"],
            "continuing_receivers": long_readout,
            "natural_junctions": junctions,
            "flux_normalization": confirm,
            "registered_service_appointments": scheduled,
            "terminal_clock_binary_observations": src["histories"] * 20,
            "topology": census,
            "clock_readings": clocks,
            "interventions": controls,
            "held_comparisons": science,
            "mixture_CDFs": cdfs,
            "intervals": "Counting has at least 99% simultaneous coverage for the full specified family using DKW and Bernoulli Chernoff bounds. Independent ordinary spin calibration has 99% coverage. Comparisons combining both have at least 98%.",
        }


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true")
    opts = args.parse_args()
    result = run()
    path = HERE / "results.json"
    if opts.write:
        path.write_text(json.dumps(result, indent=1) + "\n")
    else:
        need(json.loads(path.read_bytes()) == result, "numerical result differs")
    print(
        "Native histories across four studies",
        result["total_simulated_histories"],
        "level-six cycle-free components",
        result["topology"]["material_component_count"],
        "transverse internal/polarimeter hits",
        result["interventions"]["transverse_internal_and_polar_hits"],
    )
    comparison = result["flux_normalization"]["outcomes"]["sector-internal"]
    print(
        "Held sector-pulse split, simultaneous interval for change in outlet A's share",
        comparison["jointly_admitted_fraction_change"],
    )
