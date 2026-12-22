"""Rebuild per-appointment receiver and joint contact-tree statistics with the standard library."""

import argparse
from bisect import bisect_right
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
FIELDS = ("first_internal", "connected_internal", "polar_a", "polar_b")
ALPHA_EACH = 0.005
CENSOR = 65535


def digest(data):
    return hashlib.sha256(data).hexdigest()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def tag(bank, direction, collar, cut, release):
    return f"{bank}-d{direction}-c{collar}-b{cut}-r{release}"


def geometry(spec):
    n = len(spec["cell_labels"])
    bridge = frozenset(spec["bridge_ports"])
    cells = [set() for _ in range(n)]
    for a, b in spec["edges"]:
        if frozenset((a, b)) != bridge:
            cells[a // 12].add(b // 12)
            cells[b // 12].add(a // 12)
    inside = {spec["home"]}
    for _ in range(n):
        inside |= set().union(*(cells[i] for i in inside))
    outside = set(range(n)) - inside
    need(spec["remote"] in outside, "another material path crosses the proposed cut")
    crossing = [
        (a, b) for a, b in spec["edges"] if (a // 12 in inside) != (b // 12 in inside)
    ]
    need(
        len(crossing) == 4 and all(frozenset(e) == bridge for e in crossing),
        "cut schedule",
    )
    need(
        bridge.isdisjoint(
            {12 * spec["home"], 12 * spec["remote"], *spec["collar_ports"]}
        ),
        "cut sources overlap",
    )
    need(
        len(spec["path"]) == 13 and {x // 12 for x in bridge} == set(spec["path"][2:4]),
        "third link",
    )
    prepared = []
    for direction in (0, 1):
        receiver = spec["home"] if direction else spec["remote"]
        steps = []
        for order in spec["order"]:
            need(
                sorted(order) == list(range(len(spec["edges"]))), "booking permutation"
            )
            row = []
            for idx in order:
                a, b = spec["edges"][idx]
                internal = a // 12 == b // 12 == receiver
                incident = a // 12 == receiver or b // 12 == receiver
                row.append((idx, a, b, incident, idx // n if internal else -1))
            steps.append(row)
        counts = [sum(e[3] for e in s) for s in steps]
        need(counts[0] == counts[1] and counts[0] > 0, "unequal endpoint clock length")
        prepared.append((counts[0], steps))
    return [len(inside), len(outside)], prepared


def reconstruct(bits, local, n, horizon, n_edges, root, steps):
    reachable = bytearray(12 * n)
    reachable[12 * root] = 1
    t_raw, t_joint, now = CENSOR, CENSOR, 0
    for t in range(horizon):
        recorded = 0
        base = t * n_edges
        for idx, a, b, increment, internal in steps[t % 2]:
            now += increment
            slot = base + idx
            if not bits[slot // 8] & (1 << (slot % 8)):
                continue
            connected = reachable[a] or reachable[b]
            if connected:
                reachable[a] = reachable[b] = 1
            if internal >= 0:
                recorded |= 1 << internal
                if t_raw == CENSOR:
                    t_raw = now
                if connected and t_joint == CENSOR:
                    t_joint = now
        word = int.from_bytes(local[4 * t : 4 * t + 4], "little")
        need(
            recorded == (word & ((1 << 30) - 1)),
            "receiver signs disagree with shared tape",
        )
    return t_raw, t_joint


def read_archive(z, spec):
    partition, readers = geometry(spec)
    horizon, edges = spec["horizon"], len(spec["edges"])
    public_size = (horizon * edges + 7) // 8
    local_size = 4 * horizon
    banks = {}
    paired_words = {}
    all_tapes = 0
    for name, job in spec["jobs"].items():
        n, d = job["count"], job["direction"]
        sender = spec["remote"] if d else spec["home"]
        per, steps = readers[d]
        need(
            name == tag(job["bank"], d, job["collar"], job["cut"], job["release"]),
            "job name",
        )
        expected = (
            128
            if job["bank"] == "paired"
            else (256 if job["bank"] == "identity" else 2048)
        )
        need(n == expected, "job size")
        raw = list(struct.iter_unpack("<6H", z.read(name + "/times")))
        need(len(raw) == n, "incomplete arrival records")
        words = z.read(name + "/local-words")
        hashes = z.read(name + "/local-hashes")
        signs = z.read(name + "/public")
        enrolled = n if job["bank"] == "paired" else 8
        need(
            len(words) == enrolled * local_size
            and len(hashes) == 32 * n
            and len(signs) == 8 * public_size,
            "word size",
        )
        for first, joint, p1, p2, line, old_first in raw:
            need(1 <= first <= horizon * per or first == CENSOR, "local time")
            need(
                first <= joint and (joint <= horizon * per or joint == CENSOR),
                "causal order",
            )
            need(
                1 <= p1 <= horizon + 1 and 1 <= p2 <= horizon + 1 and line in range(4),
                "optical or source record",
            )
            need(
                (1 + (first - 1) // per if first < CENSOR else horizon + 1)
                == old_first,
                "native coarse first mark",
            )
            if job["collar"] == 6:
                need(line == 2, "quiet preparation")
        for i in range(enrolled):
            w = words[i * local_size : (i + 1) * local_size]
            need(
                hashlib.sha256(w).digest() == hashes[i * 32 : (i + 1) * 32],
                "local word fingerprint",
            )
            for k in (0, 1):
                polar = next(
                    (t + 1 for t in range(horizon) if w[4 * t + 3] & (1 << (6 + k))),
                    horizon + 1,
                )
                need(polar == raw[i][2 + k], "polarimeter word differs")
            if i < 8:
                rec = reconstruct(
                    signs[i * public_size : (i + 1) * public_size],
                    w,
                    len(spec["cell_labels"]),
                    horizon,
                    edges,
                    sender,
                    steps,
                )
                need(rec == raw[i][:2], "public event time differs")
                all_tapes += 1
        values = tuple(sorted(row[k] for row in raw) for k in range(4))
        banks[name] = (values, per)
        if job["bank"] == "paired":
            paired_words[name] = words
    need(len(banks) == 52, "incomplete controls")
    return banks, paired_words, partition, all_tapes


def kl(p, q):
    if q <= 0:
        return math.inf if p else 0.0
    if q >= 1:
        return math.inf if p < 1 else 0.0
    a = p * math.log(p / q) if p else 0.0
    b = (1 - p) * math.log((1 - p) / (1 - q)) if p < 1 else 0.0
    return a + b


def confidence(successes, n, estimands, failure=ALPHA_EACH):
    """Conservative simultaneous binomial intervals by inversion of two Chernoff tails."""
    p = successes / n
    limit = math.log(2 * estimands / failure) / n
    ends = []
    for boundary in (0.0, 1.0):
        good, bad = p, boundary
        for _ in range(55):
            q = (good + bad) / 2
            if kl(p, q) <= limit:
                good = q
            else:
                bad = q
        ends.append(bad)
    return ends


def contrast(yes, no):
    return {
        "estimate": yes["p"] - no["p"],
        "joint_99": [
            yes["joint_99"][0] - no["joint_99"][1],
            yes["joint_99"][1] - no["joint_99"][0],
        ],
    }


def evaluate(banks, pairs, spec, emit=None):
    independent = {
        k: v for k, v in banks.items() if spec["jobs"][k]["bank"] != "paired"
    }
    family = len(independent) * len(FIELDS)
    at = {}
    cdf_curves = {}
    for name, (fields, clock) in independent.items():
        n = len(fields[0])
        eps = math.sqrt(math.log(2 * family / ALPHA_EACH) / (2 * n))
        at[name] = {}
        for index, field in enumerate(FIELDS):
            times = fields[index]
            scale = clock if index < 2 else 1
            success = bisect_right(times, 64 * scale)
            at[name][field] = {
                "hits": success,
                "p": success / n,
                "joint_99": confidence(success, n, family),
            }
            cdf_curves[name, field] = (
                [bisect_right(times, t) / n for t in range(96 * scale + 1)],
                eps,
            )
            if emit:
                for t, p in enumerate(cdf_curves[name, field][0]):
                    emit.writerow((name, field, t, p, max(0, p - eps), min(1, p + eps)))
    by_setting = {}
    paired_total = 0
    for direction in (0, 1):
        for collar in (6, 8, 9):
            for cut in (0, 1):

                def arm(bank, r):
                    return tag(bank, direction, collar, cut, r)

                yes, no = at[arm("fresh", 1)], at[arm("fresh", 0)]
                changed = {}
                first_resolved = {}
                for field in FIELDS:
                    changed[field] = contrast(yes[field], no[field])
                    a, ae = cdf_curves[arm("fresh", 1), field]
                    b, be = cdf_curves[arm("fresh", 0), field]
                    first_resolved[field] = next(
                        (i for i, (p, q) in enumerate(zip(a, b)) if p - q > ae + be),
                        None,
                    )
                width = 4 * spec["horizon"]
                released = pairs[arm("paired", 1)]
                sham = pairs[arm("paired", 0)]
                equal = sum(
                    released[i : i + width] == sham[i : i + width]
                    for i in range(0, len(released), width)
                )
                if cut:
                    need(equal == 128, "private release changes a cut receiver word")
                    paired_total += equal
                else:
                    need(equal < 128, "ordinary bridge failed to transmit")
                by_setting[f"d{direction}-c{collar}-b{cut}"] = {
                    "paired_complete_words_equal_of_128": equal,
                    "fresh_primary_launch_minus_sham": changed,
                    "earliest_positive_receiver_or_joint_contrast_with_simultaneous_99_lower_above_zero": first_resolved,
                }
            ordinary = by_setting[f"d{direction}-c{collar}-b0"][
                "fresh_primary_launch_minus_sham"
            ]
            need(
                ordinary["first_internal"]["joint_99"][0] > 0,
                "native remote transmission unresolved",
            )
            cut_signal = at[tag("fresh", direction, collar, 1, 1)]["connected_internal"]
            need(
                cut_signal["joint_99"][0] > 0,
                "address chain never crossed the nonsignalling control",
            )
        for rel in (0, 1):
            off = at[tag("identity", direction, 6, 0, rel)]
            need(
                all(v["hits"] == 0 for v in off.values()),
                "quiet identity turn propagates",
            )
    reverse = by_setting["d1-c6-b1"]["fresh_primary_launch_minus_sham"][
        "connected_internal"
    ]
    need(
        reverse["joint_99"][0] > 0,
        "joint clock cannot distinguish the two reverse private releases",
    )
    return {
        "units": {
            "first_internal": "receiver incident bookings after common reset",
            "connected_internal": "receiver incident bookings after common reset",
            "polar_a": "sweep endpoints",
            "polar_b": "sweep endpoints",
        },
        "cdf_band": "DKW allocated 0.005 across 112 acquisition-arm and instrument CDFs. The primary Chernoff family uses 0.005. Simultaneous coverage is at least 99 percent.",
        "primary_sweep": 64,
        "primary_by_arm": at,
        "controlled_comparisons": by_setting,
        "source_isolated_full_receiver_word_pairs": paired_total,
        "reverse_quiet_cut_balanced_decoding_from_shared_chain": {
            "accuracy": (1 + reverse["estimate"]) / 2,
            "joint_99": [(1 + x) / 2 for x in reverse["joint_99"]],
        },
        "full_criterion": "HOLD",
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true", help="write the numerical report")
    ap.add_argument(
        "--curves",
        action="store_true",
        help="print the complete receiver CDF table as CSV",
    )
    args = ap.parse_args()
    zpath = HERE / "records.zip"
    with ZipFile(zpath) as z:
        spec = json.loads(z.read("protocol.json"))
        need(
            spec["design_sha256"] == digest((HERE / "DESIGN.md").read_bytes()),
            "design fingerprint",
        )
        banks, pairs, partition, tapes = read_archive(z, spec)
    writer = csv.writer(sys.stdout) if args.curves else None
    if writer:
        writer.writerow(
            (
                "arm",
                "clock",
                "appointment",
                "probability",
                "simultaneous_low",
                "simultaneous_high",
            )
        )
    report = evaluate(banks, pairs, spec, emit=writer)
    report.update(
        records_sha256=digest(zpath.read_bytes()),
        design_sha256=spec["design_sha256"],
        board_sha256=spec["board_sha256"],
        emitter_collar_receiver=[
            spec["cell_labels"][p]
            for p in (spec["home"], spec["collar_ports"][0] // 12, spec["remote"])
        ],
        cut_cells=[spec["cell_labels"][p // 12] for p in spec["bridge_ports"]],
        bridge_port_labels=[p % 12 for p in spec["bridge_ports"]],
        cut_component_sizes=partition,
        public_words_reconstructed=tapes,
        public_signs_redecoded=tapes * len(spec["edges"]) * spec["horizon"],
        incident_bookings_per_sweep=banks[tag("fresh", 0, 6, 0, 0)][1],
        independent_histories=sum(
            j["count"] for j in spec["jobs"].values() if j["bank"] != "paired"
        ),
        coupled_histories=sum(
            j["count"] for j in spec["jobs"].values() if j["bank"] == "paired"
        ),
    )
    if args.write:
        (HERE / "results.json").write_text(
            json.dumps(report, indent=2, ensure_ascii=False) + "\n"
        )
    else:
        need(
            json.loads((HERE / "results.json").read_bytes()) == report,
            "summary differs",
        )
    if not writer:
        print(
            "Fresh histories",
            report["independent_histories"],
            "coupled histories",
            report["coupled_histories"],
        )
        print(
            "Complete identical receiver words on the protected cut",
            report["source_isolated_full_receiver_word_pairs"],
        )
        print("Reconstructed public signs", report["public_signs_redecoded"])
        print(
            "Reverse cut balanced decoding accuracy from shared paths",
            report["reverse_quiet_cut_balanced_decoding_from_shared_chain"],
        )
        print("OW-27", report["full_criterion"])


if __name__ == "__main__":
    main()
