"""Read earlier witness contacts and later weak-detector outcomes on the same formation."""

import argparse
from collections import Counter
from fractions import Fraction
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np
from scipy.stats import beta


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / "v3" / "runs"
AXES = "XYZ"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_inputs(folder, receipt):
    bounded = "buffered_owners" in receipt
    n = receipt["buffered_owners"] if bounded else receipt["reporting_owners"]
    if bounded:
        hashes = receipt["inputs_sha256"]
    else:
        old = receipt["native_input_provenance"]
        hashes = {**old["geometry_sha256"], "rows.u8": old["rows_sha256"]}
    specs = {"rows.u8": ("u1", (n, 48)), "neighbors.u32": ("<u4", (n, 3)),
             "reverse.u8": ("u1", (n, 3))}
    if bounded:
        specs.update({"core-mask.u8": ("u1", (n,)), "keys.u64": ("<u8", (n,))})
    arrays = {}
    for name, (dtype, shape) in specs.items():
        path = folder / name
        with path.open("rb") as stream:
            require(file_digest(stream, "sha256").hexdigest() == hashes[name], name)
        arrays[name] = np.memmap(path, mode="r", dtype=dtype, shape=shape)
    return arrays, {name: hashes[name] for name in specs}


def correlations(cohort):
    # Bonferroni simultaneous, one-sided 99% coverage across three axes,
    # both predeclared cohorts, and both carriers (12 separate binomial bounds).
    axes = {}
    lower = []
    for axis in AXES:
        counts = cohort[axis + axis]
        opposite, equal = counts["opposite"], counts["equal"]
        total = opposite + equal
        require(total > 0, "Missing a calibrated parallel axis")
        p_low = beta.ppf(.01 / 12, opposite, equal + 1) if opposite else 0
        lower.append(2 * float(p_low) - 1)
        axes[axis] = {"opposite": opposite, "equal": equal}
    off_axis = sum((cohort[a+b] for a in AXES for b in AXES if a != b), Counter())
    matched = sum(sum(s.values()) for s in axes.values())
    # With uniform independent axes, conditioning on a match leaves a uniform
    # axis. Any separable pair then has P(opposite) <= 2/3, even if the
    # preparation varies between appointments. Use only for an all-opposite panel.
    all_opposite = all(s["equal"] == 0 for s in axes.values())
    return {"same_axes": axes, "different_axes": dict(sorted(off_axis.items())),
            "sum_of_negative_same_axis_correlations": round(sum(
                (s["opposite"] - s["equal"]) / sum(s.values()) for s in axes.values()), 6),
            "simultaneous_99_percent_lower_bound": round(sum(lower), 6),
            "all_opposite_uniform_axis_separable_probability_bound": (
                float(Fraction(2, 3)**matched) if all_opposite else None),
            "separable_weak_qubit_upper_bound": 1}


def scan(folder, receipt):
    arrays, hashes = read_inputs(folder, receipt)
    rows, graph, reverse = (arrays[k] for k in ("rows.u8", "neighbors.u32", "reverse.u8"))
    mask = arrays.get("core-mask.u8")
    keys = arrays.get("keys.u64")
    n = len(rows)

    def inside(o):
        return o < n and (mask is None or bool(mask[o]))

    def address(o):
        return str(o if keys is None else int(receipt["key_offset_base"]) + int(keys[o]))

    def checked_contact(home, slot):
        peer = int(graph[home, slot])
        back = int(reverse[home, slot])
        require(inside(peer) and back < 3 and graph[peer, back] == home, "Missing reciprocal witness")
        left, right = int(rows[home, 4+slot]), int(rows[peer, 4+back])
        order = int(rows[home, 8:14].view("<u2")[slot])
        require(order == rows[peer, 8:14].view("<u2")[back], "Conflicting contact order")
        load, other_load = left & 3, (left >> 2) & 3
        require(right == ((left & 0xf0) | (load << 2) | other_load), "Conflicting load readings")
        return peer, order, left >> 4, load, other_load

    def earlier(home, order, target, excluded):
        seen = []
        for slot, time in enumerate(rows[home, 8:14].view("<u2")):
            peer = int(graph[home, slot])
            if 0 < time < order and inside(peer) and peer not in excluded:
                _, rank, kind, own, _ = checked_contact(home, slot)
                require(kind == 0 and own == target, "Earlier reading changed before formation")
                seen.append((peer, rank))
        return seen

    cohorts = {name: {a+b: Counter() for a in AXES for b in AXES}
               for name in ("third_receiver", "both_inputs_witnessed_before_contact")}
    charge_pairs = {name: Counter() for name in cohorts}
    samples = {}
    rejected = Counter()
    for start in range(0, n, 1 << 18):
        block = rows[start:start+(1 << 18)]
        chosen = (block[:, 22] == 1) & (block[:, 2] == 2) & (block[:, 29] == 0)
        if mask is not None:
            chosen &= mask[start:start+len(block)] != 0
        for home in map(int, start + np.flatnonzero(chosen)):
            r = rows[home]
            formation, outbound = int(r[3]), int(r[23])
            receiver, partner = int(graph[home, outbound]), int(graph[home, formation])
            if receiver == partner:
                rejected["receiver_was_original_partner"] += 1
                continue
            if not inside(receiver) or not inside(partner):
                rejected["participant_outside_reporting_domain"] += 1
                continue
            _, order, kind, a, b = checked_contact(home, formation)
            require(kind == 1 and {a,b} == {0,2} and order > 0, "Wrong formation")
            back = int(reverse[home, outbound])
            require(back < 3 and graph[receiver, back] == home, "Nonreciprocal receiver")
            raw, corrected = map(int, r[35:37])
            active, held = corrected & 1, corrected >> 1
            require(rows[receiver, 37+back] == 16 + 2*(raw & 1) + active, "Receiving copy differs")
            require(rows[partner, 45] == r[34] >> 2 and
                    rows[partner, 46] == (raw >> 1) + 2*held, "Held copy differs")
            excluded = {home, partner, receiver}
            left = earlier(home, order, a, excluded)
            right = earlier(partner, order, b, excluded)
            distinct = next(((x,y) for x in left for y in right if x[0] != y[0]), None)
            axes = AXES[r[34] & 3] + AXES[r[34] >> 2]
            domains = ["third_receiver"]
            if distinct:
                domains.append("both_inputs_witnessed_before_contact")
            for name in domains:
                cohorts[name][axes]["equal" if active == held else "opposite"] += 1
                if axes == "ZZ":
                    charge_pairs[name][f"{active-1},{held-1}"] += 1
            if distinct and axes == "ZZ" and str(active-1) not in samples:
                samples[str(active-1)] = {
                    "source_partner_receiver": list(map(address, (home,partner,receiver))),
                    "earlier_witnesses": [address(x[0]) for x in distinct],
                    "earlier_contact_orders": [x[1] for x in distinct],
                    "formation_contact_order": order, "witnessed_incoming_loads": [a,b],
                    "receiver_partner_code_charges": [active-1,held-1]}
    return {"level": receipt["level"], "seed": receipt["base_seed"], "hashes": hashes,
            "excluded": dict(rejected), "cohorts": {name: {
                **correlations(table), "bookings": sum(sum(c.values()) for c in table.values()),
                "zz_receiver_partner_code_charges": dict(sorted(charge_pairs[name].items()))
                } for name, table in cohorts.items()}, "witnesses": samples}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("level10", type=Path)
    cli.add_argument("level202", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    results = [scan(folder, json.loads((RUNS / name).read_text()))
               for folder, name in ((args.level10,"level10-observer0.json"),
                                    (args.level202,"level202-r3000/level202-central.json"))]
    if args.verify:
        require(results == json.loads((HERE / "witnessed-pairs.json").read_text()), "Receipt differs")
    else:
        print(json.dumps(results, indent=2))
