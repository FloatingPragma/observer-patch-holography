"""Decode the sphere records with the Python standard library, including rate ambiguity."""

import argparse
from collections import Counter
import gzip
from itertools import product
import json
from math import cos, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUDGET = 2**20


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def cells_of(archive):
    for lev, d in archive["levels"].items():
        words = d["initial_words"]
        assert len(words) == 4096 and all(0 <= w < 4096 for w in words)
        expected = sorted(
            set(range(16)) | {i for i, w in enumerate(words) if w.bit_count() == 1}
        )
        assert [cell["cell"] for cell in d["cells"]] == expected
        for i in expected:
            yield int(lev), i, words[i]


def intervals_for(p, center, slack):
    """All axial weights for which the squared real orbital overlap fits this observation."""
    lo = max(0.0, 1 - 2 * (p[1] + slack))
    hi = min(1.0, 1 - 2 * (p[0] - slack))
    if hi < lo:
        return []
    if 1 - center < 1e-14:
        return [(0.0, 1.0)] if lo <= 1 <= hi else []
    out = []
    for a, b in [(-sqrt(hi), -sqrt(lo)), (sqrt(lo), sqrt(hi))]:
        x, y = (
            max(0.0, (a - center) / (1 - center)),
            min(1.0, (b - center) / (1 - center)),
        )
        if x <= y:
            out.append((x, y))
    return out


def common_axial_weight(bands, freq, halfwidth):
    possibilities = [(0.0, 1.0)]
    for k, observed in bands:
        allowed = intervals_for(observed, cos(k * freq), k * halfwidth + 2e-12)
        possibilities = [
            (max(a, c), min(b, d))
            for a, b in possibilities
            for c, d in allowed
            if max(a, c) <= min(b, d)
        ]
        if not possibilities:
            break
        # Squared overlap can give two touching intervals at zero; merge their intersection.
        merged = []
        for a, b in sorted(possibilities):
            if merged and a <= merged[-1][1]:
                merged[-1] = (merged[-1][0], max(merged[-1][1], b))
            else:
                merged.append((a, b))
        possibilities = merged
    return possibilities


def compare_standard(bands, outer, inner, mesh):
    # Using the union envelope and a derivative bound proves exclusion on both calibration domains.
    center = sum(outer) / (2 * mesh)
    if not common_axial_weight(bands, center, (outer[1] - outer[0]) / (2 * mesh)):
        return "excluded"
    # An outer interval can be loose at long exposure. Cover it by 32 smaller enclosing intervals.
    step = (outer[1] - outer[0]) / (32 * mesh)
    if not any(
        common_axial_weight(bands, outer[0] / mesh + (j + 0.5) * step, step / 2)
        for j in range(32)
    ):
        return "excluded"
    # A positive witness must lie within both independently calibrated ranges, for both stations.
    if inner[0] <= inner[1]:
        for i in range(129):
            freq = (inner[0] + (inner[1] - inner[0]) * i / 128) / mesh
            possible = common_axial_weight(bands, freq, 0)
            if possible:
                z = sum(possible[0]) / 2
                if all(
                    a - 1e-11
                    <= (1 - (z + (1 - z) * cos(k * freq)) ** 2) / 2
                    <= b + 1e-11
                    for k, (a, b) in bands
                ):
                    return "compatible"
    return "unresolved"


def read_bank(values, n):
    assert (
        len(values) == 27
        and all(type(v) is int and v >= 0 for v in values)
        and sum(values) == n
    )
    return {
        (s, a, b): values[9 * s + 3 * a + b] for s, a, b in product(range(3), repeat=3)
    }


def decode():
    source, data = load("formation.json.gz"), load("counts.json.gz")
    n = data["shots"]
    eps = sqrt(log(2 * BUDGET / 0.01) / (2 * n))
    assert (
        n == 2**20
        and data["seeds"] == [473047, 473059]
        and data["words_per_radar_trip"] == 64
    )
    stops = data["stops"]
    controls = data["control_stops"]
    panels = data["panels"]
    domains = {}
    for port, intervals in data["range_radians_per_radar_trip"].items():
        domains[port] = (
            [min(a for a, b in intervals), max(b for a, b in intervals)],
            [max(a for a, b in intervals), min(b for a, b in intervals)],
        )
    arms = ("native", "shifted_reference", "idle", "pump_first")
    totals = {a: Counter() for a in arms}
    expected = {
        f"{level}/{i}/{p}" for level, i, _ in cells_of(source) for p in range(12)
    }
    assert set(panels) == expected
    long = load("long_counts.json.gz")
    assert long["seeds"] == [473063, 473069] and long["shots"] == n
    assert long["stops"] == [2047, 2048, 4093, 4096, 8191, 8192, 16381, 16384] and set(
        long["panels"]
    ) == set(panels)
    assert long["range_radians_per_radar_trip"] == data["range_radians_per_radar_trip"]
    records = []
    curves = {}
    station_curves = {}
    totals["long_native"] = Counter()
    for level, i, word in cells_of(source):
        for p in range(12):
            key = f"{level}/{i}/{p}"
            banks = panels[key]
            s = (word >> p) & 1
            assert set(banks) == {
                f"{a}/{k}" for a in arms for k in (stops if a == "native" else controls)
            }
            bands = []
            joint_peak = 0.0
            launch_labels = set()
            observations = []
            for k in stops:
                negatives = []
                joint = []
                for arm in arms if k in controls else ("native",):
                    other = (
                        (word >> ((p + 1) % 12)) & 1
                        if arm == "shifted_reference"
                        else s
                    )
                    for lab, values in enumerate(banks[f"{arm}/{k}"]):
                        v = read_bank(values, n)
                        total = totals[arm]
                        refused = sum(c for (sign, a, b), c in v.items() if 2 in (a, b))
                        neg = sum(c for (sign, a, b), c in v.items() if sign == 1)
                        missed = sum(c for (sign, a, b), c in v.items() if sign == 2)
                        assert missed == (refused if arm == "pump_first" else 0)
                        assert abs(refused / n - (1 - (1 - 137 / 65536) ** 2)) < eps
                        # A disagreement with the archived launch word or a changed clock is an allowed output.
                        complete = [
                            (a, b, c)
                            for (sign, a, b), c in v.items()
                            if a < 2 and b < 2 and c
                        ]
                        assert sum(c for a, b, c in complete) == n - refused
                        assert all(a + b == s + other for a, b, _ in complete)
                        if arm in ("idle", "pump_first") or (
                            arm == "native" and k == 0
                        ):
                            assert neg == 0
                        if arm == "shifted_reference" and s != other:
                            assert abs(neg / n - 0.5) < eps
                            total["unlike_trials"] += n
                            total["unlike_negative"] += neg
                        total["banks"] += 1
                        total["starts"] += n
                        total["refusals"] += refused
                        total["negative"] += neg
                        if arm == "native":
                            negatives.append(neg / n)
                            joint.append(v[1, s, s] / n)
                            if k == 0:
                                ll = {a for a, b, c in complete if a == b and c}
                                assert len(ll) == 1
                                launch_labels.update(ll)
                assert len(negatives) == len(joint) == 2
                lo, hi = max(negatives) - eps, min(negatives) + eps
                assert lo <= hi
                bands.append((k, (lo, hi)))
                observations.append(negatives)
                joint_peak = max(joint_peak, min(joint))
            assert len(launch_labels) == 1
            dynamic = joint_peak > eps
            short = {
                k: compare_standard(bands, a, b, 64) for k, (a, b) in domains.items()
            }
            for k in long["stops"]:
                ns = []
                js = []
                for values in long["panels"][key][f"native/{k}"]:
                    v = read_bank(values, n)
                    t = totals["long_native"]
                    refused = sum(c for (sign, a, b), c in v.items() if 2 in (a, b))
                    assert abs(refused / n - (1 - (1 - 137 / 65536) ** 2)) < eps
                    assert all(
                        sign < 2 and (a == s or a == 2) and (b == s or b == 2)
                        for (sign, a, b), c in v.items()
                        if c
                    )
                    neg = sum(c for (sign, a, b), c in v.items() if sign == 1)
                    t["banks"] += 1
                    t["starts"] += n
                    t["refusals"] += refused
                    t["negative"] += neg
                    ns.append(neg / n)
                    js.append(v[1, s, s] / n)
                bands.append((k, (max(ns) - eps, min(ns) + eps)))
                observations.append(ns)
                assert bands[-1][1][0] <= bands[-1][1][1]
                joint_peak = max(joint_peak, min(js))
            dynamic = joint_peak > eps
            curves[key] = [b for k, b in bands]
            station_curves[key] = observations
            verdict = {
                k: compare_standard(bands, a, b, 64) for k, (a, b) in domains.items()
            }
            records.append(
                {
                    "level": level,
                    "cell": i,
                    "port": p,
                    "read_label": launch_labels.pop(),
                    "original_single": word.bit_count() == 1,
                    "in_uniform_address_panel": i < 16,
                    "resolved_joint_time_change": dynamic,
                    "max_two_station_joint_negative": round(joint_peak, 9),
                    "standard_test": verdict,
                    "short_standard_test": short,
                }
            )
    for r in records:
        key = f"{r['level']}/{r['cell']}/{r['port']}"
        r["compatible_source_record"] = [
            k
            for k in domains
            if r["read_label"] == 1
            and all(
                max(a, c) <= min(b, d)
                for (a, b), (c, d) in zip(curves[key], curves[f"13/0/{k}"], strict=True)
            )
        ]
    reciprocal = {}
    for station in (0, 1):
        for standard in domains:
            template = station_curves[f"13/0/{standard}"]
            # The lookup sees measured labels and sign frequencies, with no address input to its predicate.
            matches = []
            for row in records:
                target = f"{row['level']}/{row['cell']}/{row['port']}"
                if row["read_label"] == 1 and all(
                    abs(a[station] - b[1 - station]) <= 2 * eps
                    for a, b in zip(template, station_curves[target], strict=True)
                ):
                    matches.append(target)
            reciprocal[f"template_at_station_{station}/port_{standard}"] = matches
    tested = sum(t["banks"] for t in totals.values()) * 5
    assert tested <= BUDGET
    summary = {}
    for level in (12, 13):
        local = [r for r in records if r["level"] == level]
        for panel, attribute in (
            ("singletons", "original_single"),
            ("address_panel", "in_uniform_address_panel"),
        ):
            subset = [r for r in local if r[attribute]]
            for bit in (0, 1):
                rows = [r for r in subset if r["read_label"] == bit]
                live = [r for r in rows if r["resolved_joint_time_change"]]
                summary[f"L{level}/{panel}/sector{bit}"] = {
                    "enrolled_ports": len(rows),
                    "resolved_ports": len(live),
                    "compatible_among_resolved": {
                        k: sum(r["standard_test"][k] == "compatible" for r in live)
                        for k in domains
                    },
                    "unresolved_among_resolved": {
                        k: sum(r["standard_test"][k] == "unresolved" for r in live)
                        for k in domains
                    },
                }
    return {
        "single_mean_99_percent_family_radius": eps,
        "tested_mean_budget_upper": tested,
        "counts_by_arm": totals,
        "panels": summary,
        "ports": records,
        "cross_station_template_matches": reciprocal,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = decode()
    p = HERE / "results.json"
    if args.write:
        p.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    elif result != json.loads(p.read_bytes()):
        raise ValueError("The observable verdicts differ from the count archive")
    for key, v in result["panels"].items():
        print(key, v["resolved_ports"], "/", v["enrolled_ports"])
