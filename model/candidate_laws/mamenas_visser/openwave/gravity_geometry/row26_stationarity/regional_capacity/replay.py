"""Independently reduce the four retained acquisitions using the Python standard library."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
ELL = math.log(2 * 65536 / 0.01)


def read(name):
    return json.loads((HERE / name).read_bytes())


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def same(a, b):
    return math.isclose(a, b, rel_tol=2e-10, abs_tol=2e-10)


def entropy(counts):
    n = sum(counts)
    return -sum(v / n * math.log(v / n) for v in counts if v) if n else 0.0


def cols(rows):
    return [sum(col) for col in zip(*rows, strict=True)]


def information(rows):
    return entropy(cols(rows)) - sum(sum(r) * entropy(r) for r in rows) / sum(
        map(sum, rows)
    )


def I_source(ledger):
    return sum(sum(map(sum, r)) * information(r) for r in ledger) / sum(
        sum(map(sum, r)) for r in ledger
    )


def radius(k, n):
    return math.sqrt(2 * min(k / n, 1 - k / n) * ELL / n) + 4 * ELL / n


def low_gain(cal, n):
    h = sum(cal[1::2])
    return (h / n - radius(h, n), h / n + radius(h, n))


def volume(spectra):
    # Explicit Cartesian triangulation, independent of the acquisition.
    def edge(i, j):
        a, b = spectra[i], spectra[j]
        pa = sum(q * q for q in a)
        pb = sum(q * q for q in b)
        ab = sum(x * y for x, y in zip(a, b))
        return 1 / ((1 - ab) * (1 - (1 - pa) * (1 - pb) / 4))

    l0, l3, m = edge(0, 1), edge(3, 1), edge(1, 2)
    r = m / (2 * math.sin(math.pi / 5))
    h = math.sqrt(m * m - 4 * r * r * math.sin(math.pi / 10) ** 2) / 2
    v = [
        (
            r * math.cos(k * math.pi / 5),
            r * math.sin(k * math.pi / 5),
            h if k % 2 == 0 else -h,
        )
        for k in range(10)
    ]
    v.extend(
        [
            (0.0, 0.0, h + math.sqrt(l0 * l0 - r * r)),
            (0.0, 0.0, -h - math.sqrt(l3 * l3 - r * r)),
        ]
    )
    vol = 0.0
    for i in range(5):
        a = 2 * i
        b = (2 * i + 2) % 10
        for aa, bb, cc in (
            (10, a, b),
            (11, a + 1, b + 1),
            (a, b, a + 1),
            (a + 1, b + 1, b),
        ):
            x, y, z = v[aa], v[bb], v[cc]
            vol += (
                abs(
                    sum(
                        x[j]
                        * (
                            y[(j + 1) % 3] * z[(j + 2) % 3]
                            - y[(j + 2) % 3] * z[(j + 1) % 3]
                        )
                        for j in range(3)
                    )
                )
                / 6
            )
    return vol


def primary():
    d = read("capacity.json")
    n = d["calibration_trials"]
    offer = d["n_offer"]
    check((n, offer, d["threshold"]) == (2**47, 2**22, 854), "frozen decoder")
    low = 1.0
    hi = 0.0
    for i, site in enumerate(d["routes"]["calibration"]):
        for j, line in enumerate(site):
            cal = line["calibration_words"]
            check(sum(cal) == n, "orthogonal control census")
            lower, upper = low_gain(cal, n)
            retain = d["gain_target"] / (sum(cal[1::2]) / n)
            check(same(retain, line["retain"]), "ordinary thinning")
            low = min(low, retain * lower)
            hi = max(hi, retain * upper)
            for z, hist in enumerate(line["conditional_native_words"]):
                k = sum(hist[1::2])
                m = sum(hist)
                check(
                    m == d["native_word_trials"]
                    and len(hist) == 2 ** len(d["routes"]["paths"][i]),
                    "complete setting words",
                )
                expected = line["gain"] * (2 / 3 if z == j // 3 else 1)
                check(
                    abs(k / m - expected) <= radius(k, m),
                    "native conditional calibration",
                )

    def divergence(q, p):
        return q * math.log(q / p) + (1 - q) * math.log((1 - q) / (1 - p))

    risk = max(
        math.exp(-offer * divergence(854 / offer, hi * 2 / 3)),
        math.exp(-offer * divergence(853 / offer, low)),
    )
    check(
        same(risk, d["routes"]["max_error_bound"]) and risk < 2.65e-7,
        "whole-family block decoding error",
    )
    errors = trials = 0
    for site in d["block_traces"]:
        for arm in site:
            for count in arm["marks"]:
                errors += int((count < 854) != (arm["x"] == arm["z"]))
                trials += 1
    check((errors, trials) == (0, 1536), "actual block counts")
    result = {}
    for p in d["panels"]:
        z = p["t"]
        name = p["name"]
        s = 0.0
        c = 0.0
        one = 0.0
        for i, b in enumerate(p["source_counts"]):
            check(sum(b["six"]) == d["label_trials"], "six-line census")
            s += entropy(b["six"])
            matrix = []
            for x, a in enumerate(b["truth_audit"]):
                n = sum(v[0] for v in a)
                check(n == d["blocks_per_challenge"], "truth audit total")
                matched = sum(
                    total - err if z == x else err for z, (total, err) in enumerate(a)
                )
                check(
                    matched == b["accept_by_challenge"][x],
                    "reconstruct blinded decoder",
                )
                matrix.append([matched, n - matched])
            c += information(matrix)
            one += information(
                [[k, d["line_trials"] - k] for k in b["single_offer_line_marks"]]
            )
        if name == "correlated":
            check(
                sum(p["joint_poles"]) == d["label_trials"], "joint coincidence census"
            )
            s += entropy(p["joint_poles"]) - sum(
                entropy(p["source_counts"][i]["six"]) for i in (0, 3)
            )
        check(
            same(c, p["capacity"])
            and same(s, p["entropy"])
            and same(one, p["single_offer_info"]),
            "independent instruments",
        )
        check(
            same(volume(p["stocks"]), 6.609699531427605),
            "same clock volume on all held arms",
        )
        slack = 12 * math.log(6) - s - c
        check(same(slack, p["slack"]), "observed regional slack")
        expected = 12 * math.log(6) - p["ideal_entropy"] - p["ideal_capacity"]
        check(
            abs(slack - expected)
            < p["slack_99"] + 12 * d["routes"]["capacity_uncertainty_per_site"],
            "signed saturation test",
        )
        result[(name, z)] = (s, c, p)
    s0, c0, ordinary = result[("ordinary", 0)]
    for h in (1 / 32, 1 / 64):
        s, c, low = result[("fixed_volume", -h)]
        sv, cv, high = result[("fixed_volume", h)]
        print(
            f"Fixed-volume ±{h:g}: measured entropy slope {(sv - s) / (2 * h):+.6f}, boundary information {(cv - c) / (2 * h):+.6f}."
        )
    for h in (-1 / 32, 1 / 32):
        s, c, p = result[("polarization", h)]
        delta = p["single_offer_info"] - ordinary["single_offer_info"]
        width = p["single_offer_99"] + ordinary["single_offer_99"]
        prices = d["ordinary_measured_line_price_99"]
        change = (
            min(price * (delta + sign * width) for price in prices for sign in (-1, 1))
            + s
            - s0
        )
        error = p["entropy_99"] + ordinary["entropy_99"]
        check(
            change > error,
            "ordinary single-offer price fails on the held polarization source",
        )
    print(
        f"Retained sector decoder. {trials} native block traces, {errors} errors; simultaneous probability bound {risk:.3g}."
    )


def joint_and_timing():
    full = read("joint.json")
    a, b = full["arms"]
    info = []
    for r in (a, b):
        table = [cols(x) for x in r["audit_xzy"]]
        check(
            table == r["challenge_answers"]
            and all(sum(z) == full["blocks_per_challenge"] for z in table),
            "four-message responses",
        )
        for x, y in zip(table, r["permuted"]):
            check(
                sum(x) == sum(y)
                and x[1] + x[3] == y[1] + y[3]
                and x[2] + x[3] == y[2] + y[3],
                "shuffle preserves marginals",
            )
        check(
            same(information(table), r["pair_info"])
            and same(information(r["permuted"]), r["permuted_info"]),
            "two-reader information",
        )
        check(
            same(I_source(r["audit_xzy"]), r["source_info_retaining_challenge"]),
            "source information given challenge",
        )
        check(
            same(entropy(r["material36"]), r["source_entropy"]),
            "joint material entropy",
        )
        info.append(information(table))
    print(
        f"Joint capacity change {info[1] - info[0]:+.6f} nats; material entropy {b['source_entropy'] - a['source_entropy']:+.6f}; paired-reply shuffle {information(b['permuted']):.6f}."
    )
    t = read("time.json")
    for row in t["rows"]:
        by_gateway = {0: 0, 8: 0, 10: 0}
        value = 0.0
        source = 0.0
        for s in row["sites"]:
            by_gateway[s["gateway"]] += s["offers"]
            value += information([cols(v) for v in s["audit_xzy"]])
            source += I_source(s["audit_xzy"])
        check(
            all(v == 2**22 for v in by_gateway.values())
            and row["slots_per_gateway"] == 3 * 2**22,
            "fixed gateway clock budget",
        )
        check(
            row["used_native_seam_slots"] + row["empty_slots"] == 9 * 2**22,
            "padding and clock slots",
        )
        check(
            same(value, row["information"])
            and same(source, row["source_info_retaining_challenges"]),
            "both reader ledgers",
        )
    o = [r for r in t["rows"] if r["source"] == "ordinary"]
    x, y, _ = o
    check(
        y["information"] - y["information_99"] > x["information"] + x["information_99"],
        "distinct results on identical timed cut",
    )
    print(
        "Same timed physical cut, three ordinary assignments:",
        ", ".join(f"{r['information']:.6f}" for r in o),
        "nats.",
    )
    check(
        all(
            r["challenge_information"] > 0.67
            and r["information_about_first_tag_given_challenge"] < 0.00001
            for r in t["refreshed"]
        ),
        "refreshed-tag sham",
    )


def transport():
    d = read("transport.json")
    a, b = d["arms"]
    for arm in (a, b):
        for r in arm["epochs"].values():
            check(
                sum(r["total_histogram"]) == d["n"]
                and sum(k * n for k, n in enumerate(r["total_histogram"]))
                == sum(r["orthogonal_to_quiet"]),
                "trajectory histogram",
            )
            check(
                r["first_sector"]
                == ([8192] + [0] * 11 if arm["perturbed"] else [0] * 12),
                "localized modular tag",
            )
    seen = b["epochs"]["12"]["orthogonal_to_quiet"][3]
    check(
        seen == 5759 and sum(a["epochs"]["12"]["orthogonal_to_quiet"]) == 0,
        "antipodal release control",
    )
    print(
        f"Unforced transport: {seen}/8192 antipodal polarization detections, zero transported ordinary tags."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--full",
        action="store_true",
        help="also reacquire through the native law and compile Lean",
    )
    arg = parser.parse_args()
    receipt = read("RECEIPT.json")
    for name, digest in receipt["study_files"].items():
        check(
            hashlib.sha256((HERE / name).read_bytes()).hexdigest() == digest,
            f"frozen study file {name}",
        )
    if arg.full:
        for name, digest in receipt["rer_primary_inputs"].items():
            check(
                hashlib.sha256((HERE.parents[6] / name).read_bytes()).hexdigest()
                == digest,
                f"RER primary input {name}",
            )
    for doc, name in (
        ("DESIGN.md", "protocol.json"),
        ("JOINT_DESIGN.md", "joint-protocol.json"),
        ("TIME_DESIGN.md", "time-protocol.json"),
    ):
        check(
            hashlib.sha256((HERE / doc).read_bytes()).hexdigest()
            == read(name)["sha256"],
            "protocol hash",
        )
    primary()
    joint_and_timing()
    transport()
    if arg.full:
        for script in ("capacity", "joint_and_time", "transport", "check_lean"):
            subprocess.run(
                [sys.executable, "-B", str(HERE / (script + ".py"))],
                cwd=HERE,
                check=True,
            )
    print("All regional-capacity checks passed.")


if __name__ == "__main__":
    main()
