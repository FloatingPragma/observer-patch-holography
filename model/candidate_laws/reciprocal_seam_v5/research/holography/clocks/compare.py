"""Cross-clock calibration and held return inequalities. See README for hypotheses."""

import argparse
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

from . import diamonds
from .readings import CAMPAIGN, HERE, JOB, RUN, B, C, project, registration, require

INPUT = HERE / "counts.json"
OUTPUT = HERE / "results.json"


def transfer(intervals, limits, d):
    tests = []
    for i, j in combinations(limits, 2):
        # Use both orientations. A gain for each receiver cancels.
        for a, b in ((i, j), (j, i)):
            gap = d[a, b]
            require(64 + gap <= limits[b] and 4096 + gap <= limits[a], "held arrival")
            u, v = intervals[str(a)], intervals[str(b)]
            ratios = [
                F(u["64"][k] * v["4096"][k], v["65"][k] * u["4097"][k]) for k in [0, 1]
            ]
            tests.append([a, b, gap, *map(str, ratios)])
    return {
        "columns": ["first", "second", "delay", "point_ratio", "pair_ratio"],
        "tests": tests,
        "failed_orientations": [sum(F(t[k]) >= 1 for t in tests) for k in [3, 4]],
    }


def weighted_margin(m, l, u, v, p):
    """Coefficients of twice the quadratic residual on each pair of counters."""

    def matrix(i, j):
        return (p[i] - u[i]) * l[j] - (v[i] - u[i]) * m[j]

    return [(matrix(i, j) + matrix(j, i), i, j) for i in range(9) for j in range(i, 9)]


def optical(rows, gates, d, limit):
    m = (limit - 2 * d) // 2
    k = lambda i: rows[str(i)]
    a, b, u, v = k(m), k(2 * m), k(2 * d), k(limit)
    out = []
    for n, weighted in zip(gates, [False, True], strict=True):
        if weighted:
            current = min(weighted_margin(a, b, u, v, k(n)))
            prior = min(
                t for t in weighted_margin(a, b, u, v, k(n - 1)) if t[1] == t[2]
            )
        else:

            def score(index):
                return (sum(k(index)) - sum(u)) * sum(b) - (sum(v) - sum(u)) * sum(a)

            current, prior = (score(n),), (score(n - 1),)
        require(prior[0] < 0 < current[0], "clock threshold")
        earliest, latest = n - d + 1, m + d - 1
        midpoint = (earliest + latest) // 2
        out.append(
            {
                "weighting": "by port and load" if weighted else "equal per report",
                "latest_return_bound": n,
                "witness_below": list(prior),
                "strict_lower_margin": list(current),
                "missing_remote_versions": [earliest, latest],
                "minimum_extra_relations": latest - earliest + 1,
                "held_remote": midpoint,
                "minimum_advance": min(m + d - midpoint, midpoint + d - n),
            }
        )
    p = k(m + 2 * d - 2)
    A = min(F(p[i] - u[i], a[i]) for i in range(9))
    B2 = max(F(v[i] - p[i], b[i] - a[i]) for i in range(9))
    require(A > F(5) and B2 < F(3) and A * 20**2 > B2 * 28**2, "secant separation")
    return {
        "central": C,
        "remote": B,
        "distance_threshold": d,
        "launches": [0, m, 2 * m],
        "positive_relays": [[s, s + d, s + 2 * d] for s in [0, 2 * m]],
        "middle_misses": [m, m + d - 1, m + 2 * d - 2],
        "equal_weight_secants": [
            str(F(sum(p) - sum(u), sum(a))),
            str(F(sum(v) - sum(p), sum(b) - sum(a))),
        ],
        "arbitrary_weight_secants": [str(A), str(B2)],
        "arrival_limits": out,
    }


def build(source):
    _, hist, d, pin = registration()
    require(
        (
            source["campaign_sha256"],
            source["campaign"],
            source["manifest_sha256"],
            source["run"],
        )
        == (CAMPAIGN, JOB, pin, RUN),
        "registration",
    )
    limits = {a: r["productive_ticks"] for a, r in hist.items()}
    rows = source["intervals"]
    return {
        "manifest_sha256": pin,
        "scope": "Counts inferred from the protected dependencies. Proper volume and prompt optical access are conditional. No elapsed time supplied by the archive.",
        "diamonds": {
            str(a): diamonds.compare(rows[str(a)], limits[a] // 64)
            for a in sorted(limits)
        },
        "transfer": transfer(rows, limits, d),
        "echo": optical(
            source["central_ingress_then_load"], source["crossings"], d[C, B], limits[C]
        ),
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument(
        "--journals", type=Path, help="Directory of the seven receiver histograms"
    )
    mode.add_argument(
        "--cdn", action="store_true", help="Read the seven public histograms"
    )
    p.add_argument(
        "--write", action="store_true", help="Write both receipts from source logs"
    )
    args = p.parse_args()
    if args.cdn or args.journals:
        readings = project(args.journals)
    elif args.write:
        p.error("--write requires --journals or --cdn")
    else:
        readings = json.loads(INPUT.read_bytes())
    result = build(readings)
    for file, data in [(INPUT, readings), (OUTPUT, result)]:
        raw = (json.dumps(data, indent=2, allow_nan=False) + "\n").encode()
        if args.write:
            file.write_bytes(raw)
        else:
            require(file.read_bytes() == raw, file)
    print(JOB, result["manifest_sha256"], "seven receivers verified")
    print(
        "Receiver 0 · billionths of volume error",
        result["diamonds"][str(C)]["points_4d_de_sitter"],
    )
    print("Cross-clock failures", result["transfer"]["failed_orientations"])


if __name__ == "__main__":
    main()
