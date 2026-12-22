"""Independent standard-library decoder for the uncorrected native experiments."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHA = "dd2afd2f0c170d4a257db782c0a34deb777b5f7b1535e01259801b099ff79fba"
BUDGET = 32768


def product(x, y):
    values = [a * b for a in x for b in y]
    return min(values), max(values)


def terminal_reads(table, n):
    hot = upper = rungs = total = 0
    assert len(table) == 2 and all(len(codes) == 8 for codes in table)
    for codes in table:
        for matrix in codes:
            assert len(matrix) == 3 and all(len(row) == 3 for row in matrix)
            for d, row in enumerate(matrix):
                for k, count in enumerate(row):
                    assert isinstance(count, int) and count >= 0
                    total += count
                    hot += (d > 0) * count
                    upper += (d == 2) * count
                    rungs += k * count
    assert total == n
    return hot / n, upper / n, rungs / n


def decode():
    raw = gzip.decompress((HERE / "bare-counts.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == SHA
    data = json.loads(raw)
    n = data["shots_per_table"]
    assert n == 2**22
    eps = math.sqrt(2 * math.log(2 * BUDGET / 0.01) / n)
    labs, starts, terms = [], 0, 0
    for lab in data["labs"]:
        results = []
        for source in lab["sources"]:
            port = source["port"]
            h = lab["optical_intervals"][str(port)]
            cold, axial, up = source["initial_donor"]
            assert cold + axial + up == n
            initial_hot, initial_up = (axial + up) / n, up / n
            starts += n
            terms += 2
            by_setting = {}
            for row in source["settings"]:
                key = (
                    row["standard"],
                    row["wait"],
                    row["phase_quarters"],
                    row["reverse"],
                )
                assert key not in by_setting
                by_setting[key] = terminal_reads(row["native"], n)
                starts += n
                terms += 3
            assert set(by_setting) == {
                (s, t, c, r)
                for s in (1, 2, 4, 10)
                for t in (0, 1, 8)
                for c in range(4)
                for r in (False, True)
            }
            lows, highs = [], []
            for (std, t, c, r), (hot, upper, rungs) in by_setting.items():
                if std != port:
                    continue
                a, b = hot - initial_hot, upper - initial_up
                # Each hot/upper difference uses two [0,1] means, each with halfwidth eps/2.
                # Mean rungs is in [0,2], with halfwidth eps. Treat donor upper gap and receiver spacing as
                # separately uncertain, even when the reported calibration intervals coincide.
                alo, ahi = a - eps, a + eps
                assert ahi < 0 or alo > 0, "the seen loss does not resolve a finite gap"
                upper_cost = product(h, (b - eps, b + eps))
                receiver_gain = product(h, (rungs - eps, rungs + eps))
                total = (
                    upper_cost[0] + receiver_gain[0],
                    upper_cost[1] + receiver_gain[1],
                )
                gap_bounds = product((-total[1], -total[0]), (1 / ahi, 1 / alo))
                lows.append((gap_bounds[0], (t, c, r)))
                highs.append((gap_bounds[1], (t, c, r)))
            lo, hi = max(lows), min(highs)
            flip = [
                by_setting[port, 8, 0, r][2] - by_setting[port, 8, 2, r][2]
                for r in (False, True)
            ]
            results.append(
                {
                    "port": port,
                    "joint_lower_requirement": lo[0],
                    "from_wait_phase_reverse_lower": lo[1],
                    "joint_upper_requirement": hi[0],
                    "from_wait_phase_reverse_upper": hi[1],
                    "common_passive_gap_exists_within_outer_bounds": lo[0] <= hi[0],
                    "receiver_rung_range_all_standards": [
                        min(v[2] for v in by_setting.values()),
                        max(v[2] for v in by_setting.values()),
                    ],
                    "phase_flip_rung_changes_at_matched_8": flip,
                }
            )
        labs.append({"station": lab["station"], "sources": results})
    assert terms <= BUDGET and starts == 2 * 4 * (96 + 1) * n
    return {
        "ledger_uncompressed_sha256": SHA,
        "original_starts": starts,
        "count_means_used": terms,
        "count_means_reserved": BUDGET,
        "finite_count_family": 0.99,
        "radius_rungs_or_probability_difference": eps,
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="record first summary")
    cli = parser.parse_args()
    report = decode()
    data = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode()
    if cli.write:
        with (HERE / "bare-results.json").open("xb") as f:
            f.write(data)
    elif data != (HERE / "bare-results.json").read_bytes():
        raise ValueError("summary differs from bare-contact counts")
    print(data.decode(), end="")
