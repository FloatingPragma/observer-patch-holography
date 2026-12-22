"""Decode spatial and charge-tagged ternary measurements using original-start counts."""

import argparse
import gzip
import json
from math import sqrt, log
from pathlib import Path

HERE = Path(__file__).resolve().parent


def signed_radius(n):
    return sqrt(2 * log(2 * 32768 / 0.01) / n)


def read(bank):
    assert len(bank) == 4 * 2 * 4 * 3 * 3 and all(
        isinstance(x, int) and x >= 0 for x in bank
    )
    strata = {}
    for i, n in enumerate(bank):
        x, y = (i // 3) % 3 - 1, i % 3 - 1
        label = (i // 9) % 4
        h = (i // 36) % 2
        m = i // 72
        if label not in (1, 2):
            assert n == 0
            continue
        marked, clear = (x, y) if label == 2 else (y, x)
        key = (m, h, int(label == 1))
        row = strata.setdefault(key, [0, 0, 0, 0])
        for j, val in enumerate((1, marked, clear, y)):
            row[j] += n * val
    return strata


def decode(packet):
    assert len(packet["sources"]) == 22 and packet["starts"] == 2**20
    pooled = {}
    ranges = {arm: [] for arm in ("native", "orbital_transfer", "stock_swap")}
    raw_means = []
    radii = []
    count = 0
    for source, banks in packet["sources"].items():
        for k, draws in banks.items():
            arm, prepared, axis = k.split("/")
            for bank in draws:
                n = packet["starts"]
                assert sum(bank) == n
                count += n
                rows = read(bank)
                both = 0
                totals = [0, 0, 0]
                for (m, h, land), (s, marked, clear, y) in rows.items():
                    if s == 0:
                        continue
                    assert (m == 3) == (prepared == "0")
                    hand = m - 1 if prepared == "1" else 0
                    gain = 1.0 if arm != "orbital_transfer" else 0.5
                    expectation = hand if axis == "0" else 0
                    assert abs(marked / s - gain * expectation) <= signed_radius(s)
                    assert abs(clear / s - (1 - gain) * expectation) <= signed_radius(s)
                    if m in (0, 2):
                        both += s
                        for j, v in enumerate((marked, clear, y)):
                            totals[j] += hand * v
                if prepared == "0":
                    raw_means.append(
                        max(
                            abs(sum(v[k] for v in rows.values()) / n) for k in (1, 2, 3)
                        )
                    )
                if prepared == "1" and axis == "0":
                    if not both:
                        continue
                    val = [v / both for v in totals]
                    assert abs(val[2] - 0.5) <= signed_radius(both)
                    ranges[arm].append(val)
                    radii.append(signed_radius(both))
                    t = pooled.setdefault(arm, [0, 0, 0, 0])
                    for j, v in enumerate([both, *totals]):
                        t[j] += v
    return {
        "sources": len(packet["sources"]),
        "all_original_starts": count,
        "handed_axis_pooled_enrollment_and_sums": pooled,
        "source_station_ranges_marked_clear_geographical_neighbor": {
            arm: [[min(r[j] for r in v), max(r[j] for r in v)] for j in range(3)]
            for arm, v in ranges.items()
        },
        "handed_axis_source_station_results": {
            arm: len(v) for arm, v in ranges.items()
        },
        "max_simultaneous_handed_halfwidth": max(radii),
        "max_unprepared_abs_signed_read": max(raw_means),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    opts = parser.parse_args()
    report = decode(json.loads(gzip.decompress((HERE / "counts.json.gz").read_bytes())))
    dest = HERE / "results.json"
    if opts.write:
        dest.write_text(json.dumps(report, indent=2) + "\n")
    elif json.loads(dest.read_bytes()) != report:
        raise ValueError("Receiver findings changed")
    print(json.dumps(report, indent=2))
