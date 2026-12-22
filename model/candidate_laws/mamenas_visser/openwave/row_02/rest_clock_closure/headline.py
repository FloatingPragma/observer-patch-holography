"""Independent, read-only decoder. CPython 3.10+, no model imports."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
PORTS = (1, 2, 4, 10)
BUDGET = 32768
ERROR = 0.01
LEDGER_SHA = "9534a33d83407549cd1a35b089a22bf3e25b9bdb349e81b9fa6f538163aeb07f"


def level_table(table):
    assert len(table) == 3 and all(len(row) == 3 for row in table)
    assert all(isinstance(n, int) and n >= 0 for row in table for n in row)
    return sum(sum(row) for row in table), sum(
        k * row[k] for row in table for k in range(3)
    )


def read_native(table, shots):
    count = gain = 0
    signed = [0, 0]
    assert len(table) == 2 and all(len(second) == 8 for second in table)
    for first, second in enumerate(table):
        for code, terminal in enumerate(second):
            n, g = level_table(terminal)
            count += n
            gain += g
            parity = 1 if first == (code & 1) else -1
            for k in (1, 2):
                signed[k - 1] += parity * (terminal[0][k] + terminal[k][0])
    assert count == shots
    return gain / shots, [z / shots for z in signed]


def intersect(bounds, center, radius, period):
    low, high = bounds
    first = math.ceil((low - center - radius) / period)
    last = math.floor((high - center + radius) / period)
    assert first == last, (
        "clock data did not resolve a unique representative in the chosen interval"
    )
    center += first * period
    return max(low, center - radius), min(high, center + radius)


def decode():
    raw = gzip.decompress((HERE / "counts.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == LEDGER_SHA
    ledger = json.loads(raw)
    n = ledger["shots_per_table"]
    assert n == 2**22 and ledger["word_per_radar_time"] == 64
    # Each original-start native sign score is in [-1,1]; receiver gain is in [0,2].
    # One Hoeffding halfwidth serves both. Paired intervals use no independence assumption.
    eps = math.sqrt(2 * math.log(2 * BUDGET / ERROR) / n)
    labs, gains, compare_counts, launches = [], [], 0, 0
    for lab in ledger["labs"]:
        spacings = {int(s): b for s, b in lab["optical_intervals"].items()}
        lab_results = []
        for item in lab["sources"]:
            port = item["port"]
            single = [
                level_table(item[key]) for key in ("single_native", "single_coherent")
            ]
            assert all(c == n for c, _ in single)
            assert abs(single[0][1] - single[1][1]) / n < 2 * eps
            launches += 2 * n
            compare_counts += 2
            observed = {}
            for s in item["settings"]:
                standard, wait, phase = [
                    s[k] for k in ("standard", "wait", "phase_quarters")
                ]
                name = standard, wait, phase
                assert name not in observed
                gain, parity = read_native(s["native"], n)
                total, coherent = level_table(s["coherent"])
                assert total == n
                observed[name] = (gain, parity, coherent / n)
                gains.append(gain)
                compare_counts += 4
                launches += 2 * n
            assert set(observed) == {
                (s, t, c) for s in PORTS for t in (0, 1, 8) for c in range(4)
            }
            passed, delta = [], {}
            first = sum(spacings[PORTS[0]]) / 2
            bounds = (first - math.pi, first + math.pi)
            phases = {}
            for std, (low, high) in spacings.items():
                middle = (low + high) / 2
                all_match = True
                for wait in (1, 8):
                    for k in (1, 2):
                        x, y = [
                            (
                                observed[std, wait, c][1][k - 1]
                                - observed[std, wait, c + 2][1][k - 1]
                            )
                            / 2
                            for c in (0, 1)
                        ]
                        d = math.asin(math.sqrt(2) * eps / math.hypot(x, y))
                        phase = math.atan2(y, x)
                        phases[wait, k, std] = (
                            middle + phase / (k * wait),
                            d / (k * wait) + (high - low) / 2,
                        )
                        all_match &= abs(phase) <= d + k * wait * (high - low) / 2
                if all_match:
                    passed.append(std)
                delta[std] = observed[std, 8, 0][2] - observed[std, 8, 2][2]
            for (wait, k, std), (center, radius) in sorted(phases.items()):
                bounds = intersect(bounds, center, radius, math.tau / (k * wait))
            assert passed == [port]
            assert max(bounds[0], spacings[port][0]) <= min(
                bounds[1], spacings[port][1]
            )
            assert 1 - 2 * eps <= delta[port] <= 1 + 2 * eps
            lab_results.append(
                {
                    "port": port,
                    "matching_standard": passed[0],
                    "frequency_radians_per_round_trip": list(bounds),
                    "optical_interval": spacings[port],
                    "native_mean_received_rungs": [
                        min(v[0] for v in observed.values()),
                        max(v[0] for v in observed.values()),
                    ],
                    "coherent_phase_flip_difference_matched": delta[port],
                }
            )
        labs.append({"station": lab["station"], "sources": lab_results})
    assert compare_counts <= BUDGET and max(abs(v - 0.5) for v in gains) < eps
    assert launches == 2 * (2 + 2 * 48) * 4 * n
    return {
        "original_starts": launches,
        "finite_count_family": 1 - ERROR,
        "count_means_reserved": BUDGET,
        "count_means_used": compare_counts,
        "radius_rungs_or_signed_mean": eps,
        "native_mean_received_rungs_across_all_settings": [min(gains), max(gains)],
        "labs": labs,
        "ledger_uncompressed_sha256": LEDGER_SHA,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="write the first summary, refusing overwrite",
    )
    options = parser.parse_args()
    result = decode()
    data = (json.dumps(result, sort_keys=True, indent=2) + "\n").encode()
    if options.write:
        with (HERE / "results.json").open("xb") as dest:
            dest.write(data)
    elif (HERE / "results.json").read_bytes() != data:
        raise ValueError("summary differs from independent count calculation")
    print(json.dumps(result, indent=2))
