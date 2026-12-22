"""Reduce the saved original-start counts without an instrument implementation."""

from collections import defaultdict
import gzip
from hashlib import sha256
import json
from math import cos, log, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read():
    with gzip.open(HERE / "records.json.gz", "rt") as source:
        data = json.load(source)
    assert len(data["stations"]) == 2
    assert (
        sha256((HERE / "formation.json").read_bytes()).hexdigest()
        == data["formation_sha256"]
    )
    summary = {}
    for station in data["stations"]:
        case_summary = {}
        for name, case in station["cases"].items():
            posted = case["posted_counts"]
            assert sum(map(sum, posted)) == data["shots"]
            assert all(sum(row[11:]) == 0 for row in posted)
            contrasts = defaultdict(list)
            for (gateway, twist, quadrature, flag), bank in zip(
                data["settings"], case["banks"], strict=True
            ):
                assert sum(map(sum, bank["counts"])) == data["shots"]
                hit = score = 0
                for work, table in enumerate(bank["counts"]):
                    for slot, n in enumerate(table[11:]):
                        if n:
                            assert ((slot // 2) % 5 > 0) == flag
                            if name.startswith("writer/"):
                                assert (
                                    work == 1
                                )  # Coded odd outcome of the original writer.
                        hit += n
                        score += n if (slot % 2) == ((slot // 10) % 2) else -n
                assert hit == bank["arrivals"] and hit > 0
                y = score / hit
                e = sqrt(2 * log(2 * 65536 / 0.01) / hit) + 2e-12
                target = (
                    0
                    if flag
                    else (cos if quadrature == "X" else sin)(2 * pi * twist / 3)
                )
                assert abs(y - target) <= e
                assert abs(y - bank["sign_mean"]) < 2e-15
                contrasts[twist, quadrature, flag].append((gateway, y, e))

            def values(flag, quadrature, twists):
                return [
                    res for t in twists for _, *res in contrasts[t, quadrature, flag]
                ]

            y_twist = values(False, "Y", (-1, 1))
            y_flagged = values(True, "Y", (-1, 0, 1))
            case_summary[name] = {
                "coherent_twist_min_abs_Y": min(abs(y) - e for y, e in y_twist),
                "flagged_max_abs_Y": max(abs(y) + e for y, e in y_flagged),
                "max_gateway_only_change": max(
                    max(y + e for _, y, e in bank) - min(y - e for _, y, e in bank)
                    for bank in contrasts.values()
                ),
                "min_arrivals": min(row["arrivals"] for row in case["banks"]),
                "max_radius": max(e for bank in contrasts.values() for _, _, e in bank),
            }
        summary[str(station["writer_station"])] = case_summary
    return summary


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
