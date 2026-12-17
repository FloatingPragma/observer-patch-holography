"""Does the unlabelled receiver predict the independent spatial record?"""

import json
from math import pi, sin
from pathlib import Path

from . import station_ratio as station
from . import untagged as u

OUT = Path(__file__).with_suffix(".json")
EPS = 0.0004


def flux(lo, hi, n, change):
    """Per bank only the first two inverse choices and terminal pairs enter."""
    a, b = [(sum(y[:2]) - sum(x[:2])) / n for x, y in zip(lo[:2], hi[:2], strict=True)]
    inner, outer = (2 * a - b) / (3 * change), (a + b) / (3 * change)
    return (inner, outer)


def report():
    raw = json.loads(u.OUT.read_bytes())
    spatial = json.loads(station.PROJECTION.read_bytes())
    for key in ("manifest", "extract"):
        assert spatial["registration"][key] == raw[key]
    t = spatial["step"]
    assert t == 1 / 16 and spatial["scale"] == 24
    k = sin(pi / 24) / (pi / 24)
    out = {}
    for group in ("load", "transfer"):
        arms = {
            row["sign"]: row["sharp"] for row in raw["cases"] if row["mode"] == group
        }
        source = flux(arms[-1], arms[1], raw["offers_per_bank"], t)
        records = spatial["records"][group]
        widths = (2 * EPS / t, 4 * EPS / (3 * t))
        out[group] = [
            {
                "settings": list(pair),
                "unscaled_source": amount,
                "prediction": k * amount,
                "sampling_radius": k * error + 1e-12,
                "spatial": record["corrected"],
                "spatial_radius": record["halfwidth"],
            }
            for pair, amount, error, record in zip(
                ((4, 8), (14, 18)), source, widths, records["intervals"], strict=True
            )
        ]
    return {
        "manifest": raw["manifest"],
        "extract": raw["extract"],
        "spatial_source_sha256": spatial["source_sha256"],
        "cases": out,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
