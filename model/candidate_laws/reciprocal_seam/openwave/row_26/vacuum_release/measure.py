"""Vacuum response of a freely exchanged four-position probe."""

import argparse
from math import sin
import json

import numpy as np

from ...receipts import matches
from .boundary import HEIGHT, result
from .sphere import HERE, compute


def collective(tag):
    """An equal-velocity impulse defines the inertial centroid."""
    light, heavy, neutral = [tag[k] for k in ("1", "-3", "0")]
    m = 3 / light["mobility"] + 1 / heavy["mobility"]
    force = (
        3 * light["inward"] / light["mobility"] + heavy["inward"] / heavy["mobility"]
    )
    return dict(
        inertia=m,
        inward=force / m,
        inward_plus_vacancy=force / (m + 1 / neutral["mobility"]),
    )


def clean(data):
    if isinstance(data, dict):
        return {k: clean(v) for k, v in data.items()}
    if isinstance(data, (list, tuple)):
        return [clean(v) for v in data]
    if isinstance(data, float):
        return float(f"{data:.9g}")
    if isinstance(data, np.integer):
        return int(data)
    return data


def run():
    flat = result()
    for row in flat["measurements"]:
        row["neutral_single_cloud"] = collective(row["tags"])
    source = [compute(k) for k in (3, 4)]
    for s in source:
        for k in ("1", "-3"):
            assert all(r["toward_row"][k] > 0 for r in s["matched"]["row"])
        for name, chart in s["charts"].items():
            for bank in chart["traces"]:
                for q, test in bank["readings"].items():
                    a = 2 * test["shift"] / bank["time"] ** 2
                    i = bank["packet"][0]
                    (entry,) = [
                        z for z in chart["readings"].values() if z["packet"][0] == i
                    ]
                    forecast = -entry["tags"][q]["inward"]
                    test.update(acceleration=a, initial=forecast)
                    assert abs(a - forecast) < 0.02 * abs(forecast) + 1e-11
    return clean(
        dict(
            height=HEIGHT,
            hand_switch_probability=sin(1 / 64) ** 2,
            flat=flat,
            spheres=source,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    result_data = run()
    if args.verify:
        assert matches(HERE / "measurements.json", result_data)
        print(
            "Verified c5 overlaps, impulse, release, compact contact and extended row."
        )
    else:
        print(json.dumps(result_data, indent=2, allow_nan=False))
