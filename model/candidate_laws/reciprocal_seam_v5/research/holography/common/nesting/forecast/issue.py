"""Extrapolate from two old radial responses only, with no exposure changes."""

import json
from hashlib import sha256
from pathlib import Path

from .. import compare

HERE = Path(__file__).resolve().parent
EXTRA = (compare.F(21, 10), compare.F(12, 5))
RADII = (*compare.RADII, *EXTRA)


def forecast(a, b, u, v, r):
    return float(
        (b * v * (r * r - a * a) - a * u * (r * r - b * b)) / (r * (b * b - a * a))
    )


def issue():
    table = (HERE.parent / "propagation/records.json").read_bytes()
    source = json.loads(table)["passing"]
    forecasts = []
    for item in source:
        q, p = item["s"][-2:]
        forecasts.append(
            {
                "case": item["case"],
                "expected": [round(forecast(*RADII[2:4], q, p, z), 11) for z in EXTRA],
            }
        )
    assert len(forecasts) == 113
    return {
        "source_sha256": sha256(table).hexdigest(),
        "plan_sha256": sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        "radii": list(map(str, RADII)),
        "extra": [compare.sites_at(r) for r in EXTRA],
        "forecasts": forecasts,
    }


if __name__ == "__main__":
    data = issue()
    (HERE / "issued.json").write_text(json.dumps(data, indent=2) + "\n")
    print(data["extra"], [x for x in data["forecasts"] if 340 in x["case"]])
