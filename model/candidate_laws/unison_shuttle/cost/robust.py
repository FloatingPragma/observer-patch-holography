"""Supporting lower limits with one fixed price mixture per settlement."""

import json
from math import erfc, fsum, sqrt
from pathlib import Path

from .. import records

HERE = Path(__file__).parent
SCORE = 5.0
METERS = ("joint", "opening", "loop")


def bound(rows, meter):
    """An envelope for the mean, allowing arbitrary within-start correlation."""
    pairs = [(row["first"][meter], row["mid"][meter]) for row in rows]
    n = len(pairs)
    estimate = fsum(min(x["value"], y["value"]) for x, y in pairs) / n
    error = sqrt(fsum(max(x["se"], y["se"]) ** 2 for x, y in pairs)) / n
    gradient = fsum(row["gauss"] for row in rows) / n
    return dict(
        mean_minimum=estimate,
        error_cap=error,
        lower=estimate - SCORE * error,
        gradient=gradient,
        circulating_lower=estimate - SCORE * error - gradient,
    )


def run():
    source = HERE / "result.json"
    data = json.loads(source.read_bytes())
    panels = {}
    for panel, pin in data["manifests"].items():
        manifest = HERE.parent / panel / "sample" / "manifest.json"
        if records.booking.digest(manifest) != pin:
            raise ValueError("changed sample")
        names = [k.split("/")[1] for k in json.loads(manifest.read_bytes())["cases"]]
        rows = [data["cases"][k] for k in names if "first" in data["cases"][k]]
        if not rows or len(rows) != data["panels"][panel]["eligible"]:
            raise ValueError("eligibility mismatch")
        panels[panel] = dict(
            starts=len(names),
            eligible=len(rows),
            **{meter: bound(rows, meter) for meter in METERS},
        )
    return dict(
        result=records.booking.digest(source),
        score=SCORE,
        family_tail=len(METERS) * len(panels) * erfc(SCORE / sqrt(2)) / 2,
        panels=panels,
    )


if __name__ == "__main__":
    (HERE / "robust.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
