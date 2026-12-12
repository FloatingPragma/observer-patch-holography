"""Three-area comparison independent of constant area gains and affine log drift."""

from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def det_interval(Y, error):
    (a, b), (c, d) = (list(map(F, row)) for row in Y)
    det = a * d - b * c
    margin = error * sum(map(abs, (a, b, c, d))) + 2 * error**2
    assert det > margin
    return det - margin, det, det + margin


def read():
    src = json.loads((HERE / "records.json").read_bytes())["electric"]
    first, middle, last = [
        det_interval(m, F(src["per_entry_error"]))
        for m in src["normalized_matrices"][:3]
    ]
    assert min(first[0], last[0]) > middle[2]
    ratio = first[1] * last[1] / middle[1] ** 2
    lower = first[0] * last[0] / middle[2] ** 2
    assert lower > 111
    return dict(
        release=src["release"],
        manifests=src["manifests"],
        per_entry_error=src["per_entry_error"],
        determinant_intervals=[[str(x) for x in m] for m in (first, middle, last)],
        outside_product_over_middle_squared=str(ratio),
        minimum_ratio=str(lower),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
