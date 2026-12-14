"""Necessary first-order area readings. Integer inputs in millionths of a nat."""

from hashlib import sha256
import json
from pathlib import Path

from . import compact_action as caps
from ..row_27 import direct_marks as marks

OUT = Path(__file__).with_suffix(".json")
NUMERICAL = 110
RESIDUAL = 4000


def bounds(n, same, opposite):
    assert min(same, opposite) > NUMERICAL
    delta = opposite - same
    allowance = 2 * (NUMERICAL + RESIDUAL)
    return dict(
        faces=n,
        source=[same, opposite],
        saturated_upper=[NUMERICAL - same, NUMERICAL - opposite],
        stationary_same_minus_opposite=[delta - allowance, delta + allowance],
        twice_shared_response_error_floor=abs(delta) - 2 * NUMERICAL,
    )


def read():
    raw = [f.OUT.read_bytes() for f in (caps, marks)]
    data, tags = map(json.loads, raw)
    assert data["source"] == tags["source"]
    assert data["flux_pair_sha256"] == tags["flux_pair_sha256"]
    assert data["impulses"][2:] == [[1, 1], [1, -1]]
    rows = [
        bounds(len(ids), *row[2:])
        for ids, row in zip(data["faces"], data["slopes_millionths"], strict=True)
    ]
    return dict(
        source=data["source"],
        compact_action_sha256=sha256(raw[0]).hexdigest(),
        direct_marks_sha256=sha256(raw[1]).hexdigest(),
        units="millionths of a nat per unit perturbation",
        order=["same", "opposite"],
        source_allowance=NUMERICAL,
        stationary_allowance_per_arm=RESIDUAL,
        requirements=rows,
        measured_proper_area=None,
        measured_proper_volume=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
