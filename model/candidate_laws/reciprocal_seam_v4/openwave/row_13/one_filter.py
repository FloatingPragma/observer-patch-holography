"""Recheck the twenty-sweep price and sign comparisons after one extra pass."""

from hashlib import sha256
import json
from pathlib import Path

from . import filtered_split as f
from . import protected_split as p

# The same binary instruments, in millionths. Only the release changes.
SUCCESS = 971000
LIMITS = dict(
    static=81250,
    visited=86500,
    all_even=791000,
    adjacent_even=80700,
    return_after_even=301000,
    return_after_adjacent_even=5000,
    determinants=2700,
    nine_seats_even=7000,
)


def read(mounted=False):
    chart = p.e.m.route(12, mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    ref = json.loads(raw)
    assert all(ref[k] == val for k, val in chart.items())
    assert ref["manifest"] == p.e.m.source(mounted)[0]["manifest_sha256"]
    assert chart["layers"] == list(map(list, p.LAYERS))
    assert f.ANGLE == 1.82 and ref["filter_minimum"] > 0.688
    data, launch = p.layout()
    prices = tuple(p.costs(data))
    a = p.prepare(data, launch, prices)[0]
    # fourth_bank applies one pass to whatever release it is given, here A.
    y = f.fourth_bank(data, a)
    return dict(
        **chart,
        manifest=ref["manifest"],
        protected_sha256=sha256(raw).hexdigest(),
        unit=p.UNIT,
        angle=f.ANGLE,
        passes=1,
        **f.trial(data, launch, prices, y, LIMITS, SUCCESS),
    )


if __name__ == "__main__":
    p.e.cli(read, __file__)
