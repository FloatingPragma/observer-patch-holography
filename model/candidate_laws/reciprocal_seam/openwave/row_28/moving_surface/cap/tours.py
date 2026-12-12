"""Three return times against inverse clock rates with an arbitrary stationary receiver."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_28.waist_test.shell_lapse import (
    audit,
)
from model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.cap import (
    check,
)

HERE = Path(__file__).resolve().parent
ROW = HERE.parents[1]


def receiver_span(clicks, n):
    # On this panel both endpoints lie just beyond pi/4. Its constant cancels.
    points = [(6 * c - n, 6 * s - n) for c, s in clicks[10:63]]
    assert all(
        2 * (a * d - b * c) > a * c + b * d > 0
        for (a, b), (c, d) in zip(points, points[1:])
    )
    assert sum(b < 0 <= d for (_, b), (_, d) in zip(points, points[1:])) == 6
    assert all(y > x > 0 for x, y in (points[0], points[-1]))
    start, end = [
        check.atan_bounds(Q(y - x, x + y)) for x, y in (points[0], points[-1])
    ]
    f, g = check.atan_bounds(Q(1, 5)), check.atan_bounds(Q(1, 239))
    return (12 * (16 * f[1] - 4 * g[0]) + end[1] - start[0]) * check.STEP


def record():
    cap = check.analyse()
    timing = audit()
    assert json.loads((ROW / "waist_test/shell-lapse.json").read_bytes()) == timing
    data = (ROW / "beacon_observation/results.json").read_bytes()
    assert sha256(data).hexdigest() == cap["frozen_beacon_sha256"]
    obs = json.loads(data)
    hand = obs["passive_instrument"]
    n = hand["independent_copies_per_quadrature"]
    panels = {
        p["key_offset"]: p["clicks"]
        for p in hand["clock_panels"]
        if p["pulses_per_commit"] == 1
    }
    pad = cap["count_allowance_per_span_picoradians"]
    top = receiver_span(panels[obs["receiver_key_offset"]], n).__ceil__() + pad
    upper = {}
    for seam in obs["direct_seams"]:
        who = seam["source_key_offset"]
        times = [
            (m["emission_version"], m["receiving_version"]) for m in seam["identities"]
        ]
        assert times[0] == (9, 10) and times[-1] == (61, 62)
        low = check.span(panels[who], n)[0] - pad
        assert low > 0
        upper[who] = Q(top, low)
    assert sorted(upper) == timing["reflector_offsets"]
    m = sum(upper.values()) / 3
    t = Q(str(timing["chord_over_diameter_joint_99_lower"]))
    assert t > Q(918, 1000) and m < Q(1002, 1000)
    assert 4 * t * t > 3 * m
    return dict(
        release=cap["release"],
        manifest_sha256=cap["manifest_sha256"],
        journal_sha256=timing["journal_sha256"],
        input_sha256=timing["input_sha256"],
        central=obs["receiver_key_offset"],
        ordered_tours=timing["ordered_transverse_returns"],
        inverse_rate_upper={str(k): str(v) for k, v in upper.items()},
        mean_upper=str(m),
        shortest_chord_lower=str(t),
        required_mean_lower=str(4 * t * t / 3),
        joint_scope=timing["sampling_scope"],
    )


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
