"""Recover the interval for a common inward acceleration coefficient from release tickets."""

from fractions import Fraction as F
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compare(records):
    tick, tau = F(records["circumference_over_2pi_tick"]), F(records["duration"])
    if (tick, tau) != (F(1, 2**44), F(1, 8)):
        raise ValueError("Unknown circumference or wrist-clock calibration")
    expected = {
        "blank": F(0),
        "ordinary": F(1, 12),
        "held": F(19, 132),
        "doubled_coupling": F(19, 66),
        "changed_outer_profile": None,
    }
    if set(records["experiments"]) != set(expected):
        raise ValueError("The three source arms and both controls are required")
    baseline = records["experiments"]["held"]["radii"]
    outer_change = records["experiments"]["changed_outer_profile"]["radii"]
    for before, after in zip(baseline[:2], outer_change[:2], strict=True):
        for key in ("start_radius_ticks", "end_radius_ticks_masses_1_3"):
            if before[key] != after[key]:
                raise ValueError(
                    "Changed outer profile moved an inner calibration ticket"
                )
    result = {}
    for name, target in expected.items():
        visits = records["experiments"][name]["radii"]
        if [tick * v["start_radius_ticks"] for v in visits] != [2, 4, 6, 8, 16]:
            raise ValueError("An enrolled starting location changed")
        intervals = []
        for record in visits:
            r = tick * record["start_radius_ticks"]
            if len(record["end_radius_ticks_masses_1_3"]) != 2:
                raise ValueError("Both wrist clocks must report")
            for end_ticks in record["end_radius_ticks_masses_1_3"]:
                end = tick * end_ticks
                gap = r - end
                if end <= 0 or gap < 0:
                    raise ValueError("Release left the admitted inward branch")
                lower = 2 * max(0, gap - tick) * (end - tick / 2) ** 2 / tau**2
                upper = 2 * (gap + tick) * (r + tick / 2) ** 2 / tau**2
                intervals.append((lower, upper))
        lo = max(x[0] for x in intervals)
        hi = min(x[1] for x in intervals)
        if target is None and lo <= hi:
            raise ValueError("Changed radial profile passed the common-gain test")
        if target is not None and not lo <= target <= hi:
            raise ValueError(f"Predicted mass length failed on {name}")
        result[name] = dict(
            compatible=lo <= hi,
            largest_lower=float(lo),
            smallest_upper=float(hi),
            readings=len(intervals),
        )
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            compare(json.loads((HERE / "data/radial_release.json").read_text())),
            indent=2,
        )
    )
