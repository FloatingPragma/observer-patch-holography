"""Join the two directions of a motion comparison on the same active records."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import uniform, width
from .archive import PULSE, QUIET, RUNS, reports


def hand(rows, *, odd):
    """Pool each adjacent trigger at most once under a common phase hypothesis."""
    small, large = ("odd_pi", "odd_free") if odd else ("pi_width", "free_width")
    # The left wing is identical. The two middles and two right wings
    # occupy disjoint gaps [2.5,3.5), [4.5,5.5), [5.5,6), [9.5,10) times n.
    groups = []
    for row in rows:
        if row[small]["left"] != row[large]["left"]:
            raise ValueError("disagreement on common wing")
        groups.extend([row[small]["left"], row[small]["middle"], row[small]["right"],
                       row[large]["middle"], row[large]["right"]])
    n = sum(group["n"] for group in groups)
    plus = sum(group["plus"] for group in groups)
    return width.angle_counts(n, plus, width.RISK, odd=odd)


def positive(region):
    if len(region) != 1:
        return False
    lo, hi = region[0]
    return lo is not None and hi is not None and 0 < lo <= hi


def combine(motion, force):
    pin = kick = [(None, None)]
    for row, other in zip(motion, force, strict=True):
        if any(row[k] != other[k] for k in ("active", "manifest", "run", "receivers", "writes")):
            raise ValueError("different source")
        pin = uniform.intersect(pin, row["pin"])
        data = (other["rate_difference"], other["position"], other["noise_floor"])
        if len(data[0]) != min(row["writes"]-1, uniform.BAND):
            raise ValueError("incomplete uniform comparison")
        for values in zip(*data, strict=True):
            kick = uniform.intersect(kick, uniform.outer(*values, risk=width.RISK))
    result = dict(runs=[row["run"] for row in motion], drift=pin, restoring=kick)
    if any(row["free_width"] is None for row in motion):
        return result
    even, odd = hand(motion, odd=False), hand(motion, odd=True)
    phase = uniform.intersect([(even["lower"], even["upper"])], [(odd["lower"], odd["upper"])])
    result.update(even=even, odd=odd, phase=phase)
    if not (positive(pin) and positive(kick) and positive(phase)):
        return result
    lo, hi = pin[0]
    bottom, top = kick[0]
    if hi*top >= 4:
        return result
    theta = 2*np.arcsin(np.sqrt([lo*bottom, hi*top])/2)
    result["radians_per_write"] = theta.tolist()
    result["per_hand_radian"] = (theta / phase[0][::-1]).tolist()
    # Highest possible nonnegative excess over the built-in pin contribution.
    vertex = min(hi, max(lo, top/2))
    if top >= lo:
        result["extra_upper"] = float(np.sqrt(vertex*(top-vertex)))
    return result


def summarize(motion, force):
    expected = [f"L{level}-{seed}" for level, seed in RUNS]
    for source in (motion, force):
        if (source["law"] != "Unison Arc" or source["release"] != PULSE
                or source["unforced"] != QUIET or [row["run"] for row in source["runs"]] != expected):
            raise ValueError("unmatched archives")
    if motion["risk"] != width.RISK:
        raise ValueError("other pin confidence")
    levels = []
    for level in range(5):
        chosen = [i for i, (l, _) in enumerate(RUNS) if l == level]
        rows = [motion["runs"][i] for i in chosen]
        tests = [force["runs"][i] for i in chosen]
        levels.append(dict(level=level, **combine(rows, tests)))
    return dict(law="Unison Arc", release=PULSE, unforced=QUIET, risk=width.RISK,
                levels=levels)


def replay(root):
    """Rebuild both inputs from the same authenticated deliveries."""
    header = dict(law="Unison Arc", release=PULSE, unforced=QUIET)
    motion = dict(**header, risk=width.RISK, runs=[])
    force = dict(**header, risk=uniform.RISK, runs=[])
    for level, seed in RUNS:
        faces, tape, _, hands, info = reports(root, level, seed)
        motion["runs"].append(dict(**info, **width.assess(level, tape, hands)))
        force["runs"].append(dict(**info, **uniform.compare(faces, tape["rate"])))
    return {"width": motion, "uniform": force, "scales": summarize(motion, force)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path, help="directory for width, uniform and scales")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    for name, result in replay(args.archive).items():
        (args.output / f"{name}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
