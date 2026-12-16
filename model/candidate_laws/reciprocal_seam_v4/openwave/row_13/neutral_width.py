"""Branch-independent width from the first opening and a neutral sign."""

import json
from math import acos, cos, hypot, sqrt
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
PAIR = OUT.parent.parent / "row_23/transfer_edge.json"
HOP = 0.705
DELTA = 1e-5
BEAT = 0.136


def bounds(p, m):
    charged = 1 - 4 * p * (m + 1) / m
    assert 0 <= charged <= 1
    outer = 2 * p + HOP**2 * charged
    odd = 2 * p / (m * (m + 1))
    loss = outer + m * odd
    overlap = sqrt(1 - loss)
    c = cos(7 * BEAT / 2)
    # The odd frequency is increasing in p, the two losses decreasing.
    return {
        "gap9_max": p,
        "joint_odd_max": odd,
        "outer_min": outer,
        "loss_min": loss,
        "overlap_max": overlap,
        "sigma_min_per_sweep": acos(overlap),
        "single_line_tail_min": (1 - overlap) / 2,
        "paired_scale_tail_min": (c - overlap) / (1 + c),
    }


def report():
    ref = json.loads(OUT.with_name("neutral_return.json").read_bytes())
    assert ref["links_443_to_448"] == "ABCDBA"
    assert ref["certificate"]["hop_amplitude"] == "141/200"
    pair = json.loads(PAIR.read_bytes())
    peak = max(abs(row["base"]["beat"]) for row in pair["panels"])
    assert peak + 1.5e-5 < BEAT
    result = dict(
        manifest=ref["manifest"],
        pair_manifest=pair["manifest"],
        base_beat_max=round(peak, 10),
        paired_scale_radius_per_write=BEAT / 2,
    )
    eps = 4e-8 + 2 * DELTA + DELTA**2
    for m, side in enumerate(("N", "P"), 1):
        a, b, x, y = [v / ref["unit"] for v in ref[side]["gap9"]]
        z = (a + b) / 2
        p = z + hypot(a - z, x - z, y - z) + eps
        result[side] = {k: round(v, 10) for k, v in bounds(p, m).items()}
    return result


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
