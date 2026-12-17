"""Calibrate a single detector on the combined A and B comparisons."""

import json

import numpy as np

from . import guide_power as power
from . import guide_wien as wien


def joint(local, cross, n):
    # The two clock blocks are the half sum and half difference tests.
    even, odd = [
        power.all_lines((local + sign * cross) / 2, n)["interval"] for sign in (1, -1)
    ]
    gain = even["smooth_gain"] + odd["smooth_gain"]
    p, m = even["raw"] / gain, odd["raw"] / gain
    return dict(
        gain=gain,
        common=p,
        difference=m,
        local=p + m,
        transmission=p - m,
        disagreement=2 * m / (p + m),
        odd_gain=odd["smooth_gain"] / gain,
    )


def collect():
    e, d = wien.signs()
    data = json.loads(wien.SOURCE.read_bytes())["probabilities"]
    ab, ba = [wien.clock.read(data, k)[0] for k in ("AB", "BA")]
    error = float(np.max(abs(ab - ba)))
    assert error < 2e-14
    local = e * d
    return dict(
        manifest=wien.digest(wien.MAN),
        source=wien.digest(wien.SOURCE),
        A=[1542, 1543, 1544, 1545],
        B=[1546, 1547, 1548, 1549],
        local_writes_per_sweep=2,
        max_reciprocity_error=error,
        readings={n: joint(local, (ab + ba) / 2, n) for n in power.SIZES},
        independent=joint(local, 0 * ab, 192),
    )


if __name__ == "__main__":
    (wien.HERE / "guide_joint.json").write_text(
        json.dumps(collect(), indent=2, allow_nan=False) + "\n"
    )
