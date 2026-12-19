"""A clock comparison for two supplied interiors, with no angles taken from the data."""

from math import ceil
import json
import sys
from pathlib import Path

import numpy as np
from flint import arb, ctx

from . import impulse, sky

# Choose directions to distinguish the two proposed readings, before any such
# experiment. The decimal values are exact, in radians.
ANGLE = {
    "L3-1804": "0.02313",
    "L3-2804": "0.02365",
    "L3-3804": "0.02324",
    "L3-41004": "0.02340",
}


def predict(case, lag, angle, end):
    a, b = case["slow"], case["fast"]
    # Widen the computed model parameters. The inequalities concern the
    # supplied profiles, not intervals for a measured ambient spacetime.
    with ctx.workprec(128):
        L = arb(lag, 0.001)
        d = arb(case["slack"], 0.00001)
        theta = arb(angle)

        def p(n, r):
            return (n * (1 - L / arb(r))).exp()

        short = (45 - L * d * p(a, 45) / 2) * theta
        long = (arb(44.5) - L * d * p(a, 45.5) / 4 - L * p(b, 45.5)) * theta
        if not short < 1 or not long > 1:
            raise ValueError("one write unresolved")
        first = ceil((65 + end) / 2)
        return dict(
            angle=angle,
            launch=first - 45,
            relay=first,
            deadline=first + 46,
            through_stop=first + 46 <= end,
            shrink_upper=float(short.upper()) + 1e-10,
            grow_lower=float(long.lower()) - 1e-10,
        )


def native(case, lag, angle):
    """Two adjacent directions on the supplied chart, seven writes to cross."""
    a, b = case["slow"], case["fast"]
    with ctx.workprec(128):
        L = arb(lag, 0.001)
        d = arb(case["slack"], 0.00001)
        theta = arb(angle, 1e-8)
        assert d * a / 4 < 2 and L > arb(48.5)
        p = (a * (1 - L / 45)).exp()
        fast = L * (b * (1 - L / arb(48.5))).exp()
        short = theta * (45 - L * d * p / 2)
        bound = theta * (45 - L * d * p / 4 - fast) / (1 + theta**2 / 4).sqrt()
        return dict(
            angle=float(angle),
            shrink_upper=float(short.upper()) + 1e-10,
            necessary_time_if_within_seven=float(bound.lower()) - 1e-10,
            separates=bool(short < 7 and bound > 7),
        )


def run(root):
    profiles = json.loads((impulse.HERE / "radar.json").read_bytes())
    inputs = json.loads((impulse.HERE / "sampling.json").read_bytes())
    result = {}
    for key, case in profiles["cases"].items():
        row = inputs["cases"][key]["65+"]["parity"]
        info, _, signs, _ = impulse.source.larger.read(root, "spindle", key)
        end = 64 + row["train"] + row["test"]
        assert info["passes"] == end
        z = sky.round_chart(info["faces"])
        assert np.any((z.edges == [105, 260]).all(1))
        angle = np.arccos(z.xyz[105] @ z.xyz[260])
        fine = predict(case, profiles["L"], ANGLE[key], end)
        coarse = native(case, profiles["L"], angle)
        start = fine["launch"]
        eligible = np.arange(start, end - 97 + 1)
        coarse.update(start=start, deadline=start + 97, last=end)
        codes = impulse.source.sphere._codes(info).reshape(len(info["faces"]), end, 3)
        mask = ((codes // 27) != (codes // 3 % 3)).any(axis=2).T
        np.testing.assert_array_equal(mask, signs != 0)
        possible = mask[eligible - 1] & mask[eligible + 96]
        coarse["any_home"] = dict(
            total=int(possible.sum()), homes=int(possible.any(axis=0).sum())
        )
        # Presence of a hand sign at the central receiver is only a
        # candidate trigger. No outcome is identified as a returned signal.
        for i in (0, 1279):
            launched = signs[eligible - 1, i] != 0
            detected = signs[eligible + 97 - 1, i] != 0
            coarse[str(i)] = dict(
                opportunities=len(eligible),
                launches=int(launched.sum()),
                both=int((launched & detected).sum()),
            )
        result[key] = dict(fine=fine, chart=coarse)
    return result


if __name__ == "__main__":
    (impulse.HERE / "relay.json").write_text(
        json.dumps(run(Path(sys.argv[1])), indent=1, allow_nan=False) + "\n"
    )
