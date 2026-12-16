"""Two signed compact responses weighed on one local five-count ruler."""

from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from ..row_02.charged_pair import dispersion, guide, meter, modes

OUT = Path(__file__).with_suffix(".json")
BASE = Path(guide.__file__).parent
iv = meter.iv
# Units and intervals are certified in charged_pair/test_spectrum.py.
INERTIA = {
    -1: (("-.0575221", "-.0575220"), (".0575691", ".0575693")),
    0: (("-.1741496", "-.1741491"), (".1782995", ".1783000")),
}


def read(panel):
    """One appointment. Enlarge the raw-rate budgets for mode residuals."""
    low, high = panel["branches"]
    sign = 1 if panel["milliradians"] > 0 else -1
    for row in (low, high):
        assert abs(meter.fringe(row["clock"][0])[0]) > 0.014
        assert row["residual"] < 1e-10
    pad = iv.mpf(["-2e-8", "2e-8"])
    left = -sign * meter.velocity(low) + pad
    right = sign * meter.velocity(high) + pad
    assert min(left.a, right.a) > 0
    split = meter.split(panel) + iv.mpf(["-1e-7", "1e-7"])
    return left / right, split


def replay(device, field, panel):
    """Check the spatial calibration at each kick with the guide's five layers."""
    k = panel["milliradians"] / 1000
    out = []
    for x, branch in zip(
        modes.candidates(field, pi + k), panel["branches"], strict=True
    ):
        y = device.release(x)
        a = guide.X
        for u, stored in zip((x, y), branch["right"], strict=True):
            assert abs(np.sum(abs(u[a + 2 :]) ** 2) - stored) < 1e-9
        prob = dispersion.fringes(y[a : a + 2, :-2], y[a + 2 : a + 4, 2:])
        lo, hi = dispersion.gradient(prob)
        assert lo < k < hi and hi - lo < 1.1e-8
        out.append(prob)
    return out


def report():
    inputs = {
        name: (BASE / name).read_bytes() for name in ("weigh.json", "dispersion.json")
    }
    data, alone = map(json.loads, inputs.values())
    assert data["probability_budget"] == meter.EPS == 1e-9
    assert data["manifest_sha256"] == alone["manifest_sha256"]
    arms = []
    for trial, solo in zip(data["backgrounds"], alone["backgrounds"], strict=True):
        f = trial["field"]
        assert f == solo["field"]
        minus, plus = map(iv.mpf, INERTIA[f])
        ratio = -plus / minus
        relative = plus / iv.mpf(solo["scale"]["inverse_curvature"])
        device = guide.Guide(data["layers"], f)
        panels = {x["milliradians"]: x for x in trial["panels"]}
        records = []
        for sign in (1, -1):
            before = None
            for k in (4 * sign, 8 * sign):
                panel = panels[k]
                measured, split = read(panel)
                assert measured > ratio > 1
                if before is not None:
                    assert measured > before[0] and split > before[1]
                records.append(
                    dict(
                        milliradians=k,
                        spatial_ports=replay(device, f, panel),
                        current_ratio=meter.bounds(measured),
                        ratio_excess=meter.bounds(measured - ratio),
                        clock_split=meter.bounds(split),
                    )
                )
                before = measured, split
        arms.append(
            dict(
                field=f,
                inertia_ratio=meter.bounds(ratio),
                positive_over_distant=meter.bounds(relative),
                records=records,
            )
        )
    return {
        "manifest_sha256": data["manifest_sha256"],
        "archive_sha256": data["archive_sha256"],
        "sha256": {name: sha256(blob).hexdigest() for name, blob in inputs.items()},
        "holders": [data["holders"][i] for i in (98, 99, 100, 101, 194)],
        "rate_error": meter.EPS,
        "arms": arms,
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
