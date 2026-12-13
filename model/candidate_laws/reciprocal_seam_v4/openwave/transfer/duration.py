"""Can one velocity-dependent duration price both fragment comparisons?"""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from ...runner import check
from ..slice202 import guide

SOURCE = Path(__file__).with_name("action.json")
SPLITS = ((1, 2), (1, 1, 1))


def ratio(slow, fast):
    p, q = slow
    r, s = fast
    if not r > p:
        raise ValueError("Unresolved slope change")
    return (s - q - p / 10) / (r - p)


def compare(iv, run, record, epsilon, weight_error):
    delta = iv.mpf([-1, 1])
    W = [iv.mpf(w) + delta * weight_error for w in record["weights"]]
    assert len(W) == 4 and all(w > 0 for w in W)
    angles = []
    for row in record["probabilities"]:
        if not all(0 <= p <= 1 for p in row):
            raise ValueError("Probability outside the binary range")
        a, b, c, d = [
            w * (iv.mpf(p) + delta * epsilon) for p, w in zip(row, W, strict=True)
        ]
        if 0 not in (a + b - c - d):
            raise ValueError("Inconsistent quadratures")
        # No angular wrapping on the recorded principal arcs.
        if not d > c:
            raise ValueError("Quadrature branch unresolved")
        angles.append(iv.atan2(d - c, a - b))
    home, shift, terminal = angles
    if not (abs(terminal - home) < 1 and abs(shift - home) < 1):
        raise ValueError("Unresolved phase winding")
    return (shift - home) / 2, (terminal - home) / run["sweeps"]


def infer(data, error="5e-11", weight_error="1e-8"):
    iv = MPIntervalContext()
    iv.dps = 44
    assert data["phases"] == ["1", "-1", "i", "-i"]
    assert data["stops"] == [
        "home at launch",
        "shifted at launch",
        "shifted after m sweeps",
    ]
    assert all(b - a == 2 for a, b in zip(*data["positions"], strict=True))
    readings = {s: [] for s in SPLITS}
    for run, m in zip(reversed(data["runs"]), (5, 4), strict=True):
        assert (
            run["sweeps"] == m
            and run["local_counts"] == 7 * m
            and run["speed"] == 2 / m
        )
        for record, s in zip(run["records"], SPLITS, strict=True):
            assert tuple(record["split"]) == s
            readings[s].append(
                compare(iv, run, record, iv.mpf(error), iv.mpf(weight_error))
            )
    return {s: ratio(*row) for s, row in readings.items()}


def read():
    raw = SOURCE.read_bytes()
    data = json.loads(raw)
    manifest = (guide.HERE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == guide.PIN == data["manifest_sha256"]
    tight = infer(data, "1e-15", "1e-14")
    measured = infer(data)
    assert measured[SPLITS[1]] - measured[SPLITS[0]] > 0.000078

    def bounds(x):
        return [
            math.nextafter(float(x.a), -math.inf),
            math.nextafter(float(x.b), math.inf),
        ]

    return dict(
        manifest=guide.PIN,
        source=sha256(raw).hexdigest(),
        holders=[[data["sites"][i] for i in w] for w in data["positions"]],
        counts=[35, 28],
        speeds=[0.4, 0.5],
        probability_error=5e-11,
        weight_error=1e-8,
        ratios=[
            dict(
                split=list(s),
                numerical=bounds(tight[s]),
                with_errors=bounds(measured[s]),
            )
            for s in SPLITS
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    path = Path(__file__).with_suffix(".json")
    result = read()
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    check(result, json.loads(path.read_bytes()))
    print("Disjoint duration comparisons verified")
