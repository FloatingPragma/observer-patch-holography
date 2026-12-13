"""Read a two-upper frequency difference from two three-upper comparison banks."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext

from . import action, duration as d
from ...runner import check


def bounds(z):
    return [math.nextafter(float(z.a), -math.inf), math.nextafter(float(z.b), math.inf)]


def infer(run, error="5e-11", weight_error="1e-8"):
    """Assume the calibrated single dispersion and the documented low phase lift."""
    iv = MPIntervalContext()
    iv.dps = 44
    m = run["sweeps"]
    assert m in (4, 5) and run["speed"] == 2 / m and run["local_counts"] == 7 * m
    assert [tuple(r["split"]) for r in run["records"]] == list(d.SPLITS)
    a, b = [
        d.compare(iv, run, r, iv.mpf(error), iv.mpf(weight_error))
        for r in run["records"]
    ]
    x, y = b[0] - a[0], b[1] - a[1]
    v = iv.mpf(2) / m
    k = iv.atan2(v, iv.sqrt(4 - 2 * v**2))

    def single(q):
        return iv.pi / 2 - 2 * iv.atan2(iv.cos(q), iv.sqrt(1 + iv.sin(q) ** 2))

    p = 2 * k + x
    phase = 2 * single(k) + v * x - y
    edge = 2 * single(p / 2)
    if not (x > 0 and p < iv.pi / 2 and phase > 0 and edge < iv.pi / 2):
        raise ValueError("Outside the positive low-pair comparison")

    def correction(t):
        return 2 * (single(k + t / 2) - single(k)) - v * t

    # Increasing in x, since e'(k) = v and e is strictly convex here.
    gap = [bounds(y + correction(x.a))[0], bounds(y + correction(x.b))[1]]
    return dict(
        momentum_difference=bounds(x),
        translating_gap=bounds(y),
        pair_momentum=bounds(p),
        pair_phase=bounds(phase),
        independent_floor=bounds(edge),
        circular_gap=gap,
    )


def check_alias(run, fit):
    """A fresh one-sweep home stop distinguishes the m-fold alternatives."""
    iv = MPIntervalContext()
    iv.dps = 44
    v = action.prepare(run["sweeps"])
    final = action.alternating(v, 1)
    rows = []
    angles = []
    for j, r in enumerate(run["records"], 1):
        triple, other = final[action.WORDS.index(action.HOME), [0, j]]
        rates = (abs(other + action.PHASES * triple) ** 2 / r["weights"]).tolist()
        rows.append(rates)
        bank = dict(r, probabilities=[*r["probabilities"][:2], rates])
        _, angle = d.compare(iv, dict(sweeps=1), bank, iv.mpf("5e-11"), iv.mpf("1e-8"))
        angles.append(angle)
    measured = angles[0] - angles[1]
    predicted = iv.mpf(2) / run["sweeps"] * iv.mpf(fit["momentum_difference"]) - iv.mpf(
        fit["translating_gap"]
    )
    diff = measured - predicted
    assert 0 in diff and abs(diff) < iv.pi / run["sweeps"]
    return dict(home_rates=rows, observed=bounds(measured), predicted=bounds(predicted))


def read():
    raw = d.SOURCE.read_bytes()
    src = json.loads(raw)
    manifest = (d.guide.HERE / "receipts/level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == d.guide.PIN == src["manifest_sha256"]
    assert src["phases"] == ["1", "-1", "i", "-i"]
    assert src["stops"] == [
        "home at launch",
        "shifted at launch",
        "shifted after m sweeps",
    ]
    assert all(b - a == 2 for a, b in zip(*src["positions"], strict=True))
    assert src["positions"] == [list(action.HOME), list(action.AWAY)]
    return dict(
        release=src["release"],
        manifest=src["manifest_sha256"],
        source=sha256(raw).hexdigest(),
        holders=[[src["sites"][i] for i in triplet] for triplet in src["positions"]],
        probability_error=5e-11,
        weight_error=1e-8,
        runs=[
            dict(
                counts=r["local_counts"],
                speed=r["speed"],
                **infer(r),
                one_sweep_check=check_alias(r, infer(r)),
                circular_gap_at_1e_9=infer(r, "1e-9")["circular_gap"],
            )
            for r in src["runs"]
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
    print("Pair frequency intervals verified")
