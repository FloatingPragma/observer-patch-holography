"""Two signed Maxwell predictions from the measured spatial intervals.

Geometry comes from a joint passage. The angular currents and their
registration on those same clocks are hypotheses of the prediction.
"""

import json
from fractions import Fraction as F

from .contrast_bounds import Bounds
from .joint_frame import OUT
from .registration import digest


def interval(pair):
    return Bounds(*[F(str(x)) for x in pair])


def predict(position, normal):
    assert normal in (-1, 1)
    x, y, z = map(interval, position)
    radial = (x.square() + y.square()).root()
    assert radial.hi < F(191, 100)
    sign = 1 if z.lo > 0 else -1
    height = z if sign > 0 else Bounds(-z.hi, -z.lo)
    assert F("0.5256") <= height.lo <= height.hi <= F("0.5259")
    lateral = radial.hi / 10
    projection = height * interval([0.995, 1]) + Bounds(-lateral, lateral)
    assert F("0.331") <= projection.lo <= projection.hi <= F("0.717")
    phase = projection * interval([2.9, 3.1]) + interval([-0.1, 0.1])
    angle = phase - interval([1.57, 1.575])
    maximum = max(abs(angle.lo), abs(angle.hi))
    assert maximum < F("0.76")
    lower = 1 - maximum**2 / 2
    assert lower > F("0.71")
    return {
        "side": sign,
        "transverse_length": radial.report(),
        "aligned_phase": phase.report(),
        "aligned_minimum": float((lower * 10**6) // 1) / 10**6,
        "normalized_signal": [0.61, 1.10] if sign == normal else [-1.10, -0.61],
    }


def make():
    source = json.loads(OUT.read_bytes())
    homes = {}
    for lab, data in source["homes"].items():
        normal = 1 if data["coordinates"]["T"][2][0] > 0 else -1
        predictions = {q: predict(data["coordinates"][q], normal) for q in "WT"}
        w, t = [predictions[q]["side"] for q in "WT"]
        assert w == t
        homes[lab] = {
            "normal_towards_T": normal,
            "predictions": predictions,
            "relative_sign": w * t,
            "flip_W": -w * t,
        }
    return {
        "manifest_sha256": source["manifest_sha256"],
        "registration": digest(OUT),
        "assumed": {
            "normal_cosine": [0.995, 1],
            "transverse_upper": 0.1,
            "wave_number": [2.9, 3.1],
            "phase_error_radians": 0.1,
            "other_fraction": 0.1,
        },
        "homes": homes,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
