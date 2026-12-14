"""How many full-support stationary readings can one fixed area meter have?"""

from hashlib import sha256
import json
from math import exp, log, sqrt
from pathlib import Path

from . import patch_charge, prompt_balance
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
A = (1 - 1 / sqrt(7)) / 2
B = 1 - A
ERROR = 0.0003


def bounds(product, c, gain, p0):
    lam = gain / c
    cap = (18 * lam / 12 if product else 288 * gain * 4 / 81) * B
    require(0 < cap < 1 and cap < 2 * B, "concavity")

    def target(x):
        return x**1.21 if product else x / 1.21

    def gradient(p):
        return -6 * lam / (1 + 3 * p) if product else -48 * gain / (1 + 3 * p) ** 2

    def pair(p):
        return log((1 - p) / (2 * p)) + gradient(p) / 2

    p = (8 * target(c) - 1) / 3
    upper = (8 * (target(c + ERROR) + ERROR) - 1) / 3
    require(0 < p < upper < p0 < B and abs(pair(p0)) < 1e-13, "reference")
    # A separate permitted tangent model. Freeze the symmetric branch total.
    ratio = exp((B - A) * gradient(p))
    low = p / (A + B * ratio)
    high = ratio * low
    require(0 < low + high < 1, "constrained control support")
    return dict(
        whole_hessian_ratio_upper=cap,
        pair_hessian_ratio_upper=cap / (2 * B),
        proposed_contrast=target(c),
        proposed_odd=p,
        odd_upper_with_two_errors=upper,
        whole_slope_lower=4 * (1 - cap) * ((p0 - upper) / B) ** 2,
        pair_derivative_lower=pair(upper),
        constrained_control=[1 - low - high, low, high],
    )


def run():
    files = (patch_charge.OUT, prompt_balance.OUT)
    ref, meter = [json.loads(p.read_bytes()) for p in files]
    require(ref["source"] == meter["source"], "different sources")
    p = ref["reference"]["odd"]
    c = sum(meter["trials"]["reference"]["pooled_A_B"]) / 2
    require(abs(8 * c - 1 - 3 * p) < 1e-13, "contrast")
    return dict(
        source=ref["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        contrast_error=ERROR,
        reference_contrast=c,
        reference_odd=p,
        tests={
            key: bounds(key == "product", c, meter["per_contact_scale"], p)
            for key in ("reciprocal", "product")
        },
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
