"""Bound a two-source drift comparison over an entire interval of dust fractions."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import math
from pathlib import Path

from project import SAVED, canonical, clock

HERE = Path(__file__).resolve().parent
RECORD = HERE / "two-lines.json"
Z1, Z2 = 0.934, 4.


def sensitivity(z, m):
    x = 1 + z
    return 1 - x*x / math.sqrt(1 + m*(x**3-1))


def limits(fractions, h, k):
    if not (0 <= fractions[0] <= fractions[1] < 1 and k > 0 and h > 0):
        raise ValueError("Outside the two-line comparison")
    # Enclose the rounded fraction endpoints and the small rate rounding error.
    start, stop = fractions[0]-1e-8, fractions[1]+1e-8
    steps = 8192
    values = [start + (stop-start)*j/steps for j in range(steps+1)]
    lo = [clock(m, h, Z1) for m in values]
    hi = [clock(m, h, Z2) for m in values]
    # Each drift decreases with m, so the two terms have opposite extrema.
    return [min(a-k*b for a, b in zip(lo[1:], hi[:-1])) - 1e-7,
            max(a-k*b for a, b in zip(lo[:-1], hi[1:])) + 1e-7]


def compare(fractions, h, reference, k):
    left = limits(fractions, h, k)
    right = limits(fractions, reference, k)
    gap = right[0]-left[1]
    return {"screen": left, "reference": right, "signed_gap": gap,
            "strict_per_line_error_limit": max(0., gap/(2*(1+k))),
            "common_additive_error_gain": 1-k}


def report():
    sky = json.loads(SAVED.read_text())
    k = sensitivity(Z1, 0.3153) / sensitivity(Z2, 0.3153)
    out = {"projection_sha256": sha256(SAVED.read_bytes()).hexdigest(),
           "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
           "receiver": "one calibrated observer, two comoving sources, first derivatives",
           "units": "cm/s per ten Julian years", "redshifts": [Z1, Z2], "weight": k}
    for label in ["DR2", "replacement"]:
        block = sky[label]
        m = block["fraction_bounds"]
        rate = block["screen"]["fixed_vacuum_rate_km_s_Mpc"]
        other = block["Planck_reference"]["fixed_vacuum_rate_km_s_Mpc"]
        if compare(m, rate, rate, k)["signed_gap"] >= 0:
            raise ArithmeticError("Equal-rate control failed")
        out[label] = {"weighted": compare(m, rate, other, k),
                      "unit_weight": compare(m, rate, other, 1.)}
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    result = json.dumps(canonical(report()), indent=2, allow_nan=False) + "\n"
    if args.create:
        with RECORD.open("x") as f:
            f.write(result)
    elif RECORD.read_text() != result:
        raise SystemExit("Contrast differs from the saved comparison")
    print(result)
