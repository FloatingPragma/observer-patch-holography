"""Infer the compact carrier frequency, then predict a fourth collision."""

from hashlib import sha256
import json
from math import asin, atan, atan2, sqrt
from pathlib import Path

from . import passage as p


def angular(ports):
    r, s, t, u = ports
    if min(ports) < 0 or max(ports) > 1 or abs(r + s - 1) + abs(t + u - 1) > 1e-10:
        raise ValueError("Inconsistent paired settings")
    z = complex(r - s, t - u)
    if abs(z) < 1e-9 or abs(z) > 1 + 1e-10:
        raise ValueError("Unresolved or inconsistent fringe")
    return z


def transform(d, ports, eps=0.0):
    # Use the measured direction, keeping visibility separate. Bound the
    # angle before taking cotangent, excluding its pole.
    w = angular(ports)
    if eps < 0 or 2 * sqrt(2) * eps >= abs(w):
        raise ValueError("No direction")
    err = asin(2 * sqrt(2) * eps / abs(w))
    theta = atan2(w.imag, w.real)
    if abs(theta) <= err:
        raise ValueError("Phase interval meets zero")
    from math import tan

    return tuple(d / tan((theta + offset) / 2) for offset in (err, 0.0, -err))


def predict(a, b, d):
    # The slope is -1/n. Keep the intercept independent as a check.
    r = a - b * d * d
    angle = (r + 1j * d) / (r - 1j * d)
    tau = 2 * (a + b * d * d) / (r * r + d * d)
    return dict(
        phase=[angle.real, angle.imag],
        shifts=[-2 * tau / (8 * b / (1 + b * b)), 2 * tau / p.q(1, 0.5 + d)],
    )


def estimate(records, eps):
    x, y = records
    a, b = (v["d"] for v in records)
    lo, mid, hi = transform(a, x["fringe"], eps)
    low, m, h = transform(b, y["fringe"], eps)
    denom = b * b - a * a
    if not denom > 0 or not lo > h:
        raise ValueError("Unresolved slope")
    slope = (mid - m) / denom
    intercept = mid + slope * a * a
    inv_min, inv_max = (lo - h) / denom, (hi - low) / denom
    return dict(
        order=1 / slope,
        intercept=intercept,
        implied_intercept=(1 / slope - slope) / 4,
        angle=4 * atan(slope),
        order_interval=[1 / inv_max, 1 / inv_min],
        angle_interval=[4 * atan(inv_min), 4 * atan(inv_max)],
    )


def from_positions(d, ports, eps=0.0):
    a, b, c, e = ports
    if eps < 0 or min(a - c, e - b) <= 2 * eps:
        raise ValueError("Sign of a displacement is unresolved")
    ratio = [
        p.q(1, 0.5 + d) * (e - b + t) / (a - c - t) for t in (-2 * eps, 0.0, 2 * eps)
    ]
    return dict(
        price=ratio, angle=[2 * asin(x / 4) if 0 <= x <= 4 else None for x in ratio]
    )


def analyze(data):
    bank = {(r["target_size"], r["d"], r["split"]): r for r in data["trials"]}
    training = [bank[(2, d, False)] for d in (0.4, 1.0)]
    fit = estimate(training, 0.0001)
    runs = []
    for r in data["trials"]:
        d = r["d"]
        z = angular(r["fringe"])
        comp = predict(fit["intercept"], 1 / fit["order"], d)
        alt = complex(p.phase(1, d)) ** 2
        runs.append(
            dict(
                d=d,
                size=r["target_size"],
                split=r["split"],
                visibility=abs(z),
                observed=[(z / abs(z)).real, (z / abs(z)).imag],
                prediction=comp,
                phase_error=abs(z / abs(z) - complex(*comp["phase"])),
                split_error=abs(z / abs(z) - alt),
                inferred=from_positions(d, r["ports"], 0.00001),
            )
        )
    pair, split = [r for r in runs if r["d"] == 0.58]
    shift = bank[(2, 0.58, False)]["shifts"]
    errors = [
        abs(a - b) for a, b in zip(pair["prediction"]["shifts"], shift, strict=True)
    ]
    passed = (
        max(errors) < 0.04
        and pair["phase_error"] < 0.04
        and split["split_error"] < split["phase_error"]
        and split["inferred"]["price"][0] > 5
    )
    # Relative phase recovered on the clock arm, with no collision parameters.
    clock = data["clock"]

    def contrast(t):
        return (
            sum(
                z.conjugate() * w * row[t]
                for z, w, row in zip(
                    (1, -1, 1j, -1j), clock["norms"], clock["ports"], strict=True
                )
            )
            / 4
        )

    a, b = contrast(0), contrast(1)
    phase = b / a
    return dict(
        train=[0.4, 1.0],
        fit=fit,
        runs=runs,
        fourth_shift_error=errors,
        fourth_pass=passed,
        clock=-atan2(phase.imag, phase.real),
        clock_error=asin(0.0002 / abs(a)) + asin(0.0002 / abs(b)),
    )


def read(mounted=False):
    wire = p.step.wire(mounted)
    raw = Path(p.__file__).with_suffix(".json").read_bytes()
    record = json.loads(raw)
    assert record["manifest_sha256"] == wire["manifest_sha256"]
    return dict(
        sha256=sha256(raw).hexdigest(),
        manifest=record["manifest_sha256"],
        **analyze(record),
    )


if __name__ == "__main__":
    p.cli(read, __file__)
