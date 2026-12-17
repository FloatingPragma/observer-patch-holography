"""Separate reflected electric timing, the last field step and matter loading.

The reader consumes signed home means only. The separate, no-mirror
prediction uses the earlier local P result before any echo is inspected.
"""

import json
from fractions import Fraction as F
from hashlib import sha256

from . import beam_tides as p
from .beam_tides import HERE, ONE, ZERO, ball, bounds, div, fixed, overlaps

RAW = HERE / "beam_radar_returns.json"
PIN = "31629c0d558b726773f40f62a20fa88d9c9996e35dc915ad8b5910e221c24005"
EPS = F(1, 10**12)
SIGNS = [[-1, -1], [-1, 1], [1, -1], [1, 1]]
PAIRS = [
    ("selected", "remaining"),
    ("hidden+", "hidden-"),
    ("read+", "read-"),
    ("binary+", "binary-"),
    ("ternary+", "ternary-"),
]


def echo(tape):
    def one(x, y, z, w):
        return ball((F(str(x)) - F(str(y)) - F(str(z)) + F(str(w))) / 4, EPS)

    a, b, c = [one(*column) for column in zip(*tape, strict=True)]
    if not overlaps(a, ZERO):
        raise ValueError("Mirror signal precedes its first return")
    return b, c


def infer(a, b, c, d):
    """Three inverse-area factors and the common last-step multiplier."""
    g = c + d
    den = fixed(7) * g - fixed(F(49, 8)) * a - fixed(F(13, 16)) * b
    t = div(fixed(20) * g - fixed(F(159, 8)) * a, den)
    if t.lo <= 0:
        raise ValueError("Unsupported zero or negative last step")
    f = fixed(20) - fixed(7) * t
    x = div(fixed(9) * a, f)
    y = div(fixed(9) * b, f)
    z = fixed(9) * d / t + fixed(F(13, 16)) * y
    return t, x / t, y / t, z / t


def read(rows):
    e = {k: echo(v) for k, v in rows.items()}
    if not overlaps(e["C"][0], ZERO):
        raise ValueError("Unexpected early return on the crossed port")
    r = {k: div(y, x) for k, (x, y) in e.items() if k != "C"}
    d = div(e["C"][1], e["D"][0]) * div(e["A"][0], e["B"][0])
    pars = infer(r["A"] - ONE, r["D"] - ONE, r["B"] - ONE, d)
    return r, pars


def delay(r):
    return fixed(2) + div(r, ONE + r)


def prediction(stage):
    """What the earlier no-mirror P means alone predict on fixed steps."""

    def second(k):
        x, y = stage[k]["PV"]
        return ball((F(str(y[0][1])) - F(str(x[0][1]))) / 2, p.EPS)

    return {
        k: second(k) - second("held")
        for k in stage
        if k not in ("geometry", "transient", "late")
    }


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    assert sha256(p.RAW.read_bytes()).hexdigest() == p.PIN
    doc = json.loads(RAW.read_bytes())
    prior = json.loads(p.RAW.read_bytes())
    assert doc["pilot_mirror_signs"] == SIGNS and doc["beam_tides"] == p.PIN
    assert doc["manifest_sha256"] == prior["manifest_sha256"]
    stages = {}
    for moving, trials in doc["trials"].items():
        expected = prediction(prior["trials"][moving])
        stages[moving] = stage = {"arms": {}, "contrasts": {}}
        records = {}
        for key, arm in trials.items():
            r, pars = read(arm)
            records[key] = r
            assert overlaps(r["P"], r["K"])
            result = {
                "step_then_inverse_area_012": list(map(bounds, pars)),
                "late_over_prompt": {k: bounds(r[k]) for k in "PKD"},
                "P_delay": bounds(delay(r["P"])),
            }
            stage["arms"][key] = result
            if key in expected:
                result["prediction_P_minus_D"] = bounds(expected[key])
                assert all(overlaps(r[k] - r["D"], expected[key]) for k in "PK")
            if key in ("mirror", "step", "shear", "both"):
                t, _, y, _ = pars
                assert overlaps(r["P"] - r["D"], t * y * expected["blank"])
        for left, right in PAIRS:
            r, s = records[left], records[right]
            obs = {k: r[k] - s[k] for k in "PKD"}
            shifts = {k: delay(r[k]) - delay(s[k]) for k in "PKD"}
            delta = {
                "ratio": {k: bounds(x) for k, x in obs.items()},
                "delay": {k: bounds(x) for k, x in shifts.items()},
            }
            assert overlaps(shifts["D"], ZERO)
            if left in expected:
                val = expected[left] - expected[right]
                delta["no_mirror_prediction"] = bounds(val)
                assert all(overlaps(obs[k], val) for k in "PK")
            stage["contrasts"][left] = delta
    return {
        "manifest_sha256": doc["manifest_sha256"],
        "mirror_means_sha256": PIN,
        "earlier_means_sha256": p.PIN,
        "assumed_error_per_home_mean": float(EPS),
        "earlier_error_per_mean": float(p.EPS),
        "scope": "Simulated signed electric returns. Last split-step ratio relative to calibrated early steps. Two samples give a truncated phase delay in local writes.",
        "stages": stages,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
