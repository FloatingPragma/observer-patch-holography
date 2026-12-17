"""Separate the phase of an idle charge from its colour fringe contrast."""

import json
from cmath import phase
from fractions import Fraction
from hashlib import sha256
from math import asin, exp, hypot, pi, sin, sqrt
from pathlib import Path

HERE = Path(__file__).parent
RAW = HERE / "beam_geometry_fringes.json"
RATES = HERE / "beam_rate.json"
PIN = "544473d686ef95e119060a1c03a1553d2709d0f3d7df20d1c55fe6e56107735b"
SOURCE = HERE.parents[1] / "openwave" / "row_26" / "signed_reply.json"
SPIN = "5e7cd756141ad6c330ee2a0ad992a19db5832bb81ee985904793bc21d9ccb5b9"
TIMES = "26522f50ca8659e64cd6c70508ea92ba7fb99e8a13c764c87d6a28928d027c72"
EPS = 2.0000001e-6
SEAMS = ("VH", "GH", "GI")
LINKS = (*SEAMS, "short")


def extract(row):
    def coefficient(k):
        a, b, c, d = [row[k + str(j)] for j in range(4)]
        return (a - c + 1j * (d - b)) / 4

    return {k: coefficient(k) for k in LINKS}


def infer(row):
    z = extract(row)
    r = z["VH"] * z["GI"] / (z["GH"] * z["short"])
    return phase(r), abs(r) / row["single"]


def sample(row, n):
    return {k: x[1] / n for k, x in row.items()}


def phase_error(z):
    return asin(EPS / sqrt(2) / abs(z))


def colour(u, v, w, chi, z):
    """Overlaps from independently measurable GH, GI, HI, response and switch excess."""
    return {
        "VH": (2 + 1j) / 3 + (1 - 1j) * (u - 6 * v - 3 * w - 6 * chi) / 8,
        "GH": 5 / 9 - z + 1j * (5 * u - 2 * v - 3 * w - 2 * chi) / 4,
        "GI": (2 - 1j) / 3 + (1 + 1j) * (-15 * u + 2 * v - 3 * w - 6 * chi) / 16,
    }


def correct(row, overlaps):
    z = extract(row)
    return phase(
        z["VH"]
        * z["GI"]
        * overlaps["GH"]
        / (z["GH"] * z["short"] * overlaps["VH"] * overlaps["GI"])
    )


def read_arm(row, n):
    freq = sample(row, n)
    raw = {k: x[0] for k, x in row.items()}
    assert max(abs(raw[k] - f) for k, f in freq.items()) < EPS
    true, magnitude = infer(raw)
    phi, cal = infer(freq)
    z = extract(freq)
    err = sum(phase_error(q) for q in z.values())
    assert abs(phi - true) < err
    c = abs(z["GH"] / z["short"])
    p = freq["single"]
    cp = c / (p * (1 - p))
    e = EPS / sqrt(2)
    high = (
        (abs(z["GH"]) + e) / (abs(z["short"]) - e) / (0.25 - (abs(p - 0.5) + EPS) ** 2)
    )
    low = (abs(z["GH"]) - e) / (abs(z["short"]) + e) / 0.25
    return {
        "phase": round(phi, 10),
        "phase_error_bound": round(err + 1e-10, 10),
        "ideal_phase": round(true, 11),
        "magnitude": round(cal, 9),
        "ideal_magnitude": round(magnitude, 11),
        "middle_overlap": round(cp, 10),
        "overlap_error_bound": round(max(high - cp, cp - low) + 1e-10, 10),
    }


def relative(a, b, n):
    # Half-phase change per idle count. No comparison of absolute
    # endpoint arguments is needed between different holders.
    l, r = extract(sample(a, n)), extract(sample(b, n))
    return {
        k: {
            "change": round(-phase(l[k] * r["short"] / (r[k] * l["short"])) / 2, 10),
            "bound": round(
                sum(phase_error(y[j]) for j in (k, "short") for y in (l, r)) / 2
                + 1e-10,
                10,
            ),
        }
        for k in SEAMS
    }


def make():
    assert sha256(RAW.read_bytes()).hexdigest() == PIN
    assert sha256(RATES.read_bytes()).hexdigest() == TIMES
    rates = json.loads(RATES.read_bytes())
    raw = json.loads(RAW.read_bytes())
    assert raw["manifest_sha256"] == rates["manifest_sha256"]
    n = raw["attempts"]
    expm = raw["trials"]
    trials = {
        c: {k: read_arm(r, n) for k, r in arms.items()} for c, arms in expm.items()
    }
    standard = trials["native"]
    assert sha256(SOURCE.read_bytes()).hexdigest() == SPIN
    spin = json.loads(SOURCE.read_bytes())
    assert spin["manifest_sha256"] == raw["manifest_sha256"]
    budget = sum(len(v) for table in expm.values() for v in table.values())
    fail = 2 * budget * exp(-2 * n * (2e-6) ** 2)
    assert fail < 5e-13
    src = expm["native"]
    corrections = {}
    for item in spin["readings"]:
        if item["family"] != "hidden":
            continue
        chi = float(Fraction(item["chi"]))
        arm = "exchange" + ("+" if chi > 0 else "-")
        k = colour(0, 0, 0, chi, 0)
        val = correct(sample(src[arm], n), k)
        ref = correct({j: t[0] for j, t in src[arm].items()}, k)
        assert abs(ref - standard["blank"]["ideal_phase"]) < 1e-10
        assert abs(val - ref) < standard[arm]["phase_error_bound"]
        corrections[arm] = {
            "response": chi,
            "corrected": round(val, 10),
            "corrected_ideal": round(ref, 11),
        }
    rates_diff = relative(src["selected"], src["remaining"], n)
    assert all(abs(v["change"]) < v["bound"] for v in rates_diff.values())
    ctl = relative(expm["positive"]["blank"], expm["negative"]["blank"], n)
    for k in SEAMS:
        target = 2 * raw["control_magnitude"] if k == "GH" else 0.0
        assert abs(ctl[k]["change"] - target) < ctl[k]["bound"]
    # Only the auxiliary symmetric preparation calibrates the waiting
    # phase used to predict a held active transfer at the blank.
    e = -standard["S"]["phase"] / 2
    g = pi / 4
    w = hypot(g, e / 2)
    p = (g * sin(w) / w) ** 2
    obs = sample(src["blank"], n)["single"]
    assert abs(obs - p) < EPS
    hold = {}
    tau = rates["mean_per_switch"]["G"]
    for arm in ("both", "opposite", "GHI_only", "BFA_only"):
        lo, hi = [standard[arm + s] for s in "-+"]
        # z_+ - z_- = c_- - c_+. Each c comes from GH magnitude only.
        diff = (lo["middle_overlap"] - hi["middle_overlap"]) * tau
        bound = (lo["overlap_error_bound"] + hi["overlap_error_bound"]) * abs(
            tau
        ) + 1e-9
        reported = rates["held"][arm]["measured_G"]
        assert abs(diff - reported) < bound
        hold[arm] = {
            "prediction": round(diff, 10),
            "bound": round(bound + 1e-10, 10),
            "measured": reported,
        }
    return {
        "scope": "Electric phase per idle contact on a one-vacancy path. No physical lapse or area identification.",
        "manifest_sha256": raw["manifest_sha256"],
        "fringes_sha256": PIN,
        "arrival_sha256": TIMES,
        "signed_response_sha256": SPIN,
        "response_controls": corrections,
        "probability_count": budget,
        "frequency_allowance": EPS,
        "union_bound": fail,
        "native_split": rates_diff,
        "control_spread": ctl,
        "symmetric_wait_to_blank_transfer": {
            "inferred_phase_price": e,
            "predicted_transfer": p,
            "measured_transfer": obs,
        },
        "held_G_mean_changes": hold,
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
