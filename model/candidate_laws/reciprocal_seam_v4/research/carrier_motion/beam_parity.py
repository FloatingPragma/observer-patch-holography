"""Read the exchange and switch comparisons independently on two external seams."""

import json
from fractions import Fraction as Q
from math import exp, log

import numpy as np

from .beam_field import signed
from .registration import HERE, digest

MATCHED = HERE.parents[1] / "openwave" / "row_26" / "matched_sources.json"
FILES = [
    HERE / (k + ".json")
    for k in ["beam_parity", "beam_probe_contact", "phase_chart", "beam_field_score"]
]
N = 2**46
EPS = 6e-7


def measure(lab):
    levels = np.array([signed(x) for x in lab["pilot"]])
    assert min(np.diff(np.sort(levels))) > 0.027

    def decode(stop):
        p = np.zeros(4)
        for a, b, c, n in stop:
            (j,) = np.flatnonzero(abs(levels - signed([a, b, c])) < 4e-6)
            assert 0 < n <= N and not p[j]
            p[j] = n / N
        if sum(p) != 1:
            raise ValueError("Missing electric readings")
        return p

    readings = {
        h: np.stack([decode(row) for row in q]) for h, q in lab["records"].items()
    }
    return readings, levels


def compare(lab, plane):
    x, levels = measure(lab)
    pre = x["selected"] - x["remaining"]
    aux = x["exchange+"] - x["exchange-"]
    assert abs((2 * x["selected"] + x["remaining"]) / 3 - x["blank"]).max() < 2 * EPS
    assert abs(pre[:7]).max() < 2 * EPS and abs(pre[7, 1]) > 0.02
    assert abs(pre[7, [0, 3]]).max() < 2 * EPS and abs(aux[5, 0]) > 0.0009
    slope = 6 * pre[7, 1]
    cases = {}
    for tag, trial in plane["trials"].items():
        dw = float(Q(trial["high_minus_low"]["switch"][0]))
        observed = x[tag + "+"] - x[tag + "-"]
        err = abs(observed - 6 * dw * pre).max()
        assert err < (2 + 12 * abs(dw)) * EPS
        cases[tag] = {
            "dw": dw,
            "predicted": slope * dw,
            "observed": observed[7, 1],
            "error": err,
        }
    response = np.array([[aux[5, 0], pre[5, 0]], [aux[7, 1], pre[7, 1]]])
    c = levels[1] - levels[2]
    return {
        "occupancy_difference": pre[7].tolist(),
        "switch_coefficient": slope,
        "electric_change": float(pre[7] @ levels),
        "first_seven_maximum": abs(pre[:7]).max(),
        "electric_prediction": c * slope / 6,
        "two_readings": response.tolist(),
        "determinant": float(np.linalg.det(response)),
        "transfers": cases,
        "target_nats_per_vacancy_change": 3 * log(3) / 10 / slope,
    }


def make():
    raw, material, chart, exchange = [json.loads(p.read_bytes()) for p in FILES]
    plane = json.loads(MATCHED.read_bytes())
    assert (
        len({v["manifest_sha256"] for v in [raw, material, chart, exchange, plane]})
        == 1
    )
    assert raw["attempts"] == N and digest(MATCHED) == raw["plane"]
    assert [digest(p) for p in FILES[1:3]] == [raw["material"], raw["chart"]]
    results = {t: compare(lab, plane) for t, lab in raw["receivers"].items()}
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "inputs": {p.name: digest(p) for p in [*FILES, MATCHED]},
        "frequency_error": EPS,
        "failure_bound": 2 * 2 * 13 * 8 * 4 * exp(-2 * N * (EPS - 2e-12) ** 2),
        "receivers": results,
        "fixed_volume_target": log(3) / 20,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
