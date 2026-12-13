"""Predict a conserved duration mean from A's short neutral-order test."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from ...runner import check
from .neutral_order import infer

HERE = Path(__file__).resolve().parent
ERROR = 0.0001


def panel(charge, meter, trials, epsilon):
    # Breadth-first arrangement order. The swapped neutral labels are three
    # hops away if the lower starts at A, otherwise one hop on A-B.
    start_a = charge["earlier"][0][0] == 1
    mirror = 5 if start_a else (1 if charge["count"] == 4 else 2)
    j = 6 + 2 * (mirror - 1)
    scale = meter["scale"]
    rates = [n * scale / trials for n in meter["yes"]]
    assert len(rates) == 36
    even = rates[j]
    sharp = (rates[0] + rates[mirror]) / 2
    odd = 2 * sharp - even
    # Same simultaneous coverage and delay leakage as the original meter.
    leak = 5 * scale * (0.17**10 + 1e-10)
    radius = 3 * scale * epsilon + leak + 1e-10
    assert abs(rates[j + 1] - sharp) <= 2 * scale * epsilon + 1e-10
    e, o = charge["even"], charge["odd"]
    w = infer(charge["swapped_and_phase"][1], e, o)
    assert abs(infer(charge["sharp"], e, o) - 0.5) < 1e-12
    assert abs(w - 0.25) < 1e-12
    assert abs(o - e) > 2 * ERROR
    return dict(
        issuers=charge["issuers"],
        gate_reference=charge["gate_reference"],
        mirror=mirror,
        even=even,
        odd=odd,
        sharp=sharp,
        radius=radius,
        contrast_lower=odd - even - 2 * radius,
        phase_pi_over_three=even + w * (odd - even),
        charge_to_duration_radius=radius
        + abs(odd - even) * 2 * ERROR / (abs(o - e) - 2 * ERROR),
    )


def read():
    raw = (HERE / "neutral_order.json").read_bytes()
    meter = (HERE.parent / "consensus/lapse.json").read_bytes()
    order, lapse = json.loads(raw), json.loads(meter)
    assert order["release"] == lapse["release"]
    assert order["manifest_sha256"] == lapse["level_202_manifest"]
    assert order["long_sha256"] == lapse["inputs"]["long_13952.json"]
    assert order["panels"].keys() == lapse["panels"].keys()
    panels = {
        key: panel(
            row,
            lapse["panels"][key],
            lapse["runs_per_setting"],
            lapse["frequency_radius"],
        )
        for key, row in order["panels"].items()
    }
    return dict(
        release=order["release"],
        run=order["run"],
        manifest_sha256=order["manifest_sha256"],
        neutral_order_sha256=sha256(raw).hexdigest(),
        lapse_sha256=sha256(meter).hexdigest(),
        issuers=order["issuers"],
        units="radians per continuing count of A",
        charge_frequency_error=ERROR,
        panels=panels,
        absolute_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    report = read()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(report, indent=2) + "\n")
    check(report, json.loads(path.read_bytes()))
    print(path.name, "verified")
