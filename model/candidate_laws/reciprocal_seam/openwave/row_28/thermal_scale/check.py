"""Reanalyse the two matched Level 202 hands. Temperature ratios are forecasts."""

import hashlib
import json
from math import atan2, exp, pi, sqrt
from pathlib import Path

ROW = Path(__file__).resolve().parent.parent


def read(path, digest):
    raw = (ROW / path).read_bytes()
    assert hashlib.sha256(raw).hexdigest() == digest
    return json.loads(raw)


def compare():
    action = read(
        "action_area/record.json",
        "d680a4bd65f2e7742acb3a2c1213fdc940ff7e5f6bf7f53cc7668207827ee2df",
    )
    marks = read(
        "beacon_observation/results.json",
        "5735f574a308bd1c36c808906237848c1e41dd2e27935437327d9dfb854e47c7",
    )
    corners = read(
        "action_area/faces.json",
        "4e7b101c484418f0ca5da40ee1564367cdec25cc5e5b223d3e089219d7bd17f3",
    )["corners"]
    assert action["release"] == "20261203-electric-seams-v1"
    assert marks["receiver_key_offset"] == action["centre"] == 1597151118
    left, right = ({owner for owner, _ in corners[f]} for f in ("0", "2"))
    assert len(left) == len(right) == 6 and left.isdisjoint(right)
    hand = marks["passive_instrument"]
    assert hand["simultaneous_99_percent_per_phase_error_radians"] < 0.00821
    n = hand["independent_copies_per_quadrature"]
    spans = []
    for link, address, rim in zip(
        marks["direct_seams"][:2], (1597151106, 1597151119), (left, right), strict=True
    ):
        assert address == link["source_key_offset"] and address in rim
        ends = link["identities"][::6]
        assert [(t["emission_version"], t["receiving_version"]) for t in ends] == [
            (9, 10),
            (61, 62),
        ]
        (panel,) = [p for p in hand["clock_panels"] if p["key_offset"] == address]
        assert panel["pulses_per_commit"] == 1
        phases = [atan2(6 * s - n, 6 * c - n) for c, s in panel["clicks"][9:62]]
        steps = [(b - a) % (2 * pi) for a, b in zip(phases, phases[1:])]
        assert all(0.02 < step < pi - 0.02 for step in steps)
        spans.append(sum(steps))
    a, b = spans
    # Same received endpoints, so the common receiver phase cancels exactly.
    pad = 0.01643
    lo, hi = (b - pad) / (a + pad), (b + pad) / (a - pad)
    assert lo < 1 < hi < 1.001
    lower = 1 / (hi**2 - 1) - 1
    assert lower > 500
    assert lo < sqrt(1002 / 1001) < hi < sqrt(2)
    print(action["manifests"]["level202-r3000"])
    print("source spans", a, b, "ratio interval", lo, hi, "offset lower", lower)
    for missing in (1, 2):
        beta = sqrt(2 * pi * 1.6309682414 * missing)
        print(
            "hypothetical missing faces, beta, up/down",
            missing,
            beta,
            exp(-beta * (5 - sqrt(5)) * pi / 12),
        )


if __name__ == "__main__":
    compare()
