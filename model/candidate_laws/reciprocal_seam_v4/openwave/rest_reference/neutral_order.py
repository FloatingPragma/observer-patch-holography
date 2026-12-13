"""First sharp charge population sensitive to neutral parity on eligible triples."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from ..slice202 import long


def calibrate(s, link):
    """Active contact alone, with the lower initially at the centre."""
    centre = next(i for i, w in enumerate(s.words) if w[0] == 5)
    v = expm(-1j * s._generator((link,)))[:, centre]
    swap = s.swaps[link]
    crossing = float(abs(v[swap[centre]]) ** 2)
    odd = float(np.linalg.norm(v - v[swap]) ** 2 / 4)
    return [crossing, odd]


def predict(contacts, starts_at_a):
    """Return sharp minus even from two isolated calibrations on the short branch."""
    b = []
    d = []
    for p, odd in contacts:
        r = (0.5 - odd) / p
        u = np.sqrt(p * (1 + r * r))
        assert 0 < u < 1
        b.append(np.sqrt(1 - u * u) + 1j * r * np.sqrt(p))
        d.append(2 * r * np.arcsin(u) / np.sqrt(1 + r * r))
    p = contacts[0][0]
    angle = d[0] + 2 * np.angle(b[0]) + np.angle(b[1]) - d[1] / 2
    sign = 1 if starts_at_a else -1
    return float(sign * np.sqrt(2) * p * (1 - p) * abs(b[1]) * np.sin(angle))


def infer(p, even, odd):
    if abs(even - odd) < 1e-12:
        raise ValueError("No resolved neutral comparison")
    return (p - even) / (odd - even)


def panel(t, count):
    order = 1 if t["birth_first"] else -1
    a = 5 if t["charge_A"] == -3 else 4
    s = Sector(
        ((0, 1), (0, 2))[::order],
        {0: a, 1: 9 - a, 2: 0},
        (t["write_AH"], t["gate_reference"])[::order],
    )
    skipped = int(a == 4 and order == -1)
    stop = skipped + 3
    contacts = [calibrate(s, j) for j in (skipped, 1 - skipped)]
    expected = predict(contacts, a == 5)
    left = s.launch()
    other = tuple({4: 0, 0: 4, 5: 5}[c] for c in s.initial)
    right = np.eye(6)[s.words.index(other)]
    extra = (left + np.exp(1j * np.pi / 3) * right) / np.sqrt(2)
    initial = np.array(
        [left, (left + right) / np.sqrt(2), (left - right) / np.sqrt(2), right, extra]
    ).T
    mask = np.array(s.words)[:, 0] == 5
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    v = initial
    records = []
    for j in range(6):
        row = (abs(v[mask]) ** 2).sum(0)
        records.append(row.tolist())
        assert abs(row[0] - row[3]) < 1e-13
        assert abs(row[0] - (row[1] + row[2]) / 2) < 1e-13
        if j < stop:
            assert np.ptp(row) < 1e-13
        if j in (0, 1, 2, 4):
            assert abs(row[0] - t["stops"][long.STOPS.index(j)][0]) < 1e-12
        v = gates[j % 2] @ v
    sharp, even, odd, _, test = records[stop]
    assert abs(sharp - even - expected) < 1e-13
    w = infer(test, even, odd)
    _, e, o, _, held = records[5]
    assert abs(held - (e + w * (o - e))) < 1e-13
    return dict(
        issuers=count,
        gate_reference=t["gate_reference"],
        count=stop,
        sharp=sharp,
        even=even,
        odd=odd,
        sharp_minus_even=sharp - even,
        inferred_odd_weight=infer(sharp, even, odd),
        link_crossing_and_odd=contacts,
        predicted_sharp_minus_even=expected,
        earlier=records[:stop],
        swapped_and_phase=records[stop][3:],
        phase_inferred_weight=w,
        count_five=records[5],
        phase_predicted_at_five=e + w * (o - e),
    )


def read():
    source = (long.HERE / "long_13952.json").read_bytes()
    raw = Path(__file__).with_name("eligible.json").read_bytes()
    roster, data = json.loads(raw), json.loads(source)
    assert roster["source_sha256"] == sha256(source).hexdigest()
    assert roster["manifest_sha256"] == data["manifest_sha256"]
    assert roster["run"] == data["run"] == "level202-r13952"
    assert tuple(data["stops"]) == long.STOPS and data["columns"][0] == "lower_A"
    panels = {}
    by_count = {"3": 0, "4": 0}
    positive = 0
    for group in roster["issuer_index"]["groups"]:
        first, second = group["panels"]
        n = group["count"]
        for key in (first, second):
            assert key == f"panel_{len(panels):02d}"
            panels[key] = panel(data["panels"][key], n)
        x, y = panels[first], panels[second]
        assert (x["gate_reference"], y["gate_reference"]) == (0, -1)
        assert x["count"] == y["count"]
        assert x["sharp_minus_even"] * y["sharp_minus_even"] > 0
        by_count[str(x["count"])] += n
        if x["sharp_minus_even"] > 0:
            positive += n
    total = sum(by_count.values())
    assert total == roster["counts"]["settled_B_0"] == 164592
    return dict(
        release=roster["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        seed=data["seed"],
        eligible_sha256=sha256(raw).hexdigest(),
        long_sha256=sha256(source).hexdigest(),
        issuers=total,
        by_count=by_count,
        positive=positive,
        negative=total - positive,
        columns=["sharp", "even", "odd", "swapped", "phase_pi_over_three"],
        panels=panels,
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
