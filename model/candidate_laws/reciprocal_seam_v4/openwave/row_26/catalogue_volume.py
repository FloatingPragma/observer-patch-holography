"""Do the same charge records identify an upper added to a fixed lower?"""

from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(__file__).with_suffix(".json")
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
UNIT = 10**9


def sectors(t):
    order = 1 if t["birth_first"] else -1
    edges = ((0, 1), (0, 2))[::order]
    flux = (t["write_AH"], t["gate_reference"])[::order]
    a = 5 if t["charge_A"] == -3 else 4
    sharp = Sector(edges, {0: a, 1: 9 - a, 2: 0}, flux)
    blank = Sector(
        edges, {i: 5 if v == 5 else 0 for i, v in enumerate(sharp.initial)}, flux
    )
    assert blank.exterior == sharp.exterior
    return sharp, blank


def embed(s, b):
    # Left-to-right order on H,A,B. Every sharp panel starts in order UV.
    even = np.zeros((6, 3))
    odd = np.zeros_like(even)
    for i, w in enumerate(s.words):
        j = b.words.index(tuple(0 if n == 4 else n for n in w))
        assert s.fluxes[i] == b.fluxes[j]
        even[i, j] = 1 / sqrt(2)
        odd[i, j] = even[i, j] * (
            1 if [w[k] for k in (1, 0, 2) if w[k] != 5] == [4, 0] else -1
        )
    both = np.column_stack((even, odd))
    assert np.linalg.norm(both.T @ both - np.eye(6)) < 1e-13
    assert np.linalg.norm((even + odd) @ b.launch() / sqrt(2) - s.launch()) < 1e-13
    for layer in s.layers:
        g = s._generator(layer)
        assert np.linalg.norm(g @ even - even @ b._generator(layer)) < 1e-13
        assert np.linalg.norm(even.T @ g @ odd) < 1e-13
    return even, odd


def inventory(s, v):
    return abs(v) ** 2 @ (np.array(s.words)[:, 0, None] == [5, 4, 0])


def entropy(x):
    return -sum(v * log(v) for v in x if v > 0)


def units(x):
    return int(round(x * UNIT))


def read(t, calibration, owners):
    s, b = sectors(t)
    even, odd = embed(s, b)
    control = odd @ b.launch()
    stop = calibration["count"]
    for n in range(6):
        v, w = s.evolve(n), b.evolve(n)
        a, c = inventory(s, v), inventory(b, w)
        assert np.linalg.norm(s.evolve(n, even @ b.launch()) - even @ w) < 1e-13
        rival = (c + inventory(s, s.evolve(n, control))) / 2
        assert abs(a[0] - rival[0]) < 1e-13
        if n < stop:
            assert (
                np.max(
                    abs(
                        abs(v) ** 2 @ (np.array(s.words) == 5)
                        - abs(w) ** 2 @ (np.array(b.words) == 5)
                    )
                )
                < 1e-13
            )
        if n == 2:
            assert min(a[1:]) > 0.249
            gain = entropy(a) - entropy(c)
            row = dict(
                owners_A_H_B=owners,
                issuers=calibration["issuers"],
                field=t["gate_reference"],
                loaded=list(map(units, a)),
                blank=list(map(units, c)),
                gain=units(gain),
            )
        if n == stop:
            assert (
                abs(a[0] - calibration["sharp"]) < 1e-13
                and abs(c[0] - calibration["even"]) < 1e-13
            )
            row.update(later_count=n, later_lower_shift=units(a[0] - c[0]))
    return row


def run():
    paths = (
        "slice202/receipts/level202-r13952/manifest.json",
        "slice202/long_13952.json",
        "rest_reference/eligible.json",
        "rest_reference/neutral_order.json",
    )
    raw = [(ROOT / f).read_bytes() for f in paths]
    digests = [sha256(v).hexdigest() for v in raw]
    long, roster, source = map(json.loads, raw[1:])
    assert (
        digests[0]
        == PIN
        == long["manifest_sha256"]
        == roster["manifest_sha256"]
        == source["manifest_sha256"]
    )
    assert digests[1] == roster["source_sha256"] == source["long_sha256"]
    assert digests[2] == source["eligible_sha256"]
    panels = {}
    positive = negative = 0
    for group in roster["issuer_index"]["groups"]:
        left, right = group["panels"]
        for key in (left, right):
            panels[key] = read(
                long["panels"][key], source["panels"][key], group["example"]["owners"]
            )
            assert panels[key]["issuers"] == group["count"]
        assert (
            panels[left]["later_lower_shift"] * panels[right]["later_lower_shift"] > 0
        )
        if panels[left]["later_lower_shift"] > 0:
            positive += group["count"]
        else:
            negative += group["count"]
    assert len(panels) == 12 and positive + negative == roster["counts"]["settled_B_0"]
    return dict(
        release=source["release"],
        run=source["run"],
        sha256=dict(zip(paths, digests, strict=True)),
        unit=UNIT,
        inventory_A_at_2=["lower", "upper", "vacancy"],
        gain_unit="nats",
        issuers_earlier_equal=positive + negative,
        later_increase=positive,
        later_decrease=negative,
        panels=panels,
        proper_volume=None,
        gravitational_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
