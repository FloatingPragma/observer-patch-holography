"""Infer both signed displacement prices and forecast B's beat without field labels."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import asin, hypot, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from ...runner import check
from ..slice202 import long


def reports(t, mirror=False):
    """Two fresh terminal banks per contact. First informative visit to each."""
    h_lower = t["charge_A"] == 0
    k = 1 if t["birth_first"] else -1
    labels = {0: 4 if h_lower else 5, 1: 5 if h_lower else 4, 2: 0}
    e = np.array([t["write_AH"], t["gate_reference"]])
    if mirror:
        e = -3 - e + np.array([6 * int(h_lower), 0])
    s = Sector(((0, 1), (0, 2))[::k], labels, e[::k])

    def meter(n, j):
        v = s.evolve(n)
        leaf = s.edges[j][1]
        p = np.sum(abs(v[np.array(s.words)[:, leaf] == 5]) ** 2)
        o = np.sum(abs(v - v[s.swaps[j]]) ** 2) / 4
        if not mirror and n in long.STOPS:
            r = t["stops"][long.STOPS.index(n)]
            assert abs(p - r[leaf]) < 1e-13
            if leaf == 2:
                assert abs(o - r[4]) < 1e-13
        return float(p), float(o)

    skip = int(h_lower and k == -1)
    if skip:
        np.testing.assert_allclose(meter(1, 0), [0, 0.5], atol=1e-14, rtol=0)
    obs = []
    for n in (1 + skip, 2 + skip):
        j = (n - 1) % 2
        leaf = s.edges[j][1]
        initial = int(h_lower and leaf == 1)
        np.testing.assert_allclose(meter(n - 1, j), [initial, 0.5], atol=1e-14, rtol=0)
        p, o = meter(n, j)
        obs.append(dict(count=n, leaf=leaf, initial=initial, p=p, odd=o))
    return obs


def decode(obs):
    """No source field, electric coefficient or exchange rate arguments."""
    ratios = [(0.5 - m["odd"]) / (m["p"] - m["initial"]) for m in obs]
    scale = hypot(1, ratios[0])
    g = asin(sqrt(abs(obs[0]["p"] - obs[0]["initial"])) * scale) / scale
    d = {m["leaf"]: 2 * g * q for m, q in zip(obs, ratios, strict=True)}
    # Word order H,A,B. Drop the common field price and keep inactive offsets.
    rates = []
    for sign in [1, -1]:
        u = np.eye(3)
        for m in sorted(obs, key=lambda a: a["count"] % 2, reverse=True):
            i = 0 if m["leaf"] == 1 else 2
            v = np.eye(3)[i] - np.eye(3)[1]
            a = np.diag([d[1], 0, d[2]]) + g * np.outer(v, v)
            a[2 - i, 2 - i] += g * (1 - sign)
            u = expm(-1j * a) @ u
        rates.append(
            float(np.min((-np.angle(np.linalg.eigvals(u)) + 0.5) % (2 * np.pi) - 0.5))
        )
    return dict(exchange=g, prices=[d[1], d[2]], gap=rates[1] - rates[0])


def read():
    src = (long.HERE / "long_13952.json").read_bytes()
    beat = (long.HERE.parent / "rest_reference/beat.json").read_bytes()
    data, ref = json.loads(src), json.loads(beat)
    assert sha256(src).hexdigest() == ref["source_sha256"]
    manifest = long.HERE / "receipts/level202-r13952/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == ref["manifest_sha256"]
    weights = Counter(p for x in data["examples"] for p in x["panels"])
    panels = {}
    for key, t in data["panels"].items():
        obs, mirror = reports(t), reports(t, True)
        result = decode(obs)
        r = ref["panels"][key]
        assert abs(result["gap"] - r["gap"]) < 1e-12
        assert all(
            round(result["gap"] * 1024 / (2 * np.pi)) in row["peak_indices"]
            for row in r["readings"]
        )
        assert all(
            abs(a["p"] - b["p"]) < 1e-13 and abs(a["odd"] + b["odd"] - 1) < 1e-13
            for a, b in zip(obs, mirror, strict=True)
        )
        panels[key] = dict(triples=weights[key], reports=obs, mirror=mirror, **result)
    # A known unit decrement on the first triple fixes chi. No other
    # baseline or prepared field enters the label decoder.
    a, b = data["examples"][0]["panels"]
    chi = (panels[a]["prices"][1] - panels[b]["prices"][1]) / 6
    for key, row in panels.items():
        h, f = [(d / chi - 9) / 6 for d in row["prices"]]
        start = [h + 3 * sum(m["initial"] for m in row["reports"]), f]
        t = data["panels"][key]
        np.testing.assert_allclose(
            start, [t["write_AH"], t["gate_reference"]], atol=1e-12, rtol=0
        )
        row["inferred_start"] = start
    return dict(
        electric=chi,
        manifest_sha256=data["manifest_sha256"],
        source_sha256=ref["source_sha256"],
        beat_sha256=sha256(beat).hexdigest(),
        panels=panels,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    rec = read()
    path = Path(__file__).with_suffix(".json")
    if p.parse_args().write:
        path.write_text(json.dumps(rec, indent=2, allow_nan=False) + "\n")
    check(rec, json.loads(path.read_bytes()))
    print("Sharp signed prices and predicted stationary gaps verified")
