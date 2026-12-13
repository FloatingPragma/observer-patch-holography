"""A terminal sign comparison for any fixed open-path priority order."""

from itertools import combinations, pairwise
import json
from math import pi

import numpy as np

from ...research.free_records.box import cli
from ..consensus import flight
from ..local_energy.binding import apparatus


def align(priority):
    """Sort the prefix by visit height, with edge 0 even."""
    heights = [0]
    for a, b in pairwise(priority):
        assert a != b
        heights.append(heights[-1] + (1 if b > a else -1))
    stop = max(heights)
    layers = [
        [j for j, h in enumerate(heights) if h <= level and (level - h) % 2 == 0]
        for level in range(min(heights), stop)
    ]
    return layers, stop % 2


def turn(v, contact, free=False):
    a, b, both = contact
    d = (v[a] - v[b]) * ((1 + 1j) / 2)
    v[a] -= d
    v[b] += d
    if free:
        v[both] *= -1j


def apply(v, banks, layers, free=False):
    out = v.copy()
    for layer in layers:
        for j in layer:
            turn(out, banks[j], free)
    return out


def signs(v, banks, parity):
    # Bulk triples contribute .5 X_active + T_active† X_inactive T_active.
    # Each missing triple supplies a bare X on the exposed contact.
    bulk, end = np.zeros((2, v.shape[1]))
    x = [2 * flight.signs(v, b)[:, 0] for b in banks]
    for j, b in enumerate(banks):
        if j % 2 == parity:
            probe = v.copy()
            turn(probe, b)
            for k in [j - 1, j + 1]:
                if 0 <= k < len(banks):
                    bulk += x[j] / 2 + 2 * flight.signs(probe, banks[k])[:, 0]
        if j == 0:
            end += x[j]
        if j == len(banks) - 1:
            end += x[j]
    return bulk, end


def read(mounted=False):
    chart = apparatus(mounted)
    data = json.loads(flight.SOURCE.read_bytes())
    for key in ("priority", "sites"):
        assert data[key] == chart[key][: len(data[key])]
    assert data["manifest_sha256"] == chart["manifest_sha256"]
    n = len(data["sites"])
    pairs = list(combinations(range(n), 2))
    x, y = np.transpose(pairs)
    banks = [flight.bank(pairs, [j]) for j in range(n - 1)]
    prefix, parity = align(data["priority"])
    aligned = [range(p, n - 1, 2) for p in (parity, 1 - parity)]
    rates = [
        (1 if r["direction"] == "inward" else -1) * pi / r["denominator"]
        for r in data["runs"]
    ]
    start = (flight.pulse(x - 15) * flight.pulse(y - 28))[:, None] * np.exp(
        1j * np.outer(x - y + 13, rates)
    )
    series = {}
    for label in ["registered", "free"]:
        v = start.copy()
        rows = []
        for m in range(13):
            prob = abs(v) ** 2
            np.testing.assert_allclose(prob.sum(axis=0), 1, rtol=0, atol=1e-13)
            for i, r in enumerate(data["runs"]):
                ref = r["records"][m][label]
                assert abs(prob[:, i] @ (y == x + 1) - ref["adjacent"]) < 1e-11
                assert abs(prob[:, i] @ (y - x) - ref["gap"]) < 1e-11
            # All terminal analysers stay fixed when the release changes.
            w = apply(v, banks, prefix)
            bulk, end = signs(w, banks, parity)
            raw = sum(signs(v, banks, parity))
            rows.append(np.stack([bulk + end, bulk, raw], axis=1))
            if m < 12:
                v = apply(v, banks, data["layers"], label == "free")
                if label == "registered":
                    np.testing.assert_allclose(
                        apply(v, banks, prefix),
                        apply(w, banks, aligned),
                        rtol=0,
                        atol=1e-13,
                    )
        series[label] = np.array(rows)
    path_prefix, path_parity = align(chart["priority"])
    return dict(
        release=data["release"],
        manifest_sha256=data["manifest_sha256"],
        sites=data["sites"],
        layers=data["layers"],
        prefix=prefix,
        parity=parity,
        long_guide=dict(
            holders=len(chart["sites"]),
            first=chart["sites"][0],
            last=chart["sites"][-1],
            counts=len(chart["layers"]),
            analyser_layers=len(path_prefix),
            turns=sum(map(len, path_prefix)),
            parity=path_parity,
        ),
        columns=["aligned Q", "aligned omit ends", "omit prefix"],
        unit="sign sum, complete sweeps at local counts 0,5,...,60",
        trials=[
            dict(
                direction=r["direction"],
                denominator=r["denominator"],
                **{k: a[:, i, :].round(13).tolist() for k, a in series.items()},
            )
            for i, r in enumerate(data["runs"])
        ],
    )


if __name__ == "__main__":
    cli(read, __file__)
