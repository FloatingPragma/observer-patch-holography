"""Check all projected drift predictions separately from the interval calculation."""

from math import pi, sqrt
import json
from pathlib import Path
import numpy as np

from ...research.strings.study import amplitude, phases
from . import speed, trio, window


def test_every_stop():
    data = json.loads(Path(window.__file__).with_suffix(".json").read_bytes())
    target = json.loads(Path(window.__file__).with_name("release.json").read_bytes())
    direct = {r["count"]: r["gaps_below"]["10"] for r in target["registered"]}
    taper, modes = trio.prepare()
    w = np.array([complex(*z) for z in modes.values()])
    w /= np.linalg.norm(w)
    a = np.fft.fft(taper, speed.SIZE) / np.linalg.norm(taper)
    drift = np.zeros(51)
    weight = 0
    for j in range(-16, 17):
        k = pi * (0.5 + j / speed.SIZE)
        b = 3 / np.tan(k)
        t = (1 + b + np.sqrt(10 + b * b)) / 2
        z, _, lam = phases(3, t)
        overlap = np.vdot([amplitude(x, t) for x in modes], w)
        prob = abs(a[j] * overlap) ** 2 / speed.SIZE
        weight += prob
        if j == 0:
            ref = lam
        # Use the central phase of the mode, also for negative j.
        central = phases(3, (1 + sqrt(10)) / 2)[2]
        for m in range(51):
            h = round(m / sqrt(10))
            drift[m] += prob * abs(lam**m - central**m * (-z) ** (-h)) ** 2
    assert abs(central - ref) < 1e-14
    assert len(data["stops"]) == 51
    assert data["source_sha256"] == target["source_sha256"]
    assert data["worst"] == min(data["stops"], key=lambda r: r["lower_ppm"])
    for i, r in enumerate(data["stops"]):
        assert r["count"] == 7 * i and r["shift"] == 2 * round(i / sqrt(10))
        d = sqrt(drift[i] + 4 * (1 - weight))
        assert d < r["distance_bound"] < d + 1.001e-6
        floor = (
            1 - (sqrt(1 - r["template_close"] + 0.000001) + r["distance_bound"]) ** 2
        )
        assert 0.98317 < r["lower_ppm"] / 1e6 < floor
        if i * 7 in direct:
            assert direct[i * 7] > floor
