"""Independent work from the one-comparison phase at each wavelength."""

import json
import argparse
from pathlib import Path
from functools import lru_cache
import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.source.diamond.line import (
    pulse,
)

HERE = Path(__file__).resolve().parent


@lru_cache(None)
def calibration(period):
    u, v = np.mgrid[:period, :period] * (2 * np.pi / period)
    lmb = 4 * (np.sin(u / 2) ** 2 + np.sin(v / 2) ** 2 + np.sin((u - v) / 2) ** 2)
    theta = 2 * np.arcsin(np.sqrt(lmb) / 6)
    gain = np.sinc(theta / np.pi) ** -1
    a, b = np.sin(u) + np.sin(u - v), np.sin(v) - np.sin(u - v)
    speed2 = (
        2 * (a * a + a * b + b * b) / 3 / np.where(lmb == 0, 1, lmb * (1 - lmb / 36))
    )
    return lmb, theta, gain, speed2


@lru_cache(None)
def energy(period, name):
    lmb, theta, gain, speed2 = calibration(period)
    if name == "tight":
        spectrum = np.ones_like(lmb)
    else:
        kind, n, m = name.split("/")
        n, m = int(n), int(m)
        if kind == "disk":
            i, j = np.mgrid[:period, :period]
            i, j = [(d + period // 2) % period - period // 2 for d in (i, j)]
            profile = np.maximum(1 - (i * i + i * j + j * j) / (n * n), 0) ** (m - 0.5)
            spectrum = abs(np.fft.fft2(profile)) ** 2
        else:
            assert kind == "line"
            # Record of a unit central flux and its time reverse.
            window = (1 - (np.arange(n) / n) ** 2) ** m
            amplitude = 1 + 2 * sum(
                w * np.cos(k * theta) for k, w in enumerate(window) if k
            )
            spectrum = amplitude**2 * n / pulse.KAPPA
    e = lmb * spectrum / 6
    return dict(
        work=np.mean(e), phase=np.mean(e * gain), travel=np.mean(e * gain * speed2)
    )


def run():
    data = json.loads((HERE / "readings.json").read_text())
    output = {}
    for period, d in data.items():
        tab = {}
        for key, both in d["pairs"].items():
            rows = {}
            a, b = key.split("/")
            for name, r in both.items():
                e = energy(int(period), name)
                rec = d["data"][a]["readings"][name]
                np.testing.assert_allclose(rec["energy"], e["work"], rtol=2e-13)
                rows[name] = dict(
                    **e,
                    receiver_over_phase=r["pair"] * e["work"] / e["phase"],
                    time_over_travel=rec["curvature"] * e["work"] / e["travel"],
                )
            tab[key] = rows
        output[period] = tab
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    obj = run()
    if p.parse_args().verify:
        saved = json.loads((HERE / "calibration.json").read_text())

        def check(a, b):
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                for k in a:
                    check(a[k], b[k])
            else:
                np.testing.assert_allclose(a, b, rtol=3e-12)

        check(obj, saved)
        print("Verified both independent energy readings and the velocity control.")
    else:
        print(json.dumps(obj, indent=2, allow_nan=False))
