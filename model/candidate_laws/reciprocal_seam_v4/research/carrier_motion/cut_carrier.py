"""Measure the angular scalar kernel by opposite polarizations on a single guide axis."""

import json
from math import pi, sqrt

import numpy as np
from scipy.special import betainc

from . import cut_clock as clock
from . import cut_speed as raw
from .registration import HERE, digest

PATH = HERE / "cut_carrier_signs.json"
H = 770
LAGS = np.arange(-H, H + 1)
STOPS = np.arange(H + 1)
WINDOW = betainc(5, 5, np.clip((H - abs(LAGS)) / (H / 2), 0, 1))
EPS = 1e-12
GAIN = np.cos(pi / 8) + np.sin(pi / 8)
ROOT = sqrt(2 * pi)


def read(panel, d):
    x, y, a, b = 2 * np.array(panel[str(d)]).T - 1
    return np.array([GAIN * (x + 1j * y), GAIN * sqrt(2) * (a + 1j * b)])


def acquire():
    dossier = json.loads(PATH.read_bytes())
    assert digest(clock.MANIFEST) == dossier["manifest_sha256"]
    return {
        (h, int(d)): read(panel, d)
        for h, panel in dossier["panels"].items()
        for d in panel
    }


def ordered(rows):
    return {
        (h, d): np.column_stack([np.conj(rows[h, -d][:, :0:-1]), value])
        for (h, d), value in rows.items()
    }


class Reader:
    def __init__(self, tapes, n, grid=96):
        # Resolve upper detunings first. No distance, delay or angular
        # coordinates enter this map from measured signs to two spectra.
        self.n = n
        self.p = np.arange(12 * grid + 1) / grid
        self.q = np.arange(24 * grid + 1) / grid
        # Positive seven-point Newton-Cotes blocks on the frequency axes.
        self.weights = np.resize([82.0, 216.0, 27.0, 272.0, 27.0, 216.0], len(self.p))
        self.weights[[0, -1]] = 41.0
        self.weights /= 140 * grid
        tr = np.exp(1j * (pi / 2 + self.p[:, None] / n) * LAGS) * WINDOW / (2 * pi)
        signals = np.stack(list(tapes.values())).reshape(-1, len(LAGS))
        spectra = (signals @ tr.T).reshape(len(tapes), 2, -1)
        self.maximum = abs(spectra).max(axis=(0, 2))
        self.band = dict(zip(tapes, spectra, strict=True))
        self.history = np.exp(-1j * np.outer(STOPS / n, self.q)) * self.gaussian(0)
        self.first_error = 2 * sqrt(2) * EPS * GAIN * WINDOW.sum() / (2 * pi)

    def gaussian(self, c):
        return pi**2 * ROOT * np.exp(-0.5 * (self.q - c) ** 2)

    def error(self, c):
        a, b = self.maximum
        x = self.first_error
        y = sqrt(2) * x
        return (
            self.gaussian(c)
            @ np.convolve(self.weights, self.weights)
            * (a * y + b * x + x * y)
        )

    def pair(self, home, d, pols):
        a = self.band[home + pols[0], d][0]
        b = self.band[home + pols[1], d][1]
        return np.convolve(a * self.weights, b * self.weights)

    def sky(self, h, d):
        return (self.pair(h, d, "+-") + self.pair(h, d, "-+")) / 2

    def line(self, h, d):
        return (self.pair(h, d, "++") + self.pair(h, d, "--")) / 2


def pulse(r, n):
    t = STOPS / n
    if r == 0:
        return pi * t * np.exp(-0.5 * t * t)
    return pi / (2 * r) * (np.exp(-0.5 * (t - r) ** 2) - np.exp(-0.5 * (t + r) ** 2))


def record(wave, target):
    j = int(wave.argmax())
    gap = wave[j] - np.delete(wave, j).max()
    return {
        "peak": j,
        "prediction": int(target.argmax()),
        "height": wave[j],
        "expected_height": target.max(),
        "margin": gap,
        "fractional_profile_error": abs(wave - target).max() / target.max(),
    }


def report(run, echoes):
    keys = [(h[:-1], d) for h, d in run.band if h.endswith("+")]
    sky = np.stack([run.sky(*k) for k in keys])
    waves = -(sky @ run.history.T).imag
    observed = dict(zip(keys, waves, strict=True))
    repeated = max(abs(observed[h, d] - observed["A", abs(d)]).max() for h, d in keys)
    comparison = {
        d: record(w, pulse(sqrt(2) * d / run.n, run.n))
        for (h, d), w in observed.items()
        if h == "A" and d >= 0
    }
    arms = {}
    ids = echoes["first_taps"]
    for (a, b), row in echoes["echoes"].items():
        d = (ids[b] - ids[a]) // 2
        tau = row["sweeps"] / 2
        target = pulse(tau / run.n, run.n)
        arms[a + b] = {
            "half_echo": tau,
            "delay_error_on_profile": pi * row["response_error"] / (4 * run.n),
            **record(observed[a, d], target),
        }
    return {
        "N": run.n,
        "shapes": comparison,
        "independent_arms": arms,
        "max_repeat_difference": float(np.ceil(repeated * 1e12) * 1e-12),
        "signal_error": run.error(0),
    }


def make():
    raw_data = json.loads(PATH.read_bytes())
    tapes = ordered(acquire())
    echoes = json.loads(raw.ECHO.read_bytes())
    old = json.loads((HERE / "cut_speed.json").read_bytes())
    assert (
        old["manifest_sha256"]
        == echoes["manifest_sha256"]
        == raw_data["manifest_sha256"]
    )
    assert old["source_sha256"][raw.ECHO.name] == digest(raw.ECHO)
    first = Reader(tapes, 32)
    scan = report(first, echoes)
    run = Reader(tapes, 64)
    aa = run.band["A+", 0][:, 0]
    local = run.sky("A", 0)
    orient = {
        c: {
            "measured": (run.gaussian(c) @ local).real,
            "predicted": raw.predicted(0, c),
            "resolution": run.error(c),
        }
        for c in (0, 1, -1)
    }
    db = {}
    for b in "BG":
        p = "D" + b
        ids = echoes["first_taps"]
        d = (ids[b] - ids["D"]) // 2
        q = run.gaussian(0)
        f = q @ run.pair("D", d, "++")
        db[p] = {
            "opposite": (q @ run.sky("D", d)).real,
            "matched": (q @ run.line("D", d)).real,
            "both_plus": [f.real, f.imag],
            "reference": old["same_distance"][p],
        }
    # Distinguish the same time filter on the original, unpolarized tapes.
    legacy = json.loads(raw.SIGNS.read_bytes())["panels"]
    baseline = {("D+", d): np.stack(raw.read(legacy["D"], d)[:2]) for d in [0, 64, -64]}
    mixed = Reader(ordered(baseline), 64)
    unbiased = (mixed.gaussian(0) @ mixed.pair("D", 64, "++")).real
    return {
        **{
            k: raw_data[k]
            for k in (
                "release",
                "run",
                "manifest_sha256",
                "seed",
                "first_taps",
                "writes_per_sweep",
            )
        },
        "sources": {
            k.name: digest(k)
            for k in [PATH, raw.ECHO, raw.SIGNS, HERE / "cut_speed.json"]
        },
        "sign_tolerance": EPS,
        "measured_edges": aa.real.tolist(),
        "expected_edges": [1 / (sqrt(2) * pi), sqrt(2) / pi],
        "frequency": orient,
        "N64": db,
        "upper_unpolarized": unbiased,
        "retarded_shape": scan,
        "scope": "Prepared polarization and positive detuning. Two-sided ordered signs on one line. Time orientation and quadrature are supplied. No direct causal intervention or proper time identification.",
    }


if __name__ == "__main__":
    print(json.dumps(clock.clean(make()), indent=2, allow_nan=False))
