"""An electric-phase invariant orientation test on settled Spindle and Loom reports."""

import argparse
from dataclasses import dataclass
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
from scipy.special import ive

from model.candidate_laws.unison_loom import reader
from model.candidate_laws.unison_spindle.separated_charge import measure

WIDTH = 52


def blocks(data):
    a, b, c, d = np.moveaxis(data, -1, 0)
    return a + 1j * b, c + 1j * d


def sine(a, b):
    v = a**3 * b**2
    return np.divide(v.imag, abs(v), out=np.zeros_like(v.imag), where=v != 0)


def forecast(means, radii):
    a, b = means
    m = sine(a, b)
    for k, t, r in zip((3, 2), means, radii, strict=True):
        concentration = abs(t) * r / 3
        m *= ive(k, concentration) / ive(0, concentration)
    return m


@dataclass
class Score:
    n: int = 0
    sum_ms: float = 0.0
    sum_mm: float = 0.0
    price: float = 0.0

    def add(self, m, s):
        if m.shape != s.shape or not np.isfinite(m).all() or not np.isfinite(s).all():
            raise ValueError("invalid observations")
        self.n += m.size
        self.sum_ms += float((m * s).sum())
        self.sum_mm += float((m * m).sum())
        self.price += float(np.log(np.cosh(2 * m * s)).sum())

    def report(self):
        return dict(
            n=self.n,
            cross=self.sum_ms,
            energy=self.sum_mm,
            log_e=2 * self.sum_ms - self.price,
            reverse_log_e=-2 * self.sum_ms - self.price,
            calibration_limit=sqrt(2 * log(2000) * self.sum_mm),
            compatible=abs(self.sum_ms - self.sum_mm)
            <= sqrt(2 * log(2000) * self.sum_mm),
        )


def displacement(mesh):
    index = np.arange(mesh.corners)
    for corners, _, _ in mesh.rings:
        seq = np.sort(corners)
        index[seq] = np.roll(seq, 1)
    if np.any(index == np.arange(mesh.corners)):
        raise ValueError("unshifted corner")
    return index


def evaluate(panel, size):
    scores = {name: (Score(), Score()) for name in ("first", "later")}
    keys = set()
    for key, info, tape, signs, _ in measure.matched(panel):
        if info["level"] != 2 or key in keys or info["passes"] < 1:
            raise ValueError("unexpected panel")
        keys.add(key)
        shifted = displacement(reader.layout(info))
        # Pass no loop reports, detector signs or electric averages to the decoder.
        contrast = tape["lo"] - tape["hi"]
        inputs = {"lo": contrast, "hi": np.zeros_like(contrast)}
        output = reader.replay(info, inputs, signs != 0, stop=WIDTH)
        predicted = output["loop"]
        readings = tape["rate"][:WIDTH]
        if readings.shape != predicted.shape or readings.shape[1:] != (162, 4):
            raise ValueError("missing detector")
        a, b = blocks(readings)
        s = sine(a, b)
        m = forecast(blocks(predicted), (abs(a), abs(b)))
        other = forecast(blocks(predicted[:, shifted]), (abs(a), abs(b)))
        for window, sl in (("first", slice(1)), ("later", slice(1, None))):
            scores[window][0].add(m[sl], s[sl])
            scores[window][1].add(other[sl], s[sl])
    if len(keys) != size:
        raise ValueError("missing bookings")
    result = {}
    for window, (native, wrong) in scores.items():
        p = native.report()
        q = wrong.report()
        p["shifted"] = q
        p["resolved"] = bool(
            p["compatible"]
            and p["log_e"] >= log(1000)
            and max(q["log_e"], p["reverse_log_e"]) < log(1000)
        )
        result[window] = p
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", type=Path)
    parser.add_argument("--confirmation", action="store_true")
    args = parser.parse_args()
    panel = measure.archives(args.panel, confirmation=args.confirmation)
    print(
        json.dumps(
            evaluate(panel, 64 if args.confirmation else 192), indent=2, allow_nan=False
        )
    )
