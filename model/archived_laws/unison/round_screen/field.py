"""Conditional law of complete Arc detector bands and common-pulse contrasts."""

import argparse
import json
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.special import log_ndtr

from .. import record_law
from . import bands, receive

OUTPUT = Path(__file__).with_suffix(".json")
H, S = bands.H, bands.S


def frequencies(radius, count):
    degree = np.array([isqrt(i) for i in range(count)])
    return bands.SPEED * (degree + 0.5) / radius


def first_close(k, drive, z, wave):
    """One separating event. Choose its direction before using the reports."""

    def gaussian(kick, drift):
        var = 1 / S + k * (
            1.5 * (1 + kick * drift) ** 2 + drift**2 * (1.5 + S * k / 4) + S / 2
        )
        return np.sqrt(k) * drift * drive, var

    a, va = gaussian(-H * k / 2, H)
    b, vb = gaussian(*wave)
    delta = a - b
    half = (delta @ delta) / 2
    if half == 0:
        return dict(separates=False)
    sd_a, sd_b = np.sqrt([va @ delta**2, vb @ delta**2])
    loss = np.logaddexp(log_ndtr(-half / sd_a), log_ndtr(-half / sd_b))
    centered = delta @ (z - (a + b) / 2)
    return dict(
        separates=True,
        source_distance_sd=float(half / sd_a),
        comparison_distance_sd=float(half / sd_b),
        observed_over_source_mean=float(centered / half),
        log10_sum_error_probabilities=float(loss / np.log(10)),
    )


def contrasts(a, b, c):
    """Columns are opening, rate, closing and drive on the same modal basis."""
    if not (a.shape[1] >= b.shape[1] >= c.shape[1]):
        raise ValueError("pass order changed")
    n = c.shape[1]
    return (a[:, : b.shape[1]] - b) / np.sqrt(2), (
        a[:, :n] + b[:, :n] - 2 * c
    ) / np.sqrt(6)


def panel(k, radius, streams):
    """Relative entropy and observed log score for independent report paths."""
    wave = record_law.rotation(frequencies(radius, len(k)))
    alternatives = dict(wave=wave, frozen=(0 * k, 0 * k))
    lengths = [d.shape[1] for d in streams]
    result = dict(lengths=lengths, rows=[])
    if not all(lengths):
        return result
    scores = {
        key: [record_law.path(k, S, *d, alt) for d in streams]
        for key, alt in alternatives.items()
    }
    for size in sorted({1, 8, 32, max(lengths)}):
        if size > min(lengths) and size != max(lengths):
            continue
        t = [min(size, n) for n in lengths]
        for degree in range(isqrt(len(k))):
            count = (degree + 1) ** 2
            row = dict(passes=t, degree=degree, reports=3 * sum(t) * count)
            for name, paths in scores.items():
                kl, log, chi = sum(
                    path[i - 1, :count].sum(axis=0)
                    for i, path in zip(t, paths, strict=True)
                )
                row[name] = dict(
                    kl=float(kl),
                    log_ratio=float(log),
                    tv_upper=min(1.0, float(np.sqrt(kl / 2))),
                )
                row["source_chi2"] = float(chi)
            result["rows"].append(row)
    return result


def run():
    if H != record_law.H:
        raise ValueError("different calibrated step")
    raw, large = [], {}
    faces = None
    for seed in bands.RUNS:
        log, tape, receipts = receive.both(seed)
        if log["faces"] != faces:
            if large:
                raise ValueError("different contrast charts")
            faces = log["faces"]
            sphere = bands.chart(faces)
            system = bands.modes(sphere)
        k, y, p, z, drive, launch = bands.project(log, tape, sphere, system)
        count = isqrt(len(k)) ** 2
        k = k[:count]
        stream = np.stack([y, p, z, drive])[:, :, :count]
        row = dict(seed=seed, receipts=receipts, **panel(k, sphere.radius, [stream]))
        if log["level"] == 3:
            wave = record_law.rotation(frequencies(sphere.radius, count))
            row["first_close"] = first_close(k, drive[0], z[0], wave)
            large[seed] = stream, launch
        raw.append(row)
    streams, launches = zip(*(large[i] for i in (1804, 3804, 2804)))
    for other in launches[1:]:
        np.testing.assert_array_equal(other, launches[0][: len(other)])
    return dict(raw=raw, joint_contrasts=panel(k, sphere.radius, contrasts(*streams)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    text = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUTPUT.write_text(text)
    else:
        print(text, end="")
