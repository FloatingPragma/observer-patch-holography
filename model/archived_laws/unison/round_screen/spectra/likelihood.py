"""Score actual Arc reports against predeclared Gaussian instruments, in nats.

Run from the RER root. Supplying --natural adds the unforced L3 archive.
See LIKELIHOOD.md for the conditional comparison and calibration inputs.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .. import bands, field, receive
from ... import record_law

MODELS = ("arc", "round", "frozen")
STROKES = ("opening", "rate", "closing")
UNFORCED = (1804, 2804, 3804, 41004)
SERIES_PREFIX = 96
BOUNDARY = 32


def innovations(k, radius, measurements, drive):
    """One-step predictive standardized residuals and log densities.

    measurements has axes (write, stroke, mode). Each prediction conditions
    on earlier reports in that model, including earlier strokes in the write.
    """
    k = np.asarray(k, float)
    n = len(k)
    if (not n or measurements.shape != (len(drive), 3, n)
            or drive.shape != (len(drive), n) or not len(drive)
            or not np.isfinite(k).all() or np.min(k) <= 0
            or not np.isfinite(measurements).all() or not np.isfinite(drive).all()
            or not np.isfinite(radius) or radius <= 0):
        raise ValueError("need a finite, nonempty calibrated report sequence")
    if bands.H != record_law.H:
        raise ValueError("incompatible time step")
    root = np.sqrt(k)
    a, b = record_law.rotation(field.frequencies(radius, n))
    kick = np.stack((-bands.H * k / 2, a, np.zeros(n)))
    drift = np.stack((np.full(n, bands.H), b, np.zeros(n)))
    # Parallel models, independent modes. Filtering starts from the prescribed
    # centered thermal law. Only observed pointers advance each estimate.
    m = np.zeros((3, n, 2))
    cov = np.tile(1.5 * np.eye(2), (3, n, 1, 1))
    residual = np.empty((3, len(drive), 3, n))
    logpdf = np.empty_like(residual)
    s = bands.S

    def observe(t, stroke, index, row, variance, recoil):
        u = cov[:, :, :, index] * row[None, :, None]
        var = variance + row * u[:, :, index]
        error = measurements[t, stroke] - row * m[:, :, index]
        z = error / np.sqrt(var)
        residual[:, t, stroke] = z
        logpdf[:, t, stroke] = -0.5 * (np.log(2 * np.pi * var) + z**2)
        gain = u / var[:, :, None]
        m[:] += gain * error[:, :, None]
        cov[:] -= gain[..., None] * u[:, :, None, :]
        cov[:, :, 1 - index, 1 - index] += recoil

    def shear(index, coefficient):
        j = 1 - index
        m[:, :, index] += coefficient * m[:, :, j]
        cov[:, :, index, index] += coefficient * (
            2 * cov[:, :, j, index] + coefficient * cov[:, :, j, j])
        cov[:, :, index, j] += coefficient * cov[:, :, j, j]
        cov[:, :, j, index] = cov[:, :, index, j]

    for t, impulse in enumerate(drive):
        observe(t, 0, 0, root, 1/s, s*k/4)
        shear(1, kick)
        m[:, :, 1] += impulse
        observe(t, 1, 1, np.ones(n), 0.5/s, s/2)
        shear(0, drift)
        observe(t, 2, 0, root, 1/s, s*k/4)
        shear(1, kick)
    return residual, logpdf


def diagnostics(z):
    """The chi-square tail is exact for that stipulated conditional model."""
    q = float(np.sum(z**2))
    p = 2 * min(chi2.cdf(q, z.size), chi2.sf(q, z.size))
    lag = None
    if len(z) > 1:
        lag = float((z[1:] * z[:-1]).sum() / np.sqrt(z[1:].size))
    return dict(chi2=q, two_sided_tail=float(p), lag_one_score=lag)


def summarize(errors, density, start, stop, degree):
    count = (degree + 1)**2
    z = errors[:, start:stop, :, :count]
    values = density[:, start:stop, :, :count]
    row = dict(first=start + 1, last=stop, degree=degree, reports=int(z[0].size),
               diagnostics={name: diagnostics(v) for name, v in zip(MODELS, z)})
    for j, alt in enumerate(MODELS[1:], 1):
        increment = values[0] - values[j]
        row[alt] = dict(log_arc_over=float(increment.sum()),
                        by_stroke={s: float(increment[:, i].sum())
                                   for i, s in enumerate(STROKES)})
    return row


def score(log, tape, system, radius, stop):
    k, y, p, z, drive, _ = bands.project(log, tape, system[0], system[1])
    if len(k) != 25 or not 1 <= stop <= len(y):
        raise ValueError("requires five complete angular bands and observed writes")
    obs = np.stack((y[:stop], p[:stop], z[:stop]), axis=1)
    residual, density = innovations(k, radius, obs, drive[:stop])
    windows = {"all": (0, stop), "first_write": (0, 1)}
    if stop > BOUNDARY:
        windows.update(first_32=(0, BOUNDARY), continuation=(BOUNDARY, stop))
    return {name: [summarize(residual, density, i, j, ell) for ell in range(5)]
            for name, (i, j) in windows.items()}


def audit(natural=None):
    panels = []
    last, system = None, None
    # The launch controls are independent scores. No driven and undriven
    # histories with shared random draws are combined.
    cases = [("unforced", 1803, None), ("series_prefix", "series", None)]
    cases += [("launched", seed, None) for seed in UNFORCED[:3]]
    if natural is not None:
        cases += [("unforced", seed, Path(natural) / f"L3-{seed}") for seed in UNFORCED]
    for preparation, key, folder in cases:
        log, tape, receipts = receive.both(key, folder=folder)
        if 0 in log["final_loads"] and 2 in log["final_loads"]:
            raise ValueError("unfinished settlement")
        stop = SERIES_PREFIX if key == "series" else log["passes"]
        if key == "series":
            relay = receive.load(key, who=15)[2]
            if receipts["first"]["active_sha256"] != relay["active_sha256"]:
                raise ValueError("different relay history")
            receipts["relay"] = relay
        impulses = tape["rate"][:stop, :, 3]
        if preparation == "launched":
            if np.count_nonzero(impulses) != 1 or impulses[0, log["faces"][0][0]] != 2**18:
                raise ValueError("wrong launch")
        elif np.any(impulses):
            raise ValueError("unexpected launch")
        if log["faces"] != last:
            last = log["faces"]
            chart = bands.chart(last)
            system = (chart, bands.modes(chart))
        rows = score(log, tape, system, chart.radius, stop)
        panels.append(dict(key=key, preparation=preparation, level=log["level"],
                           active=log["passes"], scored=stop, receipts=receipts,
                           radius=float(chart.radius), windows=rows))
    return dict(units="Natural log density of Arc over each alternative, in nats.",
                matched_unforced_L3=natural is not None, panels=panels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--natural", type=Path)
    parser.add_argument("--output", type=Path)
    options = parser.parse_args()
    result = audit(options.natural)
    text = json.dumps(result, indent=2, allow_nan=False) + "\n"
    if options.output:
        options.output.write_text(text)
    else:
        print(text, end="")
