"""Signed comparison on equal and opposite steps, flipping both endpoints."""

from pathlib import Path
import json
import numpy as np

from . import cut_correlation as c
from ..row_28 import guide_current as guide, pair_chart as pair

OUT = Path(__file__).with_suffix(".json")
N = 2304
STEP = 1 / 12
DS = np.array([STEP, STEP / 2])[:, None] * np.array([1, -1])


def contrast(table):
    """Axes are step, movement sign and phase sign."""
    raw = np.asarray(table)
    d = raw[:, :, 0] - raw[:, :, 1]
    total = d.sum(axis=1)
    offset = np.diff(raw.mean(axis=(1, 2))).item()
    distance = raw[0, 0] - raw[0, 1]
    baseline = raw[1].sum(0) - raw[0].sum(0)
    ratio = None
    if min(abs(baseline)) > 1e-12 and abs(distance[1]) > 1e-12:
        slopes = distance / baseline
        ratio = slopes[0] / slopes[1]
    return dict(
        branch_ratio=ratio,
        readings=raw,
        phase_sum=total,
        shape=(d[:, 0] - d[:, 1]) / total if min(abs(total)) > 1e-10 else None,
        halving=total[1] / total[0] if abs(total[0]) > 1e-10 else None,
        half_mean_shift=offset,
        relative_gain=3 * total[0] / (8 * offset) if abs(offset) > 1e-12 else None,
    )


def pulse_bank():
    """Operators from the two independent six-home meters."""
    key, _ = c.md.v.find(c.md.GROUP)
    data = [pair.taps(key, f, horizon=30) for f in c.md.v.FIELDS]
    bank = pair.calibration(data, "02", pair.STOPS["02"])
    inverse = np.linalg.inv(bank)
    weights = inverse[0] + inverse[4]
    assert min(weights) > 0
    clicks = np.stack([d["02"][18] for d in data])
    prices = [c.md.response(key, f) for f in c.md.v.FIELDS]
    return (
        data,
        weights,
        clicks,
        np.array([p["P"] for p in prices]),
        np.array([p["delayed"] for p in prices]),
    )


def launches(scale, shift, phase):
    z = phase * c.U / 2 * (1 + scale * shift / c.ORIGIN)
    return c.arms(z, shift * np.eye(2) / 2)


def experiment(bank, scale, wave, rotation=1):
    data, weights, clicks, prices, delayed = bank

    def record(shift, phase):
        trial = launches(scale, shift, phase * rotation)
        freq = pair.rates(data, "02", pair.STOPS["02"], trial)
        return (
            weights @ freq,
            c.measure(clicks, trial),
            c.measure(prices, trial),
            c.measure(delayed, trial),
        )

    def readings(s):
        return np.stack([record(s, phase) for phase in (1, -1)])

    ref = readings(0)
    x = np.stack([readings(s) for s in DS.flat]).reshape((2, 2, 2, 4))
    apart = np.rint(N * x[..., 0]).astype(int) - np.rint(N * ref[:, 0]).astype(int)
    assert np.array_equal(apart[:, :, 0], apart[:, :, 1])
    assert np.min(abs(apart)) > 1
    signal = guide.smooth(wave, abs(apart)).real
    guided = np.pi * N * N * signal * ref[:, 1] * x[..., 1]
    predicted = -ref[:, 2] * x[..., 2] / DS[:, :, None] ** 2
    return dict(
        reference=ref,
        signed_lags=apart[:, :, 0],
        local=contrast(x[..., 1]),
        delayed=contrast(x[..., 3]),
        guided=contrast(guided),
        conditional_action=contrast(predicted),
    )


def report():
    bank = pulse_bank()
    wave = guide.ordered(guide.tapes(193))
    return dict(
        group=c.md.GROUP,
        manifest_sha256=c.md.v.o.ci.g.PIN,
        ticks_per_sweep=2,
        sweeps_per_delay=N,
        m=c.ORIGIN,
        mass_weight_sum=bank[1].sum(),
        steps=DS,
        guide_sweeps=193,
        guide_response=np.pi * N**2 * guide.smooth(wave, np.array([192, 96])).real,
        fixed=experiment(bank, 0, wave),
        scaled=experiment(bank, 1, wave),
        null=experiment(bank, 0, wave, rotation=-1j),
        observed_metric=None,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False, default=lambda x: x.tolist()))
