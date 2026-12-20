"""Read the hidden sign from three disjoint sets of delivered electric meters."""

import json

import numpy as np
from scipy.stats import binom, norm

from ...unison_loom import balance
from ...unison_reply import front, packet
from .. import trace
from . import acquire, clock, flux_runs, score

PANELS = ([13], [1], [12, 13, 14, 18])
THRESHOLDS = np.array([-1.5, -0.5, -2.5])
ORIENTATION = np.array([-1, 1, -1])


def addresses(info):
    d, _ = balance.design(info)
    cuts = np.array([d[homes].sum(0) for homes in PANELS])
    np.testing.assert_array_equal(np.sum(abs(cuts), axis=1), [3, 3, 6])
    if np.any(np.count_nonzero(cuts, axis=0) > 1):
        raise ValueError("overlapping meters")
    return cuts


def read(cuts, lo, hi, close):
    if not all(x.shape == (60, 30) and np.isfinite(x).all() for x in (lo, hi, close)):
        raise ValueError("wrong exposure")
    return cuts @ ((lo + hi + 2 * close).mean(0) / 4)


def audit(arm, base, key, cases):
    i, t, h = arm
    clock.check_hold(arm)
    if clock.commitment(*arm) != cases[key]["seals"][13]["active_sha256"]:
        raise ValueError("bad root")
    score.verify_prefix(arm, base, 0)
    det = flux_runs.Trial(0, int(key))
    p = trace.probabilities((i, t, np.zeros_like(h)), origin=3)
    if not 0.640613 < p[2, 5] < 0.640614:
        raise ValueError("changed detector")
    for k, signs in enumerate(h):
        mask = signs != 0
        np.testing.assert_array_equal(
            signs[mask], np.where(det.random(mask.sum()) < p[k, mask], 1, -1)
        )
    charge = front._words(i)[3, :, -1] // 3 % 3 - np.array(i["initial_loads"])
    np.testing.assert_array_equal(
        [charge[x].sum() for x in PANELS], THRESHOLDS + ORIENTATION * h[2, 5] / 2
    )


def report():
    data = dict(flux_runs.load())
    cuts = addresses(data["0"][0])
    measurements = np.array(
        [
            read(cuts, *(t[k][4:64] for k in ("lo", "hi", "close")))
            for _, t, _ in data.values()
        ]
    )
    predicted = np.where((measurements - THRESHOLDS) * ORIENTATION > 0, 1, -1)
    actual = np.array([h[2, 5] for _, _, h in data.values()])
    n = len(actual)
    hits = np.sum(predicted == actual[:, None], axis=0)
    err = measurements - THRESHOLDS - actual[:, None] * ORIENTATION / 2
    sd = np.sqrt(np.sum(cuts**2, axis=1) * 3 / 120)
    base = next(acquire.load())[1]
    cases = json.loads(flux_runs.BOOK.read_bytes())["cases"]
    for key, arm in data.items():
        audit(arm, base, key, cases)
    return dict(
        receipt=packet.digest(flux_runs.BOOK),
        homes=PANELS,
        addresses=[{str(e): int(c[e]) for e in np.flatnonzero(c)} for c in cuts],
        n=n,
        plus=int(sum(actual == 1)),
        correct=hits.tolist(),
        primary_tail=float(binom.sf(hits[0] - 1, n, 0.640614)),
        expected_sd=sd.tolist(),
        expected_accuracy=norm.cdf(0.5 / sd).tolist(),
        observed_rms=np.sqrt(np.mean(err**2, axis=0)).tolist(),
        means={str(s): measurements[actual == s].mean(0).tolist() for s in (-1, 1)},
        estimates=measurements.tolist(),
        signs=actual.tolist(),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
