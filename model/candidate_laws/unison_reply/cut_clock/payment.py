"""Weigh a release from the remaining closing data, independently of hand answers."""

import json
from collections import defaultdict

import numpy as np
from scipy.stats import chi2, norm

from .. import front, packet
from . import meters, release, run


def release_data(i, lab):
    flux = front._gains(front.field.layout(i), front._words(i), lab)
    prediction = flux[0] + flux[-1]
    work = float(np.dot(flux[-1], prediction - 0.5 * flux[-1]) / 6)
    return flux[-1], prediction, work


def weigh(gain, close):
    return gain * (close - gain / 2) / 6


def compare(arms):
    predicted = {}
    observed = {}
    summaries = {}
    for s, (i, t, h) in arms.items():
        gain, y, w = release_data(i, t["lab"])
        predicted[s] = y
        close = t["close"][-1]
        observed[s] = close
        measured = weigh(gain, close)
        summaries[str(s)] = dict(
            prediction=int(y[6]),
            observed=float(close[6]),
            kinetic=w,
            crossing=float(measured[6]),
            total=float(measured.sum()),
            zero_current=float(measured[1]),
            terminal=h[-1, run.TERMINAL].tolist(),
        )
    a, b, c = arms[-1]
    d, e, f = arms[1]

    def contrasts(tape):
        return tape["lo"] - tape["hi"]

    agreement = dict(
        appointments=np.array_equal(b["lab"], e["lab"]),
        words=np.array_equal(front._words(a)[1:], front._words(d)[1:]),
        answers=np.array_equal(c, f),
        winners=np.array_equal(np.sign(contrasts(b)), np.sign(contrasts(e))),
        angles=bool(np.max(abs(contrasts(b) - contrasts(e))) < 1e-9),
    )
    checks = dict(
        matched=all(agreement.values()),
        agreement=agreement,
        contrast_error=float(np.max(abs(contrasts(b) - contrasts(e)))),
        field_contrast=float(summaries["1"]["total"] - summaries["-1"]["total"]),
        arms=summaries,
    )
    if 0 in arms:
        checks["prediction_error"] = float(
            max(
                np.max(abs((observed[s] - observed[0]) - (predicted[s] - predicted[0])))
                for s in (-1, 1)
            )
        )
    return checks


def report():
    selected = {}
    for setting, trials in run.load():
        panel, k, s, b, j = setting
        if (panel, k, b, j) == ("quiet", 2, 0, 1) and s:
            u, shot, arm = trials[0]
            if u != 0.5 or shot is not None:
                raise ValueError("wrong selected comparison")
            selected[s] = arm
    groups = defaultdict(dict)
    for key, setting, arm in release.load():
        meters.certify(arm, setting)
        groups[key][setting[2]] = arm
    rows = {key: compare(arms) for key, arms in groups.items()}
    means = [row["arms"]["0"]["observed"] for row in rows.values()]
    n = len(means)
    interval = norm.interval(0.95, loc=np.mean(means), scale=np.sqrt(3 / n))
    return dict(
        receipt=packet.digest(release.BOOK),
        original=compare(selected),
        matches=sum(r["matched"] for r in rows.values()),
        groups=n,
        max_error=max(r["prediction_error"] for r in rows.values()),
        max_work_error=max(abs(r["field_contrast"] - 1 / 3) for r in rows.values()),
        neutral=dict(
            mean=float(np.mean(means)),
            interval=list(interval),
            chi_square=float(np.sum((np.array(means) - 1) ** 2) / 3),
            limits=chi2.ppf([0.005, 0.995], n).tolist(),
        ),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
