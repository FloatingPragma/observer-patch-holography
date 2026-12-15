"""Separate the two-shot fit, prospective reflection test and work comparison."""

import numpy as np

from .. import read
from . import collision as c, inference as f
from .forecast import forecast


def before(n, calibration, training):
    if n not in (8, 10) or len(training) != 2:
        raise ValueError("Wrong launch panel")
    rows = [f.measured(table, n, k, calibration)
            for table, k in zip(training, c.PITCHES[:2], strict=True)]
    fit = f.fit(rows)
    prediction = forecast(n, fit, calibration)
    # A separate inference from the conjugate detector. It shares the clock
    # and switch bills but uses no charged momentum counts in its energy fit.
    colour = f.fit([f.measured(table, n, k, calibration, from_colour=True)
                    for table, k in zip(training, c.PITCHES[:2], strict=True)])
    if not all(read.intersects(fit[key], colour[key]) for key in ("price", "speed")):
        raise read.Unresolved("The two recoil fits disagree")
    return dict(**fit, prediction=prediction, colour=colour,
                transfer=[x["gain"] for x in rows], contact=[x["contact"] for x in rows])


def after(n, calibration, report, held):
    """First compare the two pitch readers. Reveal the neutral loss last."""
    p, _ = c.aperture(c.PITCHES[2])
    v, weights, back = f.margins(held, n, c.PITCHES[2])
    prediction = report["prediction"]
    inside = np.zeros(len(p), dtype=bool)
    for a, b in prediction["windows"]:
        inside |= (p >= a) & (p <= b)
    outside = weights[1] @ ~inside
    contact = f.switch(held, calibration)
    span = f.transfer(dict(v=v, weights=weights), contact, report)
    actual, error = f.loss(held["clock"])
    return dict(back=back[1], outside=outside, contact=contact[0], predicted_loss=span,
                measured_loss=[actual-error, actual+error],
                loss_agrees=read.intersects(span, (actual-error, actual+error)),
                pitch_agrees=outside <= prediction["leakage"]+f.ERROR,
                reflection_agrees=abs(back[1]-prediction["reflection"])
                <= prediction["radius"]+f.ERROR)


def infer(records):
    n, calibration, rows = records["n"], records["calibration"], records["rows"]
    if len(rows) != 3:
        raise ValueError("Incomplete recoil measurements")
    for row in rows:
        if set(row) != {"colour", "charge", "tap", "clock"}:
            raise ValueError("Need both spectra, the contact and the clock")
    report = before(n, calibration, rows[:2])
    return dict(**report, held=after(n, calibration, report, rows[2]))
