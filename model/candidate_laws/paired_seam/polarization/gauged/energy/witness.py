"""Test the eight-dimensional transfer with local labels and two readout bases."""

from math import isfinite, log, sqrt

import numpy as np


DIMENSION = 8
TRIALS = 300000
RISK = .01


def bases():
    """Columns are launch states in the order used by spin_launches."""
    h = np.array([[1., 1.], [1., -1.]])/sqrt(2)
    return np.eye(DIMENSION), np.kron(h, np.kron(h, h))


def radius(trials, risk):
    if (type(trials) is not int or trials <= 0 or not 0 < risk < 1):
        raise ValueError("Invalid trial count or risk")
    return 2*DIMENSION*sqrt(log(1/risk)/(2*trials))


def read(matched, wrong, missed, risk=RISK):
    """Random uniform label and basis on each trial. Keep failures in the denominator."""
    if any(type(n) is not int or n < 0 for n in (matched, wrong, missed)):
        raise ValueError("Expected three nonnegative integer counts")
    trials = matched+wrong+missed
    score = (matched+(1-2*DIMENSION)*wrong)/trials if trials else 0.
    lower = score-radius(trials, risk)
    return {"trials": trials, "score": score, "mean_lower": lower,
            "excludes_schmidt_number_at_most_seven": lower > 0}


def predict(success, fidelity, trials=TRIALS, risk=RISK):
    """Sufficient condition for detection at the given count and one-sided risk."""
    if not (isfinite(success) and 0 <= success <= 1 and 0 <= fidelity <= 1):
        raise ValueError("Invalid success or conditional fidelity")
    factor = 1-2*DIMENSION*(1-fidelity)
    minimum = min(factor, success*factor)
    margin = radius(trials, risk)
    return {"trials": trials, "risk_each_tail": risk, "mean_at_least": minimum,
            "count_margin": margin, "detect_with_probability_at_least": 1-risk
            if minimum > 2*margin else None}
