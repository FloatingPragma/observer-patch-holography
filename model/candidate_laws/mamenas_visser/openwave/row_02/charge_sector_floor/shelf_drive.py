"""The two-level drive used by the matched and detuned work shelves."""

import numpy as np
from scipy.linalg import expm


PULSE = 2.0
EXCHANGE = np.pi / (2 * PULSE)


def forward_pulse(mismatch):
    h = np.array([[0, EXCHANGE], [EXCHANGE, mismatch]])
    return expm(-1j * PULSE * h)
