"""Forecast both ends released from separate one-end work banks."""

from itertools import product

import numpy as np
from scipy.linalg import expm

from . import read

BOOKINGS = ((18, 3), (0, 7), (36, 4), (108, 5), (162, 3), (216, 6))
TEST_SEED = 953
TEST_TRIALS = 2_000_000


def forecast(report):
    """Assume independent endpoints and the same creation service at both loads."""
    predictions = []
    for panel in report["panels"]:
        idle = panel["idle"]
        base, gain = idle["value"]
        db, dk = idle["radius"]
        unit = report["unit"]
        left = [b for b in panel["live"] if tuple(b["active"]) == (1, 0)]
        right = [b for b in panel["live"] if tuple(b["active"]) == (0, 1)]
        if not left or not right:
            raise ValueError("Need both contact readings")
        for a, b in product(left, right):
            m = np.kron(read.matrix(a["work"]["value"]), np.eye(2))
            m += np.kron(np.eye(2), read.matrix(b["work"]["value"]))
            m -= base*np.eye(4)
            end_error = sum(np.linalg.norm(read.matrix(x["work"]["radius"]), 2)
                            for x in (a, b))+db
            for n, t in BOOKINGS:
                h = np.zeros((5, 5), complex)
                h[1:, 1:] = m
                h[0, 0] = n*sum(unit)/2
                h[0, 1] = h[1, 0] = gain
                p = abs(expm(-1j*t*h)[:, 0])**2
                error = t*(dk+max(end_error, abs(n)*(unit[1]-unit[0])/2))+1e-9
                predictions.append(dict(links=panel["links"], ends=(a["ends"][0], b["ends"][1]),
                                        range=n, count=t, rates=p.tolist(), error=float(error)))
    return predictions
