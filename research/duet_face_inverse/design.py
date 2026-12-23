"""Fixed public apparatus. No opening or detector records."""
import numpy as np
from model.candidate_laws.duet.experiments.duet_cycle.face import recover

CORE = (1, 2, 4, 6)
LATE = (6, 9, 10, 11)
STOPS = CORE + (9, 11)
DRAWS = (2**17,) + (2**20,) * 5
PAID = (17, 43, 123)
TRIALS = 512
DEN = 200 * (3 * 5 * len(STOPS) + 60 + 135)
NEIGH = np.array(recover.layout()[0])
A = np.zeros((20, 20), int)
A[np.arange(20)[:, None], NEIGH] = 1
B = A / 3 - np.eye(20)


def check(ok, message):
    if not ok:
        raise ValueError(message)
