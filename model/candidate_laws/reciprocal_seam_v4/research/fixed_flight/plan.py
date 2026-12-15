"""Separate seeds and stops for calibration, one travelling mode and reserved trials."""

from math import log, sqrt

SIZE = 16
DROP = 18
TRIALS = 2**32
MARGINALS = 4096
ERROR = sqrt(log(2*MARGINALS/.01)/(2*TRIALS))+1e-8
RADIUS = 48*ERROR+1e-6
NEUTRAL = 1543
TRAIN = 1553
RESERVE = 1559
PACKET = 1567
TRAIN_MODE = 2
TRAIN_STOP = 2
MODES = (-6, -4, -1, 1, 3, 5, 6)
STOPS = (1, 3, 7)
FLIGHT = tuple(range(1, 9))
DISTANCE = 4
THRESHOLD = 1/16
