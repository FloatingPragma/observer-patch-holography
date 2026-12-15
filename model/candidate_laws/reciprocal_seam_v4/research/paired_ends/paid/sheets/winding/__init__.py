"""Spectral measurements from a uniform mixture of surface seats."""

from math import log, pi

ANGLES = 128
STEP = 1/8
FIT = (-STEP, 0., STEP)
RESERVE = STEP/2
TRIALS = 2**52
SPAN = log(256.)
PHASES = tuple(2*pi*j/ANGLES for j in range(ANGLES))
SEED = 4077605834
