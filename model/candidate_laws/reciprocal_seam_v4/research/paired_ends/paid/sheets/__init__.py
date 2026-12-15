"""Sheet records with a common clock and an unknown normal period."""

from math import pi

T = 256
Q = pi/(4*T)
DIAL = .5
ORIGIN = (0, 0, 0)
DIRECTION = (0, 0, 1)
SURVEY = (ORIGIN, DIRECTION, (1, 0, 1), (0, 1, 1))
FIT = ((1, 0, 0), (1, 1, 1))
HELD = (ORIGIN, (0, 0, -1), (0, 1, -1), (1, -1, 1), (1, -1, -1))
