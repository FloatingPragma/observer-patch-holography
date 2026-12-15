"""One-address work and two-address interference with the paid sheet law."""

from .. import Q, T

SEED = 4077605840
SPIN_SEED = 4077605841
OFFERS = 2**56
SIZE = 8*T
GRID = 65536
LIMIT = 5
# Horizontal displacements, fraction of L to R separation, current axis.
PAIRS = {
    "x": (64, 0, 0, None), "y": (0, 64, 0, None),
    "diagonal": (256, 256, 0, None), "across": (0, 0, 1, None),
    "displaced": (512, 512, 1, None),
    "jx": (512, 0, 0, 0), "jy": (0, 512, 0, 1), "jz": (0, 0, 1, 2),
}
SHARED = {name: (256, 256, 1, n) for n, name in enumerate(("vx", "vy", "vz"))}
TAPS = (*PAIRS, *SHARED, "parity")
