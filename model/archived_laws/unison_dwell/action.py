"""Dwell applied once to the full local generator. All detector gains stay fixed."""
import argparse
from pathlib import Path

import numpy as np

from ..chime import memory
from ..unison.round_screen import law
from .law import Dwell, RUNS, settle

BOOKINGS = [(level, seed+200) for level, seed, enabled in RUNS if enabled]


class Action(Dwell):
    def share(self):
        return 1 - self.bits/2 if self.enabled else np.ones_like(self.bits, dtype=float)

    def kick(self, x, p, count, first):
        c, d = self.chart, self.share()
        # Local energy at each corner carries half of every incident edge.
        weight = c.weight*(1-d[c.edges].mean(axis=1))
        residual = weight*memory.differences(x, c.edges, c.area)
        p += law.H/2 * (memory.divergence(residual, c.edges, c.area)
                        + (1-d)*self.pin**2*x)
        return law.Arc.kick(self, x, p, count, first)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    root = ap.parse_args().root
    for level, seed in BOOKINGS:
        settle(level, seed, True, root, cls=Action)
