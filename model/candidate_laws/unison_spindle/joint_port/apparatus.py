"""One local change to the travelling hand. Keep all contact and meter streams."""
import argparse
from pathlib import Path

import numpy as np

from ...chime import ports
from ...unison_loom.connection import adj
from .. import law
from ..return_clock import apparatus as stations

FRESH = tuple(range(202093, 266093, 1000))


class JointPort(stations.SpindleTraveller):
    """Apply the first port and Spindle turn in one exponential."""

    def __init__(self, log, flag, source):
        super().__init__(log, flag, source)
        self.edge = np.full(self.n, -1, int)
        self.orientation = np.zeros(self.n, int)
        for ids, a, b, sa, sb in self.layers:
            for home, slot, sign in ((a, sa, 1), (b, sb, -1)):
                self.edge[home[slot == 0]] = self.idx[ids[slot == 0]]
                self.orientation[home[slot == 0]] = sign
        if np.any(self.edge < 0):
            raise ValueError('missing first port')

    def turns(self, lo, hi):
        pulse = super().turns(lo, hi)
        z = (lo[self.edge]-hi[self.edge])*self.orientation/np.sqrt(12)
        generator = z[:, None, None]*ports.H[self.port[self.edge]]-law.THETA*law.G
        frequency, basis = np.linalg.eigh(generator)
        joint = (basis*np.exp(1j*frequency[:, None, :])) @ adj(basis)
        # Loom applies the ordinary pulse on entering the first slot.
        # Cancel it on the left so each incoming hand sees exactly joint.
        u = pulse[self.edge]
        first = np.where(self.orientation[:, None, None] > 0, u, adj(u))
        self.before = adj(first) @ joint
        return pulse

    def tick(self, active=slice(None)):
        if self.in_contact:
            self.word = (self.before @ self.word[..., None])[..., 0]
        else:
            super().tick(active)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('collider', type=Path)
    parser.add_argument('--fresh', action='store_true')
    args = parser.parse_args()
    stations.generate(args.root, args.collider, FRESH if args.fresh else stations.PILOT,
                      True, instrument=JointPort)
