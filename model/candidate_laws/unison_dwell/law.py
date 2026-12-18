"""A single bit per corner on top of the Arc reference. No external launches."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..chime import memory
from ..unison import candidate, versions
from ..unison.round_screen import geometry, law

RUNS = [(level, 1+level+base+offset, offset == 0)
        for offset in (0, 100) for level in (1, 2)
        for base in (1800, 2800, 3800, 41000)]


def busy(rate):
    return (rate**2 >= 4/(2*law.S)).astype(np.int32)


class Dwell(law.Arc):
    """The lab and meter share only the previous public corner decisions."""
    width = 3

    def __init__(self, enabled=True):
        super().__init__()
        self.enabled = enabled

    def open(self, log, edges=None):
        if edges is None:  # lab interface, after the meter has opened
            return
        calibration = super().open(log, edges)
        self.chart = geometry.chart(log['faces'])
        self.faces = np.asarray(log['faces'])
        self.bits = np.zeros(len(self.chart.area), dtype=np.int32)
        return calibration

    def commit_rate(self, rate):
        self.bits = busy(rate)

    def measure(self, count):
        local = self.bits[self.faces]
        shares = 1 - local/2 if self.enabled else np.ones_like(local)
        return versions.THETA*shares.mean(axis=1), local

    def kick(self, x, p, count, first):
        if self.enabled:
            c = self.chart
            # Correct Arc's existing half shear. Only the coherent edge gate changes.
            share = np.prod(1 - self.bits[c.edges]/2, axis=1)
            residual = c.weight*(1-share)*memory.differences(x, c.edges, c.area)
            p += law.H/2 * memory.divergence(residual, c.edges, c.area)
        return super().kick(x, p, count, first)


def settle(level, seed, enabled, root, cls=Dwell):
    meter = cls(enabled)
    log, tape, book = candidate.simulate(level, seed, meter=meter, lab=meter,
                                         drift_share=getattr(meter, 'share', None))
    versions.audit(log, tape, book)
    folder = root / f'L{level}-{seed}'
    folder.mkdir(parents=True, exist_ok=False)
    (folder/'home.json').write_text(json.dumps(log, sort_keys=True, separators=(',', ':'))+'\n')
    np.savez_compressed(folder/'pass.npz', **tape)
    np.savez_compressed(folder/'versions.npz', **book)
    print(folder.name, log['passes'], log['strict_repairs'], flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    out = ap.parse_args().root
    for run in RUNS:
        settle(*run, out)
