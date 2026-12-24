"""Keep a travelling hand between the stations that reset it."""
import argparse
import json
from pathlib import Path
import subprocess

import numpy as np

from ...unison import versions
from ...unison_dwell.read import receive
from ...unison_loom import law as loom
from ...unison_weave.law import PLUS, TEST
from .. import law, trial_booking as booking

PILOT = tuple(range(122093, 138093, 1000))
FRESH = tuple(range(138093, 170093, 1000))
REPEAT = tuple(range(170093, 202093, 1000))
STRENGTH = 1/3


class WeakRead:
    """Measure and reset at even ballots. Use the same axis weakly elsewhere."""

    def __init__(self, log, flag, source):
        super().__init__(log, flag, source)
        self.station = np.asarray(log['ballots']) % 2 == 0
        self.in_contact = False

    def interact(self, codes, turns, links, flux):
        self.in_contact = True
        super().interact(codes, turns, links, flux)
        self.in_contact = False

    def read(self, ask):
        if not self.in_contact:
            return super().read(ask)
        v = self.word[ask]
        axis = TEST[self.basis[ask].astype(int)]
        project = (axis.conj()*v).sum(axis=1)
        station = self.station[ask]
        eta = np.where(station, 1., STRENGTH)
        prob = (1-eta)/2 + eta*abs(project)**2
        if not np.isfinite(prob).all() or np.any(prob > 1+1.e-10):
            raise ArithmeticError('unnormalized incoming hand')
        outcome = np.where(self.source.random(len(v)) < prob, 1, -1)
        # Square roots of the two eigenvalues of the chosen effect.
        a = np.sqrt((1+STRENGTH*outcome)/2)
        b = np.sqrt((1-STRENGTH*outcome)/2)
        after = b[:, None]*v+((a-b)*project)[:, None]*axis
        after /= np.linalg.norm(after, axis=1, keepdims=True)
        after[station] = PLUS
        self.word[ask] = after
        signs = np.zeros(self.n, np.int8)
        signs[ask] = outcome
        return signs


class SpindleTraveller(WeakRead, law.Spindle):
    pass


class LoomTraveller(WeakRead, loom.Loom):
    pass


def generate(root, collider, seeds, spindle, *, instrument=None):
    pin = subprocess.check_output(['git', '-C', collider, 'rev-parse', 'HEAD'], text=True).strip()
    if pin != booking.KERNEL:
        raise ValueError('wrong Collider revision')
    subprocess.run(['git', '-C', collider, 'diff', '--exit-code', 'HEAD', '--',
                    'docs/arc/kernel', 'tools/arc.mjs'], check=True)
    root.mkdir(parents=True, exist_ok=False)
    manifest = {}
    for seed in seeds:
        key = f'L2-{seed}'
        hand = SpindleTraveller if spindle else LoomTraveller
        if instrument is not None:
            if not issubclass(instrument, hand):
                raise ValueError('incompatible instrument')
            hand = instrument
        log, tape, book = booking.forward(collider, seed, spindle, exchange=hand)
        versions.audit(log, tape, book)
        # Replay the ordinary instrument and require every non-hand reading.
        ref, original, hands = (law.settle if spindle else loom.simulate)(2, seed)
        if log != ref or original.keys() != tape.keys():
            raise ValueError('changed contacts')
        for col in tape:
            np.testing.assert_array_equal(tape[col], original[col], strict=True)
        np.testing.assert_array_equal(hands['hand'] != 0, book['hand'] != 0)
        folder = root/'records'/key
        folder.mkdir(parents=True)
        (folder/'home.json').write_bytes((json.dumps(log, sort_keys=True, separators=(',', ':'))+'\n').encode())
        np.savez_compressed(folder/'pass.npz', **tape)
        np.savez_compressed(folder/'versions.npz', **book)
        manifest[key] = dict(collider=pin, strength=STRENGTH, stations='even ballots',
                             source='spindle' if spindle else 'loom',
                             writes=log['passes'], strict=log['strict_repairs'],
                             receipts=receive(folder)[3],
                             files={f:booking.digest(folder/f) for f in booking.FILES})
        if instrument is not None:
            manifest[key]['instrument'] = instrument.__name__
        print(key, log['passes'], flush=True)
    (root/'manifest.json').write_bytes((json.dumps(manifest, indent=2)+'\n').encode())
    subprocess.run(['node', booking.law.HERE/'delivery.mjs', collider, root], check=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('collider', type=Path)
    parser.add_argument('--loom', action='store_true')
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--fresh', action='store_true')
    group.add_argument('--repeat', action='store_true')
    args = parser.parse_args()
    if args.repeat and args.loom:
        parser.error('the excess check uses Spindle only')
    generate(args.root, args.collider, REPEAT if args.repeat else FRESH if args.fresh else PILOT,
             not args.loom)
