"""Spindle. Split the free rotation on the existing hand by one pair of ports."""
import argparse
import json
from pathlib import Path
from subprocess import PIPE, Popen
from tempfile import TemporaryDirectory

import numpy as np

from ..chime import ports
from ..unison.versions import THETA
from ..unison_loom import law as loom

HERE = Path(__file__).parent
RATIO = (3 + np.sqrt(5)) / 2
# H_1 + H_opposite = tangent projector on the triplet and -I on the doublet.
G = ports.H[1] + ports.H[ports.OPPOSITE[1]]
G[3:, 3:] += (1 + RATIO) * np.eye(2)
FREQUENCIES, BASIS = np.linalg.eigh(G)
STEP = (BASIS * np.exp(-1j * THETA * FREQUENCIES)) @ BASIS.conj().T


class Spindle(loom.Loom):
    def tick(self, active=slice(None)):
        self.word[active] = self.word[active] @ STEP.T

    def pulse(self, active, ask):
        if self.pending is None:
            # Delivery only. During repair interact already ticked the same hand.
            self.tick(active)
            self.pending = self.read(ask)
        return super().pulse(active, ask)


def settle(level, seed, collider=None, *, experiment=None):
    """Use the LDC forward pass for publication and NumPy for independent replay."""
    def run(service):
        return loom.simulate(level, seed, exchange=Spindle, hand_stream=638, collider=service,
                             experiment=experiment)

    if collider is None:
        return run(None)
    first = True
    with Popen(['node', HERE/'repair.mjs', collider], stdin=PIPE, stdout=PIPE,
               text=True) as proc:
        def service(order, visits, loads, winner):
            nonlocal first
            message = dict(start=loads.tolist(), coins=winner.tolist())
            if first:
                message.update(order=order, visits=visits)
                first = False
            print(json.dumps(message), file=proc.stdin, flush=True)
            final, codes = json.loads(proc.stdout.readline())
            loads[:] = final
            return np.array(codes, np.uint8).reshape(len(loads), 3)

        result = run(service)
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError('Collider failed')
        return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--collider', type=Path, help='generate using the LDC checkout')
    parser.add_argument('--regenerate', action='store_true')
    args = parser.parse_args()
    root, manifest = HERE/'records', HERE/'manifest.json'
    if args.collider:
        loom.generate(root, run=lambda l, s: settle(l, s, args.collider))
        manifest.write_text(json.dumps(loom.verify(root), indent=2)+'\n', encoding='utf-8', newline='\n')
    expected = json.loads(manifest.read_bytes())
    if loom.verify(root) != expected:
        raise ValueError('different archives')
    if args.regenerate:
        with TemporaryDirectory() as tmp:
            loom.generate(Path(tmp), run=settle)
            if loom.verify(Path(tmp)) != expected:
                raise ValueError('different NumPy replay')


if __name__ == '__main__':
    main()
