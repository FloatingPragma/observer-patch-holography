"""An alternative last turn and a detector perpendicular to its whole orbit."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

import numpy as np
from scipy.optimize import brentq

from ...chime import ports, sphere
from ...unison_weave.law import PLUS, TEST
from .. import clock
from ..contact_phase import later
from . import panel, study

HERE = panel.HERE
READ = 38


def turn(theta):
    block = np.eye(5, dtype=complex)
    block[:3, :3] = clock.AXIS+np.exp(-1j*theta)*(np.eye(3)-clock.AXIS)
    block[3:, 3:] *= np.exp(-1j*clock.RHO*theta)
    return block


def transfer(info, tape):
    """Three recorded port pulses on 66 followed by the last carry to 78."""
    words = sphere._codes(info).reshape(320, -1, 3)
    ask = (words//27 != words//3 % 3).any(axis=2).T.astype(int)
    t, paths, _, error = list(later.trace(info, tape, ask, ask, READ+1))[-1]
    if t != READ or error > 1.e-8:
        raise ValueError('incompatible links')
    rows = paths['33']
    row, = rows[(rows['home'] == 78) & (rows['start'] == 66)]
    action = np.eye(5)
    for k, z in zip(row['port'][:3], row['angle'][:3], strict=True):
        a = np.expm1(1j*z)
        action = (np.eye(5)+a*ports.P[k]+a.conj()*ports.Q[k])@action
    return row['link']@action


def predict(action):
    start = action@PLUS
    original = action@turn(clock.LOW)@PLUS

    def ordinary(x):
        return float(abs(TEST[0].conj()@x)**2)

    def closing(t):
        return ordinary(turn(t)@start)

    target = ordinary(original)
    if not closing(0.) < target < closing(clock.LOW):
        raise ValueError('no strict bracket')
    alias = brentq(lambda t: closing(t)-target, 0., clock.LOW, xtol=1.e-14)
    # Choose the unique triplet ray normal to both the invariant axis
    # and the transported, unadvanced hand.
    v = np.cross(ports.N[1], start[:3].conj())
    if np.linalg.norm(v) < 1.e-8:
        raise ValueError('nonunique analyser')
    v = np.r_[v/np.linalg.norm(v), 0j, 0j]
    lower, upper = turn(alias)@start, original
    return dict(angle=alias, axis=[float(y) for x in v for y in (x.real, x.imag)],
                stopped=closing(0.), ordinary=target, late=closing(alias),
                late_full=closing(clock.LOW), late_null=float(abs(v.conj()@lower)**2),
                early_null=float(abs(v.conj()@upper)**2))


def settings(base):
    return predict(transfer(*study.match(base)))


def generate(root, ldc, workers):
    root.mkdir(exist_ok=False, parents=True)

    def simulate(i):
        base = root/str(i)
        base.mkdir()
        subprocess.run(['node', HERE.resolve()/'detector.mjs', ldc.resolve(), panel.KERNEL, str(i)],
                       cwd=base, check=True)

    # Check the alternative with the original analyser before the new readers.
    simulate(288)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(simulate, range(288)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('ldc', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    args = parser.parse_args()
    generate(args.root, args.ldc, args.workers)
