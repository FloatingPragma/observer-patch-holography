"""Infer the weak impulse coefficient from four signed, finite turns on the same guide."""
import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..catalogue_balance import impulse

HERE = Path(__file__).resolve().parent
SETTINGS = (-4, -2, 2, 4)


def run():
    files, owners, writes = impulse.inputs()
    reference = (impulse.HERE/'impulse.json').read_bytes()
    files['impulse'] = sha256(reference).hexdigest()
    receipts = json.loads(reference)
    cases = []
    for panel in receipts['preparations']:
        g = panel['load']
        diagonal = (writes**2).sum(axis=1)/36 + g*np.array([1, 2, 1])
        h = np.diag(diagonal) + np.array([[1,-1,0],[-1,2,-1],[0,-1,1]])/2
        _, rho = impulse.stationary(h)
        # Pre-pulse odd probabilities and occupations give the curvature.
        arms = panel['arms']['stationary']['readings']
        initial = arms['0']
        c = (1 + initial['occupied'][1])/2 - sum(initial['odd'])
        for wait in ([0, 1, 9] if g == 0 else [0, 1]):
            evolution = expm(-1j*h*(wait/3))
            clicks = {}
            current = {}
            for n in SETTINGS:
                gate = evolution @ impulse.pulse(n)
                state = gate @ rho @ gate.conj().T
                occ = state.diagonal().real
                plus = []
                for site in (0, 1):
                    probe = np.zeros(3, complex)
                    probe[site:site+2] = np.array([1, 1j])/sqrt(2)
                    plus.append(float((probe.conj() @ state @ probe).real))
                clicks[str(n)] = dict(middle=float(occ[1]), quadratures=plus)
                current[n] = sum(plus) - (1 + occ[1])/2
                if not wait:
                    np.testing.assert_allclose(current[n], arms[str(n)]['current'], atol=1e-9, rtol=0)
            slope = (3*(current[2]-current[-2]) - (current[4]-current[-4]))/(2*sqrt(3))
            cases.append(dict(load=g, exposure_thirds=wait, initial_curvature=c,
                              counts_as_probabilities=clicks, inferred_slope=float(slope)))
    return dict(release=receipts['release'], run=receipts['run'], manifest=impulse.MANIFEST,
                owners=owners, inputs=files, cases=cases, restEnergy=None)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('Use assertions')
    r = json.loads(json.dumps(run(), allow_nan=False), parse_float=lambda x: round(float(x), 10))
    path = HERE/'readings.json'
    if args.write:
        path.write_text(json.dumps(r, indent=2)+'\n')
    assert json.loads(path.read_bytes()) == r
    for k in r['cases']:
        print(k['load'], k['exposure_thirds'], k['inferred_slope'])
