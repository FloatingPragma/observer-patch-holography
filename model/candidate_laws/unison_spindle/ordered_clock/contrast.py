"""Audit the new and ordinary analysers through the same delivered comparisons."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.stats import binomtest

from ...chime import ports, sphere
from ...unison_loom import reader
from .. import clock, law
from ..contact_echo import crossed
from . import detector, order, study

HERE = detector.HERE
ERROR = .005
DARK = 1.e-6
TARGET = 78


def direct(info, tape):
    """Use lower-end transfers, independent drift and Hermitian port exponentials."""
    grid = reader.layout(info)
    words = sphere._codes(info).reshape(grid.n, -1, 3).astype(int)
    i = grid.pair[:, 0]
    code = words[i, :, grid.slot[:, 0]].T
    gains = code//3 % 3-code//27
    z = (tape['lo']-tape['hi'])/np.sqrt(12)
    link = reader.pulses(ports.H[grid.port], z[0])
    field = np.zeros_like(link)
    for t in range(detector.READ):
        _, grad = reader.loops_and_gradient(grid, link)
        field += gains[t, :, None, None]*reader.Y-reader.H*grad
        link = link@reader.drift(field)
    action = np.eye(5)
    for peer in info['partners'][66]:
        low, high = sorted([66, peer])
        e, = np.flatnonzero((grid.pair == [low, high]).all(axis=1))
        direction = 1 if low == 66 else -1
        action = expm(1j*direction*z[detector.READ, e]*ports.H[grid.port[e]])@action
    if peer != TARGET or low != 66:
        raise ValueError('different last carry')
    return link[e]@action


def probabilities(action, settings):
    v = np.array(settings['axis'], dtype=float).view(complex)
    earlier = action@law.STEP@reader.RESET
    bare = action@reader.RESET
    later = expm(-1j*settings['angle']*law.G)@bare
    np.testing.assert_allclose(np.linalg.norm(v), 1., atol=1.e-12, rtol=0.)
    np.testing.assert_allclose(law.G@v, v, atol=1.e-12, rtol=0.)
    # For any real turn, replacing each component by its own absolute
    # value bounds the total overlap in the generator's eigenbasis.
    w, basis = np.linalg.eigh(law.G)
    np.testing.assert_allclose(w, [0., 1., 1., clock.RHO, clock.RHO], atol=1.e-12)
    co = (v.conj()@basis)*(basis.conj().T@bare)
    # First sum inside each exact eigenspace. The three phases have unit modulus.
    amplitude = abs(co[0])+abs(co[1:3].sum())+abs(co[3:].sum())
    if not amplitude < 1.e-8:
        raise ArithmeticError('aperture calibration')
    result = {}
    for key, ray in [('ordinary', earlier), ('late', later), ('stopped', bare),
                     ('late_full', law.STEP@bare)]:
        result[key] = abs(reader.RESET.conj()@ray)**2
    result.update(early_null=abs(v.conj()@earlier)**2, late_null=abs(v.conj()@later)**2)
    for key, value in result.items():
        np.testing.assert_allclose(value, settings[key], atol=1.e-8, rtol=0.)
    return float(amplitude)


def outcome(values, prediction):
    positive = sum(values)
    n = len(values)
    interval = binomtest(positive, n).proportion_ci(confidence_level=1-ERROR)
    return dict(n=n, positive=positive, interval=list(map(float, interval)),
                consistent=bool(interval.low <= prediction <= interval.high))


def measure(base, root, workers):
    settings = json.loads((HERE/'detector.json').read_bytes())
    info, tape = study.match(base)
    design = order.prepare(info, tape)
    action = detector.transfer(info, tape)
    forecast = detector.predict(action)
    for key in forecast:
        np.testing.assert_allclose(forecast[key], settings[key], atol=1.e-8, rtol=0.)
    alt = direct(info, tape)
    residual = float(abs(alt-action).max())
    if residual > 1.e-8:
        raise ArithmeticError('different actions')
    amplitude = probabilities(alt, settings)
    ids = np.flatnonzero((design.data['write'] == detector.READ+1)
                         & (design.data['receiver'] == TARGET))
    pos, = ids
    if design.labels(pos) != [66, 37, TARGET, detector.READ]:
        raise ValueError('different hand')
    np.testing.assert_allclose(design.probability[pos, 1], settings['ordinary'],
                               rtol=0., atol=1.e-8)
    ref = json.loads((crossed.HERE/'crossed.json').read_bytes())['original']['spindle']
    if json.loads((root/'288'/'manifest.json').read_bytes())[crossed.KEY]['files'] != ref:
        raise ValueError('ordinary comparison changed files')
    digest = sha256()
    outcomes = []
    jobs = [(root/str(i), ref) for i in range(289)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for i, (receipt, signs) in enumerate(pool.map(study.read, jobs)):
            digest.update(bytes.fromhex(receipt))
            np.testing.assert_array_equal(signs != 0, design.mask)
            actual = signs[design.mask] > 0
            if i < 288:
                outcomes.append(bool(actual[pos]))
            # Audit only. A draw must never supply an observer decision.
            p = design.probability[:, 1].copy()
            key = 'early_null' if i < 256 else 'late_null' if i < 288 else 'late'
            p[pos] = settings[key]
            stream = 641000+i if i < 288 else 638
            np.testing.assert_array_equal(np.random.default_rng([4286093, stream]).random(len(p)) < p,
                                          actual)
    early = outcome(outcomes[:256], settings['early_null'])
    late = outcome(outcomes[256:], settings['late_null'])
    low = float(order.angle(early['interval'][0]-order.TOL)-order.angle(DARK))
    return dict(kernel=study.panel.KERNEL, preparation=crossed.KEY, sign=int(pos),
                receivers=[0, 319], files_on_ordinary=ref, manifests_sha256=digest.hexdigest(),
                action_error=residual, amplitude_bound=amplitude, probability_allowance=DARK,
                positive=[i for i, v in enumerate(outcomes) if v], early=early, late=late,
                precontact_lower=max(0., low) if not late['positive'] else 0.)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('base', type=Path)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    result = measure(args.base, args.root, args.workers)
    args.out.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
