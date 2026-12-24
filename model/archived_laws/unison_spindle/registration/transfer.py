"""Compare angular and electric readings on two intervals in the very same records."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_loom import balance, reader
from .. import clock_trial as trial, trial_booking as booking
from ..clock_drift import instruments, uniformity
from ..paired_signals import read
from . import hands

WIDTH = 24


def survey(flux, opening, closing, z, C, features):
    levels = np.vstack([opening[0], (closing[:-1]+opening[1:])/2, closing[-1]])
    x = flux-np.diff(levels, axis=0)
    y = z@C.T
    D = np.diff(np.eye(len(levels)), axis=0)
    var = np.r_[3., np.full(len(levels)-2, 1.5), 3.]
    K = (D*var)@D.T
    v = np.linalg.inv(K+np.eye(len(x)))
    smooth = v@v
    a = 3*balance.ALPHA*(x@C)@C.T
    w, u = smooth@K@y, smooth@a
    summary = instruments.moments(x, y, w, u, C, K)
    spatial = uniformity.project(features, w+balance.H*u, balance.H*y-x, C, K, balance.H)
    return summary, spatial


def readings(info, tape, h):
    _, _, f, _, _, _, o, c, z, B = balance.observations(info, tape, h)
    layout = reader.layout(info)
    words = sphere._codes(info).reshape(layout.n, -1, 3).astype(int)
    upper = words[layout.pair[:, 1], :, layout.slot[:, 1]].T
    opposite = upper//3 % 3-upper//27
    np.testing.assert_array_equal(opposite, -f)
    axes = uniformity.survey(info)
    for start in (0, WIDTH):
        s = slice(start, start+WIDTH)
        a, (u, V) = survey(f[s], o[s], c[s], z[s], B/balance.H, axes)
        b, (w, H) = survey(opposite[s], -o[s], -c[s], z[s], -B/balance.H, axes)
        for x, y in ((a, b), (u, w), (V, H)):
            np.testing.assert_allclose(x, y, atol=1.e-9, rtol=1.e-12)
        yield a, (u, V)


def ratios(exchange, kicks, suffix):
    rates = []
    for key, kick in zip(('early', 'late'), kicks, strict=True):
        theta = exchange[key+suffix]['angles']
        if not theta or kick[0][0] <= 0:
            raise ValueError('rate interval unresolved')
        rates.append(hands.scale(theta, [1/kick[-1][1], 1/kick[0][0]]))
    (a, b), (c, d) = rates
    return dict(first=[a, b], second=[c, d], ratio=[c/b, d/a if a > 0 else None])


def compare(root):
    anchor = json.loads((read.HERE/'native.json').read_bytes())
    exchange = json.loads((hands.HERE/'exchange.json').read_bytes())
    source = root/'spindle'
    path = source/'manifest.json'
    if booking.digest(path) != anchor['spindle']:
        raise ValueError('unknown field measurements')
    sample = []
    for key, entry in json.loads(path.read_bytes()).items():
        if isinstance(anchor['cases'][key], dict) or entry['writes'] < 2*WIDTH:
            continue
        if len(exchange['counts'][key]) != 10:
            raise ValueError('missing paired hand window')
        sample.append(list(readings(*trial.read(source, key, entry))))
    if len(sample) != exchange['result']['early']['settlements']:
        raise ValueError('different matched sample')
    coef = [sum(x for x, _ in rows) for rows in zip(*sample, strict=True)]
    kicks = [instruments.field_set(v) for v in coef]
    sky = uniformity.summarize([[s for _, s in row] for row in sample])
    return dict(settlements=len(sample), kicks=kicks, sky=sky,
                nominal=[float(instruments.residual(v, balance.H)) for v in coef],
                all=ratios(exchange['result'], kicks, ''),
                charged=ratios(exchange['result'], kicks, '_charged'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(compare(parser.parse_args().root), indent=2, allow_nan=False))
