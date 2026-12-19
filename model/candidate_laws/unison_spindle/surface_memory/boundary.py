"""Audit one published memory decision using joint Gaussian segment densities."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from ...unison_dwell.read import receive
from ..trial_booking import digest
from .forecast import fit, initial, step
from .reports import H, gain, prefix, smooth

MANIFEST = '92e95bed8ccff42a29c2eee054c04fc66aef67668d9d02801d6e5ce7fa78e9e9'


def joint(y, drive, k, st, q, r, noise, start):
    """Expand all reports in the two initial coordinates and independent shocks."""
    x, p, a, b, d = start
    u = k*st
    transition = r*np.array([[1-H*H*k*u, H], [-H*k*u, 1]])
    response = np.zeros((2, len(y)+2))
    response[:, :2] = np.eye(2)
    design = []
    offsets = []
    center = np.array([x, p])
    for t, jump in enumerate(drive):
        row = u*response[0]
        row[2+t] = 1.
        design.append(row)
        offsets.append(u*center[0])
        center = transition@center + np.array([H, 1])*jump
        response = transition@response
        response[:, 2+t] = [-H*H*k, -H*k]
    design = np.array(design)
    cov = np.eye(len(y)+2)*q
    cov[:2, :2] = [[a, b], [b, d]]
    chol = np.linalg.cholesky(design@cov@design.T + noise*np.eye(len(y)))
    residual = np.linalg.solve(chol, y-offsets)
    return -.5*(len(y)*np.log(2*np.pi)+residual@residual)-np.log(chol.diagonal()).sum()


def memory(data, st, half, group):
    basis = data.basis
    i = basis.groups[group]
    members = range(i, i+basis.sizes[group])
    q, r = fit(data, st[:half])
    noise = basis.noise
    period = np.pi/np.arcsin(H*np.sqrt(st.mean())*basis.k[i]/2)
    width = int(np.ceil(period))
    state = initial(data)
    moments = []
    score = 0.
    for t, value in enumerate(st):
        if t < half:
            x, p, a, b, d = state
            moments.append([x, p, a+x*x, b+x*p, d+p*p])
        elif (t-half) % width == 0:
            x, p, a, b, d = np.mean(moments, axis=0)
            reset = [0., 0., *[z[members].mean() for z in (a-x*x, b-x*p, d-p*p)]]
            window = slice(t, t+width)
            for j in members:
                args = (data.loop[window, j], data.drive[window, j], basis.k[j],
                        st[t-9:t].mean(), q[j], r[j], noise[j])
                score += joint(*args, [z[j] for z in state])-joint(*args, reset)
        state, _ = step(state, data, t, value, q, r, noise)
    return dict(period=float(period), q=float(q[i]), r=float(r[i]),
                memory=float(score), clears_memory=bool(score >= np.log(20)))


def audit(root):
    path = root/'manifest.json'
    if digest(path) != MANIFEST:
        raise ValueError('wrong public release')
    key = 'L2-41003'
    folder = root/key
    entry = json.loads(path.read_bytes())['runs'][key]
    for name, file in entry['files'].items():
        if digest(folder/name) != file['sha256']:
            raise ValueError('different detector archive')
    info, tape, _, receipts = receive(folder)
    if (set(info['final_loads']) >= {0, 2} or info['passes'] != 164
            or [item['receiver'] for item in receipts] != [0, 319]
            or receipts[0]['active_sha256'] != receipts[1]['active_sha256']):
        raise ValueError('different delivery')
    data = prefix(info, tape, 164)
    half = 82
    # Hold the centred retrospective smoother and all other conventions fixed.
    s = smooth(data.stiffness)
    result = {}
    for name, end in [('original', half+1), ('omit_crossing', half)]:
        visible = replace(data, opening=data.opening[:end], closing=data.closing[:end],
                          loop=data.loop[:end])
        b = gain(visible, s[:end])
        blank = visible.loop.copy()
        blank[half:] = 0
        probe = gain(replace(visible, loop=blank), s[:end])
        result[name] = dict(gain=b, probe=probe, **memory(data, b*s, half, 36))
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(audit(parser.parse_args().root), indent=2, allow_nan=False))
