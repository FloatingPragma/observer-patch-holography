"""Conditional comparison of rate increments after the recorded hand read."""
import json

import numpy as np

from ..unison import candidate
from ..unison.round_screen import geometry, law as arc, receive
from ..unison_dwell import read
from .law import BOOKINGS, HERE


def reports(info, tape, signs):
    """Read in edge order. Reconstruct the receiving endpoint separately from the law."""
    flux = receive.loads(info, tape)
    _, pairs, idx, *_ = candidate.appointments(info)
    left, right = np.asarray(pairs)[np.argsort(idx)].T
    mark = np.where(flux > 0, signs[:, left], signs[:, right])
    if np.any((flux != 0) & (mark == 0)) or np.any(tape['rate'][:, :, 3]):
        raise ValueError('missing measurement or external launch')
    return flux, flux * mark


def panel(info, tape, signs):
    G, m2 = read.matrices(geometry.chart(info['faces']))
    flux, marked = reports(info, tape, signs)
    y = tape['rate'][:, :, 1]
    opening = (tape['lo'] + tape['hi']) / 2 @ G + np.sqrt(m2)*tape['rate'][:, :, 0]
    u = np.diff(y, axis=0, prepend=np.zeros_like(y[:1])) + arc.H*opening
    u[0] -= arc.H/2 * opening[0]
    return np.stack([u, marked@G, flux@G], axis=-1), G.T@G + m2*np.eye(len(G.T))


def gram(values, K, first=True):
    """Whiten adjacent differences with a tridiagonal factor per spatial eigenvalue."""
    s, h = arc.S, arc.H
    lam, basis = np.linalg.eigh(K)
    data = np.stack([x@basis for x in values.transpose(2, 0, 1)], axis=-1)
    if not first:
        data = data[1:]
    out = np.zeros((3, 3))
    previous = variance = None
    for t, row in enumerate(data):
        diag = 1/s + (s/2 + h*h/s)*lam
        if not t and first:
            diag = 1.5 + 1/(2*s) + (s/4 + h*h/(4*s))*lam
        if previous is not None:
            off = -1/(2*s)
            beta = off/variance
            row = row - beta[:, None]*previous
            diag = diag - off*beta
        if np.any(diag <= 0):
            raise ValueError('singular innovations')
        out += row.T @ (row/diag[:, None])
        previous, variance = row, diag
    return out


def score(rows, key):
    m = np.sum([r[key] for r in rows], axis=0)
    def norm(x):
        return float(x @ m @ x)
    chi = norm([1,-1,0])
    n = sum(r['sites']*(r['writes']-(key=='later')) for r in rows)
    return dict(gain=float(m[1,0]/m[1,1]),se=float(1/np.sqrt(m[1,1])),n=n,
                reduced_chi2=chi/n, z_chi2=(chi-n)/np.sqrt(2*n),
                log_advantage={k:(norm(x)-chi)/2 for k,x in
                               [('omit',[1,0,0]),('reverse',[1,1,0]),('ordinary',[1,0,-1])]})


def run():
    rows = []
    for level, seed in BOOKINGS:
        name = f'L{level}-{seed}'
        info, tape, signs, receipts = read.receive(HERE/'records'/name)
        values, K = panel(info, tape, signs)
        rows.append(dict(name=name, writes=len(values), sites=len(K), sha=receipts[0]['active_sha256'],
                         all=gram(values,K).tolist(), later=gram(values,K,False).tolist()))
    longest = max(rows[4:],key=lambda r:r['writes'])
    groups = dict(train=rows[:4], held=rows[4:], shorter=[r for r in rows[4:] if r!=longest])
    return dict(trials=rows, longest=longest['name'],
                **{k:{j:score(group,j) for j in ('all','later')} for k,group in groups.items()})


if __name__ == '__main__':
    result = run()
    (HERE/'field.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    for k in ('train','held','shorter'):
        print(k,result[k])
