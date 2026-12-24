"""Distinguish the effective comparison group from compatible global lifts."""
import json
from collections import Counter

import numpy as np

from ..unison_dwell.read import receive
from .balance import design, loops
from .law import HERE, BOOKINGS
from .reader import S, H, replay, adjoint
from .score import WINDOW


def oriented(info):
    """Coherently orient the dual faces, fixing the first face's sign."""
    c = loops(info, design(info)[0]).astype(int)
    s = np.zeros(c.shape[1], int)
    s[0] = 1
    todo = [0]
    while todo:
        a = todo.pop()
        for e in np.flatnonzero(c[:,a]):
            b, = np.flatnonzero((c[e] != 0) & (np.arange(len(s)) != a))
            if not s[b]:
                s[b] = -s[a]*c[e,a]*c[e,b]
                todo.append(b)
    if not np.all(s) or np.any(c@s):
        raise ValueError('inconsistent orientation')
    return c*s, s


def winding(raw):
    """Take the short arc independently in each face. Preserve discarded turns."""
    short = np.angle(np.exp(1j*raw))
    turns = np.rint((raw-short)/(2*np.pi)).astype(int)
    w = np.rint(short.sum(axis=-1)/(2*np.pi)).astype(int)
    np.testing.assert_allclose(raw.sum(axis=-1), 0., atol=2.e-10)
    np.testing.assert_array_equal(-turns.sum(axis=-1), w)
    return w, turns, short


def matrices(frame, links):
    """Start each dual loop at the lower home of its first seam."""
    from .reader import layout
    grid = layout(frame)
    out = np.empty((len(links), grid.corners, 5, 5), complex)
    backwards = np.zeros(grid.corners, bool)
    for corners, ids, flip in grid.rings:
        w = np.broadcast_to(np.eye(5), (len(links), len(corners), 5, 5))
        for k in range(ids.shape[1]):
            v = links[:, ids[:, k]]
            w = np.where(flip[None,:,k,None,None],adjoint(v),v)@w
        # If the first step starts at the upper home, take the inverse
        # product in the lower frame by changing the base point as well.
        back = flip[:,0]
        if np.any(back):
            u = links[:, ids[back,0]]
            w[:,back] = adjoint(u)@adjoint(w[:,back])@u
        out[:,corners] = w
        backwards[corners] = back
    return out, backwards


def trial(folder):
    info, tape, signs, _ = receive(folder)
    delta = (tape['lo']-tape['hi'])[:WINDOW]/2
    data = replay(info, dict(lo=delta, hi=-delta), signs != 0, stop=WINDOW, report=True)
    c, s = oriented(info)
    # Opening determinant phase of the three-block on each seam.
    alpha = np.vstack([np.zeros_like(delta[0]), np.cumsum(H*data['electric'][:-1], axis=0)])
    alpha += np.sqrt(S)*delta[0]
    raw = alpha@c
    w, turns, short = winding(raw)
    loop, back = matrices(info, data['U'])
    block = loop[:,:,:3,:3]
    replay_det = np.linalg.det(block)
    replay_det[:, back] = replay_det[:, back].conj()
    np.testing.assert_allclose(replay_det, np.exp(1j*raw*s), atol=1.e-9, rtol=0)
    y = tape['rate'][:len(w)]
    complex_y = y[..., ::2]+1j*y[..., 1::2]
    complex_y[:,back] = complex_y[:,back].conj()
    row = np.stack([np.trace(v,axis1=-2,axis2=-1) for v in (block, loop[:,:,3:,3:])], axis=-1)
    np.testing.assert_allclose(row.real, data['loop'][...,::2], atol=1.e-9, rtol=0)
    np.testing.assert_allclose(row.imag, data['loop'][...,1::2]*np.where(back,-1,1)[None,:,None],
                               atol=1.e-9, rtol=0)
    scores = []
    for j in range(1,5):
        diff = row*(1-np.exp(2j*np.pi*j/5))
        expected = S*np.sum(abs(diff)**2)/2
        gain = expected+S*np.vdot(diff,complex_y-row).real
        scores.append([gain,expected])
    report = dict(first=int(w[0]), first_folds=int(np.count_nonzero(turns[0])),
                  indices=w.tolist(), minimum_margin=float(np.pi-np.max(abs(short))),
                  smallest_maximum=float(np.min(np.max(abs(short),axis=1))),
                  folded_faces=int(np.count_nonzero(turns)), faces=int(turns.size),
                  fifth_root=scores)
    return report, loop.reshape(-1,5,5)


def pool(runs, keys):
    data = [runs[k][0] for k in keys]
    x = np.concatenate([runs[k][1] for k in keys])
    w = np.array([v for d in data for v in d['indices']])
    spectrum = []
    for v in (x[:,:3,:3], x[:,3:,3:]):
        a = v.reshape(len(x), -1)
        spectrum.append(np.linalg.svd(a, compute_uv=False).tolist())
    return dict(sweeps=len(w), histogram={str(k):int(n) for k,n in sorted(Counter(w).items())},
                primitive=int((abs(w)==1).sum()), folded_faces=sum(d['folded_faces'] for d in data),
                faces=sum(d['faces'] for d in data), smallest_maximum=min(d['smallest_maximum'] for d in data),
                singular_values=spectrum, fifth_root=np.sum([d['fifth_root'] for d in data],axis=0).tolist())


def run():
    runs = {f'L{l}-{s}':trial(HERE/'records'/f'L{l}-{s}') for l,s in BOOKINGS}
    meta = json.loads((HERE/'manifest.json').read_text())
    out = dict(trials={k:t[0] for k,t in runs.items()})
    longest = max(runs,key=lambda k:meta[k]['writes'])
    out['omit'] = longest
    for name,l in [('L1',1),('L2',2),('shorter',2)]:
        out[name] = pool(runs,[k for k in runs if k.startswith(f'L{l}-')
                               and (name!='shorter' or k!=longest)])
    return out


if __name__=='__main__':
    out = run()
    (HERE/'sweep.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print({k:(d['first'],d['first_folds']) for k,d in out['trials'].items()})
    for key in ('L1','L2','shorter'):
        print(key,out[key])
