"""Marginal record likelihood for a rate-controlled Arc instrument."""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.linalg import cho_factor, cho_solve
from scipy.sparse import csr_matrix

from ..unison import observer, reader, versions
from ..unison.round_screen import geometry, law
from .law import RUNS, busy
from .action import BOOKINGS


def receive(folder):
    log = json.loads((folder/'home.json').read_text())
    def unpack(name):
        with np.load(folder/name, allow_pickle=False) as z:
            return dict(z)
    tape, book = unpack('pass.npz'), unpack('versions.npz')
    def inbox(home):
        return observer.delivered(log, tape, book, home, corner_bundle=True)
    info, data, signs, first = inbox(0)
    last = inbox(len(info['faces'])-1)[3]
    if first['active_sha256'] != last['active_sha256']:
        raise ValueError('disagreement')
    return info, data, signs, [first, last]


def matrices(surface):
    a, b = surface.edges.T
    q = len(surface.area)
    weights = np.sqrt(surface.weight)
    B = np.zeros((len(a), q))
    j = np.arange(len(a))
    B[j, a], B[j, b] = weights, -weights
    B /= np.sqrt(surface.area)
    m2 = 1.5/(4*surface.radius**2)
    return B, m2


def likelihood(rate, drive, G, m2, share, edges, *, action=False, curvature=False, project=None):
    # Exact Gaussian integration conditional on each past rate sequence.
    # The unused position outcomes have been integrated out, including recoil.
    t, q = rate.shape
    h, s = law.H, law.S
    eye = np.eye(q)
    unweighted = G.T @ G
    recoil = (unweighted + m2*eye)*(s/4)
    drift = (s/2)*eye
    noise = eye/(2*s)
    x, p = np.zeros(q), np.zeros(q)
    xx, xp, pp = 1.5*eye, np.zeros_like(eye), 1.5*eye
    out = []
    for i in range(t):
        exposure = share[i] if action else np.ones(q)
        pairs = share[i, edges].mean(axis=1) if action else share[i, edges].prod(axis=1)
        K = csr_matrix((pairs[:, None]*G).T) @ G + m2*eye*exposure
        if curvature:
            # From B alone infer sqrt(area) up to scale using its null vector.
            if i == 0:
                _, vectors = np.linalg.eigh(unweighted)
                uniform = vectors[:, 0]
            K += np.diag((unweighted @ (uniform*exposure))/(4*uniform))
        F = (-h/2)*K
        def kick(x, p, xx, xp, pp):
            change = F @ xp
            return p+F@x, xp+xx@F, pp+change+change.T+F@xx@F+recoil
        p, xp, pp = kick(x, p, xx, xp, pp)
        p += drive[i]
        factor = cho_factor(pp+noise, lower=True)
        residual = rate[i] - p
        inv = cho_solve(factor, eye)
        if project is not None:
            project(residual, pp+noise)
        norm2 = residual @ inv @ residual
        out.append([float(-np.log(factor[0].diagonal()).sum()-norm2/2-q*np.log(2*np.pi)/2),
                    float(norm2/q)])
        x += xp @ inv @ residual
        p += pp @ inv @ residual
        xx -= xp @ inv @ xp.T
        xp = xp @ inv @ noise
        pp = noise - noise @ inv @ noise
        D = h*exposure
        x += D*p
        xpD = xp*D
        xx += xpD+xpD.T + D[:, None]*pp*D + drift
        xp += D[:, None]*pp
        p, xp, pp = kick(x, p, xx, xp, pp)
        xx, pp = (xx+xx.T)/2, (pp+pp.T)/2
    return np.array(out).reshape(-1, 2)


def clock(signs, factors):
    phase = np.zeros(signs.shape[1])
    odd = np.arange(len(phase)) % 2 == 1
    result = []
    for s, row in zip(signs, factors):
        phase += versions.THETA*row
        mean = np.where(odd, -np.sin(phase), np.cos(phase))
        mask = s != 0
        correct = (1+s[mask]*mean[mask])/2
        result.append([len(correct), float(np.square(1-correct).sum())])
        phase[mask] = 0
    return np.array(result).reshape(-1, 2)


def score(log, data, signs):
    if 0 in log['final_loads'] and 2 in log['final_loads']:
        raise ValueError('not settled')
    faces = np.array(log['faces'])
    chart = geometry.chart(faces)
    rate = data['rate'][:, :, 1]
    if np.any(data['rate'][:, :, 3]):
        raise ValueError('launched')
    flow = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=rate,
                                    close=data['close']))[0]
    G, m2 = matrices(chart)
    drive = flow @ G
    bits = np.zeros_like(rate, dtype=np.int32)
    bits[1:] = busy(rate[:-1])
    if not np.array_equal(bits[:, faces], data['lab']):
        raise ValueError('wrong decision memory')
    d = 1-bits/2
    native = np.sqrt(chart.area/chart.area.sum())
    T = len(rate)
    # Control holds every per-write histogram. The chart fixes the antipode.
    models = dict(dwell=d, fixed=np.ones_like(d), opposite=d[:, chart.opposite],
                  action=d, antipodal_action=d[:, chart.opposite])
    scores = {}
    for name, share in models.items():
        field = likelihood(rate, drive, G, m2, share, chart.edges, action=name.endswith("action"))
        timing = clock(signs, share[:, faces].mean(axis=2))
        scores[name] = dict(rate=field[:, 0].tolist(), chi=field[:, 1].tolist(),
                            loss=timing[:, 1].tolist())
    uniform = likelihood((rate@native)[:, None], np.zeros((T, 1)), np.zeros((0, 1)),
                         m2, np.ones((T, 1)), np.zeros((0, 2), dtype=int))
    return dict(writes=T, strict=log['strict_repairs'], homes=len(faces),
                fired=int(bits.sum()), decisions=bits.size, probes=timing[:, 0].astype(int).tolist(),
                uniform_chi=uniform[:, 1].tolist(), scores=scores)


def summarize(rows, held=True):
    out = {}
    for name in ('dwell', 'fixed', 'opposite', 'action', 'antipodal_action'):
        def values(key):
            return np.concatenate([np.array((row if key in ('uniform_chi','probes')
                                            else row['scores'][name])[key])
                                   [slice(row['writes']//2, None) if held else slice(None, row['writes']//2)]
                                   for row in rows])
        n = int(values('probes').sum())
        out[name] = dict(signs=n, writes=len(values('rate')),
                         log_score=float(values('rate').sum()),
                         chi=float(values('chi').mean()), uniform_chi=float(values('uniform_chi').mean()),
                         brier=float(values('loss').sum()/n) if n else None)
    return out


def run(root):
    rows = []
    for level, seed, variant in ([(l, s, 'dwell' if e else 'reference') for l, s, e in RUNS]
                                 + [(l, s, 'action') for l, s in BOOKINGS]):
        key = f'L{level}-{seed}'
        log, data, signs, receipts = receive(root/key)
        r = score(log, data, signs)
        rows.append(dict(key=key, variant=variant, receipts=receipts, **r))
        print(key, r['writes'], flush=True)
    summary = {name: {half:summarize([r for r in rows if r['variant']==name], held)
                      for half, held in [('early', False), ('late', True)]}
               for name in ['dwell', 'reference', 'action']}
    return dict(rows=rows, summary=summary)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    record = run(ap.parse_args().root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')
    print(json.dumps(record['summary']))
