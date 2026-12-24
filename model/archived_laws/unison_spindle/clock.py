"""Two phase angles from named deliveries. Never open a simulator checkpoint."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_loom import reader

HERE = Path(__file__).parent
STOP = 52
LOW = np.pi / 6
RHO = (3 + np.sqrt(5)) / 2
AXIS = np.outer(ports.N[1], ports.N[1])
DTYPE = [('write', int), ('receiver', int), ('age', int), ('stay', bool),
         ('plus', bool), ('poly', complex, (STOP+1,)), ('high', complex)]


def design(info, contrast, signs, *, native=False, stop_wait=False, window=None):
    """Amplitudes in the free phases. With stop_wait only firing addresses turn.

    With window=(mask, low, high), hold the unmarked openings at the
    supplied angles. The degree and age then count only marked turns.
    """
    m = reader.layout(info)
    if native:
        from ..unison_loom.connection import Mesh
        mesh = Mesh(info)
        np.testing.assert_array_equal(mesh.ends, m.pair)
    n, stop = m.n, min(info['passes'], STOP)
    codes = sphere._codes(info).reshape(n, -1, 3)[:, :stop].astype(int)
    ask = (codes//27 != codes//3 % 3).any(axis=2).T
    if window is not None:
        marked, low, high = window
        if (stop_wait or marked.dtype != bool or marked.shape != ask.shape
                or not np.isfinite([low, high]).all()):
            raise ValueError('incompatible turn window')
    if (contrast.shape != (stop, len(m.pair)) or
            not np.array_equal(ask, signs != 0) or not np.isin(signs, [-1, 0, 1]).all()):
        raise ValueError('damaged delivery')
    left, slot = m.pair[:, 0], m.slot[:, 0]
    generators = ports.H[m.port]
    electric = np.zeros_like(generators)
    age = np.zeros(n, int)
    hand = np.tile(reader.RESET[None, :, None], (n, 1, 1))
    rows = []
    for k in range(stop):
        phase = np.sqrt(reader.S)*contrast[k]/2
        if native:
            c = np.expm1(1j*phase)[:, None, None]
            turns = np.eye(5)+c*ports.P[m.port]+c.conj()*ports.Q[m.port]
        else:
            turns = reader.pulses(generators, phase)
        if k == 0:
            link = turns.copy()
        code = codes[left, k, slot]
        gain = code//3 % 3 - code//27
        swaps = (gain != 0) & ((code//27 + code//9 % 3) % 2 == 1)
        stay = np.ones(n, bool)
        age += marked[k] if window is not None else (ask[k] if stop_wait else 1)
        # Split each pre-contact triplet. Keep the doublet coefficient at
        # degree zero throughout and attach its phase at the final read.
        new = np.zeros((n, 5, k+2), complex)
        fixed = AXIS @ hand[:, :3]
        if stop_wait:
            # The opening address of a moving hand always fires.
            fixed[~ask[k]] = hand[~ask[k], :3]
        new[:, :3, :-1] = fixed
        new[:, :3, 1:] += hand[:, :3] - fixed
        new[:, 3:, 0] = hand[:, 3:, 0]
        if window is not None:
            outside = ~marked[k]
            free = hand[outside, :3]-fixed[outside]
            new[outside, :3, :-1] = fixed[outside]+np.exp(-1j*low)*free
            new[outside, :3, -1] = 0
            new[outside, 3:, 0] *= np.exp(-1j*high)
        hand = new
        for edges in m.visits:
            i, j = m.pair[edges].T
            hand[i] = turns[edges] @ hand[i]
            hand[j] = reader.adjoint(turns[edges]) @ hand[j]
            moving = edges[swaps[edges]]
            a, b = m.pair[moving].T
            stay[a] = stay[b] = False
            age[a], age[b] = age[b], age[a]
            hand[a], hand[b] = (reader.adjoint(link[moving]) @ hand[b],
                                link[moving] @ hand[a])
        if np.any(~stay & ~ask[k]):
            raise ValueError('undocumented transfer')
        end = np.flatnonzero(ask[k])
        row = np.zeros(len(end), DTYPE)
        row['write'], row['receiver'], row['age'] = k+1, end, age[end]
        row['stay'], row['plus'] = stay[end], signs[k, end] > 0
        row['poly'][:, :k+2] = hand[end, 0]/np.sqrt(2)
        row['high'] = hand[end, 3, 0]*np.where(end % 2, -1j, 1)/np.sqrt(2)
        rows.append(row)
        hand[end] = 0
        hand[end, :, 0] = reader.RESET
        age[end] = 0
        if k+1 < stop and native:
            link, electric = mesh.step(link, electric, gain)
        elif k+1 < stop:
            _, grad = reader.loops_and_gradient(m, link)
            electric += gain[:, None, None]*reader.Y - reader.H*grad
            link = link @ reader.drift(electric)
    return np.concatenate(rows)


def observations(key, receipt):
    info, tape, signs, got = receive(HERE/'records'/key)
    if receipt != got:
        raise ValueError('wrong receipt')
    return design(info, tape['lo'][:STOP]-tape['hi'][:STOP], signs[:STOP])


def amplitude(data, low, high):
    a = np.exp(-1j*np.arange(data['poly'].shape[1])*low)
    return (np.einsum('ij,j->i', data['poly'], a) +
            data['high'] * np.exp(-1j*data['age']*high))


def chance(data, low, high):
    p = abs(amplitude(data, low, high))**2
    if not np.isfinite(p).all() or np.max(p) > 1+1e-9:
        raise ArithmeticError('invalid signs')
    return np.where(data['plus'], np.minimum(1, p), np.maximum(0, 1-p))


def score(data, low, high):
    with np.errstate(divide='ignore'):
        return float(np.log(chance(data, low, high)).sum())


def compare(data):
    nominal = score(data, LOW, RHO*LOW)
    log_ratios = [nominal-score(data, LOW, RHO*(LOW+2*np.pi*n)) for n in range(1, 79)]
    p = chance(data, LOW, RHO*LOW)
    return dict(signs=len(data), stationary=int(sum(data['stay'])), nominal=nominal,
                expected=float(np.log(p) @ p + np.log1p(-p) @ (1-p)),
                stopped=nominal-score(data, 0., 0.), loom=nominal-score(data, 0., LOW),
                least_n=int(np.argmin(log_ratios)+1), least=min(log_ratios),
                n78=log_ratios[-1], rejected=int(sum(v >= np.log(20) for v in log_ratios)),
                log_ratios=log_ratios)


def fit(data):
    """Search the whole principal square coarsely, then refine the top grid points."""
    grid = np.arange(48)*np.pi/24
    phase = np.exp(-1j*np.outer(np.arange(STOP+1), grid))
    x = data['poly'] @ phase
    y = data['high'][:, None]*phase[data['age']]
    surface = []
    for a in x.T:
        p = abs(a[:, None]+y)**2
        with np.errstate(divide='ignore'):
            surface.append(np.log(np.where(data['plus'][:, None], p, np.maximum(0, 1-p))).sum(0))
    picks = np.argsort(np.ravel(surface))[-4:]
    best = min((minimize(lambda x: -score(data, *x), grid[list(divmod(i, len(grid)))],
                         method='Nelder-Mead', options=dict(xatol=1e-9)) for i in picks),
               key=lambda v: v.fun)
    x = best.x % (2*np.pi)
    return dict(angles=x.tolist(), ratio=float(x[1]/x[0]), log_likelihood=-float(best.fun))


def report():
    source = (HERE/'manifest.json').read_bytes()
    groups = {k: observations(k, v['receipts']) for k, v in json.loads(source).items()}
    levels = [np.concatenate([v for k, v in groups.items() if k.startswith(l)])
              for l in ('L1', 'L2')]
    train, test = levels
    prediction = fit(train)
    res = {k: compare(v) for k, v in groups.items()}
    for k, v in res.items():
        print(k, v['signs'], v['least_n'], round(v['least'], 4), v['rejected'],
              round(v['n78'], 2), round(v['loom'], 2), flush=True)
    return dict(manifest_sha256=sha256(source).hexdigest(), histories=res,
                calibration=prediction, validation=fit(test), pooled=compare(test),
                predicted=score(test, *prediction['angles']),
                primary_fit=fit(groups['L2-6093']))


if __name__ == '__main__':
    out = report()
    (HERE/'clock.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out['calibration'], out['validation'], out['primary_fit'], out['predicted'])
