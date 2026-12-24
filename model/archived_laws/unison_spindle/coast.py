"""Do the delivered signs accept a continuously running clock in the radar chart?"""
import json
from dataclasses import dataclass
from math import log

import numpy as np

from ..chime import ports, sphere
from ..unison_loom import reader
from . import clock, radar
from .clock import HERE, LOW, RHO, STOP

RATIOS = (.999, 1., 1.001)
ALLOWANCE = 1.e-7


@dataclass
class Track:
    left: np.ndarray
    right: np.ndarray
    gap: np.ndarray
    ratio: float
    floor: float

    def elapsed(self, s, moving=True):
        """Proper periods and their derivative in the common spatial scale s."""
        if not 0 <= s <= 1:
            raise ValueError('scale outside the placement')
        q = self.ratio
        gap = self.gap if moving else self.right-self.left
        if q == 1:
            u, du = s*gap, gap.copy()
            wait, dw = 1-s, -1.
        else:
            h = -log(q)
            a, b = (1-q)*(1-self.left), (1-q)*(1-self.right)
            x, y = q+s*a, q+s*b
            c = (1-q)*gap/(2*np.sqrt(x*y))
            z = s*c
            u = 2*np.arcsinh(z)/h
            du = 2*c*(1-s*(a/x+b/y)/2)/(h*np.sqrt(1+z*z))
            wait = -np.log1p((q-1)*(1-s))/h
            dw = -(1-q)/(h*(q+s*(1-q)))
        u[:, :, 0] += wait
        du[:, :, 0] += dw
        return u.ravel(), du.ravel()


def geometry(key, info, mesh, q):
    """Three successive contacts and the closing measurement at home."""
    if q not in RATIOS:
        raise ValueError('unverified ratio')
    sites = np.array(json.loads((radar.cutoff_events.HERE/'cutoff_events.json')
                               .read_bytes())[key]['sites']) / radar.cutoff_events.UNIT
    n = mesh.n
    home = np.arange(n)
    appointments = np.full((n, 3), -1)
    appointments[mesh.pair, mesh.slot] = n+np.arange(len(mesh.pair))[:, None]
    if np.any(appointments < 0):
        raise ValueError('missing appointment')
    path = sites[np.column_stack([home, appointments, home])]
    b = (1. if q <= 1 else .84)*q**np.arange(min(info['passes'], STOP))
    y = path[None, :, :, 3]/b[:, None, None]
    y[:, :, -1] = 1.
    length = np.linalg.norm(np.diff(path[:, :, :3], axis=1), axis=-1)/b[:, None, None]
    dt = np.diff(y, axis=2)
    if np.any(dt <= length):
        raise ArithmeticError('non-timelike leg')
    dist = radar.seal_clock.distances(info['neighbors'])
    opposite = radar.cutoff_dimension.proof(dist)['opposite']
    separation = np.linalg.norm(sites[:n, :3]-sites[opposite, :3], axis=1)
    # Labels 1 to 3 and 2 to 4. Label 1 closes after optical period b[0].
    floor = (b[2]+max(b[1], b[3]))/min(separation)
    return Track(y[:, :, :-1], y[:, :, 1:], np.sqrt(dt*dt-length*length), q, float(floor))


def paths(info, tape, signs, mesh, records):
    """Attach each incoming segment and subsequent kick to the hand that takes it."""
    n = mesh.n
    links = reader.replay(info, tape, signs, stop=STOP, report=True)['U']
    codes = sphere._codes(info).reshape(n, -1, 3).astype(int)
    turns = (tape['lo']-tape['hi'])*np.sqrt(reader.S)/2
    trails, observed = [[] for _ in range(n)], []
    # Store only the triplet. The clock is central on the doublet.
    ops = np.tile(np.eye(3, dtype=complex), (len(links)*n*4, 1, 1))
    for k, link in enumerate(links):
        pulse = reader.pulses(ports.H[mesh.port], turns[k])
        word = codes[mesh.pair[:, 0], k, mesh.slot[:, 0]]
        exchange = ((word//27 != word//3 % 3) & ((word//27 + word//9 % 3) % 2 == 1))
        action = np.stack([pulse, reader.adjoint(pulse)], axis=1)
        action[exchange, 0] = link[exchange] @ action[exchange, 0]
        action[exchange, 1] = reader.adjoint(link[exchange]) @ action[exchange, 1]
        ids = 4*(k*n+mesh.pair)+mesh.slot
        ops[ids] = action[:, :, :3, :3]
        for edges in mesh.visits:
            for j in edges:
                a, b = mesh.pair[j]
                trails[a].append(ids[j, 0])
                trails[b].append(ids[j, 1])
                if exchange[j]:
                    trails[a], trails[b] = trails[b], trails[a]
        for i in range(n):
            trails[i].append(4*(k*n+i)+3)
            if signs[k, i]:
                observed.append(trails[i])
                trails[i] = []
    # Paths can have a different number of contacts after exchanges.
    order = np.argsort([-len(p) for p in observed])
    legs = [observed[j] for j in order]
    batches = []
    end = len(order)
    for i in range(len(legs[0])):
        while len(legs[end-1]) <= i:
            end -= 1
        idx = np.array([p[i] for p in legs[:end]])
        batches.append((idx, ops[idx]))
    return records[order], batches


def predict(paths_and_data, track, s, moving=True, low=LOW, high=LOW*RHO, vary_rate=False):
    """Probability of each observed sign, its slope and the elapsed proper time."""
    u, du = track.elapsed(s, moving)
    p, dp, t = propagate(paths_and_data, u, du, low, high, vary_rate)
    data = paths_and_data[0]
    if max(t-data['age']) > 1.e-9:
        raise ArithmeticError('gained proper time')
    return np.where(data['plus'], p, 1-p), np.where(data['plus'], dp, -dp), t


def propagate(paths_and_data, u, du, low, high, vary_rate=False):
    """Plus probabilities from settings alone, with a free duration per segment."""
    data, batches = paths_and_data
    if vary_rate:
        # d/d low with high=RHO*low. Keep the geometry fixed.
        high = RHO*low
        du = u
    t, dt = np.zeros((2, len(data)))
    hand = np.tile(reader.RESET[:3], (len(data), 1))
    slope = np.zeros_like(hand)
    perp = np.eye(3)-clock.AXIS
    for ids, gates in batches:
        a = slice(0, len(ids))
        t[a] += u[ids]
        dt[a] += du[ids]
        z = np.exp(-1j*low*u[ids, None])
        v = hand[a] @ perp
        slope[a] += (slope[a] @ perp)*(z-1) - 1j*(1. if vary_rate else low)*du[ids, None]*z*v
        hand[a] += (z-1)*v
        hand[a] = (gates @ hand[a, :, None])[..., 0]
        slope[a] = (gates @ slope[a, :, None])[..., 0]
    other = data['high']*np.exp(-1j*high*t)
    amp = hand[:, 0]/np.sqrt(2)+other
    change = slope[:, 0]/np.sqrt(2)-1j*(RHO if vary_rate else high)*dt*other
    p, dp = abs(amp)**2, 2*(amp.conj()*change).real
    if (not np.isfinite(p+dp).all() or max(p) > 1+1.e-9 or
            min(t) <= 0):
        raise ArithmeticError('invalid duration or probability')
    return p, dp, t


def prepare(key):
    info, tape, signs, receipts = radar.receive(HERE/'records'/key)
    row = json.loads((HERE/'manifest.json').read_bytes())[key]
    if receipts != row['receipts']:
        raise ValueError('incorrect deliveries')
    mesh = reader.layout(info)
    d = clock.design(info, tape['lo'][:STOP]-tape['hi'][:STOP], signs[:STOP])
    return paths(info, tape, signs, mesh, d), [geometry(key, info, mesh, q) for q in RATIOS]


def cover(data, track, ref, rate=False):
    """Lower bound for log L(ref)/L(alternative) over a closed interval."""
    age = data[0]['age']
    pending = [(0., 2*np.pi)] if rate else [(track.floor-1.e-10, 1.)]
    leaves = []
    while pending:
        left, right = pending.pop()
        mid, r = (left+right)/2, (right-left)/2
        if rate:
            p, slope, age_here = predict(data, track, 1., low=mid, vary_rate=True)
            remainder = .5*(RHO*age_here*r)**2
        else:
            p, slope, _ = predict(data, track, mid)
            remainder = (2*(1.4*age)**2+.03*age)*r*r
        b = p+remainder+ALLOWANCE
        lower = float(np.log(ref/b).sum()-r*abs((slope/b).sum()))
        if lower >= log(20):
            leaves.append([float(left), float(right), lower])
        elif r < 1.e-6:
            raise ArithmeticError(('surviving interval', left, right, lower))
        else:
            pending.extend([(mid, right), (left, mid)])
    return leaves


def result(key):
    data, charts = prepare(key)
    d = data[0]
    ref = clock.chance(d, LOW, LOW*RHO)
    out = dict(signs=len(d), nominal=float(np.log(ref).sum()), charts=[])
    for track in charts:
        error = float(max(abs(predict(data, track, 0)[0]-ref)))
        control, _, elapsed = predict(data, track, 1., moving=False)
        if max(abs(elapsed-d['age'])) > 1.e-10 or error > 1.e-9:
            raise ArithmeticError('timing control')
        geo, _, travelled = predict(data, track, 1.)
        def loss(p):
            return float(np.log(ref/(p+ALLOWANCE)).sum())
        fit = dict(q=track.ratio, zero_error=error, timing=loss(control),
                   flight=loss(geo), minimum_scale=track.floor,
                   reduced=loss(predict(data, track, .01)[0]),
                   mean_proper_fraction=float(np.mean(travelled/d['age'])))
        for name in ('scale', 'rate'):
            cells = cover(data, track, ref, rate=name == 'rate')
            fit[name] = dict(interval=[cells[0][0], cells[-1][1]],
                             leaves=len(cells), lower=min(x[2] for x in cells))
        out['charts'].append(fit)
        print(key, fit, flush=True)
    return out


if __name__ == '__main__':
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    report = {k: result(k) for k in manifest if k.startswith('L2')}
    (HERE/'coast.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
