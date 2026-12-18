"""Test continuous, comoving and flying clock placement on delivered transactions."""
import json

import numpy as np

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_loom import appointment_chart as chart, balance, connection, reader
from . import clock
from .clock import HERE, LOW, RHO, STOP


def fringes(d):
    """Harmonic sensitivity of the one-write instruments, before any reset."""
    first = d[d['write'] == 1]
    a, b = first['poly'][:, :2].T
    c = first['high']
    w = 2*np.column_stack([a.conj()*b, a.conj()*c, b.conj()*c])
    return abs(a)**2+abs(b)**2+abs(c)**2, np.column_stack([w.real, w.imag])


def schedule(info, layout):
    peers, delta = chart.table(layout)
    n = 78
    period = 12/(12*n+1)
    offsets = chart.fit(peers, chart.limits(delta, n, 4))
    start, _ = chart.itinerary(layout, offsets, n, 4)
    # A graph with N homes has at most N-1 hops to any home.
    # For the chart check use the tighter bound from recorded neighbour lists.
    ecc = []
    for home in range(layout.n):
        seen, front, depth = {home}, {home}, 0
        while len(seen) < layout.n:
            front = {j for i in front for j in info['neighbors'][i]} - seen
            if not front:
                raise ValueError('incomplete graph')
            seen.update(front)
            depth += 1
        ecc.append(depth+1)
    geometry = chart.charts(info, np.array(ecc), layout, offsets, n, 4)
    return period, offsets*period, start+2*period, geometry


def direct(info, tape, signs):
    """Direct phase rotations and spectral updates, independent of the polynomial."""
    m = reader.layout(info)
    mesh = connection.Mesh(info)
    flux = balance.observations(info, tape, signs)[2]
    z = (tape['lo']-tape['hi'])/np.sqrt(12)
    period, start, departure, geometry = schedule(info, m)
    fast = 2*np.pi/period
    # Two stroboscopic models and their continuous chart counterparts.
    ref = reader.RESET
    hand = np.tile(ref, (4, m.n, 1))
    axis = ports.N[1]
    low, high = np.array([LOW, 0, fast, 0]), np.array([LOW*RHO, LOW, fast*RHO, fast])
    electric = np.zeros((len(m.pair), 5, 5), complex)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    out = []

    def advance(homes, elapsed, ordinary):
        if np.min(elapsed) < -1.e-11:
            raise ArithmeticError('backwards flight')
        duration = np.broadcast_to(elapsed, (4, len(homes))).copy()
        duration[:2] = ordinary
        v = hand[:, homes, :3]
        fixed = (v @ axis)[..., None] * axis
        hand[:, homes, :3] = fixed+(v-fixed)*np.exp(-1j*low[:, None]*duration)[..., None]
        hand[:, homes, 3:] *= np.exp(-1j*high[:, None]*duration)[..., None]

    for k in range(min(STOP, len(z))):
        c = np.expm1(1j*z[k])[:, None, None]
        gate = np.eye(5)+c*ports.P[m.port]+c.conj()*ports.Q[m.port]
        if k == 0:
            link = gate
        left = words[m.pair[:, 0], k, m.slot[:, 0]]
        swap = (flux[k] != 0) & ((left//27+left//9 % 3) % 2 == 1)
        last = start.copy()
        advance(np.arange(m.n), 0., 1.)
        for edges in m.visits:
            a, b = m.pair[edges].T
            for homes in (a, b):
                advance(homes, departure[edges]-last[homes], 0.)
                # Propagate until the next appointment or close. A crossing
                # loses one period relative to elapsed comoving time.
                last[homes] = departure[edges]+period*swap[edges]
            u, w = gate[edges], link[edges]
            f = u @ hand[:, a, :, None]
            g = connection.adj(u) @ hand[:, b, :, None]
            moves = swap[edges, None, None]
            hand[:, a] = np.where(moves, connection.adj(w) @ g, f)[..., 0]
            hand[:, b] = np.where(moves, w @ f, g)[..., 0]
        advance(np.arange(m.n), start+1-last, 0.)
        ask = np.flatnonzero(signs[k])
        values = hand[:, ask, 0]+np.where(ask % 2, -1j, 1)*hand[:, ask, 3]
        out.append(abs(values)**2/2)
        hand[:, ask] = ref
        link, electric = mesh.step(link, electric, flux[k])
    return np.concatenate(out, axis=1), geometry


def result(key, receipt):
    info, tape, signs, got = receive(HERE/'records'/key)
    if got != receipt:
        raise ValueError('wrong deliveries')
    d = clock.design(info, tape['lo'][:STOP]-tape['hi'][:STOP], signs[:STOP])
    baseline, response = fringes(d)
    probs, geometry = direct(info, tape, signs)
    q = np.where(d['plus'], probs, 1-probs)
    err = abs(q[0]-clock.chance(d, LOW, LOW*RHO)).max()
    control = abs(q[1]-q[3]).max()
    if err > 1.e-7 or control > 1.e-9:
        raise ArithmeticError((key, err, control))
    ratios = np.log(q[0])-np.log(q[2]+1.e-7)
    return dict(first_write=len(baseline), singular=np.linalg.svd(response, compute_uv=False).tolist(),
                max_probability_error=float(err), loom_equality_error=float(control),
                log_gain=float(ratios.sum()), stationary_gain=float(ratios[d['stay']].sum()),
                moving_gain=float(ratios[~d['stay']].sum()), geometry=geometry)


if __name__ == '__main__':
    out = {}
    for key, row in json.loads((HERE/'manifest.json').read_bytes()).items():
        v = out[key] = result(key, row['receipts'])
        print(key, v['first_write'], v['singular'][-1], v['max_probability_error'],
              v['log_gain'], v['stationary_gain'], flush=True)
    (HERE/'flight.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
