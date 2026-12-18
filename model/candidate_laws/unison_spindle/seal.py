"""Withhold the terminal sign. Predict it from the owner's active comparisons."""
import json
import numpy as np
from . import clock
from .clock import HERE, LOW, RHO, AXIS
from ..chime import ports
from ..unison_dwell.read import receive
from ..unison_loom import balance, reader, seal_clock

WIDTH = 200


def local(info, diff, ask, delay):
    """Power series for the unobserved terminal outcome. No link is needed."""
    m = reader.layout(info)
    t, n = ask.shape
    last = (ask*np.arange(1, t+1)[:, None]).max(axis=0)
    age = t-last+delay
    if age.max() >= WIDTH:
        raise ValueError('longer polynomial required')
    edge, sign = balance.endpoints(info)
    poly = np.zeros((n, 3, WIDTH), complex)
    poly[:, 0, 0] = 1/np.sqrt(2)
    second = np.tile(reader.RESET[3:], (n, 1))
    for k in range(t):
        rows = np.flatnonzero(k >= last)
        if not len(rows):
            continue
        length = k+2
        before = poly[rows, :, :length]
        fixed = AXIS @ before
        poly[rows, :, :length] = fixed
        poly[rows, :, 1:length] += (before-fixed)[:, :, :-1]
        for slot in range(3):
            e = edge[rows, slot]
            z = sign[rows, slot]*diff[k, e]/np.sqrt(12)
            turn = reader.pulses(ports.H[m.port[e]], z)
            poly[rows, :, :length] = turn[:, :3, :3] @ poly[rows, :, :length]
            second[rows] = (turn[:, 3:, 3:] @ second[rows, :, None])[..., 0]
    d = np.zeros(n, dtype=[('age', int), ('plus', bool), ('high', complex),
                           ('poly', complex, (WIDTH,))])
    d['age'] = age
    d['high'] = second[:, 0]*np.where(np.arange(n) % 2, -1j, 1)/np.sqrt(2)
    fixed = (AXIS @ poly)[:, 0]
    d['poly'] = fixed/np.sqrt(2)
    for i, gap in enumerate(delay):
        d['poly'][i, gap:] += ((poly[i, 0]-fixed[i])/np.sqrt(2))[:WIDTH-gap]
    return d


def read(key, record):
    folder = HERE/'records'/key
    info, tape, signs, receipts = receive(folder)
    if receipts != record['receipts']:
        raise ValueError('wrong deliveries')
    hops = seal_clock.distances(info['neighbors'])
    delay = hops.max(axis=1)+1
    ask = signs != 0
    contrast = tape['lo']-tape['hi']
    d = local(info, contrast, ask, delay)
    stopped = local(info, contrast, ask, np.zeros_like(delay))
    # Only after forming the forecast functions open each local sealed bit.
    with np.load(folder/'versions.npz', allow_pickle=False) as book:
        given, bits = seal_clock.seal_bits(info, dict(book), receipts[0]['active_sha256'], hops)
    if not np.array_equal(given, delay):
        raise ValueError('unmatched seal')
    d['plus'] = stopped['plus'] = bits > 0
    return d, stopped, delay


def envelope(d, n, interval, count):
    """Bound the best external seal likelihood over a low-angle interval."""
    lo, hi = interval
    radius = (hi-lo)/(2*count)
    ages = d['age']
    k = np.arange(WIDTH)
    centres = lo+radius*(2*np.arange(count)+1)
    z = np.exp(-1j*np.outer(k, centres))
    y = d['high'][:, None]*np.exp(-1j*RHO*np.outer(ages, centres+2*np.pi*n))
    total = d['poly'] @ z + y
    slope = d['poly'] @ (-1j*k[:, None]*z) - 1j*RHO*ages[:, None]*y
    p = abs(total)**2
    q = np.where(d['plus'][:, None], p, 1-p)
    dq = 2*(total.conj()*slope).real*np.where(d['plus'][:, None], 1, -1)
    b = q + .5*(RHO*ages[:, None]*radius)**2 + 1.e-7
    upper = np.log(b).sum(0)+abs((dq/b).sum(0))*radius
    logp = np.log(q).sum(0)
    i = np.argmax(logp)
    ref = clock.score(d, LOW, LOW*RHO)
    return dict(low=interval, best_sample=float(centres[i]),
                log_gain_lower=float(ref-upper.max()), log_gain_sample=float(ref-logp[i]))


def compare(d, panel):
    return {key: envelope(d, int(key), value['low_envelope'], 256)
            for key, value in panel['branches'].items()}


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    panels = {**json.loads((HERE/'profile.json').read_bytes()),
              **json.loads((HERE/'repeat.json').read_bytes())}
    out, groups = {}, []
    for key, row in manifest.items():
        d, stopped, delay = read(key, row)
        pred = abs(clock.amplitude(d, LOW, LOW*RHO))**2
        null = abs(clock.amplitude(stopped, LOW, LOW*RHO))**2
        n = len(d)
        v = out[key] = dict(owners=n, plus=int(d['plus'].sum()), forecast=float(pred.sum()),
                            sd=float(np.sqrt((pred*(1-pred)).sum())),
                            brier=float(np.mean((d['plus']-pred)**2)),
                            stopped_brier=float(np.mean((d['plus']-null)**2)),
                            stopped_impossible=np.flatnonzero((stopped['age']==0) &
                                (np.arange(n)%2==0) & ~d['plus']).tolist())
        v['rows'] = [[i, int(row['writes']-stopped['age'][i]), int(row['writes']+delay[i]),
                      float(pred[i]), float(null[i]), int(d['plus'][i])]
                     for i in range(n)]
        if key.startswith('L2'):
            v['active_survivors'] = compare(d, panels[key])
            groups.append(d)
    out['L2'] = compare(np.concatenate(groups), panels['L2'])
    return out


if __name__ == '__main__':
    out = report()
    (HERE/'seal.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for key, v in out.items():
        if key == 'L2':
            print(key, v)
        else:
            print(key, v['plus'], round(v['forecast'], 2), len(v['stopped_impossible']),
                  {n: round(e['log_gain_lower'], 2)
                   for n, e in v.get('active_survivors', {}).items()})
