"""Predict complete low angular groups in each delivered Reserve history."""
import argparse
import json
from pathlib import Path

import numpy as np

from ..unison import reader
from ..unison.round_screen import geometry, law
from .read import likelihood, matrices, receive
from .reserve import replay

GAPS = np.arange(41)/40
SIZES = [1, 4, 9]


def finite_score(residual, covariance):
    factor = np.linalg.cholesky(covariance)
    dev = np.linalg.solve(factor, residual)
    components = -np.log(factor.diagonal()) - (np.log(2*np.pi)+dev**2)/2
    return components.cumsum()[np.array(SIZES)-1]


def wave(rate, impulse, k, radius, d, model, gaps=(0.,)):
    # Each hypothesis starts afresh. The public past supplies the time increments.
    h, s = law.H, law.S
    ell = np.sqrt(np.arange(len(k))).astype(int)
    omega = np.sqrt(1.5*((ell+.5)/radius)**2 + np.square(gaps)[:, None])
    x, p = np.zeros_like(omega), np.zeros_like(omega)
    a, b, c = np.full_like(x, 1.5), np.full_like(x, 1.5), np.zeros_like(x)
    rows = []
    for r, j, share in zip(rate, impulse, d, strict=True):
        dt = h*share
        if model == 'finite':
            F, D = -dt*k/2, dt
        elif model == 'frozen':
            F, D = 0., 0.
        elif model == 'round':
            F = -omega*np.tan(omega*dt/2)
            D = np.sin(omega*dt)/omega
        else:
            raise ValueError(model)
        for half in range(2):
            p += F*x
            b, c = b+2*F*c+F**2*a + s*k/4, c+F*a
            if half == 0:
                p += j
                v = b+1/(2*s)
                err = r-p
                ll = -.5*(np.log(2*np.pi*v)+err**2/v)
                rows.append(ll.cumsum(axis=1)[:, np.array(SIZES)-1])
                x += c*err/v
                p += b*err/v
                a, b, c = a-c*c/v, b/(2*s*v), c/(2*s*v)
                x += D*p
                a, c = a+2*D*c+D*D*b+s/2, c+D*b
    return np.stack(rows)


def audit(root, trial, decode=replay):
    log, data, _, receipts = receive(root/trial['key'])
    if receipts != trial['receipts']:
        raise ValueError('wrong trial')
    chart = geometry.chart(log['faces'])
    G, m2 = matrices(chart)
    raw = data['rate'][:, :, 1]
    flux = reader.verify(log, dict(lo=data['lo'], hi=data['hi'], rate=raw, close=data['close']))[0]
    drive = flux@G
    d = decode(chart, raw)
    mean = (d@chart.area)/chart.area.sum()
    k, basis = np.linalg.eigh(G.T@G + np.eye(G.shape[1])*m2)
    if k[9] <= k[8] + 1e-9:
        raise ValueError('incomplete shell')
    k, B = k[:9], basis[:, :9]
    exact = []
    def compare(e, cov):
        exact.append(finite_score(e@B, B.T@cov@B))
    full = likelihood(raw, drive, G, m2, d, chart.edges, action=True, curvature=True,
                      project=compare)
    np.testing.assert_allclose(full[:, 0], trial['scores']['reserve']['log_rate'], atol=1e-7)
    args = raw @ B, drive @ B, k, chart.radius
    family = wave(*args, mean, 'round', GAPS)
    controls = dict(finite=wave(*args, mean, 'finite')[:, 0],
                    round=family[:, 0], fixed_time=wave(*args, np.ones_like(mean), 'round')[:, 0],
                    frozen=wave(*args, mean, 'frozen')[:, 0])
    row = dict(key=trial['key'], active=receipts[0]['active_sha256'], writes=len(raw),
               nominal_radius=float(chart.radius), scores=np.array(exact).tolist())
    for part, sl in [('full', slice(None)), ('late', slice(len(raw)//2, None))]:
        row[part] = {name:(np.array(exact)[sl]-y[sl]).sum(axis=0).tolist()
                     for name, y in controls.items()}
        row[part]['gap_gain'] = (family[sl, :, 1]-family[sl, :1, 1]).sum(axis=0).tolist()
    return row


def report(root, records=None, decode=replay):
    if records is None:
        records = json.loads(Path(__file__).with_name('reserve.json').read_text())['trials']
    rows = [audit(root, r, decode) for r in records]
    sums = {}
    for level in ('L1','L2'):
        runs = [r for r in rows if r['key'].startswith(level)]
        sums[level] = {part:{k:np.sum([r[part][k] for r in runs], axis=0).tolist()
                             for k in runs[0][part]} for part in ('full','late')}
    selected = int(np.argmax(sums['L1']['full']['gap_gain']))
    return dict(rows=rows, total=sums, grid=GAPS.tolist(), selected=float(GAPS[selected]),
                test_gain=sums['L2']['full']['gap_gain'][selected])


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('root', type=Path)
    result = report(ap.parse_args().root)
    Path(__file__).with_suffix('.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['selected'],result['test_gain'])
