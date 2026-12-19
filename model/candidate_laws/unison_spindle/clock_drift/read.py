"""Compare the hand and field standards on the same origin windows."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from ...chime import delivery, sphere
from .. import clock, clock_trial as trial, trial_booking as booking
from . import instruments as meter
from . import uniformity

MANIFEST = {
    'spindle': 'e4b24a40652213c479a4c57fe6aeb85832f3a66bed9da608deb9effa0224681c',
    'loom': 'bac10280c2c4290091d6b02abd11de17a8baa23c5f7947859ebbd31c15674378',
}


def survey(info, receipts):
    """Count first arrivals in each sealed inbox. Each origin sends once."""
    links = info['neighbors']
    sources = [dict(home=i, neighbors=row) for i, row in enumerate(links)]
    log = dict(flood=sphere._flood(links))
    rows = []
    for row in receipts:
        _, routes = delivery.receive(log, sources, row['receiver'])
        labels = [r[1] for r in routes]
        if (row['last_repair'] != info['passes']
                or row['last_receipt'] != info['passes']+max(labels)
                or len(set(r[0] for r in routes)) != len(links)):
            raise ValueError('bad local labels')
        rows.append(np.bincount(labels).cumsum().tolist())
    return rows


def read(name, fresh=None):
    base = trial.ROOTS[name]/'clock_replica' if fresh is None else fresh/name
    digest = booking.digest(base/'manifest.json')
    if fresh is None and digest != MANIFEST[name]:
        raise ValueError('different clock archive')
    book = json.loads((base/'manifest.json').read_bytes())
    keys = [f'L2-{s}' for s in (booking.SEEDS if fresh is None else range(122093, 138093, 1000))]
    if set(book) != set(keys):
        raise ValueError('incomplete paired comparison')
    records = []
    survey_rows = []
    inboxes = []
    accepted = []
    for key in keys:
        log = json.loads((base/'records'/key/'home.json').read_bytes())
        if log['level'] != 2 or key != f"L2-{log['seed']}":
            raise ValueError('wrong paired preparation')
        info, tape, signs = trial.read(base, key, book[key])
        if info['passes'] < 31:
            continue
        accepted.append(key)
        d, coeff, sky = meter.records(info, tape, signs, spatial=True)
        records.append((d, coeff))
        survey_rows.append(sky)
        inboxes.append(survey(info, book[key]['receipts']))
    if not inboxes:
        raise ValueError('no complete windows')
    if any(v != inboxes[0] for v in inboxes):
        raise ValueError('different delivery profiles')
    return records, inboxes[0], uniformity.summarize(survey_rows), digest, accepted


def hull(parts):
    if not parts or parts[0][0] <= 0:
        raise ArithmeticError('need positive finite scale bounds')
    return np.array([parts[0][0], parts[-1][-1]])


def divide(a, b):
    """Outer quotient including both signs of a."""
    if b[0] <= 0:
        raise ValueError('nonpositive denominator')
    z = np.divide.outer(a, b)
    return np.array([z.min(), z.max()])


def differences(row):
    """Window-centre slopes and twice the second divided difference."""
    tau = [hull(r['angle']) for r in row]
    scale = [divide(t, hull(r['kick'])) for t, r in zip(tau, row, strict=True)]
    gaps = [meter.WIDTH*(t+u)/2 for t, u in zip(tau, tau[1:])]
    velocity = [divide(y-x[::-1], gap) for x, y, gap in
                zip(scale[:-1], scale[1:], gaps, strict=True)]
    acc = 2*divide(velocity[1]-velocity[0][::-1], sum(gaps))
    return dict(scale=np.array(scale).tolist(), change=divide(scale[2], scale[0]).tolist(),
                slopes=np.array(velocity).tolist(), acceleration=acc.tolist())


def compare(records, spindle):
    data = np.concatenate([d for d, _ in records])
    moments = np.sum([a for _, a in records], axis=0)
    rows = []
    for t, coef in zip(meter.WINDOWS, moments, strict=True):
        d = meter.select(data, t)
        rows.append(dict(labels=[t+1, t+meter.WIDTH], signs=len(d),
                         unmoved=int(d['stay'].sum()), angle=meter.hand_set(d, spindle),
                         fixed_angle=meter.hand_set(d[d['stay']], spindle),
                         kick=meter.field_set(coef), nominal_z=float(meter.residual(coef, 1/3))))
    return dict(windows=rows, **differences(rows))


def report(fresh=None):
    spindle, inbox, sky, a_digest, active = read('spindle', fresh)
    loom, other, control, b_digest, matched = read('loom', fresh)
    if inbox != other or sky != control or active != matched:
        raise ValueError('different receiving clocks')
    for (a, x), (b, y) in zip(spindle, loom, strict=True):
        np.testing.assert_array_equal(x, y)
        for k in ('age', 'receiver', 'write', 'stay'):
            np.testing.assert_array_equal(a[k], b[k])
    return dict(manifests=dict(spindle=a_digest, loom=b_digest), received=inbox, uniformity=sky,
                included=active,
                spindle=compare(spindle, True), loom=compare(loom, False))


if __name__ == '__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('--fresh', type=Path)
    args = parser.parse_args()
    result = report(args.fresh)
    args.output.write_bytes((json.dumps(result, indent=2, allow_nan=False)+'\n').encode())
    print(result)
