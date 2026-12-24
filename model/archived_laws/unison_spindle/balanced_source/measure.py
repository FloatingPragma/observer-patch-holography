"""Test source transfer on fresh readouts. Audit the coupled changes separately."""

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from .. import overlap_clock, trial_booking as booking
from ..registration.fresh import ARMS
from . import masked, panel, predict

MATCHED = ('11', '02', '20')
CHANNELS = ('rate', 'close', *ARMS)
SINGLE = np.log(2*len(panel.KEYS)*len(CHANNELS)/.01)


def match(ordinary, item, sites, choice):
    """Check all reports including those later than the scoring window."""
    ref, tape, *signs = ordinary
    info, changed, *marks = item
    for key in ('faces', 'partners', 'ballots', 'stop_flags', 'passes', 'final_loads'):
        if ref[key] != info[key]:
            raise ValueError(f'changed {key}')
    loads = np.array(ref['initial_loads'])
    words = sphere._codes(ref).copy()
    a, b = sites
    x, y = map(int, choice)
    loads[[a, b]] = x, y
    words[a, 0], words[b, 0] = 27*x+9*y+4, 27*y+9*x+4
    np.testing.assert_array_equal(loads, info['initial_loads'])
    np.testing.assert_array_equal(words, sphere._codes(info))
    for one, two in zip(signs, marks, strict=True):
        np.testing.assert_array_equal(one != 0, two != 0)
    old, new = (s['lo']-s['hi'] for s in (tape, changed))
    np.testing.assert_array_equal(old > 0, new > 0)
    drift = float(abs(old-new).max())
    if not drift <= 1.e-10:
        raise ArithmeticError('different detector settings')
    return drift


def coupled(data, models, a, b, counts, errors):
    ref = models['11']
    grid = ref.grid
    edge, = np.flatnonzero(np.all(grid.pair == sorted([a, b]), axis=1))
    far = ~np.isin(np.nonzero(ref.ask)[1], [a, b])
    standing = ~ref.moving[ref.ask]
    n = len(ref.ask)
    counts.update(reports=n, signs=len(far), standing=int(standing.sum()),
                  outside=int(far.sum()), outside_standing=int((standing & far).sum()))

    def check(key, diff):
        err = float(abs(diff).max(initial=0.))
        if not err <= 1.e-8:
            raise ArithmeticError(f'{key} difference {err}')
        errors[key] = max(errors.get(key, 0.), err)

    for name in ('02', '20'):
        shifted = models[name]
        gain = (1-int(name[0]))*int(np.sign(b-a))
        impulse = np.zeros_like(ref.close[0])
        impulse[edge] = gain
        check('first_close', shifted.close[0]-ref.close[0]-impulse)
        check('first_loop', shifted.rate[0]-ref.rate[0])
        if n >= 2:
            z, w = (predict.complex_pair(m.rate[1]) for m in (ref, shifted))
            check('second_loop', w-z*predict.rotation(grid, edge, gain))
            check('second_radius', abs(w)-abs(z))
            counts.update(second=1, turned=int((abs(w-z).max(axis=1) > 1.e-8).sum()))
        if n >= 3:
            u, v = (abs(predict.complex_pair(m.rate[2])) for m in (ref, shifted))
            counts.update(third=1, radial=int(np.any(abs(u-v) > 1.e-8)),
                          doublet=int(np.any(abs(u[:, 1]-v[:, 1]) > 1.e-8)))
        for channel in ('rate', 'close'):
            diff = data[name][1][channel][:n]-data['11'][1][channel][:n]
            check(channel, diff-(getattr(shifted, channel)-getattr(ref, channel)))
        check('standing', (shifted.hands[0]-ref.hands[0])[:, standing])
        restored = predict.restore(data[name][0], shifted, ref)
        check('restored', restored-ref.hands[0])
        for j, arm in enumerate(ARMS):
            a0, a1 = (data[tag][2+j][:n][ref.ask] for tag in ('11', name))
            counts[arm+'_standing_flips'] += int(((a0 != a1) & standing).sum())
            counts[arm+'_outside_flips'] += int(((a0 != a1) & far & ~standing).sum())
            counts[arm+'_inside_flips'] += int(((a0 != a1) & ~far & ~standing).sum())
    return far


def gaussian(true, other, outcome):
    delta = true-other
    return dict(n=true.size, expected=float(np.sum(delta**2)/6),
                log_gain=float(np.sum(delta*(outcome-(true+other)/2))/3))


def score(data, models, sites, target, far):
    truth = models[target]
    n = len(truth.ask)
    grid = truth.grid
    answers = data['test']
    scores = {}
    keep = dict(close=~np.isin(grid.pair, sites).any(axis=1),
                rate=~np.isin(np.arange(grid.corners), np.asarray(answers[0]['faces'])[list(sites)]))
    for kind, other in [('ordinary', models['11']), ('reverse', models[target[::-1]])]:
        for channel, outside in keep.items():
            for region, selected in [('outside', outside), ('inside', ~outside)]:
                scores[f'{region}_{channel}_{kind}'] = gaussian(
                    getattr(truth, channel)[:, selected], getattr(other, channel)[:, selected],
                    answers[1][channel][:n, selected])
    for j, law in enumerate(ARMS):
        sign = answers[2+j][:n][truth.ask] > 0
        p = truth.hands[0, j]
        for kind, q in [('ordinary', models['11'].hands[0, j]),
                        ('reverse', models[target[::-1]].hands[0, j]),
                        ('lag', truth.hands[1, j]), ('endpoint', truth.hands[2, j])]:
            for region, selected in [('outside', far), ('inside', ~far)]:
                if selected.any():
                    s = overlap_clock.evaluate(p[selected], q[selected], sign[selected])
                    scores[f'{region}_{law}_{kind}'] = dict(n=int(selected.sum()), **s)
    return scores


def one(job):
    root, index, book = job
    key = panel.KEYS[index]
    data = {tag: panel.read(root/key/tag, key, pins)[0] for tag, pins in book.items()}
    ordinary = data['11']
    choice = panel.choose(ordinary[0])
    if set(book) != (set(MATCHED) | {'test'} if choice else {'11'}):
        raise ValueError('incomplete source panel')
    if not choice:
        return key, None
    other, a, b = choice
    target = ('02', '20')[index % 2]
    drift = max(match(ordinary, item, (a, b), target if tag == 'test' else tag)
                for tag, item in data.items())
    test, main = data['test'], data[target]
    for k in ('lo', 'hi'):
        np.testing.assert_array_equal(test[1][k], main[1][k])
    if any(np.array_equal(test[1][k], main[1][k]) for k in ('rate', 'close')):
        raise ValueError('detector noise reused')
    models = {tag: predict.forecast(*data[tag][:2]) for tag in MATCHED}
    errors = {k: max(v.errors[k] for v in models.values()) for k in models['11'].errors}
    errors['contrast'] = drift
    settings = masked.disclose(test[0], test[1], (a, b))
    decoded = {name: masked.decode(settings, name) for name in MATCHED}
    ranking = masked.classify(settings, decoded, test[1:])
    errors['single_delivery'] = masked.check(decoded, models)
    counts = Counter(eligible=1, full_ball=int(not other), writes=ordinary[0]['passes'])
    far = coupled(data, models, a, b, counts, errors)
    scores = score(data, models, (a, b), target, far)
    margins = []
    for channel in CHANNELS:
        vs = [ranking[target][channel]-ranking[tag][channel] for tag in ('11', target[::-1])]
        margins.extend(vs)
        reference = [scores[f'outside_{channel}_{k}']['log_gain'] for k in ('ordinary', 'reverse')]
        np.testing.assert_allclose(vs, reference, rtol=0., atol=1.e-6)
        errors['ranking'] = max(errors.get('ranking', 0.), float(abs(np.subtract(vs, reference)).max()))
        counts[channel+'_leading'] += int(min(vs) > 1.e-6)
        counts[channel+'_resolved'] += int(min(vs) > SINGLE)
        counts[channel+'_reverse_tie'] += int(abs(vs[1]) <= 1.e-6)
        counts[channel+'_orientation'] += int(vs[1] > 1.e-6)
        other_margin = max(min(line[channel]-v[channel] for k, v in ranking.items() if k != tag)
                           for tag, line in ranking.items() if tag != target)
        counts[channel+'_wrong'] += int(other_margin > SINGLE)
    return key, dict(sites=[a, b], target=target, counts=counts, errors=errors, scores=scores,
                     margins=margins)


def measure(root, workers, table=None):
    path = root/'panel.json'
    panel_hash = booking.digest(path)
    book = json.loads(path.read_bytes())
    if list(book) != panel.KEYS:
        raise ValueError('different sequence')
    totals, maxima, scores, cases = Counter(), {}, {}, {}
    rows = []
    jobs = [(root, i, book[key]) for i, key in enumerate(panel.KEYS)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for key, row in pool.map(one, jobs):
            if row is None:
                cases[key] = None
                continue
            totals.update(row['counts'])
            rows.append([key, *row['sites'], row['target'],
                         *[f'{v:.8f}' for v in row['margins']]])
            for k, v in row['errors'].items():
                maxima[k] = max(maxima.get(k, 0.), v)
            for k, score_row in row['scores'].items():
                scores.setdefault(k, Counter()).update(score_row)
            cases[key] = dict(sites=row['sites'], target=row['target'],
                              writes=row['counts']['writes'], full_ball=bool(row['counts']['full_ball']))
    if table is not None:
        with table.open('w', encoding='utf8', newline='') as stream:
            writer = csv.writer(stream, lineterminator='\n')
            writer.writerow(['key', 'a', 'b', 'prepared',
                             *[f'{c}_{test}' for c in CHANNELS for test in ('ordinary', 'reverse')]])
            writer.writerows(rows)
    return dict(kernel=panel.KERNEL, panel_sha256=panel_hash, counts=totals, maxima=maxima,
                scores=scores, cases=cases)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--table', type=Path)
    args = parser.parse_args()
    result = measure(args.root, args.workers, args.table)
    body = json.dumps(result, indent=2, allow_nan=False)+'\n'
    if args.out:
        args.out.write_bytes(body.encode())
    else:
        print(body, end='')
