"""Does the central kick recorded at a remote station reach the emitter?"""
import json

import numpy as np

from . import relay_turn as turn, round_trip as rt
from .clock import HERE

VAR = 3*13/25


def source(r):
    return (2*r[..., 1]-3*r[..., 3])/5


def projection(y, ref, other, variance):
    half = (ref-other)/2
    return dict(dot=float(((y-(ref+other)/2)*half).sum()/variance),
                information=float((half**2).sum()/variance))


def pool(rows):
    w = sum(q['information'] for q in rows)
    value = sum(q['dot'] for q in rows)
    return dict(coefficient=float(value/w), error=float(1/np.sqrt(w)), z=float(value/np.sqrt(w)))


def trial(info, p, tape):
    setup = turn.prepare(info, p)
    a, b = p['sent'], p['returned']
    genuine, closing, _ = turn.twisted(p, setup, a, b)
    alternate, _, _ = turn.twisted(p, setup, 7-a, b)
    y = rt.local(p, tape['rate'][:rt.END], tape['close'][:rt.END])
    nominal = rt.local(p, genuine, closing)
    where = (p['k'][:, None], p['ends'])
    obs, actual, opp = [source(v[where]) for v in (tape['rate'], genuine, alternate)]
    stations = dict(measured=obs.tolist(), conditional=actual.tolist(), opposite=opp.tolist(),
                    projection=projection(obs, actual, opp, VAR),
                    full=projection(tape['rate'][where], genuine[where], alternate[where], 3))
    groups = {}
    for label, chosen in [('all', (0, 1, 2)), ('first', (0,)), ('second', (1,)), ('third', (2,))]:
        start = min(int(p['k'][i]+p['inward'][i].min()) for i in chosen)
        results = {}
        for key, fraction in [('absent', .5), ('reversed', 1.), ('late', .5)]:
            rate, field, changes = turn.twisted(p, setup, a, b, select=chosen, incoming=True,
                                                replace=fraction, restore=key == 'late')
            control = rt.local(p, rate, field)
            if not np.array_equal(nominal[:start], control[:start]):
                raise ArithmeticError('early return')
            if len(chosen) == 1:
                target = chosen[0]
                if np.max(abs(changes[0][1]-np.stack([actual[target], opp[target]]))) > 1.e-10:
                    raise ArithmeticError('incorrect point of intervention')
            score = turn.contrast(y, nominal, control)
            if key == 'absent':
                score['projection'] = projection(y, nominal, 2*control-nominal, 3.)
                score['early'] = {str(t): turn.contrast(y[:t], nominal[:t], control[:t])
                                  for t in (16, 24, 32, 40)}
            results[key] = score
        groups[label] = results
    return dict(stations=stations, groups=groups)


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    result = {}
    for key, v in book.items():
        info, tape, _ = rt.receive(key, v['receipts'])
        _, p = rt.prepare(info, tape['lo']-tape['hi'])
        if p:
            result[key] = trial(info, p, tape)
    rows = list(result.values())
    pooled = [r['groups']['all'] for r in rows]
    totals = {k: {f: sum(r[k][f] for r in pooled) for f in ('gain', 'expected')}
              for k in ('absent', 'reversed', 'late')}
    slopes = {k: pool([r['stations'][k] for r in rows]) for k in ('projection', 'full')}
    slopes['sender'] = pool([r['absent']['projection'] for r in pooled])
    return dict(histories=result, simultaneous=totals, slopes=slopes)


if __name__ == '__main__':
    value = report()
    (HERE/'relay_echo.json').write_text(json.dumps(value, indent=2, allow_nan=False)+'\n')
    print(value['simultaneous'], value['slopes'])
