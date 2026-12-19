"""Read three hidden allocation signs from one measured angular moment."""
from itertools import combinations
import json

import numpy as np

from ..chime import sphere
from ..unison_loom import carrier, later, reader
from . import round_trip as rt, spread
from .clock import HERE

SIGNS = 2*rt.WORDS-1


def conceal(info, contrast):
    """Only appointments, measured differences and transaction words."""
    C, _ = carrier.oriented(info)
    V = spread.unit(carrier.spatial(C)[0])
    _, rows = later.verified(info, dict(lo=contrast, hi=0.))
    choices = np.array([(t+1, e, b) for t, e, b in rows if t+1 <= 8])
    triples = np.array(list(combinations(range(len(choices)), 3)))
    send = spread.unit(abs(C)[choices[:, 1]]@V)
    small = np.linalg.svd(send[triples], compute_uv=False)[:, -1]
    pick = triples[np.argmax(small.round(8))]
    k, edges, truth = choices[pick].T
    mesh = reader.layout(info)
    code = sphere._codes(info).reshape(mesh.n, -1, 3)[mesh.pair[:, 0], :, mesh.slot[:, 0]].T.astype(int)
    base = (code//3 % 3-code//27)[:k.min()+36].copy()
    base[k-1, edges] -= truth
    base[k, edges] += truth
    remote = np.flatnonzero(~np.any(C[edges] != 0, axis=0))
    plan = dict(mesh=mesh, V=V, source=send[pick], k=k, edges=edges, remote=remote,
                receivers=np.array(info['faces'])[[0, 319]],
                window=slice(k.max()+16, k.min()+36), base=base,
                z=contrast[0]/np.sqrt(12))
    return plan, int(truth@[4, 2, 1])


def templates(plan):
    gain = plan['base']
    k, edges = plan['k'], plan['edges']
    for word in rt.WORDS:
        j = gain.copy()
        j[k-1, edges] += word
        j[k, edges] -= word
        rates, _ = rt.predict(plan['mesh'], plan['z'], j)
        yield rates[plan['window'], plan['remote']]


def analyse(plan, forecasts, measurements):
    """One analyser per report, independent of all three hidden signs."""
    b = spread.unit(forecasts.mean(axis=0))
    signal = np.einsum('i,itjc->tjc', SIGNS.sum(axis=1)/8, forecasts)
    d = signal-spread.dot(signal, b)[..., None]*b
    if np.min(np.linalg.norm(d, axis=-1)) <= 1.e-10:
        raise ArithmeticError('indeterminate analyser')
    axis = spread.unit(d)
    directions = plan['V'][plan['remote']]
    directions = directions-directions.mean(axis=0)
    reading = spread.dot(measurements, axis)
    contributions = reading.sum(axis=0)
    moment = contributions@directions
    score = SIGNS@plan['source']@moment
    noise = 3*len(reading)*directions.T@directions
    views = {}
    centres = spread.unit(plan['V'][plan['receivers']].sum(axis=1))
    first = (plan['V'][plan['remote']]@(centres[0]-centres[1])).round(10) >= 0
    for i, home in enumerate((0, 319)):
        local = np.isin(plan['remote'], plan['receivers'][i])
        for name, keep in [('local', local), ('half', first if i == 0 else ~first)]:
            vector = contributions[keep]@directions[keep]
            views[name+str(home)] = dict(corners=int(keep.sum()),
                                        score=(SIGNS@plan['source']@vector).tolist())
    return dict(moment=moment.tolist(), covariance=noise.tolist(), views=views,
                projections=(plan['source']@moment).tolist(), score=score.tolist())


def trial(key, receipts):
    info, tape, _ = rt.receive(key, receipts)
    plan, answer = conceal(info, tape['lo']-tape['hi'])
    forecasts = np.array(list(templates(plan)))
    times, contacts = plan['window'], plan['remote']
    data = analyse(plan, forecasts, tape['rate'][times, contacts])
    scores = np.array(data['score'])
    return dict(decisions=plan['k'].tolist(), contacts=plan['edges'].tolist(),
                from_write=int(times.start+1), through=int(times.stop), corners=len(contacts),
                sources=plan['source'].tolist(), **data, observed=answer,
                prediction=int(scores.argmax()), rank=int(np.sum(scores >= scores[answer]-1.e-8)))


def joint(rows, view=None):
    scores = np.zeros(1)
    for row in rows.values():
        value = np.array((row if view is None else row['views'][view])['score'])
        scores = (scores[:, None]+(value-value[row['observed']])).ravel()
    return int(np.sum(scores >= -1.e-8))


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    rows = {k: trial(k, r['receipts']) for k, r in book.items() if k.startswith('L2')}
    views = {name: joint(rows, name) for name in next(iter(rows.values()))['views']}
    return dict(histories=rows, tail=joint(rows), assignments=8**len(rows), views=views)


if __name__ == '__main__':
    result = report()
    (HERE/'sky_word.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['tail'], result['assignments'])
