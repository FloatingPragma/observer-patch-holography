"""One sender, three local launches and three later distant decisions."""
from itertools import combinations, product
import json

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.special import logsumexp

from ..chime import ports, sphere
from ..unison_loom import balance, connection, later, reader
from . import spacing
from .clock import HERE

WORDS = np.array(list(product(range(2), repeat=3)))
END = 44


def receive(key, receipt):
    info, tape, signs, got = spacing.receive(HERE/'records'/key)
    if got != receipt:
        raise ValueError('unmatched deliveries')
    return info, tape, signs


def prepare(info, contrast):
    """Only settings, addresses and transactions. No detector answers."""
    m = reader.layout(info)
    D = balance.design(info)[0].astype(int)
    C = balance.loops(info, D).astype(int)
    ends = np.nonzero(C)[1].reshape(-1, 2)
    g = abs(C)
    dist = shortest_path((g.T@g) > 0, directed=False, unweighted=True).astype(int)
    code = sphere._codes(info).reshape(m.n, -1, 3)[m.pair[:, 0], :, m.slot[:, 0]].T.astype(int)
    J = code//3 % 3-code//27
    even = (code[0]//27+code[0]//9 % 3) % 2 == 0
    z = contrast[0]/np.sqrt(12)
    _, pairs = later.verified(info, dict(lo=contrast, hi=0.))
    targets = [(t+1, e) for t, e, _ in pairs if 8 <= t+1 <= 22]
    homes = np.flatnonzero(abs(D)@even == 3)
    group = np.array(list(combinations(targets, 3)), int)
    eligible = dict(emitters=len(homes), responders=len(targets), options=0)
    if not len(group) or len(J) < END:
        return eligible, None
    times, relays = group.transpose(2, 0, 1)
    separate = np.all(np.diff(np.sort(ends[relays].reshape(len(group), 6), axis=1), axis=1) > 0, axis=1)
    best = None
    for home in homes:
        source = np.flatnonzero(D[home])
        face = np.asarray(info['faces'][home])
        depth = dist[face].min(axis=0)
        ranges = depth[ends[relays]].min(axis=2)
        valid = np.flatnonzero(separate & (ranges.min(axis=1) >= 2))
        eligible['options'] += len(valid)
        for i in valid:
            room = np.minimum(times[i]-1, END-times[i]-1)
            value = np.log(abs(np.sin(z[source]))).sum()+np.log((room/ranges[i])**2).sum()
            rank = (round(float(value), 6), int(home), tuple(ranges[i]), tuple(times[i]),
                    tuple(abs(z[source]).round(2)), tuple(relays[i]))
            if best is None or rank > best[0]:
                best = rank, source, face, i
    if best is None:
        return eligible, None
    rank, source, face, ix = best
    k, edges = times[ix], relays[ix]
    a = int((z[source] > 0) @ np.array([4, 2, 1]))
    b = int((contrast[k-1, edges] > 0) @ np.array([4, 2, 1]))
    opening = z.copy()
    opening[source] = abs(z[source])
    base = J[:END].copy()
    base[k-1, edges] -= WORDS[b]
    base[k, edges] += WORDS[b]
    return eligible, dict(mesh=m, C=C, home=rank[1], face=face, source=source, k=k, edges=edges,
                          ends=ends[edges], outward=dist[face].min(axis=0)[ends[edges]],
                          inward=dist[ends[edges]].min(axis=1)[:, face], opening=opening,
                          base=base, sent=a, returned=b)


def inputs(plan, sent, reply):
    z = plan['opening'].copy()
    z[plan['source']] *= 2*WORDS[sent]-1
    k, e = plan['k'], plan['edges']
    J = plan['base'].copy()
    J[k-1, e] += WORDS[reply]
    J[k, e] -= WORDS[reply]
    return z, J


def predict(m, z, J, force=True):
    """Conditional prediction from one candidate opening and table of gains."""
    link = reader.pulses(ports.H[m.port], z)
    field = np.zeros_like(link)
    rate, close = [], []
    for j in J:
        signal, gradient = reader.loops_and_gradient(m, link)
        rate.append(signal)
        field += j[:, None, None]*reader.Y-(reader.H*gradient if force else 0.)
        close.append(connection.central(field))
        link = link @ reader.drift(field)
    return np.stack(rate), np.stack(close)


def local(plan, rate, close):
    return np.concatenate([rate[..., plan['face'], :].reshape(*rate.shape[:-2], 12),
                           close[..., plan['source']]], axis=-1)


def forecasts(p):
    """Freeze the opposite word, vary all eight possibilities for this leg."""
    a, b, m = p['sent'], p['returned'], p['mesh']
    outward, inward = [], []
    for i in range(8):
        z, j = inputs(p, i, b)
        rate, _ = predict(m, z, j[:max(p['k'])])
        outward.append(rate[:max(p['k']), p['ends']])
        rate_in, close_in = predict(m, *inputs(p, a, i))
        inward.append(local(p, rate_in, close_in))
    return np.array(outward), np.array(inward)


def score(y, means, actual):
    ll = -np.sum((means-y)**2, axis=tuple(range(1, means.ndim)))/6
    expected = np.sum((means-means[actual])**2, axis=tuple(range(1, means.ndim)))/6
    return dict(count=int(y.size), loss=float(-2*ll[actual]), rank=int(np.sum(ll >= ll[actual]-1.e-8)),
                guess=int(ll.argmax()), gain=float(ll[actual]-logsumexp(ll)+np.log(len(ll))),
                expected=float(expected.mean()), relative=(ll-ll[actual]).tolist())


def controls(p, out, back):
    a, b, m = p['sent'], p['returned'], p['mesh']
    e = p['ends']
    off, silent = [], []
    for i, j in [(a, b), (7-a, b), (a, 7-b)]:
        rate, close = predict(m, *inputs(p, i, j), force=False)
        off.append(rate[:, e])
        silent.append(local(p, rate, close))
    if not np.array_equal(off[0], off[1]) or not np.array_equal(silent[0], silent[2]):
        raise ValueError('signal without loop coupling')
    early = np.arange(out.shape[1])[:, None, None] < p['outward']
    if np.any(np.ptp(out[:, early], axis=0)):
        raise ValueError('early outward dependence')
    at_front = []
    for r, k in enumerate(p['k']):
        first = int(k+min(p['inward'][r]))
        diff = back[np.arange(8) ^ (4 >> r)]-back
        if np.any(diff[:, :first]):
            raise ValueError('early returning dependence')
        at_front.append(float(np.max(abs(diff[:, first]))))
    return at_front


def evaluate(p, tape):
    a, b = p['sent'], p['returned']
    out, back = forecasts(p)
    front = controls(p, out, back)
    readings = tape['rate'][:out.shape[1], p['ends']]
    y = local(p, tape['rate'][:END], tape['close'][:END])
    use = np.arange(1, out.shape[1]+1)[:, None] < p['k']
    targets = []
    for r, k in enumerate(p['k']):
        pair = [b, b ^ (4 >> r)]
        start = int(k+min(p['inward'][r]))
        targets.append(dict(witness=int(p['mesh'].pair[p['edges'][r], 0]), edge=int(p['edges'][r]),
                            loops=p['ends'][r].tolist(), decision=int(k), earliest=start+1,
                            first_gap=front[r],
                            sent=score(readings[:k-1, r], out[:, :k-1, r], a),
                            reply=score(y, back[pair], 0), onset=score(y[start], back[pair, start], 0)))
    return dict(home=p['home'], contacts=p['source'].tolist(), corners=p['face'].tolist(),
                targets=targets, sent=a, returned=b,
                outward=score(readings[use], out[:, use], a), inward=score(y, back, b),
                earlier={str(j): score(y[:j], back[:, :j], b) for j in (16, 24, 32, 40)})


def pool(rows):
    scores = np.zeros(1)
    for row in rows:
        scores = (scores[:, None]+row['relative']).ravel()
    return dict(count=sum(v['count'] for v in rows), chi2=sum(v['loss'] for v in rows),
                gain=sum(v['gain'] for v in rows), correct=sum(v['rank'] == 1 for v in rows),
                tail=int(np.sum(scores >= -1.e-8)), assignments=len(scores))


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    histories, design = {}, {}
    for key, v in book.items():
        info, tape, _ = receive(key, v['receipts'])
        design[key], p = prepare(info, tape['lo']-tape['hi'])
        if p:
            histories[key] = evaluate(p, tape)
    rows = list(histories.values())
    return dict(eligibility=design, histories=histories,
                outward=pool([r['outward'] for r in rows]), inward=pool([r['inward'] for r in rows]),
                earlier={j: pool([v['earlier'][j] for v in rows]) for j in rows[0]['earlier']})


if __name__ == '__main__':
    result = report()
    (HERE/'round_trip.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['outward'], result['inward'], result['earlier'])
