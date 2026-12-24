"""Fresh relay decisions in a measured round trip. See ANSWERS.md."""
from collections import Counter, defaultdict
from itertools import combinations
import json

import numpy as np

from . import balance, clock_fit as cf, load_signal, moment_map, moment_scale, return_clock
from .law import BOOKINGS, HERE
from . import return_meter, reader


def query(v, moves, pos, sender, relay, sign, A, C):
    """Re-evaluate affected contacts only. A and C are transmit indicators."""
    launch, arrival, reply, receive = moves[0], moves[pos-1], moves[pos], moves[-1]
    todo = {launch, arrival, reply, receive}
    change, next_visit = {}, {}
    previous = launch
    clean = True
    while todo:
        h = min(min(todo), min(next_visit.values(), default=receive))
        todo.discard(h)
        if previous//v.M < h//v.M and not v.continuing(previous//v.M, change):
            return 'stop', False
        i = h % v.M
        p, q = v.pair[i]
        u, w, x, y, win = v.raw[h]
        a, b = u+change.pop(p, 0), w+change.pop(q, 0)
        next_visit.pop(p, None)
        next_visit.pop(q, None)
        if h == receive:
            own, other = (a, b) if p == sender else (b, a)
            if own != 1:
                return 'sender changed', False
            if other != 1+sign*A*C:
                return 'other changed', False
            return 'reply', clean
        if reply < h < receive and sender in (p, q) and (a, b) != (u, w):
            clean = False
        if (h == launch and not A) or (h == reply and not C):
            win = 1-win
        left = (a+b+win)//2
        right = a+b-left
        if h == arrival:
            own, other, out = (a, b, left) if p == relay else (b, a, right)
            if (own, other, out) != (1, 1+sign*A, 1+sign*A):
                return 'missed relay', False
        if h == reply:
            own, other, out = (a, b, left) if p == relay else (b, a, right)
            if (own, other, out) != (1+sign*A, 1, 1+sign*A*(1-C)):
                return 'wrong reply', False
        for home, z in ((p, left-x), (q, right-y)):
            if z:
                change[home] = z
                next_visit[home] = v.next[h][home]
        previous = h
    raise ValueError('no return')


def scan(v):
    inverse = {e: i for i, e in enumerate(v.edge)}
    totals, rows = Counter(), []
    for r in v.scan()[1]:
        if not r['move_home']:
            continue
        moves = [(w-1)*v.M+inverse[e] for w, e in r['moves']]
        sender = r['sender']
        for pos in range(2, len(moves)-1):
            relay = r['path'][pos]
            if sender == relay:
                raise ValueError('intervening sender')
            for a, c in [(1,1), (1,0), (0,1), (0,0)]:
                status, clean = query(v, moves, pos, sender, relay, r['kind'], a, c)
                if status != 'reply':
                    break
                if a and not c and not clean:
                    status = 'earlier at sender'
                    break
            totals[status] += 1
            if status != 'reply':
                continue
            hits = [r['moves'][j] for j in (0, pos-1, pos, -1)]
            s, u, w, t = [h[0] for h in hits]
            rows.append(dict(sender=sender, relay=relay, kind=r['kind'],
                             moves=hits, steps=len(moves), visit=pos, span=t-s, wait=w-u))
    return dict(totals), rows

def ring(v):
    trips = []
    for r in v.scan()[1]:
        if r['launch'] not in [[3, 92], [13, 260]]:
            continue
        moves = [(w-1)*v.M+v.edge.index(e) for w, e in r['moves']]
        path = r['path']
        span = []
        for j, home in enumerate(path[:-1]):
            a, b = (moves[j-1], moves[j]) if j else (moves[0], moves[-1])
            def slot(h):
                return 3*(h//v.M)+v.slot[h%v.M][home]
            span.append(slot(b)-slot(a))
        # Independently run all contacts from the start of the first affected write.
        cases = []
        for case in range(32):
            start = moves[0]//v.M
            z = v.ends[start-1].copy()
            hits = []
            flip = {h for i,h in enumerate(moves[:-1]) if case & (1<<i)}
            for k in range(start*v.M, moves[-1]+1):
                p, q = v.pair[k%v.M]
                if k == moves[-1]:
                    pair = [z[path[-1]], z[path[-2]]]
                    break
                win = v.raw[k][-1] ^ (k in flip)
                total = z[p]+z[q]
                z[p] = (total+win)//2
                z[q] = total-z[p]
                if k in moves:
                    hits.append(int(z[path[moves.index(k)+1]] == 2))
                if k%v.M == v.M-1 and not (0 in z and 2 in z):
                    raise ValueError('stopped before the last contact')
            expected = [int(case%(2**i)==0) for i in range(1,6)]
            if hits != expected or pair != [1,1+expected[-1]]:
                raise ValueError('different gate function')
            cases.append(dict(toggle=case, crossings=hits, incoming=pair))
        trips.append(dict(path=path, moves=r['moves'], slots=span, cases=cases))
    u, v = trips
    if u['path'] != v['path'][::-1] or len(set(u['path'])) != 6:
        raise ValueError('different routes')
    gaps = []
    for (early, i), (late, j) in zip(u['moves'], reversed(v['moves']), strict=True):
        if i != j or late <= early:
            raise ValueError('mismatched contacts')
        gaps.append(late-early)
    return dict(trips=trips, gaps=gaps)

def repeats(rows):
    # Distinct nonoverlapping launches. Multiple visits by the same path
    # do not count as multiple trips. Retain the first visit per relay.
    groups = defaultdict(dict)
    for r in rows:
        groups[r['sender'], r['relay']].setdefault(tuple(r['moves'][0]), r)
    pairs = []
    for trips in groups.values():
        for a, b in combinations(trips.values(), 2):
            if a['moves'][-1][0] < b['moves'][0][0]:
                pairs.append((a, b))
    return pairs


def report(y, var, mask):
    if not mask.any():
        return None
    precision = 1/var[mask]
    mean = float(np.average(y[mask], weights=precision))
    sd = float(np.sqrt(3/precision.sum()))
    return dict(n=int(mask.sum()), mean=mean, sd=sd, call=int(np.sign(mean)*(abs(mean)>.5)))


def recognize(values, var, keep=None):
    if keep is None:
        keep = np.ones(len(var), bool)
    return [report(y, var, keep) for y in values.T]


def confusion(guess, truth, homes):
    table = np.zeros((3,3), int)
    for i in homes:
        table[truth[i]+1, guess[i]['call']+1] += 1
    return table.tolist()


def show(a, b, x, values, var, closes, truth, distance):
    p, q = a['sender'], a['relay']
    labels = np.arange(len(var))+1
    mask = np.ones(len(var), bool)
    for row in (a, b):
        # No closing or following opening from either trip.
        mask &= (labels < row['moves'][0][0]-1) | (labels > row['moves'][-1][0])
    reads = []
    for k in (p, q):
        # Retrospective replay of paired openings whose origin would be
        # available at A before its second launch on a forwarding interface.
        last = b['moves'][0][0]-1-int(distance[p, k])
        reads.append(dict(home=k, initial=int(truth[k]),
                          blind=report(values[:, k], var, mask),
                          singles=report(values[:, k], var, mask & (closes[:, k]==1)),
                          prefix=report(values[:, k], var, labels+1<=last)))
    m = b['moves'][0][0]-a['moves'][0][0]-1
    n = b['span']+1
    chord = float(np.linalg.norm(x[p]-x[q]))
    loose = n/(2*(m+n)*chord)
    steady = loose*(m/(m+n))**(m/n) if m else loose
    return dict(homes=reads, trips=[a,b], chord=chord, m=m, n=n,
                decreasing=loose, steady=steady)


def electric(key, rows, paths):
    _, _, _, j, o, c, z, B = load_signal.packet(key)
    masks = {k: np.zeros_like(j) for k in ['out', 'arrive', 'reply', 'return', 'ring']}
    for r in rows:
        # Use only route direction and kind for the prediction.
        a, q = r['sender'], r['relay']
        for name, (t, e), home, into in zip(
                ('out','arrive','reply','return'), r['moves'], (a,q,q,a),
                (-1,1,-1,1), strict=True):
            orientation = 1 if paths.pair[paths.edge.index(e)][0] == home else -1
            w = orientation*into*r['kind']
            if w != j[t-1, e]:
                raise ValueError('wrong direction')
            masks[name][t-1, e] = w
    if key == 'L2-6093':
        for trip in ring(paths)['trips']:
            for home, (t,e) in zip(trip['path'][:-1], trip['moves'], strict=True):
                masks['ring'][t-1,e] = -1 if paths.pair[paths.edge.index(e)][0] == home else 1
    y = c-o+balance.H*z@B.T
    return {k: return_meter.project(w, y, B).tolist() for k,w in masks.items()}


def hands(key, rows):
    stop = return_clock.STOP
    d = cf.observations(key, json.loads((HERE/'manifest.json').read_bytes()), stop=stop)
    sets = defaultdict(set)
    for r in rows:
        s, u, w, t = [a[0] for a in r['moves']]
        for role, h, first, last in [('sender',r['sender'],s,t), ('relay',r['relay'],u,w)]:
            if last > stop or first == last:
                continue
            idx = np.flatnonzero((d['origin']==h)&(d['write']>first)&(d['write']<=last))
            if not len(idx) or d['write'][idx[-1]] != last:
                raise ValueError('no matching last trigger')
            np.testing.assert_array_equal(d['age'][idx], np.diff(np.r_[first,d['write'][idx]]))
            sets[role].update(idx.tolist())
            sets['union'].update(idx.tolist())
            if (key == 'L2-6093' and r['relay'] == 30 and r['sender'] == 26
                    and s in (3,13)):
                sets['ring'].update(idx.tolist())
    return {k: d[sorted(v)] for k, v in sets.items()}


def hand_report(parts):
    theta = json.loads((HERE/'clock_fit.json').read_bytes())['calibration']['theta']
    report = {}
    for name in ['sender', 'relay', 'union', 'ring']:
        d = np.concatenate([p[name] for p in parts if name in p])
        if name == 'ring':
            report['signs'] = [dict(origin=int(r['origin']), write=int(r['write']),
                                    age=int(r['age']), end=int(r['end']), plus=bool(r['plus']),
                                    prob=float(cf.plus(r, theta*r['age']))) for r in d]
        report[name] = return_clock.measure(d, theta)
    return report


def placement(info, x, writes):
    """Feasible intervals for the contact records only, in periods with c=1."""
    mesh = reader.layout(info)
    stages = mesh.visits
    phase = np.empty(len(mesh.pair))
    for j, ids in enumerate(stages):
        phase[ids] = (j+.5)/len(stages)
    half = .25/len(stages)
    by_home = np.empty((len(x), 3))
    for end in (0,1):
        by_home[mesh.pair[:,end],mesh.slot[:,end]] = phase
    if (np.diff(by_home, axis=1) <= 2*half).any():
        raise ValueError('out of order')
    y = x.copy()
    y[0] = 0.
    chords = np.linalg.norm(y[mesh.pair[:,0]]-y[mesh.pair[:,1]], axis=1)
    out = {}
    for rate in (0., .001):
        start = writes-1+phase-half
        travel = (np.exp(-rate*start)*(-np.expm1(-2*half*rate))/rate
                  if rate else np.full(len(chords), 2*half))
        radius = float(np.min(travel/chords)/2)
        out[str(rate)] = dict(radius=radius, clearance=float(np.min(travel-radius*chords)))
    return dict(stages=len(stages), half=half, charts=out)


def one(key):
    from .inside_out import counts
    from .cutoff_paths import distances
    v = load_signal.Visits(key)
    totals, rows = scan(v)
    if (totals, rows) != scan(load_signal.Visits(key, True)):
        raise ValueError('different schedules')
    info, raw = moment_map.delivery(key)
    x = moment_map.bearings(info)
    meters = moment_map.meter(info, raw)
    data, var = moment_scale.paired(meters)
    values = data @ balance.design(info)[0].T
    guess = recognize(values, var)
    # Only now unmask the starting loads for grading and the single flags.
    truth = 1-raw[0,:,0].astype(int)//27
    closes = (raw[:,:,2]//3%3).astype(int)
    distance = distances(info['partners'])
    parents = np.column_stack((np.arange(v.n), info['partners']))
    delays = counts(parents, len(raw))
    if not np.array_equal(delays, np.where(distance <= len(raw), distance, -1)):
        raise ValueError('different header path')
    relays = sorted({r['relay'] for r in rows})
    pairs = repeats(rows)
    both = [show(a,b,x,values,var,closes,truth,distance) for a,b in pairs
            if truth[a['sender']]*truth[a['relay']]]
    summary = dict(totals=totals, launches=len({tuple(r['moves'][0]) for r in rows}),
                   relays=len(relays), repeat_pairs=len(pairs),
                   repeat_relays=sum(int(truth[a['relay']]!=0) for a,_ in pairs),
                   anchored=both, blind=confusion(guess, truth, range(v.n)),
                   blind_relays=confusion(guess, truth, relays),
                   chosen=rows, meters=electric(key,rows,v), placement=placement(info,x,v.T))
    if key == 'L2-6093':
        summary['ring'] = ring(v)
    return summary, hands(key, rows) if key.startswith('L2') else None


def collect():
    records, signage, levels = {}, [], {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        records[key], signs = one(key)
        if signs is not None:
            signage.append(signs)
    for l in ('L1', 'L2'):
        rr = [v for k,v in records.items() if k.startswith(l)]
        counts = sum((Counter(r['totals']) for r in rr), Counter())
        levels[l] = dict(totals=dict(counts), meters=return_meter.join([r['meters'] for r in rr]),
                         **{k: sum(r[k] for r in rr) for k in
                            ['launches', 'relays', 'repeat_pairs', 'repeat_relays']},
                         **{k: np.sum([r[k] for r in rr], axis=0).tolist()
                            for k in ['blind', 'blind_relays']})
    return dict(levels=levels, hands=hand_report(signage), records=records)


if __name__ == '__main__':
    text = json.dumps(collect(), separators=(',', ':'), allow_nan=False)
    print(text.replace('{"sender":', '\n{"sender":').replace('"L1-', '\n"L1-').replace('"L2-', '\n"L2-'))
