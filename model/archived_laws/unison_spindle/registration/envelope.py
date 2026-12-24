"""Answer-free receiver designs. Only the scorer accepts binary outcomes."""
from collections import defaultdict
from hashlib import sha256
import json

from flint import arb, ctx
import numpy as np

from . import envelope_support as ball, predict, receiver

FIELDS = ('write', 'receiver', 'age', 'poly', 'high')
CONFIG = dict(bits=ball.BITS, width=ball.WIDTH, splits=ball.BUDGET,
              steps=48, grid=128, stop=1.e-12, zero=1.e-9, rcond=1.e-10)
NAMES = ('wait', 'apparatus', 'report', 'home', 'reverse')


def encode(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False, separators=(',', ':')).encode()


def digest(obj):
    return sha256(encode(obj)).hexdigest()


def fingerprint(*arrays):
    h = sha256()
    for a in arrays:
        if not np.isfinite(a).all():
            raise ValueError('nonfinite array')
        h.update(encode([a.dtype.str, a.shape]))
        h.update(a.tobytes())
    return h.hexdigest()


def settings(d):
    # A field view can retain hidden bytes from the answers. Allocate a packed copy.
    out = np.empty(len(d), [(k, d.dtype[k]) for k in FIELDS])
    for key in FIELDS:
        out[key] = d[key]
    return out


def partitions(d, tags):
    if d.dtype.names != FIELDS or tags.shape != (len(d), 3) or tags.dtype.kind != 'i':
        raise ValueError('settings only')
    wait, charge, moves = tags.T
    if (not np.isin(charge, [-1, 1]).all() or min(moves) < 1 or min(wait) < 1
            or min(d['age']) < 1 or min(d['write']) < 1 or max(d['write']) > 48):
        raise ValueError('ineligible appointment')
    controls = [charge, moves, d['receiver'] % 2]
    return dict(wait=[wait], apparatus=[wait, *controls],
                report=[wait, *controls, d['write']], home=[wait, d['receiver']],
                reverse=[d['age'], *controls])


def fit(a, c, base, target, angles, counts):
    """Frank-Wolfe with a finite search dictionary and analytic high phase.

    The dictionary only proposes atoms. All final bounds use the continuous
    oracle. A common forecast count adds a feasible corrective atom.
    """
    x, y = angles
    grid = np.append(np.arange(CONFIG['grid'])*(2*np.pi/CONFIG['grid']), x)
    t = a@np.exp(-1j*np.outer(np.arange(a.shape[1]), grid))
    diag = abs(t)**2+abs(c[:, None])**2
    cross = t.conj()*c[:, None]
    q = base.copy()
    steps = []
    common = np.all(counts == counts[0])
    for _ in range(CONFIG['steps']):
        r = target-q
        if np.linalg.norm(r) <= CONFIG['stop']:
            break
        v = r@cross
        j = int(np.argmax(r@diag+2*abs(v)))
        z = float(np.angle(v[j])) if v[j] else 0.
        atom = abs(t[:, j]+c*np.exp(-1j*z))**2
        delta = atom-q
        den = delta@delta
        step = float(min(1., (r@delta)/den)) if den else 0.
        if step <= 0.:
            break
        q += step*delta
        steps.append([float(grid[j]), z, step])
        if common:
            break
    if common:
        z = float(y*counts[0])
        atom = abs(t[:, -1]+c*np.exp(-1j*z))**2
        if np.linalg.norm(target-atom) < np.linalg.norm(target-q):
            q = atom
            steps = [[float(x), z, 1.]]
    return target-q, steps


def design(d, tags, name, angles):
    keys = partitions(d, tags)[name]
    with ctx.workprec(ball.BITS):
        return compare(d, tags, name, angles, keys)


def compare(d, tags, name, angles, keys):
    wait = tags[:, 0] if name == 'reverse' else None
    target = predict.predict(d, angles, wait)
    counts = d['age'] if wait is None else wait
    base = np.sum(abs(d['poly'])**2, axis=1)+abs(d['high'])**2
    groups = defaultdict(list)
    for i, key in enumerate(zip(*keys, strict=True)):
        groups[tuple(map(int, key))].append(i)
    old, leakage, ng = receiver.contrast(d, keys, target-base)
    fw = np.empty_like(old)
    details = []
    for key, ids in groups.items():
        sub = d[ids]
        degree = int(sub['age'].max())
        a = sub['poly'][:, :degree+1]
        z = receiver.products(sub)
        X = np.column_stack((z.real, z.imag))
        rank = int(np.linalg.lstsq(X, target[ids]-base[ids], rcond=CONFIG['rcond'])[2])
        fw[ids], steps = fit(a, sub['high'], base[ids], target[ids], angles, counts[ids])
        details.append(dict(key=key, size=len(ids), rank=rank, nullity=len(ids)-rank,
                            degree=degree, steps=steps))
    lengths = [ball.norm(v) for v in (old, fw)]
    active = [s > arb(CONFIG['zero']) for s in lengths]
    scales = [s if ok else arb(1) for s, ok in zip(lengths, active, strict=True)]
    totals = [[arb(0), arb(0)] for _ in scales]
    distance = arb(0)
    for ids, row in zip(groups.values(), details, strict=True):
        sub = d[ids]
        data = ball.rows(sub['poly'][:, :row['degree']+1], sub['high'])
        for k, (label, weights) in enumerate([('old', old), ('fw', fw)]):
            w = weights[ids]
            length = scales[k]
            lo, hi, cells = ball.enclose(data, w, ball.WIDTH*float(length)/ng)
            if k:
                sq, row['dual_upper'] = ball.diagnostic(data, target[ids], w, row['steps'], hi)
                distance += sq
                row['distance_upper'] = ball.up(sq.upper().sqrt())
            if not active[k]:
                lo = hi = 0.
            totals[k][0] += lo
            totals[k][1] += hi
            dot = ball.dot(w, target[ids]) if active[k] else arb(0)
            row[label] = dict(cells=cells, vanished=bool(np.linalg.norm(w) <= CONFIG['zero']),
                              support=[ball.down(arb(lo)/length), ball.up(arb(hi)/length)],
                              margin=[ball.down((dot-hi)/length), ball.up((dot-lo)/length)])
    receipt = dict(groups=ng, forecast=fingerprint(target), details=digest(details),
                   singletons=sum(v['size'] == 1 for v in details),
                   full_rank=sum(v['nullity'] == 0 for v in details),
                   nullity=sum(v['nullity'] for v in details),
                   linear_expected=float(old@(target-base))-leakage,
                   distance_upper=ball.up(distance.upper().sqrt()),
                   max_dual=max(r['dual_upper'] for r in details))
    for k, (label, w) in enumerate([('old', old), ('fw', fw)]):
        lo, hi = totals[k]
        length = scales[k]
        dot = ball.dot(w, target) if active[k] else arb(0)
        widest = max(details, key=lambda v: np.ptp(v[label]['support']))
        receipt[label] = dict(direction=fingerprint(w), norm=ball.bounds(lengths[k]),
                              active=active[k], raw=[ball.down(lo), ball.up(hi)],
                              support=[ball.down(lo/length), ball.up(hi/length)],
                              width=ball.up((hi-lo)/length),
                              widest=[widest['key'], float(np.ptp(widest[label]['support']))],
                              vanished=sum(v[label]['vanished'] for v in details),
                              margin=[ball.down((dot-hi)/length), ball.up((dot-lo)/length)])
    pick = 'fw' if receipt['fw']['margin'][0] > receipt['old']['margin'][0] else 'old'
    receipt['choice'] = pick
    receipt['distance_lower'] = max(0., receipt[pick]['margin'][0])
    if receipt['distance_lower'] > receipt['distance_upper']:
        raise ArithmeticError('inconsistent hull bounds')
    return receipt, details, (old, fw)


def proceed(designs):
    return any(r['fw']['margin'][0] > 2.146 and
               r['fw']['margin'][0]-r['old']['margin'][1] >= .10
               for law in designs.values() for k, r in law.items() if k in ('report', 'home'))
