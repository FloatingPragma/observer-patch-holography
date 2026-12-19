"""Can one observer clock explain the moving signs and the electric interval?"""
import argparse
import json
from pathlib import Path

from flint import acb, arb, ctx
import numpy as np

from ..chime import sphere
from ..unison import observer
from ..unison_loom import balance, optical_budget as budget, reader
from ..unison_loom import law as loom
from ..unison_loom import local_rate_rank as proof
from . import clock, two_turns as turns, trial_booking as booking

LIMIT = float(np.log(1600))
ROOTS = {'spindle':clock.HERE, 'loom':loom.HERE}


def read(base, key, row):
    path = base/'records'/key
    if {f:booking.digest(path/f) for f in booking.FILES} != row['files']:
        raise ValueError('archive digest')
    log = json.loads((path/'home.json').read_bytes())
    with np.load(path/'versions.npz') as f, np.load(path/'pass.npz') as g:
        book, tape = dict(f), dict(g)
    a, b = [observer.delivered(log, tape, book, h, corner_bundle=True) for h in (0, 319)]
    if ([a[3], b[3]] != row['receipts'] or a[0] != b[0] or 'seed' in a[0]
            or a[0]['passes'] != row['writes'] or not np.array_equal(a[2], b[2])
            or set(a[0]['final_loads']) >= {0, 2}):
        raise ValueError('wrong settlement or receiver')
    for col in a[1]:
        np.testing.assert_array_equal(a[1][col], b[1][col])
    return a[0], a[1], a[2]


def routes(info, m, d, mask):
    """For every sign record incoming origin, receiving wait, stock and crossings."""
    code = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    reset = np.zeros(m.n, int)
    result = []
    for t, ask in enumerate(mask):
        at = np.arange(m.n)
        count = np.zeros(m.n, int)
        for edges in m.visits:
            i, j = m.pair[edges].T
            f = code[i, t, m.slot[edges, 0]]
            active = (abs(f//27 - f//9 % 3) == 1) & (f//3 % 3 != f//27)
            i, j = i[active], j[active]
            if not ask[i].all() or not ask[j].all():
                raise ValueError('unobserved crossing')
            count[at[i]] += 1
            count[at[j]] += 1
            at[i], at[j] = at[j], at[i]
        ends = np.flatnonzero(ask)
        src = at[ends]
        before = code[src, t, 0]//27-1
        after = code[ends, t, 2]//3 % 3-1
        if np.any((before != after) & (after != 0)):
            raise ValueError('changed retained charge')
        result.append(np.column_stack([src, ends, t+1-reset[src], t+1-reset[ends],
                                       before, after, count[src]]))
        reset[ends] = t+1
    origin, end, age, wait, before, after, steps = np.vstack(result).T
    if not (np.array_equal(age, d['age']) and np.array_equal(end, d['receiver'])
            and np.array_equal(steps == 0, d['stay'])):
        raise ValueError('hand order')
    return origin, np.column_stack([wait, after, steps])


def force(m, lo, hi):
    """Round lower magnitudes outwards on Spindle's own first comparisons."""
    with ctx.workprec(proof.BITS):
        H = {p:proof.support.generator(p) for p in set(m.port)}
        links = []
        for a, b, port in zip(lo, hi, m.port, strict=True):
            x = (arb(float(a))-arb(float(b)))/(2*arb(3).sqrt())
            h = H[port]
            links.append(proof.support.eye(5)+h*acb(0,x.sin())+(h*h)*(x.cos()-1))
        out = np.zeros(m.corners)
        for f, _, _, steps in proof.rings(m, links):
            u = proof.support.eye(5)
            for step in steps:
                u = step*u
            v = (2*sum(u[k, k] for k in range(3))-3*(u[3,3]+u[4,4])).imag/5
            low = np.nextafter(float(abs(v).lower()), 0.)
            if not 0 < low or not abs(v) > float(low):
                raise ArithmeticError('uncertain first force')
            out[f] = low if v > 0 else -low
    return out


def interval(info, m, tape, mask):
    """Only the firing mask, openings, transfers, closings and port layout enter."""
    if len(mask) < 3:
        return dict(declared=None, estimated=None)
    _, _, j, _, _, _, o, c, _, B = balance.observations(info, tape, mask.astype(int))
    B = B/balance.H
    z = force(m, tape['lo'][0], tape['hi'][0])
    total = j[:-1].cumsum(axis=0)
    v, w = budget.weights(B, z, total-c[:-1], 2)
    noise = budget.noise_limit(B, o, c)
    declared = budget.meter(v, w, total-o[1:])
    estimated = budget.meter(v, w, total-o[1:], noise['sd_ratio'])
    return dict(declared=declared['duration'], estimated=estimated['duration'],
                noise=noise, recorded=declared, scaled=estimated)


def design(info, tape, mask, spindle):
    """Withhold the signs. All fits return proposed probabilities only."""
    if mask.dtype != bool:
        raise TypeError('firing mask required')
    m = reader.layout(info)
    end = min(clock.STOP, len(mask))
    d = clock.design(info, tape['lo'][:end]-tape['hi'][:end], mask[:end].astype(int))
    origin, tags = routes(info, m, d, mask[:end])
    active = (d['receiver'] != origin) & (tags[:, 1] != 0)
    p = turns.nominal(d, spindle)
    choices = turns.arrival(d[active], tags[active], spindle)
    first = d['write'] == 1
    cycles = np.empty(first.sum(), dtype=[('origin', int), ('end', int), ('write', int), ('age', int)])
    cycles['origin'], cycles['end'] = origin[first], d['receiver'][first]
    cycles['write'], cycles['age'] = d['write'][first], d['age'][first]
    lengths = budget.cycle_lengths(cycles)
    limits = interval(info, m, tape, mask)
    opt = turns.optical(d[first], limits, lengths, spindle)
    return dict(analysis_writes=end, arrivals=active, age=d['age'], tags=tags, p=p, origins=origin,
                first=first, choices=choices, lengths=lengths, limits=limits, opt=opt)


def evaluate(plan, signs):
    end = plan['analysis_writes']
    plus = signs[:end][signs[:end] != 0] > 0
    a, f, p = plan['arrivals'], plan['first'], plan['p']
    charge = plan['tags'][:, 1] != 0
    result = {}
    for name, (q, cost) in plan['choices'].items():
        gain = turns.log_ratio(p[a], q, plus[a])
        result[name] = dict(used=int(np.sum(p[a] != q)), penalty=float(cost),
                            score=float(gain.sum()-cost-1.e-6),
                            sensitivity=float(np.sum(abs((p[a]-q)/(q*(1-q))))))
    optical = {}
    for key, subset in [('all', np.ones(f.sum(),bool)), ('retained', charge[f])]:
        optical[key] = {name:float(turns.log_ratio(p[f], q, plus[f])[subset].sum()-1.e-7)
                        for name, q in plan['opt'].items()}
    counts = dict(signs=len(plus), arrivals=int(a.sum()), delayed=int(np.sum(a & (plan['age']>1))),
                  first=int(f.sum()), retained=int((f & charge).sum()))
    return dict(counts=counts, arrival=result, optical=optical, limits=plan['limits'])


def pooled(rows):
    def total(items):
        return {k:sum(r[k] for r in items) for k in items[0]}
    return dict(counts=total([r['counts'] for r in rows]),
                arrival={k:total([r['arrival'][k] for r in rows]) for k in rows[0]['arrival']},
                optical={k:total([r['optical'][k] for r in rows]) for k in ('all', 'retained')})


def run(base, name, fresh):
    digest = booking.digest(base/'manifest.json')
    if not fresh and digest != booking.ARCHIVE[name]:
        raise ValueError('unrecognized archive')
    records = json.loads((base/'manifest.json').read_bytes())
    seeds = booking.SEEDS if fresh else (6093,7093,8093,9093)
    keys = [f'L2-{k}' for k in seeds]
    if sorted(k for k in records if k.startswith('L2-')) != sorted(keys):
        raise ValueError('incomplete panel')
    rows = {}
    for key in keys:
        info, tape, signs = read(base, key, records[key])
        plan = design(info, tape, signs != 0, name == 'spindle')
        rows[key] = evaluate(plan, signs)
        print(name, key, rows[key]['counts'], flush=True)
    return dict(manifest=digest, runs=rows, pooled=pooled(list(rows.values())))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('--fresh',type=Path)
    args = parser.parse_args()
    results = {}
    for name, base in ROOTS.items():
        root = args.fresh/name if args.fresh else base
        results[name] = run(root, name, args.fresh is not None)
        print(json.dumps(results[name]['pooled'], indent=2))
    for key, row in results['spindle']['runs'].items():
        control = results['loom']['runs'][key]
        if row['counts'] != control['counts'] or row['limits'] != control['limits']:
            raise ValueError('unmatched pair')
    args.output.write_text(json.dumps(results, indent=2, allow_nan=False)+'\n')
