"""Test a local comoving assignment of all copies of the same Loom corner."""
from collections import defaultdict
import json
from math import expm1, exp

import numpy as np

from . import surface, phase_optical as optical, phase_copies as copies
from .latency import packet
from .phase_records import HERE, group
from .phase_choice import SEEDS, allocate, summarize

MARGIN = 1.e-6
FLOOR = .25


def maps(d):
    info = packet(d.key)[0]
    for xyz in [surface.chart(info['faces']).xyz, surface.frame(info)['V'][:, :3]]:
        nodes = xyz/np.linalg.norm(xyz, axis=1)[:, None]
        view = nodes[info['faces']].sum(1)
        yield view/np.linalg.norm(view, axis=1)[:, None]


def guarantee(d):
    # For each seam, the source may be either home. The same far holder
    # must work with both sources and in either of the two angular maps.
    chords = []
    for view in maps(d):
        dist = np.linalg.norm(view[:, None]-view[None, :], axis=-1)
        chords.append(dist[d.mesh.pair].min(1))
    common = np.minimum(*chords)
    common[:, 0] = 0.
    owners, _ = copies.holders(d.mesh)
    sites = []
    for mask in owners:
        ids = np.flatnonzero(mask)
        # Symmetric holders can tie up to eigensolver rounding.
        values = common[:, ids]
        sites.append(ids[(values >= values.max(1)[:, None]-1.e-9).argmax(1)])
    sites = np.stack(sites, axis=1)
    chord = common[np.arange(len(common))[:, None], sites]
    allowed = (d.mesh.pair != 0).all(1)
    return sites, chord, float(chord[allowed].min()-MARGIN)


def responses(d):
    """Exact change of circulation when a single offered choice is reversed."""
    touch = copies.overlaps(d.mesh)
    odd = copies.eligible(d, 13)[1]
    event = defaultdict(list)
    for t in range(1, len(d.stock)-1):
        z, h = copies.safe(d.stock[t], touch)
        if not (len(z) and len(h)):
            continue
        ids = np.flatnonzero(odd[t] & (d.mesh.pair != 0).all(1))
        if not len(ids):
            continue
        words = np.tile(d.offers[t], (len(ids), 1))
        words[np.arange(len(ids)), ids] ^= True
        after, gains = allocate(d.mesh, d.stock[t], words)
        if not ((after.min(1) == 0) & (after.max(1) == 2)).all():
            raise ValueError('unsafe change')
        n = (gains-d.gains[t]) @ d.C
        for k, f in zip(*np.nonzero(n), strict=True):
            event[int(ids[k]), int(f)].append([t+1, int(n[k, f])])
    return event


def disjoint(d, sites, chords):
    # Use the widest available time span per edge and corner.
    options = []
    for (e, f), row in responses(d).items():
        if row[-1][0]-row[0][0] < 13 or chords[e, f] < FLOOR+MARGIN:
            continue
        i, j = d.mesh.pair[e]
        triple = [int(i), int(j), int(sites[e, f])]
        options.append(dict(homes=triple, edge=e, corner=f,
                            first=row[0], last=row[-1], chord=float(chords[e, f])))
    # A lower bound. No optimal packing claim.
    selected, used = [], set()
    for row in sorted(options, key=lambda x: (-x['last'][0], x['edge'], x['corner'])):
        if used.isdisjoint(row['homes']):
            used.update(row['homes'])
            selected.append(row)
    return dict(options=len(options), triples=selected)


def run():
    series = group(2)
    rates = optical.project(optical.combine([optical.products(d.key) for d in series]))
    outer = optical.outer(rates, alpha=.025)
    ceiling = outer[-1][-1]
    span = -expm1(-2*ceiling)
    out = dict(rates=outer, travel=span, guaranteed=FLOOR, repeated_radius=span/FLOOR,
               histories={}, tests={})
    for d in series:
        sites, chord, low = guarantee(d)
        if low <= 0:
            raise ValueError('no angular restriction')
        data = disjoint(d, sites, chord)
        # At the final label the emitting configuration could have expanded
        # for at most T further periods relative to the start of the first.
        data.update(first_bound=span/low, chord=low, end_bound=exp(ceiling*len(d.stock))*span/FLOOR)
        out['histories'][d.key] = data
    for seed in SEEDS:
        for repeat in [False, True]:
            rows = [r for d in series for r in copies.run(d, seed, repeat, omit=0)[0]]
            name = ('repeated' if repeat else 'all') + f'-{seed}'
            out['tests'][name] = dict(intervals=len(rows), summary=summarize(rows))
    return out


if __name__ == '__main__':
    doc = run()
    (HERE/'phase_radius.json').write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n')
    print(doc['rates'], doc['travel'], doc['repeated_radius'])
    for key, r in doc['histories'].items():
        print(key, r['chord'], r['first_bound'], r['options'], len(r['triples']), r['end_bound'])
    for name, item in doc['tests'].items():
        print(name, item['intervals'], [v['log_e'] for v in item['summary'].values()])
