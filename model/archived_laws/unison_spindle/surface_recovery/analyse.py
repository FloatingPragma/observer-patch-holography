"""Blinded reconstruction, then scoring with the disclosed meter keys."""

from collections import Counter

import numpy as np
from scipy.sparse import csr_matrix

from . import angles, collect, common, dials, support, surface, withheld


def panel(root, bank):
    tables, training = [], []
    for part in range(3):
        with np.load(root/f'{bank}-part{part}.npz') as raw:
            tables.append(dict(raw))
        with np.load(root/f'addresses-{bank}-part{part}.npz') as records:
            training.append(dict(records))
    with np.load(root/f'addresses-{bank}-part3.npz') as records:
        test = dict(records)
    products = {}
    for w in collect.WIDTHS:
        g, t, x, n = [sum(v[key+str(w)] for v in tables) for key in ('g', 't', 'x', 'n')]
        products[w] = (g, t, x, int(n), w)
    return products, {key: np.vstack([v[key] for v in training]) for key in training[0]}, test


def recover(products):
    widths = {}
    for w, rows in products.items():
        signs, excess, strength = support.operator(rows)
        counts = np.count_nonzero(signs, axis=0)
        widths[str(w)] = dict(blocks=rows[3], resolved=int((counts == 2).sum()),
                              terms=int(counts.sum()), min_excess=excess, min_score=strength)
    inferred, free = support.certify(products[4])
    for w in (2, 4):
        np.testing.assert_array_equal(inferred, support.operator(products[w])[0])
    graph = surface.Surface(inferred)
    return graph, dict(widths=widths, free=free, degrees=dict(Counter(graph.degree.tolist())),
                       edges=len(graph.contact), faces=len(graph.faces), euler=graph.euler)


def assign(graph, training):
    winding = withheld.triangles(graph)
    station = (csr_matrix(winding.astype(np.int8))@training['flux'].T).T
    where, orientation = withheld.correspondence(station, training['changes'])
    return winding[where]*orientation[:, None]


def forecast(graph, assignment, test):
    measured = (csr_matrix(assignment)@test['closes'].T).T
    charge = withheld.charge_test(measured, test['charge'], test['before'])
    force = withheld.force_test(test['measured'], test['same'], test['earlier'], graph)
    return dict(charges=charge, forces=force)


def compare(first, second):
    maps = first.maps(second)
    if not len(maps):
        raise ValueError('incompatible recovered surfaces')
    # Stabilizers from agreement with one arbitrary isomorphism.
    fixed = (maps == maps[0]).astype(int)
    one = fixed.sum(axis=0)
    two = (fixed.T@fixed)[np.triu_indices(len(one), 1)]
    return maps, dict(total=len(maps), after_one=dict(Counter(one.tolist())),
                      after_two=dict(Counter(two.tolist())))


def hand_test(root, bank, graph, assignment, further):
    charts, homes, patterns, pattern = dials.settings(graph, assignment)
    tables, counts, steps = [], [], []
    for part in range(4):
        with np.load(root/f'hands-{bank}-part{part}.npz') as raw:
            table, total, depth = dials.sums(assignment, patterns, dict(raw))
        tables.append(table)
        counts.append(total)
        steps.append(depth)
    train = sum(tables[:3])
    trial = {arm: angles.trial(train, tables[-1], index, homes, pattern)
             for index, arm in enumerate(('spindle', 'loom'))}
    test, total, depth = dials.sums(assignment, patterns, further)
    fresh = {arm: angles.trial(train, test, index, homes, pattern, new_sample=True)
             for index, arm in enumerate(('spindle', 'loom'))}
    return homes, dict(charts=len(charts), patterns=len(patterns), readings=counts,
                       longest_chain=steps, trials=trial,
                       further=dict(readings=total, longest_chain=depth, trials=fresh))


def relative(left, right):
    """Placements assign a template index to each station in a bank."""
    return np.unique([b.argsort()[a] for a in left for b in right], axis=0)


def bearings(studies, placements):
    limits, choices = {}, {}
    for arm in ('spindle', 'loom'):
        limits[arm] = {}
        for rule in ('retained', 'free_basis'):
            panels = [p[s['hands']['trials'][arm][rule]]
                      for p, s in zip(placements, studies, strict=True)]
            maps = relative(*panels)
            counts = [len(set(col)) for col in maps.T]
            limits[arm][rule] = dict(maps=len(maps), minimum_images=min(counts),
                                     resolving_homes=counts.count(len(maps)))
            choices[arm, rule] = maps
    return limits, choices


def audit(root, sources, studies, placements, maps, choices):
    """Open the keys once all retained sets are frozen. Do not select among ties."""
    corner, station = [], []
    for bank, (graph, assignment) in enumerate(sources):
        corners, ring, contacts, side, homes = collect.schedule(bank)
        with np.load(root/f'key-{bank}.npz') as key:
            incidence, loops = key['incidence'], key['loops']
        np.testing.assert_array_equal(graph.signs, loops[np.ix_(corners, contacts)]*np.outer(ring, side))
        np.testing.assert_array_equal(assignment, incidence[np.ix_(homes, contacts)]*side)
        hands = studies[bank]['hands']
        for sample in (hands, hands['further']):
            for arm in sample['trials'].values():
                if not np.any((placements[bank][arm['retained']] == homes).all(axis=1)):
                    raise ValueError('lost the true apparatus')
        corner.append(corners)
        station.append(homes)
    for labels, options in [(corner, maps), *((station, v) for v in choices.values())]:
        truth = labels[1].argsort()[labels[0]]
        if np.sum((options == truth).all(axis=1)) != 1:
            raise ValueError('lost the true correspondence')


def score(root, additional):
    settings, streams = common.read(additional)
    studies, graphs, placements = [], [], []
    for bank, receiver in enumerate((0, 319)):
        products, training, test = panel(root, bank)
        graph, result = recover(products)
        assignment = assign(graph, training)
        result['held'] = forecast(graph, assignment, test)
        del products, training, test
        homes, hands = hand_test(root, bank, graph, assignment, settings[bank])
        result.update(receiver=receiver, manifests=collect.manifests(bank), hands=hands)
        studies.append(result)
        graphs.append((graph, assignment))
        placements.append(homes)
    maps, matches = compare(graphs[0][0], graphs[1][0])
    limits, choices = bearings(studies, placements)
    # One alignment of the first surface and every alignment of the second
    # run over the entire set of relative maps.
    all_maps = relative(placements[0][:1], placements[1])
    if len(all_maps) != len(maps):
        raise ValueError('lost a station map')
    shared = common.check(streams, choices, all_maps)
    audit(root, graphs, studies, placements, maps, choices)
    return dict(banks=studies, alignments=matches, relative_homes=limits,
                common=shared, key_check=True)
