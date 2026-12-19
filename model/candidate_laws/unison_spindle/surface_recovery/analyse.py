"""Blinded reconstruction, then scoring with the disclosed meter keys."""

from collections import Counter

import numpy as np
from scipy.sparse import csr_matrix

from ...unison_loom import balance
from . import collect, observe, support, surface, withheld


def panel(root, bank):
    corners, ring, contacts, side, _ = observe.schedule(bank)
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
        anonymous_g = g[np.ix_(corners, corners)]*np.outer(ring, ring)
        anonymous_t = t[np.ix_(corners, contacts)]*np.outer(ring, side)
        products[w] = (anonymous_g, anonymous_t, x[contacts], int(n), w)
    return products, {key:np.vstack([v[key] for v in training]) for key in training[0]}, test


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
    force = withheld.force_test([(test['measured'], test['same'], test['earlier'])], graph)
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


def unblind(bank, graph, assignment, info):
    corners, ring, contacts, side, homes = observe.schedule(bank)
    incidence = balance.design(info)[0]
    loops = balance.loops(info, incidence).T
    np.testing.assert_array_equal(graph.signs, loops[np.ix_(corners, contacts)]*np.outer(ring, side))
    np.testing.assert_array_equal(assignment, incidence[np.ix_(homes, contacts)]*side)


def score(root, info):
    studies, graphs = [], []
    for bank in (0, 1):
        products, training, test = panel(root, bank)
        graph, result = recover(products)
        assignment = assign(graph, training)
        result['held'] = forecast(graph, assignment, test)
        studies.append(result)
        graphs.append((graph, assignment))
    maps, matches = compare(graphs[0][0], graphs[1][0])
    for bank, (graph, assignment) in enumerate(graphs):
        unblind(bank, graph, assignment, info)
    true_map = observe.schedule(1)[0].argsort()[observe.schedule(0)[0]]
    if np.sum((maps == true_map).all(axis=1)) != 1:
        raise ValueError('lost the true correspondence')
    return dict(banks=studies, alignments=matches)
