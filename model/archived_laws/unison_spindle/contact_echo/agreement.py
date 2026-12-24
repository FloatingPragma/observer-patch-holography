"""Match independently noisy loop measurements and check the correspondence electrically."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching
from scipy.spatial.distance import cdist
from scipy.stats import chi2

from . import crossed, front, identify


def generate(root, ldc, workers):
    jobs = [(f'fresh-{j}', 'front-'+front.ARMS[j % 4], str(j)) for j in range(64, 128)]
    front.run_jobs(root, ldc, workers, jobs)


def possible(edges):
    """Keep exactly the edges that participate in some perfect matching."""
    if edges.dtype != bool or edges.ndim != 2 or edges.shape[0] != edges.shape[1]:
        raise ValueError('need a square boolean matrix')
    match = maximum_bipartite_matching(csr_matrix(edges), perm_type='column')
    if np.any(match < 0):
        return np.zeros_like(edges)
    # Direct i to j if i can take j's assigned column. An exchange
    # requires a cycle through that arc. The converse rotates the cycle.
    _, part = connected_components(csr_matrix(edges[:, match]), connection='strong')
    result = np.zeros_like(edges)
    result[:, match] = edges[:, match] & (part[:, None] == part[None, :])
    return result


def compare(first, second):
    """Two anonymous banks. No contact grouping or other measurements."""
    if (first.ndim != 3 or first.shape != second.shape or first.shape[::2] != (162, 4)
            or not np.isfinite(first).all() or not np.isfinite(second).all()):
        raise ValueError('wrong anonymous observations')
    df = first.shape[1]*4
    x = first.reshape(162, df)
    y = second.reshape(162, df)
    score = cdist(x, y, metric='sqeuclidean')/1.5
    within = score < chi2.isf(.01/162, df)
    return score, within, possible(within)


def grouping(incidence, corner_map):
    """Relabel the members of anonymous sets. Reject ambiguous addresses."""
    first, second = incidence
    if len(first) != len(second) or first.shape[1] != second.shape[1]:
        raise ValueError('unequal surveys')
    book = {tuple(sorted(v)):i for i, v in enumerate(second)}
    assigned = [book.get(tuple(sorted(corner_map[v])), -1) for v in first]
    if len(set(assigned)) != len(first) or -1 in assigned:
        raise ValueError('incompatible incidence')
    return np.array(assigned)


def residual(delta):
    value = float(np.sum(delta**2)/1.5)
    tail = 2*min(chi2.cdf(value, delta.size), chi2.sf(value, delta.size))
    return dict(chi2=value, df=delta.size, passes=bool(tail >= .001))


def check_electric(base, order, match, first, second):
    """Check grouped contact and home identifications, then unseal the electric reports."""
    c, _, _, info, _ = base
    ends = np.empty((480, 2), int)
    ends[c.index] = front.corners(info, c)
    incident = np.array([c.index[np.where((c.ends == i).any(axis=0))[0]] for i in range(320)])
    rng = np.random.default_rng(413712)
    contacts = [rng.permutation(480) for _ in range(2)]
    homes = [rng.permutation(320) for _ in range(2)]
    pairs = [p.argsort()[ends[e]] for p, e in zip(order, contacts, strict=True)]
    wire = grouping(pairs, match)
    triples = [e.argsort()[incident[h]] for e, h in zip(contacts, homes, strict=True)]
    home = grouping(triples, wire)
    left = front.contrast(first.mean(axis=0))[:, contacts[0]]
    right = front.contrast(second.mean(axis=0))[:, contacts[1]]
    return dict(electric=residual(left-right[:, wire]),
                shifted=residual(left-np.roll(right, 1, axis=1)[:, wire]),
                contacts=int((contacts[1][wire] == contacts[0]).sum()),
                homes=int((homes[1][home] == homes[0]).sum()))


def audit(root, earlier):
    sources = [identify.manifests(earlier, 0), identify.manifests(root, 64)]
    ref = json.loads((crossed.HERE/'front.json').read_bytes())
    if sources[0] != ref['manifests_sha256']:
        raise ValueError('different earlier panel')
    _, electric_a, a = identify.bank(earlier, earlier, 0)
    _, electric_b, b = identify.bank(root, earlier, 64)
    rng = np.random.default_rng(391940)
    order = [rng.permutation(162) for _ in range(2)]
    left = front.contrast(a.mean(axis=0)).swapaxes(0, 1)[order[0]]
    answers = dict(key=crossed.KEY, receivers=[0, 319], banks_sha256=sources)
    for stop, rotated in ((6, False), (46, False), (91, True), (91, False)):
        data = np.roll(b, 1, axis=1) if rotated else b
        right = front.contrast(data.mean(axis=0)).swapaxes(0, 1)[order[1]]
        score, raw, valid = compare(left[:, :stop], right[:, :stop])
        size = valid.sum(axis=1)
        truth = order[0][:, None] == order[1]
        nearest = score == score.min(axis=1, keepdims=True)
        unique = nearest.sum(axis=1) == 1
        answers['rotated' if rotated else str(stop)] = dict(
            nearest=int((nearest[unique] & truth[unique]).sum()), ties=int((~unique).sum()),
            edges=int(raw.sum()), correct=int((raw & truth).sum()), supported=int(valid.sum()),
            forced=int((size == 1).sum()), largest=int(size.max()))
        if stop == 91 and not rotated and np.all(size == 1):
            answers['independent'] = check_electric(front.read(earlier/'ref'), order,
                                                     valid.argmax(axis=1), electric_a, electric_b)
    return answers


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('earlier', type=Path)
    parser.add_argument('--generate', type=Path, metavar='LDC')
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    if args.generate:
        generate(args.root, args.generate, args.workers)
    body = json.dumps(audit(args.root, args.earlier), indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
