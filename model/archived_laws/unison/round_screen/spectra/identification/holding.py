"""What can travel with a solitary transfer on the Arc settlements?"""
from collections import defaultdict
from pathlib import Path

import numpy as np

from .....chime import sphere
from .... import versions
from . import archive, inventory

FIELDS = [('write', int), ('home', int), ('age', int), ('load', int), ('plus', bool)]


def intervals(log, signs):
    """Home order, from preparation or the preceding trigger. Retain the first read."""
    n, t = len(log['faces']), log['passes']
    codes = sphere._codes(log).reshape(n, t, 3)
    if signs.shape != (t, n) or not np.array_equal(abs(signs.T), versions.changes(codes)):
        raise ValueError('inconsistent triggers')
    home, at = np.nonzero(signs.T)
    rows = np.empty(len(home), FIELDS)
    rows['home'], rows['write'] = home, at+1
    rows['age'] = at+1
    same = home[1:] == home[:-1]
    index = np.flatnonzero(same)+1
    rows['age'][index] -= at[index-1]+1
    rows['load'] = codes[home, at, 0]//27
    rows['plus'] = signs[at, home] > 0
    return rows, codes[home, at]


def exchanges(log, rows, word):
    """Match both ends of a swap. Neither end may change in another slot."""
    mask = word//27 != word//3 % 3
    one = mask.sum(axis=1) == 1
    slot = mask.argmax(axis=1)
    here = rows['home']
    peer = np.asarray(log['partners'])[here, slot]
    size = len(log['faces'])
    key = rows['write']*size + here
    target = rows['write']*size + peer
    order = np.argsort(key)
    back = order[np.searchsorted(key[order], target).clip(max=len(key)-1)]
    if not np.array_equal(key[back], target):
        raise ValueError('missing other end')
    x = word[np.arange(len(rows)), slot]
    send = one & one[back] & (x//27 != 1) & (x//9%3 == 1)
    a = np.flatnonzero(send)
    b = back[a]
    if (not np.array_equal(back[b], a) or not np.all(x[a]//3%3 == 1)
            or not np.array_equal(rows['load'][a], x[b]//3%3)
            or not np.all(rows['load'][b] == 1)):
        raise ValueError('not an isolated exchange')
    return a, b


def target(rows):
    return (rows['age'] + 3*(rows['home']%2))%12


def two_hops(rows, word, a, b):
    """Previous incoming swap must end at this departure home one write earlier."""
    incoming = np.full(len(rows), -1, int)
    incoming[b] = a
    prior = incoming[a-1]
    keep = ((rows['age'][a] == 1) & (rows['write'][a] > 1) & (prior >= 0)
            & (rows['write'][b] > rows['age'][b]))
    c, a, b = prior[keep], a[keep], b[keep]
    keep = rows['home'][c] != rows['home'][b]
    c, a, b = c[keep], a[keep], b[keep]
    if (np.any(rows['home'][a-1] != rows['home'][a])
            or np.any(rows['write'][c]+1 != rows['write'][a])
            or np.any(rows['load'][c] != rows['load'][a])):
        raise ValueError('broken return')
    # Six contact words on each transfer. Keep both origins' elapsed counts.
    key = np.column_stack((rows['home'][c], rows['home'][a], rows['home'][b],
                           rows['load'][a], rows['age'][c], rows['age'][a],
                           word[c], word[a-1], word[a], word[b]))
    return b, key


def pairs(rows, dest, key):
    """First occurrence with first opposite, then second with second. Ignore actual signs."""
    groups = defaultdict(lambda: ([], []))
    for i, tags, angle in zip(dest, key, target(rows[dest]), strict=True):
        if angle in (0, 6):
            groups[tuple(tags)][angle//6].append(i)
    return np.array([(i, j) for p, q in groups.values() for i, j in zip(p, q)],
                    dtype=int).reshape(-1, 2)


def compare(rows, dest, key):
    matches = pairs(rows, dest, key)
    signs = rows['plus'][matches]
    hits = signs[:, 0] & ~signs[:, 1]
    if len(np.unique(matches)) != 2*len(hits):
        raise ValueError('reused a sign')
    result = dict(eligible=len(dest), pairs=len(matches), hits=int(hits.sum()))
    if len(matches):
        i, j = matches[0]
        record = key[np.flatnonzero(dest == i)[0]]
        result['example'] = dict(key=record.tolist(), writes=rows['write'][[i,j]].tolist(),
                                 ages=rows['age'][[i,j]].tolist(), plus=signs[0].tolist())
    return result


def group(log, hands):
    rows, word = intervals(log, hands)
    a, b = exchanges(log, rows, word)
    key = np.column_stack((rows['home'][a], rows['home'][b], rows['load'][a],
                           rows['age'][a], word[a], word[b]))
    dest, path = two_hops(rows, word, a, b)
    runs = dict(one=compare(rows, b, key))
    for name, load in [('vacancy', 0), ('double', 2)]:
        keep = path[:, 3] == load
        runs[name] = compare(rows, dest[keep], path[keep])
    # Histograms for the waiting-rate comparison. The four columns are
    # positive even, positive odd, negative even, negative odd.
    code = 4*(rows['age']-1) + rows['home']%2 + 2*(~rows['plus'])
    counts = np.stack([np.bincount(code[rows['load'] == q], minlength=4*len(hands))
                       for q in range(3)]).reshape(3, len(hands), 4)
    return runs, counts


def audit_twin(root, key, signs):
    """Archive check only. No pulse sign enters the measurements."""
    pulse = archive.manifest(root, archive.index(root, archive.PULSE, archive.RELEASE)[key])
    path = root/key/'versions.npz'
    if archive.digest(path) != pulse['files']['versions.npz']:
        raise ValueError('changed pulse copy')
    with np.load(path, allow_pickle=False) as book:
        if not np.array_equal(signs, book['hand'][:len(signs)]):
            raise ValueError('different active signs')


def read(root):
    root = Path(root)
    cases, levels = {}, defaultdict(list)
    for level, seed in archive.RUNS:
        log, signs, source = inventory.delivered(root, level, seed)
        key = source['run']
        audit_twin(root, key, signs)
        runs, counts = group(log, signs)
        levels[level].append(counts)
        cases[key] = dict(source=source, signs=int(counts.sum()), **runs)
    hist = {}
    for level, data in levels.items():
        t = max(x.shape[1] for x in data)
        hist[level] = sum(np.pad(x, ((0,0), (0,t-x.shape[1]), (0,0))) for x in data)
    return cases, hist
