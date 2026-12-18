"""Give both reports the whole area of their recording triangles."""
import json
from math import log

import numpy as np

from . import spacing
from .clock import HERE


def gaps(info):
    """Squared separation in centre-spacing units, rounded down to quarters."""
    f = np.array(info['faces'])
    edges = np.unique(np.sort(np.vstack([f[:, [i, i-1]] for i in range(3)]), axis=1), axis=0)
    labels, _ = spacing.geometry._labels(f, edges, 2**info['level'])
    v = labels[f]
    _, parent = np.unique(v.sum(1) > 0, axis=0, return_inverse=True)
    parent = parent.ravel()
    sep = np.zeros((len(f), len(f)), int)
    for patch in np.unique(parent):
        keep = np.flatnonzero(parent == patch)
        x = v[keep][:, :, v[keep[0]].sum(0) > 0]
        # All projection directions through pairs of distinct vertices.
        pts = np.unique(x.reshape(-1, 3), axis=0)
        a, b = np.triu_indices(len(pts), k=1)
        axes = np.vstack([pts[a]-pts[b], 3*np.eye(3, dtype=int)-1])
        projection = x @ axes.T
        delta = np.maximum(0, projection.min(1)[:, None]-projection.max(1)[None])
        lower = (6*delta**2//(axes*axes).sum(1)).max(2)
        sep[np.ix_(keep, keep)] = np.maximum(lower, lower.T)
    return sep


def replay(mesh, start, bits):
    loads = np.tile(start, (len(bits), 1))
    codes = np.empty((*loads.shape, 3), dtype=np.uint8)
    for ids in mesh.visits:
        i, j = mesh.pair[ids].T
        a, b = loads[:, i], loads[:, j]
        t = a+b
        x = t//2+(t % 2)*bits[:, ids]
        y = t-x
        codes[:, i, mesh.slot[ids, 0]] = 27*a+9*b+3*x+y
        codes[:, j, mesh.slot[ids, 1]] = 27*b+9*a+3*y+x
        loads[:, i], loads[:, j] = x, y
    return codes


def choose(mesh, sep, start, bits):
    # All selector inputs are previous loads, layout, and current comparison bits.
    base = replay(mesh, start, bits[None])[0]
    word = base[mesh.pair[:, 0], mesh.slot[:, 0]]
    edges = np.flatnonzero((word//27+word//9 % 3) % 2)
    if not len(edges):
        return
    variants = np.tile(bits, (len(edges), 1))
    variants[np.arange(len(edges)), edges] ^= True
    other = replay(mesh, start, variants)
    best = None
    for edge, alternative, mask in zip(edges, other, (base != other).any(axis=2)):
        homes = np.flatnonzero(mask)
        squared = sep[np.ix_(homes, homes)]
        p, q = np.unravel_index(squared.argmax(), squared.shape)
        value = int(squared[p, q])
        if value < 12 or (best is not None and best[0] >= value):
            continue
        i, j = int(homes[p]), int(homes[q])
        pair = [base[[i, j]].tolist(), alternative[[i, j]].tolist()]
        if bits[edge]:
            pair.reverse()
        best = [value, int(edge), i, j, pair]
    return best


def witness(info):
    """An integer trial pattern for the largest squared free frequency."""
    f = np.array(info['faces'])
    adjacency = np.zeros((f.max()+1, f.max()+1), int)
    adjacency[f, np.roll(f, 1, axis=1)] = 1
    deg = adjacency.sum(axis=1)
    if not np.array_equal(adjacency.T, adjacency) or not np.isin(deg, (5, 6)).all():
        raise ValueError('not a triangulated sphere')
    lap = np.diag(deg)-adjacency
    site = int(np.flatnonzero(deg == 5)[0])
    v = np.linalg.matrix_power(lap-3*np.eye(len(deg), dtype=int), 2)[:, site]
    num, den = int(6*v@lap@v), int(deg@(v*v))
    if num <= 8*den:
        raise ArithmeticError('Rayleigh witness inconclusive')
    return dict(site=site, numerator=num, denominator=den,
                coefficients=[[int(i), int(v[i])] for i in np.flatnonzero(v)])


def report(key):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('wrong receipt')
    mesh = spacing.reader.layout(info)
    sep = gaps(info)
    codes = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    start = np.array(info['initial_loads'])
    rejected, rows = [], []
    for k, bits in enumerate(tape['lo'] > tape['hi']):
        result = choose(mesh, sep, start, bits)
        if result is not None:
            value, edge, i, j, pair = result
            flipped = bits.copy()
            flipped[edge] ^= True
            if choose(mesh, sep, start, flipped) != result:
                rejected.append(k+1)
            else:
                choice = int(bits[edge])
                if (codes[[i, j], k].tolist() != pair[choice] or
                        any(a == b for a, b in zip(*pair))):
                    raise ValueError('no independent decoding')
                rows.append([k+1, choice, *result])
        start = codes[:, k, 2]//3 % 3
    strong = [r for r in rows if r[2] >= 36]
    return dict(stability=witness(info), trials=len(rows), skipped=rejected,
                wide=len(strong), log_e_wide=len(strong)*log(2), rows=rows)


if __name__ == '__main__':
    out = {}
    for key in json.loads((HERE/'manifest.json').read_bytes()):
        r = out[key] = report(key)
        print(key, r['trials'], len(r['skipped']), max((x[2] for x in r['rows']), default=0),
              r['rows'][:1], flush=True)
    (HERE/'patches.json').write_text(json.dumps(out, separators=(',', ':'))+'\n')
