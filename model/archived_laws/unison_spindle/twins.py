"""Two homes recover the same fresh split without reading each other's result."""
import json

import numpy as np

from . import spacing
from .clock import HERE


def selectors(mesh, members):
    out = []
    for edge, (lo, hi) in enumerate(mesh.pair):
        if mesh.slot[edge].any():
            continue
        for a, b in ((lo, hi), (hi, lo)):
            c = members['partners'][b][1]
            if len({members['parent'][x] for x in (a, b, c)}) == 1:
                out.append((edge, int(a), int(b), c, members['partners'][c].index(b)))
    return out


def tags(key):
    info, tape, signs, receipts = spacing.receive(HERE/'records'/key)
    manifest = json.loads((HERE/'manifest.json').read_bytes())[key]
    if receipts != manifest['receipts']:
        raise ValueError('unmatched deliveries')
    mesh = spacing.reader.layout(info)
    f = np.array(info['faces'])
    edges = np.unique(np.sort(np.vstack([f[:, [i, i-1]] for i in range(3)]), axis=1), axis=0)
    n = 2**info['level']
    labels, _ = spacing.geometry._labels(f, edges, n)
    centres = labels[f].sum(1)
    _, groups = np.unique(centres > 0, axis=0, return_inverse=True)
    triples = selectors(mesh, dict(parent=groups.ravel(), partners=info['partners']))
    codes = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    previous = np.asarray(info['initial_loads'])
    rows = []
    for k in range(len(signs)):
        # The selection uses no setting or result from the current write.
        for edge, a, b, c, slot in triples:
            total = int(previous[a]+previous[b])
            if total % 2 == 0:
                continue
            delta = centres[c]-centres[a]
            if delta @ delta != 18:
                raise ArithmeticError('unexpected length')
            given = int(tape['lo'][k, edge] > tape['hi'][k, edge])
            at_a = int(codes[a, k, 0]//3 % 3)
            at_c = int(codes[c, k, slot]//9 % 3)
            bit_a = at_a-total//2
            bit_c = 1-(at_c-total//2)
            if a > b:
                bit_a, bit_c = 1-bit_a, 1-bit_c
            if given != bit_a or given != bit_c:
                raise ValueError('missing copy')
            rows.append([k+1, edge, a, b, c, slot, total, given, at_a, at_c])
            break
        previous = codes[:, k, 2]//3 % 3
    return dict(candidates=len(triples), trials=len(rows), ones=sum(r[7] for r in rows), rows=rows)


def report():
    return {key: tags(key) for key in json.loads((HERE/'manifest.json').read_bytes())}


if __name__ == '__main__':
    out = report()
    for k, row in out.items():
        print(k, row['candidates'], row['trials'], row['ones'], row['rows'][:1])
    (HERE/'twins.json').write_text(json.dumps(out, indent=2)+'\n')
