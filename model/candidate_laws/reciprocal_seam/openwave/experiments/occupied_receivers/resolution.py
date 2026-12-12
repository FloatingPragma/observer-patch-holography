"""Audit receiver sensitivity using integer seam and face updates and a dual witness."""
import argparse
import json
from hashlib import sha256
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
WINDOW = HERE.parent / 'native_record_provenance/windows.json'
WIDTH = 64


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def setup():
    raw = WINDOW.read_bytes()
    require(sha256(raw).hexdigest() == '231e0e077710e4f8b656e19de754612cbf4fcfab83856d483f621bd0b53491cc',
            'wrong aperture')
    data = json.loads(raw)
    edges = data['field_edges']
    taps = [tuple(pair) for pair in data['field_receivers']]
    sources = [(a, b) if left % 4 == 0 else (b, a)
               for a, b, _, _, left, right, *_ in edges if left // 16 == right // 16 == 1]
    return data, taps, sources


def evolve(faces, taps, start, steps):
    # Store both orientations so each face uses only its boundary in cyclic order.
    paths = [list(zip(f, f[1:] + f[:1])) for f in faces]
    electric = {}
    for (a,b), v in start.items():
        electric[a,b], electric[b,a] = v, -v
    magnetic = [0]*len(faces)
    for tick in range(steps+1):
        yield [electric.get(tap, 0) for tap in taps]
        if tick == steps:
            break
        magnetic = [9*b - sum(electric.get(edge, 0) for edge in path)
                    for path, b in zip(paths, magnetic, strict=True)]
        electric = {edge: 9*x for edge, x in electric.items() if x}
        for path, b in zip(paths, magnetic, strict=True):
            if b:
                for i,j in path:
                    electric[i,j] = electric.get((i,j), 0) + b
                    electric[j,i] = electric.get((j,i), 0) - b


def propose(matrix, index):
    # Only this optional search needs floating point. The proof below is rational.
    import numpy as np
    from scipy.optimize import linprog
    arr = np.array(matrix, dtype=float)
    problem = linprog(np.ones(2*len(arr)), A_eq=np.hstack((arr.T, -arr.T)),
                      b_eq=np.eye(matrix.cols)[index], method='highs')
    require(problem.success, 'no candidate')
    return [int(i) for i in np.flatnonzero(problem.x.reshape(2,-1).sum(axis=0) > 1e-8)]


def certify(matrix, index, rows):
    basis = matrix[rows, :]
    w = basis.inv()[index, :]
    gain = sum(map(abs, w))
    # A signed alternative with unit maximum reading attains the bound.
    rival = basis.inv() * sp.Matrix([sp.sign(c) for c in w])
    require(max(map(abs, matrix*rival)) == 1 and rival[index] == gain, 'no matching lower bound')
    require(gain < 100, '0.001 noise exceeds the requested tolerance')
    return gain, w


def read_pairs(rows):
    for n, row in enumerate(rows):
        r = json.loads(row)
        one, other = [[int(t, 16) for t in r[key+'_numerators_hex']] for key in ('outward', 'peer')]
        require(r['tick'] == n and len(one) == 2 and one == [-t for t in other], 'disputed copies')
        yield one


def audit(archive=None, search=False):
    data, taps, sources = setup()
    faces = data['field_faces']
    series = [list(evolve(faces, taps, {s: 1}, WIDTH)) for s in sources]
    boundary = {tuple(sorted(e)) for f in faces for e in zip(f, f[1:]+f[:1])}
    blind = [i for i,s in enumerate(sources) if tuple(sorted(s)) not in boundary | set(taps)]
    require(len(sources) == 6 and len(blind) == 2 and
            all(not any(map(any, series[i])) for i in blind), 'blind controls')
    visible = [i for i in range(len(sources)) if i not in blind]
    m = sp.Matrix([[sp.Rational(series[i][n][t],9**n) for i in visible]
                   for n in range(WIDTH+1) for t in range(2)])
    if search:
        print([propose(m, k) for k in range(4)])
        return
    supports = [[24, 107, 124, 126], [60, 62, 65, 126], [105, 120, 122, 128], [29, 49, 89, 105]]
    caps = [10221, 19814, 23381, 7048]
    gains = []
    estimates = []
    if archive:
        path = archive / 'level202-r3000/face-field'
        body = (path / 'manifest.json').read_bytes()
        require(sha256(body).hexdigest() == data['field_manifest_sha256'], 'field manifest')
        meta = json.loads(body)
        require([[int(i) for i in f] for f in meta['declared_faces_by_offset']] == faces and
                [tuple(map(int, t)) for t in meta['receivers_by_offset']] == taps, 'different chart')
        body = (path / 'ticks.ndjson').read_bytes()
        require(sha256(body).hexdigest() == meta['files']['ticks.ndjson']['sha256'], 'field stream')
        readings = list(read_pairs(body.splitlines()))
        require(len(readings) == 3001, 'field horizon')
    else:
        readings = json.loads((HERE/'listeners.json').read_bytes())
        require(len(readings) == WIDTH+1, 'short stream')
    y = sp.Matrix([sp.Rational(v,9**n) for n,r in enumerate(readings[:WIDTH+1]) for v in r])
    for k, rows in enumerate(supports):
        gain, weights = certify(m, k, rows)
        require(sp.ceiling(1000*gain) == caps[k], 'gain does not match table')
        gains.append(gain)
        value = (weights * y[rows,:])[0]
        require(value.is_Integer, 'non-integral launch on this archive')
        estimates.append(int(value))
        print(sources[visible[k]], [divmod(i,2) for i in rows], float(gain), value)
    require(m*sp.Matrix(estimates) == y, 'inconsistent free readings')
    require(estimates == [-3,-3,-3,0], 'changed inference')
    require(max(map(abs, m*sp.Matrix([sp.Rational(-3,2)]*4)-y)) > sp.Rational(2,1000), 'split unresolved')
    start = {sources[i]:v for i,v in zip(visible, estimates, strict=True)}
    start[sources[blind[0]]] = 17  # Arbitrary invisible changes
    start[sources[blind[1]]] = -23
    for pair, raw in zip(evolve(faces, taps, start, len(readings)-1), readings, strict=True):
        require(pair == raw, 'unpredicted reading')
    if archive:
        require(readings[:WIDTH+1] == json.loads((HERE/'listeners.json').read_bytes()), 'receipt')
    print(2*len(readings), 'exact comparisons, maximum gain', float(max(gains)))


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--archive', type=Path)
    cli.add_argument('--search', action='store_true')
    args = cli.parse_args()
    audit(args.archive, args.search)
