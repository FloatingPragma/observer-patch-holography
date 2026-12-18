"""One split outside the ordinary equal-area shell's time budget."""
import json

import numpy as np
from flint import arb, ctx

from . import patches, spacing
from .clock import HERE


def enclosure(info, tiles):
    triangles = np.array(info['faces'])
    edges = np.unique(np.sort(np.vstack([triangles[:, [i, i-1]] for i in range(3)]), axis=1), axis=0)
    labels, adjacent = spacing.geometry._labels(triangles, edges, 4)
    # Exact cosine Gram entries from the icosahedral graph. A pair without
    # a shared neighbour and not adjacent is opposite.
    paths = adjacent.astype(int) @ adjacent.astype(int)
    def gram(i, j):
        if i == j:
            return arb(1)
        if adjacent[i, j]:
            return 1/arb(5).sqrt()
        if paths[i, j]:
            return -1/arb(5).sqrt()
        return arb(-1)
    points = labels[tiles].reshape(6, -1).tolist()
    def raw(a, b):
        return sum(x*y*gram(i, j) for i, x in enumerate(points[a]) if x
                   for j, y in enumerate(points[b]) if y)
    def cosine(i, j):
        return raw(i, j)/(raw(i, i)*raw(j, j)).sqrt()
    # Unit normal parallel to direction 78 minus direction 121.
    if (tiles.ravel()[2], tiles.ravel()[4]) != (78, 121):
        raise ValueError('different angular triangles')
    norm = (2-2*cosine(2, 4)).sqrt()
    projected = [(cosine(i, 2)-cosine(i, 4))/norm for i in range(6)]
    if not (all(x > arb(50143)/100000 for x in projected[:3])
            and all(x < -arb(50320)/100000 for x in projected[3:])):
        raise ArithmeticError('no angular gap')
    gap = arb(10046)/10000
    # The upper endpoints of the two numerical envelopes, rounded outward.
    x, p = arb(537277)/1000000, arb(150463)/1000000
    k = 2*arb.pi()*x/arb(3).log()
    a = (320*6*arb(3).sqrt()/(16*arb.pi()*9*p)).sqrt()
    bound = (k*a*gap/2).asinh()/k
    direct = (k*a).asinh()/k
    if not (bound > arb(10003)/10000 and direct > arb(122)/100):
        raise ArithmeticError('comparison inconclusive')
    return dict(projections=list(map(str, projected)), radius_lower=str(a), rate_upper=str(k),
                delay_lower=str(bound), direct_lower=str(direct))


def result():
    key = 'L2-6093'
    info, tape, _, receipts = spacing.receive(HERE/'records'/key)
    if receipts != json.loads((HERE/'manifest.json').read_bytes())[key]['receipts']:
        raise ValueError('unmatched archives')
    mesh = spacing.reader.layout(info)
    words = spacing.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    homes = [43, 319]
    edge = 101
    k = 61
    bits = tape['lo'][k] > tape['hi'][k]
    start = words[:, k-1, 2]//3 % 3
    forecasts = np.tile(bits, (2, 1))
    forecasts[:, edge] = [False, True]
    codes = patches.replay(mesh, start, forecasts)
    if (not np.array_equal(codes[int(bits[edge])], words[:, k])
            or not np.all((codes[0, homes] != codes[1, homes]).any(1))):
        raise ValueError('missing joint signal')
    x = json.loads((HERE/'profile.json').read_bytes())[key]['branches']['0']['low_envelope'][1]
    p = json.loads((HERE/'spacing.json').read_bytes())[key]['all']['interval'][1]
    if not (p < .150463 and x < .537277):
        raise ArithmeticError('changed calibration')
    tiles = np.asarray(info['faces'])[homes]
    with ctx.workprec(160):
        checked = enclosure(info, tiles)
    return dict(key=key, write=k+1, edge=edge, endpoints=mesh.pair[edge].tolist(),
                setting=[float(tape[name][k, edge]) for name in ('lo', 'hi')],
                homes=homes, tiles=tiles.tolist(), observed=words[homes, k].tolist(),
                reversed=codes[int(not bits[edge]), homes].tolist(), bound=checked)


if __name__ == '__main__':
    out = result()
    print(out['bound']['delay_lower'])
    (HERE/'remote.json').write_text(json.dumps(out, indent=2)+'\n')
