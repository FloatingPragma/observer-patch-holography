"""Conservative exclusion by boxes on the two observable phase angles."""
import json
import numpy as np

from .clock import HERE, LOW, RHO, STOP, observations, score, chance

EPS = 1.e-7
PI2 = 2*np.pi


def bound(d, low, high, radius):
    """Upper log likelihood throughout the closed square of given half-width."""
    k = np.arange(STOP+1)
    z = np.exp(-1j*low*k)
    x, dx = (np.einsum('ij,j->i', d['poly'], w) for w in (z, -1j*k*z))
    y = d['high'] * np.exp(-1j*high*d['age'])
    total = x+y
    p = abs(total)**2
    # Each local generator along a radius has norm at most radius. Terms
    # from two differentiations of the amplitude and its conjugate included.
    b = np.where(d['plus'], p, 1-p) + 2*(radius*d['age'])**2 + EPS
    slope = 2*total.conj()*np.where(d['plus'], 1., -1.)/b
    return (np.log(b).sum() + radius*(abs((dx*slope).real.sum()) +
            abs((-1j*d['age']*y*slope).real.sum())))


def region(data, depth=14, cutoff=20):
    nominal = chance(data, LOW, RHO*LOW)
    threshold = float(np.log(nominal).sum()-np.log(cutoff))
    cells = [(np.pi, np.pi)]
    counts = []
    r = np.pi
    for level in range(depth+1):
        cells = [(a, b) for a, b in cells if bound(data, a, b, r) >= threshold]
        counts.append(len(cells))
        if level < depth:
            r /= 2
            cells = [(a+x, b+y) for a, b in cells for x in (-r, r) for y in (-r, r)]
    if not cells:
        raise ArithmeticError('nominal excluded')
    centers = np.array(cells)
    result = dict(threshold=threshold, survivors=counts, radius=r,
                  low_high_box=[(centers.min(0)-r).tolist(), (centers.max(0)+r).tolist()])
    alternatives = {}
    for n in range(79):
        # The common calibrated line must actually intersect a surviving cell.
        gap = (RHO*(centers[:, 0]+PI2*n)-centers[:, 1]+np.pi) % PI2 - np.pi
        keep = abs(gap) <= (1+RHO)*r+1.e-11
        if not keep.any():
            continue
        x = centers[keep, 0]
        # A concrete compatible rate, if found. Only exclusion uses the bound.
        trials = np.unique(x)
        best = max((score(data, a, RHO*(a+PI2*n)), a) for a in trials)
        alternatives[str(n)] = dict(low_envelope=[float(x.min()-r), float(x.max()+r)],
                                   witness_low=float(best[1]),
                                   witness_log_ratio=threshold+np.log(cutoff)-float(best[0]))
    result['branches'] = alternatives
    return result


def report():
    manifest = json.loads((HERE/'manifest.json').read_bytes())
    panels = [observations(k, v['receipts']) for k, v in manifest.items() if k.startswith('L2')]
    return {key: region(data) for key, data in
            [('L2-6093', panels[0]), ('L2', np.concatenate(panels))]}


if __name__ == '__main__':
    out = report()
    (HERE/'profile.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    for k, v in out.items():
        print(k, v)

    manifest = json.loads((HERE/'manifest.json').read_bytes())
    repeat = {k: region(observations(k, v['receipts']), depth=13)
              for k, v in manifest.items() if k.startswith('L2') and k != 'L2-6093'}
    (HERE/'repeat.json').write_text(json.dumps(repeat, indent=2, allow_nan=False)+'\n')
