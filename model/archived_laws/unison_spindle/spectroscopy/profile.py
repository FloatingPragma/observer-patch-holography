"""What spatial gains do the readings admit with the disclosed drive held fixed?"""
import numpy as np
from scipy.fft import dct

from ...unison_loom import facets, relativity as kg

ORDER = 4*kg.WINDOW
NODES = 128
DEPTH = 20
LIMIT = np.log(600.)


def gains(angle, start=0., width=2/kg.H):
    return start+width*(1-np.cos(angle))/2


def losses(k, d, y, inst, fixed):
    """One row per trial gain and one column per measured angular mode."""
    k = np.atleast_1d(k)[:, None]
    g = inst['k'] if fixed else k
    b = k*k/g if fixed else k
    x = d['x0']
    momentum = np.zeros_like(x)
    loss = np.zeros((len(k), len(x)))
    for j, m, report in zip(d['j'], d['m'], y.reshape(-1, 3, 24), strict=True):
        magnetic = b*x+m
        after = momentum+j-kg.H*g*magnetic
        loss += (report[0]-momentum)**2+(report[2]-after)**2
        loss += (report[1]-magnetic)**2/inst['alpha']
        momentum, x = after, x+kg.H*after
    return .5*kg.S*loss


def coefficients(cost):
    """Cosine coefficients of the complete log likelihood loss, including the constant."""
    a = dct(cost, type=2, axis=0)/len(cost)
    a[0] /= 2.
    if not np.max(abs(a[ORDER+1:])) < 1.e-5:
        raise ArithmeticError('unresolved polynomial coefficients')
    return a[:ORDER+1]


def value(a, angles):
    return np.cos(np.outer(angles, np.arange(len(a))))@a


def intervals(a, depth=DEPTH, *, start=0., width=2/kg.H):
    """Keep every closed angular cell where a likelihood test could pass."""
    j = np.arange(len(a))
    curvature = abs(a)@(j*j)
    cells = np.zeros(1, dtype=int)
    accepted = []
    for level in range(1, depth+1):
        radius = np.pi/2**(level+1)
        cells = (2*cells[:, None]+[0, 1]).ravel()
        grid = (1+2*cells)*radius
        centre = value(a, grid)
        slope = np.sin(np.outer(grid, j))@(j*a)
        pad = abs(slope)*radius+.5*curvature*radius**2
        if not np.isfinite(centre+pad).all():
            raise ArithmeticError('nonfinite profile')
        outside = centre-pad > LIMIT+1.e-5
        inside = centre+pad <= LIMIT
        if level == depth:
            inside = ~outside
        accepted.extend((int(k)*2**(depth-level), int(k+1)*2**(depth-level))
                        for k in cells[inside])
        cells = cells[~(outside | inside)]
        if not len(cells):
            break
    out = []
    for lo, stop in sorted(accepted):
        if out and out[-1][1] == lo:
            out[-1][1] = stop
        else:
            out.append([lo, stop])
    return gains(np.array(out).reshape(-1, 2)*np.pi/2**depth, start, width)


def frequency2(k):
    return (2*np.arcsin(kg.H*k/2)/kg.H)**2


def intersect(a, b):
    return [[max(i, u), min(j, v)] for i, j in a for u, v in b if max(i, u) <= min(j, v)]


class Profile:
    """Full short history at low gains. Use the first six reports near Nyquist."""
    def __init__(self):
        self.angles = (np.arange(NODES)+.5)*np.pi/NODES
        self.extra = np.pi*np.arange(19)/18
        self.samples = np.zeros((2, NODES, 24))
        self.audit = np.zeros((2, len(self.extra), 24))
        self.baseline = np.zeros((2, 24))

    def add(self, data, y, inst, fixed, reference):
        if len(data['j']) > kg.WINDOW:
            raise ValueError('outside declared window')
        for i, stop in enumerate((kg.WINDOW, 6)):
            args = dict(d=dict(x0=data['x0'], j=data['j'][:stop], m=data['m'][:stop]),
                        y=y[:3*stop], inst=inst, fixed=fixed)
            self.samples[i] += losses(gains(self.angles, i/kg.H, 1/kg.H), **args)
            self.audit[i] += losses(gains(self.extra, i/kg.H, 1/kg.H), **args)
            self.baseline[i] += np.diag(losses(reference, **args))

    def report(self, reference, proposed_gap):
        zones = []
        error = 0.
        for samples, audit, base in zip(self.samples, self.audit, self.baseline, strict=True):
            a = coefficients(samples)
            error = max(error, float(abs(audit-value(a, self.extra)).max()))
            a[0] -= base
            zones.append(a)
        if error >= 1.e-5:
            raise ArithmeticError('failed off-grid check')
        rows, shared = [], None
        for b in facets.sectors():
            ref = frequency2(reference[b.start])
            costs = [a[:, b].sum(axis=1) for a in zones]
            kept = np.concatenate([intervals(cost, start=i/kg.H, width=1/kg.H)
                                   for i, cost in enumerate(costs)])
            shift = (frequency2(kept)-ref).tolist()
            shared = shift if shared is None else intersect(shared, shift)
            test = 2*np.sin(.5*kg.H*np.sqrt(ref+proposed_gap))/kg.H
            if test >= 1/kg.H:
                raise ValueError('test outside first zone')
            score = value(costs[0], [np.arccos(1-2*kg.H*test)])[0]
            rows.append(dict(k=kept.tolist(), shift=shift, add_intercept=float(score)))
        # The second and fourth bands can share noise. Use the complete
        # first three only for this additional common-offset comparison.
        gain = sum(row['add_intercept'] for row in rows[:4])
        return dict(error=error, sectors=rows, shared=shared, first_three=float(gain))
