"""Compare every placement of the first-report instrument, allowing unknown rates."""

import numpy as np

from .. import clock
from . import dials

TOLERANCE = np.log(1000)/2


def fit(q):
    """Minimize the squared loss over six unconstrained trigonometric coordinates."""
    gram = q[..., 1:7, 1:7]
    eigenvalues = np.linalg.eigvalsh(gram)
    if not np.all(eigenvalues[..., 0] > 1.e-9*eigenvalues[..., -1]):
        raise ValueError('unresolved trigonometric design')
    inv = np.linalg.inv(gram)
    cross = q[..., 1:7, 0]+q[..., 1:7, -1]
    center = -(inv@cross[..., None])[..., 0]
    minimum = q[..., 0, 0]+2*q[..., 0, -1]+q[..., -1, -1]+(center*cross).sum(axis=-1)
    return minimum, center, inv


def criterion(q, feature):
    weights = np.r_[feature, 1.]
    return weights@q@weights


def arcs(center, covariance, allowance):
    """Enclose the phases on a circle. Angles differing by a full turn remain tied."""
    answer = []
    for start in range(0, 6, 2):
        section = slice(start, start+2)
        u = center[section]
        sigma = np.linalg.eigvalsh(covariance[section, section])[-1]
        radius = np.sqrt(allowance*sigma)
        magnitude = np.linalg.norm(u)
        if abs(magnitude-1) > radius:
            raise ValueError('this relaxed fit cannot reach the unit circle')
        answer.append([float(np.arctan2(u[1], u[0])),
                       float(np.arcsin(radius/magnitude)) if radius < magnitude else np.pi])
    return answer


def cover(q, cutoff):
    """Cover both phases on the full torus by tangent lower bounds."""
    cells = np.zeros((1, 2))
    h = np.pi
    for _ in range(13):
        h /= 2
        offsets = h*np.array([[1, 1], [1, -1], [-1, 1], [-1, -1]])
        cells = (cells[:, None]+offsets).reshape(-1, 2)
        a, b = cells.T
        angles = np.column_stack((a, b, a-b))
        trig = np.stack((np.cos(angles), np.sin(angles)), axis=2)
        points = np.column_stack((np.ones(len(a)), trig.reshape(-1, 6), np.ones(len(a))))
        gradient = 2*points@q
        loss = .5*(points*gradient).sum(axis=1)
        g = gradient[:, 1:-1].reshape(-1, 3, 2)
        da, db, dc = (g[:, :, 1]*trig[:, :, 0]-g[:, :, 0]*trig[:, :, 1]).T
        linear = h*(abs(da+dc)+abs(db-dc))
        remainder = (h*h/2)*(np.linalg.norm(g, axis=2)@np.array([1., 1., 4.]))
        cells = cells[loss-linear-remainder <= cutoff+1.e-7]
        if not len(cells):
            raise ValueError('no phase pair admitted')
    return np.column_stack((cells.min(axis=0)-h, cells.max(axis=0)+h)).tolist()


def trial(train, held, law, homes, types, *, new_sample=False):
    idx = np.r_[0:7, 7+law]

    def forms(table):
        subset = table[..., idx, :][..., idx]
        return subset[types[:, None], np.arange(320), homes % 2].sum(axis=1)

    proposal = forms(train)
    previous, point, _ = fit(proposal)
    best = previous.argmin()
    tied = np.flatnonzero(previous == previous[best])
    if not (np.all(types[tied] == types[best]) and np.all(homes[tied] % 2 == homes[best] % 2)):
        raise ValueError('different forecasts tie in calibration')
    prediction = np.r_[1., point[best]]
    rates = np.arctan2(prediction[2:5:2], prediction[1:4:2])
    if new_sample:
        prediction = dials.features(*rates)
    tests = forms(held)
    cutoff = criterion(tests[best], prediction)+TOLERANCE
    loss, center, inv = fit(tests)
    retain = np.flatnonzero(loss <= cutoff)
    if not len(retain):
        raise ValueError('all instrument placements failed')
    base = int(retain[0])
    if not (np.all(types[retain] == types[base])
            and np.all(homes[retain] % 2 == homes[base] % 2)
            and np.all(tests[retain] == tests[base])):
        raise ValueError('multiple different instrument readings survive')
    lo, hi = [(clock.LOW, clock.RHO*clock.LOW), (0., clock.LOW)][law]
    score = {}
    for kind, a, b in [('stopped', 0., 0.), ('plane_stopped', 0., hi),
                       ('pair_stopped', lo, 0.), ('spindle', clock.LOW, clock.RHO*clock.LOW),
                       ('loom', 0., clock.LOW)]:
        score[kind] = float(criterion(tests, dials.features(a, b)).min()-cutoff)
    answer = dict(retained=retain.tolist(), trained=tied.tolist(),
                  trained_angles=rates.tolist(),
                  arcs=arcs(center[base], inv[base], cutoff-loss[base]),
                  min_excess_wrong=float(loss[loss > cutoff].min()-cutoff),
                  cutoff=float(cutoff), test_excess=score)
    answer['outer_box'] = cover(tests[base], cutoff)
    if new_sample:
        # A small sample need not identify a response at every individual home.
        return answer
    # Even give each home its own analyzer and six unconstrained real
    # responses, separately in every candidate pulse arrangement.
    individual, _, _ = fit(held[..., idx, :][..., idx])
    free = individual.min(axis=2).sum(axis=1)
    left = np.flatnonzero(free[types] <= cutoff)
    if not np.all(types[left] == types[base]):
        raise ValueError('multiple pulse arrangements survive')
    answer.update(free_basis=left.tolist(),
                  free_min_excess_wrong=float(free[free > cutoff].min()-cutoff))
    return answer
