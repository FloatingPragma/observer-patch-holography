"""Add and remove a weak lower at opposite ends of one stationary charge medium."""

from itertools import product
from math import asin, log, pi, sqrt

import numpy as np
from scipy.linalg import eigh

from .phase_consistency import doubled_errors
from ....electric import repair_terms, swap_term
from . import fork, medium, medium_bounds, medium_source as source

CLOCK = medium.H
DELAYS = np.array([0]+[2**i for i in range(19)])
SHOTS = 2**16
PANELS = 2*len(DELAYS)*3*2*2  # hands, delays, transfers, gains, measured lengths
REFERENCE = (1, 0)
TARGETS = ((0, 0), (1, 1), (0, 1))


def arrangement(m):
    """The first twelve positions are the left arm of the central comparison."""
    if m not in (8, 12, 16):
        raise ValueError("No matching enrollment.")
    source.aperture(8)
    if m == 16:
        arm = source.A+(1076, 1044, 1224, 1227)
        tails = source.A_BRANCH[:11]+((1078, 1045), (1064,), (1047, 1046), (1272,), (1225, 1230))
        remote = 1226
    else:
        arm, tails, remote = source.A[:m], source.A_BRANCH[:m], source.CUSTODY[m]
    paths = [(10, 11, 9, 262, 263), (11, 8), (*arm, remote)]
    paths.extend((i, *tail) for i, tail in zip(arm, tails, strict=True))
    edges = tuple(e for path in paths for e in zip(path, path[1:]))
    w, _ = fork.source()
    sites = {10}
    for i, j in edges:
        if i not in sites or j in sites or j not in w["peers"][i, w["enrolled"][i]]:
            raise ValueError("Use a tree on the enrolled links.")
        sites.add(j)
    closed = {tuple(sorted((i, int(j)))) for i in sites
              for j in w["peers"][i, w["enrolled"][i]]}
    closed -= {tuple(sorted(e)) for e in edges}
    colours = (9, 262, 263, *(x for tail in tails for x in tail))
    return arm, remote, edges, colours, sorted(closed)


def prepare(m):
    """Use the archived sharp branch, then store U at 8 and the lower at 11."""
    arm, remote, edges, colours, _ = arrangement(m)
    word = medium.WORDS[m, 1] if m < 16 else "01"*8
    if word[0] != "0" or word.count("1") != m//2:
        raise ValueError("Expected the first site clear on the reference.")
    labels = {i: 1+(k % 3) for k, i in enumerate(colours)}
    labels.update({i: 5*int(x) for i, x in zip(arm, word, strict=True)})
    labels.update({10: 6, 11: 0, 8: 0, remote: 0})
    for i, j in ((10, 11), (11, 8), (10, 11)):
        prev = source.transport(edges, labels)
        if labels[i] == 6:
            terms = [t for t in repair_terms(6, 0) if (t.left, t.right) == (5, 4)]
            if sum(2*t.amplitude**2 for t in terms) != 1:
                raise ValueError("Charged source probability changed.")
            op = terms[0]
        else:
            op = swap_term(labels[i], labels[j])
        prev[i, j] += op.flux
        labels[i], labels[j] = op.left, op.right
        if prev != source.transport(edges, labels):
            raise ValueError("The scheduled pulse disagrees with a reciprocal cut.")
    if (labels[11], labels[8], labels[remote]) != (5, 4, 0):
        raise ValueError("Incorrect donor or collector.")
    return tuple(int(labels[x] == 5) for x in arm)


def sector(m, ends, gain):
    """Construct the two boundary fields including their work exactly once."""
    d, t = ends
    a = medium.build(m, 1-d-t, gain, far=t)
    a.matrix.setdiag(a.matrix.diagonal()+((1-d)**2+t**2)/4)
    values, states = eigh(a.matrix.toarray(), driver="evd")
    lo, hi = medium_bounds.endpoint_bounds(m, d, t, gain)
    if not float(lo)-1e-10 <= values[0] <= float(hi)+1e-10:
        raise ArithmeticError("The integer certificate rejects this sector.")
    if np.linalg.norm(a.matrix @ states-states*values) > 1e-9:
        raise ArithmeticError("Bad stationary decomposition.")
    return medium.Line(a, values, states)


def swap_images(base, target, ends):
    """Only unlike endpoint stocks can fill the selected final sector."""
    source_rows = np.ones(len(base.arm.words), bool)
    target_rows = np.ones(len(target.arm.words), bool)
    for i, flag in ((0, 1-ends[0]), (-1, ends[1])):
        if flag:
            source_rows &= (base.arm.words[:, i] == (i == -1))
            target_rows &= (target.arm.words[:, i] != (i == -1))
    original = base.arm.words[source_rows].copy()
    original[:, 0] += 1-ends[0]
    original[:, -1] -= ends[1]
    np.testing.assert_array_equal(original, target.arm.words[target_rows])
    launched = np.zeros(len(target.arm.words))
    launched[target_rows] = base.ground[source_rows]
    return launched


def decode(counts, dominant, other):
    """Track the leading line even if all other lines have unknown phases."""
    radius = 2*sqrt(log(2*PANELS/.01)/SHOTS)+.001
    if dominant <= 2*(other+radius):
        raise ValueError("No resolved ground return.")
    err = 2*asin((other+radius)/dominant)
    data = np.asarray(counts)
    if data.shape != (len(DELAYS), 2) or np.any((data < 0) | (data > SHOTS)):
        raise ValueError("Check sign counts.")
    a, b = (2*data/SHOTS-1).T
    vis = a+1j*b
    if np.any(abs(abs(vis)-dominant) > other+radius):
        raise ValueError("Incompatible visibility.")
    phases = np.angle(vis*vis[0].conjugate())
    errors = (-err, err)
    last = 0.
    for j in range(1, len(DELAYS)):
        phase = phases[j]
        if j == 1:
            if abs(phase)+err >= pi:
                raise ValueError("First clock exceeds the chosen branch.")
        else:
            phase += 2*pi*round((2*last-phase)/(2*pi))
            errors = doubled_errors(errors, phase-2*last, err, "Clock hands disagree.")
        last = phase
    return (last-err)/(CLOCK*DELAYS[-1]), (last+err)/(CLOCK*DELAYS[-1])


def compare(m, gain=1.):
    """Two single switches and their simultaneous application on one reference."""
    if m not in (8, 12):
        raise ValueError("Timed apparatus uses eight or twelve interior positions.")
    base = sector(m, REFERENCE, gain)
    initial = prepare(m)
    _, yield_bound, unwanted = base.project(initial)
    # A nonideal reference can change either normalized quadrature. Bound
    # numerator and herald separately. The latter is at least one half.
    eps = sqrt(unwanted/yield_bound)
    if 8*sqrt(2)*eps > .001:
        raise ArithmeticError("Unresolved neutral reference.")
    rng = np.random.default_rng(2026120113+m+int(2*gain))
    reports = []
    for ends in TARGETS:
        target = sector(m, ends, gain)
        weights = (target.modes.T @ swap_images(base, target, ends))**2
        keep = (1+weights.sum())/2
        angles = np.outer(CLOCK*DELAYS, target.energies-base.energy)
        overlap = np.exp(1j*angles)@weights/keep
        probabilities = (1+np.column_stack((overlap.real, overlap.imag)))/2
        counts = rng.binomial(SHOTS, probabilities)
        dominant = weights[0]/keep
        remaining = weights[1:].sum()/keep
        interval = decode(counts, dominant, remaining)
        gap = target.energy-base.energy
        if not interval[0] < gap < interval[1]:
            raise ArithmeticError("A simulated hand missed its line.")
        reports.append(dict(ends=ends, gap=gap, visibility=dominant,
                            other=remaining, accepted=keep, interval=interval))
    a, b, joint = (np.array(r["interval"]) for r in reports)
    residual = joint-a[::-1]-b[::-1]
    if residual[0]*residual[1] <= 0:
        raise ValueError("Insufficient power for the two-switch comparison.")
    return dict(arms=m, gain=gain, neutral_herald=yield_bound, phases=reports,
                measured_interaction=residual, reference_error=eps)


def load_control(m=8, gain=1.):
    """Restore the neighbour load cost on the vacancy arm only."""
    from scipy.sparse.linalg import eigsh

    energies = {}
    for d, t in product((0, 1), repeat=2):
        a = medium.build(m, 1-d-t, gain, far=t)
        contrast = np.sum(abs(np.diff(a.words, axis=1)), axis=1)
        a.matrix.setdiag(a.matrix.diagonal()+8*contrast+((1-d)**2+t**2)/4)
        energies[d, t] = eigsh(a.matrix, k=1, which="SA", v0=np.ones(len(contrast)),
                               return_eigenvectors=False, tol=1e-13)[0]
    return {f"{d}{t}": x-energies[REFERENCE] for (d, t), x in energies.items()}


if __name__ == "__main__":
    for length in (8, 12, 16):
        prepare(length)
        for rate in (1., .5):
            if length < 16:
                print(compare(length, rate))
            print("Interaction", length, rate, medium_bounds.interaction_bounds(length, rate))
    print("Load contrast", load_control())
