"""How often do two independent travellers remain a registered volume report?"""

from math import pi

import numpy as np

from .....reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion import survey
from .... import dynamics as law
from . import chart, paired


def sections():
    """Find every move changing the common section, including both directions."""
    names, _, a, b, sites = paired.bookings()
    keys, links, parity = chart.screen_patch.read()
    ordered = np.searchsorted(keys, names[np.column_stack((a, b))])
    i, j, count = survey.routes(links, ordered)
    changed = sites[i, 0] != sites[j, 0]
    if np.any(count[changed] != 2) or np.any(parity[ordered]):
        raise ArithmeticError("Wrong coordinated motion")
    src, dst = i[changed], j[changed]
    before, after = ordered[src], ordered[dst]

    # Reconstruct the two middle homes by independent intersection.
    first, last = links[before], links[after]
    common = (first[..., :, None] == last[..., None, :]) & (first[..., :, None] >= 0)
    if np.any(common.sum(axis=(-2, -1)) != 1):
        raise ArithmeticError("Ambiguous route")
    middle = (common.any(axis=-1)*first).sum(axis=-1)
    if np.any(parity[middle] != 1) or np.any(middle[:, 0] == middle[:, 1]):
        raise ArithmeticError("Path overlap")
    if np.intersect1d(a, b).size:
        raise ArithmeticError("Terminal roles not distinct")
    delta = sites[dst]-sites[src]
    if np.any(abs(delta[:, 0]) != 1) or np.any((delta[:, 1:]**2).sum(axis=1) != 1):
        raise ArithmeticError("Unexpected step")
    # Both crossed terminal readings have unequal X. All middles are odd.
    trips = keys[np.stack([before, middle, after], axis=2)]
    d = paired.intervals(names, a, b, sites[:, 2])
    return trips, np.concatenate((d[src], d[dst])), src, dst, sites


def sector(tag, fields):
    return law.Sector([(0, 1), (1, 2)], {0: tag, 1: 0, 2: 0}, fields)


def leg(tag, fields, sharp=False):
    """Sum every retained branch at the three homes after the two exposures."""
    initial = [tag, 0, 0]
    edges = [(0, 1), (1, 2)]
    trial = (law.primary(initial, edges, fields) if sharp else
             law.release(law.launch(initial, fields), edges, 2))
    p = np.zeros(3)
    for (word, flux), value in law.distribution(trial).items():
        stop = word.index(tag)
        if tuple(f-law.Q[tag]*(k < stop) for k, f in enumerate(fields)) != flux:
            raise ArithmeticError("Untracked field")
        p[stop] += value
    return p


def independent(fields=(0, 0), sharp=False):
    """Every eligible ordered launch reduces to this product on the isolated guides."""
    p = leg(5, fields, sharp)
    q = leg(4, (0, 0), sharp)
    joint = np.outer(p, q)
    if abs(joint.sum()-1) > 2e-13:
        raise ArithmeticError("Lost outcomes")
    r, s = joint[0, 0], joint[2, 2]
    missed = joint.copy()
    missed[0, 0] = missed[2, 2] = 0
    loss = missed.sum()
    if loss**2+1e-14 < 4*r*s:
        raise ArithmeticError("Violation of independent limit")
    return tuple(map(float, (r, s, loss)))


def reverse_path(tag, fields):
    """Dressed endpoint transposition, including the middle and its electric account."""
    bench = sector(tag, fields)
    i, j = bench.swaps
    out = i[j[i]]
    if any(bench.words[t][::-1] != bench.words[k] for k, t in enumerate(out)):
        raise ArithmeticError("Failed endpoint routing")
    return np.eye(3)[out], bench


def interferometer(fields=(-1, -2)):
    """Supplied coherent comparison and its sharp and shared-randomness controls."""
    lower, left = reverse_path(5, fields)
    upper, right = reverse_path(4, (0, 0))
    interchange = np.kron(lower, upper)
    identity = np.eye(9)
    # The control bit remains coherent between visits to the two marks.
    hadamard = np.kron(np.array([[1, 1], [1, -1]])/np.sqrt(2), identity)
    controlled = np.zeros((18, 18))
    controlled[:9, :9] = identity
    controlled[9:, 9:] = interchange
    basis = hadamard @ controlled @ hadamard
    phase = np.diag([1]*9+[-1j]*9)
    action = basis @ phase @ basis
    pulse = action[:9, :9]
    target = identity + (-1j-1)*(identity-interchange)/2
    if np.max(abs(pulse-target)) > 1e-14 or np.max(abs(action[9:, :9])) > 1e-14:
        raise ArithmeticError("Control retains a path record")
    start = identity[0]
    end = interchange @ start
    position = int(np.argmax(end))
    if (left.words[position//3], right.words[position % 3]) != ((0, 0, 5), (0, 0, 4)):
        raise ArithmeticError("Misplaced pair")
    state = pulse @ start
    working = 6*(np.repeat(left.electric, 3)+np.tile(right.electric, 3))
    # Comparing a controlled gate with a shared random switch requires a second reader.
    mixture = (np.outer(start, start)+np.outer(end, end))/2
    if np.max(abs(abs(state)**2-np.diag(mixture))) > 1e-14:
        raise ArithmeticError("Different sharp readings")
    fringe = []
    for angle in (0, pi/2, pi):
        knob = np.eye(9, dtype=complex)
        knob[position, position] = np.exp(1j*angle)
        read = pulse.conj().T @ knob
        coherent = abs((read @ state)[0])**2
        random = (read @ mixture @ read.conj().T)[0, 0].real
        fringe.append((float(coherent), float(random)))
    return float(working[position]-working[0]), fringe


def report():
    trips, d, src, dst, sites = sections()
    i, j = src[0], dst[0]
    return dict(moves=len(d), origins=len(set(src) | set(dst)),
                layers=(int(min(d)//2), int(max(d)//2)),
                example=(trips[0].tolist(), sites[[i, j]].tolist()),
                sharp=independent(sharp=True), blank=independent(),
                offset=independent((-1, -2)), joint=interferometer())


if __name__ == "__main__":
    print(report())
