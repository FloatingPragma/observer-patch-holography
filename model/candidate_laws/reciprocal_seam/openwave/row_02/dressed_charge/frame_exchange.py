"""Two insertions in the charged frame, with independently switchable neutral parity."""

from functools import cache
from itertools import combinations
import json
from math import sqrt

import numpy as np

from . import frame_arms as arms, frame_neutral as words, frame_turns as frame

N = arms.SIZE
PAIRS = tuple(combinations(range(N), 2))
LEFT, RIGHT = np.array(PAIRS).T
STEPS = ("AAACBACCCB", "ACCABCAACB")


def parity(values):
    seq = tuple(values)
    return (-1)**sum(x > y for i, x in enumerate(seq) for y in seq[i+1:])


def selected(x):
    return sqrt(15)*frame.projector()[:, x]


@cache
def insertion_signs(alternating):
    """Amplitude sign in the basis obtained by withdrawing labels in slot order."""
    vals = []
    for i, j in PAIRS:
        a = words.branch((i, j), alternating=alternating)
        b = words.branch((j, i), alternating=alternating)
        if (a.slots, a.labels, a.custody, a.probability) != (
                b.slots, b.labels, b.custody, b.probability):
            raise ValueError("The order left a marker")
        vals.append(a.sign*b.sign)
    return np.array(vals)


def ports(u, v, alternating=True):
    """Amplitudes at both output ports conditional only on the first preparation."""
    a = u[LEFT]*v[RIGHT]
    b = u[RIGHT]*v[LEFT]*insertion_signs(alternating)
    return np.array((a+b, a-b))/sqrt(2*(N-1))


def count(u, v, alternating=True):
    hits = np.linalg.norm(ports(u, v, alternating), axis=1)**2
    return np.r_[hits, 1-sum(hits)]


@cache
def bases(k):
    if k not in (1, 2):
        raise ValueError("Expected one or two active slots")
    indices = PAIRS if k == 2 else tuple((i,) for i in range(N))
    lookup = {slot: j for j, slot in enumerate(indices)}
    basis = [words.branch(slot) for slot in indices]
    return indices, lookup, basis


def signed_images(g, k):
    """Reconstruct turn phases from the actual complement permutation and charts."""
    indices, lookup, basis = bases(k)
    order = tuple(map(int, frame.group().dest[g]))
    p = frame.group().power[g]
    phase, dest = [], []
    for h, row in zip(indices, basis, strict=True):
        image = tuple(order[i] for i in h)
        at = lookup[tuple(sorted(image))]
        extra = parity(order[i] for i in row.slots)
        phase.append(row.sign*extra*basis[at].sign*(-1j)**sum(int(p[i]) for i in h))
        dest.append(at)
    return np.array(dest), np.array(phase)


def junction():
    """Choose one degree-three contact and three of its neighbors."""
    adjacent = arms.adjacency(arms.contacts())
    h = min(i for i, js in adjacent.items() if len(js) >= 3)
    return (h, *sorted(adjacent[h])[:3])


def path(letters):
    """Swap the two rails of each specified arm and move its neutral word too."""
    hub, a, b, c = junction()
    slot = dict(A=a, B=b, C=c)
    labels = list(range(N))
    active = {hub, c}
    steps = squares = 0
    _, period, cost = arms.calibration()
    for name in letters:
        j = slot[name]
        edge = tuple(sorted((hub, j)))
        if edge not in arms.contacts() or len({labels[hub], labels[j]} & active) != 1:
            raise ValueError("Expected a hop into an unoccupied slot")
        if len(words.exchange(hub, j)) > period:
            raise ValueError("Neutral operation outlasts the charged move")
        labels[hub], labels[j] = labels[j], labels[hub]
        steps += period
        squares += cost
    if {labels[hub], labels[c]} != active:
        raise ValueError("Open exchange comparison")
    return dict(occupied=(labels[hub], labels[c]), neutral=(labels[a], labels[b]),
                steps=steps, squares=squares)


def compare():
    cycle, idle = map(path, STEPS)
    if (cycle["steps"], cycle["squares"]) != (idle["steps"], idle["squares"]):
        raise ValueError("Charge paths are distinguishable")
    parity_change = parity(cycle["neutral"])*parity(idle["neutral"])
    if cycle["occupied"] != idle["occupied"][::-1] or parity_change != -1:
        raise ValueError("The chosen comparison does not interchange both pairs")
    route = np.array([[0, 1], [1, 0]])
    odd = np.array([1., -1.])/sqrt(2)
    even = abs(odd)

    def minus(density, operation=route):
        return float((1-np.trace(density@operation))/2)

    return dict(junction=junction(), routes=(cycle, idle),
                minus=dict(alternating=minus(np.outer(odd, odd)),
                           symmetric=minus(np.outer(even, even)),
                           recorded=minus(np.eye(2)/2),
                           fixed_register=minus(np.outer(odd, odd), np.eye(2))))


def readout():
    arms.standing()
    words.blank()
    frame.group()
    x, y = 4, 16
    u, v = selected(x), selected(y)
    pair = ports(u, v)[0]*sqrt(58)
    np.testing.assert_allclose(np.vdot(pair, pair), 1, atol=1e-12)
    settings = [x, 0, y]
    table = {}
    for mode in (True, False):
        probs = [count(u, selected(j), mode) for j in settings]
        trials = 2**16
        rng = np.random.default_rng(2959663+int(mode))
        table["alternating" if mode else "symmetric"] = dict(
            probabilities=np.array(probs).tolist(), trials=trials,
            outcomes=[rng.multinomial(trials, p).tolist() for p in probs])
    return dict(bearings=settings, second=table, exchange=compare(),
                joint_return=float(abs(pair[PAIRS.index((x, y))])**2))


if __name__ == "__main__":
    print(json.dumps(readout(), allow_nan=False))
