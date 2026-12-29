"""Can several releases pass the single-release test? Read one more shell."""

from fractions import Fraction as F

from .chart import modes
from .flight import STEP, device, forecast, local, prepare_probe, split
from .phase import decode, observe

ONE = (0, 0, 1, 0, 0, 0, 0)
THREE = (0, 1, 0, 0, 1, -1, 0)


def load_sector(pos, weights):
    """Populate (-a,a-8) for a from 1 through 7."""
    q = prepare_probe(pos)
    labels = {p: u for u, p in pos.items()}
    for a, value in enumerate(weights, 1):
        q[labels[-a, a - 8]] += value
    return q


def outward(adj, pos, j, depth):
    """Use one outgoing triangle on the side facing the centre."""
    p = (-j, j - depth)
    labels = {p: u for u, p in pos.items()}
    sites = [labels[p], labels[p[0] + 1, p[1]], labels[p[0], p[1] + 1]]
    (v,) = set.intersection(*(set(adj[u]) for u in sites))
    return v, sites


def invert(readings):
    """Solve s[j] + 2 s[j+1] + s[j+2] = readings[j], with s[0]=s[8]=0."""
    # Start with symbolic s[1]=x. Propagate offsets until the far boundary.
    offsets = [0, 0]
    for y in readings:
        offsets.append(y - 2 * offsets[-1] - offsets[-2])
    x = F(offsets[-1], 8)
    return tuple(offsets[a] + (-1) ** (a - 1) * a * x for a in range(1, 8))


def separate(d, adj, pos):
    """One local appointment per listener. The time-two residual can vanish."""
    counts = []
    for j in range(7):
        v, sites = outward(adj, pos, j, 6)
        coeff = [modes(pos[u]) for u in sites]
        frames = []
        for i in range(3):
            values = [F(round(STEP * d[u, v][i][2]), STEP) for u in sites]
            current, residual = split(values, coeff)
            frames.append(current)
            if i < 2:
                assert abs(residual) <= F(3, STEP)
        assert decode(observe(frames[:2], frames[1:]), 7) == [1]
        counts.append(round(81 * residual))
    return invert(counts)


def challenge(replay, adj, root, pos, radius):
    answers = []
    fronts = []
    for weights in (ONE, THREE):
        d = replay(weights, load_sector(pos, weights))
        fronts.append(
            [
                d[u, v][:n]
                for (v, sites), n in zip(device(adj, pos, root), (8, 8, 9), strict=True)
                for u in sites
            ]
        )
        for rounded in (False, True):
            left, right, guess, third, match = forecast(
                d, adj, root, pos, radius, rounded
            )
            assert match and guess[0] == (3, 5, 1)
            answers.append((left, right, third))
        fourth = local(d, pos, outward(adj, pos, 0, 3), 6, False)
        assert fourth == (5, F(10 if weights == ONE else 11, 9**5))
        assert separate(d, adj, pos) == weights
    assert answers[:2] == answers[2:]
    assert fronts[0] == fronts[1]
