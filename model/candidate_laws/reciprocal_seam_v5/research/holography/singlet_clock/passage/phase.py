"""Second arrivals. A four-setting phase measurement with no read during release."""

from itertools import combinations_with_replacement, pairwise

import numpy as np
from scipy.linalg import expm

from .. import charge as c
from .. import meter, replay
from . import leading as b
from . import route, sampling, wave

NAMES = (1, 2, 3, 5)
PHASES = np.array([1, 1j, -1, -1j])
SEED = 620157


def effects(offset, a, other):
    """Terminal charge effects on the last pair, in both possible orders."""
    path = route.PATH[7:]
    start = dict.fromkeys(path, 4)
    start.update({path[0]: a, path[1]: other})
    q = replay.stored()["charges"]
    sector = c.release.Sector(list(pairwise(path)), start, [offset-3-q[other]]+[offset-3]*9)
    # Restrict the full enrolled order, including empty seats in the order.
    sets = [tuple(k-7 for k in g if k >= 7) for g in wave.schedule().groups]
    gates = [expm(-1j*sector._generator(active)) for active in sets]
    index = [0] if a == other else [0, sector.swaps[0][0]]
    x = np.eye(len(sector.words))[:, index]
    words = np.array(sector.words)
    times = b.cone()+4
    result = []
    for step in range(1, times[-1]+1):
        x = gates[(step-1) % 4] @ x
        if step == times[len(result)]:
            key = path[len(result)+2]
            obs = words[:, sector.owners.index(key)]
            result.append([x.conj().T @ (x*flag[:, None])
                           for flag in (obs == 5, (obs != 5) & (obs != 4), obs == 4)])
    out = np.array(result)
    np.testing.assert_allclose(out.sum(axis=1), np.tile(np.eye(len(index)), (9, 1, 1)),
                               atol=1e-12, rtol=0)
    return out


def pair_bank(offset):
    """Trace the other seven charges after moving their last relevant gates to the start."""
    x, kept, gate = meter.prepare(offset, groups=route.GROUPS)
    x /= np.sqrt(kept[-1])
    y = np.column_stack([gate.advance(x, n) for n in b.DATES])
    for step in replay.compressed(replay.stored(), offset, route.GROUPS[:3]):
        y = step @ y
    stock = replay.words((2, 2, 2))
    names = (replay.frame() @ y.reshape(84, 5, -1)).reshape(len(stock), -1)
    # Bond 7 has not exchanged yet. The right calculation already pays its price.
    q = np.asarray(replay.stored()["charges"])[stock[:, 8]]
    names *= np.exp(3j*(offset-3-q[:, None])**2/108)
    groups = {}
    for a, other in combinations_with_replacement(NAMES, 2):
        pairs = [(a, other)] if a == other else [(a, other), (other, a)]
        selected = []
        for pair in pairs:
            idx = np.flatnonzero((stock[:, 7:] == pair).all(axis=1))
            selected.append(idx[np.argsort(stock[idx, :7] @ 6**np.arange(7))])
        assert np.array_equal(stock[selected[0], :7], stock[selected[-1], :7])
        z = names[np.array(selected)]
        groups[a, other] = np.einsum("irc,jrc->cij", z.conj(), z)
    total = sum(v.trace(axis1=1, axis2=2) for v in groups.values())
    np.testing.assert_allclose(total, 1, atol=1e-12, rtol=0)
    return groups, kept[-1]


def probabilities(offset):
    groups, kept = pair_bank(offset)
    dc = 0
    cross = 0
    for (a, other), gram in groups.items():
        h = effects(offset, a, other)
        term = np.einsum("cij,dsij->cds", gram, h)
        if a != other and other == 5:
            # First order has the negative at 8. The difference follows its phase.
            z = gram[:, 1, 0, None, None]*h[None, :, :, 1, 0]
            cross += z
            dc += term.real-2*z.real
        else:
            dc += term.real
    rotating = dc[None]+2*(PHASES[:, None, None, None]*cross).real
    marked = np.broadcast_to(dc, rotating.shape)
    p = np.array([rotating, marked])
    np.testing.assert_allclose(p.sum(axis=-1), 1, atol=1e-12, rtol=0)
    assert p.min() >= 0
    return p, kept


def simulate(offset, rng, grid):
    p, kept = probabilities(offset)
    samples = grid.rates(p, b.UNIT)
    # Draw a joint three-way response. The residual goes to the neutral outcome.
    counts = rng.multinomial(b.N, samples)
    attempts = []
    for j in (0, 1):
        size = len(b.DATES)*9*4*2*b.N
        attempts.append(int(size+rng.negative_binomial(size, round(float(kept[j]), 11))))
    return dict(counts=counts.tolist(), attempts=attempts)


def report(grid):
    rng = np.random.default_rng(SEED)
    return dict(version=replay.VERSION, manifest=route.lens.stream.PIN, base=route.lens.BASE,
                path=list(route.PATH), times=(b.cone()+4).tolist(), n=b.N, delays=list(b.DATES),
                runs=[simulate(o, rng, grid) for o in (0, 1)])


if __name__ == "__main__":
    sampling.reproduce("phase", report, write=True)
