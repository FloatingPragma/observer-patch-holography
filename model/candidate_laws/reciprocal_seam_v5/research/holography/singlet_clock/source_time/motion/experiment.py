"""Joint clock and motion frequencies, keeping misses at the end of the bank."""

from dataclasses import asdict

import numpy as np

from ... import records, replay
from ...dimer import branches, guides, prepare, trees
from .. import ticks

N = 1 << 51
SEED = 9071605
STEP = 170
GAIN = 8192
WORDS = ("01", "0001011")
FIELDS = ("alternating", "deposited", "removed")
KICKS = (-.05, .05, -.1, .1)


def motions(tree, length):
    """First the localized launch, then both standing inputs with a midpoint phase."""
    g = tree.path
    n = len(g.homes)
    x, y = guides.placements(n)
    standing = prepare.beats(g, guides.Release(n, 1))
    phases = np.exp(.5j*(x+y)[:, None]*np.array(KICKS))
    initial = np.column_stack((prepare.flight(g)[:, 0],
                               standing[:, :1]*phases, standing[:, 1:]*phases))
    meters = np.stack((x/(n-1), y/(n-1), branches.questions(tree)["together"]))
    for field in FIELDS:
        gates = tree.release(field).gates(g)
        u = initial
        sequence = []
        for _ in range(length):
            for gate in gates:
                u = gate @ u
            p = abs(u)**2
            assert np.max(abs(p.sum(axis=0)-1)) < 1e-8
            rates = meters @ p
            sequence.append(np.r_[rates[:2].T.ravel(), rates[2, 0]])
        yield np.array(sequence)


def passage(same, different, k, length):
    """Weights of stopping at each individual pair before the bank runs out."""
    mass = np.zeros(length+1, dtype=same.dtype)
    alive = np.ones(1, dtype=same.dtype)
    for i in range(1, length+1):
        mass[i] = different*alive.sum()
        alive = np.convolve(alive, same)
        mass[i] += alive[i]
        alive[i] = 0
    weights = mass
    for _ in range(1, k):
        weights = np.convolve(weights, mass)[:length+1]
    return weights[1:]


def clock(word, k, length):
    # Propagate separately the mass and the complex sum for a variable reset.
    p = sum(prob for prob, sign, _, _ in ticks.visits(word, 0) if not sign)
    d = 2*p*(1-p)
    law = passage((1-d)*np.array([.25, .5, .25]), d, k, length)
    weights = passage(*ticks.weights(word, 0, 0), k, length)
    assert np.max(abs(weights)-law) < 1e-10
    return law, weights


def y_rates(mass, amplitude):
    """Both the completed clock and a material yes are needed for joint counts."""
    pulse, _, _ = ticks.hardware()
    paths = pulse[1]*pulse[:, 0]
    offset = np.vdot(paths, paths).real
    cross = 2*paths[1]*paths[0].conjugate()
    delays = np.exp(-1j*STEP*np.arange(4)/108)
    return offset*np.asarray(mass)[..., None]+(cross*amplitude[..., None]*delays).real


def draw(rng, values):
    assert np.min(values) > -1e-8 and np.max(values) < 1+1e-8
    return np.asarray(rng.binomial(N, np.round(np.clip(values, 0, 1), 9))).tolist()


def bank(rng, word, k, answers, extra, *, joint_only=False):
    length = len(answers)
    law, weights = clock(word, k, length)
    # Shuffle the scan order independently. Calibrate all settings by Y alone.
    calibration = np.r_[0, STEP, extra]
    shifts = np.exp(-1j*np.outer(calibration, [1, GAIN])/108)
    phase = np.exp(-1j*np.outer(extra, np.arange(1, length+1))/108)
    mixed = phase*weights
    yes = law @ answers
    if joint_only:
        return draw(rng, y_rates(yes, mixed @ answers))
    # Another preparation gives an independent point on the very same motion,
    # conditional on a completed stop. This preserves the single-arm marginals.
    shuffled = yes/law.sum()
    return dict(calibration=draw(rng, y_rates(1., shifts)),
                missed=draw(rng, 1-law.sum()),
                reference=draw(rng, y_rates(law.sum(), mixed.sum(axis=1))),
                joint=draw(rng, y_rates(yes, mixed @ answers)),
                unpaired=draw(rng, y_rates(yes, np.outer(mixed.sum(axis=1), shuffled))))


def response_inputs(tree):
    """Two signed coherent preparations per line, plus sharp midpoint moments."""
    guide = tree.path
    n = len(guide.homes)
    x, y = guides.placements(n)
    u = prepare.beats(guide, guides.Release(n, 1))
    mid = (x+y)/(2*(n-1))
    moments = np.stack((mid, mid**2)) @ abs(u)**2
    v = (mid[:, None]-moments[0])*u
    v /= np.linalg.norm(v, axis=0)
    both = np.stack((u+1j*v, u-1j*v), axis=2).reshape(len(x), 4)/np.sqrt(2)
    assert np.max(abs(np.sum(u.conj()*v, axis=0))) < 1e-12
    return moments, both


def centered(tree, length):
    guide = tree.path
    n = len(guide.homes)
    x, y = guides.placements(n)
    moments, both = response_inputs(tree)
    meters = np.stack((x, y))/(n-1)
    blocks = []
    for field in FIELDS:
        gates = tree.release(field).gates(guide)
        signals = []
        state = both
        for _ in range(length):
            for gate in gates:
                state = gate @ state
            signals.append((meters @ abs(state)**2).T.ravel())
        blocks.append(np.stack(signals))
    return moments, np.round(np.column_stack(blocks), 9)


def simulate(tree):
    short = tree.path.level == 202
    length, stops = (20, (5, 5)) if short else (80, (21, 17))
    rng = np.random.default_rng(SEED+tree.path.level)
    # Freeze the separate motion table before combining it with either clock.
    answers = np.round(np.column_stack(list(motions(tree, length))), 9)
    moments, direct = centered(tree, length)
    other = np.random.default_rng(SEED+1000+tree.path.level)
    limit = {"moments": draw(other, moments)}
    for word, k in zip(WORDS, stops, strict=True):
        extra = np.rint(216*np.pi*rng.permutation(length)/length).astype(int)
        data = bank(rng, word, k, answers, extra)
        limit[word] = bank(other, word, k, direct, extra, joint_only=True)
        yield word, dict(word=word, tick=k, n=N, scan=data)
    yield "limit", limit
    origin = ticks.probe.registration()
    yield "audit", dict(level=tree.path.level, tree=asdict(tree), version=replay.VERSION,
                        manifest=origin["manifest"], clock=origin["homes_DBACXZUTHY"],
                        sphere=guides.velocity.spheres.PINS["levels"]["4"],
                        copies=N, fields=FIELDS, gradients=KICKS,
                        held=draw(rng, answers))


if __name__ == "__main__":
    for guide in trees.trees():
        for label, item in simulate(guide.line()):
            records.save(f"source_time/motion/L{guide.path.level}_{label}.json", item)
