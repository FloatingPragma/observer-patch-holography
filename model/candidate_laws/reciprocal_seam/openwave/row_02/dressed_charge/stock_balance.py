"""Read the addition energy relative to the mean work of emptying one filled cell."""
from dataclasses import dataclass
from functools import cache
from itertools import combinations
import argparse
import json
from math import sqrt

import numpy as np
from scipy.sparse import coo_matrix

from . import vacancy_ladder as ladder

SHOTS = 2**38
H = 1/32


@dataclass(frozen=True)
class Level:
    words: np.ndarray
    amplitudes: np.ndarray
    value: float
    error: float


@cache
def ground(k, gain=8):
    """Fixed-load ground state, certified by integer row inequalities."""
    if not 0 <= k <= 12 or gain not in (0, 4, 8):
        raise ValueError("Invalid chamber")
    words = np.array(sorted(sum(1 << x for x in sites) for sites in combinations(range(12), k)))
    size = len(words)
    if size == 1:
        return Level(words, np.ones(1), 0., 0.)
    source, target = [], []
    for x, y in ladder.source.CELL_SEAMS:
        ids = np.flatnonzero(((words >> x) ^ (words >> y)) & 1)
        source.extend(ids)
        target.extend(np.searchsorted(words, words[ids] ^ ((1 << x)+(1 << y))))
    # Twice the Hamiltonian. Each disagreement contributes 2g+1 on
    # the diagonal and -1 at the exchanged word.
    h = coo_matrix((-np.ones(len(source), dtype=np.int64), (source, target)),
                   shape=(size, size)).tocsr()
    h.setdiag((2*gain+1)*np.bincount(source, minlength=size))
    # Refine the partition until each member of a class has the same
    # number of neighbours of each class. Include the old class to prevent
    # mergers. The normalized class columns then span an invariant space.
    classes = np.zeros(size, dtype=int)
    while True:
        count = int(classes.max())+1
        neighbours = np.zeros((size, count), dtype=int)
        np.add.at(neighbours, (source, classes[target]), 1)
        _, labels = np.unique(np.column_stack((classes, neighbours)), axis=0,
                              return_inverse=True)
        classes = labels.reshape(-1)
        if int(classes.max())+1 == count:
            break
    basis = np.eye(count)[classes]/np.sqrt(np.bincount(classes))
    _, vectors = np.linalg.eigh(basis.T@(h@basis))
    v = basis@vectors[:, 0]*np.sign(vectors[0, 0])
    fixed = np.rint(v*2**52).astype(np.int64)
    if min(fixed) <= 0 or max(fixed) > 2**52:
        raise ArithmeticError("Uncertified positive vector")
    # Row norm <= 540 and all products stay inside signed 64 bits.
    image = h@fixed
    value = float(v@(h@v)/2)
    if abs(v@v-1) > 1e-12 or np.linalg.norm(h@v-2*value*v) > 1e-10:
        raise ArithmeticError("Unresolved stationary line")
    centre = round(value*10**7)
    for x, y in zip(fixed.tolist(), image.tolist(), strict=True):
        if abs(10**7*y-2*centre*x) > 2*x:
            raise ArithmeticError("Cannot enclose ground energy")
    return Level(words, v, value, abs(value-centre/10**7)+1e-7)


def faces(n, port, gain):
    """Slices that differ only by a lower at the gateway."""
    full, blank = ground(n+1, gain), ground(n, gain)
    a = full.amplitudes[((full.words >> port) & 1) == 1]
    b = blank.amplitudes[((blank.words >> port) & 1) == 0]
    return a, b, full.value-blank.value


def transfer(key, n, m, gain=8):
    send, receive, dest = ladder.source.RECEIVERS[key]
    ports = next(g[1] for g in ladder.source.GATES if g[0] == key)
    a, b, donor = faces(n, ports[send], gain)
    d, c, receiver = faces(m, dest[receive], gain)

    def prob(x):
        return float(x.sum()**2/len(x))

    def fixed(x, y):
        return float((x@x)*(1-y@y)+(1-x@x)*(y@y))

    # Thin the larger arm coherently. Only the joint success flag is read.
    keep = min(prob(a)*prob(c), prob(b)*prob(d))
    return dict(keep=keep, before=fixed(a, c), after=fixed(b, d),
                overlap=float((a@b)*(c@d)), net=receiver-donor)


def observe(rng, parts, field, duration=H):
    """All deliveries share one order control, including its relative sign."""
    diagonal = sum(np.prod([part[tag] for part in parts]) for tag in ("before", "after"))/2
    contrast = np.prod([part["overlap"] for part in parts])
    z = ladder.quadratures(rng, diagonal, contrast, 0, SHOTS)
    wait = duration*(sum(part["net"] for part in parts)+field)
    t = ladder.quadratures(rng, diagonal, contrast, wait, SHOTS)
    keep = np.prod([part["keep"] for part in parts])
    # Both collars for each successful lower. A single uniform control
    # postselection prepares the minus of the two delivery alternatives.
    used = 8*SHOTS
    losses = []
    for chance in (keep, .5, .5**len(parts)):
        extra = int(rng.negative_binomial(used, chance))
        losses.append(extra)
        used += extra
    return dict(zero=z, wait=t, duration=duration, field=field, losses=losses,
                energy=ladder.difference(z, t, field, duration, SHOTS))


def mean(rows):
    if len(rows) != 12:
        raise ValueError("Incomplete donor ramp")
    return np.mean([r["energy"] for r in rows], axis=0).tolist()


def run(counts=False):
    rng = np.random.default_rng(ladder.source.route.LEAD+8)
    rows = {}
    for key in ladder.source.RECEIVERS:
        field = ladder.prepare(key)
        # Select the other outcome in the control. Now A supplies an
        # upper, H keeps the lower and the new backing is also upper.
        neutral = ladder.source.route.swap_term(4, 0).flux**2/36
        banks = {}
        for tag, gain, m, electric in (("vacant", 8, 0, field), ("second", 8, 1, field),
                                       ("neutral", 8, 0, neutral), ("half", 4, 0, field)):
            bank = [observe(rng, [transfer(key, n, m, gain)], electric) for n in range(12)]
            banks[tag] = dict(energy=mean(bank))
            if counts:
                banks[tag]["counts"] = bank
        banks["two_here"] = dict(energy=np.add(banks["vacant"]["energy"],
                                               banks["second"]["energy"]).tolist())
        rows[key] = banks
    together = []
    for a, b in combinations(rows, 2):
        # Complementary donor counts permit a joint test on two disjoint
        # cells. Swap both gateways on the same arm of one comparison.
        bank = [observe(rng, [transfer(a, n, 0), transfer(b, 11-n, 0)], .5)
                for n in range(12)]
        pair = dict(sources=[a, b], energy=mean(bank))
        if counts:
            pair["counts"] = bank
        together.append(pair)
    return dict(sources=rows, joint=together)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts", action="store_true")
    print(json.dumps(run(cli.parse_args().counts), allow_nan=False, indent=2))
