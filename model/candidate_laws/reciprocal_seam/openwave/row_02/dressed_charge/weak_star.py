"""Compare two orders of transferring the charged service line through A."""

from collections import Counter
from functools import cache
from itertools import combinations
import json
from math import comb, log, sqrt

import numpy as np

from . import weak_angular, weak_turn, weak_zero as z

w = z.w
o = z.p.passage.o
SEED = 79044661258025
SHOTS = 2**30
BINS = 2**17
TURN = np.array([1, 5, 6, 2, 10, 0, 3, 9, 4, 11, 8, 7])
TRIPLES = tuple(combinations(range(12), 3))
# Logical openings 2,8,0 at each source. Each entry is local port, other address, other port.
GATES = {
    o.B: ((3, o.C, 0), (1, 1553752666, 2), (10, o.A, 8)),
    o.H: ((1, 1553752691, 2), (10, 1553752644, 8), (3, o.A, 0)),
}
Z = 1553752996


def opening():
    """Back the two services and the subsequent order test on the same contacts."""
    ports = z.p.passage.GATES + z.p.H_SUPPORT
    links = set(ports) | {(y, j, x, i) for x, i, y, j in ports}
    for owner, gates in GATES.items():
        if not all((owner, *g) in links for g in gates):
            raise ValueError("Missing source contact")
    if (o.A, 2, Z, 1) not in links:
        raise ValueError("Missing exit contact")

    sites, edges, *_ = o.layout()
    support = ((o.X, o.C, 12), (o.C, o.B, 21), (1553752666, o.B, 6),
               (1553752689, 1553752691, 12), (1553752691, o.H, 21),
               (1553752968, 1553752644, 3), (1553752644, o.H, 9),
               (o.Y, Z, 9), (1553753016, Z, 12))
    inward = np.array([9, 12, 3])  # B,H,Z towards A, in electric thirds.
    charge = Counter()
    for x, y, value in support + tuple((i, o.A, q) for i, q in zip((o.B, o.H, Z), inward)):
        if tuple(sorted((sites.index(x), sites.index(y)))) not in edges:
            raise ValueError("Missing support")
        charge[x] += value
        charge[y] -= value
    expected = {o.A: -24, o.B: -18, o.H: -18, Z: -18, o.X: 12, o.C: 9, 1553752666: 6,
                1553752689: 12, 1553752691: 9, 1553752968: 3, 1553752644: 6,
                o.Y: 9, 1553753016: 12}
    if charge != expected:
        raise ValueError("Check opening divergence")
    armed = inward - [3, 3, 0]
    return dict(initial=inward.tolist(), armed=armed.tolist(), final=(armed+[3, 3, -3]).tolist())


@cache
def basis():
    h, c, lift = w.chamber()
    line = (c-(h@c-10*c)/sqrt(10))/60
    return lift@np.linalg.eigh(line)[1][:, -4:]/sqrt(66)


def source():
    rate, d, _ = z.launch("prepared")
    column = w.chamber()[2]@d.real/sqrt(66)
    rate *= column@column
    first = column/np.linalg.norm(column)
    if not any(np.array_equal(p, TURN) for p in weak_turn.group()[0]):
        raise ValueError("Improper source chart")
    return rate, basis().T@first, basis().T@weak_turn.charged_turn(first, TURN)


def orders():
    """No reset of A between deliveries. Keep the two outputs in Z,A order."""
    rows = np.array([[w.WORDS.index((i, *sorted(set(t)-{i}))) for i in t] for t in TRIPLES])
    a = basis()[rows]
    effects = np.einsum("tri,trj->tij", a, a)
    # A six-double word allows a triple exactly when it contains one double there.
    d = np.zeros((924, 12), dtype=int)
    d[np.arange(924)[:, None], list(combinations(range(12), 6))] = 1
    allowed = d[:, TRIPLES].sum(axis=2) == 1
    blocks = (allowed@effects.reshape(220, 16)).reshape(-1, 4, 4)
    left = (9/22)/924*np.einsum("tij,tkl->ikjl", blocks, blocks)
    return left.reshape(16, 16), left.transpose(0, 1, 3, 2).reshape(16, 16)


@cache
def meter(ports):
    """Average a matched partial exchange over proper charts, retaining both lines."""
    words = weak_angular.inventory()
    code = np.repeat(basis(), 126, axis=0)/sqrt(126)
    local = words[:, ports]@4**np.arange(len(ports))
    rest = np.delete(words, ports, axis=1)@4**np.arange(12-len(ports))
    # For equal outputs on untouched slots the two local patterns are permutations.
    masks = {}
    for value in np.unique(local):
        match = np.flatnonzero(local == value)
        masks[value] = match[np.argsort(rest[match])]
    block = np.zeros((16, 16))
    for label, x in masks.items():
        reverse = 4*(label % 4)+label//4 if len(ports) == 2 else label
        for other in {label, reverse}:
            y = masks[other]
            if not np.array_equal(rest[x], rest[y]):
                raise ArithmeticError("Mismatched spectators")
            m = code[x].T@code[y]
            block += np.kron(m, m.T)
    rotations = [basis().T@weak_turn.charged_turn(basis(), p) for p in weak_turn.group()[0]]
    group = np.array([np.kron(r, r) for r in rotations])
    return (group@block@group.transpose(0, 2, 1)).mean(axis=0)


def singlet(bins):
    """Compare one of the two orientation factors across the two charged lines."""
    total = np.zeros((16, 16), complex)
    for x in range(12):
        turns = w.signs(x, basis())
        sign = basis().T@(2*turns[list(bins)].sum(axis=0)-basis())
        total += np.kron(sign, sign)
    return (np.eye(16)-total.real/4)/4


def channels():
    """Fourier readout of repeated reflections, with a final return flag."""
    values, v = np.linalg.eigh(meter((0, 1)))
    # On a meter eigenvector the returned amplitude at step j is cos(j arccos(value)).
    steps = np.arange(BINS)
    amplitudes = np.cos(steps[:, None]*np.arccos(values))
    spectra = np.fft.fft(amplitudes, axis=0)/BINS
    labels = np.cos(2*np.pi*steps/BINS)
    windows = {"low": .1448, "middle": .1469, "high": .1508}
    out = {}
    for name, centre in windows.items():
        passed = spectra[abs(labels-centre) < .0005]
        out[name] = (v, passed.conj().T@passed)
    return out


def bank(rng, pair, orders_ab, flags, channel=None, marked=False):
    """Keep the incoming lines, meter, exit and order counts separate."""
    rho = np.outer(pair, pair)
    if channel is not None:
        v, gram = channel
        rho = v@((v.T@rho@v)*gram.real)@v.T
    keep = float(np.trace(rho))
    left, right = orders_ab
    plus = (left+right)/2
    minus = (left-right)/2
    bright = np.trace(plus@rho@plus.T)
    dark = np.trace(minus@rho@minus.T)
    total = float(bright+dark)
    if marked:
        # A copy of the first leaf current makes the two order amplitudes orthogonal.
        dark = (np.trace(left@rho@left.T)+np.trace(right@rho@right.T))/4
    p = float(np.clip(dark/total, 0., 1.))
    retained = int(rng.binomial(SHOTS, min(1., keep)))
    passed = int(rng.binomial(retained, total/keep))
    hits = int(rng.binomial(passed, p))
    # Independent angular banks stop after the meter and use the same return test.
    angular = []
    for flag in flags:
        n = int(rng.binomial(SHOTS, min(1., keep)))
        k = int(rng.binomial(n, np.clip(np.trace(flag@rho)/keep, 0, 1)))
        angular.append([n, k])
    return dict(keep=keep, complete=total, dark_probability=p, retained=retained,
                passed=passed, dark=hits, singlets=angular,
                radius=sqrt(log(256/.01)/(2*passed))+1e-8)


def run():
    rng = np.random.default_rng(SEED)
    rate, v, u = source()
    starts = 2**58
    b = int(rng.binomial(starts, rate))
    h = int(rng.binomial(b, rate))
    a = int(rng.binomial(h, 1/comb(12, 6)))
    left_right = orders()
    flags = singlet((1, 3)), singlet((1, 2))
    paired = np.kron(v, u)
    settings = channels()
    rows = {name: bank(rng, paired, left_right, flags, channel)
            for name, channel in settings.items()}
    rows["same"] = bank(rng, np.kron(v, v), left_right, flags)
    rows["turned"] = bank(rng, paired, left_right, flags)
    rows["recorded"] = bank(rng, paired, left_right, flags, settings["middle"], True)
    return dict(seed=SEED, bridge=opening(), source=[starts, b, h, a], single=rate,
                attempts=SHOTS, bins=BINS, rows=rows)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
