"""One lower per accepted copy. Reconstruct the correspondence of adjacent stop packets."""

from math import comb
import json

import numpy as np

from . import alignment as a, contact

FALSE = 8*2*(len(a.OPTIONS)**2-1)
DEN = 8_000_000


def witnesses(table, offsets, stride):
    """Integer lower bound on the rejection exponent of every wrong assignment."""
    # The four-arm mixture has both yes and no probability at least |T|/4.
    allowance = contact.end_budget(table[0], table[2])
    floor = np.maximum(0, 2*abs(table[:, :, 0])-allowance-2)
    positions = np.arange(a.TRAIN)
    rows = np.array([start+step*positions for start, step in a.OPTIONS])
    left = a.START-offsets[0]+np.repeat(rows, len(rows), axis=0)
    middle = np.broadcast_to(a.START+stride*positions, left.shape)
    right = a.START-offsets[1]+np.tile(rows, (len(rows), 1))
    # A home may witness failure only if its true stop differs from both others.
    single = np.maximum.reduce([
        floor[0, left]*((left != middle) & (left != right)),
        floor[1, middle]*((middle != left) & (middle != right)),
        floor[2, right]*((right != middle) & (right != left))])
    # Disjoint triples avoid reusing any stop's random draws, even at another home.
    which = np.arange(len(left))
    used = np.zeros((len(left), 241), dtype=bool)
    scores = np.zeros(len(left), dtype=np.int64)
    for choice in np.argsort(-single, axis=1, kind="stable").T:
        x, y, z = [v[which, choice] for v in (left, middle, right)]
        free = ~(used[which, x] | used[which, y] | used[which, z])
        scores += single[which, choice]*free
        for stop in (x, y, z):
            used[which, stop] |= free
    actual = [a.OPTIONS.index((offset, stride)) for offset in offsets]
    scores = scores.reshape(len(rows), len(rows))
    if scores[tuple(actual)] != 0:
        raise ValueError("True match would be rejected")
    scores[tuple(actual)] = np.iinfo(np.int64).max
    i, j = np.unravel_index(scores.argmin(), scores.shape)
    return int(scores[i, j]), (a.OPTIONS[i], a.OPTIONS[j])


def budget(data, base):
    bounds = []
    for group, row in zip(data["groups"], base, strict=True):
        table = a.packets(group)
        bounds.append([witnesses(table, row["offsets"], stride) for stride in (1, 2)])
    minimum = min(strength for group in bounds for strength, _ in group)
    if minimum <= 0 or 8**16 <= 100*FALSE*3**16:
        raise ValueError("Insufficient independent witnesses")
    return (16*DEN+minimum-1)//minimum, bounds


def record(table, trials, rng, mode):
    """Generate bit masks for fresh triples. The bit position is the copy ordinal."""
    clean, _, _ = contact.paired(table)
    if mode == "biased":
        chances = abs(clean[[0, 2], :, 0])/DEN
    elif mode == "uniform":
        chances = np.full((2, 241), 1/3)
    elif mode == "frozen":
        chances = np.zeros((2, 241))
    else:
        raise ValueError(mode)
    if np.max(chances.sum(axis=0)) > 1:
        raise ValueError("Incompatible endpoint probabilities")
    data = np.empty((3, 241), dtype=object)
    full = (1 << trials)-1
    for j, (first, last) in enumerate(chances.T):
        draw = rng.random(trials)
        left = int.from_bytes(np.packbits(draw < first, bitorder="little"), "little")
        right = int.from_bytes(np.packbits(draw >= 1-last, bitorder="little"), "little")
        data[:, j] = left, full ^ left ^ right, right
    return data


def matches(strips, trials):
    """Use only the three local bit strings and the retained order within each packet."""
    left, middle, right = strips
    full = (1 << trials)-1
    results = []
    for x, v in a.OPTIONS:
        first = left[x:x+a.TRAIN*v:v]
        if any(p & q for p, q in zip(first, middle, strict=True)):
            continue
        required = [full ^ p ^ q for p, q in zip(first, middle, strict=True)]
        for y, w in a.OPTIONS:
            indices = range(y, y+a.TRAIN*w, w)
            if not all(right[t] == value for t, value in zip(indices, required, strict=True)):
                continue
            # At two distinct rows every home must show enough variation.
            # Condition on all counts before using any within-stop order.
            informative = 0
            for triplet in zip(first, middle, required, strict=True):
                if all(comb(trials, word.bit_count()) > 100*FALSE for word in triplet):
                    informative += 1
                    if informative == 2:
                        break
            results.append(((x, v), (y, w), informative == 2))
    return results


def score(data, offsets, stride, trials):
    strips = a.windows(data, offsets, stride)
    result = matches(strips, trials)
    # Rotate the right home's copy ordinals by one within each packet.
    shifted = np.array([((p << 1) & ((1 << trials)-1)) | (p >> (trials-1))
                        for p in strips[2]], dtype=object)
    damaged = len(matches((*strips[:2], shifted), trials))
    if len(result) != 1:
        return dict(matches=len(result), damaged=damaged)
    (x, v), (y, w), certified = result[0]
    passed = 0
    for n in range(a.TRAIN, a.TRAIN+a.HELD):
        ia = a.START-offsets[0]+x+v*n
        ib = a.START-offsets[1]+y+w*n
        if max(ia, ib) >= data.shape[1]:
            continue
        left, right = data[0, ia], data[2, ib]
        predicted = ((1 << trials)-1) ^ left ^ right
        if not (left & right) and predicted == data[1, a.START+stride*n]:
            passed += 1
    return dict(matches=1, correct=(x, y, v, w) == (*offsets, stride, stride),
                certified=certified, held=passed, damaged=damaged)


def replay(dataset):
    original = a.run(dataset)
    copies, rows = budget(dataset, original)
    rng = np.random.default_rng(2026121502)
    examples = {}
    for mode, n in (("biased", copies), ("uniform", 64), ("frozen", 64)):
        bank = []
        for row, group in zip(original, dataset["groups"], strict=True):
            bits = record(a.packets(group), n, rng, mode)
            bank.append([score(bits, row["offsets"], stride, n) for stride in (1, 2)])
        examples[mode] = bank
    return dict(copies=copies, rows=rows, controls=examples)


if __name__ == "__main__":
    print(json.dumps(replay(json.loads(a.TRACE.read_bytes())), indent=2))
