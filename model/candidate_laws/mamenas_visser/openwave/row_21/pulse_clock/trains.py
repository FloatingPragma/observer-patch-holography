"""Ternary SWAP rails carrying independent serials on an actual scheduled wire."""

from collections import Counter
from itertools import pairwise
import math

import numpy as np

from ..radar_frames import rail

N = 192
BANK = 18
WIDTH = 9
FIRST = -118
LAST = 48
BOUND = 32
POWERS = 1 << np.arange(WIDTH)
SEEDS = (212511, 212512)


def transmitted(words, valid, rng, *, cut=False):
    """Decode through both received rail banks; a single undecoded bit erases the packet."""
    bits = (words[:, None] & POWERS) != 0
    # On each bit one pure crossed stock is orthogonal and its dark partner is identical.
    minus = rng.binomial(BANK, 0 if cut else 0.5, bits.shape)
    zero, one = np.where(bits, 0, minus), np.where(bits, minus, 0)
    read = rail.decode_rails(zero, one)
    accepted = valid & (read >= 0).all(axis=1)
    delivered = np.sum(np.maximum(read, 0) * POWERS, axis=1)
    return delivered, accepted, int((~accepted & valid).sum())


def receive(stops, rng, emitter_marks):
    """March each source packet one native edge per epoch and tap the scheduled stop cells."""
    path = rail.geodesic()
    taps = {event: {} for event in stops}
    logs = []
    for field, direction in enumerate((1, -1)):
        start = -BOUND * direction
        offset = rng.integers(10, 200, N)
        tagwords = [int(v) for v in np.bincount(offset, minlength=200)]
        emitted, edges, erasures, decoded = 0, 0, 0, 0
        examples = []
        counter = offset.copy()
        # Both physical sources run for the entire calendar, independent of the listening stops.
        for launch, mark in zip(range(FIRST, LAST + 1), emitter_marks[field], strict=True):
            if not mark:
                continue
            emitted += 1
            word = counter.copy()
            counter += 1
            if word.max() >= 1 << WIDTH:
                raise ValueError("emitter counter wrapped")
            truth = word.copy()
            good = np.ones(N, bool)
            last = len(path) - 1
            for hop in range(last + 1):
                point = (launch + hop, start + direction * hop)
                if point in taps:
                    if np.any(word[good] != truth[good]):
                        raise ArithmeticError("accepted rail word changed its serial")
                    taps[point][field] = (word.copy(), good.copy())
                    decoded += int(good.sum())
                if hop < last:
                    prior = int(good.sum())
                    word, good, lost = transmitted(word, good, rng)
                    edges += 1
                    erasures += lost
                    if point[0] == 0 and len(examples) < 5:
                        a = point[1] + BOUND
                        examples.append(
                            {
                                "native_ports": [path[a], path[a + direction]],
                                "seen": prior,
                                "new_erasure": lost,
                                "accepted": int(good.sum()),
                            }
                        )
        logs.append(
            {
                "side": field,
                "native_emitter": path[start + BOUND],
                "initial_counter_histogram": tagwords,
                "recorded_emissions": emitted,
                "directed_hop_banks": edges,
                "erased_packet_hops": erasures,
                "valid_taps": decoded,
                "hop_examples": examples,
            }
        )
    if any(set(t) != set((0, 1)) for t in taps.values()):
        raise ValueError("a declared stop is uncovered")
    return taps, logs


def local_pair(tap):
    return np.stack([tap[side][0] for side in (0, 1)], axis=1), tap[0][1] & tap[1][1]


def elapsed(before, after, how="geometric"):
    """The complete local hand. Its only inputs are two authenticated incoming word pairs."""
    u, v = map(int, np.subtract(after, before))
    if u * v < 0:
        raise ValueError("incomparable clock stops")
    if how == "arithmetic":
        return (u + v) / 2
    if how != "geometric":
        raise ValueError(how)
    return math.copysign(math.sqrt(u * v), u + v)


def read(tap, baseline, how="geometric", mask=None):
    now, ok = local_pair(tap)
    zero, ok0 = local_pair(baseline)
    good = ok & ok0
    if mask is not None:
        good &= mask
    pairs = Counter(tuple(map(int, p)) for p in (now - zero)[good])
    if not pairs:
        raise ValueError("missing a required incoming record")
    if len(pairs) != 1:
        raise ArithmeticError("valid receivers did not agree on the counts")
    pair, count = next(iter(pairs.items()))
    examples = [
        {"trial": int(i), "baseline": zero[i].tolist(), "at_stop": now[i].tolist()}
        for i in np.flatnonzero(good)[:3]
    ]
    return elapsed((0, 0), pair, how), {
        "serial_differences": list(pair),
        "accepted": count,
        "starts": N,
        "local_word_examples": examples,
    }


def carry_bits(frame, start, stop, rng, offset=0):
    bits = rng.integers(0, 2, N)
    good = np.ones(N, bool)
    sites = [rail.position(frame, t) + offset for t in range(start, stop + 1)]
    seen = {start: good.copy()}
    for t, (a, b) in enumerate(pairwise(sites), start + 1):
        rail.pass_word(bits, good, (a, b), rng)
        seen[t] = good.copy()
    return bits, seen
