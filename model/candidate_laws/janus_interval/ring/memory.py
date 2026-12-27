"""Fresh angular tests of the finite memory. Forecast by counting return paths."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from math import comb
from pathlib import Path

from ...janus_carry.trial import encoded, neighbours
from . import law, reader, trial

RECORD = Path(__file__).with_name("memory.json")


def center(values):
    return sum(x*Fraction(comb(2*k, k), 4**k) for k, x in enumerate(values[::-2]))


def score(near, atlas, books, mode, stats):
    rings, faces, index = atlas
    first = reader.initial(near, rings, [reader.launch(log) for log in books])
    later = reader.forecast(faces, first, 5, "wave")[1:]
    positions = list(zip(*later, strict=True))
    measured = {}
    for h, log in enumerate(books):
        ids = [index[h, j] for j in near[h]]
        slots = reader.slots(near, h, [len(rings[f]) for f in ids])
        bins = [[Fraction()] for _ in ids]
        counts = list(reader.calibrate(log))
        for t in (4, 6, 8, 10, 12):
            length = t//2-1
            for k, x in enumerate(reader.measure(log, t, slots)):
                bins[k] = law.split(bins[k], x)
                assert bins[k][length] == center(positions[ids[k]][:length])
                measured[ids[k], length] = bins[k][length]
                stats["places"] += 1
            if t not in (8, 10):
                continue
            stats["readings"] += 1
            shifts = {}
            for name, read in (("split", center), ("retain", sum), ("instant", lambda v: v[-1])):
                a, b = [read(positions[f][:length]) for f in ids[:2]]
                shifts[name] = (a > b)-(a < b)
            shifts.update(still=0, opposite=-shifts[mode])
            for name, shift in shifts.items():
                allowed = reader.comparison(log[t].reply, log[0].reply.word, counts[t-1],
                                            shift, stats if name == mode else None)
                stats[name+"_different"] += shift != shifts[mode]
                stats[name+"_excluded"] += not allowed
                if name == mode:
                    assert allowed
    for f, row in enumerate(faces):
        assert measured[f, 4]+measured[f, 2]/2 == sum(
            2*measured[g, 3]-measured[g, 1] for g in row)/len(row)


def collect():
    if not __debug__:
        raise RuntimeError("Enable the settlement checks")
    near = neighbours(1)
    atlas = reader.surface(near)
    pages, payloads, journals = sha256(), sha256(), sha256()
    results = {"split": Counter(), "instant": Counter()}
    for seed in range(14898000, 14898048):
        active = law.settle(1, seed, memory=True)
        if seed == 14898000:
            for order in range(3):
                assert active == law.settle(1, seed, memory=True, order=order)
        arms = {"split": active}
        if seed < 14898008:
            other = arms["instant"] = law.settle(1, seed)
            for log, control in zip(active, other, strict=True):
                assert log[:8] == control[:8]
                assert list(reader.calibrate(log)) == list(reader.calibrate(control))
                assert all(a.reply.pulses == b.reply.pulses
                           for a, b in zip(log[:-1], control[:-1], strict=True))
        for mode, books in arms.items():
            ordinary, _ = trial.custody(books, near, payloads)
            pages.update(encoded(ordinary))
            journals.update(sha256(repr(books).encode("ascii")).digest())
            score(near, atlas, books, mode, results[mode])
    return dict(results, pages=pages.hexdigest(), traffic=payloads.hexdigest(),
                journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
