"""Check the deliveries, then ask what the launch predicts about later local responses."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from ..turn import rule
from . import law, reader

RECORD = Path(__file__).with_name("results.json")


def bare(books):
    return tuple(tuple(e._replace(
        reply=e.reply.word if e.reply else None,
        received=tuple((j, p.word) for j, p in e.received),
        new=tuple((j, p.word) for j, p in e.new),
    ) for e in log) for log in books)


def custody(books, near, traffic):
    ordinary = bare(books)
    check(ordinary, near)
    count = 0
    for t, column in enumerate(zip(*books, strict=True)):
        for e in column:
            assert all(not p.pulses for _, p in e.new)
            if t:
                assert all(p == books[j][t-1].reply for j, p in e.received)
            if e.reply:
                traffic.update(e.reply.pulses)
                count += 3*len(e.reply.pulses)
    return ordinary, count


def difference(column, i, j):
    return int(column[i] > column[j])-int(column[i] < column[j])


def score(near, atlas, books, mode, stats):
    rings, faces, index = atlas
    steps = (len(books[0])-3)//2
    inputs = reader.initial(near, rings, [reader.launch(log) for log in books])
    predictions = {name: reader.forecast(faces, inputs, steps, name)
                   for name in ("wave", "return", "mean")}
    expected = predictions[mode]
    for h, log in enumerate(books):
        row = near[h]
        ids = [index[h, j] for j in row]
        ports = reader.slots(near, h, [len(rings[f]) for f in ids])
        counts = list(reader.calibrate(log))
        for s in range(1, steps+1):
            t = 2*s+2
            for value, f in zip(reader.measure(log, t, ports), ids, strict=True):
                assert value == expected[s][f]
                stats["launch" if s == 1 else "forecast"]["places"] += 1
            if t == len(log)-1:
                continue
            group = stats["launch" if s == 1 else "forecast"]
            group["readings"] += 1
            shifts = {key: difference(x[s], *ids[:2]) for key, x in predictions.items()}
            shifts.update(still=0, opposite=-shifts[mode])
            for key, shift in shifts.items():
                group[key+"_different"] += shift != shifts[mode]
                allowed = reader.comparison(log[t].reply, log[0].reply.word, counts[t-1],
                                            shift, group if key == mode else None)
                group[key+"_excluded"] += not allowed
                if key == mode:
                    assert allowed


def collect(level):
    if not __debug__:
        raise RuntimeError("Enable the settlement checks")
    near = neighbours(level)
    atlas = reader.surface(near)
    pages, payloads, journals, control = (sha256() for _ in range(4))
    results = {}
    launch = 14896000+1000*level
    for mode, n in (("wave", 32), ("return", 8)):
        stats = {"launch": Counter(), "forecast": Counter()}
        for seed in range(launch, launch+n):
            books = law.settle(level, seed, reflect=mode == "wave")
            plain, pulses = custody(books, near, payloads)
            pages.update(encoded(plain))
            journals.update(sha256(repr(books).encode("ascii")).digest())
            assert stats.setdefault("pulses_per_release", pulses) == pulses
            if mode == "wave" and seed == launch:
                for order in range(3):
                    assert books == law.settle(level, seed, order=order)
            if mode == "wave" and seed < launch+8:
                passive = rule.settle(level, seed, mode="shared")
                check(passive, near)
                control.update(encoded(passive))
                for log, other in zip(plain, passive, strict=True):
                    for a, b in zip(log[:-1], other[:-1], strict=True):
                        assert bit(a.reply) == bit(b.reply)
                        assert [p.q for p in a.reply] == [p.q for p in b.reply]
                        if a.tick < 4 or a.tick % 2:
                            assert a.reply == b.reply
            score(near, atlas, books, mode, stats)
        results[mode] = dict(stats, runs=n)
    return dict(results, pages=pages.hexdigest(), traffic=payloads.hexdigest(),
                journals=journals.hexdigest(), passive=control.hexdigest())


if __name__ == "__main__":
    print(json.dumps([collect(i) for i in (0, 1)], indent=2))
