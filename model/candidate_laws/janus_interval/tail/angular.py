"""Forecast terminal angular readings from passive histories outside their authors."""

from collections import Counter
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import reader as angular
from . import ordinary, passive, reader, rule

RECORD = Path(__file__).with_name("angular.json")
FIRST, COUNT = 14870000, 96


def summary(data):
    n = sum(data.values())
    if not n:
        raise ValueError("No distinguishable observations")
    value = (data.get("same", 0) - data.get("opposite", 0)
             + (data.get("acute", 0) - data.get("obtuse", 0))/sqrt(5))
    return n, value/n, sqrt(2*log(160)/n)


def prediction(near, k, control):
    previous = reader.trace(near, k, None, 0, control)[10]
    return [((k >> i) ^ previous[i] ^ sum(previous[j] for j in contacts)) & 1
            for i, contacts in enumerate(near)]


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    groups = {name: Counter() for name in ("short", "long", "frozen", "immediate")}
    resolution = {label: Counter() for label in ("short", "long")}
    pages, journals = sha256(), sha256()
    for seed in range(FIRST, FIRST+COUNT):
        books = rule.settle(1, seed, None)
        check(books, near)
        a, b = [ordinary.visible(books, side, 10, True) for side in passive.DIRECT[1]]
        k = passive.expand(near, a)
        assert k == passive.expand(near, b) and not a.keys() & b.keys()
        proposal = prediction(near, k, False)
        immediate = prediction(near, k, True)
        for i in sorted(set(range(80)) - a.keys() - b.keys()):
            old, entry = books[i][10:12]
            label = angular.select(old.reply, entry.received)
            assert proposal[i] == (label == "short")
            angle = angular.observe(old.reply, entry.reply)
            groups[label][angle] += 1
            # Retrospective audit. The original prediction used endpoints only.
            p = angular.signed(old.reply[-1])
            mid, end = map(angular.signed, entry.reply[:2])
            audit = resolution[label]
            audit["both_straight"] += p == mid == end
            audit["first_opposite"] += angular.angle(p, mid) == "opposite"
            audit["second_opposite"] += angular.angle(mid, end) == "opposite"
            for name, other in (("frozen", k >> i & 1), ("immediate", immediate[i])):
                if proposal[i] != other:
                    groups[name][label+"_"+angle] += 1
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
    return dict(first=FIRST, count=COUNT, groups=groups, resolution=resolution,
                pages=pages.hexdigest(), journals=journals.hexdigest())


def estimates(groups):
    for label in ("short", "long"):
        yield label, *summary(groups[label])
    for name in ("frozen", "immediate"):
        parts = []
        for label in ("short", "long"):
            data = {a: groups[name].get(label+"_"+a, 0)
                    for a in ("same", "opposite", "acute", "obtuse")}
            n, mean, _ = summary(data)
            parts.append((n, n*(mean-5/32)))
        total = parts[0][0]+parts[1][0]
        yield name, total, (parts[0][1]-parts[1][1])/total, sqrt(2*log(160)/total)


if __name__ == "__main__":
    result = collect()
    print(json.dumps(result, indent=2))
    for row in estimates(result["groups"]):
        print(*row)
