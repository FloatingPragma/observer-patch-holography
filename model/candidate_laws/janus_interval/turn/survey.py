"""Two blinded surveys and held pulse tests from every home."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from ...janus_carry.trial import bit, check, encoded, neighbours
from ..tail import reader
from . import chart, orientation, paired, returns, rule, shared

RECORD = Path(__file__).with_name("survey.json")


def forecast(near, source, opening):
    # First arrivals depend on the parity of shortest paths to each direct peer.
    distance, odd = {source: 0}, {source: 1}
    queue = [source]
    for i in queue:
        for j in near[i]:
            if j not in distance:
                queue.append(j)
                distance[j] = distance[i]+1
                odd[j] = 0
            if distance[j] == distance[i]+1:
                odd[j] ^= odd[i]
    fronts = [(distance[i]+1, sum(odd[j] for j in row if distance[j] == distance[i]-1))
              for i, row in enumerate(near)]
    k = sum(((opening[i]+sum(opening[j] for j in row)) % 2) << i
            for i, row in enumerate(near))
    quiet = reader.trace(near, k, None, 0)
    pulse = reader.trace(near, k, source, 1)
    words = ["".join(str(a[i] ^ b[i]) for a, b in zip(quiet, pulse, strict=True))
             for i in range(len(near))]
    return fronts, words


def held(run, near, order, start):
    results = Counter()
    for source in range(len(near)):
        devices = [orientation.Instrument(i == source, start=1) for i in range(len(near))]
        books = run(start+source, instruments=devices)
        h = order.index(source)
        fronts, words = forecast(near, h, [bit(books[i][0].reply) for i in order])
        for i, name in enumerate(order):
            assert paired.local(books[name]) == words[i]
            results["words"] += 1
            if i == h:
                continue
            t, count = fronts[i]
            seen = [sum(v < 0 for _, v in row) for row in returns.incoming(books[name])]
            assert not any(seen[:t]) and seen[t] == count
            results[f"front_{count}"] += 1
            if not count:
                results["later" if any(seen[t+1:]) else "absent"] += 1
    return results


def collect(level):
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    physical = neighbours(level)
    size = len(physical)
    order = list(range(size))
    Random(14891999).shuffle(order)
    pages, journals = sha256(), sha256()
    count = 0

    def run(seed, x=None, **options):
        nonlocal count
        logs = rule.settle(level, seed, x, "shared", **options)
        check(logs, physical)
        pages.update(encoded(logs))
        journals.update(sha256(repr(logs).encode("ascii")).digest())
        count += 1
        return logs

    def survey(seed, x=None):
        logs = run(seed, x)
        return [chart.report(logs[i], x is None) for i in order]

    union = Counter()
    sizes = []
    for index, x in enumerate(shared.openings(physical)):
        start = 14892000 + 1000*level + 100*index
        panel = [survey(start+i, x) for i in range((52, 24)[level])]
        pairs = chart.partners(panel)
        sizes.append(len(pairs))
        union.update(pairs)

    panel = [survey(14894000+200*level+i) for i in range(96)]
    options = [list(chart.triples(panel, i)) for i in range(size)]
    def histogram(values):
        return [[value, count] for value, count in sorted(Counter(values).items())]

    result = dict(pair_sizes=sizes, multiplicity=histogram(union.values()),
                  alternatives=histogram(map(len, options)))
    if all(len(row) == 1 for row in options):
        near = [row[0] for row in options]
        result["faces_and_euler"] = chart.surface(near)
        result["held"] = held(run, near, order, 14895000 + 200*level)
        # Compare with the concealed chart only after making the predictions.
        edges = {(i, j) for i, row in enumerate(near) for j in row if i < j}
        result["agree"] = set(union) == edges
        result["correct"] = all({order[j] for j in row} == set(physical[order[i]])
                                for i, row in enumerate(near))
    return dict(result, pages=pages.hexdigest(), journals=journals.hexdigest(), count=count)


if __name__ == "__main__":
    print(json.dumps([collect(0), collect(1)], indent=2))
