"""Predict the incoming comparison under a silent relay using already delivered copies."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from ..tail import reader
from . import orientation, rule, trial

RECORD = Path(__file__).with_name("returns.json")
SOURCES = (0, 3, 10, 17, 26, 38, 51, 72)


def incoming(log):
    records = [(), ()]
    for a, b in zip(log[1:-1], log[2:], strict=True):
        prior = dict(a.received)
        records.append(tuple((j, orientation.parity(prior[j], word)) for j, word in b.received))
    return records


def predicted(near, source, t, seen, fill):
    # Only the binary calculation uses the supplied contact chart.
    x = [seen.get(i, fill) for i in range(len(near))]
    profile = sum(((x[i]+sum(x[j] for j in contacts)) % 2) << i
                  for i, contacts in enumerate(near))
    quiet = reader.trace(near, profile, None, 0)[t-1]
    pulse = reader.trace(near, profile, source, 1 << 3)[t-1]
    return {j: quiet[j] ^ pulse[j] for j in near[source]}


def detect(near, source, log):
    seen = {}
    for t in range(1, 11):
        seen.update((j, bit(word)) for j, word in log[t-1].new)
        if t <= 4:
            continue
        expected = predicted(near, source, t, seen, 0)
        assert expected == predicted(near, source, t, seen, 1)
        prior = dict(log[t-1].received)
        changed = sum((orientation.parity(prior[j], word) < 0) != expected[j]
                      for j, word in log[t].received)
        if changed:
            return t, changed
    return None, 0


def routes(near, source):
    reached = {source}
    layer = Counter({source: 1})
    for d in range(1, 4):
        new = Counter()
        for i, n in layer.items():
            for j in near[i]:
                if j not in reached:
                    new[j] += n
        reached.update(new)
        layer = new
        if d == 2:
            for wait in (None, 0, 1, 2):
                yield min(layer), d, 1, wait
        if d == 3:
            for paths in (1, 2):
                yield min(h for h, n in layer.items() if n == paths), d, paths, 0


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    results = Counter()
    turns = {}
    for i, source in enumerate(SOURCES):
        for seed in range(14886000+10*i, 14886002+10*i):
            passive = None
            for relay, d, paths, wait in routes(near, source):
                devices = [orientation.Instrument(h == source, wait if h == relay else None)
                           for h in range(80)]
                books = rule.settle(1, seed, instruments=devices)
                check(books, near)
                t, multiplicity = detect(near, source, books[source])
                trigger = next((r, signals) for r, signals in enumerate(incoming(books[relay]))
                               if any(v < 0 for _, v in signals))
                assert trigger[0] == devices[relay].trigger == 4+d
                assert sum(v < 0 for _, v in trigger[1]) == paths
                counts = trial.actions(books[source])
                if passive is None:
                    passive = counts
                assert counts == passive
                if wait is None:
                    assert t is None and not multiplicity
                else:
                    assert t == 4+2*d+wait and multiplicity == paths
                    if t == 10:
                        turns.setdefault(str(seed), []).append(sum(counts[4:t-1]))
                results[f"{d}_{paths}_{wait}"] += 1
                pages.update(encoded(books))
                journals.update(sha256(repr(books).encode("ascii")).digest())
    return dict(pages=pages.hexdigest(), journals=journals.hexdigest(),
                settings=results, tied=turns)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
