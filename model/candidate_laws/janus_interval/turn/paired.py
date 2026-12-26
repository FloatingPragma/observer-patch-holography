"""Compare the two readings of a single Janus word against passive controls."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import stationary
from . import echo, orientation, reading, rule, transfer, trial

RECORD = Path(__file__).with_name("paired.json")


def local(log):
    return "0" + "".join(str(int(orientation.parity(a.reply, b.reply) < 0))
                         for a, b in zip(log[:-2], log[1:-1], strict=True))


def direct(log):
    records = [(), ()]
    for a, b in zip(log[1:-1], log[2:], strict=True):
        prior = dict(a.received)
        records.append(tuple((j, orientation.parity(prior[j], word)) for j, word in b.received))
    return records


def equivalent(books, passive):
    for log, control in zip(books, passive, strict=True):
        for a, b in zip(log[:-1], control[:-1], strict=True):
            for p, q in zip(a.reply, b.reply, strict=True):
                assert p.x == q.x and rule.signed(p) == rule.signed(q)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals, controls = sha256(), sha256(), sha256()
    count = 0

    def baseline(seed, x):
        books = rule.settle(1, seed, x)
        check(books, near)
        controls.update(encoded(books))
        return books

    def run(seed, x, source=None, wait=None):
        nonlocal count
        devices = [orientation.Instrument(h == source, wait if h in echo.HOMES and h != source else None)
                   for h in range(80)]
        books = rule.settle(1, seed, x, instruments=devices)
        check(books, near)
        if source is not None:
            receiver = next(h for h in echo.HOMES if h != source)
            assert devices[receiver].trigger == 6
        marks = stationary.arrivals(books[43], 42)
        assert len(marks) == 12 and marks == stationary.arrivals(books[45], 42)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        count += 1
        return books

    pilot = {h: run(14884999, transfer.CASES[0], h)[h] for h in echo.HOMES}
    settings = {}
    for seed in range(14885000, 14885003):
        for i, x in enumerate(transfer.CASES):
            control = baseline(seed, x)
            quiet = run(seed, x)
            equivalent(quiet, control)
            assert all(local(log) == "0"*12 for log in quiet)
            for h in echo.HOMES:
                for wait in echo.WAITS:
                    books = run(seed, x, h, wait)
                    equivalent(books, control)
                    log = books[h]
                    data = local(log)
                    t = echo.detect(local(pilot[h])[:11], data[:11])
                    first = echo.detect(direct(pilot[h])[:11], direct(log)[:11])
                    counts = trial.actions(log)
                    row = [i, h, wait, data, t, first,
                           None if t is None else sum(counts[4:t]),
                           None if first is None else sum(counts[4:first-1])]
                    assert settings.setdefault((i, h, wait), row) == row

    exclusions = Counter()
    x = transfer.CASES[-1]
    for seed in range(14883000, 14883072):
        books = run(seed, x, 43, 2)
        equivalent(books, baseline(seed, x))
        log = books[43]
        assert echo.detect(local(pilot[43])[:11], local(log)[:11]) == 10
        assert sum(trial.actions(log)[4:10]) == 14
        angles = transfer.observe(log)
        for t in (9, 10):
            exclusions[str(t)] += 3 not in reading.possible(*angles[t-1])
    return dict(pilot={str(h): local(log) for h, log in pilot.items()},
                columns="case home wait bits local direct through before".split(),
                settings=list(settings.values()), excluded=exclusions, count=count,
                pages=pages.hexdigest(), journals=journals.hexdigest(), controls=controls.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
