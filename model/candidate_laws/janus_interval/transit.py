"""Separate a receiver reading from differences requiring two releases."""

from hashlib import sha256
import json
from pathlib import Path

from ..janus_carry.reader import signals
from ..janus_carry.trial import check, encoded, neighbours
from ..janus_echo.reader import distances
from . import law, reader, trial

RECORD = Path(__file__).with_name("transit.json")
SEED = 14808000


def route(near, start, end):
    remaining = distances(near, end)
    path = [start]
    while path[-1] != end:
        i = path[-1]
        j, = (h for h in near[i] if remaining[h] == remaining[i]-1)
        path.append(j)
    return path


def local(log):
    return "".join("1" if law.field(item.reply) < 0 else "0" for item in log if item.reply)


def directions(log):
    return [law.signed(p) for item in log if item.reply for p in item.reply]


def choices(log):
    return "".join(
        "S" if reader.select(prev.reply, entry.received) == "short" else "L"
        for prev, entry in zip(log, log[1:]) if entry.reply
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    path = route(near, 0, 69)
    pages, journals = sha256(), sha256()
    data = {}
    reference = []
    differences = []
    for name, background in (("plain", 0), ("pair", (1 << 6) | (1 << 9)), ("single", 1 << 6)):
        data[name] = []
        columns = []
        for probe in (0, 1):
            launch = background | probe
            books = law.settle(1, SEED, order=SEED%3, launch=launch)
            check(books, near)
            trial.verify_field(books, near, launch)
            columns.append(signals(books))
            endpoints = [(local(books[h]), directions(books[h])) for h in (0, 69)]
            if name == "plain":
                reference.append(endpoints)
            if name == "pair":
                assert endpoints == reference[probe]
            path_choices = "".join(choices(books[h])[i] for i, h in enumerate(path[1:]))
            data[name].append(dict(
                receiver=local(books[69]), response=choices(books[69]), path=path_choices
            ))
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())
        differences.append([a ^ b for a, b in zip(*columns, strict=True)])
    assert differences[0] == differences[1] == differences[2]
    return dict(seed=SEED, path=path, outcomes=data, pages=pages.hexdigest(),
                journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
