"""What the complete stream of incoming comparisons says about a delayed return."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import bit, check, encoded, neighbours
from . import orientation, returns, rule

RECORD = Path(__file__).with_name("late.json")


def rings(near, source):
    reached = {source}
    layer = reached
    for _ in range(3):
        layer = {j for i in layer for j in near[i]} - reached
        reached = reached | layer
        yield sorted(layer)


def profile(near, x):
    return [x[i] ^ x[a] ^ x[b] ^ x[c] for i, (a, b, c) in enumerate(near)]


def responses(near, k, source, relay, start, distance):
    """Changes relative to opening. Integer bit positions are independent tests."""
    rows = [[0]*len(near)]*4
    for t in range(1, 12):
        a, b, c, d = rows[-4:]
        step = []
        for i, contacts in enumerate(near):
            v = c[i] ^ k[i]
            for j in contacts:
                v ^= (d[i]^d[j]) ^ ((b[i]^b[j]^a[i]^a[j]) & (b[i]^b[j]^c[i]^c[j]))
            if t == start:
                v ^= source[i]
            if t == start + 6 - distance:
                v ^= relay[i]
            step.append(v)
        rows.append(step)
    return rows[3:]


def identify(near, h, start, log):
    inputs = {i: bit(word) for entry in log for i, word in entry.new}
    k = profile(near, inputs)
    observed = [dict(record) for record in returns.incoming(log)]
    empty = [0]*len(near)
    quiet = responses(near, k, empty, empty, start, 2)
    src = empty.copy()
    src[h] = 1
    options = []
    _, short, long = rings(near, h)
    for d, group in [(2, short), (3, long)]:
        for j in group:
            reply = empty.copy()
            reply[j] = 1
            rows = responses(near, k, src, reply, start, d)
            if all((observed[t][i] < 0) == (quiet[t-1][i] ^ rows[t-1][i])
                   for t in range(2, len(log)) for i in near[h]):
                options.append((d, j))
    return options


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    from .transfer import OPENINGS

    near = neighbours(1)
    pages, journals = sha256(), sha256()
    outcomes = []
    for case, x in enumerate(OPENINGS[:2]):
        for start in range(1, 6):
            result = Counter()
            for seed in range(14887000, 14887003):
                logs = []
                for relay, wait in [(12, 2), (15, 0)]:
                    devices = [orientation.Instrument(i == 0, wait if i == relay else None, start)
                               for i in range(80)]
                    books = rule.settle(1, seed, x, instruments=devices)
                    check(books, near)
                    pages.update(encoded(books))
                    journals.update(sha256(repr(books).encode("ascii")).digest())
                    logs.append(books[0])
                    options = identify(near, 0, start, books[0])
                    result[str(relay)] += len({d for d, _ in options}) == 1
                    assert (2 if wait else 3, relay) in options
                result["identical"] += logs[0] == logs[1]
            outcomes.append([case, start, result["identical"], result["12"], result["15"]])
    return dict(pages=pages.hexdigest(), journals=journals.hexdigest(),
                columns="case start same_book resolved_12 resolved_15".split(), rows=outcomes)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
