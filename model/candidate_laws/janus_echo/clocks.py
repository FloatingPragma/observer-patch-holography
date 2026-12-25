"""Two disjoint patches find phase using fresh signs only."""

from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from . import law, reader, trial

FIRST = 14388000
COUNT = 128
RECORD = Path(__file__).with_name("clocks.json")


def addresses(mask):
    return tuple(i for i in range(mask.bit_length()) if mask >> i & 1)


def kernel(level, h, radius, index):
    """Basis of detector masks confined to a specified contact radius."""
    near = law.network.levels()[level][0].across.tolist()
    rows = reader.forecast(level)[1][index]
    pivots = {}
    found = []
    for j, d in enumerate(reader.distances(near, h)):
        if d > radius:
            continue
        row = rows[j]
        mask = 1 << j
        while row:
            bit = row.bit_length() - 1
            if bit not in pivots:
                pivots[bit] = row, mask
                break
            v, s = pivots[bit]
            row ^= v
            mask ^= s
        if not row:
            found.append(mask)
    return found


@cache
def detector(h):
    (v,) = kernel(1, h, 4, 2)
    a = 0
    for j in addresses(v):
        a ^= reader.forecast(1)[1][1][j]
    return addresses(v), addresses(a)


def cycle(a, b):
    p, q = (a, b), (b, a ^ b)
    return p, q, (0, 0), q, p


@cache
def lookup(single):
    table = {}
    for a, b in product((0, 1), repeat=2):
        word = cycle(a, b)
        for start in range(5 if a or b else 1):
            pairs = (word + word)[start : start + 5]
            key = tuple(x for x, _ in pairs[:4]) if single else pairs[:2]
            assert key not in table
            table[key] = (start if a or b else None, (pairs + pairs)[2:7])
    assert len(table) == 16
    return table


def decode(sequence, single=False):
    return lookup(single)[sequence]


def read(books, h, start, stagger=False):
    left, right = detector(h)
    first = min(left + right)

    def parity(group, r):
        return (
            sum(
                law.field(books[i][r + int(stagger and i == first)].reply) < 0
                for i in group
            )
            % 2
        )

    return tuple((parity(left, r), parity(right, r)) for r in range(start, start + 7))


def tally(stats, books, starts, arm):
    phases = []
    for h, start in zip((0, 58), starts, strict=True):
        window = read(books, h, start, arm == "stagger")
        phase, future = decode(window[:2])
        single, _ = decode(tuple(x for x, _ in window[:4]), True)
        score = stats[str(h)]
        score["single_agrees"] += int(single == phase)
        score["forecasts"] += int(future == window[2:])
        if phase is not None:
            score["active"] += 1
            score["correct"] += int(phase == start)
            score["active_perfect"] += int(future == window[2:])
        phases.append(phase)
    if None not in phases:
        stats["both"] += 1
        stats["matched"] += int(
            (phases[1] - phases[0]) % 5 == (starts[1] - starts[0]) % 5
        )


def empty():
    return dict(
        both=0,
        matched=0,
        **{
            str(h): dict(
                active=0, correct=0, forecasts=0, active_perfect=0, single_agrees=0
            )
            for h in (0, 58)
        }
    )


def run():
    assert not set(sum(detector(0), ())) & set(sum(detector(58), ()))
    stats = {arm: empty() for arm in ("echo", "still", "free", "stagger")}
    digests = {arm: sha256() for arm in ("echo", "still", "free")}
    graph = law.network.levels()[1][0].across.tolist()
    for i in range(COUNT):
        starts = i % 5, (i // 5) % 5
        for arm, digest in digests.items():
            books = law.settle(1, FIRST + i, arm, order=i % 3)
            trial.check(books, graph, 1)
            digest.update(trial.encoded(trial.cube(books)))
            tally(stats[arm], books, starts, arm)
            if arm == "echo":
                tally(stats["stagger"], books, starts, "stagger")
    return dict(
        first=FIRST,
        count=COUNT,
        stats=stats,
        pages={arm: d.hexdigest() for arm, d in digests.items()},
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the journal checks")
    print(json.dumps(run()))
