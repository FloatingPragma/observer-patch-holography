"""Fit reciprocal question lags, then test on undisclosed field readings."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path
from random import Random

from . import clocks, law, reader, trial

RECORD = Path(__file__).with_name("match.json")


def questions(window):
    # The acquisition labels group copies by contact. Erase them and
    # permute the three incoming streams by content before matching.
    def q(word):
        return tuple(page.q for page in word)

    inbox = {}
    for entry in window[:3]:
        for j, word in entry.received:
            inbox.setdefault(j, []).append(q(word))
    return (
        tuple(q(e.reply) for e in window[:3]),
        tuple(sorted(map(tuple, inbox.values()))),
    )


def lags(own, received):
    return [
        (slot, d)
        for slot, other in enumerate(received)
        for d in range(-2, 3)
        if own[max(0, -d) : min(3, 3 - d)] == other[max(0, d) : min(3, 3 + d)]
    ]


def align(streams, cycles=False):
    pending = {}
    links = {}
    used = set()
    for i, (a, left) in enumerate(streams):
        for j, (b, right) in enumerate(streams[:i]):
            choices = [
                (s, t, u, v)
                for s, u in lags(a, right)
                for t, v in lags(b, left)
                if u + v > 0 and (u - v) % 2 == 0
            ]
            if not choices:
                continue
            if len(choices) > 1:
                if not cycles:
                    raise ValueError("ambiguous")
                pending[i, j] = choices
                continue
            s, t, u, v = choices[0]
            if (j, s) in used or (i, t) in used:
                raise ValueError("reused")
            used.update(((j, s), (i, t)))
            links[i, j] = u, v
    # u = offset[i] - offset[j] + transit. Fix one additive constant.
    offset = {0: 0}
    while True:
        old = len(offset)
        for (i, j), (u, v) in links.items():
            d = (u - v) // 2
            if i in offset:
                offset.setdefault(j, offset[i] - d)
            if j in offset:
                offset.setdefault(i, offset[j] + d)
            if i in offset and offset[i] - offset[j] != d:
                raise ValueError("inconsistent")
        if len(offset) == old:
            break
    if len(offset) != len(streams):
        raise ValueError("disconnected")
    for (i, j), candidates in pending.items():
        valid = [
            (s, t, u, v)
            for s, t, u, v in candidates
            if (j, s) not in used
            and (i, t) not in used
            and u - v == 2 * (offset[i] - offset[j])
        ]
        if len(valid) != 1:
            raise ValueError("unresolved")
        s, t, u, v = valid[0]
        used.update(((j, s), (i, t)))
        links[i, j] = u, v
    latest = max(offset.values())
    return links, tuple(latest - offset[i] for i in range(len(streams)))


def score(signs, skips, groups):
    def pairs(r):
        return tuple(sum(signs[i][r + skips[i]] for i in g) % 2 for g in groups)

    if len(groups) == 1:
        phase, future = clocks.decode(tuple(pairs(r)[0] for r in range(4)), True)
        return phase, future[2][0] == pairs(4)[0]
    phase, future = clocks.decode((pairs(0), pairs(1)))
    return phase, future[:3] == tuple(pairs(r) for r in range(2, 5))


def patch(books, chart, h, seed, start, stats, single, cycles):
    homes = [i for i, d in enumerate(reader.distances(chart, h)) if d <= 4]
    masks = clocks.detector(h)[: 1 if single else 2]
    if not single:
        homes.extend(sorted(set(masks[1]) - set(homes)))
    Random(f"Echo order/{seed}/{h}").shuffle(homes)
    groups = tuple(tuple(homes.index(i) for i in mask) for mask in masks)
    starts = [start + Random(f"Echo offset/{seed}/{i}").getrandbits(1) for i in homes]
    windows = [books[i][j : j + 6] for i, j in zip(homes, starts, strict=True)]
    assert all(len(log) == 6 and log[-1].reply is not None for log in windows)
    signals = [tuple(int(law.field(e.reply) < 0) for e in log) for log in windows]
    stats["ignored"] += int(score(signals, [0] * len(homes), groups)[1])
    try:
        links, skips = align([questions(window) for window in windows], cycles)
    except ValueError as exc:
        stats[str(exc)] += 1
        return None
    stats["links"] += len(links)
    stats["cycles"] += len(links) - len(homes) + 1
    stats["nonunit"] += sum(u + v != 2 for u, v in links.values())
    truth = {
        (i, j) for i, k in enumerate(homes) for j in range(i) if homes[j] in chart[k]
    }
    stats["false_edges"] += len(set(links) - truth)
    stats["missing_edges"] += len(truth - set(links))
    stats["differences"] += sum(
        skips[i] - skips[j] == starts[j] - starts[i]
        for i in range(len(homes))
        for j in range(i)
    )
    if max(skips) > 1:
        stats["short_window"] += 1
        return None
    phase, perfect = score(signals, skips, groups)
    stats["aligned"] += 1
    stats["perfect"] += int(perfect)
    if phase is None:
        return None
    stats["active"] += 1
    stats["correct"] += int(phase == max(starts) % 5)
    return (phase - max(starts)) % 5


def run(first, count):
    tables = {
        key: {
            name: dict(patches=[Counter(), Counter()], both=0, matched=0)
            for name in ("single", "paired")
        }
        for key in ("strict", "cycles")
    }
    graph = law.network.levels()[1][0].across.tolist()
    digest = sha256()
    for i in range(count):
        seed = first + i
        books = law.settle(1, seed, order=i % 3)
        trial.check(books, graph, 1)
        digest.update(trial.encoded(trial.cube(books)))
        for key, table in tables.items():
            for name, record in table.items():
                flags = (name == "single", key == "cycles")
                stats = record["patches"]
                a = patch(books, graph, 0, seed, 1 + i % 5, stats[0], *flags)
                b = patch(books, graph, 58, seed, 1 + i // 5 % 5, stats[1], *flags)
                if a is not None and b is not None:
                    record["both"] += 1
                    record["matched"] += int(a == b)
    if first == clocks.FIRST:
        assert (
            digest.hexdigest()
            == json.loads(clocks.RECORD.read_text(encoding="utf-8"))["pages"]["echo"]
        )
    return dict(first=first, count=count, pages=digest.hexdigest(), **tables)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the journal checks")
    print(json.dumps([run(clocks.FIRST, clocks.COUNT), run(14389000, 64)]))
