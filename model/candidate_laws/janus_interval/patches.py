"""Two disjoint patches use their own first nine pairs of turns."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from math import fsum, log2
from pathlib import Path

from ..janus_carry.trial import check, encoded, neighbours
from ..janus_echo.reader import distances
from . import law, reader, search, trial

RECORD = Path(__file__).with_name("patches.json")
FIRST, TWIN = 14806000, 14807000
NULL = 0x9009A9C9A9CA00000


def group(near, centre, exchange=True):
    homes = {i for i, d in enumerate(distances(near, centre)) if d <= 5}
    if exchange:
        homes ^= {29, 40}
    return sorted(homes)


def launches(near):
    d = distances(near, 0)
    yield 0
    for i in range(80):
        yield 1 << i
    for i in range(80):
        yield (1 << i) | (1 << ((i+1) % 80))
    for k in range(2, 12):
        yield 1 | (1 << d.index(k))


def profiles(homes, rows):
    """Bit t of a profile selects the short rule for one visible comparison."""
    masks = [row[h] for row in rows for h in homes]
    profiles = {0: 0}
    for i in range(80):
        profiles[1 << i] = sum((v >> i & 1) << t for t, v in enumerate(masks))
    for a, b in combinations((1 << i for i in range(80)), 2):
        profiles[a | b] = profiles[a] ^ profiles[b]
    return profiles


def visible(books, homes):
    """Only turn indicators. The last two updates are excluded at the boundary."""
    observations = [search.reports(books[h][:10]) for h in homes]
    return [v for time in zip(*observations, strict=True) for _, v in time]


def locate(turns, catalogue):
    bins = [sum((v == i) << j for j, v in enumerate(turns)) for i in range(4)]
    odds = [(i, log2(p/search.PATH[0][i])) for i, p in enumerate(search.PATH[1]) if p]
    scores = {
        source: fsum((short & bins[i]).bit_count()*w for i, w in odds)
        for source, short in catalogue.items() if not (short & bins[1])
    }
    best = max(scores.values())
    winners = [s for s, value in scores.items() if best-value <= 1e-10]
    return winners[0] if len(winners) == 1 else None


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    groups = [group(near, j) for j in (0, 78)]
    patterns = search.responses(near, 11)
    catalogues = [profiles(g, patterns[:9]) for g in groups]
    pages, journals = sha256(), sha256()

    def settle(launch, seed):
        books = law.settle(1, seed, order=seed%3, launch=launch)
        trial.verify_field(books, near, launch)
        check(books, near)
        pages.update(encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        return books

    tally = {name: Counter() for name in ("empty", "single", "pair")}
    for i, launch in enumerate(launches(near)):
        books = settle(launch, FIRST+i)
        chosen = [
            locate(visible(books, g), catalogue)
            for g, catalogue in zip(groups, catalogues, strict=True)
        ]
        scores = tally[("empty", "single", "pair")[launch.bit_count()]]
        quality = "".join("-" if x is None else "+" if x == launch else "x" for x in chosen)
        scores[quality] += 1
        if chosen[0] == chosen[1] and chosen[0] is not None:
            scores["agreed"] += 1
        for k, guess in enumerate(chosen):
            if guess is None:
                scores["unscored"] += 80
                continue
            for t in (9, 10):
                for h in groups[1-k]:
                    prediction = (patterns[t][h] & guess).bit_count() % 2
                    previous, update = books[h][t:t+2]
                    actual = reader.select(previous.reply, update.received) == "short"
                    scores["forecasts"] += 1
                    scores["misses"] += prediction != actual

    positions = [1 << i for i in range(80) if NULL >> i & 1]
    left = settle(sum(positions[:10]), TWIN)
    right = settle(sum(positions[10:]), TWIN)
    for x, y in zip(left, right, strict=True):
        assert search.reports(x) == search.reports(y)
        for a, b in zip(x[:-1], y[:-1], strict=True):
            assert list(map(law.signed, a.reply)) == list(map(law.signed, b.reply))
    return dict(first=FIRST, count=i+1, twin=TWIN, scores=tally,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
