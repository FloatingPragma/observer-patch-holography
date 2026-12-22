"""Two supported draw lists with identical incident records at home 2."""

from collections import defaultdict, deque
from itertools import pairwise
from math import sqrt
from unittest.mock import patch

from . import release
from .. import candidate as law


def supported(board, excursion):
    path = (
        [6, 17, 30, 17, 30, 17, 6]
        + ([53, 6] if excursion else [])
        + [30, 19, 8, 21, 10]
    )
    events = defaultdict(deque)
    for i, j in pairwise(path):
        if i == 6 and j == 30 and not excursion:
            events[i].extend([None, None])
        events[i].append(j)

    class Draws:
        def __init__(self, key):
            self.home = int(key.split("/")[-1])
            self.words = events[self.home]
            self.slot = 0
            self.rank = 0

        def randrange(self, total):
            assert total == 144 + self.rank
            slot = self.slot % 4
            value = 144 if self.words[0] is None and slot == 0 else 0
            assert 0 <= value < total
            self.slot += 1
            if slot == 3 and self.words[0] is None:
                self.words.popleft()
            return value

        def choice(self, contacts):
            j = self.words.popleft()
            assert self.slot % 4 == 0 and j in contacts
            self.rank += 1
            return j

    # Supply legal draws to the unchanged service. These are witnesses
    # in the ideal model, not extra samples from the replay generator.
    with patch.object(law, "Random", Draws):
        pages = law.settle(board, release.opening(board, False), seed=0)
    assert not any(events.values())
    _, walk = release.path_and_clocks(board, pages, False)
    assert path == [6] + [w[1] for w in walk]
    n = next(k for k, r in enumerate(walk) if r[:2] == (6, 30))
    i = walk[n][2]
    j = walk[n + 1][2]
    assert (i, j) == (1 + int(excursion), 2)
    mu = (sqrt(144 + i) + sqrt(145 + i)) / 2
    return pages, 1 - sqrt(144 + j) / mu


def test_same_local_record_opposite_prices():
    board = release.federation(0)
    first, less = supported(board, False)
    second, more = supported(board, True)
    assert first[2] == second[2]
    assert [6, 5, 1, 15, 30, 5, 0] in first[2]["received"]
    assert [i for i in range(20) if first[i] != second[i]] == [0, 4]
    assert less < 0 < more
    assert sum(len(p["sent"]) for p in first) == sum(len(p["sent"]) for p in second)
