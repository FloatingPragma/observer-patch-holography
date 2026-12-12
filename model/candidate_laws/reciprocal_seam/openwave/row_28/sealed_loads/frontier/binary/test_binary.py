from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement, product
import json
from math import comb, prod

from . import read as r


def test_inventory():
    result = r.record()
    assert result == json.loads((r.HERE / "record.json").read_text())
    assert [x["fits"] for x in result["archive_counts"]["fixed"]] == [False] * 3
    assert result["archive_counts"]["supported"]["fits"]


def test_all_menus_through_six():
    # Permuting positions or complementing any answers preserves the entropy.
    for n in range(1, 7):
        inventories = defaultdict(list)
        for word in product(range(3), repeat=n):
            inventories[tuple(word.count(i) for i in range(3))].append(word)
        for counts, words in inventories.items():
            M = len(words)
            left = M ** (n * M)
            c = [comb(n, k) for k in counts] + [1]
            for menu in combinations_with_replacement(range(4), n):
                hist = Counter(
                    tuple(x == a for x, a in zip(word, menu, strict=True))
                    for word in words
                )
                # Exponentiate the Shannon inequality after clearing n*M.
                right = (
                    prod(t ** (n * t) for t in hist.values())
                    * prod(c[a] for a in menu) ** M
                )
                assert left >= right
                if len(set(menu)) == 1:
                    assert left == right and len(hist) == c[menu[0]]
                if 3 not in menu:
                    assert len(hist) >= min(c[:3])


def test_exact_binary_recovery():
    # Fold indices into a single number. Decode any requested position.
    groups = [(3, 1), (4, 1), (3, 0), (5, 2)]
    bins = [list(combinations(range(n), k)) for n, k in groups]
    seen = set()
    for word in product(*bins):
        label = 0
        for b, w in zip(bins, word, strict=True):
            label = label * len(b) + b.index(w)
        seen.add(label)
        for b, w in reversed(list(zip(bins, word, strict=True))):
            label, j = divmod(label, len(b))
            assert b[j] == w
        assert not label
    assert seen == set(range(prod(len(b) for b in bins)))


def test_missing_mass_maximum():
    for n in range(1, 6):
        counts = list(combinations_with_replacement(range(n + 1), 3))
        choices = [c for c in counts if sum(c) == n]
        for t in product(choices, repeat=3):
            a = sum(max(0, n - 7 * min(row)) for row in t)
            assert a == max(
                sum(n - 7 * row[i] for row, i in zip(t, menu, strict=True) if i != 3)
                for menu in product(range(4), repeat=3)
            )
