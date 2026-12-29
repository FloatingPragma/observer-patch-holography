"""Compare ordered readings, stationary link counts and finite source permutations."""

from collections import Counter
import gzip
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SINGLE = HERE.parents[3] / "photon/static_response/mass_support/one_grant"
OLD = run_path(str(SINGLE / "read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def inspect(level):
    raw = load(HERE / f"orders{level}.json.gz")
    previous = load(SINGLE / f"level{level}.json.gz")
    assert (
        raw["names"] == previous["names"][:12]
        and raw["chart"] == previous["chart"][:12]
    )
    old = [OLD["book"](p, previous["chart"], 16)[0] for p in previous["books"]]
    trees = OLD["roots"]()
    moves = {}
    for j, h in enumerate(trees):
        for src in range(6):
            entry = previous["runs"]["science-first"][6 * j + src]
            moves[h, src] = OLD["strand"](old[entry], h, src)
    for src in range(6):
        assert {moves[h, src][0] for h in trees} == set(trees)

    def physical_words(path):
        frame = [[] for _ in range(12)]
        for u, v in zip(path, path[1:]):
            frame[u].append(raw["chart"][u][0].index(v))
            frame[v].append(3 + raw["chart"][v][1].index(u))
        return tuple(bytes(seq) for seq in frame)

    def intact(h, src):
        final, path = moves[h, src]
        return final, physical_words(path), Counter(zip(path, path[1:]))

    books = [tuple(bytes.fromhex(s) for s in row) for row in raw["books"]]
    differs, remote, by_pair = 0, 0, Counter()
    witness = None
    pairs = list(combinations(range(6), 2))
    for j, (h, row) in enumerate(zip(trees, raw["trials"], strict=True)):
        for (a, b), orders in zip(pairs, row, strict=True):
            panels = []
            for (first, second), (phase, end) in zip(
                ((a, b), (b, a)), orders, strict=True
            ):
                mid, first_pages, first_contacts = intact(h, first)
                final, next_pages, more_contacts = intact(mid, second)
                assert books[phase] == first_pages
                assert books[end] == tuple(
                    p + q for p, q in zip(first_pages, next_pages, strict=True)
                )
                panels.append((books[end], final, first_contacts + more_contacts))
            (pages, hands, paid), (opposite, reversed_hands, reversed_paid) = panels
            assert hands == reversed_hands and paid == reversed_paid
            assert all(
                Counter(p) == Counter(q) for p, q in zip(pages, opposite, strict=True)
            )
            if pages != opposite:
                differs += 1
                by_pair[a, b] += 1
            changed = []
            for u in set(range(6)) - {a, b}:

                def payers(word):
                    return tuple(raw["chart"][u][1][q - 3] for q in word if q >= 3)

                x, y = payers(pages[u]), payers(opposite[u])
                if x != y:
                    changed.append((u, x, y))
            if changed:
                remote += 1
                if witness is None and (a, b) == (0, 1):
                    witness = j, min(changed)
    assert len(by_pair) == 15 and (differs, remote) == (2679, 768)
    assert witness == (55, (2, (3, 1), (1, 3)))
    for (a, b), count in by_pair.items():
        separation = min(b - a, 6 + a - b)
        assert count == {1: 237, 2: 150, 3: 119}[separation]
    print(
        f"Level {level}: all 4,800 order comparisons have identical terminal hands and directed totals."
    )
    print(
        f"Changed science books: {differs}; a non-donor's incoming payer order changes: {remote}."
    )
    print("Per-pair changed books:", sorted(by_pair.items()))
    print("Example tree and non-donor payer comparison:", witness)
    return differs, remote, by_pair, witness


if __name__ == "__main__":
    assert __debug__ and inspect(1) == inspect(202)
