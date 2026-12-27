"""Cross-check preparation, ternary motion and the two independent inverses."""

from collections import Counter
import json
from itertools import product
from pathlib import Path

from . import reader, trial
from .. import law, panels, reader as pulses
from ..motion.chart import links, mask


def atlas():
    return law.network.levels()[1][0].across.tolist()


def archive():
    return json.loads(Path(__file__).with_name("results.json").read_text())


def test_all_ternary_inputs_and_inverse():
    triples = list(product((-1, 0, 1), repeat=3))
    assert set(map(tuple, map(law.alternate, triples))) == set(triples)
    for row in triples:
        out = law.alternate(row)
        nonempty = [x for x in out if x]
        turn = -nonempty[0] if len(nonempty) == 1 else -1
        assert tuple(-x for x in law.rotate(out, -turn)) == row
        assert row.count(0) == out.count(0)
        for tag in (-1, 1):
            assert law.alternate(law.rotate(row, tag)) == law.rotate(out, tag)


def test_second_masks():
    for tags in product((-1, 0, 1), repeat=3):
        counts = Counter()
        for a in product((-1, 1), repeat=3):
            if all(t in (0, x) for t, x in zip(tags, a)):
                signs = tuple((-1 if t else 1)*a[(i-1) % 3]*a[(i+1) % 3]
                              for i, t in enumerate(tags))
                counts[signs] += 1
        assert sum(counts.values()) == 2**tags.count(0)
        assert len(counts) == min(4, 2**tags.count(0))
        assert len(set(counts.values())) == 1


def test_products_survive_one_or_two_bit_errors():
    near = atlas()
    edges = links(near)
    for group in panels.groups(80):
        paths = [mask(reader.path(edges, h, tag), group)
                 for h in range(240) for tag in (-1, 0, 1)]
        flat = [sum(word << (80*r) for r, word in enumerate(path)) for path in paths]
        assert len(set(sum(set(path[:6])) for path in paths)) == 212
        for width, expected in enumerate((0, 1, 2, 2, 3, 4, 5, 6), 5):
            prefix = (1 << (80*width))-1
            d = min(((a^b) & prefix).bit_count()
                    for i, a in enumerate(flat) for b in flat[:i])
            assert d == expected


def test_against_fresh_books():
    near = atlas()
    schedule = list(trial.bookings(links(near)))
    assert len({seed for seed, _, _ in schedule}) == 720
    wiring = pulses.wiring(near)
    for row, index in zip(archive(), (0, 0, 480), strict=True):
        seed, marks, _ = schedule[index]
        books = law.settle(1, seed, row["rule"], negatives=marks, order=2)
        record = law.turn.record(1, books)
        for r, expected in enumerate(row["example"], 1):
            observed = [[3*h+k, tag if r == 1 or row["rule"] == "alternating" else 0]
                        for h, book in enumerate(record["books"])
                        for k, tag in trial.read(book, r, wiring[h])]
            assert observed == expected


def test_all_predictions_and_digests():
    near = atlas()
    edges = links(near)
    schedule = list(trial.bookings(edges))
    actual = archive()
    cases = []
    for row, jobs in zip(actual, (schedule[:480], schedule[:480], schedule[480:]), strict=True):
        paths = []
        for _, _, start in jobs:
            frames = [start]
            for _ in range(11):
                frames.append(trial.advance(edges, frames[-1], row["rule"] == "alternating"))
            paths.append(frames)
        cases.append({**{k: row[k] for k in ("rule", "books", "openings")},
                      "count": len(paths), "paths": paths})
    # Digests of the full books need the Collider replay. These recheck arrivals.
    assert json.loads(json.dumps(reader.summarize(cases))) == actual
    assert actual[0]["openings"] == actual[1]["openings"]
    assert all(v == 480 for row in actual[:2] for v in row["scores"].values())
