"""Read U's two answers and check all 24 commands against signed local words."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import permutations
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE / "orders_read.py"))
DIGEST = "3bc67c7f7de25173a2cbee02e315fcd04338ea9d57a359698aedc4ac61c9c8b6"
BY_BITS = {xy: str(i) for i, xy in OLD["OPENING"].items()}
POINTS = sorted(BY_BITS)


def image(point, word):
    x, y = point
    for k in word:
        x, y = (x, x ^ y) if k == "G" else OLD["forecast"](x, y, k)
    return x, y


def split(row, size):
    """Read local blocks on all 14 books, including separate extra paths."""
    ends, hexbooks, bids = row
    books = [bytes.fromhex(w) for w in hexbooks]
    assert len(books) == 14 and len(ends) == 23 + size
    before = [0] * 14
    slots, extra = [], []
    for last in ends:
        segment = []
        for page, i, j in zip(books, before, last, strict=True):
            assert 0 <= i <= j <= len(page)
            segment.append(page[i:j])
        if len(slots) == 8 + 4 * len(extra) and len(extra) < size:
            extra.append(segment)
        else:
            slots.append(segment)
        before = last
    assert before == list(map(len, books)) and len(slots) == 23 and len(extra) == size
    return slots, extra, books, bids


def immediate(chart, labels, x, y):
    """Translate the predicted two bits into the exact required tickets."""
    u, c, b, h, v, _, w = labels[:7]
    result = {q: bytearray() for q in labels}
    for enabled, a, relay, z in ((not y, b, h, v), (x, w, c, u)):
        if enabled:
            for q, r in ((a, relay), (relay, z)):
                result[q].append(chart[q][0].index(r))
                result[r].append(chart[r][1].index(q) + 3)
    return list(result.values())


def inside(steps):
    return [s[:7] for s in steps]


def read(chart, labels, at, refs, start, word, row, stats):
    slots, pulses, books, bids = split(row, len(word))
    blank = refs[start]["RR"][0]
    assert slots[:4] == blank[:4]
    assert all(s[7:] == r[7:] for s, r in zip(slots, blank, strict=True))
    point = start
    count = 0
    for j, op in enumerate(word):
        # Until its callbacks, G must reproduce the earlier disarmed K control.
        previous = "K" if op == "G" else op
        old, extra, _, _ = refs[point][previous]
        part = slots[4 + 4 * j : 8 + 4 * j]
        assert inside(part) == inside(old[4:8])
        new = image(point, op)
        if op == "G":
            x, y = point
            counts = tuple(len(part[t][k]) for k in (2, 6) for t in (0, 3))
            assert counts == (y, 1 - x, 2 - x, 1 + y)
            assert pulses[j] == immediate(chart, labels, *new)
            # A decision can use a local count before the last intake.
            assert tuple(len(s[2]) for s in part) == (y, 2 + x, 2, 1 - x)
            assert tuple(len(s[6]) for s in part) == (2 - x, 2 - y, 1, 1 + y)
            if not part[3][2]:
                stats["silent S at B"] += 1
                stats["silent B callbacks"] += int(bool(pulses[j][2]))
            stats["G steps"] += 1
        else:
            assert pulses[j] == extra[0]
        for step in (*part, pulses[j]):
            count += sum(q < 3 for w in step[:7] for q in w)
        point = new
    # The RR assay starts and ends at the same reading. Compare all seven
    # complete assays. For the passive tail, compensate the changed S origin.
    assert bids == refs[point]["RR"][3]
    origin = image(point, "F" * len(word))
    t = 4 + 4 * len(word)
    assert inside(slots[t:]) == inside(refs[origin]["RR"][0][t:])
    x, y = point
    assert count == 21 * len(word) + 2 * (x - start[0] - y + start[1])
    answer = OLD["analyze"](
        books[0], chart[labels[0]][1], labels[1], at[2045], at[1941], len(word) + 2
    )
    assert answer == (1 - x, 1 - y)
    stats["arms"] += 1
    stats["steps"] += len(word)
    stats["answers"] += len(answer)
    stats["assays"] += len(bids)
    return answer, count


def check(
    where=HERE.parents[1]
    / "experiments/collective_current/phase_transport/half_rate/independent_time",
):
    OLD["check"](where)
    history = json.loads(decompress((HERE / "orders.json.gz").read_bytes()))
    passive = run_path(str(where / "passive.py"))
    raw = decompress((HERE / "mix.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    panels = json.loads(raw)
    assert set(panels) == set(history)
    stats, result = Counter(), {}
    for key, group in panels.items():
        level, _, flip = map(int, key.split("/"))
        chart, at = passive["layout"](level, flip)
        labels, old = history[key]
        refs = {
            xy: {word: split(row, len(word)) for word, row in old[i][1].items()}
            for xy, i in BY_BITS.items()
        }
        assert set(group) == set(old)
        menus = [set(rows) for digest, rows in group.values()]
        menu = menus[0]
        assert all(m == menu for m in menus) and len(menu) == 24
        assert {"G", "GG", "GT", "TG"} <= menu
        assert all(1 <= len(word) <= 3 and set(word) <= set("TJLFG") for word in menu)
        assert {tuple(image(xy, w) for xy in POINTS) for w in menu} == set(
            permutations(POINTS)
        )
        for xy, i in BY_BITS.items():
            digest, rows = group[i]
            assert digest == old[i][0]

            # Identical observable prefixes up to the decision to release.
            def prefix(record):
                ends, words, _ = record
                return ends[:8], [
                    bytes.fromhex(z)[:n] for z, n in zip(words, ends[7], strict=True)
                ]

            assert prefix(rows["G"]) == prefix(old[i][1]["J"])
            assert prefix(rows["G"]) == prefix(rows["J"])
            values = {
                w: read(chart, labels, at, refs, xy, w, row, stats)
                for w, row in rows.items()
            }
            assert result.setdefault(i, values) == values
            x, y = xy
            assert values["J"][0] == (1 - y, 1 - x)
            assert values["G"][0] == (1 - x, 1 - (x ^ y))
    assert stats == {
        "silent S at B": 216,
        "silent B callbacks": 108,
        "G steps": 432,
        "arms": 576,
        "steps": 1200,
        "answers": 1152,
        "assays": 4032,
    }
    return stats, {
        w: [result[BY_BITS[xy]][w] for xy in POINTS] for w in ("G", "GG", "GT", "TG")
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
