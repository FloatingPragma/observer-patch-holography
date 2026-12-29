"""Run a stationary pair and two probes to clearance with the ordinary kernel."""

from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "opening_chart.py"))
FILE = HERE / "probe.json.gz"
HANDS = ((0, 0, 1, 2), (2, 0, 0, 2))
SOURCES = (
    ((2, 1), (3, 1), (2, 1), 1),
    ((0, 0), (1, 0), (2, 1), 1),
    ((2, 4), (1, 3), (1, 2), -1),
    ((4, 8), (3, 7), (3, 6), -1),
    ((6, 12), (5, 11), (5, 10), -1),
    ((8, 16), (7, 15), (7, 14), -1),
)


def trials(train=False):
    levels = (202,) if train else (5, 202)
    yield from product(levels, range(3), (False, True), range(64 if train else 16))


def rim(level, rotation, radius=3):
    disc, xy, _ = lab["chart"](level, rotation)
    return {xy[h]: disc.sparse(h) for h in sorted(xy) if disc.distance[h] <= radius}


def prepare(template, design, reverse, *, hands=HANDS,
            counts=(1, 1, 2, 2), changes=SOURCES, tilts=(), wide=False, radius_limit=None):
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    level, rotation, descending, setting = design
    disc, xy, offset = lab["chart"](level, rotation, wide)
    size = disc.radius if radius_limit is None else radius_limit
    assert 0 < size <= disc.radius
    a, index = template(level, reverse)
    hand, stock = a.hand.copy(), a.stock.copy()
    priority = a.priority.copy()
    if descending:
        priority.sort(axis=1)
        priority = priority[:, ::-1].copy()
    by_position = {}
    for h, (_, b) in xy.items():
        if disc.distance[h] > size:
            continue
        parity = disc.distance[h] % 2
        u = 2 * index[h] + parity
        assert stock[u] == 1 and not a.mask[u]
        by_position[xy[h]] = u
        hand[u] = (hands[parity][b % len(counts)] - offset[h]) % 3
        if not parity:
            stock[u] += counts[b % len(counts)]
    for i, (r, y, x, sign) in enumerate(changes):
        if setting & (1 << i):
            for point in (r, y):
                u = by_position[point]
                hand[u] = (hand[u] + sign) % 3
            stock[by_position[r]] -= sign
            stock[by_position[x]] += sign
    for point, direction in tilts:
        u = by_position[point]
        hand[u] = (hand[u] + direction) % 3
    assert all(1 <= stock[u] <= 4 for u in by_position.values())
    bank = Settlement(replace(a, hand=hand, stock=stock, priority=priority))
    return bank, by_position, size


def capture(template, design, reverse, stop, *, radius=3, **options):
    level, rotation, _, _ = design
    bank, by_position, size = prepare(template, design, reverse, **options)
    assert size >= stop + radius
    bank.advance(limit=stop, reverse=reverse)
    assert not bank.settled
    panel = [by_position[x] for x in rim(level, rotation, radius)]
    words = [bank.words(u).tobytes() for u in panel]
    bank.advance(reverse=reverse)
    assert bank.settled
    for u, word in zip(panel, words, strict=True):
        assert bank.words(u).tobytes().startswith(word)
    return [word.hex() for word in words], bank.fingerprint()


def replay(train):
    template = run_path(str(lab["legacy"] / "mirror_run.py"))["template"]
    stop = 20 if train else 12
    for design in trials(train):
        first, inner = capture(template, design, False, stop)
        second, outer = capture(template, design, True, stop)
        assert first == second
        if design[0] == 5:
            assert inner == outer
        yield design, inner, outer, first


if __name__ == "__main__":
    train = "--train" in sys.argv
    if train:
        sys.argv.remove("--train")
        FILE = HERE / "train.json.gz"
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay(train)), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
