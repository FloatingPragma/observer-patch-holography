"""One free return between two gates and an independent stationary repeat."""

from collections import Counter
from dataclasses import replace
from functools import cache
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "transfer_run.py"))
FILE = HERE / "circuit.json.gz"
TRAIN = HERE / "circuit_train.json.gz"
A, B, C = (0, 0), (-2, 0), (0, -3)
# Each nonconstant three-bit mask gives the contacts paid on the first visit.
TILE = "164121216515123142555151121365533436414633612526446531141256535623641526656423646653412254442564"
MASKS = dict(zip(((x, y) for x, y in product(range(12), repeat=2)
                  if (x+y) % 3 < 2), map(int, TILE), strict=True))
SEEDS = (((-3, -3), (0, 3)), ((-4, -2), (-1, 4)), ((-2, -1), (-1, 1)), (A, A))
STEPS = LAB["LAB"]["STEPS"]
STOP = 38


@cache
def ordinary(x, t):
    m = MASKS[x[0] % 12, x[1] % 12] ^ (7 if t % 4 >= 2 else 0)
    h, = (i for i in range(3) if (m >> i & 1) and not (m >> ((i-1) % 3) & 1))
    return h, m.bit_count()


def step(x, i):
    return LAB["LAB"]["add"](x, STEPS[i % 3], 1-2*(sum(x) % 3))


def offsets(j, q, stop):
    """Cumulative changes. Only the first three enter the native preparation."""
    if j == 4:
        change = Counter(x for i, pair in enumerate(SEEDS) if q & (1 << i) for x in pair)
    else:
        change = Counter(x for i, x in enumerate(SEEDS[j]) if q & (1 << i))
    if q & (16 if j == 4 else 4):
        change[C] = 2
    result = {-4: change}
    for t in range(-4, stop):
        following = Counter()
        for x, count in result[t].items():
            h, n = ordinary(x, t % 4)
            assert 0 < count <= 3-n
            for i in range(count):
                following[step(x, h+n+i)] += 1
        result[t+1] = following
    return result


def trials(train=False):
    for level in (5, 202):
        if train:
            for mask in range(32):
                yield level, 1, True, 4, mask
            continue
        for j, q in product(range(4), range(8)):
            yield level, 0, False, j, q
        for j, q in product(range(4), (0, 3, 4, 7)):
            yield level, 2, True, j, q


@cache
def panel(level, rot, reverse):
    width = LAB["radius"](level, False, reverse)
    sites, _, dist, offset = LAB["placement"](level, rot, 1, width)
    keep = sorted(x for x in sites if dist[sites[x]] <= 7)
    return width, sites, keep, dist, offset


def capture(mirror, registration, design, reverse, references=(A, C), *, stop=STOP, target=B):
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    level, rot, desc, j, q = design
    width, sites, keep, dist, offset = panel(level, rot, reverse)
    if level == 5:
        base, index = mirror["template"](level, reverse)
    else:
        base = mirror["window"](width)
        index = {name: i for i, name in enumerate(base.names)}
    hand, stock = base.hand.copy(), base.stock.copy()
    priority = base.priority.copy()
    if desc:
        priority.sort(axis=1)
        priority = priority[:, ::-1].copy()
    f = offsets(j, q, -2)
    ids = {}
    ordinary_stock = 0
    for x, name in sites.items():
        parity = dist[name] % 2
        u = 2*index[name]+parity
        if not base.active[u]:
            assert name % 257 == 139 and dist[name] > 26
            continue
        ids[x] = u
        assert stock[u] == 1 and not base.mask[u]
        h, n = ordinary(x, parity+2)
        old = f[parity-4][x]
        hand[u] = (h+old-offset[name]) % 3
        if not parity:
            stock[u] += n+f[-2][x]-old
            ordinary_stock += n
            assert 1 <= stock[u] <= 4
    assert all(value.keys() <= ids.keys() for value in f.values())
    assert stock.sum() == base.stock.sum()+ordinary_stock
    opening = replace(base, stock=stock, hand=hand, priority=priority)
    pairs = []
    words = None
    for reference in references:
        a, remap = registration(opening, ids[reference], ids[target])
        bank = Settlement(a).advance(limit=stop, reverse=reverse)
        assert not bank.settled
        local = [bank.words(remap[ids[x]]).tobytes() for x in keep]
        if words is None:
            words = local
        assert words == local
        marks = []
        for i, x in enumerate((reference, target)):
            u = remap[ids[x]]
            assert u == (0, a.bea)[i] and a.address(u) == opening.address(ids[x])
            marks.append(bank.front[i, :bank.credit[u]].tolist())
        bank.advance(reverse=reverse)
        assert bank.settled
        for x, word in zip(keep, local, strict=True):
            assert bank.words(remap[ids[x]]).tobytes().startswith(word)
        for i, u in enumerate((0, a.bea)):
            log = [e["latestForeignCredit"] for e in bank.journal(u) if e["kind"] == "credit"]
            assert marks[i] == log[:len(marks[i])]
        pairs.append((bank.fingerprint(), marks))
    return pairs, [w.hex() for w in words]


def acquire(train):
    sys.path.insert(0, str(HERE.parents[6]))
    sys.path.insert(0, str(HERE.parents[3]))
    from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

    mirror = run_path(str(LAB["LAB"]["legacy"] / "mirror_run.py"))
    for design in trials(train):
        inner, books = capture(mirror, registration, design, False)
        outer, again = capture(mirror, registration, design, True)
        assert books == again
        assert [x[1] for x in inner] == [x[1] for x in outer]
        if design[0] == 5:
            assert inner == outer
        yield design, books, inner, [x[0] for x in outer]


if __name__ == "__main__":
    import argparse

    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train", action="store_true", help="superpose all phase selections")
    parser.add_argument("--record", action="store_true", help="first acquisition only")
    args = parser.parse_args()
    archive = TRAIN if args.train else FILE
    raw = json.dumps(list(acquire(args.train)), separators=(",", ":")).encode()
    if args.record:
        with archive.open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest(), archive.stat().st_size)
