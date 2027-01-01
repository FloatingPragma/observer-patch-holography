"""Two adjacent source stations. Choose the location of two units, then release."""

from collections import deque
from dataclasses import replace
from functools import cache
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
FREE = run_path(str(HERE.parent / "free_release/acquire.py"))
Settlement = FREE["Settlement"]
MOUNTS = ((4, 1), (5, 1), (6, -1))


@cache
def mesh(width, sense):
    if width != 4:
        return FREE["mesh"](width, sense)
    from opening import prepare as whole_opening

    a = whole_opening(4, stock=1)
    ids = {2 * h + j: 2 * i + j for i, h in enumerate(a.names) for j in (0, 1)}
    return a, ids


def physical(a, i):
    return int(2 * a.names[i // 2] + i % 2) if 0 <= i < a.sink else -1


def doors(a, ids, u):
    return tuple(physical(a, int(i)) for i in a.near[ids[u]])


def receivers(a, ids, u, v):
    """First and second exterior destinations after paying the partner."""
    d = doors(a, ids, u)
    k = d.index(v)
    return d[(k + 1) % 3], d[(k + 2) % 3]


@cache
def pairs(width, sense, count=1):
    """Disjoint six-site stars, with the registered pair first. All U in lane 0."""
    a, ids = mesh(width, sense)
    first = physical(a, 0)
    queue = deque([first])
    seen = {first}
    used = set()
    result = []
    while queue:
        u = queue.popleft()
        near = doors(a, ids, u)
        for v in near:
            if v >= 0 and v not in seen:
                queue.append(v)
                seen.add(v)
        if u % 2 or -1 in near:
            continue
        for v in [physical(a, a.bea)] if u == first else near:
            group = set(near) | set(doors(a, ids, v))
            if -1 in group or used.intersection(group):
                continue
            assert len(group) == 6
            used.update(group)
            result.append((u, v))
            if len(result) == count:
                return tuple(result)
            break
    raise ValueError("Not enough disjoint pairs")


def prepare(width, sense, bits, controls="mutual"):
    """The quiet preparation has no grants for a measurement yet."""
    a, ids = mesh(width, sense)
    hands = np.zeros_like(a.hand)
    stock = np.zeros_like(a.stock)
    mask = np.zeros_like(a.mask)
    assert controls in ("mutual", "away")
    for (u, v), (x, y) in zip(pairs(width, sense, len(bits)), bits, strict=True):
        assert x in (0, 1) and y in (0, 1)
        for me, other, m in ((u, v, 3 + 4 * x), (v, u, 5 + 2 * y)):
            h = ids[me]
            stock[h] = 1
            hands[h] = (doors(a, ids, me).index(other) + int(controls == "away")) % 3
            mask[h] = m
    return replace(
        a, stock=stock, hand=hands, mask=mask, sources=np.flatnonzero(mask).tolist()
    )


def release(width, sense, opening, choices):
    """All grants are in place before the first payment. No mounted visits."""
    _, ids = mesh(width, sense)
    stock = opening.stock.copy()
    for (u, v), side in zip(pairs(width, sense, len(choices)), choices, strict=True):
        assert side in (0, 1, 2)
        stock[ids[u]] += (2, 0, 1)[side]
        stock[ids[v]] += (0, 2, 1)[side]
    bank = Settlement(replace(opening, stock=stock))
    assert not (bank.credit.any() or bank.debit.any() or bank.page.any())
    bank.advance(reverse=sense < 0)
    assert bank.settled and not bank.stock[bank.a.sink]
    return bank


def experiment(width, sense, settings, controls="mutual"):
    """Settings are (U bit, V bit, side), one per pair. Side 2 splits the grants."""
    opening = prepare(width, sense, [s[:2] for s in settings], controls)
    return release(width, sense, opening, [s[2] for s in settings])


def outputs(width, sense, bank, choices):
    """Return exterior (address, byte, bit) triples in pair order. Sides 0 or 1."""
    a, ids = mesh(width, sense)
    result = []
    for pair, side in zip(pairs(width, sense, len(choices)), choices, strict=True):
        u, v = pair[side], pair[1 - side]
        target = receivers(a, ids, u, v)[0]
        h = ids[target]
        (byte,) = bank.words(h).tolist()
        assert byte % 8 >= 3 and a.priority[h, byte % 8 - 3] == ids[u]
        assert byte // 8 in ((3, 7), (5, 7))[side]
        result.append((target, byte, int(byte // 8 == 7)))
    return tuple(result)


def record(bank, ids, group):
    a = bank.a
    assert {
        physical(a, int(i)) for i in np.flatnonzero(bank.credit + bank.debit)
    } <= set(group)
    assert not (bank.ack.any() or bank.offer.any())
    entries = {}
    for u in group:
        i = ids[u]
        start = next(bank.journal(i))
        pages = []
        for k, page in enumerate(bank.page[i].tolist()):
            if page:
                pages.append([k, physical(a, (page & 0xFFFFFFFF) - 1), page >> 32])
        entries[str(u)] = dict(
            opening=[start["stock"], start["hand"], start["labels"]],
            word=bank.words(i).tobytes().hex(),
            final=[int(bank.stock[i]), int(bank.hand[i]), int(bank.mask[i])],
            known=bank.known[i].tolist(),
            pages=pages,
        )
    return dict(
        books=entries,
        direct=bank.direct.tolist(),
        first=bank.first.tolist(),
        front=[
            bank.front[side, : bank.credit[i]].tolist()
            for side, i in enumerate((0, a.bea))
        ],
    )


def acquire(width, sense):
    a, ids = mesh(width, sense)
    ((u, v),) = pairs(width, sense)
    group = [u, v, *receivers(a, ids, u, v), *receivers(a, ids, v, u)]
    chart = {
        str(i): [doors(a, ids, i), [physical(a, int(j)) for j in a.priority[ids[i]]]]
        for i in group
    }
    runs = {}
    for mode in ("mutual", "away"):
        for x, y in product(range(2), repeat=2):
            opening = prepare(width, sense, [(x, y)], mode)
            quiet = Settlement(opening).advance()
            assert quiet.settled and not len(quiet.tape)
            for side in range(3) if mode == "mutual" else [2]:
                bank = release(width, sense, opening, [side])
                runs[f"{mode}/{x}{y}/{side}"] = record(bank, ids, group)
    return dict(group=group, chart=chart, runs=runs)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a missing archive.")
    data = {f"{w}/{s}": acquire(w, s) for w, s in MOUNTS}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
