"""Native openings of the two opposed arrivals, with no supplied page or cut."""

from dataclasses import replace
from functools import partial
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "storage.py"))
model = proof["moving"]["run"]
probe = model["probe"]
FILE = HERE / "storage.json.gz"
INNER = {(2, -1), (1, -3), (0, -2)}
EXITS = ((3, 3), (4, 5))
SITES = tuple(x for panel in proof["PANEL"] for x in panel) + EXITS
# Direct replacements of the first door and, on the even lane, available stock.
INCREMENTS = (
    {(2, 1): (0, 2), (1, 0): (2, 1), (1, -1): (0, 2)},
    {(-1, -2): (1, 1), (0, -2): (0, 1), (1, -1): (0, 3)},
    {(-1, -2): (2, 0), (-1, -1): (0, 2), (0, 0): (1, 2)},
    {(0, 1): (2, 1), (1, 0): (2, 2), (0, 0): (2, 2)},
)
SIDE = {(2, 4): (0, 3), (0, 3): (1, 0), (1, 3): (0, 1)}


def trials():
    for level, rot, desc in product((5, 202), range(3), (False, True)):
        for mode, j, bit in ([(i, 0, 0) for i in range(3)]
                             + list(product((3,), range(5), range(2)))):
            yield from product((level,), (rot,), (desc,), (mode,), (j,), (bit,),
                               range(3), range(3))


def initial(mode, j, bit):
    result = {x: row for x, row in proof["PATCH"].items()
              if mode & (1 if x in INNER else 2)}
    for row in INCREMENTS[:j]:
        result.update(row)
    if bit:
        result.update(SIDE)
    return result


def acquire(template, design, reverse, radius=None):
    from engine import Settlement

    level, rot, desc, mode, j, bit, left, right = design
    changes = [pair[k - 1] for pair, k in
               ((proof["LEFT"], left), (proof["RIGHT"], right)) if k]
    base, ids, size = probe["prepare"](
        template, (level, rot, desc, (1 << len(changes)) - 1), reverse,
        wide=True, hands=model["HANDS"], counts=model["COUNTS"], changes=changes,
        radius_limit=radius)
    hands = base.a.hand.copy()
    stock = base.a.stock.copy()
    offset = model["lab"]["chart"](level, rot, True)[2]
    for x, (h, n) in initial(mode, j, bit).items():
        assert all(x not in change[:3] for change in changes)
        u = ids[x]
        hands[u] = (h - offset[base.a.names[u // 2]]) % 3
        if not u % 2:
            stock[u] = 1 + n
    assert min(stock[u] for u in ids.values()) >= 1
    assert max(stock[u] for u in ids.values()) <= 4
    bank = Settlement(replace(base.a, stock=stock, hand=hands))
    sites_to_keep = SITES + (((2, 2),) if radius else ())
    windows = (size - 6, size - 4)
    words = {}
    last = 0
    for stop in windows:
        sites = [x for x in sites_to_keep if (x in EXITS) == (stop == windows[0])]
        bank.advance(limit=stop - last, reverse=reverse)
        assert not bank.settled
        words.update({x: bank.words(ids[x]).tobytes() for x in sites})
        last = stop
    bank.advance(reverse=reverse)
    assert bank.settled
    for x, w in words.items():
        assert bank.words(ids[x]).tobytes().startswith(w)
    # First 40 local entries suffice for the decisions, including after the protected prefix.
    saved = [bank.words(ids[x])[:40].tobytes() for x in sites_to_keep]
    assert all(w.startswith(words[x]) for w, x in zip(saved, sites_to_keep, strict=True))
    digest = sha256(bank.hand.tobytes() + bank.stock.tobytes()).hexdigest()
    return ([w.hex() for w in saved], [len(words[x]) for x in sites_to_keep],
            int(bank.sent.sum()), digest, bank.fingerprint())


def replay():
    template = run_path(str(model["lab"]["legacy"] / "mirror_run.py"))["template"]
    for test in trials():
        first = acquire(template, test, False)
        second = acquire(template, test, True)
        if test[0] == 5:
            assert first == second
        else:
            assert first[1] == second[1]
            for a, b, k in zip(first[0], second[0], first[1], strict=True):
                assert a[:2*k] == b[:2*k]
        yield test, first, second[2:]


def comparisons(timing=False):
    sizes = ((5, 15), (202, 15), (202, 21), (202, 24), (202, 25))
    if timing:
        sizes = ((202, 16), (202, 18), (202, 14), (5, 14))
    for level, size in sizes:
        for t in product((level,), (0,), (False, True), (3,), range(5), range(2),
                         range(3), range(3)):
            yield size, t


def follow(timing=False):
    template = run_path(str(model["lab"]["legacy"] / "mirror_run.py"))["template"]
    for size, test in comparisons(timing):
        first = acquire(template, test, False, size)
        second = acquire(template, test, True, size)
        if test[0] == 5:
            assert first == second
        else:
            assert first[:2] == second[:2]
        yield size, test, first, second[2:]


if __name__ == "__main__":
    if "--extent" in sys.argv:
        sys.argv.remove("--extent")
        FILE = HERE / "extent.json.gz"
        replay = follow
    elif "--timing" in sys.argv:
        sys.argv.remove("--timing")
        FILE = HERE / "timing.json.gz"
        replay = partial(follow, timing=True)
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay()), separators=(",", ":")).encode()
    if sys.argv[1:]:
        with FILE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(FILE.read_bytes()) == raw
    print(sha256(raw).hexdigest())
