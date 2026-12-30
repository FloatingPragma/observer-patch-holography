"""Join the two preparations by a paid line of locally triggered repeaters."""

from collections import deque
from dataclasses import replace
from functools import lru_cache
import gzip
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
COMMON = (HERE.parents[8] / "particle_identification/photon/three_flights/pilot"
          / "radar/source/retained/common_clock")
GUIDE = run_path(str(COMMON / "acquire.py"))
TURN, MODEL = GUIDE["TURN"], GUIDE["P"]
chart = MODEL["chart"]
PILOTS = tuple(GUIDE["PILOTS"].values())
F, P, R, B = 62737, 63112, 62742, 62832
# Initial stock and first payee. One resident at each ordinary receiver.
SOURCE = {F: (1, P), P: (3, 63119), R: (2, 62741), B: (2, F),
          62739: (2, R), 62793: (2, B), 62839: (2, B),
          63119: (1, 63116), 63116: (1, 63119)}
SINGLE = ("plain", "late", "both", "cut")
DELAY = {"plain": (), "first": (1,), "late": (2,), "both": (1, 2), "cut": ()}
PAIRS = (("plain", "plain"), ("late", "late"), ("cut", "cut")) + tuple(
    pair for key in ("first", "late", "both", "cut")
    for pair in ((key, "plain"), ("plain", key))
)


def guide_sites():
    ref, _, closing = TURN["design"]["find"]()
    sites = set(ref + closing) | {164, *GUIDE["STORES"], *PILOTS}
    for path in TURN["design"]["base"].values():
        sites.update(path)
    return sites


def path(start, end, forbidden):
    # Order equal-length choices by local door. Keep a collar around each
    # apparatus except the specified connections.
    occupied = guide_sites() | set(SOURCE)
    avoid = occupied | {v for u in occupied for v in chart(u)}
    avoid.discard(end)
    avoid.update(forbidden)
    q = deque([start])
    parent = {start: None}
    while q:
        u = q.popleft()
        if u == end:
            path = []
            while u is not None:
                path.append(u)
                u = parent[u]
            return tuple(reversed(path))
        for v in chart(u):
            if (v not in parent and v not in avoid
                    and not any(MODEL["drain"](w//2) for w in (v, *chart(v)))):
                parent[v] = u
                q.append(v)
    raise AssertionError("No line")


@lru_cache(maxsize=2)
def lines(double):
    first = path(63206, 1932, {63152, 1922, 63159} if double else {63152, 1922})
    if not double:
        return (first,)
    # 62845 receives a source spill before the first report reaches it.
    second = path(63152, 1922, {63201, 62845, *first})
    return first, second


def bend():
    left, right = lines(True)
    assert left[9:12] == (62789, 62882, 62905)
    return (*left[:10], 62812, 62803, 62892, *left[11:]), right


def source(route):
    opening = SOURCE.copy()
    if route != "direct":
        opening[62739] = 1, R
        opening[62793] = 1, B
        opening[63119] = 0, P if route == "one" else 63116
        if route == "two":
            opening[62839] = 1, B
    return opening


def prepare(width, target, settings, relays, sector, swap):
    cells = guide_sites() | set(SOURCE) | relays
    for _ in range(width):
        cells |= {v for u in cells for v in chart(u)}
    mesh = MODEL["native_map"](cells)
    loc = {2*h + k: 2*i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    base = TURN["prepare"](mesh, loc, TURN["design"]["base"][sector, 1], "vacant")
    stock, hand = base.stock.copy(), base.hand.copy()
    # Set the same store and pointing as the corresponding returning guide.
    stock[loc[189]] = int(target == 189)
    stock[loc[1603]] = int(target == 1603)
    for u, (n, v) in settings.items():
        stock[loc[u]] = min(n, 1)
        hand[loc[u]] = chart(u).index(v)
    for u in relays:
        stock[loc[u]] = 1
    assert all(mesh.active[loc[u]] for u in set(SOURCE) | relays)
    # Keep absent doors after all real payers, as in the guide decoder.
    # Otherwise a neighbouring drain can shift the receipt slot by one.
    priority = np.sort(np.where(base.priority < 0, mesh.sink, base.priority), axis=1)
    priority[priority == mesh.sink] = -1
    priority[loc[160]] = base.priority[loc[160]]
    if swap:
        for u in (63154, 62815):
            priority[loc[u]] = priority[loc[u]][::-1].copy()
    opening = replace(base.a, stock=stock, hand=hand, priority=priority)
    bank = MODEL["Settlement"](opening).advance()
    if target == 189:
        for _ in range(2):
            bank = TURN["discharge"](bank, loc, 164)
    assert chart(164)[bank.hand[loc[164]]] == target
    return bank, loc


def acquire(width, target, controls, reverse, name, *, sector=4, swap=False):
    settings = source(name)
    arms = bend() if sector == 2 else lines(len(controls) == 2)
    relays = {63201}.union(*arms)
    base, loc = prepare(width, target, settings, relays, sector, swap)
    advance = GUIDE["advance"]
    repeat = {loc[h] for h in relays}
    # A grant at a motor funds complete turns. Keep the two auxiliary
    # motors exactly as on the guide, extend the 1945 supply past arrival.
    periods = {1945: 216, 1930: 36, 422: 36}
    grants = {loc[h]: 1 + 3*n - int(base.stock[loc[h]]) for h, n in periods.items()}
    pending = {loc[h]: n-1 for h, (n, _) in settings.items() if n > 1}
    grants.update(pending)
    grants[loc[1950]] = 1
    # Reserve for both possible requests at every relay and for collection.
    bank = GUIDE["reserve"](base, {**grants, loc[1950]: 2, **dict.fromkeys(repeat, 4)})
    # The splitter returns one unit to P. A selected branch takes one of
    # its other payments. All receipts, including retired spills, stay signed.
    inputs, collect, gates = {}, {}, {}

    def arm(h, previous, keep):
        i = loc[h]
        inputs[i] = 3 + list(bank.priority[i]).index(loc[previous])
        collect[i] = [loc[v] for v in chart(h) if v not in keep]

    arm(63201, P, {P, *(branch[0] for branch in arms)})
    for branch, control in zip(arms, controls, strict=True):
        gates[loc[branch[len(branch)//2]]] = control
        for previous, h, onward in zip((63201, *branch), branch, (*branch[1:], 1945)):
            # Count reports at 1945 without using them to fund the pilot.
            arm(h, previous, set() if onward == 1945 else {onward})
    for h in periods:
        collect[loc[h]] = [loc[v] for v in chart(h)]
    assert all(bank.a.active[v] for arr in collect.values() for v in arr)

    def retire(i):
        assert bank.stock[i] > 0
        bank.stock[i] -= 1
        bank.stock[bank.a.sink] += 1

    # Begin the source on the original train's starting lane. At 189 the
    # two guide preparations at 164 leave the other lane due first.
    advance(bank, {i: n for i, n in grants.items() if i not in pending}, limit=0)
    if target == 189:
        advance(bank, limit=1, reverse=reverse)
        assert bank.debit[loc[1945]] == 3
        for u in collect[loc[1945]]:
            retire(u)

    origin = loc[1950]
    requests = {}
    sleeping = {}
    while not bank.settled:
        # Match the original guide. Launch after the second pilot payment
        # and collect the returning unit. No report can fund the guide.
        hold = bank.debit[loc[1945]] < 6
        parked = max(0, int(bank.stock[origin])-1) if hold else 0
        bank.stock[origin] -= parked
        bank.stock[bank.a.sink] += parked
        debit, credit = bank.debit.copy(), bank.credit.copy()
        advance(bank, pending, limit=1, reverse=reverse)
        pending = {}
        bank.stock[origin] += parked
        bank.stock[bank.a.sink] -= parked
        for i in np.flatnonzero(bank.debit != debit):
            if i in collect:
                assert bank.debit[i] == debit[i] + 3
                for v in collect[i]:
                    retire(v)
        if bank.debit[origin] and bank.stock[origin] == 2:
            retire(origin)
        for i in list(sleeping):
            sleeping[i] -= 1
            if sleeping[i] == 0:
                del sleeping[i]
                bank.stock[bank.a.sink] -= 1
                bank.stock[i] += 1
                pending[i] = 2
        for i in np.flatnonzero(bank.credit != credit):
            if i not in repeat:
                continue
            if inputs[i] not in bank.words(i)[int(debit[i]+credit[i]):]:
                continue
            requests[i] = requests.get(i, 0) + 1
            assert requests[i] <= 2
            control = gates.get(i, "plain")
            if control == "cut" and requests[i] == 2:
                retire(i)
            elif requests[i] in DELAY[control]:
                assert i not in sleeping
                retire(i)
                sleeping[i] = 2
            else:
                pending[i] = 2
    assert not pending and not sleeping
    assert bank.stock.sum() == base.stock.sum() + sum(grants.values()) + 2*sum(
        int(bank.debit[i])//3 for i in repeat
    )
    assert all(bank.debit[loc[h]] == 3*n for h, n in periods.items())
    assert bank.stock[origin] == 1 and bank.debit[origin] == 1
    assert max(bank.stock[:-1]) <= 1
    return TURN["increments"](GUIDE["pages"](base, loc), GUIDE["pages"](bank, loc))


def replay(layout, create):
    runs = {}
    choices = [(x,) for x in SINGLE] if layout == "single" else PAIRS
    sector = 2 if layout == "bend" else 4
    for target in (1603, 189):
        for name in ("direct", "one", "two"):
            for controls in choices:
                for swap in range(1 + int(layout == "bend" and controls == ("plain", "plain"))):
                    options = dict(sector=sector, swap=bool(swap))
                    books = acquire(2, target, controls, False, name, **options)
                    assert books == acquire(3, target, controls, True, name, **options)
                    key = "/".join((str(target), name, *controls))
                    runs[key + ("/swap" if swap else "")] = books
    wiring = {"single": {"line": (63201, *lines(False)[0])},
              "double": {"lines": lines(True)}, "bend": {"lines": bend()}}[layout]
    raw = json.dumps(dict(runs=runs, **wiring), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / {"single": "books.json.gz", "double": "second.json.gz",
                   "bend": "order.json.xz"}[layout]
    if create:
        with file.open("xb") as out:
            out.write(lzma.compress(raw) if layout == "bend" else gzip.compress(raw, mtime=0))
    decoder = lzma if layout == "bend" else gzip
    assert decoder.decompress(file.read_bytes()) == raw
    print(len(runs), "joined runs match at both collars with reversed enumeration")


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or set(args) - {"--double", "--bend", "--record"}:
        raise SystemExit("Enable assertions. Use --double or --bend, --record to create.")
    replay("bend" if "--bend" in args else "double" if "--double" in args else "single",
           "--record" in args)
