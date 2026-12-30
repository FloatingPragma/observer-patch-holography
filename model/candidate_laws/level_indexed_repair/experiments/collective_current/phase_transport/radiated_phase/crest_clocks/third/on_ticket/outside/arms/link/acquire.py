"""Join the two preparations by a paid line of locally triggered repeaters."""

from collections import deque
from dataclasses import replace
from functools import lru_cache
import gzip
import json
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
CONTROL = {"plain": (), "late": (2,), "both": (1, 2), "cut": ()}


def guide_sites():
    ref, _, closing = TURN["design"]["find"]()
    sites = set(ref + closing) | {164, *GUIDE["STORES"], *PILOTS}
    for path in TURN["design"]["base"].values():
        sites.update(path)
    return sites


@lru_cache(maxsize=1)
def line():
    # Order equal-length choices by local door. Keep a collar around each
    # apparatus except the specified connections.
    occupied = guide_sites() | set(SOURCE)
    avoid = occupied | {v for u in occupied for v in chart(u)}
    avoid.update((63152, 1922))
    avoid.discard(1932)
    q = deque([63206])
    parent = {63206: None}
    while q:
        u = q.popleft()
        if u == 1932:
            path = []
            while u is not None:
                path.append(u)
                u = parent[u]
            return (63201, *reversed(path))
        for v in chart(u):
            if (v not in parent and v not in avoid
                    and not any(MODEL["drain"](w//2) for w in (v, *chart(v)))):
                parent[v] = u
                q.append(v)
    raise AssertionError("No line")


def source(route):
    opening = SOURCE.copy()
    if route != "direct":
        opening[62739] = 1, R
        opening[62793] = 1, B
        opening[63119] = 0, P if route == "one" else 63116
        if route == "two":
            opening[62839] = 1, B
    return opening


def prepare(width, target, settings):
    cells = guide_sites() | set(SOURCE) | set(line())
    for _ in range(width):
        cells |= {v for u in cells for v in chart(u)}
    mesh = MODEL["native_map"](cells)
    loc = {2*h + k: 2*i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    base = TURN["prepare"](mesh, loc, TURN["design"]["base"][4, 1], "vacant")
    stock, hand = base.stock.copy(), base.hand.copy()
    # Set the same store and pointing as the corresponding returning guide.
    stock[loc[189]] = int(target == 189)
    stock[loc[1603]] = int(target == 1603)
    for u, (n, v) in settings.items():
        stock[loc[u]] = min(n, 1)
        hand[loc[u]] = chart(u).index(v)
    for u in line():
        stock[loc[u]] = 1
    assert all(mesh.active[loc[u]] for u in set(SOURCE) | set(line()))
    # Keep absent doors after all real payers, as in the guide decoder.
    # Otherwise a neighbouring drain can shift the receipt slot by one.
    priority = np.sort(np.where(base.priority < 0, mesh.sink, base.priority), axis=1)
    priority[priority == mesh.sink] = -1
    priority[loc[160]] = base.priority[loc[160]]
    opening = replace(base.a, stock=stock, hand=hand, priority=priority)
    bank = MODEL["Settlement"](opening).advance()
    if target == 189:
        for _ in range(2):
            bank = TURN["discharge"](bank, loc, 164)
    assert chart(164)[bank.hand[loc[164]]] == target
    return bank, loc


def acquire(width, target, control, reverse, name):
    settings = source(name)
    base, loc = prepare(width, target, settings)
    advance = GUIDE["advance"]
    route = (P, *line(), 1945)
    repeat = {loc[h]: h for h in line()}
    # A grant at a motor funds complete turns. Keep the two auxiliary
    # motors exactly as on the guide, extend the 1945 supply past arrival.
    periods = {1945: 216, 1930: 36, 422: 36}
    grants = {loc[h]: 1 + 3*n - int(base.stock[loc[h]]) for h, n in periods.items()}
    pending = {loc[h]: n-1 for h, (n, _) in settings.items() if n > 1}
    grants.update(pending)
    grants[loc[1950]] = 1
    # Reserve for both possible requests at every relay and for collection.
    bank = GUIDE["reserve"](base, {**grants, loc[1950]: 2, **dict.fromkeys(repeat, 4)})
    # Each three-door payment leaves one selected output on the wire.
    # The first repeater also returns a unit to P to fund its second signal.
    collect = {}
    inputs = {}
    for previous, h, onward in zip(route, route[1:], route[2:]):
        i = loc[h]
        inputs[i] = 3 + list(bank.priority[i]).index(loc[previous])
        keep = {onward, P} if h == 63201 else {onward}
        collect[i] = [loc[v] for v in chart(h) if v not in keep]
    # Count both reports at 1945 without using them to fund the pilot.
    collect[loc[1932]].append(loc[1945])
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

    gate = loc[line()[len(line()) // 2]]
    origin = loc[1950]
    requests = {}
    sleeping = 0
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
        if sleeping:
            sleeping -= 1
            if sleeping == 0:
                bank.stock[bank.a.sink] -= 1
                bank.stock[gate] += 1
                pending[gate] = 2
        for i in np.flatnonzero(bank.credit != credit):
            if i not in repeat:
                continue
            if inputs[i] not in bank.words(i)[int(debit[i]+credit[i]):]:
                continue
            requests[i] = requests.get(i, 0) + 1
            assert requests[i] <= 2
            if i == gate and control == "cut" and requests[i] == 2:
                retire(i)
            elif i == gate and requests[i] in CONTROL[control]:
                assert not sleeping
                retire(i)
                sleeping = 2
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


def replay(create):
    runs = {}
    for target in (1603, 189):
        for name in ("direct", "one", "two"):
            for control in CONTROL:
                books = acquire(2, target, control, False, name)
                assert books == acquire(3, target, control, True, name)
                runs[f"{target}/{name}/{control}"] = books
    raw = json.dumps(dict(line=line(), runs=runs), sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if create:
        with file.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(runs), "joined runs match at both collars with reversed enumeration")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for initial acquisition.")
    replay(bool(sys.argv[1:]))
