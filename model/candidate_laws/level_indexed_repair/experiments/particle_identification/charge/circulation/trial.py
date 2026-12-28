"""Free two-circuit flights with isolated task challenges on copies of paid prefixes."""

import ctypes
from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import physical, measure, SITES  # noqa: E402
from engine import native, View, FIELDS  # noqa: E402

A = (33360903, 33360896, 32674305, 32674310, 32674309, 33360898)
B = (32676889, 32676866, 32676871, 32676868, 32676893, 32676894)
BRIDGE = 32674307
ENDS = 33360900, 32676876
LEADS = (
    (
        (33363982, 33363981, 33363992, 33363971, 33360900),
        (33360908, 33360921, 33360926, 33360925, 33360900),
        (33358336, 33363969, 33363974, 33363971, 33360900),
    ),
    (
        (32670746, 32670751, 32670748, 32670739, 32676876),
        (32676884, 32676891, 32676874, 32676879, 32676876),
        (32670726, 32670725, 32670748, 32670739, 32676876),
    ),
)
PANEL = set(A + B + (BRIDGE,))


def apparatus(width, reverse, d):
    edges = {}

    def route(path):
        for u, v in zip(path, path[1:]):
            assert edges.setdefault(u, v) == v

    first, last = (A, B) if not d else (B, A)
    for lead in LEADS[d]:
        route(lead + (first[0],))
    for x, y in ((1, 2), (5, 4)):
        route((first[x], first[y], first[3], BRIDGE, last[3]))
        route((last[y], last[x], last[0], ENDS[1 - d]))
    # The pilot is allowed one issue, to a vacant side. A grant to that
    # vacancy instead leaves the fork able to use its original exit.
    pilots = []
    for u, one, two in ((first[0], first[1], first[5]), (last[3], last[2], last[4])):
        chart = physical.chart(u)
        a, b = (one, two) if chart[(chart.index(one) + 1) % 3] == two else (two, one)
        assert chart[(chart.index(a) + 1) % 3] == b
        edges[u] = a
        pilots.append((a, u))
    catch = ENDS[1 - d]
    edges[catch] = physical.chart(catch)[0]
    vacancies = {catch, *(p[0] for p in pilots)}
    assert not any(physical.drain(u // 2) for u in edges)
    parked = (SITES | set(edges)) - vacancies
    cover = set(edges) | set(edges.values()) | SITES
    for _ in range(width):
        cover |= {v for u in cover for v in physical.chart(u)}
    bare = physical.native_map(cover)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(bare.names) for k in (0, 1)}
    stock = np.zeros_like(bare.stock)
    hand = bare.hand.copy()
    for u in parked:
        stock[ids[u]] = 1
    for u, v in edges.items():
        hand[ids[u]] = physical.chart(u).index(v)
        assert bare.near[ids[u], hand[ids[u]]] == ids[v]
    order = bare.priority.copy() if reverse else np.sort(bare.near, axis=1)
    order[order == bare.sink] = -1
    cold = physical.Settlement(
        replace(bare, hand=hand, stock=stock, priority=order)
    ).advance()
    return cold, ids, pilots, sorted(parked)


def prices(base, ids, sites, roster, *, through_cost=False):
    # Two independent laboratory copies. On each, all payees are held.
    report = {}
    for lane in (0, 1):
        senders = sorted(u for u in sites if u % 2 == lane)
        bank = physical.reserve(base, {ids[u]: 4 for u in senders})
        view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
        for u in senders:
            i = ids[u]
            job = ctypes.c_int32(i)
            doors = physical.chart(u)
            assert all(v % 2 != lane for v in doors)
            assert all(
                not physical.drain(v // 2) and bank.near[i, k] == ids[v]
                for k, v in enumerate(doors)
            )

            def act():
                return native().mounted(
                    ctypes.byref(view),
                    bank.a.sink,
                    bank.a.bea,
                    bank.front.shape[1],
                    ctypes.byref(job),
                    1,
                )

            out = []
            funding = 0
            # A later target occurrence resolves a price clipped at zero.
            while len(out) < 3 or (through_cost and out[-3][0] == 0):
                previous = int(bank.debit[i])
                result = act()
                if result == 8:
                    assert funding < 4 and bank.debit[i] == previous
                    physical.advance_reserved(bank, [i], limit=0)
                    funding += 1
                    continue
                assert result == 0 and bank.debit[i] == previous + 1
                k = int(bank.words(i)[-1])
                assert 0 <= k < 3
                v = doors[k]
                j = ids[v]
                slot = int(bank.words(j)[-1])
                assert 3 <= slot < 6 and bank.priority[j, slot - 3] == i
                ordinal = int(bank.sent[i, k])
                assert ordinal == sum(int(w) == slot for w in bank.words(j))
                for t in (u, v):
                    sides = physical.chart(t)
                    payers = sorted(
                        (w for w in sides if not physical.drain(w // 2)),
                        reverse=list(bank.priority[ids[t]])
                        == sorted(bank.priority[ids[t]], reverse=True),
                    )
                    assert [ids[w] for w in payers] == [
                        n for n in bank.priority[ids[t]] if n >= 0
                    ]
                    assert roster.setdefault(t, (sides, tuple(payers))) == (
                        sides,
                        tuple(payers),
                    )
                out.append(
                    [
                        funding,
                        k,
                        ordinal,
                        int(bank.credit[i]),
                        v,
                        slot,
                        int(bank.credit[j]),
                    ]
                )
            report[u] = out
    return report


def source_meter(bank, ids, roster):
    _, stage = measure(bank, ids, sorted(SITES), roster)
    return stage["books"]


def launch(ready, ids, source, catch, roster, substitute):
    bank = physical.reserve(ready, [ids[source]])
    physical.advance_reserved(bank, [ids[source]], limit=0)
    activity = ready.credit + ready.debit
    samples = {}
    legs = []
    while True:
        if bank.settled:
            if substitute is None or len(legs) != 9:
                break
            assert legs[-1][2] == BRIDGE and not bank.debit[ids[BRIDGE]]
            bank = physical.reserve(bank, [ids[substitute]])
            physical.advance_reserved(bank, [ids[substitute]], limit=0)
            # Keep a separate admission record. No tenth ticket is assumed.
            legs.append(dict(grant=substitute))
        bank.advance(limit=1)
        changes = bank.credit + bank.debit
        moved = np.flatnonzero(changes != activity)
        if len(moved):
            assert len(moved) == 2 and all(changes[moved] - activity[moved] == 1)
            u, v = sorted(moved, key=lambda j: int(bank.words(j)[-1]))
            k, r = int(bank.words(u)[-1]), int(bank.words(v)[-1])
            assert (
                k < 3 <= r < 6 and bank.near[u, k] == v and bank.priority[v, r - 3] == u
            )
            a, b = (2 * bank.a.names[j // 2] + int(j % 2) for j in (u, v))
            assert physical.chart(a)[k] == b
            legs.append(
                [
                    a,
                    k,
                    b,
                    r,
                    int(bank.sent[u, k]),
                    int(bank.credit[u]),
                    int(bank.credit[v]),
                ]
            )
            if len(legs) in (6, 9, 11, 12, 14):
                samples[len(legs)] = prices(bank, ids, PANEL | {catch}, roster)
        activity = changes
    assert len(legs) == 14 and legs[-1][2] == catch
    return dict(legs=legs, samples=samples, meter=source_meter(bank, ids, roster))


def run(width, mode):
    broken = mode == "split"
    rosters = [{}, {}]
    cases = {}
    for reverse, d in product(range(2), repeat=2):
        roster = rosters[reverse]
        cold, ids, pilots, parked = apparatus(width, reverse, d)
        catch = ENDS[1 - d]
        substitute = None
        if broken:
            shifted = cold.a.stock.copy()
            shifted[ids[BRIDGE]] = 0
            parked.remove(BRIDGE)
            assert BRIDGE not in SITES
            cold = physical.Settlement(replace(cold.a, stock=shifted)).advance()
            substitute = (B if d == 0 else A)[3]
        for x, y in product(range(2), repeat=2):
            start = cold
            grants = [pilots[0][x], pilots[1][y]]
            if mode == "preset":
                hand = cold.a.hand.copy()
                for setting, (_, fork) in zip((x, y), pilots, strict=True):
                    h = ids[fork]
                    hand[h] = (hand[h] + setting) % 3
                start = physical.Settlement(replace(cold.a, hand=hand)).advance()
                grants = [v for v, _ in pilots]
            ready, prep = measure(start, ids, grants, roster)
            assert all(
                ready.stock[ids[u]] == int(not (broken and u == BRIDGE))
                for u in SITES | PANEL
            )
            trials = {
                lead[0]: launch(ready, ids, lead[0], catch, roster, substitute)
                for lead in LEADS[d]
            }
            cases[f"{reverse}/{d}/{x}/{y}"] = dict(
                parked=parked,
                prep=prep,
                opening=prices(ready, ids, PANEL | {catch}, roster),
                blank=source_meter(ready, ids, roster),
                trials=trials,
            )
    return dict(rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record for a new archive.")
    for mode in ("preset", "split", "books"):
        first = run(5, mode)
        assert first == run(8, mode)
        raw = json.dumps(first, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / (mode + ".json.gz")
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
        print(
            path.name,
            "48 exposures and 256 price panels agree on both collars.",
            flush=True,
        )
