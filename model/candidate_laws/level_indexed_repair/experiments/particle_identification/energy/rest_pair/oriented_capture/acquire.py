"""Free oriented A arrivals, original W sales, and signed face-price measurements."""

import ctypes
from dataclasses import replace
from functools import cache
from itertools import pairwise
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
P, A, B, M, W, K = (BASE[n] for n in ("P", "A", "B", "M", "W", "K"))
from engine import FIELDS, View, native  # noqa: E402

F = (32670748, 32670725, 32676866, 32676889, 32676876, 32670739)
G = (32670737, 32670742, 32670739, 32676876, 32676879, 32676872)
J = (32676868, M, 32674328, 32674317, 32676882, 32676893)
PANEL = sorted(set(F + G + J))
SETTINGS = ("F+", "F-", "G+", "G-", "original")
ARMS = ("flight", "blank", "local", "matched-blank", "matched-local")
PROBES = (32676891, 32674325)


def half(face, sense):
    return tuple(face[(sense * i) % 6] for i in range(4))


def route(setting):
    if setting == "original":
        return BASE["F"]
    face, tail = (F, (A,)) if setting[0] == "F" else (G, (F[3], A))
    return half(face, 1 if setting[1] == "+" else -1) + tail


@cache
def mount(width, reverse):
    old, old_ids = BASE["opening"](width, reverse, "normal", True)
    sites = set((*BASE["MAIN"], *PANEL, *PROBES, 32674305, 32674317, 32676871))
    for _ in range(width):
        sites.update(v for u in tuple(sites) for v in P.chart(u))
    mesh = P.native_map(sites)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(mesh.names) for b in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    hands = mesh.hand.copy()
    for u in old_ids.keys() & ids.keys():
        stock[ids[u]] = old.a.stock[old_ids[u]]
        hands[ids[u]] = old.a.hand[old_ids[u]]
    for u in (*F, *G):
        stock[ids[u]] = 1
    for u in BASE["G"][:-1]:
        hands[ids[u]] = (int(hands[ids[u]]) + 1) % 3
    priority = mesh.priority.copy()
    if reverse:
        for row in priority:
            row[row >= 0] = row[row >= 0][::-1]
    return replace(mesh, stock=stock, hand=hands, priority=priority), ids


def prepare(width, reverse, setting, matched):
    mesh, ids = mount(width, reverse)
    hands = mesh.hand.copy()
    # Both half-circuits are installed before launch. Only the source's first
    # door distinguishes the opposite preparations on a given face.
    for face in (F, G):
        for sense in (-1, 1):
            for u, v in pairwise(half(face, sense)[1:]):
                hands[ids[u]] = P.chart(u).index(v)
        hands[ids[face[0]]] = P.chart(face[0]).index(face[1])
    hands[ids[G[3]]] = P.chart(G[3]).index(F[3])
    hands[ids[F[3]]] = P.chart(F[3]).index(A)
    way = route(setting)
    if setting != "original":
        hands[ids[way[0]]] = P.chart(way[0]).index(way[1])
    for u, v in pairwise(way):
        assert P.chart(u)[hands[ids[u]]] == v
        if matched:
            hands[ids[u]] = (int(hands[ids[u]]) + 1) % 3
    bank = P.Settlement(replace(mesh, hand=hands)).advance()
    assert bank.settled and not bank.debit.any() and not bank.credit.any()
    return bank, ids


def physical(bank, i):
    return 2 * bank.a.names[i // 2] + int(i) % 2


def paid(bank, ids, funds):
    indexes = [ids[u] for u in funds]
    child = P.reserve(bank, indexes)
    P.advance_reserved(child, indexes)
    assert child.settled and not child.stock[child.a.sink]
    delta = child.credit + child.debit - bank.credit - bank.debit
    words = {
        str(physical(child, i)): child.words(i)[-int(delta[i]) :].tobytes().hex()
        for i in np.flatnonzero(delta)
    }
    return child, words


def prices(bank, ids):
    results = {}
    for parity in (0, 1):
        sellers = [u for u in PANEL if u % 2 == parity]
        tap = P.reserve(bank, {ids[u]: 7 for u in sellers})
        view = View(*(getattr(tap, k).ctypes.data for k in FIELDS))
        for u in sellers:
            i = ids[u]
            one = np.asarray([i], dtype=np.int32)
            jobs = []
            for _ in range(6):
                need = 0
                while True:
                    err = native().mounted(
                        ctypes.byref(view),
                        tap.a.sink,
                        tap.a.bea,
                        tap.front.shape[1],
                        one.ctypes.data,
                        1,
                    )
                    if not err:
                        break
                    assert err == 8 and need < 2
                    P.advance_reserved(tap, [i], limit=0)
                    need += 1
                op = int(tap.words(i)[-1])
                v = P.chart(u)[op]
                j = ids[v]
                assert physical(tap, tap.near[i, op]) == v and 3 <= tap.words(j)[-1] < 6
                jobs.append(
                    [
                        need,
                        v,
                        op,
                        int(tap.words(j)[-1]),
                        int(tap.debit[i]),
                        int(tap.credit[j]),
                    ]
                )
            results[str(u)] = jobs
    return results


def run(width, reverse):
    cases = {}
    roster = {}
    for setting in SETTINGS:
        endpoints = {}
        for arm in ARMS:
            bank, ids = prepare(width, reverse, setting, arm.startswith("matched"))
            funds = (
                [route(setting)[0]]
                if arm == "flight"
                else ([A] if "local" in arm else [])
            )
            source, flight = paid(bank, ids, funds)
            load, probe = paid(source, ids, PROBES)
            bills = {}
            for bid in (0, 1, 2):
                bidder, buy = paid(load, ids, [M] * bid)
                buyer, close = paid(bidder, ids, [K])
                success = bool(close.get("32674305"))
                bills[str(bid)] = dict(buy=buy, close=close)
                if success and arm not in endpoints:
                    restoration = [B, M] if source.stock[ids[A]] else [A, B]
                    terminal, receipts = paid(buyer, ids, restoration)
                    bills[str(bid)]["restore"] = receipts
                    endpoints[arm] = (terminal.stock.copy(), terminal.hand.copy())
            case = dict(
                flight=flight,
                probe=probe,
                bills=bills,
                before=prices(bank, ids),
                rest=prices(source, ids),
                at_m=prices(load, ids),
            )
            stages = [
                flight,
                probe,
                *(book for rates in bills.values() for book in rates.values()),
            ]
            witnesses = set(PANEL) | {v for u in PANEL for v in P.chart(u)}
            for stage in stages:
                witnesses.update(map(int, stage))
            witnesses.update(
                physical(bank, i) for i in np.flatnonzero(bank.stock | bank.hand)
            )
            case["opening"] = {
                str(u): [int(bank.stock[ids[u]]), int(bank.hand[ids[u]])]
                for u in witnesses
            }
            for u in witnesses:
                i = ids[u]
                edges = [
                    physical(bank, j) if j != bank.a.sink else None
                    for j in bank.near[i]
                ]
                assert edges == list(P.chart(u))
                incoming = [physical(bank, j) for j in bank.priority[i] if j >= 0]
                roster[str(u)] = [edges, incoming]
            cases[f"{setting}/{arm}"] = case
        for other in ("matched-local", "matched-blank"):
            assert all(
                np.array_equal(a, b)
                for a, b in zip(endpoints["flight"], endpoints[other], strict=True)
            )
    return dict(roster=roster, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on first capture.")
    result = []
    for reverse in (False, True):
        first = run(3, reverse)
        assert first == run(5, reverse)
        result.append(first)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "100 native oriented and control preparations, sales and face-price surveys reproduced."
    )
