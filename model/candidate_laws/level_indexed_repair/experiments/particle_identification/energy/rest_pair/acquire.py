"""Two passive catches, one common work threshold and a delayed compensation."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "charge"))
import ternary  # noqa: E402

P = ternary.physical
A, B, M, W, K = 32676894, 32674330, 32674307, 32674310, 32674309
F = (32670726, 32670725, 32676866, 32676889, A)
G = (32674318, 32674315, B)
LEFT = (A, 32676893, 32676868, M)
RIGHT = (B, 32674335, 32674328, M)
MAIN = (*F, *G, *LEFT[1:-1], *RIGHT[1:-1], M, W, K)
PARK = set(MAIN) - {A, B, M, W}
SUPPLY = 32676982
LONG_A = (
    SUPPLY,
    32676979,
    32676988,
    32676965,
    32676874,
    32676879,
    32676876,
    32676889,
    A,
)
LONG_B = (SUPPLY, 32676977, 32676880, 32674313, 32674318, 32674315, B)
ARRIVAL = {"A": F[0], "B": G[0]}


@cache
def opening(width, reverse, cut, paid=False):
    shared = cut.startswith("shared")
    seen = set(MAIN)
    if shared:
        seen.update((*LONG_A, *LONG_B))
    for _ in range(width):
        seen.update(v for u in tuple(seen) for v in P.chart(u))
    mesh = P.native_map(seen)
    ids = {2 * h + b: 2 * i + b for i, h in enumerate(mesh.names) for b in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    for u in PARK:
        stock[ids[u]] = 1
    hand = mesh.hand.copy()
    for path in (F, G, LEFT, RIGHT, (M, W, 32674305), (K, W)):
        for u, v in zip(path, path[1:]):
            hand[ids[u]] = P.chart(u).index(v)
    if shared:
        for path in (LONG_A, LONG_B):
            for u, v in zip(path, path[1:]):
                stock[ids[u]] = 1
                hand[ids[u]] = P.chart(u).index(v)
        assert P.chart(SUPPLY) == (LONG_A[1], 32676981, LONG_B[1])
    if cut in ("left", "shared_break"):
        hand[ids[32676868]] = P.chart(32676868).index(32676871)
    if cut == "right":
        hand[ids[32674328]] = P.chart(32674328).index(32674317)
    if cut == "divert":
        hand[ids[32674315]] = P.chart(32674315).index(32674404)
    if paid:
        for u, v in ((32676891, A), (32674325, B)):
            stock[ids[u]] = 1
            hand[ids[u]] = P.chart(u).index(v)
        if cut == "resident":
            stock[ids[M]] = 1
    priority = mesh.priority.copy()
    if reverse:
        for row in priority:
            row[row >= 0] = row[row >= 0][::-1]
    bank = P.Settlement(
        replace(mesh, stock=stock, hand=hand, priority=priority)
    ).advance()
    assert bank.settled and not bank.mask[stock > 0].any()
    return bank, ids


def scan(
    width,
    rev,
    paid=False,
    balance=False,
    shared=False,
    reset=False,
    standard_test=False,
    follow=False,
):
    roster = {}

    def table(bank, ids, u):
        i = ids[u]
        if u not in roster:
            incoming = tuple(
                2 * bank.a.names[j // 2] + int(j) % 2
                for j in bank.a.priority[i]
                if j >= 0
            )
            assert set(incoming) == {v for v in P.chart(u) if not P.drain(v // 2)}
            roster[u] = (P.chart(u), incoming)

    def pay(bank, ids, funds):
        indexes = [ids[u] for u in funds]
        shot = P.reserve(bank, indexes)
        P.advance_reserved(shot, indexes)
        assert shot.settled and not shot.remaining and not shot.stock[shot.a.sink]
        words = {}
        before = bank.credit + bank.debit
        for j in np.flatnonzero(shot.credit + shot.debit != before):
            i = int(j)
            u = 2 * shot.a.names[i // 2] + i % 2
            table(shot, ids, u)
            w = shot.words(i)[int(before[i]) :].tobytes()
            assert all(k < 6 for k in w)
            words[u] = w.hex()
        return shot, words

    result = {}
    if standard_test:
        base, ids = opening(width, rev, "normal", True)
        mains = (*MAIN, 32676891, 32674325)
        source, cap = pay(base, ids, list(ARRIVAL.values()))
        for u in mains:
            table(base, ids, u)
            state, first = pay(source, ids, [u] if not source.stock[ids[u]] else [])
            a, b, c = P.chart(u)
            tests = []
            for funds in ([u] * 3, [a, b, c], [b, b, c]):
                end, words = pay(state, ids, funds)
                _, challenge = pay(end, ids, [u])
                if len(tests) == 0:
                    reference = end
                if len(tests) < 2:
                    assert all(
                        np.array_equal(getattr(reference, x), getattr(end, x))
                        for x in ("hand", "stock")
                    )
                tests.append(
                    [words, challenge, pay(end, ids, [a])[1]]
                    if follow
                    else [words, challenge]
                )
            result[u] = [first, tests]
        for u in roster.keys() - set(mains):
            assert base.stock[ids[u]] == 0 and base.hand[ids[u]] == 0
        return dict(roster=roster, capture=cap, tests=result)
    if reset:
        base, ids = opening(width, rev, "normal", True)
        mains = (*MAIN, 32676891, 32674325)
        for u in mains:
            table(base, ids, u)
        menu = ("", "A", "B", "AB")
        for method in ("flight", "local"):
            result[method] = rows = {}
            for key in menu:
                delivered = key if method == "flight" else ""
                hand = base.a.hand.copy()
                for c, path in zip("AB", (F, G), strict=True):
                    if c not in delivered:
                        for u in path[:-1]:
                            hand[ids[u]] = (hand[ids[u]] + 1) % 3
                origin = P.Settlement(replace(base.a, hand=hand)).advance()
                first = {
                    u: [int(origin.stock[ids[u]]), int(origin.hand[ids[u]])]
                    for u in mains
                }
                rest, capture = pay(
                    origin,
                    ids,
                    [
                        ARRIVAL[c] if method == "flight" else dict(A=A, B=B)[c]
                        for c in key
                    ],
                )
                if method == "flight" and not key:
                    blank = rest
                assert blank.progress[0] % 2 == rest.progress[0] % 2
                assert np.array_equal(blank.hand, rest.hand)
                expected = blank.stock.copy()
                for c in key:
                    expected[ids[dict(A=A, B=B)[c]]] += 1
                assert np.array_equal(rest.stock, expected)
                load, probe = pay(rest, ids, [32676891, 32674325])
                trials = []
                for price in range(3):
                    bid, job = pay(load, ids, [M] * price)
                    seen, close = pay(bid, ids, [K])
                    assert seen.progress[0] % 2 == int(32674305 in close)
                    renew = {}
                    for local in menu:
                        final, words = pay(
                            seen,
                            ids,
                            [A if "A" in local else M, B if "B" in local else M],
                        )
                        renew[local] = words
                        if price == 2 - len(key) and local == "".join(
                            c for c in "AB" if c not in key
                        ):
                            if method == "flight" and not key:
                                standard = final
                            assert standard.progress[0] % 2 == final.progress[0] % 2
                            for field in (
                                "stock",
                                "hand",
                                "mask",
                                "page",
                                "front",
                                "known",
                                "direct",
                                "offer",
                                "ack",
                                "first",
                            ):
                                assert np.array_equal(
                                    getattr(standard, field), getattr(final, field)
                                ), field
                    trials.append([job, close, renew])
                rows[key] = dict(
                    first=first, capture=capture, probe=probe, tests=trials
                )
        for u in roster.keys() - set(mains):
            assert base.stock[ids[u]] == 0 and base.hand[ids[u]] == 0
        return dict(roster=roster, tests=result)
    if shared:
        for cut in ("shared", "shared_break"):
            base, ids = opening(width, rev, cut, True)
            main = set(MAIN) | set(LONG_A) | set(LONG_B) | {32676891, 32674325}
            for u in main:
                table(base, ids, u)
            first = {u: [int(base.stock[ids[u]]), int(base.hand[ids[u]])] for u in main}
            rows = {}
            result[cut] = dict(first=first, rows=rows)
            for label, steps in (
                ("blank", []),
                ("one", [1]),
                ("pair", [1, 1]),
                ("joint", [2]),
                ("extra", [3]),
            ):
                rest = base
                events = []
                for count in steps:
                    rest, out = pay(rest, ids, [SUPPLY] * count)
                    events.append(out)
                assert not pay(rest, ids, [])[1]
                trials = []
                for price in range(3):
                    change = []
                    active = rest
                    for _ in range(price):
                        active, out = pay(active, ids, [SUPPLY])
                        change.append(out)
                    measured, probe = pay(active, ids, [32676891, 32674325])
                    end, close = pay(measured, ids, [K])
                    trials.append([change, probe, close])
                    if (
                        cut == "shared"
                        and len(steps) + price == 2
                        and label in ("blank", "one", "pair")
                    ):
                        if label == "blank":
                            final = end
                        assert end.funding_log == final.funding_log
                        assert all(
                            np.array_equal(end.words(i), final.words(i))
                            for i in np.flatnonzero(end.a.active)
                        )
                        for field in (
                            "stock",
                            "hand",
                            "mask",
                            "page",
                            "front",
                            "credit",
                            "debit",
                        ):
                            assert np.array_equal(
                                getattr(final, field), getattr(end, field)
                            ), field
                rows[label] = dict(capture=events, tests=trials)
        return dict(roster=roster, tests=result)
    if balance:
        base, ids = opening(width, rev, "normal", True)
        for u in (*MAIN, 32676891, 32674325):
            table(base, ids, u)
        for key in ("", "A", "B", "AB"):
            rest, cap = pay(base, ids, [ARRIVAL[k] for k in key])
            trials = {}
            for bid in ("", "A", "B", "AB"):
                filled, top = pay(rest, ids, [ARRIVAL[k] for k in bid])
                load, probe = pay(filled, ids, [32676891, 32674325])
                end, close = pay(load, ids, [K])
                trials[bid] = [top, probe, close]
            result[key] = dict(capture=cap, trials=trials)
        return dict(roster=roster, tests=result)
    if paid:
        for mode in ("normal", "resident"):
            base, ids = opening(width, rev, mode, True)
            main = (*MAIN, 32676891, 32674325)
            for u in main:
                table(base, ids, u)
            first = {u: [int(base.stock[ids[u]]), int(base.hand[ids[u]])] for u in main}
            rows = {}
            result[mode] = dict(first=first, rows=rows)
            order = "BA" if rev else "AB"
            refs = None
            for key, grants in (
                ("", []),
                ("A", [F[0]]),
                ("B", [G[0]]),
                ("AB", [F[0], G[0]]),
                ("substitute", [A, B]),
                ("overload", [A, A]),
            ):
                rest, capture = pay(base, ids, grants)
                assert not pay(rest, ids, [])[1]
                prices = {
                    u: [pay(rest, ids, [u] * i)[1] for i in (1, 2)] for u in (A, B)
                }
                load, probe = pay(rest, ids, [32676891, 32674325])
                tests = []
                for price in range(3):
                    work, job = pay(load, ids, [M] * price)
                    _, close = pay(work, ids, [K])
                    tests.append([job, close])
                row = rows[key] = dict(
                    capture=capture, probe=probe, tests=tests, prices=prices
                )
                if mode == "normal" and key in ("", "A", "B", "AB"):
                    late = []
                    end = load
                    for c in order:
                        if c not in key:
                            end, out = pay(end, ids, [ARRIVAL[c]])
                            late.append([c, out])
                    end, spent = pay(end, ids, [K])
                    row.update(late=late, spent=spent)
                    if refs is None:
                        refs = end
                    for field in (
                        "stock",
                        "hand",
                        "mask",
                        "page",
                        "front",
                        "credit",
                        "debit",
                    ):
                        assert np.array_equal(
                            getattr(refs, field), getattr(end, field)
                        ), field
        return dict(roster=roster, tests=result)
    for cut in ("normal", "left", "right", "divert"):
        base, ids = opening(width, rev, cut)
        for u in MAIN:
            table(base, ids, u)
        first = {u: [int(base.stock[ids[u]]), int(base.hand[ids[u]])] for u in MAIN}
        rows = {}
        result[cut] = dict(first=first, rows=rows)
        for label in ("", "A", "B", "AB", "AA", "BB") if cut == "normal" else ("AB",):
            rest, capture = pay(base, ids, [ARRIVAL[c] for c in label])
            assert all(int(rest.stock[ids[u]]) <= 1 for u in MAIN)
            repeat, quiet = pay(rest, ids, [])
            assert not quiet
            # Fixed interrogation, then bid at M alone, then W's closing ticket.
            tests = []
            load, probe = pay(repeat, ids, [A, B])
            for price in range(3):
                work, job = pay(load, ids, [M] * price)
                _, close = pay(work, ids, [K])
                tests.append([job, close])
            row = rows[label] = dict(capture=capture, probe=probe, tests=tests)
            if cut == "normal" and label in ("", "A", "B", "AB"):
                end, late = pay(load, ids, [ARRIVAL[c] for c in "AB" if c not in label])
                row["late"] = late
                if not label:
                    reference = end
                for field in (
                    "stock",
                    "hand",
                    "mask",
                    "page",
                    "front",
                    "credit",
                    "debit",
                ):
                    assert np.array_equal(
                        getattr(reference, field), getattr(end, field)
                    ), field
    return dict(roster=roster, tests=result)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {
        "--record",
        "--paid",
        "--balance",
        "--shared",
        "--reset",
        "--standard",
        "--follow",
    }:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    paid = "--paid" in sys.argv[1:]
    balance = "--balance" in sys.argv[1:]
    shared = "--shared" in sys.argv[1:]
    reset = "--reset" in sys.argv[1:]
    follow = "--follow" in sys.argv[1:]
    standard_test = follow or "--standard" in sys.argv[1:]
    assert sum([balance, paid, shared, reset, standard_test]) <= 1
    data = [
        scan(3, rev, paid, balance, shared, reset, standard_test, follow)
        for rev in (False, True)
    ]
    assert data == [
        scan(5, rev, paid, balance, shared, reset, standard_test, follow)
        for rev in (False, True)
    ]
    p = HERE / (
        "balance.json.gz" if balance else "paid.json.gz" if paid else "books.json.gz"
    )
    if shared:
        p = HERE / "shared.json.gz"
    if reset:
        p = HERE / "reset.json.gz"
    if standard_test:
        p = HERE / ("follow.json.gz" if follow else "standard.json.gz")
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Both collars and both intake orders checked.")
