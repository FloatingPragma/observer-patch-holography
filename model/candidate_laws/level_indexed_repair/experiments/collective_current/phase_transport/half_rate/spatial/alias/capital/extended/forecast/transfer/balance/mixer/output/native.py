"""Directly buy three jobs and verify boundary neighbours on four complete Level 5 runs."""

import json
from pathlib import Path
from runpy import run_path
import sys

S = run_path(str(Path(__file__).resolve().with_name("read.py")))
A, M, Q = S["A"], S["M"], S["Q"]
BASE = A["A"]
SRC = run_path(str(BASE["A"]["LAB"]["LAB"] / "acquire.py"))
K = SRC["PRICE"]["K"]


def purchase(bank, nodes, site, order):
    copy = K["fork"](bank)
    send, _ = BASE["mounting"](K, copy)
    v = nodes[site]
    hand = copy.hand[v]
    calls, payments = [], []

    def request(grant=0):
        reply = send(v, grant)
        calls.append([grant, reply])
        return reply

    for peer in order:
        w = nodes[peer]
        i, j = len(copy.words(v)), len(copy.words(w))
        if request():
            assert not request(1) and not request()
        assert len(copy.words(v)) == i + 1 and len(copy.words(w)) == j + 1
        slot = copy.words(v)[i] % 8
        assert slot < 3 and copy.near[v, slot] == w
        assert copy.words(w)[j] % 8 == 3 + list(copy.priority[w]).index(v)
        assert copy.words(w)[j] // 8 == copy.words(v)[i] // 8
        payments.append(
            [peer, i + 1, int(copy.words(v)[i]), j + 1, int(copy.words(w)[j])]
        )
    assert request() == 8 and copy.stock[v] == 1 and copy.hand[v] == hand
    return calls, payments


def check():
    _, readers, rings, chart, sites = Q["LAB"]["layout"](5)
    u, c, d, w, y, b, n, a, z = S["stations"](rings, chart)
    selected = {
        ("fbf", 1): (2, 1, 0),
        ("fbo", 1): (1, 0, 2),
        ("f-o", 4): (2, 1, 1),
        ("f-f", 4): (1, 0, 2),
    }
    original = {
        (key, k): copies[3]
        for level, scan, key, k, copies in M["load"]("FILE", M["FIRST"])
        if level == 5 and scan == 0
    }
    free = Q["load"]()["5/0"]
    receipts = []
    for (key, k), predicted in selected.items():
        bank, nodes, early = SRC["prepare"](
            5, False, chart, sites, rings, key, SRC["SP"]["RIG"]["TABLE"]
        )
        assert early == free[key][0]
        v = nodes[n]
        for peer in (a, z):
            i = int(bank.near[v, chart[n][0].index(peer)])
            assert 2 * int(bank.a.names[i // 2]) + i % 2 == peer
            nodes[peer] = i
        centre, _, primary, _ = readers[1]
        i = nodes[centre]
        slot = 3 + chart[centre][1].index(primary)
        start = len(bank.words(i))
        while bank.words(i)[start:].tobytes().count(slot) < k:
            assert not bank.settled
            bank.advance(limit=1)
        bank = K["fork"](bank)
        send, args = BASE["mounting"](K, bank)
        for v in A["roles"](rings)[2:]:
            assert not send(nodes[v], True)
        h = 3 if k == 1 else 5
        orders = {c: (d, b, u), b: (c, y, n), n: (b, z, a)}
        deadlines = {c: 2 * h, b: 2 * h, n: h + 2}
        samples = {}
        positions = bank.credit + bank.debit
        for j, archive in enumerate(original[key, k]):
            if j == 20:
                bank = K["fork"](bank)
                _, args = BASE["mounting"](K, bank)
            assert K["native"]().advance(*args, 0, 1) == 0
            pages = {
                v: bank.words(i)[positions[i] :].tobytes() for v, i in nodes.items()
            }
            assert {str(v): pages[v].hex() for v in chart if pages[v]} == archive
            positions = bank.credit + bank.debit
            for x, y0 in ((n, a), (a, n), (n, z), (z, n)):
                i, j0 = nodes[x], nodes[y0]
                assert [
                    q // 8 for q in pages[x] if q % 8 == list(bank.near[i]).index(j0)
                ] == [
                    q // 8
                    for q in pages[y0]
                    if q % 8 == 3 + list(bank.priority[j0]).index(i)
                ]
            for site, order in orders.items():
                inc = pages[site]
                if site == n:
                    hit = (3 + chart[n][1].index(b)) in {q % 8 for q in inc}
                else:
                    hit = inc and inc[0] % 8 >= 3
                if hit:
                    deadlines[site] -= 1
                    if deadlines[site] == 0:
                        samples[site] = purchase(bank, nodes, site, order)
        for site, price in zip(orders, predicted, strict=True):
            calls, transfers = samples[site]
            assert sum(g for g, _ in calls) == price
            receipts.append([key, k, site, calls, transfers])
        print(key, k, "grants for three jobs at C B N", predicted)
    data = (
        "[\n"
        + ",\n".join(json.dumps(r, separators=(",", ":")) for r in receipts)
        + "\n]\n"
    )
    file = S["HERE"] / "purchases.json"
    if sys.argv[1:]:
        with file.open("x") as f:
            f.write(data)
    assert file.read_text() == data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    check()
