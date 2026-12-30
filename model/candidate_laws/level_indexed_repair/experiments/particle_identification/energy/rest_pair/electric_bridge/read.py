"""Reconstruct paid records and check both electric accounts with exact arithmetic."""

import gzip
import json
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

HERE = Path(__file__).resolve().parent
REST = HERE.parent
D, INNER, B, J, T, N = 32674318, 32674315, 32674330, 32674325, 32674317, 32674335
X, Y, Z = 32674404, 32674418, 32674326
K, M, L, U, A, V = 32674328, 32674307, 32676893, 32676868, 32676894, 32676882
WORK = (B, INNER, J)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def paid(book, charts):
    issued, received = Counter(), Counter()
    for addr, page in book.items():
        u = int(addr)
        for mark in bytes.fromhex(page):
            assert mark < 6
            if mark < 3:
                issued[u, charts[u][0][mark]] += 1
            else:
                received[charts[u][1][mark - 3], u] += 1
    assert issued == received
    return issued


def bid(record, charts):
    u, v, out, inc = record["ticket"]
    assert record["grants"] == record["refused"] in (0, 1, 2)
    assert record["book"] == {str(u): bytes([out]).hex(), str(v): bytes([inc]).hex()}
    assert paid(record["book"], charts) == {(u, v): 1}
    return u, v, record["grants"], out


def check_guide(deck, charts, original, reverse):
    free_states = {}
    observations = set()
    for kind, data in deck.items():
        assert data["inbound"] == original["tests"][kind]["B"]["capture"]
        assert paid(data["inbound"], charts) == (
            Counter({(D, INNER): 1, (INNER, B): 1}) if kind == "flight" else {}
        )
        for resident, bids in data["paired"].items():
            s = [bid(r, charts) for r in bids]
            if reverse:
                s.reverse()
            source, receiver, price_B, _ = s[0]
            assert (source, receiver, price_B) == (B, N, 1 if resident == "held" else 2)
            source, route, price_D, _ = s[1]
            assert (source, route, price_D) == (D, T if kind == "flight" else INNER, 1)
            observations.add((price_B, route))
        free = data["free"]
        assert paid(free["book"], charts) == (
            {(D, T): 1} if kind == "flight" else {(D, INNER): 1, (INNER, B): 1}
        )
        free_states[kind] = {int(u): r for u, r in free["closing"].items()}
    assert len(observations) == 4
    flight, local = free_states["flight"], free_states["local"]
    assert {
        u: flight[u][0] - local[u][0] for u in flight if flight[u][0] != local[u][0]
    } == {B: -1, T: 1}
    assert [u for u in flight if flight[u][1] != local[u][1]] == [D]
    assert (flight[D][1] - local[D][1]) % 3 == 1 and charts[D][0][local[D][1]] == T


def check_exchange(deck, charts, original):
    expected = {(u, v): (3 if u == B else 1) for u in WORK for v in charts[u][0]}
    assert set(deck) == {"blank", "six", "local", "flight"}
    normalized = []
    for name, row in deck.items():
        kind = "local" if name == "local" else "flight"
        held = name in ("flight", "local")
        assert row["capture"] == original["tests"][kind]["B" if held else ""]["capture"]
        assert row["fill"] == [B]
        stock = {u: 1 + int(held and u == B) for u in WORK}
        hands = {}
        for u in WORK:
            _, _, price, hands[u] = bid(row["opening"][str(u)], charts)
            assert price == 2 - stock[u]
        initial = hands.copy()
        stock[B] += row["fresh_at_B"]
        assert stock[B] == (7 if name == "six" else 8)
        edges = paid(row["book"], charts)
        for u in WORK:
            for mark in bytes.fromhex(row["book"].get(str(u), "")):
                if mark < 3:
                    assert stock[u] > 1 and mark == hands[u]
                    stock[u] -= 1
                    hands[u] = (mark + 1) % 3
                else:
                    stock[u] += 1
            assert stock[u] == 1
            _, _, price, last = bid(row["closing"][str(u)], charts)
            assert last == hands[u] and price == 1
        out = Counter()
        for (_, v), n in edges.items():
            if v not in WORK:
                out[v] += n
        assert sum(out.values()) == 6 + (name != "six")
        if name != "six":
            assert edges == expected and hands == initial
            assert out == {D: 1, X: 1, Y: 1, Z: 1, N: 3}
            normalized.append((row["book"], row["closing"]))
        else:
            assert edges != expected and hands != initial
    assert normalized[0] == normalized[1] == normalized[2]


def signed_accounts(old, extended):
    old_chart = {int(u): v for u, v in old["roster"].items()}
    new_chart = {int(u): v for u, v in extended["roster"].items()}
    chart = old_chart | new_chart
    workers = {int(r[1]) for r in old["warm_survey"]} | {
        int(r[1]) for r in extended["before"]
    }
    for r, book, homes in (
        (old_chart, old["period"]["B"]["observations"], [K, L]),
        (new_chart, extended["paid"], [T]),
    ):
        issuance = paid(book, r)
        for u in homes:
            counts = {issuance[u, v] for v in r[u][0]}
            assert len(counts) == 1 and next(iter(counts)) > 0
    assert set(chart[K][0]) == {T, N, M} and set(chart[L][0]) == {V, U, A}
    assert set(chart[T][0]) == {V, D, K}
    half = dict.fromkeys(chart, F(1)) | {
        B: F(1, 2),
        INNER: F(1, 4),
        J: F(1, 4),
        32674332: F(3, 2),
        X: F(-3, 4),
        Z: F(0),
        Y: F(1, 4),
        32674429: F(0),
        32674313: F(7, 4),
        32674323: F(-1, 8),
        32674321: F(-1, 8),
        32674407: F(-5, 2),
        32674423: F(1, 2),
        32674430: F(1, 2),
    }
    for q in (F(1, 2), F(4, 7), F(1)):
        weight = 2 * q - 1
        h = {u: weight + (1 - weight) * v for u, v in half.items()}
        assert all(3 * h[u] == sum(h[v] for v in chart[u][0]) for u in workers)
        assert all(h[u] == 1 for u in (K, N, M, L, U, A, D, T, V))
        assert h[D] == 8 * h[K] - 3 * h[N] - 3 * h[M] - 3 * h[L] + h[U] + h[A]
        assert (h[D] - h[INNER]) + (h[INNER] - h[B]) == 1 - q
        assert h[D] - h[T] == 0
        assert 7 * q == 3 * h[N] + h[D] + h[X] + h[Y] + h[Z]
        assert h[X] + h[Y] + h[Z] == {F(1, 2): F(-1, 2), F(4, 7): 0, F(1): 3}[q]
    return len(workers)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    panels = load(HERE / "books.json.gz")
    old = load(REST / "outlet_calibration/books.json.gz")
    new = load(
        REST / "outlet_calibration/reciprocal_bonds/extended_pickup/books.json.gz"
    )
    original = load(REST / "reset.json.gz")
    assert set(panels) == {f"{p}/{s}" for p in (0, 1) for s in (0, 1)}
    for key, panel in panels.items():
        p, s = map(int, key.split("/"))
        charts = {int(u): v for u, v in panel["charts"].items()}
        check_guide(panel["guide"], charts, original[p], s)
        check_exchange(panel["exchange"], charts, original[p])
        n = signed_accounts(old[key], new[f"3/{key}"])
    print("Four preparations distinguished on one copy, under both purchase orders.")
    print(
        "Seven units bought 3 at N and one each at D,X,Y,Z, with all working doors restored."
    )
    print(f"Both signed accounts satisfy all {n} distinct working-home balances.")
    print("A half B requires a -1/2 pooled response; nonnegative implies B >= 4/7.")


if __name__ == "__main__":
    main()
