"""Read both ends of prices, compare measured source/pickup modes and audit the A work."""

from collections import Counter
from itertools import pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
A, B, M, W, K, PAYEE, PROBES = (
    LAB[n] for n in ("A", "B", "M", "W", "K", "PAYEE", "PROBES")
)
F = (32670748, 32670725, 32676866, 32676889, 32676876, 32670739)
G = (32670737, 32670742, 32670739, 32676876, 32676879, 32676872)
J = (32676868, M, 32674328, 32674317, 32676882, 32676893)
FACES = (F, G, J)
SELLERS = set(F + G + J)
ROUTES = {
    "F+": F[:4] + (A,),
    "F-": (F[0], F[5], F[4], F[3], A),
    "G+": G[:4] + (F[3], A),
    "G-": (G[0], G[5], G[4], G[3], F[3], A),
    "original": (32670726, 32670725, 32676866, 32676889, A),
}
ARMS = ("flight", "blank", "local", "matched-blank", "matched-local")
FLIGHT_READINGS = {
    "F+": (-9, 0, 0),
    "F-": (9, -3, 0),
    "G+": (6, -9, 0),
    "G-": (3, 9, 0),
    "original": (-6, 0, 0),
}


def sub(first, second):
    return tuple(a - b for a, b in zip(first, second, strict=True))


def counts(books):
    debit, credit = Counter(), Counter()
    for book in books:
        for name, hexword in book.items():
            for op in bytes.fromhex(hexword):
                assert 0 <= op < 6
                (debit if op < 3 else credit)[int(name)] += 1
    return debit, credit


def price(cut, roster, state, history):
    assert set(map(int, cut)) == SELLERS
    rates = {}
    for parity in (0, 1):
        debit, credit = counts(history)
        for u in sorted(v for v in SELLERS if v % 2 == parity):
            stock, hand = state[u]
            spend = 0
            assert len(cut[str(u)]) == 6
            for turn, (missing, v, out, inc, d, c) in enumerate(cut[str(u)]):
                assert (out, inc, d, c) == (
                    hand,
                    3 + roster[v][1].index(u),
                    debit[u] + 1,
                    credit[v] + 1,
                )
                assert v == roster[u][0][hand] and v % 2 != parity
                assert missing == max(0, 2 - stock)
                stock += missing - 1
                hand = (hand + 1) % 3
                debit[u], credit[v] = d, c
                spend += missing
                if turn >= 3:
                    rates[u, v] = spend
    return tuple(
        sum(
            rates[u, face[i - 1]] - rates[u, face[(i + 1) % len(face)]]
            for i, u in enumerate(face)
        )
        for face in FACES
    )


def directed(book, roster):
    sent = Counter()
    received = Counter()
    for name, value in book.items():
        u = int(name)
        for op in bytes.fromhex(value):
            if op < 3:
                sent[u, roster[u][0][op]] += 1
            else:
                received[roster[u][1][op - 3], u] += 1
    assert sent == received
    return sent


def edge_prediction(book, roster):
    edges = directed(book, roster)
    return tuple(
        -3 * sum(edges[u, v] - edges[v, u] for u, v in pairwise(face + (face[0],)))
        for face in FACES
    )


def audit(data, prior):
    roster = {int(k): v for k, v in data["roster"].items()}
    cases = data["cases"]
    assert set(cases) == {f"{s}/{a}" for s in ROUTES for a in ARMS}
    readings = {}
    for setting, route in ROUTES.items():
        work = {}
        final = {}
        cut = {}
        after_probe = {}
        restprices = {}
        firstprices = {}
        for arm in ARMS:
            trial = cases[f"{setting}/{arm}"]
            occupied = arm in ("flight", "local", "matched-local")
            initial = {int(u): tuple(t) for u, t in trial["opening"].items()}
            for u in roster:
                initial.setdefault(u, (0, 0))
            inbound = trial["flight"]
            expected = Counter(pairwise(route)) if arm == "flight" else Counter()
            assert directed(inbound, roster) == expected
            if arm == "flight":
                assert LAB["incoming"](roster, A, inbound) == [F[3]]
                assert len(bytes.fromhex(inbound[str(A)])) == 1
            funds = [route[0]] if arm == "flight" else ([A] if occupied else [])
            rest = LAB["read"](roster, initial, funds, inbound)
            assert rest[A][0] == int(occupied)
            original = prior["tests"]["flight"]["A" if occupied else ""]
            if setting == "original" and arm == "flight":
                assert inbound == original["capture"]
            assert trial["probe"] == original["probe"]
            loaded = LAB["read"](roster, rest, PROBES, trial["probe"])
            assert loaded[M][0] == int(occupied)
            after_probe[arm] = loaded
            before = price(trial["before"], roster, initial, [])
            landed = price(trial["rest"], roster, rest, [inbound])
            sold = price(trial["at_m"], roster, loaded, [inbound, trial["probe"]])
            assert sub(landed, before) == edge_prediction(inbound, roster)
            assert sub(sold, landed) == edge_prediction(trial["probe"], roster)
            assert sub(sold, landed) == ((0, 0, -6) if occupied else (0, 0, 0))
            firstprices[arm], restprices[arm] = before, landed
            if arm == "flight":
                readings[setting] = sub(landed, before)
            assert set(trial["bills"]) == {"0", "1", "2"}
            hits = []
            for bid in (0, 1, 2):
                block = trial["bills"][str(bid)]
                buy, close, options = original["tests"][bid]
                assert (block["buy"], block["close"]) == (buy, close)
                paid = LAB["read"](roster, loaded, [M] * bid, buy)
                end = LAB["read"](roster, paid, [K], close)
                w = LAB["incoming"](roster, W, trial["probe"], buy, close)
                ok = w == [M, K]
                assert ok or w == [K]
                assert LAB["incoming"](roster, PAYEE, close) == ([W] if ok else [])
                hits.append(ok)
                if "restore" in block:
                    assert ok and hits.index(True) == bid
                    assert block["restore"] == options["B" if occupied else "AB"]
                    state = LAB["read"](
                        roster, end, [B, M if occupied else A], block["restore"], lane=1
                    )
                    final[arm] = state
                    assert LAB["incoming"](roster, 32674317, block["restore"]) == [
                        32674328
                    ]
                    assert LAB["incoming"](roster, 32676871, block["restore"]) == [
                        32676868
                    ]
            assert hits == sorted(hits)
            work[arm] = hits.index(True)
            cut[arm] = rest
        after, absent = after_probe["flight"], after_probe["matched-blank"]
        assert after[A][0] == absent[A][0] == 1
        assert {u for u in roster if after[u][0] != absent[u][0]} == {M}
        actual = cases[f"{setting}/flight"]["rest"]
        mimic = cases[f"{setting}/matched-blank"]["rest"]
        for u in actual:
            # Costs and both signed doors agree, though earlier flight can
            # change the absolute issue and receipt counters on those doors.
            assert [t[:4] for t in actual[u]] == [t[:4] for t in mimic[u]]
        assert any(actual[u] != mimic[u] for u in actual)
        assert set(final) == set(ARMS)
        assert work == dict(zip(ARMS, (1, 2, 1, 2, 1), strict=True))
        assert final["flight"] == final["matched-blank"] == final["matched-local"]
        assert cut["flight"] == cut["matched-local"]
        assert {u for u in roster if cut["flight"][u] != cut["matched-blank"][u]} == {A}
        assert (
            restprices["flight"]
            == restprices["matched-local"]
            == restprices["matched-blank"]
        )
        assert firstprices["flight"] == restprices["local"] == restprices["blank"]
    assert readings == FLIGHT_READINGS
    assert sub(readings["F+"], readings["F-"]) == (-18, 3, 0)
    assert sub(readings["G+"], readings["G-"]) == (3, -18, 0)
    return readings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = LAB["load"](HERE / "books.json.gz")
    prior = LAB["load"](HERE.parent / "reset.json.gz")
    assert len(data) == len(prior) == 2
    results = [audit(panel, ref) for panel, ref in zip(data, prior, strict=True)]
    assert results[0] == results[1]
    print("Independent flight-induced F, G and J price changes:", results[0])
    print(
        "Cross readings +3/+3; direct vacancy controls, remote J response and restored 1/2 work bids verified."
    )
