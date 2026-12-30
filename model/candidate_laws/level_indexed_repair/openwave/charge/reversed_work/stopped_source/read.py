"""Independent local ticket and price audit of the reversed-current exposures."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROWS = {
    "C": (33358338, 33358343),
    "N": (33358336, 33358343),
    "T": (33363973, 33363974),
    "Z": (33358343, 33358338),
    "P": (33363969, 33363974),
    "Y": (33360896, 33360903),
    "L exit": (33363982, 33363981),
    "B exit": (33363999, 33363992),
}
P, Y = ROWS["P"][0], ROWS["Y"][0]
GUIDE = (
    32676889,
    32676876,
    32670739,
    32670748,
    32670725,
    32670726,
    32670721,
    33358336,
    P,
    Y,
    33360903,
)


def audit(row, label, mode, guide, sign, *, in_place=False):
    target, relay, far = row["roles"]
    assert target == ROWS[label][0]
    if not in_place:
        assert relay == ROWS[label][1]
    chart = {int(k): v for k, v in row["chart"].items()}
    assert chart[relay][0][(chart[relay][0].index(target) - 1) % 3] == far
    # The local sources have an equal two-grant budget, are initially
    # vacant, and keep one at either end after plus, minus or zero.
    stock = Counter({target: 1 + int(mode != "blank")})
    stock.update(
        {
            relay: 2 if sign == "plus" else int(sign == "zero"),
            far: 2 if sign == "minus" else int(sign == "zero"),
        }
    )
    hand = {
        target: chart[target][0].index(relay),
        relay: chart[relay][0].index(far),
        far: chart[far][0].index(relay),
    }
    ords = {int(k): v.copy() for k, v in row["start"].items()}
    words = {u: bytearray() for u in chart}
    steps = iter(row["bids"])

    def bid(u):
        op, status, ticket = next(steps)
        assert op == u
        if stock[u] < 2:
            assert status == 8 and ticket is None
            return None
        assert status == 0
        k = hand[u]
        v = chart[u][0][k]
        slot = 3 + chart[v][1].index(u)
        ords[u][0] += 1
        ords[v][1] += 1
        assert ticket == [u, v, k, slot, ords[u][0], ords[v][1]]
        words[u].append(k)
        words[v].append(slot)
        stock[u] -= 1
        stock[v] += 1
        hand[u] = (k + 1) % 3
        return v

    if sign == "plus":
        assert bid(relay) == far
    elif sign == "minus":
        assert bid(far) == relay
    assert stock[relay] == stock[far] == 1
    if guide in ("bypass", "bypass parked"):
        stock[relay] += 1
        payee = bid(relay)
        assert payee is not None
        if guide == "bypass":
            stock[payee] -= 1
    assert row["source_end"] == int(sign != "zero") + int(guide != "forward")
    # Held prediction: only a paid outbound target contact, followed by
    # the relay buying the reciprocal job, can save the next grant. The
    # guide and the two recorded source controls specify its next door.
    returned = chart[relay][0][hand[relay]] == target
    assert stock[relay] == 1 and stock[far] == 1 + int(
        guide == "bypass parked" and sign != "plus"
    )
    active = stock[target] >= 2
    predicted = 3 - max(stock[target] - 2, 0) - int(active and returned)
    assert bid(target) == (relay if active else None)
    reply = bid(relay)
    assert (reply == target) == (active and returned)
    bill = []
    for _ in range(3):
        need = bid(target) is None
        if need:
            stock[target] += 1
            assert bid(target) is not None
        bill.append(int(need))
    assert next(steps, None) is None
    assert bill == row["price"] and sum(bill) == predicted
    assert {str(u): w.hex() for u, w in words.items() if w} == row["books"]
    return predicted


def main(in_place=False):
    with gzip.open(
        HERE / ("unbroken.json.gz" if in_place else "outlet-and-stock.json.gz")
    ) as f:
        data = json.load(f)
    assert set(data) == ({"6/-1", "7/1"} if in_place else {"5/1", "6/-1", "7/1"})
    for mount, sample in data.items():
        path = sample["flight"]
        assert [(t[0], t[1]) for t in path[:9]] == list(zip(GUIDE[:9], GUIDE[1:10]))
        rows = sample["rows"]
        sites = list(ROWS) if mount != "5/1" else list(ROWS)[:6]
        if in_place:
            sites = ["P", "Y"]
        guides = (
            ("forward", "bypass", "bypass parked")
            if in_place
            else ("forward", "bypass")
        )
        expected = {
            (u, m, g, s)
            for u in sites
            for m in (
                ("blank", "loaded", "replacement")
                if u in ("P", "Y")
                else ("blank", "loaded")
            )
            for g in guides
            for s in ("plus", "minus", "zero")
        }
        assert set(rows) == {"/".join(x) for x in expected}
        bills = {}
        for label, mode, g, s in expected:
            row = rows["/".join((label, mode, g, s))]
            bills[label, mode, g, s] = audit(row, label, mode, g, s, in_place=in_place)
            if in_place:
                target = ROWS[label][0]
                receipt = path[7 if label == "P" else 8]
                assert (
                    receipt[1] == target
                    and list(row["start"][str(target)])[1] >= receipt[5]
                )
                assert all(
                    a[0] != "turn" or target not in a[1][:2] for a in row["prep"]
                )
                next_flight = path[8 if label == "P" else 9]
                assert (
                    row["roles"][1] == next_flight[1]
                    and row["start"][str(target)][0] + 1 == next_flight[4]
                )
            if mode == "replacement":
                assert row == rows["/".join((label, "loaded", g, s))]
        for u in sites:
            observed = []
            for g in ("forward", "bypass"):
                on, off = [
                    tuple(bills[u, mode, g, s] for s in ("plus", "minus", "zero"))
                    for mode in ("loaded", "blank")
                ]
                savings = [b - a for a, b in zip(on, off, strict=True)]
                observed.append(savings[0] - savings[1])
                assert off == (3, 3, 3) and on == (
                    (2, 3, 3) if g == "forward" else (3, 2, 2)
                )
                assert savings[1] == savings[2]
            assert observed == [1, -1]
            if in_place:
                unturned = [
                    bills[u, "loaded", "bypass parked", s]
                    for s in ("plus", "minus", "zero")
                ]
                blank = [
                    bills[u, "blank", "bypass parked", s]
                    for s in ("plus", "minus", "zero")
                ]
                assert unturned == [2, 2, 2] and blank == [3, 3, 3]
        print(
            mount,
            len(rows),
            "source/guide trials;",
            len(sites),
            "equal contrasts +1 and −1 grant",
        )
    return sum(len(s["rows"]) for s in data.values())


if __name__ == "__main__":
    assert __debug__
    from runpy import run_path

    run_path(str(HERE / "check_roles.py"), run_name="__main__")
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "held-current-probe" and deck["rows"] == [
        "OW-01",
        "OW-12",
        "OW-20",
    ]
    assert [[v["value"] for v in f["values"]] for f in deck["frames"]] == [
        ["2 / 3", "3 / 3"],
        ["+1 / −1", "0"],
        ["+1 / +1", "+1 / −1"],
    ]
    print(main() + main(True), "checked trials")
