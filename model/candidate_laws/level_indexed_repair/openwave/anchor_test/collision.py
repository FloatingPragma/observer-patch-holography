"""Compare ordinary release and collision rules on the same stored rest-pair openings."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]
DATA = BASE / "experiments/particle_identification/energy/rest_pair/reset.json.gz"
DIGEST = "cb170f463bffa0f9429ed1a53d110aa3652abfab226579c1f2c08eb6c5bc4f5c"
A, B, M, W, K, OUT = 32676894, 32674330, 32674307, 32674310, 32674309, 32674305
SIDE, SPILL = 32674328, 32674317
DONOR = {"A": 32670726, "B": 32674318}
PROBES = (32676891, 32674325)
ARMS = ("", "A", "B", "AB")


def pay(chart, state, grants, rule, *, stop_on_issue=False):
    """Run both endpoints. A short challenge stops at the first nonempty half-service."""
    sign, vacant_only = rule
    initial, hand, lane = state
    stock = initial.copy()
    stock.update(grants)
    hand = hand.copy()
    pages = defaultdict(bytearray)
    for _ in range(128):
        if max(stock.values()) <= 1:
            break  # two empty lane visits would leave the same next lane
        arrivals = defaultdict(list)
        for u in sorted(stock):
            if u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                d = hand[u]
                v = chart[u][0][d]
                assert v in chart and v % 2 != lane
                stock[u] -= 1
                hand[u] = (d + 1) % 3
                pages[u].append(d)
                arrivals[v].append(3 + chart[v][1].index(u))
        for v, slots in arrivals.items():
            assert len(slots) == len(set(slots))
            if len(slots) >= 2 and (not vacant_only or stock[v] == 0):
                hand[v] = (hand[v] + sign) % 3
            stock[v] += len(slots)
            pages[v].extend(sorted(slots))
        lane ^= 1
        if stop_on_issue and arrivals:
            break
    else:
        raise AssertionError("settlement exceeded replay bound")
    assert stock.total() == initial.total() + len(grants)
    return (stock, hand, lane), {str(u): w.hex() for u, w in pages.items()}


def arrivals(chart, v, *books):
    return [
        chart[v][1][d - 3]
        for book in books
        for d in bytes.fromhex(book.get(str(v), ""))
        if d >= 3
    ]


def purchase(chart, probe, bid, close):
    heard = arrivals(chart, W, probe, bid, close)
    assert heard in ([K], [M, K])
    success = heard == [M, K]
    assert arrivals(chart, OUT, probe, bid, close) == ([W] if success else [])
    return success


def audit_job(chart, ready, probe, bid, close, post, price, forward_pair):
    """Verify the book premises of JobPrice.lean on a successful witness."""
    initial, hand, _ = ready
    final = post[0]
    assert max(initial.values()) == max(final.values()) == 1
    assert all(final[u] >= initial[u] for u in chart)
    assert final.total() == initial.total() + price + 1
    assert final[M] == final[W] == final[OUT] == 1 and initial[OUT] == 0
    assert arrivals(chart, OUT, bid, close) == [W]
    assert arrivals(chart, W, probe) == ([M] if initial[W] else [])
    extra = int(forward_pair)
    if forward_pair:
        assert initial[M] == initial[SIDE] == 1 and initial[SPILL] == 0
        for payer, dest in ((M, SIDE), (SIDE, SPILL)):
            assert chart[payer][0][hand[payer]] == dest
            issues = [
                d
                for book in (bid, close)
                for d in bytes.fromhex(book.get(str(payer), ""))
                if d < 3
            ]
            assert issues[0] == hand[payer]
            assert payer in arrivals(chart, dest, bid, close)
        assert final[SPILL] == 1
    return 2 + extra - initial[M] - initial[W]


def experiment(panel, rule):
    sign, guarded = rule
    chart = {int(u): entry for u, entry in panel["roster"].items()}
    rows = panel["tests"]["flight"]
    assert set(rows) == set(ARMS)
    prices, costs, equivalent, destinations = [], [], [], []
    for key in ARMS:
        row = rows[key]
        start = {int(u): pair for u, pair in row["first"].items()}
        stock = Counter({u: n for u, (n, d) in start.items()})
        hand = {u: start.get(u, (0, 0))[1] for u in chart}
        rest, flight = pay(chart, (stock, hand, 0), [DONOR[c] for c in key], rule)
        assert flight == row["capture"]
        assert all(
            rest[0][u] == int(c in key) for c, u in zip("AB", (A, B), strict=True)
        )
        if not key:
            baseline = rest
        vacancy = [u for c, u in zip("AB", (A, B), strict=True) if c not in key]
        assert rest[0] + Counter(vacancy) == baseline[0] + Counter([A, B])
        assert rest[1:] == baseline[1:]
        ready, probe = pay(chart, rest, PROBES, rule)
        assert len(arrivals(chart, M, probe)) == len(key)
        assert [ready[0][u] for u in (M, W, OUT)] == [
            int(bool(key)),
            int(key == "AB" and sign == 0),
            0,
        ]
        if not sign:
            assert probe == row["probe"]
        hits = []
        for price in range(3):
            funded, bid = pay(chart, ready, [M] * price, rule)
            post, close = pay(chart, funded, [K], rule)
            if not sign:
                assert [bid, close] == row["tests"][price][:2]
            hits.append(purchase(chart, probe, bid, close))
            if hits[-1] and not any(hits[:-1]):
                won = post
                minimum = audit_job(
                    chart,
                    ready,
                    probe,
                    bid,
                    close,
                    post,
                    price,
                    sign == 1 and key == "AB",
                )
        assert hits == sorted(hits) and hits[-1]
        price = hits.index(True)
        assert price == minimum
        prices.append(price)
        # Compare at the same *total* funding as the ordinary first success.
        # This uses the preparation only for restoration, never for the W price.
        extra = vacancy + [M] * (2 - price)
        final, log = pay(chart, won, extra, rule)
        costs.append(2 + price + 1 + len(extra))
        if not sign:
            branch = "".join(c for c in "AB" if c not in key)
            assert log == row["tests"][price][2][branch]
        if not key:
            target = final
        equivalent.append(final == target)
        if guarded:
            assert final[0] == target[0] and final[2] == target[2]
            diff = {u for u in chart if final[1][u] != target[1][u]}
            assert diff == ({M} if sign and key == "AB" else set())
        _, challenge = pay(chart, final, [M], rule, stop_on_issue=True)
        (d,) = bytes.fromhex(challenge[str(M)])
        recipient = chart[M][0][d]
        assert arrivals(chart, recipient, challenge) == [M]
        destinations.append(recipient)
    assert prices == [2, 1, 1, {-1: 1, 0: 0, 1: 2}[sign]]
    assert costs == [7, 6, 6, 5]
    assert equivalent == [True, guarded or not sign, guarded or not sign, not sign]
    blank_door = 0 if not guarded and sign == 1 else 1
    assert destinations == [chart[M][0][blank_door], W, W, chart[M][0][1 + sign]]
    return prices, equivalent, destinations


def check():
    raw = DATA.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    first, second = json.loads(decompress(raw))
    assert first["roster"].keys() == second["roster"].keys()
    for u, (adjacent, priority) in first["roster"].items():
        assert second["roster"][u] == [adjacent, priority[::-1]]
    out = {}
    for rule in ((0, True), (-1, True), (1, True), (-1, False), (1, False)):
        v = experiment(first, rule)
        assert experiment(second, rule) == v
        print(rule, *v)
        out[rule] = v
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
