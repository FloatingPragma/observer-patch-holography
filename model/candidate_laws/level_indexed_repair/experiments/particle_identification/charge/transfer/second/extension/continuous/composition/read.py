"""Read two terminal price dials and check the rest of each signed cut."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
prior = run_path(str(HERE.parent / "read.py"))
Q, OFF, contacts, ball = (prior[k] for k in ("Q", "B", "contacts", "ball"))
A, M, B, X = 33360944, 33360946, 33360951, 33360948
Y, IN = prior["Y"], prior["IN"]
LEFT = (None, *prior["SOURCES"])
RIGHT = (None, A, M, B)
LREG = ball(Y, 4)
# The right panel contains the common receiver and all four returners.
RREG = (set(contacts(A)) | set(contacts(M)) | {X}) - {A, M, B}
LP, LM = prior["P"], prior["M"]
RP, RM = (contacts(u)[(contacts(u).index(B) + 1) % 3] for u in (A, M))


def sign(u):
    return (0, 1, -1)[Q.get(u, 0)]


def cost(rows, u, k):
    return next(f for f, door, *_ in rows[str(u)] if door == k)


def audit(case, roster, opening, s, t, gap):
    sends, receipts, credits = Counter(), Counter(), Counter()
    for name, raw in case["words"].items():
        u = int(name)
        sides, incoming = roster[name]
        for k in bytes.fromhex(raw):
            if k < 3:
                sends[u, sides[k]] += 1
            else:
                receipts[incoming[k - 3], u] += 1
                credits[u] += 1
    assert sends == receipts
    before = prior["panel"](opening, roster, Counter(), Counter())
    after = prior["panel"](case["prices"], roster, sends, credits)
    lift = Counter()
    for u in (s, t):
        if u is not None:
            lift[u] += sign(u)
    for (a, b), n in sends.items():
        lift[a] -= n * sign(b)
        lift[b] += n * sign(b)
    for u, (stock, hand) in before.items():
        n, k = after[u]
        b = OFF.get(u, (0, 0, 0))
        assert (sign(u) * (n - stock) + b[k] - b[hand] - lift[u]) % 3 == 0
        assert n - stock == int(u == s) + int(u == t) + credits[u] - sum(
            sends[u, v] for v in contacts(u)
        )
    assert set(lift) <= set(before)
    ls, rs = sign(s), sign(t)
    for panel, value in ((LREG, ls), (RREG, rs)):
        assert sum(lift[u] for u in panel) == -2 * value
    rest = {u: v for u, v in lift.items() if u not in LREG | RREG and v}
    assert rest == {u: 3 * sign(u) for u in (s, t) if sign(u)}
    assert sum(lift.values()) == ls + rs
    for u in (A, M):
        for side in set(contacts(u)) - {B}:
            assert lift[side] == (-sign(t) if u == t else 0)
    expected = (
        (1, 3) if ls == -1 else (1 + 2 * ls, 1),
        (1, 3) if rs == -1 else (1 + 2 * rs, 1),
    )
    prices = case["prices"]
    lpair = cost(prices, LP, 0), cost(prices, LM, 0)
    rpair = (
        cost(prices, RP, contacts(RP).index(A)),
        cost(prices, RM, contacts(RM).index(M)),
    )
    assert (lpair, rpair) == expected
    assert ((lpair[0] - lpair[1]) // 2, (rpair[0] - rpair[1]) // 2) == (ls, rs)
    assert sends[IN, Y] == int(s is not None and not gap)
    assert sends[B, X] == int(t is not None and not gap)
    for end in (Y, X):
        assert credits[end] == sends[IN if end == Y else B, end]
    return (ls, rs)


def audit_reports():
    archives = prior["prior"]["book"](HERE / "reports.json.gz")
    assert len(archives) == 96
    data, pilot = IN, 32674328
    words = {}
    for k in (0, 1):
        for gap, flip in ((0, 0), (1, 0), (0, 1)):
            for s, t in product(LEFT, RIGHT):
                report = archives[f"{k}/{gap}/{flip}/{s}/{t}"]
                expected = [
                    3 if v == tag else 1 for v in (sign(s), sign(t)) for tag in (1, -1)
                ]
                assert report["costs"] == expected
                assert tuple(map(len, report["routes"])) == (3, 3, 8, 10)
                for channel, (origin, route) in enumerate(
                    zip((LP, LM, RP, RM), report["routes"], strict=True)
                ):
                    previous = origin
                    early = (expected[channel] == 1) != bool(flip and channel == 3)
                    for hub, a, b in route:
                        assert a != b and a in contacts(hub) and b in contacts(hub)
                        assert previous == (a if early else b)
                        early = a == previous
                        previous = hub
                    assert hub == Y
                y = report["Y"]
                assert len(y) == 8
                terminal = []
                for a, b in zip(y[::2], y[1::2], strict=True):
                    assert {a, b} == {data, pilot}
                    terminal.append(1 if a == data else 3)
                altered = expected[:]
                if flip:
                    altered[3] = 4 - altered[3]
                assert terminal == altered
                if not flip:
                    pair = (
                        (terminal[0] - terminal[1]) // 2,
                        (terminal[2] - terminal[3]) // 2,
                    )
                    assert pair == (sign(s), sign(t))
                    assert words.setdefault(pair, y) == y
    assert len({tuple(y) for y in words.values()}) == 9
    print(
        "Y's eight real incoming tickets alone decode all nine pairs; one transposed appointment flips its own bit."
    )


def main():
    doc = prior["prior"]["book"](HERE / "books.json.gz")
    assert len(doc["cases"]) == 64 and len(LREG) == 31 and len(RREG) == 5
    assert LREG.isdisjoint(RREG) and set(LEFT + RIGHT).isdisjoint(LREG | RREG)
    assert X in ball(Y, 11) - ball(Y, 10)
    for k, roster in enumerate(doc["rosters"]):
        for gap in (0, 1):
            table = {}

            def case(s, t):
                return doc["cases"][f"{k}/{gap}/{s}/{t}"]

            for s, t in product(LEFT, RIGHT):
                trial = case(s, t)
                table[s, t] = audit(
                    trial, roster, doc["openings"][f"{k}/{gap}"], s, t, gap
                )
                left, right = case(s, None)["words"], case(None, t)["words"]
                assert left.keys().isdisjoint(right)
                assert trial["words"] == left | right
            assert set(table.values()) == set(product((-1, 0, 1), repeat=2))
    audit_reports()
    print(
        "Two disjoint signed price panels read all nine pairs. All 64 books factor into the isolated trials."
    )
    print(
        "Signed tickets give -2 times the source sign in each panel, with 3 times the sign at each original donor."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
