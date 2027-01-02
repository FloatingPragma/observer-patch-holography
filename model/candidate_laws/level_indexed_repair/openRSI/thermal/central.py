"""Signed leaf exits. Read actual continuations and compare all central menus."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "grants.py"))
R = G["D"]
BOOK = G["BOOK"]
IDS = R["IDS"]
MENU = run_path(str(HERE / "acquire_central.py"))["MENU"]
LEAVES = (0, 7)
H = (4, 2, 1, 1, 2, 1, 1, 4)
LINKS = R["LINKS"]
DIGEST = "f02c3ab197ffbd17a21d5c53af4f976a5305f4d07491274b303bc08c0e639c1f"
BAD = {(21, 21, 3, 3), (38, 38, 10, 10)}


def potential():
    prefixes = []
    for i, row in enumerate(LINKS):
        cost = [H[v] if v < 8 else 5 * int(i in LEAVES) for v in row]
        assert sum(cost) == 3 * H[i]
        prefixes.append([k * H[i] - sum(cost[:k]) for k in range(3)])
    return prefixes


COST = potential()


def phi(hand):
    return sum(t[i] for t, i in zip(COST, hand, strict=True))


def inspect(seq, initial, counts, order):
    # Pair both endpoints of every internal payment and check every prefix.
    sent = Counter()
    received = Counter()
    final = []
    for u, h, extra, word, links in zip(IDS, initial, counts, seq, LINKS, strict=True):
        for code in word:
            if code < 3:
                assert extra and code == h
                v = links[h]
                if v != 8:
                    sent[u, IDS[v]] += 1
                h = (h + 1) % 3
                extra -= 1
            else:
                assert code < 6
                received[order[u][code - 3], u] += 1
                extra += 1
        assert not extra
        final.append(h)
    assert sent == received
    return tuple(final)


def samples():
    joint = R["loads"](HERE / "central.json.gz", DIGEST)
    assert [tuple(key) for key, _ in joint] == BOOK["KEYS"]
    old = R["loads"](
        HERE / "cycles.json.gz",
        "e28c0ed162301200042b44fa5514c11dd88c4a62b44c1279f4c6e2832779f3fc",
    )
    starts = BOOK["archives"]()
    for pr in (False, True):
        order = R["PLAN"]["slots"](pr)
        rows = [x for x in old if x[0][0] == pr]
        singles = G["singles"](rows, starts)
        hands = {q: h for q, (h, _) in singles.items()}
        assert set(hands) == set(product(range(1040), range(2)))
        assert (min(map(phi, hands.values())), max(map(phi, hands.values()))) == (
            -11,
            1,
        )
        batches = {}
        for key, records in joint:
            if key[0] != pr:
                continue
            h = R["number"](starts[tuple(key)])
            assert len(records) == 1040
            for panel in records:
                assert h not in batches and len(panel) == 69
                batches[h] = panel
                h = R["added"](h, G["ONE"])
        assert set(batches) == set(hands)
        yield pr, hands, order, batches


def check():
    assert len(MENU) == 69
    for pr, hands, order, batches in samples():
        increments = {}
        losses = {}
        # Verify each starting report independently in the observed priority.
        for index, g in enumerate(MENU):
            counted = tuple(g.count(u) for u in IDS)
            change = R["pair_sum"](counted)
            trace = prod = left = right = 0
            doubles = []
            for q, h in hands.items():
                seq = tuple(map(bytes.fromhex, batches[q][index]))
                end = inspect(seq, h, counted, order)
                assert end == hands[R["added"](q, change)]
                out = sum(seq[i].count(k) for i in LEAVES for k in (0, 1))
                x, y = (seq[i].count(0) - seq[i].count(1) for i in LEAVES)
                assert (x, y) == tuple(
                    int(end[i] == 1) - int(h[i] == 1) for i in LEAVES
                )
                assert 5 * out == len(g) + phi(h) - phi(end)
                if out != x * x + y * y:
                    assert out == 2 and x == y == 0
                    doubles.append(q)
                left += x
                right += y
                prod += x * y
                trace += x * x + y * y
                if len(g) == 1:
                    increments[g[0], q] = (x, y)
            assert left == right == prod == 0
            if doubles:
                losses[g] = len(doubles)
            assert trace == 416 * len(g) - 2 * len(doubles)
        assert losses == {g: 11 for g in BAD}
        print("priority", pr, "matched", len(hands) * len(MENU), "exceptions", losses)
        serial(hands, increments)


def serial(hands, increments):
    # Actual successive one-grant readings by translation between cleared reports.
    one = {u: R["pair_sum"](tuple(int(i == u) for i in IDS)) for u in (21, 38, 10, 3)}
    for donors in permutations(one):
        pairs = Counter()
        for q in hands:
            values = []
            for u in donors:
                x, y = increments[u, q]
                values.append((x + y, x - y))
                q = R["added"](q, one[u])
            for sign in range(2):
                for i in range(4):
                    for j in range(i, 4):
                        pairs[sign, i, j] += values[i][sign] * values[j][sign]
        assert len(pairs) == 20
        for (_, i, j), v in pairs.items():
            assert Q(v, len(hands)) == (Q(1, 5) if i == j else 0)
    print("24 orders, each covariance is identity / 5 for either orientation")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
