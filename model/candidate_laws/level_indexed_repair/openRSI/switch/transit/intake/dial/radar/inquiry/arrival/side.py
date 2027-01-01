"""Predict the relay's next dispatch mark from the two side intakes."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "ledger.py"))
B, P, ids = L["B"], L["P"], L["IDS"]
D = B["D"]


def replies(v, side, hand, opening, credit, entries, grant=0):
    # Recover the stock and the next door from this side's local prefix.
    issued = entries - credit
    extras = opening + credit - issued + grant - 1
    assert extras >= 0
    door = D["P"]["NEAR"][side].index(ids[v])
    return (door - hand[side] - issued) % 3 < min(3, extras)


def panel():
    stats = Counter()
    for pr, pair, hand, prep, init, _, tests in P["records"]():
        grants = P["deposits"](pair)[prep]
        opening = [int(u not in pair) + grants.count(u) for u in ids]
        for words, _ in tests:
            books = [bytes.fromhex(a + b) for a, b in zip(init, words, strict=True)]
            paid = D["routes"](pr, books)
            for v in (1, 4):
                sponsor, *sides = map(ids.index, D["P"]["NEAR"][v])
                contacts = {}
                for u in [sponsor, *sides]:
                    for c, (r, w, i) in enumerate(paid[u], 1):
                        if w == v:
                            contacts[i] = (u, c, r)
                issues = sorted(contacts)
                assert len(issues) == sum(x < 3 for x in books[v])
                # Issue j to the sponsor directly follows the two side
                # issues. Both sides heard the same mark j-1.
                for j in range(3, len(issues) + 1):
                    if contacts[issues[j - 1]][0] != sponsor:
                        continue
                    pair_issues = issues[j - 3 : j - 1]
                    if any(bisect_left(paid[v], (i,)) != j - 1 for i in pair_issues):
                        continue
                    expected = j
                    for u, i in zip(sides, pair_issues, strict=True):
                        origin, c, r = contacts[i]
                        assert u == origin
                        # An initially vacant recipient could have its
                        # first receipt in a different block with no issue.
                        if not opening[u] and c == 1:
                            assert r == 0 and D["P"]["NEAR"][u][hand[u]] == 42
                            stats["vacant"] += 1
                            continue
                        while r + 1 < len(books[u]) and books[u][r + 1] >= 3:
                            c += 1
                            r += 1
                        expected += replies(v, u, hand, opening[u], c, r + 1)
                    actual = bisect_left(paid[v], (issues[j - 1],))
                    assert expected == actual
                    stats[actual - j] += 1
                    if expected > j:
                        assert j < len(issues) and contacts[issues[j]][0] == sides[0]
                        assert bisect_left(paid[v], (issues[j],)) == actual
    return stats


def check():
    raw = decompress((HERE / "side.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "62f67c31514873f35981d4fab24c6f43c1ec98d23c7aea9f4b2eb5ebb8987f0e"
    )
    hand = tuple(map(int, "00020001"))
    seen = Counter()
    prior = {}
    trials = json.loads(raw)
    assert [tuple(t[:3]) for t in trials] == list(
        product((False, True), (11, 12, 13), range(7))
    )
    for pr, cut, dose, words, marks in trials:
        books = list(map(bytes.fromhex, words))
        paid = D["routes"](pr, books)
        known = B["replay"](paid)
        reports = {}
        assert [(u, v) for u, v, _ in marks] == list(product((10, 38, 40), (23, 19)))
        for u, v, (a, b) in marks:
            i, j = map(ids.index, (u, v))
            assert a == [row[j] for row in known[i][1:]]
            assert b == [row[i] for row in known[j][1:]]
            reports[u, v] = a
        forecast = 16
        for u, entries, issue in ((10, 13, 29), (38, 12, 30)):
            i = ids.index(u)
            assert paid[i][6] == (entries - 1, 4, issue - 1)
            assert reports[u, 23][6] == 15
            assert books[i][entries] < 3
            grant = dose if u == 38 and cut <= entries else 0
            forecast += replies(4, i, hand, int(u == 10), 7, entries, grant)
        assert forecast == 17 + int(cut <= 12 and dose >= 2)
        assert reports[10, 23][7] == reports[40, 23][5] == forecast
        assert reports[40, 19][4:6] == [2, 4]
        assert next(j for j, z in enumerate(known[4]) if z[0] >= 4) == 14 + int(pr)
        assert paid[4][13 + int(pr)][1] == 3 and reports[38, 19][5] == 4
        assert paid[7][5] == (41, 4, 15 + forecast)
        assert books[5][: paid[5][7][0] + 1] == prior.setdefault(
            pr, books[5][: paid[5][7][0] + 1]
        )
        seen[forecast] += 1
    assert seen == {17: 22, 18: 20}
    counts = panel()
    assert counts == {0: 103432, 1: 32036, "vacant": 32}
    print("Registered marks", seen, "reconstructed reply counts", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
