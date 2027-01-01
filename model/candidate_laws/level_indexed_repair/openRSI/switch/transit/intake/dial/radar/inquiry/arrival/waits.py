"""First returns to 40. Check the wait test and two families of counterexamples."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "threshold.py"))
D, R = T["B"]["D"], T["B"]["R"]
STANDARD = D["P"]["slots"](True)[23]
assert T["B"]["ids"][4] == 23 and T["B"]["ids"][7] == 40


def panels():
    # Keep every distinct (shift, early, late) including the lower doses.
    jobs = {}
    for file, digest in (
        ("bill", "0dac94f67a35b89b2ee55521defb176265fa767298155b2260935a23f74002db"),
        (
            "threshold",
            "aab7e0ff217073e88d25a91901820f58bd4186757efcc1144cc062078dbda279",
        ),
        ("spans", "47278a910d7049483be00265746d8c2e36ca1e24c3d1b9905abddd61801f46d8"),
        ("further", "1e8974f60c76c026ef4a34009dfec5dfe9563360ee15ac5ba8a5fa748eb4a501"),
    ):
        for n, a, b, _, words, *_ in T["read"](file + ".json.gz", digest):
            assert jobs.setdefault((n, a, b), words) == words
    assert len(jobs) == 466 and sum(a + b >= 5 for n, a, b in jobs) == 378
    for key, words in jobs.items():
        yield STANDARD, words, key == (0, 2, 4)
    # The six-order trials use different budgets and windows.
    orders = T["read"](
        HERE.parents[6] / "relay_work/spans.json.gz",
        "715d50bb3dbef4fab939534f05ced11b2773e15c67a2ce220f37c8c7cbeb8334",
    )
    assert len(orders) == 168
    for plan, _, _, _, words in orders:
        yield plan, words, False

    for plan, row in T["read"](
        "outgoing.json.gz",
        "9c43272abd9b0d8d0a6e14a3c5295a8f9842eba52c5fa3e29729aebffe77509b",
    ):
        yield plan, row[4], False


def dates40(book, delta, flank=20):
    h = -1
    for door in book:
        h += door == 1
        if door < 3:
            yield 60 * h + (flank, -flank, 0)[door]
        else:
            yield 60 * h + 30 + delta * (-1) ** h


def dates23(book, plan, delta):
    h = -1
    for intake, entries in groupby(book, key=lambda x: x >= 3):
        if intake:
            h += 1
            for slot in entries:
                yield 60 * h + 10 + slot - 3 - plan.index(40)
        else:
            for k, door in enumerate(entries):
                if k == 0:
                    first = door
                yield 60 * h + 20 + delta * (-1) ** h + k - (-first % 3)


def turns(books, paid, plan):
    # 40's only working neighbour is 23. Read P for 40's issue and Q
    # for 23's. They see the same word even after deleting other contacts.
    assert all(v == 4 for _, v, _ in paid[7])
    assert all(v != 7 for u, row in enumerate(paid) if u != 4 for _, v, _ in row)
    contacts = [(r, "P") for r, v, _ in paid[4] if v == 7]
    contacts.extend((s, "Q") for _, _, s in paid[7])
    word = "".join("P" if x == 2 else "Q" for x in books[7] if x >= 2)
    assert word == "".join(x for _, x in sorted(contacts))
    assert word.startswith("PQPPQ") and "QQ" not in word
    # All indices in the evidence table count signed entries from one.
    pairs = [tuple(x + 1 for x in p) for p in R["pairs"](paid, 7, 4)]
    third = 5 + (plan.index(10) < plan.index(40))
    assert pairs[:3] == [(2, 1, 2, 4), (6, 3, 8, 11), (9, third, 8, 11)]
    assert [(s, r) for s, _, _, r in pairs[5:7]] == [(19, 21), (23, 25)]
    return word, pairs


def verify(dates, paid, outbound=None):
    for u, row in enumerate(paid):
        assert all(x < y for x, y in zip(dates[u], dates[u][1:]))
        for r, v, s in row:
            d = outbound.get(s + 1, 10) if outbound and v == 7 else 10
            assert dates[u][r] - dates[v][s] == d


def check():
    counts = Counter()
    distinct = set()
    prefixes = set()
    for plan, words, example in panels():
        if counts["histories"] == 634:
            assert counts == dict(histories=634, examples=1, P=108808, Q=55244)
            assert len(distinct) == 359
        distinct.add(tuple(words))
        prefixes.add((words[4][:16], words[7][:22]))
        books = list(map(bytes.fromhex, words))
        local = books[4]
        # Match by sender with the standard reader. Keep the original slot
        # numbers and order for the local date rule.
        table = bytes.maketrans(
            bytes(range(3, 6)), bytes(3 + STANDARD.index(v) for v in plan)
        )
        books[4] = local.translate(table)
        paid = D["routes"](True, books)
        word, pairs = turns(books, paid, plan)
        counts.update(word)
        counts["histories"] += 1
        if example:
            counts["examples"] += 1
            assert pairs[12:16] == [
                (44, 37, 39, 46),
                (48, 41, 44, 50),
                (52, 45, 51, 57),
                (55, 49, 51, 57),
            ]
        for delta in (-1, 0, 1):
            clocks = {
                4: [100 + t for t in dates23(local, plan, delta)],
                7: [100 + t for t in dates40(books[7], delta)],
            }
            dates = R["witness"](books, paid, 10, 1, clocks=clocks)
            a, b = dates[4], dates[7]
            waits = [a[q - 1] - a[i - 1] for _, i, q, _ in pairs]
            for w, (s, _, _, r) in zip(waits, pairs, strict=True):
                assert b[r - 1] - b[s - 1] == 20 + w
            assert waits[5:7] == [10 - delta, 10 + delta]
            if example:
                assert waits[12:14] == [10 + delta, 10 - delta]
                assert waits[14] - waits[15] == b[54] - b[51] == a[48] - a[44]
            # Equalise both 12 and 20 across workers, at unchanged
            # direct contacts. Only the two collector issues at 40 move.
            narrow = dates.copy()
            narrow[7] = [100 + t for t in dates40(books[7], delta, 1)]
            verify(narrow, paid)
            assert all(
                old == new
                for door, old, new in zip(books[7], b, narrow[7], strict=True)
                if door >= 2
            )
            for u in (4, 7):
                for j, x in enumerate(books[u][1:]):
                    if (books[u][j], x) in ((1, 2), (2, 0)):
                        assert narrow[u][j + 1] - narrow[u][j] == 1
            # Move just the first triple and the matched receipt. Retain
            # all other dates, including those of the six other workers.
            for shifted in (False, True):
                if shifted:
                    for j in range(3):
                        b[j] += delta - 60
                    a[0] += delta - 60
                    verify(dates, paid)
                x, y = b[8] - b[5], b[3] - b[1]
                w1, w2, w3 = a[1] - a[0], a[7] - a[2], a[7] - a[pairs[2][1] - 1]
                assert w2 - w3 == x == 60
                assert w2 - w1 == x - y + 20 + w3 > x - y
                if shifted:
                    assert y == 90 and w2 - w1 == delta
                else:
                    assert y == 30 + delta and w2 - w1 == 60
            if delta == -1:
                # Positive control. Change only send 2, its preceding
                # collector issue, and send 3. Keep all 23 dates fixed.
                b[4], b[5], b[8] = 130, 131, 222
                verify(dates, paid, {6: 39, 9: 8})
                x = b[8] - b[5]
                assert x == 91 > y == 90 and w2 - w1 == -1
                assert 39 - 8 == x - y + 20 + w3 - (w2 - w1) > x - y
    assert counts == dict(histories=778, examples=1, P=131848, Q=66908)
    assert len(distinct) == 503 and len(prefixes) == 6
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
