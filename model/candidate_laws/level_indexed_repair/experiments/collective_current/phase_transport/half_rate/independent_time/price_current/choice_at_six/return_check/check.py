"""Compare the passive cuts and read fresh payer identities after an intervention."""

from collections import Counter
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "check.py"))
PAGES, OFFERS = TEST["E"]["P"], TEST["F"]
CUTS = "25b80dd04bde39fe881abf19acb9ff29430c85e440dd8d497b830dfb394b22ea"
SLOW_DIGEST = "0b3b198a276cb95e097f57e8201ab3216f39af436938d889bc1787c385c14c46"
BLANK_DIGEST = "1d0b6aea12e09cdf80303ecb9ad880767703c5eced0027c1ba5888d0fbc40198"
U, C, X, D, P, S = 65180, 65183, 65176, 65178, 65157, 65171
CHANGED = {U, C, X, D, 65166, 65163}
SLOW = {1, 12, 54, 71, 84}


def outside(chart):
    """Number of ordinary passages from the closest unrecorded neighbour."""
    dist = {w: 1 for w, (_, order) in chart.items() if set(order) - chart.keys()}
    assert len(dist) == 30
    for _ in range(10):
        for w, d in list(dist.items()):
            for v in chart[w][0]:
                if v in chart:
                    dist.setdefault(v, d + 1)
    assert [dist[w] for w in (U, C, P, S, X, D)] == [11, 10, 10, 10, 9, 9]


def cut(chart, words, lengths, k):
    part = {w: words[w][:i] for w, i in zip(sorted(words), lengths, strict=True)}
    assert [len(p) for p in part.values()] == lengths
    p = 3 + chart[U][1].index(P)
    assert part[U].count(p) == k
    state = {}
    for w, page in part.items():
        jobs = [q for q in page if q < 3]
        assert jobs and all(q == (jobs[0] + i) % 3 for i, q in enumerate(jobs))
        # With <=3 initial spare and <=3 arrivals before the next service,
        # each ordinary visit spends the entire spare. Look after the last issue.
        last = max(i for i, q in enumerate(page) if q < 3)
        if w == U:
            assert p in page[last + 1 :]
        state[w] = len(page) - 1 - last, (jobs[-1] + 1) % 3
        assert state[w][0] <= 3 and (w % 2 == 0 or state[w][0] == 0)
    return part, state


def replay(chart, initial, name):
    """Eight ordinary half-services after the cut. Discard remote inputs."""
    spare = {w: q for w, (q, _) in initial.items()}
    hand = {w: h for w, (_, h) in initial.items()}
    pages = {w: bytearray() for w in chart}
    asked = []
    for t in range(8):
        if t % 2 == 0 and (name == "X" or t in (0, 4)):
            partner = S if name == "Y" and t else C
            for w in (U, partner):
                if spare[w] == 0:
                    assert w != U
                    asked.append(None)
                    continue
                v = chart[w][0][hand[w]]
                pages[w].append(hand[w])
                pages[v].append(3 + chart[v][1].index(w))
                hand[w] = (hand[w] + 1) % 3
                spare[w] -= 1
                spare[v] += 1
                asked.append(v)
        # Ordinary issue, then intake in local priority order.
        paid = set()
        for w in chart:
            if w % 2 != t % 2:
                continue
            for _ in range(min(spare[w], 3)):
                paid.add((w, chart[w][0][hand[w]]))
                pages[w].append(hand[w])
                hand[w] = (hand[w] + 1) % 3
                spare[w] -= 1
        for v in chart:
            if v % 2 != t % 2:
                for j, w in enumerate(chart[v][1]):
                    if (w, v) in paid:
                        pages[v].append(3 + j)
                        spare[v] += 1
        if t % 2:
            slot = 3 + chart[U][1].index(P if t % 4 == 3 else S)
            assert pages[U].count(slot) == (t + 3) // 4
    return tuple(asked), {w: bytes(pages[w]) for w in (U, C)}


def compare(run, late, name, part, expected):
    cuts, _, pages = run
    actual = []
    for _, answer in cuts:
        for ticket in answer if late else answer[0]:
            actual.append(ticket[1] if ticket else None)
    assert tuple(actual) == expected[0]
    for w, offset in ((U, 0), (C, 1 if name == "X" else 2)):
        assert cuts[0][0][offset] == len(part[w])
        assert bytes.fromhex(pages[offset]).startswith(part[w] + expected[1][w])


def fresh(chart, run, name, free=None):
    """Match the new directed contacts of C, counting each from the cut."""
    cuts, _, pages = run
    actors = (U, S, C) if name == "Y" else (U, C)
    keys = list(dict.fromkeys([*actors, *(v for w in actors for v in chart[w][0])]))
    new = {}
    for w, first, code in zip(keys, cuts[0][0], pages, strict=True):
        whole = bytes.fromhex(code)
        if free is not None:
            assert free[w].startswith(whole[:first])
            whole = free[w]
        new[w] = whole[first:]
    for j, v in enumerate(chart[C][1]):
        assert new[v].count(chart[v][0].index(C)) == new[C].count(3 + j)
    payers = []
    for q in new[C]:
        if q < 3:
            continue
        v = chart[C][1][q - 3]
        payers.append(v)
        if len(payers) == 5:
            return tuple(payers)
    raise AssertionError("Missing fifth receipt")


def witnesses(chart, early, late, rev):
    """Use neither absolute ordinals nor any word before the intervention."""
    expected = ((X, U), (X, D), (D, X), (D, D), (X, X))
    rows = {name: [] for name in ("X", "Y", "reverse", "passive")}
    roster = TEST["E"]["panel"](202, 0)[2]
    K = TEST["C"]
    for key in TEST["MATCHED"]:
        row = late[rev, *key]
        earlier = early[rev, *key]
        assert row[6:10] == earlier[6:10]
        free = K["after"](roster, K["pages"](roster, row[6]), row[9])
        for name, run in zip(("X", "Y", "reverse"), row[-1], strict=True):
            readings = fresh(chart, run, name)
            rows[name].append(readings)
            if name == "X":
                assert fresh(chart, earlier[-1][0], "X") == readings
                rows["passive"].append(fresh(chart, run, name, free))
    pairs = {key: tuple((s[1], s[4]) for s in page) for key, page in rows.items()}
    assert pairs["X"] == expected
    assert len({s[:4] for s in rows["X"]}) == 3
    assert {k: len(set(v)) for k, v in pairs.items()} == {
        "X": 5,
        "Y": 4,
        "reverse": 2,
        "passive": 2,
    }
    print("Second and fifth new payers", pairs)


def slow_test(chart, part, name, test, expected):
    """Verify the new acquired tickets against both parties' signed books."""
    offers, pages = test
    words = {
        w: bytes.fromhex(code) for w, code in zip(sorted(chart), pages, strict=True)
    }
    assert all(words[w].startswith(p) for w, p in part.items())
    for w in U, C:
        assert words[w] == part[w] + expected[1][w]
    targets = []
    for i, pair in enumerate(offers):
        for actor, ticket in zip((U, S if name == "Y" and i else C), pair, strict=True):
            targets.append(ticket[1] if ticket else None)
            if ticket is None:
                continue
            a, b, x, y, debit, credit = ticket
            assert a == actor and chart[a][0][x] == b and chart[b][1][y - 3] == a
            sent = [q for q in words[a] if q < 3]
            got = [q for q in words[b] if q >= 3]
            assert sent[debit - 1] == x and got[credit - 1] == y
            assert sent[:debit].count(x) == got[:credit].count(y)
    assert tuple(targets) == expected[0]
    return words[U]


def answer(chart, word, name, mark):
    """Read U's bit on either native treatment, including mounted receipts."""
    who = S if name == "X" else P
    flags = []
    for incoming, group in groupby(word, key=lambda q: q >= 3):
        if incoming:
            people = [chart[U][1][q - 3] for q in group]
            if who in people:
                flags.append(int(C in people))
    return (flags[mark - 1] ^ flags[mark]) if name == "X" else flags[mark + 1]


def vacancies(records, chart, rev, old, new):
    count = Counter()
    roster = TEST["E"]["panel"](202, 0)[2]
    K = TEST["C"]
    for mount, i, lengths, pages in records:
        if rev != mount:
            continue
        key = rev, i, 0
        words = {w: bytes.fromhex(b) for w, b in zip(sorted(chart), pages, strict=True)}
        run = new[key]
        free = K["after"](roster, K["pages"](roster, run[6]), run[9])
        assert all(word.startswith(words[w]) for w, word in free.items())
        a, start = cut(chart, words, lengths, 5)
        b, end = cut(chart, words, [len(book) for book in words.values()], 6)
        delta = {w: b[w][len(a[w]) :] for w in words}
        changes = {w for w in words if start[w] != end[w]}
        assert changes == {
            w
            for w, d in delta.items()
            if sum(t < 3 for t in d) % 3 or len(d) != 2 * sum(t < 3 for t in d)
        }
        incoming = [list(g) for inc, g in groupby(delta[U], lambda v: v >= 3) if inc]
        c_slot = 3 + chart[U][1].index(C)
        assert len(incoming) == 2 + int(len(changes) > 6)
        assert ([c_slot] in incoming) == (len(changes) > 6)
        count[len(changes)] += 1
        # The five-preparation comparison needs just this blank. Never
        # assume equally spaced appointments across the other blanks.
        if i == 3:
            assert changes == {62085, 62086, 64770, 65250, 65255}
            for j, name in enumerate(("X", "Y")):
                original = replay(chart, start, name)
                delayed = replay(chart, end, name)
                compare(old[key][-1][j], False, name, a, original)
                compare(run[-1][j], True, name, b, delayed)
                assert original == delayed
    assert count == {5: 8, 6: 17, 162: 8, 165: 4}
    print("Blank changes", rev, count)


def main():
    raw = PAGES["load"]()
    rows = TEST["read"](HERE.parents[1] / "portable" / "turns.json.gz", CUTS)
    extended = TEST["read"](HERE / "slow.json.gz", SLOW_DIGEST)
    assert [tuple(r[:3]) for r in extended] == list(
        product(range(2), range(2), sorted(SLOW))
    )
    extra = {(r, p, i): (sizes, tests) for r, p, i, sizes, tests in extended}
    assert [tuple(r[:3]) for r in rows] == list(product(range(2), range(2), range(96)))
    tests = TEST["read"](TEST["R"]["FILE"], TEST["DIGEST"])
    new = {(row[1], row[3], row[5]): row for row in tests}
    blanks = TEST["read"](HERE / "blank.json.gz", BLANK_DIGEST)
    assert [(r, i, 0) for r, i, *_ in blanks] == sorted(
        key for key in new if not key[2]
    )
    old = {
        (row[1], row[3], row[5]): row
        for row in TEST["read"](TEST["Q"]["FILE"], TEST["Q"]["DIGEST"])
    }
    first = OFFERS["read"]("first_job", "C")
    mixed = OFFERS["read"]("mixed_job", "mixed")
    for (rev, flip), panel in groupby(rows, key=lambda r: tuple(r[:2])):
        chart = PAGES["layout"](202, flip)[0]
        outside(chart)
        trials = list(PAGES["trials"](raw[f"202/{int(rev)}/{int(flip)}"]))
        count, tickets, switched = Counter(), Counter(), Counter()
        for _, _, i, sales in panel:
            books = {w: b.translate(PAGES["STRIP"]) for w, b in trials[i].items()}
            assert len(books) == 166 and books.keys() == chart.keys()
            arms = [cut(chart, books, sale[0], k) for k, sale in enumerate(sales, 5)]
            (a, start), (b, end) = arms
            delta = {w: b[w][len(a[w]) :] for w in a}
            assert all(b[w].startswith(a[w]) for w in a)
            changes = {
                w
                for w, word in delta.items()
                if len(word) != 6 or sum(q < 3 for q in word) != 3
            }
            assert changes == {w for w in a if start[w] != end[w]}
            assert changes == (CHANGED if i in SLOW else set())
            bits = tuple(
                int(3 + chart[U][1].index(C) in list(g))
                for incoming, g in groupby(books[U], key=lambda q: q >= 3)
                if incoming
            )[8:12]
            label = "".join(map(str, bits))
            count[label] += 1
            base = 202, rev, flip, i, ""
            earlier_bits, later_bits = "", ""
            for name, run in (("X", first[base][1]), ("Y", mixed[base][1])):
                original = replay(chart, start, name)
                delayed = replay(chart, end, name)
                compare(run, False, name, a, original)
                if not changes:
                    assert original == delayed
                else:
                    stop, tests = extra[rev, flip, i]
                    assert stop == sales[1][0]
                    word = slow_test(chart, b, name, tests[name == "Y"], delayed)
                    earlier_bits += str(
                        answer(chart, bytes.fromhex(run[2][0]), name, 5)
                    )
                    later_bits += str(answer(chart, word, name, 6))
                if not flip and label == "1010":
                    later = new[rev, i, 1][-1][name == "Y"]
                    compare(later, True, name, b, delayed)
                    if name == "X":
                        for (_, before), (_, after) in zip(
                            run[0], later[0], strict=True
                        ):
                            ticket = before[0][1]
                            tickets[bool(ticket)] += 1
                            assert after[1] == (
                                ticket[:4] + [j + 3 for j in ticket[4:]]
                                if ticket
                                else None
                            )
                if changes and name == "X":
                    a5, a6 = (tuple(map(bool, t[0][1::2])) for t in (original, delayed))
                    success = (a5, a6) if i in (1, 12) else (a6, a5)
                    assert success == (
                        (True, False, False, False),
                        (False, False, True, False),
                    )
            if changes:
                switched[earlier_bits, later_bits] += 1
                assert (earlier_bits, later_bits) == (
                    ("00", "10") if i in (1, 12) else ("10", "00")
                )
        assert count == {"0101": 54, "1010": 37, "0011": 3, "1100": 2}
        print("Nonreturning cases, P5 and P6 answers", switched)
        print("Panel, priority, opening counts, X tickets", rev, flip, count, tickets)
        if not flip:
            assert tickets == {True: 57, False: 91}
            witnesses(chart, old, new, rev)
            vacancies(blanks, chart, rev, old, new)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
