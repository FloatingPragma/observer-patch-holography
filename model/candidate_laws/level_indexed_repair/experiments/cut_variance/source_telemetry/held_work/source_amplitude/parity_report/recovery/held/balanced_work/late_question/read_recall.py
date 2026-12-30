"""Independent reader for the funded late questions. Python standard library."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import read_work as base  # noqa: E402


def best_memory(inputs):
    # A small classical alphabet sent before q is drawn. For each message
    # and question, the most frequent answer is an optimal decoder.
    assert len(inputs) == 24
    scores = []
    for size in range(1, 5):
        top = 0
        for code in product(range(size), repeat=4):
            counts = defaultdict(Counter)
            for x, y, q, answer in inputs:
                counts[code[2 * x + y], q][answer] += 1
            top = max(top, sum(max(row.values()) for row in counts.values()))
        scores.append(top)
    assert scores == [12, 18, 20, 24]
    return scores


def error(rows):
    counts = defaultdict(Counter)
    for word, target, weight in rows:
        counts[word][target] += weight
    return sum(min(c[0], c[1]) for c in counts.values())


def decode(sites, logs, reports, challenge):
    # Read the last seven marked pairs entirely on 30's own book.
    start = sites[30]["credit"] + sites[30]["debit"]
    tape = reports[30] + challenge[30]
    cuts = [c for h, c, ns in logs if h == 30 and 1 in ns]
    assert len(cuts) == 7 and len(challenge[30]) == 6
    assert cuts[-3:] == [start + len(reports[30]) + j for j in (0, 2, 4)]
    values = []
    for c in cuts:
        local = tape[c - start : c - start + 2]
        assert len(local) == 2 and all(w % 8 >= 3 for w in local)
        payers = [sites[30]["priority"][w % 8 - 3] for w in local]
        assert sorted(payers) == [15, 47]
        values.append(int(payers[0] == 15))
    return values[:4], 4 * values[4] + 2 * values[5] + values[6]


def check():
    held = base.load(HERE.parents[1] / "books.json.gz")
    old = base.load(HERE.parent / "books.json.gz")
    raw = base.load(HERE / "recall.json.gz")
    sites = {int(h): site for h, site in held["sites"].items()}
    assert set(raw["trials"]) == {"1", "3", "5", "7"}
    report_inputs, answers, table = [], {}, {}
    common = {}
    dates = {}
    suffixes = {}
    final = None
    for m, tests in raw["trials"].items():
        first_words = base.book(held["modes"]["location"]["runs"][m]["words"])
        second_words = base.book(old[m]["second"])
        first = base.after_source(sites, first_words)
        bits = [first[h]["debit"] - first[h]["credit"] - 3 for h in (0, 2, 4, 6)]
        assert bits[0] == 0 and bits[3] == 1
        x, y = bits[1:3]
        start = base.after_source(first, second_words)
        linked = old[m]["trials"]["true"]
        four, ready = base.local_relay(start, linked, bits, "true")
        assert list(four) == bits
        reports = base.book(linked["relay"])
        prefix = base.join(base.join(first_words, second_words), reports)
        logs = raw["funding"][m]
        grants = Counter()
        post = []
        for h, c, ns in logs:
            grants[h] += sum(ns)
            if c >= start[h]["credit"] + start[h]["debit"]:
                post.append((h, c, ns))
        assert grants == common.setdefault("grants", grants) and grants.total() == 169
        # Cuts commissioning the relay and question must agree across sources.
        assert post == common.setdefault("later", post)
        assert sum(sum(ns) for _, _, ns in post) == 153
        assert [h for h, c, ns in logs if h == 51] == []
        assert set(tests) == set(map(str, range(6)))
        for number, row in tests.items():
            query = base.book(row["ask"])
            earlier, q = decode(start, logs, reports, query)
            assert earlier == bits and str(q) == number
            assert query == suffixes.setdefault(q, query)
            outside = {h: b for h, b in query.items() if h != 30}
            assert common.setdefault("other", outside) == outside
            _, _, _, sent, received, _, _ = base.incidence(ready, query)
            assert sent.keys() == received.keys()
            assert Counter(t[0] for t in sent) == {15: 9, 47: 9}
            asked = base.after_source(ready, query)
            assert asked == common.setdefault("asked", asked)
            target = [x, 1 - x, y, 1 - y, int(x != y), int(x == y)][q]
            report_inputs.append((x, y, q, target))
            assert set(row["arms"]) == {"00", "01", "10", "11"}
            for key, deadline in row["arms"].items():
                memory, flip = map(int, key)
                paid, stamp, stop = base.task(asked, deadline)
                words = base.book(deadline)
                assert stamp == dates.setdefault(paid, stamp)
                assert words == answers.setdefault(paid, words)
                assert paid == ((target if memory else q % 2) ^ flip)
                assert sum(w % 8 < 3 for b in words.values() for w in b) == 7
                if final is None:
                    final = stop
                assert stop == final
                # All earlier books and grants are identical across decisions.
                # The common cold opening and common continuation can be omitted.
                book = base.join(base.join(prefix, query), words)
                table[m, q, memory, flip] = (book, target, paid)
    assert len(answers) == 2 and len(table) == 96 and len(report_inputs) == 24
    assert {
        h
        for h in answers[0].keys() | answers[1].keys()
        if answers[0].get(h) != answers[1].get(h)
    } == {51}
    assert sorted(answers[0][51]) == sorted(answers[1][51])
    assert dates[0]["workTicket"] == dates[1]["workTicket"] == (51, 0, 583)
    assert dates[0]["collectedAt"] == dates[1]["collectedAt"]
    assert len({b[30] for b, t, w in table.values()}) == 24
    assert len({b[51] for b, t, w in table.values()}) == 2
    assert len(set(report_inputs)) == 24
    print("Deadline readings", dates)
    print(
        "Best correct out of 24 for 1, 2, 3, 4 memory values",
        best_memory(report_inputs),
    )
    # Bijection on the mark at 30. Everything else, including 51, agrees
    # exactly after the involution q -> q xor f. Funding depends only on m.
    perm = {}
    for (m, q, memory, flip), (books, target, paid) in table.items():
        twin = table[m, (q // 2) * 2 + target, 1 - memory, flip][0]
        assert set(books) == set(twin)
        assert all(books[h] == twin[h] for h in books if h != 30)
        assert perm.setdefault(books[30], twin[30]) == twin[30]
    assert len(perm) == 24 and all(perm[t] == b for b, t in perm.items())
    assert all(
        b[30] == table[m, q, 0, 0][0][30] for (m, q, _, _), (b, t, w) in table.items()
    )
    # Fixed local prefixes also transform by an involution. The cold
    # opening is common, as are all extensions after the deadline.
    assert (
        len(
            {
                tuple((c, tuple(ns)) for h, c, ns in log if h == 30)
                for log in raw["funding"].values()
            }
        )
        == 1
    )
    prefixes = {}
    for a, b in perm.items():
        assert len(a) == len(b)
        for n in range(len(a) + 1):
            assert prefixes.setdefault(a[:n], b[:n]) == b[:n]
    assert all(prefixes[t] == b for b, t in prefixes.items())
    print(
        "Words of 30",
        len(perm),
        "exchanged pairs",
        sum(a != b for a, b in perm.items()) // 2,
    )
    for memory in (0, 1):
        for flip in (0, 1):
            seen = [
                (q, b, t, w)
                for (_, q, a, e), (b, t, w) in table.items()
                if a == memory and e == flip
            ]
            assert len(seen) == 24 and sum(w for q, b, t, w in seen) == 12
            assert sum(t == w for q, b, t, w in seen) == (
                24 * (1 - flip) if memory else 12
            )
            direct = sum(w for q, b, t, w in seen if q % 2 == 0)
            assert direct == (6 if memory else flip * 12)
            print(
                "memory",
                memory,
                "flip",
                flip,
                "correct",
                sum(t == w for q, b, t, w in seen),
                "early for P=0",
                direct,
            )
        for epsilon in (F(0), F(1, 4), F(1, 2), F(3, 4), F(1)):
            rows = [
                (b, t, q % 2, w, (epsilon if e else 1 - epsilon) / 24)
                for (_, q, a, e), (b, t, w) in table.items()
                if a == memory
            ]
            for index in (1, 2):
                pairs = Counter()
                for row in rows:
                    pairs[row[index], row[3]] += row[4]
                rate = epsilon if index == (1 if memory else 2) else F(1, 2)
                assert all(
                    pairs[i, j] == (rate if i != j else 1 - rate) / 2
                    for i, j in product(range(2), repeat=2)
                )
                assert error((row[0][51], row[index], row[4]) for row in rows) == min(
                    rate, 1 - rate
                )
            assert error((b[30], w, p) for b, t, pol, w, p in rows) == min(
                epsilon, 1 - epsilon
            )
    tail = base.book(raw["tail"])
    end = base.after_source(final, tail)
    assert all(
        end[h]["debit"] - end[h]["credit"] == 3 + common["grants"][h] for h in end
    )
    print(
        "Ordinary continuation",
        len(tail),
        "active journals",
        sum(w % 8 < 3 for b in tail.values() for w in b),
        "issues",
    )
    print(
        "All 96 cases verified. Every station subset has equal entropy by the local permutation."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
