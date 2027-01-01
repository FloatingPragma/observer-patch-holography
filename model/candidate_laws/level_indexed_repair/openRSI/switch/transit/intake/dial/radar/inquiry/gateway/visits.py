"""Read a sponsor's next receipt gap from its relay, before the next issue to it."""

from bisect import bisect_left
from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

G = run_path(str(Path(__file__).resolve().with_name("check.py")))
VISITS = G["ARMS"] / "twins/exchange/visits"
DIGEST = {
    "books": "e2506589d6a11c93ca070611bb5d0a63174f3c3aab9918c84853d9e7001e4bdc",
    "sales": "55ab0dad5a3be32f35b25455e2e6ddc52fbbf574eb1205ea94b93bb83c2b8ebb",
}


def visits(b, paid, v):
    # Sponsor, relay and side facing away from the source in internal index order.
    f, t = {1: (0, 2), 4: (7, 5)}[v]
    targets = {i: u for u, items in enumerate(paid) for _, k, i in items if k == v}
    senders = {j: u for j, u, _ in paid[v]}
    working = G["turns"](b[f])
    receipts = {s: r for r, u, s in paid[f]}
    assert len(working) == 160
    groups = [list(g) for _, g in groupby(range(len(b[v])), lambda i: b[v][i] >= 3)]
    assert len(groups) >= 318
    intake = groups[::2]
    issues = groups[1::2]
    hand = b[v][issues[0][0]]
    payments = {r: s for r, u, s in paid[v] if u == f}
    for n, (block, out) in enumerate(zip(intake, issues), 1):
        # One sponsor payment per intake. A full reply block of equal length.
        assert len(block) == len(out) <= 3
        assert [payments[j] for j in block if j in payments] == [working[n - 1]]
        assert len({senders[j] for j in block}) == len(block)
        for i in out:
            assert b[v][i] == hand
            assert (targets[i] == f) == (hand == 0)
            assert (targets[i] == t) == (hand == 1)
            if hand == 0:
                # Test the return registration separately from predicting the
                # ordinal of the relay's next payment. No dates enter the rule.
                assert bisect_left(working, receipts[i]) == n
            hand = (hand + 1) % 3

    assert all(u == v for _, u, _ in paid[f])
    sent = [s for _, _, s in paid[f]]
    assert sent == sorted(set(sent))
    for n in range(2, 158):
        out = issues[n - 1]
        for j, i in enumerate(out):
            if b[v][i] != 1:
                continue
            # Count side payments before this issue. Use one more intake only
            # if door 1 is last. Its first issue is always to door 2 in that case.
            c = len(intake[n - 1]) - 1
            left = c - j
            wait = 0
            stop = i
            if left == 0:
                stop = issues[n][0]
                assert b[v][stop] == 2
                wait = int(len(intake[n]) == 1)
            predicted = int(j == 0) + int(left < 2) + wait
            k = bisect_left(sent, i)
            assert 0 < k < len(sent) and sent[k - 1] < i <= stop < sent[k]
            a, z = paid[f][k - 1][0], paid[f][k][0]
            # Read the outcome independently at the sponsor.
            gap = bisect_left(working, z) - bisect_left(working, a)
            assert gap == predicted
            yield n, i, a, c, j, gap, stop


def transfer():
    gaps = Counter()
    for _, pr, b, _ in G["held"]():
        paid = G["D"]["routes"](pr, b)
        for v in (1, 4):
            for _, i, _, _, _, gap, stop in visits(b, paid, v):
                gaps[gap, i == stop] += 1
    assert gaps == {
        (2, False): 201284,
        (3, False): 104716,
        (2, True): 97656,
        (1, False): 61748,
        (1, True): 38016,
    }
    print("Exchange control", gaps, flush=True)


def panel(name):
    raw = decompress((VISITS / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == DIGEST[name]
    counts = Counter()
    errors = Counter()
    truncated = defaultdict(set)
    resolved = defaultdict(set)
    groups = defaultdict(Counter)
    seen = set()
    for pr, pair, h, first, source, dose, trigger, cut, words, _, *extra in json.loads(
        raw
    ):
        b = tuple(map(bytes.fromhex, words))
        seen.add(b)
        paid = G["D"]["routes"](pr, b)
        assert [next(t for t in b[u] if t < 3) for u in (0, 7)] == [0, 1]
        lead = 5000 + 500 * int(pr) - 6000 * int(first == 19)
        G["phase_region"](b, paid, G["clocks"](b, lead), 1)
        assert pair in ([21, 38], [10, 3])
        f, v = (7, 4) if pair[0] == 21 else (0, 1)
        for n, i, a, c, j, gap, stop in visits(b, paid, v):
            counts[gap, stop == i] += 1
            if 7 <= n <= 154:
                key = pr, first, tuple(h), v, n, b[v][: i + 1], b[f][: a + 1]
                groups[key][gap] += 1
                truncated[c, j].add(gap)
                if stop > i:
                    assert c == j
                    # After the visit the next issue must use door 2. Until
                    # that issue, intervening local entries are all receipts.
                    assert all(op >= 3 for op in b[v][i + 1 : stop])
                    bit = int(stop - i - 1 > 1)
                else:
                    bit = None
                resolved[c, j, bit].add(gap)
            if gap != 3 - c:
                errors[dose] += 1
    ambiguous = [c for c in groups.values() if len(c) > 1]
    ambiguity = (len(groups), len(ambiguous), sum(map(Counter.total, ambiguous)))
    print(name, counts, errors, ambiguity, flush=True)
    if name == "books":
        assert ambiguity == (14092, 40, 420)
        assert errors == {6: 484, 1: 460, 5: 420, 4: 40}
        assert sum(counts.values()) == 40788
        assert truncated[0, 0] == {2, 3}
        assert resolved[0, 0, 0] == {3} and resolved[0, 0, 1] == {2}
        assert all(set(c) == {2, 3} for c in ambiguous)
    else:
        assert not ambiguous and errors == {5: 200}
        assert sum(counts.values()) == 12576
    assert all(len(gaps) == 1 for gaps in resolved.values())
    return seen


def check():
    a, b = panel("books"), panel("sales")
    assert (len(a), len(b), len(a & b)) == (480, 160, 0)
    print("Distinct journal sets by panel and overlap", len(a), len(b), len(a & b))
    transfer()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
