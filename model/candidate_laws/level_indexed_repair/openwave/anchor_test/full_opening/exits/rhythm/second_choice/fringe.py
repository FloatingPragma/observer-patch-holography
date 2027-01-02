"""Can two purchases act as sharp, distinct qubit tests? See FRINGE.md."""

from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "read.py"))
A, B = 5170, 4720


def prune(table, eligible, j, k, both):
    # A nonzero joint outcome of one sharp setting must occur in both
    # opposing pools of the other. They cannot have the same B word there.
    remaining = set(eligible)
    start = 0 if both else 1
    while remaining:
        before = len(remaining)
        for s, t in ((j, k), (k, j)):
            alternatives = defaultdict(set)
            for h in remaining:
                alternatives[table[h, s][start:]].add(table[h, t][1])
            remaining = {
                h for h in remaining if len(alternatives[table[h, s][start:]]) > 1
            }
        if len(remaining) == before:
            break
    return remaining


def check():
    shells = G["SHELLS"]
    rates = run_path(str(shells / "common_rates.py"))
    paths = G["data"]("common_rates.json.gz", rates["DIGEST"])
    choices = {p[0]: 2 * p.count(B) for p in paths}
    assert Counter(choices.values()) == {6: 477, 12: 30, 14: 13}
    # Until a grant, choosing by local postings reduces to a fixed cut
    # within each first-payer class. Outgoing doors turn in fixed order.
    payers = [tuple(p[i - 1] for i, u in enumerate(p) if u == B) for p in paths]
    assert Counter(w[0] for w in payers) == {4509: 518, 4505: 2}
    for first in (4509, 4505):
        group = [w for w in payers if w[0] == first]
        full = max(group, key=len)
        assert all(w == full[: len(w)] for w in group)
    for rev, trials in G["data"]("paid_return.json.gz", G["W"]["DIGEST"]):
        table = {}
        for h, n in choices.items():
            for j in range(1, n + 1):
                records = G["run"](h, (j,), rev)
                table[h, j] = records[A], records[B]
        # Compare both local words with the overlapping native purchases.
        checked = 0
        for h, where, count, cut, suffix in trials:
            if count != 1 or not where:
                continue
            assert cut == 2 * where - 1
            for i, u in enumerate((A, B)):
                word = bytes.fromhex(dict(suffix)[u])
                assert all(x // 8 == 31 for x in word)
                canonical = bytes(
                    8 - x % 8 if rev and x % 8 >= 3 else x % 8 for x in word
                )
                assert canonical == table[h, cut][i]
            checked += 1
        assert checked == 176
        survivors = set()
        for j, k in combinations(range(1, 15), 2):
            eligible = [h for h, n in choices.items() if n >= k]
            assert not prune(table, eligible, j, k, True)
            if prune(table, eligible, j, k, False):
                survivors.add((j, k))
        assert survivors == set(product(range(1, 7), (7, 8)))
        # A single bit at A is enough for all survivors. Their longer cut
        # requires at least seven untreated entries at B.
        eligible = [h for h, n in choices.items() if n >= 7]
        assert len(eligible) == 43 and G["slots"][A][1] == 4947
        one_bit = {}
        for h, j in product(eligible, range(1, 9)):
            a, b = table[h, j]
            payers = [x for x in a if x >= 3]
            one_bit[h, j] = (4 in (payers[0], payers[3]), b)
        assert all(not prune(one_bit, eligible, j, k, True) for j, k in survivors)
        print(
            "Reversed",
            rev,
            "replays",
            len(table),
            "native checks",
            checked,
            "pairs surviving at B",
            len(survivors),
            "with one bit from A",
            0,
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
