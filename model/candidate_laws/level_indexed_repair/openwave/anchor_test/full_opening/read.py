"""Predict W's dated job from one fully occupied, independently checked opening."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
COLD = HERE.parents[1] / "free_persistence"
WORKERS = range(38)
A, B, BID, PROBE, CLOCK, W = 2, 34, 13, 18, 3, 35
PREPS = ((), (A,), (B,), (A, B))


def menu():
    # Observed arms, missing-source replacements, one-grant exclusions,
    # and an extra terminal debit at the same credit on observer 32.
    return sorted(
        {p + (BID,) * k for p in PREPS for k in range(3)}
        | {(x,) for x in WORKERS}
        | {(25, x) for x in WORKERS}
        | {(B, A), (A, A), (B, B)}
    )


def opening():
    reader = run_path(str(COLD / "headline.py"))
    data = reader["read"](
        "arrival/books.json.gz",
        "fcc5b232301ad7cf4b86bbcc6f33ee2ad089d4d7f54be82483309b15abbd6ac7",
    )
    rows = data["opening"]
    doors, slots, witnesses = reader["local"](rows)
    run_path(str(COLD / "opening.py"))["check"](rows, doors)
    response = reader["table"](rows, witnesses)
    assert all(response[u, d] == v for u in WORKERS for d, v in enumerate(doors[u]))
    initial = tuple([book[0][k] for book in rows] for k in ("stock", "hand", "labels"))
    (stock, hand, mask), words = reader["settle"](doors, slots, initial)
    _, credits, _ = reader["match"](
        doors,
        slots,
        words,
        [book[1:] for book in rows],
        (Counter(), [0] * 38, [0] * 38),
    )
    assert stock == [1] * 38 and mask == [31] * 38
    assert (credits[CLOCK], credits[W]) == (97, 54)
    return doors, slots, hand, credits


def run(doors, slots, hand, grants):
    """One surplus at a time. 38 represents collection, with no local book."""
    hand = hand.copy()
    records = []
    paths = []
    for u in grants:
        books = {}
        path = [u]
        while True:
            assert len(path) <= 10000
            d = hand[u]
            v = doors[u][d]
            hand[u] = (d + 1) % 3
            books.setdefault(str(u), bytearray()).append(248 + d)
            path.append(v)
            if v == 38:
                break
            books.setdefault(str(v), bytearray()).append(251 + slots[v].index(u))
            u = v
        # The final payer's opposite lane follows two idle visits.
        records.append([1 - u % 2, {k: v.hex() for k, v in books.items()}])
        paths.append(path)
    return hand, records, paths


def read_w(record, doors, slots):
    return [
        slots[W][x - 251] if x >= 251 else -doors[W][x - 248]
        for x in bytes.fromhex(record[1].get(str(W), ""))
    ]


def credits_at_cut(records, base):
    ticks = base.copy()
    for _, books in records:
        for u, word in books.items():
            ticks[int(u)] += sum(x >= 251 for x in bytes.fromhex(word))
    return ticks


def panel(archive, doors, slots, hand, base):
    results = {}
    paths = {}
    assert [tuple(row[0]) for row in archive] == menu()
    for sources, words in archive:
        end, predicted, trails = run(doors, slots, hand, sources + [PROBE])
        assert predicted == words, sources
        results[tuple(sources)] = end, words
        paths[tuple(sources)] = trails[-1]

    def at(prefix):
        return results[prefix][1]

    def heard(prefix):
        return [
            x for record in at(prefix) for x in read_w(record, doors, slots) if x > 0
        ]

    def test(prefix):
        earlier = at(prefix)[:-1]
        return all(str(W) not in books for _, books in earlier) and read_w(
            at(prefix)[-1], doors, slots
        ) == [28, -22, 22, -38]

    prices, dates, answers, mismatch = [], [], [], []
    for p in PREPS:
        dates.append(credits_at_cut(at(p)[:-1], base)[CLOCK])
        answers.append(read_w(at(p)[-1], doors, slots))
        assert all(str(W) not in books for _, books in at(p)[:-1])
        k = next(n for n in range(3) if test(p + (BID,) * n))
        prices.append(k)
        end, words = results[p + (BID,) * k]
        assert words[-1][0] == at((A, B))[-1][0]
        mismatch.append(sum(x != y for x, y in zip(end, results[A, B][0], strict=True)))

        # Buy at the missing original donors instead.
        full = p + tuple(x for x in (A, B) if x not in p)
        assert test(full) and results[full][0] == results[A, B][0]
        assert at(full)[-1][0] == at((A, B))[-1][0]
        assert credits_at_cut(at(full), base) == credits_at_cut(at((A, B)), base)

    assert prices == [2, 1, 1, 0] and dates == [97, 98, 98, 100]
    assert answers == [[], [28, -22], [28, -22], [28, -22, 22, -38]]
    assert mismatch == [13, 4, 10, 0]
    assert paths[A, B] == [18, 31, 28, 15, 28, 35, 22, 35, 38]
    assert Counter(tuple(heard((x,))) for x in WORKERS) == {(): 6, (28,): 32}
    assert (
        not test((A, B, BID))
        and read_w(at((A, B, BID))[-2], doors, slots) == answers[-1]
        and not read_w(at((A, B, BID))[-1], doors, slots)
    )

    # The only added word is 32's terminal debit. Every credit clock is unchanged.
    short, long = at((25,)), at((25, 32))
    assert short[0] == long[0] and long[1][1] == {"32": "f9"}
    assert doors[32][1] == 38
    same = credits_at_cut(short[:-1], base)
    assert same == credits_at_cut(long[:-1], base) and same[32] == 55
    assert read_w(short[-1], doors, slots) == [28, -22]
    assert [x for x in WORKERS if test((25, x))] == [21, 22, 32]
    assert paths[25,][:-1] == paths[25, 32][:31]
    assert paths[25,][-2:] == [32, 38]
    assert paths[25, 32][30:] == [32, 21, 22, 35, 38]
    return dict(
        prices=prices,
        credit_3=dates,
        probe_at_35=answers,
        different_doors=mismatch,
        after_25=[21, 22, 32],
        pair_probe=paths[A, B],
        probe_tail_after_25=paths[25,][30:],
        probe_tail_after_25_32=paths[25, 32][30:],
    )


def audit():
    doors, slots, hand, base = opening()
    raw = decompress((HERE / "books.json.gz").read_bytes())
    digest = sha256(raw).hexdigest()
    assert digest == "ccbe58a9be84d475c5973b82036fd3a2c79b627da81d2fae1655237f0a2e743b"
    ordinary, reverse = json.loads(raw)
    outcome = panel(ordinary, doors, slots, hand, base)
    assert panel(reverse, doors, [s[::-1] for s in slots], hand, base) == outcome
    same = []
    # This endpoint census is calculated, outside the 88 archived purchases.
    target = run(doors, slots, hand, (A, B, PROBE))[0]
    for pair in combinations_with_replacement(WORKERS, 2):
        if run(doors, slots, hand, pair + (PROBE,))[0] == target:
            same.append(pair)
    assert same == [(A, B)]
    outcome.update(
        matching_hand_pairs=same, trials_per_priority=len(menu()), books_sha256=digest
    )
    return json.dumps(outcome, indent=2) + "\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--show"]):
        raise SystemExit("Use assertions. --show prints the receipt.")
    report = audit()
    if not sys.argv[1:]:
        assert report == (HERE / "RECEIPT.json").read_text()
    print(report, end="")
