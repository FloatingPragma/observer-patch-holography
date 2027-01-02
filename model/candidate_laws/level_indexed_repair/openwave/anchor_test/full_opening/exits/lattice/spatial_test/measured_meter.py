"""A held comparison on the same bank. See SHORT_METER.md."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "short_meter.py"))
T = M["T"]
P = M["P"]
FILE = HERE / "measured_meter.json.gz"
RAW = "ae6ed69be9b5c98745f972859b3e5a8e22213f3edd699344894b5db7ce444189"
METER = sum(M["BLOCKS"], ())
TEST = [26, 16, 13]
ALL = list(dict.fromkeys(P["MENU"] + list(combinations_with_replacement(range(38), 3))))
SPECIAL = list(
    dict.fromkeys(
        [()]
        + [p for g in T["PAIRS"] + list(M["HARD"]) for p in g]
        + [(18, 22, 29), (18, 22, 30)]
        + P["E"]["NEW"]
    )
)


def acquire(starts, rev):
    tools = run_path(str(HERE / "acquire_price.py"))
    law, a = tools["L"], tools["A"]
    base = law["Settlement"](
        law["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=rev)
    ).advance()
    rows = []
    for i, p in enumerate(starts):
        bank = law["reserve"](base, list(p) + list(METER) + TEST)

        def clear(seq):
            for u in seq:
                law["advance_reserved"](bank, [u])
                assert bank.settled

        clear(p)
        n = bank.words(11).size
        clear(METER)
        book = bank.words(11)[n:].tobytes().hex()
        paths = []
        for v in TEST:
            cut = a["cut"](bank)
            clear([v])
            paths.append(a["since"](bank, cut))
        assert not bank.remaining
        rows.append([book, paths])
        if i % 1000 == 999:
            print("Acquired", i + 1, flush=True)
    return [rev, a["since"](base, [0] * 38), rows]


def native():
    return json.dumps(
        [acquire(ALL, False), acquire(SPECIAL, True)],
        sort_keys=True,
        separators=(",", ":"),
    ).encode()


def audit():
    T["balance"]()
    inverse = M["check"]()
    early = {word[:312]: h for word, h in inverse.items()}
    assert len(early) == len(inverse)
    raw = decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == RAW
    blocks = json.loads(raw)
    assert len(blocks) == 2
    seed = P["opening"]()[0]
    for r, ((rev, cold, rows), menu) in enumerate(zip(blocks, (ALL, SPECIAL))):
        assert r == rev and len(rows) == len(menu)
        slots, h0, _ = P["X"]["initial"](1744, rev, cold)
        assert h0 == seed
        mapping = bytes.maketrans(
            bytes(range(251, 254)), bytes(251 + M["DOORS"].index(v) for v in slots[11])
        )
        freq = Counter()
        kinds = set()
        totals = Counter()
        # Do the forecasts without supplying the preparation to the reader.
        for book, paths in rows:
            w = bytes.fromhex(book).translate(mapping)
            h = list(early[w[:312]])
            assert tuple(h) == inverse[w]
            assert len(w) == 336 and Counter(w) == {
                248: 60,
                249: 60,
                250: 60,
                251: 60,
                252: 48,
                253: 48,
            }
            assert len(paths) == len(TEST)
            counts = []
            for u, actual in zip(TEST, paths):
                h, _, predicted = P["X"]["replay"](h, slots, [u])
                assert predicted == actual
                counts.append(P["count"](actual))
            freq[counts[0]] += 1
            kinds.add(tuple(counts))
            totals[sum(sum(c) for c in counts)] += 1
        # Separately check the acquisition labels.
        for p, (book, _) in zip(menu, rows):
            assert inverse[bytes.fromhex(book).translate(mapping)] == tuple(
                M["B"]["prepare"](seed, p)
            )
        assert (
            len(menu),
            len(kinds),
            sum(n for (x, y), n in freq.items() if min(x, y) >= 3),
        ) == ((10707, 504, 463), (111, 38, 6))[r]
        print(
            "Native",
            rev,
            len(menu),
            len(kinds),
            sum(n for (x, y), n in freq.items() if min(x, y) >= 3),
            freq.most_common(5),
            min(totals),
            max(totals),
        )

    return early


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] == ["--native"]:
        assert native() == decompress(FILE.read_bytes())
        print("All native contacts and held probes agree.")
    else:
        audit()
