"""Record mixed source programs, with a common native grant marking the end at each outlet."""

from collections import Counter
from itertools import permutations, product
import argparse
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EARLIER = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB = EARLIER["LAB"]
OUTLETS = list(range(32, 38))


def programs():
    yield ()
    yield from ((u,) for u in range(38))
    yield from product(range(38), repeat=2)
    for u, neighbours in [(0, (3, 11, 5)), (21, (6, 32, 22))]:
        yield (u, u, u)
        yield from permutations(neighbours)


def collect():
    source_opening = LAB["native_open"](5007, False)
    setup = EARLIER["DESIGN"]["COMMON"]
    prepared = LAB["reserve"](source_opening, setup)
    EARLIER["run"](prepared, setup)
    before = EARLIER["snapshot"](prepared)
    rows = []
    for word in programs():
        bank = LAB["reserve"](prepared, Counter([*word, *OUTLETS]))
        marks = []
        for source in word:
            stamp = int(bank.credit[source] + bank.debit[source])
            EARLIER["run"](bank, [source])
            assert bank.funding_log[source, stamp][-1] == 1
            if source in OUTLETS:
                marks.append([source, stamp - int(before[source])])
        after = EARLIER["snapshot"](bank)
        end = [int(after[u]) for u in OUTLETS]
        science = EARLIER["books"](bank, before, after)
        # Each outlet receives a local admission at precisely its own closing
        # cut. All these grants follow the science; none pays for a test pulse.
        LAB["advance_reserved"](bank, OUTLETS)
        assert bank.settled and not bank.remaining
        assert all(
            bank.funding_log[u, cut][-1] == 1
            for u, cut in zip(OUTLETS, end, strict=True)
        )
        rows.append([list(word), science, marks, end])
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    args = parser.parse_args()
    raw = json.dumps(collect(), separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if args.record:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(
        "Reproduced science receipts and local closing marks for 1,483 programs and fourteen held triples."
    )
