"""Acquire native unscripted releases for the paired OW-27 bearing/delay test."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
CUT = next(p for p in HERE.parents if p.name == "cut_variance")
COUNT = 24


def train(law, source, caller, reverse):
    bank = law["reserve"](source, {caller: COUNT})
    windows = []
    for _ in range(COUNT):
        old = bank.credit + bank.debit
        law["advance_reserved"](bank, [caller], reverse=reverse)
        assert bank.settled and (bank.stock[bank.a.active] == 1).all()
        end = bank.credit + bank.debit
        windows.append(
            {
                str(h): bank.words(h)[old[h] : end[h]].tobytes().hex()
                for h in map(int, np.flatnonzero(end != old))
            }
        )
    return windows


def acquire():
    law = run_path(str(CUT / "acquire.py"))
    base = law["Settlement"](
        law["prepare"](202, seed=1525, stock=4, reverse_priority=True)
    ).advance()
    routes = json.loads(
        gzip.decompress((HERE.parent / "chords/books.json.gz").read_bytes())
    )["routes"]
    markers = sorted({v["path"][i] for v in routes.values() for i in (0, -1)})
    assert len(markers) == 9
    previous = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )["trials"]["primary"]
    sources = {}
    for home in (9, 4, 6):
        source = law["settle"](base, [3, home])
        words = law["paid_words"](base, source)
        assert sum(row["source"] == words for row in previous[:63]) == 21
        blank = law["reserve"](source, [])
        law["advance_reserved"](blank)
        assert law["paid_words"](source, blank) == {}
        starts = {
            str(h): [int(source.credit[h]), list(map(int, source.sent[h]))]
            for h in markers
        }
        trials = {}
        for caller in markers:
            original = train(law, source, caller, False)
            assert original == train(law, source, caller, True)
            trials[str(caller)] = original
        sources[str(home)] = dict(words=words, starts=starts, trials=trials)
        print("Verified both service orders for source", home, flush=True)
    return dict(sink=base.a.sink, markers=markers, sources=sources)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    options = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if options.record:
        path.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(path.read_bytes()) == result
