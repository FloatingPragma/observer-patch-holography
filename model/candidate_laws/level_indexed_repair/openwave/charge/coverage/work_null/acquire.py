"""Acquire doubled and mixed charging programs on independent native openings."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
LAB = runpy.run_path(str(BASE / "acquire.py"))["LAB"]


def acquire():
    cold = LAB["native_open"](5007, False)
    n = LAB["N"]
    starts = [len(cold.words(i)) for i in range(n)]
    prior = json.loads(gzip.decompress((BASE / "all_sites/books.json.gz").read_bytes()))
    programs = {
        key: (arms["turn"]["grants"], arms["neighbours"]["grants"])
        for key, arms in prior.items()
    }
    programs["cycles"] = ([0] * 162, [1] * 162)
    result = {}
    for key, (left, right) in programs.items():
        result[key] = {}
        for label, first, second in (
            ("AA", left, left),
            ("AB", left, right),
            ("BB", right, right),
        ):
            bank = LAB["reserve"](cold, Counter(first + second))
            for source in first + second:
                LAB["advance_reserved"](bank, [source])
                assert bank.settled
            assert not bank.remaining
            result[key][label] = [
                bank.words(i)[starts[i] :].tobytes().hex() for i in range(n)
            ]
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if parser.parse_args().record:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All 114 doubled and mixed native programs reproduced.")
