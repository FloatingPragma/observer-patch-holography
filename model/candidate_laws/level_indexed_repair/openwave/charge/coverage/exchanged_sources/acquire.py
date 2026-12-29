"""Acquire the exchange preparations and the pulses with the ordinary native service."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
DESIGN = runpy.run_path(str(HERE / "check.py"))
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))["LAB"]


def snapshot(bank):
    return bank.credit + bank.debit


def books(bank, start, end):
    return [bank.words(u)[start[u] : end[u]].tobytes().hex() for u in range(LAB["N"])]


def run(bank, sources):
    for u in sources:
        LAB["advance_reserved"](bank, [u])
        assert bank.settled


def acquire():
    start, near, _ = DESIGN["MODEL"]["survey"]()
    cold = LAB["native_open"](5007, False)
    calibration = LAB["read"]("calibration.json.gz")
    opening = next(
        r for r in calibration["openings"] if (r["seed"], r["reverse"]) == (5007, False)
    )
    assert [cold.words(u).tobytes().hex() for u in range(LAB["N"])] == opening["books"]
    data = {}
    for name, prep in DESIGN["preparation_programs"](start, near).items():
        prepared = LAB["reserve"](cold, Counter(prep))
        run(prepared, prep)
        before = snapshot(prepared)
        trials = []
        for word in DESIGN["probes"](name):
            source = word[0]
            bank = LAB["reserve"](prepared, Counter([*word, source]))
            run(bank, word)
            after = snapshot(bank)
            clock = [int(prepared.credit[source]), int(bank.credit[source])]
            marks = [int(before[source]), int(after[source])]
            run(bank, [source])
            assert not bank.remaining and all(
                bank.funding_log[source, v] == (1,) for v in marks
            )
            trials.append(
                dict(
                    grants=word,
                    words=books(bank, before, after),
                    clock=clock,
                    marks=marks,
                )
            )
        data[name] = dict(
            grants=prep, prep=books(prepared, snapshot(cold), before), probes=trials
        )
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    args = parser.parse_args()
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Reproduced all marked preparations and challenges with the ordinary service."
    )
