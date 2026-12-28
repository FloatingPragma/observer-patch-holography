"""Have 564 answer 724's cut question during the original twenty-one-grant probe."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_cut import (  # noqa: E402
    CUT,
    MATERIAL,
    Settlement,
    advance_reserved,
    book,
    grants,
    load,
    paid_words,
    prepare,
    report,
    reserve,
    settle,
)


def exposure(source, sites, enabled):
    budget = [26] * 11 + [144] * 10
    trial = reserve(source, budget)
    advance_reserved(trial, budget, limit=0)
    start = source.debit + source.credit
    armed = set()
    while len(armed) < 2 and not trial.settled:
        advance_reserved(trial, limit=1)
        for home in (724, 564):
            if home in armed:
                continue
            fresh = trial.words(home)[start[home] :]
            if home == 724:
                seen = report(
                    home,
                    [int(w) & 7 for w in fresh],
                    source,
                    sites[str(home)]["priority"],
                    True,
                )
                if seen is None:
                    continue
                stop = seen[1] - start[home]
                mask = 1
            else:
                hits = np.flatnonzero(((fresh & 7) >= 3) & ((fresh >> 3) & 1 != 0))
                if not len(hits):
                    continue
                stop = hits[0] + 1
                mask = 2 if enabled else 0
            assert all(w & 7 >= 3 for w in fresh[stop:])
            trial.mask[home] |= mask
            armed.add(home)
    assert armed == {724, 564}
    advance_reserved(trial)
    assert trial.settled
    return paid_words(source, trial)


def stripped(words):
    return {h: bytes(w & 7 for w in line) for h, line in words.items()}


def run():
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    original = load(MATERIAL / "paired-1501.json.gz")
    opening = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    out = {}
    for setting in (10, 11):
        source = settle(bank, grants(setting, raw["sourcePairs"], "location"))
        old = book(raw["modes"]["location"]["runs"][str(setting)]["words"])
        assert book(paid_words(bank, source)) == stripped(old)
        expected = stripped(book(original[str(setting)]["11+10"]))
        for enabled in (True, False):
            words = exposure(source, raw["sites"], enabled)
            assert stripped(book(words)) == expected
            out[f"{setting}/{'on' if enabled else 'mute'}"] = words
    return out


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    payload = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "echoes.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload
