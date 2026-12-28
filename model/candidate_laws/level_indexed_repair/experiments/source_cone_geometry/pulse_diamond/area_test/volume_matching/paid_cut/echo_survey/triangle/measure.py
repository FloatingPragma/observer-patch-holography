"""Run each directed challenge independently with the identical three-home funding."""

import argparse
from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from read import CUT, MATERIAL, book, load  # noqa:E402

sys.path.insert(0, str(CUT))
from acquire import (  # noqa:E402
    Settlement,
    advance_reserved,
    grants,
    paid_words,
    prepare,
    reserve,
    settle,
)

CUTS = {312: (4076, 2037, 259), 444: (4098, 2048, 381), 724: (3874, 1936, 641)}
PROBE = [26] * 11 + [144] * 10
BATCHES = [PROBE] + [list(CUTS)] * 16


def operate(clear, caller, peer):
    trial = reserve(clear, [h for batch in BATCHES for h in batch])
    pending = {} if caller is None else {caller: 1, peer: 2}
    armed = {}
    cuts = []
    for s, batch in enumerate(BATCHES):
        advance_reserved(trial, batch, limit=0)
        while pending and not trial.settled:
            old = {h: int(trial.credit[h] + trial.debit[h]) for h in pending}
            advance_reserved(trial, limit=1)
            for h in tuple(pending):
                bit = pending[h]
                fresh = trial.words(h)[old[h] :]
                for i, w in enumerate(fresh):
                    e = old[h] + i + 1
                    op = int(w) & 7
                    if op < 3:
                        continue
                    if bit == 1:
                        ent, tick, source = CUTS[h]
                        if e != ent:
                            continue
                        assert int(trial.priority[h, op - 3]) == source
                        assert (
                            int(trial.credit[h])
                            - sum((int(a) & 7) >= 3 for a in fresh[i + 1 :])
                            == tick
                        )
                    elif not int(w) >> 3 & 1:
                        continue
                    trial.mask[h] |= bit
                    armed[bit] = dict(
                        home=h, trigger=e, after=old[h] + len(fresh), stage=s
                    )
                    del pending[h]
                    break
        advance_reserved(trial)
        assert trial.settled
        cuts.append(
            {
                h: [int(trial.credit[h] + trial.debit[h]), int(trial.credit[h])]
                for h in CUTS
            }
        )
    return dict(words=paid_words(clear, trial), armed=armed, stops=cuts)


def run():
    native = load(CUT / "nested_sources/books-202-1501.json.gz")
    science = load(MATERIAL / "paired-1501.json.gz")
    a = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    out = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, native["sourcePairs"], "location"))
        old = book(native["modes"]["location"]["runs"][str(m)]["words"])
        assert book(paid_words(bank, clear)) == {
            h: bytes(w & 7 for w in row) for h, row in old.items()
        }
        for h, k in [(None, None), *permutations(CUTS, 2)]:
            trial = operate(clear, h, k)
            words = book(trial["words"])
            if h is None:
                plain = words
                stops = trial["stops"]
                for u, row in book(science[str(m)]["11+10"]).items():
                    assert bytes(w & 7 for w in row) == plain[u][: len(row)]
            else:
                assert plain.keys() == words.keys() and stops == trial["stops"]
                assert all(
                    bytes(w & 7 for w in row) == plain[u] for u, row in words.items()
                )
            key = f"{m}/{h}/{k}" if h else f"{m}/blank"
            out[key] = trial
            print(key, flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "signals.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(p.read_bytes())
