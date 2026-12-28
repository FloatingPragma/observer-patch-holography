"""Run two simultaneous local request/reply instruments with ordinary paid service."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3]))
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

STARTS = {444: (4098, 2048, 381), 724: (3874, 1936, 641)}
ORIGINAL = [26] * 11 + [144] * 10
BATCHES = (ORIGINAL, [444, 724], [444, 724], [444, 724], ORIGINAL)
MODES = ("blank", "both", "omit444", "omit724", "neighbor")


def operate(clear, mode, batches):
    responders = (
        {444: 724, 724: 444}
        if mode != "neighbor"
        else {h: int(clear.near[h, 2]) for h in STARTS}
    )
    events = []
    stops = []
    pending = set()
    for j, h in enumerate(STARTS):
        if mode != "blank":
            pending.add((h, "ask", 1 << j))
            if mode != f"omit{responders[h]}":
                pending.add((h, "reply", 4 << j))
    running = clear
    for s, batch in enumerate(batches):
        running = reserve(running, batch)
        advance_reserved(running, batch, limit=0)
        while pending and not running.settled:
            watched = {h if kind == "ask" else responders[h] for h, kind, _ in pending}
            begin = {h: int(running.debit[h] + running.credit[h]) for h in watched}
            advance_reserved(running, limit=1)
            for item in tuple(sorted(pending)):
                caller, kind, bit = item
                h = caller if kind == "ask" else responders[caller]
                fresh = running.words(h)[begin[h] :]
                if not len(fresh):
                    continue
                trigger = None
                if kind == "ask":
                    entry, tick, payer = STARTS[h]
                    i = entry - begin[h] - 1
                    if 0 <= i < len(fresh):
                        assert int(fresh[i]) & 7 == 3 + list(running.priority[h]).index(
                            payer
                        )
                        trigger = entry
                else:
                    for i, word in enumerate(fresh):
                        op = int(word) & 7
                        if op < 3 or not (int(word) >> 3) & (bit >> 2):
                            continue
                        peer = int(running.priority[h, op - 3])
                        if mode == "neighbor" and peer != caller:
                            continue
                        trigger = begin[h] + i + 1
                        break
                if trigger is not None:
                    after = begin[h] + len(fresh)
                    running.mask[h] |= bit
                    events.append(
                        dict(
                            home=h,
                            caller=caller,
                            kind=kind,
                            bit=bit,
                            trigger=trigger,
                            armedAfter=int(after),
                            stage=s,
                        )
                    )
                    pending.remove(item)
        advance_reserved(running)
        assert running.settled
        stops.append(
            {
                h: [int(running.debit[h] + running.credit[h]), int(running.credit[h])]
                for h in set(STARTS) | set(responders.values())
            }
        )
    return dict(
        words=paid_words(clear, running),
        stops=stops,
        events=events,
        responders=responders,
    )


def run(one_grant):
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
        protocols = (
            [(f"only{h}/", (ORIGINAL, [h]), ("blank", "both")) for h in STARTS]
            if one_grant
            else [("", BATCHES, MODES)]
        )
        for label, batches, modes in protocols:
            for mode in modes:
                trial = operate(clear, mode, batches)
                words = book(trial["words"])
                if mode == "blank":
                    plain = words
                    for h, row in book(science[str(m)]["11+10"]).items():
                        assert bytes(w & 7 for w in row) == words[h][: len(row)]
                else:
                    assert plain.keys() == words.keys()
                    assert all(
                        bytes(w & 7 for w in row) == plain[h]
                        for h, row in words.items()
                    )
                out[f"{m}/{label}{mode}"] = trial
                print(m, label, mode, flush=True)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--one-grant", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(
        run(args.one_grant), separators=(",", ":"), sort_keys=True
    ).encode()
    p = HERE / ("signals-one.json.gz" if args.one_grant else "signals.json.gz")
    if args.record:
        p.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(p.read_bytes())
