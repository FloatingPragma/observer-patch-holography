"""Let four local reporters mark their next native paid transfers."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from read import CUT, MATERIAL, book, load  # noqa: E402

sys.path.insert(0, str(CUT))
from acquire import (  # noqa: E402
    Settlement,
    advance_reserved,
    grants,
    paid_words,
    prepare,
    reserve,
    settle,
)


# receiver: (own absolute entry, own credit, payer, positive report)
CUT_REPORTS = {
    312: (4076, 2037, 259, 1),
    444: (4098, 2048, 381, 2),
    724: (3874, 1936, 641, 4),
}
REPORTERS = (*CUT_REPORTS, 434)


def report(home, fresh, clear, peers, first_entry):
    """Inspect the enrolled observer's plain words, local clock and wiring."""
    base = int(clear.credit[home] + clear.debit[home])
    credit = int(clear.credit[home])
    if home in CUT_REPORTS:
        entry, tick, payer, code = CUT_REPORTS[home]
        k = entry - base
        assert k > 0
        if len(fresh) < k:
            return None
        assert fresh[k - 1] == 3 + peers.index(payer)
        assert credit + sum(w >= 3 for w in fresh[:k]) == tick
        return code, entry
    r381 = 3 + peers.index(381)
    anchors = [i for i, w in enumerate(fresh) if w == r381]
    size = 1 if first_entry else 2
    if len(anchors) < 2 or len(fresh) < anchors[1] + 1 + size:
        return None
    i = anchors[1]
    r371 = 3 + peers.index(371)
    if first_entry:
        return {r371: 8, 2: 16}[fresh[i + 1]], base + i + 2
    code = {(r371, 2): 8, (2, r371): 16}[tuple(fresh[i + 1 : i + 3])]
    return code, base + i + 3


def operate(clear, sites, missing, first_entry, *, wire_codes=None):
    """Read the local triggers and attach the selected codes to future payments."""
    starts = [26] * 11 + [144] * 10
    trial = reserve(clear, starts)
    advance_reserved(trial, starts, limit=0)
    pending = set(REPORTERS)
    armed = {}
    while pending:
        assert not trial.settled
        advance_reserved(trial, limit=1)
        for h in sorted(pending):
            offset = int(clear.debit[h] + clear.credit[h])
            fresh = [int(w) & 7 for w in trial.words(h)[offset:]]
            peers = sites[str(h)]["priority"]
            assert h != 434 or sites[str(h)]["near"][2] == 381
            seen = report(h, fresh, clear, peers, first_entry)
            if seen is None:
                continue
            code, trigger = seen
            armed[h] = dict(
                trigger=trigger,
                entry=offset + len(fresh),
                credit=int(trial.credit[h]),
                code=code,
            )
            if h != missing:
                trial.mask[h] |= code if wire_codes is None else wire_codes[h]
            pending.remove(h)
    advance_reserved(trial)
    assert trial.settled
    return paid_words(clear, trial), armed


def run(first_entry):
    raw = load(CUT / "nested_sources/books-202-1501.json.gz")
    science = load(MATERIAL / "paired-1501.json.gz")
    opening = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(opening, mask=np.zeros_like(opening.mask))).advance()
    output = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, raw["sourcePairs"], "location"))
        old = book(raw["modes"]["location"]["runs"][str(m)]["words"])
        assert book(paid_words(bank, clear)) == {
            h: bytes(w & 7 for w in row) for h, row in old.items()
        }
        old = book(science[str(m)]["11+10"])
        for missing in (None, *REPORTERS):
            words, armed = operate(clear, raw["sites"], missing, first_entry)
            now = book(words)
            assert old.keys() == now.keys()
            assert all(
                bytes(w & 7 for w in row) == bytes(w & 7 for w in old[h])
                for h, row in now.items()
            )
            key = f"{m}/{missing if missing is not None else 'on'}"
            output[key] = dict(words=words, armed=armed)
            print(key, flush=True)
    return output


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--first-entry", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    data = json.dumps(
        run(args.first_entry), separators=(",", ":"), sort_keys=True
    ).encode()
    dest = HERE / ("signals-first.json.gz" if args.first_entry else "signals.json.gz")
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(dest.read_bytes())
