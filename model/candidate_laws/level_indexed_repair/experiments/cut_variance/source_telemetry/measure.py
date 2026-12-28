"""Operate two local balance reporters that arm on a paid question."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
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

MASKS = (0, 4, 8, 12)
REPORTERS = (4, 6)
Q = 1


def run_trial(source, mode):
    grants0 = [0] * 32
    run = reserve(source, grants0)
    local_version = int(run.credit[0] + run.debit[0])
    advance_reserved(run, grants0, limit=0)
    assert run.funding_log[(0, local_version)][-1] == 32
    if mode != "muteQuestion":
        run.mask[0] |= Q
    pending = set(REPORTERS)
    log = {}
    while pending and not run.settled:
        advance_reserved(run, limit=1)
        for h in tuple(pending):
            # Read the home book from its first event, across the externally
            # prepared source. No source clearing checkpoint enters this code.
            words = run.words(h)
            hits = np.flatnonzero(((words & 7) >= 3) & ((words >> 3) & Q != 0))
            if len(hits) == 0:
                continue
            first = int(hits[0])
            prior = words[:first] & 7
            issues = int(np.count_nonzero(prior < 3))
            receipts = first - issues
            answer = issues - receipts - 3
            assert answer in (0, 1)
            assert np.all((words[first + 1 :] & 7) >= 3)
            code = 1 - answer if mode == "swap" else answer
            symbol = (2 if h == 4 else 8) << code
            if mode != f"mute{h}":
                run.mask[h] |= symbol
            log[h] = dict(
                firstQuestionEntry=first + 1,
                firstQuestionCredit=receipts + 1,
                priorIssues=issues,
                priorReceipts=receipts,
                answer=answer,
                armedAfterEntry=len(words),
                armedAtCredit=int(run.credit[h]),
            )
            pending.remove(h)
    if not run.settled:
        advance_reserved(run)
    assert run.settled
    return {"reports": log, "words": paid_words(source, run)}


def run(seed):
    folder = CUT / "nested_sources" if seed == 1501 else CUT
    archive = json.loads(
        gzip.decompress((folder / f"books-202-{seed}.json.gz").read_bytes())
    )
    a = prepare(202, seed=seed, stock=4, reverse_priority=True)
    bank = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    assert (bank.stock[bank.a.active] == 1).all()
    out = {}
    for m in MASKS:
        source = settle(bank, grants(m, archive["sourcePairs"], "location"))
        current = paid_words(bank, source)
        old = archive["modes"]["location"]["runs"][str(m)]["words"]
        assert current.keys() == old.keys() and all(
            bytes.fromhex(row) == bytes(w & 7 for w in bytes.fromhex(old[h]))
            for h, row in current.items()
        )
        modes = ["on"]
        if seed == 1501:
            modes += ["muteQuestion", "swap"]
            if m == 4:
                modes += ["mute4", "mute6"]
        for mode in modes:
            out[f"{m}/{mode}"] = run_trial(source, mode)
        print(
            seed,
            m,
            "on reports",
            {h: r["answer"] for h, r in out[f"{m}/on"]["reports"].items()},
            flush=True,
        )
    return {
        "coldBooks": {h: bank.words(h).tobytes().hex() for h in REPORTERS},
        "trials": out,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    raw = json.dumps(
        {s: run(s) for s in (1501, 1499, 1500)}, sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "native.json.gz"
    if opt.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(dest.read_bytes()) == raw
