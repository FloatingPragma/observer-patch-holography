"""Admission of one extra unit on 564's own paid-mark intake."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire_cut import (CUT, CUT_REPORTS, REPORTERS, Settlement, advance_reserved, book,  # noqa: E402
                         grants, load, paid_words, prepare, reserve, settle)

HOME = 564
LIGHT = [26] * 11 + [144] * 10


def trial(clear, when, powered, witness, mute=False):
    lighting = [] if when == "clear" else LIGHT
    bank = reserve(clear, [*lighting, HOME])
    admit = None
    if lighting:
        advance_reserved(bank, lighting, limit=0)
    first = {}
    pending = set(REPORTERS) if lighting else set()
    offsets = {h: int(clear.credit[h] + clear.debit[h]) for h in (*REPORTERS, HOME)}
    at_home = offsets[HOME]
    credit = int(clear.credit[HOME])
    marked_at = None
    while True:
        row = bank.words(HOME)
        for i in range(at_home, len(row)):
            w = int(row[i])
            if w & 7 >= 3:
                credit += 1
                for b in (1, 2, 4):
                    if w >> 3 & b:
                        first.setdefault(b, [i + 1, credit])
                if len(first) == 3 and marked_at is None:
                    marked_at = [i + 1, credit]
        at_home = len(row)
        assert credit == bank.credit[HOME]
        reached = when == "clear" or (when == "credit" and credit >= 1989) or (
            when == "marked" and marked_at is not None)
        if reached and admit is None:
            admit = [at_home, credit]
            if powered:
                advance_reserved(bank, [HOME], limit=0)
                assert bank.funding_log[HOME, at_home][-1] == 1
        if bank.settled:
            break
        if (admit is not None or when == "clear") and not pending:
            advance_reserved(bank)
            continue
        advance_reserved(bank, limit=1)
        for h in tuple(pending):
            local = bank.words(h)
            base = offsets[h]
            if h in CUT_REPORTS:
                target, tick, _, bit = CUT_REPORTS[h]
                if len(local) < target:
                    continue
                word = int(local[target - 1]) & 7
                ticket = witness[h]
                if word >= 3:
                    sender = int(bank.priority[h, word - 3])
                    ordinal = int(np.count_nonzero((local[:target] & 7) == word))
                    c = int(np.count_nonzero((local[:target] & 7) >= 3))
                    if sender == ticket[0] and ordinal == ticket[2] and c == tick:
                        bank.mask[h] |= bit
            else:
                incoming = 3 + list(bank.priority[h]).index(381)
                words = local[base:] & 7
                hits = np.flatnonzero(words == incoming)
                if len(hits) < 2 or len(words) <= hits[1] + 1:
                    continue
                op = words[hits[1] + 1]
                if not mute:
                    bank.mask[h] |= {3 + list(bank.priority[h]).index(371): 8, 2: 16}.get(op, 0)
            pending.remove(h)
    return dict(words=paid_words(clear, bank), opportunity=admit, firstMarks=first)


def run():
    old = load(CUT / "nested_sources/books-202-1501.json.gz")
    reference = load(HERE.parent / "signals-first.json.gz")
    cuts = json.loads((HERE.parent.parent / "records.json").read_text())["10-11"][
        "commonSpatialCuts"]["witnesses"]["balanced"]
    witness = {dates[1][0]: t for dates, t in zip(cuts["cutDates"], cuts["cut"], strict=True)}
    a = prepare(202, seed=1501, stock=4, reverse_priority=True)
    cold = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
    out = dict(sources={}, trials={}, muted={})
    for setting in ("none", "10", "11"):
        donors = grants(10 if setting == "none" else int(setting), old["sourcePairs"], "location")
        if setting == "none":
            donors = donors[1:]
        source = settle(cold, donors)
        paid = paid_words(cold, source)
        out["sources"][setting] = paid
        if setting != "none":
            original = book(old["modes"]["location"]["runs"][setting]["words"])
            assert book(paid) == {h: bytes(w & 7 for w in row) for h, row in original.items()}
        for when in (("marked", "credit", "clear") if setting == "none" else ("marked",)):
            for enabled in (False, True):
                res = trial(source, when, enabled, witness)
                if setting != "none" and not enabled:
                    assert res["words"] == reference[f"{setting}/on"]["words"]
                out["trials"][f"{setting}/{when}/{int(enabled)}"] = res
                print(setting, when, enabled, res["opportunity"], flush=True)
        if setting != "none":
            out["muted"][setting] = trial(source, "marked", True, witness, mute=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
