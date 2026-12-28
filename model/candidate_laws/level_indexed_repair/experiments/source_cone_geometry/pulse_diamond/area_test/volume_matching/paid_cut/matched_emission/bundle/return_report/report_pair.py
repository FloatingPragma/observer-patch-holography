"""Read the source answer and 444's detection together at the ninth pulse."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PAID = HERE.parents[2]
sys.path.insert(0, str(PAID.parents[2]))
from read import CUT, after_source, book, incidence, load  # noqa: E402

MODES = ("both", "reverse", "mute-source", "mute-receiver", "no-emission")
TARGET = (434, 1, 689)
DETECTOR = (381, 1, 683)
PULSE = (45, 0, 646)
BACK = (66, 2, 656)


def acquire(src):
    import ctypes
    from dataclasses import replace
    import numpy as np

    sys.path.insert(0, str(PAID))
    from acquire_cut import report

    sys.path.insert(0, str(HERE.parents[1]))
    from measure import (
        FIELDS,
        Settlement,
        View,
        advance_reserved,
        grants,
        paid_words,
        prepare,
        reserve,
        settle,
        ticket_meter,
    )

    init = prepare(202, seed=1501, stock=4, reverse_priority=True)
    bank = Settlement(replace(init, mask=np.zeros_like(init.mask))).advance()
    lib = ticket_meter()
    starts = [26] * 11 + [144] * 10
    output = {}
    for m in (10, 11):
        clear = settle(bank, grants(m, src["sourcePairs"], "location"))
        offset = int(clear.credit[434] + clear.debit[434])
        for mode in MODES:
            trial = reserve(clear, starts)
            advance_reserved(trial, starts, limit=0)
            lib.select_ticket(-1 if mode == "no-emission" else TARGET[1], TARGET[2])
            view = View(*(getattr(trial, k).ctypes.data for k in FIELDS))

            def advance(limit):
                assert (
                    lib.advance(
                        ctypes.byref(view),
                        trial.a.sink,
                        trial.a.bea,
                        trial.front.shape[1],
                        0,
                        limit,
                    )
                    == 0
                )

            active = {434, 444}
            while active:
                assert not trial.settled
                advance(1)
                if 434 in active and len(trial.words(434)) >= 4133:
                    words = [int(w) & 7 for w in trial.words(434)[offset:]]
                    value, at = report(
                        434, words, clear, src["sites"]["434"]["priority"], True
                    )
                    assert at == 4133
                    if mode != "mute-source":
                        trial.mask[434] |= value
                    active.remove(434)
                if 444 in active and len(trial.words(444)) >= 4098:
                    w = int(trial.words(444)[4097])
                    assert (w & 7) >= 3 and src["sites"]["444"]["priority"][
                        (w & 7) - 3
                    ] == 381
                    hit = bool((w >> 3) & 1)
                    if mode != "mute-receiver":
                        trial.mask[444] |= 2 if hit != (mode == "reverse") else 4
                    active.remove(444)
            advance(-1)
            assert trial.settled
            output[f"{m}/{mode}"] = paid_words(clear, trial)
        print(m, "five report trials", flush=True)
    return output


def verify(src, results):
    sites = {int(h): s for h, s in src["sites"].items()}
    archived = load(PAID / "signals-first.json.gz")
    singles = load(HERE.parents[1] / "signals.json.gz")
    out = {}
    for m in (10, 11):
        state = after_source(
            sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
        )
        previous = book(archived[f"{m}/on"]["words"])
        beam = book(singles[f"{m}/1/689"])
        for mode in MODES:
            words = book(results[f"{m}/{mode}"])
            assert words.keys() == previous.keys() == beam.keys()
            rec, _, _, sent, got, _, _ = incidence(state, words)
            assert sorted(t for t in sent if t[:2] == (45, 0))[8] == PULSE
            detector = rec[got[DETECTOR]]
            assert detector[:3] == (444, 4098, 2048)
            hit = bool(detector[5] & 1)
            assert hit == (m == 10 and mode != "no-emission")
            response = 2 if hit != (mode == "reverse") else 4
            if mode == "mute-receiver":
                response = 0
            source = next(r for r in rec if r[:2] == (434, 4133))
            assert source[4] == {10: (371, 2, 688), 11: (434, 2, 690)}[m]
            code = 0 if mode == "mute-source" else {10: 8, 11: 16}[m]
            # Independent single-signal and three-reporter histories predict every
            # combined label. No assignment can depend on a downstream answer.
            for h, row in words.items():
                assert len(row) == len(previous[h]) == len(beam[h])
                for w, old, pulse in zip(row, previous[h], beam[h], strict=True):
                    bits = old >> 3
                    expected = (bits & code) | (response if bits & 2 else 0)
                    if mode != "no-emission":
                        expected |= pulse >> 3
                    assert (w & 7) == (old & 7) == (pulse & 7) and (w >> 3) == expected
            assert (
                rec[sent[PULSE]][5]
                == rec[got[PULSE]][5]
                == (code | response | int(mode != "no-emission"))
            )
            # Only local receipts can supply these two answers to 45.
            incoming = [
                r
                for r in rec
                if r[0] == 45 and r[1] < rec[sent[PULSE]][1] and r[3] >= 3
            ]
            first = {}
            for label, flag in (("source", code), ("detector", response)):
                matches = [
                    r for r in incoming if r[5] & (24 if label == "source" else 6)
                ]
                assert bool(matches) == bool(flag)
                if flag:
                    assert all(r[5] & flag for r in matches)
                    first[label] = matches[0]
            assert rec[sent[BACK]][:3] == (66, 3933, 1965)
            assert rec[got[BACK]][:3] == (45, 3870, 1934)
            assert rec[sent[PULSE]][:3] == (45, 3873, 1935)
            assert rec[got[PULSE]][:3] == (66, 3934, 1966)
            assert first and all(row == rec[got[BACK]] for row in first.values())
            assert rec[sent[BACK]][5] == rec[sent[PULSE]][5]
            out[f"{m}/{mode}"] = dict(
                firstReceivedAt45=first,
                emission=rec[sent[TARGET]],
                detector=detector,
                source=source,
                at45=rec[sent[PULSE]],
                at66=rec[got[PULSE]],
            )
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--native", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        ap.error("enable assertions")
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    path = HERE / "books.json.gz"
    cases = acquire(src) if opts.record or opts.native else load(path)
    result = verify(src, cases)
    report = HERE / "readings.json"
    if opts.record:
        path.write_bytes(
            gzip.compress(
                json.dumps(cases, separators=(",", ":"), sort_keys=True).encode(),
                mtime=0,
            )
        )
        report.write_text(json.dumps(result, sort_keys=True, indent=2) + "\n")
    assert load(path) == cases
    assert json.loads(report.read_bytes()) == json.loads(json.dumps(result))
