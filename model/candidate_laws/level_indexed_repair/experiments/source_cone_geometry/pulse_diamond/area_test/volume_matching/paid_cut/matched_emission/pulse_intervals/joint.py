"""Put the reference and test trains, or the test train and positive source reports, in one notebook."""

import argparse
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from read import CUT, after_source, book, incidence, load  # noqa: E402


def acquire(
    src, donors_by_setting=None, modes=("joint", "reverse", "source"), save_source=False
):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[1]))
    from acquire_cut import report

    sys.path.insert(0, str(HERE.parent))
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
    cold = Settlement(replace(init, mask=np.zeros_like(init.mask))).advance()
    lib = ticket_meter()
    starts = [26] * 11 + [144] * 10
    results = {}
    if donors_by_setting is None:
        donors_by_setting = {
            m: grants(m, src["sourcePairs"], "location") for m in (10, 11)
        }
    for m, donors in donors_by_setting.items():
        clear = settle(cold, donors)
        if save_source:
            results[f"{m}/clearing"] = paid_words(cold, clear)
        base = int(clear.debit[434] + clear.credit[434])
        for mode in modes:
            trial = reserve(clear, starts)
            advance_reserved(trial, starts, limit=0)
            reporting = mode == "source"
            if reporting:
                lib.select_ticket(1, 688)
                lib.select_train(2, 0)
                lib.second_train(-1, 0, 0)
            else:
                lib.select_ticket(0, 688)
                lib.select_train(3, int(mode == "reverse"))
                lib.second_train(1, 688, 2)
            v = View(*(getattr(trial, k).ctypes.data for k in FIELDS))

            def advance(limit):
                assert (
                    lib.advance(
                        ctypes.byref(v),
                        trial.a.sink,
                        trial.a.bea,
                        trial.front.shape[1],
                        0,
                        limit,
                    )
                    == 0
                )

            if reporting:
                while not trial.settled:
                    advance(1)
                    fresh = [int(w) & 7 for w in trial.words(434)[base:]]
                    reading = report(
                        434, fresh, clear, src["sites"]["434"]["priority"], True
                    )
                    if reading is not None:
                        code, entry = reading
                        assert entry == 4133
                        trial.mask[434] |= code
                        break
                else:
                    raise ValueError("434 missed its enrolled local event")
            advance(-1)
            assert trial.settled
            results[f"{m}/{mode}"] = paid_words(clear, trial)
    return results


def check(books, src):
    individual = load(HERE / "trains.json.gz")
    reports = load(HERE.parents[1] / "signals-first.json.gz")
    sites = {int(h): v for h, v in src["sites"].items()}
    for m in (10, 11):
        reference = book(individual[f"{m}/0/0"])
        probe = book(individual[f"{m}/1/0"])
        positive = book(reports[f"{m}/on"]["words"])
        state = after_source(
            sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
        )
        for mode in ("joint", "reverse", "source"):
            rev = int(mode == "reverse")
            ref = book(individual[f"{m}/0/{rev}"])
            test = book(individual[f"{m}/1/{rev}"])
            joint = book(books[f"{m}/{mode}"])
            assert joint.keys() == reference.keys() == probe.keys() == positive.keys()
            for h, row in joint.items():
                expected = bytes(
                    (r & 7) | ((t >> 3) << 3) | (s & (24 << 3))
                    if mode == "source"
                    else r | ((t >> 3) << 6)
                    for r, t, s in zip(ref[h], test[h], positive[h], strict=True)
                )
                assert row == expected
            rec, *_ = incidence(state, joint)
            obs = [r for r in rec if r[0] == 564 and r[3] >= 3]

            def first(bit):
                return next(r for r in obs if r[5] & bit)

            if mode == "source":
                own = next(r for r in rec if r[:2] == (434, 4133))
                assert own[4] == {10: (371, 2, 688), 11: (434, 2, 690)}[m]
                code = 8 if m == 10 else 16
                assert not any(r[5] & (24 ^ code) for r in obs)
                print(
                    m,
                    mode,
                    [(r[1], r[2], r[4]) for r in (first(1), first(2), first(code))],
                )
                assert first(2)[2] - first(1)[2] == {10: 3, 11: 4}[m]
                continue
            ref_bits = [4, 2, 1] if rev else [1, 2, 4]
            science_bits = [16, 8] if rev else [8, 16]
            ref_dates = [first(b)[2] for b in ref_bits]
            starts, ends = (first(b) for b in science_bits)
            assert ref_dates == [1983, 1986, 1989]
            assert starts[2:3] + starts[4][:1] == (1985, 643)
            assert (ends[2], ends[4][0]) == {10: (1988, 643), 11: (1989, 493)}[m]
            assert (ends == first(ref_bits[-1])) == (m == 11)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("verification requires assertions")
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    path = HERE / "joint.json.gz"
    books = acquire(src) if args.record or args.native else load(path)
    check(books, src)
    wire = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        path.write_bytes(gzip.compress(wire, mtime=0))
    assert wire == gzip.decompress(path.read_bytes())
