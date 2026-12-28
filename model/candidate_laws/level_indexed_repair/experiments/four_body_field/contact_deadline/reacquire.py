"""Reacquire four native switch windows from the original two whole-sphere preparations."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
from read import FIELD, BIT, WORD_BIT, CASES, prediction, digest

LAW = HERE.parents[2]
THREE = LAW / "experiments/three_source"
sys.path[:0] = [str(FIELD), str(THREE), str(LAW)]
from engine import Settlement, prepare
from continuation import reserve, advance_reserved
from acquire import settle
from books import working_books


def same_mechanics(original, test):
    for k in (
        "stock",
        "hand",
        "sent",
        "credit",
        "debit",
        "near",
        "priority",
        "progress",
    ):
        assert np.array_equal(getattr(original, k), getattr(test, k)), k
    assert np.array_equal(original.mask & 15, test.mask & 15)


def same_prefix(original, test):
    same_mechanics(original, test)
    for u in np.flatnonzero(original.a.active):
        assert np.array_equal(original.words(u) & 127, test.words(u))
    assert not np.any(test.mask & BIT)


def preparation(seed):
    ordinary = Settlement(prepare(0, stock=4, seed=seed)).advance()
    blank = Settlement(prepare(0, stock=4, seed=seed, mute_fifth=True)).advance()
    cold = json.loads(gzip.decompress((THREE / f"census-{seed}.json.gz").read_bytes()))[
        "cold"
    ]
    assert ordinary.fingerprint() == cold
    same_prefix(ordinary, blank)
    w = json.loads((THREE / f"held-{seed}.json").read_bytes())["witness"]
    grants = dict(enumerate(w["phase"]))
    ordinary = settle(ordinary, grants)
    blank = settle(blank, grants)
    same_prefix(ordinary, blank)
    ordinary = reserve(ordinary, [0] * 16)
    blank = reserve(blank, [0] * 16)
    for tick in w["clockIncrements"]:
        prior = int(ordinary.credit[0])
        advance_reserved(ordinary, [0])
        advance_reserved(blank, [0])
        assert int(ordinary.credit[0]) - prior == tick
        same_prefix(ordinary, blank)
    assert int(blank.credit[0]) == w["afterProbeCredit"]
    return ordinary, blank


def probe(base, source, dst, armed):
    tracer = reserve(base, [1] * 3)
    advance_reserved(tracer, [1] * 3, limit=0)
    fired = None
    live_first = None
    while not tracer.settled:
        before = int(tracer.credit[dst] + tracer.debit[dst])
        date = int(tracer.credit[dst])
        advance_reserved(tracer, limit=1)
        if live_first is None:
            for entry, w in enumerate(tracer.words(dst)[before:], before + 1):
                if int(w) & 7 >= 3:
                    date += 1
                    if int(w) & WORD_BIT:
                        live_first = (entry, date)
                        break
        u, entry = source
        at = int(tracer.credit[u] + tracer.debit[u])
        if fired is None and at >= entry:
            assert int(tracer.words(u)[entry - 1]) & 7 >= 3
            assert all(int(w) & 7 >= 3 for w in tracer.words(u)[entry:at])
            assert not int(tracer.mask[u]) & BIT
            if armed:
                tracer.mask[u] |= BIT
            fired = dict(
                selectedEntry=entry,
                callbackAfterEntry=at,
                callbackCredit=int(tracer.credit[u]),
            )
    assert fired is not None and np.all(tracer.stock[tracer.a.active] == 1)
    return tracer, live_first, fired


def collect(arm):
    seed = arm["seed"]
    src, _, dst, _ = CASES[seed]
    info, _ = prediction(arm)
    ordinary, blank = preparation(seed)
    original = settle(ordinary, [1, 1, 1])
    assert working_books(ordinary, original) == arm["books"]
    entries = {}
    for active, name in [(False, "withheld"), (True, "armed")]:
        result, live, fire = probe(blank, info["start"], dst, active)
        same_mechanics(original, result)
        full = working_books(blank, result)
        assert all(
            {k: v for k, v in row.items() if k != "words"}
            == {k: v for k, v in arm["books"][h].items() if k != "words"}
            for h, row in full.items()
        )
        entries[name] = dict(
            activation=fire,
            liveFirst=live,
            paidWords={h: r["words"] for h, r in full.items()},
            sourceRecord=list(result.journal(src))[info["start"][1]],
            destinationJournal=list(result.journal(dst)),
        )
    return dict(seed=seed, sourceBooksSHA256=digest(arm["books"]), arms=entries)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    opts = cli.parse_args()
    path = HERE / "books.json.gz"
    source = json.loads(
        gzip.decompress((FIELD / "triple-records.json.gz").read_bytes())
    )
    data = [collect(arm) for arm in source]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if opts.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    for record in data:
        print(
            record["seed"],
            [(k, a["activation"], a["liveFirst"]) for k, a in record["arms"].items()],
        )
