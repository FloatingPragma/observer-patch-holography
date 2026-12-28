"""Replay each detector, preserving real local journals and both ends of every ticket."""

import argparse
import gzip
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from itertools import permutations, product
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path[:0] = [str(LAW), str(LAW / "observer_trials")]
from engine import Settlement, prepare
from continuation import advance_reserved, reserve
from tickets import follow

# Preserve physical addresses while assigning both named clocks to the native observer slots.
spec = spec_from_file_location(
    "clock_placement", LAW / "experiments/carried_reference/acquire.py"
)
clock_placement = module_from_spec(spec)
spec.loader.exec_module(clock_placement)
from reacquire import snapshot

DONORS = (15, 16, 26, 27)
REPORTERS = (5, 11, 13, 27, 29, 35)
RECEIVER = 8
LAUNCH = 21


def canon(value):
    return json.dumps(value, separators=(",", ":"), sort_keys=True).encode()


def digest(value):
    return sha256(canon(value)).hexdigest()


def schedules():
    unique = set()
    for order in permutations(DONORS):
        for delimiters in product((False, True), repeat=3):
            batches = [[order[0]]]
            for u, new in zip(order[1:], delimiters, strict=True):
                if new:
                    batches.append([])
                batches[-1].append(u)
            unique.add(tuple(tuple(sorted(b)) for b in batches))
    return sorted(unique, key=lambda item: (-len(item), item))


def mechanics(bank, perm):
    return [
        array[perm].tolist()
        for array in (
            bank.stock,
            bank.hand,
            bank.mask,
            bank.credit,
            bank.debit,
            bank.sent,
        )
    ]


def local(bank, name):
    return list(bank.journal(name))


def run():
    menus = schedules()
    assert len(menus) == 75 and sum(len(m) == 4 for m in menus) == 24
    base = prepare(0, placement=1, seed=1559, stock=4)
    record = dict(
        menus=menus,
        launch=LAUNCH,
        receiver=RECEIVER,
        reporters=REPORTERS,
        books={},
        observations={},
        priorJournals={},
    )
    reference_books = None
    reference_mechanics = None
    working_reporters = [int(r) for r in np.flatnonzero(base.active) if r % 2]
    assert len(working_reporters) == 19
    for reporter in working_reporters:
        # These four menus are the pooled-notebook counterexample. Test it
        # for every working odd reporter, including the thirteen unused in the search.
        selected = range(len(menus)) if reporter in REPORTERS else (0, 1, 30, 31)
        mesh, perm = clock_placement.placement(base, RECEIVER, reporter)
        cold = Settlement(mesh).advance()
        rows = []
        for index in selected:
            menu = menus[index]
            bank = reserve(cold, perm[list((*DONORS, LAUNCH))])
            for batch in menu:
                advance_reserved(bank, perm[list(batch)])
                assert bank.settled and np.all(bank.stock[mesh.active] == 1)
            config = mechanics(bank, perm)
            if reference_mechanics is None:
                reference_mechanics = config
            assert config == reference_mechanics
            before = snapshot(bank)
            prior = local(bank, 0)
            last = next(event for event in reversed(prior) if event["kind"] == "credit")
            history = digest(prior)
            record["priorJournals"].setdefault(history, prior)
            # Withheld grant: the bank is cleared, no new entry or report is possible.
            advance_reserved(bank)
            assert bank.settled and local(bank, 0) == prior
            advance_reserved(bank, [int(perm[LAUNCH])])
            originals = clock_placement.physical_books(bank, perm, before)
            if reference_books is None:
                reference_books = originals
            assert originals == reference_books
            tracer = follow(dict(local=originals, grants=[LAUNCH]), base.sink, LAUNCH)
            assert tracer["end"] == "collection"
            window = local(bank, 0)[len(prior) :]
            first = next(event for event in window if event["kind"] == "credit")
            arrivals = [
                t["receipt"]
                for t in tracer["route"]
                if t["receipt"] and t["receipt"]["site"] == RECEIVER
            ]
            assert (first["version"], first["clock"]["credit"]) == (
                arrivals[0]["version"],
                arrivals[0]["credit"],
            )
            assert first["contact"][1:] == list(arrivals[0]["ticket"])[1:]
            payer = arrivals[0]["ticket"][0]
            assert first["peer"] == base.address(payer)
            rows.append(
                dict(
                    menu=index,
                    prior=history,
                    priorLatest=last["latestForeignCredit"],
                    first=first,
                    payment=list(arrivals[0]["ticket"]),
                )
            )
        record["observations"][reporter] = rows
    record["books"] = reference_books
    record["mechanicsSHA256"] = digest(reference_mechanics)
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = canon(run())
    path = HERE / "records.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
    print(f"502 native readings verified, source SHA-256 {sha256(raw).hexdigest()}")
