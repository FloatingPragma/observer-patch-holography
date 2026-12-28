"""Reacquire the complete working books for the two published four-unit witnesses."""

import argparse
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
THREE_SOURCE = HERE.parent / "three_source"
sys.path.insert(0, str(THREE_SOURCE))
from acquire import advance_reserved, cold_bank, read_exposure, readers, reserve, settle
from held import PLANS, predict, training


def read_trials():
    return json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))


def prepare_witness(seed):
    witness = json.loads((THREE_SOURCE / f"held-{seed}.json").read_text())["witness"]
    start = settle(cold_bank(seed), dict(enumerate(witness["phase"])))
    opening = reserve(start, [0] * 16)
    increments = []
    for _ in range(16):
        previous = int(opening.credit[0])
        advance_reserved(opening, [0])
        increments.append(int(opening.credit[0]) - previous)
    assert increments == witness["clockIncrements"]
    assert int(opening.credit[0]) == witness["afterProbeCredit"]
    return opening, witness


def working_books(opening, run):
    books = {}
    for site in np.flatnonzero(run.a.active):
        credit = int(opening.credit[site])
        debit = int(opening.debit[site])
        # The last paid side is recorded on this observer's opening prefix.
        old = opening.words(site) & 7
        last_paid = int(old[old < 3][-1])
        books[str(site)] = dict(
            credit=credit, debit=debit, lastPaid=last_paid,
            sent=opening.sent[site].tolist(), near=opening.near[site].tolist(),
            priority=opening.priority[site].tolist(),
            words=run.words(site)[credit + debit:].tobytes().hex(),
        )
    return books


def acquire():
    dictionary, single = training()
    trials = []
    for seed in (1879, 1901):
        opening, witness = prepare_witness(seed)
        increments = witness["clockIncrements"]
        forecasts = [predict(increments, plan, dictionary, single) for plan in PLANS]
        for index, plan in enumerate(PLANS):
            run = settle(opening, plan)
            assert run.settled
            counts, terminals = read_exposure(opening, run, *readers(run), keep=True)
            assert counts == forecasts[index] == witness["outcomes"][index]["counts"]
            assert terminals == witness["outcomes"][index]["books"]
            trials.append(dict(seed=seed, plan=list(plan), phase=witness["phase"],
                               clockIncrements=increments, outletCounts=counts,
                               sink=int(run.a.sink), books=working_books(opening, run)))
    return trials


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    trials = acquire()
    if args.record:
        encoded = json.dumps(trials, separators=(",", ":")).encode()
        (HERE / "records.json.gz").write_bytes(gzip.compress(encoded, mtime=0))
    assert trials == read_trials()
    for t in trials:
        print(t["seed"], t["plan"], t["outletCounts"],
              sum(len(bytes.fromhex(b["words"])) for b in t["books"].values()), "entries")
