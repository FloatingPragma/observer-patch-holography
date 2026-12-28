"""Acquire the complete binary aperture on each of five common turn guides."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from design import FACES, design, prepare
from continuation import advance_reserved, reserve
from engine import Settlement


def acquire():
    layout = design()
    base = prepare(layout["level"], stock=1)
    w, clock = layout["detector"], layout["clock"]
    tree = layout["tree"]
    axes = [{v} | {j for f in FACES if v in f for j in f} for v in range(12)]
    apertures = {str(i): row for i, row in enumerate(axes)} | {
        "all": set(range(12)),
        "none": set(),
    }
    cases, roster = {}, {}
    witness_journals = {}
    for power, routes in enumerate(layout["guides"]):
        ready = base.hand.copy()
        directions = dict(tree) | {clock: w}
        for route in routes:
            for u, v in zip(route, route[1:]):
                assert directions.setdefault(u, v) == v
        for u, v in directions.items():
            ready[u] = base.near[u].tolist().index(v)
        for setting, opened in apertures.items():
            stock = base.stock.copy()
            stock[w] = 0
            for j, site in enumerate(layout["gates"]):
                stock[site] = int(j in opened)
            mesh = replace(base, hand=ready, stock=stock, mask=np.zeros_like(base.mask))
            for v in [*range(12), *([-1] if setting == "all" else [])]:
                source = [] if v == -1 else [layout["sources"][v]]
                initial = Settlement(mesh).advance()
                trial = reserve(initial, [*source, clock])
                advance_reserved(trial, source)
                assert (
                    trial.settled
                    and trial.credit[w] <= 1
                    and not (trial.debit[clock] or trial.credit[clock])
                )
                before = int(trial.credit.sum())
                advance_reserved(trial, [clock], limit=0)
                while not trial.debit[clock]:
                    trial.advance(limit=1)
                assert trial.credit.sum() == before + 1 and not trial.stock[mesh.sink]
                outcome = int(trial.credit[w])
                full = list(trial.journal(w))
                assert witness_journals.setdefault(outcome, full) == full
                pages = {}
                for h in map(int, np.flatnonzero(trial.credit + trial.debit)):
                    pages[h] = trial.words(h).tobytes().hex()
                    roster[h] = [base.near[h].tolist(), base.priority[h].tolist()]
                cases[f"{power}/{v}/{setting}"] = pages
    return dict(design=layout, rosters=roster, books=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("All complete-sphere turn apertures and controls reproduced.")
