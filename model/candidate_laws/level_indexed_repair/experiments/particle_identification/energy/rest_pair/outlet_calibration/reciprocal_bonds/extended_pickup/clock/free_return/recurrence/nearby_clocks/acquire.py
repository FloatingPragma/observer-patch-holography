"""Acquire the registered max-six source preparations using the gravity team's opening."""

from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GRAVITY = run_path(str(HERE / "read.py"))["GRAVITY"]
LAB = run_path(str(GRAVITY / "acquire.py"))
A, F = LAB["A"], LAB["F"]


def panel(quiet, prepared, reference, reverse, *, maximum=6):
    bank, pages = LAB["shot"](quiet, 5, 97, reverse=reverse)
    assert pages == prepared["source"]
    science = LAB["weak"](bank, prepared["trials"][F["WEAK"]], reverse)
    opening, first = LAB["shot"](science, 0, 1, reverse=reverse)
    assert opening.settled and first == reference
    sites = (5, 12, 25)
    cases, roster = {}, {}
    cuts = opening.credit + opening.debit
    for counts in product(range(maximum+1), repeat=3):
        if max(counts) != maximum:
            continue
        wallet = {u: n for u, n in zip(sites, counts, strict=True) if n}
        cleared, paid, admitted = LAB["spend"](opening, wallet, reverse)
        assert cleared.settled and not cleared.remaining
        admissions = [[u, int(cuts[u]), admitted[str(u)]] for u in wallet]
        assert all(n == wallet[u] for u, _, n in admissions)
        buyers = {}
        involved = set(paid)
        for buyer in (7, 52):
            origin = int(cleared.credit[buyer] + cleared.debit[buyer])
            flight, flight_pages = LAB["shot"](cleared, buyer, 1, reverse=reverse)
            assert flight.settled and not flight.remaining
            assert flight.funding_log[buyer, origin][-1] == 1
            buyers[str(buyer)] = dict(admission=[buyer, origin, 1], paid=flight_pages)
            involved.update(flight_pages)
        for u in map(int, involved):
            roster[str(u)] = [quiet.a.near[u].tolist(), quiet.a.priority[u].tolist()]
        cases[",".join(map(str, counts))] = dict(
            admissions=admissions, paid=paid, buyers=buyers
        )
    assert len(cases) == (maximum+1)**3 - maximum**3
    return dict(
        roster=roster,
        cases=cases,
        starting_pages={str(u): int(cuts[u]) for u in (*sites, 7, 52)},
    )


def acquire(maximum):
    data = F["calibration"]()[0]["panels"]["97"]
    reference = F["BASE"]["load_file"](F["HERE"] / "books.json.gz")["books"]["97"][
        "flights"
    ]["0"]
    mesh = A["prepare"](202, seed=1477)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    quiet = A["Settlement"](
        replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    ).advance()
    assert quiet.settled
    run = panel(quiet, data, reference, False, maximum=maximum)
    assert run == panel(quiet, data, reference, True, maximum=maximum)
    return run


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    run = acquire(6)
    assert len(run["cases"]) == 127
    raw = json.dumps(run, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "holdout.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "127 preparations and 254 separate launches reproduce in both service orders."
    )


if __name__ == "__main__":
    main()
