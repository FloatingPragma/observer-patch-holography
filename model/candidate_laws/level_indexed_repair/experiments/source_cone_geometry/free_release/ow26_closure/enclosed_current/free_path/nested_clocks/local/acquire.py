"""Run isolated and simultaneous one-way and reciprocal timing marks."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
A = LAB["A"]
READ = run_path(str(HERE.parent / "read.py"))
SWITCHES = {10: {1: 1}, 3: {1: 2, 3: 4}, 23: {1: 8, 3: 16}}


def flight(start, site, enabled, reverse):
    grants = {site: 1}
    after = A["reserve"](start, grants)
    assert not after.mask.any()
    A["advance_reserved"](after, grants, limit=0)
    seen = dict.fromkeys(SWITCHES, 0)
    while not after.settled:
        A["advance_reserved"](after, limit=1, reverse=reverse)
        for u, rules in SWITCHES.items():
            n = int(after.credit[u]-start.credit[u])
            if n == seen[u]:
                continue
            assert n == seen[u]+1 and int(after.words(u)[-1]) % 8 >= 3
            after.mask[u] |= rules.get(n, 0) & enabled
            seen[u] = n
    active = np.flatnonzero((after.debit != start.debit) | (after.credit != start.credit))
    return {str(u): after.words(u)[len(start.words(u)):].tobytes().hex() for u in map(int, active)}


def collect():
    mesh = A["prepare"](202, seed=2026)
    stock = np.zeros_like(mesh.stock)
    stock[list(A["layers"](mesh))] = 1
    bank = A["Settlement"](LAB["replace"](mesh, stock=stock, mask=np.zeros_like(mesh.mask))).advance()
    _, roster, _, prefix = LAB["P"]["inputs"]()
    load = LAB["LAB"]["load"]
    blank = load(HERE.parent / "flights.json.gz")
    original, records = {}, {}
    for reverse in (False, True):
        start, source = LAB["LAB"]["shot"](bank, 3, 96, reverse=reverse)
        assert source == prefix
        for key, pages in blank.items():
            u = int(key)
            if READ["eligible"](READ["local"](pages, roster)):
                twin, check = LAB["LAB"]["shot"](start, u, 1, reverse=reverse)
                assert check == pages
                for v in (3, 23):
                    journal = list(twin.journal(v))
                    assert original.setdefault(v, journal) == journal
            runs = [flight(start, u, mode, reverse) for mode in (1, 30, 31)]
            if reverse:
                assert records[key] == runs
            else:
                records[key] = runs
        print("Full unmarked journals", {u: len(b) for u, b in original.items()},
              len(records), "launches, reverse", reverse, flush=True)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only on initial capture.")
    results = collect()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        data = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
        with path.open("xb") as file:
            file.write(gzip.compress(data, mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == results
    print(sha256(path.read_bytes()).hexdigest())
