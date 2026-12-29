"""Calibrate bare terminal responses. Switch the source at the catcher experiment."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
c = runpy.run_path(str(HERE.parent / "acquire.py"))
U, F, W, A, B, P, L, J, R, K = (c[k] for k in ("U", "F", "W", "A", "B", "P", "L", "J", "R", "K"))
RING = (U, W, A, J, B, P)
LAB = c["lab"]


def pilots(bare, ids, reverse):
    """Use one real free payment sequence per starting site and placement."""
    doors = {u: c["sphere"].chart(u) for u in RING}
    cases = []
    for setting in product(range(3), repeat=6):
        directions = {u: doors[u][i] for u, i in zip(RING, setting, strict=True)}
        cold = c["opening"](bare, ids, RING, directions)
        start = LAB["counts"](cold)
        runs = []
        for source in RING:
            bank = c["funded"](cold, ids, [source])
            bank.advance(reverse=reverse)
            assert bank.settled
            runs.append(LAB["delta"](bank, start))
        cases.append(runs)
    return cases


def flight(bare, ids, held, left, right, donor, reverse):
    directions = {F: U, U: F, W: A, P: U if donor == P else B, A: left, B: right, J: K}
    for v in c["sphere"].chart(F):
        if v != U:
            doors = c["sphere"].chart(v)
            directions[v] = doors[(doors.index(F) + 1) % 3]
    cold = c["opening"](bare, ids, [F, W, P, A, B], directions)
    n = 3 * (held + 1)
    source = [F] * (n - int(donor != F))
    grants = source + [P] * int(donor != F) + list(c["PARK"][:13 - n])
    bank = c["funded"](cold, ids, grants)
    prep = c["issues"](bank, ids, source)
    advance = c["issues"](bank, ids, [U])
    work = c["prices"](bank, ids, [U])
    hit = c["issues"](bank, ids, [donor] if donor else [])
    before = LAB["counts"](bank)
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(held=held, left=left, right=right, grants=grants, donor=donor,
                source=prep, prep=advance, work=work, hit=hit,
                words=LAB["delta"](bank, before),
                capturePrices=c["prices"](bank, ids, [J, L, R, K]))


def acquire(width, reverse):
    panels = []
    enrolled = set(RING) | set(c["PARK"]) | {F, L, R, K}
    for u in RING + (F,):
        for v in c["sphere"].chart(u):
            enrolled.add(v)
            enrolled.update(c["sphere"].chart(v))
    for priority in range(2):
        bare, ids, roster = LAB["apparatus"](width, priority, False, enrolled)
        rows = pilots(bare, ids, reverse)
        shots = [flight(bare, ids, *args, reverse) for args in product(
            (1, 2), (J, L), (J, R), (F, P, 0))]
        panels.append(dict(priority=priority, roster=roster, pilots=rows, shots=shots))
        print("Width", width, "priority", priority, "placements", len(rows), flush=True)
    return panels


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    records = acquire(5, False)
    assert records == acquire(9, True)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if args.record:
        with file.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print("Ordinary flights and both incident controls reproduced.")
