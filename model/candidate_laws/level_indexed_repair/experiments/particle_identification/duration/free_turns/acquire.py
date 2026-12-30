"""One admission and no later intervention until the reference law clears."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from random import Random
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "energy/rest_pair/acquire.py"))
P, B = LAB["P"], LAB["B"]
from opening import prepare  # noqa: E402

PROBE = 32674325


def acquire(mesh, ids, purchases, reverse):
    at = {i: int(h) for h, i in ids.items()}
    roster = {}
    shots = []
    bank = P.Settlement(mesh).advance(reverse=reverse)
    assert bank.settled and not np.any(bank.credit + bank.debit)
    for funds in purchases:
        start = bank.debit + bank.credit
        grants = [ids[h] for h in funds]
        bank = P.reserve(bank, grants)
        P.advance_reserved(bank, grants, reverse=reverse)
        assert bank.settled and not bank.remaining
        shot = {}
        for u in np.flatnonzero(start != bank.debit + bank.credit):
            h = str(at[u])
            roster[h] = [[at.get(i, -1) for i in v]
                         for v in (mesh.near[u], mesh.priority[u])]
            shot[h] = bank.words(int(u))[start[u]:].tobytes().hex()
        shots.append(shot)
    return dict(chart=roster, shots=shots)


def complete(level, seed):
    mesh = prepare(level, seed=seed, stock=1)
    mesh.mask[:] = 0
    assert mesh.active[0]
    ids = {int(i): int(i) for i in np.flatnonzero(mesh.active)}
    singles = {}
    for n in (1, 12):
        data = acquire(mesh, ids, [[0]*n], False)
        assert acquire(mesh, ids, [[0]*n], True) == data
        singles[str(n)] = data
    return singles


def region(radius, collar, seed, occupied):
    base, ids = LAB["opening"](radius+collar, False, "normal", True)
    tables = set(LAB["MAIN"]) | {32676891, PROBE}
    hand = base.a.hand.copy()
    stock = np.zeros_like(base.a.stock)
    for h in occupied:
        if not base.a.active[ids[h]]:
            continue
        stock[ids[h]] = int(h != B)
        if h not in tables:
            hand[ids[h]] = 0 if seed == 0 else Random(h+seed).randrange(3)
    mesh = replace(base.a, hand=hand, stock=stock, mask=np.zeros_like(base.a.mask))
    result = {}
    for trial, funding in (("blank", []), ("flight", [LAB["G"][0]]), ("direct", [B])):
        purchases = [funding, [PROBE]]
        case = acquire(mesh, ids, purchases, False)
        assert case == acquire(mesh, ids, purchases, True)
        result[trial] = case
    return result


def main(record):
    data = {}
    for level in range(5):
        for seed in (1477, 2026):
            key = f"{level}/{seed}"
            data[key] = complete(level, seed)
            print(key, len(data[key]["1"]["chart"]), flush=True)
    occupied = {B}
    for r in range(1, 25):
        occupied.update(v for u in tuple(occupied) for v in P.chart(u))
        if r % 8:
            continue
        for seed in (0, 1477, 2026):
            key = f"202/{r}/{seed}"
            data[key] = region(r, 2, seed, occupied)
            assert region(r, 4, seed, occupied) == data[key]
            print(key, len(data[key]["flight"]["chart"]), flush=True)
    dest = HERE / "books.json.gz"
    if record:
        with dest.open("xb") as out:
            out.write(gzip.compress(json.dumps(data, separators=(",", ":"), sort_keys=True).encode(),
                                    mtime=0))
    assert json.loads(gzip.decompress(dest.read_bytes())) == data
    print(sha256(dest.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions and run without arguments.")
    main(bool(sys.argv[1:]))
