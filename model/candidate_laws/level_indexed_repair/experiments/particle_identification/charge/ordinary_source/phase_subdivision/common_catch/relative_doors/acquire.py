"""Continue the nine recorded common catches and purchase two relative door readings."""

import argparse
import ctypes
from copy import copy
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE.parent / "triples.py"))
R = PREP["REG"]["R"]
T, S, F = 1574, 1573, 1569


def fork(parent):
    """Branch the paid register arrays; every arm owns its own journal."""
    child = copy(parent)
    for name in R["FIELDS"]:
        if name not in ("near", "priority", "start"):
            setattr(child, name, getattr(parent, name).copy())
    return child


def acquire(distant):
    source = PREP["REG"] if distant else PREP
    source_archive = "region.json.gz" if distant else "triples.json.gz"
    archived = json.loads(gzip.decompress((HERE.parent / source_archive).read_bytes()))
    start = R["Settlement"](R["prepare"](5, placement=1, seed=87491, stock=4)).advance()
    assert int(start.debit.sum()) == 83561081 and start.settled
    controls = (T, S, F)
    roster = sorted(set(controls).union(*[map(int, start.near[u]) for u in controls]))
    assert start.a.sink not in roster and S not in start.near[F]
    doors = {u: list(map(int, start.near[u])) for u in controls}
    priorities = {u: list(map(int, start.priority[u])) for u in roster}
    output = dict(doors=doors, priority=priorities, experiments={})
    for donor, through in zip(source["DONORS"], source["LENGTHS"], strict=True):
        budget = {donor: 1, T: 2, S: 5, F: 5}
        held = R["reserve"](start, budget)
        R["advance_reserved"](held, [donor], limit=through)
        assert int((held.debit - start.debit).sum()) == through and held.stock[T] == 2
        assert R["local"](held, T) == archived["cases"][str(donor)]["cut"]["record"]
        assert int(held.near[T, held.hand[T]]) == S
        case = output["experiments"][donor] = {
            "cut": {
                u: [
                    int(arr[u])
                    for arr in (held.debit, held.credit, held.hand, held.stock)
                ]
                for u in roster
            },
            "grantsThroughCatch": 1,
            "paymentsThroughCatch": through,
            "settings": {},
        }
        for mode in ("retained", "parked", "refilled"):
            for i in range(1, 4):
                for j in range(1, 4):
                    for reverse in (False, True):
                        b = fork(held)
                        view = R["View"](
                            *(getattr(b, f).ctypes.data for f in R["FIELDS"])
                        )

                        def command(codes):
                            args = np.array(codes, dtype=np.int32)
                            return R["native"]().mounted(
                                ctypes.byref(view),
                                b.a.sink,
                                b.a.bea,
                                b.front.shape[1],
                                args.ctypes.data,
                                len(args),
                            )

                        def grant(u):
                            assert command([-u - 1, 1]) == 0

                        tickets = []

                        def issue(u):
                            code = command([u])
                            assert code in (0, 8)
                            if code == 8:
                                tickets.append([u])
                                return
                            side = int(b.words(u)[-1]) % 8
                            v = int(b.near[u, side])
                            slot = int(b.words(v)[-1]) % 8 - 3
                            assert v in roster and b.priority[v, slot] == u
                            tickets.append(
                                [u, v, side, slot, int(b.debit[u]), int(b.credit[v])]
                            )

                        if mode != "retained":
                            b.stock[T] -= 1
                        if mode == "refilled":
                            grant(T)
                        issue(T)
                        pair = (F, S) if reverse else (S, F)
                        for u in pair:
                            for _ in range(i if u == S else j):
                                grant(u)
                                issue(u)
                        for u in pair:
                            if u == F:
                                grant(u)
                            issue(u)
                        for u in pair:
                            grant(u)
                            issue(u)
                        case["settings"][f"{mode}/{i}{j}/{int(reverse)}"] = tickets
        print(donor, through, len(case["settings"]), flush=True)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--distant", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(
        acquire(args.distant), sort_keys=True, separators=(",", ":")
    ).encode()
    out = HERE / ("distant.json.gz" if args.distant else "books.json.gz")
    if args.record:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
