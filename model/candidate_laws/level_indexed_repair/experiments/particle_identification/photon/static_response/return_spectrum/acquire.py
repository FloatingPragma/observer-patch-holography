"""Read the source's returned credit at the two opposite neighbouring stations."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "small.py"))
API, SMALL = BASE["API"], BASE["SMALL"]
RADAR = run_path(str(HERE.parents[2] / "propagation/ordinary_front/radar/acquire.py"))


def run(level):
    old = json.loads(
        gzip.decompress(
            (
                HERE.parent / ("books.json.gz" if level == 202 else "small.json.gz")
            ).read_bytes()
        )
    )
    sites = old["sites"]
    if level == 202:
        mesh, ids, _ = API["LAB"]["apparatus"](4)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {s: s for s in sites}
        assert mesh.sink == 160
    output = {}
    gates = {1: [], 2: []}
    for source in (0, 3):
        u = ids[sites[source]]
        for direction in (-1, 1):
            observer = (source + direction) % 6
            v = ids[sites[observer]]
            even, odd = (u, v) if u % 2 == 0 else (v, u)
            selection, remap = RADAR["listen_at"](mesh, even, odd)
            loc = [int(remap[ids[s]]) for s in sites]
            read, side = loc[observer], v % 2
            for mount, promoted in API["MOUNTS"].items():
                group = f"{mount}/{source}"
                active = [*range(6), *(6 + i for i in promoted)]
                stocks = np.zeros_like(selection.stock)
                stocks[[loc[i] for i in active]] = 1
                stocks[loc[source]] += 1
                hands = np.zeros_like(selection.hand)
                hands[loc[:12]] = old["initial"]
                rows = []
                for original in old["groups"][group]:
                    opening = replace(selection, stock=stocks, hand=hands)
                    if (source, direction, mount) == (0, 1, "far"):
                        # Matched copies start with this paid opening's actual doors.
                        # Pull the source resident on its kth debit. Its next
                        # incoming unit then settles there without issuing again.
                        for k, trials in gates.items():
                            gate = API["S"].reserve(
                                API["S"].Settlement(opening), [loc[source]]
                            )
                            while not gate.settled and gate.debit[loc[source]] < k:
                                gate.advance(limit=1)
                            parked = not gate.settled
                            if parked:
                                assert (
                                    gate.stock[loc[source]] == 1
                                    and gate.debit[loc[source]] == k
                                )
                                gate.stock[loc[source]] -= 1
                                gate.stock[selection.sink] += 1
                                gate.advance()
                            assert gate.settled and gate.stock[selection.sink] == int(
                                parked
                            )
                            words = {
                                i: gate.words(s).tobytes().hex()
                                for i, s in enumerate(loc)
                                if gate.credit[s] + gate.debit[s]
                            }
                            assert sum(
                                len(bytes.fromhex(v)) for v in words.values()
                            ) == int(gate.debit.sum() + gate.credit.sum())
                            trials.append(dict(parked=parked, words=words))
                    bank = API["S"].Settlement(opening).advance()
                    assert bank.settled
                    for i, s in enumerate(loc):
                        assert bank.words(s).tobytes().hex() == original.get(str(i), "")
                    assert sum(map(len, (bank.words(s) for s in loc))) == len(bank.tape)
                    n = int(bank.credit[read])
                    earned = bank.front[side, :n].tolist()
                    rows.append(earned)
                    hands = bank.hand.copy()
                assert list(hands[loc[:12]]) == old["initial"]
                output[f"{group}/{direction}"] = rows
    return output, gates


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    big = run(202)
    little = run(1)
    assert big[0] == little[0]
    # Physical door encodings can differ between the two levels; compare decoded gates in read.py.
    for filename, rows in (
        ("credits", big[0]),
        ("gates202", big[1]),
        ("gates1", little[1]),
    ):
        API["write_or_check"](
            f"return_spectrum/{filename}.json.gz", rows, bool(sys.argv[1:])
        )
    print("Both named receiving books and source reports match at Levels 1 and 202.")
